"""Single-worker HTTP interface for public GEO accessions. Run one instance per data volume."""
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from zipfile import ZipFile

ROOT = Path(os.environ.get("SC_DATA", "./sc-results")).resolve()
ORIGINS = {s.strip() for s in os.environ.get("SC_ORIGINS", "https://bobogdpu.github.io").split(",")}
ENDPOINT = re.compile(r"/v1/(GSE[1-9]\d{2,8})(?:/([123])\.zip)?", re.ASCII)
WORKER = ThreadPoolExecutor(max_workers=1)
LOCK = threading.Lock()
jobs = {}


def progress(accession):
    if (ROOT / accession).is_dir():
        return {"status": "ready", "accession": accession, "plans": [1, 2, 3]}
    return jobs.get(accession, {"status": "missing"})


def calculate(accession):
    def update(status, step):
        with LOCK:
            jobs[accession] = {"status": status, "step": step}

    update("running", "GEO")
    try:
        # A failed run cannot overwrite a previously served result.
        with tempfile.TemporaryDirectory(dir=ROOT, prefix="." + accession) as tmp:
            path = Path(tmp)
            cmd = [sys.executable, "-u", str(Path(__file__).with_name("cohort.py")), accession, str(path)]
            env = dict(os.environ, PYTHONUNBUFFERED="1")
            env.setdefault("SCENIC_CACHE", str(ROOT / ".grn"))
            with (ROOT / (accession + ".log")).open("w") as log, subprocess.Popen(
                cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", env=env
            ) as child:
                for line in child.stdout:
                    log.write(line)
                    log.flush()
                    if line.startswith(("Running ", "Input: ", "After QC:", "Capture cleanup:", "PCA", "PyDESeq2:", "GRNBoost2 ",
                                        "UMAP", "Embedding", "Leiden", "Finding positive", "Annotated ")):
                        update("running", line.strip()[:140])
                if child.wait():
                    raise RuntimeError(f"Pipeline exited with status {child.returncode}")
            bundles = path / "bundles"
            bundles.mkdir()
            for plan in (1, 2, 3):
                result = path / f"plan{plan}" / "results.zip"
                with ZipFile(result) as z:
                    cfg = json.loads(z.read("config.json"))
                    if (cfg["name"], cfg["plan"]) != (accession, plan) or z.testzip():
                        raise ValueError("Invalid archive or mismatched study")
                result.rename(bundles / f"{plan}.zip")
            bundles.rename(ROOT / accession)
        with LOCK:
            jobs.pop(accession, None)
    except Exception as exc:
        print(accession, str(exc), file=sys.stderr, flush=True)
        update("failed", f"Check {accession}.log on the compute server")


class Handler(BaseHTTPRequestHandler):
    def respond(self, code, payload=None, binary=None):
        data = json.dumps(payload).encode() if payload is not None else b""
        self.send_response(code)
        origin = self.headers.get("Origin")
        if origin in ORIGINS:
            self.send_header("Access-Control-Allow-Origin", origin)
            self.send_header("Vary", "Origin")
            self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
            self.send_header("Access-Control-Allow-Headers", "X-Study-Request")
            if self.headers.get("Access-Control-Request-Private-Network") == "true":
                self.send_header("Access-Control-Allow-Private-Network", "true")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Type", "application/zip" if binary else "application/json")
        self.send_header("Content-Length", str(binary.stat().st_size if binary else len(data)))
        self.end_headers()
        if binary:
            with binary.open("rb") as f:
                shutil.copyfileobj(f, self.wfile)
        elif data:
            self.wfile.write(data)

    def request_study(self):
        if self.headers.get("Origin") and self.headers["Origin"] not in ORIGINS:
            return self.respond(403, {"status": "origin_denied"})
        match = ENDPOINT.fullmatch(self.path)
        if not match:
            return self.respond(404, {"status": "invalid_path"})
        accession, plan = match.groups()
        if self.command == "OPTIONS":
            return self.respond(204)
        if plan:
            if self.command != "GET":
                return self.respond(405)
            binary = ROOT / accession / (plan + ".zip")
            if not binary.is_file():
                return self.respond(404, {"status": "missing"})
            return self.respond(200, binary=binary)
        if self.command == "POST" and self.headers.get("X-Study-Request") != "1":
            return self.respond(400, {"status": "missing_header"})
        code = 200
        with LOCK:
            state = progress(accession)
            if self.command == "POST" and state["status"] in ("missing", "failed"):
                if sum(j["status"] in ("queued", "running") for j in jobs.values()) >= 4:
                    state, code = {"status": "busy"}, 429
                else:
                    jobs[accession] = state = {"status": "queued"}
                    WORKER.submit(calculate, accession)
                    code = 202
        self.respond(code, state)

    do_GET = do_POST = do_OPTIONS = request_study


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True, parents=True)
    bind = (os.environ.get("HOST", "127.0.0.1"), int(os.environ.get("PORT", "8787")))
    with ThreadingHTTPServer(bind, Handler) as httpd:
        print("Serving public GEO analyses at", bind, flush=True)
        httpd.serve_forever()
