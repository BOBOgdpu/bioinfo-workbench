let engine, programs;
const repos = ['https://bioc.r-universe.dev', 'https://repo.r-wasm.org'];
const installed = new Set();

async function ready() {
  if (!engine) {
    const {WebR, ChannelType} = await import('./webr/webr.mjs');
    const candidate = new WebR({baseUrl: new URL('./webr/', import.meta.url).href, channelType: ChannelType.PostMessage});
    await candidate.init();
    engine = candidate;
  }
  return engine;
}

async function packageReady(r, name) {
  if (installed.has(name)) return;
  const bundled={limma:['statmod','limma'],dynamicTreeCut:['dynamicTreeCut'],e1071:['class','proxy','e1071']};
  if (bundled[name]) {
    for (const dependency of bundled[name]) {
      const file = await fetch('r-packages/' + dependency + '.tgz');
      if (!file.ok) throw Error('R package archive unavailable: ' + dependency);
      await r.FS.writeFile('/tmp/' + dependency + '.tgz', new Uint8Array(await file.arrayBuffer()));
      await r.evalRVoid(`untar("/tmp/${dependency}.tgz", exdir=.libPaths()[1], tar="internal"); unlink("/tmp/${dependency}.tgz")`);
    }
  } else {
    await r.installPackages([name], {repos});
  }
  await r.evalRVoid(`stopifnot(requireNamespace("${name}", quietly=TRUE))`);
  installed.add(name);
}

export async function runR(tsv, group, method, alpha, effect, keys) {
  const r = await ready();
  await packageReady(r, method === 'voom' ? 'limma' : method);
  if (!programs) {
    const response = await fetch('engine.R');
    if (!response.ok) throw Error('R script unavailable');
    programs = await response.text();
  }
  const encoder = new TextEncoder();
  const write = (name, value) => r.FS.writeFile('/tmp/' + name, encoder.encode(value));
  await write('expression.tsv', tsv);
  await write('indices.tsv', group.join('\n'));
  await write('heat-settings.txt', alpha+' '+effect);
  await write('heat-keys.tsv', keys);
  if (method === 'DESeq2') await write('deseq.flag', 'yes');
  else await r.evalRVoid('unlink("/tmp/deseq.flag")');
  if (method === 'voom') await write('voom.flag', 'yes');
  else await r.evalRVoid('unlink("/tmp/voom.flag")');
  try {
    await r.evalRVoid(programs);
    const read = async name => new TextDecoder().decode(await r.FS.readFile('/tmp/' + name)).trim();
    return {results: await read('de.tsv'), pca: await read('pca.tsv'), heat: await read('heat.tsv'), pct: await read('pct.txt'), version: await read('version.txt')};
  } finally {
    await r.evalRVoid('unlink(file.path("/tmp", c("expression.tsv","indices.tsv","heat-settings.txt","heat-keys.tsv","de.tsv","pca.tsv","heat.tsv","pct.txt","version.txt","deseq.flag","voom.flag")))');
  }
}

export async function runNetwork(tsv,power,minSize){
  const r=await ready();
  await packageReady(r,'dynamicTreeCut');
  const program=await fetch('wgcna-online.R');
  if(!program.ok)throw Error('Network analysis script unavailable.');
  const encoder=new TextEncoder(),decoder=new TextDecoder();
  const names=['wb-network-input.tsv','wb-network-settings.txt','wb-network-modules.tsv','wb-network-eigengenes.tsv','wb-network-power.tsv','wb-network-tree.tsv','wb-network-order.tsv'];
  const write=(name,value)=>r.FS.writeFile('/tmp/'+name,encoder.encode(value));
  try{
    await write(names[0],tsv);
    await write(names[1],power+' '+minSize);
    await r.evalRVoid(await program.text());
    const read=async name=>decoder.decode(await r.FS.readFile('/tmp/'+name));
    return {modules:await read(names[2]),eigengenes:await read(names[3]),power:await read(names[4]),tree:await read(names[5]),order:await read(names[6])};
  }finally{
    await r.evalRVoid('unlink(file.path("/tmp", c('+names.map(n=>JSON.stringify(n)).join(',')+')))');
  }
}

export async function compareScores(scores, nReference) {
  const r = await ready();
  const values = scores.map(row => Array.from(row, value => Number.isFinite(value) ? String(value) : 'NA').join('\t')).join('\n');
  await r.FS.writeFile('/tmp/group-scores.tsv', new TextEncoder().encode(values));
  try {
    await r.evalRVoid(`local({
      x <- as.matrix(read.table("/tmp/group-scores.tsv", sep="\\t"))
      j <- seq_len(${nReference})
      p <- apply(x, 1, function(v) {
        if (length(unique(v[is.finite(v)])) < 2L) return(1)
        wilcox.test(v[j], v[-j], exact=FALSE)$p.value
      })
      writeLines(format(p, digits=16, scientific=TRUE), "/tmp/group-score-p.txt")
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/group-score-p.txt')).trim().split(/\s+/).map(Number);
  } finally {
    await r.evalRVoid('unlink(c("/tmp/group-scores.tsv", "/tmp/group-score-p.txt"))');
  }
}

export async function immuneSvr(rows, nTypes) {
  const r = await ready();
  await packageReady(r, 'e1071');
  await r.FS.writeFile('/tmp/lm22-input.tsv', new TextEncoder().encode(rows.map(row=>row.join('\t')).join('\n')));
  try {
    await r.evalRVoid(`local({
      x <- as.matrix(read.table("/tmp/lm22-input.tsv", sep="\\t"))
      j <- seq_len(${nTypes})
      s <- x[, j, drop=FALSE]
      s <- (s - mean(s)) / sd(as.vector(s))
      fit <- function(y) {
        if (!is.finite(sd(y)) || sd(y) == 0) stop("Sample has no variation across matched LM22 genes.")
        y <- as.numeric(scale(y))
        candidates <- lapply(c(.25, .50, .75), function(nu) {
          m <- e1071::svm(s, y, type="nu-regression", kernel="linear", nu=nu, scale=FALSE)
          w <- pmax(as.numeric(crossprod(m$coefs, m$SV)), 0)
          if (sum(w) <= 0) return(c(rep(NA_real_, ncol(s)), Inf))
          w <- w/sum(w)
          c(w, sqrt(mean((y - drop(s %*% w))^2)))
        })
        best <- candidates[[which.min(vapply(candidates, tail, numeric(1), n=1L))]]
        if (any(!is.finite(best))) stop("No positive LM22 mixture could be estimated for a sample.")
        best
      }
      result <- t(apply(x[, -j, drop=FALSE], 2, fit))
      write.table(result, "/tmp/lm22-result.tsv", sep="\\t", col.names=FALSE, row.names=FALSE)
    })`);
    return new TextDecoder().decode(await r.FS.readFile('/tmp/lm22-result.tsv')).trim().split('\n').map(line=>line.split('\t').map(Number));
  } finally {
    await r.evalRVoid('unlink(c("/tmp/lm22-input.tsv", "/tmp/lm22-result.tsv"))');
  }
}
