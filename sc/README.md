# 单细胞工作台

在网页输入 GSE 编号，可查看已发布队列的三套实测结果。其他队列通过计算节点获取数据与运行分析。网页的“运行状态”和结果包内的状态表显示各项完成情况。下面的安装命令均在包含 `sc/` 的目录执行。

## 按 GSE 编号运行三套方案

在 Linux 或 WSL 中安装 Python 3.12、R、R 包编译工具及 JAGS，解压网页下载的本地运行包，或使用仓库 `pages-v63` 分支。在终端依次执行：

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r sc/requirements.txt
Rscript sc/setup.R advanced
Rscript sc/setup.R advanced --check
export SC_RESOURCES="$PWD/references"
```

为每个物种建立 `$SC_RESOURCES/human/` 或 `$SC_RESOURCES/mouse/`，放入匹配的 `go_bp.gmt`、`kegg.gmt`。人类库缺失时自动下载。启用调控推断时，同一目录还需要 `allTFs.txt`、`motifs.tbl` 和至少一份 `*.genes_vs_motifs.rankings.feather`，并按下文配置 `SCENIC_PYTHON`。某个队列的 `author_markers.tsv`、`reference.tsv`、`labels.txt`、`gene_order.tsv`、`normal_types.txt` 放入该物种下以 GSE 编号命名的子目录。

**直接计算**。以下命令使用一个新目录，同时生成 `plan1/results.zip`、`plan2/results.zip` 和 `plan3/results.zip`，共用同一轮质控、聚类和细胞注释结果。

```bash
python sc/cohort.py GSE86469 out/GSE86469
```

**从网页提交**。在上述环境启动计算节点。默认监听 `http://127.0.0.1:8787`，网页计算服务地址填写该地址。远程节点需要可访问的 HTTPS 地址，允许来源可按需用逗号分隔。每个数据目录启动一个服务进程。网站只发送公开 GSE 编号。默认仅允许工作台网页跨域访问。本机访问时，若浏览器提示访问本地网络，确认地址指向自己的服务。对外开放计算时应在反向代理限制访问来源、请求速率和任务配额。

```bash
export SC_DATA="$PWD/sc-results"
export SC_ORIGINS="https://bobogdpu.github.io"
export PORT=8787
python sc/server.py
```

服务按队列串行计算。三套方案复用相同的预处理、拟时序、联合网络以及已配置的调控子拟合，再分别整合各自的结果。CytoTRACE 单独占用一个 R 进程，避免同时持有其他分析对象。未配置 pySCENIC 参考文件时会跳过调控子推断，记录在 `regulation_status.tsv`。供者不足的细胞群仍保留在质控及细胞图谱中。单个队列的日志写入 `$SC_DATA/GSE编号.log`，成功后缓存三份结果包。分析从 GEO 补充文件和样本记录提取计数、组别与供者，保留能与条码匹配的作者细胞标签。先核对 `source.json` 和 `config.json` 中的分组与比较方向。缺乏供者编号时，来源样本可能只代表代理重复。遇到只有归一化矩阵、组别不明或条码冲突的队列，请核对原始文件并走自有数据流程。

## 自有数据与单一方案

在网页点“新建分析”，选择两组、研究方案和清洗方法，再点“保存任务包”。`job.zip` 保存本次参数和输入。选择重算 GSE96583 时，程序从 GEO 下载并校验第二批数据。计算结束后，在网页点“打开结果包”，导入 `results.zip` 查看图表和导出中英文手稿。

## 在 Colab 计算

打开 [workbench.ipynb](https://colab.research.google.com/github/BOBOgdpu/bioinfo-workbench/blob/pages-v63/sc/workbench.ipynb)，选环境，上传一个 `job.zip`，依次运行各节，最后下载 `results.zip`。启用 scDblFinder、DoubletFinder 或 SoupX 时至少选“核心 R”。轨迹、网络和通讯请选择“进阶 R”。首次编译 R 包和 100 轮 pySCENIC 可能超过运行时限。需要留在本机的数据请走本地流程。

## 在本地计算

以下命令在 Linux 或 WSL 中运行。解压“本地运行包”后，在同时放有 `sc/` 和 `job.zip` 的文件夹打开终端。使用已安装的 Python 3.12，解压到新的 `job/`，确认里面直接有 `config.json`。

```bash
python3.12 -m zipfile -e job.zip job
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r sc/requirements.txt
```

选择下表中的一种运行方式。R 模式需能在终端调用 `Rscript`，并具备 R 包编译环境。首次使用该模式时安装一次。进阶安装包含核心组件，inferCNV 另需系统 JAGS。给安装命令加 `--check` 可只检查包版本和加载状态。

| 运行方式 | 安装 R 组件 | 执行分析 |
|---|---|---|
| 仅 Python，Scrublet 或已去双细胞，跳过 SoupX | 无需安装 | `python sc/run.py job out --no-r` |
| 核心 R，增加按文库清洗及注释 | `Rscript sc/setup.R core` | `python sc/run.py job out --core-r` |
| 进阶 R，按所选方案运行扩展分析 | `Rscript sc/setup.R advanced` | `python sc/run.py job out` |

每次运行请更换尚未创建的输出目录，如 `out2`。在 `out/results.zip` 中检查 `run_status.tsv`、`de_audit.tsv` 和各模块状态表，区分已完成、缺包、数据不足和计算失败。大型中间对象如 `cells.h5ad`、`seurat_aucell.rds` 留在输出目录。

### 可选的 pySCENIC

安装独立的 Python 3.10 环境，放好下表中的资源，再运行上面的分析命令。主环境仍用 Python 3.12。

```bash
python3.10 -m venv .scenic
.scenic/bin/python -m pip install -r sc/requirements-scenic.txt
export SCENIC_PYTHON="$PWD/.scenic/bin/python"
export SCENIC_CACHE="$PWD/sc-results/.grn"
export SC_RESOURCES="$PWD/references"
python sc/cistarget.py human ./references
```

最后一条命令下载人类参考文件至 `./references/human/`，包括 `allTFs.txt`、`motifs.tbl` 和 `*.genes_vs_motifs.rankings.feather`。在设好上述环境变量的终端启动 `sc/server.py` 或 `sc/cohort.py`，程序将自动加载对应物种的参考文件。单方案 `sc/run.py` 从 `job/resources/` 读取这些文件。

GRNBoost2 运行 100 次，保留至少 80 次出现的关联，再经 cisTarget 修剪和 AUCell 评分。对于已核实谱系与起点的队列，可在物种目录内的 GSE 子目录提供 `trajectory.json`，用 `focus` 指定目标细胞类型，用 `root` 指定该谱系中的细胞 ID。缺少定向依据时，轨迹保持未定向。

GRNBoost2 每完成一轮中的 256 个靶基因就保存一次进度，末批保留余下全部基因。服务默认在 `$SC_DATA/.grn` 保存进度。用命令行运行时可设置 `SCENIC_CACHE`。中断后，在同一环境使用相同数据、参数和缓存路径重新提交即可复用已完成的拟合。换矩阵、基因顺序、TF 或拟合库版本后自动分开计算。设置 `SCENIC_WORKERS` 可调整并行数，默认 2。缓存仅供本机计算使用。服务已生成三份结果时会直接返回缓存。如需在配置新模块后重算，请切换到新的 `SC_DATA` 目录启动服务。

两个入口都可用 `export SCENIC_DISABLED=1` 跳过重算，仅整合可用证据。缺排名库时仍会核对已有模块、分支、细胞通讯和伪批量差异。

## 输入与可选资源

网页保存任务包时自动规范文件名。手动准备时，放入下列任意一种矩阵和所需的细胞表。支持 gzip。

| 文件 | 读取规则 |
|---|---|
| `counts.tsv`、`counts.csv` | 首列基因、其余列细胞，首行为列名 |
| `matrix.mtx`、`barcodes.tsv`、`features.tsv` 或 `genes.tsv` | 10x 三件套，保留 Gene Expression |
| `counts.h5`、`counts.hdf5` | 10x Cell Ranger v2 单基因组或 v3 RNA 计数 |
| `counts.h5ad` | 优先读取 `layers["counts"]`，其次读取 `X` |
| `counts.rds` | 带行列名的矩阵、dgCMatrix、含 counts 的列表、SingleCellExperiment counts、Seurat RNA counts。多个 counts 层取共同基因，条码须唯一 |

默认读取非负整数计数。RSEM 期望计数应选择 `rsem_expected`，跳过液滴双细胞检测和 SoupX，根据测序深度调整 counts 上限。表达量保留小数，按供者、条件、细胞类型聚合后才对伪批量计数取整。TPM、FPKM 和对数归一化表达值均不适用。

细胞表 `meta.tsv` 以 UTF-8 制表符分隔，每个条码一行，含 `cell`、`sample`、`donor`、`group`。H5AD 的 obs 或 RDS 元数据已提供相同信息时可省略细胞表。配对样本共用 donor，两个条件各有独立 sample。可添加 `cell_type`、`batch`、`library`、`clinical`，其中 clinical 为每份样本一个数值。

下列文件可在网页选择，也可解压后直接放入 `job/resources/`。请保持物种、基因符号和参考版本一致。

| 用途 | 文件与内容 |
|---|---|
| 原文标记与 CellMarker | `author_markers.tsv` 按 cell_type、gene 两列提供细胞标记对，`marker_genes.txt` 每行一个绘图基因。内置按组织和物种匹配的 CellMarker 2024 基因集。已计算的 `cellmarker.tsv` 含 cluster、cell_type、score、species、tissue，可加 disease |
| SingleR | `reference.tsv` 首列基因，其余列为各参考样本的归一化表达。`labels.txt` 每行一个标签，顺序对应样本列 |
| 功能富集 | `go_bp.gmt`、`kegg.gmt` 每行依次为集合名、描述和各基因，以制表符分隔。人类进阶分析可在线获取缺失的库 |
| pySCENIC | `allTFs.txt` 每行一个 TF，`motifs.tbl` 为 cisTarget 注释，至少一份 `*.genes_vs_motifs.rankings.feather` 排名库 |
| 肿瘤队列 inferCNV | `gene_order.tsv` 四列为基因、染色体、起点、终点。`normal_types.txt` 每行一个经核对的正常参考细胞类型 |

SoupX 的未过滤 10x 文件单独放入 `job/soup/`。多个文库按 `job/soup/文库ID/` 分开，目录名对应 library，缺省时对应 sample。修改过条码需在细胞表的 `raw_barcode` 列保留原始值。

## 三套方案的证据范围

三套方案都按供者比较细胞组成和表达。伪批量差异分析要求每个供者、条件、细胞类型默认至少 20 个细胞（GEO 的 RSEM 期望计数为 10 个），每组至少 3 名供者。配对研究只使用该细胞类型的完整配对。三方案联合运行时，重点细胞类型留空会优先选择两组共有、能够进行伪批量检验且总细胞数最多的已注释群体。自动注释需结合标记基因复核。

1. **标准差异发现**。查看组成、伪批量差异和重点群体的轨迹与共表达模块。未指定合适的起始细胞时，轨迹仅展示相对位置。
2. **调控机制深挖**。增加分组建网与模块保守性、细胞通讯及可用的分支和调控靶基因交叉证据。调控网络和通讯差异用于提出候选机制。WGCNA 检验按两个方向各做 100 次节点标签置换，模块和随机背景分别最多抽取 100 个基因。示例在 Linux 下使用 `SC_PRESERVATION_CORES=4`，独立运行默认使用一个进程。
3. **临床转化探索**。关联模块与数值性状，核对候选基因的同队列表达。GeneSwitches 需要定向轨迹，inferCNV 需要基因坐标和正常参考。RNA 推断的拷贝数信号与候选标志物仍需独立验证。
