# 单细胞工作台

在网页点“新建分析”，选择两组、研究方案和清洗方法，再点“保存任务包”。`job.zip` 保存本次参数和输入。选择重算 GSE96583 时，程序从 GEO 下载并校验第二批数据。计算结束后，在网页点“打开结果包”，导入 `results.zip` 查看图表和导出中英文手稿。

## 在 Colab 计算

打开 [workbench.ipynb](https://colab.research.google.com/github/BOBOgdpu/bioinfo-workbench/blob/pages-v63/sc/workbench.ipynb)，选环境，上传一个 `job.zip`，依次运行各节，最后下载 `results.zip`。自有数据启用双细胞过滤或 SoupX 时至少选“核心 R”。轨迹、网络和通讯请选择“进阶 R”。首次编译 R 包和 100 轮 pySCENIC 可能超过运行时限。需要留在本机的数据请走本地流程。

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
| 仅 Python，已去双细胞且跳过 SoupX | 无需安装 | `python sc/run.py job out --no-r` |
| 核心 R，增加按文库清洗及注释 | `Rscript sc/setup.R core` | `python sc/run.py job out --core-r` |
| 进阶 R，按所选方案运行扩展分析 | `Rscript sc/setup.R advanced` | `python sc/run.py job out` |

每次运行请更换尚未创建的输出目录，如 `out2`。在 `out/results.zip` 中检查 `run_status.tsv`、`de_audit.tsv` 和各模块状态表，区分已完成、缺包、数据不足和计算失败。大型中间对象如 `cells.h5ad`、`seurat_aucell.rds` 留在输出目录。

### 可选的 pySCENIC

安装独立的 Python 3.10 环境，放好下表中的资源，再运行上面的分析命令。主环境仍用 Python 3.12。

```bash
python3.10 -m venv .scenic
.scenic/bin/python -m pip install -r sc/requirements-scenic.txt
export SCENIC_PYTHON="$PWD/.scenic/bin/python"
```

GRNBoost2 运行 100 次，保留至少 80 次出现的关联，再经 cisTarget 修剪和 AUCell 评分。可用 `export SCENIC_DISABLED=1` 跳过重算，仅整合可用证据。缺排名库时仍会核对已有模块、分支、细胞通讯和伪批量差异。

## 输入与可选资源

输入为非负整数计数。TSV 首列基因、其余列细胞。10x 输入配套的 matrix、features 和 barcodes 文件，支持 gzip。H5AD 优先读取 `layers["counts"]`，其次读取 `X`。细胞表以 UTF-8 制表符分隔，每个条码一行，含 `cell`、`sample`、`donor`、`group`。H5AD 的 obs 已提供相同信息时可省略细胞表。配对样本共用 donor，两个条件各有独立 sample。可添加 `cell_type`、`batch`、`library`、`clinical`，其中 clinical 为每份样本一个数值。

下列文件可在网页选择，也可解压后直接放入 `job/resources/`。请保持物种、基因符号和参考版本一致。

| 用途 | 文件与内容 |
|---|---|
| 原文标记与 CellMarker | `marker_genes.txt` 每行一个基因。已计算的 `cellmarker.tsv` 含 cluster、cell_type、score、species、tissue，可加 disease |
| SingleR | `reference.tsv` 首列基因，其余列为各参考样本的归一化表达。`labels.txt` 每行一个标签，顺序对应样本列 |
| 功能富集 | `go_bp.gmt`、`kegg.gmt` 每行依次为集合名、描述和各基因，以制表符分隔。人类进阶分析可在线获取缺失的库 |
| pySCENIC | `allTFs.txt` 每行一个 TF，`motifs.tbl` 为 cisTarget 注释，至少一份 `*.genes_vs_motifs.rankings.feather` 排名库 |
| 肿瘤队列 inferCNV | `gene_order.tsv` 四列为基因、染色体、起点、终点。`normal_types.txt` 每行一个经核对的正常参考细胞类型 |

SoupX 的未过滤 10x 文件单独放入 `job/soup/`。多个文库按 `job/soup/文库ID/` 分开，目录名对应 library，缺省时对应 sample。修改过条码需在细胞表的 `raw_barcode` 列保留原始值。

## 三套方案的证据范围

三套方案都按供者比较细胞组成和表达。伪批量差异分析要求每个供者、条件、细胞类型至少 20 个细胞，每组至少 3 名供者。配对研究只使用该细胞类型的完整配对。重点细胞类型留空时取两组共有且总数最多的群体。自动注释需结合标记基因复核。

1. **标准差异发现**。查看组成、伪批量差异和重点群体的轨迹与共表达模块。未指定合适的起始细胞时，轨迹仅展示相对位置。
2. **调控机制深挖**。增加分组建网与模块保守性、细胞通讯及可用的分支和调控靶基因交叉证据。调控网络和通讯差异用于提出候选机制。WGCNA 检验按两个方向各做 100 次节点标签置换，模块和随机背景分别最多抽取 100 个基因。示例在 Linux 下使用 `SC_PRESERVATION_CORES=4`，独立运行默认使用一个进程。
3. **临床转化探索**。关联模块与数值性状，核对候选基因的同队列表达。GeneSwitches 需要定向轨迹，inferCNV 需要基因坐标和正常参考。RNA 推断的拷贝数信号与候选标志物仍需独立验证。
