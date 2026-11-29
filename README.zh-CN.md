# Lemmus

[English](README.md) · 简体中文

正式版本由 Git tag 与对应 Release 定义。源码计算位于`core/lemmus/`，下游实现归其`downstream/`子包，顶层`downstream/`只承载Notebook。

Cabernet和Droplet都固定使用 **PG（parsimony-gene）＋物种对应45S竞争参考**。PG拒绝残余多gene歧义，不运行EM，也不将原始分子数取整。支持hg38（人NR_146144.1）与mm10（小鼠NR_046233.2），固定序列及来源见 [45S参考](resources/rrna/README.md)。技术feature `RRNA45S_COMPETITOR` 的计数单独保存在obs/uns；`biological.h5ad`、细胞调用及下游表达不含该feature。它不是生物学单拷贝gene；零技术计数不能证明没有rRNA污染。

下游细胞 QC 仅按 UMI 与 supported 基因数过滤（默认分别 ≥1000、≥300）；MT% 保留为诊断，不删除 MT-RNR1/MT-RNR2 或其他线粒体计数。更新后重新运行下游 QC；旧源码身份下的 QC、参数和聚类／注释不作为当前缓存复用，需要注释时重新 `--analyze`。无需为此重跑原始 reads 定量。

定量先保留原生 MTX 和完整条码/基因轴，独立步骤直接读取原参考注释并原子导出 H5AD；不依赖 Simpleaf 在输出目录复制的 gene map。格式导出不改变分子算法、计数或顺序，空背景条码未定义的 QC 比率保留为 NaN。

本版本采用上述策略；已有其它resolution配置需在Pipeline外明确调整，旧index须用Doctor重建，历史结果不自动重算或覆盖。

Lemmus（原 RNA_DARLIN_Pipeline）是从 Camellia 拆出的独立 RNA + targeted DARLIN workflow，基于 Snakemake。它可以完成：

- RNA：Cabernet 3′ 与 DD-MET3 / DD-MET5 RNA 独立调用和定量（simpleaf 单一 backend）；
- DARLIN：targeted lineage barcode 的 streaming 提取、UMI 级等位基因共识与 directional clone denoising；
- FastQC / MultiQC 项目级 QC 汇总与 RNA/DARLIN cell alignment 审计；
- 下游 QC 可视化、Census 细胞类型注释与跨 Pipeline 整合 QC 表。

普通用户只需要使用两个入口：

```text
core/doctor.sh        安装、构建 reference 并验证 Pipeline
core/run_pipeline.sh  创建项目、检查输入并运行分析
```

Cabernet RNA 路径按标准 TSO-based 3′ UMI scRNA-seq 处理，不再保留 STAR / featureCounts / RNA UMI-tools legacy backend；Git history 负责版本回退。

| 查阅内容 | 文档 |
| --- | --- |
| DARLIN 提取实现与参考 | [参考契约](resources/DARLIN_REFERENCE.md) |

运行包包含源码、Doctor、Notebook 和固定资源。Conda、生成参考、科学结果及日志在安装后生成。



项目运行的临时工作与提交文件统一使用本项目 `05_tmp/`，包括预处理、原生工具 spill、诊断、矩阵写出和发布候选；外部 `TMPDIR` / `SLURM_TMPDIR` 不改选节点盘。临时文件关闭并校验后使用同文件系统原子替换；`05_tmp` 不得为符号链接，输出位于另一挂载时明确失败，不回退复制覆盖。仅清理本次创建的临时项，重试所需的事务备份也保留在 `05_tmp/`，运行或恢复未完成时不要手动清空该目录。

`02_work/` 中有明确下游消费者的阶段产物、`.snakemake/` 恢复状态，以及没有项目上下文的环境/参考安装事务保留各自职责位置。安装事务的临时项必须与安装目标处于同一文件系统，不写入任意分析项目。共享空间和配额仍需足以容纳已有结果、新候选及并发作业；空间检查不等于容量预留。

## 全流程

```text
从 GitHub 下载 Pipeline
  → 准备物种 FASTA + GTF
  → 运行 Doctor（conda 构建 / reference 构建 / 回归测试）
  → 初始化项目（--init-project），在 config 的 pipeline_mode 选择方案
  → 检查 config.yaml；Cabernet 检查 Barcode_Map.csv
  → 将 RNA / DARLIN paired FASTQ 放入 01_raw/
  → 刷新并检查 sample_manifest.tsv
  → dry-run
  → 正式运行
  → 检查 03_results/ 与 QC 输出
  → 下游 Notebook：RNA QC 可视化 + DNA/RNA 整合 QC 表
```

## 1. 从 GitHub 下载 Pipeline

使用正式 tag 获取代码：

```bash
git clone --branch v6.19 --single-branch https://github.com/Felix-owo/Lemmus.git
cd Lemmus
```

开始前需要：

- macOS 或 Linux；Linux/HPC 正式运行需要 Slurm；
- 一个可以从终端调用的 Conda，例如 Miniforge；
- `git` 与 `curl`；
- HPC 上可以使用 `sbatch` 和 `squeue`。

不要跨机器复制已经构建的 `conda/`。reference 按下述标准顺序在本机核验后上传；缺失时由目标机器的 Doctor 从明确的原始输入构建。

### DNA doublet 与 Alopex QC

Droplet DNA doublet 读取 Alopex 对应协议、同代 QC 发布的常染色体 1 Mb 整数 mc/cov。Alopex QC 完成后，再启动本版 Lemmus 的 Droplet Notebook。

Lemmus 检查计数产物与当前 DNA 交付和 CpG 代际的绑定。MethylScrublet 仍按文库运行，DNA 判定保留 DNA-only 细胞。Atlas 环境规格移除该路径已无需的 SnapATAC2、MACS3 和 cykhash 直接依赖。

## 2. 准备标准 reference

RNA reference 由 genome FASTA + GTF 构建。与 Alopex 一样，Pipeline 不自动下载原始 reference。将解压后的标准输入放在 `resources/reference_source/`：`hg38.fa`、`hg38.genes.gtf`（GENCODE v48）、`mm10.fa`、`mm10.genes.gtf`（GENCODE M25）。FASTA/GTF 必须来自同一装配；无参 Doctor 会复用已就绪参考，或从这些输入构建缺失的两套 PG＋45S 参考。也可显式构建单一物种：

```bash
core/doctor.sh reference mm10 --fasta /path/mm10.fa --gtf /path/mm10.gtf
```

构建使用 `simpleaf index`，产出结构固定为：

```text
resources/<species>_reference/pg45s/
├── genome.fa
├── genes/genes.gtf
├── rrna_competitor.fa
└── simpleaf/
    ├── ref/t2g.tsv
    └── index/piscem_idx*
```

构建失败保留本次候选和旧参考；发布失败恢复旧目标。不会清理父目录中的旧索引、Census 或 ontology。

reference readiness 检查 FASTA、GTF、固定45S序列、两列t2g、piscem index和竞争设计标记；不检查、也不构建 STAR index。`simpleaf/ref/t2g.tsv` 固定为两列 transcript→gene map，输出普通 gene×cell 矩阵；不默认使用三列 USA t2g（USA 输出语义不同且 resolution 约束不同）。

项目 config 只通过 `RNA.reference` 选择 species；生产 reference 固定解析为 Pipeline 根目录的 `resources/<species>_reference/pg45s/`，项目配置不能覆盖 `reference_dir`、`simpleaf_reference`、`genome_fasta` 或 `gtf` 路径，`--init-project` 也不会创建项目级 `resources/`。

## 3. 构建并验证 Pipeline

HPC 标准顺序与 Alopex 一致：

1. 在本机校验正确的 reference、索引、固定45S及封存标记，再上传至 HPC 对应路径并核对版本/校验值。只补传缺失或不匹配的组件，保留 PG＋物种45S 的科学约定。
2. 在登录节点提前下载和准备 Conda 等依赖。运行 `bash core/doctor.sh conda` 准备环境及固定白名单，再运行 `bash core/doctor.sh atlas` 准备 Census model、基因映射、当前参数的 balanced reference embedding 和 Cell Ontology；正确资源原样复用。
3. 在**现有 JupyterLab 的 Terminal** 中进入 Pipeline 根目录，运行 `bash core/doctor.sh`。完整 Doctor 与科学调用在 Jupyter 的原 allocation 中执行，不在登录节点运行，不另起独立 Doctor allocation。

已建环境的检查只读核对安装版本、平台和必需程序，不重复导入 Atlas 科学模块或启动R查询版本；创建时仍完整验证，后续参考、自检和DAG检查照常执行。

普通部署只要求更新 Pipeline 后跑通标准 Doctor，不默认追加全仓开发回归或额外 benchmark。HPC 更新保留来源仓库的真实 `.git` 与历史，核对正式 tag、commit、工作树和逐文件 SHA256，先审查保留已有本地修改；不以新建空仓库代替来源历史。代理日志、沙箱和备份统一留在已授权的 `MethylTreeAgent` 工作根。

本机无参 Doctor 准备并检查全部资源。HPC 计算节点无参 Doctor 只读检查预先准备的四环境、白名单与 Census 离线参考，复用或从本地输入构建 PG＋45S，检查 三种协议 × hg38/mm10 六个完整 DAG、跨 Pipeline 身份和当前目录项目参考。缺资源、损坏或参数不匹配均非零退出，不跳过必需检查；配置模板只读，不修改已有项目配置或科学结果。

HPC 计算节点不要求外网。Conda、白名单、模型、Census metadata/embedding 与 ontology 的下载在登录节点完成，计算节点的 Doctor、gene-overlap diagnostic 和正式 scVI 注释均离线读取。当前 Census 2025-11-08 的采样参数与 seed 绑定离线参考；不匹配时回登录节点准备，不在分析中联网重建，也不更换 Census 版本。

分段维护命令如下；环境准备在登录节点，验证在 Jupyter 中执行：

```bash
core/doctor.sh conda          # 准备四个受管环境和两种 RNA 白名单和 DD-MET3 配对表
core/doctor.sh atlas          # 登录节点准备 Census 离线参考和 ontology
core/doctor.sh conda --check  # 只读检查环境和白名单
core/doctor.sh atlas --check  # 计算节点离线核验资源与 SHA256
core/doctor.sh test           # 编译、配置/schema、运行自检与可用的full-DAG dry-run
```

rules 环境至少提供：Python、simpleaf、piscem、alevin-fry、umi_tools（仅 DARLIN 使用）、FastQC、MultiQC、Java。当前生产版本策略以可从 Bioconda 一致安装为优先（simpleaf 0.28 系列、piscem 0.22.1 系列、Lemmus patched alevin-fry 0.18.3（[来源与构建](resources/alevin-fry/README.md)））；版本升级必须同时验证 index-format compatibility 和 doctor smoke。

Doctor 下载 Census model 时使用 atlas 环境自己的 AWS CLI 与 Python，不依赖登录 shell 的 Python。`resources/hg38_reference/census_2025-11-08_scvi/` 保存 `model.pt`、`census_gene_map.npz`、`census_2025-11-08_scvi_reference.npz`；`census_reference.json` 最后提交，绑定采样身份与各文件 size/SHA256。固定模型另核源码 SHA256，下载候选通过后才替换；完整就绪参考原样复用。失效或未封存的派生数组从固定版本官方来源重建，不对旧内容补签；失败不发布新完成标记。当前 seal 使用 schema 2；旧 schema 1 曾允许无官方来源重签，必须在本机或登录节点运行 `bash core/doctor.sh atlas` 实际重建，不能只改 schema 或 hash。计算节点只读拒绝旧格式。

在线准备的 S3 读取沿用本机已有 HTTP(S) 代理设置，并遵守绕过规则；无代理时使用原有默认网络配置。计算节点仍只做离线核验和分析。网络设置不进入科学参考身份，TLS、checksum 与原有传输限时保持。

`core/doctor.sh test` 不依赖Git或开发测试目录：执行Python compile、Shell语法、配置/schema、barcode纠正与整数H5AD写读自检；受管环境和reference存在时还执行两物种×三协议的Snakemake full-DAG dry-run；单独 test 缺依赖可明确跳过，无参 Doctor 要求全部六项通过。自检使用临时合成输入，不能替代原始数据的科学验收。开发回归在源码checkout中单独执行：`PYTHONPATH=core conda/current/rules/bin/python -m unittest discover -s tests -p 'test_*.py'`，下游专用环境另用atlas解释器执行。

`doctor.sh test` 的末步只读核对同级 `../Alopex`（可用 `DNA_PIPELINE_ROOT` 指定实际安装根目录）：Cabernet 比较两个 `resources/Barcode_Map.csv` 的 `(PlateID, Cell_Order)` 字符串投影，并分别核对 Lemmus 的 `RNA_Barcode` 和 Alopex 的 `DNA_Barcode` 非空且唯一（两者是不同的条码域，不互相比值）；使用 CSV 解析，表头去 BOM/外围空白并忽略大小写，拒绝空表、重复身份和损坏行。DD-MET5 比较 Lemmus `resources/droplet/U3CB_methylation.txt.gz` 与 Alopex `resources/droplet_ME5_U3CB_methylation.txt.gz`，两者必须匹配固定 ME5 SHA256。DD-MET3 校验 P3CB 和官方配对表 SHA256，核对所有配对的 DNA 条码位于共享设计中，并报告表内落在 P3CB 之外的 RNA 条码数。默认 Alopex 未安装时告警并标记未验证；显式根目录为空/不存在、已安装 Alopex 缺少孔板表、映射冲突或已有设计文件损坏均失败。Droplet 设计尚未准备时仅该项告警未验证（Lemmus 使用 `doctor.sh calling` 准备）；检查不构建环境、不运行 DNA doctor、不修改两侧资源。

Doctor 的 PASS 与告警未验证应分别核对；跨 Pipeline 检查通过仅证明共享身份资源一致，正式项目仍需通过输入、reference 与 DAG 检查。

## 4. 创建分析项目

Pipeline 安装目录与数据项目目录应分开。在新项目目录执行：

```bash
mkdir -p /path/to/Project
cd /path/to/Project
/path/to/Lemmus/core/run_pipeline.sh --init-project
```

初始化生成 `00_config/config.yaml`、`sample_manifest.tsv`、`Barcode_Map.csv`，以及指向 Pipeline 的 `run_pipeline.sh` 软连接和 `01_raw/` 至 `06_downstream/` 工作目录。同一份[内置配置模板](core/lemmus/config.py) 同时包含 `cabernet:`、`DD-MET3:` 和 `DD-MET5:` 三个子集；顶部 `pipeline_mode` 默认为 `cabernet`，运行前在 config 中选择方案并调整对应子集，参数不会跨模块继承。

- Cabernet：检查 `Barcode_Map.csv`；RNA-only 项目设 `cabernet.DARLIN.enabled: false`。
- DD-MET3：设 `pipeline_mode: DD-MET3`，检查 `DD-MET3.RNA.reference`。运行 `core/doctor.sh calling` 准备 P3CB 白名单和专用配对表。
- DD-MET5 Droplet：设 `pipeline_mode: DD-MET5`，检查 `DD-MET5.RNA.reference`；运行前用 `core/doctor.sh calling` 准备 calling 环境与官方 ME5 白名单。此方案不读取项目中的 `Barcode_Map.csv`。

重复初始化会逐字节保留已有合法配置、manifest 和 barcode map；已有配置非法时在任何项目写入前失败。初始化不接收 `--protocol`，后续命令从项目目录执行。新模板只展示可调项，固定科学策略由程序提供；模块内显式填写固定项会被拒绝，已有配置的调整在 Pipeline 外完成，不自动改写科学结果。

## 5. 同一份 config.yaml 的三个模块

以下示例只列出要在现有初始化模板中修改的字段。三个模块分别选择各自物种，其他可调参数沿用所在模块。

```yaml
pipeline_mode: DD-MET3
cabernet:
  RNA:
    reference: mm10
DD-MET3:
  RNA:
    reference: hg38
DD-MET5:
  RNA:
    reference: hg38
```

上面仅展示结构；可直接使用的完整配置见 [内置配置模板](core/lemmus/config.py)。只调整所选模块内的参数。下文的 `RNA.cores` 等简写均指所选模块中的对应字段，例如 `DD-MET5.RNA.cores`。已有顶层 RNA/DARLIN/QC 的 schema-2 配置保持原有含义；同一文件不能混用顶层参数和模块参数，以免出现覆盖歧义。

### DD-MET3 与 DD-MET5

| `pipeline_mode` | RNA 文库和比对方向 | 定量白名单 | R2 顺序修剪 |
| --- | --- | --- | --- |
| `DD-MET3` | DDV2，3′，`fw` | P3CB，1,474,560 个 ACGT17 | 官方前三种接头 |
| `DD-MET5` | 5′，`rc` | U3CB，829,440 个 AGT17 | 四种接头 |

两者 R1 均为 CB17＋UMI12，R2 为 cDNA。Doctor 按固定版本与 SHA256 准备两份白名单及 DD-MET3 配对表。定量使用当前 RNA 白名单，`RNA.h5ad` 记录协议、方向、白名单身份与独立 emptyDrops 结果。

关联先读取 Alopex 已封存的 `rna_sample`，再在对应文库内匹配。DD-MET5 用相同 CB17，DD-MET3 按官方 `gex_cb,m_cb` 表的 248,832 个一对一配对连接。82,944 个表内 RNA 条码位于 P3CB 白名单之外。配对表仅用于下游；`DNA_RNA_cell_links.csv` 保存两侧实际识别的 `dna_barcode`、`rna_barcode` 和原始细胞 ID，以及单模态、缺映射与缺 QC 状态。整合、doublet 和 SingleCpG 导出都核对配对表 SHA256。[官方 RNA 化学定义](https://github.com/seekgene/SeekSoulMethyl/blob/v2.2.1/dependence/seeksoultools/utils/chemistry.py) · [官方配对表](https://github.com/seekgene/SeekSoulMethyl/blob/v2.2.1/nf/bin/barcodes/DD-M_bUCB3_whitelist.csv)

若下载的 DD 资源 SHA256 校验失败，将提示的文件移出 `resources/droplet/`，执行 `bash core/doctor.sh calling` 重新获取，再以 `bash core/doctor.sh calling --check` 核对。恢复后从当前 RNA 和 DNA 结果重新整合。

刷新 manifest 会把所选 DD 协议写入各文库的 `protocol` 列。已有清单显式声明不同协议时，请核对原始文库，再修正配置或该行后重跑。

旧的 `pipeline_mode: droplet` 和 `droplet:` 模块需要按当前模板改为 `DD-MET5`，并保留 `DD-MET3:` 模块。重新运行产生带有协议身份的结果，再运行下游关联。

### DD-MET5 Droplet 配置

完整模板的 `DD-MET5:` 模块：[内置配置模板](core/lemmus/config.py)。R1 为 CB17+UMI12，R2 为 cDNA；不使用孔板映射。主要参数如下，其余工作目录和调度字段由模板提供：

```yaml
pipeline_mode: DD-MET5
DD-MET5:
  RNA:
    reference: hg38
    cores: 16
    mem_mb: 49152
    runtime: 720
```

| 配置 | Droplet 含义 |
| --- | --- |
| `RNA.reference` | 按真实物种填写；模板为 `hg38`，reference 固定来自 Pipeline `resources/<species>_reference/pg45s/`。 |
| `RNA.cores` | local 总 CPU 预算，至少 2，模板 16。 |
| `RNA.quant_threads` | 可选定量线程预算，缺省等于 cores，范围 `2..cores`。 |
| `RNA.mem_mb` / `RNA.runtime` | 定量资源，模板为 49152 MiB / 720 分钟。macOS Droplet 的 `RNA.mem_mb` 也约束本机并发，须至少为 8192 以满足固定预处理申请。 |

DD-MET5 固定保留背景（min_reads=1）、使用 rc 方向与 PG 分子解析，并禁用 DARLIN 和可选 read-fate 全表。这些是内部策略，不是配置项；`DD-MET5:` 只接受可调 RNA 字段，不包含 `barcode_map`、`DARLIN` 或 `QC`。三个协议模块均不接受模块内的 `RNA.resolution`，PG 固定由程序提供。

### Cabernet 配置

完整模板的 `cabernet:` 模块：[内置配置模板](core/lemmus/config.py)。R1 为 cDNA，R2 为 CB8/10+UMI8；运行前检查 `00_config/Barcode_Map.csv`。主要参数如下：

```yaml
pipeline_mode: cabernet
cabernet:
  barcode_map: 00_config/Barcode_Map.csv
  RNA:
    reference: mm10
    cores: 16
    mem_mb: 16384
    runtime: 720
    min_reads: 10
    expected_orientation: both
  DARLIN:
    enabled: true
```

| 配置 | Cabernet 含义 |
| --- | --- |
| `RNA.reference` | 按真实物种填写；模板为 `mm10`，reference 固定来自 Pipeline `resources/<species>_reference/pg45s/`。 |
| `barcode_map` | canonical whitelist 与 PlateID 映射来源，模板为 `00_config/Barcode_Map.csv`。 |
| `RNA.cores` | local 总 CPU 预算，至少 2，模板 16，不被 Slurm controller 的 local core 设置截断。 |
| `RNA.quant_threads` | 可选定量线程预算，缺省等于 cores，范围 `2..cores`；显式调低可留出并发 DARLIN 所需的核。 |
| `RNA.mem_mb` / `RNA.runtime` | 定量资源，模板为 16384 MiB / 720 分钟。 |
| `RNA.min_reads` | canonical whitelist 的原生 permit-list read 门槛，默认 10。 |
| `RNA.expected_orientation` | 接受 `fw` / `rc` / `both`，默认 `both`；改成 rc 不会改变 Cabernet 读端结构。 |
| `DARLIN.enabled` | 默认 true；没有 targeted DARLIN 文库时设 false。 |

DARLIN 提取参数（`DARLIN.extraction.chunk_size` 等）的默认值集中定义在 `lemmus.config.DEFAULT_EXTRACTION`，由 Snakefile 导入使用；`cabernet:` 模块列出常用项，一般项目无需调整。

整份配置使用 `schema_version: 2`，不允许项目级 `reference_dir`、`simpleaf_reference`、`genome_fasta` 或 `gtf` 覆盖。FASTQ 导入后刷新并检查 `00_config/sample_manifest.tsv`。

### 项目契约

生产 Pipeline 只接受当前 schema 的配置与 manifest，不在运行时自动迁移旧 schema、旧列名或旧路径。旧项目应先在项目外完成显式升级，再进入生产运行。

### Barcode_Map.csv

表头列名须非空、唯一且不带边缘空白，每行字段数与表头相同；`RNA_Barcode`、`PlateID`、`Cell_Order`各自唯一。项目manifest采用相同结构检查，空字段须显式留出分隔符；合法`NA`、前导零、引号字段与附加metadata列保留。whitelist导出禁止覆盖源Barcode_Map或压缩design。

Cabernet 的 `Barcode_Map.csv` 是 canonical cell-barcode whitelist 与 PlateID 映射来源：

- Lemmus 必需列为 `RNA_Barcode`、`PlateID`、`Cell_Order`；Alopex 的 DNA 条码独立保存，不要求本表包含 `DNA_Barcode`；
- RNA Cell Barcode 长度由该表自动推断，只允许 8 bp 或 10 bp；UMI 固定 8 bp；
- barcode 只能包含 `A/C/G/T`；
- 同长度 barcode 的最小两两 Hamming distance 必须 > 2，否则加载即拒绝（保证 unique Hamming-1 纠错无歧义）；
- `PlateID` 和 `Cell_Order` 必须唯一。

对应 simpleaf custom geometry 由 Pipeline 自动生成，不在规则里维护第二套 barcode 定义：

```text
8-bp CB : 1{r:}2{b[8]u[8]x:}
10-bp CB: 1{r:}2{b[10]u[8]x:}
```

## 6. 准备 raw FASTQ 和 sample manifest

将 paired FASTQ 放入项目的 `01_raw/`：

```text
01_raw/RNA/<sample>_R1.fastq.gz      01_raw/RNA/<sample>_R2.fastq.gz
01_raw/DARLIN/<sample>_R1.fastq.gz   01_raw/DARLIN/<sample>_R2.fastq.gz
```

RNA 和 DARLIN 均递归扫描子目录，支持 `<sample>_1.fq.gz` / `<sample>_2.fq.gz`、`<sample>_R1[_001].fastq.gz` / R2、`<sample>_L001_R1_001.fastq.gz` / R2 和 `<sample>.R1.raw.fastq.gz` / R2；扩展名均可为 `.fq.gz` 或 `.fastq.gz`。无需重命名供应商文件；移除上述读端后缀后得到原始文库名。每个文库必须恰好一对文件，缺 mate、重复读端（包括多个 lane）或不支持的 FASTQ 名称均报错。

`--refresh-manifest` 使用已有配置的 RNA／DARLIN 输入目录及 manifest 路径，保留项目样本名、额外 metadata 列和原列顺序。配置非法或刷新期间 config／manifest 被改动时拒绝提交，保留现有文件；恢复一致输入后重试。路径支持相对项目根、绝对路径和 `~`，默认目录中的旧数据不会混入已选来源。

Cabernet 文库为 R1 = cDNA、R2 = Cell Barcode + UMI；两种 DD 文库均为 R1 = CB17 + UMI12、R2 = 表达序列。

导入 FASTQ 后运行：

```bash
/path/to/Lemmus/core/run_pipeline.sh --refresh-manifest
/path/to/Lemmus/core/run_pipeline.sh --dry-run
```

`--refresh-manifest` 根据 `01_raw/` 更新 `00_config/sample_manifest.tsv`；`--dry-run` 检查配置、FASTQ、当前协议的白名单、reference 和待执行任务，不会正式分析数据。

## 7. 运行 Pipeline

macOS 和 Linux/HPC 使用相同的用户命令：

```bash
/path/to/Lemmus/core/run_pipeline.sh --dry-run
/path/to/Lemmus/core/run_pipeline.sh
```

- macOS 自动在本机以 local executor 运行，总计算宽度直接来自 `RNA.cores`；
- Linux/HPC 使用 Snakemake Slurm executor 调度 rule 作业；`slurm.local_cores` 只用于 Slurm controller；
- 运行失败后修正问题重新执行同一命令即可；`02_work/` 与 `.snakemake/` 保留并用于增量恢复，由 Snakemake 根据当前输入、参数、代码和输出状态决定最小重算集合。

RNA 生产链只有一个 backend：

```text
raw R1/R2
   │
   ├─ FastQC（原始 reads QC）
   │
   └─ simpleaf quant
        ├─ piscem map-sc
        ├─ canonical whitelist
        ├─ unique + Hamming-1 cell-barcode correction
        ├─ alevin-fry collate / molecule resolution
        └─ PG AnnData → 分离45S技术计数 → biological.h5ad → RNA.h5ad
```

不再执行 RNA 的 `umi_tools extract → Python trim → Cutadapt → STAR → featureCounts → samtools → umi_tools count` 多阶段链。RNA barcode correction 使用 alevin-fry 的 deterministic `unique + hamming-1` policy；孔板路线负责 Barcode Map 的长度和 Hamming ambiguity 审计；Droplet 核验固定设计白名单的哈希与唯一性，不做全表两两距离检查。两者均不维护第二套 correction table。

DARLIN targeted library 保持独立处理：按 sample 对 paired FASTQ 单次 streaming 解析，以 `DARLIN.extraction.chunk_size`（默认 100,000 reads）分块同时评估全部配置的 templates，不为每个 template 重复读取 FASTQ。流式内存有界（read-ID inventory 流、8 字节重复检测哈希、sidecar 按 read ordinal 对接），常驻内存只随分子多样性而非 read 总数增长。提取 rule 前置 `assert-fastq` 门禁，损坏/截断的 FASTQ 秒级失败。primer-variant 决策（`use_short_3prime`）每 sample/template 只做一次并在后续 chunk 不一致时 fail closed。Cell barcode 与 RNA 路径统一：exact match 优先，其后仅允许 unique Hamming-1 rescue，多个 whitelist 邻居的 barcode fail-closed。**UMI 级等位基因共识**在 read cutoff 之前把同一 cell+UMI 的近同源序列变体合并到同一分子（read 支持相加）并同步重映射 read-level 证据；Clone-sequence directional clustering 使用 `umi_tools.UMIClusterer`，但严格限定在单个 biological cell 内。`umi_tools` 依赖仅用于 DARLIN，不参与 RNA quantification。

DARLIN 来源角色由当前 manifest 显式确定，项目名含 `__RNA` 不代表 RNA rescue。barcode 表和 metrics 必须带当前 `manifest_source_roles_v1` 来源契约；缺少该契约的旧结果须通过正常 Pipeline 重跑提取、merge 和 clone producer。DAG 参数触发重算，不手工补列或改签旧表。canonical 细胞只按项目 `sample_id` 与 Barcode Map 解析，保留 `NA`／前导零身份。

DARLIN 持久表拒绝重复／空白表头、行宽错误及非法 reads／UMIs；不自动改列名、补零或截断小数。遇到此类错误须检查真实输入并重跑对应 producer，不手工修饰计数以通过验收。

## 8. 数据产出与完成确认

下列布局以默认 `paths.results_root: 03_results` 为例；RNA、DARLIN 与生产 QC 实际使用配置选定的结果根。相对路径以项目根解析，支持绝对和 `~` 路径，不读取默认目录的残留结果，也不自动搬迁旧数据。下游输出仍固定为项目 `06_downstream/`。

Cabernet 的主要结果位于下表。Droplet 的正式矩阵同样为 `03_results/count/<sample_id>/RNA.h5ad`，原始定量和 mapping 指标位于 `02_work/rna_core/droplet_quant/<sample_id>/`，不产生 DARLIN 输出：

```text
03_results/
├── count/<sample_id>/
│   ├── RNA.h5ad                      正式项目级 RNA 矩阵
│   ├── af_quant/alevin/biological.h5ad  持久生物gene矩阵（45S技术计数在obs）
│   ├── af_quant/quant.json
│   └── af_map/map_info.json
├── DARLIN/DARLIN_clone_id/DARLIN_Clone_ID.csv   DARLIN 最终 clone table
└── QC_Results/
    ├── multiqc_report.html
    ├── multiqc_data/
    └── rna_darlin_cell_alignment.tsv            RNA/DARLIN 细胞对齐审计
```

Cabernet 的 `RNA.h5ad.obs_names` 固定为 `<sample_id>_<PlateID>`；Droplet 固定为 `<sample_id>_<barcode>`，并保留 `RNA_Barcode`、`PlateID`、`Cell_Order`、`sample_id`、`rna_sample` 元数据；`library` 固定等于 manifest 中的 `sample_id`，用于下游分组和图例，`rna_sample` 仅保存原始 FASTQ/library 名称。输出 barcode 不在对应协议的 whitelist 时 Pipeline fail closed。Cabernet 另须拒绝两个 barcode 映射到同一 `<sample_id>_<PlateID>`，其 `RNA.h5ad.uns` 与 `DARLIN_Clone_ID.csv` 携带 `barcode_map_sha256`；Droplet 在 `RNA.h5ad.uns` 保留固定设计白名单身份及独立调用证据。

`parsimony-gene` 输出原生整数分子数，不做多gene EM或手动取整。`n_genes_supported`（至少1分子）是正式RNA QC主复杂度指标；positive/fractional/subunit审计字段保留其数值定义，正常PG输出的fractional/subunit应为0。技术45S计数不会进入表达分母。`quants.h5ad` 仅作为投影输入的临时工件，成功写出 `biological.h5ad` 后由Snakemake回收；后者保留全部背景barcode供独立calling和恢复。

calling和finalize只接收prepared PG整数生物矩阵，未调用的背景细胞也须合法。calling QC绑定背景H5AD与调用表的SHA256；来源不符或处理期间输入变化时拒绝发布。常规launcher会按更新的固定calling契约重算对应calling/finalize；单独调用finalize遇到identity错误时须先重跑calling生产者，不手工补哈希或为旧EM矩阵改标签。显式存储的零不计作检出基因，输入矩阵不改写。

MultiQC 汇总五类证据：FastQC 由 MultiQC 原生模块解析；`RNA.h5ad` 生成 RNA expression summary；simpleaf 的 `map_info.json` / `quant.json` 以保留原始 JSON key path 的 custom-content table 展示；启用 DARLIN 时加入最终 clone table 的 DARLIN QC section、barcode correction 指标（exact / Hamming-1 corrected / ambiguous / unmatched reads 与 correction fraction）和 RNA/DARLIN cell alignment 审计。

Cabernet 可选的 `QC.read_fate.enabled` 默认关闭；启用后在所选结果根 `QC_Results/` 写逐 read TSV、summary 与 checksum。RNA_ASSIGNED 只表示 exact whitelist gate，不表示 gene/UMI 定量成功。采集和合并会在初读前及候选写完后核输入身份，变化时保旧失败；来源一致后重跑，不手工补签 checksum。表头、行宽或引号损坏须先处理来源，不能依赖自动补字段。 ledger/evidence/sidecar 的 canonical read_id 必须与 raw inventory 逐字匹配，不再执行 header/mate 规整，以免把真实 `read/1` 改成 `read`。Droplet 固定禁用该全表。

下游合并必须保留 `RNA.h5ad.var` 中的 `gene_id` 与 `gene_symbol`：版本化 Ensembl ID 作为稳定索引，MT/IG QC 和 marker 解释使用 `gene_symbol`。主注释 H5AD 通过项目 `05_tmp/` 中同文件系统的临时文件原子发布，写入失败不会破坏旧结果。

最终必需的非空文件（默认结果根示例）：

```text
03_results/QC_Results/multiqc_report.html
03_results/count/<sample_id>/RNA.h5ad
```

启用 DARLIN 时，另须生成 `03_results/DARLIN/DARLIN_clone_id/DARLIN_Clone_ID.csv`。禁用 DARLIN 后，下游不消费或绑定该路径的残留 clone 表；重新启用后重新核对当前输入。输入在 merge／clone 计算或候选写入期间发生变化时拒绝提交，恢复一致输入后重跑，不手工更新 checksum。

## 下游分析

下游 Processor 负责计算，Notebook 负责调参与可视化。使用 Doctor 管理的 `conda/current/atlas` 环境，输入为配置结果根下的 finalized `count/<sample_id>/RNA.h5ad`（默认 `03_results`）；Notebook 由项目 `00_config/config.yaml` 定位，不要求默认 count 目录存在。显式项目路径失效、最近配置非普通文件或不可读取时失败，不转读祖先项目。细胞身份已在 finalize 阶段生成，Notebook 不重复重命名。

### QC 与完整注释

下游先完整验证项目配置，包括未选模块，再选择协议和实际路径；非法类型、固定字段、未知键或缺失必填项直接失败，不补字段或改写配置。QC-only与`--analyze`使用同一读取链。

QC-only复用会核对QC表、Droplet全细胞metrics及完整分析注释H5AD的完成哈希。产物被替换或缺失时重算QC、撤下失效注释；原始输入未变时保留已用QC阈值。需要聚类/注释时再执行`--analyze`。

human 注释另绑定 Census model、gene map、embedding、seal 和 ontology 的 SHA256。参考更新或缺失时，QC-only 撤下旧注释并保留可复用 QC 和阈值；无需准备模型才能运行普通 QC。需要新注释时先在登录节点准备参考，再执行 `--analyze`。完整分析在输出提交前复核参考未变，来源同时保存在分析摘要及 H5AD。

下游同时核对实际 barcode／孔位／顺序、精确 cell ID 和 library，DARLIN 关联还须匹配当前 Barcode Map 的 SHA 与记录数；细胞名集合相同也不能批准旧 map 来源。manifest／map／results_root 使用现有配置选定的路径，默认目录中的残留文件不参与下游身份。QC 缓存绑定实际选择的 RNA 和启用的 clone 表，所选输入变化时重建，不能因细胞名或总计数相同而沿用旧 QC。 `06_downstream/sample_manifest.tsv` 也只复制该实际清单的原字节，保留额外 metadata 与格式；默认清单缺席或残留不影响所选来源。来源不符时重跑实际 producer，不手工改签旧表。

下游读取`RNA.h5ad`时逐文库核对原始PG整数计数和gene_id轴身份；完整gene集合不一致、分数或非有限值须返回当前producer重算，不自动补零、取整或迁移旧结果。RNA Scrublet在首个文库拟合前校验所有输入。

```bash
PIPELINE=/path/to/Lemmus
# 生成 RNA/DARLIN 每细胞 QC 表
PYTHONPATH="$PIPELINE/core" "$PIPELINE/conda/current/atlas/bin/python" \
  -m lemmus.downstream.qc --project-dir /path/to/MyProject

# 完整分析：QC、聚类、marker 与物种分支注释
PYTHONPATH="$PIPELINE/core" "$PIPELINE/conda/current/atlas/bin/python" \
  -m lemmus.downstream.qc --project-dir /path/to/MyProject --analyze
```

需要 DNAme 整合时，在命令中加入 `--dna-project-root /path/to/DNA_project`。完整注释也可运行 [RNA_QC_Visualization.ipynb](downstream/RNA_QC_Visualization.ipynb)，通过 `QC_THRESHOLDS` / `ANALYSIS_OVERRIDES` 配置 Processor。第一个结果是文库 QC 前后对照。

Apple Silicon 的 Atlas 由 Conda 统一提供 PyTorch 和 scikit-learn 的 OpenMP 库。若提示运行库冲突，运行 `bash core/doctor.sh conda` 重建受管环境，再重启 Notebook 内核。

QC 与完整分析只写所选项目的 `06_downstream/`；CLI 和 Python API 均不接受另选输出根。切换项目须选择其 `--project-dir`，不能借用另一项目的下游目录。历史目录不自动搬迁或清理。

升级 Pipeline 源码后重启 Notebook 内核。相同路径中的旧模块也不能继续计算并记录新源码身份；单独 reload 包根不能替代重启。命令行每次使用新进程，无需这项手工操作。 若报告 `bytecode differs from scientific source`，仅移除错误指出的过期 `.pyc`，再重启内核或启动新进程；只重启进程不能消除仍被 Python 认作有效的旧缓存。

| 输出（`06_downstream/`） | 使用边界 |
| --- | --- |
| `RNA_QC_Information.csv` | 固定13列；`CloneID` 为 RNA library 身份，未运行分析或未通过 QC 时注释列为空 |
| `RNA_pre_qc_by_library.csv` / `RNA_post_qc_by_library.csv` | 过滤前后的文库细胞数、UMI、检出基因数、UMI/Gene、Reads/Cell、Reads/UMI、比对率、Top50 与 MT% |
| `RNA_cell_qc_metrics.csv` | 全细胞 QC 与 `qc_pass`，供展示过滤前分布与阈值 |
| 注释 H5AD | mouse 为 `RNA_mouse_marker_annotated.h5ad`，human 为 `RNA_Census_consensus_annotated.h5ad`；保留全细胞 raw counts，聚类/注释/embedding 只填 QC 通过细胞，被滤细胞注释为空、embedding 为 NaN |
| marker / 审计 CSV | 支持注释解释与检查；完整 DARLIN 证据仍在 `03_results/DARLIN/DARLIN_clone_id/DARLIN_Clone_ID.csv` |
| `analysis_summary.json` | 实际参数、seed、依赖版本与输入哈希 |

human 使用 Census scVI consensus；小鼠使用 deterministic marker-program 注释，低支持保留 `Uncertain` / `Unresolved`。正式 broad 标签为 `cell_type_final`；样品名与来源用于审计，不作为注释先验。

小鼠 marker-program 从原始 counts 层判断 ≥1 UMI 检出，避免细胞总分子数改变归一化后的检出门槛。更新后重新 `--analyze` 生成小鼠注释，无需为该修复重跑 reads 定量。

Droplet QC-only CLI 支持 `--min-genes-per-cell`、`--min-counts-per-cell`。MT% 仅保留为诊断指标，不参与剔除；线粒体基因及原始计数保留。阈值只更新下游 `qc_pass`，不修改分子计数矩阵或重新调用细胞；未传参数时沿用已保存的 QC 设置。已有聚类/注释结果时，修改阈值会撤销失效注释及其完成标记；需要注释时再用 `--analyze` 在原位置重建。

### Droplet QC 与 doublet Notebook

打开 [RNA_Droplet_QC_Visualization.ipynb](downstream/RNA_Droplet_QC_Visualization.ipynb)，填写 `RNA_PROJECT_ROOT`、`DNA_PROJECT_ROOT`。RNA 须已有 finalized RNA.h5ad，DNA 须已有当前 complete delivery、同代 QC 与所需矩阵。

| 操作 | 行为 |
| --- | --- |
| RNA doublet | 逐文库运行 Scrublet，Notebook 的 `DOUBLET_THRESHOLD_SCALE` 默认0.5；整合 QC 并生成 RNA singlet AnnData，不运行聚类、Census、marker 或注释 |
| DNA doublet | `DNA_DOUBLET_THRESHOLD_SCALE` 默认0.5，读取 Alopex 同代的常染色体 1 Mb 整数 mc/cov 独立分析全部 DNA；只添加判定，不改变 RNA singlet 筛选 |
| 调整倍率 | 实际阈值为自动阈值×倍率，严格大于才判阳性；减小倍率会增加剔除，也可能误标正常细胞。失败或低信息不当作 singlet |
| 最后一格 | 导出全部 DNA 的 SingleCpG 副本，保留原矩阵/身份/注释，加入 DNA20、`RNA_` 前缀 RNA13 和独立/联合 doublet 判定；DNA-only 的 RNA QC 留空 |

整合结果位于 `06_downstream/droplet_integration/`，DNA 判定写入其 `dna_doublet/`。导出含 DNA doublet 判定的 SingleCpG 写入该子目录，单独导出 RNA QC 注释的 SingleCpG 则写入整合目录。summary 最后提交；DNA 判定 CSV 写完后会再次复验全部来源和 DNA 完成身份，变化则拒绝完成，来源一致后重跑。调整输入或参数后覆盖固定位置的对应结果。续跑 DNA doublet/SingleCpG 导出前会复核当前 sealed 文库关联，失配时须重新整合。复现 RNA Scrublet 分数还需要相同的输入条码行序、随机种子与阈值。

### DNA/RNA 文库关联

在 DNA manifest 的可选 `rna_sample` 填 RNA_DARLIN **原始 RNA basename**。例如 DNA `sample_id=DNA_alias, rna_sample=RAW_RNA`，RNA `sample_id=RNA_alias, rna_sample=RAW_RNA`；两侧项目样本名可独立命名。RNA manifest 的 `sample_id` 必须与已完成 RNA.h5ad 一致，只修改 manifest 不能重命名结果。

| 协议 | 连接方式 |
| --- | --- |
| Cabernet / TAPS | sealed RNA raw → RNA canonical sample_id，再按 PlateID 一对一对齐；两侧参与 QC 的细胞集合须一致，身份/条码/Cell_Order 或列名冲突失败 |
| SRD | DNA `rna_sample` 是本地 RNA tube，不用于外部桥接；按共享项目样本名与 PlateID 连接 |
| Droplet | 通过 sealed `rna_sample` 连接文库，DD-MET5 匹配相同 CB17，DD-MET3 使用官方配对表；留空保持未关联，双方独有细胞保留在 `DNA_RNA_cell_links.csv`，不补零表达 |

关联只读当前 complete DNA 的 sealed manifest 和同代 QC，不读取可变 config 或按 mtime 挑目录。修改关联后须重新发布 DNA、生成同代 downstream QC，再重跑 RNA 整合。`Integrated_QC_Information.csv` 保留 RNA 身份与实际映射溯源；RNA13/DNA20 的独立 QC schema 不变。

## 常见问题

- Doctor 报 reference 缺失：确认 FASTA/GTF 路径后重新运行 `core/doctor.sh reference <species> --fasta ... --gtf ...`。
- 找不到 paired FASTQ：确认 RNA / DARLIN FASTQ 分别位于 `01_raw/RNA/` 与 `01_raw/DARLIN/`，且每个 R1 都有对应 R2。
- 配置校验失败：根据错误修改 `00_config/config.yaml`；不要添加模板中不存在的字段（尤其不得添加 reference 路径覆盖）。
- Cabernet Barcode_Map 校验失败：检查 barcode 长度（8/10 bp）、字符集与最小 Hamming distance > 2。
- `assert-fastq` 失败：DARLIN FASTQ 损坏或截断，替换文件后重跑。
- 分析失败：先查看 `04_logs/` 中对应 rule 的日志，修正问题后重新运行 `core/run_pipeline.sh`。

## 验证

```bash
core/doctor.sh test
```

会执行内存语法检查、Shell syntax、配置/schema 和安装运行自检，不运行开发全仓或性能回归；受管环境存在时还会执行 Snakemake full-DAG dry-run。

## DD-MET3 与 DD-MET5 RNA 快速配置

依次完成[初始化项目并选择 Droplet](#4-创建分析项目)、[按建库试剂选择协议](#dd-met3-与-dd-met5)、[导入 FASTQ](#6-准备-raw-fastq-和-sample-manifest)及 dry-run，再正式运行。RNA 独立 calling 与定量完成后，按[下游关联步骤](#dnarna-文库关联)准备 DNA sealed 关联和同代 QC，运行 CLI 或专用 Notebook。

## v6 原生定量与预处理

Cabernet/Droplet 使用固定 gene EC 顺序的原生定量器；旧原生结果须从定量生产者重跑。升级后先在登录节点运行 `bash core/doctor.sh conda`，按工件 SHA256 独立安装原生程序，由 Simpleaf 显式绑定该不可变路径；保留已有 Conda 和在途作业环境；计算节点只读验证契约，不构建依赖。

Droplet 预处理采用有界多进程与原生 Cutadapt，固定申请16 CPU／8 GiB，保持配对、序列、质量、条码/UMI、输入顺序和科学QC。其资源预算独立于定量阶段。
