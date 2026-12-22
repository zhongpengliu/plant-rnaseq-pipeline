# v28 单节点与 Slurm 多节点运行指南

同一个项目只启动一次 `run.sh`。默认 `local` 在当前节点内并行。选择 `slurm` 后，一个 Snakemake 主控管理整个项目，在同一次 Slurm 资源分配内将就绪的任务送往不同节点。两种方式使用同一套规则、样本表和分析参数。

## 1. 准备

按 [安装与项目设置](../README.zh-CN.md) 在共享目录安装本版、从模板创建项目，填写配置、样本表和比较表。提交节点要能运行 Pixi 和 `sbatch`。计算节点需要 `srun`、`scontrol`、Bash 和相同的 Linux x86_64 工具环境。测试用的 Slurm 为 22.05.8，集群需支持 `srun --exact` 和同一作业内的并发作业步。安装步骤无需额外下载 Snakemake Slurm 插件，本版自带 `plant-slurm` 执行器，并通过 `pixi.lock` 锁定 Snakemake 9.25.1。

- 所有节点要能在相同绝对路径读取源码、Pixi 程序及各环境、参考、样本和数据库，并可读写同一个项目目录。在有计算任务时，主控先让每个节点检查项目写权限、工具路径、临时目录及本次运行要读取的输入文件。检查涵盖待执行规则已声明且无需在本次生成的输入，只核实可读性，不逐个比对大文件的内容。
- 若计算节点不加载登录环境，可在提交前用 `export PIXI_BIN=/shared/bin/pixi` 明确指定实际路径。使用相同的分区、账户和文件访问权限。
- `resources.tmp_dir` 和 `eggnog7.scratch_dir` 可以指向每台机器上同名的本地高速盘。给每个用户单独的可写目录。eggNOG 7 会在实际执行节点核对复制数据库需要的临时空间。
- 计算节点无法联网时，事先准备好软件、数据库和 KEGG 底图缓存。独立的 `--pathway-pub-only` 不进入 Snakemake，可另用 [离线绘图模板](../templates/submit_pathway_pub.slurm)。

## 2. 从登录节点一次提交

在本版源码根目录运行。下面以两台各有 64 个可分配 CPU、256 GiB 内存的节点为例。改成集群允许的资源。未指定分区时采用集群默认值。

```bash
CFG=/shared/project/config.yaml

# 只生成计划。核对 sbatch 资源、样本、设计、任务数量和单任务内存。
bash run.sh --config "$CFG" --core-only --slurm \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --dry-run

# 去掉 --dry-run 正式提交一次
bash run.sh --config "$CFG" --core-only --slurm \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256
```

`--core-only` 覆盖双端读段至 MultiQC、定量和差异分析。完整运行按 `annotation_mode` 和各模块开关执行，预检和提交时都去掉 `--core-only`。复用已有结果做局部分析时，替换成一个对应的 [模块参数](../MODULE_INTERFACE.md)。

直接提交默认在 `sbatch` 接受作业后返回，终端显示作业 ID。加 `--wait` 后控制终端等待作业结束并取得退出状态。`--dry-run` 无需 Slurm 命令，仍会检查输入和设计，可能写入 `.snakemake`，不申请资源、不运行计算任务、不生成正式运行记录。正式提交后请保持项目和输入不变。启动时若发现配置文件在排队期间发生变化，作业会停止。

## 3. 把常用资源写入 config.yaml

在项目现有配置里修改以下字段，保留其他模块和 `resources` 段。命令行优先。只有 `executor: slurm` 或显式 `--slurm` 会启用集群。`--executor slurm` 和 `--executor local` 也可使用。

```yaml
executor: slurm
slurm:
  nodes: 2
  cpus_per_node: 64
  memory_gb_per_node: 256
  memory_mode: explicit
  time: "24:00:00"
  partition: null
  account: null
  qos: null
  retries: 0
```

| 配置 | 命令行 | 作用 |
|---|---|---|
| `slurm.nodes` | `--nodes` | 一次申请的同规格节点数，可设为 1 |
| `slurm.cpus_per_node` | `--cpus-per-node` 或 `--cores-per-node` | 每节点的 Slurm CPU 数，实际对应物理核或硬件线程由集群配置决定 |
| `slurm.memory_gb_per_node` | `--memory-gb-per-node` | 每节点 GiB，乘 1024 后按整数 MiB 核算 |
| `slurm.memory_mode` | `--memory-mode` | `explicit` 显式申请，`internal` 采用站点默认配额 |
| `slurm.time` | `--time` | 时间上限，YAML 时间用引号，null 沿用集群默认值 |
| `slurm.partition`、`account`、`qos` | `--partition`、`--account`、`--qos` | 按站点要求填写，null 省略对应选项 |
| `slurm.retries` | `--retries` | 失败任务在本次分配内额外重试的次数，默认 0。超过时限、作业取消或节点故障导致整份分配结束后需重新提交 |

例如，使用上述配置时，`bash run.sh --config "$CFG" --core-only --wait` 会申请两台节点。临时改为四台可加 `--nodes 4`。单节点运行也可直接覆盖配置。

```bash
# 在已经获得资源的机器上运行，完全不调用 Slurm 命令
bash run.sh --config "$CFG" --core-only --local --cores 64 --memory-gb 256
```

`--cores` 和 `--memory-gb` 是 local 模式的总预算，对应 `resources.cores` 与 `resources.total_memory_gb`。多节点模式使用每节点参数。在 Slurm 分配中启用 `--local` 仍然只会使用当前节点。

### 集群自动分配内存时

若站点禁止传入显式内存申请，请用 `--memory-mode internal` 或替换配置中的 `memory_mode`。下例把每节点计算任务总预算限制为 200 GiB，实际站点配额须至少达到这个值。每条规则的 `*_memory_mb` 仍用于并发核算。先试 `--dry-run`，正式运行时去掉该选项。

```bash
bash run.sh --config "$CFG" --core-only --slurm --nodes 2 --cpus-per-node 64 \
  --memory-mode internal --memory-gb-per-node 200 --dry-run
```

这种模式下，提交、共享路径检查和计算步骤均省略内存申请参数。流程核对 Slurm 分配信息与可见的 cgroup 上限。配额未知或不足时停止。内部预算控制同时调度的任务，并不会在操作系统中设置新的硬限制。预检不能代替获得资源后对实际配额的核实。手动提交可用 [自动配额模板](../templates/submit_internal.slurm)。

## 4. 已有 sbatch 或 salloc 分配

若站点要求先写提交脚本，可复制 [单节点模板](../templates/submit_run.slurm) 或 [多节点模板](../templates/submit_multinode.slurm)，修改 `#SBATCH` 参数、项目目录和源码目录，再执行 `sbatch submit_multinode.slurm`。模板从环境读取节点数、每任务 CPU 和每节点内存。多节点模板采用每节点一个分配任务，配合 `--cpus-per-task` 申请整台节点所需 CPU。

- 已进入 `sbatch` 脚本或 `salloc` 控制 shell 时，执行同一条 `bash run.sh ... --slurm` 命令会复用当前作业。节点数要与分配一致，每台机器实际 CPU 和内存需达到配置的预算，按站点规定选择显式或内部内存模式。分区、账户、QOS 和时限在申请时决定。
- **只启动一个主控。** 避免使用 `srun -n 2 bash run.sh ...`，也不要在同一工作目录重复提交。多进程主控可能争用同一项目锁。若原作业失败，确认它已退出后再用原命令续跑。
- `--wait` 只影响新提交的 `sbatch`。已有分配内部会等待 Snakemake 运行完成。

## 5. 资源怎么算

Snakemake 看到所有节点的总线程和总内存，单个线程并行程序最多使用一台节点的 CPU。执行器将每项任务的线程与内存在同一节点上同时预留，找不到能容纳该任务的单台机器时等待其他任务释放资源。执行时使用 `srun --exact --exclusive --nodes=1 --ntasks=1`，指定目标节点和线程，显式模式还会指定内存。只有满足输入依赖的任务才会运行。

以模板中单样本比对与排序合计 16 线程、65536 MiB（64 GiB）为例。若没有其他任务占用预算，估算并发上限如下。

| 节点数 | 每节点 CPU | 每节点内存 | 每节点可并发样本 | 全部节点可并发样本 |
|---:|---:|---:|---:|---:|
| 1 | 64 | 256 GiB | 4 | 4 |
| 2 | 64 | 256 GiB | 4 | 8 |
| 2 | 64 | 128 GiB | 2 | 4 |

实际并发也受可用样本数、同时运行的其他规则、Slurm 设置和读写带宽影响。每条规则的 `*_memory_mb` 是调度申请。单个任务要求的内存超过一台机器的预算时会停止并报告对应规则。示例的索引任务就需要 131072 MiB。优先参考实测峰值并给系统、主控及排序留出余量，避免为了增加并发而低报内存。

FastQC、fastp、HISAT2 和 samtools 可跨样本并行。两套 eggNOG 注释也可与表达分析并行。所有 BAM 就绪后，featureCounts 统一计数一次。DESeq2 仍按完整研究设计拟合。每个 WGCNA 建网或 eggNOG 搜索任务位于单个节点内，MMseqs 默认使用一台节点的预算。单条规则不能把两台各 64 CPU 的节点合并成一个 128 线程进程。

## 6. 查看进度和验收

```bash
# 把 12345 换成提交返回的作业 ID
squeue -j 12345
squeue --steps -j 12345
tail -f /shared/project/logs/slurm-12345.log

# 核心流程结束后
bash check_run.sh /shared/project
bash check_quality.sh --core-only --strict /shared/project
```

直接提交的主日志在 `logs/slurm-<jobid>.log`。手写脚本以其 `#SBATCH --output` 为准。各分析工具的日志沿用 `logs/`。Snakemake 的 `localrule` 字样指主控在当前分配内调度，实际落点见 `[Slurm ...]` 行和任务记录。

- `results/provenance/<run-id>/manifest.json` 记录作业 ID、分区、主机列表、每节点及总预算、配置快照、软件版本和最终状态。
- 同目录的 `steps.jsonl` 每行记录一次计算尝试，包括规则、对应工具日志、目标主机、实际 worker、Slurm 作业步、线程、申请内存、耗时和返回码。无任务的续跑不会重复执行已完成的步骤。主控的汇总规则和共享路径检查不计入计算记录。内存字段为规则预算，实际峰值需查看站点统计。
- 检查完整分析时去掉 `--core-only`。局部模式只检查或生成相应分支需要的结果。运行记录包含路径和样本信息，请只在授权范围内共享。
- 如果某节点看不到工具、共享路径或本地盘，先修复该节点的访问问题。若作业因硬件或时限被强制终止，查看 `squeue` 和日志确认旧进程已退出，核对项目完整性后续跑。不要用 `--force-all` 代替普通续跑。

更多用法见 [Slurm sbatch](https://slurm.schedmd.com/sbatch.html)、[Slurm srun](https://slurm.schedmd.com/srun.html) 和 [验证说明](../validation/README.md)。
