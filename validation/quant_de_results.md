# bookstyle 科学计算验收

日期：2026-10-12。以下只使用合成小数据，不代表服务器完整测序数据分析。

## 真实质控与清洗

`qc_cli_verify.py` 使用真实 fastp 1.3.7、FastQC 0.12.1、MultiQC 1.35，全部通过。

- 固定双端接头自动检测，过滤阈值 Q15、不合格比例 40%、N 5、长度 15；不开启额外滑窗剪切。
- 12 对合成输入覆盖重叠去接头、质量/比例/N/长度边界、仅一端失败。得到预期六对配对一致的序列；另验证指定 R1/R2 接头在没有插入片段重叠时去除接头。
- 原始任意文件名经软链接统一报告名，raw/clean 共四份 HTML、四份 ZIP；fastp HTML/JSON 保留。
- MultiQC 真实生成 HTML 和数据，包含 FastQC、fastp JSON、标准 HISAT2 文本及真实 featureCounts summary。HISAT2 文本由官方 Bowtie2 模块解析；本测试的该文本是合成报告，不能算一次真实比对。

```bash
/private/tmp/rnaseq-bookstyle-cli-checkenv/bin/python \
  rnaseq_bookstyle/validation/qc_cli_verify.py \
  --fastp /private/tmp/rnaseq-fastp137-check/bin/fastp \
  --fastqc /private/tmp/rnaseq-bookstyle-fastqc/FastQC/fastqc \
  --multiqc /private/tmp/rnaseq-bookstyle-cli-checkenv/bin/multiqc \
  --workdir /private/tmp/rnaseq-bookstyle-fastp-qc-work
```

证据：[qc-cli.log](evidence/qc-cli.log)。fastp 为本机 Darwin arm64 包；Java 为 21.0.9，Python 测试环境为 3.14。固定运行 YAML 的 Linux Python 3.12 只完成环境求解，不能混称服务器安装验收。

## 真实命令行计数与索引

`quant_de_fc_regression.R` 使用真实 featureCounts 2.1.1 和本机 samtools 1.24，通过：一次输入两个 BAM，每样本六个片段；exon 合并长度；1/8 线程一致性；MAPQ 10/0；主/次比对与 NH=2 开关；链方向 0/1/2；显式 `--countReadPairs` 计片段，不带该参数时计数为两倍 reads。

另验证短染色体 BAI/CSI 均成功；参考长度 621382090 bp、片段落在 536953835 bp 附近时，BAI 原生报范围错误而 CSI 成功。

```bash
Rscript rnaseq_bookstyle/validation/quant_de_fc_regression.R \
  --feature-counts /private/tmp/featurecounts211_check/featureCounts
```

证据：`validation/evidence/featurecounts.log`。这是命令行 Subread 计数，不再使用 Rsubread。

## 普通表达量、旧缩放、过滤后的 TMM

`expression_bookstyle.R` 对真实新脚本核对基因 `001`、特殊字符、样本重排、全零基因、全零文库和错误输入；手算 TPM、CPM、FPKM 及单样本表，并用未修改的原 Perl 辅助脚本核对旧 TMM.TPM/TMM.CPM 及因子。它还验证 TMM 分支固定过滤的严格 20/21 边界、任意零计数排除，以及 27 样本全 1 保留。

`quant_de_verify.R` 核对真实输入适配、绘图失败的有效空输出、原始 counts 过滤后的 edgeR TMM、九样本带 batch 的 DESeq2，以及原生拒绝非整数 counts。

`quant_de_regression.R` 以独立计算核对新 TMM：按书中过滤（规则见 README「表达量与差异分析」）建立 edgeR DGEList、calcNormFactors 和 cpm。三个模型的九份 TMM TSV 与独立参考的最大数值差为零，容差 `1e-12`。不再将过滤后 TMM 对照未过滤的旧模板并宣称不变。

证据：`validation/evidence/expression-check.log`、`validation/evidence/quant-de-verify.log`、`validation/evidence/quant-de-regression.log`。

## 全样本 DESeq2 与全部方向

真实 DESeq2 1.50.2 / edgeR 4.8.2 / R 4.5.1，独立临时 R 库。共三个完整模型：

- 27 样本、九组、`~ condition`，全部 72 个双向比较。
- 12 样本、`~ batch + condition`，两个比较。
- 八样本、`~ subject + condition`，一个比较。

合计 75 个比较的统计值、模型 counts、size factors、dispersions、标准化 counts、汇总表和输出列顺序，均与独立直接 DESeq2 计算一致，容差 `1e-12`。全部 36 对正反比较的 log2FC 取反，pvalue/padj 相同；PCA/距离 PDF 和坐标文件有效。每个模型都只拟合一次，再显式提取比较。

```bash
Rscript rnaseq_bookstyle/validation/quant_de_verify.R \
  --lib /private/tmp/rnaseq-singlefile-r-lib
Rscript rnaseq_bookstyle/validation/quant_de_regression.R \
  --lib /private/tmp/rnaseq-singlefile-r-lib \
  --workdir /private/tmp/rnaseq-bookstyle-full-comparisons-work
```

## 调度层：真实 Snakemake，明确的测试替身

`orchestration_smoke.py` 五项通过，无跳过：27 样本/72 比较、raw→trim→clean QC 依赖、一次 featureCounts、MultiQC、fastp/计数/DE参数变更自动重跑、报告保留、CSI/BAI、RF 单核、eggNOG 7 DIAMOND/MMseqs 参数和本地数据库复制、资源覆盖、续跑和三个局部模式；从其他工作目录启动，项目和环境路径带空格。

四项中的科学可执行程序是 `mock_workflow_tools.py` 的明确替身，只证明调度、文件和 CLI 接口。单独一项使用真实 `expression_matrices.R`、原 Perl、edgeR 执行完整表达规则，核对 30 基因/27 样本的手工表达量与缩放值；不能将这些替身视为真实比对或大型数据库注释。

证据：`validation/evidence/orchestration.log`。正式运行代码不依赖旧模板；制作时的部分回归测试会读取旧实现作对照。
