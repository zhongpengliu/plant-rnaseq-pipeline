# v28 定量与差异表达回归

在仓库根目录执行。先安装锁定的 `workflow`、`tools` 和 `r` 环境，确保 PATH 中有 pixi 或已设置 `PIXI_BIN`。每项检查在临时目录生成合成输入。

```bash
PATH="$PWD/.pixi/envs/tools/bin:$PATH" bash scripts/pixi_run.sh "${PIXI_BIN:-pixi}" "$PWD/pixi.toml" r Rscript validation/quant_de_fc_regression.R
bash scripts/pixi_run.sh "${PIXI_BIN:-pixi}" "$PWD/pixi.toml" r Rscript validation/expression_bookstyle.R
bash scripts/pixi_run.sh "${PIXI_BIN:-pixi}" "$PWD/pixi.toml" r Rscript validation/quant_de_verify.R
bash scripts/pixi_run.sh "${PIXI_BIN:-pixi}" "$PWD/pixi.toml" r Rscript validation/quant_de_regression.R
.pixi/envs/workflow/bin/python validation/v28_core.py
```

## 从计数到模型

- `quant_de_fc_regression.R` 以真实 featureCounts 和 samtools 核对双端片段计数、exon 合并长度、链方向、MAPQ、主比对和多重比对处理。长染色体用例要求 BAI 报范围错误、CSI 成功。
- `expression_bookstyle.R` 核对按 BAM 文件名重排、手算 TPM/CPM/FPKM、零文库、edgeR TMM 系数和旧 Perl 缩放。两条 TMM 分支都不作为 DESeq2 输入。
- `quant_de_verify.R` 验证预过滤边界、带批次的 9 样本模型、非整数计数拒绝和 PCA 输出。测试会主动触发一次 VST 失败，检查说明图和空坐标表。若缺少 R 包，部分检查会打印 `[SKIP]`，需要单独核实。
- `v28_core.py` 用合成双端 FASTQ 和参考序列运行 `--core-only`，检查定量、方向、主比较校正和重跑行为。该入口不验证 eggNOG 注释。

## 独立统计对照

`quant_de_regression.R` 独立构建 DESeq2 参考对象，比较计数、size factors、离散度、标准化计数、各比较的统计量和合并表，也检查 PCA 坐标和 PDF。v28 验证包含 4 个模型、77 个方向。

| 样本数 | 设计 | 比较数 | 额外检查 |
| ---: | --- | ---: | --- |
| 27 | `~ condition` | 72 | 9 组的 36 对正反比较，log2FC 互为相反数，pvalue 和 padj 一致 |
| 12 | `~ batch + condition` | 2 | 两个主比较的有限原始 p 值合并做 BH |
| 12 | `~ batch + age + condition` | 2 | 连续变量、单个主比较与探索性比较、ashr 收缩列 |
| 8 | `~ subject + condition` | 1 | 同一受试者的配对设计 |

脚本用 `all.equal` 的 `1e-12` 容差核对统计结果，并单独对照 12 份 edgeR TMM 表。DESeq2 的预过滤保留原始计数总和大于 20 的基因，包括仅在一组表达的基因。TMM 还要求每个样本都大于零，两者保留的基因集合可以不同。合成结果不能替代真实样本质控或验证实验设计是否合适。
