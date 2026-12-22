# v26 参考序列、样本表和设计预检

以下检查在仓库根目录运行，使用临时生成的合成数据。先按项目说明安装锁定的 Pixi 环境。如果 `pixi` 不在 PATH 中，请设置 `PIXI_BIN`。检查无需提供 eggNOG 数据库。

```bash
.pixi/envs/workflow/bin/python validation/v26_reference_ids.py
.pixi/envs/workflow/bin/python validation/reference_metadata_smoke.py
.pixi/envs/workflow/bin/python validation/metadata_smoke.py
.pixi/envs/workflow/bin/python validation/metadata_workflow_smoke.py
.pixi/envs/workflow/bin/python validation/v26_design.py
bash validation/v26_upstream.sh
```

| 测试 | 判断依据 |
| --- | --- |
| `v26_reference_ids.py` | 用完整 GTF 的 exon `gene_id` 确定计数标识，按转录本核对代表序列。保留不同前缀，拒绝缺失、歧义、合并或拆分映射，允许非编码基因没有蛋白。 |
| `reference_metadata_smoke.py` | 用真实 gffread 和手工期望值核对正负链序列、最长 CDS、同长时的选择、共享 Parent、GFF3 和 GTF 转换、已有蛋白映射。另检查 27 个样本生成 9 组及 72 个方向。两个安装器测试用替身检查命令、锁参数和下载摘要，不执行安装。 |
| `metadata_smoke.py` | 校验显式分组、重复记录、文件配对、可选后缀、分层比较和输出保护。推断分组的测试显式开启 `allow_inferred_groups`。 |
| `metadata_workflow_smoke.py` | 生成两组共 4 个样本的表格，再用 Snakemake dry-run 核对计划。不会执行完整分析。 |
| `v26_design.py` | 直接执行实际预检与建表入口。验证配对加连续协变量的对比向量，以及缺失值、混淆、零残差自由度、伪重复、重复比较、推断冲突和硬链接覆盖等拒绝路径。 |
| `v26_upstream.sh` | 用 4 个样本各 1000 对合成 reads 运行真实上游工具，核对蛋白、CDS 与计数 ID。调换第一份样本的两端后，FR 计数由 800 变为 200，其他 3 份仍为 800。对比增量与全新运行，并检查未改动样本的输出时间。 |

通过这些检查只能证明所列输入与断言成立。实际项目仍须核实建库方向、参考版本和生物学个体身份。
