# 参考处理与 metadata 制作验证

日期：2026-10-12。本文件记录开发验收；`validation/` 不被正式分析调用。

`reference_metadata_smoke.py` 共六项测试通过，无跳过：

- 用有效 GFF3 核对 CDS 累加、长度相同的选择顺序、正负链、非编码转录本及共享 Parent。代表 GFF3 和选择表与原实现逐字节一致。
- 兼容 gffread 风格的 `geneID`；已有蛋白及映射正确生成以 gene_id 为序列名的蛋白，原 `map_fasta_ids` 保持原样。
- 真实 gffread 0.12.9 执行 GFF3、GTF、已有蛋白三条路线；七个科学输出与原实现一致（GTF 忽略工具命令注释）。完整 GTF 保留计数所需转录本，代表文件只保留选择结果；正负链 CDS 和蛋白序列符合手工答案。
- metadata 真正扫描 27 个双端样本，得到九组和 72 个双向比较，含表头分别 28、73 行；另验证替代后缀、含空格路径和 dry-run 不写项目文件。
- 安装入口使用明确标注的命令记录替身核查五套环境、prefix 复用和 eggNOG 7 固定源码补装。本项只验证命令，不代表软件安装成功。
- 安装入口的 `--only tools --update` 仅更新 tools；保留 `--prune` 清理旧依赖。已有环境不加 `--update` 时继续复用。这也是命令替身验证，不代表真实安装。

执行环境：Python + PyYAML；真实 gffread 由此前官方源码编译的独立临时工具提供，不修改全局或服务器软件。

```bash
PATH=/private/tmp/rnaseq-singlefile-gffread/gffread:$PATH \
  /private/tmp/rnaseq-singlefile-checkenv/bin/python \
  -m unittest discover -s rnaseq_bookstyle/validation \
  -p reference_metadata_smoke.py -v
```

证据：`validation/evidence/reference-metadata.log`。本组对照测试读取旁边的旧 `rnaseq_template`，便于制作时回归核对；新模板的正式运行文件不依赖旧目录。

原 fastp 自写 QC 汇总测试已删除；新流程的真实 FastQC/fastp/MultiQC 验证见 `qc_cli_verify.py` 和 `validation/evidence/qc-cli.log`。
