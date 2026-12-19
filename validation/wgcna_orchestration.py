"""开发验收：真实 Snakemake、DESeq2 和 WGCNA；使用已安装的 Pixi 环境并记录 R 调用。

使用 Pixi workflow 环境的 Python，r 环境须已安装 DESeq2 和 WGCNA。
这里不运行 FASTQ、比对或注释工具。
"""
import csv
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
import yaml
from pixi_fixture import copy_source, real_r_env

ROOT = Path(__file__).resolve().parents[1]


class WgcnaWorkflow(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="wgcna scheduling ")
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.project = self.base / "project with spaces"
        self.project.mkdir()
        self.template = self.base / "template with spaces"
        copy_source(self.template)
        self.env = real_r_env(self.base)
        self.log = Path(self.env["R_CALL_LOG"])
        rscript = ROOT / ".pixi/envs/r/bin/Rscript"
        # 与科学验收相同的三组共表达信号；仅供测试，不是真实实验数据。
        fixture = self.base / "fixture.R"
        fixture.write_text('''args <- commandArgs(TRUE)
set.seed(42)
design <- expand.grid(replicate=1:3, time=1:3, group=c("LL","ML","NL"))
samples <- data.frame(sample_id=paste(design$group,design$time,design$replicate,sep="-"),
  condition=paste(design$group,design$time,sep="_"))
latent <- matrix(rnorm(27*3),27,3)
ids <- paste0("G",1:360); ids[c(5,360)] <- c("gene#005","001")
counts <- matrix(0,360,27,dimnames=list(ids,samples$sample_id))
for (g in 1:360) counts[g,] <- rnbinom(27,mu=exp(4.8+.9*latent[,(g-1)%/%120+1]),size=20)
counts["G1",] <- 0
counts["G2",] <- c(10,10,10,rep(0,24))
counts["G3",] <- c(10,10,rep(0,25))
counts["G4",] <- c(9,9,9,rep(0,24))
write.table(data.frame(gene_id=ids,counts[,rev(samples$sample_id)],check.names=FALSE),
  args[1],sep="\\t",quote=FALSE,row.names=FALSE)
''')
        self.counts = self.project / "results/quanti/genes.counts.tsv"
        self.counts.parent.mkdir(parents=True)
        subprocess.run([rscript, str(fixture), str(self.counts)], env=self.env, check=True)
        samples = [f"{group}-{time}-{rep}" for group in ("LL", "ML", "NL")
                   for time in (1, 2, 3) for rep in (1, 2, 3)]
        self.samples = self.project / "samples.tsv"
        with self.samples.open("w") as handle:
            handle.write("sample_id\tread1\tread2\tcondition\n")
            for sid in samples:
                handle.write(f"{sid}\tnonexistent/{sid}_1.fq.gz\tnonexistent/{sid}_2.fq.gz\t"
                             + "_".join(sid.split("-")[:2]) + "\n")
        with (self.project / "contrasts.tsv").open("w") as handle:
            handle.write("contrast_id\tfactor\tnumerator\tdenominator\n")
            groups = [f"{g}_{t}" for g in ("LL", "ML", "NL") for t in (1, 2, 3)]
            for num, den in itertools.permutations(groups, 2):
                handle.write(f"{num}_vs_{den}\tcondition\t{num}\t{den}\n")
        self.traits = self.project / "traits.tsv"
        with self.traits.open("w") as handle:
            handle.write("sample_id\ttrait_1\ttrait_2\n")
            for i, sid in enumerate(reversed(samples)):
                handle.write(f"{sid}\t{12 + i * .19}\t{.8 + (i % 7) * .03}\n")
        self.config = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
        self.assertEqual(self.config["wgcna"]["soft_threshold_network_type"], "signed")
        self.assertEqual(self.config["wgcna"]["network_type"], "signed")
        self.assertEqual(self.config["wgcna"]["tom_type"], "signed")
        self.config["library_type"] = "unstranded"
        self.config["resources"].update(cores=1, total_memory_gb=64)
        # 保留旧 unsigned 数值基准；新增示例的 signed 扫描由独立类型测试覆盖。
        self.config["wgcna"].update(enabled=True, max_block_size=100, min_module_size=15,
                                     r2_cutoff=.9999999, power=None,
                                     network_type="unsigned", soft_threshold_network_type="unsigned", tom_type="unsigned")
        self.config["wgcna"]["cytoscape"]["plot_networks"] = False
        self.config["plotting"].update(font_family="sans", dpi=72)
        self.cfg = self.project / "config.yaml"

    def run_workflow(self, flag="--wgcna-only", success=True, dry=False):
        self.cfg.write_text(yaml.safe_dump(self.config, sort_keys=False))
        cmd = ["bash", str(self.template / "run.sh"), "--config", str(self.cfg), flag]
        if dry:
            cmd.append("--dry-run")
        result = subprocess.run(cmd, cwd=self.base, env=self.env, text=True, capture_output=True)
        output = result.stdout + result.stderr
        if (result.returncode == 0) != success:
            logs = "\n".join(p.name + "\n" + p.read_text() for p in (self.project / "logs").glob("*.log"))
            self.fail(output + logs)
        return output

    def scripts_run(self):
        calls = self.environment_calls()
        return [Path(args[0]).name for args in calls]

    def environment_calls(self):
        return [json.loads(line) for line in self.log.read_text().splitlines()] if self.log.exists() else []

    def last_options(self, script):
        return next(args[1:] for args in reversed(self.environment_calls())
                    if Path(args[0]).name == script)

    def digest(self, path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    def read_rows(self, path):
        with Path(path).open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_automatic_power_requires_consistent_network_type(self):
        settings = self.config["wgcna"]
        settings.update(soft_threshold_network_type="signed", network_type="unsigned", power=None)
        self.assertIn("soft_threshold_network_type", self.run_workflow(dry=True, success=False))
        settings["power"] = 6
        self.assertIn("rule wgcna_network:", self.run_workflow(dry=True))
        self.assertFalse(self.scripts_run())

    def test_real_partial_runs_and_configuration_dependencies(self):
        self.run_workflow(dry=True)
        self.assertFalse(self.scripts_run())
        failure = self.run_workflow(success=False)
        self.assertIn("wgcna_network", failure)
        work = self.project / "results/wgcna"
        prepared = work / "prepared.rds"
        self.assertTrue(prepared.is_file(), failure[-3000:])
        self.assertTrue((work / "soft_threshold.pdf").is_file())
        self.assertIn("自动软阈值未找到", (self.project / "logs/wgcna_network.log").read_text())
        self.assertEqual(self.scripts_run(), ["wgcna_prepare.R", "wgcna_network.R"])
        prep_hash = self.digest(prepared)
        input_hashes = [self.digest(self.counts), self.digest(self.samples)]
        self.config["wgcna"]["power"] = 6
        self.run_workflow()
        self.assertEqual(self.scripts_run()[-2:], ["wgcna_network.R", "wgcna_traits.R"])
        self.assertEqual(self.digest(prepared), prep_hash)
        self.assertEqual(self.scripts_run().count("wgcna_prepare.R"), 1)
        self.assertEqual(len(self.read_rows(work / "samples_used.tsv")), 27)
        stability = self.read_rows(work / "module_stability.tsv")
        self.assertTrue(stability)
        self.assertTrue(all(row["evaluated"] == "FALSE" and row["valid_folds"] == "0"
                            and row["total_folds"] == "27" for row in stability))
        for log in ("wgcna_prepare.log", "wgcna_network.log"):
            self.assertNotIn("Allowing multi-threading", (self.project / "logs" / log).read_text())
        before = len(self.scripts_run())
        self.assertIn("Nothing to be done", self.run_workflow())
        self.assertEqual(len(self.scripts_run()), before)
        self.config["wgcna"]["assess_stability"] = True
        preview = self.run_workflow(dry=True)
        self.assertIn("rule wgcna_network:", preview)
        self.assertNotIn("rule wgcna_prepare:", preview)
        self.assertEqual(len(self.scripts_run()), before)
        self.config["wgcna"]["assess_stability"] = False
        print("PASS scheduling 01: auto failure preserves diagnosis; manual power resumes without preparation; 27 samples, one thread, unchanged run.")

        network = work / "network.rds"
        network_hash = self.digest(network)
        # 性状变化只重跑关联；模型和 VST 保持字节一致。
        rows = self.read_rows(self.traits)
        rows[0]["trait_1"] = "18.35"
        with self.traits.open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_traits.R"])
        self.assertEqual(self.digest(network), network_hash)
        self.assertEqual(self.digest(prepared), prep_hash)
        before = len(self.scripts_run())
        self.config["wgcna"]["power"] = 8
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_network.R", "wgcna_traits.R"])
        self.assertEqual(self.digest(prepared), prep_hash)
        print("PASS scheduling 02: changed traits rerun traits only; changed power reruns network/traits only.")

        modules = self.read_rows(work / "module_sizes.tsv")
        color = next(row["module"] for row in modules if row["module"] != "grey")
        cyto = self.config["wgcna"]["cytoscape"]
        cyto.update(modules=[color], top_genes=20)
        before = len(self.scripts_run())
        self.run_workflow("--wgcna-export-only")
        self.assertEqual(self.scripts_run()[before:], ["wgcna_export.R"])
        export = work / "cytoscape"
        self.assertTrue((export / "index.tsv").is_file())
        stale = export / "old_run_sentinel.txt"
        stale.write_text("old export\n")
        before = len(self.scripts_run())
        cyto.update(threshold=.04, top_genes=None)
        self.run_workflow("--wgcna-export-only")
        self.assertEqual(self.scripts_run()[before:], ["wgcna_export.R"])
        self.assertFalse(stale.exists())
        before = len(self.scripts_run())
        self.assertIn("Nothing to be done", self.run_workflow("--wgcna-export-only"))
        self.assertEqual(len(self.scripts_run()), before)
        print("PASS scheduling 03: optional export; changed threshold/top_genes rerun export only; Snakemake clears old output directory.")

        # 样式改变会按用户选择重新执行原分析步骤；数值表必须保持不变。
        before = len(self.scripts_run())
        tables = ["genes.vst.tsv", "gene_filter.tsv", "pca_scores.tsv", "soft_threshold.tsv",
                  "module_genes.tsv", "module_sizes.tsv", "module_eigengenes.tsv",
                  "module_trait_correlations.tsv", "gene_module_membership.tsv", "gene_trait_significance.tsv"]
        table_hashes = {name: self.digest(work / name) for name in tables}
        self.config["plotting"]["font_size"] = 10
        self.run_workflow()
        self.assertCountEqual(self.scripts_run()[before:], ["wgcna_prepare.R", "wgcna_network.R", "wgcna_traits.R", "wgcna_export.R"])
        self.assertEqual({name: self.digest(work / name) for name in tables}, table_hashes)
        for name in ("sample_clustering", "pca", "soft_threshold", "module_dendrograms",
                     "eigengene_network", "module_trait_relationships"):
            for extension in ("pdf", "svg", "png"):
                self.assertTrue((work / (name + "." + extension)).is_file())
        for name in ("module_dendrograms", "module_trait_relationships"):
            self.assertTrue((work / (name + ".pages/page_001.svg")).is_file())
        print("PASS plotting: config style tracks original WGCNA jobs; all scientific TSVs unchanged; complete SVG/PNG/pages.")

        # 三项类型分别追踪；已有可选导出时也属于建网变化的下游。
        self.config["wgcna"]["tom_type"] = "signed"
        before = len(self.scripts_run())
        preview = self.run_workflow(dry=True)
        for rule in ("wgcna_network", "wgcna_traits", "wgcna_export"):
            self.assertIn(rule, preview)
        self.assertEqual(len(self.scripts_run()), before)
        cyto["modules"] = []
        prep_hash = self.digest(prepared)
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_network.R", "wgcna_traits.R"])
        self.assertEqual(self.digest(prepared), prep_hash)
        options = self.last_options("wgcna_network.R")
        self.assertEqual(options[options.index("--tom-type") + 1], "signed")

        before = len(self.scripts_run())
        self.config["wgcna"]["network_type"] = "signed hybrid"
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_network.R", "wgcna_traits.R"])
        self.assertEqual(self.digest(prepared), prep_hash)
        options = self.last_options("wgcna_network.R")
        self.assertEqual(options[options.index("--network-type") + 1], "signed hybrid")

        before = len(self.scripts_run())
        self.config["wgcna"]["soft_threshold_network_type"] = "signed hybrid"
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_prepare.R", "wgcna_network.R", "wgcna_traits.R"])
        options = self.last_options("wgcna_prepare.R")
        self.assertEqual(options[options.index("--network-type") + 1], "signed hybrid")
        self.assertEqual([self.digest(self.counts), self.digest(self.samples)], input_hashes)
        print("PASS scheduling types: TOM or formal network changes skip preparation; scan type reruns preparation and descendants; signed hybrid is one argument; enabled export is downstream.")

        # 省略类型字段时扫描沿用建网类型，signed hybrid 使用 signed TOM。
        self.config["wgcna"].pop("soft_threshold_network_type")
        self.config["wgcna"].pop("tom_type")
        before = len(self.scripts_run())
        self.assertIn("Nothing to be done", self.run_workflow())
        self.assertEqual(len(self.scripts_run()), before)
        options = self.last_options("wgcna_network.R")
        self.assertEqual(options[options.index("--tom-type") + 1], "signed")
        # 改变旧字段仍会改变扫描；不把旧配置无声地切换成示例的新 signed 默认。
        before = len(self.scripts_run())
        self.config["wgcna"]["network_type"] = "unsigned"
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_prepare.R", "wgcna_network.R", "wgcna_traits.R"])
        options = self.last_options("wgcna_prepare.R")
        self.assertEqual(options[options.index("--network-type") + 1], "unsigned")
        options = self.last_options("wgcna_network.R")
        self.assertEqual(options[options.index("--tom-type") + 1], "unsigned")
        before = len(self.scripts_run())
        self.config["wgcna"].update(soft_threshold_network_type="unsigned", tom_type="unsigned")
        self.assertIn("Nothing to be done", self.run_workflow())
        self.assertEqual(len(self.scripts_run()), before)
        print("PASS compatibility: old config scan inherits network_type; TOM follows network; explicit equivalent defaults do not rerun jobs.")

        cyto["modules"] = []
        self.config["wgcna"]["min_count"] = 11
        before = len(self.scripts_run())
        self.run_workflow()
        self.assertEqual(self.scripts_run()[before:], ["wgcna_prepare.R", "wgcna_network.R", "wgcna_traits.R"])
        self.assertEqual([self.digest(self.counts), self.digest(self.samples)], input_hashes)
        self.assertFalse((self.project / "results/aligned").exists())
        self.assertFalse((self.project / "results/clean").exists())
        print("PASS scheduling 04: changed independent filter reruns WGCNA branch; full counts/samples unchanged; no raw-data jobs.")

        before = len(self.scripts_run())
        self.config["wgcna"]["enabled"] = False
        self.assertIn("wgcna.enabled", self.run_workflow(success=False))
        self.config["wgcna"]["enabled"] = True
        self.assertIn("实际非灰模块", self.run_workflow("--wgcna-export-only", success=False))
        hidden_traits = self.project / "traits temporary removed.tsv"
        self.traits.rename(hidden_traits)
        self.assertIn("缺少必需文件", self.run_workflow(success=False))
        hidden_traits.rename(self.traits)
        self.counts.unlink()
        self.assertIn("缺少必需文件", self.run_workflow(success=False))
        # 导出局部入口仅要求已完成网络/TOM，counts 不存在也能 dry-run。
        cyto["modules"] = [color]
        self.run_workflow("--wgcna-export-only", dry=True)
        tom = work / "TOM"
        hidden_tom = work / "TOM temporary removed"
        tom.rename(hidden_tom)
        self.assertIn("分块TOM", self.run_workflow("--wgcna-export-only", success=False))
        hidden_tom.rename(tom)
        network.unlink()
        self.assertIn("缺少必需文件", self.run_workflow("--wgcna-export-only", success=False))
        self.assertEqual(len(self.scripts_run()), before)
        print("PASS scheduling 05: disabled/empty-module/missing-input errors; export needs existing network/TOM and never starts original counts producer.")


if __name__ == "__main__":
    unittest.main(verbosity=2)
