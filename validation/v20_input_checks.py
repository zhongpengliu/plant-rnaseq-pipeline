"""在已安装的 workflow 环境中运行。测试使用临时样本表和空 FASTQ，只执行元数据生成与 Snakemake 预运行。"""
from pathlib import Path
import subprocess
import tempfile
import unittest

import yaml


ROOT = Path(__file__).resolve().parents[1]


class InputChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name)
        self.config = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
        self.config["library_type"] = "unstranded"
        self.config["metadata"]["sample_info"] = "sample_info.tsv"
        for module in ("venn", "wgcna", "enrichment", "pathway_visualization"):
            self.config[module]["enabled"] = False
        self.config["enrichment"]["comparisons"] = ["B_vs_A"]
        self.config["enrichment"]["intersections"] = {}
        self.info = self.project / "sample_info.tsv"
        self.info.write_text("sample_id\tcondition\tread1\tread2\n"
                             "S1\tA\ta1.fq\ta2.fq\nS2\tB\tb1.fq\tb2.fq\n")
        for name in ("a1.fq", "a2.fq", "b1.fq", "b2.fq"):
            (self.project / name).touch()
        self.invoke("metadata.sh")

    def invoke(self, script, *args, error=None):
        config_path = self.project / "config.yaml"
        config_path.write_text(yaml.safe_dump(self.config))
        result = subprocess.run(["bash", str(ROOT / script), "--config", str(config_path), *args],
                                cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn(error, result.stdout)

    def test_fastq_reuse_in_both_entry_points(self):
        (self.project / "alias.fq").symlink_to("a1.fq")
        samples = self.project / "samples.tsv"
        before = samples.read_bytes()
        self.info.write_text(self.info.read_text().replace("b2.fq", "alias.fq"))
        self.invoke("metadata.sh", error="S1.read1")
        self.assertEqual(samples.read_bytes(), before)
        samples.write_text(samples.read_text().replace("b2.fq", "alias.fq"))
        self.invoke("run.sh", "--dry-run", error="S2.read2")

    def test_invalid_featurecounts_values(self):
        for key in ("primary_only", "require_both_mapped", "exclude_chimeric", "count_multi_mapping"):
            with self.subTest(key=key):
                original = self.config["featurecounts"][key]
                self.config["featurecounts"][key] = "false"
                self.invoke("run.sh", "--dry-run", error="featurecounts." + key)
                self.config["featurecounts"][key] = original

    def test_old_comparison(self):
        stale = self.project / "results/de/contrasts/old_comparison.tsv"
        stale.parent.mkdir(parents=True)
        stale.touch()
        self.config["enrichment"]["comparisons"] = ["old_comparison"]
        for mode in ("--enrichment-only", "--pathway-only"):
            with self.subTest(mode=mode):
                self.invoke("run.sh", mode, "--dry-run", error="enrichment.comparisons 中的 'old_comparison'")


if __name__ == "__main__":
    unittest.main(verbosity=2)
