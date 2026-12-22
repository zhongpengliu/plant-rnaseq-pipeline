"""Standalone launcher regression tests with temporary projects."""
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
        self.config["annotation_mode"] = "both"  # Exercise both reference annotation branches.
        self.config["library_type"] = "unstranded"
        self.config["reference"].update(tax_id=1234, genus="Example", species="plant")
        self.config["orgdb"].update(author="Test", maintainer="Test <test@example.org>")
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

    def test_optional_settings_preflight(self):
        self.invoke("run.sh", "--venn-only", "--dry-run", error="venn.enabled")
        self.config["venn"].update(enabled=True, plots={})
        self.invoke("run.sh", "--dry-run", error="venn.plots")
        for ids in (["B_vs_A", "missing"], ["B_vs_A", "B_vs_A"]):
            self.config["venn"]["plots"] = {"demo": ids}
            self.invoke("run.sh", "--venn-only", "--dry-run", error="venn.plots.demo")
        self.config["venn"]["enabled"] = False
        self.config["reference"]["tax_id"] = "CHANGE_ME"
        self.invoke("run.sh", "--dry-run", error="reference.tax_id")
        self.config["wgcna"]["enabled"] = "false"
        self.invoke("run.sh", "--dry-run", error="wgcna.enabled")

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
