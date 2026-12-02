"""v23 GSEA/GSVA 入口检查，并复用 v22 / v21 / v20 的输入检查。

在已安装的 workflow 环境中运行（不要对共享 .pixi 执行 pixi install）：
  .pixi/envs/workflow/bin/python validation/v23_input_checks.py

测试使用临时项目，不写入正式分析结果目录，也不要在已有正式项目目录中做预运行。
"""
from pathlib import Path
import subprocess
import sys
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))

from v20_input_checks import InputChecks  # noqa: F401,E402
from v21_input_checks import IntersectionDirUnit, V21LauncherChecks  # noqa: F401,E402
from v22_input_checks import V22LauncherChecks  # noqa: F401,E402


def _v23_help_keeps_figures_only(self):
    """v23 帮助文本改为模板 v23，但仍保留 v22 的作图入口。"""
    result = subprocess.run(
        ["bash", str(ROOT / "run.sh"), "--help"],
        cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    self.assertEqual(result.returncode, 0, result.stdout)
    self.assertIn("v24", result.stdout)
    self.assertIn("--wgcna-figures-only", result.stdout)
    self.assertIn("--gsea-gsva-only", result.stdout)


V22LauncherChecks.test_help_lists_v22_and_figures_only = _v23_help_keeps_figures_only


class V23LauncherChecks(InputChecks):
    def invoke(self, script, *args, error=None):
        config_path = self.project / "config.yaml"
        config_path.write_text(yaml.safe_dump(self.config))
        result = subprocess.run(
            ["bash", str(ROOT / script), "--config", str(config_path), *args],
            cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout)
            return result.stdout
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(error, result.stdout)
        return result.stdout

    def test_example_configs_keep_defaults_and_disable_gsea_gsva(self):
        for name in ("config.example.yaml",):
            with self.subTest(name=name):
                cfg = yaml.safe_load((ROOT / "config" / name).read_text())
                cyto = cfg["wgcna"]["cytoscape"]
                self.assertEqual(cyto["top_genes"], 200)
                self.assertEqual(cyto["threshold"], 0.02)
                g = cfg["gsea_gsva"]
                self.assertFalse(g["enabled"])
                self.assertEqual(g["min_size"], 10)
                self.assertEqual(g["max_size"], 500)
                self.assertEqual(g["ranking_metric"], "stat")

    def test_help_lists_v23_and_gsea_gsva_only(self):
        result = subprocess.run(
            ["bash", str(ROOT / "run.sh"), "--help"],
            cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("v24", result.stdout)
        self.assertIn("--gsea-gsva-only", result.stdout)
        self.assertIn("--wgcna-figures-only", result.stdout)

    def test_gsea_gsva_only_requires_comparisons(self):
        self.config.setdefault("gsea_gsva", {})
        self.config["gsea_gsva"]["comparisons"] = []
        self.invoke("run.sh", "--gsea-gsva-only", "--dry-run",
                    error="gsea_gsva.comparisons")

    def test_gsea_gsva_only_requires_existing_de_tables(self):
        self.config.setdefault("gsea_gsva", {})
        self.config["gsea_gsva"]["comparisons"] = ["treated_vs_control"]
        self.config["gsea_gsva"]["annotation_sources"] = ["eggnog5"]
        text = self.invoke("run.sh", "--gsea-gsva-only", "--dry-run",
                           error="缺少必需文件")
        self.assertIn("normalized_counts.tsv", text)

    def _write_gsea_prereqs(self, contrasts, sources):
        counts = self.project / "results/de/normalized_counts.tsv"
        counts.parent.mkdir(parents=True, exist_ok=True)
        counts.write_text("gene_id\tS1\tS2\nG1\t1\t1\n")
        for contrast in contrasts:
            dest = self.project / "results/de/contrasts" / f"{contrast}.tsv"
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text("gene_id\tstat\tlog2FoldChange\tpadj\nG1\t1\t1\t0.1\n")
        for source in sources:
            org = self.project / "results/annotations" / source / "orgdb"
            org.mkdir(parents=True, exist_ok=True)
            (org / "gene2go.tsv").write_text("GID\tGO\tEVIDENCE\n")
            (org / "kegg_pathways.tsv").write_text("GID\tPathway\tPathway_Name\n")

    def test_gsea_gsva_only_dry_run_does_not_plan_other_modules(self):
        contrasts = ["treated_vs_control"]
        sources = ["eggnog5"]
        self.config.setdefault("gsea_gsva", {})
        self.config["gsea_gsva"]["comparisons"] = contrasts
        self.config["gsea_gsva"]["annotation_sources"] = sources
        self.config["gsea_gsva"]["enabled"] = False
        self._write_gsea_prereqs(contrasts, sources)
        text = self.invoke("run.sh", "--gsea-gsva-only", "--dry-run")
        self.assertRegex(text, r"rule gsea_gsva:")
        self.assertNotRegex(text, r"rule wgcna_export:")
        self.assertNotRegex(text, r"rule differential_expression:")
        self.assertNotRegex(text, r"rule functional_enrichment:")
        self.assertNotRegex(text, r"rule wgcna_hub:")


if __name__ == "__main__":
    unittest.main(verbosity=2)
