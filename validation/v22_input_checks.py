"""v22 作图入口检查，并复用 v21 / v20 的输入检查。

在已安装的 workflow 环境中运行（不要对共享 .pixi 执行 pixi install）：
  .pixi/envs/workflow/bin/python validation/v22_input_checks.py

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


class V22LauncherChecks(InputChecks):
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

    def _enable_wgcna(self, modules=None, plot_networks=True):
        self.config["wgcna"]["enabled"] = True
        self.config["wgcna"]["cytoscape"]["modules"] = ["tan"] if modules is None else list(modules)
        if plot_networks is None:
            self.config["wgcna"]["cytoscape"].pop("plot_networks", None)
        else:
            self.config["wgcna"]["cytoscape"]["plot_networks"] = plot_networks
        traits = self.project / "traits.tsv"
        traits.write_text("sample_id\ttrait\nS1\t1\nS2\t2\n")
        self.config["wgcna"]["traits"] = str(traits)

    def _write_export(self, modules=None):
        modules = list(modules or self.config["wgcna"]["cytoscape"]["modules"])
        export = self.project / "results/wgcna/cytoscape"
        export.mkdir(parents=True, exist_ok=True)
        rows = ["module\tblock\tnodes\tedges"]
        for name in modules:
            block = export / name / "block_001"
            block.mkdir(parents=True, exist_ok=True)
            (block / "nodes.tsv").write_text("nodeName\nG1\n")
            (block / "edges.tsv").write_text("fromNode\ttoNode\tweight\n")
            rows.append(f"{name}\tblock_001\t1\t0")
        (export / "index.tsv").write_text("\n".join(rows) + "\n")

    def _write_network_and_tom(self):
        network = self.project / "results/wgcna/network.rds"
        network.parent.mkdir(parents=True, exist_ok=True)
        network.write_text("placeholder")
        tom = self.project / "results/wgcna/TOM"
        tom.mkdir(parents=True, exist_ok=True)
        (tom / "blockwiseTOM-block.1.RData").write_text("placeholder")

    def test_example_configs_keep_scientific_defaults(self):
        for name in ("config.example.yaml",):
            with self.subTest(name=name):
                cfg = yaml.safe_load((ROOT / "config" / name).read_text())
                cyto = cfg["wgcna"]["cytoscape"]
                self.assertEqual(cyto["top_genes"], 200)
                self.assertEqual(cyto["threshold"], 0.02)
                self.assertTrue(cyto["plot_networks"])

    def test_help_lists_v22_and_figures_only(self):
        result = subprocess.run(
            ["bash", str(ROOT / "run.sh"), "--help"],
            cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("v24", result.stdout)
        self.assertIn("--wgcna-figures-only", result.stdout)
        self.assertIn("--wgcna-export-only", result.stdout)
        self.assertIn("--wgcna-hub-only", result.stdout)

    def test_figures_only_requires_modules(self):
        self._enable_wgcna(modules=[], plot_networks=True)
        self.invoke("run.sh", "--wgcna-figures-only", "--dry-run",
                    error="wgcna.cytoscape.modules")

    def test_figures_only_requires_existing_export(self):
        self._enable_wgcna()
        text = self.invoke("run.sh", "--wgcna-figures-only", "--dry-run",
                           error="缺少必需文件")
        self.assertIn("cytoscape/index.tsv", text)
        self.assertNotIn("wgcna_export", text)

    def test_figures_only_dry_run_does_not_plan_export_or_hub(self):
        self._enable_wgcna()
        self._write_export()
        text = self.invoke("run.sh", "--wgcna-figures-only", "--dry-run")
        self.assertIn("wgcna_cytoscape_figures", text)
        self.assertNotRegex(text, r"\bwgcna_export\b")
        self.assertNotRegex(text, r"\bwgcna_hub\b")
        self.assertNotRegex(text, r"\bwgcna_network\b")
        self.assertNotIn("缺少必需文件", text)

    def test_export_only_plans_figures_by_default(self):
        self._enable_wgcna(plot_networks=None)
        self._write_network_and_tom()
        text = self.invoke("run.sh", "--wgcna-export-only", "--dry-run")
        self.assertRegex(text, r"rule wgcna_export:")
        self.assertRegex(text, r"rule wgcna_cytoscape_figures:")
        self.assertNotRegex(text, r"rule wgcna_hub:")

    def test_export_only_skips_figures_when_disabled(self):
        self._enable_wgcna(plot_networks=False)
        self._write_network_and_tom()
        text = self.invoke("run.sh", "--wgcna-export-only", "--dry-run")
        self.assertRegex(text, r"rule wgcna_export:")
        self.assertNotRegex(text, r"rule wgcna_cytoscape_figures:")
        self.assertNotRegex(text, r"rule wgcna_hub:")
        self.assertNotIn("wgcna_cytoscape_figures", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
