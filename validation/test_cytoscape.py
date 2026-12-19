"""Standalone launcher regression tests with temporary projects."""
from pathlib import Path
import csv
import subprocess
import sys
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))

import test_samples


class CytoscapeLauncherChecks(test_samples.InputChecks):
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

    def test_help_lists_export_and_figures_only(self):
        result = subprocess.run(
            ["bash", str(ROOT / "run.sh"), "--help"],
            cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("v25", result.stdout)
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

    def test_real_multiblock_figures_and_isolated_genes(self):
        modules = ["blue", "salmon4", "red", "turquoise", "magenta", "purple", "yellow"]
        self._enable_wgcna(modules)
        root = self.project / "results/wgcna"
        export = root / "cytoscape"
        index = ["module\tblock_id\tgenes\tedges\tnode_file\tedge_file"]
        for module in modules:
            for block in ([3, 4] if module == "blue" else [2]):
                folder = f"{module}/block_{block:03d}"
                dest = export / folder
                dest.mkdir(parents=True)
                ids = ["001", "1"] if block == 3 else ["NA"]
                nodes = ["nodeName\tgene_id\tmodule\tblock_id\tkME"]
                nodes += [f"{gene}\t{gene}\t{module}\t{block}\t0.8" for gene in ids]
                (dest / "nodes.tsv").write_text("\n".join(nodes) + "\n")
                edges = ["fromNode\ttoNode\tweight"]
                if block == 3:
                    edges.append("001\t1\t0.91")
                (dest / "edges.tsv").write_text("\n".join(edges) + "\n")
                index.append(f"{module}\t{block}\t{len(ids)}\t{len(edges)-1}\t{folder}/nodes.tsv\t{folder}/edges.tsv")
        (export / "index.tsv").write_text("\n".join(index) + "\n")
        self.invoke("run.sh", "--wgcna-figures-only")
        out = root / "cytoscape_figures"
        with (out / "plot_summary.tsv").open() as handle:
            summary = {r["module"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(set(summary), set(modules))
        self.assertEqual(summary["blue"]["n_blocks"], "2")
        self.assertEqual(summary["blue"]["n_edges"], "1")
        self.assertEqual(summary["red"]["n_nodes"], "1")
        with (out / "blue/nodes_for_plot.tsv").open() as handle:
            self.assertEqual({r["gene_id"] for r in csv.DictReader(handle, delimiter="\t")}, {"001", "1", "NA"})
        self.assertGreater((out / "modules.png").stat().st_size, 1000)
        self.assertIn("Nothing to be done", self.invoke("run.sh", "--wgcna-figures-only", "--dry-run"))
        (out / "yellow/yellow_network.pdf").unlink()
        self.assertIn("wgcna_cytoscape_figures", self.invoke("run.sh", "--wgcna-figures-only", "--dry-run"))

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
