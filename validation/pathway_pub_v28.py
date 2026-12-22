#!/usr/bin/env python3
"""Run with .venv_pathway_pub/bin/python validation/pathway_pub_v28.py."""

import csv
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from pathway_pub import build, dataio


class PathwayPublication(unittest.TestCase):
    def setUp(self):
        project = tempfile.TemporaryDirectory(prefix="publication pathways ")
        self.addCleanup(project.cleanup)
        self.root = Path(project.name)
        self.input = self.root / "results" / "pathways"
        self.output = self.root / "results" / "pathways_pub"
        self.contrast = "LL_1_vs_NL_1"
        self.base = self.input / "eggnog5" / self.contrast
        self.base.mkdir(parents=True)
        (self.base / "gene_ko.tsv").write_text(
            "Pathway\tKO\tgene_id\tlog2FoldChange\tpadj\n"
            "ko00941\tK00660\t001\t0.75\t0.07\n"
            "ko00941\tK00475\t002\t-0.4\t0.01\n"
        )
        (self.base / "pathway_genes.tsv").write_text(
            "Pathway\tgene_id\tSYMBOL\tsignificant\n"
            "ko00941\t001\tCHS\tTRUE\n"
            "ko00941\t002\tF3H\tFALSE\n"
        )
        (self.base / "summary.tsv").write_text(
            "Pathway\tcontrast_id\tfactor\tnumerator\tdenominator\tgene_padj_cutoff\tmin_abs_log2fc\tlfc_source\n"
            f"ko00941\t{self.contrast}\tcondition\tdrought\twatered\t0.1\t0.5\tshrunk\n"
        )
        config = self.root / "config.yaml"
        # Settings changed after the original analysis. Only recorded thresholds apply.
        config.write_text("enrichment:\n  gene_padj_cutoff: 0.001\n")
        self.args = ["--config", str(config)]

    def test_exclusive_publication_launcher(self):
        command = ["bash", Path(__file__).resolve().parents[1] / "run.sh",
                   "--pathway-pub-only", "--project-dir", self.root, "--dry-run"]
        subprocess.run(command, check=True)
        for mode in ("--core-only", "--wgcna-only", "--orgdb-only=both"):
            result = subprocess.run([*command, mode], capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn("互斥", result.stderr)
        self.assertFalse(self.output.exists())

    def test_real_figure_and_thresholds(self):
        stale = self.output / "notes" / "mixed_direction_enzymes.tsv"
        stale.parent.mkdir(parents=True)
        stale.write_text("enzyme\nprevious_result\n")
        with patch.object(build, "DRAWERS", {"ko00941": build.DRAWERS["ko00941"]}):
            self.assertEqual(build.main(self.args), 0)
        self.assertEqual(len(stale.read_text().splitlines()), 1)
        figure = self.output / "eggnog5" / self.contrast / "ko00941.svg"
        svg = figure.read_text()
        self.assertIn("drought vs watered (condition)", svg)
        self.assertNotIn("LL / NL", svg)
        self.assertNotIn("30 days", svg)
        with (self.output / "notes" / "comparisons.tsv").open() as handle:
            [metadata] = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(metadata["lfc_source"], "shrunk")
        self.assertEqual(metadata["gene_padj_cutoff"], "0.1")
        with (self.output / "notes" / "enzyme_aggregation.tsv").open() as handle:
            enzymes = {row["enzyme"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(enzymes["CHS"]["sig_ids"], "001")
        self.assertEqual(float(enzymes["CHS"]["color_lfc"]), 0.75)
        self.assertEqual(enzymes["F3H"]["color_lfc"], "")
        self.assertIn("padj < 0.1 and |shrunk log2FC| >= 0.5", enzymes["F3H"]["reason_gray"])

    def test_legacy_tables_keep_flags_without_guessing_time(self):
        (self.base / "summary.tsv").write_text("Pathway\tselection\nko00941\tmanual\n")
        table = dataio.PathwayTables("eggnog5", self.contrast, self.input)
        self.assertEqual(table.subtitle, self.contrast)
        self.assertEqual(table.metadata["gene_padj_cutoff"], "")
        self.assertEqual(dataio.aggregate(table, "ko00941", "CHS", ["K00660"]).sig_ids, ["001"])
        self.assertEqual(build.main(self.args + ["--dry-run"]), 0)
        self.assertFalse(self.output.exists())

    def test_missing_flags_and_mismatched_inputs_fail_dry_run(self):
        genes = self.base / "pathway_genes.tsv"
        original = genes.read_text()
        for content, reason in (
            (original.replace("significant", "other"), "significant"),
            (original.replace("TRUE", "NA"), "Invalid significant"),
            (original.replace("001", "003"), "Missing pathway/gene"),
        ):
            genes.write_text(content)
            with self.assertRaisesRegex(ValueError, reason):
                build.main(self.args + ["--dry-run"])
        genes.write_text(original)
        summary = self.base / "summary.tsv"
        summary.write_text(summary.read_text().replace(self.contrast, "other"))
        with self.assertRaisesRegex(ValueError, "Contrast ID"):
            build.main(self.args + ["--dry-run"])
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
