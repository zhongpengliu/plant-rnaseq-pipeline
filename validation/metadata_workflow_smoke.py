"""制作验收：真实 metadata + 真实 Snakemake dry-run；不执行 RNA 分析软件。"""
import csv
import gzip
from pathlib import Path
import subprocess
import unittest

import orchestration_smoke

ROOT = Path(__file__).resolve().parents[1]


class MetadataWorkflowTests(unittest.TestCase):
    def test_generic_tables_are_accepted_by_complete_workflow(self):
        fixture = orchestration_smoke.Workflow("test_complete_diamond_csi_and_resume")
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        fixture.config.update(
            raw_dir=".",
            metadata={
                "sample_info": "sample_info.tsv",
                "r1_suffix": "_1.fq.gz",
                "r2_suffix": "_2.fq.gz",
                "compare_within": [],
                "extra_comparisons": [],
            },
        )
        if "venn" in fixture.config:
            fixture.config["venn"]["enabled"] = False
        records = [
            {"sample_id": "control_1", "condition": "control"},
            {"sample_id": "control_2", "condition": "control"},
            {"sample_id": "treated_1", "condition": "treated"},
            {"sample_id": "treated_2", "condition": "treated"},
        ]
        info = fixture.project / "sample_info.tsv"
        with info.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["sample_id", "condition"], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
        fastq = gzip.compress(b"@synthetic_read\nACGT\n+\nIIII\n")
        for record in records:
            for mate in (1, 2):
                (fixture.project / f"{record['sample_id']}_{mate}.fq.gz").write_bytes(fastq)
        import yaml
        config = fixture.project / "config.yaml"
        config.write_text(yaml.safe_dump(fixture.config))
        subprocess.run(
            ["bash", str(fixture.template / "metadata.sh"), "--config", str(config)],
            env=fixture.env, cwd=fixture.base, text=True, capture_output=True, check=True,
        )
        with (fixture.project / "samples.tsv").open(newline="") as handle:
            samples = list(csv.DictReader(handle, delimiter="\t"))
        with (fixture.project / "contrasts.tsv").open(newline="") as handle:
            contrasts = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(samples), 4)
        self.assertGreaterEqual(len(contrasts), 2)
        self.assertTrue({"sample_id", "condition", "read1", "read2"}.issubset(set(samples[0])))
        output = fixture.run_workflow("--cores", "8", "--memory-gb", "128", "--dry-run")
        self.assertIn("This was a dry-run", output)
        for rule in ("fastqc_raw", "trim_reads", "fastqc_clean", "align_reads",
                     "differential_expression", "eggnog5_annotation", "eggnog7_annotation"):
            self.assertIn(rule, output)
        self.assertFalse((fixture.project / "results").exists())


if __name__ == "__main__":
    unittest.main()
