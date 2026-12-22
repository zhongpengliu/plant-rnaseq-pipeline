"""Exercise both post-run commands with isolated synthetic project fixtures."""
import csv
import gzip
import hashlib
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


class ProjectChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="quality project ")
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name)
        self.results = self.project / "results"
        self.report = self.results / "quality"
        self.config = {
            "samples": "meta data/reads.tsv", "contrasts": "meta data/comparisons.tsv",
            "bam_index_format": "bai", "annotation_mode": "both", "quality": {"fastq_pairs": 0},
        }
        self.samples = [f"S{i:02d}" for i in range(16)]
        self.log = self.project / ".snakemake/log/current.snakemake.log"
        self.put(self.log, "12 of 12 steps (100%) done\n")
        self.put(self.project / self.config["contrasts"],
                 "contrast_id\tfactor\tnumerator\tdenominator\nB_vs_A\tcondition\tB\tA\n")
        rows = "sample_id\tcondition\tread1\tread2\n"
        pca = "sample_id\tPC1\tPC2\tcondition\n"
        fastp = {"summary": {"before_filtering": {"total_reads": 4},
                             "after_filtering": {"total_reads": 4, "q30_rate": 0.95}}}
        for i, name in enumerate(self.samples):
            group = "A" if i < 8 else "B"
            rows += f"{name}\t{group}\t{name}.1.fq\t{name}.2.fq\n"
            pca += f"{name}\t{i}\t{i%3}\t{group}\n"
            for mate in (1, 2):
                data = f"@X/{mate}\nAC\n+\nII\n@Y {mate}:N:0:1\nTG\n+\nII\n"
                self.put(self.project / f"{name}.{mate}.fq", data)
                self.put(f"clean/{name}_{mate}.fastp.fq.gz", gzip.compress(data.encode()))
            self.put(f"qc/fastp/{name}.fastp.json", json.dumps(fastp))
            self.put(f"aligned/{name}.hisat2.log", "2 reads; of these:\n88.22% overall alignment rate\n")
            self.put(f"aligned/{name}.bam", "fixture")
            self.put(f"aligned/{name}.bam.bai", "fixture")
        self.put(self.project / self.config["samples"], rows)
        self.put("de/pca_scores.tsv", pca)
        self.put("de/pca.png", "fixture")
        self.put("qc/multiqc/multiqc_report.html", "fixture")
        self.put("quanti/featureCounts.txt.summary",
                 "Status\t" + "\t".join(f"results/aligned/{s}.bam" for s in reversed(self.samples)) +
                 "\nAssigned" + "\t2" * 16 + "\nUnassigned" + "\t0" * 16 + "\n")
        for name in ("quanti/genes.counts.tsv", "quanti/genes.tpm.tsv", "de/normalized_counts.tsv"):
            self.put(name, "gene_id\t" + "\t".join(self.samples) + "\nG1" + "\t1" * 16 + "\nG2" + "\t1" * 16 + "\n")
        de = ("gene_id\tpadj\tlog2FoldChange\tlog2FoldChange_shrunk\tsignificant\tis_DEG\tregulation\t"
              "is_DEG_shrunk\tregulation_shrunk\nG1\t0.001\t2\t0.9\tTRUE\tTRUE\tup\tFALSE\tnot_DEG\n"
              "G2\t1\t-1\t-1\tFALSE\tFALSE\tnot_DEG\tFALSE\tnot_DEG\n")
        self.put("de/contrasts/B_vs_A.tsv", de)
        self.volcano()
        self.put("de/de_results.tsv", "contrast_id\tfactor\tnumerator\tdenominator\tgene_id\n"
                 "B_vs_A\tcondition\tB\tA\tG1\nB_vs_A\tcondition\tB\tA\tG2\n")
        self.put("reference/genes.longest_cds.pep.fa", ">G1\nMA\n>G2\nMG\n")
        self.put("reference/protein_selection.tsv", "gene_id\nG1\nG2\n")
        for n, source in enumerate(("eggnog5", "eggnog7"), start=1):
            self.put(f"annotations/{source}/genes.emapper.annotations",
                     "#query\tGOs\nG1\t-\n" + ("G2\t-\n" if n == 2 else ""))
            self.put(f"annotations/{source}/orgdb/annotation_stats.tsv",
                     "Database\tAnnotated_Genes\tCoding_Genes\n" +
                     "".join(f"{db}\t{n}\t2\n" for db in ("EggNOG", "GO", "KEGG_KO", "KEGG_Pathway", "COG")))
        self.snapshot()

    def volcano(self, shrunk=False):
        self.put("de/gene_names.tsv","gene_id\tgene_name\tsource\nG1\tFirst\tmapping\nG2\tG2\tgene_id\n")
        folder = "de/deg/B_vs_A/volcano."
        for ext in ("pdf","png","svg"):
            self.put(folder + ext, "fixture")
        suffix, n = ("_shrunk",0) if shrunk else ("",1)
        self.put(folder+"summary.tsv",
                 "contrast_id\tmethod\tlabels\tannotation_source\tcollection\teffect_column\tadjusted_column\t"
                 "alpha\tmin_abs_log2fc\ttested\texcluded\tnegative\tpositive\n" +
                 f"B_vs_A\tgene\t{n}\t\t\tlog2FoldChange{suffix}\tpadj\t0.05\t1\t2\t0\t0\t{n}\n")
        self.put(folder+"labels.tsv","id\tname\tdirection\trank\teffect\tadjusted_p\n" +
                 ("G1\tFirst\tup\t1\t2\t0.001\n" if n else ""))

    def test_volcano_mismatch(self):
        tags = self.results/"de/deg/B_vs_A/volcano.labels.tsv"
        self.put(tags, tags.read_text().replace("First", "Wrong"))
        self.assertIn("label mismatch for G1", self.invoke(code=1))
        self.volcano()
        (self.results/"de/deg/B_vs_A/volcano.png").unlink()
        self.assertIn("missing or empty",self.invoke(code=1))

    def put(self, path, content):
        path = self.results / path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
        return path

    def snapshot(self):
        cfg = self.put(self.project / "config.yaml", yaml.safe_dump(self.config))
        files = {key: self.project / self.config[key] for key in ("samples", "contrasts")}
        files.update({"config": cfg, "pixi.lock": ROOT / "pixi.lock"})
        record = {"mode": "all", "status": "success",
                  "sha256": {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in files.items()}}
        self.put("provenance/run1/manifest.json", json.dumps(record))

    def invoke(self, *args, command="check_quality.sh", code=0):
        proc = subprocess.run(["bash", str(ROOT / command), *args], cwd=self.project, text=True,
                              capture_output=True)
        self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)
        return proc.stdout + proc.stderr

    def test_complete_report_and_read_only_core(self):
        self.invoke(self.project, command="check_run.sh")
        self.assertFalse(self.report.exists())
        self.invoke("--config", self.project / "config.yaml", "--strict")
        summary = json.loads((self.report / "summary.json").read_text())
        self.assertEqual(summary["status"], "PASS")
        with (self.report / "eggnog_comparison.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), 5)
        self.assertEqual(float(rows[0]["delta_7_minus_5"]), 0.5)
        self.assertIn("up=1 down=0", (self.report / "quality.tsv").read_text())

    def test_coverage_respects_annotation_selection(self):
        for source in ("eggnog5", "eggnog7", "none"):
            with self.subTest(source=source):
                self.config["annotation_mode"] = source
                self.snapshot()
                absent = []
                for name in ("eggnog5", "eggnog7"):
                    if name != source:
                        directory = self.results / "annotations" / name
                        directory.rename(self.project / name)
                        absent.append(directory)
                self.invoke("--strict")
                with (self.report / "eggnog_comparison.tsv").open() as stream:
                    coverage = list(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual(len(coverage), 0 if source == "none" else 5)
                for row in coverage:
                    self.assertEqual(row["delta_7_minus_5"], "")
                    self.assertTrue(row[source + "_genes"])
                    self.assertEqual(row[absent[0].name + "_genes"], "")
                for directory in absent:
                    (self.project / directory.name).rename(directory)

    def test_stale_ids_and_error_after_completion(self):
        self.log.write_text("Nothing to be done\nWorkflowError: failed\n")
        (self.results / "aligned/S00.bam").rename(self.results / "aligned/stale.bam")
        (self.results / "de/contrasts/B_vs_A.tsv").rename(self.results / "de/contrasts/old.tsv")
        text = self.invoke(command="check_run.sh", code=1)
        for issue in ("WorkflowError", "stale", "old", "S00", "B_vs_A"):
            self.assertIn(issue, text)

    def test_core_only_uses_core_manifest_and_checks_deg(self):
        manifest = self.results / "provenance/run1/manifest.json"
        self.put(manifest, json.dumps({**json.loads(manifest.read_text()), "mode": "core"}))
        (self.results / "annotations").rename(self.project / "unused")
        self.invoke("--core-only", "--strict")
        self.assertEqual(json.loads((self.report / "summary.json").read_text())["scope"], "core")
        path = self.results / "de/contrasts/B_vs_A.tsv"
        self.put(path, path.read_text().replace("\tup\t", "\tdown\t"))
        self.assertIn("classification mismatch", self.invoke("--core-only", code=1))

    def test_counts_and_contrast_identity(self):
        matrix = self.results / "quanti/genes.counts.tsv"
        self.put(matrix, matrix.read_text().replace("G1\t1", "G1\t3", 1))
        combined = self.results / "de/de_results.tsv"
        self.put(combined, combined.read_text().replace("\tB\tA\t", "\tA\tB\t"))
        text = self.invoke(code=1)
        self.assertIn("raw count sum", text)
        self.assertIn("contrast mismatch", text)

    def test_corrupt_inputs_report_independent_failures(self):
        self.put(self.project / "S00.2.fq", "@X/2\nAC\n+\nII\n@Z/2\nTG\n+\nII\n")
        self.put("clean/S01_2.fastp.fq.gz", gzip.compress(b"@X/2\nAC\n+\nII\n")[:-4])
        self.put("qc/fastp/S02.fastp.json", "{")
        self.put("aligned/S03.hisat2.log", "101% overall alignment rate\n")
        self.put("quanti/featureCounts.txt.summary", "Status\twrong.bam\nAssigned\t0\n")
        self.put("quanti/genes.tpm.tsv", "gene_id\tbad\nX\t1\n")
        self.put("de/pca_scores.tsv", "sample_id\tcondition\tPC1\tPC2\nmissing\tA\t1\t2\n")
        self.put("annotations/eggnog7/genes.emapper.annotations", "#query\tGO\nG9\t-\n")
        self.invoke(code=1)
        summary = json.loads((self.report / "summary.json").read_text())
        failed = {r["check"] for r in summary["checks"] if r["status"] == "FAIL"}
        self.assertTrue({"raw FASTQ", "clean FASTQ", "fastp", "HISAT2", "featureCounts", "TPM", "PCA", "annotation"} <= failed)

    def test_warning_thresholds_and_provenance(self):
        self.config["quality"]["alignment"] = [0.7, 0.95]
        self.config["differential_expression"] = {"lfc_source": "shrunk"}
        self.volcano(shrunk=True)
        self.put(self.project / "config.yaml", yaml.safe_dump(self.config))
        self.put("provenance/partial/manifest.json", '{"mode":"wgcna","status":"success"}')
        text = self.invoke()
        self.assertIn("[WARNING] alignment", text)
        self.assertIn("changed: config", text)
        self.assertIn("up=0 down=0", text)
        self.invoke("--strict", code=1)
        self.config["quality"]["alignment"] = [0.95, 0.98]
        self.snapshot()
        self.assertIn("[FAIL] alignment", self.invoke(code=1))
        self.config["quality"]["alignment"] = [0.99, 0.95]
        self.snapshot()
        self.assertIn("quality.alignment", self.invoke(code=1))

    def test_sampled_prefix_and_reversed_mate(self):
        self.config["quality"]["fastq_pairs"] = 1
        self.snapshot()
        self.assertIn("prefix only", self.invoke("--strict"))
        self.put(self.project / "S00.1.fq", "@X/2\nAC\n+\nII\n")
        self.assertIn("reversed mate", self.invoke(code=1))

    def test_unavailable_snapshot_and_placeholder_pca(self):
        (self.results / "provenance").rename(self.project / "archived")
        self.put("de/pca_scores.tsv", "sample_id\tcondition\tPC1\tPC2\n")
        text = self.invoke()
        self.assertIn("[WARNING] PCA", text)
        self.assertIn("[WARNING] provenance", text)
        self.assertNotIn("[FAIL]", text)

    def test_report_does_not_follow_symlink(self):
        destination = self.project / "other"
        destination.mkdir()
        self.report.symlink_to(destination, target_is_directory=True)
        self.assertIn("refusing symlink", self.invoke(code=1))
        self.assertEqual(list(destination.iterdir()), [])

    def test_optional_ora_and_wgcna(self):
        self.config["enrichment"] = {"enabled": True, "annotation_sources": ["eggnog5"], "comparisons": ["B_vs_A"]}
        self.config["wgcna"] = {"enabled": True, "exclude_samples": ["S15"]}
        self.snapshot()
        base = "enrichment/eggnog5/B_vs_A"
        summary = ("mode\tanalysis\teligible_de_genes\tinput_genes\tbackground_genes\t"
                   "foreground_genes\ttested_terms\tsignificant_terms\tstatus\n")
        for mode in ("all", "up", "down"):
            for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG"):
                summary += f"{mode}\t{analysis}\t2\t1\t2\t1\t1\t0\tok\n"
                self.put(f"{base}/{mode}/{analysis}/foreground.tsv", "gene_id\nG1\n")
                self.put(f"{base}/{mode}/{analysis}/all.tsv", "ID\nGO:1\n")
                self.put(f"{base}/{mode}/{analysis}/significant.tsv", "ID\n")
        self.put(f"{base}/summary.tsv", summary)
        for name in ("samples_used", "module_eigengenes", "trait_values"):
            self.put(f"wgcna/{name}.tsv", "sample_id\ttrait1\n" +
                     "".join(f"{s}\t{i}\n" for i, s in enumerate(self.samples[:-1])))
        self.put("wgcna/module_sizes.tsv", "module\tgene_count\nblue\t2\n")
        self.put("wgcna/module_genes.tsv", "gene_id\tmodule\nG1\tblue\nG2\tblue\n")
        self.put("wgcna/module_trait_correlations.tsv",
                 "module\ttrait\tcorrelation\tpadj\tn_samples\nblue\ttrait1\t0.2\t0.12\t15\n")
        self.put("wgcna/soft_threshold.tsv", "Power\tSFT.R.sq\n1\t0.4\n2\t0.9\n")
        self.invoke("--strict")
        self.put("wgcna/soft_threshold.tsv", "Power\tSFT.R.sq\n1\t0.4\n2\t0.8\n")
        self.put(f"{base}/summary.tsv", summary.replace("all\tGO_BP\t2\t1\t2\t1\t1\t0\tok",
                                                        "all\tGO_BP\t2\t0\t2\t0\t0\t0\tempty_foreground"))
        self.put(f"{base}/all/GO_BP/foreground.tsv", "gene_id\n")
        self.put(f"{base}/all/GO_BP/all.tsv", "ID\n")
        text = self.invoke()
        self.assertIn("[WARNING] ORA", text)
        self.assertIn("[WARNING] WGCNA", text)
        self.put("wgcna/module_sizes.tsv", "module\tgene_count\nblue\t12\n")
        self.put(f"{base}/down/KEGG/foreground.tsv", "gene_id\n")
        text = self.invoke(code=1)
        self.assertIn("[FAIL] WGCNA", text)
        self.assertIn("[FAIL] ORA", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
