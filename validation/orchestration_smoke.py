"""Development only: real Snakemake, simulated bioinformatics executables.

Scheduling tests check 27 samples / 72 contrasts, paths and CLI contracts with substitutes.
Configuration changes must rerun affected jobs even when the shell reads config directly.
A separate test executes the real R matrix adapter, original Perl and edgeR to verify expression values.
Run with a Python containing snakemake==9.25.1 and PyYAML.
"""
import csv
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import tempfile
import unittest
import yaml
from pixi_fixture import copy_source

ROOT = Path(__file__).resolve().parents[1]


class Workflow(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="bookstyle-dag-")
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        # 正式模板另复制到含空格路径；其旁边没有旧模板，验证运行时不借用旧目录。
        self.template = self.base / "template source with spaces"
        copy_source(self.template)
        self.project = self.base / "project with spaces"
        self.project.mkdir()
        self.bin = self.base / "bin"
        self.bin.mkdir()
        for name in ("fastqc", "fastp", "featureCounts", "multiqc", "gffread", "hisat2-build", "hisat2", "samtools", "Rscript", "emapper.py"):
            (self.bin / name).symlink_to(ROOT / "validation/mock_workflow_tools.py")
        (self.bin / "python").write_text("#!/bin/bash\nexec " + shlex.quote(sys.executable) + ' "$@"\n')
        (self.bin / "python").chmod(0o755)
        (self.bin / "snakemake").symlink_to(Path(sys.executable).parent / "snakemake")
        self.env = dict(os.environ, PATH=str(self.bin) + os.pathsep + os.environ["PATH"])
        # Keep the real Pixi wrapper contract but instrument only the scheduling fixtures.
        pixi = self.bin / "pixi"
        pixi.write_text("""#!/usr/bin/env bash
set -euo pipefail
[[ $1 == shell-hook && $2 == --manifest-path && -f $3 && $4 == --environment && $6 == --shell && $7 == bash && $8 == --as-is ]]
printf 'export MOCK_ENV=%q\\n' "$5"
""")
        pixi.chmod(0o755)
        self.env.update(PIXI_BIN=str(pixi), REAL_RSCRIPT=str(ROOT / ".pixi/envs/r/bin/Rscript"))
        self.tool_log = self.base / "tool_calls.jsonl"
        self.env["MOCK_TOOL_LOG"] = str(self.tool_log)
        self.config = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
        self.config["annotation_mode"] = "both"  # Exercise both reference annotation branches.
        self.config.update(project_id="smoke", library_type="unstranded")
        self.config["resources"]["tmp_dir"] = "work"
        self.config["reference"].update(genome="genome.fa", annotation="genes.gff3", annotation_format="gff3", tax_id=4530, genus="Oryza", species="sativa")
        self.config["orgdb"].update(author="Test", maintainer="Test <test@example.org>")
        self.config["eggnog5"]["database_dir"] = "db5"
        self.config["eggnog7"].update(database_dir="db7", scratch_dir="scratch7")
        self.groups = [f"{prefix}_{level}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3)]
        self.samples = [f"{prefix}-{level}-{rep}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3) for rep in (1, 2, 3)]
        self.config["venn"].update(enabled=True, plots={"three": ["LL_1_vs_NL_1", "LL_2_vs_NL_2", "LL_3_vs_NL_3"],
                                                       "nine": [f"{num}_vs_{den}" for num, den in list(itertools.permutations(self.groups, 2))[:9]]})
        (self.project / "genome.fa").write_text(">chr1\n" + "ATG" * 40 + "\n")
        (self.project / "genes.gff3").write_text("##gff-version 3\n" + "".join(
            f"chr1\ttest\t{kind}\t{start}\t{start + 8}\t.\t+\t{phase}\t{attrs}\n"
            for gene, start in (("gene1", 1), ("gene2", 20))
            for kind, phase, attrs in (("gene", ".", f"ID={gene}"), ("mRNA", ".", f"ID={gene}.t1;Parent={gene}"),
                                      ("exon", ".", f"Parent={gene}.t1"), ("CDS", "0", f"Parent={gene}.t1"))))
        samples = self.samples
        for sample in samples:
            for mate in (1, 2):
                (self.project / f"{sample}_{mate}.fq.gz").write_bytes(gzip.compress(b"@r\nATGC\n+\nIIII\n"))
        with (self.project / "samples.tsv").open("w") as handle:
            handle.write("sample_id\tread1\tread2\tcondition\n")
            for sample in samples:
                handle.write(f"{sample}\t{sample}_1.fq.gz\t{sample}_2.fq.gz\t" + "_".join(sample.split("-")[:2]) + "\n")
        with (self.project / "contrasts.tsv").open("w") as handle:
            handle.write("contrast_id\tfactor\tnumerator\tdenominator\n")
            for num, den in itertools.permutations(self.groups, 2):
                handle.write(f"{num}_vs_{den}\tcondition\t{num}\t{den}\n")
        dbfiles = {"db5": ["eggnog.db", "eggnog.taxa.db", "eggnog_proteins.dmnd"],
                   "db7": ["eggnog.db", "eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl", "go-basic.obo", "eggnog_proteins.dmnd"] +
                   ["mmseqs/mmseqs.db" + suffix for suffix in ("", ".dbtype", ".index", ".lookup", ".source", "_h", "_h.dbtype", "_h.index")]}
        for folder, names in dbfiles.items():
            for name in names:
                path = self.project / folder / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("SIMULATED DATABASE\n")

    def run_workflow(self, *options, success=True):
        config = self.project / "config.yaml"
        config.write_text(yaml.safe_dump(self.config))
        result = subprocess.run(["bash", str(self.template / "run.sh"), "--config", str(config),
                                 *options],
                                cwd=self.base, env=self.env, text=True, capture_output=True)
        if bool(result.returncode == 0) != success:
            logs = "\n".join(f"{p.name}:\n{p.read_text()}" for p in (self.project / "logs").glob("*.log"))
            self.fail(result.stdout + result.stderr + logs)
        return result.stdout + result.stderr

    def tool_calls(self):
        return [json.loads(line) for line in self.tool_log.read_text().splitlines()] if self.tool_log.exists() else []

    def calls_of(self, calls, tool, script=None):
        return [call for call in calls if call["tool"] == tool and
                (script is None or Path(call["args"][0]).name == script)]

    def test_complete_diamond_csi_and_resume(self):
        self.run_workflow("--cores", "8", "--memory-gb", "128", "--dry-run")
        self.assertFalse((self.project / "results").exists())
        self.run_workflow("--cores", "8", "--memory-gb", "128")
        initial_calls = self.tool_calls()
        fastqc = self.calls_of(initial_calls, "fastqc")
        self.assertEqual(len(fastqc), 54)
        self.assertEqual(sum(Path(call["args"][call["args"].index("--outdir") + 1]).name == "raw" for call in fastqc), 27)
        self.assertEqual(sum(Path(call["args"][call["args"].index("--outdir") + 1]).name == "clean" for call in fastqc), 27)
        # 从实际命令顺序核查每个样本 raw QC → trim → clean QC → alignment。
        for sid in self.samples:
            events = []
            for number, call in enumerate(initial_calls):
                arguments = call["args"]
                if call["tool"] == "fastqc" and Path(arguments[-1]).name.startswith(sid + "_2."):
                    events.append((Path(arguments[arguments.index("--outdir") + 1]).name, number))
                elif call["tool"] == "fastp" and Path(arguments[arguments.index("--out1") + 1]).name.startswith(sid + "_1."):
                    events.append(("trim", number))
                elif call["tool"] == "hisat2" and "-1" in arguments and Path(arguments[arguments.index("-1") + 1]).name.startswith(sid + "_1."):
                    events.append(("align", number))
            self.assertEqual([kind for kind, number in events], ["raw", "trim", "clean", "align"], sid)
        self.assertTrue((self.project / "results/aligned/LL-1-1.bam.csi").exists())
        # 官方 fastp JSON 是 MultiQC 的解析输入；新版保留它，方便汇总续跑。
        for sid in self.samples:
            for extension in ("html", "json"):
                self.assertTrue((self.project / f"results/qc/fastp/{sid}.fastp.{extension}").is_file())
        self.assertTrue((self.project / "results/venn/nine/all/upset.pdf").exists())
        self.assertTrue((self.project / "results/venn/three/all/venn.pdf").exists())
        for name in ("genes.counts.tsv", "genes.tpm.tsv", "genes.cpm.tsv", "genes.TMM.TPM.tsv", "genes.legacy.TMM.CPM.tsv"):
            header = (self.project / "results/quanti" / name).read_text().splitlines()[0]
            self.assertEqual(header.split("\t"), ["gene_id"] + self.samples)
        self.assertIn("Nothing to be done", self.run_workflow("--cores", "8", "--memory-gb", "128"))
        self.run_workflow("--venn-only", "--dry-run")
        self.run_workflow("--eggnog7-only", "--dry-run")
        self.run_workflow("--orgdb-only", "both", "--dry-run")
        removed = self.project / "results/venn/nine/all/regions_named"
        shutil.rmtree(removed)
        self.run_workflow("--venn-only")
        self.assertTrue(removed.is_dir())

    def test_direct_config_parameters_trigger_only_affected_rules(self):
        # 真正运行一次以建立 Snakemake 的元数据，再改配置；不能靠强制执行验证重跑。
        options = ("--cores", "8", "--memory-gb", "128")
        self.run_workflow(*options)
        self.assertIn("Nothing to be done", self.run_workflow(*options))

        self.config["fastp"]["length_required"] = 20
        self.env["MOCK_EXPECT_FASTP_LENGTH"] = "20"
        before = len(self.tool_calls())
        dryrun = self.run_workflow(*options, "--dry-run")
        self.assertIn("Params have changed", dryrun)
        self.assertIn("trim_reads", dryrun)
        self.assertEqual(self.tool_calls()[before:], [], "dry-run must not execute scientific commands")
        self.run_workflow(*options)
        calls = self.tool_calls()[before:]
        self.assertEqual(len(self.calls_of(calls, "fastp")), 27)
        self.assertEqual(len(self.calls_of(calls, "fastqc")), 27)
        self.assertTrue(all(Path(call["args"][call["args"].index("--outdir") + 1]).name == "clean"
                            for call in self.calls_of(calls, "fastqc")))
        self.assertEqual(len(self.calls_of(calls, "hisat2")), 27)
        self.assertEqual(len(self.calls_of(calls, "featureCounts")), 1)
        self.assertEqual(len(self.calls_of(calls, "Rscript", "run_deseq2.R")), 1)
        self.assertFalse(self.calls_of(calls, "gffread"))
        self.assertFalse(self.calls_of(calls, "emapper.py"))

        self.config["featurecounts"].update(min_mapq=20, primary_only=False)
        self.env.update(MOCK_EXPECT_FEATURECOUNTS_MAPQ="20", MOCK_EXPECT_FEATURECOUNTS_PRIMARY="false")
        before = len(self.tool_calls())
        dryrun = self.run_workflow(*options, "--dry-run")
        self.assertIn("Params have changed", dryrun)
        self.assertIn("feature_counts", dryrun)
        self.run_workflow(*options)
        calls = self.tool_calls()[before:]
        self.assertEqual(len(self.calls_of(calls, "featureCounts")), 1)
        self.assertEqual(len(self.calls_of(calls, "Rscript", "run_deseq2.R")), 1)
        for tool in ("fastp", "fastqc", "hisat2", "gffread", "emapper.py"):
            self.assertFalse(self.calls_of(calls, tool), tool)

        self.config["differential_expression"]["alpha"] = 0.01
        self.env["MOCK_EXPECT_DE_ALPHA"] = "0.01"
        before = len(self.tool_calls())
        dryrun = self.run_workflow(*options, "--dry-run")
        self.assertIn("Params have changed", dryrun)
        self.assertIn("differential_expression", dryrun)
        self.run_workflow(*options)
        calls = self.tool_calls()[before:]
        self.assertEqual(len(self.calls_of(calls, "Rscript", "run_deseq2.R")), 1)
        for script in ("expression_matrices.R", "normalize_counts.R", "emapperx.R"):
            self.assertFalse(self.calls_of(calls, "Rscript", script), script)
        for tool in ("fastp", "fastqc", "hisat2", "featureCounts", "emapper.py"):
            self.assertFalse(self.calls_of(calls, tool), tool)
        self.assertIn("Nothing to be done", self.run_workflow(*options))

    def test_mmseqs_bai_single_core_and_rf(self):
        self.config.update(bam_index_format="bai", library_type="RF")
        self.env["MOCK_EXPECT_LIBRARY_TYPE"] = "RF"
        self.config["eggnog7"]["search_method"] = "mmseqs"
        self.run_workflow("--cores", "1", "--memory-gb", "128")
        self.assertTrue((self.project / "results/aligned/LL-1-1.bam.bai").exists())
        log = (self.project / "logs/LL-1-1.alignment.log").read_text()
        self.assertIn("total=1", log)
        self.assertFalse(list((self.project / "scratch7").glob("eggnog7.*")))
        bam_hashes = self.hashes("results/aligned/*.bam")
        before = len(self.tool_calls())
        self.config["bam_index_format"] = "csi"
        self.run_workflow("--cores", "1", "--memory-gb", "128")
        calls = self.tool_calls()[before:]
        self.assertEqual(self.hashes("results/aligned/*.bam"), bam_hashes)
        self.assertFalse(self.calls_of(calls, "hisat2"))
        self.assertEqual(len(self.calls_of(calls, "samtools")), 27)
        self.assertTrue(all(call["args"][0] == "index" for call in self.calls_of(calls, "samtools")))
        self.assertFalse(self.calls_of(calls, "featureCounts"))
        self.assertFalse(self.calls_of(calls, "Rscript"))
        self.assertTrue((self.project / "results/aligned/LL-1-1.bam.csi").exists())
        self.assertFalse((self.project / "results/aligned/LL-1-1.bam.bai").exists())

    def test_plot_style_tracking_leaves_raw_processing_alone(self):
        # 真实 Snakemake 元数据 + 软件替身：只验证调度，不宣称替身图可发表。
        options = ("--cores", "8", "--memory-gb", "128")
        self.run_workflow(*options)
        for name in ("pca.svg", "pca.png", "sample_distances.svg", "sample_distances.png"):
            self.assertTrue((self.project / "results/de" / name).is_file())
        for version in ("eggnog5", "eggnog7"):
            folder = self.project / "results/annotations" / version / "orgdb"
            for figure in ("go_level2", "kegg_classification", "cog_classification"):
                self.assertTrue((folder / (figure + ".svg")).is_file())
                self.assertTrue((folder / (figure + ".pages/page_001.svg")).is_file())
        for label, chart in (("three", "venn"), ("nine", "upset")):
            for mode in ("all", "up", "down"):
                self.assertTrue((self.project / "results/venn" / label / mode / (chart + ".svg")).is_file())
        self.assertIn("Nothing to be done", self.run_workflow(*options))
        scientific = self.scientific_hashes()
        for change in ("configuration", "common_source"):
            before = len(self.tool_calls())
            if change == "configuration":
                self.config["plotting"]["font_size"] = 10
            else:
                style = self.template / "scripts/plot_style.R"
                style.write_text(style.read_text() + "\n# Test-only style source change.\n")
            self.run_workflow(*options)
            calls = self.tool_calls()[before:]
            for tool in ("fastqc", "fastp", "gffread", "hisat2-build", "hisat2", "samtools", "featureCounts", "emapper.py", "multiqc"):
                self.assertFalse(self.calls_of(calls, tool), (change, tool))
            self.assertFalse(self.calls_of(calls, "Rscript", "run_deseq2.R"))
            self.assertFalse(self.calls_of(calls, "Rscript", "emapperx.R"))
            self.assertFalse(self.calls_of(calls, "Rscript", "sample_statistics.R"))
            self.assertFalse(self.calls_of(calls, "Rscript", "contrast_tables.R"))
            self.assertEqual(len(self.calls_of(calls, "Rscript", "plot_deseq2.R")), 1)
            self.assertEqual(len(self.calls_of(calls, "Rscript", "plot_orgdb.R")), 2)
            self.assertEqual(self.scientific_hashes(), scientific)
            self.assertEqual(len(self.calls_of(calls, "Rscript", "plot_deg_venn.R")), 2)
            self.assertFalse(self.calls_of(calls, "Rscript", "normalize_counts.R"))
            self.assertIn("Nothing to be done", self.run_workflow(*options))

    def hashes(self, pattern):
        return {str(path.relative_to(self.project)): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in self.project.glob(pattern) if path.is_file()}

    def scientific_hashes(self):
        result = {}
        for pattern in ("results/de/*.tsv", "results/de/*.rds", "results/de/contrasts/*.tsv",
                        "results/de/deg/*/*.tsv", "results/de/deg/*/*.rds",
                        "results/annotations/*/orgdb/*.tsv", "results/annotations/*/orgdb/*.tar.gz",
                        "results/annotations/*/orgdb/R_Library/**/*"):
            result.update(self.hashes(pattern))
        # Exclude the volcano rendering cache and its two display tables only.
        result = {p: h for p,h in result.items() if Path(p).name not in
                  {"volcano.points.rds","volcano.summary.tsv","volcano.labels.tsv"}}
        self.assertTrue(result)
        return result

    def test_plot_failure_preserves_science_and_resumes_plots(self):
        options = ("--cores", "8", "--memory-gb", "128")
        self.run_workflow(*options)
        scientific = self.scientific_hashes()
        # Delete only a plot to trigger each new rule; native failed-log reporting
        # must expose a marker printed exclusively inside the redirected tool log.
        self.assertIn("results/de/sample_correlations.tsv", scientific)
        self.assertIn("results/de/pca_scores.tsv", scientific)
        volcano = next((self.project / "results/de/deg").glob("*/volcano.pdf"))
        self.assertIn(str(volcano.parent.relative_to(self.project) / "all.tsv"), scientific)
        for script, output in (("plot_deseq2.R", "results/de/pca.pdf"),
                               ("de_figures.R", str(volcano.with_name("heatmap.pdf").relative_to(self.project))),
                               ("volcano.R", str(volcano.relative_to(self.project))),
                               ("plot_orgdb.R", "results/annotations/eggnog5/orgdb/go_level2.pdf")):
            (self.project / output).unlink()
            self.env["MOCK_FAIL_PLOT"] = script
            failed = self.run_workflow(*options, success=False)
            self.assertIn("MOCK_PLOT_FAILURE_MARKER", failed)
            self.assertEqual(self.scientific_hashes(), scientific)
            self.env.pop("MOCK_FAIL_PLOT")
            before = len(self.tool_calls())
            self.run_workflow(*options)
            calls = self.tool_calls()[before:]
            self.assertEqual(len(self.calls_of(calls, "Rscript", script)), 2 if script=="volcano.R" else 1)
            if script == "volcano.R":
                plans = [json.loads(call["args"][call["args"].index("--plan")+1]) for call in calls]
                self.assertEqual([job["kind"] for job in plans], ["single", "panels"])
                self.assertEqual(plans[0]["contrast"], volcano.parent.name)
            self.assertTrue(all((call["tool"] == "Rscript" and Path(call["args"][0]).name == script)
                                for call in calls), calls)
            self.assertEqual(self.scientific_hashes(), scientific)
        self.assertIn("Nothing to be done", self.run_workflow(*options))

    def test_index_failure_preserves_bam_and_resumes_index(self):
        options = ("--cores", "8", "--memory-gb", "128")
        self.run_workflow(*options)
        bam_hashes = self.hashes("results/aligned/*.bam")
        scientific = self.scientific_hashes()
        (self.project / "results/aligned/LL-1-1.bam.csi").unlink()
        self.env["MOCK_FAIL_INDEX"] = "LL-1-1.bam"
        failed = self.run_workflow(*options, success=False)
        self.assertIn("MOCK_INDEX_FAILURE_MARKER", failed)
        self.assertEqual(self.hashes("results/aligned/*.bam"), bam_hashes)
        self.assertEqual(self.scientific_hashes(), scientific)
        self.env.pop("MOCK_FAIL_INDEX")
        before = len(self.tool_calls())
        self.run_workflow(*options)
        calls = self.tool_calls()[before:]
        self.assertEqual(len(self.calls_of(calls, "samtools")), 1)
        self.assertEqual(self.calls_of(calls, "samtools")[0]["args"][0], "index")
        self.assertFalse(self.calls_of(calls, "hisat2"))
        self.assertFalse(self.calls_of(calls, "featureCounts"))
        self.assertFalse(self.calls_of(calls, "Rscript"))
        self.assertEqual(self.hashes("results/aligned/*.bam"), bam_hashes)
        self.assertTrue((self.project / "logs/LL-1-1.index.log").is_file())

    def test_annotation_partial_modes_include_plotting(self):
        options = ("--cores", "8", "--memory-gb", "128")
        self.run_workflow(*options)
        for mode, versions in ((("--eggnog7-only",), ("eggnog7",)),
                               (("--orgdb-only", "eggnog5"), ("eggnog5",)),
                               (("--orgdb-only", "both"), ("eggnog5", "eggnog7"))):
            for version in versions:
                (self.project / f"results/annotations/{version}/orgdb/go_level2.pdf").unlink()
            before = len(self.tool_calls())
            self.run_workflow(*options, *mode)
            calls = self.tool_calls()[before:]
            self.assertEqual(len(self.calls_of(calls, "Rscript", "plot_orgdb.R")), len(versions))
            self.assertFalse(self.calls_of(calls, "Rscript", "emapperx.R"))
            self.assertFalse(self.calls_of(calls, "emapper.py"))
            for version in versions:
                self.assertTrue((self.project / f"results/annotations/{version}/orgdb/go_level2.pdf").is_file())

    def test_missing_input_is_reported_by_snakemake(self):
        (self.project / "LL-1-1_1.fq.gz").unlink()
        path = self.project / "config.yaml"
        path.write_text(yaml.safe_dump(self.config))
        result = subprocess.run(["bash", str(self.template / "run.sh"), "--config", str(path),
                                 "--dry-run"],
                                cwd=self.base, env=self.env, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("MissingInputException", result.stdout + result.stderr)

    def test_real_r_matrix_and_perl_legacy_rules(self):
        real_rscript = self.env["REAL_RSCRIPT"]
        (self.bin / "Rscript").unlink()
        (self.bin / "Rscript").write_text('#!/bin/bash\nexec ' + shlex.quote(real_rscript) + ' "$@"\n')
        (self.bin / "Rscript").chmod(0o755)
        quanti = self.project / "results/quanti"
        quanti.mkdir(parents=True)
        expected = {}
        bamfiles = [f"results/aligned/{sid}.bam" for sid in self.samples]
        for sid in self.samples:
            counts = [20 + j * 3 + int(sid[-1]) for j in range(30)]
            counts[0] *= 15 if sid.startswith("LL") else 1
            lengths = [100 + j * 15 for j in range(30)]
            rates = [n / length for n, length in zip(counts, lengths)]
            tpm_values = [rate / sum(rates) * 1e6 for rate in rates]
            expected[sid] = {f"g{j:02d}": {"counts": n, "tpm": tpm, "cpm": n / sum(counts) * 1e6}
                             for j, (n, tpm) in enumerate(zip(counts, tpm_values))}
        with (quanti / "featureCounts.txt").open("w") as handle:
            handle.write("# Program:featureCounts v2.1.1; TEST fixture\nGeneid\tChr\tStart\tEnd\tStrand\tLength\t" + "\t".join(bamfiles) + "\n")
            for j, length in enumerate(lengths):
                handle.write(f"g{j:02d}\tchr1\t1\t{length}\t+\t{length}\t" +
                             "\t".join(str(expected[sid][f"g{j:02d}"]["counts"]) for sid in self.samples) + "\n")
        (quanti / "featureCounts.txt.summary").write_text("Status\t" + "\t".join(bamfiles) + "\nAssigned\t" +
                "\t".join(str(sum(g["counts"] for g in expected[sid].values())) for sid in self.samples) + "\n")
        cfg = self.project / "config.yaml"
        cfg.write_text(yaml.safe_dump(self.config))
        output_names = ["genes.counts.tsv", "genes.tpm.tsv", "genes.cpm.tsv", "gene_lengths.tsv",
                        "genes.TMM.TPM.tsv", "genes.legacy.TMM.CPM.tsv", "legacy_tmm_tpm_factors.tsv", "legacy_tmm_cpm_factors.tsv"]
        result = subprocess.run([str(self.bin / "snakemake"), "--snakefile", str(self.template / "Snakefile"),
                                 "--configfile", str(cfg), "--directory", str(self.project), "--cores", "1",
                                 "--config", f"_config_path={cfg}", f"_pixi={self.bin / 'pixi'}",
                                 f"_pixi_manifest={self.template / 'pixi.toml'}", "--allowed-rules", "expression_matrices", "legacy_expression_scaling", "--",
                                 *["results/quanti/" + name for name in output_names]],
                                cwd=self.base, env=self.env, text=True, capture_output=True)
        log = self.project / "logs/expression_matrices.log"
        diagnostic = result.stdout + result.stderr + (log.read_text() if log.exists() else "")
        self.assertEqual(result.returncode, 0, diagnostic)
        # The unchanged Perl uses hash iteration: align rows by gene_id, not position.
        for metric in ("counts", "tpm", "cpm"):
            with (quanti / f"genes.{metric}.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual({row["gene_id"] for row in rows}, set(expected[self.samples[0]]))
            for row in rows:
                for sid in expected:
                    self.assertAlmostEqual(float(row[sid]), expected[sid][row["gene_id"]][metric], places=7)
        for metric, filename in (("tpm", "genes.TMM.TPM.tsv"), ("cpm", "genes.legacy.TMM.CPM.tsv")):
            with (quanti / f"legacy_tmm_{metric}_factors.tsv").open() as handle:
                factors = {row["sample_id"]: float(row["normalization_factor"])
                           for row in csv.DictReader(handle, delimiter="\t")}
            self.assertEqual(set(factors), set(expected))
            with (quanti / filename).open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual({row["gene_id"] for row in rows}, set(expected[self.samples[0]]))
            for row in rows:
                for sid in expected:
                    value = expected[sid][row["gene_id"]][metric] / factors[sid]
                    self.assertLessEqual(abs(float(row[sid]) - value), 0.00051)


if __name__ == "__main__":
    unittest.main(verbosity=2)
