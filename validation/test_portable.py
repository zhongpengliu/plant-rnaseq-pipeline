"""v27 one-source projects, safe discovery, selective annotation and portable delivery."""
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import yaml
import orchestration_smoke

ROOT = Path(__file__).resolve().parents[1]


class Project(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="portable project ")
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.p = self.base / "study with spaces"
        self.raw = self.p / "原始数据"

    def call(self, name, *args, error=False):
        result = subprocess.run(["bash",ROOT/name,*args], cwd=self.base, capture_output=True,text=True)
        out = result.stdout + result.stderr
        self.assertEqual(bool(result.returncode),error,out)
        return out

    def test_manifest_copy_and_existing(self):
        self.call("new_project.sh","--dry-run",self.p)
        self.assertFalse(self.p.exists())
        self.raw.mkdir(parents=True)
        data = self.raw/"x.fq"
        data.write_bytes(b"test\n")
        (self.p/"samples.tsv").write_text("retain this\n")
        self.call("new_project.sh", self.p, error=True)
        self.call("new_project.sh", "--existing", self.p)
        src = self.p/"pipeline"
        subprocess.run(["sha256sum","-c","--quiet","SHA256SUMS.txt"],check=True,cwd=src)
        for name in (".git",".pixi","results","tools/pixi","config.yaml","final_results"):
            self.assertFalse((src/name).exists(),name)
        self.assertEqual((src/"VERSION").read_text().strip(),"27")
        config = self.p/"config.yaml"
        settings = yaml.safe_load(config.read_text())
        self.assertEqual(settings["annotation_mode"],"none")
        self.assertEqual(settings["venn"]["plots"],{})
        self.assertFalse(settings["wgcna"]["hub"]["enabled"])
        self.assertEqual(settings["differential_expression"]["prefilter"]["min_total"],21)
        config.write_text("keep\n")
        self.call("new_project.sh","--existing", self.p)
        self.call(src/"new_project.sh","--existing", self.p)
        self.assertEqual((self.p/"samples.tsv").read_text(),"retain this\n")
        self.assertEqual(data.read_bytes(),b"test\n")
        self.assertEqual(config.read_text(),"keep\n")
        second = self.base/"independent"
        self.call(src/"new_project.sh",second)
        self.assertFalse((second/"pipeline/.pixi").exists())
        self.assertNotIn("keep", (second/"config.yaml").read_text())
        self.assertFalse((second/"pipeline/pipeline").exists())
        self.assertEqual(len((second/"samples.tsv").read_text().splitlines()),1)

    def test_identical_config_defaults_and_incomplete_source(self):
        self.call("new_project.sh",self.p)
        other = self.base/"verbose"
        self.call("new_project.sh",other,"--full-comments")
        self.assertEqual(yaml.safe_load((self.p/"config.yaml").read_text()),
                         yaml.safe_load((other/"config.yaml").read_text()))
        entry = self.p/"pipeline/run.sh"
        entry.write_text("local version")
        self.assertIn("清单",self.call("new_project.sh","--existing",self.p,error=True))
        self.assertEqual(entry.read_text(),"local version")

    def test_initialize_from_project_local_source(self):
        self.call("new_project.sh", self.p)
        src = self.p / "pipeline"
        table = self.p / "contrasts.tsv"
        table.unlink()
        before = (self.p / "config.yaml").read_bytes()
        entry = src / "run.sh"
        original = entry.read_bytes()
        entry.write_text("incomplete copy")
        for flags in (["--dry-run"], []):
            self.assertIn("清单", self.call(src / "new_project.sh", "--existing", self.p, *flags, error=True))
            self.assertFalse(table.exists())
        entry.write_bytes(original)
        self.call(src / "new_project.sh", "--existing", self.p)
        self.assertTrue(table.is_file())
        self.assertEqual((self.p / "config.yaml").read_bytes(), before)
        self.assertFalse((src / "pipeline").exists())
        other = self.p / "another-source"
        src.rename(other)
        src.mkdir()
        (src / "VERSION").write_text("older")
        self.assertIn("pipeline", self.call(other / "new_project.sh", "--existing", self.p, error=True))
        self.assertEqual((src / "VERSION").read_text(), "older")

    def scan(self, *args, **kw):
        return self.call("metadata.sh","--config", self.p/"config.yaml","--raw-dir",".","--discover",*args,**kw)

    def fq(self, name):
        f = self.raw / name
        f.parent.mkdir(exist_ok=True, parents=True)
        f.write_bytes(gzip.compress(b"@sim\nATGC\n+\nIIII\n"))
        return f

    def test_names_nested_and_safe_output(self):
        self.call("new_project.sh","--config-only",self.p)
        for mate in (1,2):
            for name in (f"reads_1/S1_R{mate}_001.fastq.gz",f"S2_{mate}.fq.gz",
                         f"X01-A_12h_1.R{mate}.raw.fastq.gz",f"S3_L001_R{mate}_001.fastq.gz"):
                self.fq(name)
        (self.p/"results/clean").mkdir(parents=True)
        (self.p/"results/clean/not_a_mate.fq.gz").touch()
        draft = self.p/"metadata/samples.draft.tsv"
        self.scan("--dry-run")
        self.assertFalse(draft.exists())
        self.scan()
        with draft.open() as f:
            rows = list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual({r["sample_id"] for r in rows},{"S1","S2","S3","X01-A_12h_1"})
        self.assertTrue(all(r["condition"]=="" for r in rows))
        self.assertTrue(all((self.p/r["read1"]).exists() for r in rows))
        draft.write_text("confirmed")
        self.scan(error=True)
        self.assertEqual(draft.read_text(),"confirmed")
        self.assertEqual(len((self.p/"samples.tsv").read_text().splitlines()),1)

    def test_library_mismatch_and_technical_lanes(self):
        self.call("new_project.sh","--config-only",self.p)
        rx = r"LIB\d+-(?P<sample>(?P<condition>.+)_\d+)\.R(?P<mate>[12])\.raw\.fastq\.gz"
        self.fq("LIB02-G_1.R1.raw.fastq.gz")
        self.assertIn("缺失 R2",self.scan("--pattern",rx,error=True))
        wrong = self.fq("LIB04-G_1.R2.raw.fastq.gz")
        self.assertIn("文库", self.scan("--pattern",rx,error=True))
        wrong.rename(self.raw/"LIB02-G_1.R2.raw.fastq.gz")
        self.scan("--pattern",rx)
        self.assertIn("\tG\n", (self.p/"metadata/samples.draft.tsv").read_text())
        self.fq("S1_L001_R1_001.fastq.gz")
        self.fq("S1_L002_R2_001.fastq.gz")
        self.assertIn("多个候选",self.scan("--dry-run",error=True))

    def test_hardlinks_and_unrecognized_reads(self):
        self.call("new_project.sh","--config-only",self.p)
        f = self.fq("sample_1.fq.gz")
        os.link(f, self.raw/"sample_2.fq.gz")
        self.assertIn("重复使用",self.scan(error=True))
        self.fq("unknown.fq.gz")
        self.assertIn("未识别",self.scan(error=True))


class Delivery(unittest.TestCase):
    def setUp(self):
        fx = self.fx = orchestration_smoke.Workflow("test_complete_diamond_csi_and_resume")
        fx.setUp()
        self.addCleanup(fx.doCleanups)
        self.p = fx.project
        for key, indices in (("samples",(0,1,2,4,5)),("contrasts",(0,1))):
            file = self.p/(key+".tsv")
            lines = file.read_text().splitlines()
            file.write_text("\n".join(lines[i] for i in indices)+"\n")
        self.cfg = fx.config
        self.cfg["venn"].update(enabled=False,plots={})
        self.cfg["project_id"] = "A <test> & B"
        self.delivery = self.p/"final_results"

    def test_switch_sources_and_no_historical_results(self):
        self.cfg.update(annotation_mode="none")
        self.fx.run_workflow()
        self.assertFalse((self.p/"results/annotations").exists())
        report = (self.delivery/"report.html").read_text()
        self.assertIn("A &lt;test&gt; &amp; B",report)
        self.assertNotIn("A <test>",report)
        self.assertIn("04_DEG/LL_1_vs_LL_2/volcano.png",report)
        self.cfg["enrichment"].update(enabled=True, comparisons=["LL_1_vs_LL_2"])
        self.assertIn("annotation_mode", self.fx.run_workflow("--dry-run",success=False))
        for version, other in (("eggnog5","eggnog7"),("eggnog7","eggnog5")):
            self.cfg.update(annotation_mode=version)
            old = self.cfg[other]["database_dir"]
            self.cfg[other]["database_dir"] = "missing"
            dry = self.fx.run_workflow("--dry-run")
            self.assertIn("rule "+version+"_annotation",dry)
            self.assertNotIn("rule "+other+"_annotation",dry)
            self.fx.run_workflow()
            self.assertTrue((self.delivery/f"05_Annotation/{version}/genes.emapper.annotations").exists())
            self.assertFalse((self.delivery/f"05_Annotation/{other}").exists())
            self.assertTrue((self.delivery/f"07_GO_KEGG/{version}/LL_1_vs_LL_2/summary.tsv").exists())
            self.assertFalse((self.delivery/f"07_GO_KEGG/{other}").exists())
            self.cfg[other]["database_dir"] = old
        self.cfg.update(annotation_mode="both")
        self.fx.run_workflow()
        self.assertTrue((self.delivery/"05_Annotation/eggnog5").exists())
        self.assertTrue((self.delivery/"05_Annotation/eggnog7").exists())
        self.fx.run_workflow("--core-only")
        self.assertFalse((self.delivery/"05_Annotation").exists())
        self.assertFalse((self.delivery/"07_GO_KEGG").exists())
        self.assertIn("eggnog5_annotation",self.fx.run_workflow("--eggnog5-only","--force-all","--dry-run"))

    def test_guard_and_partial_refresh(self):
        self.fx.run_workflow("--core-only")
        before = len(self.fx.tool_calls())
        report = self.delivery/"report.html"
        body = report.read_bytes()
        note = self.delivery/"notes.txt"
        note.write_text("retain")
        self.assertIn("已保留", self.fx.run_workflow("--report-only",success=False))
        self.assertEqual(note.read_text(),"retain")
        note.rename(self.p/"notes.txt")
        report.write_bytes(b"curated")
        self.assertIn("已保留", self.fx.run_workflow("--report-only",success=False))
        self.assertEqual(report.read_bytes(),b"curated")
        report.write_bytes(body)
        report.rename(self.p/"old.html")
        self.fx.run_workflow("--report-only")
        self.assertTrue(report.exists())
        self.assertEqual(before, len(self.fx.tool_calls()))
        self.cfg["differential_expression"]["prefilter"]["mode"]="min_samples"
        self.assertIn("与上次运行不一致",self.fx.run_workflow("--report-only",success=False))
        self.fx.run_workflow("--core-only")
        calls=self.fx.tool_calls()[before:]
        self.assertEqual(len(self.fx.calls_of(calls,"Rscript","run_deseq2.R")),1)
        self.assertFalse(self.fx.calls_of(calls,"hisat2"))
        badlink=self.delivery/"data_link"
        badlink.symlink_to(self.p/"genome.fa")
        self.assertIn("链接",self.fx.run_workflow("--report-only",success=False))

    def test_report_rejects_changed_raw_or_reference_files(self):
        self.fx.run_workflow("--core-only")
        before = (self.delivery/"report.html").read_bytes()
        with (self.p/self.cfg["samples"]).open() as f:
            raw = self.p / next(csv.DictReader(f, delimiter="\t"))["read2"]
        for path in (raw, self.p/"genome.fa"):
            stat = path.stat()
            os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10_000_000_000))
            self.assertIn("变化的输入",self.fx.run_workflow("--report-only",success=False))
            self.assertEqual((self.delivery/"report.html").read_bytes(), before)
            os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.fx.run_workflow("--report-only")

    def test_reference_and_species_are_independent(self):
        self.cfg["annotation_mode"]="none"
        self.cfg["final_results"]=False
        self.fx.run_workflow("--core-only")
        self.assertFalse(self.delivery.exists())
        before = len(self.fx.tool_calls())
        for filename in ("genome.fa","genes.gff3"):
            shutil.copyfile(self.p/filename,self.p/("plantB."+filename))
        self.cfg["reference"].update(genome="plantB.genome.fa",annotation="plantB.genes.gff3",
                                     genus="Simulated",species="plantB",tax_id=1234)
        self.fx.run_workflow("--core-only")
        calls=self.fx.tool_calls()[before:]
        self.assertTrue(self.fx.calls_of(calls,"hisat2-build"))
        self.assertEqual(len(self.fx.calls_of(calls,"hisat2")),4)
        self.assertEqual(len(self.fx.calls_of(calls,"featureCounts")),1)
        self.assertFalse(self.fx.calls_of(calls,"fastp"))
        self.assertFalse(self.fx.calls_of(calls,"emapper.py"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
