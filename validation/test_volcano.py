"""Volcano contracts. Use the workflow interpreter and a clean test directory."""
import gzip
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
import yaml

import orchestration_smoke
from volcano_checks import rows

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from lib import volcano as vp
from lib.annotation_plan import configure
from lib.gene_names import read_map, write_names


class GeneNames(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="gene labels ")
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        self.annotation = base/"annotations"
        self.counts = base/"matrix.tsv"
        self.counts.write_text("gene_id\tS1\n001\t2\n002\t3\n003\t0\n004\t4\n005\t1\n")
        self.mapping = base/"基因名称.tsv"
        self.out = base/"result.tsv"

    def test_gff3_ids_and_overrides(self):
        self.annotation.write_text(
            "##gff-version 3\n"
            "C\ts\tgene\t1\t4\t.\t+\t.\tID=gene:001;Name=Family%20A\n"
            "C\ts\tgene\t5\t9\t.\t+\t.\tID=002;gene_symbol=Sym2;Name=Second\n"
            "C\ts\tgene\t10\t14\t.\t+\t.\tID=003;Name=Alias\n"
            "C\ts\tmRNA\t15\t19\t.\t+\t.\tID=T4;Parent=004;Name=NotAGene\n"
            "##FASTA\nC\ts\tgene\t20\t24\t.\t+\t.\tID=005;Name=Ignore\n")
        self.mapping.write_text("\ufeffgene_id\tgene_name\n003\tManual 3\nother\tX\n")
        write_names(self.counts, self.annotation, self.mapping, self.out)
        self.assertEqual([(r["gene_id"], r["gene_name"], r["source"]) for r in rows(self.out)], [
            ("001", "Family A", "reference"), ("002", "Sym2", "reference"),
            ("003", "Manual 3", "mapping"), ("004", "004", "gene_id"), ("005", "005", "gene_id")])

    def test_compressed_gtf_and_ambiguity(self):
        with gzip.open(self.annotation, "wt") as f:
            for key, name in (("001","Stable"),("001","Stable"),("002","A"),("002","B"),("003","NA")):
                f.write(f'C\ts\texon\t1\t3\t.\t+\t.\tgene_id "{key}"; transcript_id "tx"; gene_name "{name}";\n')
        write_names(self.counts, self.annotation, None, self.out)
        self.assertEqual([(r["gene_name"], r["source"]) for r in rows(self.out)][:3],
                         [("Stable", "reference"), ("002", "ambiguous_id"), ("003", "gene_id")])

    def test_invalid_mapping(self):
        header = "gene_id\tgene_name\n"
        for text in ("gene_id\tname\n", header, header+"001\t\n", header+"001\tA\n001\tB\n",
                     header+"001\tA\tmore\n",header+"001\tNA\n",header+"001\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.mapping.write_text(text)
                read_map(self.mapping)
        self.mapping.write_text(header+"missing\tA\n")
        with self.assertRaisesRegex(ValueError, "共同"):
            write_names(self.counts, self.annotation, self.mapping, self.out)


class Layout(unittest.TestCase):
    def test_config_and_order(self):
        cfg = yaml.safe_load((ROOT/"config/config.example.yaml").read_text())
        ids = ["001", "B", "C", "D", "E", "F", "G"]
        self.assertEqual(cfg["volcano"], vp.DEFAULTS)
        opts = vp.settings({}, ids)
        self.assertEqual(vp.panel_groups(opts, ids), {"all": ids})
        self.assertEqual(vp.panel_files(opts, ids[:1]), [])
        self.assertEqual(vp.panel_files(opts, ids)[-1], "all/page_002.png")
        opts = vp.settings({"volcano":{"groups":{"time":["B","C","001"], "pair":["D","E"]}}}, ids)
        self.assertEqual(vp.panel_groups(opts, ["001","B","E"]), {"time":["B","001"]})
        self.assertEqual(vp.panel_files(dict(opts, panels=False), ids), [])
        self.assertEqual(vp.panel_groups(dict(opts, groups={}), ids[::-1]), {"all":ids[::-1]})
        self.assertEqual(len(list(vp.pathway_families(cfg["gsea_gsva"]))), 16)

    def test_minimal_pathway_defaults(self):
        for mode in ("all","gsea-gsva"):
            for source in ("both","eggnog5","eggnog7"):
                cfg = {"gsea_gsva":{"enabled":True,"comparisons":["one"]},"annotation_mode":source}
                configure(cfg,mode)
                families = list(vp.pathway_families(cfg["gsea_gsva"]))
                self.assertEqual(len(families), 16 if source=="both" else 8)
                if source!="both":
                    self.assertTrue(all(family[1]==source for family in families))

    def test_errors(self):
        for value in (None, "yes", [], {"label":4}, {"labels_per_direction":True},
                      {"labels_per_direction":-1}, {"labels_per_direction":9}, {"panels":1},
                      {"panel_rows":0}, {"panel_columns":4}, {"panel_rows":1, "panel_columns":1},
                      {"gene_names":""}, {"gene_names":False}, {"groups":None}, {"groups":[]},
                      {"groups":{"../escape":["a","b"]}}, {"groups":{"test":["b","b"]}},
                      {"groups":{"test":["a", "c"]}}, {"groups":{"test":["b"]}}):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError,"volcano"):
                vp.settings({"volcano":value}, ["a","b"])


class Scheduling(unittest.TestCase):
    def setUp(self):
        fx = self.fx = orchestration_smoke.Workflow("test_complete_diamond_csi_and_resume")
        fx.setUp()
        self.addCleanup(fx.doCleanups)
        self.p = fx.project
        for key, numbers in (("samples",(0,1,2,4,5)), ("contrasts",(0,1,9))):
            table = self.p/(key+".tsv")
            lines = table.read_text().splitlines()
            table.write_text("\n".join(lines[n] for n in numbers)+"\n")
        fx.config.update(annotation_mode="none")
        fx.config["venn"].update(enabled=False, plots={})
        self.options = fx.config["volcano"]
        self.ids = [r["contrast_id"] for r in rows(self.p/"contrasts.tsv")]

    def only_plots(self, kinds):
        start = len(self.fx.tool_calls())
        self.fx.run_workflow("--core-only")
        calls = self.fx.tool_calls()[start:]
        self.assertEqual(len(self.fx.calls_of(calls, "Rscript", "volcano.R")), len(calls))
        actual = sorted(json.loads(c["args"][c["args"].index("--plan")+1])["kind"] for c in calls)
        self.assertEqual(actual, sorted(kinds))

    def test_selective_reruns_and_delivery(self):
        fx = self.fx
        self.options.update(gene_names="labels table.tsv")
        self.assertIn("gene_names", fx.run_workflow("--core-only", "--dry-run", success=False))
        mapping = self.p/self.options["gene_names"]
        mapping.write_text("gene_id\tgene_name\ngene1\tFirst\n")
        fx.run_workflow("--core-only")
        final = self.p/"final_results"
        folder = final/"04_DEG/_panels"
        self.assertTrue((folder/"all/page_001.svg").is_file())
        self.assertTrue((final/"12_Statistics/gene_names.tsv").is_file())
        self.assertNotIn("volcano.points.rds", (final/"report.html").read_text())
        self.options.update(groups={"paired":self.ids[::-1]})
        self.only_plots(["panels"])
        self.assertFalse((folder/"all").exists())
        self.assertIn("_panels/paired/page_001", (final/"report.html").read_text())
        self.options.update(labels_per_direction=2)
        self.only_plots(["single","single","panels"])
        # A same-size, same-mtime rename is still a change to the mapping content.
        st = mapping.stat()
        mapping.write_text(mapping.read_text().replace("First","Other"))
        os.utime(mapping, ns=(st.st_atime_ns, st.st_mtime_ns))
        self.assertIn("gene_names", fx.run_workflow("--report-only",success=False))
        self.only_plots(["single","single","panels"])
        self.assertEqual(rows(final/"12_Statistics/gene_names.tsv")[0]["gene_name"],"Other")
        self.options.update(panels=False)
        self.only_plots([])
        self.assertFalse(folder.exists())
        self.assertIn("Nothing to be done", fx.run_workflow("--core-only"))
        self.assertTrue((final/"04_DEG"/self.ids[0]/"volcano.labels.tsv").is_file())
