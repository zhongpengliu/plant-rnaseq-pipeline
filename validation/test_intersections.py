"""Standalone launcher regression tests with temporary projects."""
from pathlib import Path
import os
import sys
import tempfile
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
sys.path.insert(0, str(ROOT / "scripts" / "lib"))

from intersection_dir import MANAGED_FILES, check_intersection_output  # noqa: E402
import test_samples


def write_managed_tree(directory, missing=()):
    directory = Path(directory)
    skip = set(missing)
    for rel in MANAGED_FILES:
        if rel in skip:
            continue
        path = directory / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("placeholder\n")


class IntersectionDirUnit(unittest.TestCase):
    def test_managed_list_covers_tables_and_plots(self):
        self.assertEqual(len(MANAGED_FILES), 6 + 3 + 3 * 4 * 3 + 3 * 4 * 2 * 3)
        self.assertIn("summary.tsv", MANAGED_FILES)
        self.assertIn("down/KEGG/barplot.png", MANAGED_FILES)

    def test_missing_and_complete_dirs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertIsNone(check_intersection_output(root / "absent"))
            complete = root / "complete"
            write_managed_tree(complete)
            self.assertIsNone(check_intersection_output(complete))
            partial = root / "partial"
            write_managed_tree(partial, missing=["summary.tsv"])
            self.assertIsNone(check_intersection_output(partial))

    def test_unmanaged_symlink_and_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dirty = root / "dirty"
            write_managed_tree(dirty)
            (dirty / "notes.txt").write_text("keep me\n")
            message = check_intersection_output(dirty)
            self.assertIsNotNone(message)
            self.assertIn("非本规则管理", message)
            target = root / "target"
            target.mkdir()
            link = root / "link"
            link.symlink_to(target)
            self.assertIn("符号链接", check_intersection_output(link))
            as_file = root / "notdir"
            as_file.write_text("x")
            self.assertIn("不是目录", check_intersection_output(as_file))


class IntersectionLauncherChecks(test_samples.InputChecks):
    def _contrast_ids(self):
        rows = (self.project / "contrasts.tsv").read_text().splitlines()[1:]
        return [line.split("\t")[0] for line in rows if line.strip()]

    def _enable_intersection(self, sources=None):
        sources = sources or ["eggnog5"]
        ids = self._contrast_ids()
        if len(ids) < 2:
            self.fail(f"need two contrast ids, got {ids}")
        self.config["enrichment"]["comparisons"] = []
        self.config["enrichment"]["annotation_sources"] = sources
        self.config["enrichment"]["intersections"] = {"AB_common": ids[:2]}
        for contrast in ids[:2]:
            dest = self.project / "results/de/contrasts" / f"{contrast}.tsv"
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text("gene_id\tpadj\tlog2FoldChange\nG1\t0.01\t2\n")
        for source in sources:
            org = self.project / "results/annotations" / source / "orgdb"
            org.mkdir(parents=True, exist_ok=True)
            (org / "kegg_pathways.tsv").write_text("GID\tPathway\nG1\tko00010\n")
            library = org / "R_Library"
            library.mkdir(exist_ok=True)
            (library / "dummy.sqlite").write_text("placeholder")

    def _intersection_dir(self, source="eggnog5"):
        return self.project / "results/enrichment" / source / "intersections/AB_common"

    def test_invalid_hisat2_splice_uses_config_error(self):
        self.config["hisat2"] = {"known_splice_sites": "yes"}
        self.invoke("run.sh", "--dry-run", error="hisat2.known_splice_sites")

    def _touch_intersection_outputs(self):
        """用 Snakemake --touch 在临时项目中登记已完成输出，模拟成功跑完后的元数据。"""
        import shutil
        import subprocess
        config_path = self.project / "config.yaml"
        config_path.write_text(yaml.safe_dump(self.config))
        pixi = os.environ.get("PIXI_BIN") or shutil.which("pixi") or str(Path.home() / ".pixi/bin/pixi")
        snakemake = ROOT / ".pixi/envs/workflow/bin/snakemake"
        cmd = [
            str(snakemake), "--snakefile", str(ROOT / "Snakefile"),
            "--configfile", str(config_path), "--directory", str(self.project),
            "--cores", "1", "--resources", "mem_mb=1024",
            "--rerun-incomplete", "--touch", "--config",
            f"_config_path={config_path}", f"_pixi={pixi}",
            f"_pixi_manifest={ROOT / 'pixi.toml'}",
            "_memory_budget_mb=1024", "_mode=intersection-enrichment",
            "--allowed-rules", "all", "intersection_enrichment",
            "plot_intersection_enrichment",
        ]
        result = subprocess.run(
            cmd, cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_intersection_first_run_and_completed_noop(self):
        self._enable_intersection()
        first = self.invoke("run.sh", "--intersection-enrichment-only", "--dry-run")
        self.assertNotIn("交集输出目录已存在", first)
        self.assertNotIn("非本规则管理", first)
        self.assertNotRegex(first, r"Nothing to be done")
        # Snakemake 9 的 --touch 只登记元数据、不创建缺失输出；两者都备齐才模拟已成功完成的运行。
        write_managed_tree(self._intersection_dir())
        self._touch_intersection_outputs()
        second = self.invoke("run.sh", "--intersection-enrichment-only", "--dry-run")
        self.assertRegex(second, r"Nothing to be done|0 of 0 steps")

    def test_intersection_resume_incomplete(self):
        self._enable_intersection()
        write_managed_tree(self._intersection_dir(), missing=["summary.tsv", "all/GO_BP/all.tsv"])
        text = self.invoke("run.sh", "--intersection-enrichment-only", "--dry-run")
        self.assertNotIn("交集输出目录已存在", text)
        self.assertNotIn("非本规则管理", text)
        self.assertNotRegex(text, r"Nothing to be done")

    def test_intersection_force_rerun(self):
        self._enable_intersection()
        write_managed_tree(self._intersection_dir())
        text = self.invoke("run.sh", "--intersection-enrichment-only", "--force-all", "--dry-run")
        self.assertNotIn("交集输出目录已存在", text)
        self.assertNotIn("非本规则管理", text)
        self.assertNotRegex(text, r"Nothing to be done")

    def test_managed_links_are_blocked(self):
        self._enable_intersection()
        dest = self._intersection_dir()
        dest.mkdir(parents=True)
        original = self.project / "original"
        original.write_text("keep me")
        for link in ("symlink", "hardlink", "directory"):
            with self.subTest(kind=link):
                target = dest / ("all" if link == "directory" else "summary.tsv")
                if link == "hardlink":
                    target.hardlink_to(original)
                else:
                    target.symlink_to(self.project if link == "directory" else original)
                self.invoke("run.sh", "--intersection-enrichment-only", "--dry-run", error="非本规则管理")
                self.assertEqual(original.read_text(), "keep me")
                target.unlink()

    def test_intersection_unmanaged_file_is_blocked(self):
        self._enable_intersection()
        dest = self._intersection_dir()
        dest.mkdir(parents=True)
        (dest / "notes.txt").write_text("external\n")
        self.invoke("run.sh", "--intersection-enrichment-only", "--dry-run",
                    error="非本规则管理")

    def test_hub_annotation_required_even_if_enrichment_disabled(self):
        self.config["wgcna"]["enabled"] = True
        self.config["wgcna"]["hub"]["enabled"] = True
        self.config["wgcna"]["hub"]["enrichment"] = False
        traits = self.project / "traits.tsv"
        traits.write_text("sample_id\ttrait\nS1\t1\nS2\t2\n")
        self.config["wgcna"]["traits"] = str(traits)
        rds = self.project / "results/wgcna/trait_analysis.rds"
        rds.parent.mkdir(parents=True)
        rds.write_text("placeholder")
        self.invoke("run.sh", "--wgcna-hub-only", "--dry-run",
                    error="genes.emapper.annotations")
        annotation = self.project / "results/annotations/eggnog5/genes.emapper.annotations"
        annotation.parent.mkdir(parents=True)
        annotation.write_text("#query\tPreferred_name\tDescription\tKEGG_ko\n")
        for name in ("module_trait_correlations.tsv", "gene_module_membership.tsv",
                     "gene_trait_significance.tsv", "module_genes.tsv"):
            (self.project / "results/wgcna" / name).write_text("gene_id\n")
        (self.project / "results/de").mkdir(parents=True, exist_ok=True)
        (self.project / "results/de/de_results.tsv").write_text(
            "gene_id\tcontrast_id\tpadj\tlog2FoldChange\n")
        text = self.invoke("run.sh", "--wgcna-hub-only", "--dry-run")
        self.assertNotIn("缺少必需文件", text)

    # override invoke to return stdout on success, keep error behavior
    def invoke(self, script, *args, error=None):
        config_path = self.project / "config.yaml"
        config_path.write_text(yaml.safe_dump(self.config))
        result = self._run(script, config_path, args)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout)
            return result.stdout
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(error, result.stdout)
        return result.stdout

    def _run(self, script, config_path, args):
        import subprocess
        return subprocess.run(
            ["bash", str(ROOT / script), "--config", str(config_path), *args],
            cwd=self.project, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
