"""Real Pixi entry points for model preflight and metadata generation."""
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
PIXI = os.environ.get("PIXI_BIN") or shutil.which("pixi") or Path.home() / ".pixi/bin/pixi"


class DesignTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix="design check ")
        self.addCleanup(work.cleanup)
        self.project = Path(work.name)
        self.config = self.project / "config.yaml"
        self.samples = self.project / "samples.tsv"
        self.contrasts = self.project / "contrasts.tsv"
        self.data = [{"sample_id": f"S{i}", "condition": "C" if i < 3 else "T",
                      "subject": f"P{i % 3}", "batch": f"B{i % 2}", "age": str(1.5 + i ** 2)}
                     for i in range(6)]
        self.tests = [dict(contrast_id="T_vs_C", factor="condition", numerator="T", denominator="C")]
        self.settings = dict(design="~ subject + condition")

    def invoke(self, *args, error=None):
        result = subprocess.run(args, text=True, capture_output=True, cwd=self.project)
        text = result.stdout + result.stderr
        if error is None:
            self.assertEqual(result.returncode, 0, text)
        else:
            self.assertNotEqual(result.returncode, 0, text)
            self.assertIn(error, text)

    def preflight(self, error=None):
        for rows, path in ((self.data, self.samples), (self.tests, self.contrasts)):
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, delimiter="\t", fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        self.config.write_text(yaml.safe_dump({"differential_expression": self.settings}))
        self.invoke("bash", ROOT / "scripts/pixi_run.sh", PIXI, ROOT / "pixi.toml", "r",
                    "Rscript", ROOT / "scripts/check_design.R", "--config", self.config,
                    "--samples", self.samples, "--contrasts", self.contrasts, error=error)

    def test_real_design_and_contrast_vector(self):
        self.settings.update(design="~ age + subject + condition", continuous=["age"],
                             primary_comparisons=["T_vs_C"])
        self.preflight()
        # Hold age and subject constant. Only the condition coefficient may be nonzero.
        self.invoke("bash", ROOT / "scripts/pixi_run.sh", PIXI, ROOT / "pixi.toml", "r", "Rscript", "-e",
                    """lib <- commandArgs(TRUE)[1]
source(file.path(lib, "common.R"))
source(file.path(lib, "design.R"))
fit <- validate_design(read_tsv("samples.tsv"), read_tsv("contrasts.tsv"),
                       yaml::read_yaml("config.yaml")$differential_expression)
stopifnot(is.numeric(fit$samples$age), identical(fit$primary, "T_vs_C"),
          identical(unname(fit$contrasts_matrix[, "T_vs_C"]), c(0,0,0,0,1)))""", ROOT / "scripts/lib")

    def test_missing_and_unsupported_covariates(self):
        self.settings.update(design="~ subject * condition")
        self.preflight("加性")
        self.settings.update(design="~ subject + condition + batch")
        for value in ("", "NA"):
            self.data[2]["batch"] = value
            self.preflight("缺失值")
        self.settings.update(continuous=["batch"])
        self.data[2]["batch"] = "B2"
        self.preflight("有限数值")

    def test_insufficient_or_pseudo_replicates(self):
        self.settings["min_replicates"] = 4
        self.preflight("生物学重复")
        self.settings.update(min_replicates=2, design="~ condition")
        self.preflight("配对因子")
        self.data[1]["subject"] = "P0"
        self.preflight("伪重复")

    def test_confounded_or_saturated(self):
        self.settings.update(design="~ subject + batch + condition")
        for sample in self.data:
            sample["batch"] = sample["condition"]
        self.preflight("不满秩")
        self.data[0]["batch"] = "Z"
        self.data[1]["batch"] = "Y"
        # Six rows and six independent model columns leave zero residual degrees of freedom.
        for sample in self.data[2:]:
            sample["batch"] = "X"
        self.preflight("残差自由度")

    def test_invalid_comparisons(self):
        self.tests[0]["numerator"] = "missing"
        self.preflight("两个不同")
        self.tests[0]["numerator"] = "C"
        self.preflight("两个不同")
        self.tests[0]["numerator"] = "T"
        self.tests.append(dict(contrast_id="C_vs_T", factor="condition", numerator="C", denominator="T"))
        self.settings.update(primary_comparisons=["T_vs_C", "C_vs_T"])
        self.preflight("正反")
        self.tests[1]["contrast_id"] = "T_vs_C"
        self.preflight("contrast_id")

    def metadata(self, names, options, error=None):
        self.config.write_text(yaml.safe_dump(dict(raw_dir=".", metadata=options)))
        for name in names:
            for mate in (1, 2):
                (self.project / f"{name}_{mate}.fq.gz").write_bytes(gzip.compress(b"@test\nAC\n+\nII\n"))
        self.invoke("bash", ROOT / "metadata.sh", "--config", self.config, error=error)
        if error:
            self.assertFalse(self.samples.exists())
            self.assertFalse(self.contrasts.exists())

    def test_inference_requires_explicit_consent_and_distinct_prefixes(self):
        self.metadata(["Salt-6-1", "Salt_6_2", "CK_1"], {}, "sample_info")
        self.metadata([], {"allow_inferred_groups": True}, "相同分组")

    def test_repeated_inferred_replicate_number(self):
        self.metadata(["CK_01", "CK-1", "Salt-1"], {"allow_inferred_groups": True}, "重复号与其他样本相同")

    def test_hard_link_cannot_overwrite_input(self):
        self.config.write_text(yaml.safe_dump(dict(raw_dir=".", metadata=dict(allow_inferred_groups=True))))
        for group in ("CK", "Salt"):
            for mate in (1, 2):
                (self.project / f"{group}-1_{mate}.fq.gz").write_bytes(gzip.compress(b"@test\nAC\n+\nII\n"))
        reads = self.project / "CK-1_1.fq.gz"
        original = reads.read_bytes()
        os.link(reads, self.samples)
        self.invoke("bash", ROOT / "metadata.sh", "--config", self.config, error="硬链接")
        self.assertEqual(reads.read_bytes(), original)
        self.assertFalse(self.contrasts.exists())

    def test_primary_pairs_are_directional(self):
        options = dict(allow_inferred_groups=True, primary_pairs=[["Salt", "CK"], ["CK", "Salt"]])
        names = [f"{group}_{i}" for group in ("Salt", "CK", "Other") for i in (1, 2)]
        self.metadata(names, options, "正反")
        options.update(primary_pairs=[["Salt", "CK"]])
        self.metadata([], options)
        with self.contrasts.open() as stream:
            self.assertEqual(list(csv.DictReader(stream, delimiter="\t")),
                             [dict(factor="condition", contrast_id="Salt_vs_CK",
                                   numerator="Salt", denominator="CK")])


if __name__ == "__main__":
    unittest.main(verbosity=2)
