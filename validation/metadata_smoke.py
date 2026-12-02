"""通用 metadata 入口验收；真实执行嵌入 Python，不下载或模拟分析软件。"""
import csv
import gzip
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml


ROOT = Path(__file__).resolve().parents[1]
FASTQ = gzip.compress(b"@read\nACGT\n+\nIIII\n")

def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="metadata universal with spaces ")
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name).resolve()
        self.project = self.base / "project with spaces"
        self.raw = self.base / "raw reads"
        self.outside = self.base / "another working directory"
        self.project.mkdir()
        self.raw.mkdir()
        self.outside.mkdir()
        binaries = self.base / "bin"
        binaries.mkdir()
        shim = binaries / "micromamba"
        shim.write_text(f"#!{sys.executable}\nimport os, sys\na=sys.argv[1:]\n"
                        "assert a[:2] == ['run', '-p'] and a[3:5] == ['python', '-'], a\n"
                        "os.execv(sys.executable, [sys.executable, *a[4:]])\n")
        shim.chmod(0o755)
        self.environment = dict(os.environ, PATH=str(binaries) + os.pathsep + os.environ["PATH"],
                                METADATA_TEST_RAW=str(self.raw))
        self.config_path = self.project / "config.yaml"
        self.config = {"raw_dir": "../raw reads", "samples": "tables/samples.tsv", "contrasts": "tables/contrasts.tsv"}
        self.save_config()

    def save_config(self):
        self.config_path.write_text(yaml.safe_dump(self.config, allow_unicode=True, sort_keys=False))

    def pair(self, sample, folder=None, r1="_1.fq.gz", r2="_2.fq.gz"):
        folder = folder or self.raw
        folder.mkdir(parents=True, exist_ok=True)
        for suffix in (r1, r2):
            (folder / (sample + suffix)).write_bytes(FASTQ)

    def table(self, records, fields=None, compare_within=()):
        self.config["metadata"] = {"sample_info": "inputs/sample info.tsv", "r1_suffix": "_1.fq.gz",
                                   "r2_suffix": "_2.fq.gz", "compare_within": list(compare_within)}
        info = self.project / "inputs/sample info.tsv"
        write_tsv(info, records, fields)
        self.save_config()
        return info

    def run_metadata(self, *args, ok=True):
        command = ["bash", str(ROOT / "metadata.sh"), "--config", str(self.config_path),
                   "--env-root", str(self.base / "environment root"), *args]
        result = subprocess.run(command, text=True, capture_output=True, env=self.environment, cwd=self.outside)
        if ok:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def output(self, name):
        return read_tsv(self.project / "tables" / name)

    def snapshot(self):
        return {str(path.relative_to(self.project)): path.read_bytes() for path in self.project.rglob("*") if path.is_file()}

    def reject_without_writing(self, *args):
        # 已有合法结果也不能在发现输入问题后被部分覆盖。
        for filename in ("tables/samples.tsv", "tables/contrasts.tsv", "metadata/groups.tsv"):
            destination = self.project / filename
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text("existing output must stay unchanged\n")
        before = self.snapshot()
        result = self.run_metadata(*args, ok=False)
        self.assertEqual(self.snapshot(), before)
        return result.stdout + result.stderr

    def test_legacy_27_samples_9_groups_72_directions_and_no_metadata_section(self):
        names = [f"{prefix}-{level}-{rep}" for prefix in ("LL", "ML", "NL")
                 for level in (1, 2, 3) for rep in (1, 2, 3)]
        for sample in reversed(names):
            self.pair(sample)
        self.run_metadata()
        samples = self.output("samples.tsv")
        self.assertEqual([row["sample_id"] for row in samples], names)
        self.assertEqual(len(samples), 27)
        groups = [f"{prefix}_{level}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3)]
        self.assertEqual([(row["numerator"], row["denominator"]) for row in self.output("contrasts.tsv")],
                         list(itertools.permutations(groups, 2)))
        self.assertEqual(len(read_tsv(self.project / "metadata/groups.tsv")), 9)
        self.config["metadata"] = {"sample_info": None, "r1_suffix": "_1.fq.gz", "r2_suffix": "_2.fq.gz", "compare_within": []}
        self.save_config()
        before = self.snapshot()
        self.run_metadata()
        self.assertEqual(self.snapshot(), before)


    def test_condition_is_explicit_extra_columns_retained_and_natural_sorting(self):
        records = [{"sample_id": "delivery10", "condition": "Dose10", "dose": "10", "batch": "B"},
                   {"sample_id": "delivery2", "condition": "Dose2", "dose": "2", "batch": "A"}]
        for record in records:
            self.pair(record["sample_id"])
        self.table(records)
        self.run_metadata()
        self.assertEqual([row["condition"] for row in self.output("samples.tsv")], ["Dose2", "Dose10"])
        self.assertEqual([row["dose"] for row in self.output("samples.tsv")], ["2", "10"])
        self.assertEqual([row["batch"] for row in self.output("samples.tsv")], ["A", "B"])
        self.assertEqual([row["contrast_id"] for row in self.output("contrasts.tsv")], ["Dose2_vs_Dose10", "Dose10_vs_Dose2"])


    def test_config_suffixes_cli_override_and_recursive_discovery(self):
        self.pair("A-1", self.raw / "nested folder", "_R1.fastq.gz", "_R2.fastq.gz")
        self.pair("B-1", self.raw / "nested folder", "_R1.fastq.gz", "_R2.fastq.gz")
        self.config["metadata"] = {"sample_info": None, "r1_suffix": "_R1.fastq.gz", "r2_suffix": "_R2.fastq.gz", "compare_within": []}
        self.save_config()
        self.run_metadata()
        self.assertEqual(self.output("samples.tsv")[0]["sample_id"], "A-1")
        self.config["metadata"]["r1_suffix"] = ".incorrect1"
        self.config["metadata"]["r2_suffix"] = ".incorrect2"
        self.save_config()
        self.run_metadata("--r1-suffix", "_R1.fastq.gz", "--r2-suffix=_R2.fastq.gz")
        self.assertEqual(self.output("samples.tsv")[0]["read2"], str(self.raw / "nested folder/A-1_R2.fastq.gz"))
        self.table([{"sample_id": "A-1", "condition": "experiment"}])
        self.config["metadata"].update(r1_suffix="_R1.fastq.gz", r2_suffix="_R2.fastq.gz")
        self.save_config()
        self.run_metadata()
        self.assertEqual(self.output("samples.tsv")[0]["condition"], "experiment")

    def test_raw_override_environment_variables_and_config_relative_paths(self):
        self.pair("A-1")
        self.pair("B-1")
        self.config["raw_dir"] = "$METADATA_TEST_RAW"
        self.save_config()
        self.run_metadata()
        self.assertEqual(self.output("samples.tsv")[0]["read1"], str(self.raw / "A-1_1.fq.gz"))
        self.config["raw_dir"] = "../directory that does not exist"
        self.save_config()
        self.run_metadata("--raw-dir", "../raw reads")
        self.assertEqual(self.output("samples.tsv")[0]["read2"], str(self.raw / "A-1_2.fq.gz"))

    def test_explicit_nonuniform_paths_without_raw_dir_and_blank_discovery_fallback(self):
        paths = [self.raw / "company alpha.fq.gz", self.raw / "company beta.fastq.gz"]
        for path in paths:
            path.write_bytes(FASTQ)
        self.table([{"sample_id": "client-1", "condition": "CK", "read1": "../raw reads/company alpha.fq.gz",
                     "read2": "../raw reads/company beta.fastq.gz", "note": "two distinct basenames"}])
        self.config["raw_dir"] = None
        self.save_config()
        self.run_metadata()
        first = self.output("samples.tsv")[0]
        self.assertEqual((first["read1"], first["read2"]), tuple(map(str, paths)))
        self.assertEqual(first["note"], "two distinct basenames")
        self.pair("client-2")
        self.table([{"sample_id": "client-2", "condition": "Salt", "read1": "", "read2": ""}])
        self.config["raw_dir"] = "../raw reads"
        self.save_config()
        self.run_metadata()
        self.assertEqual(self.output("samples.tsv")[0]["read1"], str(self.raw / "client-2_1.fq.gz"))

    def test_identical_duplicates_merge_and_conflicting_duplicates_stop(self):
        first = {"sample_id": "sample-1", "condition": "CK", "dose": "0"}
        self.pair("sample-1")
        self.table([first, first.copy()])
        result = self.run_metadata()
        self.assertEqual(len(self.output("samples.tsv")), 1)
        self.assertTrue(any(word in (result.stdout + result.stderr).lower() for word in ("重复", "duplicate")))
        self.table([first, dict(first, dose="1")])
        self.assertIn("sample-1", self.reject_without_writing())
        self.table([first, dict(first, condition="Salt")])
        self.assertIn("sample-1", self.reject_without_writing("--dry-run"))

    def test_missing_mate_explicit_missing_file_and_orphan_stop_without_writing(self):
        (self.raw / "sample-1_1.fq.gz").write_bytes(FASTQ)
        self.table([{"sample_id": "sample-1", "condition": "CK"}])
        self.assertIn("sample-1", self.reject_without_writing())
        self.table([{"sample_id": "client", "condition": "CK", "read1": "../raw reads/absent1.fq.gz", "read2": "../raw reads/absent2.fq.gz"}])
        self.assertIn("absent", self.reject_without_writing())
        (self.raw / "sample-1_1.fq.gz").unlink()
        (self.raw / "sample-1_2.fq.gz").write_bytes(FASTQ)
        self.config.pop("metadata")
        self.save_config()
        self.assertIn("sample-1", self.reject_without_writing())

    def test_discovery_duplicates_in_different_directories_are_ambiguous(self):
        self.pair("sample-1", self.raw / "first")
        self.pair("sample-1", self.raw / "second")
        self.table([{"sample_id": "sample-1", "condition": "CK"}])
        self.assertIn("sample-1", self.reject_without_writing())
        self.config.pop("metadata")
        self.save_config()
        self.assertIn("sample-1", self.reject_without_writing())

    def test_missing_required_headers_and_blank_values_stop_without_writing(self):
        self.pair("sample-1")
        cases = [([{"sample_id": "sample-1"}], "condition"),
                 ([{"condition": "CK"}], "sample_id"),
                 ([{"sample_id": "", "condition": "CK"}], None),
                 ([{"sample_id": "sample-1", "condition": ""}], None)]
        for records, expected in cases:
            with self.subTest(records=records):
                self.table(records)
                output = self.reject_without_writing()
                if expected:
                    self.assertIn(expected, output)

    def test_read_columns_and_partial_row_paths_must_come_in_pairs(self):
        self.pair("sample-1")
        cases = [{"sample_id": "sample-1", "condition": "CK", "read1": "../raw reads/sample-1_1.fq.gz"},
                 {"sample_id": "sample-1", "condition": "CK", "read2": "../raw reads/sample-1_2.fq.gz"},
                 {"sample_id": "sample-1", "condition": "CK", "read1": "../raw reads/sample-1_1.fq.gz", "read2": ""},
                 {"sample_id": "sample-1", "condition": "CK", "read1": "", "read2": "../raw reads/sample-1_2.fq.gz"}]
        for record in cases:
            with self.subTest(record=record):
                self.table([record])
                self.reject_without_writing()

    def test_compare_columns_required_and_condition_tuple_must_be_unique(self):
        for sample in ("sample-1", "sample-2"):
            self.pair(sample)
        self.table([{"sample_id": "sample-1", "condition": "CK", "tissue": "Root"}], compare_within=("tissue", "time"))
        self.assertIn("time", self.reject_without_writing())
        self.table([{"sample_id": "sample-1", "condition": "CK", "tissue": "Root", "time": ""}], compare_within=("tissue", "time"))
        self.reject_without_writing()
        self.table([{"sample_id": "sample-1", "condition": "CK", "tissue": "Root", "time": "1h"},
                    {"sample_id": "sample-2", "condition": "CK", "tissue": "Shoot", "time": "1h"}], compare_within=("tissue", "time"))
        self.assertIn("CK", self.reject_without_writing())

    def test_extra_comparisons_add_both_directions_and_deduplicate_existing_pairs(self):
        for sample in ("CK-1", "Salt-1"):
            self.pair(sample)
        self.table([{"sample_id": "CK-1", "condition": "CK", "time": "1h"},
                    {"sample_id": "Salt-1", "condition": "Salt", "time": "1h"}], compare_within=("time",))
        self.config["metadata"]["extra_comparisons"] = [["Salt", "CK"], ["CK", "Salt"], ["Salt", "CK"]]
        self.save_config()
        self.run_metadata()
        directions = [(row["numerator"], row["denominator"]) for row in self.output("contrasts.tsv")]
        self.assertEqual(set(directions), {("CK", "Salt"), ("Salt", "CK")})
        self.assertEqual(len(directions), 2)
        records = read_tsv(self.project / "inputs/sample info.tsv")
        records[1]["time"] = "6d"
        write_tsv(self.project / "inputs/sample info.tsv", records)
        self.run_metadata()
        self.assertEqual(len(self.output("contrasts.tsv")), 2)

    def test_extra_comparisons_reject_unknown_self_and_bad_structure(self):
        for sample in ("CK-1", "Salt-1"):
            self.pair(sample)
        self.table([{"sample_id": "CK-1", "condition": "CK"}, {"sample_id": "Salt-1", "condition": "Salt"}])
        invalid = [[["CK", "not_in_table"]], [["CK", "CK"]], [["CK"]], [["CK", "Salt", "CK"]],
                   ["CK", "Salt"], {"CK": "Salt"}]
        for value in invalid:
            with self.subTest(extra_comparisons=value):
                self.config["metadata"]["extra_comparisons"] = value
                self.save_config()
                self.reject_without_writing()

    def test_supplier_codes_need_information_table_instead_of_single_guessed_group(self):
        self.pair("sample_A")
        self.pair("sample_B")
        error = self.reject_without_writing()
        self.assertIn("sample_info", error)
        self.table([{"sample_id": "sample_A", "condition": "Shoot_CK_0h"},
                    {"sample_id": "sample_B", "condition": "Shoot_Salt_6h"}])
        self.run_metadata()
        self.assertEqual({row["condition"] for row in self.output("samples.tsv")}, {"Shoot_CK_0h", "Shoot_Salt_6h"})

    def test_output_paths_cannot_alias_config_information_table_or_each_other(self):
        self.pair("sample-1")
        self.table([{"sample_id": "sample-1", "condition": "CK"}])
        for destination in ("config.yaml", "inputs/sample info.tsv", "tables/contrasts.tsv", "metadata/groups.tsv"):
            with self.subTest(samples=destination):
                self.config["samples"] = destination
                self.save_config()
                self.reject_without_writing()

    def test_sample_identifiers_are_safe_for_existing_workflow_paths(self):
        records = [{"sample_id": "sample/1", "condition": "CK"}, {"sample_id": "sample-1", "condition": "CK/Salt"},
                   {"sample_id": "sample-1", "condition": "CK Salt"}]
        self.pair("sample-1")
        for record in records:
            with self.subTest(record=record):
                self.table([record])
                self.reject_without_writing()

    def test_output_paths_cannot_overwrite_either_raw_fastq(self):
        self.pair("sample-1")
        self.table([{"sample_id": "sample-1", "condition": "CK"}])
        for key, mate in (("samples", 1), ("contrasts", 2)):
            with self.subTest(output=key, mate=mate):
                self.config["samples"] = "tables/samples.tsv"
                self.config["contrasts"] = "tables/contrasts.tsv"
                target = self.raw / f"sample-1_{mate}.fq.gz"
                self.config[key] = str(target)
                self.save_config()
                original = target.read_bytes()
                self.reject_without_writing()
                self.assertEqual(target.read_bytes(), original)

    def test_groups_output_symlink_cannot_overwrite_raw_fastq(self):
        self.pair("sample-1")
        self.table([{"sample_id": "sample-1", "condition": "CK"}])
        target = self.raw / "sample-1_1.fq.gz"
        metadata = self.project / "metadata"
        metadata.mkdir()
        (metadata / "groups.tsv").symlink_to(target)
        original = target.read_bytes()
        before = self.snapshot()
        self.run_metadata(ok=False)
        self.assertEqual(self.snapshot(), before)
        self.assertEqual(target.read_bytes(), original)

    def test_condition_names_cannot_produce_conflicting_contrast_identifiers(self):
        conditions = ("A_vs_B", "C", "A", "B_vs_C")
        records = [{"sample_id": f"sample-{number}", "condition": condition}
                   for number, condition in enumerate(conditions, 1)]
        for record in records:
            self.pair(record["sample_id"])
        self.table(records)
        original_reads = {path: path.read_bytes() for path in self.raw.glob("*.fq.gz")}
        error = self.reject_without_writing()
        self.assertIn("A_vs_B_vs_C", error)
        self.assertEqual({path: path.read_bytes() for path in original_reads}, original_reads)


if __name__ == "__main__":
    unittest.main(verbosity=2)
