"""Positive-result checks for reference and metadata; no dependencies installed."""
import csv
import gzip
import importlib.util
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import yaml

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT.parent / "rnaseq_template"


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class ReferenceMetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="bookstyle-reference-metadata-")
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def command(self, *args, **kwargs):
        return subprocess.run(args, check=True, capture_output=True, text=True, **kwargs)

    def stub_mamba(self):
        binaries = self.base / "bin"
        binaries.mkdir()
        stub = binaries / "micromamba"
        stub.write_text(f"#!{sys.executable}\nimport os,sys,json\nfrom pathlib import Path\na=sys.argv[1:]\n"
                        "with open(os.environ['MAMBA_CALLS'],'a') as h: h.write(json.dumps(a)+'\\n')\n"
                        "if a[0]=='create':\n    (Path(a[a.index('-p')+1])/'conda-meta').mkdir(parents=True)\n"
                        "elif a[:2]==['run','-p'] and a[3:5]==['python','-']:\n"
                        "    os.execv(sys.executable,[sys.executable,*a[4:]])\n")
        stub.chmod(0o755)
        return dict(os.environ, PATH=str(binaries) + os.pathsep + os.environ["PATH"],
                    MAMBA_CALLS=str(self.base / "mamba_calls.jsonl"))

    def test_selector_matches_original_for_sum_ties_strands_noncoding_and_shared_parents(self):
        fixture = module("original_gff_fixture", OLD / "tests/test_reference_gffread.py")
        gff = self.base / "input.gff3"
        gff.write_text(fixture.GFF + "".join([
            fixture.row("gene", 1, 18, "+", ".", "ID=gC"),
            fixture.row("mRNA", 1, 9, "+", ".", "ID=tD;Parent=gC"),
            fixture.row("mRNA", 1, 18, "+", ".", "ID=tC;Parent=gC"),
            fixture.row("exon", 1, 9, "+", ".", "ID=eShared;Parent=tD,tC"),
            fixture.row("CDS", 1, 9, "+", "0", "ID=cShared;Parent=tD,tC"),
            fixture.row("CDS", 10, 18, "+", "0", "ID=cUnique;Parent=tC"),
        ]))
        for name, script in (("old", OLD / "modules/02_reference/gff_filter_longest.py"),
                             ("new", ROOT / "scripts/gff_filter_longest.py")):
            self.command(sys.executable, str(script), str(gff), str(self.base / f"{name}.tsv"), str(self.base / f"{name}.gff3"))
        for suffix in ("tsv", "gff3"):
            self.assertEqual((self.base / f"old.{suffix}").read_bytes(), (self.base / f"new.{suffix}").read_bytes())
        self.assertEqual([row["transcript_id"] for row in rows(self.base / "new.tsv")], ["tC", "tA.2", "tB.3"])
        self.assertIn("ID=cShared;Parent=tC", (self.base / "new.gff3").read_text())

    def test_selector_geneid_compatibility_and_existing_protein_mapping(self):
        gff = self.base / "input.gff3"
        gff.write_text("chr1\t.\ttranscript\t1\t18\t.\t+\t.\tID=t1;geneID=g1\n"
                       "chr1\t.\tCDS\t1\t18\t.\t+\t0\tParent=t1\n")
        table = self.base / "selected.tsv"
        self.command(sys.executable, str(ROOT / "scripts/gff_filter_longest.py"), str(gff), str(table), str(self.base / "selected.gff3"))
        self.assertEqual(rows(table), [{"gene_id": "g1", "transcript_id": "t1", "cds_length": "18"}])
        protein = self.base / "provided.fa"
        protein.write_text(">p1\nMQQQQ*\n")
        mapping = self.base / "mapping.tsv"
        mapping.write_text("source_id\tgene_id\ttranscript_id\np1\tg1\tt1\n")
        self.command("perl", str(ROOT / "scripts/map_fasta_ids"), "--selected", str(table), "--input", str(protein),
                     "--id-type", "protein", "--protein-map", str(mapping), "--output", str(self.base / "protein.fa"),
                     "--protein-selection", str(self.base / "protein_selection.tsv"))
        self.assertEqual((self.base / "protein.fa").read_text(), ">g1\nMQQQQ\n")
        self.assertEqual((ROOT / "scripts/map_fasta_ids").read_bytes(), (OLD / "modules/02_reference/map_fasta_ids").read_bytes())

    def test_metadata_27_samples_9_groups_72_directions_dryrun_and_suffixes(self):
        env = self.stub_mamba()
        project, raw = self.base / "project with spaces", self.base / "raw reads"
        project.mkdir(); raw.mkdir()
        names = [f"{prefix}-{level}-{rep}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3) for rep in (1, 2, 3)]
        for name in reversed(names):
            for mate in (1, 2):
                (raw / f"{name}_R{mate}.fastq.gz").write_bytes(gzip.compress(b"@read\nACGT\n+\nIIII\n"))
        (raw / "cycle").symlink_to(raw, target_is_directory=True)
        config = project / "config.yaml"
        config.write_text(yaml.safe_dump({"raw_dir": "../raw reads", "samples": "tables/samples.tsv", "contrasts": "tables/contrasts.tsv"}))
        cmd = ("bash", str(ROOT / "metadata.sh"), "--config", str(config), "--env-root", str(self.base / "env root"),
               "--r1-suffix", "_R1.fastq.gz", "--r2-suffix", "_R2.fastq.gz")
        before = sorted(project.rglob("*"))
        self.command(*cmd, "--dry-run", env=env)
        self.assertEqual(sorted(project.rglob("*")), before)
        self.command(*cmd, env=env)
        samples, contrasts = rows(project / "tables/samples.tsv"), rows(project / "tables/contrasts.tsv")
        groups = [f"{prefix}_{level}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3)]
        self.assertEqual([row["sample_id"] for row in samples], names)
        self.assertEqual([(row["numerator"], row["denominator"]) for row in contrasts], list(itertools.permutations(groups, 2)))
        self.assertEqual(len(contrasts), 72)
        self.assertEqual(len(rows(project / "metadata/groups.tsv")), 9)
        self.assertTrue(all(Path(row["read1"]).is_absolute() for row in samples))
        self.command(*cmd, env=env)
        self.assertFalse(list(project.rglob("*.json")))
        self.assertFalse((project / "metadata/backups").exists())

    def test_installer_only_fixed_source_and_prefix_reuse_without_installation(self):
        env = self.stub_mamba()
        prefix = self.base / "environments"
        cmd = ("bash", str(ROOT / "install_envs.sh"), "--env-root", str(prefix))
        self.command(*cmd, "--only", "eggnog7", env=env)
        calls = [json.loads(line) for line in (self.base / "mamba_calls.jsonl").read_text().splitlines()]
        self.assertEqual(len(calls), 2)
        self.assertEqual(Path(calls[0][calls[0].index("-f") + 1]).name, "eggnog7.yaml")
        self.assertIn("v3.0.0-beta6#sha256=dd01913f7790b2342b7a94b3695254d537986c7226fdb6a42a13e1b3589f5b38", calls[1][-1])
        self.command(*cmd, "--only", "eggnog7", env=env)
        repeated = [json.loads(line) for line in (self.base / "mamba_calls.jsonl").read_text().splitlines()]
        self.assertEqual(len(repeated), 3)
        self.assertEqual(repeated[2][:5], ["run", "-p", str(prefix / "rnaseq-eggnog7-mapper"), "python", "-m"])
        self.assertEqual(repeated[2][5:7], ["pip", "install"])
        self.command(*cmd, env=env)
        creates = [json.loads(line) for line in (self.base / "mamba_calls.jsonl").read_text().splitlines() if json.loads(line)[0] == "create"]
        self.assertEqual(len(creates), 5)

    def test_installer_update_only_tools_and_prunes_retired_dependencies(self):
        # 安装命令用替身记录，不下载依赖；Linux 环境求解另有真实验收。
        env = self.stub_mamba()
        prefix = self.base / "environments with spaces"
        cmd = ("bash", str(ROOT / "install_envs.sh"), "--env-root", str(prefix), "--only", "tools")
        self.command(*cmd, env=env)
        calls = lambda: [json.loads(line) for line in (self.base / "mamba_calls.jsonl").read_text().splitlines()]
        self.assertEqual(len(calls()), 1)
        self.assertEqual(calls()[0][0], "create")
        self.command(*cmd, env=env)
        self.assertEqual(len(calls()), 1, "existing tools must be reused without --update")
        self.command(*cmd, "--update", env=env)
        self.assertEqual(len(calls()), 2)
        update = calls()[-1]
        self.assertEqual(update[:2], ["env", "update"])
        self.assertIn("--prune", update)
        self.assertEqual(update[update.index("-p") + 1], str(prefix / "rnaseq-tools"))
        self.assertEqual(Path(update[update.index("-f") + 1]).name, "tools.yaml")
        self.assertEqual([path.name for path in prefix.iterdir()], ["rnaseq-tools"])

    @unittest.skipUnless(shutil.which("gffread"), "real gffread is not installed locally")
    def test_real_gffread_complete_gtf_representative_sequences_and_original_equivalence(self):
        fixture = module("real_gff_fixture", OLD / "tests/test_reference_gffread.py")
        genome, annotation = self.base / "genome.fa", self.base / "input.gff3"
        sequence = list("A" * 150)
        sequence[0:15] = list("ATGAAACCCGGGTAA"); sequence[20:32] = list("CCCGGGTTTTAA")
        sequence[100:112] = list("TTAAAATTTCAT")
        genome.write_text(">chr1\n" + "".join(sequence) + "\n"); annotation.write_text(fixture.GFF)
        # 新入口只收一个目录；七个固定名称也是 Snakefile 的 output 契约。
        # 原实现仍逐一传 --out-*，让这次接口精简与科学输出的比较相互独立。
        outputs = {"gtf": "genes.gtf", "selected-gff": "genes.longest_cds.gff3",
                   "selected-gtf": "genes.longest_cds.gtf", "cds": "genes.longest_cds.fa",
                   "protein": "genes.longest_cds.pep.fa", "transcript-map": "selected_transcripts.tsv",
                   "map": "protein_selection.tsv"}
        shim = self.base / "python-shim"
        shim.mkdir(); (shim / "python").symlink_to(sys.executable)
        environment = dict(os.environ, PATH=str(shim) + os.pathsep + os.environ["PATH"])

        def prepare(script, folder, source_annotation, protein_args=()):
            command = ["bash", str(script), "--genome", str(genome), "--annotation", str(source_annotation), *protein_args]
            if script == OLD / "modules/02_reference/prepare_reference.sh":
                for key, name in outputs.items(): command += ["--out-" + key, str(folder / name)]
                command += ["--out-report", str(folder / "reference.report.json")]
            else:
                command += ["--outdir", str(folder)]
                if not protein_args:
                    command += ["--protein", "", "--protein-map", ""]
            self.command(*command, env=environment)

        def compare(first, second):
            for name in outputs.values():
                text1, text2 = (first / name).read_text(), (second / name).read_text()
                if name.endswith(".gtf"):
                    text1 = "\n".join(line for line in text1.splitlines() if not line.startswith("#"))
                    text2 = "\n".join(line for line in text2.splitlines() if not line.startswith("#"))
                self.assertEqual(text1, text2, name)

        output, previous = self.base / "new reference with spaces", self.base / "old reference with spaces"
        prepare(ROOT / "scripts/prepare_reference.sh", output, annotation)
        prepare(OLD / "modules/02_reference/prepare_reference.sh", previous, annotation)
        compare(output, previous)
        self.assertEqual(fixture.fasta_records(output / outputs["cds"]), {"gene-gA.1": "ATGAAACCCGGGTTTTAA", "gene-gB.2": "ATGAAATTTTAA"})
        self.assertEqual(fixture.fasta_records(output / outputs["protein"]), {"gene-gA.1": "MKPGF", "gene-gB.2": "MKF"})
        self.assertEqual(fixture.transcript_ids(output / "genes.gtf"), {"tShort.1", "tZ.2", "tA.2", "tB.3", "tN.1"})
        self.assertEqual(fixture.transcript_ids(output / outputs["selected-gtf"]), {"tA.2", "tB.3"})
        from_gtf = self.base / "new gtf with spaces"
        old_gtf = self.base / "old_gtf"
        prepare(ROOT / "scripts/prepare_reference.sh", from_gtf, output / "genes.gtf")
        prepare(OLD / "modules/02_reference/prepare_reference.sh", old_gtf, output / "genes.gtf")
        compare(from_gtf, old_gtf)
        self.assertEqual(fixture.geometry(from_gtf / "genes.gtf"), fixture.geometry(output / "genes.gtf"))
        self.assertEqual((from_gtf / outputs["cds"]).read_bytes(), (output / outputs["cds"]).read_bytes())
        supplied = self.base / "supplied.fa"
        supplied.write_text(">pA\nMQQQQ*\n>pB\nMNN*\n")
        protein_map = self.base / "protein_map.tsv"
        protein_map.write_text("source_id\tgene_id\ttranscript_id\npA\tgene-gA.1\ttA.2\npB\tgene-gB.2\ttB.3\n")
        args = ("--protein", str(supplied), "--protein-map", str(protein_map), "--protein-id-type", "protein")
        mapped, old_mapped = self.base / "new mapped with spaces", self.base / "old_mapped"
        prepare(ROOT / "scripts/prepare_reference.sh", mapped, annotation, args)
        prepare(OLD / "modules/02_reference/prepare_reference.sh", old_mapped, annotation, args)
        compare(mapped, old_mapped)
        self.assertEqual(fixture.fasta_records(mapped / outputs["protein"]), {"gene-gA.1": "MQQQQ", "gene-gB.2": "MNN"})
        self.assertFalse(Path(str(genome) + ".fai").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
