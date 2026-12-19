"""Offline reference, Pixi installer and metadata checks using only this tree."""
import csv
import gzip
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]


def row(kind, start, end, strand, phase, attrs):
    return f"chr1\ttest\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"


def coding(gene, transcript, ranges, strand="+"):
    return row("mRNA", ranges[0][0], ranges[-1][1], strand, ".", f"ID={transcript};Parent={gene}") + "".join(
        row(kind, start, end, strand, phase, "Parent=" + transcript)
        for start, end in ranges for kind, phase in [("exon", "."), ("CDS", "0")])


GFF = ("##gff-version 3\n"
       + row("gene", 1, 32, "+", ".", "ID=gene-gA.1")
       + coding("gene-gA.1", "tShort.1", [(1, 15)])
       + coding("gene-gA.1", "tZ.2", [(1, 12), (27, 32)])
       + coding("gene-gA.1", "tA.2", [(1, 12), (27, 32)])
       + row("gene", 101, 112, "-", ".", "ID=gene-gB.2")
       + coding("gene-gB.2", "tB.3", [(101, 112)], "-")
       + row("gene", 60, 85, "+", ".", "ID=gN")
       + row("lnc_RNA", 60, 85, "+", ".", "ID=tN.1;Parent=gN")
       + row("exon", 60, 85, "+", ".", "Parent=tN.1"))


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fasta(path):
    result = {}
    for record in path.read_text().split(">")[1:]:
        header, *seq = record.splitlines()
        result[header] = "".join(seq)
    return result


def geometry(path):
    result = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        ids = dict(re.findall(r'(gene_id|transcript_id) "([^"]+)"', fields[8]))
        result.append((ids["transcript_id"], ids["gene_id"], fields[0], *fields[2:5], *fields[6:8]))
    return sorted(result)


class ReferenceMetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="reference metadata ")
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def command(self, *args, **kwargs):
        result = subprocess.run(args, capture_output=True, text=True, **kwargs)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def test_selector_sum_ties_strands_noncoding_and_shared_parents(self):
        gff = self.base / "input.gff3"
        gff.write_text(GFF + "".join([
            row("gene", 1, 18, "+", ".", "ID=gC"),
            row("mRNA", 1, 9, "+", ".", "ID=tD;Parent=gC"),
            row("mRNA", 1, 18, "+", ".", "ID=tC;Parent=gC"),
            row("exon", 1, 9, "+", ".", "ID=eShared;Parent=tD,tC"),
            row("CDS", 1, 9, "+", "0", "ID=cShared;Parent=tD,tC"),
            row("CDS", 10, 18, "+", "0", "ID=cUnique;Parent=tC"),
        ]))
        table = self.base / "selected.tsv"
        output = self.base / "selected.gff3"
        self.command(sys.executable, ROOT / "scripts/gff_filter_longest.py", gff, table, output)
        self.assertEqual([(r["gene_id"], r["transcript_id"], r["cds_length"]) for r in rows(table)],
                         [("gC", "tC", "18"), ("gene-gA.1", "tA.2", "18"), ("gene-gB.2", "tB.3", "12")])
        self.assertIn("ID=cShared;Parent=tC", output.read_text())
        self.assertNotIn("tD", output.read_text())

    def test_selector_geneid_compatibility_and_existing_protein_mapping(self):
        gff = self.base / "input.gff3"
        gff.write_text("chr1\t.\ttranscript\t1\t18\t.\t+\t.\tID=t1;geneID=g1\n"
                       "chr1\t.\tCDS\t1\t18\t.\t+\t0\tParent=t1\n")
        table = self.base / "selected.tsv"
        self.command(sys.executable, ROOT / "scripts/gff_filter_longest.py", gff, table, self.base / "selected.gff3")
        self.assertEqual(rows(table), [{"gene_id": "g1", "transcript_id": "t1", "cds_length": "18"}])
        protein = self.base / "provided.fa"
        protein.write_text(">p1\nMQQQQ*\n")
        mapping = self.base / "mapping.tsv"
        mapping.write_text("source_id\tgene_id\ttranscript_id\np1\tg1\tt1\n")
        self.command("perl", ROOT / "scripts/map_fasta_ids", "--selected", table, "--input", protein,
                     "--id-type", "protein", "--protein-map", mapping, "--output", self.base / "protein.fa",
                     "--protein-selection", self.base / "protein_selection.tsv")
        self.assertEqual((self.base / "protein.fa").read_text(), ">g1\nMQQQQ\n")
        self.assertEqual(rows(self.base / "protein_selection.tsv")[0]["source_id"], "p1")

    def test_metadata_27_samples_9_groups_72_directions_dryrun_and_suffixes(self):
        project, raw = self.base / "project with spaces", self.base / "raw reads"
        project.mkdir()
        raw.mkdir()
        names = [f"{prefix}-{level}-{rep}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3) for rep in (1, 2, 3)]
        for name in reversed(names):
            for mate in (1, 2):
                (raw / f"{name}_R{mate}.fastq.gz").write_bytes(gzip.compress(b"@read\nACGT\n+\nIIII\n"))
        (raw / "cycle").symlink_to(raw, target_is_directory=True)
        config = project / "config.yaml"
        config.write_text(yaml.safe_dump({"raw_dir": "../raw reads", "metadata": {"allow_inferred_groups": True},
                                          "samples": "tables/samples.tsv", "contrasts": "tables/contrasts.tsv"}))
        cmd = ("bash", ROOT / "metadata.sh", "--config", config,
               "--r1-suffix", "_R1.fastq.gz", "--r2-suffix", "_R2.fastq.gz")
        before = sorted(project.rglob("*"))
        self.command(*cmd, "--dry-run")
        self.assertEqual(sorted(project.rglob("*")), before)
        self.command(*cmd)
        samples, contrasts = rows(project / "tables/samples.tsv"), rows(project / "tables/contrasts.tsv")
        groups = [f"{prefix}_{level}" for prefix in ("LL", "ML", "NL") for level in (1, 2, 3)]
        self.assertEqual([r["sample_id"] for r in samples], names)
        self.assertEqual([(r["numerator"], r["denominator"]) for r in contrasts], list(itertools.permutations(groups, 2)))
        self.assertEqual(len(contrasts), 72)
        self.assertEqual(len(rows(project / "metadata/groups.tsv")), 9)
        self.assertTrue(all(Path(r["read1"]).is_absolute() for r in samples))
        self.command(*cmd)
        self.assertEqual(rows(project / "tables/samples.tsv"), samples)
        self.assertEqual(rows(project / "tables/contrasts.tsv"), contrasts)

    def installer(self, name):
        # Capture the Pixi and pip invocation contracts without accessing the network.
        log = self.base / "commands.jsonl"
        stub = self.base / "pixi"
        stub.write_text("""#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
with open(os.environ["COMMAND_LOG"], "a") as fh:
    print(json.dumps([Path(sys.argv[0]).name, *sys.argv[1:]]), file=fh)
if sys.argv[1]=='shell-hook':
    print('export PATH="$STUB_BIN:$PATH"')
""")
        stub.chmod(0o755)
        python = self.base / "python"
        if not python.exists():
            python.symlink_to(stub)
        env = dict(os.environ, PIXI_BIN=str(stub), COMMAND_LOG=str(log), STUB_BIN=str(self.base))
        self.command("bash", ROOT / "install_envs.sh", "--only", name, "--locked", env=env)
        return [json.loads(line) for line in log.read_text().splitlines()]

    def test_installer_only_fixed_source_and_repeated_invocations(self):
        calls = self.installer("eggnog7")
        self.assertEqual(len(calls), 3)
        self.assertEqual(calls[0][:2], ["pixi", "install"])
        self.assertEqual(calls[0][calls[0].index("--environment") + 1], "eggnog7")
        self.assertIn("--locked", calls[0])
        self.assertEqual(calls[1][:2], ["pixi", "shell-hook"])
        self.assertIn("--as-is", calls[1])
        self.assertEqual(calls[2][:4], ["python", "-m", "pip", "install"])
        self.assertIn("v3.0.0-beta6#sha256=dd01913f7790b2342b7a94b3695254d537986c7226fdb6a42a13e1b3589f5b38", calls[2][-1])
        self.assertEqual(self.installer("eggnog7"), calls * 2)

    def test_installer_only_locked_tools(self):
        calls = self.installer("tools")
        self.assertEqual(len(calls), 1)
        command = calls[0]
        self.assertEqual(command[:2], ["pixi", "install"])
        self.assertEqual(command[command.index("--environment") + 1], "tools")
        self.assertEqual(Path(command[command.index("--manifest-path") + 1]), ROOT / "pixi.toml")
        self.assertIn("--locked", command)
        self.assertIn("--run-post-link-scripts", command)
        self.assertEqual(self.installer("tools"), calls * 2)

    def test_annotation_data_cache_rejection_and_completed_install(self):
        # All paths, including the simulated conda prefix, are disposable.
        prefix = self.base / "r"
        library = prefix / "lib/R/library"
        library.mkdir(parents=True)
        cache = self.base / "cache"
        cache.mkdir()
        curl = self.base / "curl"
        curl.write_text('#!/usr/bin/env bash\ntouch "$CONDA_PREFIX/download-attempted"\nexit 98\n')
        curl.chmod(0o755)
        env = dict(os.environ, CONDA_PREFIX=str(prefix), RNASEQ_BIOCONTAINERS_CACHE=str(cache),
                   PATH=str(self.base) + os.pathsep + os.environ["PATH"])
        cmd = ("bash", ROOT / "scripts/install_annotation_data.sh")
        corrupt = cache / "bioconductor-go.db.tar.gz"
        corrupt.write_bytes(b"invalid OCI layer")
        result = subprocess.run(cmd, env=env, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(corrupt.name, result.stdout + result.stderr)
        self.assertEqual(list(library.iterdir()), [])
        # A partially installed package must be preserved and reported.
        go = library / "GO.db"
        go.mkdir()
        (go / "DESCRIPTION").write_text("Package: GO.db\n")
        result = subprocess.run(cmd, env=env, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(str(go), result.stderr)
        self.assertEqual((go / "DESCRIPTION").read_text(), "Package: GO.db\n")
        # The installer reuses both complete packages even with no usable cache.
        for package in ("GO.db", "org.Hs.eg.db"):
            directory = library / package
            (directory / "extdata").mkdir(parents=True)
            (directory / "DESCRIPTION").write_text(f"Package: {package}\nVersion: 3.22.0\n")
            (directory / "extdata" / (package.removesuffix(".db") + ".sqlite")).write_bytes(b"fixture")
        self.command(*cmd, env=env)
        self.command(*cmd, env=env)
        self.assertFalse((prefix / "download-attempted").exists())

    def test_real_gffread_complete_gtf_and_representative_sequences(self):
        genome, annotation = self.base / "genome.fa", self.base / "input.gff3"
        sequence = list("A" * 150)
        sequence[0:15] = list("ATGAAACCCGGGTAA")
        sequence[20:32] = list("CCCGGGTTTTAA")
        sequence[100:112] = list("TTAAAATTTCAT")
        genome.write_text(">chr1\n" + "".join(sequence) + "\n")
        annotation.write_text(GFF)

        pixi = os.environ.get("PIXI_BIN") or shutil.which("pixi") or Path.home()/".pixi/bin/pixi"

        def prepare(folder, source, *protein_args):
            self.command("bash", ROOT / "scripts/pixi_run.sh", pixi, ROOT / "pixi.toml", "tools",
                         "bash", ROOT / "scripts/prepare_reference.sh", "--genome", genome,
                         "--annotation", source, "--outdir", folder, *protein_args)

        output = self.base / "new reference with spaces"
        prepare(output, annotation)
        self.assertEqual(fasta(output / "genes.longest_cds.fa"), {"gene-gA.1": "ATGAAACCCGGGTTTTAA", "gene-gB.2": "ATGAAATTTTAA"})
        self.assertEqual(fasta(output / "genes.longest_cds.pep.fa"), {"gene-gA.1": "MKPGF", "gene-gB.2": "MKF"})
        self.assertEqual({r[0] for r in geometry(output / "genes.gtf")}, {"tShort.1", "tZ.2", "tA.2", "tB.3", "tN.1"})
        self.assertEqual({r[0] for r in geometry(output / "genes.longest_cds.gtf")}, {"tA.2", "tB.3"})
        from_gtf = self.base / "round trip GTF"
        prepare(from_gtf, output / "genes.gtf")
        self.assertEqual(geometry(from_gtf / "genes.gtf"), geometry(output / "genes.gtf"))
        self.assertEqual(fasta(from_gtf / "genes.longest_cds.fa"), fasta(output / "genes.longest_cds.fa"))
        supplied = self.base / "supplied.fa"
        supplied.write_text(">pA\nMQQQQ*\n>pB\nMNN*\n")
        protein_map = self.base / "protein_map.tsv"
        protein_map.write_text("source_id\tgene_id\ttranscript_id\npA\tgene-gA.1\ttA.2\npB\tgene-gB.2\ttB.3\n")
        mapped = self.base / "new mapped with spaces"
        prepare(mapped, annotation, "--protein", supplied, "--protein-map", protein_map, "--protein-id-type", "protein")
        self.assertEqual(fasta(mapped / "genes.longest_cds.pep.fa"), {"gene-gA.1": "MQQQQ", "gene-gB.2": "MNN"})
        self.assertFalse(Path(str(genome) + ".fai").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
