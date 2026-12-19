"""Reference identity regression. Run with Python 3, no genomic data required."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gff_filter_longest import select_and_filter


def transcript(tid, gid, coding=True):
    row = f"chr1\tsim\tmRNA\t1\t90\t.\t+\t.\tID={tid};Parent={gid}\n"
    if coding:
        row += f"chr1\tsim\tCDS\t1\t90\t.\t+\t0\tParent={tid}\n"
    return row


def exon(tid, gid):
    return f'chr1\tsim\texon\t1\t90\t.\t+\t.\ttranscript_id "{tid}"; gene_id "{gid}";\n'


class ReferenceIds(unittest.TestCase):
    def select(self, gff, gtf, source=None):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            annotation, counts, table, selected = [base / name for name in ("gff", "gtf", "table", "selected")]
            annotation.write_text(gff)
            counts.write_text(gtf)
            original = None
            if source:
                original = base / "original.gtf"
                original.write_text(source)
            select_and_filter(annotation, table, selected, counts, original)
            with table.open() as handle:
                return list(csv.DictReader(handle, delimiter="\t")), selected.read_text()

    def test_canonical_ids_do_not_merge_prefixes_or_require_noncoding_proteins(self):
        records, gff = self.select(
            transcript("t1", "parent1") + transcript("t2", "parent2") + transcript("nc", "parent3", False),
            exon("t1", "gene:g") + exon("t2", "g") + exon("nc", "other"))
        self.assertEqual({r["gene_id"]: r["transcript_id"] for r in records}, {"g": "t2", "gene:g": "t1"})
        self.assertIn("ID=t1;Parent=parent1", gff)
        self.assertNotIn("ID=nc", gff)

    def test_missing_mapping(self):
        with self.assertRaisesRegex(ValueError, "未匹配"):
            self.select(transcript("t", "p"), exon("other", "g"))

    def test_one_transcript_maps_to_multiple_genes(self):
        with self.assertRaisesRegex(ValueError, "对应多个 gene_id"):
            self.select(transcript("t", "p"), exon("t", "g") + exon("t", "h"))

    def test_duplicate_transcript_before_gtf_conversion(self):
        with self.assertRaisesRegex(ValueError, "对应多个 gene_id"):
            self.select(transcript("t", "g"), exon("t", "g"), exon("t", "g") + exon("t", "h"))

    def test_merged_genes(self):
        with self.assertRaisesRegex(ValueError, "重名"):
            self.select(transcript("t", "p") + transcript("u", "q"), exon("t", "g") + exon("u", "g"))

    def test_split_isoforms(self):
        with self.assertRaisesRegex(ValueError, "多个计数"):
            self.select(transcript("t", "p") + transcript("u", "p"), exon("t", "g") + exon("u", "h"))

    def test_duplicate_or_ambiguous_gff_transcript(self):
        for gff in (transcript("t", "p,q"), transcript("t", "p") + transcript("t", "q")):
            with self.subTest(gff=gff), self.assertRaisesRegex(ValueError, "多个 Parent"):
                self.select(gff, exon("t", "g"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
