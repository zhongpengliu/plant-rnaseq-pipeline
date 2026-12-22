"""Check exported data, device geometry and labels against the original tested rows."""
import csv
import math
import re
import zlib
import xml.etree.ElementTree as ET


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def check_single(folder, table, method, alpha, label_count=4, names=None):
    summary, = rows(folder / "volcano.summary.tsv")
    tags = rows(folder / "volcano.labels.tsv")
    assert summary["method"] == method and float(summary["alpha"]) == alpha
    effect, q = {"gene": ("log2FoldChange", "padj"), "gsva": ("logFC", "adj.P.Val"),
                 "gsea": ("NES", "padj")}[method]
    assert (summary["effect_column"], summary["adjusted_column"]) == (effect, q)
    key = "gene_id" if method == "gene" else "pathway"
    finite = [r for r in table if all(r[k] not in ("", "NA", "NaN") and math.isfinite(float(r[k]))
                                     for k in (effect,q))]
    assert len(finite) == int(summary["tested"]) and len(table)-len(finite) == int(summary["excluded"])
    if method == "gene":
        direction = lambda r: r["regulation"]
    else:
        def direction(r):
            if float(r[q]) >= alpha or float(r[effect]) == 0:
                return "other"
            return "up" if float(r[effect]) > 0 else "down"
    for group, column in (("down", "negative"), ("up", "positive")):
        hits = [r for r in finite if direction(r) == group]
        assert len(hits) == int(summary[column])
        best = sorted(hits, key=lambda r: (float(r[q]), -abs(float(r[effect])), r[key]))[:label_count]
        labels = [tag for tag in tags if tag["direction"] == group]
        assert [r[key] for r in best] == [r["id"] for r in labels]
        for rank, (r, label) in enumerate(zip(best, labels), start=1):
            assert int(label["rank"]) == rank
            assert math.isclose(float(label["effect"]), float(r[effect]), rel_tol=1e-12)
            assert math.isclose(float(label["adjusted_p"]), float(r[q]), rel_tol=1e-12)
            expected = names[r[key]] if method == "gene" else r["term_name"]
            assert label["name"] == expected, (label, expected)
    assert len(tags) == int(summary["labels"])
    assert int(summary["negative"])+int(summary["positive"])+int(summary["other"]) == len(finite)
    assert (folder/"volcano.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    assert (folder/"volcano.pdf").read_bytes()[:4] == b"%PDF"
    svg = ET.parse(folder/"volcano.svg").getroot()
    _, _, width, height = map(float, svg.attrib["viewBox"].split())
    dots = [(float(p.attrib["cx"])/width, float(p.attrib["cy"])/height)
            for p in svg.findall(".//{*}circle")]
    assert len(dots) == len(finite) + len(tags) + 3
    # Reject plots where grid placed points in device coordinates at the origin.
    assert all(.04 < x < .99 and .15 < y < .91 for x, y in dots[3:])
    for tag, (x, y) in zip(sorted(tags, key=lambda r:(r["direction"],float(r["score"]),
                                                      abs(float(r["effect"])),r["id"])), dots[3+len(finite):]):
        assert abs(x-(.5+.252*float(tag["effect"])/float(summary["x_limit"]))) < .0001
        assert abs(y-(.83-.625*float(tag["score"])/float(summary["y_limit"]))) < .0001
    return tags


def check_panels(folder, ids, columns=2, height=3):
    entries = rows(folder / "index.tsv")
    assert [r["contrast_id"] for r in entries] == ids
    assert len({(r["x_limit"], r["y_limit"]) for r in entries}) == 1
    for i, r in enumerate(entries):
        assert (int(r["page"]), int(r["row"]), int(r["column"])) == (
            i//(columns*height)+1, i//columns % height+1, i % columns+1)
    pdf = (folder/"panels.pdf").read_bytes()
    pages = math.ceil(len(ids)/(columns*height))
    assert pdf.startswith(b"%PDF")
    # The pinned Cairo writes compressed PDF 1.7 object streams.
    objects = [pdf]
    for stream in re.finditer(rb"\nstream\r?\n", pdf):
        try:
            objects.append(zlib.decompress(pdf[stream.end():]))
        except zlib.error:
            pass
    assert sum(len(re.findall(rb"/Type\s*/Page\b", content)) for content in objects) == pages
    for i in range(1, pages+1):
        assert (folder / f"page_{i:03}.png").read_bytes()[:4] == b"\x89PNG"
        ET.parse(folder/f"page_{i:03}.svg")
    return entries
