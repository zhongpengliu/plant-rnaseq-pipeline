"""Quality checks for the tables produced by the RNA-seq workflow."""
import csv
import gzip
import json
import math
import re
import statistics
import zlib
from collections import Counter
from pathlib import Path

from .sample_reads import validate_sample_reads
from . import volcano as vp


DEFAULTS = {
    "fastq_pairs": 10000,
    "retention": [0.50, 0.80],
    "q30": [0.60, 0.85],
    "alignment": [0.50, 0.75],
    "assigned": [0.30, 0.60],
    "annotation": [0.05, 0.40],
    "grey": [0.50, 0.90],
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def thresholds(config):
    require(isinstance(config, dict), "quality must be a mapping")
    for key, value in config.items():
        require(key in DEFAULTS, f"unknown quality setting {key}")
        if key == "fastq_pairs":
            require(type(value) is int and value >= 0, "quality.fastq_pairs must be an integer >= 0")
        else:
            require(isinstance(value, list) and len(value) == 2
                    and all(type(x) in (int, float) for x in value)
                    and 0 <= value[0] <= value[1] <= 1, f"quality.{key}: expected [low, high] in 0..1")
    return {**DEFAULTS, **config}


def table(path, *columns):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        fields = reader.fieldnames
        require(fields and all(fields) and len(set(fields)) == len(fields), f"{path}: invalid header")
        require(set(columns) <= set(fields), f"{path}: missing {sorted(set(columns) - set(fields))}")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path}:{reader.line_num}: bad row length")
            yield row


def identities(ids, expected, label):
    actual = set(ids)
    require(len(ids) == len(actual), f"{label}: duplicate IDs")
    missing, extra = set(expected) - actual, actual - set(expected)
    require(not missing and not extra,
            f"{label}: missing {sorted(missing)[:8]}, unexpected {sorted(extra)[:8]}")


def number(value, low=-math.inf, high=math.inf):
    x = float(value)
    require(not isinstance(value, bool) and math.isfinite(x) and low <= x <= high,
            f"invalid value {value!r}, expected {low}..{high}")
    return x


def read_id(handle, mate, index):
    line = handle.readline()
    if not line:
        return None
    header = line[1:].split()
    seq = handle.readline().rstrip(b"\r\n")
    separator = handle.readline()
    quality = handle.readline().rstrip(b"\r\n")
    require(line.startswith(b"@") and header and separator.startswith(b"+") and seq and len(seq) == len(quality),
            f"R{mate} record {index}: malformed FASTQ")
    identifier = header[0]
    # Common /1, /2 suffixes and Illumina CASAVA mate tags.
    if identifier.endswith((b"/1", b"/2")):
        require(identifier[-1:] == mate.encode(), f"R{mate} record {index}: reversed mate")
        identifier = identifier[:-2]
    if len(header) > 1 and header[1].startswith((b"1:", b"2:")):
        require(header[1][:1] == mate.encode(), f"R{mate} record {index}: reversed mate")
    require(identifier, f"R{mate} record {index}: empty ID")
    return identifier


def fastq_pairs(first, second, limit, expected):
    def open_reads(path):
        return gzip.open(path, "rb") if path.name.endswith(".gz") else path.open("rb")

    require(not first.samefile(second), "R1 and R2 are the same file")
    count = 0
    with open_reads(first) as r1, open_reads(second) as r2:
        while not limit or count < limit:
            left = read_id(r1, "1", count + 1)
            right = read_id(r2, "2", count + 1)
            require(left == right, f"record {count+1}: different read IDs or missing mate")
            if left is None:
                break
            count += 1
        complete = not limit or count < limit or not (r1.peek(1) or r2.peek(1))
    require(count > 0, "empty FASTQ")
    if expected is not None:
        require(count == expected if complete else count < expected,
                f"FASTQ pairs {count}{'' if complete else '+'} disagree with fastp {expected}")
    return f"{count} pairs ({'complete' if complete else 'prefix only'})"


def check_volcano_family(root, config, ids, opts, method="gene", src="", coll=""):
    """Audit significant labels independently against the actual statistical tables."""
    gene = method == "gene"
    if gene:
        de = config.get("differential_expression", {})
        alpha = number(de.get("alpha", .05), 0, 1)
        cutoff = number(de.get("min_abs_log2fc", 1), 0)
        effect = "log2FoldChange" + ("_shrunk" if de.get("lfc_source") == "shrunk" else "")
        key, qcol = "gene_id", "padj"
        single, panels = root/"de/deg", root/"de/volcano_panels"
        mapping = {}
        for entry in table(root/"de/gene_names.tsv", "gene_id", "gene_name"):
            gid = entry["gene_id"]
            require(gid and entry["gene_name"] and gid not in mapping, f"invalid gene name for {gid}")
            mapping[gid] = entry["gene_name"]
    else:
        alpha = number(config["gsea_gsva"].get("alpha", .05), 0, 1)
        cutoff, key = 0, "pathway"
        effect, qcol = ("NES", "padj") if method == "gsea" else ("logFC", "adj.P.Val")
        single = root/vp.pathway_dir(method, src, coll)
        panels = root/vp.pathway_dir(method, src, coll, panels=True)

    def present(path):
        require(path.is_file() and path.stat().st_size > 0, f"missing or empty {path}")

    total = 0
    for cid in ids:
        folder = single/cid
        for product in vp.PUBLIC_FILES:
            present(folder/product)
        path = root/(f"de/contrasts/{cid}.tsv" if gene else vp.pathway_table(method,src,coll,cid))
        hits = {"down":[], "up":[]}
        count = missing = 0
        for row in table(path, key, qcol, effect):
            if any(row[c] in ("", "NA", "NaN", "-Inf", "Inf") for c in (qcol, effect)):
                missing += 1
                continue
            q, x = number(row[qcol],0,1), number(row[effect])
            count += 1
            if q < alpha and abs(x) >= cutoff and x != 0:
                ident = row[key]
                label = mapping[ident] if gene else row["term_name"]
                if not gene and label.strip().upper() in ("", "-", ".", "NA", "N/A", "NULL", "NAN"):
                    label = ident
                hits["up" if x>0 else "down"].append((q,-abs(x),ident,label))
        s, = table(folder/"volcano.summary.tsv", "contrast_id", "method", "labels")
        require((s["contrast_id"],s["method"],s["annotation_source"],s["collection"]) == (cid,method,src,coll)
                and s["effect_column"] == effect and s["adjusted_column"] == qcol
                and math.isclose(number(s["alpha"]),alpha,rel_tol=1e-12)
                and (not gene or math.isclose(number(s["min_abs_log2fc"]),cutoff,rel_tol=1e-12)),
                f"{cid} wrong volcano method, source or cutoffs")
        expected = count, missing, len(hits["down"]), len(hits["up"])
        require(tuple(int(s[k]) for k in ("tested","excluded","negative","positive")) == expected,
                f"{cid} volcano point counts disagree with {path}")
        expected_tags = [(direction,rank,*hit) for direction in ("down","up")
                         for rank,hit in enumerate(sorted(hits[direction])[:opts["labels_per_direction"]],1)]
        tags = list(table(folder/"volcano.labels.tsv","id","name","rank","direction","effect","adjusted_p"))
        require(len(tags)==int(s["labels"])==len(expected_tags),f"{cid} incorrect label count")
        for tag,(direction,rank,q,minus_size,ident,label) in zip(tags,expected_tags):
            value = number(tag["effect"])
            require((tag["direction"],int(tag["rank"]),tag["id"],tag["name"]) == (direction,rank,ident,label)
                    and (value > 0) == (direction=="up")
                    and math.isclose(abs(value),-minus_size,rel_tol=1e-12)
                    and math.isclose(number(tag["adjusted_p"]),q,rel_tol=1e-12),
                    f"{cid} label mismatch for {ident}")
        total += len(tags)
    for rel in vp.panel_files(opts, ids):
        present(panels/rel)
    groups = vp.panel_groups(opts, ids)
    for name, members in groups.items():
        index = list(table(panels/name/"index.tsv", "contrast_id","page","row","column","x_limit","y_limit"))
        require([r["contrast_id"] for r in index] == members, f"wrong panel order for {name}")
        require(len({(r["x_limit"],r["y_limit"]) for r in index})==1, f"unmatched panel axes for {name}")
        cols, rows = opts["panel_columns"], opts["panel_rows"]
        for i,r in enumerate(index):
            require(tuple(int(r[k]) for k in ("page","row","column")) ==
                    (i//(cols*rows)+1, i//cols%rows+1, i%cols+1), f"wrong panel position for {name}")
    return f"{len(ids)} comparisons, {total} labels, {len(groups)} panel groups"


class QualityChecks:
    def __init__(self, results, config, samples, contrasts):
        self.results, self.config = results, config
        self.samples, self.contrasts = samples, contrasts
        self.rows = []
        self.coverage = []
        self.thresholds = None
        self.status = "PASS"

    def add(self, check, target, status, detail):
        if status == "FAIL" or self.status == "PASS":
            self.status = status
        self.rows.append(dict(check=check, target=target, status=status, detail=detail))
        print(f"[{status}] {check} {target} {detail}")

    def check(self, check, target, operation, *args):
        """Collect independent failures without treating missing inputs as zero rates."""
        try:
            result = operation(*args)
            if isinstance(result, str):
                self.add(check, target, "PASS", result)
            return result
        except (ValueError, KeyError, TypeError, OSError, EOFError, csv.Error, zlib.error) as exc:
            self.add(check, target, "FAIL", str(exc))
            return None

    def rate(self, check, target, fraction, detail=""):
        value = number(fraction, 0, 1)
        low, high = self.thresholds[check]
        if check == "grey":
            status = "FAIL" if value > high else "WARNING" if value > low else "PASS"
        else:
            status = "FAIL" if value < low else "WARNING" if value < high else "PASS"
        self.add(check, target, status, f"{value:.4%} {detail}".strip())

    def run(self, resolve, core_only):
        self.thresholds = thresholds(self.config.get("quality", {}))
        self.check("FASTQ paths", "", validate_sample_reads, list(self.samples.values()), resolve)
        for name, row in self.samples.items():
            limit = self.thresholds["fastq_pairs"]
            raw, clean = self.check("fastp", name, self.fastp, name) or (None, None)
            self.check("raw FASTQ", name, fastq_pairs, resolve(row["read1"]), resolve(row["read2"]), limit, raw)
            files = [self.results / "clean" / f"{name}_{mate}.fastp.fq.gz" for mate in (1, 2)]
            self.check("clean FASTQ", name, fastq_pairs, *files, limit, clean)
            self.check("HISAT2", name, self.hisat, name, clean)
        assigned = self.check("featureCounts", "", self.feature_counts)
        genes = self.check("counts", "", self.matrix, "quanti/genes.counts.tsv", assigned)
        tpm = self.check("TPM", "", self.matrix, "quanti/genes.tpm.tsv")
        normalized = self.check("normalized counts", "", self.matrix, "de/normalized_counts.tsv")
        if genes and tpm:
            self.check("TPM genes", "", identities, tpm, genes, "TPM")
        if genes and normalized and not normalized <= genes:
            self.add("normalized counts", "", "FAIL", "unknown genes")
        for name in self.contrasts:
            self.check("DEG", name, self.deg, name, normalized)
        self.check("DE contrasts", "", self.combined, normalized)
        opts = self.check("volcano config", "", vp.settings, self.config, list(self.contrasts))
        if opts:
            self.check("volcano", "DESeq2", check_volcano_family, self.results, self.config,
                       list(self.contrasts), opts)
            gs = self.config.get("gsea_gsva", {})
            if not core_only and gs.get("enabled"):
                for method, src, coll in vp.pathway_families(gs):
                    self.check("volcano", f"{method}/{src}/{coll}", check_volcano_family, self.results,
                               self.config, gs["comparisons"], opts, method, src, coll)
        self.check("PCA", "", self.pca)
        coding = self.check("protein IDs", "", self.protein_ids, genes)
        if core_only:
            return
        if coding:
            self.check("annotation", "", self.annotations, coding)
        if self.config.get("enrichment", {}).get("enabled"):
            self.check("ORA", "", self.enrichment)
        if self.config.get("wgcna", {}).get("enabled"):
            self.check("WGCNA", "", self.wgcna)

    def fastp(self, name):
        data = json.loads((self.results / "qc/fastp" / f"{name}.fastp.json").read_text())["summary"]
        before, after = data["before_filtering"], data["after_filtering"]
        raw, clean = before["total_reads"], after["total_reads"]
        require(all(type(x) is int and x > 0 and x % 2 == 0 for x in [raw, clean]), "invalid paired read totals")
        self.rate("retention", name, clean / raw, f"{clean//2}/{raw//2} pairs")
        self.rate("q30", name, after["q30_rate"], "after filtering")
        return raw // 2, clean // 2

    def hisat(self, name, clean):
        log = (self.results / "aligned" / f"{name}.hisat2.log").read_text()
        found = re.findall(r"^\s*(\d+(?:\.\d+)?)% overall alignment rate\s*$", log, re.M)
        require(len(found) == 1, "expected one HISAT2 alignment summary")
        pairs = re.search(r"^\s*(\d+) reads; of these:", log, re.M)
        if pairs and clean is not None:
            require(int(pairs[1]) == clean, "HISAT2 input does not match fastp")
        self.rate("alignment", name, float(found[0]) / 100)

    def feature_counts(self):
        summary = self.results / "quanti/featureCounts.txt.summary"
        rows = list(table(summary, "Status"))
        require(rows and len({r["Status"] for r in rows}) == len(rows), "empty or duplicate featureCounts status")
        columns = [c for c in rows[0] if c != "Status"]
        names = [Path(c).name.removesuffix(".bam") for c in columns]
        identities(names, self.samples, "featureCounts")
        assigned = {}
        for name, col in zip(names, columns):
            counts = {r["Status"]: int(r[col]) for r in rows}
            total = sum(counts.values())
            require(total > 0 and min(counts.values()) >= 0, f"invalid counts for {name}")
            self.rate("assigned", name, counts["Assigned"] / total, f"{counts['Assigned']}/{total}")
            assigned[name] = counts["Assigned"]
        return assigned

    def matrix(self, relative, assigned=None):
        genes, totals = set(), Counter()
        raw = relative.endswith("genes.counts.tsv")
        for row in table(self.results / relative, "gene_id"):
            gene = row.pop("gene_id")
            if not genes:
                identities(row, self.samples, relative)
            require(gene and gene not in genes, f"{relative}: invalid or duplicate gene {gene}")
            genes.add(gene)
            for name, text in row.items():
                value = number(text, 0)
                if raw:
                    require(value.is_integer(), f"{gene}: non-integer raw counts")
                if value:
                    totals[name] += value
        require(genes, f"{relative}: no genes")
        identities(totals, self.samples, f"{relative} nonzero libraries")
        if assigned:
            for name, count in assigned.items():
                require(count == totals[name], f"{name}: raw count sum {totals[name]} != Assigned {count}")
        self.add("matrix", relative, "PASS", f"{len(genes)} genes, {len(totals)} samples")
        return genes

    def combined(self, normalized):
        # run_deseq2.R emits consecutive blocks, allowing a bounded-memory ID check.
        completed, genes = set(), set()
        previous = None
        keys = ("factor", "numerator", "denominator")
        for row in table(self.results / "de/de_results.tsv", "contrast_id", "gene_id", *keys):
            name = row["contrast_id"]
            if name != previous:
                if previous and normalized:
                    identities(genes, normalized, previous)
                require(name in self.contrasts and name not in completed, f"unexpected contrast block {name}")
                completed.add(name)
                previous = name
                genes.clear()
            require(all(row[key] == self.contrasts[name][key] for key in keys), f"{name}: contrast mismatch")
            for key in ("by", "at", "baseline"):
                require(row.get(key, "") == self.contrasts[name].get(key, ""), f"{name}: {key} mismatch")
            gene = row["gene_id"]
            require(gene and gene not in genes, f"{name}: invalid or duplicate gene {gene}")
            genes.add(gene)
        identities(completed, self.contrasts, "de_results.tsv")
        if normalized:
            identities(genes, normalized, previous)
        return f"{len(completed)} contrast directions"

    def deg(self, name, normalized):
        de = self.config.get("differential_expression", {})
        alpha = number(de.get("alpha", 0.05), 0, 1)
        minimum = number(de.get("min_abs_log2fc", 1), 0)
        suffix = {"raw": "", "shrunk": "_shrunk"}[de.get("lfc_source", "raw")]
        key = "log2FoldChange" + suffix
        genes = set()
        tested = significant = up = down = 0
        path = self.results / "de/contrasts" / f"{name}.tsv"
        for row in table(path, "gene_id", "padj", key, "significant", "is_DEG" + suffix, "regulation" + suffix):
            gene = row["gene_id"]
            require(gene and gene not in genes, f"invalid or duplicate gene {gene}")
            genes.add(gene)
            padj = None if row["padj"] in ("NA", "NaN", "") else number(row["padj"], 0, 1)
            hit = padj is not None and padj < alpha
            require(row["significant"].upper() == str(hit).upper(), f"significance mismatch for {gene}")
            tested += padj is not None
            significant += hit
            lfc = None if row[key] in ("NA", "NaN", "") else number(row[key])
            deg = hit and lfc is not None and abs(lfc) >= minimum and lfc != 0
            direction = "untested" if padj is None or lfc is None else "not_DEG"
            if deg:
                direction = "up" if lfc > 0 else "down"
                up += lfc > 0
                down += lfc < 0
            require(row["is_DEG" + suffix].upper() == str(deg).upper() and row["regulation" + suffix] == direction,
                    f"DEG classification mismatch for {gene}")
        if normalized:
            identities(genes, normalized, "DE genes")
        require(tested, "no finite padj")
        status = "WARNING" if significant in (0, tested) else "PASS"
        self.add("DEG", name, status, f"genes={len(genes)} tested={tested} padj<{alpha}: {significant}; "
                 f"abs({key})>={minimum}: up={up} down={down}")

    def pca(self):
        rows = list(table(self.results / "de/pca_scores.tsv", "sample_id", "condition", "PC1", "PC2"))
        if not rows:
            self.add("PCA", "", "WARNING", "no scores. Check logs/sample_statistics.log")
            return
        identities([r["sample_id"] for r in rows], self.samples, "PCA")
        for row in rows:
            require(row["condition"] == self.samples[row["sample_id"]]["condition"],
                    f"PCA condition mismatch for {row['sample_id']}")
        # This screen is descriptive only. Never remove samples or modify the fit.
        outliers = set()
        for axis in ("PC1", "PC2"):
            values = [number(r[axis]) for r in rows]
            center = statistics.median(values)
            mad = statistics.median(abs(v - center) for v in values)
            if mad > 0:
                outliers.update(r["sample_id"] for r, v in zip(rows, values)
                                if abs(v - center) > 3 * 1.4826 * mad)
        self.add("PCA", "", "WARNING" if outliers else "PASS",
                 f"{len(rows)} samples, extreme coordinates: {sorted(outliers)}")

    def protein_ids(self, genes):
        coding = [r["gene_id"] for r in table(self.results / "reference/protein_selection.tsv", "gene_id")]
        require(coding and all(coding), "missing coding genes")
        with (self.results / "reference/genes.longest_cds.pep.fa").open() as stream:
            fasta = [line[1:].strip().split(" ", 1)[0] for line in stream if line.startswith(">")]
        identities(coding, fasta, "protein_selection")
        identities(fasta, coding, "protein FASTA")
        coding = set(coding)
        if genes:
            missing = coding - genes
            require(len(missing) < len(coding), "no protein gene IDs found in counts")
            self.add("protein/count IDs", "", "WARNING" if missing else "PASS",
                     f"{len(coding) - len(missing)}/{len(coding)} coding genes matched")
        return coding

    def annotations(self, coding):
        sources = {}
        from .annotation_plan import sources as selected
        for source in selected(self.config):
            root = self.results / "annotations" / source
            with (root / "genes.emapper.annotations").open() as stream:
                ids = [s.split("\t", 1)[0].strip() for s in stream if s.strip() and not s.startswith("#")]
            require(len(ids) == len(set(ids)), f"{source}: duplicate annotation query IDs")
            unknown = set(ids) - coding
            require(not unknown, f"{source}: unmatched annotation IDs {sorted(unknown)[:8]}")
            stats = {}
            for row in table(root / "orgdb/annotation_stats.tsv", "Database", "Annotated_Genes", "Coding_Genes"):
                name = row["Database"]
                count = int(row["Annotated_Genes"])
                require(name not in stats and int(row["Coding_Genes"]) == len(coding)
                        and 0 <= count <= len(ids), f"{source}: invalid coverage for {name}")
                stats[name] = count
            require(stats["EggNOG"] == len(ids), f"{source}: inconsistent annotation total")
            self.rate("annotation", source, len(ids) / len(coding), f"{len(ids)}/{len(coding)}")
            sources[source] = stats
        if not sources:
            return
        for db in ("EggNOG", "GO", "KEGG_KO", "KEGG_Pathway", "COG"):
            a, b = (sources[src][db] if src in sources else None for src in ("eggnog5", "eggnog7"))
            self.coverage.append(dict(database=db, coding_genes=len(coding),
                                      eggnog5_genes=a, eggnog7_genes=b,
                                      eggnog5_fraction=a / len(coding) if a is not None else None,
                                      eggnog7_fraction=b / len(coding) if b is not None else None,
                                      delta_7_minus_5=(b - a) / len(coding) if len(sources) == 2 else None))

    def enrichment(self):
        cfg = self.config["enrichment"]
        targets = list(cfg.get("comparisons", []))
        targets.extend(f"intersections/{name}" for name in cfg.get("intersections", {}))
        require(targets and cfg["annotation_sources"], "no configured ORA targets")
        for source in cfg["annotation_sources"]:
            for name in targets:
                target = f"{source}/{name}"
                self.check("ORA", target, self.ora_summary, target)

    def ora_summary(self, target):
        root = self.results / "enrichment" / target
        fields = ["eligible_de_genes", "input_genes", "background_genes",
                  "foreground_genes", "tested_terms", "significant_terms"]
        expected = {(m, a) for m in ("all", "up", "down") for a in ("GO_BP", "GO_CC", "GO_MF", "KEGG")}
        empty = []
        for row in table(root / "summary.tsv", "mode", "analysis", "status", *fields):
            key = row["mode"], row["analysis"]
            require(key in expected, f"unexpected or duplicate analysis {key}")
            expected.remove(key)
            eligible, inputs, background, foreground, tested, sig = (int(row[k]) for k in fields)
            require(0 <= foreground <= min(background, inputs) <= max(background, inputs) <= eligible
                    and 0 <= sig <= tested, f"{key}: inconsistent gene or term counts")
            status = ("no_annotation" if not background else "empty_foreground" if not foreground
                      else "no_tested_terms" if not tested else "ok")
            require(row["status"] == status and (foreground or not tested), f"{key}: invalid status")
            if status != "ok":
                empty.append("/".join(key) + "=" + status)
            for file, col, n in (("all", "ID", tested), ("significant", "ID", sig),
                                 ("foreground", "gene_id", foreground)):
                path = root.joinpath(*key, file + ".tsv")
                require(sum(1 for _ in table(path, col)) == n, f"{key}: {file} disagrees with summary")
        require(not expected, f"missing analyses: {sorted(expected)}")
        self.add("ORA", target, "WARNING" if empty else "PASS", ", ".join(empty) or "12 analyses checked")

    def wgcna(self):
        cfg = self.config["wgcna"]
        root = self.results / "wgcna"
        expected = set(self.samples) - set(cfg.get("exclude_samples", []))
        require(len(expected) >= 15, f"only {len(expected)} network samples")
        for file in ("samples_used", "module_eigengenes", "trait_values"):
            rows = list(table(root / (file + ".tsv"), "sample_id"))
            identities([r["sample_id"] for r in rows], expected, file)
            if file == "trait_values":
                traits = set(rows[0]) - {"sample_id"}
                require(traits, "no traits")
                for trait in traits:
                    require(len({number(r[trait]) for r in rows}) > 1, f"constant trait {trait}")
        sizes = {}
        for row in table(root / "module_sizes.tsv", "module", "gene_count"):
            key = row["module"]
            require(key and key not in sizes and int(row["gene_count"]) > 0, f"invalid module {key}")
            sizes[key] = int(row["gene_count"])
        require(sizes, "empty module table")
        genes = list(table(root / "module_genes.tsv", "gene_id", "module"))
        require(len({r["gene_id"] for r in genes}) == len(genes), "duplicate module gene IDs")
        require(Counter(r["module"] for r in genes) == sizes, "module sizes disagree with memberships")
        self.rate("grey", "WGCNA", sizes.get("grey", 0) / len(genes), f"genes={len(genes)}")
        pairs = {(m, t) for m in sizes if m != "grey" for t in traits}
        for row in table(root / "module_trait_correlations.tsv", "module", "trait", "correlation", "padj", "n_samples"):
            pair = (row["module"], row["trait"])
            require(pair in pairs and int(row["n_samples"]) == len(expected), f"invalid correlation {pair}")
            pairs.remove(pair)
            number(row["correlation"], -1, 1)
            number(row["padj"], 0, 1)
        require(not pairs, f"missing {len(pairs)} module-trait pairs")
        cutoff = number(cfg.get("r2_cutoff", 0.8), 0, 1)
        fits = {int(r["Power"]): number(r["SFT.R.sq"]) for r in table(root / "soft_threshold.tsv", "Power", "SFT.R.sq")
                if r["SFT.R.sq"] not in ("NA", "NaN", "")}
        require(fits, "missing soft threshold diagnostics")
        power = cfg.get("power")
        score = fits.get(power) if power is not None else max(fits.values())
        self.add("WGCNA", "", "PASS" if score is not None and score > cutoff else "WARNING",
                 f"samples={len(expected)}, modules={len(sizes.keys() - {'grey'})}, "
                 f"{'best scanned' if power is None else 'power=' + str(power)} R²={score}")
