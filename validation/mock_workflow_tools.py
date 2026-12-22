#!/usr/bin/env python3
"""TEST ONLY: simulated executables for checking the real Snakemake DAG.

These are not biological tools. Never place this file or its symlinks on a
production PATH. The tests verify orchestration and argument/file contracts.
"""
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import sys

tool = Path(sys.argv[0]).name
args = sys.argv[1:]

# Run the design check for real, outside the simulated analysis-tool log.
if tool == "Rscript" and any(Path(arg).name == "check_design.R" for arg in args):
    os.execv(os.environ["REAL_RSCRIPT"], [os.environ["REAL_RSCRIPT"], *args])

# 每次实际执行的命令另存一行；调度测试据此判断配置变更是否真的重跑。
# 这些记录不供正式运行使用，也不把替身产生的结果当成科学实测。
if os.environ.get("MOCK_TOOL_LOG"):
    with open(os.environ["MOCK_TOOL_LOG"], "a") as handle:
        handle.write(json.dumps(dict(tool=tool, args=args, environment=os.environ.get("MOCK_ENV"))) + "\n")


def value(flag):
    return args[args.index(flag) + 1]


def write(path, content):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)


def reference_records(path):
    """Small GFF3/GTF adapter for orchestration tests, not a biological parser."""
    rows = [line.split("\t") for line in Path(path).read_text().splitlines()
            if line.strip() and not line.startswith("#")]
    transcripts, children = {}, []
    is_gtf = any('transcript_id "' in row[8] for row in rows)
    if is_gtf:
        for row in rows:
            attrs = dict(re.findall(r'(\w+) "([^\"]+)"', row[8]))
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            info = transcripts.setdefault(tid, dict(gene=attrs["gene_id"], row=row.copy()))
            info["row"][3] = str(min(int(info["row"][3]), int(row[3])))
            info["row"][4] = str(max(int(info["row"][4]), int(row[4])))
            if row[2] in {"exon", "CDS"}:
                children.append((tid, row.copy()))
    else:
        for row in rows:
            attrs = dict(item.split("=", 1) for item in row[8].strip(";").split(";") if "=" in item)
            kind = row[2].lower()
            if kind.endswith("rna") or kind.endswith("transcript"):
                transcripts[attrs["ID"]] = dict(gene=attrs.get("geneID") or attrs.get("Parent"), row=row.copy())
        for row in rows:
            if row[2] not in {"exon", "CDS"}:
                continue
            attrs = dict(item.split("=", 1) for item in row[8].strip(";").split(";") if "=" in item)
            for tid in attrs.get("Parent", "").split(","):
                children.append((tid, row.copy()))
    return transcripts, children, is_gtf


def mock_gffread():
    transcripts, children, is_gtf = reference_records(args[0])
    extracting = "-x" in args or "-y" in args
    mode = "extract" if extracting else "gtf" if "-T" in args else "gff"
    if os.environ.get("MOCK_GFFREAD_LOG"):
        with open(os.environ["MOCK_GFFREAD_LOG"], "a") as handle:
            handle.write(json.dumps(dict(mode=mode, args=args, transcript_ids=sorted(transcripts),
                                        source=Path(args[0]).read_text())) + "\n")
    if os.environ.get("MOCK_GFFREAD_FAIL") == mode:
        raise SystemExit("simulated gffread failure")
    if extracting:
        if "-x" not in args or ("-y" in args and "-S" not in args):
            raise SystemExit("Representative extraction requires -x, and translation requires -y/-S")
        lengths = {}
        for tid, row in children:
            if row[2] == "CDS" and tid != os.environ.get("MOCK_GFFREAD_OMIT"):
                lengths[tid] = lengths.get(tid, 0) + int(row[4]) - int(row[3]) + 1
        write(value("-x"), "".join(f">{tid}\n{'ATG' * (length // 3) + 'A' * (length % 3)}\n"
                                    for tid, length in sorted(lengths.items())))
        if "-y" in args:
            write(value("-y"), "".join(f">{tid}\n{'M' * (length // 3)}*\n"
                                        for tid, length in sorted(lengths.items())))
    elif mode == "gtf":
        if is_gtf:
            shutil.copyfile(args[0], value("-o"))
            return
        result = []
        for tid, info in sorted(transcripts.items()):
            row = info["row"].copy()
            row[2], row[7] = "transcript", "."
            row[8] = f'gene_id "{info["gene"]}"; transcript_id "{tid}";'
            result.append("\t".join(row) + "\n")
            for child_tid, child in children:
                if child_tid == tid:
                    child = child.copy()
                    child[8] = row[8]
                    result.append("\t".join(child) + "\n")
        write(value("-o"), "".join(result))
    else:
        result = ["##gff-version 3\n"]
        for tid, info in sorted(transcripts.items()):
            row = info["row"].copy()
            row[2], row[7], row[8] = "transcript", ".", f'ID={tid};geneID={info["gene"]}'
            result.append("\t".join(row) + "\n")
            for child_tid, child in children:
                if child_tid == tid:
                    child = child.copy()
                    child[8] = f"Parent={tid}"
                    result.append("\t".join(child) + "\n")
        write(value("-o"), "".join(result))


if tool == "fastqc":
    assert 1 <= int(value("--threads")) <= 2
    folder = Path(value("--outdir"))
    phase = folder.name
    assert phase in ("raw", "clean"), folder
    for source in args[-2:]:
        assert Path(source).is_file(), source
        name = Path(source).name.removesuffix(".gz").removesuffix(".fastq").removesuffix(".fq")
        assert name.endswith("." + phase), (name, phase)
        if phase == "clean":
            assert Path(source).resolve().parent.name == "clean", source
        write(folder / (name + "_fastqc.html"), "<html>MOCK ONLY</html>")
        write(folder / (name + "_fastqc.zip"), "MOCK ZIP: no biological or graphic evidence\n")
elif tool == "fastp":
    assert 1 <= int(value("--thread")) <= 16
    assert value("--qualified_quality_phred") == "15"
    assert value("--unqualified_percent_limit") == "40"
    assert value("--n_base_limit") == "5"
    assert value("--length_required") == os.environ.get("MOCK_EXPECT_FASTP_LENGTH", "15")
    assert "--detect_adapter_for_pe" in args
    # RNA-seq 清洗不能顺便去重或合并；正式参数也不启用这些额外处理。
    assert "--dedup" not in args and "--merge" not in args
    for source_flag, output_flag in (("--in1", "--out1"), ("--in2", "--out2")):
        output = Path(value(output_flag))
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(value(source_flag), output)
    write(value("--html"), "<html>MOCK ONLY: not a quality assessment</html>")
    write(value("--json"), json.dumps({"mock_only": True}))
    print("MOCK ONLY: simulated fastp report")
elif tool == "multiqc":
    folder = Path(value("--outdir"))
    write(folder / (value("--filename") if "--filename" in args else "multiqc_report.html"), "<html>MOCK ONLY</html>")
    (folder / "multiqc_data").mkdir(parents=True, exist_ok=True)
    write(folder / "multiqc_data/multiqc_general_stats.txt", "MOCK ONLY\n")
elif tool == "gffread":
    if "--version" in args:
        print("0.12.9 (mock)")
    else:
        mock_gffread()
elif tool == "hisat2-build":
    for i in range(1, 9):
        write(args[-1] + f".{i}.ht2", "MOCK index\n")
elif tool == "hisat2":
    if "--version" in args:
        print("hisat2-align-s version 2.2.3 (mock)")
    else:
        strand = os.environ.get("MOCK_EXPECT_LIBRARY_TYPE", "unstranded")
        if strand == "unstranded":
            assert "--rna-strandness" not in args
        else:
            assert value("--rna-strandness") == strand
        content = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:120\n"
        if "-S" in args:
            write(value("-S"), content)
        else:
            print(content, end="")
        print("HISAT2 summary stats:\n\tTotal pairs: 4\n\t\tAligned concordantly or discordantly 0 time: 0 (0.00%)\n\t\tAligned concordantly 1 time: 4 (100.00%)\n\t\tAligned concordantly >1 times: 0 (0.00%)\n\t\tAligned discordantly 1 time: 0 (0.00%)\n\tTotal unpaired reads: 0\n\t\tAligned 0 time: 0 (0.00%)\n\t\tAligned 1 time: 0 (0.00%)\n\t\tAligned >1 times: 0 (0.00%)\n\tOverall alignment rate: 100.00%", file=sys.stderr)
elif tool == "samtools":
    if args[0] == "--version":
        print("samtools 1.24 (mock)")
    elif args[0] == "sort":
        if args[-1] == "-":
            sys.stdin.buffer.read()
        else:
            Path(args[-1]).read_bytes()
        write(value("-o"), "MOCK sorted BAM\n")
    elif args[0] == "index":
        selectors = [flag for flag in ("-b", "-c") if flag in args]
        if len(selectors) != 1:
            raise SystemExit("BAM indexing must explicitly select one BAI/CSI flag")
        index_format = "bai" if selectors[0] == "-b" else "csi"
        if not args[-1].endswith(".bam." + index_format):
            raise SystemExit("BAM index suffix does not match the selected format")
        if os.environ.get("MOCK_FAIL_INDEX") in {"all", Path(args[-2]).name}:
            raise SystemExit("MOCK_INDEX_FAILURE_MARKER: simulated index failure")
        write(args[-1], "MOCK " + index_format.upper() + "\n")
    elif args[0] != "quickcheck":
        raise SystemExit("Unexpected samtools command")
elif tool == "featureCounts":
    if "-v" in args:
        print("featureCounts v2.1.1 (mock)")
    else:
        bamfiles = args[args.index("-o") + 2:]
        expected = [line.split("\t", 1)[0] for line in Path("samples.tsv").read_text().splitlines()[1:]]
        assert expected and [Path(name).stem for name in bamfiles] == expected, bamfiles
        assert all(Path(path).is_file() for path in bamfiles)
        assert 1 <= int(value("-T")) <= 32
        assert value("-Q") == os.environ.get("MOCK_EXPECT_FEATURECOUNTS_MAPQ", "10")
        assert value("-s") == {"unstranded": "0", "FR": "1", "RF": "2"}[os.environ.get("MOCK_EXPECT_LIBRARY_TYPE", "unstranded")]
        assert ("--primary" in args) == (os.environ.get("MOCK_EXPECT_FEATURECOUNTS_PRIMARY", "true") == "true")
        assert "-p" in args and "--countReadPairs" in args and "-M" not in args
        header = "\t".join(bamfiles)
        write(value("-o"), "# Program:featureCounts v2.1.1; MOCK ONLY\nGeneid\tChr\tStart\tEnd\tStrand\tLength\t" + header + "\n" +
              "gene1\tchr1\t1\t9\t+\t9\t" + "\t".join(["60"] * len(bamfiles)) + "\n" +
              "gene2\tchr1\t20\t28\t+\t9\t" + "\t".join(["40"] * len(bamfiles)) + "\n")
        write(value("-o") + ".summary", "Status\t" + header + "\nAssigned\t" +
              "\t".join(["100"] * len(bamfiles)) + "\nUnassigned_NoFeatures\t" + "\t".join(["0"] * len(bamfiles)) + "\n")
elif tool == "emapper.py":
    if "--version" in args:
        print("emapper-" + ("3.0.0-beta6" if os.environ.get("MOCK_ENV") == "eggnog7" else "2.1.15") + " (mock)")
    else:
        if os.environ.get("MOCK_ENV") == "eggnog7":
            data = Path(value("--data_dir"))
            # 实际规则必须复制完整配套数据库到本地，且不能混传另一搜索器参数。
            assert "scratch7" in str(data)
            for filename in ("eggnog.db", "eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl", "go-basic.obo"):
                assert (data / filename).is_file(), filename
            if value("-m") == "mmseqs":
                for suffix in ("", ".dbtype", ".index", ".lookup", ".source", "_h", "_h.dbtype", "_h.index"):
                    assert Path(value("--mmseqs_db") + suffix).is_file(), suffix
                assert "--dmnd_sensmode" not in args and "--final_sens" in args
                assert not (data / "eggnog_proteins.dmnd").exists()
            else:
                assert (data / "eggnog_proteins.dmnd").is_file()
                assert "--dmnd_sensmode" in args and "--final_sens" not in args
                assert not (data / "mmseqs").exists()
        folder = Path(value("--output_dir"))
        prefix = value("--output")
        write(folder / (prefix + ".emapper.annotations"), "## TEST ONLY\n#query\tPreferred_name\tGOs\tKEGG_ko\tKEGG_Pathway\tCOG_category\n" +
              "gene1\tA\tGO:0008150\tko:K00001\tmap00010\tA\ngene2\tB\t-\t-\t-\t-\n")
        for suffix in ("seed_orthologs", "orthologs"):
            write(folder / (prefix + ".emapper." + suffix), "# simulated\ngene1\t1000.p1\n")
elif tool == "diamond":
    if args[0] == "version":
        version = "2.0.15" if os.environ.get("MOCK_ENV") == "eggnog5" else "2.1.16"
        print("diamond version " + version + " (mock)")
    elif args[0] == "blastp":
        write(value("-o"), "gene1\t1000.p1\t90.0\t3\t0\t0\t1\t3\t1\t3\t1e-10\t50\n" +
              "gene2\t1000.p2\t95.0\t3\t0\t0\t1\t3\t1\t3\t1e-12\t60\n")
    elif args[0] == "dbinfo":
        print("MOCK DIAMOND database")
elif tool == "mmseqs":
    assert args == ["version"]
    print("18.8cc5c (mock)")
elif tool == "Rscript":
    if args[0] == "-e":
        print(json.dumps({"DESeq2": "1.50.2", "edgeR": "4.8.2", "AnnotationForge": "1.52.0", "AnnotationDbi": "1.72.0",
                          "GO.db": "3.22.0", "jsonlite": "2.0.0", "Rsubread": "2.24.0", "clusterProfiler": "4.18.4",
                          "ggvenn": "0.1.19", "ggVennDiagram": "1.5.7"}))
    elif Path(args[0]).name == "plot_deg_venn.R":
        # Scheduling/output completeness only; real ggvenn and set math are tested separately.
        folder = Path(value("--outdir"))
        comparisons = value("--comparisons").split(",")
        chart = value("--plot-type")
        if chart == "auto":
            chart = "venn" if len(comparisons) <= 4 else "upset"
        if folder.exists():
            shutil.rmtree(folder)
        for direction in ("all", "up", "down"):
            for name in (f"{chart}.pdf", f"{chart}.svg", f"{chart}.png", "sets.tsv", "membership.tsv"):
                write(folder / direction / name, "MOCK ONLY: no biological or graphic evidence\n")
            for subdir in ("regions", "regions_named"):
                (folder / direction / subdir).mkdir(parents=True, exist_ok=True)
            rows = ["region_id\tsets\texcluded_sets\tn_genes\tgene_file\tnamed_gene_file\n"]
            all_mask = "1" * len(comparisons)
            for mask in range(1, 2 ** len(comparisons)):
                bits = format(mask, f"0{len(comparisons)}b")
                sets = ";".join(cid for cid, bit in zip(comparisons, bits) if bit == "1")
                excluded = ";".join(cid for cid, bit in zip(comparisons, bits) if bit == "0")
                present = direction != "down" and bits == all_mask
                numbered = f"regions/{bits}.tsv" if present else ""
                named = "regions_named/common_to_all.tsv" if present else ""
                rows.append(f"{bits}\t{sets}\t{excluded}\t{int(present)}\t{numbered}\t{named}\n")
                if present:
                    write(folder / direction / numbered, "gene_id\ngene1\n")
                    write(folder / direction / named, "gene_id\ngene1\n")
            write(folder / direction / "regions.tsv", "".join(rows))
    elif "--validate-only" in args:
        os.execv(os.environ["REAL_RSCRIPT"], [os.environ["REAL_RSCRIPT"], *args])
    elif Path(args[0]).name == "__tmp_runTMM.R":
        # Original Perl executes its generated R helper; only its math is mocked here.
        code = Path(args[0]).read_text()
        matrix_file = re.search(r'read.table\("([^\"]+)"', code).group(1)
        with open(matrix_file) as handle:
            sample_ids = next(csv.reader(handle, delimiter="\t"))[1:]
        write(matrix_file + ".TMM_info.txt", "group\tlib.size\tnorm.factors\teff.lib.size\n" +
              "".join(f"{sid}\t1000000\t1\t1000000\n" for sid in sample_ids))
    elif Path(args[0]).name == "expression_matrices.R":
        folder = Path(value("--outdir"))
        with open(value("--samples")) as handle:
            samples = [row["sample_id"] for row in csv.DictReader(handle, delimiter="\t")]
        with open(value("--feature-counts")) as handle:
            rows = list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))
        for metric in ("counts", "tpm", "cpm"):
            numbers = [60, 40] if metric == "counts" else [600000, 400000]
            write(folder / ("genes." + metric + ".tsv"), "gene_id\t" + "\t".join(samples) + "\n" +
                  "".join(f"gene{i}\t" + "\t".join([str(number)] * len(samples)) + "\n" for i, number in enumerate(numbers, 1)))
        write(folder / "gene_lengths.tsv", "gene_id\texonic_length_bp\ngene1\t9\ngene2\t9\n")
        for sid in samples:
            write(folder / (sid + ".counts.tsv"), "gene_id\tcounts\tfpkm\ttpm\tcpm\texonic_length_bp\ngene1\t60\t1\t600000\t600000\t9\ngene2\t40\t1\t400000\t400000\t9\n")
            write(folder / (sid + ".counts.tsv.summary"), "Status\t" + sid + ".bam\nAssigned\t100\n")
    elif Path(args[0]).name == "normalize_counts.R":
        # Orchestration contract only; real edgeR math is tested separately.
        folder = Path(value("--outdir"))
        for name, source in (("genes.tmm.cpm.tsv", "--counts"), ("genes.tmm.logcpm.tsv", "--counts")):
            shutil.copyfile(value(source), folder / name)
        with open(value("--counts")) as handle:
            sample_ids = next(csv.reader(handle, delimiter="\t"))[1:]
        for name in ("tmm_factors.tsv",):
            write(folder / name, "sample_id\tlibrary_size\tnormalization_factor\teffective_library_size\n" +
                  "".join(f"{sid}\t1\t1\t1\n" for sid in sample_ids))

    elif Path(args[0]).name == "run_deseq2.R":
        assert "--plot-config" not in args
        assert value("--alpha") == os.environ.get("MOCK_EXPECT_DE_ALPHA", "0.05")
        folder = Path(value("--outdir"))
        with open(value("--contrasts")) as h:
            rows = list(csv.DictReader(h, delimiter="\t"))
        shutil.copyfile(value("--counts"), folder / "normalized_counts.tsv")
        table = "gene_id\tbaseMean\tlog2FoldChange\tpvalue\tpadj\ngene1\t45\t1\t0.01\t0.02\n"
        for row in rows:
            write(folder / "contrasts" / (row["contrast_id"] + ".tsv"), table)
        write(folder / "de_results.tsv", "contrast_id\tfactor\tnumerator\tdenominator\t" + table.splitlines()[0] + "\n" +
              "\n".join("\t".join(row[k] for k in ("contrast_id", "factor", "numerator", "denominator")) + "\t" + table.splitlines()[1] for row in rows) + "\n")
        for name in ("size_factors.tsv", "deseq2_dataset.rds", "gene_filter.tsv", "design_matrix.tsv", "contrast_weights.tsv"):
            write(folder / name, "MOCK ONLY\n")
    elif Path(args[0]).name == "sample_statistics.R":
        assert Path(value("--model")).is_file()
        folder = Path(value("--outdir"))
        for name in ("sample_statistics.rds", "pca_scores.tsv", "sample_correlations.tsv"):
            write(folder / name, "MOCK ONLY\n")
    elif Path(args[0]).name == "contrast_tables.R":
        folder = Path(value("--outdir"))
        assert Path(value("--table")).is_file() and Path(value("--normalized")).is_file()
        assert folder.name == value("--id")
        for n in ("all.tsv","up.tsv","down.tsv","heatmap.zscore.tsv"):
            write(folder / n, "gene_id\n")
        write(folder / "summary.tsv", "contrast_id\ttested\tuntested\tup\tdown\n"+folder.name+"\t1\t0\t1\t0\n")
        write(folder / "plot_data.rds", "MOCK ONLY\n")
    elif Path(args[0]).name == "de_figures.R":
        folder = Path(value("--outdir"))
        assert Path(value("--data")).is_file()
        assert folder.name == value("--id")
        if os.environ.get("MOCK_FAIL_PLOT") == "de_figures.R":
            raise SystemExit("MOCK_PLOT_FAILURE_MARKER: simulated contrast plot failure")
        for ext in ("pdf","svg","png"):
            write(folder / f"heatmap.{ext}", "MOCK ONLY\n")
    elif Path(args[0]).name == "volcano.R":
        plan = json.loads(value("--plan"))
        folder = Path(plan["out"])
        if os.environ.get("MOCK_FAIL_PLOT") == "volcano.R":
            raise SystemExit("MOCK_PLOT_FAILURE_MARKER: simulated volcano plot failure")
        if plan["kind"] == "single":
            assert Path(plan["table"]).is_file()
            assert not plan["names"] or Path(plan["names"]).is_file()
            for ext in ("pdf", "svg", "png", "summary.tsv", "labels.tsv", "points.rds"):
                write(folder / f"volcano.{ext}", "MOCK ONLY\n")
        else:
            assert plan["kind"] == "panels"
            assert all(Path(x).is_file() for x in plan["paths"].values())
            per_page = plan["columns"] * plan["rows"]
            for group, members in plan["groups"].items():
                for name in ("panels.pdf","index.tsv"):
                    write(folder / group / name, "MOCK ONLY\n")
                for start in range(0, len(members), per_page):
                    for ext in ("svg", "png"):
                        write(folder / group / f"page_{start//per_page+1:03}.{ext}", "MOCK ONLY\n")
    elif Path(args[0]).name == "plot_deseq2.R":
        assert Path(value("--statistics")).is_file()
        assert Path(value("--plot-config")).is_file()
        if os.environ.get("MOCK_FAIL_PLOT") == "plot_deseq2.R":
            raise SystemExit("MOCK_PLOT_FAILURE_MARKER: simulated DE plot failure")
        folder = Path(value("--outdir"))
        for ext in ("pdf","svg","png"):
            write(folder / f"sample_correlations.{ext}", "MOCK ONLY\n")
        for name in ("pca.pdf", "pca.svg", "pca.png", "sample_distances.pdf", "sample_distances.svg", "sample_distances.png"):
            write(folder / name, "MOCK ONLY\n")
    elif Path(args[0]).name == "emapperx.R":
        assert "--plot-config" not in args
        folder = Path(value("--outdir"))
        library = folder / "R_Library"
        library.mkdir(parents=True, exist_ok=True)
        archive = (folder / "custom_orgdb.tar.gz").resolve()
        archive.write_bytes(gzip.compress(b"simulated package archive"))
        for name in ("gene2go.tsv", "go_term_names.tsv", "annotation_stats.tsv", "go_level2.tsv",
                     "kegg_pathways.tsv", "kegg_classification.tsv", "kegg_unmapped.tsv",
                     "cog_annotations.tsv", "cog_classification.tsv", "cog_unmapped.tsv"):
            write(folder / name, "mode\nmock: report contents are not a biological validation\n")
        for name in ("stats.tsv", "go_dropped.tsv", "README.txt"):
            write(folder / name, "MOCK ONLY\n")
    elif Path(args[0]).name == "plot_orgdb.R":
        assert Path(value("--plot-config")).is_file()
        folder = Path(value("--outdir"))
        for name in ("go_level2.tsv", "kegg_classification.tsv", "cog_classification.tsv"):
            assert (folder / name).is_file(), name
        if os.environ.get("MOCK_FAIL_PLOT") == "plot_orgdb.R":
            raise SystemExit("MOCK_PLOT_FAILURE_MARKER: simulated OrgDB plot failure")
        for figure in ("go_level2", "kegg_classification", "cog_classification"):
            for extension in ("pdf", "svg", "png"):
                write(folder / (figure + "." + extension), "MOCK ONLY: no graphic evidence\n")
            (folder / (figure + ".pages")).mkdir(parents=True, exist_ok=True)
            for extension in ("svg", "png"):
                write(folder / (figure + ".pages") / ("page_001." + extension), "MOCK ONLY\n")
    elif Path(args[0]).name == "run_enrichment.R":
        assert "--plot-config" not in args and "--top-n" not in args
        for flag in ("--de-results", "--kegg-mapping", "--kegg-dictionary"):
            assert Path(value(flag)).is_file(), flag
        assert Path(value("--orgdb-library")).is_dir()
        folder = Path(value("--outdir"))
        write(folder / "summary.tsv", "mode\tanalysis\tstatus\nall\tKEGG\tmock_only\n")
        for analysis in ("DE", "GO_BP", "GO_CC", "GO_MF", "KEGG"):
            write(folder / ("background." + analysis + ".tsv"), "gene_id\ngene1\n")
        for mode in ("all", "up", "down"):
            write(folder / mode / "genes.tsv", Path(value("--de-results")).read_text())
            for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG"):
                table = "ID\tDescription\tGeneRatio\tBgRatio\tpvalue\tp.adjust\tqvalue\tgeneID\tCount\nterm1\tMock only\t1/1\t1/2\t0.01\t0.02\tNA\tgene1\t1\n"
                for name in ("all.tsv", "significant.tsv"):
                    write(folder / mode / analysis / name, table)
                write(folder / mode / analysis / "foreground.tsv", "gene_id\ngene1\n")
    elif Path(args[0]).name == "plot_enrichment.R":
        assert Path(value("--plot-config")).is_file()
        assert int(value("--top-n")) > 0
        folder = Path(value("--outdir"))
        if os.environ.get("MOCK_FAIL_PLOT") == "plot_enrichment.R":
            raise SystemExit("MOCK_ENRICHMENT_PLOT_FAILURE: test-only failure")
        for mode in ("all", "up", "down"):
            for analysis in ("GO_BP", "GO_CC", "GO_MF", "KEGG"):
                assert (folder / mode / analysis / "significant.tsv").is_file()
                for kind in ("dotplot", "barplot"):
                    for extension in ("pdf", "svg", "png"):
                        write(folder / mode / analysis / (kind + "." + extension), "MOCK ONLY: no graphic evidence\n")
    elif Path(args[0]).name == "prepare_pathways.R":
        assert "--plot-config" not in args and "--kegg-cache" not in args
        for flag in ("--model", "--de-results", "--contrasts", "--kegg-mapping", "--kegg-dictionary"):
            assert Path(value(flag)).is_file(), flag
        assert Path(value("--orgdb-library")).is_dir()
        if value("--pathways") == "auto":
            assert Path(value("--enrichment")).is_file()
        else:
            assert value("--enrichment") == "none"
        folder = Path(value("--outdir"))
        for name in ("selected_pathways.tsv", "pathway_genes.tsv", "gene_ko.tsv", "ko_log2fc.tsv",
                     "heatmap.vst.tsv", "heatmap.zscore.tsv", "samples.tsv", "summary.tsv"):
            write(folder / name, "MOCK MODULE11 ONLY: no biological calculation\n")
    elif Path(args[0]).name == "plot_pathways.R":
        assert Path(value("--plot-config")).is_file()
        folder = Path(value("--data-dir"))
        assert (folder / "selected_pathways.tsv").is_file()
        if os.environ.get("MOCK_FAIL_PLOT") == "plot_pathways.R":
            raise SystemExit("MOCK_PATHWAY_PLOT_FAILURE: test-only failure")
        for name in ("pathview", "heatmaps"):
            write(folder / name / "README.txt", "MOCK ONLY: no graphic evidence\n")
        write(folder / "plot_status.tsv", "MOCK ONLY\n")
    else:
        raise SystemExit("Unexpected Rscript call")
else:
    raise SystemExit("Unexpected mock tool: " + tool)
