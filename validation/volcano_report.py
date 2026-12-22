"""Test-only extension of the 24-sample synthetic project.

The external mapper is a fixture. OrgDb, differential analysis, GSEA, GSVA,
limma, the plotting devices and the full report all use the installed tools.
"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from volcano_checks import check_panels, check_single, rows

ROOT = Path(__file__).resolve().parents[1]


def simulate_mapper(proteins, dest):
    # Artificial assignments for software tests, unrelated to real biological annotation.
    order = ["ko00195","ko00500","ko00906","ko00910","ko00480","ko00941","ko04075","ko00030"]
    order += [r["Pathway"] for r in rows(ROOT/"resources/kegg_pathway_names.tsv") if r["Pathway"] not in order]
    ids = [line[1:].split()[0] for line in Path(proteins).read_text().splitlines() if line.startswith(">")]
    assert sorted(ids) == [f"PlantB{i:05d}" for i in range(1200)]
    folder = Path(dest)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder/"genes.emapper.annotations").open("w") as out:
        out.write("## SYNTHETIC MAPPER FIXTURE ONLY\n")
        out.write("#query\tPreferred_name\tGOs\tKEGG_ko\tKEGG_Pathway\tCOG_category\n")
        for i, key in enumerate(sorted(ids)):
            go = "GO:0008152" if i%2 else "GO:0009987"
            out.write(f"{key}\tSimB{i:04d}\t{go}\tko:K00001\t{order[i//25]}\tC\n")
    for suffix in ("seed_orthologs","orthologs"):
        (folder/("genes.emapper."+suffix)).write_text("SYNTHETIC MAPPER FIXTURE ONLY\n")


def verify_report(project):
    cfg = json.loads((project/"config.yaml").read_text())
    assert cfg["project_id"]=="Plant_B" and len(rows(project/"samples.tsv"))==24
    ids = [r["contrast_id"] for r in rows(project/"contrasts.tsv")]
    cfg.update(annotation_mode="eggnog5", project_id="v28 · 合成样本与模拟注释")
    cfg["reference"].update(tax_id="33090", genus="Synthetic", species="plant")
    cfg["orgdb"].update(author="Test", maintainer="Test <test@example.org>",
                        annotation_source_eggnog5="Synthetic mapper fixture")
    cfg["gsea_gsva"].update(enabled=True, comparisons=ids, collections=["KEGG"])
    cfg["eggnog5"].update(database_dir="test-only-annotation", release="simulation")
    db = project / cfg["eggnog5"]["database_dir"]
    db.mkdir()
    for name in ("eggnog.db","eggnog.taxa.db","eggnog_proteins.dmnd"):
        (db/name).write_text("TEST ONLY - no database\n")
    config = project/"synthetic-annotation.yaml"
    config.write_text(json.dumps(cfg, indent=2)+"\n")
    final = project/"final_results"
    de = project/"results/de/normalized_counts.tsv"
    original = de.stat().st_mtime_ns, de.read_bytes()
    with tempfile.TemporaryDirectory(prefix="fixture-mapper-") as where:
        tools = Path(where)
        # Only the mapper executable is replaced. The normal locked environments
        # and real launchers remain in use for all other steps.
        (tools/"pixi").write_text('''#!/usr/bin/env bash
set -euo pipefail
"$REAL_PIXI" "$@"
if [[ $1 == shell-hook && $5 == eggnog5 ]]; then
    echo 'export PATH="$FIXTURE_BIN:$PATH"'
fi
''')
        (tools/"emapper.py").write_text('''#!/usr/bin/env bash
set -euo pipefail
exec "$FIXTURE_PY" "$FIXTURE_SCRIPT" "$@"
''')
        for tool in tools.iterdir():
            tool.chmod(0o755)
        env = dict(os.environ, REAL_PIXI=os.environ.get("PIXI_BIN") or shutil.which("pixi"),
                   PIXI_BIN=str(tools/"pixi"), FIXTURE_BIN=str(tools),
                   FIXTURE_PY=sys.executable, FIXTURE_SCRIPT=str(Path(__file__).resolve()))
        for name, script, args in (
                ("full", "run.sh", ["--local", "--cores", "2", "--memory-gb", "32"]),
                ("full-quality", "check_quality.sh", ["--strict"]),
                ("full-report", "run.sh", ["--report-only"])):
            log = project/f"{name}.log"
            with log.open("w") as handle:
                status = subprocess.run(["bash", ROOT/script, "--config", config, *args],
                                        env=env, cwd=project, stdout=handle, stderr=subprocess.STDOUT)
            if status.returncode:
                raise AssertionError(log.read_text()[-4000:])
    assert (de.stat().st_mtime_ns,de.read_bytes()) == original
    info = json.loads((final/"manifest.json").read_text())
    assert info["scope"]=="all" and not any(f.endswith(".rds") for f in info["files"])
    report = (final/"report.html").read_text()
    assert "本次质量核验 PASS" in report and "合成样本" in report
    for method in ("gsea","gsva"):
        folder = final / "08_GSEA_GSVA"
        base = folder/method
        for cid in ids:
            path = (base/"eggnog5"/cid/"KEGG.tsv" if method=="gsea"
                    else base/"limma"/f"eggnog5_KEGG_{cid}.tsv")
            dest = base/"volcano/eggnog5/KEGG"/cid
            tags = check_single(dest, rows(path), method, .05)
            assert {tag["direction"] for tag in tags} == {"up","down"}
            assert all(tag["name"]!=tag["id"] and tag["name_source"]=="term_name" for tag in tags)
            assert str(dest.relative_to(final)/"volcano") in report
        panels = base/"volcano_panels/eggnog5/KEGG/all"
        check_panels(panels,ids)
        assert str(panels.relative_to(final)/"page_002") in report
    assert report.count("<option ")==27
    print("[PASS] 21 volcanoes + 3 two-page groups, full report, synthetic mapper, real OrgDb, fgsea, GSVA and limma")


if __name__ == "__main__":
    if not os.environ.get("FIXTURE_BIN") or "-i" not in sys.argv or "--output_dir" not in sys.argv:
        raise SystemExit("This helper is only for the synthetic v28_multifactor validation.")
    simulate_mapper(sys.argv[sys.argv.index("-i")+1],sys.argv[sys.argv.index("--output_dir")+1])
