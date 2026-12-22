#!/usr/bin/env bash
# Independent development checks, run from an installed checkout or source archive.
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$SCRIPT_DIR"
source scripts/lib/pixi.sh
find_pixi
export PIXI_BIN="$PIXI" PYTHONDONTWRITEBYTECODE=1
export PATH="$PWD/.pixi/envs/workflow/bin:$PWD/.pixi/envs/tools/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
logdir=$(mktemp -d "${TMPDIR:-/tmp}/rnaseq-checks.XXXXXXXX")
echo "Validation logs: $logdir"
run_test() {
    local name=$1
    shift
    echo "Running $name"
    if "$@" > "$logdir/$name.log" 2>&1 && ! grep -Eq '^\[SKIP\]|^OK \(skipped=[1-9]' "$logdir/$name.log"; then
        echo "PASS $name" | tee -a "$logdir/status.txt"
    else
        tail -n 50 "$logdir/$name.log" >&2
        echo "FAIL $name" | tee -a "$logdir/status.txt" >&2
        exit 1
    fi
}
run_r() {
    local suite=$1
    shift
    run_test "$suite" bash scripts/pixi_run.sh "$PIXI" "$PIXI_MANIFEST" r \
        Rscript --vanilla "validation/$suite.R" "$@"
}
run_py() {
    local suite=$1
    shift
    run_test "$suite" "$SCRIPT_DIR/.pixi/envs/workflow/bin/python" -B "validation/$suite.py" "$@"
}
check_modules() (
    cd validation
    "$SCRIPT_DIR/.pixi/envs/workflow/bin/python" -B -m unittest -v "$@"
)
# All groups are required for release. Individual groups support local diagnosis.
group=${1:-all}
case "$group" in
    all|slurm|inputs|core|statistics|annotation|network|pathways) ;;
    *) echo "Unknown test group: $group" >&2; exit 2 ;;
esac
if [[ $group == all || $group == slurm ]]; then
    run_test slurm check_modules test_slurm
fi
if [[ $group == all || $group == inputs ]]; then
    run_test environments bash check_envs.sh
    run_test launcher check_modules test_samples test_intersections test_cytoscape test_genesets
    run_test metadata check_modules metadata_smoke reference_metadata_smoke metadata_workflow_smoke
    run_test orchestration check_modules orchestration_smoke enrichment_orchestration pathway_orchestration
    run_py v28_design
    run_py v28_reference_ids
    run_py quality_checks
    run_test portable check_modules test_portable
    run_test volcano_contracts check_modules test_volcano
fi
if [[ $group == all || $group == core ]]; then
    run_py bam_index_verify
    run_py qc_cli_verify --workdir "$logdir/qc"
    run_test upstream bash validation/v28_upstream.sh
    run_py v28_core
    run_py v28_multifactor --test-report
fi
if [[ $group == all || $group == statistics ]]; then
    run_r volcano_verify
    run_r interaction_verify
    run_r expression_bookstyle
    run_r quant_de_fc_regression
    run_r quant_de_verify
    run_r quant_de_regression
    run_r paper_plot_verify
fi
if [[ $group == all || $group == annotation ]]; then
    run_r annotation_overlap_regions
    run_r annotation_overlap_orgdb
    run_r enrichment_verify --work "$logdir/fixture"
    run_r intersection_verify "$logdir/fixture"
    run_py enrichment_local_verify --fixture "$logdir/fixture"
    run_r enrichment_plot_verify
fi
if [[ $group == all || $group == network ]]; then
    run_r network_settings
    run_r wgcna_verify
    run_r wgcna_hub_verify "$SCRIPT_DIR"
    run_py wgcna_orchestration
fi
if [[ $group == all || $group == pathways ]]; then
    run_r gsea_gsva_v28
    run_py gsea_gsva_orchestration_v28
    run_r pathway_verify
    run_r pathway_plot_verify
    run_test pathway_pub .venv_pathway_pub/bin/python -B validation/pathway_pub_v28.py
fi
echo "PASS $group ($(wc -l < "$logdir/status.txt") suites)"
