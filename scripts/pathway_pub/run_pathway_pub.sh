#!/usr/bin/env bash
# Independent publication-pathway entry: offline matplotlib figures from
# existing results/pathways tables. Does not start Snakemake, Pathview, or pixi.
set -euo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$SCRIPT_DIR/../.." && pwd)

PYTHON="${PATHWAY_PUB_PYTHON:-$ROOT/.venv_pathway_pub/bin/python}"
if [[ ! -x "$PYTHON" ]]; then
  echo "ERROR: pathway-pub Python not found at $PYTHON" >&2
  echo "Create the isolated env first (does not write into any pixi prefix):" >&2
  echo "  <pixi-workflow-python> -m venv $ROOT/.venv_pathway_pub" >&2
  echo "  $ROOT/.venv_pathway_pub/bin/python -m pip install matplotlib numpy" >&2
  exit 2
fi

export MPLBACKEND="${MPLBACKEND:-Agg}"
export PATHWAY_PUB_FONT_DIR="${PATHWAY_PUB_FONT_DIR:-$SCRIPT_DIR/fonts/Source Sans Pro}"

# Strip the mode flag and leftover launcher flags that belong to other run.sh modes.
args=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pathway-pub-only) shift ;;
    --cores|--memory-gb|--env-root) shift 2 ;;
    --force-all|--eggnog7-only|--venn-only|--wgcna-only|--wgcna-export-only|--wgcna-figures-only|--wgcna-hub-only|--gsea-gsva-only|--enrichment-only|--intersection-enrichment-only|--pathway-only)
      shift ;;
    --orgdb-only) shift 2 ;;
    *) args+=("$1"); shift ;;
  esac
done

exec "$PYTHON" "$SCRIPT_DIR/build.py" "${args[@]}"
