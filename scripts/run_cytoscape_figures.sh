#!/usr/bin/env bash
# 调用本模板内的同心环作图脚本。作图环境位于模板的 .cytoscape_plot_env，不使用也不修改 .pixi。
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
PY="$ROOT/.cytoscape_plot_env/bin/python"
if [[ ! -x "$PY" ]]; then
    echo "缺少同心环作图环境：$PY" >&2
    echo "请在模板根目录运行：bash scripts/install_cytoscape_plot_env.sh（不会改写 .pixi）。" >&2
    exit 1
fi
exec "$PY" "$ROOT/scripts/plot_module_networks_v4.py" "$@"
