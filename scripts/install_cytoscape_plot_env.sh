#!/usr/bin/env bash
# 在本模板目录下创建同心环作图用的独立 Python 环境。
# 不写入、不改动 .pixi，也不调用 pixi install。服务器官方部署会预先创建该环境。
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
ENV="$ROOT/.cytoscape_plot_env"
WHEELS="$ROOT/resources/python_wheels"
TOOLS_PY="$ROOT/.pixi/envs/tools/bin/python"

if [[ ! -x "$TOOLS_PY" ]]; then
    echo "找不到 tools 环境的 Python：$TOOLS_PY" >&2
    echo "请先运行 bash install_envs.sh --only tools --locked。本脚本不会改写 .pixi。" >&2
    exit 1
fi

if [[ -x "$ENV/bin/python" ]] && "$ENV/bin/python" -c "import matplotlib,pandas,numpy,networkx,PIL" 2>/dev/null; then
    echo "作图环境已可用：$ENV"
    "$ENV/bin/python" -c "import matplotlib,pandas; print('matplotlib', matplotlib.__version__, 'pandas', pandas.__version__)"
    exit 0
fi

"$TOOLS_PY" -m venv --system-site-packages "$ENV"
# tools 环境通常没有 pip；优先使用 wheels + ensurepip
if ! "$ENV/bin/python" -m pip --version >/dev/null 2>&1; then
    if "$ENV/bin/python" -m ensurepip --upgrade >/dev/null 2>&1; then
        true
    elif [[ -f "$WHEELS/get-pip.py" ]]; then
        "$ENV/bin/python" "$WHEELS/get-pip.py" --no-warn-script-location
    else
        echo "无法在 $ENV 中启用 pip，请放入 resources/python_wheels/get-pip.py 或离线 wheel。" >&2
        exit 1
    fi
fi

opts=(--disable-pip-version-check --no-warn-script-location)
if [[ -d "$WHEELS" ]] && ls "$WHEELS"/*.whl >/dev/null 2>&1; then
    "$ENV/bin/python" -m pip install "${opts[@]}" --no-index --find-links="$WHEELS" matplotlib pandas numpy networkx pillow
else
    "$ENV/bin/python" -m pip install "${opts[@]}" matplotlib pandas numpy networkx pillow
fi

"$ENV/bin/python" -c "import matplotlib,pandas,numpy,networkx,PIL; print('作图环境就绪', '$ENV')"
