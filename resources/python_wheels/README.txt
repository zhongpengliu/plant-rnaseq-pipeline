本目录用于在无法访问 PyPI 时离线安装同心环作图依赖（matplotlib、pandas）。
官方部署优先使用模板内独立环境 .cytoscape_plot_env，由 scripts/install_cytoscape_plot_env.sh 创建，不写入 .pixi。

若目录中有 *.whl，安装脚本会优先用 --no-index --find-links 本地安装。
否则从 PyPI 在线安装。get-pip.py 仅在 tools 环境的 Python 没有 pip / ensurepip 时使用。
