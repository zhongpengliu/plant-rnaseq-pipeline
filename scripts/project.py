"""Initialize one project with a clean source tree, including on an existing data volume."""
import argparse
import hashlib
from pathlib import Path
import shutil
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def manifest(base=ROOT):
    """Only distribute verified release files, even when the source has a completed analysis."""
    paths = []
    index = base / "SHA256SUMS.txt"
    if index.is_symlink() or not index.is_file():
        raise ValueError("源码清单缺失或指向符号链接，请核对源码。")
    for row in index.read_text().splitlines():
        digest, filename = row.split("  ", 1)
        f = Path(filename)
        if f.is_absolute() or ".." in f.parts or (base/f).resolve() != base/f:
            raise ValueError(f"源码清单的路径无效，请检查 {filename}")
        if hashlib.sha256((base/f).read_bytes()).hexdigest() != digest:
            raise ValueError(f"源码与发布清单不符，请检查 {filename}。如在当前源码旁初始化，请先核对目录。")
        paths.append(f)
    if not {"run.sh", "Snakefile", "VERSION", "pixi.lock"}.issubset(map(str, paths)):
        raise ValueError("发布清单缺少必需源码。")
    return paths + [Path("SHA256SUMS.txt")]


def configuration(full):
    text = (ROOT / "config/config.example.yaml").read_text()
    if full:
        return text
    # Keep the YAML values and quoting identical to the fully documented template.
    lines = ["# v27 项目配置。详细说明见源码 config/config.example.yaml。",
             "# 核心流程先填写 project_id、library_type、reference 的两个文件及资源预算。",
             "# 表内路径从此文件所在目录解析。完整功能注释还需填写物种、数据库和 OrgDB 信息。"]
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if not line.startswith(" ") and line.endswith(":"):
            lines.append("")
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description="创建独立项目。默认在项目内放一份已校验的源码。")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--existing", action="store_true", help="允许补齐已有目录，保留所有现存文件")
    parser.add_argument("--config-only", action="store_true", help="仅生成项目配置和表头，不复制源码")
    parser.add_argument("--full-comments", action="store_true", help="配置保留完整中文注释")
    parser.add_argument("--dry-run", action="store_true", help="只列出计划，完全不写入")
    args = parser.parse_args()
    project = args.directory.expanduser().resolve()
    if project.exists() and (not project.is_dir() or not args.existing):
        parser.error("目标已存在。仅为已有项目补齐缺失文件时使用 --existing。")
    dest = project / "pipeline"
    copy = not args.config_only and project != ROOT and project != ROOT.parent
    # The common "bash pipeline/new_project.sh --existing ." case already
    # has a checkout in place. Verify it before creating even the table headers.
    paths = [] if args.config_only else manifest()
    if paths and project != ROOT and dest != ROOT and (dest.exists() or dest.is_symlink()):
        if (dest.is_symlink() or not (dest/"VERSION").is_file() or
                (dest/"VERSION").read_bytes() != (ROOT/"VERSION").read_bytes() or
                not (dest/"run.sh").is_file()):
            parser.error("已有其他 pipeline/，请先核对版本和路径。")
        manifest(dest)
        if (dest / "SHA256SUMS.txt").read_bytes() != (ROOT / "SHA256SUMS.txt").read_bytes():
            parser.error("已有 pipeline 与当前源码清单不同。已保留现有文件，请核对后在原副本中初始化。")
        copy = False
        print(f"保留已有源码 {dest}")
    items = {"config.yaml": configuration(args.full_comments)}
    for name in ("samples", "contrasts"):
        items[name + ".tsv"] = (ROOT / "config" / (name + ".example.tsv")).read_text().splitlines()[0] + "\n"
    for name in list(items):
        file = project / name
        if file.is_symlink() or file.exists():
            if not file.is_file():
                parser.error(f"{file} 不是可用文件。")
            print(f"保留 {file}")
            del items[name]
    if copy:
        print(f"复制已校验的独立源码到 {dest}")
    for name in items:
        print(f"新建 {project / name}")
    if args.dry_run:
        return
    project.mkdir(parents=True, exist_ok=args.existing)
    if copy:
        with tempfile.TemporaryDirectory(prefix=".source-", dir=project) as tmp:
            staged = Path(tmp) / "pipeline"
            for rel in paths:
                (staged/rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT/rel, staged/rel)
            staged.rename(dest)
    for name, content in items.items():
        with (project / name).open("x", encoding="utf-8") as stream:
            stream.write(content)
    print(f"项目目录 {project}。请确认配置、补齐样本和比较表后预检。")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit(str(error))
