"""Check the eggNOG 7 copy against the filesystem where it will be staged."""
from pathlib import Path
import shutil
import sys


def database_files(method):
    files = ["eggnog.db", "eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl", "go-basic.obo"]
    if method == "diamond":
        return files + ["eggnog_proteins.dmnd"]
    return files + ["mmseqs/mmseqs.db" + suffix for suffix in
                    ("", ".dbtype", ".index", ".lookup", ".source", "_h", "_h.dbtype", "_h.index")]


def require_space(scratch, database, method):
    paths = database_files(method) + ["eggnog.db.taxids.bin", "eggnog.db.fieldpresence.bin"]
    need = sum((database / name).stat().st_size for name in paths if (database / name).is_file())
    probe = scratch
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    free = shutil.disk_usage(probe).free
    required = (need * 11 + 9) // 10
    if free < required:
        raise ValueError(f"eggnog7.scratch_dir 空间不足：{scratch} 所在磁盘可用 {free / 1e9:.1f} GB，"
                         f"复制数据库约需 {required / 1e9:.1f} GB（库 {need / 1e9:.1f} GB + 10%）。"
                         "请换到更大的节点本地盘，或清理后重试；可用 df -hT 查看。")


if __name__ == "__main__":
    try:
        require_space(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
    except (OSError, ValueError) as error:
        sys.exit(str(error))
