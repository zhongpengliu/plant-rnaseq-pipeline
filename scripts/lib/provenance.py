"""Private, per-invocation records. A dry-run must never write a record."""
from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import sha256
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile


def resolve(project, value):
    path = Path(os.path.expandvars(str(value))).expanduser()
    return (path if path.is_absolute() else project / path).resolve()


def file_id(path):
    """Avoid reading multi-GB genomes and databases during a partial rerun."""
    info = {"path": str(path)}
    try:
        stat = path.stat()
        info.update(size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    except OSError:
        info["unavailable"] = True
    return info


def study_files(project, cfg):
    """Record the role, target, size and modification time of each large input."""
    info = {}
    for key in ("genome", "annotation", "protein", "protein_map"):
        if cfg["reference"].get(key):
            info[key] = file_id(resolve(project, cfg["reference"][key]))
    volcano = cfg.get("volcano")
    if isinstance(volcano, dict) and volcano.get("gene_names"):
        mapping = resolve(project, volcano["gene_names"])
        info["gene_names"] = file_id(mapping)
        if mapping.is_file():
            info["gene_names"]["sha256"] = sha256(mapping.read_bytes()).hexdigest()
    sheet = resolve(project, cfg["samples"])
    if sheet.is_file():
        with sheet.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                for mate in ("read1", "read2"):
                    if row.get("sample_id") and row.get(mate):
                        key = f"{row['sample_id']}.{mate}"
                        info[key] = file_id(resolve(project, row[mate]))
    return info


def input_changes(project, cfg, snapshot):
    if "study_files" not in snapshot:
        return []
    previous = snapshot["study_files"]
    current = study_files(project, cfg)
    return sorted(key for key in previous.keys() | current.keys() if previous.get(key) != current.get(key))


def software(root):
    versions = {}
    for env in ("workflow", "tools", "eggnog5", "eggnog7", "r"):
        prefix = root / ".pixi/envs" / env
        installed = {}
        for record in sorted((prefix / "conda-meta").glob("*.json")):
            package = json.loads(record.read_text())
            installed[package["name"]] = package["version"]
        versions[env] = installed
    path = root / ".pixi/envs/r/lib/R/library/WGCNA/DESCRIPTION"
    if path.is_file():
        versions["r"]["WGCNA"] = next((line.split()[1] for line in path.read_text().splitlines()
                                       if line.startswith("Version:")), "unknown")
    for path in (root / ".pixi/envs/eggnog7/lib").glob("python*/site-packages/eggnog_mapper-*.dist-info"):
        versions["eggnog7"]["eggnog-mapper"] = path.name.split("-", 1)[1].removesuffix(".dist-info")
    return versions


def utc():
    return datetime.now(timezone.utc).isoformat()


@contextmanager
def record_run(root, cfg_path, cfg, mode, cores, memory, force, execution=None):
    project = cfg_path.parent
    parent = project / "results/provenance"
    parent.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix=utc().replace(":", "-") + "-", dir=parent))
    manifest = out / "manifest.json"
    state = {"version": (root / "VERSION").read_text().strip(), "mode": mode, "status": "running",
             "execution": execution, "started": utc(), "cores": cores, "memory_gb": memory, "force_all": force,
             "sha256": {}, "reference_release": cfg["reference"].get("release"),
             "references": {}, "databases": {}, "software": software(root)}
    paths = {"config": cfg_path, "pixi.lock": root / "pixi.lock"}
    for key in ("samples", "contrasts"):
        paths[key] = resolve(project, cfg[key])
    if cfg.get("wgcna", {}).get("enabled") and cfg["wgcna"].get("traits"):
        paths["traits"] = resolve(project, cfg["wgcna"]["traits"])
    for key, path in paths.items():
        if path.is_file():
            data = path.read_bytes()
            state["sha256"][key] = sha256(data).hexdigest()
            if key != "pixi.lock":
                (out / (key + (".yaml" if key == "config" else ".tsv"))).write_bytes(data)
    if (root / ".git").exists():
        try:
            state["commit"] = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"],
                                                       stderr=subprocess.DEVNULL, text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            pass
    for key in ("genome", "annotation", "protein", "protein_map"):
        if cfg["reference"].get(key):
            state["references"][key] = file_id(resolve(project, cfg["reference"][key]))
    if mode in ("core", "all"):
        state["study_files"] = study_files(project, cfg)
    from .annotation_plan import configure
    state["annotation_sources"] = configure(cfg, mode)
    for source in state["annotation_sources"]:
        if not (cfg.get(source) or {}).get("database_dir"):
            continue
        folder = resolve(project, cfg[source]["database_dir"])
        state["databases"][source] = {
            "release": cfg[source].get("release"),
            "files": [file_id(folder / name) for name in ("eggnog.db", "eggnog.taxa.db",
                      "mmseqs/mmseqs.db" if cfg[source].get("search_method") == "mmseqs" else "eggnog_proteins.dmnd")]}
    def save():
        pending = out / "manifest.tmp"
        pending.write_text(json.dumps(state, indent=2, ensure_ascii=False) + "\n")
        pending.replace(manifest)
    save()
    try:
        yield out
    except BaseException:
        state["status"] = "failed"
        raise
    else:
        state["status"] = "success"
    finally:
        state["finished"] = utc()
        save()
