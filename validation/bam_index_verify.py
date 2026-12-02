"""Development only: real samtools + Snakemake; replaces only micromamba launch.

Run with a Python containing snakemake and PyYAML, and samtools on PATH.
Uses tiny coordinate-sorted BAMs, including a position beyond BAI's range.
"""
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile
import yaml

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with tempfile.TemporaryDirectory(prefix="real BAM index with spaces ") as folder:
    work = Path(folder)
    project = work / "project"
    project.mkdir()
    launcher = work / "micromamba"
    launcher.write_text('#!/bin/bash\nset -euo pipefail\nshift 3\nexec "$@"\n')
    launcher.chmod(0o755)
    config = yaml.safe_load((ROOT / "config/config.example.yaml").read_text())
    config["library_type"] = "unstranded"
    config["resources"]["align_threads"] = 2
    (project / "samples.tsv").write_text(
        "sample_id\tread1\tread2\tcondition\nshort\tunused_1\tunused_2\tA\nlong\tunused_3\tunused_4\tB\n")
    (project / "contrasts.tsv").write_text("contrast_id\tfactor\tnumerator\tdenominator\nA_vs_B\tcondition\tA\tB\n")
    aligned = project / "results/aligned"
    aligned.mkdir(parents=True)
    hashes = {}
    for sample, length, position in (("short", 1000, 100), ("long", 621382090, 536953836)):
        sam = work / f"{sample}.sam"
        sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n"
                       f"read1\t0\tchr1\t{position}\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n")
        bam = aligned / f"{sample}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
        hashes[sample] = digest(bam)

    def index(sample, fmt, success=True):
        config["bam_index_format"] = fmt
        cfg = project / "config.yaml"
        cfg.write_text(yaml.safe_dump(config))
        command = [shutil.which("snakemake"), "--snakefile", str(ROOT / "Snakefile"),
                   "--configfile", str(cfg), "--directory", str(project), "--cores", "2",
                   "--resources", "mem_mb=65536", "--rerun-incomplete", "--printshellcmds",
                   "--show-failed-logs", "--config", f"_config_path={cfg}",
                   f"env_root={work / 'unused environment'}", f"_micromamba={launcher}",
                   "--allowed-rules", "bam_index", "--", f"results/aligned/{sample}.bam.{fmt}"]
        result = subprocess.run(command, cwd=work, text=True, capture_output=True)
        output = result.stdout + result.stderr
        assert (result.returncode == 0) == success, output
        assert "hisat2 " not in output and "samtools sort" not in output, output
        assert digest(aligned / f"{sample}.bam") == hashes[sample]
        if success:
            assert (aligned / f"{sample}.bam.{fmt}").is_file()
            other = "bai" if fmt == "csi" else "csi"
            assert not (aligned / f"{sample}.bam.{other}").exists()
        return output

    print(subprocess.check_output(["samtools", "--version"], text=True).splitlines()[0])
    for fmt in ("csi", "bai", "csi"):
        index("short", fmt)
    resumed = index("short", "csi")
    assert "Nothing to be done" in resumed
    index("long", "csi")
    previous_csi = digest(aligned / "long.bam.csi")
    failed = index("long", "bai", success=False)
    assert "cannot be stored in a bai index" in failed, failed
    assert "failed to create index" in failed, failed
    assert not (aligned / "long.bam.bai").exists()
    assert digest(aligned / "long.bam.csi") == previous_csi
    assert (project / "logs/long.index.log").is_file()
    index("long", "csi")
    print("PASS: real CSI/BAI switching and resume; no HISAT2/sort; BAM SHA256 unchanged.")
    print("PASS: real BAI range failure exits nonzero and native failed-log output shows samtools error.")
    print("PASS: failed BAI preserves BAM and prior CSI; switching back to CSI succeeds.")
