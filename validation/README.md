# Validation scripts

This directory contains lightweight input checks, regression helpers and
orchestration notes used while developing the workflow. It is not a complete
end-to-end biological rerun, and it does not include runtime logs, private
project results, or environment prefixes.

Typical entry points after you have installed the environments and prepared a
writable project:

- `check_envs.sh` and `check_run.sh` at the workflow root (see PORTABILITY_VALIDATION.md)
- Python helpers such as `v23_input_checks.py` and `qc_cli_verify.py`
- R helpers for quantification / DE / enrichment / WGCNA / pathway consistency

Do not commit `evidence/`, `results/`, `.snakemake/` or machine-specific logs.
