"""Snakemake 9.25.1 executor for steps within a preallocated, shared-filesystem job.

Snakemake schedules against the aggregate budget and owns the DAG, project lock,
input/output checks, incomplete markers and callbacks. A task is an srun step,
never a second Snakemake workflow or a separate batch allocation.
"""
import json
import os

from snakemake.executors.local import Executor as LocalExecutor, common_settings
from snakemake_interface_common.exceptions import WorkflowError

from .steps import Steps


class Executor(LocalExecutor):
    def __post_init__(self):
        super().__post_init__()
        config = self.workflow.config
        self.steps = Steps(**json.loads(os.environ["PLANT_SLURM_CONTEXT"]),
                           tmp_dir=config["resources"]["tmp_dir"])
        # All computing rules in this release are Bash shell rules. Catch an
        # unsuitable new rule or budget before job.prepare() removes old outputs.
        inputs, outputs = set(), set()
        for job in self.dag.needrun_jobs():
            if not job.is_norun:
                if not job.is_shell or job.is_shadow or job.is_group():
                    raise WorkflowError(f"Slurm 不支持此规则类型：{job.name}")
                self.steps.nodes.validate(job.threads, job.resources["mem_mb"])
                inputs.update(map(str, job.input))
                outputs.update(map(str, job.output))
        if outputs:
            # Inputs due to be generated in this DAG do not exist yet.
            required = inputs - outputs
            required.update([config["samples"], config["contrasts"]])
            self.steps.check_shared_paths(os.path.dirname(config["_pixi_manifest"]),
                                          config["_config_path"], config["_pixi"], required)

    def run_single_job(self, job):
        if job.is_norun:  # the aggregate rule 'all' has no computation
            return super().run_single_job(job)
        threads = job.threads
        memory = job.resources["mem_mb"]
        command = job.shellcmd
        self.workflow.async_run(job.prepare())
        return self.pool.submit(self.steps.execute, job.jobid, job.name, command, threads,
                                memory, list(map(str, job.log)), job.attempt)

    def cancel(self):
        self.steps.cancel()
        super().cancel()
