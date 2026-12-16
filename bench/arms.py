"""The arms that are compared, and the command that runs each one."""
import os

ARMS = {
    "r_baseline": ("R base case: MCCfunctions_Revised.R, unchanged", ["Rscript", "{root}/r/run_task.R", "--arm", "baseline"]),
    "r_survfit": ("R base case with its reference engine (km_engine = \"survfit\")", ["Rscript", "{root}/r/run_task.R", "--arm", "survfit"]),
    "r_direct": ("R, direct formula", ["Rscript", "{root}/r/run_task.R", "--arm", "direct"]),
    "r_python": ("R + Python hybrid", ["Rscript", "{root}/r/run_task.R", "--arm", "python"]),
    "r_rust": ("R + Rust hybrid", ["Rscript", "{root}/r/run_task.R", "--arm", "rust"]),
    "python_numpy": ("Python (NumPy)", ["python", "{root}/python/run_task.py", "--kernel", "numpy"]),
    "python_numba": ("Python (Numba, compiled)", ["python", "{root}/python/run_task.py", "--kernel", "numba"]),
    "rust": ("Rust", ["{rust}"]),
}
BASE = "r_baseline"


def command(arm, root, list_file, nboot, estimator, cores=1):
    cmd = [c.format(root=root, rust=os.environ.get("CB_RUST_BIN", "cbkernel")) for c in ARMS[arm][1]]
    cmd += ["--list", str(list_file), "--nboot", str(nboot), "--estimator", estimator]
    if arm == "rust" and cores > 1:
        cmd += ["--threads", str(cores)]
    return cmd
