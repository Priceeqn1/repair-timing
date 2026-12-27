"""Run the complete numerical workflow in this directory."""
import os
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg")
for script in ("figures", "selection", "returns", "threshold", "poisson_limit",
               "certify_shift", "certify_selection", "one_marker", "one_marker_selection",
               "raw_series", "displacement", "certify_critical", "compare_shifts"):
    print(f"Running {script}.py", flush=True)
    result = subprocess.run([sys.executable, str(here / (script + ".py"))],
                            cwd=here, env=env, check=True, text=True,
                            stdout=subprocess.PIPE)
    print(result.stdout, end="", flush=True)
    if script == "certify_selection":
        if result.stdout.splitlines() != (here / "expected.txt").read_text().splitlines():
            raise RuntimeError("The selection certificate differs from expected.txt")
print("Completed all thirteen scripts.")
