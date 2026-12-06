"""Reproduce the v12 manuscript calculations with the active Python environment."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TABLES = ("pulse-values.tex", "poisson-values.tex")
CHECKS = (
    "numerics/pulse_table.py",
    "numerics/poisson_limit.py",
    "mechanism/mechanism.py",
    "mechanism/scalar_check.py",
    "mortality_crossing/certify_crossing.py",
    "validated_pulse/certify.py",
    "numerics/check_pgf_identity.py",
    "numerics/check_birth_commutator.py",
    "numerics/check_commutator.py",
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bootloops", type=Path, help="path to the optional BootLoops checkout")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use a Python interpreter with assertions enabled.")
    references = {name: (ROOT / "tables" / name).read_text() for name in TABLES}
    for check in CHECKS:
        print(f"Running {check}", flush=True)
        subprocess.run([sys.executable, str(ROOT / check)], cwd=ROOT, check=True)
    for name, expected in references.items():
        if (ROOT / "tables" / name).read_text() != expected:
            raise SystemExit(f"Regenerated table differs from its reference: {name}")

    if args.bootloops:
        import os
        baller = args.bootloops.resolve() / "tools" / "baller"
        if not baller.is_dir():
            parser.error(f"Missing BootLoops tools directory: {baller}")
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join([str(baller), env.get("PYTHONPATH", "")])
        for check in ("mortality_crossing/check_bracket.py", "validated_pulse/bootloops_check.py"):
            print(f"Running {check}", flush=True)
            subprocess.run([sys.executable, str(ROOT / check)], cwd=ROOT, env=env, check=True)
    print("Finished all requested calculations. Regenerated tables match the reference files.")


if __name__ == "__main__":
    main()
