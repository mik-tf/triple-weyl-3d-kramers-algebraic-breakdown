#!/usr/bin/env python3
"""Run all verification scripts for the 3D massive triple-Weyl edge paper."""
import subprocess
import sys
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
SCRIPTS = ["check_constants.py", "check_kramers_3d.py", "check_breakdown.py"]


def main():
    for name in SCRIPTS:
        print(f"=== Running {name} ===")
        r = subprocess.run([sys.executable, "-B", str(CODE_DIR / name)], check=False)
        if r.returncode != 0:
            print(f"FAIL: {name} exited with {r.returncode}", file=sys.stderr)
            return r.returncode
    print("\nALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
