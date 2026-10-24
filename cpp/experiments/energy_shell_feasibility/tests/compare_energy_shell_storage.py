#!/usr/bin/env python3
"""Compare old/new profile binaries; all logs and dumps go to an explicit folder."""
import argparse
import filecmp
import json
import os
from pathlib import Path
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--baseline", type=Path, required=True)
parser.add_argument("--current", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--benchmark", action="store_true")
parser.add_argument("--case", action="append", help="L,moment,shell,model")
parser.add_argument("--action", choices=("coefficients", "build", "solve"),
                    default="build")
parser.add_argument("--timeout", type=float, default=300.)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
environment = os.environ.copy()
if "MOSEK" in environment:
    environment["DYLD_LIBRARY_PATH"] = str(Path(environment["MOSEK"]) / "bin")
cases = args.case or [
    f"{length},2,{shell},tfi1d" for length in (3, 4, 5, 6) for shell in (1, 2)
] + ["4,3,3,tfi1d", "5,2,2,xxz1d", "4,2,2,xxz2d"]
results = []
for case in cases:
    length, moment, shell, model = case.split(",")
    tag = f"{model}_L{length}_m{moment}_s{shell}"
    row = {"case": tag, "action": args.action}
    dumps = []
    for name, executable in (("baseline", args.baseline), ("current", args.current)):
        dump = args.output / f"{tag}_{name}.coefficients"
        dumps.append(dump)
        command = [str(executable.resolve()), length, moment, shell,
                   "-" if args.benchmark else str(dump.resolve()), args.action, model]
        started = time.monotonic()
        completed = subprocess.run(command, env=environment, text=True,
                                   capture_output=True, timeout=args.timeout)
        elapsed = time.monotonic() - started
        (args.output / f"{tag}_{name}.log").write_text(
            completed.stdout + completed.stderr)
        if completed.returncode:
            raise RuntimeError(f"{name} failed for {tag}: {completed.stderr}")
        peaks = {}
        for line in completed.stdout.splitlines():
            if line.startswith("peak_rss_mib,"):
                _, stage, value = line.split(",")
                peaks[stage] = float(value)
        row[name] = {"seconds": elapsed, "peak_rss_mib": peaks}
    if not args.benchmark:
        row["coefficients_identical"] = filecmp.cmp(*dumps, shallow=False)
        if not row["coefficients_identical"]:
            raise AssertionError(f"coefficient/index/block mismatch: {tag}")
    results.append(row)
    (args.output / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(row), flush=True)
