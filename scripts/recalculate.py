#!/usr/bin/env python3
"""Recalculate selected analyses using existing analytical code and frozen inputs."""
import argparse
import importlib.util
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "benchmark" / "reports"
CIRCULAR = ROOT / "benchmark" / "results" / "synthetic_performance_circular"
REPLAY = {
    "c": ROOT / "benchmark/scripts/identity_numt_v2_evaluation/analyze.py",
    "decision-impact": REPORTS / "analytical-eligibility/reproduce.py",
    "ablation": REPORTS / "ablation-study/results/reproduce.py",
}


def ab_replay(output):
    source = ROOT / "benchmark/scripts/evaluate_synthetic_level_a.py"
    spec = importlib.util.spec_from_file_location("historical_ab_scoring", source)
    scoring = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(scoring)
    original_audit = scoring.audit
    output.mkdir()
    historical = output / "snv-and-historical-callability"
    qualified = output / "qualified-callability"
    historical.mkdir()
    qualified.mkdir()
    native = CIRCULAR / "native"
    scoring.aggregate(native, historical, include_identity=False)
    membership = scoring.table(native / "primary_membership.tsv")
    scoring.audit = lambda: {**original_audit(), "call_truth": membership}
    try:
        scoring.aggregate(native, qualified, include_identity=False)
    finally:
        scoring.audit = original_audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", choices=["ab", *REPLAY])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    if output.is_relative_to(ROOT) or output.exists() or args.output.is_symlink():
        parser.error("Choose a fresh output directory outside the reproducibility package.")
    if not output.parent.is_dir():
        parser.error("Create the parent directory first.")
    os.chdir(ROOT)
    sys.dont_write_bytecode = True
    if args.analysis == "ab":
        ab_replay(output)
    else:
        subprocess.run([sys.executable, "-B", str(REPLAY[args.analysis]), "--output", str(output)], check=True)


if __name__ == "__main__":
    main()
