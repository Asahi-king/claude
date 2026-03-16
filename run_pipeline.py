"""
SBL-NGS-OXA Full Pipeline Orchestrator

Runs the complete pipeline: upstream Python (steps 1–6) then downstream R (steps 7–8).

Usage:
    python run_pipeline.py              # run everything
    python run_pipeline.py --upstream   # upstream only (Python steps 1-6)
    python run_pipeline.py --downstream # downstream only (R steps 7-8)
    python run_pipeline.py --step <name> # run a single step
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path

SCRIPT_DIR = Path(__file__).parent
RSCRIPT = r"C:\Program Files\R\R-4.5.1\bin\Rscript.exe"


def log(msg: str):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run_upstream(step=None):
    """Run the upstream Python pipeline."""
    cmd = [sys.executable, str(SCRIPT_DIR / "upstream.py")]
    if step:
        cmd += ["--step", step]

    log(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, cwd=str(SCRIPT_DIR))
    if result.returncode != 0:
        log(f"Upstream pipeline failed with exit code {result.returncode}")
        sys.exit(result.returncode)


def run_downstream(step=None):
    """Run the downstream R pipeline."""
    cmd = [RSCRIPT, str(SCRIPT_DIR / "downstream.R")]
    if step:
        cmd += ["--step", step]

    log(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, cwd=str(SCRIPT_DIR))
    if result.returncode != 0:
        log(f"Downstream pipeline failed with exit code {result.returncode}")
        sys.exit(result.returncode)


def main():
    parser = argparse.ArgumentParser(description="SBL-NGS-OXA Full Pipeline")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--upstream", action="store_true",
                       help="Run upstream Python pipeline only (steps 1-6)")
    group.add_argument("--downstream", action="store_true",
                       help="Run downstream R pipeline only (steps 7-8)")
    group.add_argument("--step", type=str,
                       help="Run a single step: filter, merge, separate, demux, "
                            "peptides, matrix, deseq, report")
    args = parser.parse_args()

    start = time.time()

    log("=" * 60)
    log("SBL-NGS-OXA ANALYSIS PIPELINE")
    log("=" * 60)

    upstream_steps = {"filter", "merge", "separate", "demux", "peptides", "matrix"}
    downstream_steps = {"deseq", "report"}

    if args.step:
        if args.step in upstream_steps:
            run_upstream(args.step)
        elif args.step in downstream_steps:
            run_downstream(args.step)
        else:
            print(f"Unknown step: {args.step}")
            print(f"Valid steps: {', '.join(sorted(upstream_steps | downstream_steps))}")
            sys.exit(1)
    elif args.upstream:
        run_upstream()
    elif args.downstream:
        run_downstream()
    else:
        # Full pipeline
        log("Running full pipeline (upstream + downstream)...")
        run_upstream()
        run_downstream()

    elapsed = time.time() - start
    log(f"\nFull pipeline finished in {elapsed/60:.1f} minutes.")


if __name__ == "__main__":
    main()
