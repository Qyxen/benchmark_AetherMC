#!/usr/bin/env python3
"""Run the direct MOAB/Double-Down/AetherMC geometry verification benchmark."""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_docs import record_section


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--models-dir", type=Path, default=SUITE_ROOT / "models/generated")
    parser.add_argument("--threads", type=int, default=16)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"Geometry verification executable not found: {binary}")
    for model in (
        "fission/pwr_assembly.h5m",
        "tokamak/tokamak_blanket.h5m",
        "fission/pebble_bed.h5m",
    ):
        if not (args.models_dir / model).is_file():
            raise SystemExit(f"Benchmark model not found: {args.models_dir / model}")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    process = subprocess.run(
        [str(binary), str(args.models_dir.resolve())],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    print(process.stdout, end="")
    if process.stderr:
        print(process.stderr, file=sys.stderr, end="")
    if process.returncode != 0:
        raise SystemExit(f"Geometry verification benchmark failed (exit {process.returncode})")
    verified_rays = re.findall(r"VERIFICATION \((\d+) rays\)", process.stdout)
    if verified_rays != ["50000"] * 3 or "Failed to load " in process.stderr:
        raise RuntimeError("Geometry verification did not complete all three model cases")

    output = process.stdout.replace(
        f"{args.models_dir.resolve()}/",
        "models/generated/",
    )
    record_section(
        "geometry_verification",
        {
            "threads": args.threads,
            "verification_rays": 50000,
            "benchmark_rays": 200000,
            "output": output,
        },
    )
    print("Updated docs/benchmarks.md with geometry-verification results.")


if __name__ == "__main__":
    main()
