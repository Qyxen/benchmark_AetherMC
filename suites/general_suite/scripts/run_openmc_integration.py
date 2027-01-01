#!/usr/bin/env python3
"""Run AetherMC integration checks and record their measured outputs."""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_ROOT = SUITE_ROOT.parents[1]
AETHERMC_ROOT = Path(
    os.environ.get("AETHERMC_ROOT", BENCHMARK_ROOT.parent / "AetherMC")
).resolve()
sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_docs import record_section


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--openmc-bin", type=Path, default=AETHERMC_ROOT / "build/openmc/bin/openmc")
    parser.add_argument("--models-dir", type=Path, default=SUITE_ROOT / "models/generated")
    parser.add_argument("--threads", type=int, default=16)
    args = parser.parse_args()
    test_script = AETHERMC_ROOT / "tests/test_openmc_integration.py"
    if not test_script.is_file():
        raise SystemExit(f"AetherMC integration test not found: {test_script}")
    if not args.openmc_bin.is_file():
        raise SystemExit(f"AetherMC OpenMC executable not found: {args.openmc_bin}")

    with tempfile.TemporaryDirectory(prefix="aethermc-benchmark-models-") as temp_dir:
        flat_models = Path(temp_dir)
        for relative_path, flat_name in (
            ("fission/pwr_assembly.h5m", "pwr_assembly.h5m"),
            ("tokamak/tokamak_blanket.h5m", "tokamak_blanket.h5m"),
        ):
            source = args.models_dir / relative_path
            if source.is_file():
                (flat_models / flat_name).symlink_to(source.resolve())
        process = subprocess.run(
            [
                sys.executable,
                str(test_script),
                "--openmc-bin",
                str(args.openmc_bin.resolve()),
                "--models-dir",
                str(flat_models),
                "--threads",
                str(args.threads),
            ],
            cwd=AETHERMC_ROOT,
            env=os.environ.copy(),
            capture_output=True,
            text=True,
            check=False,
        )

    output = process.stdout + process.stderr
    print(process.stdout, end="")
    print(process.stderr, file=sys.stderr, end="")
    summary_match = re.search(r"Ran (\d+) tests? in [^\n]+", output)
    outcomes_match = re.search(r"^(OK|FAILED)(?: \(([^)]*)\))?", output, re.MULTILINE)
    if process.returncode != 0:
        raise SystemExit(f"AetherMC integration tests failed (exit {process.returncode})")
    if summary_match is None or outcomes_match is None or outcomes_match.group(1) != "OK":
        raise RuntimeError("Could not parse a successful integration test summary")

    outcome_details = outcomes_match.group(2) or ""
    skipped_match = re.search(r"skipped=(\d+)", outcome_details)
    metrics = []
    for line in output.splitlines():
        match = re.match(r"\s*\[([^]]+)\]\s+(.*)", line)
        if match:
            metrics.append({"name": match.group(1), "output": match.group(2).strip()})
    total = int(summary_match.group(1))
    skipped = int(skipped_match.group(1)) if skipped_match else 0
    record_section(
        "integration",
        {
            "summary": {"passed": total - skipped, "skipped": skipped, "failed": 0},
            "metrics": metrics,
            "threads": args.threads,
        },
    )
    print("Updated docs/benchmarks.md with integration results.")


if __name__ == "__main__":
    main()
