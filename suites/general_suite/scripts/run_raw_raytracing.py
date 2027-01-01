#!/usr/bin/env python3
"""Run the raw ray benchmark and update the generated documentation."""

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


MODE_RE = re.compile(
    r"^\s+AetherMC (Faceted \(Q8\)|Full \(ASD\))\s+\| "
    r"1T fin=\s*([\d.]+) ns\s+\| 1T INF=\s*([\d.]+) ns\s+\| "
    r"\d+T fin=\s*([\d.]+) Mray/s\s+\| \d+T INF=\s*([\d.]+) Mray/s\s+\| "
    r"build=\s*([\d.]+) ms\s+\| mem=\s*([\d.]+) MB\s+\| miss=(\d+)"
)
XDG_RE = re.compile(
    r"^\s+XDG \(Embree 4 \+ MOAB\)\s+\| "
    r"1T fin=\s*([\d.]+) ns\s+\| 1T INF=\s*([\d.]+) ns\s+\| "
    r"\d+T fin=\s*([\d.]+) Mray/s\s+\| \d+T INF=\s*([\d.]+) Mray/s\s+\| "
    r"build=\s*([\d.]+) ms"
)
HEADER_RE = re.compile(r"^=== .+ \(MFP=([\d.]+) cm, N=(\d+)\) ===$")

MODELS = [
    ("PWR 7x7", "fission/pwr_assembly.h5m", 1.5),
    ("Tokamak blanket", "tokamak/tokamak_blanket.h5m", 12.0),
    ("Pebble-bed HTGR", "fission/pebble_bed.h5m", 8.0),
]


def parse_output(text: str, name: str) -> dict:
    model_match = next(
        (match for line in text.splitlines() if (match := HEADER_RE.match(line))),
        None,
    )
    if model_match is None:
        raise RuntimeError(f"Raw benchmark output did not contain its model header for {name}")
    model = {
        "name": name,
        "mfp_cm": float(model_match.group(1)),
        "rays": int(model_match.group(2)),
        "modes": {},
    }
    for line in text.splitlines():
        match = MODE_RE.match(line)
        if match:
            mode, finite, infinite, multi_finite, multi_infinite, build, memory, misses = match.groups()
            mode_name = "faceted" if mode.startswith("Faceted") else "asd"
            model["modes"][mode_name] = {
                "single_finite_ns": float(finite),
                "single_infinite_ns": float(infinite),
                "multi_finite_mrays": float(multi_finite),
                "multi_infinite_mrays": float(multi_infinite),
                "build_ms": float(build),
                "memory_mib": float(memory),
                "misses": int(misses),
            }
            continue
        xdg_match = XDG_RE.match(line)
        if xdg_match:
            finite, infinite, multi_finite, multi_infinite, build = xdg_match.groups()
            model["modes"]["xdg"] = {
                "single_finite_ns": float(finite),
                "single_infinite_ns": float(infinite),
                "multi_finite_mrays": float(multi_finite),
                "multi_infinite_mrays": float(multi_infinite),
                "build_ms": float(build),
            }
    if not {"faceted", "asd"}.issubset(model["modes"]):
        raise RuntimeError(f"Raw benchmark output for {name} is missing an AetherMC mode")
    return model


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True, help="Compiled run_raw_raytracing executable")
    parser.add_argument("--models-dir", type=Path, default=SUITE_ROOT / "models" / "generated")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--rays", type=int, default=250000)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"Raw benchmark executable not found: {binary}")

    results = []
    for name, relative_path, mfp in MODELS:
        model_path = args.models_dir / relative_path
        if not model_path.is_file():
            raise SystemExit(f"Benchmark model not found: {model_path}")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(args.threads)
        process = subprocess.run(
            [str(binary), str(model_path), str(mfp), str(args.rays)],
            capture_output=True,
            text=True,
            env=env,
            check=False,
        )
        print(process.stdout, end="")
        if process.stderr:
            print(process.stderr, file=sys.stderr, end="")
        if process.returncode != 0:
            raise SystemExit(f"Raw ray benchmark failed for {name} (exit {process.returncode})")
        results.append(parse_output(process.stdout, name))

    record_section(
        "raw_ray_tracing",
        {"threads": args.threads, "requested_rays": args.rays, "models": results},
    )
    print("Updated docs/benchmarks.md with raw ray-tracing results.")


if __name__ == "__main__":
    main()
