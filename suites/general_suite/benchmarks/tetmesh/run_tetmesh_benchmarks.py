#!/usr/bin/env python3
"""
Reproducible OpenMC Unstructured Tetrahedral Mesh Tally Benchmark (Section 4 of docs/benchmarks.md).

Generates programmatic Tet4 meshes via `aethermc.TetMesh.from_box()` for:
  - 6,000 tets  (10^3 x 6, Track-length)
  - 24,576 tets (16^3 x 6, Track-length)
  - 82,944 tets (24^3 x 6, Track-length)
  - 82,944 tets (24^3 x 6, Collision)

Runs a continuous-energy ENDF/B-VIII.0 water-reflected UO2 sphere eigenvalue
problem (r_fuel = 12 cm, r_water = 20 cm, 25,000 particles/batch, 15 batches,
5 inactive, seed 12345) scoring `flux` and `fission` over all tetrahedra.

By default runs AetherMesh (zero-MOAB). Optionally pass `--openmc-moab` and/or
`--openmc-xdg` for side-by-side comparison including per-tet Pearson r, active
speedup, initialization speedup, and cell-tally conservation error.

Examples:
    # AetherMesh standalone
    OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \\
      python benchmarks/tetmesh/run_tetmesh_benchmarks.py --threads $(nproc)

    # Full 3-way comparison (AetherMesh vs. MOAB vs. XDG 0.14.1)
    OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \\
      python benchmarks/tetmesh/run_tetmesh_benchmarks.py \\
        --openmc-aether /path/to/AetherMC/build/openmc/bin/openmc \\
        --openmc-moab /path/to/openmc_moab \\
        --openmc-xdg /path/to/openmc_xdg \\
        --threads $(nproc)
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np
import openmc

import aethermc

SUITE_ROOT = Path(__file__).resolve().parents[2]
BENCHMARK_ROOT = SUITE_ROOT.parents[1]
sys.path.insert(0, str(SUITE_ROOT / "scripts"))
from benchmark_docs import record_section

AETHERMC_ROOT = Path(
    os.environ.get("AETHERMC_ROOT", BENCHMARK_ROOT.parent / "AetherMC")
).resolve()
DEFAULT_OPENMC_AETHER = AETHERMC_ROOT / "build" / "openmc" / "bin" / "openmc"

DEFAULT_CASES = [
    (10, "tracklength"),
    (16, "tracklength"),
    (24, "tracklength"),
    (24, "collision"),
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Benchmark AetherMesh vs. MOAB and XDG unstructured tet mesh tallies in OpenMC."
    )
    parser.add_argument(
        "--openmc-aether",
        type=Path,
        default=Path(os.environ.get("AETHERMC_OPENMC_BIN", DEFAULT_OPENMC_AETHER)),
        help="Path to zero-MOAB OpenMC binary with AetherMC enabled.",
    )
    parser.add_argument(
        "--openmc-moab",
        type=Path,
        default=None,
        help="Optional path to MOAB-enabled OpenMC binary for side-by-side comparison.",
    )
    parser.add_argument(
        "--openmc-xdg",
        type=Path,
        default=None,
        help="Optional path to XDG-enabled OpenMC binary (OPENMC_USE_XDG=ON).",
    )
    parser.add_argument(
        "--xs",
        type=str,
        default=os.environ.get("OPENMC_CROSS_SECTIONS", ""),
        help="Path to OpenMC cross_sections.xml (defaults to $OPENMC_CROSS_SECTIONS).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=min(16, os.cpu_count() or 4),
        help="Number of OpenMP threads.",
    )
    parser.add_argument("--particles", type=int, default=25000, help="Particles per batch.")
    parser.add_argument("--batches", type=int, default=15, help="Total batches.")
    parser.add_argument("--inactive", type=int, default=5, help="Inactive batches.")
    parser.add_argument("--seed", type=int, default=12345, help="RNG seed.")
    return parser.parse_args()


def run_single(
    work_dir: Path,
    mesh_path: Path,
    ntets: int,
    estimator: str,
    engine_name: str,
    exe: Path,
    xs_xml: str,
    threads: int,
    particles: int,
    batches: int,
    inactive: int,
    seed: int,
) -> dict:
    """Export XML inputs and execute a single OpenMC run for engine_name in {aethermc, moab, xdg}."""
    sub = work_dir / engine_name
    sub.mkdir(parents=True, exist_ok=True)

    mat_fuel = openmc.Material(name="uo2")
    mat_fuel.set_density("g/cm3", 10.4)
    mat_fuel.add_nuclide("U235", 0.15)
    mat_fuel.add_nuclide("U238", 0.85)
    mat_fuel.add_nuclide("O16", 2.0)

    mat_h2o = openmc.Material(name="water")
    mat_h2o.set_density("g/cm3", 1.0)
    mat_h2o.add_nuclide("H1", 2.0)
    mat_h2o.add_nuclide("O16", 1.0)

    openmc.Materials([mat_fuel, mat_h2o]).export_to_xml(sub / "materials.xml")

    s_fuel = openmc.Sphere(r=12.0)
    s_outer = openmc.Sphere(r=20.0, boundary_type="vacuum")
    c_fuel = openmc.Cell(fill=mat_fuel, region=-s_fuel)
    c_water = openmc.Cell(fill=mat_h2o, region=+s_fuel & -s_outer)
    openmc.Geometry([c_fuel, c_water]).export_to_xml(sub / "geometry.xml")

    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = particles
    settings.batches = batches
    settings.inactive = inactive
    settings.seed = seed
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((-8.0, -8.0, -8.0), (8.0, 8.0, 8.0))
    )
    settings.output = {"tallies": False}
    settings.export_to_xml(sub / "settings.xml")

    mesh_lib = "aethermc" if engine_name == "aethermc" else "moab"
    umesh = openmc.UnstructuredMesh(str(mesh_path), library=mesh_lib)
    umesh.output = False

    t_mesh = openmc.Tally(name="tet_mesh")
    t_mesh.filters = [openmc.MeshFilter(umesh)]
    t_mesh.scores = ["flux", "fission"]
    t_mesh.estimator = estimator

    t_cell = openmc.Tally(name="fuel_cell")
    t_cell.filters = [openmc.CellFilter(c_fuel)]
    t_cell.scores = ["flux", "fission"]
    t_cell.estimator = estimator

    openmc.Tallies([t_mesh, t_cell]).export_to_xml(sub / "tallies.xml")

    if engine_name == "xdg":
        txml = sub / "tallies.xml"
        txml.write_text(
            txml.read_text().replace(
                'type="unstructured" library="moab"',
                'type="unstructured" library="moab" interface="xdg"',
                1,
            )
        )

    env = os.environ.copy()
    env["OPENMC_CROSS_SECTIONS"] = xs_xml
    env["OMP_NUM_THREADS"] = str(threads)

    proc = subprocess.run(
        [str(exe), "-s", str(threads)],
        cwd=sub,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    stdout = proc.stdout
    rate_match = re.search(r"Calculation Rate \(active\)\s*=\s*([0-9.eE+-]+)", stdout)
    init_match = re.search(r"Total time for initialization\s*=\s*([0-9.eE+-]+)", stdout)
    if rate_match is None or init_match is None:
        raise RuntimeError(f"Could not parse OpenMC timing output for {engine_name} in {sub}")
    rate = float(rate_match.group(1))
    init_s = float(init_match.group(1))

    n_active = batches - inactive
    with h5py.File(sub / f"statepoint.{batches}.h5", "r") as f:
        mesh_res = f[f"tallies/tally {t_mesh.id}/results"][:, :, 0] / n_active
        cell_res = f[f"tallies/tally {t_cell.id}/results"][:, :, 0].ravel() / n_active

    flux_bins = mesh_res[:, 0].reshape(ntets)
    fiss_bins = mesh_res[:, 1].reshape(ntets)
    cons_err = abs(float(fiss_bins.sum()) - float(cell_res[1])) / float(cell_res[1])

    return {
        "rate": rate,
        "init_s": init_s,
        "flux": flux_bins,
        "fiss": fiss_bins,
        "cons_err": cons_err,
    }


def main() -> None:
    args = parse_args()
    xs_path = Path(args.xs).resolve() if args.xs else None
    if not xs_path or not xs_path.is_file():
        raise SystemExit("ERROR: Set OPENMC_CROSS_SECTIONS or pass --xs /path/to/cross_sections.xml")
    args.xs = str(xs_path)
    args.openmc_aether = args.openmc_aether.resolve()
    if not args.openmc_aether.is_file():
        raise SystemExit(f"ERROR: AetherMC OpenMC binary not found at {args.openmc_aether}")

    engines: list[tuple[str, Path]] = [("aethermc", args.openmc_aether)]
    if args.openmc_moab is not None:
        engines.append(("moab", args.openmc_moab.resolve()))
    if args.openmc_xdg is not None:
        engines.append(("xdg", args.openmc_xdg.resolve()))

    print(
        f"AetherMesh Unstructured Tet Tally Benchmark | threads={args.threads} | "
        f"particles={args.particles:,} x {args.batches} batches ({args.inactive} inactive)\n"
    )

    recorded_cases = []
    for n, est in DEFAULT_CASES:
        ntets = 6 * n * n * n
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            mesh_path = td_path / f"box_{n}.h5m"
            with aethermc.TetMesh.from_box((-12.0, -12.0, -12.0), (12.0, 12.0, 12.0), shape=(n, n, n)) as tm:
                tm.save_h5m(mesh_path)

            res = {}
            for name, exe in engines:
                res[name] = run_single(
                    work_dir=td_path,
                    mesh_path=mesh_path,
                    ntets=ntets,
                    estimator=est,
                    engine_name=name,
                    exe=exe,
                    xs_xml=args.xs,
                    threads=args.threads,
                    particles=args.particles,
                    batches=args.batches,
                    inactive=args.inactive,
                    seed=args.seed,
                )

            a = res["aethermc"]
            line = (
                f"{ntets:6,d} tets ({n:2d}^3x6) {est:11s} | "
                f"AetherMesh={a['rate']:8,.0f} p/s ({a['init_s']:.2f}s, cons={a['cons_err']:.2e})"
            )
            if "moab" in res:
                m = res["moab"]
                r_m = float(np.corrcoef(a["flux"], m["flux"])[0, 1])
                line += (
                    f" | MOAB={m['rate']:7,.0f} p/s ({m['init_s']:.2f}s)"
                    f" [{a['rate']/m['rate']:.2f}x active, {m['init_s']/a['init_s']:.2f}x init, r={r_m:.12f}]"
                )
            if "xdg" in res:
                x = res["xdg"]
                r_x = float(np.corrcoef(a["flux"], x["flux"])[0, 1])
                line += (
                    f" | XDG={x['rate']:7,.0f} p/s ({x['init_s']:.2f}s)"
                    f" [{a['rate']/x['rate']:.2f}x active, {x['init_s']/a['init_s']:.2f}x init, r={r_x:.12f}]"
                )
            print(line)
            engine_results = {}
            for name, result in res.items():
                correlation = 1.0 if name == "aethermc" else float(
                    np.corrcoef(a["flux"], result["flux"])[0, 1]
                )
                engine_results[name] = {
                    "rate": result["rate"],
                    "init_s": result["init_s"],
                    "conservation_error": result["cons_err"],
                    "pearson_r": correlation,
                }
            recorded_cases.append(
                {"num_tets": ntets, "estimator": est, "engines": engine_results}
            )

    record_section(
        "tetmesh",
        {
            "threads": args.threads,
            "particles_per_batch": args.particles,
            "batches": args.batches,
            "inactive_batches": args.inactive,
            "seed": args.seed,
            "cases": recorded_cases,
        },
    )
    print("Updated docs/benchmarks.md with tetmesh results.")


if __name__ == "__main__":
    main()
