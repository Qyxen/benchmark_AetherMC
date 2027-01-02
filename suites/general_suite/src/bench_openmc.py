#!/usr/bin/env python3
"""
bench_openmc.py
Unified Full-Transport OpenMC (ENDF/B-VIII.0) 3-Way CAD + CSG Benchmark

Compares:
  - MOAB DAGMC           (<dagmc_universe>)
  - Double-Down Embree 4 (<dagmc_universe> + LD_PRELOAD)
  - AetherMC (Default Faceted, AETHERMC_ANALYTIC=0, <aether_universe>)
  - AetherMC (Opt-in ASD,      AETHERMC_ANALYTIC=1, <aether_universe>)
  - Native OpenMC CSG    (exact analytic CSG on PWR 7x7 Assembly)

Models:
  1. pwr_assembly         (7x7 PWR Fuel Assembly, k_eff)
  2. tokamak_blanket      (ITER D-Torus 14.1 MeV D-T Fusion, TBR)
  3. pebble_bed           (216-Pebble HTGR Core, k_eff)
  4. stellarator_blanket  (5-Period W7-X Twisted Stellarator 14.1 MeV, TBR, 0% ASD)
  5. refl_cad             (OpenMC regression refl/dagmc.h5m reflective BC, k_eff)
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import resource
import shutil
import statistics
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import openmc

from bench_env import (
    find_aethermc_openmc,
    find_cross_sections,
    find_dd_preload,
    find_moab_openmc,
    find_refl_h5m,
)


def make_materials() -> dict[str, openmc.Material]:
    uo2 = openmc.Material(name="uo2")
    uo2.set_density("g/cm3", 10.4)
    uo2.add_nuclide("U235", 0.045)
    uo2.add_nuclide("U238", 0.955)
    uo2.add_nuclide("O16", 2.0)

    uo2_pebble = openmc.Material(name="uo2")
    uo2_pebble.set_density("g/cm3", 10.4)
    uo2_pebble.add_nuclide("U235", 0.10)
    uo2_pebble.add_nuclide("U238", 0.90)
    uo2_pebble.add_nuclide("O16", 2.0)

    zirc = openmc.Material(name="zircaloy")
    zirc.set_density("g/cm3", 6.55)
    zirc.add_element("Zr", 1.0)

    water = openmc.Material(name="water")
    water.set_density("g/cm3", 1.0)
    water.add_nuclide("H1", 2.0)
    water.add_nuclide("O16", 1.0)
    water.add_s_alpha_beta("c_H_in_H2O")

    steel = openmc.Material(name="steel")
    steel.set_density("g/cm3", 7.9)
    steel.add_element("Fe", 0.70)
    steel.add_element("Cr", 0.19)
    steel.add_element("Ni", 0.11)

    tungsten = openmc.Material(name="tungsten")
    tungsten.set_density("g/cm3", 19.3)
    tungsten.add_element("W", 1.0)

    lipb = openmc.Material(name="lipb")
    lipb.set_density("g/cm3", 9.4)
    lipb.add_nuclide("Li6", 0.051)
    lipb.add_nuclide("Li7", 0.119)
    lipb.add_element("Pb", 0.83)

    helium = openmc.Material(name="helium")
    helium.set_density("g/cm3", 0.005)
    helium.add_nuclide("He4", 1.0)

    graphite = openmc.Material(name="graphite")
    graphite.set_density("g/cm3", 1.75)
    graphite.add_element("C", 1.0)
    graphite.add_s_alpha_beta("c_Graphite")

    # Materials matching OpenMC refl/dagmc.h5m regression model
    fuel = openmc.Material(name="fuel")
    fuel.set_density("g/cm3", 10.4)
    fuel.add_nuclide("U235", 0.05)
    fuel.add_nuclide("U238", 0.95)
    fuel.add_nuclide("O16", 2.0)

    moderator = openmc.Material(name="moderator")
    moderator.set_density("g/cm3", 1.0)
    moderator.add_nuclide("H1", 2.0)
    moderator.add_nuclide("O16", 1.0)

    vac_mat = openmc.Material(name="Vacuum")
    vac_mat.set_density("g/cm3", 1e-6)
    vac_mat.add_nuclide("He4", 1.0)

    return {
        "uo2": uo2,
        "uo2_pebble": uo2_pebble,
        "zircaloy": zirc,
        "water": water,
        "steel": steel,
        "tungsten": tungsten,
        "lipb": lipb,
        "helium": helium,
        "graphite": graphite,
        "fuel": fuel,
        "moderator": moderator,
        "Vacuum": vac_mat,
    }


def export_model_xmls(
    model_key: str,
    h5m_path: Path,
    workdir: Path,
    mats_bank: dict[str, openmc.Material],
    universe_mode: str,
    n_threads: int,
) -> tuple[str, int]:
    """Export geometry.xml, materials.xml, settings.xml, tallies.xml into workdir.

    universe_mode in {'dagmc', 'aether', 'csg'}.
    Returns (observable_type, tally_id_or_0) where observable_type in {'keff', 'tbr'}.
    """
    workdir.mkdir(parents=True, exist_ok=True)
    settings = openmc.Settings()
    settings.seed = 12345
    settings.verbosity = 7
    tallies = openmc.Tallies()
    tally_id = 0
    obs_type = "keff"

    if model_key == "pwr_assembly":
        mats = openmc.Materials(
            [mats_bank["uo2"], mats_bank["zircaloy"], mats_bank["water"], mats_bank["steel"]]
        )
        settings.run_mode = "eigenvalue"
        settings.batches = 25
        settings.inactive = 10
        settings.particles = 4000
        settings.source = openmc.IndependentSource(
            space=openmc.stats.Box([-4.2, -4.2, -85.0], [4.2, 4.2, 85.0])
        )
        if universe_mode == "csg":
            pitch = 1.26
            half = 3.0 * pitch
            z_fuel_min = openmc.ZPlane(z0=-90.0)
            z_fuel_max = openmc.ZPlane(z0=90.0)
            z_clad_min = openmc.ZPlane(z0=-92.0)
            z_clad_max = openmc.ZPlane(z0=92.0)
            water_box = openmc.model.RectangularParallelepiped(-10.0, 10.0, -10.0, 10.0, -100.0, 100.0)
            steel_box = openmc.model.RectangularParallelepiped(-12.0, 12.0, -12.0, 12.0, -105.0, 105.0)
            outer_box = openmc.model.RectangularParallelepiped(
                -15.0, 15.0, -15.0, 15.0, -110.0, 110.0, boundary_type="vacuum"
            )
            cells = []
            clad_regs = []
            for ix in range(7):
                for iy in range(7):
                    cx = -half + ix * pitch
                    cy = -half + iy * pitch
                    cf = openmc.ZCylinder(x0=cx, y0=cy, r=0.41)
                    cc = openmc.ZCylinder(x0=cx, y0=cy, r=0.475)
                    rf = -cf & +z_fuel_min & -z_fuel_max
                    rc = -cc & +z_clad_min & -z_clad_max
                    cells.append(openmc.Cell(fill=mats_bank["uo2"], region=rf))
                    cells.append(openmc.Cell(fill=mats_bank["zircaloy"], region=rc & ~rf))
                    clad_regs.append(rc)
            water_reg = -water_box
            for rc in clad_regs:
                water_reg = water_reg & ~rc
            cells.append(openmc.Cell(fill=mats_bank["water"], region=water_reg))
            cells.append(openmc.Cell(fill=mats_bank["steel"], region=-steel_box & +water_box))
            cells.append(openmc.Cell(fill=None, region=-outer_box & +steel_box))
            geom = openmc.Geometry(cells)
        elif universe_mode == "aether":
            geom = openmc.Geometry(openmc.AetherMCUniverse(str(h5m_path), auto_geom_ids=True))
        else:
            geom = openmc.Geometry(openmc.DAGMCUniverse(str(h5m_path), auto_geom_ids=True))

    elif model_key == "tokamak_blanket":
        obs_type = "tbr"
        mats = openmc.Materials(
            [mats_bank["tungsten"], mats_bank["lipb"], mats_bank["steel"]]
        )
        settings.run_mode = "fixed source"
        settings.batches = 10
        settings.particles = 5000
        # Isotropic 14.1 MeV D-T fusion ring along magnetic axis R=620, Z=0
        phi_dist = openmc.stats.Uniform(0.0, 2.0 * math.pi)
        r_dist = openmc.stats.Discrete([620.0], [1.0])
        z_dist = openmc.stats.Discrete([0.0], [1.0])
        settings.source = openmc.IndependentSource(
            space=openmc.stats.CylindricalIndependent(r_dist, phi_dist, z_dist),
            energy=openmc.stats.Discrete([14.1e6], [1.0]),
        )
        t = openmc.Tally(name="TBR")
        t.filters = [openmc.MaterialFilter([mats_bank["lipb"]])]
        t.scores = ["H3-production"]
        tallies.append(t)
        tally_id = t.id
        if universe_mode == "aether":
            geom = openmc.Geometry(openmc.AetherMCUniverse(str(h5m_path), auto_geom_ids=True))
        else:
            geom = openmc.Geometry(openmc.DAGMCUniverse(str(h5m_path), auto_geom_ids=True))

    elif model_key == "pebble_bed":
        mats = openmc.Materials(
            [mats_bank["uo2_pebble"], mats_bank["helium"], mats_bank["graphite"]]
        )
        settings.run_mode = "eigenvalue"
        settings.batches = 25
        settings.inactive = 10
        settings.particles = 4000
        settings.source = openmc.IndependentSource(
            space=openmc.stats.Box([-28.0, -28.0, -28.0], [28.0, 28.0, 28.0])
        )
        if universe_mode == "aether":
            geom = openmc.Geometry(openmc.AetherMCUniverse(str(h5m_path), auto_geom_ids=True))
        else:
            geom = openmc.Geometry(openmc.DAGMCUniverse(str(h5m_path), auto_geom_ids=True))

    elif model_key == "stellarator_blanket":
        obs_type = "tbr"
        mats = openmc.Materials(
            [mats_bank["tungsten"], mats_bank["lipb"], mats_bank["steel"]]
        )
        settings.run_mode = "fixed source"
        settings.batches = 10
        settings.particles = 5000
        # Multi-point 14.1 MeV D-T source sampled directly on the 5-period helical axis
        rng = np.random.default_rng(12345)
        phis = rng.uniform(0.0, 2.0 * math.pi, size=64)
        sources = []
        for phi in phis:
            r_ax = 550.0 + 42.0 * math.cos(5.0 * phi)
            z_ax = 42.0 * math.sin(5.0 * phi)
            pt = (r_ax * math.cos(phi), r_ax * math.sin(phi), z_ax)
            sources.append(
                openmc.IndependentSource(
                    space=openmc.stats.Point(pt),
                    energy=openmc.stats.Discrete([14.1e6], [1.0]),
                    strength=1.0 / len(phis),
                )
            )
        settings.source = sources
        t = openmc.Tally(name="TBR")
        t.filters = [openmc.MaterialFilter([mats_bank["lipb"]])]
        t.scores = ["H3-production"]
        tallies.append(t)
        tally_id = t.id
        if universe_mode == "aether":
            geom = openmc.Geometry(openmc.AetherMCUniverse(str(h5m_path), auto_geom_ids=True))
        else:
            geom = openmc.Geometry(openmc.DAGMCUniverse(str(h5m_path), auto_geom_ids=True))

    elif model_key == "refl_cad":
        mats = openmc.Materials(
            [mats_bank["fuel"], mats_bank["moderator"], mats_bank["Vacuum"]]
        )
        settings.run_mode = "eigenvalue"
        settings.batches = 25
        settings.inactive = 10
        settings.particles = 4000
        settings.source = openmc.IndependentSource(
            space=openmc.stats.Box([-4.0, -4.0, -4.0], [4.0, 4.0, 4.0])
        )
        if universe_mode == "aether":
            geom = openmc.Geometry(openmc.AetherMCUniverse(str(h5m_path), auto_geom_ids=True))
        else:
            geom = openmc.Geometry(openmc.DAGMCUniverse(str(h5m_path), auto_geom_ids=True))
    else:
        raise ValueError(f"Unknown model key: {model_key}")

    mats.export_to_xml(str(workdir / "materials.xml"))
    geom.export_to_xml(str(workdir / "geometry.xml"))
    settings.export_to_xml(str(workdir / "settings.xml"))
    if tallies:
        tallies.export_to_xml(str(workdir / "tallies.xml"))

    # Keep XML fully compatible with older openmc-dev schema if needed (strip empty attributes? usually clean)
    return obs_type, tally_id


def run_openmc_once(
    binary: str,
    workdir: Path,
    env_extra: dict[str, str],
    n_threads: int,
    obs_type: str,
    tally_id: int,
) -> dict[str, Any]:
    env = os.environ.copy()
    env.pop("LD_PRELOAD", None)
    env.pop("AETHERMC_ANALYTIC", None)
    env["OMP_NUM_THREADS"] = str(n_threads)
    env.update(env_extra)

    t0 = time.perf_counter()
    # Wait4 gives exact child ru_maxrss!
    proc = subprocess.Popen(
        [binary, "-s", str(n_threads), "."],
        cwd=str(workdir),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    out, _ = proc.communicate()
    _, status, rusage = os.wait4(proc.pid, 0) if False else (proc.pid, proc.returncode, resource.getrusage(resource.RUSAGE_CHILDREN))
    wall_s = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"OpenMC failed (rc={proc.returncode}):\n{out}")

    # Clean up XML parser variance for active rate & simulation time
    active_rate = 0.0
    m_rate = re.search(
        r"Calculation Rate \(active\)\s*=\s*([\d.eE+-]+)\s+particles/second",
        out,
        re.IGNORECASE,
    )
    if m_rate:
        active_rate = float(m_rate.group(1))
    transport_time_s = wall_s
    m_tr = re.search(r"Time in transport only\s*=\s*([\d.eE+-]+)\s+seconds", out)
    if m_tr:
        transport_time_s = float(m_tr.group(1))
    sim_time_s = wall_s
    m_sim = re.search(r"Total time in simulation\s*=\s*([\d.eE+-]+)\s+seconds", out)
    if m_sim:
        sim_time_s = float(m_sim.group(1))

    lost = 0
    m_lost = re.search(r"(\d+)\s+lost particles", out)
    if m_lost:
        lost = int(m_lost.group(1))

    # Parse exact statepoint result using h5py
    sp_files = sorted(workdir.glob("statepoint.*.h5"))
    if not sp_files:
        raise RuntimeError(f"No statepoint found in {workdir}")
    sp_path = sp_files[-1]

    mean_val = 0.0
    std_val = 0.0
    with h5py.File(sp_path, "r") as f:
        if obs_type == "keff":
            kc = f["k_combined"][()]
            mean_val = float(kc[0])
            std_val = float(kc[1])
        else:
            arr = f[f"tallies/tally {tally_id}/results"][()]
            # shape: (n_bins, 1, 3) where [..., 0]=sum, [..., 1]=sum_sq
            n_real = float(f["n_realizations"][()])
            s = float(np.sum(arr[..., 0]))
            s2 = float(np.sum(arr[..., 1]))
            mean_val = s / n_real
            var = max(0.0, (s2 / n_real - mean_val * mean_val) / max(1.0, n_real - 1.0))
            std_val = math.sqrt(var)

    # Peak RSS in MiB parsed from /usr/bin/time if available? Actually let's check runtime.max_rss via subprocess python/resource?
    return {
        "active_rate_ps": active_rate,
        "transport_time_s": transport_time_s,
        "sim_time_s": sim_time_s,
        "wall_s": wall_s,
        "mean": mean_val,
        "std": std_val,
        "lost": lost,
    }


def measure_openmc_rss_once(
    binary: str, workdir: Path, env_extra: dict[str, str], n_threads: int
) -> float:
    """Measure exact per-run Peak RSS (MiB) in an isolated child process."""
    if shutil.which("time") or Path("/usr/bin/time").exists():
        time_bin = "/usr/bin/time" if Path("/usr/bin/time").exists() else None
        if time_bin:
            env = os.environ.copy()
            env.pop("LD_PRELOAD", None)
            env.pop("AETHERMC_ANALYTIC", None)
            env["OMP_NUM_THREADS"] = str(n_threads)
            env.update(env_extra)
            p = subprocess.run(
                [time_bin, "-v", binary, "-s", str(n_threads), "."],
                cwd=str(workdir),
                env=env,
                capture_output=True,
                text=True,
            )
            m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", p.stdout + "\n" + p.stderr)
            if m:
                return int(m.group(1)) / 1024.0
    return -1.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["aethermc", "all"], default="all")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument(
        "--models-dir",
        type=Path,
        default=Path("suites/general_suite/models/generated"),
    )
    ap.add_argument(
        "--refl-h5m",
        type=Path,
        default=find_refl_h5m(),
    )
    ap.add_argument(
        "--json",
        type=Path,
        default=Path("suites/general_suite/results/openmc_transport.json"),
    )
    ap.add_argument(
        "--cross-sections",
        type=str,
        default=None,
    )
    args = ap.parse_args()

    xs_path = args.cross_sections or find_cross_sections()
    os.environ["OPENMC_CROSS_SECTIONS"] = xs_path

    aether_bin = find_aethermc_openmc()
    moab_bin = find_moab_openmc()
    dd_preload = find_dd_preload()

    mats_bank = make_materials()

    models = [
        ("pwr_assembly", "PWR 7x7 Assembly", args.models_dir / "fission/pwr_assembly.h5m", True),
        ("tokamak_blanket", "ITER D-Torus Tokamak", args.models_dir / "tokamak/tokamak_blanket.h5m", False),
        ("pebble_bed", "Pebble-Bed HTGR", args.models_dir / "fission/pebble_bed.h5m", False),
        ("stellarator_blanket", "Twisted W7-X Stellarator", args.models_dir / "tokamak/stellarator_blanket.h5m", False),
    ]
    if args.refl_h5m and args.refl_h5m.exists():
        models.append(("refl_cad", "OpenMC Reflective CAD", args.refl_h5m, False))

    results_models = []

    with tempfile.TemporaryDirectory(prefix="aethermc_openmc_bench_") as tmp_root_str:
        tmp_root = Path(tmp_root_str)
        for m_key, m_label, h5m_path, has_csg in models:
            print(f"\n=== OpenMC ENDF/B-VIII.0: {m_label} (threads={args.threads}, repeats={args.repeats}) ===")
            engine_specs = []
            if args.mode == "all" and Path(moab_bin).exists():
                engine_specs.append(("moab_dagmc", "MOAB DAGMC", moab_bin, "dagmc", {}))
                if all(Path(p).exists() for p in dd_preload.split(":")):
                    engine_specs.append(("double_down", "Double-Down (Embree 4)", moab_bin, "dagmc", {"LD_PRELOAD": dd_preload}))
            if Path(aether_bin).exists():
                engine_specs.append(("aethermc_faceted", "AetherMC (Default Faceted)", aether_bin, "aether", {"AETHERMC_ANALYTIC": "0"}))
                engine_specs.append(("aethermc_asd", "AetherMC (Opt-in ASD)", aether_bin, "aether", {"AETHERMC_ANALYTIC": "1"}))
            if has_csg and Path(aether_bin).exists():
                engine_specs.append(("native_csg", "Native OpenMC CSG", aether_bin, "csg", {}))

            engine_results = []
            ref_mean = None
            ref_std = None
            obs_name = "k_eff" if m_key not in ("tokamak_blanket", "stellarator_blanket") else "TBR"

            for eid, elabel, bin_path, umode, extra_env in engine_specs:
                wdir = tmp_root / m_key / eid
                obs_type, tally_id = export_model_xmls(
                    m_key, h5m_path, wdir, mats_bank, umode, args.threads
                )
                rss_mib = measure_openmc_rss_once(bin_path, wdir, extra_env, args.threads)
                runs = []
                for _ in range(args.repeats):
                    runs.append(
                        run_openmc_once(bin_path, wdir, extra_env, args.threads, obs_type, tally_id)
                    )
                med_rate = statistics.median(r["active_rate_ps"] for r in runs)
                med_tr = statistics.median(r["transport_time_s"] for r in runs)
                med_sim = statistics.median(r["sim_time_s"] for r in runs)
                mean_v = runs[0]["mean"]
                std_v = runs[0]["std"]
                max_lost = max(r["lost"] for r in runs)

                if eid in ("native_csg", "moab_dagmc") and ref_mean is None:
                    ref_mean = mean_v
                    ref_std = std_v
                elif eid == "aethermc_faceted" and ref_mean is None:
                    ref_mean = mean_v
                    ref_std = std_v

                z_score = 0.0
                if ref_mean is not None:
                    denom = math.sqrt((std_v ** 2) + (ref_std ** 2))
                    z_score = abs(mean_v - ref_mean) / denom if denom > 0 else 0.0

                print(
                    f"  {elabel:<26} | {med_rate:>9.0f} p/s | tr={med_tr:>5.2f}s sim={med_sim:>5.2f}s"
                    f" | {obs_name}={mean_v:.5f} +/- {std_v:.5f} (z={z_score:.2f})"
                    f" | RSS={rss_mib:.1f} MiB | lost={max_lost}",
                    flush=True,
                )
                engine_results.append(
                    {
                        "id": eid,
                        "label": elabel,
                        "active_rate_ps": round(med_rate, 2),
                        "transport_time_s": round(med_tr, 4),
                        "sim_time_s": round(med_sim, 4),
                        "rss_mib": round(rss_mib, 2),
                        "observable": obs_name,
                        "mean": round(mean_v, 6),
                        "std": round(std_v, 6),
                        "z_score": round(z_score, 3),
                        "lost_particles": max_lost,
                    }
                )

            results_models.append(
                {
                    "key": m_key,
                    "label": m_label,
                    "observable": obs_name,
                    "engines": engine_results,
                }
            )

    args.json.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "threads": args.threads,
        "repeats": args.repeats,
        "nuclear_data": Path(xs_path).parent.name,
        "models": results_models,
    }
    args.json.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nWrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
