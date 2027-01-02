#!/usr/bin/env python3
"""
bench_verification.py
Geometry Fidelity, Zero-MOAB STL->.amc Verification, & Unit Test Runner

Checks:
  1. Zero-MOAB STL -> .amc Sphere criticality (ENDF/B-VIII.0) vs Native CSG.
  2. PR #9 Polygon Safety Gate: Hexagonal (r=10, h=400) & Octagonal (r=10, h=60)
     prisms keep has_analytic=False and <1e-6 volume error even under ASD=True.
  3. Upstream AetherMC C++ core & tetmesh unit tests (when build dir exists).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import aethermc
import h5py
import numpy as np
import openmc

from bench_env import (
    find_aethermc_build,
    find_aethermc_openmc,
    find_cross_sections,
)


def make_sphere_verts_tris(r: float, n_lat: int = 32, n_lon: int = 64):
    verts = [[0.0, 0.0, r], [0.0, 0.0, -r]]
    rings = []
    for i in range(1, n_lat):
        phi = math.pi * i / n_lat
        z = r * math.cos(phi)
        rp = r * math.sin(phi)
        ring = []
        for j in range(n_lon):
            th = 2.0 * math.pi * j / n_lon
            ring.append(len(verts))
            verts.append([rp * math.cos(th), rp * math.sin(th), z])
        rings.append(ring)
    tris = []
    for j in range(n_lon):
        jn = (j + 1) % n_lon
        tris.append([0, rings[0][j], rings[0][jn]])
        tris.append([1, rings[-1][jn], rings[-1][j]])
    for i in range(len(rings) - 1):
        for j in range(n_lon):
            jn = (j + 1) % n_lon
            tris.append([rings[i][j], rings[i + 1][j], rings[i + 1][jn]])
            tris.append([rings[i][j], rings[i + 1][jn], rings[i][jn]])
    return np.asarray(verts, dtype=np.float64), np.asarray(tris, dtype=np.int32)


def make_box_verts_tris(lo: float, hi: float):
    v = np.array(
        [
            [lo, lo, lo], [hi, lo, lo], [hi, hi, lo], [lo, hi, lo],
            [lo, lo, hi], [hi, lo, hi], [hi, hi, hi], [lo, hi, hi],
        ],
        dtype=np.float64,
    )
    t = np.array(
        [
            [0, 2, 1], [0, 3, 2],
            [4, 5, 6], [4, 6, 7],
            [0, 1, 5], [0, 5, 4],
            [3, 7, 6], [3, 6, 2],
            [0, 4, 7], [0, 7, 3],
            [1, 2, 6], [1, 6, 5],
        ],
        dtype=np.int32,
    )
    return v, t


def make_prism_engine(n_sides: int, r: float, h: float, enable_asd: bool):
    z0, z1 = -0.5 * h, 0.5 * h
    verts = [[0.0, 0.0, z0], [0.0, 0.0, z1]]
    bot = []
    top = []
    for k in range(n_sides):
        a = 2.0 * math.pi * k / n_sides
        x, y = r * math.cos(a), r * math.sin(a)
        bot.append(len(verts))
        verts.append([x, y, z0])
        top.append(len(verts))
        verts.append([x, y, z1])
    tris = []
    for k in range(n_sides):
        kn = (k + 1) % n_sides
        tris.append([bot[k], bot[kn], top[kn]])
        tris.append([bot[k], top[kn], top[k]])
        tris.append([0, bot[kn], bot[k]])
        tris.append([1, top[k], top[kn]])
    v_arr = np.asarray(verts, dtype=np.float64)
    t_arr = np.asarray(tris, dtype=np.int32)
    ts_arr = np.zeros(len(tris), dtype=np.int32)
    vols = [aethermc.VolumeInfo(0, 1, "uo2", False, False)]
    surfs = [
        aethermc.SurfaceInfo(
            0, 1, 0, -1, aethermc.BoundaryCondition.VACUUM
        )
    ]
    eng = aethermc.Engine(aethermc.Config(enable_analytic_surfaces=enable_asd))
    eng.build_from_arrays(v_arr, t_arr, ts_arr, vols, surfs)
    return eng


def run_stl_amc_vs_csg(aether_bin: str, n_threads: int) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="aethermc_ver_sphere_") as tmp_str:
        tmp = Path(tmp_str)
        # Export sphere STL first to verify native Zero-MOAB STL pipeline
        sv, st = make_sphere_verts_tris(10.0, n_lat=32, n_lon=64)
        stl_path = tmp / "fuel_sphere.stl"
        aethermc.write_stl_binary(stl_path, sv, st)
        stl_v, stl_t, *_ = aethermc.load_stl_arrays(stl_path)

        bv, bt = make_box_verts_tris(-15.0, 15.0)
        gv, gt = make_box_verts_tris(-18.0, 18.0)

        v_all = np.vstack([stl_v, bv, gv])
        off1 = len(stl_v)
        off2 = off1 + len(bv)
        t_all = np.vstack([stl_t, bt + off1, gt + off2])
        ts_all = np.concatenate(
            [
                np.zeros(len(stl_t), dtype=np.int32),
                np.ones(len(bt), dtype=np.int32),
                np.full(len(gt), 2, dtype=np.int32),
            ]
        )
        vols = [
            aethermc.VolumeInfo(0, 1, "he_u235", False, False),
            aethermc.VolumeInfo(1, 2, "void", False, False),
            aethermc.VolumeInfo(2, 3, "Graveyard", False, True),
        ]
        surfs = [
            aethermc.SurfaceInfo(0, 1, 0, 1, aethermc.BoundaryCondition.TRANSMISSION),
            aethermc.SurfaceInfo(1, 2, 1, 2, aethermc.BoundaryCondition.TRANSMISSION),
            aethermc.SurfaceInfo(2, 3, 2, -1, aethermc.BoundaryCondition.VACUUM),
        ]
        amc_path = tmp / "sphere_assembly.amc"
        aethermc.save_amc(amc_path, v_all, t_all, ts_all, vols, surfs)

        u235 = openmc.Material(name="he_u235")
        u235.set_density("g/cm3", 18.8)
        u235.add_nuclide("U235", 0.94)
        u235.add_nuclide("U238", 0.06)
        mats = openmc.Materials([u235])

        settings = openmc.Settings()
        settings.run_mode = "eigenvalue"
        settings.batches = 45
        settings.inactive = 15
        settings.particles = 5000
        settings.seed = 12345
        settings.verbosity = 7
        settings.source = openmc.IndependentSource(
            space=openmc.stats.Box([-5.0, -5.0, -5.0], [5.0, 5.0, 5.0])
        )

        # Native CSG sphere
        sph = openmc.Sphere(r=10.0)
        outer = openmc.Sphere(r=15.0, boundary_type="vacuum")
        c_fuel = openmc.Cell(fill=u235, region=-sph)
        c_void = openmc.Cell(fill=None, region=+sph & -outer)
        geom_csg = openmc.Geometry([c_fuel, c_void])

        geom_amc = openmc.Geometry(openmc.AetherMCUniverse(str(amc_path), auto_geom_ids=True))

        results = {}
        for mode, geom, env_asd in [
            ("native_csg", geom_csg, "0"),
            ("amc_faceted", geom_amc, "0"),
            ("amc_asd", geom_amc, "1"),
        ]:
            wdir = tmp / mode
            wdir.mkdir()
            mats.export_to_xml(str(wdir / "materials.xml"))
            geom.export_to_xml(str(wdir / "geometry.xml"))
            settings.export_to_xml(str(wdir / "settings.xml"))
            env = os.environ.copy()
            env.pop("LD_PRELOAD", None)
            env["AETHERMC_ANALYTIC"] = env_asd
            env["OMP_NUM_THREADS"] = str(n_threads)
            p = subprocess.run(
                [aether_bin, "-s", str(n_threads), "."],
                cwd=str(wdir),
                env=env,
                capture_output=True,
                text=True,
            )
            if p.returncode != 0:
                raise RuntimeError(f"Sphere verification failed ({mode}):\n{p.stdout}\n{p.stderr}")
            sp = sorted(wdir.glob("statepoint.*.h5"))[-1]
            with h5py.File(sp, "r") as f:
                kc = f["k_combined"][()]
                mean_k, std_k = float(kc[0]), float(kc[1])
            results[mode] = {"keff": round(mean_k, 6), "std": round(std_k, 6)}

        csg_k = results["native_csg"]["keff"]
        for m in ("amc_faceted", "amc_asd"):
            results[m]["diff_pcm"] = round((results[m]["keff"] - csg_k) * 1e5, 1)
        return results


def run_polygon_safety_checks() -> list[dict[str, Any]]:
    cases = [
        ("hex_prism", "Hexagonal Prism (r=10, h=400)", 6, 10.0, 400.0),
        ("oct_prism", "Octagonal Prism (r=10, h=60)", 8, 10.0, 60.0),
    ]
    out = []
    for key, label, ns, r, h in cases:
        v_exact = 0.5 * ns * (r ** 2) * math.sin(2.0 * math.pi / ns) * h
        apothem_exact = r * math.cos(math.pi / ns)
        ang = math.pi / ns
        ray_dir = np.array([math.cos(ang), math.sin(ang), 0.0], dtype=np.float64)
        ray_org = np.array([0.0, 0.0, 0.0], dtype=np.float64)
        for asd in (False, True):
            eng = make_prism_engine(ns, r, h, enable_asd=asd)
            st = eng.stats()
            poly_preserved = (
                st.num_convex_volumes + st.num_bvh_volumes + st.num_small_volumes
            ) == st.num_volumes
            has_analytic = not poly_preserved
            hit = eng.ray_fire(0, ray_org, ray_dir)
            apothem_err = abs(hit.dist - apothem_exact) / apothem_exact
            v_meas = eng.measure_volume(0)
            rel_err = abs(v_meas - v_exact) / v_exact
            assert not has_analytic, f"{label} ASD={asd} falsely distilled polygon!"
            assert apothem_err < 1e-6, f"{label} ASD={asd} flat-wall ray error {apothem_err}!"
            assert rel_err < 1e-6, f"{label} ASD={asd} volume error {rel_err}!"
            out.append(
                {
                    "key": key,
                    "label": label,
                    "enable_asd": asd,
                    "has_analytic": has_analytic,
                    "exact_vol_cm3": round(v_exact, 3),
                    "measured_vol_cm3": round(v_meas, 3),
                    "rel_vol_err": rel_err,
                    "apothem_rel_err": apothem_err,
                    "passed": True,
                }
            )
    return out


def run_cpp_unit_tests(build_dir: Path | None) -> list[dict[str, Any]]:
    tests = []
    for name in ("test_aethermc_core", "test_aethermc_tetmesh"):
        if not build_dir:
            tests.append({"name": name, "available": False, "passed": False})
            continue
        exe = build_dir / name
        if not exe.exists():
            tests.append({"name": name, "available": False, "passed": False})
            continue
        p = subprocess.run([str(exe)], capture_output=True, text=True)
        out = p.stdout + "\n" + p.stderr
        m = re.search(r"(\d+)\s+passed", out)
        n_pass = int(m.group(1)) if m else (out.count("[OK]") + out.count("PASSED"))
        tests.append(
            {
                "name": name,
                "available": True,
                "returncode": p.returncode,
                "passed": p.returncode == 0,
                "num_checks_passed": n_pass,
            }
        )
    return tests


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument(
        "--aethermc-build",
        type=Path,
        default=find_aethermc_build(),
    )
    ap.add_argument(
        "--json",
        type=Path,
        default=Path("suites/general_suite/results/verification.json"),
    )
    ap.add_argument(
        "--cross-sections",
        type=str,
        default=None,
    )
    args = ap.parse_args()
    os.environ["OPENMC_CROSS_SECTIONS"] = args.cross_sections or find_cross_sections()

    aether_bin = find_aethermc_openmc()
    print("=== Verification 1: STL -> .amc Zero-MOAB Sphere vs Native CSG ===", flush=True)
    sphere_res = run_stl_amc_vs_csg(aether_bin, args.threads)
    for k, v in sphere_res.items():
        diff = f" ({v['diff_pcm']:+.1f} pcm)" if "diff_pcm" in v else ""
        print(f"  {k:<14}: k_eff = {v['keff']:.6f} +/- {v['std']:.6f}{diff}", flush=True)

    print("\n=== Verification 2: PR #9 Polygon Safety Guard ===", flush=True)
    poly_res = run_polygon_safety_checks()
    for p in poly_res:
        print(
            f"  {p['label']:<32} ASD={str(p['enable_asd']):<5} -> has_analytic={p['has_analytic']}"
            f" | vol_err={p['rel_vol_err']:.2e} | PASS",
            flush=True,
        )

    print("\n=== Verification 3: AetherMC C++ Core & TetMesh Unit Tests ===", flush=True)
    cpp_res = run_cpp_unit_tests(args.aethermc_build)
    for t in cpp_res:
        print(f"  {t['name']:<24}: passed={t['passed']} (checks={t.get('num_checks_passed', 0)})", flush=True)

    args.json.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "stl_amc_sphere": sphere_res,
        "polygon_safety": poly_res,
        "cpp_unit_tests": cpp_res,
    }
    args.json.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nWrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
