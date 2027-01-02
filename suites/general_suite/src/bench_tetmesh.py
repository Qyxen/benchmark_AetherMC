#!/usr/bin/env python3
"""
bench_tetmesh.py
Unstructured Tetrahedral Mesh Tally Benchmark: MOAB UnstructuredMesh vs
XDG 0.14.1 XDGMesh (Embree 4) vs AetherMesh (Zero-MOAB).

Covers:
  1. Box scaling suite (6,000 / 24,576 / 82,944 tets, track-length & collision)
  2. Non-convex hollow-cavity annular cylinder Tet4 mesh (9,216 tets, r in [4, 10])
     measuring Pearson correlation vs MOAB and track-length conservation error.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import statistics
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import aethermc
import h5py
import numpy as np
import openmc

from bench_env import (
    find_aethermc_openmc,
    find_cross_sections,
    find_moab_openmc,
    find_xdg_openmc,
)


def build_annular_tet4_mesh(
    r_in: float = 4.0,
    r_out: float = 10.0,
    z_min: float = -8.0,
    z_max: float = 8.0,
    nr: int = 6,
    ntheta: int = 32,
    nz: int = 8,
) -> aethermc.TetMesh:
    """Build a conformal 100%-watertight non-convex annular Tet4 mesh."""
    verts = []
    vid = {}
    for ir in range(nr + 1):
        r = r_in + (r_out - r_in) * (ir / nr)
        for it in range(ntheta):
            th = 2.0 * math.pi * (it / ntheta)
            x = r * math.cos(th)
            y = r * math.sin(th)
            for iz in range(nz + 1):
                z = z_min + (z_max - z_min) * (iz / nz)
                vid[(ir, it, iz)] = len(verts)
                verts.append([x, y, z])
    verts_arr = np.asarray(verts, dtype=np.float64)

    # Uniform 6-tet cube split along main diagonal (000 -> 111) so all shared
    # faces on periodic theta & radial/axial interfaces are strictly conformal.
    tets = []
    kuhn_splits = [
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 1), (0, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 0, 0), (1, 1, 1)),
    ]
    for ir in range(nr):
        for it in range(ntheta):
            itn = (it + 1) % ntheta
            for iz in range(nz):
                corners = {
                    (0, 0, 0): vid[(ir, it, iz)],
                    (1, 0, 0): vid[(ir + 1, it, iz)],
                    (0, 1, 0): vid[(ir, itn, iz)],
                    (1, 1, 0): vid[(ir + 1, itn, iz)],
                    (0, 0, 1): vid[(ir, it, iz + 1)],
                    (1, 0, 1): vid[(ir + 1, it, iz + 1)],
                    (0, 1, 1): vid[(ir, itn, iz + 1)],
                    (1, 1, 1): vid[(ir + 1, itn, iz + 1)],
                }
                for a, b, c, d in kuhn_splits:
                    ia, ib, ic, id_ = corners[a], corners[b], corners[c], corners[d]
                    pa, pb, pc, pd = verts_arr[ia], verts_arr[ib], verts_arr[ic], verts_arr[id_]
                    vol6 = float(np.dot(pb - pa, np.cross(pc - pa, pd - pa)))
                    if vol6 < 0.0:
                        tets.append([ia, ic, ib, id_])
                    else:
                        tets.append([ia, ib, ic, id_])

    tets_arr = np.asarray(tets, dtype=np.int32)
    return aethermc.TetMesh.from_arrays(verts_arr, tets_arr)


def export_tet_case(
    workdir: Path,
    h5m_path: Path,
    geometry_kind: str,
    estimator: str,
    lib_mode: str,
    particles: int = 5000,
    batches: int = 10,
) -> int:
    workdir.mkdir(parents=True, exist_ok=True)

    uo2 = openmc.Material(name="uo2")
    uo2.set_density("g/cm3", 10.4)
    uo2.add_nuclide("U235", 0.05)
    uo2.add_nuclide("U238", 0.95)
    uo2.add_nuclide("O16", 2.0)

    helium = openmc.Material(name="helium")
    helium.set_density("g/cm3", 0.005)
    helium.add_nuclide("He4", 1.0)

    if geometry_kind == "box":
        mats = openmc.Materials([uo2])
        box = openmc.model.RectangularParallelepiped(
            -10.0, 10.0, -10.0, 10.0, -10.0, 10.0, boundary_type="vacuum"
        )
        cell = openmc.Cell(fill=uo2, region=-box)
        geom = openmc.Geometry([cell])
        src_space = openmc.stats.Box([-8.0, -8.0, -8.0], [8.0, 8.0, 8.0])
    else:
        mats = openmc.Materials([uo2, helium])
        cyl_in = openmc.ZCylinder(r=4.0)
        cyl_out = openmc.ZCylinder(r=10.0)
        z0 = openmc.ZPlane(z0=-8.0)
        z1 = openmc.ZPlane(z0=8.0)
        outer = openmc.model.RectangularParallelepiped(
            -12.0, 12.0, -12.0, 12.0, -10.0, 10.0, boundary_type="vacuum"
        )
        c_cav = openmc.Cell(fill=helium, region=-cyl_in & +z0 & -z1)
        c_ann = openmc.Cell(fill=uo2, region=+cyl_in & -cyl_out & +z0 & -z1)
        c_out = openmc.Cell(fill=helium, region=-outer & ~(-cyl_out & +z0 & -z1))
        geom = openmc.Geometry([c_cav, c_ann, c_out])
        src_space = openmc.stats.Box([-9.5, -9.5, -7.5], [9.5, 9.5, 7.5])

    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.batches = batches
    settings.particles = particles
    settings.seed = 12345
    settings.verbosity = 7
    settings.source = openmc.IndependentSource(
        space=src_space,
        energy=openmc.stats.Discrete([2.0e6], [1.0]),
    )

    mesh_lib = "aethermc" if lib_mode == "aethermc" else "moab"
    umesh = openmc.UnstructuredMesh(str(h5m_path), library=mesh_lib)
    umesh.output = False
    mf = openmc.MeshFilter(umesh)
    tally = openmc.Tally(name="tet_tally")
    tally.filters = [mf]
    tally.scores = ["flux", "fission"]
    tally.estimator = estimator
    tallies = openmc.Tallies([tally])

    mats.export_to_xml(str(workdir / "materials.xml"))
    geom.export_to_xml(str(workdir / "geometry.xml"))
    settings.export_to_xml(str(workdir / "settings.xml"))
    tallies.export_to_xml(str(workdir / "tallies.xml"))

    if lib_mode == "xdg":
        # Upstream OpenMC selects XDGMesh via attribute interface="xdg" on <mesh>
        tx = workdir / "tallies.xml"
        tree = ET.parse(tx)
        for el in tree.getroot().findall("mesh"):
            el.set("interface", "xdg")
        tree.write(tx)

    return tally.id


def run_case_once(
    binary: str, workdir: Path, n_threads: int, tally_id: int
) -> dict[str, Any]:
    env = os.environ.copy()
    env.pop("LD_PRELOAD", None)
    env["OMP_NUM_THREADS"] = str(n_threads)
    p = subprocess.run(
        [binary, "-s", str(n_threads), "."],
        cwd=str(workdir),
        env=env,
        capture_output=True,
        text=True,
    )
    out = p.stdout + "\n" + p.stderr
    if p.returncode != 0:
        raise RuntimeError(f"OpenMC failed ({binary}, rc={p.returncode}):\n{out}")

    rate = 0.0
    m = re.search(
        r"Calculation Rate \(active\)\s*=\s*([\d.eE+-]+)\s+particles/second",
        out,
        re.IGNORECASE,
    )
    if m:
        rate = float(m.group(1))
    init_s = 0.0
    mi = re.search(
        r"Total time for initialization\s*=\s*([\d.eE+-]+)\s+seconds", out
    )
    if mi:
        init_s = float(mi.group(1))
    mxs = re.search(r"Reading cross sections\s*=\s*([\d.eE+-]+)\s+seconds", out)
    if mxs and init_s > float(mxs.group(1)):
        init_s = max(0.0, init_s - float(mxs.group(1)))
    tr_s = 0.0
    mt = re.search(r"Time in transport only\s*=\s*([\d.eE+-]+)\s+seconds", out)
    if mt:
        tr_s = float(mt.group(1))
    lost = 0
    ml = re.search(r"(\d+)\s+lost particles", out)
    if ml:
        lost = int(ml.group(1))

    sp_path = sorted(workdir.glob("statepoint.*.h5"))[-1]
    with h5py.File(sp_path, "r") as f:
        n_real = float(f["n_realizations"][()])
        arr = f[f"tallies/tally {tally_id}/results"][()]
        # shape (n_tets, 1, 2_scores=flux,fission, 3) or (n_tets*2, 1, 3)
        raw = arr[..., 0].reshape(-1, 2) / n_real
        flux = raw[:, 0]
        fission = raw[:, 1]

    return {
        "rate_ps": rate,
        "init_s": init_s,
        "transport_s": tr_s,
        "lost": lost,
        "flux": flux,
        "fission": fission,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["aethermc", "all"], default="all")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument(
        "--json",
        type=Path,
        default=Path("suites/general_suite/results/tetmesh.json"),
    )
    ap.add_argument(
        "--cross-sections",
        type=str,
        default=None,
    )
    args = ap.parse_args()
    os.environ["OPENMC_CROSS_SECTIONS"] = args.cross_sections or find_cross_sections()

    aether_bin = find_aethermc_openmc()
    moab_bin = find_moab_openmc()
    xdg_bin = find_xdg_openmc()

    cases_spec = [
        ("box_6k", "Box 6,000 tets (10^3 x 6)", "box", (10, 10, 10), "tracklength"),
        ("box_24k", "Box 24,576 tets (16^3 x 6)", "box", (16, 16, 16), "tracklength"),
        ("box_83k_tl", "Box 82,944 tets (24^3 x 6)", "box", (24, 24, 24), "tracklength"),
        ("box_83k_col", "Box 82,944 tets (24^3 x 6)", "box", (24, 24, 24), "collision"),
        ("annulus_cavity_9k", "Hollow Annulus 9,216 tets", "annulus", (6, 32, 8), "tracklength"),
    ]

    results_cases = []
    with tempfile.TemporaryDirectory(prefix="aethermc_tet_bench_") as tmp_str:
        tmp = Path(tmp_str)
        for key, label, gkind, shape, est in cases_spec:
            h5m_path = tmp / f"{key}.h5m"
            if gkind == "box":
                tm = aethermc.TetMesh.from_box([-10.0, -10.0, -10.0], [10.0, 10.0, 10.0], shape=shape)
            else:
                tm = build_annular_tet4_mesh(nr=shape[0], ntheta=shape[1], nz=shape[2])
            tm.save_h5m(str(h5m_path))
            n_tets = tm.num_tets
            print(f"\n=== TetMesh: {label} [{est}, {n_tets} tets] ===", flush=True)

            engines = []
            if args.mode == "all":
                if Path(moab_bin).exists():
                    engines.append(("moab", "MOAB UnstructuredMesh", moab_bin, "moab"))
                if Path(xdg_bin).exists():
                    engines.append(("xdg", "XDG 0.14.1 XDGMesh (Embree 4)", xdg_bin, "xdg"))
            if Path(aether_bin).exists():
                engines.append(("aethermc", "AetherMesh (Zero-MOAB)", aether_bin, "aethermc"))

            ref_flux = None
            eng_out = []
            for eid, elabel, bin_path, lmode in engines:
                wdir = tmp / key / eid
                tid = export_tet_case(wdir, h5m_path, gkind, est, lmode)
                runs = [run_case_once(bin_path, wdir, args.threads, tid) for _ in range(args.repeats)]
                med_rate = statistics.median(r["rate_ps"] for r in runs)
                med_init = statistics.median(r["init_s"] for r in runs)
                med_tr = statistics.median(r["transport_s"] for r in runs)
                flux = runs[0]["flux"]
                total_flux = float(np.sum(flux))
                active_frac = float(np.mean(flux > 0))
                if ref_flux is None:
                    ref_flux = flux
                pearson = float(np.corrcoef(ref_flux, flux)[0, 1]) if len(flux) > 1 else 1.0
                rel_sum_err = abs(total_flux - float(np.sum(ref_flux))) / max(1e-30, float(np.sum(ref_flux)))
                print(
                    f"  {elabel:<30} | {med_rate:>8.0f} p/s | init={med_init:.2f}s"
                    f" | r={pearson:.6f} | sum_err={rel_sum_err:.2e} | active={active_frac*100:.1f}%",
                    flush=True,
                )
                eng_out.append(
                    {
                        "id": eid,
                        "label": elabel,
                        "rate_ps": round(med_rate, 2),
                        "init_s": round(med_init, 4),
                        "transport_s": round(med_tr, 4),
                        "pearson_r": round(pearson, 8),
                        "conservation_rel_err": rel_sum_err,
                        "total_flux": total_flux,
                        "active_tet_pct": round(active_frac * 100.0, 2),
                        "lost_particles": max(r["lost"] for r in runs),
                    }
                )

            results_cases.append(
                {
                    "key": key,
                    "label": label,
                    "geometry_kind": gkind,
                    "estimator": est,
                    "num_tets": n_tets,
                    "engines": eng_out,
                }
            )

    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(
        json.dumps(
            {
                "threads": args.threads,
                "repeats": args.repeats,
                "particles": 5000,
                "batches": 10,
                "cases": results_cases,
            },
            indent=2,
        )
        + "\n"
    )
    print(f"\nWrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
