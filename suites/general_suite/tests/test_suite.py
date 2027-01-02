"""
test_suite.py
Automated verification tests for suites/general_suite models, results, and docs.
Run after ./run.sh:
    pytest suites/general_suite/tests/test_suite.py
"""

from __future__ import annotations

import json
from pathlib import Path

import aethermc
import pytest


SUITE_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = SUITE_DIR.parents[1]
RESULTS_DIR = SUITE_DIR / "results"
MODELS_DIR = SUITE_DIR / "models" / "generated"
DOCS_DIR = REPO_ROOT / "docs"


@pytest.mark.parametrize(
    "rel_path",
    [
        "fission/pwr_assembly.h5m",
        "tokamak/tokamak_blanket.h5m",
        "fission/pebble_bed.h5m",
        "tokamak/stellarator_blanket.h5m",
    ],
)
def test_generated_models_valid(rel_path: str) -> None:
    p = MODELS_DIR / rel_path
    assert p.exists(), f"Missing generated model: {p}"
    _, _, _, vols, _ = aethermc.load_h5m_arrays(p)
    assert len(vols) >= 6
    for v in vols:
        if not v.is_graveyard and not v.is_implicit_complement:
            assert v.material.strip() != "", f"Volume {v.global_id} in {rel_path} lacks material"


def test_stellarator_pure_freeform() -> None:
    p = MODELS_DIR / "tokamak/stellarator_blanket.h5m"
    eng = aethermc.from_h5m(p, config=aethermc.Config(enable_analytic_surfaces=True))
    st = eng.stats()
    assert st.num_bvh_volumes == st.num_volumes - 1, (
        f"Expected all {st.num_volumes - 1} non-graveyard volumes to remain BVH8, got {st.num_bvh_volumes}"
    )


def test_raw_raytracing_results() -> None:
    p = RESULTS_DIR / "raw_raytracing.json"
    if not p.exists():
        pytest.skip("raw_raytracing.json not generated yet")
    data = json.loads(p.read_text())
    assert len(data["models"]) == 4
    for m in data["models"]:
        for e in m["engines"]:
            assert e["misses"] == 0, f"{m['key']} {e['id']} had {e['misses']} misses"
            if e["id"] == "aethermc_faceted":
                assert e["csdf_false_positives"] == 0
                assert e["torture_misses"] == 0
                if e["parity_checked"] > 0:
                    assert e["parity_mismatches"] == 0


def test_openmc_transport_results() -> None:
    p = RESULTS_DIR / "openmc_transport.json"
    if not p.exists():
        pytest.skip("openmc_transport.json not generated yet")
    data = json.loads(p.read_text())
    assert len(data["models"]) >= 4
    for m in data["models"]:
        for e in m["engines"]:
            assert e["lost_particles"] == 0, f"{m['key']} {e['id']} lost particles"
            assert e["active_rate_ps"] > 0


def test_tetmesh_results() -> None:
    p = RESULTS_DIR / "tetmesh.json"
    if not p.exists():
        pytest.skip("tetmesh.json not generated yet")
    data = json.loads(p.read_text())
    assert any(c["key"] == "annulus_cavity_9k" for c in data["cases"])
    for c in data["cases"]:
        for e in c["engines"]:
            assert e["lost_particles"] == 0
            assert e["pearson_r"] >= 0.9999
            assert e["conservation_rel_err"] < 1e-4


def test_verification_results() -> None:
    p = RESULTS_DIR / "verification.json"
    if not p.exists():
        pytest.skip("verification.json not generated yet")
    data = json.loads(p.read_text())
    for item in data["polygon_safety"]:
        assert item["passed"] is True
        assert item["has_analytic"] is False
        assert item["rel_vol_err"] < 1e-6
    for t in data["cpp_unit_tests"]:
        if t.get("available"):
            assert t["passed"] is True


def test_docs_and_charts_present() -> None:
    assert (DOCS_DIR / "results" / "latest_benchmarks.json").exists()
    assert (DOCS_DIR / "benchmarks.md").exists()
    for stem in ("cad_raytracing_comparison", "openmc_transport_comparison", "aethermesh_tet_comparison"):
        assert (DOCS_DIR / "assets" / f"{stem}.png").stat().st_size > 10000
        assert (DOCS_DIR / "assets" / f"{stem}.svg").stat().st_size > 1000
