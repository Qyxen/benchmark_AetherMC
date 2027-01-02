"""
bench_env.py
Portable environment and dependency discovery for suites/general_suite.
No machine-specific paths are hardcoded; resolution prefers explicit
environment variables, then active Conda/sibling/local build paths.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path


SUITE_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = SUITE_DIR.parents[1]
DEPS_DIR = SUITE_DIR / "build" / "deps"


def conda_base() -> Path | None:
    conda_exe = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if conda_exe:
        try:
            out = subprocess.check_output(
                [conda_exe, "info", "--base"], text=True, stderr=subprocess.DEVNULL
            ).strip()
            if out:
                return Path(out)
        except Exception:
            pass
    # Fallback relative to current interpreter if inside a conda env
    py = Path(sys.executable).resolve()
    if py.parent.name == "bin":
        prefix = py.parent.parent
        if prefix.parent.name == "envs":
            return prefix.parent.parent
        return prefix
    return None


def _first_existing(candidates: list[Path | str | None], is_dir: bool = False) -> Path | None:
    for item in candidates:
        if not item:
            continue
        p = Path(item).expanduser()
        if is_dir and p.is_dir():
            return p
        if not is_dir and p.is_file():
            return p
    return None


def find_aethermc_src() -> Path | None:
    pkg_parent = None
    try:
        import aethermc

        pkg_parent = Path(aethermc.__file__).resolve().parents[2]
    except Exception:
        pass
    return _first_existing(
        [
            os.environ.get("AETHERMC_SRC"),
            REPO_ROOT.parent / "AetherMC",
            DEPS_DIR / "AetherMC",
            pkg_parent,
        ],
        is_dir=True,
    )


def find_aethermc_build() -> Path | None:
    src = find_aethermc_src()
    return _first_existing(
        [
            os.environ.get("AETHERMC_BUILD"),
            (src / "build") if src else None,
        ],
        is_dir=True,
    )


def find_aethermc_openmc() -> str:
    cb = conda_base()
    bld = find_aethermc_build()
    found = _first_existing(
        [
            os.environ.get("AETHERMC_OPENMC"),
            (bld / "openmc" / "bin" / "openmc") if bld else None,
            (cb / "envs" / "aethermc-dev" / "bin" / "openmc") if cb else None,
            Path(sys.executable).resolve().parent / "openmc",
            shutil.which("openmc"),
        ]
    )
    return str(found) if found else "openmc"


def find_moab_openmc() -> str:
    cb = conda_base()
    found = _first_existing(
        [
            os.environ.get("MOAB_OPENMC"),
            (cb / "envs" / "openmc-dev" / "bin" / "openmc") if cb else None,
            shutil.which("openmc"),
        ]
    )
    return str(found) if found else "openmc"


def find_xdg_openmc() -> str:
    found = _first_existing(
        [
            os.environ.get("XDG_OPENMC"),
            SUITE_DIR / "build" / "openmc_xdg" / "bin" / "openmc",
            DEPS_DIR / "openmc_xdg" / "bin" / "openmc",
        ]
    )
    return str(found) if found else ""


def find_dd_preload() -> str:
    if os.environ.get("DD_PRELOAD"):
        return os.environ["DD_PRELOAD"]

    roots = [DEPS_DIR, REPO_ROOT.parent / "bench_deps"]
    for r in roots:
        embree_candidates = [
            r / "embree" / "usr" / "lib" / "x86_64-linux-gnu" / "libembree4.so.4",
            r / "embree" / "lib" / "libembree4.so.4",
            r / "embree" / "lib64" / "libembree4.so.4",
        ]
        dd_lib = r / "install" / "lib" / "libdd.so"
        dagmc_lib = r / "install" / "lib" / "libdagmc.so"
        embree_lib = _first_existing(embree_candidates)
        if embree_lib and dd_lib.is_file() and dagmc_lib.is_file():
            return f"{embree_lib}:{dd_lib}:{dagmc_lib}"
    return ""


def find_cross_sections() -> str:
    env_xs = os.environ.get("OPENMC_CROSS_SECTIONS")
    if env_xs and Path(env_xs).expanduser().is_file():
        return str(Path(env_xs).expanduser())

    home = Path.home()
    candidates = [
        home / "openmc_data" / "endfb-viii.0-hdf5" / "cross_sections.xml",
        home / "openmc_data" / "endfb-vii.1-hdf5" / "cross_sections.xml",
    ]
    for root in [home / "openmc_data", Path("/opt/openmc_data"), Path("/usr/local/share/openmc_data")]:
        if root.is_dir():
            candidates.extend(sorted(root.glob("*/cross_sections.xml")))
    found = _first_existing(candidates)
    if found:
        return str(found)
    raise FileNotFoundError(
        "Could not locate OpenMC cross_sections.xml; set OPENMC_CROSS_SECTIONS."
    )


def find_refl_h5m() -> Path | None:
    src = find_aethermc_src()
    return _first_existing(
        [
            os.environ.get("OPENMC_REFL_H5M"),
            (src / "contrib" / "openmc" / "tests" / "regression_tests" / "dagmc" / "refl" / "dagmc.h5m")
            if src
            else None,
            (src / "build" / "openmc_src" / "tests" / "regression_tests" / "dagmc" / "refl" / "dagmc.h5m")
            if src
            else None,
        ]
    )
