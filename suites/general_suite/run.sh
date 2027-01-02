#!/usr/bin/env bash
# ==============================================================================
# run.sh
# Portable End-to-End Benchmark Runner for AetherMC & AetherMesh
#
# Usage:
#   ./run.sh [--mode all|aethermc] [--skip-setup] [--rays 200000]
#            [--repeats 3] [--threads 16]
# ==============================================================================
set -euo pipefail

SUITE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SUITE_DIR/../.." && pwd)"
DEPS_DIR="${BENCH_DEPS_DIR:-$SUITE_DIR/build/deps}"

MODE="all"
SKIP_SETUP=0
RAYS=200000
REPEATS=3
THREADS=16

while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode) MODE="$2"; shift 2 ;;
    --skip-setup) SKIP_SETUP=1; shift ;;
    --rays) RAYS="$2"; shift 2 ;;
    --repeats) REPEATS="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,12p' "$0"
      exit 0
      ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [[ "$MODE" != "all" && "$MODE" != "aethermc" ]]; then
  echo "ERROR: --mode must be 'all' or 'aethermc' (got '$MODE')" >&2
  exit 1
fi

if [[ "$MODE" == "all" && "$SKIP_SETUP" -eq 0 ]]; then
  "$SUITE_DIR/setup_baselines.sh"
fi

CONDA_BASE=""
if command -v conda >/dev/null 2>&1; then
  CONDA_BASE="$(conda info --base 2>/dev/null || true)"
fi

first_dir() {
  for d in "$@"; do
    if [ -n "$d" ] && [ -d "$d" ]; then echo "$d"; return 0; fi
  done
  return 1
}

first_file() {
  for f in "$@"; do
    if [ -n "$f" ] && [ -e "$f" ]; then echo "$f"; return 0; fi
  done
  return 1
}

AETHERMC_PY="${AETHERMC_PY:-}"
if [ -z "$AETHERMC_PY" ]; then
  AETHERMC_PY="$(first_file \
    "${CONDA_PREFIX:+$CONDA_PREFIX/bin/python}" \
    "${CONDA_BASE:+$CONDA_BASE/envs/aethermc-dev/bin/python}" \
    "$(command -v python3 || true)" || true)"
fi
if [ -z "$AETHERMC_PY" ]; then
  echo "ERROR: Could not find Python executable with aethermc installed." >&2
  exit 1
fi

AETHERMC_SRC="${AETHERMC_SRC:-}"
if [ -z "$AETHERMC_SRC" ]; then
  AETHERMC_SRC="$(first_dir \
    "$(cd "$REPO_ROOT/.." && pwd)/AetherMC" \
    "$DEPS_DIR/AetherMC" || true)"
fi
if [ -z "$AETHERMC_SRC" ]; then
  echo "ERROR: Set AETHERMC_SRC to your AetherMC repository root." >&2
  exit 1
fi

AETHERMC_BUILD="${AETHERMC_BUILD:-$AETHERMC_SRC/build}"
export AETHERMC_SRC AETHERMC_BUILD
export AETHERMC_OPENMC="${AETHERMC_OPENMC:-$AETHERMC_BUILD/openmc/bin/openmc}"

if [ -z "${OPENMC_CROSS_SECTIONS:-}" ]; then
  XS_FOUND="$(first_file \
    "$HOME/openmc_data/endfb-viii.0-hdf5/cross_sections.xml" \
    "$HOME/openmc_data/endfb-vii.1-hdf5/cross_sections.xml" || true)"
  if [ -n "$XS_FOUND" ]; then
    export OPENMC_CROSS_SECTIONS="$XS_FOUND"
  fi
fi

MOAB_ROOT="${MOAB_ROOT:-$(first_dir \
  "${CONDA_BASE:+$CONDA_BASE/envs/openmc-dev}" \
  "${CONDA_PREFIX:-}" || true)}"
DD_ROOT="${DD_ROOT:-$(first_dir \
  "$DEPS_DIR/install" \
  "$(cd "$REPO_ROOT/.." && pwd)/bench_deps/install" || true)}"
EMBREE_ROOT="${EMBREE_ROOT:-$(first_dir \
  "$DEPS_DIR/embree/usr" \
  "$DEPS_DIR/embree" \
  "$(cd "$REPO_ROOT/.." && pwd)/bench_deps/embree/usr" \
  "$(cd "$REPO_ROOT/.." && pwd)/bench_deps/embree" || true)}"
EMBREE_LIB_DIR="${EMBREE_LIB_DIR:-$(first_dir \
  "${EMBREE_ROOT:+$EMBREE_ROOT/lib/x86_64-linux-gnu}" \
  "${EMBREE_ROOT:+$EMBREE_ROOT/lib64}" \
  "${EMBREE_ROOT:+$EMBREE_ROOT/lib}" || true)}"
XDG_ROOT="${XDG_ROOT:-$(first_dir \
  "$DEPS_DIR/xdg_install" \
  "$(cd "$REPO_ROOT/.." && pwd)/xdg/install" || true)}"
EIGEN_INC="${EIGEN_INC:-$(first_dir \
  /usr/include/eigen3 \
  "${MOAB_ROOT:+$MOAB_ROOT/include/eigen3}" \
  "${MOAB_ROOT:+$MOAB_ROOT/include}" || true)}"

export MOAB_OPENMC="${MOAB_OPENMC:-${MOAB_ROOT:+$MOAB_ROOT/bin/openmc}}"
export XDG_OPENMC="${XDG_OPENMC:-$(first_file \
  "$SUITE_DIR/build/openmc_xdg/bin/openmc" \
  "$DEPS_DIR/openmc_xdg/bin/openmc" || true)}"

mkdir -p "$SUITE_DIR/build" "$SUITE_DIR/results" "$SUITE_DIR/models/generated"

# 1. Generate watertight conformal CAD .h5m models (if MOAB is present)
if [ -n "$MOAB_ROOT" ] && [ -f "$MOAB_ROOT/lib/libMOAB.so" ]; then
  echo "[1/6] Compiling and running generate_models..."
  g++ -O2 -std=c++17 \
    -I"$MOAB_ROOT/include" \
    "$SUITE_DIR/models/generate_models.cpp" \
    -L"$MOAB_ROOT/lib" -Wl,-rpath,"$MOAB_ROOT/lib" -lMOAB \
    -o "$SUITE_DIR/build/generate_models"
  "$SUITE_DIR/build/generate_models" "$SUITE_DIR/models/generated"
fi

# 2. Compile bench_raytracing (all 4 engines or AetherMC-only)
echo "[2/6] Compiling unified ray-tracing benchmark (mode=$MODE)..."
CXX_FLAGS=(-O3 -march=native -std=c++17 -fopenmp -I"$AETHERMC_SRC/include")
LD_FLAGS=(-L"$AETHERMC_BUILD/aethermc" -Wl,-rpath,"$AETHERMC_BUILD/aethermc")
LIBS=(-laethermc)

if [[ "$MODE" == "all" ]]; then
  CXX_FLAGS+=(
    -DBENCH_WITH_MOAB -DBENCH_WITH_DD -DBENCH_WITH_XDG
    -DEMBREE4 -DXDG_EMBREE4 -DXDG_ENABLE_EMBREE -DXDG_ENABLE_MOAB
    -I"$XDG_ROOT/include" -I"$DD_ROOT/include" -I"$EMBREE_ROOT/include"
    -I"$MOAB_ROOT/include" -I"$EIGEN_INC"
  )
  LD_FLAGS+=(
    -L"$XDG_ROOT/lib" -L"$DD_ROOT/lib"
    -L"$EMBREE_LIB_DIR" -L"$MOAB_ROOT/lib"
    -Wl,-rpath,"$XDG_ROOT/lib" -Wl,-rpath,"$DD_ROOT/lib"
    -Wl,-rpath,"$EMBREE_LIB_DIR" -Wl,-rpath,"$MOAB_ROOT/lib"
  )
  LIBS=(-laethermc -lxdg -ldd -lMOAB -lembree4)
fi

g++ "${CXX_FLAGS[@]}" \
  "$SUITE_DIR/src/bench_raytracing.cpp" \
  "${LD_FLAGS[@]}" "${LIBS[@]}" \
  -o "$SUITE_DIR/build/bench_raytracing"

echo "[3/6] Running raw ray-tracing, RSS & parity benchmark..."
OMP_PROC_BIND=close "$SUITE_DIR/build/bench_raytracing" \
  --rays "$RAYS" --repeats "$REPEATS" --threads "$THREADS" \
  --models-dir "$SUITE_DIR/models/generated" \
  --json "$SUITE_DIR/results/raw_raytracing.json"

echo "[4/6] Running OpenMC ENDF/B-VIII.0 transport benchmark..."
OMP_PROC_BIND=close "$AETHERMC_PY" -u "$SUITE_DIR/src/bench_openmc.py" \
  --mode "$MODE" --repeats "$REPEATS" --threads "$THREADS" \
  --models-dir "$SUITE_DIR/models/generated" \
  --json "$SUITE_DIR/results/openmc_transport.json"

echo "[5/6] Running unstructured TetMesh & geometry verification benchmarks..."
OMP_PROC_BIND=close "$AETHERMC_PY" -u "$SUITE_DIR/src/bench_tetmesh.py" \
  --mode "$MODE" --repeats "$REPEATS" --threads "$THREADS" \
  --json "$SUITE_DIR/results/tetmesh.json"

OMP_PROC_BIND=close "$AETHERMC_PY" -u "$SUITE_DIR/src/bench_verification.py" \
  --threads "$THREADS" \
  --aethermc-build "$AETHERMC_BUILD" \
  --json "$SUITE_DIR/results/verification.json"

echo "[6/6] Generating charts, latest_benchmarks.json, and docs..."
"$AETHERMC_PY" "$SUITE_DIR/src/report.py" \
  --results-dir "$SUITE_DIR/results" \
  --docs-dir "$REPO_ROOT/docs"

echo "Benchmark suite completed successfully."
