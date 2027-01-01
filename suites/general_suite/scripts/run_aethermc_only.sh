#!/usr/bin/env bash
# =============================================================================
# AetherMC + AetherMesh Standalone Benchmark Runner (Zero-MOAB, Single Conda Env)
# =============================================================================
# Sets up a single clean Conda environment (zero MOAB, zero DAGMC, zero Embree,
# zero XDG, zero libMesh), installs AetherMC, builds zero-MOAB OpenMC, and runs
# all AetherMC & AetherMesh benchmarks.
#
# Requirements:
#   - conda / miniconda / anaconda / miniforge installed
#   - C++17 compiler (g++ >= 9 or clang++ >= 11)
#   - OpenMC ENDF/B-VIII.0 cross_sections.xml (set OPENMC_CROSS_SECTIONS or --xs)
#
# Usage:
#   OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \
#     ./scripts/run_aethermc_only.sh
#
#   ./scripts/run_aethermc_only.sh --xs /path/to/cross_sections.xml --threads 16
#   ./scripts/run_aethermc_only.sh --skip-setup --threads 16
# =============================================================================
set -euo pipefail

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

ENV_NAME="aethermc"
JOBS="$(nproc 2>/dev/null || echo 4)"
THREADS="${JOBS}"
XS_XML="${OPENMC_CROSS_SECTIONS:-}"
SKIP_SETUP=0

usage() {
  cat <<EOF
Usage: $0 [OPTIONS]

Options:
  --env-name NAME      Conda environment name to create/use (default: aethermc)
  --aethermc-root DIR  AetherMC source repository (default: sibling AetherMC directory)
  --xs PATH            Path to OpenMC cross_sections.xml (default: \$OPENMC_CROSS_SECTIONS)
  --jobs N             Parallel build jobs (default: nproc = ${JOBS})
  --threads N          OpenMP threads for transport benchmarks (default: ${THREADS})
  --models-dir DIR     Root for reactor .h5m models (default: models/generated)
  --skip-setup         Skip Conda env creation and OpenMC build (reuse existing)
  -h, --help           Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --env-name)   ENV_NAME="$2"; shift 2 ;;
    --aethermc-root) AETHERMC_ROOT="$2"; shift 2 ;;
    --xs)         XS_XML="$2"; shift 2 ;;
    --jobs|-j)    JOBS="$2"; shift 2 ;;
    --threads|-s) THREADS="$2"; shift 2 ;;
    --models-dir) MODELS_DIR="$2"; shift 2 ;;
    --skip-setup) SKIP_SETUP=1; shift ;;
    -h|--help)    usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
  esac
done
resolve_benchmark_paths
export AETHERMC_ROOT

# -----------------------------------------------------------------------------
# 1. Locate Conda / Miniconda / Anaconda
# -----------------------------------------------------------------------------
find_conda_sh() {
  if command -v conda >/dev/null 2>&1; then
    local base
    base="$(conda info --base)"
    if [[ -f "${base}/etc/profile.d/conda.sh" ]]; then
      echo "${base}/etc/profile.d/conda.sh"
      return 0
    fi
  fi
  for cand in \
    "${HOME}/miniconda3" \
    "${HOME}/anaconda3" \
    "${HOME}/miniforge3" \
    "${HOME}/mambaforge" \
    "/opt/conda"; do
    if [[ -f "${cand}/etc/profile.d/conda.sh" ]]; then
      echo "${cand}/etc/profile.d/conda.sh"
      return 0
    fi
  done
  return 1
}

CONDA_SH="$(find_conda_sh || true)"
if [[ -z "${CONDA_SH}" ]]; then
  echo "ERROR: Conda (Miniconda, Anaconda, or Miniforge) was not found." >&2
  echo "Install Miniconda/Miniforge first and ensure 'conda' is on PATH." >&2
  exit 1
fi
# shellcheck disable=SC1090
source "${CONDA_SH}"

if [[ -z "${XS_XML}" || ! -f "${XS_XML}" ]]; then
  echo "ERROR: OpenMC nuclear data cross_sections.xml not found." >&2
  echo "Download ENDF/B-VIII.0 from https://openmc.org/official-data-libraries/" >&2
  echo "and run with: OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml $0" >&2
  exit 1
fi
export OPENMC_CROSS_SECTIONS="$(cd "$(dirname "${XS_XML}")" && pwd)/$(basename "${XS_XML}")"
export OMP_NUM_THREADS="${THREADS}"

cd "${AETHERMC_ROOT}"

# -----------------------------------------------------------------------------
# 2. Create/activate single zero-MOAB Conda environment & build AetherMC + OpenMC
# -----------------------------------------------------------------------------
if [[ "${SKIP_SETUP}" -eq 0 ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
    echo "==> [1/4] Creating clean zero-MOAB Conda environment '${ENV_NAME}' ..."
    conda create -y -n "${ENV_NAME}" -c conda-forge \
      python=3.12 numpy h5py scipy matplotlib \
      cmake hdf5 fmt pugixml libpng zlib
  else
    echo "==> [1/4] Reusing existing Conda environment '${ENV_NAME}' ..."
  fi
fi

conda activate "${ENV_NAME}"

if [[ "${SKIP_SETUP}" -eq 0 ]]; then
  echo "==> [2/4] Initializing OpenMC submodule (if needed) ..."
  if [[ ! -f "${AETHERMC_ROOT}/contrib/openmc/CMakeLists.txt" ]]; then
    git submodule update --init --recursive contrib/openmc
  fi

  echo "==> [3/4] Installing aethermc Python package & building zero-MOAB OpenMC ..."
  pip install --no-build-isolation --no-deps -e .
  ./scripts/build_openmc.sh --install-python --jobs "${JOBS}"
fi

OPENMC_BIN="${AETHERMC_ROOT}/build/openmc/bin/openmc"
if [[ ! -x "${OPENMC_BIN}" ]]; then
  echo "ERROR: Zero-MOAB OpenMC binary not found at ${OPENMC_BIN}" >&2
  exit 1
fi

echo ""
echo "==> [4/4] Running AetherMC & AetherMesh Benchmarks (threads=${THREADS}) ..."
"${OPENMC_BIN}" --version | grep -E "OpenMC version|DAGMC|AetherMC|XDG|libMesh" || true

# -----------------------------------------------------------------------------
# Section 3: Pure .stl -> .amc vs. Analytic CSG + Reflective + Integration Suite
# -----------------------------------------------------------------------------
echo ""
echo "========================================================================"
echo "  SECTION 3: Pure .stl -> .amc vs. Analytic CSG & Integration Tests"
echo "========================================================================"
python "${SUITE_ROOT}/scripts/run_openmc_integration.py" \
  --openmc-bin "${OPENMC_BIN}" \
  --models-dir "${MODELS_DIR}" \
  --threads "${THREADS}"

# -----------------------------------------------------------------------------
# Section 4: Unstructured Tetrahedral Mesh Tallies (6k / 24.5k / 82.9k tets)
# -----------------------------------------------------------------------------
echo ""
echo "========================================================================"
echo "  SECTION 4: AetherMesh Unstructured Tet Tally Benchmark (Zero-MOAB)"
echo "========================================================================"
python "${SUITE_ROOT}/benchmarks/tetmesh/run_tetmesh_benchmarks.py" \
  --openmc-aether "${OPENMC_BIN}" \
  --xs "${OPENMC_CROSS_SECTIONS}" \
  --threads "${THREADS}"

# -----------------------------------------------------------------------------
# Sections 1 & 2 (Optional if generated reactor models already exist)
# -----------------------------------------------------------------------------
if [[ -f "${MODELS_DIR}/fission/pwr_assembly.h5m" && \
      -f "${MODELS_DIR}/tokamak/tokamak_blanket.h5m" && \
      -f "${MODELS_DIR}/fission/pebble_bed.h5m" ]]; then
  echo ""
  echo "========================================================================"
  echo "  SECTION 1: Raw CAD Ray-Tracing Speed, Memory & Watertightness"
  echo "========================================================================"
  mkdir -p "${SUITE_BUILD_DIR}"
  g++ -O3 -std=c++17 -march=native -fopenmp -I"${AETHERMC_ROOT}/include" \
    "${SUITE_ROOT}/benchmarks/ray_tracing/run_raw_raytracing.cpp" \
    -L"${AETHERMC_ROOT}/build" -laethermc \
    -Wl,--allow-shlib-undefined \
    -Wl,-rpath,"${AETHERMC_ROOT}/build" \
    -o "${SUITE_BUILD_DIR}/run_raw_raytracing"

  python "${SUITE_ROOT}/scripts/run_raw_raytracing.py" \
    --binary "${SUITE_BUILD_DIR}/run_raw_raytracing" \
    --models-dir "${MODELS_DIR}" \
    --threads "${THREADS}"

  echo ""
  echo "========================================================================"
  echo "  SECTION 2: Full 3-Reactor ENDF/B-VIII.0 OpenMC Transport"
  echo "========================================================================"
  python "${SUITE_ROOT}/benchmarks/transport/run_openmc_benchmarks.py" \
    --openmc-aether "${OPENMC_BIN}" \
    --models-dir "${MODELS_DIR}" \
    --threads "${THREADS}"
else
  echo ""
  echo "NOTE: Reactor .h5m models not found in '${MODELS_DIR}'."
  echo "      Sections 3 & 4 completed with zero MOAB."
  echo "      To also generate reactor models and run Sections 1 & 2 (plus MOAB/DD/XDG baselines),"
  echo "      run: ${SUITE_ROOT}/scripts/run_all_baselines.sh --xs \"${OPENMC_CROSS_SECTIONS}\""
fi

echo ""
echo "AetherMC + AetherMesh standalone benchmarks complete!"
