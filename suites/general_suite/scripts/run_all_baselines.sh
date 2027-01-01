#!/usr/bin/env bash
# =============================================================================
# Full 4-Way Benchmark Runner: AetherMC vs. MOAB DAGMC vs. Double-Down vs. XDG
# =============================================================================
# End-to-end reproducible runner for ALL tables in docs/benchmarks.md (Sections 1-4):
#   1. Creates a clean zero-MOAB Conda env ('aethermc') and builds AetherMC + OpenMC.
#   2. Creates an isolated baseline Conda env ('openmc-baselines') with MOAB,
#      DAGMC, Embree 4, Eigen, and stock MOAB OpenMC from conda-forge.
#   3. Builds Double-Down + DAGMC (Embree 4) + OpenMC-DD and XDG (Embree 4) +
#      OpenMC-XDG out-of-source inside build/baselines/ (gitignored).
#   4. Generates reactor .h5m models under models/generated/{fission,tokamak}/.
#   5. Runs Sections 1, 2, 3, and 4 comparing all engines side-by-side.
#
# Requirements:
#   - conda / miniconda / anaconda / miniforge installed
#   - git, C++17 compiler (g++ >= 9), internet access (first run only)
#   - OpenMC ENDF/B-VIII.0 cross_sections.xml (set OPENMC_CROSS_SECTIONS or --xs)
#
# Usage:
#   OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml \
#     ./scripts/run_all_baselines.sh
#
#   ./scripts/run_all_baselines.sh --xs /path/to/cross_sections.xml --threads 16
#   ./scripts/run_all_baselines.sh --skip-setup --threads 16
# =============================================================================
set -euo pipefail

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/common.sh"

AETHER_ENV="aethermc"
BASELINE_ENV="openmc-baselines"
JOBS="$(nproc 2>/dev/null || echo 4)"
THREADS="${JOBS}"
XS_XML="${OPENMC_CROSS_SECTIONS:-}"
BASE_DIR="${SUITE_BUILD_DIR}/baselines"
SKIP_SETUP=0

usage() {
  cat <<EOF
Usage: $0 [OPTIONS]

Options:
  --aether-env NAME    Zero-MOAB Conda env for AetherMC (default: aethermc)
  --baseline-env NAME  Isolated Conda env for MOAB/Embree/XDG baselines (default: openmc-baselines)
  --aethermc-root DIR  AetherMC source repository (default: sibling AetherMC directory)
  --xs PATH            Path to OpenMC cross_sections.xml (default: \$OPENMC_CROSS_SECTIONS)
  --jobs N             Parallel build jobs (default: nproc = ${JOBS})
  --threads N          OpenMP threads for benchmarks (default: ${THREADS})
  --models-dir DIR     Root for generated reactor .h5m models (default: models/generated)
  --skip-setup         Skip env creation and C++ baseline builds (reuse existing build/baselines)
  -h, --help           Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --aether-env)   AETHER_ENV="$2"; shift 2 ;;
    --baseline-env) BASELINE_ENV="$2"; shift 2 ;;
    --aethermc-root) AETHERMC_ROOT="$2"; shift 2 ;;
    --xs)           XS_XML="$2"; shift 2 ;;
    --jobs|-j)      JOBS="$2"; shift 2 ;;
    --threads|-s)   THREADS="$2"; shift 2 ;;
    --models-dir)   MODELS_DIR="$2"; shift 2 ;;
    --skip-setup)   SKIP_SETUP=1; shift ;;
    -h|--help)      usage; exit 0 ;;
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
# 2. Setup Zero-MOAB AetherMC Environment & Build OpenMC + AetherMC
# -----------------------------------------------------------------------------
if [[ "${SKIP_SETUP}" -eq 0 ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "${AETHER_ENV}"; then
    echo "==> [1/7] Creating zero-MOAB Conda env '${AETHER_ENV}' ..."
    conda create -y -n "${AETHER_ENV}" -c conda-forge \
      python=3.12 numpy h5py scipy matplotlib \
      cmake hdf5 fmt pugixml libpng zlib
  fi

  conda activate "${AETHER_ENV}"
  if [[ ! -f "${AETHERMC_ROOT}/contrib/openmc/CMakeLists.txt" ]]; then
    git submodule update --init --recursive contrib/openmc
  fi

  echo "==> [2/7] Installing aethermc & building zero-MOAB OpenMC ..."
  pip install --no-build-isolation --no-deps -e .
  ./scripts/build_openmc.sh --install-python --jobs "${JOBS}"
  conda deactivate
fi

# -----------------------------------------------------------------------------
# 3. Setup Isolated Baseline Environment (MOAB + DAGMC + Embree 4 + OpenMC-MOAB)
# -----------------------------------------------------------------------------
if [[ "${SKIP_SETUP}" -eq 0 ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "${BASELINE_ENV}"; then
    echo "==> [3/7] Creating baseline Conda env '${BASELINE_ENV}' (MOAB, DAGMC, Embree 4, OpenMC) ..."
    conda create -y -n "${BASELINE_ENV}" -c conda-forge \
      python=3.12 openmc dagmc moab embree eigen \
      cmake git fmt pugixml hdf5 libpng zlib cxx-compiler c-compiler
  fi
fi

conda activate "${BASELINE_ENV}"
BASE_PREFIX="${CONDA_PREFIX}"
OPENMC_MOAB_BIN="${OPENMC_MOAB_BIN:-${BASE_PREFIX}/bin/openmc}"
EIGEN_INC="${BASE_PREFIX}/include/eigen3"
if [[ ! -d "${EIGEN_INC}/Eigen" && -d "/usr/include/eigen3/Eigen" ]]; then
  EIGEN_INC="/usr/include/eigen3"
fi

# -----------------------------------------------------------------------------
# 4. Build Double-Down + DAGMC-DD + XDG + OpenMC-DD + OpenMC-XDG (in build/baselines/)
# -----------------------------------------------------------------------------
DD_INSTALL="${DD_INSTALL:-${BASE_DIR}/install_dd}"
XDG_INSTALL="${XDG_INSTALL:-${BASE_DIR}/install_xdg}"
OPENMC_DD_BUILD="${OPENMC_DD_BUILD:-${BASE_DIR}/openmc_dd}"
OPENMC_XDG_BUILD="${OPENMC_XDG_BUILD:-${BASE_DIR}/openmc_xdg}"

if [[ "${SKIP_SETUP}" -eq 0 ]]; then
  mkdir -p "${BASE_DIR}/src"

  echo "==> [4/7] Building Double-Down + DAGMC (Embree 4) ..."
  if [[ ! -d "${BASE_DIR}/src/double-down" ]]; then
    git clone --depth 1 https://github.com/pshriwise/double-down.git "${BASE_DIR}/src/double-down"
  fi
  cmake -S "${BASE_DIR}/src/double-down" -B "${BASE_DIR}/build_dd" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${DD_INSTALL}" \
    -DCMAKE_PREFIX_PATH="${BASE_PREFIX}" \
    -DMOAB_DIR="${BASE_PREFIX}/lib/cmake/MOAB" \
    -DCMAKE_CXX_FLAGS="-I${EIGEN_INC}"
  cmake --build "${BASE_DIR}/build_dd" -j "${JOBS}"
  cmake --install "${BASE_DIR}/build_dd"

  if [[ ! -d "${BASE_DIR}/src/DAGMC" ]]; then
    git clone --depth 1 https://github.com/svalinn/DAGMC.git "${BASE_DIR}/src/DAGMC"
  fi
  cmake -S "${BASE_DIR}/src/DAGMC" -B "${BASE_DIR}/build_dagmc_dd" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${DD_INSTALL}" \
    -DCMAKE_PREFIX_PATH="${DD_INSTALL};${BASE_PREFIX}" \
    -DMOAB_DIR="${BASE_PREFIX}/lib/cmake/MOAB" \
    -DDOUBLE_DOWN=ON \
    -DDOUBLE_DOWN_DIR="${DD_INSTALL}" \
    -DBUILD_TALLY=OFF -DBUILD_TESTS=OFF -DBUILD_STATIC_LIBS=OFF \
    -DCMAKE_CXX_FLAGS="-I${EIGEN_INC}"
  cmake --build "${BASE_DIR}/build_dagmc_dd" -j "${JOBS}"
  cmake --install "${BASE_DIR}/build_dagmc_dd"

  echo "==> [5/7] Building XDG (MOAB + Embree 4) ..."
  if [[ ! -d "${BASE_DIR}/src/xdg" ]]; then
    git clone --depth 1 https://github.com/xdg-org/xdg.git "${BASE_DIR}/src/xdg"
  fi
  cmake -S "${BASE_DIR}/src/xdg" -B "${BASE_DIR}/build_xdg" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${XDG_INSTALL}" \
    -DCMAKE_PREFIX_PATH="${BASE_PREFIX}" \
    -DMOAB_DIR="${BASE_PREFIX}/lib/cmake/MOAB" \
    -DXDG_ENABLE_MOAB=ON -DXDG_ENABLE_EMBREE=ON \
    -DXDG_ENABLE_LIBMESH=OFF -DXDG_ENABLE_GPRT=OFF -DXDG_ENABLE_CUBQL=OFF \
    -DXDG_BUILD_TESTS=OFF -DXDG_BUILD_TOOLS=OFF -DXDG_BUILD_EXAMPLES=OFF \
    -DCMAKE_CXX_FLAGS="-I${EIGEN_INC}"
  cmake --build "${BASE_DIR}/build_xdg" -j "${JOBS}"
  cmake --install "${BASE_DIR}/build_xdg"

  echo "==> [6/7] Building OpenMC-DD and OpenMC-XDG (from staged clean source) ..."
  OPENMC_STAGED="${BASE_DIR}/openmc_clean_src"
  if [[ ! -d "${OPENMC_STAGED}" ]]; then
    cp -a "${AETHERMC_ROOT}/contrib/openmc" "${OPENMC_STAGED}"
  fi

  cmake -S "${OPENMC_STAGED}" -B "${OPENMC_DD_BUILD}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS="-I${EIGEN_INC}" \
    -DOPENMC_USE_DAGMC=ON -DOPENMC_USE_XDG=OFF -DOPENMC_USE_OPENMP=ON -DOPENMC_BUILD_TESTS=OFF \
    -DCMAKE_PREFIX_PATH="${DD_INSTALL};${BASE_PREFIX}" \
    -DDAGMC_ROOT="${DD_INSTALL}" \
    -DMOAB_DIR="${BASE_PREFIX}/lib/cmake/MOAB" \
    -DCMAKE_BUILD_RPATH="${OPENMC_DD_BUILD}/lib;${DD_INSTALL}/lib;${BASE_PREFIX}/lib"
  cmake --build "${OPENMC_DD_BUILD}" -j "${JOBS}"

  cmake -S "${OPENMC_STAGED}" -B "${OPENMC_XDG_BUILD}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS="-I${EIGEN_INC}" \
    -DOPENMC_USE_DAGMC=ON -DOPENMC_USE_XDG=ON -DOPENMC_USE_OPENMP=ON -DOPENMC_BUILD_TESTS=OFF \
    -DCMAKE_PREFIX_PATH="${XDG_INSTALL};${DD_INSTALL};${BASE_PREFIX}" \
    -DDAGMC_ROOT="${DD_INSTALL}" \
    -DXDG_DIR="${XDG_INSTALL}/lib/cmake/xdg" \
    -DMOAB_DIR="${BASE_PREFIX}/lib/cmake/MOAB" \
    -DCMAKE_BUILD_RPATH="${OPENMC_XDG_BUILD}/lib;${XDG_INSTALL}/lib;${DD_INSTALL}/lib;${BASE_PREFIX}/lib"
  cmake --build "${OPENMC_XDG_BUILD}" -j "${JOBS}"
fi

# -----------------------------------------------------------------------------
# 5. Generate 3 Benchmark Reactor .h5m Models (if missing)
# -----------------------------------------------------------------------------
if [[ ! -f "${MODELS_DIR}/fission/pwr_assembly.h5m" || \
      ! -f "${MODELS_DIR}/tokamak/tokamak_blanket.h5m" || \
      ! -f "${MODELS_DIR}/fission/pebble_bed.h5m" ]]; then
  echo "==> [7/7] Generating benchmark reactor .h5m models in ${MODELS_DIR} ..."
  mkdir -p "${BASE_DIR}" "${MODELS_DIR}"
  "${CXX:-g++}" -O3 -std=c++17 \
    -I"${BASE_PREFIX}/include" -I"${EIGEN_INC}" \
    "${SUITE_ROOT}/models/generators/gen_cad_models.cpp" \
    -L"${BASE_PREFIX}/lib" -lMOAB -Wl,-rpath,"${BASE_PREFIX}/lib" \
    -o "${BASE_DIR}/gen_cad_models"
  "${BASE_DIR}/gen_cad_models" "${MODELS_DIR}"
fi

# -----------------------------------------------------------------------------
# 6. Run ALL 4 Benchmark Sections Side-by-Side
# -----------------------------------------------------------------------------
OPENMC_AETHER_BIN="${OPENMC_AETHER_BIN:-${AETHERMC_ROOT}/build/openmc/bin/openmc}"
OPENMC_DD_BIN="${OPENMC_DD_BIN:-${OPENMC_DD_BUILD}/bin/openmc}"
OPENMC_XDG_BIN="${OPENMC_XDG_BIN:-${OPENMC_XDG_BUILD}/bin/openmc}"
EMBREE_PREFIX="${EMBREE_PREFIX:-${BASE_PREFIX}}"
EMBREE_LIB_DIR="${EMBREE_LIB_DIR:-${EMBREE_PREFIX}/lib}"

echo ""
echo "========================================================================"
echo "  SECTION 1: Raw CAD Ray-Tracing (AetherMC Faceted / Full vs. XDG Embree 4)"
echo "========================================================================"
"${CXX:-g++}" -O3 -std=c++17 -march=native -fopenmp \
  -DAETHERMC_BENCH_XDG -DXDG_EMBREE4 -DXDG_ENABLE_EMBREE -DXDG_ENABLE_MOAB \
  -I"${AETHERMC_ROOT}/include" -I"${XDG_INSTALL}/include" -I"${BASE_PREFIX}/include" -I"${EMBREE_PREFIX}/include" -I"${EIGEN_INC}" \
  "${SUITE_ROOT}/benchmarks/ray_tracing/run_raw_raytracing.cpp" \
  -L"${AETHERMC_ROOT}/build" -laethermc -L"${XDG_INSTALL}/lib" -lxdg \
  -L"${EMBREE_LIB_DIR}" -lembree4 -L"${BASE_PREFIX}/lib" -lMOAB \
  -Wl,--allow-shlib-undefined \
  -Wl,-rpath,"${AETHERMC_ROOT}/build:${XDG_INSTALL}/lib:${EMBREE_LIB_DIR}:${BASE_PREFIX}/lib" \
  -o "${BASE_DIR}/run_raw_raytracing_xdg"

python "${SUITE_ROOT}/scripts/run_raw_raytracing.py" \
  --binary "${BASE_DIR}/run_raw_raytracing_xdg" \
  --models-dir "${MODELS_DIR}" \
  --threads "${THREADS}"

echo ""
echo "========================================================================"
echo "  SECTION 1B: MOAB / Double-Down / AetherMC Geometry Verification"
echo "========================================================================"
"${CXX:-g++}" -O3 -std=c++17 -march=native -fopenmp \
  -DEMBREE4 \
  -I"${AETHERMC_ROOT}/include" -I"${DD_INSTALL}/include" \
  -I"${EMBREE_PREFIX}/include" \
  -I"${BASE_PREFIX}/include" -I"${EIGEN_INC}" \
  "${SUITE_ROOT}/benchmarks/ray_tracing/bench_and_verify.cpp" \
  -L"${AETHERMC_ROOT}/build" -laethermc \
  -L"${DD_INSTALL}/lib" -ldd \
  -L"${EMBREE_LIB_DIR}" -lembree4 \
  -L"${BASE_PREFIX}/lib" -lMOAB \
  -Wl,--allow-shlib-undefined \
  -Wl,-rpath,"${AETHERMC_ROOT}/build:${DD_INSTALL}/lib:${EMBREE_LIB_DIR}:${BASE_PREFIX}/lib" \
  -o "${BASE_DIR}/bench_and_verify"
python "${SUITE_ROOT}/scripts/run_geometry_verification.py" \
  --binary "${BASE_DIR}/bench_and_verify" \
  --models-dir "${MODELS_DIR}" \
  --threads "${THREADS}"

# Switch to clean aethermc Python environment to drive all Python OpenMC benchmarks
conda deactivate
conda activate "${AETHER_ENV}"

echo ""
echo "========================================================================"
echo "  SECTION 2: 3-Reactor OpenMC Transport (AetherMC vs. MOAB vs. Double-Down)"
echo "========================================================================"
python "${SUITE_ROOT}/benchmarks/transport/run_openmc_benchmarks.py" \
  --openmc-aether "${OPENMC_AETHER_BIN}" \
  --openmc-moab "${OPENMC_MOAB_BIN}" \
  --openmc-dd "${OPENMC_DD_BIN}" \
  --models-dir "${MODELS_DIR}" \
  --threads "${THREADS}"

echo ""
echo "========================================================================"
echo "  SECTION 3: Pure .stl -> .amc vs. Analytic CSG & Integration Tests"
echo "========================================================================"
python "${SUITE_ROOT}/scripts/run_openmc_integration.py" \
  --openmc-bin "${OPENMC_AETHER_BIN}" \
  --models-dir "${MODELS_DIR}" \
  --threads "${THREADS}"

echo ""
echo "========================================================================"
echo "  SECTION 4: Unstructured TetMesh Tallies (AetherMesh vs. MOAB vs. XDG)"
echo "========================================================================"
python "${SUITE_ROOT}/benchmarks/tetmesh/run_tetmesh_benchmarks.py" \
  --openmc-aether "${OPENMC_AETHER_BIN}" \
  --openmc-moab "${OPENMC_MOAB_BIN}" \
  --openmc-xdg "${OPENMC_XDG_BIN}" \
  --xs "${OPENMC_CROSS_SECTIONS}" \
  --threads "${THREADS}"

echo ""
echo "All 4-way benchmarks complete!"
