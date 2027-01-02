#!/usr/bin/env bash
# ==============================================================================
# setup_baselines.sh
# Provision Conda environments and external baselines (MOAB DAGMC, Embree 4.4,
# Double-Down, XDG 0.14.1, and OpenMC-XDG) for --mode all reproduction.
# For standalone AetherMC + AetherMesh benchmarks (--mode aethermc), only
# AetherMC + OpenMC-AetherMC are required.
# ==============================================================================
set -euo pipefail

SUITE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEPS_DIR="${BENCH_DEPS_DIR:-$SUITE_DIR/build/deps}"
mkdir -p "$DEPS_DIR"

if ! command -v conda >/dev/null 2>&1; then
  echo "ERROR: conda/miniconda/mamba not found in PATH." >&2
  exit 1
fi

CONDA_BASE="$(conda info --base)"
# shellcheck source=/dev/null
source "$CONDA_BASE/etc/profile.d/conda.sh"

echo "[1/4] Checking baseline OpenMC + MOAB conda environment (openmc-dev)..."
if ! conda env list | awk '{print $1}' | grep -qx "openmc-dev"; then
  conda create -y -n openmc-dev -c conda-forge openmc moab dagmc hdf5 pybind11 cmake ninja
fi

echo "[2/4] Downloading Embree 4.4 SDK if absent..."
EMBREE_DIR="$DEPS_DIR/embree"
if [ ! -f "$EMBREE_DIR/usr/include/embree4/rtcore.h" ]; then
  mkdir -p "$EMBREE_DIR"
  EMBREE_TGZ="$DEPS_DIR/embree-4.4.0.x86_64.linux.tar.gz"
  curl -fsSL "https://github.com/RenderKit/embree/releases/download/v4.4.0/embree-4.4.0.x86_64.linux.tar.gz" -o "$EMBREE_TGZ"
  tar -xzf "$EMBREE_TGZ" -C "$EMBREE_DIR" --strip-components=1 || true
fi

echo "[3/4] Building Double-Down against Embree 4.4 + MOAB..."
DD_INSTALL="$DEPS_DIR/install"
if [ ! -f "$DD_INSTALL/lib/libdd.so" ]; then
  git clone --depth 1 https://github.com/pshriwise/double-down.git "$DEPS_DIR/double-down-src" || true
  cmake -S "$DEPS_DIR/double-down-src" -B "$DEPS_DIR/double-down-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$DD_INSTALL" \
    -DMOAB_DIR="$CONDA_BASE/envs/openmc-dev" \
    -DEMBREE_DIR="$EMBREE_DIR"
  cmake --build "$DEPS_DIR/double-down-build" -j"$(nproc)"
  cmake --install "$DD_INSTALL" --prefix "$DD_INSTALL" || cmake --install "$DEPS_DIR/double-down-build"
fi

echo "[4/4] Building XDG 0.14.1 (Embree 4.4 + MOAB) & OpenMC-XDG..."
XDG_INSTALL="$DEPS_DIR/xdg_install"
if [ ! -f "$XDG_INSTALL/lib/libxdg.so" ]; then
  git clone --depth 1 https://github.com/pshriwise/xdg.git "$DEPS_DIR/xdg-src" || true
  cmake -S "$DEPS_DIR/xdg-src" -B "$DEPS_DIR/xdg-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$XDG_INSTALL" \
    -DXDG_ENABLE_EMBREE=ON \
    -DXDG_ENABLE_MOAB=ON \
    -DMOAB_DIR="$CONDA_BASE/envs/openmc-dev" \
    -Dembree_DIR="$EMBREE_DIR"
  cmake --build "$DEPS_DIR/xdg-build" -j"$(nproc)"
  cmake --install "$DEPS_DIR/xdg-build"
fi

echo "Baseline setup complete under: $DEPS_DIR"
