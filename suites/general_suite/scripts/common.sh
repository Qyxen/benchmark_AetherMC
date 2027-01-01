#!/usr/bin/env bash

COMMON_DIR="${BASH_SOURCE[0]%/*}"
SCRIPT_DIR="$(cd "${COMMON_DIR}" && pwd)"
SUITE_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BENCHMARK_ROOT="$(cd "${SUITE_ROOT}/../.." && pwd)"
CALLER_DIR="$PWD"

AETHERMC_ROOT="${AETHERMC_ROOT:-${BENCHMARK_ROOT}/../AetherMC}"
MODELS_DIR="${SUITE_ROOT}/models/generated"
SUITE_BUILD_DIR="${SUITE_ROOT}/build"

resolve_benchmark_paths() {
  if [[ "${AETHERMC_ROOT}" != /* ]]; then
    AETHERMC_ROOT="${CALLER_DIR}/${AETHERMC_ROOT}"
  fi
  if [[ ! -f "${AETHERMC_ROOT}/CMakeLists.txt" || \
        ! -f "${AETHERMC_ROOT}/scripts/build_openmc.sh" ]]; then
    echo "ERROR: AetherMC repository not found at ${AETHERMC_ROOT}." >&2
    echo "Pass --aethermc-root DIR or set AETHERMC_ROOT." >&2
    exit 1
  fi
  AETHERMC_ROOT="$(cd "${AETHERMC_ROOT}" && pwd)"

  if [[ "${MODELS_DIR}" != /* ]]; then
    MODELS_DIR="${CALLER_DIR}/${MODELS_DIR}"
  fi
}
