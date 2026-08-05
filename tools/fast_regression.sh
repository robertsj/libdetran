#!/usr/bin/env bash
set -euo pipefail

SOURCE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DETRAN_DIR="$(cd "${SOURCE_DIR}/.." && pwd)"

BUILD_DIR="${DETRAN_BUILD_DIR:-${DETRAN_DIR}/build-hdf5}"
INSTALL_DIR="${DETRAN_INSTALL_DIR:-${DETRAN_DIR}/install}"
PYDETRAN_BUILD_DIR="${PYDETRAN_BUILD_DIR:-${DETRAN_DIR}/pydetran/build}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

cmake --build "${BUILD_DIR}" --target \
  test_BoundaryMOC \
  test_MOCFixedSource \
  test_TransportVerification

ctest --test-dir "${BUILD_DIR}" -L regression --output-on-failure

cmake --build "${BUILD_DIR}" --target \
  gtest \
  gtest_main \
  gmock \
  gmock_main \
  orthog \
  postprocess \
  xdetran

cmake --install "${BUILD_DIR}" --prefix "${INSTALL_DIR}"

PYTHONPATH_BASE="${INSTALL_DIR}/python:${DETRAN_DIR}/pydetran"
if [[ -n "${PYTHONPATH:-}" ]]; then
  export PYTHONPATH="${PYTHONPATH_BASE}:${PYTHONPATH}"
else
  export PYTHONPATH="${PYTHONPATH_BASE}"
fi

HDF5_LIBRARY_PATH="$(
  awk -F= '/^HDF5_LIBRARY:FILEPATH=/{print $2; exit}' \
    "${BUILD_DIR}/CMakeCache.txt" 2>/dev/null || true
)"
HDF5_LIBRARY_DIR=""
if [[ -n "${HDF5_LIBRARY_PATH}" ]]; then
  HDF5_LIBRARY_DIR="$(cd "$(dirname "${HDF5_LIBRARY_PATH}")" && pwd)"
fi

LIBRARY_PATH_BASE="${INSTALL_DIR}/lib"
if [[ -n "${HDF5_LIBRARY_DIR}" ]]; then
  LIBRARY_PATH_BASE="${LIBRARY_PATH_BASE}:${HDF5_LIBRARY_DIR}"
fi
if [[ -n "${LD_LIBRARY_PATH:-}" ]]; then
  export LD_LIBRARY_PATH="${LIBRARY_PATH_BASE}:${LD_LIBRARY_PATH}"
else
  export LD_LIBRARY_PATH="${LIBRARY_PATH_BASE}"
fi

if [[ -d "${PYDETRAN_BUILD_DIR}" ]]; then
  PYDETRAN_CMAKE_ARGS=(
    -DDetran_DIR="${INSTALL_DIR}"
    -DCMAKE_SWIG_OUTDIR="${INSTALL_DIR}/python"
  )
  HDF5_DIR_HINT="$(
    awk -F= '/^HDF5_DIR:/{print $2; exit}' "${BUILD_DIR}/CMakeCache.txt" 2>/dev/null || true
  )"
  if [[ -n "${HDF5_DIR_HINT}" ]]; then
    PYDETRAN_CMAKE_ARGS+=(-DHDF5_DIR="${HDF5_DIR_HINT}")
  fi
  cmake -S "${DETRAN_DIR}/pydetran" -B "${PYDETRAN_BUILD_DIR}" \
    "${PYDETRAN_CMAKE_ARGS[@]}"
  cmake --build "${PYDETRAN_BUILD_DIR}"
  ctest --test-dir "${PYDETRAN_BUILD_DIR}" -R pydetran_python_unit --output-on-failure
else
  "${PYTHON_BIN}" -m unittest discover -s "${DETRAN_DIR}/pydetran/test"
fi

if [[ "${DETRAN_SKIP_EXAMPLES:-0}" != "1" ]]; then
  EXAMPLE_SUITES="${DETRAN_EXAMPLE_SUITES:-slab_reactor csg}"
  (
    cd "${DETRAN_DIR}/detran-examples"
    for suite in ${EXAMPLE_SUITES}; do
      "${PYTHON_BIN}" -m unittest discover -s "${suite}"
    done
  )
fi
