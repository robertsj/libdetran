#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd -- "${script_dir}/.." && pwd)"
workspace_root="$(cd -- "${repo_root}/.." && pwd)"

cmake \
  -S "${repo_root}/src" \
  -B "${workspace_root}/build-issue52-cleanup" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="${workspace_root}/install-issue52-cleanup" \
  -DDETRAN_ENABLE_BOOST=NO \
  -DDETRAN_ENABLE_DEBUG=NO \
  -DDETRAN_ENABLE_FORTRAN=YES \
  -DDETRAN_ENABLE_GPERFTOOLS=NO \
  -DDETRAN_ENABLE_HDF5=NO \
  -DDETRAN_ENABLE_OPENMP=NO \
  -DDETRAN_ENABLE_PETSC=NO \
  -DDETRAN_ENABLE_SILO=NO \
  -DDETRAN_ENABLE_SLEPC=NO \
  -DDETRAN_ENABLE_TEST=YES \
  -DBUILD_SHARED_LIBS=YES
