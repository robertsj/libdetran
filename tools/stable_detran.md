# Stable Detran Workflow

This is the short checklist for keeping the `dev_08_26` Detran work in a
stable, regression-tested state across the three repositories:

- `source`
- `pydetran`
- `detran-examples`

## Branch Baseline

Use `dev_08_26` in all three repositories. Check that each repo is either clean
or contains only the intended local commits:

```sh
git -C ../source status --short --branch
git -C ../pydetran status --short --branch
git -C ../detran-examples status --short --branch
```

Generated build, documentation, and example products should remain ignored.
Do not stage generated Sphinx output, `build-*` directories, plots, logs,
pickles, notebook outputs, CSG output folders, or HDF5/Silo run products.

## Fast Regression Lane

Run the default stability lane from the `source` repository:

```sh
tools/fast_regression.sh
```

By default this uses:

- source build tree: `../build-hdf5`
- install prefix: `../install`
- pydetran build tree: `../pydetran/build`
- example smoke suites: `slab_reactor csg`

Override these with environment variables when needed:

```sh
DETRAN_BUILD_DIR=/path/to/source-build \
DETRAN_INSTALL_DIR=/path/to/install \
PYDETRAN_BUILD_DIR=/path/to/pydetran-build \
DETRAN_EXAMPLE_SUITES="slab_reactor csg diffusion_benchmarks takeda" \
tools/fast_regression.sh
```

Use `DETRAN_SKIP_EXAMPLES=1` for a C++/pydetran-only pass.

## What The Fast Lane Covers

The runner builds focused C++ regression targets, runs CTest label
`regression`, refreshes the local install, runs the pydetran unit CTest when a
pydetran build tree exists, and smoke-tests selected example suites.

The analytic transport verification lane is in
`src/solvers/test/test_TransportVerification.cc` and is labeled:

```sh
ctest --test-dir ../build-hdf5 -L regression --output-on-failure
ctest --test-dir ../build-hdf5 -L verification --output-on-failure
```

Those tests compare SN-DD, SN-SC, and MOC-SC against homogeneous analytic
fixed-source cases, include a reflect/vacuum refinement consistency case, and
check the Sood LA-13511 U-235(a) infinite-medium criticality benchmark.

## Before Pushing Or Merging

1. Confirm all three repos are on `dev_08_26`.
2. Run `tools/fast_regression.sh`.
3. If the change touches examples broadly, also run the heavier suites with
   `DETRAN_EXAMPLE_SUITES="slab_reactor csg diffusion_benchmarks takeda"`.
4. Review `git status --short --branch` in all three repos.
5. Push the three repositories together so source, pydetran, and examples stay
   aligned.
