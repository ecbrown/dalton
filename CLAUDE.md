# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Dalton is a quantum-chemistry program (LGPL 2.1), mostly fixed-form Fortran (`.F`, run through the C preprocessor) with some free-form Fortran 90 (`.F90`) and C. Upstream: https://gitlab.com/dalton/dalton. Nightly results: https://testboard.org/cdash/index.php?project=Dalton

## Build

The only submodule is `external/libxc`. If it is missing, run `git submodule update --init --recursive`. Gen1Int and PElib are git subtrees in `DALTON/gen1int/subtree` and `DALTON/pelib/subtree` (squashed); they are still built as CMake external projects through `add_external` in `cmake/ConfigExternal.cmake`, with `ExternalProjectSourceDir` pointing at the subtree. Update one with, for example, `git subtree pull --squash --prefix=DALTON/pelib/subtree https://gitlab.com/pe-software/pelib.git <ref>`.

```
./setup [options] <build_dir>     # wraps cmake; writes <build_dir>/setup_command
cd <build_dir> && make -j8        # produces <build_dir>/dalton (run script) and dalton.x
```

Common `setup` options:
- `--mpi`: MPI build.
- `--fc=ifx --cc=icx --cxx=icpx`: Intel compilers.
- `--type debug|profile`: build type.
- `--int64`: 64-bit integers.
- `--mkl`, `--blas`, `--lapack`: math libraries.
- `--libxc`: use libxc.
- `--show`: print the cmake command without running it.
- `./setup --help` lists everything.

The repo root holds many existing build directories (`build_*`). To see how one was configured, read its `setup_command` file. To rebuild an existing directory, run `make` inside it rather than creating a new one.

## Tests

Tests are registered in `cmake/TestsDALTON.cmake` and live in `DALTON/test/<name>`. Run them from a build directory:

```
ctest -j8 -L dalton            # full suite (labels: dalton, essential, short/medium/long, srdft, rsp, ...)
ctest -R '^<name>$' -V         # one test
ctest -L essential             # quicker subset
```

There are two test formats:
- **runtest (Python), the preferred format:** `DALTON/test/<name>/` contains `test` (a Python filter script built on `DALTON/test/runtest_dalton.py`), the `.dal`/`.mol` inputs, and reference outputs in `result/`. You can run one directly with `python3 DALTON/test/<name>/test --binary-dir=<build_dir> --work-dir=<tmpdir> --verbose`. Register it with `add_dalton_runtest(...)`.
- **Legacy shell tests:** `DALTON/test/<name>` is a single shell script that generates the input and a `.check` script. These run through `DALTON/test/TEST -dalton <build_dir>/dalton <name>` and are registered with `add_dalton_test(...)`.

Rules from `cmake/TestsDALTON.cmake` and `DALTON/test/README`:
- Never comment out tests.
- Every test needs the `dalton` label plus a time label: short <10 s, medium <60 s, long <120 s, verylong >120 s.
- Never check intermediate SCF/MCSCF/geometry-optimization iteration energies or iteration counts.
- Pick tolerances to match convergence. Most properties are linear in wave-function error; only variational total energies are quadratic.
- Use `ignore_sign` for quantities whose sign is arbitrary, such as transition moments.
- Use `ignore_below` with `rel_tolerance` for values that are numerically zero.

When a change alters printed output that tests filter on, update the reference files in the affected tests' `result/` directories. Recent history includes commits doing exactly that.

## Source layout and architecture

- `DALTON/main/dalton.F` is the top-level driver. It reads the `.dal` input sections (`**DALTON`, `**INTEGRALS`, `**WAVE FUNCTIONS`, `**PROPERTIES`, `**RESPONSE`) and calls the modules in turn. `dalpar.F` holds the MPI worker side.
- `DALTON/abacus` does two jobs:
  - The `her*` files are HERMIT, the AO integral code (one-electron `her1*`, two-electron `her2*`, direct Fock builds).
  - The `aba*` files are ABACUS, which handles molecular properties, geometric derivatives, and geometry optimization and vibrational analysis.
- `DALTON/sirius` is SIRIUS, the wave-function code: HF, MCSCF (CAS/RAS), CI, MP2, NEVPT2, and the input parsing in `sirinp.F` / `sirctl.F`. The Fock matrices and gradients come from `sirfck.F` and `sirgrad.F`.
- `DALTON/rsp` contains RESPONSE, the linear, quadratic, and cubic response code built on SIRIUS wave functions.
- `DALTON/srdft` contains the short-range DFT hybrids (HF-srDFT, MC-srDFT, and related methods). Its files are listed separately in `cmake/SourcesDALTON.cmake` as `DALTON_srdft_SOURCES`.
- `DALTON/dft` holds standard Kohn–Sham DFT.
- `DALTON/cc` holds coupled cluster.
- `DALTON/lucita` holds the large-CI code.
- `DALTON/pelib`, `pcm`, `qfitlib`, `fde`, `qmcmm`: embedding and solvation models.
- `DALTON/gp` and `pdpack`: general utilities and the linear-algebra wrappers.
- `DALTON/include/*.h` holds the common-block include files shared across modules. Most data passes through these COMMON blocks plus a large work array (`WRK`/`LWRK`) that routines carve up. Changing a common block means rebuilding every file that includes it.
- `DALTON/Doc` is the LaTeX manual. Document new input keywords there.

To add a new source file, list it in `cmake/SourcesDALTON.cmake`, under fixed or free Fortran sources as appropriate. Compile definitions and options are set in `cmake/Definitions.cmake` and the `cmake/Config*.cmake` files.

## Working-tree conventions

The tree contains many untracked personal files. These include backup copies with suffixes such as `*.F.0`, `*.F.1`, `*.F_debug`, and `*.F_<topic>`, plus `SAVE/` and `RCS/` directories, top-level `TEST-*`/`TEST_*` scratch runs, and the `build_*` directories. They are not part of the build. When editing, change the real source file (for example `sirfck.F`), not its backups, and do not stage these extra files.

Commit messages follow the format `hjaaj. <description>`.

Any change inside a subtree (currently `DALTON/gen1int/subtree` and `DALTON/pelib/subtree`) must be committed separately, in a commit that touches only that one subtree. Put changes elsewhere in Dalton, such as interface code or cmake files, in their own commits. This keeps subtree changes easy to send back upstream (for example with `git subtree push` or `git subtree split --prefix=<subtree>`) if wanted.
