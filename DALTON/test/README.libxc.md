# Libxc regression tests

The 22 `libxc_*` suites include molecular regressions, settings equivalence and
rejection checks, and three derivative-capability probes. Their directories
contain ordinary Dalton input files, reference
outputs under `result/`, and `test` drivers using `runtest_dalton.Filter` and
`TestRun`. They are registered with `add_dalton_runtest` when
`ENABLE_LIBXC=ON` and `ENABLE_CHEMSHELL=OFF`.

Run the maintained set with:

```sh
ctest --test-dir build -L libxc --output-on-failure
```

Libxc support is disabled by default. Configure with `setup --libxc` to build
the bundled library with derivatives through order 2. Use `setup --libxc 3`
or `setup --libxc 4` to exercise the higher-response
tests, or use `setup --external-libxc` with an installation that provides them.
The build-configuration regressions can be run independently with
`python3 cmake/tests/test_libxc_setup.py`.
The higher maximum derivative orders takes longer to compile.

An MPI build can run the same cases on two ranks:

```sh
DALTON_NUM_MPI_PROCS=2 ctest --test-dir build -L libxc --output-on-failure
```

The Fedora/Open MPI CI job sets `FI_PROVIDER=tcp`. The settings suite deliberately
rejects invalid inputs with `MPI_Abort`; Fedora 40's libfabric shared-memory
provider retains about 8.3 MiB in `/dev/shm` after each abort. In a container with
a 64 MiB shared-memory limit, subsequent calculations then fail with `SIGBUS`
during `MPI_Init`, before Dalton reads their input. Selecting the TCP provider
avoids this leak while preserving both one- and two-rank MPI coverage. The same
environment setting can be used when running these tests in such a container.

| Tests | Coverage |
| --- | --- |
| `libxc_scf` | LDA/GGA, symmetry, Cartesian basis, restricted open shells |
| `libxc_aliases` | Common names, explicit components, double hybrids, SCAN-L |
| `libxc_hybrid` | Global and erf hybrids, linear response and excitations |
| `libxc_meta` | TPSS/r2SCAN/TPSSh tau SCF, including open shells |
| `libxc_laplacian` | BR89 SCF, open shells, spin response and QC |
| `libxc_response`, `libxc_meta_response` | Linear response, singlet/triplet excitations and open-shell spin kernels |
| `libxc_gradient`, `libxc_gradient_open` | LDA/GGA/tau/Laplacian gradients, symmetry, open shells and full polarization |
| `libxc_hessian`, `libxc_rsh_hessian` | Tau/Laplacian and erf-hybrid analytic Hessians, including zero full-range HF exchange |
| `libxc_qc`, `libxc_open_qc` | Forced QC optimization, stored integrals, inactive components, multiple singly occupied orbitals and fully polarized references |
| `libxc_magnetic`, `libxc_rotational_g`, `libxc_rsh_magnetic` | London magnetizabilities, full shielding tensors and rotational g tensors, including negative and zero full-range exchange weights |
| `libxc_dispersion` | Automatic D2/D3/D3(BJ) fits, explicit mixture parameters, double hybrids and three-body correction |
| `libxc_settings` | Effective PT2 weights, functional parameters and thresholds, equivalent registered/weighted functionals, linear response, restart and input/dispersion rejection checks |
| `libxc_qr`, `libxc_gga_qr`, `libxc_cr` | Quadratic/cubic response, dynamic triplets, even-triplet cubic response and partially polarized cubic response |
| `libxc_restart` | Weighted GGA, hybrid and tau configurations across `SIRIUS.RST` restarts |

Higher-response tests first run a wave-function calculation to read the selected
functional's derivative capabilities from Dalton. CTest reports these tests as
skipped (return code 77) when the linked provider lacks the required order.
An absent capability report or a failed probe is an error.
The full-derivative CI job sets `DALTON_LIBXC_REQUIRE_HIGH_ORDER=1`: missing
orders then fail instead of returning a skip. Low-derivative jobs use `0`,
which is also the local default. This policy applies to both one- and two-rank
runs; invalid policy values are errors.

Reference outputs were retained from the development validation runs, then
checked by rerunning the fixtures through the standard runner. These are
regression references: they preserve the validated behavior and do not replace
independent numerical validation. Filters compare energies and requested
properties, including complete gradient/Hessian and magnetic tensor blocks;
they omit timings, host information and library-version banners. Tolerances
are absolute, with looser tolerances for the printed response/property values.
The settings suite compares equivalent functional definitions and their linear
response directly, checks effective/reporting values, and requires specific
diagnostics for rejected input; it does not introduce frozen output references.

The molecular inputs normally use an SCF orbital-gradient convergence threshold
of `1e-8` and the default DIIS history. The open-shell BR89 lithium response
input uses `1e-9` to resolve its large polarizability within the existing
`1e-6` comparison tolerance. This avoids demanding convergence near
floating-point noise merely to compare regression properties. Explicit QC
tests use `.NODIIS` to force QC optimization; the parameterized meta-GGA
settings cases also start directly in QC to exercise their second-derivative
kernels.
SCF convergence is separate from response convergence and quadrature accuracy.

The standalone C/Fortran programs, large Python finite-difference sweeps,
independent-reference JSON files and their former CMake/CI registrations were
moved to the local, ignored `maintenance/libxc-test-archive/` directory. This
archive is intentionally not part of the distributed test suite. Its README
records how to restore a diagnostic.

The TPSSh/H2 Hessian candidate also remains an archived diagnostic after a
`5e-5` mismatch against its earlier reference on the unchanged production
binary. No tolerance was widened to admit it. Known TPSS boundary discrepancies
remain documented in the development reports; their removal from the regression
set does not resolve them.
