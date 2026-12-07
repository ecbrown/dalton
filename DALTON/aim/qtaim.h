/*
 * qtaim.h — Single-File Public ISO C17 / C++17 Amalgamated Header (Generated Out-of-Source by CMake)
 * Authoritative specification: CONVENTIONS.md (qtaim.conventions.v1 / QTAIM-WFX-3.0)
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_H
#define QTAIM_H

#include <stddef.h>
#include <stdint.h>

/* ==================== BEGIN include/qtaim/export.h ==================== */
/*
 * qtaim/export.h — Public ISO C17 / C++17 Header for the QTAIM Triple-Stack Library
 *
 * Authoritative conventions: see CONVENTIONS.md (schema: qtaim.conventions.v1 / QTAIM-WFX-3.0)
 *   - Units: Gaussian Hartree atomic units (hbar = m_e = |e| = 4*pi*eps_0 = 1)
 *   - Principles: (1) Maximal symmetry projection + explicit C1 mode + full-orbit unfolding;
 *                 (2) Analytic derivatives & McMurchie-Davidson integrals over FD/quadrature;
 *                 (3) Pure side-effect-free functions; (4) Bit-deterministic parallelism;
 *                 (5) Unforced physical honesty; (6) Scale-relative conditioning;
 *                 (7) Exact telescopic L_chem -> L_BO limit recovery.
 *   - Harmonics: Spherical Harmonics (cart = 0: 1s, 3p, 5d, 7f, 9g, 11h, 13i) by default;
 *                Cartesian GTOs (cart = 1: Keith types 1..84, s..i) for completeness & WFX.
 *   - Linear Algebra: 3-tier fallback (System BLAS/LAPACK -> optional FetchContent LAPACK ->
 *                     built-in pure-C17 mathlib under QTAIM_FORCE_INTERNAL_MATHLIB).
 *   - Portability: C17 (-std=c17 -Werror=vla) and C++17; zero VLAs, zero _Complex,
 *                  zero <threads.h>, zero mutable global state.
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_EXPORT_H
#define QTAIM_EXPORT_H


#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(QTAIM_BUILD_SHARED)
#  define QTAIM_API __declspec(dllexport)
#elif defined(_WIN32) && defined(QTAIM_USE_SHARED)
#  define QTAIM_API __declspec(dllimport)
#elif defined(__GNUC__) || defined(__clang__)
#  define QTAIM_API __attribute__((visibility("default")))
#else
#  define QTAIM_API
#endif

/* Semantic version (mirrors CONVENTIONS.md qtaim.conventions.v1) */
#define QTAIM_VERSION_MAJOR 2
#define QTAIM_VERSION_MINOR 0
#define QTAIM_VERSION_PATCH 0
#ifdef __cplusplus
#  define QTAIM_STATIC_ASSERT(cond, msg) static_assert(cond, msg)
#else
#  define QTAIM_STATIC_ASSERT(cond, msg) _Static_assert(cond, msg)
#endif

/* Automatic symmetry-preserving Gamma-centered k-point selector sentinel */
#define QTAIM_KGRID_AUTO 0

/* Fundamental constants in Gaussian atomic units (CONVENTIONS.md Section 3) */
#define QTAIM_C_AU                  137.035999084
#define QTAIM_LAMBDA_COMPTON_AU     (1.0 / 137.035999084)   /* alpha * a_0 = 1 / c */
#define QTAIM_POISSON_RHS_FACTOR    12.56637061435917295385 /* 4 * pi */
#define QTAIM_MAXWELL_ENERGY_DIV    25.13274122871834590770 /* 8 * pi */
#define QTAIM_KATO_SLOPE_PER_Z      (-2.0)
#define QTAIM_MAX_ANGULAR_MOMENTUM  6                       /* s, p, d, f, g, h, i */
#define QTAIM_KEITH_MAX_WFX_TYPE    84

/* Jets of the basis functions (qtaim_eval_ao_jet, Section 5): the highest derivative order, the number of components
 * of a jet to order d, and the component of d^lx/dx^lx d^ly/dy^ly d^lz/dz^lz. Arguments are evaluated more than
 * once. */
#define QTAIM_AO_JET_MAX_ORDER      6
#define QTAIM_AO_JET_NCOMP(d)       (((d) + 1) * ((d) + 2) * ((d) + 3) / 6)
#define QTAIM_AO_JET_INDEX(lx, ly, lz)                                                                   \
    (((lx) + (ly) + (lz)) * ((lx) + (ly) + (lz) + 1) * ((lx) + (ly) + (lz) + 2) / 6 +                   \
     ((ly) + (lz)) * ((ly) + (lz) + 1) / 2 + (lz))

/* The precision judgement of qtaim_eval_density_jet (CONVENTIONS.md Section 4.6): the length an order that vanishes as a
 * whole is judged over, and the bound below which no derivative is imprecise */
#define QTAIM_DENSITY_JET_LENGTH    1e-3                    /* bohr */
#define QTAIM_DENSITY_JET_FLOOR     1e-250

/* Execution backends (CONVENTIONS.md Section 1) */

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_EXPORT_H */

/* ==================== END include/qtaim/export.h ==================== */

/* ==================== BEGIN include/qtaim/types.h ==================== */
/*
 * qtaim/types.h — Core Enums, Handles, Critical Points, & Atomic Results
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_TYPES_H
#define QTAIM_TYPES_H


#ifdef __cplusplus
extern "C" {
#endif

enum qtaim_exec_backend {
    QTAIM_EXEC_SERIAL   = 0,
    QTAIM_EXEC_OPENMP   = 1,
    QTAIM_EXEC_OSTHREAD = 2,
    QTAIM_EXEC_CUSTOM   = 3
};

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project). Symmetry shortcuts are off in
 * 1.7.1 until they can be proven: QTAIM_SYM_MAXIMAL is accepted and integrates every atom of a molecule, as
 * QTAIM_SYM_C1 does, and no mirror plane is taken from a wavefunction (see qtaim_integrate_basins_sym). Crystals keep
 * the octant rule only where the cubic group passes the tests of qtaim_crystal_integrate_cell_flat. */
enum qtaim_sym_mode {
    QTAIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    QTAIM_SYM_MAXIMAL = 1  /* Maximal point/space-group projection; for molecules the same as QTAIM_SYM_C1 in 1.7.1 */
};

/* Three-tier linear algebra active backend (CONVENTIONS.md Section 1.5) */
enum qtaim_linalg_backend {
    QTAIM_LINALG_INTERNAL = 0, /* Built-in pure-C17 mathlib */
    QTAIM_LINALG_FETCH    = 1, /* CMake FetchContent Reference-LAPACK */
    QTAIM_LINALG_SYSTEM   = 2  /* System BLAS / LAPACK */
};

/* Wavefunction file formats (CONVENTIONS.md Section 4) */
enum qtaim_wfn_format {
    QTAIM_FMT_UNKNOWN     = 0,
    QTAIM_FMT_WFN_CLASSIC = 1,
    QTAIM_FMT_WIDE_WFN    = 2,
    QTAIM_FMT_WFX_1_0     = 3,
    QTAIM_FMT_PGA_WFX_2_0 = 4,
    QTAIM_FMT_QTAIM_WFX_3 = 5
};

/* Status codes */
enum qtaim_status {
    QTAIM_OK            =  0,
    QTAIM_ERR_ARG       = -1,
    QTAIM_ERR_NOMEM     = -2,
    QTAIM_ERR_RANGE     = -3,
    QTAIM_ERR_IO        = -4,
    QTAIM_ERR_PARSE     = -5,
    QTAIM_ERR_CONVERGE  = -6,
    QTAIM_ERR_UNSUPPORTED = -8, /* the data cannot be represented, or do not determine the requested quantity */
    QTAIM_ERR_PRECISION = -9,   /* a derivative may have lost more than half its digits, by its rounding bound
                                   (qtaim_eval_density_jet); every output is written */
    QTAIM_OPEN_ERR_CRITSET    = -10, /* open-system integrator: the supplied critical set fails a check */
    QTAIM_OPEN_ERR_SYMMETRY   = -11, /* open-system integrator: an evaluation contradicts the declared symmetry */
    QTAIM_OPEN_ERR_SURFACE    = -12, /* open-system integrator: surface trace, saddle character or basin audit failed */
    QTAIM_OPEN_ERR_EVAL       = -13, /* open-system integrator: a callback failed or returned a non-finite value */
    QTAIM_OPEN_ERR_UNRESOLVED = -14  /* open-system integrator: error estimate exceeds target or budget; not a success */
};

/* Critical-point signatures (3, s) */
enum qtaim_cp_type {
    QTAIM_CP_DEGENERATE = 0,
    QTAIM_CP_ATTRACTOR  = 1, /* (3, -3) */
    QTAIM_CP_BOND       = 2, /* (3, -1) */
    QTAIM_CP_RING       = 3, /* (3, +1) */
    QTAIM_CP_CAGE       = 4  /* (3, +3) */
};

/* Spacetime metric coast convention (default WEST_COAST (+1, -1, -1, -1)) */
enum qtaim_metric_coast {
    QTAIM_METRIC_WEST_COAST = 0, /* (+1, -1, -1, -1): ds^2 = +c^2 dt^2 - dx^2 - dy^2 - dz^2 */
    QTAIM_METRIC_EAST_COAST = 1  /* (-1, +1, +1, +1): ds^2 = -c^2 dt^2 + dx^2 + dy^2 + dz^2 (Lengyel R(3,1,1)) */
};

typedef int64_t qtaim_int;

/* Optional caller-provided parallel executor hook for host QC packages */
typedef void (*qtaim_range_fn)(qtaim_int begin, qtaim_int end, int32_t tid, void *arg);
typedef void (*qtaim_executor_fn)(qtaim_int n_items, int32_t n_threads, qtaim_range_fn body, void *arg, void *user_pool);

/* Opaque reentrant handles */
typedef struct qtaim_ctx     qtaim_ctx;
typedef struct qtaim_wfn     qtaim_wfn;
typedef struct qtaim_crystal qtaim_crystal;

/* Critical-point record. local_test_passed is a contraction test sampled at 27 points of a small box: it is not an
 * interval enclosure and not a proof of existence, uniqueness or completeness. `certified` is the former name of the
 * same member, deprecated and kept so that existing code compiles; it certifies nothing. The anonymous union needs
 * C11 or C++ (C99 rejects it), and a full positional brace initializer of qtaim_cp now draws -Wmissing-braces. */
typedef struct qtaim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* radius estimate of the sampled test when it passed, else -1 */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum qtaim_cp_type */
    union {
        int32_t local_test_passed; /* 1 if the iteration converged and the sampled test passed; not a proof */
        int32_t certified;         /* deprecated name of local_test_passed */
    };
} qtaim_cp;

/* Per-atom basin & 3D punctured-Maxwell IQA result (honest unforced values) */
typedef struct qtaim_atom_result {
    int32_t atom_index;
    double  nuclear_charge;
    double  center[3];
    double  N;                /* basin electron population int_{Omega_A} rho dV */
    double  q;                /* net atomic charge Z_A - N(Omega_A) */
    double  dipole[3];        /* atomic polarization moment -int_{Omega_A} (r - R_A) rho dV */
    double  volume;           /* rho >= 0.001 a.u. isodensity basin volume */
    double  G;                /* positive-definite kinetic integral >= 0 */
    double  K;                /* Schrodinger Laplacian kinetic integral */
    double  L;                /* raw unforced Bader Lagrangian K(Omega_A) - G(Omega_A) */
    double  E_virial;         /* equilibrium regional virial estimate -G(Omega_A) */
    union {
        double V_atom;        /* local 3D punctured-Maxwell atomic potential energy V(Omega_A) */
        double V_IQA;         /* legacy ABI alias */
    };
    union {
        double E_atom;        /* atomic energy E(Omega_A) = G(Omega_A) + V(Omega_A) */
        double E_IQA;         /* legacy ABI alias */
    };
    double  dV_surf;          /* interatomic Maxwell surface flux across partial Omega_A */
    double  lambda_loc;       /* 2-RDM localization index lambda(A) */
} qtaim_atom_result;


QTAIM_STATIC_ASSERT(offsetof(qtaim_atom_result, V_atom) == offsetof(qtaim_atom_result, V_IQA), "V_atom ABI");
QTAIM_STATIC_ASSERT(offsetof(qtaim_atom_result, E_atom) == offsetof(qtaim_atom_result, E_IQA), "E_atom ABI");

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_TYPES_H */

/* ==================== END include/qtaim/types.h ==================== */

/* ==================== BEGIN include/qtaim/ctx.h ==================== */
/*
 * qtaim/ctx.h — Version Metadata, Reentrant Context, & Three-Tier Linear Algebra
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_CTX_H
#define QTAIM_CTX_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Context Lifecycle
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_version_major(void);
QTAIM_API int32_t qtaim_version_minor(void);
QTAIM_API int32_t qtaim_version_patch(void);
QTAIM_API int32_t qtaim_has_openmp(void);
QTAIM_API int32_t qtaim_linalg_tier(void);
QTAIM_API int32_t qtaim_shell_ncomp(int32_t l, int32_t cart);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
QTAIM_API int32_t qtaim_keith_type_to_lxyz(int32_t ptype, int32_t *lxyz_out3);
QTAIM_API int32_t qtaim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

QTAIM_API qtaim_ctx *qtaim_ctx_create(int32_t backend, int32_t n_threads);
QTAIM_API int32_t    qtaim_ctx_set_custom_executor(qtaim_ctx *ctx, qtaim_executor_fn exec_fn, void *user_pool);
QTAIM_API int32_t    qtaim_ctx_backend(const qtaim_ctx *ctx);
QTAIM_API int32_t    qtaim_ctx_num_threads(const qtaim_ctx *ctx);
QTAIM_API int32_t    qtaim_ctx_set_metric_coast(qtaim_ctx *ctx, int32_t coast);
QTAIM_API int32_t    qtaim_ctx_get_metric_coast(const qtaim_ctx *ctx);
QTAIM_API void       qtaim_ctx_destroy(qtaim_ctx *ctx);

/* -------------------------------------------------------------------------
 * 2. Three-Tier Linear Algebra (System BLAS/LAPACK -> Fetch -> C17 Mathlib)
 * ------------------------------------------------------------------------- */
/* Row-major C[m x n] = alpha * op(A)[m x k] * op(B)[k x n] + beta * C[m x n] */
QTAIM_API int32_t qtaim_dgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

/* Real symmetric eigensolver (ascending evals[n], row-major evecs[n*n] with V[:,j] = eigenvector j) */
QTAIM_API int32_t qtaim_dsyev(
    int32_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]). Up to 1.7.0
 * this and qtaim_quat_eig could lose an eigenvalue of a matrix with a repeated or nearly repeated eigenvalue and
 * return QTAIM_OK (see README, Changes in 1.7.1). */
QTAIM_API int32_t qtaim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver (Q = Q0 + i Q1 + j Q2 + k Q3):
 * returns n Kramers-pair eigenvalues evals_out[n] and quaternion eigenvectors Q_vecs_out[4 * n * n]. */
QTAIM_API int32_t qtaim_quat_eig(
    int32_t n,
    const double *Q_blocks4, /* [4 * n * n]: Q0 (sym), Q1, Q2, Q3 (skew-sym) */
    double *evals_out,
    double *Q_vecs_out);

/* Cholesky SPD linear solver A * X = B (row-major A[n*n], B[n*nrhs], X_out[n*nrhs]) */
QTAIM_API int32_t qtaim_cholesky_solve(
    int32_t n,
    int32_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_CTX_H */

/* ==================== END include/qtaim/ctx.h ==================== */

/* ==================== BEGIN include/qtaim/wfn.h ==================== */
/*
 * qtaim/wfn.h — Boys Function, Wavefunctions, .wfn / Wide-WFN / QTAIM-WFX-3.0, & <EDF>
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_WFN_H
#define QTAIM_WFN_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 3. Boys Function, Wavefunctions, .wfn / Wide-WFN / QTAIM-WFX-3.0, & <EDF>
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_boys_batch(
    int32_t m_max,
    qtaim_int n_pts,
    const double *T_arr,
    double *F_out);

QTAIM_API qtaim_wfn *qtaim_wfn_create_gto(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t cart,
    int32_t coeffs_are_norm,
    int32_t n_no,
    const double *no_occ,
    const double *no_C);

/* Direct in-memory raw-primitive constructor for host quantum-chemistry packages
 * (DIRAC, Dalton, OpenMolcas, PySCF) — produces the exact same qtaim_wfn handle as
 * exporting QTAIM-WFX-3.0 without touching disk:
 *   prim_center_0based : [n_prims] 0-based atom index (0 .. n_atoms - 1)
 *   prim_keith_type    : [n_prims] Keith primitive type 1..84 (ignored if prim_lxyz_explicit != NULL)
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples, used instead of prim_keith_type
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED)
 *   check_unit_mos     : 1 for scalar orthonormal MOs/NOs; 0 for split multi-channel 2c/4c spinor rows
 *                        (with more than one electron such a handle starts at QTAIM_XC_UNAVAILABLE)
 * Angular momentum: a primitive used by an orbital of non-zero occupation is limited to lx + ly + lz <=
 * QTAIM_MAX_ANGULAR_MOMENTUM (6). Primitives of total 7 or 8 are accepted only where every such orbital has a zero
 * coefficient (they serve the integral engine). A negative lx, ly or lz gives QTAIM_ERR_ARG; a total above 8, or
 * above 6 on an occupied orbital, QTAIM_ERR_UNSUPPORTED. With rdm1_mo_optional the condition applies to the natural
 * orbitals computed from it, whose zeros need not stay exact: an empty high primitive may then be refused unless it
 * belongs to the first two or the last orbital.
 * qtaim_wfn_set_cumulant_modes and qtaim_wfn_set_active_2rdm refuse with QTAIM_ERR_UNSUPPORTED any matrix or listed
 * orbital that touches a primitive above 6. Before 1.7.0 such input could overflow the stack. The writers do write a
 * handle with unused primitives of total 7 or 8, and the loader refuses the file.
 * Numbers: every Gaussian exponent must be finite and within [1e-30, 1e30], and every charge, coordinate, occupation,
 * coefficient and 1-RDM element finite, and no coordinate beyond 1e6 bohr; otherwise the result is NULL with
 * QTAIM_ERR_ARG (a file with such a coordinate: QTAIM_ERR_PARSE). The Wolfram mirror and bridge do not apply the
 * 1e6 bohr bound themselves. At most 46340 primitives
 * and orbitals (QTAIM_ERR_RANGE). qtaim_wfn_create_gto applies the same rules to its numbers, takes at most 46340
 * orbitals and AO functions, and returns NULL otherwise.
 * qtaim_wfn_set_edf_primitives and qtaim_wfn_set_cumulant_modes return QTAIM_ERR_ARG for such values and leave the
 * handle as it was. */
QTAIM_API qtaim_wfn *qtaim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_center_0based,
    const int32_t *prim_keith_type,
    const int32_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

/* "Caveman" geometry-only molecular constructor (d = 0):
 * Given ONLY atomic charges Z[n_atoms] and Cartesian coordinates atom_xyz[3*n_atoms] in bohr
 * (with net_charge = 0 and multiplicity = 0 selecting neutral lowest spin automatically),
 * builds a tight-nucleus Spherical-Harmonic GTO basis, evaluates analytical McMurchie-Davidson
 * 1e/2e integrals, solves RHF/ROHF SCF with direct J/K (no nao^4 storage; exact 1e for N_e = 1), and returns
 * qtaim_wfn*, or NULL if the SCF did not converge. */
QTAIM_API qtaim_wfn *qtaim_wfn_from_caveman(
    qtaim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out);

/* Attach AIMAll / ECP <EDF> core electron density primitives:
 * rho_EDF(r) = sum_k edf_coeff[k] * |r - R_{edf_atom[k]}|^0 * x^lx y^ly z^lz exp(-edf_exp[k] |r - R|^2) */
QTAIM_API int32_t qtaim_wfn_set_edf_primitives(
    qtaim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff);

QTAIM_API int32_t qtaim_wfn_set_cumulant_modes(
    qtaim_wfn *wfn,
    int32_t n_modes,
    const double *mode_lambdas,
    const double *mode_ao_mats);

QTAIM_API int32_t qtaim_wfn_set_1e_exact_cumulant(qtaim_wfn *wfn);
/* Exchange cumulant -sum_spin |gamma_spin(r1, r2)|^2 of the single determinant fixed by the occupations (and, for
 * handles from a spin-labelled .wfx or qtaim_wfn_from_caveman, the orbital spins): occupations 0 or 2 (within 1e-6), at most one
 * singly occupied orbital without a spin label, or spin-labelled orbitals of occupation 0 or 1. Anything else
 * (fractional occupations, several unlabelled singly occupied orbitals) returns QTAIM_ERR_UNSUPPORTED and leaves
 * the handle at QTAIM_XC_UNAVAILABLE. The orbitals must be orthonormal within each spin; this call does not test it.
 * A handle withheld for a reason the occupations do not show (spin-orbit spinors, spinor channel rows,
 * non-orthonormal orbitals, unreadable pair data in the file) refuses this call as well. A refused call leaves a
 * handle with an exact 2-RDM unchanged. qtaim_wfn_set_1e_exact_cumulant refuses more than one electron.
 * qtaim_wfn_set_cumulant_modes is taken at the caller's word; with n_modes = 0 it asks for Hartree only.
 * While a handle is unavailable, qtaim_wfn_xc_info reports QTAIM_XC_UNAVAILABLE and every IQA request returns
 * QTAIM_ERR_UNSUPPORTED; explicit qtaim_wfn_set_cumulant_modes or qtaim_wfn_set_active_2rdm supply a pair density.
 * A handle from qtaim_wfn_create_gto with more than one electron carries no cumulant (QTAIM_XC_NONE, Hartree only)
 * until one is set. */
QTAIM_API int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized)
 * Non-finite matrices, a 2-RDM trace that is neither of the two (to 1e-6 relative), or 2 n_inact + N_act differing
 * from the electron count of the handle by more than 1e-3 are refused with QTAIM_ERR_UNSUPPORTED; a handle without
 * an earlier exact 2-RDM is then unavailable. */
QTAIM_API int32_t qtaim_wfn_set_active_2rdm(
    qtaim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem);

/* Unified loader for classic .wfn, arbitrary-width free-form Wide-WFN, and .wfx / QTAIM-WFX-3.0:
 * automatically computes analytic primitive overlap S and verifies MO/NO orthonormality
 * (detecting and repairing third-party f/g/h shell permutations when present).
 * Files with small-component (four-component) spinor blocks are refused with QTAIM_ERR_UNSUPPORTED: the scalar
 * orbitals hold the large component only. Two-component spinor files load (density and kinetic energy), but unless
 * the Hamiltonian is spin free and the shells are closed (or a spin-free file carries <Active 2-RDMs>) the handle is
 * QTAIM_XC_UNAVAILABLE. So is any file whose occupations, <Molecular Orbital Spin Types>, alpha/beta electron
 * counts and <Active 2-RDMs> do not determine the pair density (see qtaim_wfn_set_rhf_exchange_cumulant); an
 * <Active 2-RDMs> section with values missing, non-finite or inconsistent is such a case.
 * Incomplete one-particle data are refused with QTAIM_ERR_PARSE: a block with too few or too many or non-finite
 * values, a block opened and not closed, a .wfn without END DATA, an extended .wfx without <End of WFX File>, or a
 * handle whose electron count differs from <Number of Electrons> by more than 1e-3. A file without the optional
 * markers that is cut exactly between blocks cannot be recognised. In spin-free X2C files the orbitals give the
 * determinant and its exchange, but G and E_IQA use non-relativistic operators: E_IQA is not the source energy.
 * Known limits: a self-consistent .wfx that stores a density as non-orthonormal rows (for instance a picture-change
 * corrected density) is refused with QTAIM_ERR_PARSE, because the electron count is compared with the sum of the row
 * occupations. In a .wfn the mark of an unavailable pair density is the line after END DATA: a file cut there, or
 * rewritten by a tool that stops at END DATA, loads with exchange if its occupations look like a determinant.
 * Orthonormality is judged to 1e-3. */
QTAIM_API qtaim_wfn *qtaim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

QTAIM_API qtaim_wfn *qtaim_wfn_load_wfx(const char *wfx_path, int32_t *status_out);

/* Export free-form Wide-WFN (no Fortran *** column overflow) and QTAIM-WFX-3.0 */
QTAIM_API int32_t qtaim_wfn_write_wide_wfn(const qtaim_wfn *wfn, const char *path);
QTAIM_API int32_t qtaim_wfn_write_wfx3(const qtaim_wfn *wfn, const char *path);

QTAIM_API int32_t qtaim_wfn_nao(const qtaim_wfn *wfn);
QTAIM_API int32_t qtaim_wfn_natoms(const qtaim_wfn *wfn);
QTAIM_API double  qtaim_wfn_nelec(const qtaim_wfn *wfn);
QTAIM_API void    qtaim_wfn_destroy(qtaim_wfn *wfn);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_WFN_H */

/* ==================== END include/qtaim/wfn.h ==================== */

/* ==================== BEGIN include/qtaim/ints.h ==================== */
/*
 * qtaim/ints.h — Analytical McMurchie-Davidson 1e/2e Integrals, DF, & Providers
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_INTS_H
#define QTAIM_INTS_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 4. Native Analytical McMurchie-Davidson 1e & 2e Molecular Integrals
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_md_int1e(
    const qtaim_wfn *wfn,
    double *S_out,     /* [nao * nao] nullable */
    double *T_out,     /* [nao * nao] nullable */
    double *Vnuc_out); /* [nao * nao] nullable */

QTAIM_API int32_t qtaim_md_int2e_full(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double *eri_out);  /* [nao * nao * nao * nao] chemists' (mu nu | kappa lambda) */

/* Shell-based integral handle. AOs sharing a centre, an angular momentum and an exponent list form a shell; the
 * handle holds the Hermite expansion of every primitive pair (memory O(nao^2)) and is read-only after creation, so
 * one handle may serve concurrent calls. Returns NULL for l > 8 or on allocation failure. */
typedef struct qtaim_ints qtaim_ints;

/* Screening threshold tau (hartree). A shell quartet is skipped when its Cauchy-Schwarz bound Q_ab Q_cd (J/K builds:
 * times the largest density element it multiplies) is below tau, and primitive quartets are skipped whose bounds sum
 * to less than tau per integral. For the dense integrals every element is therefore within about 2 tau of the
 * unscreened one, up to rounding. tau = 0 skips nothing. */
#define QTAIM_INTS_TAU_DEFAULT 1e-13

typedef struct qtaim_ints_stats {
    int64_t n_quartets;       /* unique shell quartets (J/K: summed over batches, same count) */
    int64_t n_screened;       /* shell quartets skipped */
    int64_t n_prim_screened;  /* primitive quartets skipped inside evaluated shell quartets */
    double  screened_bound;   /* largest bound of any skipped shell quartet */
    char    provider[40];     /* who computed the integrals: "internal" or "name version" */
} qtaim_ints_stats;

QTAIM_API qtaim_ints *qtaim_ints_create(const qtaim_wfn *wfn);
QTAIM_API void        qtaim_ints_destroy(qtaim_ints *ints);
QTAIM_API int32_t     qtaim_ints_nao(const qtaim_ints *ints);
QTAIM_API int32_t     qtaim_ints_nshells(const qtaim_ints *ints);

/* ao_out: nullable [nfunc] AO indices of the shell (not necessarily contiguous) */
QTAIM_API int32_t qtaim_ints_shell(
    const qtaim_ints *ints,
    int32_t shell,
    int32_t *l_out,
    int32_t *nfunc_out,
    int32_t *nprim_out,
    int32_t *ao_out);

/* Q_out[nshells * nshells]: |(ab|cd)| <= Q[a,b] Q[c,d] for all functions of the shells */
QTAIM_API int32_t qtaim_ints_schwarz(const qtaim_ints *ints, double *Q_out);

/* All integrals, eri_out[nao^4], threaded through ctx; results are bit-identical for any thread count */
QTAIM_API int32_t qtaim_ints_eri_dense(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    double tau,
    double *eri_out,
    qtaim_ints_stats *stats_out /* nullable */);

/* Direct builds without nao^4 storage: J[d][mn] = sum_kl (mn|kl) D[d][kl], K[d][mn] = sum_kl (mk|nl) D[d][kl] for
 * n_dm densities, row-major [n_dm * nao * nao], D not necessarily symmetric. Screening uses the density elements a
 * quartet multiplies; tau bounds each skipped quartet, so the error of an element of J or K is a sum of such terms.
 * Bit-identical for any thread count. Memory: threads x (2 n_dm nao^2 + one quartet) beyond the handle. */
QTAIM_API int32_t qtaim_ints_jk(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,                  /* nullable */
    double *K_out,                  /* nullable */
    qtaim_ints_stats *stats_out);   /* nullable */

/* Two- and three-centre Coulomb integrals over an auxiliary basis supplied by the caller (any qtaim_wfn, turned
 * into a handle with qtaim_ints_create): V_out[naux * naux] = (P|Q), out[nao * nao * naux] = (mn|P). Unscreened. */
QTAIM_API int32_t qtaim_ints_2c(const qtaim_ints *aux, double *V_out);
QTAIM_API int32_t qtaim_ints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out);

/* Density fitting in the Coulomb metric, (mn|kl) ~ sum_Q B[mn Q] B[kl Q]. The metric, scaled to unit diagonal, is
 * factorised by pivoted Cholesky; auxiliary functions whose pivot does not exceed lindep (> 0) are dropped as
 * linearly dependent and counted. The fitting error is measured exactly: residual r_mn = (mn|mn) - sum_Q B[mn Q]^2
 * (>= 0 up to rounding) bounds every element, |(mn|kl) - fit| <= sqrt(r_mn r_kl) <= max_residual.
 * Memory: nao^2 naux doubles. */
#define QTAIM_DF_LINDEP_DEFAULT 1e-12

typedef struct qtaim_df qtaim_df;

typedef struct qtaim_df_report {
    int32_t n_aux;                  /* auxiliary functions supplied */
    int32_t n_fit;                  /* kept; n_aux - n_fit were dropped as linearly dependent */
    double  smallest_pivot;         /* smallest kept pivot of the unit-diagonal metric */
    double  largest_dropped_pivot;  /* 0 if none was dropped */
    double  max_residual;           /* hartree */
    double  min_residual;           /* negative values show the rounding level */
} qtaim_df_report;

QTAIM_API qtaim_df *qtaim_df_create(
    qtaim_ctx *ctx,
    const qtaim_ints *orb,
    const qtaim_ints *aux,
    double lindep,
    qtaim_df_report *report_out /* nullable */);
QTAIM_API void    qtaim_df_destroy(qtaim_df *df);
QTAIM_API int32_t qtaim_df_residual(const qtaim_df *df, double *residual_out /* [nao * nao] */);
/* as qtaim_ints_jk, with the fitted integrals */
QTAIM_API int32_t qtaim_df_jk(
    qtaim_ctx *ctx,
    const qtaim_df *df,
    int32_t n_dm,
    const double *D,
    double *J_out,   /* nullable */
    double *K_out);  /* nullable */

/* The Boys function as the engine evaluates it: F_out[m_max + 1] = F_0..F_m_max(T), T >= 0, for m_max up to four
 * times the largest l in the handle, to better than 1e-14 relative (table with a bounded Taylor remainder below
 * T = 36, erf and upward recursion above). */
QTAIM_API int32_t qtaim_ints_boys(const qtaim_ints *ints, int32_t m_max, double T, double *F_out);

/* S, T and V_ne (each [nao * nao], nullable) from the handle's provider */
QTAIM_API int32_t qtaim_ints_int1e(const qtaim_ints *ints, double *S_out, double *T_out, double *Vnuc_out);

/* Optional external providers of the shell integrals. The internal engine is the default and the reference; a
 * provider is used only by a handle created with qtaim_ints_create_with_provider, and never as a fallback. The
 * library links none: a provider is a table of functions, filled by the caller or by the init symbol of a shared
 * library loaded explicitly with qtaim_ints_provider_load. Handles with a provider serve int1e, eri_shells,
 * schwarz, eri_dense and jk (shell-level screening only); two-/three-centre integrals and density fitting are
 * internal and refuse such handles.
 *
 * Contract. Function f of a shell is sum_k sum_c weights[(k * nfunc + f) * ncart + c] x^lx y^ly z^lz
 * exp(-exponents[k] r^2), r from center, ncart = (l+1)(l+2)/2 monomials with lx descending, then ly descending; all
 * normalisation is in the weights. Integral blocks are row-major in shell function order: pair_1e writes [na * nb]
 * blocks (nullable), eri_shells writes (ab|cd) into [na * nb * nc * nd]. Both must be callable concurrently on one
 * state and deterministic, and return QTAIM_OK or an error code. create returns NULL and sets *status on failure;
 * the views are valid only during the call. */
#define QTAIM_INTS_PROVIDER_ABI 1u

typedef struct qtaim_ints_shell_view {
    int32_t       l, nfunc, nprim;
    double        center[3];
    const double *exponents;   /* [nprim] */
    const double *weights;     /* [nprim * nfunc * ncart] */
} qtaim_ints_shell_view;

typedef struct qtaim_ints_provider {
    uint32_t    abi_version;   /* QTAIM_INTS_PROVIDER_ABI */
    const char *name;
    const char *version;
    void *(*create)(int32_t n_shells, const qtaim_ints_shell_view *shells, int32_t n_atoms, const double *atomic_Z,
                    const double *atom_xyz, int32_t *status);
    void (*destroy)(void *state);
    int32_t (*pair_1e)(const void *state, int32_t a, int32_t b, double *S, double *T, double *Vnuc);
    int32_t (*eri_shells)(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out);
} qtaim_ints_provider;

typedef int32_t (*qtaim_ints_provider_init_fn)(qtaim_ints_provider *provider_out);
typedef struct qtaim_ints_provider_dso qtaim_ints_provider_dso;

/* init_symbol NULL: "qtaim_ints_provider_init". Unload only after every handle using the provider is destroyed. */
QTAIM_API qtaim_ints_provider_dso *qtaim_ints_provider_load(
    const char *dso_path,
    const char *init_symbol,
    qtaim_ints_provider *provider_out,
    int32_t *status_out);
QTAIM_API void qtaim_ints_provider_unload(qtaim_ints_provider_dso *dso);

QTAIM_API qtaim_ints *qtaim_ints_create_with_provider(
    const qtaim_wfn *wfn,
    const qtaim_ints_provider *provider,
    int32_t *status_out /* nullable */);
QTAIM_API const char *qtaim_ints_provider_name(const qtaim_ints *ints);

/* (ab|cd) of one shell quartet, row-major out[na * nb * nc * nd] in the AO order of qtaim_ints_shell */
QTAIM_API int32_t qtaim_ints_eri_shells(
    const qtaim_ints *ints,
    int32_t a,
    int32_t b,
    int32_t c,
    int32_t d,
    double *out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_INTS_H */

/* ==================== END include/qtaim/ints.h ==================== */

/* ==================== BEGIN include/qtaim/jet.h ==================== */
/*
 * qtaim/jet.h — Analytic AO/Density Jets & 3D Punctured-Maxwell Fields
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_JET_H
#define QTAIM_JET_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 5. Analytic Density, Gradient, Hessian, Kinetic (G, K), & Lagrangian Jets
 * ------------------------------------------------------------------------- */
/* Every basis function and its derivatives at one point, to order deriv_order = 0 .. QTAIM_AO_JET_MAX_ORDER:
 * ao_out[comp * nao + mu] for comp < QTAIM_AO_JET_NCOMP(deriv_order), nao = qtaim_wfn_nao(wfn). Components are ordered
 * by total order, then by the power of d/dx descending, then of d/dy descending (value; x, y, z; xx, xy, xz, yy, yz,
 * zz; xxx, xxy, xxz, ...): component (lx, ly, lz) is QTAIM_AO_JET_INDEX(lx, ly, lz) (CONVENTIONS.md Section 4.5).
 * The components of orders 0 to 2 are computed as for deriv_order 2 whatever the order asked for (the same bits under
 * the floating-point model of Section 4.6). Orders 3 to 6 are new in 1.8.0. This function makes no precision
 * judgement: QTAIM_OK says nothing about how many digits survive where terms cancel (qtaim_eval_density_jet judges the
 * density's derivatives). QTAIM_ERR_ARG, with nothing written, for a NULL pointer or deriv_order outside the range. */
QTAIM_API int32_t qtaim_eval_ao_jet(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *ao_out);

/* The density and its derivatives of order 0 to 2, and G and K, at many points (K - G = -lap rho / 4). It makes no
 * precision judgement and cannot see cancellation across orbital coefficients: a density from a .wfn or .wfx file can
 * lose every digit there with QTAIM_OK. qtaim_eval_density_jet judges the density's derivatives. */
QTAIM_API int32_t qtaim_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t need_kin,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out,
    double *G_out,
    double *K_out);

/* The density rho = sum_i n_i |psi_i|^2, with <EDF> core densities, and its derivatives at one point, to order
 * deriv_order = 0 .. QTAIM_AO_JET_MAX_ORDER, judged by a bound of their rounding error (CONVENTIONS.md Section 4.6):
 * rho_out[comp] for comp < QTAIM_AO_JET_NCOMP(deriv_order), in the order of QTAIM_AO_JET_INDEX. Orders 0 to 2 are the
 * bits of qtaim_eval_density_batch; as there, orbitals with |occupation| < 1e-16 are left out, of rho_out and of
 * bound_out alike. The identity of bits, with the batch and between the orders asked, needs floating point evaluated
 * expression by expression (CONVENTIONS.md Section 4.6): compile the library or its amalgamation with
 * -ffp-contract=off, not as gnu17 with -march=native, which contracts across statements. Under icx the sources set
 * precise floating point themselves.
 *   bound_out (nullable, same size) bounds each |computed - exact|, to first order in DBL_EPSILON / 2, from the basis
 *     functions through the orbital contraction and the product rule. The stored weights, exponents and coefficients are
 *     taken as exact; underflow is not included. Section 4.6 gives the condition under which the underflow of one
 *     basis-function term stays below the floor; the contraction and the product rule can magnify it beyond.
 *   estimate_out (nullable, same size) is the same with less charged to each term. It is NOT a bound: errors exceed it.
 *   imprecise_out (nullable) has bit n set when order n is imprecise: some derivative of order n or its bound is not
 *     finite, or some bound is above both sqrt(DBL_EPSILON) times the size of order n and QTAIM_DENSITY_JET_FLOOR. The
 *     size of an order is the Frobenius norm of all its derivatives at the point. An order that vanishes as a whole, its
 *     size not above the same norm of its bounds (as at a critical point, an inversion centre or a node), is judged also
 *     against T_m QTAIM_DENSITY_JET_LENGTH^(m - n) for the higher orders m that keep their digits, T_m their sizes.
 * Returns QTAIM_OK, or QTAIM_ERR_PRECISION with every output written when some order up to deriv_order is imprecise;
 * QTAIM_ERR_ARG, with nothing written, for a NULL wfn, xyz or rho_out, deriv_order outside the range or a coordinate
 * that is not finite; QTAIM_ERR_NOMEM. */
QTAIM_API int32_t qtaim_eval_density_jet(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *bound_out,
    double *estimate_out,
    int32_t *imprecise_out);


/* -------------------------------------------------------------------------
 * 7. Analytical Boys-Hermite / McMurchie-Davidson 3D Punctured-Maxwell Fields
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_eval_maxwell_fields_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_iqa_A_out);

/* -------------------------------------------------------------------------
 * 7b. 4D G_chem Spinor-Shell Jet Engine (l0, lx, ly, lz), order <= 4
 *     Zero _Complex, zero redundant L x S padding, 16-wide SoA tiles
 * ------------------------------------------------------------------------- */
#define QTAIM_JET4D_MAX_ORDER 4
#define QTAIM_JET4D_NCOMP_3D  35
#define QTAIM_JET4D_NCOMP_4D  70
#define QTAIM_JET4D_TILE      16
#define QTAIM_JET4D_AR2_CUT   42.0

#define QTAIM_JET4D_NCOMP4(d) (((d) + 1) * ((d) + 2) * ((d) + 3) * ((d) + 4) / 24)
#define QTAIM_JET4D_INDEX_3D(lx, ly, lz) QTAIM_AO_JET_INDEX(lx, ly, lz)
#define QTAIM_JET4D_INDEX_4D(l0, lx, ly, lz)                                                              \
    (((((l0) + (lx) + (ly) + (lz)) == 0) ? 0 : QTAIM_JET4D_NCOMP4((l0) + (lx) + (ly) + (lz) - 1)) +       \
     (((l0) == 0) ? 0 : (QTAIM_AO_JET_NCOMP((l0) + (lx) + (ly) + (lz)) -                                  \
                         QTAIM_AO_JET_NCOMP((lx) + (ly) + (lz)))) +                                       \
     (((ly) + (lz)) * ((ly) + (lz) + 1) / 2 + (lz)))

QTAIM_STATIC_ASSERT(QTAIM_AO_JET_NCOMP(QTAIM_JET4D_MAX_ORDER) == QTAIM_JET4D_NCOMP_3D, "3D 4th-order jet has 35 slots");
QTAIM_STATIC_ASSERT(QTAIM_JET4D_NCOMP4(QTAIM_JET4D_MAX_ORDER) == QTAIM_JET4D_NCOMP_4D, "4D 4th-order jet has 70 slots");
QTAIM_STATIC_ASSERT(QTAIM_JET4D_INDEX_4D(4, 0, 0, 0) == 69, "4D jet last slot is 69");

typedef struct qtaim_spinor4c_spec {
    const qtaim_wfn *wfn_L;       /* Large-component AO basis (required) */
    const qtaim_wfn *wfn_S;       /* Small-component AO basis (nullable for 2c/1c limit; zero LxS padding) */
    int32_t          n_spinors;   /* Number of 4-spinors (>= 1) */
    int32_t          max_l0;      /* Max x^0 = ct derivative order in 0..4 (0 -> 35 slots, >0 -> 70 slots) */
    int32_t          deriv_order; /* Max total derivative order in 0..4 */
    double           c_light;     /* Speed of light in a.u. (<= 0 uses QTAIM_C_AU) */
    const double    *occ;         /* [n_spinors] occupations */
    /* [(max_l0 + 1) * n_spinors * 4 * nao_L]: q=0..3 = (Re La, Im La, Re Lb, Im Lb) */
    const double    *C_L;
    /* nullable [(max_l0 + 1) * n_spinors * 4 * nao_S]: q=0..3 = (Re Sa, Im Sa, Re Sb, Im Sb) */
    const double    *C_S;
} qtaim_spinor4c_spec;

typedef struct qtaim_jet4d_obs {
    double J0;               /* Dirac electron density sum_p n_p psi_p^+ psi_p */
    double grad_J0[3];       /* AIM gradient field nabla J0 */
    double J4[4];            /* 4-current (c * J0, J_x, J_y, J_z), J = c sum_p n_p psi_p^+ alpha psi_p */
    double gordon_conv[3];   /* Gordon convection current Im(psi_L^+ grad psi_L - psi_S^+ grad psi_S) */
    double gordon_M[3];      /* Spin magnetization M = 0.5 sum_p n_p psi_p^+ beta Sigma psi_p */
    double gordon_curl_M[3]; /* curl(M) */
    double gordon_P[3];      /* Gordon polarization P = (1/(2c)) (-i psi^+ beta alpha psi) */
    double gordon_dt_P[3];   /* c * partial_{x0} P (zero when max_l0 == 0) */
    double K_re[9];          /* Re K_{ij} = Re sum_p n_p (d_i psi_p)^+ (d_j psi_p) */
    double K_im[9];          /* Im K_{ij} = Im sum_p n_p (d_i psi_p)^+ (d_j psi_p) */
    double Pi_re[3];         /* Re Pi_i = Re sum_p n_p psi_p^+ (d_i psi_p) = 0.5 * grad_J0[i] */
    double Pi_im[3];         /* Im Pi_i = Im sum_p n_p psi_p^+ (d_i psi_p) */
} qtaim_jet4d_obs;

QTAIM_STATIC_ASSERT(sizeof(qtaim_jet4d_obs) == 47 * sizeof(double), "qtaim_jet4d_obs packed 47 doubles");

/* Evaluate 4D spacetime spinor-shell jets at spatial points xyz_pts[3 * n_pts].
 * When max_l0 == 0, J0_jet_out / bound_out have 35 spatial slots per point;
 * when max_l0 > 0, J0_jet_out / bound_out have 70 spacetime slots per point. */
QTAIM_API int32_t qtaim_eval_spinor4c_jet_batch(
    qtaim_ctx *ctx,
    const qtaim_spinor4c_spec *spec,
    qtaim_int n_pts,
    const double *xyz_pts,
    double *J0_jet_out,
    qtaim_jet4d_obs *obs_out,
    double *bound_out,
    uint64_t *mask_out);

/* Evaluate harmonic time-dependent 4c spinors psi_p(x0, r) = sum_{m=0}^{n_modes-1} exp(-i omega_m x0) phi_{p,m}(r)
 * at spacetime points xyzt_pts[4 * n_pts] = (x0 = c*t, x, y, z).
 * C_L_modes has layout [(n_spinors * n_modes) * 4 * nao_L], C_S_modes [(n_spinors * n_modes) * 4 * nao_S]. */
QTAIM_API int32_t qtaim_eval_spinor4c_harmonic_jet_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn_L,
    const qtaim_wfn *wfn_S,
    int32_t n_spinors,
    int32_t n_modes,
    int32_t max_l0,
    int32_t deriv_order,
    double c_light,
    const double *occ,
    const double *omega_x0,
    const double *C_L_modes,
    const double *C_S_modes,
    qtaim_int n_pts,
    const double *xyzt_pts,
    double *J0_jet_out,
    qtaim_jet4d_obs *obs_out,
    double *bound_out,
    uint64_t *mask_out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_JET_H */

/* ==================== END include/qtaim/jet.h ==================== */

/* ==================== BEGIN include/qtaim/topology.h ==================== */
/*
 * qtaim/topology.h — Critical Points, Bond Paths, & 4D Sylvester Inertia
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_TOPOLOGY_H
#define QTAIM_TOPOLOGY_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 6. Critical Points, Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
/* Newton refinement of one critical point from seed_xyz, followed by the sampled local test (the "certify" in these
 * two names is historical). Returns QTAIM_OK when the iteration converged (Newton step below 1e-8 bohr). Returns
 * QTAIM_ERR_CONVERGE when it did not; cp_out then holds the last iterate, with local_test_passed = 0 and
 * krawczyk_radius = -1, and its type does not describe a critical point. Other negative values leave cp_out
 * untouched. krawczyk_box_halfwidth <= 0 selects 1e-4 bohr. No threshold is absolute in the density: convergence is
 * judged on the step, rank relative to the largest Hessian eigenvalue (1e-10). */
QTAIM_API int32_t qtaim_refine_and_certify_cp(
    const qtaim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    qtaim_cp *cp_out);

QTAIM_API int32_t qtaim_certify_cp_flat(
    const qtaim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    double *out_buf14);

/* -------------------------------------------------------------------------
 * Critical-point search of a molecular density
 *
 * A sampled multistart Newton search (seeds from the geometry, from the points already found, and from a
 * deterministic low-discrepancy sequence in a box about the nuclei), refined in rounds. It carries no completeness
 * guarantee: points can be missed. The Poincare-Hopf sum n - b + r - c of the points found is reported as computed.
 * When the superlevel set rho >= rho_floor is compact (the density is below rho_floor outside a box), with every
 * critical point in it listed and none degenerate, the sum is the Euler characteristic of the region rho >= rho_floor,
 * which is 1 when that region is a ball, as for most molecules. A density with zero surfaces,
 * as one orbital that a diffuse basis makes change sign far out (H2+ in aug-cc-pVQZ: two maxima of 5.5e-10 beyond a
 * closed zero surface), splits the region, and the sum is then that of its parts: QTAIM_CPS_SEPARATE_REGIONS says that
 * no listed bond point joins all the listed maxima (each path is followed for at most 4000 steps of at most 0.3 bohr,
 * so a maximum more than about 1200 bohr along a path is not joined, and a path from a bond point that leaves the
 * search box or reaches no listed maximum joins nothing), and qtaim_cp_regions numbers the regions. So a sum other
 * than 1 means points are missing (or lie outside the box or are degenerate), the superlevel set is not compact, or
 * rho >= rho_floor is not a ball; a sum of 1 does not show that none are missing. The local_test_passed member of
 * qtaim_cp is a contraction test sampled at 27 points of a small box, not an interval proof. The result is the same
 * for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum qtaim_cp_search_flag {
    QTAIM_CPS_PH_MISMATCH        = 1,  /* n - b + r - c != 1 */
    QTAIM_CPS_TRUNCATED          = 2,  /* more points found than max_cps */
    QTAIM_CPS_DEGENERATE_POINTS  = 4,  /* rank < 3 zeros of grad rho were reached; not listed or counted */
    QTAIM_CPS_LOCAL_TEST_FAILED  = 8,  /* some listed points fail the sampled contraction test */
    QTAIM_CPS_STILL_FINDING      = 16, /* the last round still added points */
    QTAIM_CPS_BELOW_FLOOR_ZEROS  = 32, /* zeros of grad rho below rho_floor were reached and discarded */
    QTAIM_CPS_DENSITY_AT_BOX     = 64, /* rho >= rho_floor on a face of the box: points may lie outside it */
    QTAIM_CPS_SOURCE_FAILED      = 128, /* the density callback failed: nothing else in the report is a result */
    QTAIM_CPS_SEPARATE_REGIONS   = 256  /* no listed bond point joins all the listed maxima into one region, as far as
                                         * the paths from them reach listed maxima inside the box */
};

typedef struct qtaim_cp_search_options {
    double  rho_floor;    /* points of lower density are not reported; <= 0 selects 1e-10 */
    double  box_margin;   /* search box margin beyond the nuclei in bohr; <= 0 selects 12 */
    int32_t max_rounds;   /* refinement rounds after the geometric round; <= 0 selects 6 */
    int32_t reserved;     /* set to 0 */
} qtaim_cp_search_options;

typedef struct qtaim_cp_search_report {
    int32_t status_flags;       /* OR of enum qtaim_cp_search_flag */
    int32_t n_found;            /* non-degenerate points found */
    int32_t n_written;          /* points stored in cps_out */
    int32_t counts_nbrc[4];     /* over all n_found points */
    int32_t euler;              /* n - b + r - c of those counts */
    int32_t n_degenerate;       /* distinct degenerate zeros reached; a continuum of them gives many */
    int32_t n_local_test_failed;
    int32_t rounds;             /* refinement rounds run */
    int32_t n_new_last_round;   /* non-degenerate points first reached in the last round */
    int32_t source_status;      /* the callback's status when QTAIM_CPS_SOURCE_FAILED is set, else 0 */
    int64_t n_seeds;            /* Newton iterations started (seeds at or above the floor) */
    int64_t n_unconverged;
    int64_t n_left_region;      /* left the box or fell far below the floor */
    int64_t n_below_floor;      /* converged below the floor and discarded */
    double  rho_floor;
    double  box_lo[3];
    double  box_hi[3];
    double  box_face_rho_max;   /* largest density sampled on a 41 x 41 mesh of each box face */
} qtaim_cp_search_report;

/* A real density seen by the search. eval writes rho at xyz, and for deriv_order 2 also grad[3] and the row-major
 * hess[9] (both NULL for deriv_order 0); it returns QTAIM_OK or a negative status. The values must be finite wherever
 * it is called in the box: a value that is not counts as a failure with QTAIM_ERR_RANGE. A failure ends the search: that
 * status is returned (QTAIM_ERR_ARG for a positive one) and report carries QTAIM_CPS_SOURCE_FAILED, which tells a
 * callback's QTAIM_ERR_RANGE or QTAIM_ERR_CONVERGE apart from the search's own. It is called concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic.
 * The centres (usually the nuclei, at least one) fix the search box and the geometric seeds. */
typedef int32_t (*qtaim_density_jet_fn)(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                        double *rho, double grad[3], double hess[9]);

typedef struct qtaim_density_source {
    qtaim_density_jet_fn eval;
    void           *user;
    qtaim_int       n_scratch;
    int32_t         n_centers;
    int32_t         n_extra_seeds;   /* optional further seeds */
    int32_t         n_mirror_planes; /* optional symmetry planes (r - mirror_point) . n = 0 of the caller, used only for
                                      * seeding; qtaim_search_critical_points takes none from a wavefunction in 1.7.1 */
    int32_t         reserved;        /* set to 0 */
    const double   *center_xyz;      /* [3 * n_centers] */
    const double   *extra_seed_xyz;  /* [3 * n_extra_seeds] */
    const double   *mirror_point;    /* [3] */
    const double   *mirror_normals;  /* [3 * n_mirror_planes], unit vectors */
} qtaim_density_source;

/* As qtaim_search_critical_points, for any density source */
QTAIM_API int32_t qtaim_search_critical_points_source(
    qtaim_ctx *ctx,
    const qtaim_density_source *source,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report);

/* options may be NULL. Returns QTAIM_OK, QTAIM_ERR_RANGE if truncated, else QTAIM_ERR_CONVERGE if the Poincare-Hopf
 * sum is not 1; in all three cases cps_out (up to max_cps points, in order of discovery) and report are filled.
 * Past the argument checks report is always written (zeroed first); on any other failure it holds no result, and
 * cps_out is not written. */
QTAIM_API int32_t qtaim_search_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report);

/* Flat form for foreign-function callers: cps_out14[14 * max_cps] as qtaim_certify_cp_flat; report_out20 =
 * {status_flags, n_found, n_written, n, b, r, c, euler, n_degenerate, n_local_test_failed, rounds, n_new_last_round,
 *  n_seeds, n_unconverged, n_left_region, n_below_floor, rho_floor, box_lo_x, box_hi_x, box_face_rho_max} */
QTAIM_API int32_t qtaim_search_critical_points_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20);

/* The regions of rho >= rho_floor as the listed bond points show them: two maxima at or above the floor share a region
 * when both rising paths from a listed bond point at or above the floor end on them, directly or through other maxima,
 * without falling below rho_floor at the points where it is tested: the density is sampled at the start, the middle and
 * the end of each step, so a zero of the density that lies between two samples is not detected. A path follows steepest
 * ascent for at most 4000 steps of at most 0.3 bohr and, where
 * that stalls on a saddle (as along a symmetry axis into a ring point), goes on along an ascending eigenvector; a
 * maximum more than about 1200 bohr along a path is therefore not joined (in the search QTAIM_CPS_SEPARATE_REGIONS is
 * set, and qtaim_cp_regions returns QTAIM_ERR_CONVERGE). Each maximum's capture ball (at most 0.01 bohr) is shrunk on
 * 26 sample directions and checked at three interior points of the capture segment to stay at or above rho_floor; a
 * narrower below-floor feature missing those samples is a limit. Separate regions mean that no listed bond point joins
 * them: the density may fall below the floor between them, as across a zero surface, a bond point may be missing from
 * the list, or a path may not reach its maximum.
 *   cps[n_cps]: critical points of this density as the search lists them (xyz, rho and type are read; coordinates must
 *     be finite, within 1e6 bohr of the origin, and at least 1e-4 bohr apart, and rho must be finite);
 *   region_out[n_cps]: for a maximum at or above the floor its region, numbered from 0 in the order of the first maximum
 *     of each; for a bond point at or above the floor whose paths both end on such maxima, their region; else -1;
 *   n_regions_out: the number of regions.
 * rho_floor <= 0 selects 1e-10; give the floor of the search. Returns QTAIM_OK; QTAIM_ERR_CONVERGE, with every output
 * written, when a path from a bond point at or above the floor ends on no listed maximum, so that regions may be counted
 * apart; or, with nothing written, QTAIM_ERR_ARG (NULL pointers, n_cps < 0, non-finite rho_floor or cps xyz/rho, a
 * coordinate beyond 1e6 bohr, or two cps closer than 1e-4 bohr), QTAIM_ERR_NOMEM (allocation failure), or
 * QTAIM_ERR_RANGE (a density or derivative evaluation is not finite). */
QTAIM_API int32_t qtaim_cp_regions(
    const qtaim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const qtaim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out);

/* The search above with default options. Returns the number of points stored (<= max_cps), or a negative status;
 * counts_nbrc_out and euler_out cover all points found. It does not signal a Poincare-Hopf mismatch or truncation
 * through its return value, and discards every other report flag (density at the box, failed local tests, degenerate
 * zeros, still finding, separate regions): check *euler_out, or call qtaim_search_critical_points. This search costs one to two orders of
 * magnitude more CPU time than that of libqtaim 1.6.0. */
QTAIM_API int32_t qtaim_find_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t max_cps,
    qtaim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out);

QTAIM_API int32_t qtaim_trace_bond_path(
    const qtaim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out);

/* Inertia of a symmetric n x n matrix (n <= 4) after a diagonal congruence that equilibrates it, which preserves
 * the inertia; with error bounds the decision follows a change of the units of any coordinate, without them it can
 * still depend on those units. inertia_out4 = {n_pos, n_neg, n_zero, n_undetermined}; n_zero counts rows that are exactly zero. Returns QTAIM_OK when n_undetermined is 0, else
 * QTAIM_ERR_CONVERGE with the output filled.
 * err_rowmajor (n x n, >= 0) bounds the error of each entry: a sign is decided only where the equilibrated
 * eigenvalue exceeds the norm of the equilibrated error (tol is not used). With err_rowmajor NULL there is no such
 * bound: eigenvalues within tol (<= 0 selects 1e-10) of zero, relative to the largest equilibrated one, are
 * undetermined, as are rows no larger than 64 machine epsilons of the largest entry. That is a heuristic: noise above
 * that level in an otherwise null direction is taken for curvature. */
QTAIM_API int32_t qtaim_symmetric_inertia(
    int32_t n,
    const double *a_rowmajor,
    const double *err_rowmajor,
    double tol,
    int32_t *inertia_out4);

/* qtaim_symmetric_inertia of a 4 x 4 matrix without error bounds: rank_sig_out = {n_pos + n_neg, n_pos - n_neg}.
 * Returns QTAIM_ERR_CONVERGE, with rank_sig_out filled from the decided eigenvalues, when any is undetermined. */
QTAIM_API int32_t qtaim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor,
    double eig_tol,
    int32_t *rank_sig_out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_TOPOLOGY_H */

/* ==================== END include/qtaim/topology.h ==================== */

/* ==================== BEGIN include/qtaim/basin.h ==================== */
/*
 * qtaim/basin.h — Zero-Flux Basin Integration & 3D Punctured-Maxwell Atomic Energy
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_BASIN_H
#define QTAIM_BASIN_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 8. Symmetry-Projected & C1 Zero-Flux Basin + 3D Punctured-Maxwell IQA
 * ------------------------------------------------------------------------- */
/* The whole-molecule entry points of this section (qtaim_integrate_basins, _sym, _flat, _tol, _zero_ode and
 * _zero_ode_flat) partition space among one attractor per nucleus. They return QTAIM_ERR_CONVERGE, with every output
 * written as for QTAIM_OK, when some basin is not converged (qtaim_basin_report.converged = 0): its angular tolerance
 * was not met, or some ascent ended on a density maximum of 1e-8 or more that belongs to no nucleus (a non-nuclear
 * attractor, or a maximum in the tail of a Gaussian basis; the electrons of its basin are then shared among the nuclei
 * on no topological ground: since 1.7.1 a point whose ascent ends there goes to the atom whose attractor (its density
 * maximum, which for hydrogen lies off the nucleus) is nearest to that point, on every call path, where 1.7.0 took the
 * atom whose attractor is nearest to the maximum, which rounding decides when the maximum
 * lies midway between two, as in Li2), or the capture ball of some nucleus or ghost centre cannot be verified (as at a
 * counterpoise ghost atom without a density maximum; qtaim_integrate_atom_adaptive then reports converged = 0 on every
 * atom, also where its population is not affected). qtaim_integrate_density_basins gives each such non-nuclear maximum that the critical-point search lists
 * its own basin. Before 1.7.0 these calls returned QTAIM_OK in all these cases.
 *
 * After 1.7.1 an atom whose own density maximum is below 1e-8 counts as without density of its own: what is there is
 * rounding noise of the orbitals, as at a proton far from every electron, and with more than one atom its zero-flux
 * surface follows the noise, moving the V_IQA and E_IQA of that atom and of those sharing the surface (by 2e-3 hartree
 * between noise variants of H2+ at 20 bohr, their sum, N and L stable). Its basin is not converged (with one atom or
 * more, in every basin call that reports convergence), and neither is any basin that shares a surface with it, found
 * where a ray of the basin, placing rays included, crosses into that atom's basin or back. Crossing detection is
 * sampled like the rest, and without IQA a ray ends once it is 4 bohr beyond every nucleus and the density negligible,
 * so a surface shared only farther out is not seen. The test uses the atom's own density maximum within 0.3 bohr of its
 * nucleus (searched at the atom's attractor, its nucleus, concentric and nearby-primitive shells at fixed and
 * primitive-scaled radii up to 0.3 bohr along 98 symmetric directions, and bounded local ascent inside the 0.3 bohr
 * ball; a sampled search, not a global proof), so a noise maximum further away is not flagged. A noise basin that lies entirely inside another basin is stepped over by
 * the radial probes (>= 0.3 bohr) and the sheet threshold (4e-7 electrons per steradian), even where rays cross it, and
 * is not detected, though it holds about 1e-16 electrons. No value changes.
 *
 * Symmetry shortcuts are off in 1.7.1 until they can be proven. QTAIM_SYM_MAXIMAL integrates every atom, as
 * QTAIM_SYM_C1 does, with the same numbers; n_unique_computed_out is the number of atoms, and unfold_full_orbit has
 * no effect because nothing is copied. No basin call of any kind confines its ascents to mirror planes, and no
 * attractor is symmetrised. In 1.6.0 and 1.7.0 a mirror plane, inversion or twofold or threefold axis of the nuclei
 * was accepted once the density agreed at two points near their centre; the basins of one atom could then be copied
 * onto an inequivalent one, and false mirror planes changed the basins in every mode, with QTAIM_OK. */
QTAIM_API int32_t qtaim_integrate_basins_sym(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_energy,
    int32_t sym_mode,          /* QTAIM_SYM_MAXIMAL or QTAIM_SYM_C1; the same in 1.7.1 */
    int32_t unfold_full_orbit, /* no effect in 1.7.1: every atom is integrated and written */
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

QTAIM_API int32_t qtaim_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_energy,
    qtaim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out);

QTAIM_API int32_t qtaim_integrate_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_energy,
    double *atoms_flat_out,
    double *summary_out4);

/* Radial quadrature report of one basin. The estimates cover the radial rule only; the angular estimate is in
 * qtaim_basin_report. There is no converged member: qtaim_integrate_basins_tol says it by QTAIM_ERR_CONVERGE. */
typedef struct qtaim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} qtaim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules; they do not bound the error of the surface position (lateral ascent tolerance 3e-7 bohr per
 * step). The segments of a ray are sampled every 0.3 bohr to 8 bohr, then every 30 percent of r (finer near atoms
 * more than 6 bohr from the origin); between samples they are found where two other basins meet and where
 * |grad ln rho| on the ascent has a minimum along the ray. Since 1.7.1 the points on either side of every change of
 * owner are ascended at 3e-7 bohr per step before a crossing is placed between them (1.7.0 kept the owners of its
 * coarser samples there), unless the ray's list of 2048 points fills first, which takes on the order of a hundred
 * changes of owner along one ray: its crossings then stay between owners of the coarser points, and the ray is
 * counted in n_unconverged_panels with converged 0. A segment or gap that neither shows can be missed, and so can a
 * change of surfaces narrower than the meridian scan and the quadrature nodes. Further limits:
 *  - converged does not cover radial panels accepted at the bisection limit; they are counted in
 *    n_unconverged_panels only. Changes of surfaces beyond 24 on one meridian are dropped without a flag.
 *  - L = K - G and the volume have no angular error estimate. On H2O the angular error of L(O) at tol_N 5e-5 was
 *    fifteen times the radial estimate, and volumes converge more slowly than populations.
 *  - A single ray near tangency to an interatomic surface has been seen wrong by up to 4e-4 electron per steradian.
 *  - A missing attractor is detected only where a sampled ascent ends on it, on a maximum of density 1e-8 or more
 *    over 0.5 bohr from every listed one. A listed point that is no maximum is not reliably detected. Where ascents
 *    from its capture ball go to another listed point, every basin of the call gets converged = 0; a point that only
 *    misses its maximum (0.3 bohr in a test) is accepted with converged = 1. Listed beside the maxima, a point in the
 *    vacuum gets no electrons.
 *  - An incomplete attractor list can cost about ten times the complete one before it reports converged = 0, and a
 *    very extended system (a chain of 290 bohr) can run out of ray probes and report converged = 0. */
typedef struct qtaim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_IQA; 0 without compute_iqa */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;
    int64_t n_points;
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments and rays left unresolved */
    int32_t converged;            /* 1: angular estimates met tol_N (and tol_E) within max_rays, no ray was left
                                   * unresolved (an ascent ending on a maximum of density 1e-8 or more that is not a
                                   * listed attractor, more than 16 segments, or probes exhausted), every capture
                                   * ball was verified (below), and neither is this the basin of an atom without
                                   * density of its own nor did a ray of it meet one (after 1.7.1; section 8) */
} qtaim_basin_report;

/* An ascent that comes within a capture radius of a maximum, 0.12 of the distance to the nearest other one within
 * 0.008 to 0.04 bohr, is taken to be in its basin. Each such ball is checked by ascents from sample points on its
 * sphere and reduced where one of them belongs elsewhere (a saddle inside the ball, as just after a pitchfork);
 * report.converged is 0 for every basin of the call when any ball cannot be verified, as happens at a counterpoise
 * ghost atom or a proton inside the density of a heavy neighbour; the check does not establish that every listed point
 * is a maximum. qtaim_integrate_density_basins also keeps each radius below a tenth of the distance to the nearest
 * listed saddle or minimum.
 *
 * This much reduces, and does not remove, a basin reported converged while too large. Measured on variants of a
 * three-Gaussian model with a small central basin:
 *  - the check is sampled and can miss a saddle where it knows none: saddles 0.036 bohr from the maximum, off every
 *    sample direction and with the other maxima beyond 6 bohr: qtaim_integrate_atom_adaptive (whose check the
 *    whole-molecule calls share) and qtaim_integrate_attractor_basin gave 0.010067 against 0.009175 electron,
 *    converged, estimate 5.6e-6; qtaim_integrate_density_basins gave 0.009188;
 *  - very near a bifurcation, saddles 0.0036 bohr from the maximum: qtaim_integrate_attractor_basin gave 0.003389
 *    against 0.003178 (7 percent), converged;
 *  - saddles 0.0011 bohr from the maximum: qtaim_integrate_attractor_basin and qtaim_integrate_density_basins gave
 *    0.002296 against 0.001005 (2.3 times), converged, and the same at ten times the length scale (saddles 0.011 bohr,
 *    0.002323, attractor basin). The cause of the last two is not established; the capture radius is inside the saddle
 *    distance there.
 * Maxima that are not in the list, and nuclei closer than 0.3 bohr, are not helped by the check.
 *
 * One basin: every segment of every ray from the nucleus that ascends to it. With compute_iqa ownership is followed
 * to 1e4 bohr and a ray still inside there runs to infinity; without it a ray still inside ends once it has left
 * every nucleus by 4 bohr and the density is negligible. The directions are
 * (theta, phi) about a pole towards a neighbouring atom. Each meridian is split at the polar angles where the set of
 * interatomic surfaces met by the ray changes (the ray integral has a square-root onset there) and integrated with
 * adaptive Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same rule, adaptively, until
 * the angular estimates meet tol_N electrons and, with compute_iqa, tol_E hartree, or max_rays is reached (0: first
 * mesh only). The angular estimate is the difference |Kronrod - Gauss| in phi plus that of the meridians. n_theta
 * sizes the meridian scan (one interval per 4 points, 8 to 64) and n_phi the first mesh in phi (one sector per 32
 * points, at least 2). Atomic IQA energies cover all of space exactly once: the ascent follows grad ln(rho), which
 * remains defined where rho underflows. qtaim_integrate_basins* use the same rule with tol_N = 5e-5, tol_E = 3e-3
 * and max_rays = 400000 per atom.
 *
 * max_rays limits refinement only: the first mesh is always evaluated in full, and it grows as tol_N falls (a call
 * with max_rays = 1 can take thousands of rays). n_theta and n_phi must be moderate; values near INT32_MAX overflow.
 * QTAIM_OK does not mean converged: this call and qtaim_integrate_attractor_basin return QTAIM_OK with
 * report_out->converged = 0, and say nothing when report_out is NULL. */
QTAIM_API int32_t qtaim_integrate_atom_adaptive(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_energy,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out /* may be NULL */);

/* As qtaim_integrate_atom_adaptive without IQA, for the basin of attractor target in a list of the maxima of the
 * density given by the caller (from a critical-point search): attractor_xyz[3 n_attractors]. The maxima need not
 * belong to nuclei. The list must hold them all: an ascent that reaches none is assigned to the nearest one; when
 * it ends on a maximum of density 1e-8 or more that lies over 0.5 bohr from every listed one, the point goes to the
 * listed attractor nearest to the point itself and the report has converged = 0. This includes maxima in the tail of
 * a Gaussian basis, whose basin the one-attractor-per-nucleus entry points thus share among the atoms by distance.
 * Maxima of lower density are not reported. The attractors must be finite,
 * within 1e6 bohr of the origin and 1e-4 bohr apart. An attractor within 0.3 bohr of a nucleus counts as that atom's (its
 * rays start on the nucleus and atom_out carries its charge); otherwise atom_out->nuclear_charge is 0. An atom's
 * attractor whose atom has no density maximum of 1e-8 or more within 0.3 bohr of its nucleus (searched from the
 * attractor and around the nucleus with bounded local ascent inside 0.3 bohr; section 8) leaves its basin, and every
 * basin that meets it, unconverged, with one atom or more (after 1.7.1).
 * atom_out->atom_index is target. */
QTAIM_API int32_t qtaim_integrate_attractor_basin(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out /* may be NULL */);

/* Flat form of qtaim_integrate_attractor_basin; atom_out14 and report_out9 as qtaim_integrate_atom_adaptive_flat */
QTAIM_API int32_t qtaim_integrate_attractor_basin_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* -------------------------------------------------------------------------
 * Basins of all density maxima that the critical-point search lists, nuclear or not
 *
 * qtaim_integrate_basins and the other entry points above partition space among one attractor per nucleus: where the
 * density has a non-nuclear maximum of 1e-8 or more (over 0.5 bohr from every attractor), its electrons are shared
 * among the atoms there, each point of its basin going to the atom whose attractor is nearest to that point (the
 * whole-molecule calls of section 8 then return -6 with every output written; qtaim_integrate_atom_adaptive returns
 * QTAIM_OK with converged = 0). The basin of a smaller maximum goes to the attractor nearest to that maximum, and no
 * status shows it. This call searches for the
 * critical points first and integrates one basin per (3,-3) point. The search is sampled and carries no completeness
 * guarantee: a maximum that it misses gets no basin, and its electrons go to others. closure_residual is reported as
 * computed and does not show that; the basins are left unconverged when an ascent ends on such a maximum of density
 * 1e-8 or more over 0.5 bohr from every listed one, which a sampled set of rays need not do. No IQA energies.
 * ------------------------------------------------------------------------- */
enum qtaim_density_basins_flag {
    QTAIM_DBAS_PH_MISMATCH               = 1,  /* the search's n - b + r - c != 1: points are missing */
    QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR = 2,  /* a nucleus of positive charge has no listed maximum within 0.3 bohr */
    QTAIM_DBAS_NUCLEUS_WITH_SEVERAL      = 4,  /* a nucleus has more than one listed maximum within 0.3 bohr */
    QTAIM_DBAS_NO_ROOM                   = 8,  /* more maxima than max_basins */
    QTAIM_DBAS_UNCONVERGED_BASIN         = 16  /* some basin misses its angular tolerance or has unconverged panels, or
                                                * belongs to an atom without density of its own or shares a surface with
                                                * one */
};

typedef struct qtaim_density_basins_report {
    int32_t status_flags;               /* OR of enum qtaim_density_basins_flag */
    int32_t n_attractors;               /* maxima listed by the search */
    int32_t n_nuclear;                  /* of those, within 0.3 bohr of a nucleus */
    int32_t n_non_nuclear;
    int32_t n_basins;                   /* basins written to basins_out: n_attractors, or 0 on refusal */
    int32_t n_nuclei_without_attractor;
    int32_t n_nuclei_with_several;
    int32_t n_unconverged_basins;
    double  sum_N;                      /* over the basins written */
    double  n_electrons;                /* qtaim_wfn_nelec */
    double  closure_residual;           /* sum_N - n_electrons, as computed (0 when n_basins is 0) */
    double  sum_L;
    double  max_abs_L;
    qtaim_cp_search_report search;      /* of the critical-point search */
} qtaim_density_basins_report;

/* The basins are ordered with the nuclear ones first, in atom order, then the non-nuclear ones in the order the search
 * found them; basins_out[i].atom_index is i, center is the nucleus or the maximum, and nuclear_charge is 0 for a
 * non-nuclear basin. Nuclear and non-nuclear are told apart by the 0.3 bohr rule of qtaim_integrate_attractor_basin.
 * options may be NULL; n_theta, n_phi, tol_N and max_rays apply to every basin.
 *
 * Returns QTAIM_OK; QTAIM_ERR_CONVERGE with the basins written when the Poincare-Hopf sum is not 1 or some basin is
 * not converged (status_flags tells which);
 * QTAIM_ERR_CONVERGE with n_basins = 0 when a nucleus cannot be assigned exactly one maximum or no maximum is listed;
 * QTAIM_ERR_RANGE with n_basins = 0 when max_basins is too small (QTAIM_DBAS_NO_ROOM; n_attractors gives the size)
 * or the search list was truncated; else the status of the search or of the integration, with n_basins = 0.
 * Past the argument checks report is always written (zeroed first). */
QTAIM_API int32_t qtaim_integrate_density_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    qtaim_atom_result *basins_out,       /* [max_basins] */
    qtaim_basin_report *reports_out,     /* [max_basins], may be NULL */
    qtaim_density_basins_report *report);

/* Flat form with default search options: basins_out14[14 * max_basins] as rows of qtaim_integrate_basins_flat,
 * centers_out3[3 * max_basins], reports_out9[9 * max_basins]; summary_out14 = {status_flags, n_attractors, n_nuclear,
 * n_non_nuclear, n_basins, n_nuclei_without_attractor, n_nuclei_with_several, n_unconverged_basins, sum_N,
 * n_electrons, closure_residual, sum_L, max_abs_L, search.status_flags} */
QTAIM_API int32_t qtaim_integrate_density_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_IQA, radial error of N, of K - G, of G + V_IQA}. No flag says
 * that the segments of the ray were left unresolved. */
QTAIM_API int32_t qtaim_ray_basin_integrals(
    const qtaim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_energy,
    double *out11);

/* atom_out14 as one row of qtaim_integrate_basins_flat; report_out9: the members of qtaim_basin_report in order */
QTAIM_API int32_t qtaim_integrate_atom_adaptive_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_energy,
    double *atom_out14,
    double *report_out9);

/* All atoms without symmetry reuse, adaptive in angle and radius to tol_N electrons and tol_L hartree per atom
 * (the angular rule of qtaim_integrate_atom_adaptive, with tol_N and tol_E = 3e-3; n_rad of the other entry
 * points is validated but unused). */
QTAIM_API int32_t qtaim_integrate_basins_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_energy,
    qtaim_atom_result *atoms_out,
    qtaim_basin_error *errors_out);

/* Result of Bounded-Ball 2D Chebyshev-Fourier Zero-ODE IAS + Gauss-Maxwell Flux Solver */
typedef struct qtaim_zero_ode_ias_result {
    double  bcp_xyz[3];        /* refined (3,-1) bond critical point */
    double  bcp_rho;           /* electron density rho(r_bcp) */
    double  r0_bcp;            /* |r_bcp - R_cup| in bohr */
    double  r_ball;            /* bounding sphere radius R_ball in bohr */
    double  rms_zero_flux_cos; /* RMS |grad(rho) . n| / (|grad(rho)| |n|) on 2D IAS patch */
    double  flux_ias;          /* (1 / 4*pi) int_{IAS cap B_R} E_tot . n_out dS */
    double  flux_cap;          /* (1 / 4*pi) int_{S_R cap Omega_cup} E_tot . n_out dS */
    double  Q_net;             /* net basin charge flux_ias + flux_cap (0 ODEs, 0 3D grid pts) */
    double  N_elec;            /* basin electron population Z_cup - Q_net */
    double  L_defect_2d;       /* -(1/4) oint_{partial(Omega_cup cap B_R)} grad(rho) . n_out dS */
    double  ias_area;          /* 2D area of IAS patch inside B_R (bohr^2) */
    int32_t n_iters;           /* Gauss-Newton / LM collocation iterations (0 if mirror_exact) */
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise; always 0 in 1.7.1 */
} qtaim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation, closes partial(Omega_cup cap B_{R_ball}) with the analytical
 * spherical cap on S_{R_ball}, and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux
 * (0 ODEs, 0 3D pts). Up to 1.7.0 a symmetric diatomic took the exact mirror disk in 0 iterations once the density
 * agreed at two points; in 1.7.1 the disk is never taken, because that symmetry is not proven.
 * A pair whose bond path does not join its two atoms (a density maximum between the nuclei, as the non-nuclear one
 * midway in Li2, or a third atom on the segment) has no single surface between them. Since 1.7.1 it is refused with
 * QTAIM_ERR_UNSUPPORTED and res_out zeroed: the bond path of the saddle found must end at both atoms; and when the
 * density at the 25 points of the segment that the bond point is sought on has two minima or more, the pair is
 * refused before any saddle is chosen (25 points can miss a narrow maximum; the bond path then decides). Where the
 * search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is QTAIM_ERR_CONVERGE
 * (-6) instead (1.7.0 answered those from the ring point). 1.7.0 gave Li2 the mirror disk with QTAIM_OK. When the
 * density maximum of either atom of the pair (tested at its bond-path end and within 0.3 bohr of its nucleus) is
 * below 1e-8, both functions return QTAIM_ERR_CONVERGE with res_out (or out_flat15) filled in as computed (after
 * 1.7.1; section 8). */
QTAIM_API int32_t qtaim_ias_gauss_maxwell_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    qtaim_zero_ode_ias_result *res_out);

QTAIM_API int32_t qtaim_ias_gauss_maxwell_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15);

/* Compatibility basin entry point. Despite its historical name it is NOT trajectory-free: it returns the results
 * of qtaim_integrate_basins. (Its earlier Becke-grid V_IQA is gone: the ray integrator now covers all of space.) */
QTAIM_API int32_t qtaim_integrate_basins_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_energy,
    qtaim_atom_result *atoms_out,
    double *summary_out4);

QTAIM_API int32_t qtaim_integrate_basins_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_energy,
    double *atoms_flat_out,
    double *summary_out4);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_BASIN_H */

/* ==================== END include/qtaim/basin.h ==================== */

/* ==================== BEGIN include/qtaim/octree.h ==================== */
/*
 * qtaim/octree.h — 3D Adaptive Morton Octree, CGA Beta-Spheres, exp(tau H) Saddle Escape,
 *                  & Saye O(h^8) Height-Function Cut-Cell Basin Integrator
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_OCTREE_H
#define QTAIM_OCTREE_H


#ifdef __cplusplus
extern "C" {
#endif

#define QTAIM_OCTREE_TILE      16
#define QTAIM_OCTREE_MAX_DEPTH 20

enum qtaim_octree_flag {
    QTAIM_OCTREE_ON_SEPARATRIX = 1, /* quadrature cell delegated to Saye cut-cell root-finder */
    QTAIM_OCTREE_SADDLE_ESCAPE = 2, /* analytical exp(tau H) saddle escape was triggered */
    QTAIM_OCTREE_UNCONVERGED   = 4, /* some leaf hit max_depth above tolerance */
    QTAIM_OCTREE_TRUNCATED     = 8  /* max_basins smaller than n_basins */
};

/* Unforced error decomposition per basin (zero post-hoc closure or rescaling) */
typedef struct qtaim_octree_error {
    double quadrature; /* Gauss-Legendre volume + Lebedev/GK15 quadrature error estimate */
    double surface;    /* Saye height-function cut-cell surface & placement error estimate */
    double rounding;   /* compensated summation & floating-point rounding bound */
    double tail;       /* exterior R^3 \\ D_box quadrature/truncation estimate */
    double total;      /* exact unforced sum: quadrature + surface + rounding + tail */
} qtaim_octree_error;

typedef struct qtaim_octree_options {
    double        box_halfwidth;  /* > 0: R_max bohr; <= 0 selects molecule-adaptive >= 14.0 */
    double        r_beta;         /* > 0: nuclear beta-sphere cap; <= 0 selects 0.35 bohr clamped */
    double        r_saddle;       /* > 0: exp(tau H) saddle escape sphere radius; <= 0 selects safe auto */
    double        tol_N;          /* target population tolerance (<= 0 selects 1e-5) */
    double        tol_E;          /* target energy tolerance (<= 0 selects 1e-4) */
    int32_t       base_depth;     /* initial uniform Morton root grid depth (<= 0 selects 3) */
    int32_t       max_depth;      /* adaptive octree depth cap (<= 0 selects 7, <= 20) */
    int32_t       lebedev_order;  /* beta-sphere angular rule order (<= 0 selects 194) */
    int32_t       compute_energy; /* 0: density/N/G/K/L/lambda/delta; 1: + V_atom, E_atom, dV_surf */
    int32_t       shard_id;       /* deterministic Morton shard index in [0, n_shards - 1] */
    int32_t       n_shards;       /* number of Morton shards (<= 1 -> 1 shard) */
    int32_t       nuclear_only;   /* 0: all (3,-3) maxima; 1: nuclear attractors only */
    int32_t       n_attractors;   /* optional explicit attractors (0 -> search automatically) */
    const double *attractor_xyz;  /* nullable [3 * n_attractors] */
    int32_t       n_saddles;      /* optional explicit (3,-1) saddles (0 -> search automatically) */
    const double *saddle_xyz;     /* nullable [3 * n_saddles] */
} qtaim_octree_options;

typedef struct qtaim_octree_summary {
    int32_t n_basins;
    int32_t n_nuclear;
    int32_t n_non_nuclear;
    int32_t status_flags;
    int64_t n_leaves;
    int64_t n_cut_cells;
    int64_t n_beta_points;
    int64_t n_separatrix_delegated;
    int64_t n_saddle_escapes;
    double  sum_N;
    double  closure_residual;
    double  sum_L;
    double  sum_E;
    double  max_abs_L;
    double  box_lo[3];
    double  box_hi[3];
} qtaim_octree_summary;

typedef struct qtaim_octree_shard qtaim_octree_shard;

/* Encode/decode 21-bit 3D grid indices (ix, iy, iz) into canonical 64-bit Morton Z-order code */
QTAIM_API uint64_t qtaim_octree_encode_morton3d(uint32_t ix, uint32_t iy, uint32_t iz);
QTAIM_API void     qtaim_octree_decode_morton3d(uint64_t code, uint32_t *ix_out, uint32_t *iy_out, uint32_t *iz_out);

/* Populate default options */
QTAIM_API void qtaim_octree_options_init(qtaim_octree_options *opts);

/* Shard lifecycle + MPI-free deterministic shard evaluation & canonical Morton reduction */
QTAIM_API qtaim_octree_shard *qtaim_octree_shard_create(void);
QTAIM_API void                qtaim_octree_shard_destroy(qtaim_octree_shard *shard);

QTAIM_API int32_t qtaim_integrate_basins_octree_shard(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_octree_options *opts,
    qtaim_octree_shard *shard_out);

QTAIM_API int32_t qtaim_octree_reduce_shards(
    int32_t n_shards,
    const qtaim_octree_shard * const *shards,
    int32_t max_basins,
    qtaim_atom_result *basins_out,
    double *delta_pair_out,
    qtaim_octree_error *errors_out,
    qtaim_octree_summary *summary_out);

QTAIM_API int32_t qtaim_octree_reduce_shards_diag(
    int32_t n_shards,
    const qtaim_octree_shard * const *shards,
    int32_t max_basins,
    qtaim_atom_result *basins_out,
    double *delta_pair_out,
    qtaim_octree_error *errors_out,
    qtaim_octree_summary *summary_out,
    double *v_pot_out,
    double *v_atom_box_out,
    double *dv_box_out);

/* Convenience single-call entry point (all shards in one deterministic Morton pass across ctx threads) */
QTAIM_API int32_t qtaim_integrate_basins_octree(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_octree_options *opts,
    int32_t max_basins,
    qtaim_atom_result *basins_out,
    double *delta_pair_out,
    qtaim_octree_error *errors_out,
    qtaim_octree_summary *summary_out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_OCTREE_H */

/* ==================== END include/qtaim/octree.h ==================== */

/* ==================== BEGIN include/qtaim/crystal.h ==================== */
/*
 * qtaim/crystal.h — Periodic Solids, Auto k-Selector, & Crystal Zero-Flux
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_CRYSTAL_H
#define QTAIM_CRYSTAL_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 9. Periodic Solids (Auto k-Selector, Caveman Solids, & Crystal Zero-Flux)
 * ------------------------------------------------------------------------- */
/* Automatic symmetry-preserving Gamma-centered k-grid selector (CONVENTIONS.md Section 5.3):
 * Given primitive lattice vectors lat_vec9[9] (row-major [a1; a2; a3] in bohr; zero row = non-periodic)
 * and atomic coordinates atom_xyz[3 * n_atoms], infers periodicity d in {0,1,2,3} (detecting vacuum
 * slab/wire gaps > 12 bohr) and chooses point-group-preserving Gamma-centered counts nk_out3[3]
 * for cutoff length R_k (30 bohr when is_metallic == 0; 50 bohr when is_metallic != 0). */
QTAIM_API int32_t qtaim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3);

/* Self-consistent Monkhorst-Pack Bloch crystal constructors (pass nk_mp = QTAIM_KGRID_AUTO = 0
 * for automatic symmetry-preserving Gamma-centered R_k + gap-adaptive metallic refinement!):
 *   - BCC Li (Im-3m, space group 229, a_bohr ~ 6.597): 14-face Wigner-Seitz cell with <EDF> 1s^2 core;
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal.
 * a_bohr is used as given. Since 1.7.1 they return NULL for an a_bohr that is not a positive finite number, and where
 * the lattice sums of the model would be cut short: when a lattice vector within 22 bohr lies outside the index box
 * |i|, |j|, |k| <= 5 of the primitive vectors, or when more than 512 lie within 22 bohr (the most images the density
 * keeps at a point). That is a_bohr <= 5.728312 for BCC Li and a_bohr <= 7.137742 for rock-salt LiH. 1.6.0 and 1.7.0
 * built the default cell (6.597 or 7.716 bohr) in place of an a_bohr of at most 2 (BCC) or 3 (rock salt), cut these
 * sums short above that up to 5.185449 (BCC) and 6.350852 bohr (rock salt), and could return wrong numbers there with
 * QTAIM_OK. */
QTAIM_API qtaim_crystal *qtaim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
QTAIM_API qtaim_crystal *qtaim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* "Caveman" crystal constructor: given n_atoms, atomic_Z, atom_xyz and primitive lattice vectors lat_vec9[9], it
 * returns one of the two models above, BCC Li for one atom and rock-salt LiH otherwise (the atoms and the shape of the
 * cell are not used), on the automatic k grid, with a_bohr = cbrt(2 V) or cbrt(4 V) from the cell volume V, and NULL
 * where that model refuses it. A lattice of zero volume (a slab or a wire) is refused; 1.6.0 and 1.7.0 built the
 * default cell for it and for volumes up to 4 bohr^3 (one atom) or 6.75 bohr^3 (more atoms). */
QTAIM_API qtaim_crystal *qtaim_crystal_from_caveman(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const double *lat_vec9);

QTAIM_API int32_t qtaim_crystal_kgrid_info(
    const qtaim_crystal *cr,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out);

QTAIM_API void           qtaim_crystal_destroy(qtaim_crystal *cr);

QTAIM_API int32_t qtaim_crystal_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out);

/* Verify zero-flux nabla(rho) . n == 0 across crystallographic Wigner-Seitz / mirror faces:
 * writes max |nabla(rho) . n| on {111} and {100} faces into face_flux_out[2]. */
QTAIM_API int32_t qtaim_crystal_verify_ws_zero_flux(
    const qtaim_crystal *cr,
    int32_t n_grid_per_face,
    double *face_flux_out2);

/* Classify torus critical points per primitive cell and verify chi(T^3) = n - b + r - c == 0:
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. The sites and multiplicities are
 * those of a cubic density. They are used only where the cubic group maps the lattice, every atom (modulo the lattice)
 * and the set of k points with its weights and band occupations onto themselves, in a cell whose lattice sums are
 * not cut short (the constructors refuse those); otherwise QTAIM_ERR_UNSUPPORTED, with nothing written, as for a
 * rock-salt cell with an even number of grid points per axis, or a metal whose band occupations at a k point and at
 * its images differ by more than 1e-9 (an odd automatic grid does not rule that out). */
QTAIM_API int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins in either QTAIM_SYM_MAXIMAL (one octant times eight)
 * or explicit QTAIM_SYM_C1 ("dumb way" full 4*pi rays), reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. QTAIM_SYM_MAXIMAL uses the octants only where the
 * cubic group passes the tests of qtaim_crystal_torus_topology; otherwise it integrates as QTAIM_SYM_C1, and
 * r_bcp_along_bond, which rests on that group, is NaN in both modes. */
QTAIM_API int32_t qtaim_crystal_integrate_cell_flat(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_CRYSTAL_H */

/* ==================== END include/qtaim/crystal.h ==================== */

/* ==================== BEGIN include/qtaim/ga.h ==================== */
/*
 * qtaim/ga.h — G_{4+M_F,4+M_F,0|M_B,M_B} Core, Dyadic <-> Witt Isomorphism, & Sector Plugins
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_GA_H
#define QTAIM_GA_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 10. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core, Dyadic <-> Witt
 *     Isomorphism, Auto-Telescoping Compton Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- */
#define QTAIM_GA44_DIM       256
#define QTAIM_PLUGIN_ABI_V1  1u

/* Explicitly tagged 2-body XC / cumulant tiers (CONVENTIONS.md Section 6, Principle 5) */
enum qtaim_xc_tier {
    QTAIM_XC_NONE          = 0, /* Hartree only / 1e exact */
    QTAIM_XC_EXACT_2RDM    = 1, /* Exact inactive + active 2-RDM cumulant (KS/KR-SA-GASSCF, FCI) */
    QTAIM_XC_LOWRANK_MODES = 2, /* Low-rank Cholesky / DF / natural-geminal modes + honest residual */
    QTAIM_XC_KS_DFT        = 3, /* Semilocal/hybrid Kohn-Sham DFT adapter (never conflated with 2-RDM) */
    QTAIM_XC_HF_EXCHANGE   = 4, /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
    QTAIM_XC_UNAVAILABLE   = 5  /* The data do not determine the pair density: IQA requests return QTAIM_ERR_UNSUPPORTED */
};

/* Auto-telescoping Schwinger-Bader horizon selector (lambda_C = 0 on L_BO; 1/c on L_chem) */
enum qtaim_horizon_mode {
    QTAIM_HORIZON_AUTO    = 0,
    QTAIM_HORIZON_SHARP   = 1, /* Heaviside zero-flux basin (lambda_C = 0) */
    QTAIM_HORIZON_COMPTON = 2  /* Furry Compton POVM + Erf-Maxwell (lambda_C = 1/c) */
};

/* Sector plugin capability flags */
enum qtaim_plugin_caps {
    QTAIM_PCAP_WITT_1RDM      = (1u << 0),
    QTAIM_PCAP_EXACT_2RDM     = (1u << 1),
    QTAIM_PCAP_LOWRANK_MODES  = (1u << 2),
    QTAIM_PCAP_KS_DFT         = (1u << 3),
    QTAIM_PCAP_RELATIVISTIC   = (1u << 4),
    QTAIM_PCAP_NONBO_WEYL     = (1u << 5),
    QTAIM_PCAP_PERIODIC_BLOCH = (1u << 6)
};

/* Fixed 256-blade West-Coast G_{4,4,0} multivector (+1,-1,-1,-1, +1,-1, +1,+1):
 * bitmask b in 0..255 represents canonical ordered wedge product of g_0 .. g_7. */
typedef struct qtaim_mv44 {
    double c[QTAIM_GA44_DIM];
} qtaim_mv44;

typedef struct qtaim_plugin_dso qtaim_plugin_dso;

/* Polynomial-scaling osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin vtable */
typedef struct qtaim_sector_plugin {
    uint32_t    abi_version;        /* QTAIM_PLUGIN_ABI_V1 */
    const char *name;               /* e.g. "dirac_4c_krgas", "pyscf_manybody", "cp2k_quickstep" */
    int32_t     m_fermi;            /* M_F fermionic Witt pairs in G_{M_F, M_F, 0} */
    int32_t     m_bose;             /* M_B bosonic Weyl pairs in W_{M_B, M_B} */
    int32_t     xc_tier;            /* enum qtaim_xc_tier */
    int32_t     horizon_mode;       /* enum qtaim_horizon_mode */
    uint32_t    capabilities;       /* bitwise OR of enum qtaim_plugin_caps */
    double      xc_trunc_residual;  /* raw unforced cumulant trace residual for LOWRANK_MODES */
    void       *provider_ctx;

    /* Project osp(2 M_F | 2 M_B) state into a qtaim_wfn* handle (1-RDM + tagged cumulant + <EDF>) */
    int32_t   (*build_wfn)(void *pctx, qtaim_ctx *ctx, qtaim_wfn **wfn_out);

    /* Optional provider-supplied body-frame scalar/current jet. Its field definition and status
     * belong to the provider; this callback alone does not define an all-particle MC-QTAIM Gamma
     * or connect the field to QTAIM critical-point/basin analysis. */
    int32_t   (*eval_osmotic_ga44)(
        void *pctx,
        qtaim_int n_pts,
        const double *xyz_pts,
        double *gamma_osm_out,
        double *grad_gamma_out,
        qtaim_mv44 *mv_current_out);

    /* Optional symplectic Weyl W_{M_B, M_B} bosonic nuclear/phonon/cavity moments {occ, <q>, <p>} */
    int32_t   (*fetch_weyl_moments)(void *pctx, int32_t *n_modes_out, double *moments_out3);

    void      (*destroy)(void *pctx);
} qtaim_sector_plugin;

typedef int32_t (*qtaim_plugin_init_fn)(qtaim_sector_plugin *out_plugin);

/* West-Coast G_{4,4,0} multivector algebra (+1,-1,-1,-1, +1,-1, +1,+1) */
QTAIM_API int32_t qtaim_ga44_metric_sig(int32_t *sig_out8);
QTAIM_API void    qtaim_mv44_zero(qtaim_mv44 *out);
QTAIM_API void    qtaim_mv44_scalar(double s, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_blade(uint32_t mask, double coeff, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_gp(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_wedge(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_lcontract(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_reverse(const qtaim_mv44 *A, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_commutator(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);

/* Conformal G_{1,1,0} null Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
QTAIM_API int32_t qtaim_mv44_null_conformal(
    qtaim_mv44 *eo_out,
    qtaim_mv44 *einf_out,
    qtaim_mv44 *dvir_out);

/* Bijective Isomorphism: 3x3 Gibbs Dyadic M[9] <-> G_{3,3,0}^+ Grade-2 Witt Bivector B_M in G_{4,4,0}
 *   B_M = 0.5 * sum_{i,j=1}^3 M_{ij} (w_i ^ w^j),  [B_A, B_B] == B_{[A, B]},  Tr(M) recovered exactly. */
QTAIM_API int32_t qtaim_dyadic3x3_to_witt44(const double *M9, qtaim_mv44 *B_out);
QTAIM_API int32_t qtaim_witt44_to_dyadic3x3(const qtaim_mv44 *B_in, double *M9_out, double *trace_out);

/* Faraday bivector F = E + c I_4 B & Maxwell stress sandwich -F v F / (8 pi) == 3x3 Maxwell dyadic */
QTAIM_API int32_t qtaim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    qtaim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out);

/* Origin-covariant charged-basin dipole D_A = d_raw + Q_A e_o under rotor T_{-Y0} = 1 + 0.5 Y0 ^ e_inf */
QTAIM_API int32_t qtaim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    qtaim_mv44 *D_orig_out,
    qtaim_mv44 *D_shifted_out,
    double *d_shifted3_out);

/* Madelung-Takabayasi-Hestenes 4c polar spinor decomposition in G_{1,3,0}^+ (zero _Complex):
 * returns the electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0. It may vanish
 * at nodes and is not the mass-weighted all-particle MC-QTAIM field. */
QTAIM_API int32_t qtaim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out);

/* Auto-telescoping Compton Erf-Maxwell kernel & Furry POVM skin (lambda_C = 0 -> sharp L_BO Bader) */
QTAIM_API double  qtaim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au);
QTAIM_API int32_t qtaim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out);
QTAIM_API double  qtaim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c);

/* Tagged XC metadata & dual static/DSO sector-plugin loaders (dlopen / LoadLibraryA) */
QTAIM_API int32_t qtaim_wfn_set_xc_metadata(qtaim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c);
QTAIM_API int32_t qtaim_wfn_xc_info(const qtaim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out);
QTAIM_API qtaim_wfn *qtaim_wfn_from_sector_plugin(qtaim_ctx *ctx, const qtaim_sector_plugin *plugin, int32_t *status_out);
QTAIM_API qtaim_plugin_dso *qtaim_plugin_load_dso(const char *dso_path, const char *init_symbol, qtaim_sector_plugin *plugin_out, int32_t *status_out);
QTAIM_API void    qtaim_plugin_unload_dso(qtaim_plugin_dso *dso, qtaim_sector_plugin *plugin_inout);

/* -------------------------------------------------------------------------
 * 10b. Lengyel Point-Based 3D RGA (G_{3,0,1}), 3D CGA (G_{4,1,0}), 4D SPGA,
 *      2D Surface Polygons, 1D Spin(3) Bishop Frames, & 0D Duals (G_{0,0,1})
 * ------------------------------------------------------------------------- */

/* Point-based 3D RGA (G_{3,0,1} subset G_{4,4,0} via e_k = g_k g_0, e_4 = e_o g_0) */
typedef struct qtaim_rga_point {
    double x, y, z, w;
} qtaim_rga_point;

typedef struct qtaim_rga_line {
    double vx, vy, vz; /* weight (e_41, e_42, e_43) */
    double mx, my, mz; /* bulk   (e_23, e_31, e_12) */
} qtaim_rga_line;

typedef struct qtaim_rga_plane {
    double nx, ny, nz; /* weight (e_423, e_431, e_412) */
    double nw;         /* bulk   (e_321) */
} qtaim_rga_plane;

/* Spin(3,0,1) rigid-body motor M = T * R represented as a dual quaternion:
 *   q_r = (s, b23, b31, b12) with {g2^g3, g3^g1, g1^g2} = {-e23, -e31, -e12},
 *   q_d = (dx, dy, dz, ps) = 0.5 * (0, t) * q_r. */
typedef struct qtaim_rga_motor {
    double s, b23, b31, b12;
    double dx, dy, dz, ps;
} qtaim_rga_motor;

/* 6-DOF open-atom linear force/momentum & torque/angular-momentum wrench */
typedef struct qtaim_rga_wrench {
    double fx, fy, fz;
    double tx, ty, tz;
} qtaim_rga_wrench;

enum qtaim_rga_meet_class {
    QTAIM_RGA_MEET_FINITE   = 0, /* |out.w| > eps: unique finite point out.xyz / out.w */
    QTAIM_RGA_MEET_IDEAL    = 1, /* |out.w| <= eps && |out.xyz| > eps: parallel non-coplanar */
    QTAIM_RGA_MEET_COPLANAR = 2  /* |out.w| <= eps && |out.xyz| <= eps: line lies inside plane */
};

QTAIM_API int32_t qtaim_rga_join_pp(const qtaim_rga_point *p, const qtaim_rga_point *q, qtaim_rga_line *out);
QTAIM_API int32_t qtaim_rga_join_lp(const qtaim_rga_line *l, const qtaim_rga_point *r, qtaim_rga_plane *out);
QTAIM_API int32_t qtaim_rga_meet_lp(const qtaim_rga_line *l, const qtaim_rga_plane *f, qtaim_rga_point *out);
QTAIM_API int32_t qtaim_rga_classify_meet(const qtaim_rga_point *p, double eps, double *xyz_out3);
QTAIM_API int32_t qtaim_rga_point_to_mv44(const qtaim_rga_point *p, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_rga_point(const qtaim_mv44 *mv, qtaim_rga_point *p_out);
QTAIM_API int32_t qtaim_rga_line_to_mv44(const qtaim_rga_line *l, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_rga_line(const qtaim_mv44 *mv, qtaim_rga_line *l_out);
QTAIM_API int32_t qtaim_rga_plane_to_mv44(const qtaim_rga_plane *f, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_rga_plane(const qtaim_mv44 *mv, qtaim_rga_plane *f_out);
QTAIM_API int32_t qtaim_rga_motor_from_rot_trans(const double *axis3, double angle_rad, const double *trans3, qtaim_rga_motor *m_out);
QTAIM_API int32_t qtaim_rga_motor_mul(const qtaim_rga_motor *a, const qtaim_rga_motor *b, qtaim_rga_motor *out);
QTAIM_API int32_t qtaim_rga_motor_transform_point(const qtaim_rga_motor *m, const qtaim_rga_point *p, qtaim_rga_point *out);
QTAIM_API int32_t qtaim_rga_motor_to_mv44(const qtaim_rga_motor *m, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_rga_wrench_shift_origin(const qtaim_rga_wrench *w, const double *shift_Y3, qtaim_rga_wrench *out);
QTAIM_API int32_t qtaim_rga_wrench_combine(const qtaim_rga_wrench *a, const qtaim_rga_wrench *b, qtaim_rga_wrench *out);
QTAIM_API int32_t qtaim_rga_wrench_to_mv44(const qtaim_rga_wrench *w, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_rga_wrench(const qtaim_mv44 *mv, qtaim_rga_wrench *w_out);

/* 3D CGA (G_{4,1,0} subset G_{4,4,0}) 5-float nuclear beta-spheres & 4D SPGA events */
typedef struct qtaim_cga_sphere {
    double x, y, z, eo, einf;
} qtaim_cga_sphere;

typedef struct qtaim_spga_event {
    double ct, x, y, z, w;
} qtaim_spga_event;

enum qtaim_cga_side {
    QTAIM_CGA_INSIDE  = -1,
    QTAIM_CGA_ON      = 0,
    QTAIM_CGA_OUTSIDE = 1
};

QTAIM_API int32_t qtaim_cga_point_make(const double *xyz3, qtaim_cga_sphere *out);
QTAIM_API int32_t qtaim_cga_sphere_make(const double *center3, double r_beta, qtaim_cga_sphere *out);
QTAIM_API double  qtaim_cga_inner(const qtaim_cga_sphere *a, const qtaim_cga_sphere *b);
QTAIM_API int32_t qtaim_cga_point_in_sphere(const double *xyz3, const qtaim_cga_sphere *sphere, double eps, double *signed_val_out);
QTAIM_API int32_t qtaim_cga_ray_sphere_intersect(const double *origin3, const double *dir3, const qtaim_cga_sphere *sphere, double *t0_out, double *t1_out);
QTAIM_API int32_t qtaim_cga_sphere_to_mv44(const qtaim_cga_sphere *s, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_cga_sphere(const qtaim_mv44 *mv, qtaim_cga_sphere *s_out);
QTAIM_API int32_t qtaim_spga_event_to_mv44(const qtaim_spga_event *ev, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_spga_event(const qtaim_mv44 *mv, qtaim_spga_event *ev_out);
QTAIM_API double  qtaim_spga_interval_sq(const qtaim_spga_event *a, const qtaim_spga_event *b);
QTAIM_API int32_t qtaim_spga_event_to_mv44_coast(const qtaim_spga_event *ev, int32_t coast, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_spga_event_coast(const qtaim_mv44 *mv, int32_t coast, qtaim_spga_event *ev_out);
QTAIM_API double  qtaim_spga_interval_sq_coast(const qtaim_spga_event *a, const qtaim_spga_event *b, int32_t coast);
QTAIM_API int32_t qtaim_minkowski_lower4_coast(const double *v_contra4, int32_t coast, double *v_cov4_out);

/* 2D surface polygons, 1D Spin(3) Bishop parallel-transported frames, & 0D Lengyel duals G_{0,0,1} */
typedef struct qtaim_bishop_frame {
    double T[3];
    double N1[3];
    double N2[3];
    double q[4]; /* unit Spin(3) rotor (w, x, y, z) in {1, g2^g3, g3^g1, g1^g2} */
} qtaim_bishop_frame;

typedef struct qtaim_dual0d {
    double f;
    double df;
} qtaim_dual0d;

QTAIM_API int32_t qtaim_poly2d_signed_area(int32_t n_verts, const double *xy2, double *area_out, double *centroid2_out);
QTAIM_API int32_t qtaim_bishop_transport_frames(int32_t n_pts, const double *pts3, qtaim_bishop_frame *frames_out);
QTAIM_API qtaim_dual0d qtaim_dual0d_make(double f, double df);
QTAIM_API qtaim_dual0d qtaim_dual0d_var(double x);
QTAIM_API qtaim_dual0d qtaim_dual0d_add(qtaim_dual0d a, qtaim_dual0d b);
QTAIM_API qtaim_dual0d qtaim_dual0d_sub(qtaim_dual0d a, qtaim_dual0d b);
QTAIM_API qtaim_dual0d qtaim_dual0d_mul(qtaim_dual0d a, qtaim_dual0d b);
QTAIM_API qtaim_dual0d qtaim_dual0d_div(qtaim_dual0d a, qtaim_dual0d b);
QTAIM_API qtaim_dual0d qtaim_dual0d_sqrt(qtaim_dual0d a);
QTAIM_API qtaim_dual0d qtaim_dual0d_exp(qtaim_dual0d a);
QTAIM_API qtaim_dual0d qtaim_dual0d_log(qtaim_dual0d a);
QTAIM_API qtaim_dual0d qtaim_dual0d_sin(qtaim_dual0d a);
QTAIM_API qtaim_dual0d qtaim_dual0d_cos(qtaim_dual0d a);
QTAIM_API int32_t qtaim_dual0d_to_mv44(qtaim_dual0d d, qtaim_mv44 *mv_out);
QTAIM_API int32_t qtaim_mv44_to_dual0d(const qtaim_mv44 *mv, qtaim_dual0d *d_out);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_GA_H */

/* ==================== END include/qtaim/ga.h ==================== */

/* ==================== BEGIN include/qtaim/lchem_h2p.h ==================== */
/*
 * qtaim/lchem_h2p.h -- 15-Rung L_chem Summit Model for H2+ & HD+
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_LCHEM_H2P_H
#define QTAIM_LCHEM_H2P_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Summit Model for H2+ & HD+ (v1.5.0)
 * ------------------------------------------------------------------------- */
enum qtaim_lchem_rung_flags {
    QTAIM_LCHEM_BO_ONLY     = 0u,
    QTAIM_LCHEM_E_PAR       = (1u << 0),
    QTAIM_LCHEM_E_PERP      = (1u << 1),
    QTAIM_LCHEM_B_STATIC    = (1u << 2),
    QTAIM_LCHEM_E_OMEGA     = (1u << 3),
    QTAIM_LCHEM_MASS_DBOC   = (1u << 4),
    QTAIM_LCHEM_NUCLEI_3B   = (1u << 5),
    QTAIM_LCHEM_FINITE_SIZE = (1u << 6),
    QTAIM_LCHEM_DIRAC       = (1u << 7),
    QTAIM_LCHEM_DIRAC_B     = (1u << 8),
    QTAIM_LCHEM_MOMENTS     = (1u << 9),
    QTAIM_LCHEM_ROT_MAG     = (1u << 10),
    QTAIM_LCHEM_DIRAC_NUC   = (1u << 11),
    QTAIM_LCHEM_MIXED_OPT   = (1u << 12),
    QTAIM_LCHEM_CAVITY      = (1u << 13),
    QTAIM_LCHEM_QED_LAMB    = (1u << 14),
    QTAIM_LCHEM_ALL_MAX     = 0x7FFFu
};

typedef struct qtaim_h2p_lchem_params {
    int32_t  is_hd_plus;     /* 0 = H2+, 1 = HD+ */
    uint32_t rung_flags;     /* bitmask of enum qtaim_lchem_rung_flags */
    int32_t  J_rot;          /* rotational angular momentum J >= 0 */
    double   R_bohr;         /* internuclear distance R > 0.15; QED flag requires R <= 7 bohr */
    double   F_z_au;         /* static axial electric field */
    double   F_x_au;         /* static transverse electric field */
    double   B_z_au;         /* static axial magnetic induction */
    double   omega_au;       /* optical driving frequency */
    double   gamma_damp_au;  /* resonant Lorentzian damping */
    double   lambda_cav_au;  /* Pauli-Fierz cavity coupling strength */
    double   omega_cav_au;   /* quantized cavity mode frequency */
    double   c_au;           /* speed of light (<= 0 uses QTAIM_C_AU) */
} qtaim_h2p_lchem_params;

typedef struct qtaim_h2p_lchem_result {
    double E_BO;
    double alpha_par;
    double alpha_perp;
    double E_DBOC;
    double E_nonBO_shift;
    double N_atom1;
    double N_atom2;
    double z_bcp;
    double rho_bcp;
    double lap_bcp;
    double E_fns;
    double E_Dirac_shift;
    double E_recoil_rel;
    double E_QED_tot; /* fixed-nucleus electronic O(alpha^3) Bethe-log radiative contact term only */
    double E_cavity_PF;
    double E_total_max;
    union {
        double E_atom1;
        double E_IQA_atom1;
    };
    union {
        double E_atom2;
        double E_IQA_atom2;
    };
    double re_alpha_w;
    double im_alpha_w;
    double beta_zzz;
    double alpha_prime_xy;
    double delta_g_par_ppm;
    double delta_g_perp_ppm;
    double bF_1_MHz;
    double bF_2_MHz;
    double NQCC_D_kHz;
    double g_rot;
    double n_photon;
    double g_super_norm;
} qtaim_h2p_lchem_result;

QTAIM_STATIC_ASSERT(offsetof(qtaim_h2p_lchem_result, E_atom1) == offsetof(qtaim_h2p_lchem_result, E_IQA_atom1), "E_atom1 ABI");
QTAIM_STATIC_ASSERT(offsetof(qtaim_h2p_lchem_result, E_atom2) == offsetof(qtaim_h2p_lchem_result, E_IQA_atom2), "E_atom2 ABI");

/* Sign convention of this model: a positive F_z (F_x) draws the electron toward +z (+x), toward atom 2.
 * Populations: the zero-flux surface of the first-order density is followed from the bond critical point and
 * both atoms are integrated independently; N_atom1 + N_atom2 - 1 is not forced.
 * NaN marks what the model cannot supply:
 *  - E_DBOC (MASS_DBOC or NUCLEI_3B): not computed; hence E_total_max;
 *  - HD+ with NUCLEI_3B: the finite-mass g/u asymmetry, hence every quantity that depends on the density;
 *  - F_x and F_z both nonzero: the surface is not one of revolution, so no populations;
 *  - F_x nonzero: no bond-critical-point values;
 *  - an F_z so strong (or R so large) that the first-order density has no bond critical point or no surface
 *    reaching the density tail: no BCP, populations or atomic energies;
 *  - E_IQA_atom1/2: whenever a requested term has no basin partition (transverse field, B^2 diamagnetic,
 *    DBOC, mass-velocity, recoil, rotation, cavity). Otherwise they are the one-electron IQA energies plus
 *    each nucleus' contact terms, and their sum is not forced onto E_total_max.
 * The B-field g-shift anisotropy (DIRAC_B), the rotational g factor (ROT_MAG) and the recoil expression
 * (DIRAC_NUC) contain coefficients with no cited derivation; qtaim_h2p_lchem_diag.empirical_flags marks them. */
typedef struct qtaim_h2p_lchem_diag {
    double   N_residual;        /* N_atom1 + N_atom2 - 1, as computed */
    double   N_error_estimate;  /* embedded error estimate of the surface-direction quadrature */
    double   E_el_atom1;        /* one-electron IQA energy of the density (NaN if F_x != 0) */
    double   E_el_atom2;
    double   E_el_residual;     /* E_el_atom1 + E_el_atom2 - (E_BO - alpha_par F_z^2 / 2); O(F_z^4) */
    double   E_IQA_residual;    /* E_IQA_atom1 + E_IQA_atom2 - E_total_max */
    double   surface_eta_end;   /* eta of the surface at large xi */
    double   surface_xi_frozen; /* beyond this xi (negligible density) eta is held constant */
    uint32_t unsupported_flags; /* requested rungs with outputs returned as NaN */
    uint32_t empirical_flags;   /* requested rungs whose values contain uncited coefficients */
} qtaim_h2p_lchem_diag;

QTAIM_API int32_t qtaim_h2p_lchem_max_diag(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_diag *diag_out /* may be NULL */);

/* out_diag10: the members of qtaim_h2p_lchem_diag in order */
QTAIM_API int32_t qtaim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_diag10);

QTAIM_API int32_t qtaim_h2p_lchem_max(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res);

QTAIM_API int32_t qtaim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_buf30);

/* -------------------------------------------------------------------------
 * 10b. UNTESTED -- Exploratory Full 2^15 = 32,768 Combinatorial 15-Rung
 *      L_chem Evaluator, Point-Group Symmetry Ladder (D_inf_h -> ... -> C_1),
 *      6-Channel Complex Frequency-Dependent Response, & Double-Double Ledger
 *
 * WARNING: Every routine and struct in this section is UNTESTED exploratory
 * physics scaffolding (out_diag->is_untested == 1). Structural sanity CTests
 * (LABELS "untested") verify finiteness, symmetry classification, and non-zero
 * rung activation only -- NOT reference-value accuracy. For the audited model
 * (which returns NaN on unverified rungs), call qtaim_h2p_lchem_max above.
 * ------------------------------------------------------------------------- */
#define QTAIM_LCHEM_NUM_RUNGS   15
#define QTAIM_LCHEM_NUM_COMBOS  32768u /* 2^15 masks: 0x0000u .. 0x7FFFu */

/* Unbroken relativistic / electromagnetic point-group classification per mask */
enum qtaim_lchem_sym_group {
    QTAIM_LCHEM_SYM_DINFH = 0, /* HH+, no E/B/asymmetry: inversion + axial SO(2) + mirrors */
    QTAIM_LCHEM_SYM_CINFH = 1, /* HH+ + axial B_z / J_z: inversion + axial SO(2), mirrors broken */
    QTAIM_LCHEM_SYM_CINFV = 2, /* HD+ or pure axial E_z / lambda_z: axial SO(2) + mirrors */
    QTAIM_LCHEM_SYM_CINF  = 3, /* collinear axial E_z + B_z (or HD+ + B_z): axial SO(2) only */
    QTAIM_LCHEM_SYM_CS    = 4, /* coplanar static/linear (x,z) fields, zero out-of-plane B/Im E */
    QTAIM_LCHEM_SYM_CI    = 5, /* HH+ + pure tilted 3D B_0 / J_rot (3D inversion r -> -r intact) */
    QTAIM_LCHEM_SYM_C1    = 6  /* all symmetries broken (general 3D E(0) + E(omega) + B_0 + HD+) */
};

/* Optical E(omega) observable evaluation mode */
enum qtaim_lchem_optical_mode {
    QTAIM_LCHEM_OPT_FLOQUET_AVG   = 0, /* cycle-averaged AC-Stark + inverse-Faraday & rectified J^0 */
    QTAIM_LCHEM_OPT_INSTANT_PHASE = 1  /* instantaneous snapshot at theta = optical_phase_rad */
};

/* Canonical C_1 benchmark presets (R = 2.00 bohr, all 3D symmetries broken at 0x7FFFu) */
enum qtaim_lchem_c1_preset_id {
    QTAIM_LCHEM_PRESET_LAB_TRAP      = 0, /* realistic 10.2 T / 2.6e6 V/cm / 228 nm UV (10^-1..10^-12 Ha) */
    QTAIM_LCHEM_PRESET_HIGH_CONTRAST = 1  /* bound strong-field visible 3D (x,y,z) BCP & surface warp */
};

/* Practical Ensemble-to-L_chem Tractability Envelope (ENS-Q1):
 * maps system scale to the subset mask of L_chem practically achievable today while
 * preserving the universal AIM surface (grad J^0 . n = 0) & local Maxwell V(Omega) grammar. */
enum qtaim_lchem_ensemble_tier {
    QTAIM_ENSEMBLE_FEW_BODY_SUMMIT      = 0, /* H2+, HD+, H2, HeH+: all 15 rungs (0x7FFFu) */
    QTAIM_ENSEMBLE_HEAVY_RELATIVISTIC   = 1, /* Au4, actinyls, heavy diatomics: 4c Dirac + finite r_N + E/B/E(w) + moments + DBOC */
    QTAIM_ENSEMBLE_POLYATOMIC_CRYSTAL   = 2, /* organic molecules, reactions, Bloch solids: BO/scalar-rel + E/B/E(w) + Maxwell V(Omega) */
    QTAIM_ENSEMBLE_BIOMOLECULAR_PROTEIN = 3  /* proteins & condensed-phase MD ensembles: clamped nuclei + BO/DFT 1-RDM + E_env */
};

QTAIM_API uint32_t    qtaim_lchem_ensemble_practical_mask(int32_t ensemble_tier);
QTAIM_API const char *qtaim_lchem_ensemble_tier_label(int32_t ensemble_tier);

enum qtaim_lchem_xcorr_flags {
    QTAIM_LCHEM_XCORR_NONE          = 0u,
    QTAIM_LCHEM_XCORR_SKEW_EF       = (1u << 0), /* 3D non-collinear electric/optical field -> off-axis BCP */
    QTAIM_LCHEM_XCORR_NONBO_POL     = (1u << 1), /* HD+ NUCLEI_3B Jacobi g/u asymmetry -> Stark/moments/SHG */
    QTAIM_LCHEM_XCORR_PARITY_SHG    = (1u << 2), /* parity-mixed state + MIXED_OPT -> Orr-Ward SHG beta_zzz */
    QTAIM_LCHEM_XCORR_CAVITY_DIPOLE = (1u << 3), /* CM-origin total dipole D_z + CAVITY polariton coupling */
    QTAIM_LCHEM_XCORR_MAG_ZEEMAN    = (1u << 4), /* 3D B_STATIC / DIRAC_B + E(omega) Faraday/Coriolis pi mix */
    QTAIM_LCHEM_XCORR_ROVIB_DBOC    = (1u << 5)  /* ROT_MAG + (MASS_DBOC | NUCLEI_3B) centrifugal distortion */
};

/* Extended symmetry-free (C_1) 3D vector & frequency-dependent parameter block */
typedef struct qtaim_h2p_lchem_c1_params {
    int32_t  is_hd_plus;          /* 0 = H2+ (HH+), 1 = HD+ */
    uint32_t rung_flags;          /* bitmask in 0x0000u .. 0x7FFFu */
    int32_t  J_rot;               /* rotational quantum number J >= 0 */
    int32_t  optical_mode;        /* enum qtaim_lchem_optical_mode */
    double   R_bohr;              /* internuclear distance R > 0.15 (<= 7.0 when QED_LAMB set) */
    double   F_static_au[3];      /* 3D static electric field (F_x, F_y, F_z) */
    double   B_static_au[3];      /* 3D static magnetic induction (B_x, B_y, B_z) */
    double   E_omega_re_au[3];    /* real part of 3D optical electric amplitude Re E(omega) */
    double   E_omega_im_au[3];    /* imag part of 3D optical electric amplitude Im E(omega) */
    double   omega_au;            /* optical angular frequency omega >= 0 */
    double   gamma_damp_au;       /* Lorentzian damping gamma >= 0 */
    double   optical_phase_rad;   /* snapshot phase theta = omega * t when INSTANT_PHASE */
    double   lambda_cav_au[3];    /* 3D Pauli-Fierz cavity coupling vector */
    double   omega_cav_au;        /* quantized cavity mode frequency */
    double   J_axis_unit[3];      /* rotational orientation axis (normalized internally if != 0) */
    double   c_au;                /* speed of light (<= 0 uses QTAIM_C_AU) */
} qtaim_h2p_lchem_c1_params;

typedef struct qtaim_h2p_lchem_untested_diag {
    int32_t  is_untested;           /* always 1: marks result as UNTESTED exploratory model */
    int32_t  effective_sym_group;   /* enum qtaim_lchem_sym_group used for this mask */
    int32_t  bcp_converged;         /* 1 if (3,-1) BCP gradient converged below tolerance */
    uint32_t active_rung_flags;     /* mask in 0x0000u .. 0x7FFFu */
    uint32_t imputed_rung_flags;    /* all active modeled rungs in this evaluation */
    uint32_t cross_coupling_flags;  /* bitmask of enum qtaim_lchem_xcorr_flags */
    double   dE_post_bo_hi;         /* Knuth double-double high part of (E_total_max - E_BO) */
    double   dE_post_bo_lo;         /* Knuth double-double low residual (~31-digit post-BO sum) */
    double   dE_atom_post_bo_hi[2]; /* double-double high part of post-BO regional shift */
    double   dE_atom_post_bo_lo[2]; /* double-double low part of post-BO regional shift */
    double   x_bcp;                 /* 3D x coordinate of (3,-1) BCP */
    double   y_bcp;                 /* 3D y coordinate of (3,-1) BCP (nonzero in C_1!) */
    double   z_bcp;                 /* 3D z coordinate of (3,-1) BCP */
    double   d_perm_zero_z;         /* zero-field permanent dipole along z (nonzero for HD+ 3B) */
    double   d_total_cm[3];         /* total CM-frame dipole expectation (nuclear - electronic) */
    double   J_flux_1to2_au;        /* net interatomic probability current flux across AIM surface */
    double   N_residual;            /* N_atom1 + N_atom2 - 1 (unforced) */
    double   E_atom_residual;       /* E_atom1 + E_atom2 - E_total_max (unforced) */
    double   G_atom[2];             /* regional gauge-covariant kinetic energy G(Omega_A) */
    double   V_maxwell_atom[2];     /* regional 3D punctured-Maxwell electrostatic energy V(Omega_A) */
    double   E_stark_atom[2];       /* regional DC + AC Stark & inverse-Faraday energy in Omega_A */
    double   E_mag_dia_atom[2];     /* regional diamagnetic + orbital/spin Zeeman energy in Omega_A */
    double   E_dboc_atom[2];        /* regional fixed-r adiabatic DBOC + mass-pol in Omega_A */
    double   E_nonbo_atom[2];       /* regional Jacobi g/u non-adiabatic shift in Omega_A */
    double   E_fns_atom[2];         /* nuclear finite-size contact shift on atom A */
    double   E_dirac_atom[2];       /* regional relativistic <p^4> mass-velocity + Darwin in Omega_A */
    double   E_recoil_atom[2];      /* regional relativistic nuclear recoil on atom A */
    double   E_rot_atom[2];         /* regional nuclear rotational + centrifugal energy on atom A */
    double   E_cavity_atom[2];      /* regional CM-origin Pauli-Fierz polariton shift in Omega_A */
    double   E_qed_atom[2];         /* nuclear Korobov O(alpha^3) Bethe-log shift on atom A */
} qtaim_h2p_lchem_untested_diag;

typedef struct qtaim_h2p_lchem_untested_row {
    uint32_t                       rung_flags;
    int32_t                        effective_sym_group;
    uint32_t                       cross_coupling_flags;
    qtaim_h2p_lchem_result         res;
    qtaim_h2p_lchem_untested_diag  diag;
} qtaim_h2p_lchem_untested_row;

/* Populate a plausible bound C_1 benchmark parameter set (LAB_TRAP or HIGH_CONTRAST). */
QTAIM_API int32_t qtaim_h2p_lchem_c1_preset(
    int32_t preset_id,
    int32_t is_hd_plus,
    uint32_t rung_flags,
    qtaim_h2p_lchem_c1_params *out_params);

/* Lift legacy axial/planar qtaim_h2p_lchem_params into qtaim_h2p_lchem_c1_params. */
QTAIM_API int32_t qtaim_h2p_lchem_params_to_c1(
    const qtaim_h2p_lchem_params *src,
    qtaim_h2p_lchem_c1_params *dst);

/* Evaluate any single mask in 0 .. 0x7FFFu under full 3D C_1 / symmetry-adapted dispatch
 * (UNTESTED -- EXPLORATORY). */
QTAIM_API int32_t qtaim_h2p_lchem_untested_eval_c1(
    const qtaim_h2p_lchem_c1_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_untested_diag *out_diag /* may be NULL */);

QTAIM_API int32_t qtaim_h2p_lchem_untested_eval(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_untested_diag *out_diag /* may be NULL */);

/* Evaluate an arbitrary list of masks[0 .. n_masks-1] reusing a single geometry cache
 * across all available OpenMP threads with zero CPU limits (UNTESTED -- EXPLORATORY). */
QTAIM_API int32_t qtaim_h2p_lchem_untested_eval_masks_c1(
    const qtaim_h2p_lchem_c1_params *base_params,
    const uint32_t *masks,
    int32_t n_masks,
    qtaim_h2p_lchem_untested_row *out_rows);

/* Sweep [mask_begin, mask_end) of the 2^15 = 32,768 masks reusing cached prolate operators
 * across all available OpenMP threads with zero CPU limits (UNTESTED -- EXPLORATORY). */
QTAIM_API int32_t qtaim_h2p_lchem_untested_sweep_32768_c1(
    const qtaim_h2p_lchem_c1_params *base_params,
    uint32_t mask_begin,
    uint32_t mask_end,
    qtaim_h2p_lchem_untested_row *out_rows);

QTAIM_API int32_t qtaim_h2p_lchem_untested_sweep_32768(
    const qtaim_h2p_lchem_params *base_params,
    uint32_t mask_begin,
    uint32_t mask_end,
    qtaim_h2p_lchem_untested_row *out_rows);

/* Fast 15-stage double-double Mobius (inclusion-exclusion) transform over all 32,768 masks:
 * converts per-mask post-BO shifts (hi[m], lo[m]) into exact k-body non-additive interaction
 * energies I(S) = sum_{T subseteq S} (-1)^{|S \ T|} dE(T) to ~31 digits. */
QTAIM_API int32_t qtaim_h2p_lchem_untested_mobius_32768(
    const qtaim_h2p_lchem_untested_row *rows_32768,
    double *out_mobius_hi_32768,
    double *out_mobius_lo_32768);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_LCHEM_H2P_H */

/* ==================== END include/qtaim/lchem_h2p.h ==================== */

/* ==================== BEGIN include/qtaim/open.h ==================== */
/*
 * qtaim/open.h — Axisymmetric Open-System Integrator & Perturbation Response
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_OPEN_H
#define QTAIM_OPEN_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 11. Open-system integrator (axisymmetric problems), since 1.8.0
 *
 * Integrates density-built properties of the open atomic subsystems of a user-supplied selector flow V(x), together
 * with error estimates and perturbation responses formed without catastrophic cancellation.
 *
 * INPUTS AND CONTRACT
 *   selector      A vector field V(x) and its 3x3 Jacobian J_ij = dV_i / dx_j supplied via qtaim_open_flow_fn (for
 *                 example V = grad J0). The integrator uses V and J only and never assumes V is a gradient unless
 *                 QTAIM_OPEN_SELECTOR_GRADIENT is set (which enables the azimuthal gradient tripwire).
 *   critical_set  Zeros of V and cusp attractors supplied by the model with provenance. Smooth axial points are
 *                 refined by Newton iteration on the axis and checked against the declared type and Poincare-Hopf sum
 *                 index_sum; the integrator never searches for missing critical points and never claims completeness.
 *                 The caller's certified flag is carried into results verbatim, never inferred.
 *   integrands    Up to QTAIM_OPEN_MAX_INTEGRANDS pointwise scalar quantities evaluated in batches by
 *                 qtaim_open_values_fn.
 *   symmetry      An explicit symmetry declaration supplied by the model with the condition that justifies it. The
 *                 integrator never detects symmetry. Every declaration is bound to the domain or perturbation it
 *                 describes (subject == flow ctx, flow callback, values callback, integrands_ctx, and optional
 *                 holds(sym) == 0), and is re-checked on qtaim_open_domain_create, qtaim_open_integrate, and
 *                 qtaim_open_response. A declaration carried to another flow, integrand or context, or whose holds
 *                 callback returns non-zero, is refused with QTAIM_ERR_ARG.
 *   perturbation  For qtaim_open_response: dV (and dJ) and df formed without subtracting full perturbed and
 *                 unperturbed quantities, paired with its own axial symmetry declaration on the domain's exact line
 *                 (origin and axis bitwise equal to the domain's declaration).
 *
 * SCOPE AND KNOWN LIMITS (FROM REVIEW)
 *   - Axisymmetric problems (QTAIM_OPEN_SYM_AXIAL) only, with two attractors (QTAIM_OPEN_CP_ATTRACTOR) separated by
 *     one (3,-1) saddle (QTAIM_OPEN_CP_SADDLE2) on the declared axis (n = 3, index_sum = 1). QTAIM_OPEN_SYM_NONE,
 *     off-axis critical points, cusps on non-attractors, and other topologies are refused with QTAIM_ERR_UNSUPPORTED.
 *   - Passing the symmetry tripwires (zero azimuthal V on gradient samples; invariance across nine fixed meridian
 *     points at two further azimuths) establishes nothing: symmetry-breaking terms below ~1e-12 of the base system, or
 *     azimuthal dependence of an integrand or non-gradient flow away from the nine test points, are not detected.
 *   - Options are bounded: non-finite (NaN, +-Inf), non-positive tolerances, length options (|tail_radius|, curve_tol,
 *     curve_panel_max, |apex_shift|) above 1e7 bohr, curve_degree outside [8, 32], normal_parts_max outside [1, 1024],
 *     atom_frame outside {0, 1}, or max_panels / max_cells overflowing index or allocation bounds are refused with
 *     QTAIM_ERR_ARG. Strings that do not fit in QTAIM_OPEN_NAME / QTAIM_OPEN_TEXT are refused with QTAIM_ERR_ARG,
 *     never silently truncated.
 *   - Responses past a bifurcation of the separating surface (where the perturbed saddle loses its (3,-1) character,
 *     the normal segment at the saddle meets a sign change or extra zero, or tangential perturbed flow ceases to run
 *     inward along the curve) are refused with QTAIM_OPEN_ERR_SURFACE. Displacements that leave the regular normal-map
 *     strip (1 - kappa * eta <= 0 or across the symmetry axis) are refused with QTAIM_ERR_UNSUPPORTED.
 *   - Error estimates far from the coordinate origin are not guaranteed unless atom_frame = 1 (the default) is used.
 *     With atom_frame = 1, the numerical work for each atom is done in a translated frame whose origin is that atom's
 *     own centre (its attractor in the critical set: the Newton-refined (3,-3) attractor on the axis for smooth
 *     attractors, or the supplied QTAIM_OPEN_CP_CUSP point-nucleus position for cusp attractors), surface tracing and
 *     surface quadratures run in a frame centred at the refined (3,-1) saddle, and callbacks and reported coordinates
 *     use the caller's frame. Because callbacks take x[3] in the caller's double-precision frame, coordinate rounding
 *     in x[3] still scales with ||x|| * DBL_EPSILON: it is charged to error.rounding (so tight targets such as 1e-14
 *     honestly report QTAIM_OPEN_ERR_UNRESOLVED far from the origin when that rounding exceeds target), and at extreme
 *     offsets (e.g. >= 1e5 bohr) can also exceed default curve_tol or axial symmetry/refinement tolerances, honestly
 *     refusing creation with QTAIM_OPEN_ERR_SURFACE, QTAIM_OPEN_ERR_SYMMETRY, or QTAIM_OPEN_ERR_CRITSET unless
 *     tolerances permit (and never returning a false QTAIM_OK).
 *   - Error estimates are a posteriori quadrature/collocation/rounding/tail estimates (tail factor 2 and
 *     rounding_kappa are chosen constants, not rigorous bounds). A narrow feature missed entirely by the initial cells'
 *     |Kronrod - Gauss| difference can still report QTAIM_OK. Response rounding estimates do not cover perturbations
 *     whose parts cancel. Sums over atoms are reported as computed and never forced to close.
 *
 * STATUS CODES RETURNED BY THIS SECTION (enum qtaim_status)
 *   QTAIM_OK                  (0)   all requested error estimates were met.
 *   QTAIM_ERR_ARG             (-1)  null pointer, invalid/non-finite/out-of-bounds option, overlong text, or unbound
 *                                   or mismatched symmetry declaration.
 *   QTAIM_ERR_NOMEM           (-2)  out of memory.
 *   QTAIM_ERR_UNSUPPORTED     (-8)  unsupported symmetry kind, off-axis critical point, unsupported critical-set
 *                                   topology, or response normal displacement outside the regular strip.
 *   QTAIM_OPEN_ERR_CRITSET    (-10) supplied critical set failed axial refinement, eigenvalue/type check, separation,
 *                                   Poincare-Hopf index_sum, or axial/cusp flow direction check.
 *   QTAIM_OPEN_ERR_SYMMETRY   (-11) flow or integrand evaluation contradicted the declared axial symmetry.
 *   QTAIM_OPEN_ERR_SURFACE    (-12) separating surface failed tracing, zero-flux defect solve, steepest-ascent basin
 *                                   audit, or perturbed (3,-1) saddle/inward-flow check (e.g. past bifurcation).
 *   QTAIM_OPEN_ERR_EVAL       (-13) user callback returned non-zero or produced a non-finite value.
 *   QTAIM_OPEN_ERR_UNRESOLVED (-14) values returned (or budget exceeded before evaluation), but an error estimate
 *                                   exceeds the requested target; not a success.
 * ------------------------------------------------------------------------- */

#define QTAIM_OPEN_MAX_INTEGRANDS 8
#define QTAIM_OPEN_MAX_ATOMS      8
#define QTAIM_OPEN_MAX_CP         32
#define QTAIM_OPEN_NAME           64
#define QTAIM_OPEN_TEXT           512

typedef struct qtaim_open_flow_sample {
    double v[3];
    double J[9]; /* row-major J[3 * i + j] = d v_i / d x_j, filled when order >= 1 */
} qtaim_open_flow_sample;

/* Evaluates the selector flow (or perturbation dflow) at caller-frame point x[3] to order 0 (v) or 1 (v and J).
 * Must be pure, deterministic, and thread-safe; returns 0 on success. */
typedef int32_t (*qtaim_open_flow_fn)(
    const void *ctx,
    const double x[3],
    int32_t order,
    qtaim_open_flow_sample *out);

enum qtaim_open_selector_flags {
    QTAIM_OPEN_SELECTOR_GRADIENT = 1 /* V is the gradient of a scalar: enables the azimuthal V_phi tripwire */
};

typedef struct qtaim_open_selector {
    const char        *name;       /* carried into results, < QTAIM_OPEN_NAME bytes */
    const char        *definition; /* human-readable definition of V, state, gauge, frame and singular set */
    uint32_t           flags;      /* bitwise OR of enum qtaim_open_selector_flags */
    qtaim_open_flow_fn flow;
    const void        *ctx;
} qtaim_open_selector;

/* Critical-point classification by the number of independent attracting directions of V (eigenvalues of J with
 * negative real part; note that numbering 0..3 differs from enum qtaim_cp_type in Section 1). */
enum qtaim_open_cp_type {
    QTAIM_OPEN_CP_REPELLOR  = 0, /* (3, +3): 0 attracting directions */
    QTAIM_OPEN_CP_SADDLE1   = 1, /* (3, +1): 1 attracting direction */
    QTAIM_OPEN_CP_SADDLE2   = 2, /* (3, -1): 2 attracting directions; its stable manifold separates two basins */
    QTAIM_OPEN_CP_ATTRACTOR = 3  /* (3, -3): 3 attracting directions, or cusp attractor; defines one atomic basin */
};

enum qtaim_open_cp_flags {
    QTAIM_OPEN_CP_CUSP = 1 /* V is not differentiable here (e.g. point nucleus); valid on attractors only */
};

typedef struct qtaim_open_cp {
    double   x[3];  /* caller-frame coordinates; refined on the axis unless QTAIM_OPEN_CP_CUSP is set */
    int32_t  type;  /* enum qtaim_open_cp_type */
    uint32_t flags; /* bitwise OR of enum qtaim_open_cp_flags */
} qtaim_open_cp;

typedef struct qtaim_open_critical_set {
    int32_t              n;          /* 1 .. QTAIM_OPEN_MAX_CP; this version requires n == 3 on the axis */
    const qtaim_open_cp *cp;
    const char          *provenance; /* how the model obtained the critical set, < QTAIM_OPEN_TEXT bytes */
    int32_t              certified;  /* caller's claim of completeness/certification; copied verbatim, never inferred */
} qtaim_open_critical_set;

/* Evaluates all n integrands (or perturbation dvalues) at npts caller-frame points xyz[3 * npts] into row-major
 * f[n * p + k]. Must be pure, deterministic, and thread-safe; returns 0 on success. */
typedef int32_t (*qtaim_open_values_fn)(
    const void *ctx,
    int32_t npts,
    const double *xyz,
    double *f);

typedef struct qtaim_open_integrands {
    int32_t              n; /* 1 .. QTAIM_OPEN_MAX_INTEGRANDS */
    const char          *name[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_values_fn values;
    const void          *ctx;
} qtaim_open_integrands;

enum qtaim_open_symmetry_kind {
    QTAIM_OPEN_SYM_NONE  = 0, /* no symmetry declared; refused with QTAIM_ERR_UNSUPPORTED in this version */
    QTAIM_OPEN_SYM_AXIAL = 1  /* V commutes with rotations about origin + t * axis, and all integrands are invariant */
};

typedef struct qtaim_open_symmetry qtaim_open_symmetry;

struct qtaim_open_symmetry {
    int32_t              kind;           /* enum qtaim_open_symmetry_kind */
    double               origin[3];      /* point on the symmetry axis in the caller's frame */
    double               axis[3];        /* direction vector of the symmetry axis (need not be unit length) */
    const char          *covers;         /* non-empty description of what is declared invariant (< QTAIM_OPEN_TEXT) */
    const char          *basis;          /* non-empty condition checked by the model (< QTAIM_OPEN_TEXT) */
    const void          *subject;        /* bound flow context: must equal selector.ctx (or perturbation.ctx) */
    qtaim_open_flow_fn   flow;           /* bound flow callback: must equal selector.flow (or perturbation.dflow) */
    qtaim_open_values_fn values;         /* bound integrand callback: must equal integrands.values (or dvalues) */
    const void          *integrands_ctx; /* bound integrand context: must equal integrands.ctx (or perturbation.ctx) */
    const void          *base_subject;   /* optional on perturbations: when non-NULL, must equal domain selector.ctx */
    int32_t            (*holds)(const qtaim_open_symmetry *sym); /* optional live check: 0 while grant still holds */
    uint64_t             stamp;          /* caller's own grant fingerprint; carried in sym, not interpreted */
};

typedef struct qtaim_open_problem {
    qtaim_open_selector     selector;
    qtaim_open_critical_set critical_set;
    qtaim_open_integrands   integrands;
    qtaim_open_symmetry     symmetry;
    int32_t                 index_sum; /* required Poincare-Hopf sum n - b + r - c (1 for isolated inward far flow) */
} qtaim_open_problem;

typedef struct qtaim_open_options {
    double  target;                                           /* absolute error target (> 0, default 1e-14) */
    double  target_rel;                                       /* relative error target vs int |f| (>= 0, default 3e-14) */
    double  quad_coarse;                                      /* coarse |K - G| / int |f| threshold (> 0, default 1e-9) */
    double  quad_target;                                      /* fine quadrature target after quartering (>= 0, 1e-15) */
    double  response_rtol;                                    /* response quadrature relative tolerance (> 0, 1e-12) */
    double  response_target_rel;                              /* response total relative error target (> 0, 1e-8) */
    double  response_target_abs[QTAIM_OPEN_MAX_INTEGRANDS];   /* per-integrand absolute response target (>= 0, 0 = off) */
    double  tail_radius;      /* truncation radius from each attractor in bohr (<= 0: automatic; |.| <= 1e7, 0.0) */
    double  rounding_kappa;   /* value-rounding multiplier kappa * DBL_EPSILON * int |f| (>= 0, default 16.0) */
    double  curve_tol;        /* Chebyshev panel & mid-flux tolerance in bohr ((0, 1e7], default 2e-15) */
    double  curve_panel_max;  /* maximum panel length in bohr ((0, 1e7], default 2.0) */
    int32_t curve_degree;     /* Chebyshev-Lobatto panel degree ([8, 32], default 20) */
    int32_t max_panels;       /* maximum panels along the meridian curve (>= 1, bounded, default 4000) */
    int32_t max_cells;        /* maximum quadrature cells (>= 1, bounded, default 200000) */
    int32_t threads;          /* OpenMP threads for pure cell loops (<= 0 uses 1, default 1) */
    int32_t audit_points;     /* steepest-ascent basin audit points per side (<= 0 disables, default 6) */
    double  apex_shift;       /* test knob: axial shift of smooth cone apexes in bohr (|.| <= 1e7, default 0.0) */
    int32_t normal_parts_max; /* max composite GK panels along normal in responses ([1, 1024], default 32) */
    int32_t atom_frame;       /* 1 (default): translate numerical work for each atom to its attractor as origin (and
                               * surface work to the (3,-1) saddle) and report in caller's frame; 0: work in the
                               * declared symmetry.origin frame */
} qtaim_open_options;

typedef struct qtaim_open_error {
    double quadrature;    /* post-quartering parent-children Kronrod difference (or |K - G| on stalled cells); for
                           * responses includes dual-grid eta difference and normal-rule effect */
    double surface;       /* effect of held curve's estimated normal error and surface position rounding */
    double rounding;      /* rounding_kappa * DBL_EPSILON * int |f|, plus 2 * DBL_EPSILON * ||frame_origin|| *
                           * int (|f| + |grad f|) for volume cells, or measured rounding of eta on response surfaces */
    double tail;          /* twice the integral of |f| over [R, 1.25 R], or log-concave outer-panel tail on surfaces */
    double linearisation; /* first-order response surface term only: |shift - swept| + swept_error.total */
    double total;         /* sum of quadrature + surface + rounding + tail + linearisation */
} qtaim_open_error;

typedef struct qtaim_open_counts {
    uint64_t flow;    /* selector flow evaluations */
    uint64_t points;  /* base integrand evaluation points */
    uint64_t dflow;   /* perturbation flow evaluations */
    uint64_t dpoints; /* perturbation integrand evaluation points */
    uint64_t cells;   /* volume quadrature cells evaluated (including refined parents) */
    uint64_t strips;  /* swept-strip quadrature cells evaluated (including refined parents) */
    uint64_t stalled; /* cells or surface segments halted after 3 non-improving ancestor splits */
    uint64_t check;   /* extra flow and integrand evaluations performed by symmetry checks */
} qtaim_open_counts;

/* Non-deterministic wall/busy thread diagnostics of the parallel cell loops */
typedef struct qtaim_open_timing {
    int32_t threads;
    double  wall;
    double  busy;
} qtaim_open_timing;

typedef struct qtaim_open_atom_result {
    int32_t          cp;        /* index of this atom's attractor in critical_set.cp */
    double           attractor[3]; /* attractor coordinates in the caller's frame (refined if smooth) */
    double           value[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_error error[QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_atom_result;

typedef struct qtaim_open_result {
    char                   selector[QTAIM_OPEN_NAME];
    int32_t                symmetry_kind;
    int32_t                cp_certified;
    int32_t                status;
    int32_t                n_atoms;
    int32_t                n_integrands;
    qtaim_open_atom_result atom[QTAIM_OPEN_MAX_ATOMS];
    double                 sum[QTAIM_OPEN_MAX_INTEGRANDS]; /* unforced sum over atoms as computed */
    double                 tail_radius;
    int32_t                cells;
    int32_t                rounds;
    qtaim_open_counts      counts;
    qtaim_open_timing      timing;
} qtaim_open_result;

typedef struct qtaim_open_response_atom {
    int32_t          cp;
    double           fixed[QTAIM_OPEN_MAX_INTEGRANDS];  /* int_{Omega_0} df dV */
    double           shift[QTAIM_OPEN_MAX_INTEGRANDS];  /* first-order int_{S_0} f eta_1 dA (outward from this atom) */
    double           swept[QTAIM_OPEN_MAX_INTEGRANDS];  /* exact signed strip integral of (f + df) between S_0 and S */
    double           linear[QTAIM_OPEN_MAX_INTEGRANDS]; /* fixed + shift */
    double           change[QTAIM_OPEN_MAX_INTEGRANDS]; /* fixed + swept */
    qtaim_open_error fixed_error[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_error shift_error[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_error swept_error[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_error linear_error[QTAIM_OPEN_MAX_INTEGRANDS];
    qtaim_open_error change_error[QTAIM_OPEN_MAX_INTEGRANDS];
    double           change_bound[QTAIM_OPEN_MAX_INTEGRANDS]; /* |change| + change_error.total, floored at target_abs
                                                               * when accepted via by_target */
    int32_t          by_target[QTAIM_OPEN_MAX_INTEGRANDS];    /* 1 if accepted only through response_target_abs */
} qtaim_open_response_atom;

typedef struct qtaim_open_response_result {
    char                     selector[QTAIM_OPEN_NAME];
    char                     perturbation[QTAIM_OPEN_NAME];
    char                     perturbation_covers[QTAIM_OPEN_TEXT];
    char                     perturbation_basis[QTAIM_OPEN_TEXT];
    int32_t                  symmetry_kind;
    int32_t                  cp_certified;
    int32_t                  status;
    int32_t                  n_atoms;
    int32_t                  n_integrands;
    qtaim_open_response_atom atom[QTAIM_OPEN_MAX_ATOMS];
    double                   sum_linear[QTAIM_OPEN_MAX_INTEGRANDS];
    double                   sum_change[QTAIM_OPEN_MAX_INTEGRANDS];
    double                   saddle_shift_linear;       /* first-order displacement of (3,-1) point toward atom 1 */
    double                   saddle_shift;              /* exact displacement of (3,-1) point toward atom 1 */
    double                   saddle_shift_linear_error;
    double                   saddle_shift_error;
    double                   max_shift;                 /* max |eta| along the held meridian curve */
    int32_t                  normal_parts;              /* composite GK subintervals used along the normal */
    qtaim_open_counts        counts;
    qtaim_open_timing        timing;
} qtaim_open_response_result;

typedef struct qtaim_open_perturbation {
    const char          *name;
    qtaim_open_flow_fn   dflow;
    qtaim_open_values_fn dvalues;
    const void          *ctx;
    qtaim_open_symmetry  symmetry;
} qtaim_open_perturbation;

typedef struct qtaim_open_domain_info {
    char              selector[QTAIM_OPEN_NAME];
    char              symmetry_covers[QTAIM_OPEN_TEXT];
    char              symmetry_basis[QTAIM_OPEN_TEXT];
    char              provenance[QTAIM_OPEN_TEXT];
    int32_t           status;
    int32_t           symmetry_kind;
    int32_t           cp_certified;
    int32_t           index_sum;
    int32_t           n_atoms;
    int32_t           n_surfaces;
    double            saddle[3]; /* refined (3,-1) saddle in caller's frame */
    double            tail_radius;
    double            tail_estimate[QTAIM_OPEN_MAX_INTEGRANDS];
    int32_t           panels;
    int32_t           star_shaped; /* 1 if no ray from either attractor grazes its part of the held curve */
    double            length;      /* meridian arc-length parameter of the held curve */
    double            max_residual;/* max |m . V| / |V| at mid-collocation nodes */
    double            max_error;   /* max estimated normal defect |eta| of the held curve in bohr */
    int32_t           audit_run;
    int32_t           audit_failed;
    double            audit_reach;
    uint64_t          audit_flow;
    qtaim_open_counts counts;      /* construction counts excluding the steepest-ascent audit */
} qtaim_open_domain_info;

/* Read-only held zero-flux domain handle (reentrant; safe for concurrent qtaim_open_integrate / response calls) */
typedef struct qtaim_open_domain qtaim_open_domain;

/* Populates o with default tolerances, bounds, thread count (1), audit_points (6), and atom_frame (1). */
QTAIM_API void qtaim_open_options_default(qtaim_open_options *o);

/* Validates options, symmetry binding, and critical set; chooses the truncation radius; traces the Chebyshev
 * zero-flux meridian panels from the (3,-1) saddle, estimates normal surface defect, and runs the ascent audit.
 * All strings and critical-point records in *problem are copied into *out; only the callbacks and their contexts must
 * outlive *out. options and info may be NULL. On error, *out is NULL and info (if non-NULL) records partial
 * diagnostics up to the failing stage. */
QTAIM_API int32_t qtaim_open_domain_create(
    const qtaim_open_problem *problem,
    const qtaim_open_options *options,
    qtaim_open_domain **out,
    qtaim_open_domain_info *info);

/* Frees a held domain handle (safe on NULL). */
QTAIM_API void qtaim_open_domain_destroy(qtaim_open_domain *d);

/* Copies the construction diagnostics of d into *info (no-op if d or info is NULL). */
QTAIM_API void qtaim_open_domain_get_info(
    const qtaim_open_domain *d,
    qtaim_open_domain_info *info);

/* Returns the domain's stored problem descriptor (with refined axial critical-point coordinates and domain-owned
 * string copies, valid until qtaim_open_domain_destroy), or NULL if !d. */
QTAIM_API const qtaim_open_problem *qtaim_open_domain_problem(const qtaim_open_domain *d);

/* Evaluates held surface k (0 in this version) at parameter q[0] in [0, 1] (from the (3,-1) saddle outward) and
 * azimuth q[1] (radians about axis): writes caller-frame position x[3], unit normal[3] pointing toward atom 1, and
 * estimated signed normal error *error in bohr (x, normal, and error are each nullable). */
QTAIM_API int32_t qtaim_open_domain_surface_point(
    const qtaim_open_domain *d,
    int32_t k,
    const double q[2],
    double x[3],
    double normal[3],
    double *error);

/* Integrates the domain's integrands over each atomic basin using the held surface and truncation radius of d and the
 * quadrature/frame settings of options (NULL uses d's creation options). Returns QTAIM_OK only when all per-atom,
 * per-integrand total error estimates meet max(target, target_rel * int |f|); returns QTAIM_OPEN_ERR_UNRESOLVED when
 * values are computed (or cell budget exceeded) without meeting the target. */
QTAIM_API int32_t qtaim_open_integrate(
    const qtaim_open_domain *d,
    const qtaim_open_options *options,
    qtaim_open_result *out);

/* Computes both first-order (fixed + shift) and exact swept-surface (fixed + swept) responses of every atom's
 * integrands and of the (3,-1) saddle to perturbation p without subtracting full state integrals. options may be NULL.
 * Refuses unbound/mismatched declarations (QTAIM_ERR_ARG), symmetry violations (QTAIM_OPEN_ERR_SYMMETRY), displacements
 * outside the normal map (QTAIM_ERR_UNSUPPORTED), and perturbations past a saddle/surface bifurcation
 * (QTAIM_OPEN_ERR_SURFACE). */
QTAIM_API int32_t qtaim_open_response(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_options *options,
    qtaim_open_response_result *out);

/* Returns a static ASCII description string for any status code used by the open-system integrator. */
QTAIM_API const char *qtaim_open_status_text(int32_t status);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_OPEN_H */

/* ==================== END include/qtaim/open.h ==================== */

#endif /* QTAIM_H */
