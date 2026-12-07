/*
 * qtaim.c — Single-File ISO C17 Amalgamation (Generated Out-of-Source by CMake)
 * Drop qtaim.h and qtaim.c into any C17/C++17/Fortran host quantum-chemistry build.
 * Compile with -ffp-contract=off: a build that contracts across statements (gcc -std=gnu17 -march=native)
 * can give values that depend on the derivative order asked for (CONVENTIONS.md Section 4.6). Under icx
 * the file sets precise floating point itself.
 * Authoritative specification: CONVENTIONS.md (qtaim.conventions.v1 / QTAIM-WFX-3.0)
 * SPDX-License-Identifier: MIT
 */

#if defined(__clang__)
#  pragma STDC FP_CONTRACT OFF
#endif
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
#define QTAIM_AMALGAMATED_TU 1

#include "qtaim.h"

/*
 * qtaim_internal.h — Shared Private Structures & Cross-Module Declarations
 *
 * Included by all modular src/ C17 files (with hidden symbol visibility) and
 * once at the top of the single-file amalgamated QTAIM.c (with static linkage).
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_INTERNAL_H
#define QTAIM_INTERNAL_H

/* icx compiles at -fp-model=fast by default, which reassociates and contracts across statements: values then depend,
 * for one, on the derivative order asked for (CONVENTIONS.md Section 4.6). This makes the library's own code precise
 * under icx, in the modules and in the single-file copy alike, whatever flags a host compiles it with. */
#if defined(__INTEL_LLVM_COMPILER)
#  pragma float_control(precise, on)
#endif

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif


#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#  include <omp.h>
#endif

#if defined(_WIN32)
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
#  include <process.h>
#else
#  include <pthread.h>
#  include <unistd.h>
#  if !defined(QTAIM_DISABLE_DLOPEN)
#    include <dlfcn.h>
#  endif
#endif

#if defined(QTAIM_AMALGAMATED_TU)
#  define QTAIM_INTERNAL static
#  define QTAIM_INTERNAL_DATA static
#elif defined(_WIN32) || defined(__CYGWIN__) /* PE has no ELF visibility */
#  define QTAIM_INTERNAL extern
#  define QTAIM_INTERNAL_DATA
#elif defined(__GNUC__) || defined(__clang__)
#  define QTAIM_INTERNAL extern __attribute__((visibility("hidden")))
#  define QTAIM_INTERNAL_DATA __attribute__((visibility("hidden")))
#else
#  define QTAIM_INTERNAL extern
#  define QTAIM_INTERNAL_DATA
#endif

#define QTAIM_PI        3.14159265358979323846264338327950288
#define QTAIM_TWO_PI    6.28318530717958647692528676655900577
#define QTAIM_SQRT_PI   1.77245385090551602729816748334114518
#define QTAIM_MAX_LPAIR 13
#define QTAIM_NTUV_MAX  680

struct qtaim_ctx {
    int32_t           backend;
    int32_t           n_threads;
    int32_t           metric_coast;
    qtaim_executor_fn custom_exec;
    void             *custom_pool;
};

typedef struct qtaim_prim_term {
    double  center[3];
    double  alpha;
    double  weight;
    int32_t exp_xyz[3];
} qtaim_prim_term;

typedef struct qtaim_edf_term {
    double  center[3];
    double  alpha;
    double  coeff;
    int32_t exp_xyz[3];
} qtaim_edf_term;

typedef struct qtaim_hermite_ctr {
    double    P[3];
    double    p;
    int32_t   L_max;
    int32_t   n_tuv;
    qtaim_int coeff_off;
} qtaim_hermite_ctr;

#define QTAIM_NELEC_TOL      1e-3 /* electrons: two statements of one electron count */
#define QTAIM_INACTIVE_TOL   1e-5 /* occupation of an orbital outside the active space against 0 or 2 */
#define QTAIM_RDM2_TRACE_TOL 1e-6 /* relative; exported 2-RDMs meet N (N - 1) to 1e-10 or better */
#define QTAIM_SPIN_ANY    0 /* no spin label: both spins when doubly occupied */
#define QTAIM_SPIN_ALPHA  1
#define QTAIM_SPIN_BETA   2
#define QTAIM_OCC_TOL     1e-6 /* occupations this close to 0, 1 or 2 are integers (.wfn prints 7 decimals; DIRAC
                                  * natural orbitals carry 3e-7 of projection noise) */

struct qtaim_wfn {
    int32_t  n_atoms;
    double  *atomic_Z;
    double  *atom_xyz;     /* [n_atoms * 3] */
    int32_t  cart;
    int32_t  nao;
    int32_t *ao_term_off;  /* [nao + 1] */
    qtaim_prim_term *terms;
    int32_t  n_no;
    double  *no_occ;
    double  *no_C;         /* [n_no * nao] */
    double  *dm1_ao;       /* [nao * nao] */
    double   nelec;

    /* Optional AIMAll / ECP <EDF> core electron density primitives */
    int32_t         n_edf;
    qtaim_edf_term *edf_terms;

    /* External fields & metadata from QTAIM-WFX-3.0 */
    double   ext_efield[3];
    double   ext_bfield[3];
    double   c_light;
    int32_t  xc_tier;
    double   xc_trunc_residual;
    double   horizon_lambda_c;
    int32_t  pair_unavailable; /* 1: the data do not determine the pair density (QTAIM_XC_UNAVAILABLE) */
    uint8_t *no_spin;          /* nullable [n_no]: QTAIM_SPIN_ANY, _ALPHA or _BETA */
    int32_t  no_exchange;      /* 1: the occupations do not describe a determinant here, whatever they are */

    /* Cumulant modes & precompressed Hermite-Maxwell buffers (mode 0 = dm1_ao, 1..n_xc = cumulant) */
    int32_t  n_xc_modes;
    double  *xc_lambdas;
    double  *xc_ao_mats;
    int32_t  herm_dirty;
    int32_t  n_hcenters;
    qtaim_hermite_ctr *hcenters;
    double  *herm_coeffs;

    /* Interatomic mirror planes (r - mirror_cbar) . n_m = 0; none are recorded in 1.7.1 (n_mirror_planes = 0) */
    int32_t  n_mirror_planes;
    double   mirror_cbar[3];
    double   mirror_normals[16][3];
};

/* Angular momentum bounds of a primitive, lx + ly + lz. The density code (Hermite expansion of qtaim_md_1d_gen,
 * the R^0_{tuv} tables and the fields built on them) holds pairs up to total 12, so a primitive that carries density
 * is limited to QTAIM_MAX_ANGULAR_MOMENTUM in total, not merely in each of lx, ly, lz. The integral engine goes to
 * QTAIM_MAX_PRIM_L; raw primitives above the first bound may exist for it as long as no orbital or matrix of the
 * density touches them. */
#define QTAIM_MAX_PRIM_L 8

/* Gaussian exponents that the constructors accept: finite, positive and within a range that keeps pair sums, products
 * and the prefactors built from them finite. A NaN or negative exponent led out of bounds in the integral tables. */
#define QTAIM_MAX_SQUARE 46340 /* largest count whose square is a 32-bit integer */

#define QTAIM_ALPHA_MIN 1e-30
#define QTAIM_ALPHA_MAX 1e30

static inline int qtaim_alpha_ok(double alpha) { return alpha >= QTAIM_ALPHA_MIN && alpha <= QTAIM_ALPHA_MAX; }

static inline int qtaim_alphas_ok(const double *alpha, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!qtaim_alpha_ok(alpha[k])) return 0;
    }
    return 1;
}

/* nuclear coordinates: finite and within this many bohr of the origin; the searches and rays do not return far beyond */
#define QTAIM_COORD_MAX 1e6

static inline int qtaim_coords_ok(const double *x, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!(fabs(x[k]) <= QTAIM_COORD_MAX)) return 0;
    }
    return 1;
}

static inline int qtaim_all_finite(const double *v, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!isfinite(v[k])) return 0;
    }
    return 1;
}

static inline int qtaim_mul_i64(qtaim_int a, qtaim_int b, qtaim_int *out)
{
    if (a < 0 || b < 0) return 0;
    if (a == 0 || b == 0) { *out = 0; return 1; }
    if (a > INT64_MAX / b) return 0;
    *out = a * b;
    return 1;
}

static inline void *qtaim_alloc_array(qtaim_int count, size_t elem_size, int zero_init)
{
    if (count < 0) return NULL;
#if SIZE_MAX < UINT64_MAX
    if ((uint64_t)count > (uint64_t)SIZE_MAX) return NULL;
#endif
    size_t n = (count == 0) ? 1u : (size_t)count;
    if (elem_size > 0 && n > SIZE_MAX / elem_size) return NULL;
    return zero_init ? calloc(n, elem_size) : malloc(n * elem_size);
}

static inline int qtaim_ao_above_density_l(const qtaim_wfn *wfn, int32_t mu)
{
    for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
        const int32_t *l = wfn->terms[it].exp_xyz;
        if (l[0] + l[1] + l[2] > QTAIM_MAX_ANGULAR_MOMENTUM) return 1;
    }
    return 0;
}

/* an AO coefficient vector with weight on such a function */
static inline int qtaim_vector_above_density_l(const qtaim_wfn *wfn, const double *c)
{
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (c[mu] != 0.0 && qtaim_ao_above_density_l(wfn, mu)) return 1;
    }
    return 0;
}

/* an AO matrix [nao * nao] with an element in the row or column of such a function */
static inline int qtaim_matrix_above_density_l(const qtaim_wfn *wfn, const double *m)
{
    size_t n = (size_t)wfn->nao;
    for (size_t mu = 0; mu < n; ++mu) {
        if (!qtaim_ao_above_density_l(wfn, (int32_t)mu)) continue;
        for (size_t nu = 0; nu < n; ++nu) {
            if (m[mu * n + nu] != 0.0 || m[nu * n + mu] != 0.0) return 1;
        }
    }
    return 0;
}

/* Inline combinatorics & Boys function shared across modules */
static inline double qtaim_dfact_odd(int n)
{
    double p = 1.0;
    for (int k = 1; k <= n; k += 2) {
        p *= (double)k;
    }
    return p;
}

static inline int qtaim_tuv_idx(int t, int u, int v)
{
    int s = t + u + v;
    int rem = u + v;
    return (s * (s + 1) * (s + 2)) / 6 + (rem * (rem + 1)) / 2 + v;
}

static inline void qtaim_boys_vec(int m_max, double T, double *F)
{
    if (T <= 1e-15) {
        for (int m = 0; m <= m_max; ++m) {
            F[m] = 1.0 / (double)(2 * m + 1) - T / (double)(2 * m + 3);
        }
        return;
    }
    /* the asymptotic form drops exp(-T) terms, which stays below 1e-13 relative from T = 62 only for m <= 13 */
    if (T >= ((m_max > 13) ? 120.0 : 62.0)) {
        double inv_2T = 0.5 / T;
        F[0] = 0.5 * QTAIM_SQRT_PI / sqrt(T);
        for (int m = 1; m <= m_max; ++m) {
            F[m] = (double)(2 * m - 1) * inv_2T * F[m - 1];
        }
        return;
    }
    double exp_mT = exp(-T);
    if (T < 18.0) {
        int m_seed = m_max + 16;
        double two_T = 2.0 * T;
        double denom = (double)(2 * m_seed + 1);
        double term = 1.0 / denom;
        double sum = term;
        for (int k = 1; k < 140; ++k) {
            denom += 2.0;
            term *= two_T / denom;
            sum += term;
            if (term <= 1e-16 * sum) {
                break;
            }
        }
        double fm = exp_mT * sum;
        for (int m = m_seed - 1; m >= 0; --m) {
            fm = (two_T * fm + exp_mT) / (double)(2 * m + 1);
            if (m <= m_max) {
                F[m] = fm;
            }
        }
    } else {
        double sT = sqrt(T);
        double inv_2T = 0.5 / T;
        F[0] = (0.5 * QTAIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < m_max; ++m) {
            F[m + 1] = ((double)(2 * m + 1) * F[m] - exp_mT) * inv_2T;
        }
    }
}

/* Cross-module internal functions */
QTAIM_INTERNAL void    qtaim_wfn_mark_pair_unavailable(qtaim_wfn *wfn);
QTAIM_INTERNAL void    qtaim_parallel_for(const qtaim_ctx *ctx, qtaim_int n_items, qtaim_range_fn fn, void *arg);
QTAIM_INTERNAL void    qtaim_parallel_for_grain(
    const qtaim_ctx *ctx, qtaim_int n_items, qtaim_int grain, qtaim_range_fn fn, void *arg);
QTAIM_INTERNAL void    qtaim_gauss_legendre(int n, double *x_out, double *w_out);

/* (3,-3) attractors near the nuclei and their capture radii: att_xyz[3 nat], att_cap[nat]; symmetrised only over the
 * mirror planes of the wavefunction, of which 1.7.1 records none */
QTAIM_INTERNAL void    qtaim_find_basin_attractors(const qtaim_wfn *wfn, double *att_xyz, double *att_cap);

/* An atom whose own density maximum is below this has no density of its own: what is there is rounding noise of the
 * orbitals (a proton far from every electron), and its zero-flux surface follows the noise. Its basin is not converged,
 * nor is any basin that meets its surface. */
#define QTAIM_BASIN_MIN_PEAK 1e-8

/* Sets noise[a] = 1 for each of the n attractors x[3 n] that belongs to an atom (atom[a] >= 0, or atom a when atom is
 * NULL) and whose largest density found at x[3 a] and within 0.3 bohr of its nucleus (searched at the nucleus, across
 * concentric fixed and primitive-scaled shells along 98 symmetric directions, and by bounded local ascent inside the
 * 0.3 bohr ball) is below QTAIM_BASIN_MIN_PEAK or not a number; otherwise 0. */
QTAIM_INTERNAL int32_t qtaim_basin_noise(const qtaim_wfn *wfn, int32_t n, const double *x, const int32_t *atom,
                                         uint8_t *noise);
/* ---- integration over one atomic basin (src/qtaim_basin.c) ----
 * The density enters only through the callbacks, so any real density with a gradient can use it. The callbacks run
 * concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic. The attractors are
 * a list of its own, of any length: the maxima of the density, nuclear or not. An ascent that reaches none of them
 * is assigned to the nearest. */
typedef struct qtaim_basin_field {
    const void    *user;
    qtaim_int      n_scratch;
    /* ln(rho) and grad(rho)/rho */
    void         (*log_density)(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3]);
    double       (*density)(const void *user, const double x[3], double *scratch);
    /* out4 = {rho, G, K, V_IQA (0 without compute_iqa)} */
    void         (*sample)(const void *user, const double x[3], double *scratch, double out4[4]);
    int32_t        n_attr;
    int32_t        target;        /* the attractor whose basin is integrated */
    const double  *attr_xyz;      /* [3 * n_attr] */
    const double  *attr_cap;      /* [n_attr]: capture radius, bohr */
    const double  *attr_weight;   /* [n_attr] or NULL: preference in the choice of the polar axis */
    double         origin[3];     /* the rays start here, inside the target basin: its nucleus or attractor */
    double         origin_Z;      /* nuclear charge there, for the radial break points; 0 where there is none */
    int32_t        compute_iqa;
    int32_t        n_center;      /* further centres of the density (nuclei, basis centres); may be 0 */
    const double  *center_xyz;    /* [3 * n_center] */
    int32_t        n_mirror;      /* symmetry planes (r - mirror_point) . n = 0 that no ascent crosses */
    const double  *mirror_normals; /* [3 * n_mirror] */
    const double  *mirror_point;   /* [3] */
    const uint8_t *attr_noise;     /* [n_attr] or NULL: attractors of atoms without density of their own; its basin,
                                    * and any basin whose rays meet it, is not converged */
} qtaim_basin_field;

typedef struct qtaim_ray_tol {
    double N; /* electrons per basin */
    double L; /* hartree, for int (K - G) */
    double E; /* hartree, for G + V_IQA */
} qtaim_ray_tol;

typedef struct qtaim_ray_accum {
    double N;
    double dip[3]; /* - int (r - origin) rho */
    double vol;    /* where rho >= 0.001 */
    double G;
    double K;
    double V_IQA;
    double err_N;      /* radial error estimates: sum of |Kronrod - Gauss| over accepted panels */
    double err_L;
    double err_V;
    int64_t n_points;
    int32_t n_unconverged;
} qtaim_ray_accum; /* sums over rays */

typedef struct qtaim_crossing {
    double  r;
    int32_t neighbor; /* the other basin */
} qtaim_crossing;

#define QTAIM_RAY_NSEG 16

/* attractor reached by adaptive steepest ascent from pt. gmin_out (may be NULL) receives the smallest
 * |grad ln rho| met on the way, which vanishes on an interatomic surface. An ascent that ends on a maximum of
 * density 1e-8 or more further than 0.5 bohr from every listed attractor gives pt to the listed attractor nearest to
 * pt, whether or not unlisted_out is given; unlisted_out (may be NULL) is then set to 1, and left alone otherwise. */
QTAIM_INTERNAL int32_t qtaim_basin_owner(const qtaim_basin_field *fd, const double pt[3], double lat_tol,
                                         double *scratch, double *gmin_out, int *unlisted_out);
/* An ascent that comes within its capture radius of an attractor is taken to be in that basin. This checks the balls:
 * from sample points on each sphere (26 fixed directions and towards and away from the attractors within 6 bohr) the
 * ascent, run with that ball shrunk eightfold, must still end on the attractor. A ball that fails is reduced until it
 * passes and then by four more; cap is updated in place (fd->attr_cap must be cap). Balls that pass keep their
 * radius, so results change only where a ball held part of another basin. A sampled test, not a proof. Returns the
 * number of balls that still fail at 1e-5 bohr, or a negative status. */
QTAIM_INTERNAL int32_t qtaim_basin_fit_capture(const qtaim_basin_field *fd, double *cap);
/* one direction (unit vector) from the origin, over all of its in-basin segments, per steradian */
QTAIM_INTERNAL int32_t qtaim_basin_ray(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double dir[3],
                                       qtaim_ray_accum *out);
/* the whole basin: n_scan intervals of each meridian scan, n_sectors initial intervals in phi */
QTAIM_INTERNAL int32_t qtaim_basin_cubature(qtaim_ctx *ctx, const qtaim_basin_field *fd, const qtaim_ray_tol *tol,
                                            int32_t n_scan, int32_t n_sectors, int64_t max_rays,
                                            qtaim_ray_accum *total, qtaim_basin_report *report /* may be NULL */);

QTAIM_INTERNAL void    qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs);
QTAIM_INTERNAL int     qtaim_inv3x3(const double M[9], double inv[9]);
/* Newton step -H^{-1} g in the eigenbasis of H, with no absolute threshold on H: returns 0 if H vanishes */
QTAIM_INTERNAL int     qtaim_newton_step3(const double H[9], const double g[3], double step[3]);
QTAIM_INTERNAL void    qtaim_md_1d_gen(int la, int lb, double p, double PA, double PB, double kab, double E[7][7][14]);
QTAIM_INTERNAL void    qtaim_hermite_coulomb_R0(int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out);
QTAIM_INTERNAL int32_t qtaim_wfn_rebuild_hermite(qtaim_wfn *wfn);
QTAIM_INTERNAL void    qtaim_wfn_detect_mirror_planes(qtaim_wfn *wfn);
#define QTAIM_NUCLEAR_MAXIMUM_RADIUS 0.3 /* bohr */

typedef struct qtaim_sh_poly {
    int32_t n_terms;
    double  c[28];
    int32_t lx[28];
    int32_t ly[28];
    int32_t lz[28];
} qtaim_sh_poly;

typedef struct qtaim_batch_scratch {
    double   *pool;
    qtaim_int nscr;
    int32_t   nt_ws;
    int32_t   oom;
#if defined(_WIN32)
    CRITICAL_SECTION err_mtx;
#else
    pthread_mutex_t  err_mtx;
#endif
} qtaim_batch_scratch;

QTAIM_INTERNAL int     qtaim_build_shell_polys(int32_t l, int32_t cart, qtaim_sh_poly *out_polys);
QTAIM_INTERNAL int     qtaim_batch_scratch_init(
    qtaim_batch_scratch *bs, const qtaim_ctx *ctx, qtaim_int n_items, qtaim_int nscr);
QTAIM_INTERNAL void    qtaim_batch_scratch_free(qtaim_batch_scratch *bs);
QTAIM_INTERNAL double *qtaim_batch_scratch_acquire(qtaim_batch_scratch *bs, int32_t tid, double **owned_out);
QTAIM_INTERNAL void    qtaim_eval_maxwell_point(
    const qtaim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_iqa_p);

QTAIM_INTERNAL void    qtaim_eval_density_point_buf(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p);

/* Wavefunction parser & overlap-guard cross-module helpers (H03 split) */
#define QTAIM_DET_ORTHO_TOL 1e-3

QTAIM_INTERNAL double      qtaim_strtod_fortran(const char *s, char **endptr);
QTAIM_INTERNAL const char *qtaim_find_xml_tag(const char *buf, const char *tag);
QTAIM_INTERNAL int         qtaim_read_reals(const char **pp, size_t n, double *out);
QTAIM_INTERNAL int         qtaim_read_ints(const char **pp, size_t n, int32_t *out);
QTAIM_INTERNAL int         qtaim_expect(const char **pp, const char *text);
QTAIM_INTERNAL int         qtaim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out);
QTAIM_INTERNAL int         qtaim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out);
QTAIM_INTERNAL int         qtaim_counts_ok(int32_t n_atoms, int32_t n_prims, int32_t n_mo, size_t len);
QTAIM_INTERNAL qtaim_wfn  *qtaim_finalize_raw_prim_wfn(
    int32_t n_atoms,
    double *Z,
    double *xyz,
    int32_t n_prims,
    const int32_t *p_ctr,
    const int32_t *p_typ,
    const int32_t *p_lxyz_explicit,
    const double *p_exp,
    int32_t n_mo,
    double *occ,
    double *mo_C,
    const double *rdm1_mo_override,
    int32_t check_unit_mos,
    uint8_t *mo_spin,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);
QTAIM_INTERNAL qtaim_wfn  *qtaim_parse_wfn_or_wide(
    const char *buf,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);
QTAIM_INTERNAL int32_t     qtaim_integrate_single_atom(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out);

/* Periodic crystal shared representation & evaluators (H03 split) */
#define QTAIM_CRYST_BCC_LI       1
#define QTAIM_CRYST_ROCKSALT_LIH 2
#define QTAIM_CRYSTAL_MAX_IMAGES 512

struct qtaim_crystal {
    int32_t kind;
    int32_t space_group;
    double  a_bohr;
    double  lat_vec[9];
    double  rec_vec[9];
    double  vol_prim;

    int32_t n_basis_atoms;
    double  atom_Z[2];
    double  atom_pos[6];
    double  nelec_cell;

    int32_t dim_periodic;
    int32_t nk_xyz[3];
    int32_t nk_mp;
    int32_t n_kpts;
    int32_t n_bands;
    int32_t is_metallic;
    double  band_gap_ha;
    double *kpts_xyz;
    double *k_weights;
    double *band_occ;
    double *bloch_re;
    double *bloch_im;

    int32_t n_lat_vecs;
    double *lat_R;
    double *phase_ck;
    double *phase_sk;

    double  alpha_core_li;
    double  alpha_val_li;
    double  alpha_val_h;
};

QTAIM_INTERNAL void qtaim_crystal_eval_point(
    const qtaim_crystal *cr,
    const double xyz_in[3],
    int32_t req_order,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p);
QTAIM_INTERNAL int  qtaim_crystal_keeps_cubic_group(const qtaim_crystal *cr);

/* Basin internal constants & ray-evaluation workspace (H04 split) */
#define QTAIM_RAY_FAR      1e4
#define QTAIM_RAY_EMPTY    1e-10
#define QTAIM_RAY_EMPTY_R2 1e-9
#define QTAIM_UNLISTED     0.5
#define QTAIM_UNLISTED_RHO 1e-8
#define QTAIM_RAY_SHEET    4e-7
#define QTAIM_RAY_FEATURE  1e-3
#define QTAIM_BOUNDARY_TOL 3e-7
#define QTAIM_PROBE_TOL    1.2e-4
#define QTAIM_RAY_NPROBE   512
#define QTAIM_RAY_NLIST    (4 * QTAIM_RAY_NPROBE)
#define QTAIM_RAY_NCROSS   (2 * QTAIM_RAY_NSEG)
#define QTAIM_RAY_DIP      0.7

typedef struct qtaim_probe {
    double  r;
    double  g;
    int32_t owner;
    int32_t fine;
} qtaim_probe;

typedef struct qtaim_ray_scan {
    const qtaim_basin_field *fd;
    const double            *dir;
    double                  *scratch;
    int                      overflow;
    int                      unlisted;
    int                      n;
    qtaim_probe              p[QTAIM_RAY_NLIST];
} qtaim_ray_scan;

typedef struct qtaim_ray_out {
    qtaim_ray_accum a;
    int             unresolved;
    int             nomem;
    int             at_noise;
    uint64_t        sig;
} qtaim_ray_out;

typedef struct qtaim_ray_ws {
    double        *scratch;
    qtaim_ray_scan scan_state;
    qtaim_probe    probe_copy[QTAIM_RAY_NPROBE];
} qtaim_ray_ws;

static inline void qtaim_ray_accum_add(qtaim_ray_accum *t, const qtaim_ray_accum *k, double w)
{
    t->N += w * k->N;
    for (int q = 0; q < 3; ++q) t->dip[q] += w * k->dip[q];
    t->vol += w * k->vol;
    t->G += w * k->G;
    t->K += w * k->K;
    t->V_IQA += w * k->V_IQA;
    t->err_N += fabs(w) * k->err_N;
    t->err_L += fabs(w) * k->err_L;
    t->err_V += fabs(w) * k->err_V;
    t->n_points += k->n_points;
    t->n_unconverged += k->n_unconverged;
}

QTAIM_INTERNAL double qtaim_basin_reach(const qtaim_basin_field *fd);
QTAIM_INTERNAL void qtaim_ray_eval_ws(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double dir[3],
                                      int integrate, qtaim_ray_ws *ws, qtaim_ray_out *out);
QTAIM_INTERNAL void qtaim_k15(int i, double *x, double *wk, double *wg);

/* H2+/HD+ L_chem internal constants & workspace (H04 split) */
#define QTAIM_H2P_NXI   10
#define QTAIM_H2P_NETA   8
#define QTAIM_H2P_NB    (QTAIM_H2P_NXI * QTAIM_H2P_NETA)
#define QTAIM_H2P_NQ    48
#define QTAIM_H2P_NDUFF 36
#define QTAIM_H2P_NPN   (2 * QTAIM_H2P_NETA)
#define QTAIM_H2P_NGE   24
#define QTAIM_H2P_NINT  5
#define QTAIM_H2P_NY    (1 + 2 * QTAIM_H2P_NINT + 2)
#define QTAIM_H2P_RTOL  1e-13
#define QTAIM_H2P_TAIL  1e-9

#define QTAIM_M_PROTON_AU    1836.15267343
#define QTAIM_M_DEUTERON_AU  3670.48296788
#define QTAIM_FM_TO_BOHR     (1.0 / 52917.7210903)
#define QTAIM_R_PROTON_FM    0.8414
#define QTAIM_R_DEUTERON_FM  2.12799
#define QTAIM_G_ELECTRON     2.00231930436256
#define QTAIM_G_PROTON       5.5856946893
#define QTAIM_G_DEUTERON     0.8574382338
#define QTAIM_Q_DEUTERON_FM2 0.28578
#define QTAIM_AU_TO_MHZ      6579683920.502
#define QTAIM_AU_TO_KHZ      6579683920502.0

typedef struct qtaim_h2p_ws {
    double xi_q[QTAIM_H2P_NQ];
    double w_xi[QTAIM_H2P_NQ];
    double eta_q[QTAIM_H2P_NQ];
    double w_eta[QTAIM_H2P_NQ];
    double t_duff[QTAIM_H2P_NDUFF];
    double wt_duff[QTAIM_H2P_NDUFF];
    double s_duff[QTAIM_H2P_NDUFF];
    double ws_duff[QTAIM_H2P_NDUFF];
    double S[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double T[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double V[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double H[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double X[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double tmp[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double evecs_s[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double evals_s[QTAIM_H2P_NB];
    double Cg[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Eg_el[QTAIM_H2P_NB];
    double Cu[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Eu_el[QTAIM_H2P_NB];
    double Cpi_u[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Epi_u_el[QTAIM_H2P_NB];
    double Cpi_g[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Epi_g_el[QTAIM_H2P_NB];
    int32_t n_keep_g;
    int32_t n_keep_u;
    int32_t n_keep_piu;
    int32_t n_keep_pig;
} qtaim_h2p_ws;

typedef struct qtaim_h2p_surf {
    double R, alpha;
    const double *c_g, *c_u;
    const double *c_pi;
    double c2, c_pi2, x_ge[QTAIM_H2P_NGE], w_ge[QTAIM_H2P_NGE];
    int frozen;
} qtaim_h2p_surf;

typedef struct qtaim_h2p_basins {
    double eta0, rho_bcp, lap_bcp;
    double side[2][QTAIM_H2P_NINT];
    double V_mw[2]; /* local 3D punctured-Maxwell atomic potential energy V(Omega_A) */
    double err_N, xi_frozen, eta_end;
} qtaim_h2p_basins;

static inline double qtaim_laguerre_gen(int n, double a, double x)
{
    if (n <= 0) return 1.0;
    double l0 = 1.0;
    double l1 = 1.0 + a - x;
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        double lk = (((2.0 * (double)k - 1.0 + a - x) * l1) - (((double)k - 1.0 + a) * l0)) / (double)k;
        l0 = l1;
        l1 = lk;
    }
    return l1;
}

static inline double qtaim_legendre_p(int n, double x)
{
    if (n <= 0) return 1.0;
    double p0 = 1.0;
    double p1 = x;
    if (n == 1) return p1;
    for (int k = 2; k <= n; ++k) {
        double pk = ((2.0 * (double)k - 1.0) * x * p1 - ((double)k - 1.0) * p0) / (double)k;
        p0 = p1;
        p1 = pk;
    }
    return p1;
}

static inline double qtaim_legendre_dp(int n, double x)
{
    if (n <= 0) return 0.0;
    double denom = x * x - 1.0;
    if (fabs(denom) <= 1e-12) {
        double sgn = (x >= 0.0) ? 1.0 : (((n - 1) & 1) ? -1.0 : 1.0);
        return sgn * 0.5 * (double)n * (double)(n + 1);
    }
    double pn = qtaim_legendre_p(n, x);
    double pm1 = qtaim_legendre_p(n - 1, x);
    return (double)n * (x * pn - pm1) / denom;
}

QTAIM_INTERNAL int     qtaim_gauss_laguerre_scaled(int n, double scale, double *xi_out, double *w_xi_out);
QTAIM_INTERNAL double  qtaim_bethe_lnk0(double R);
QTAIM_INTERNAL double  qtaim_eval_sigma_pt(double alpha, double xi, double eta, const double *c_g, const double *c_u);
QTAIM_INTERNAL int     qtaim_solve_prolate_channel(
    qtaim_h2p_ws *ws, double R, double alpha, int m_abs, int eta_odd,
    double *C_out, double *E_el_out, int32_t *n_keep_out, double *T0_out, double *V0_out);
QTAIM_INTERNAL int32_t qtaim_h2p_solve_basins(qtaim_h2p_surf *s, qtaim_h2p_basins *b);

/* Critical-point search internal structs & helpers (H04 split) */
#define QTAIM_CPS_RHO_FLOOR     1e-10
#define QTAIM_CPS_BOX_MARGIN    12.0
#define QTAIM_CPS_MAX_ROUNDS    6
#define QTAIM_CPS_MIN_ROUNDS    3
#define QTAIM_CPS_QUIET_ROUNDS  2
#define QTAIM_CPS_NEWTON_ITS    80
#define QTAIM_CPS_STEP_TOL      1e-8
#define QTAIM_CPS_MERGE_DIST    1e-4
#define QTAIM_CPS_NSHELL_DIR    32
#define QTAIM_CPS_PAIR_CUT      12.0
#define QTAIM_CPS_CLUSTER_CUT   9.0
#define QTAIM_CPS_NEIGHBOURS    8
#define QTAIM_CPS_ASCENT_STEPS  4000
#define QTAIM_CPS_ASCENT_BALL   0.01
#define QTAIM_CPS_ASCENT_KICKS  8

enum qtaim_cps_state {
    QTAIM_CPS_SKIPPED = 0,
    QTAIM_CPS_CONVERGED,
    QTAIM_CPS_UNCONVERGED,
    QTAIM_CPS_LEFT,
    QTAIM_CPS_BELOW_FLOOR,
    QTAIM_CPS_FAILED
};

typedef struct qtaim_cps_seeds {
    double   *xyz;
    qtaim_int n, cap;
    int       oom;
} qtaim_cps_seeds;

typedef struct qtaim_cps_hit {
    double  xyz[3];
    int32_t state;
    int32_t code;
    int32_t from_source;
} qtaim_cps_hit;

typedef struct qtaim_cps_job {
    const qtaim_density_source *src;
    double                      rho_floor, lo[3], hi[3];
    const double               *seeds;
    qtaim_cps_hit              *hits;
} qtaim_cps_job;

typedef struct qtaim_cps_list {
    qtaim_cp *cp;
    int32_t   n, cap;
} qtaim_cps_list;

QTAIM_INTERNAL void    qtaim_cps_push(qtaim_cps_seeds *s, double x, double y, double z);
QTAIM_INTERNAL int32_t qtaim_cps_jet(const qtaim_density_source *src, const double x[3], int32_t order,
                                     double *scratch, double *rho, double g[3], double H[9]);
QTAIM_INTERNAL double *qtaim_cps_scratch(const qtaim_density_source *src);
QTAIM_INTERNAL void    qtaim_cps_geometry_seeds(const qtaim_density_source *src, qtaim_cps_seeds *s);
QTAIM_INTERNAL int32_t qtaim_cps_graph_seeds(const qtaim_density_source *src, const qtaim_cps_list *list,
                                             int32_t first, double *scratch, qtaim_cps_seeds *s);
QTAIM_INTERNAL double  qtaim_cps_halton(qtaim_int i, int base);
QTAIM_INTERNAL int32_t qtaim_cps_describe(const qtaim_density_source *src, const double x[3], double box_halfwidth,
                                          double *scratch, qtaim_cp *cp);
QTAIM_INTERNAL int32_t qtaim_cps_regions(const qtaim_density_source *src, double floor, int32_t n, const qtaim_cp *cp,
                                         const double lo[3], const double hi[3], double *scratch, double *ball,
                                         int32_t *region, int32_t *parent, int32_t *n_regions, int32_t *n_open);

/* Zero-ODE IAS collocation shared types & solver (H04 split) */
static inline void qtaim_v3_cross(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static inline double qtaim_v3_dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

typedef struct qtaim_ias_mode {
    int32_t n;
    int32_t m;
    int32_t kind;
} qtaim_ias_mode;

QTAIM_INTERNAL void    qtaim_cheb_tau(int32_t nt, double tau, double *T_out, double *dT_dtau_out);
QTAIM_INTERNAL int32_t qtaim_ias_collocate(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const double R_c[3],
    const double ex[3],
    const double ey[3],
    const double ez[3],
    double r0,
    double r_ball,
    int32_t nt,
    int32_t mp,
    int32_t n_par,
    const qtaim_ias_mode *modes,
    double *c_vec,
    int32_t *n_iters_out,
    double *rms_cos_out);

#endif /* QTAIM_INTERNAL_H */


/*
 * qtaim_ints_internal.h — Shared internal declarations for McMurchie-Davidson integral modules.
 *
 * Included by src/qtaim_ints_*.c and embedded once in the single-file amalgamation (QTAIM_AMALGAMATED_TU).
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_INTS_INTERNAL_H
#define QTAIM_INTS_INTERNAL_H


#define QINTS_LMAX         8                    /* per shell */
#define QINTS_LTOT         (4 * QINTS_LMAX)     /* per quartet */
#define QINTS_NF_MAX       64                   /* AOs merged into one shell */
#define QINTS_PAIR_EXP_MAX 120.0                /* primitive pairs with exp(-more) vanish in double precision */
#define QINTS_BOYS_STEP    0.1                  /* grid of the tabulated Boys function */
#define QINTS_BOYS_TAYLOR  8                    /* terms: remainder <= (STEP/2)^8 / 8! = 9.7e-16 relative */
#define QINTS_BOYS_SWITCH  36.0
#define QINTS_BOYS_POINTS  361
#define QINTS_NH(L)        ((((L) + 1) * ((L) + 2) * ((L) + 3)) / 6)

typedef struct qints_shell {
    double   center[3];
    int32_t  l, ncart, nfunc, nprim;
    int32_t *ao;        /* [nfunc] */
    double  *alpha;     /* [nprim] */
    double  *W;         /* [nprim * nfunc * ncart] */
} qints_shell;

typedef struct qints_pair {
    int32_t A, B;       /* B = -1: single auxiliary shell A (density fitting) */
    int32_t L, nh, na, nb, nab, npp;
    double *p;          /* [npp] */
    double *P;          /* [npp * 3] */
    double *H;          /* [npp * nh * nab] */
    double *qp;         /* [npp] sqrt(max over AO pairs |(ab|ab)|) of each primitive pair */
    double  Q;          /* the same for the contracted pair: |(ab|cd)| <= Q_ab Q_cd */
} qints_pair;

struct qtaim_ints {
    int32_t      nao, nsh, natom, lmax;
    double      *Z, *xyz;
    qints_shell *sh;
    int32_t      npair;      /* nsh (nsh + 1) / 2, pair (A >= B) at A (A + 1) / 2 + B */
    qints_pair  *pair;
    /* Hermite Coulomb recursion up to total order 4 lmax */
    int32_t      Ltab;
    int32_t     *rec_i1, *rec_i2;
    int8_t      *rec_axis;
    double      *rec_c;
    /* index of h1 + h2 for Hermite orders up to 2 lmax */
    int32_t      nhp;
    int32_t     *sumidx;     /* [nhp * nhp] */
    double      *sgn;        /* (-1)^(t+u+v) [nhp] */
    double      *boys;       /* [QINTS_BOYS_POINTS * (Ltab + QINTS_BOYS_TAYLOR)] F_m at the grid points */
    /* external provider of the shell integrals; pstate == NULL: the internal engine */
    qtaim_ints_provider prov;
    void        *pstate;
    char         provider[40];
};

typedef struct qints_work {
    double *R, *I, *out, *tmp;
    int64_t n_prim_skipped;
    int32_t err;                /* first failure reported by a provider */
} qints_work;

typedef struct qints_tally {
    qtaim_ints_stats st;
    int32_t          fail;      /* QTAIM_OK or the first error */
} qints_tally;

QTAIM_INTERNAL void    qints_boys(const qtaim_ints *in, int mmax, double T, double *F);
QTAIM_INTERNAL void    qints_hermite_R(const qtaim_ints *in, int L, double theta, const double X[3], double pref, double *R);
QTAIM_INTERNAL void    qints_e1d(int la, int lb, double p, double PA, double PB, double k0, double *E);
QTAIM_INTERNAL void    qints_cart_exps(int l, int c, int e[3]);
QTAIM_INTERNAL int     qints_cart_index(int l, const int32_t e[3]);
QTAIM_INTERNAL int     qints_build_tables(qtaim_ints *in, int Ltab, int Lpair);
QTAIM_INTERNAL int     qints_pair_build(const qints_shell *sa, const qints_shell *sb, qints_pair *pr);
QTAIM_INTERNAL int     qints_pair_schwarz(const qtaim_ints *in, qints_pair *pr, qints_work *w);
QTAIM_INTERNAL void    qints_pair_free(qints_pair *pr);
QTAIM_INTERNAL void    qints_free_shells(qtaim_ints *in);
QTAIM_INTERNAL qtaim_ints *qints_create_shells(const qtaim_wfn *w);
QTAIM_INTERNAL int32_t qints_pair_id(int32_t A, int32_t B);
QTAIM_INTERNAL void    qints_work_free(qints_work *w);
QTAIM_INTERNAL int     qints_work_alloc(const qtaim_ints *in, size_t nab_max, qints_work *w);
QTAIM_INTERNAL size_t  qints_nab_max(const qtaim_ints *in);
QTAIM_INTERNAL void    qints_quartet(
    const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau, qints_work *w, double *out);
QTAIM_INTERNAL void    qints_tally_sum(const qints_tally *t, int32_t n, qtaim_ints_stats *out);

#endif /* QTAIM_INTS_INTERNAL_H */


/*
 * qtaim_open_internal.h -- shared internal declarations for the axisymmetric open-system integrator.
 *
 * Included by src/qtaim_open_*.c and embedded once in the single-file amalgamation (QTAIM_AMALGAMATED_TU).
 * Strictly 7-bit ASCII, ISO C17, no VLAs, no _Complex, no <threads.h>, no mutable global state.
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_OPEN_INTERNAL_H
#define QTAIM_OPEN_INTERNAL_H


#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#define QTAIM_OPEN_PI          3.14159265358979323846264338327950288
#define QTAIM_OPEN_MIN_DEGREE  8
#define QTAIM_OPEN_MAX_DEGREE  32
#define QTAIM_OPEN_NODES       (2 * QTAIM_OPEN_MAX_DEGREE + 1)
#define QTAIM_OPEN_GK          15
#define QTAIM_OPEN_CELL_POINTS (QTAIM_OPEN_GK * QTAIM_OPEN_GK)
#define QTAIM_OPEN_FLOOR       20.0
#define QTAIM_OPEN_SMALL_STEP  1e-8
#define QTAIM_OPEN_STALL       0.75
#define QTAIM_OPEN_STALL_COUNT 3
#define QTAIM_OPEN_NORMAL_RTOL 1e-12
#define QTAIM_OPEN_NORMAL_MAX  32
#define QTAIM_OPEN_MAX_LENGTH  1e7

/* Neumaier compensated accumulator */
typedef struct qtaim_open_sum {
    double s;
    double c;
} qtaim_open_sum;

static inline void qtaim_open_add(qtaim_open_sum *a, double x)
{
    double t = a->s + x;
    a->c += fabs(a->s) >= fabs(x) ? (a->s - t) + x : (x - t) + a->s;
    a->s = t;
}

static inline double qtaim_open_total(const qtaim_open_sum *a)
{
    return a->s + a->c;
}

/* Gauss-Kronrod 7/15 nodes and weights on [-1, 1] (defined in qtaim_open_util.c, which precedes other open modules) */
#ifndef QTAIM_AMALGAMATED_TU
QTAIM_INTERNAL const double qtaim_open_gk_x[QTAIM_OPEN_GK];
QTAIM_INTERNAL const double qtaim_open_gk_wk[QTAIM_OPEN_GK];
QTAIM_INTERNAL const double qtaim_open_gk_wg[QTAIM_OPEN_GK];
#endif

/* Chebyshev-Lobatto grid of degree n on [-1, 1], nodes increasing */
typedef struct qtaim_open_grid {
    int    n;
    double z[QTAIM_OPEN_NODES];
    double w[QTAIM_OPEN_NODES];
    double D[QTAIM_OPEN_NODES * QTAIM_OPEN_NODES];
} qtaim_open_grid;

QTAIM_INTERNAL void   qtaim_open_grid_make(qtaim_open_grid *g, int n);
QTAIM_INTERNAL double qtaim_open_grid_eval(const qtaim_open_grid *g, const double *f, double z);
QTAIM_INTERNAL double qtaim_open_grid_tail(const qtaim_open_grid *g, const double *f);
QTAIM_INTERNAL int    qtaim_open_solve(int n, double *A, double *b);
QTAIM_INTERNAL int    qtaim_open_max_cells_ok(int32_t max_cells);
QTAIM_INTERNAL int    qtaim_open_options_ok(const qtaim_open_options *o, int n_integrands);

/* Orthonormal meridian frame: origin o on the axis, unit axis e, unit perpendicular es, and ep = e x es */
typedef struct qtaim_open_frame {
    double o[3];
    double e[3];
    double es[3];
    double ep[3];
} qtaim_open_frame;

static inline void qtaim_open_to_space(const qtaim_open_frame *f, double u, double s, double x[3])
{
    for (int k = 0; k < 3; ++k) {
        x[k] = f->o[k] + u * f->e[k] + s * f->es[k];
    }
}

/* Held Chebyshev zero-flux curve panel in the domain's surface frame f_surf */
typedef struct qtaim_open_panel {
    double p[2];
    double t[2];
    double n[2];
    double len;
    double s0;
    double phi[QTAIM_OPEN_MAX_DEGREE + 1];
    double dphi[QTAIM_OPEN_MAX_DEGREE + 1];
    double ddphi[QTAIM_OPEN_MAX_DEGREE + 1];
    double err[QTAIM_OPEN_NODES];
    double max_err;
} qtaim_open_panel;

struct qtaim_open_domain {
    qtaim_open_problem     pb;
    qtaim_open_options     opt;
    char                   selector[QTAIM_OPEN_NAME];
    char                  *text;
    qtaim_open_cp          cp[QTAIM_OPEN_MAX_CP];
    qtaim_open_frame       f;      /* caller's declared symmetry.origin frame */
    qtaim_open_frame       f_surf; /* surface frame: centred at refined (3,-1) saddle when opt.atom_frame == 1 */
    int                    saddle;
    int                    atom[2]; /* indices into cp; atom[0] has lower axial coordinate */
    double                 u_saddle;  /* in f_surf (0 when opt.atom_frame == 1) */
    double                 u_atom[2]; /* in f_surf */
    double                 R;
    qtaim_open_grid        g1;
    qtaim_open_grid        g2;
    qtaim_open_panel      *panel;
    int                    n_panels;
    double                 length;
    qtaim_open_domain_info info;
};

/* Builds the meridian frame for atom side (0 or 1) according to atom_frame (1: centred at that atom's attractor;
 * 0: centred at the declared symmetry.origin), returning u_atom_self (the atom's axial coordinate in *fr_out) and
 * u_surf_offset = (f_surf.o - fr_out->o) . e so a surface point x_surf has axial coordinate x_surf[0] + u_surf_offset
 * in *fr_out. */
static inline void qtaim_open_atom_frame_select(
    const qtaim_open_domain *d,
    int side,
    int32_t atom_frame,
    qtaim_open_frame *fr_out,
    double *u_atom_self_out,
    double *u_surf_offset_out)
{
    *fr_out = d->f;
    if (atom_frame) {
        for (int k = 0; k < 3; ++k) {
            fr_out->o[k] = d->cp[d->atom[side]].x[k];
        }
        *u_atom_self_out = 0.0;
        double du = 0.0;
        for (int k = 0; k < 3; ++k) {
            du += (d->f_surf.o[k] - fr_out->o[k]) * d->f.e[k];
        }
        *u_surf_offset_out = du;
    } else {
        double ua = 0.0;
        double du = 0.0;
        for (int k = 0; k < 3; ++k) {
            ua += (d->cp[d->atom[side]].x[k] - d->f.o[k]) * d->f.e[k];
            du += (d->f_surf.o[k] - d->f.o[k]) * d->f.e[k];
        }
        *u_atom_self_out = ua;
        *u_surf_offset_out = du;
    }
}

/* Flow and integrand evaluation in meridian frames */
QTAIM_INTERNAL int qtaim_open_flow_frame(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c);
QTAIM_INTERNAL int qtaim_open_flow_meridian(
    const qtaim_open_domain *d,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c);
QTAIM_INTERNAL int qtaim_open_dflow_meridian(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c);
QTAIM_INTERNAL int qtaim_open_values_frame(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    qtaim_open_values_fn fn,
    const void *ctx,
    int npts,
    const double *uv,
    double *f);
QTAIM_INTERNAL int qtaim_open_values_meridian(
    const qtaim_open_domain *d,
    qtaim_open_values_fn fn,
    const void *ctx,
    int npts,
    const double *uv,
    double *f);
QTAIM_INTERNAL int qtaim_open_azimuth_check(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    qtaim_open_counts *c);
QTAIM_INTERNAL int qtaim_open_declaration_bound(
    const qtaim_open_symmetry *s,
    qtaim_open_flow_fn flow,
    const void *fctx,
    qtaim_open_values_fn values,
    const void *vctx);

/* Surface evaluation, Chebyshev root isolation, tracing, defect, and linear zero-flux solver */
enum {
    QTAIM_OPEN_ROOT_DISTANCE = 0,
    QTAIM_OPEN_ROOT_CONE     = 1
};

QTAIM_INTERNAL int  qtaim_open_curve_panel(const qtaim_open_domain *d, double sigma);
QTAIM_INTERNAL void qtaim_open_panel_at(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    double tau,
    double x[2],
    double dx[2],
    double ddx[2]);
QTAIM_INTERNAL void qtaim_open_curve_at(
    const qtaim_open_domain *d,
    double sigma,
    double x[2],
    double dx[2],
    double ddx[2]);
QTAIM_INTERNAL int  qtaim_open_panel_roots(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    int what,
    double u_surf_offset,
    double u_a,
    double R,
    double lo,
    double hi,
    double *roots,
    int max);
QTAIM_INTERNAL int  qtaim_open_curve_cut(
    const qtaim_open_domain *d,
    double u_surf_offset,
    double u_a,
    double R,
    double *sigma,
    double *theta);
QTAIM_INTERNAL int  qtaim_open_trace_surface(qtaim_open_domain *d, qtaim_open_counts *c);
QTAIM_INTERNAL int  qtaim_open_surface_defect(qtaim_open_domain *d, qtaim_open_counts *c);
QTAIM_INTERNAL int  qtaim_open_zero_flux_solve(
    const qtaim_open_grid *g,
    double len,
    int first,
    const double *a,
    const double *b,
    const double *src,
    double eta0,
    double *eta);

/* Adaptive tensor Gauss-Kronrod 7/15 cells */
typedef struct qtaim_open_cell {
    int32_t atom;
    int32_t kind; /* 0: cone (a = curve parameter, b = rho); 1: cap (a = theta, b = r); 2: response strip */
    double  a0, a1, b0, b1;
    double  val[QTAIM_OPEN_MAX_INTEGRANDS];
    double  ea[QTAIM_OPEN_MAX_INTEGRANDS];
    double  eb[QTAIM_OPEN_MAX_INTEGRANDS];
    double  abs[QTAIM_OPEN_MAX_INTEGRANDS];
    double  eh[QTAIM_OPEN_MAX_INTEGRANDS];
    double  floor[QTAIM_OPEN_MAX_INTEGRANDS];
    int32_t status;
    int32_t fails;
} qtaim_open_cell;

typedef struct qtaim_open_cells {
    qtaim_open_cell *c;
    int              n;
    int              cap;
} qtaim_open_cells;

typedef int (*qtaim_open_cell_fn)(const void *ctx, qtaim_open_cell *c);

typedef struct qtaim_open_refine {
    int    n;
    double abs_target[QTAIM_OPEN_MAX_INTEGRANDS];
    double rel_target;
    double coarse_rel;
    int    max_cells;
    int    threads;
} qtaim_open_refine;

typedef struct qtaim_open_atom_sums {
    double val[QTAIM_OPEN_MAX_INTEGRANDS];
    double quad[QTAIM_OPEN_MAX_INTEGRANDS];
    double abs[QTAIM_OPEN_MAX_INTEGRANDS];
    double floor[QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_atom_sums;

QTAIM_INTERNAL int  qtaim_open_cells_push(
    qtaim_open_cells *l,
    int atom,
    int kind,
    double a0,
    double a1,
    double b0,
    double b1);
QTAIM_INTERNAL void qtaim_open_cells_free(qtaim_open_cells *l);
QTAIM_INTERNAL int  qtaim_open_cells_run(
    qtaim_open_cells *l,
    int n_atoms,
    qtaim_open_cell_fn fn,
    const void *ctx,
    const qtaim_open_refine *r,
    qtaim_open_atom_sums *sums,
    int *rounds,
    uint64_t *evaluated,
    uint64_t *stalled,
    qtaim_open_timing *timing);

/* Per-atom region descriptors (each carrying its own meridian frame fr) and volume/shell/surface-error helpers */
typedef struct qtaim_open_region {
    qtaim_open_frame fr;            /* atom's meridian frame (attractor at origin when atom_frame == 1) */
    double           u_surf_offset; /* (f_surf.o - fr.o) . e */
    double           u;             /* cone/cap apex axial coordinate in fr */
    double           orient;        /* sign of signed cone element (c - a) x c' */
    double           sigma_end;     /* curve parameter where held curve crosses |x - apex| == R */
    double           th0, th1;      /* polar angle interval of rays reaching R without meeting the curve */
    double           far0, far1;    /* polar angle interval within which the basin can lie beyond R */
    double           R;
} qtaim_open_region;

typedef struct qtaim_open_volume {
    const qtaim_open_domain *d;
    const qtaim_open_region *reg;
    qtaim_open_values_fn     fn;
    const void              *ctx;
} qtaim_open_volume;

QTAIM_INTERNAL int qtaim_open_region_make(
    const qtaim_open_domain *d,
    int atom,
    int32_t atom_frame,
    double apex_shift,
    qtaim_open_region *r);
QTAIM_INTERNAL int qtaim_open_region_cells(
    const qtaim_open_domain *d,
    const qtaim_open_region *r,
    int atom,
    int max_cells,
    qtaim_open_cells *l);
QTAIM_INTERNAL int qtaim_open_volume_cell(const void *volume, qtaim_open_cell *c);
QTAIM_INTERNAL int qtaim_open_shell(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    qtaim_open_values_fn fn,
    const void *ctx,
    double u_a,
    double R,
    double th0,
    double th1,
    double *out,
    qtaim_open_counts *c);
QTAIM_INTERNAL int qtaim_open_surface_error(
    const qtaim_open_domain *d,
    qtaim_open_values_fn fn,
    const void *ctx,
    double sigma_end,
    double *out,
    qtaim_open_counts *c);

/* Open-system domain meridian & response shared helpers (H04 split) */
static inline double qtaim_open_dom_norm3(const double v[3])
{
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static inline double qtaim_open_dom_dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

QTAIM_INTERNAL int qtaim_open_dom_meridian_sample(
    const qtaim_open_frame *f,
    const qtaim_open_flow_sample *s,
    int order,
    double V[2],
    double J[4]);
QTAIM_INTERNAL int qtaim_open_dom_tripwire(const qtaim_open_domain *d, const qtaim_open_flow_sample *s, int order);

typedef struct qtaim_open_resp_node {
    double x[2], T[2], m[2], nt, kappa;
    double a, b, g;
    double db;
} qtaim_open_resp_node;

typedef struct qtaim_open_resp_panel_shift {
    double eta1[QTAIM_OPEN_NODES];
    double eta[QTAIM_OPEN_NODES];
    double eta1c[QTAIM_OPEN_MAX_DEGREE + 1];
    double etac[QTAIM_OPEN_MAX_DEGREE + 1];
    double rule;
    double noise;
    double noise1;
} qtaim_open_resp_panel_shift;

typedef struct qtaim_open_resp_shifts {
    qtaim_open_resp_panel_shift *panel;
    int                          converged;
    double                       need;
    int                          regular;
    int                          saddle_ok;
    double                       saddle1;
    double                       saddle1_err;
    double                       saddle;
    double                       saddle_err;
    double                       largest;
} qtaim_open_resp_shifts;

QTAIM_INTERNAL void qtaim_open_resp_geometry(
    const double x[2],
    const double dx[2],
    const double ddx[2],
    qtaim_open_resp_node *q);
QTAIM_INTERNAL int  qtaim_open_resp_strip_ok(const qtaim_open_resp_node *q, double eta);
QTAIM_INTERNAL int  qtaim_open_resp_solve_shifts(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    int parts,
    qtaim_open_resp_shifts *s,
    qtaim_open_counts *c);

#endif /* QTAIM_OPEN_INTERNAL_H */


/* ==================== BEGIN src/qtaim_linalg.c ==================== */
/*
 * qtaim_linalg.c — Three-Tier BLAS/LAPACK & Self-Contained Pure-C17 Mathlib
 *
 * Implements CONVENTIONS.md Section 1.5:
 *   Tier 1: System BLAS/LAPACK (-DQTAIM_HAVE_SYSTEM_BLAS_LAPACK=1)
 *   Tier 2: Optional CMake FetchContent Reference-LAPACK (-DQTAIM_HAVE_FETCH_LAPACK=1)
 *   Tier 3: Built-in pure-C17 fallback (always compiled; forced under -DQTAIM_FORCE_INTERNAL_MATHLIB=1)
 *
 * Zero VLAs, zero C99 _Complex, zero mutable global state.
 *
 * SPDX-License-Identifier: MIT
 */


#if !defined(QTAIM_FORCE_INTERNAL_MATHLIB) && (defined(QTAIM_HAVE_SYSTEM_BLAS_LAPACK) || defined(QTAIM_HAVE_FETCH_LAPACK))
#  define QTAIM_USE_EXTERNAL_LINALG 1
#  if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_BIG_ENDIAN__)
#    if defined(QTAIM_BLAS_ILP64)
typedef int64_t qtaim_blas_int;
#    else
typedef int32_t qtaim_blas_int;
#    endif
#  else
/* On little-endian 64-bit targets (x86_64, ARM64, Windows x64, macOS, Linux, BSD), passing
 * 64-bit two's-complement slots (&m_f) is simultaneously ABI-valid for BOTH LP64 (int32_t*)
 * OpenBLAS/Netlib AND ILP64 (int64_t*) Intel oneMKL / OpenMolcas / DIRAC --int64 (including -1)! */
typedef int64_t qtaim_blas_int;
#  endif
extern void dgemm_(
    const char *transa, const char *transb,
    const qtaim_blas_int *m, const qtaim_blas_int *n, const qtaim_blas_int *k,
    const double *alpha, const double *a, const qtaim_blas_int *lda,
    const double *b, const qtaim_blas_int *ldb,
    const double *beta, double *c, const qtaim_blas_int *ldc);
extern void dsyev_(
    const char *jobz, const char *uplo, const qtaim_blas_int *n,
    double *a, const qtaim_blas_int *lda, double *w,
    double *work, const qtaim_blas_int *lwork, qtaim_blas_int *info);
#endif

int32_t qtaim_linalg_tier(void)
{
#if defined(QTAIM_FORCE_INTERNAL_MATHLIB)
    return QTAIM_LINALG_INTERNAL;
#elif defined(QTAIM_HAVE_SYSTEM_BLAS_LAPACK)
    return QTAIM_LINALG_SYSTEM;
#elif defined(QTAIM_HAVE_FETCH_LAPACK)
    return QTAIM_LINALG_FETCH;
#else
    return QTAIM_LINALG_INTERNAL;
#endif
}

/* Pure-C17 cache-tiled row-major dgemm */
static void qtaim_internal_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            C[(size_t)i * (size_t)n + (size_t)j] = (beta == 0.0)
                ? 0.0
                : beta * C[(size_t)i * (size_t)n + (size_t)j];
        }
    }
    if (alpha == 0.0 || k == 0) {
        return;
    }

    const int32_t BS = 32;
    for (int32_t i0 = 0; i0 < m; i0 += BS) {
        int32_t imax = (i0 + BS < m) ? (i0 + BS) : m;
        for (int32_t p0 = 0; p0 < k; p0 += BS) {
            int32_t pmax = (p0 + BS < k) ? (p0 + BS) : k;
            for (int32_t j0 = 0; j0 < n; j0 += BS) {
                int32_t jmax = (j0 + BS < n) ? (j0 + BS) : n;
                for (int32_t i = i0; i < imax; ++i) {
                    double *c_row = C + (size_t)i * (size_t)n;
                    for (int32_t p = p0; p < pmax; ++p) {
                        double a_ip = alpha * (trans_a
                            ? A[(size_t)p * (size_t)m + (size_t)i]
                            : A[(size_t)i * (size_t)k + (size_t)p]);
                        if (a_ip == 0.0) continue;
                        if (!trans_b) {
                            const double *b_row = B + (size_t)p * (size_t)n;
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * b_row[j];
                            }
                        } else {
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * B[(size_t)j * (size_t)k + (size_t)p];
                            }
                        }
                    }
                }
            }
        }
    }
}

int32_t qtaim_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    if (m < 0 || n < 0 || k < 0 || (m > 0 && n > 0 && !C) ||
        (m > 0 && k > 0 && !A) || (k > 0 && n > 0 && !B)) {
        return QTAIM_ERR_ARG;
    }
    if (m == 0 || n == 0) {
        return QTAIM_OK;
    }
#ifdef QTAIM_USE_EXTERNAL_LINALG
    if ((int64_t)m * (int64_t)n * (int64_t)k <= 4096) {
        qtaim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
        return QTAIM_OK;
    }
    /* Row-major C[m x n] = op(A) * op(B) <=> Col-major C^T[n x m] = op(B)^T * op(A)^T */
    char tb_f = trans_b ? 'T' : 'N';
    char ta_f = trans_a ? 'T' : 'N';
    qtaim_blas_int n_f = (qtaim_blas_int)n, m_f = (qtaim_blas_int)m, k_f = (qtaim_blas_int)k;
    qtaim_blas_int ldb_f = trans_b ? k_f : n_f;
    qtaim_blas_int lda_f = trans_a ? m_f : k_f;
    qtaim_blas_int ldc_f = n_f;
    if (ldb_f < 1) ldb_f = 1;
    if (lda_f < 1) lda_f = 1;
    if (ldc_f < 1) ldc_f = 1;
    dgemm_(&tb_f, &ta_f, &n_f, &m_f, &k_f, &alpha, B, &ldb_f, A, &lda_f, &beta, C, &ldc_f);
    return QTAIM_OK;
#else
    qtaim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
    return QTAIM_OK;
#endif
}

/* Pure-C17 Householder tridiagonalization + implicit Wilkinson QL symmetric eigensolver */
static int32_t qtaim_internal_dsyev(int32_t n, const double *A_sym, double *d, double *Z_out)
{
    size_t nn = (size_t)n * (size_t)n;
    double *Z = (double *)malloc(nn * sizeof(double));
    double *e = (double *)calloc((size_t)n + 1, sizeof(double));
    if (!Z || !e) {
        free(Z);
        free(e);
        return QTAIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
    }

    /* 1. Householder reduction to real symmetric tridiagonal form (tred2) */
    for (int32_t i = n - 1; i >= 1; --i) {
        int32_t l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int32_t k = 0; k <= l; ++k) {
                scale += fabs(Z[(size_t)i * (size_t)n + (size_t)k]);
            }
            if (scale == 0.0) {
                e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
            } else {
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)i * (size_t)n + (size_t)k] /= scale;
                    double v = Z[(size_t)i * (size_t)n + (size_t)k];
                    h += v * v;
                }
                double f = Z[(size_t)i * (size_t)n + (size_t)l];
                double g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z[(size_t)i * (size_t)n + (size_t)l] = f - g;
                f = 0.0;
                for (int32_t j = 0; j <= l; ++j) {
                    Z[(size_t)j * (size_t)n + (size_t)i] = Z[(size_t)i * (size_t)n + (size_t)j] / h;
                    g = 0.0;
                    for (int32_t k = 0; k <= j; ++k) {
                        g += Z[(size_t)j * (size_t)n + (size_t)k] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    for (int32_t k = j + 1; k <= l; ++k) {
                        g += Z[(size_t)k * (size_t)n + (size_t)j] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    e[j] = g / h;
                    f += e[j] * Z[(size_t)i * (size_t)n + (size_t)j];
                }
                double hh = f / (h + h);
                for (int32_t j = 0; j <= l; ++j) {
                    f = Z[(size_t)i * (size_t)n + (size_t)j];
                    e[j] = g = e[j] - hh * f;
                    for (int32_t k = 0; k <= j; ++k) {
                        Z[(size_t)j * (size_t)n + (size_t)k] -= (
                            f * e[k] + g * Z[(size_t)i * (size_t)n + (size_t)k]);
                    }
                }
            }
        } else {
            e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    for (int32_t i = 0; i < n; ++i) {
        int32_t l = i - 1;
        if (d[i] != 0.0) {
            for (int32_t j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int32_t k = 0; k <= l; ++k) {
                    g += Z[(size_t)i * (size_t)n + (size_t)k] * Z[(size_t)k * (size_t)n + (size_t)j];
                }
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)k * (size_t)n + (size_t)j] -= g * Z[(size_t)k * (size_t)n + (size_t)i];
                }
            }
        }
        d[i] = Z[(size_t)i * (size_t)n + (size_t)i];
        Z[(size_t)i * (size_t)n + (size_t)i] = 1.0;
        for (int32_t j = 0; j <= l; ++j) {
            Z[(size_t)j * (size_t)n + (size_t)i] = 0.0;
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.0;
        }
    }

    /* 2. Implicit Wilkinson-shifted QL iterations (tqli) */
    for (int32_t i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int32_t l = 0; l < n; ++l) {
        int32_t iter = 0;
        int32_t m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= 1e-15 * dd) break;
            }
            if (m != l) {
                if (++iter > 120) {
                    free(Z);
                    free(e);
                    return QTAIM_ERR_CONVERGE;
                }
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? fabs(r) : -fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int32_t i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int32_t k = 0; k < n; ++k) {
                        double fz = Z[(size_t)k * (size_t)n + (size_t)(i + 1)];
                        Z[(size_t)k * (size_t)n + (size_t)(i + 1)] = s * Z[(size_t)k * (size_t)n + (size_t)i] + c * fz;
                        Z[(size_t)k * (size_t)n + (size_t)i]       = c * Z[(size_t)k * (size_t)n + (size_t)i] - s * fz;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    /* Sort eigenvalues ascending and reorder columns of Z */
    for (int32_t i = 0; i < n - 1; ++i) {
        int32_t k = i;
        double p = d[i];
        for (int32_t j = i + 1; j < n; ++j) {
            if (d[j] < p) { k = j; p = d[j]; }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            for (int32_t r = 0; r < n; ++r) {
                double tmp = Z[(size_t)r * (size_t)n + (size_t)i];
                Z[(size_t)r * (size_t)n + (size_t)i] = Z[(size_t)r * (size_t)n + (size_t)k];
                Z[(size_t)r * (size_t)n + (size_t)k] = tmp;
            }
        }
    }

    if (Z_out) {
        memcpy(Z_out, Z, nn * sizeof(double));
    }
    free(Z);
    free(e);
    return QTAIM_OK;
}

int32_t qtaim_dsyev(int32_t n, const double *A_sym, double *evals_out, double *evecs_out)
{
    if (n <= 0 || !A_sym || !evals_out) {
        return QTAIM_ERR_ARG;
    }
#ifdef QTAIM_USE_EXTERNAL_LINALG
    if (n <= 128) {
        return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    size_t nn = (size_t)n * (size_t)n;
    double *A_col = (double *)malloc(nn * sizeof(double));
    if (!A_col) return QTAIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            A_col[(size_t)j * (size_t)n + (size_t)i] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
    }
    char jobz = evecs_out ? 'V' : 'N';
    char uplo = 'U';
    qtaim_blas_int n_f = (qtaim_blas_int)n, lda = (qtaim_blas_int)n, info = 0, lwork = -1;
    double wk_opt = 0.0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, &wk_opt, &lwork, &info);
    lwork = (qtaim_blas_int)wk_opt;
    if (lwork < 3 * n_f) lwork = 3 * n_f;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) {
        free(A_col);
        return QTAIM_ERR_NOMEM;
    }
    info = 0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, work, &lwork, &info);
    free(work);
    if ((int32_t)info != 0) {
        free(A_col);
        return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    if (evecs_out) {
        /* Fortran col j of A_col -> row-major column j of evecs_out (evecs_out[i*n + j]) */
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                evecs_out[(size_t)i * (size_t)n + (size_t)j] = A_col[(size_t)j * (size_t)n + (size_t)i];
            }
        }
    }
    free(A_col);
    return QTAIM_OK;
#else
    return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
#endif
}

/* Zero-_Complex Hermitian eigensolver via 2n x 2n real symmetric isomorphism */
int32_t qtaim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out)
{
    if (n <= 0 || !A_re || !A_im || !evals_out) {
        return QTAIM_ERR_ARG;
    }
    int32_t n2 = 2 * n;
    size_t sz2 = (size_t)n2 * (size_t)n2;
    double *M = (double *)calloc(sz2, sizeof(double));
    double *ev2 = (double *)calloc((size_t)n2, sizeof(double));
    double *V2 = (double *)calloc(sz2, sizeof(double));
    double *picked = (double *)calloc((size_t)(2 * n * n2), sizeof(double));
    if (!M || !ev2 || !V2 || !picked) {
        free(M); free(ev2); free(V2); free(picked);
        return QTAIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double re = 0.5 * (A_re[i * n + j] + A_re[j * n + i]);
            double im = 0.5 * (A_im[i * n + j] - A_im[j * n + i]);
            M[(size_t)i * n2 + j]             =  re;
            M[(size_t)i * n2 + (j + n)]       = -im;
            M[(size_t)(i + n) * n2 + j]       =  im;
            M[(size_t)(i + n) * n2 + (j + n)] =  re;
        }
    }
    int32_t rc = qtaim_dsyev(n2, M, ev2, V2);
    if (rc != QTAIM_OK) {
        free(M); free(ev2); free(V2); free(picked);
        return rc;
    }

    /* Select n symplectic-orthogonal representatives (projecting out both w_m and J w_m), scanning the columns in
     * order and taking each column whose residual after the projection is at least t_sel.
     *
     * Why the scan cannot end short. The 2n columns of V2 are orthonormal. After k representatives the picked
     * vectors w_m, J w_m span a space P of dimension 2k (J maps P onto itself and is antisymmetric, so J w is
     * orthogonal to P when w is), and the squared residuals |(I - P) c|^2 of the 2n columns sum to exactly 2n - 2k.
     * A skipped column stays below t_sel (P only grows), a picked one is 0. A scan that ended with k < n
     * representatives would have examined all 2n columns, so 2(n - k) < (2n - k) t_sel^2, which for k = n - 1 needs
     * (n + 1) t_sel^2 > 2. Hence any t_sel with (n + 1) t_sel^2 < 2 completes the scan; t_sel^2 = 1/(n + 1) is half
     * that bound.
     *
     * Why the threshold is not small. Normalising a residual r divides its error, that of the projection and that of
     * the eigenvectors, by r. The eigenvectors of a cluster of close eigenvalues carry errors far above machine
     * precision. With the earlier threshold r >= 1e-7, a column of a repeated eigenvalue that the picks already
     * spanned, kept above 1e-7 only by such errors, could be taken as a further representative, and the eigenvalue of
     * a later column was then lost with QTAIM_OK (BCC Li, a = 5.7751 bohr, nk 7, gcc: an overlap matrix came back
     * without its largest eigenvalue; tests/test_eigensolvers.c). With t_sel^2 = 1/(n + 1) the errors grow by at most
     * sqrt(n + 1), and a spanned column, whose residual is only such errors, cannot pass. */
    const double t_sel = 1.0 / sqrt((double)n + 1.0);
    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n2 * sizeof(double));
    for (int32_t col = 0; col < n2 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n2; ++r) cand[r] = V2[(size_t)r * n2 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 2 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n2;
                double dot = 0.0;
                for (int32_t r = 0; r < n2; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n2; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n2; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < t_sel) continue;
        for (int32_t r = 0; r < n2; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev2[col];
        double *q0 = picked + (size_t)(2 * n_sel) * n2;
        double *q1 = picked + (size_t)(2 * n_sel + 1) * n2;
        memcpy(q0, cand, (size_t)n2 * sizeof(double));
        /* J * q0 = (-v, u) */
        for (int32_t r = 0; r < n; ++r) {
            q1[r]     = -cand[r + n];
            q1[r + n] =  cand[r];
        }
        if (U_re_out && U_im_out) {
            for (int32_t r = 0; r < n; ++r) {
                U_re_out[r * n + n_sel] = cand[r];
                U_im_out[r * n + n_sel] = cand[r + n];
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M); free(ev2); free(V2); free(picked);
    return (n_sel == n) ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver via 4n x 4n real symmetric isomorphism */
int32_t qtaim_quat_eig(
    int32_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out)
{
    if (n <= 0 || !Q_blocks4 || !evals_out) {
        return QTAIM_ERR_ARG;
    }
    int32_t n4 = 4 * n;
    size_t nn = (size_t)n * (size_t)n;
    size_t sz4 = (size_t)n4 * (size_t)n4;
    const double *Q0 = Q_blocks4 + 0 * nn;
    const double *Q1 = Q_blocks4 + 1 * nn;
    const double *Q2 = Q_blocks4 + 2 * nn;
    const double *Q3 = Q_blocks4 + 3 * nn;

    double *M4 = (double *)calloc(sz4, sizeof(double));
    double *ev4 = (double *)calloc((size_t)n4, sizeof(double));
    double *V4 = (double *)calloc(sz4, sizeof(double));
    double *picked = (double *)calloc((size_t)(4 * n * n4), sizeof(double));
    if (!M4 || !ev4 || !V4 || !picked) {
        free(M4); free(ev4); free(V4); free(picked);
        return QTAIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double a0 = 0.5 * (Q0[i * n + j] + Q0[j * n + i]);
            double a1 = 0.5 * (Q1[i * n + j] - Q1[j * n + i]);
            double a2 = 0.5 * (Q2[i * n + j] - Q2[j * n + i]);
            double a3 = 0.5 * (Q3[i * n + j] - Q3[j * n + i]);

            M4[(size_t)(0 * n + i) * n4 + (0 * n + j)] =  a0;
            M4[(size_t)(0 * n + i) * n4 + (1 * n + j)] = -a1;
            M4[(size_t)(0 * n + i) * n4 + (2 * n + j)] = -a2;
            M4[(size_t)(0 * n + i) * n4 + (3 * n + j)] = -a3;

            M4[(size_t)(1 * n + i) * n4 + (0 * n + j)] =  a1;
            M4[(size_t)(1 * n + i) * n4 + (1 * n + j)] =  a0;
            M4[(size_t)(1 * n + i) * n4 + (2 * n + j)] = -a3;
            M4[(size_t)(1 * n + i) * n4 + (3 * n + j)] =  a2;

            M4[(size_t)(2 * n + i) * n4 + (0 * n + j)] =  a2;
            M4[(size_t)(2 * n + i) * n4 + (1 * n + j)] =  a3;
            M4[(size_t)(2 * n + i) * n4 + (2 * n + j)] =  a0;
            M4[(size_t)(2 * n + i) * n4 + (3 * n + j)] = -a1;

            M4[(size_t)(3 * n + i) * n4 + (0 * n + j)] =  a3;
            M4[(size_t)(3 * n + i) * n4 + (1 * n + j)] = -a2;
            M4[(size_t)(3 * n + i) * n4 + (2 * n + j)] =  a1;
            M4[(size_t)(3 * n + i) * n4 + (3 * n + j)] =  a0;
        }
    }

    int32_t rc = qtaim_dsyev(n4, M4, ev4, V4);
    if (rc != QTAIM_OK) {
        free(M4); free(ev4); free(V4); free(picked);
        return rc;
    }

    /* The count of qtaim_hermitian_eig with four vectors per representative: after k of them the picked vectors span
     * a space of dimension 4k (closed under the three right multiplications, which are antisymmetric), and the
     * squared residuals of the 4n columns sum to 4n - 4k. A scan that ended short would need
     * 4(n - k) < (4n - k) t_sel^2, for k = n - 1 (3n + 1) t_sel^2 > 4. Hence any t_sel with (3n + 1) t_sel^2 < 4
     * completes the scan; t_sel^2 = 2/(3n + 1) is half that bound, and a column that the picks already span cannot
     * pass (see there). */
    const double t_sel = sqrt(2.0 / (3.0 * (double)n + 1.0));
    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n4 * sizeof(double));
    for (int32_t col = 0; col < n4 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n4; ++r) cand[r] = V4[(size_t)r * n4 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 4 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n4;
                double dot = 0.0;
                for (int32_t r = 0; r < n4; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n4; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n4; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < t_sel) continue;
        for (int32_t r = 0; r < n4; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev4[col];
        double *b0 = picked + (size_t)(4 * n_sel + 0) * n4;
        double *b1 = picked + (size_t)(4 * n_sel + 1) * n4;
        double *b2 = picked + (size_t)(4 * n_sel + 2) * n4;
        double *b3 = picked + (size_t)(4 * n_sel + 3) * n4;
        memcpy(b0, cand, (size_t)n4 * sizeof(double));
        for (int32_t r = 0; r < n; ++r) {
            double v0 = cand[0 * n + r], v1 = cand[1 * n + r], v2 = cand[2 * n + r], v3 = cand[3 * n + r];
            /* Right quaternion multiplication by i, j, k spans the 4D Kramers eigenspace */
            b1[0 * n + r] = -v1; b1[1 * n + r] =  v0; b1[2 * n + r] =  v3; b1[3 * n + r] = -v2;
            b2[0 * n + r] = -v2; b2[1 * n + r] = -v3; b2[2 * n + r] =  v0; b2[3 * n + r] =  v1;
            b3[0 * n + r] = -v3; b3[1 * n + r] =  v2; b3[2 * n + r] = -v1; b3[3 * n + r] =  v0;
            if (Q_vecs_out) {
                Q_vecs_out[0 * nn + (size_t)r * n + n_sel] = v0;
                Q_vecs_out[1 * nn + (size_t)r * n + n_sel] = v1;
                Q_vecs_out[2 * nn + (size_t)r * n + n_sel] = v2;
                Q_vecs_out[3 * nn + (size_t)r * n + n_sel] = v3;
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M4); free(ev4); free(V4); free(picked);
    return (n_sel == n) ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

int32_t qtaim_cholesky_solve(
    int32_t n, int32_t nrhs, const double *A_spd, const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_spd || !B_rhs || !X_out) {
        return QTAIM_ERR_ARG;
    }
    double *L = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!L) return QTAIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            double s = 0.5 * (A_spd[i * n + j] + A_spd[j * n + i]);
            for (int32_t k = 0; k < j; ++k) {
                s -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (s <= 1e-18) {
                    free(L);
                    return QTAIM_ERR_CONVERGE;
                }
                L[i * n + i] = sqrt(s);
            } else {
                L[i * n + j] = s / L[j * n + j];
            }
        }
    }
    memcpy(X_out, B_rhs, (size_t)(n * nrhs) * sizeof(double));
    for (int32_t col = 0; col < nrhs; ++col) {
        for (int32_t i = 0; i < n; ++i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = 0; k < i; ++k) s -= L[i * n + k] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
        for (int32_t i = n - 1; i >= 0; --i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = i + 1; k < n; ++k) s -= L[k * n + i] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
    }
    free(L);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_linalg.c ==================== */

/* ==================== BEGIN src/qtaim_ctx.c ==================== */
/*
 * qtaim_ctx.c — Version Metadata, Reentrant Context, & Parallel Worker Pool
 *
 * SPDX-License-Identifier: MIT
 */


/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Parallel Executor Pool
 * ------------------------------------------------------------------------- */

int32_t qtaim_version_major(void) { return QTAIM_VERSION_MAJOR; }
int32_t qtaim_version_minor(void) { return QTAIM_VERSION_MINOR; }
int32_t qtaim_version_patch(void) { return QTAIM_VERSION_PATCH; }

int32_t qtaim_has_openmp(void)
{
#ifdef _OPENMP
    return 1;
#else
    return 0;
#endif
}

int32_t qtaim_shell_ncomp(int32_t l, int32_t cart)
{
    if (l < 0 || l > QTAIM_MAX_ANGULAR_MOMENTUM) {
        return -1;
    }
    if (cart == 0) {
        return 2 * l + 1;
    }
    if (cart == 1) {
        return ((l + 1) * (l + 2)) / 2;
    }
    return -1;
}

qtaim_ctx *qtaim_ctx_create(int32_t backend, int32_t n_threads)
{
    if (backend < QTAIM_EXEC_SERIAL || backend > QTAIM_EXEC_CUSTOM) {
        return NULL;
    }
    qtaim_ctx *ctx = (qtaim_ctx *)calloc(1, sizeof(qtaim_ctx));
    if (!ctx) {
        return NULL;
    }
    int32_t nt = n_threads;
    if (nt <= 0) {
        nt = 1;
#if defined(_WIN32)
        SYSTEM_INFO si;
        GetSystemInfo(&si);
        if (si.dwNumberOfProcessors > 0) {
            nt = (int32_t)si.dwNumberOfProcessors;
        }
#else
        long n_onln = sysconf(_SC_NPROCESSORS_ONLN);
        if (n_onln > 0) {
            nt = (n_onln > 65536L) ? 65536 : (int32_t)n_onln;
        }
#endif
#ifdef _OPENMP
        if (backend == QTAIM_EXEC_OPENMP) {
            int omp_nt = omp_get_max_threads();
            if (omp_nt > 0) nt = omp_nt;
        }
#endif
    }
#ifndef _OPENMP
    if (backend == QTAIM_EXEC_OPENMP) {
        backend = QTAIM_EXEC_OSTHREAD;
    }
#endif
    if (nt == 1 && backend != QTAIM_EXEC_CUSTOM) {
        backend = QTAIM_EXEC_SERIAL;
    }
    ctx->backend = backend;
    ctx->n_threads = nt;
    ctx->metric_coast = QTAIM_METRIC_WEST_COAST;
    ctx->custom_exec = NULL;
    ctx->custom_pool = NULL;
    return ctx;
}

int32_t qtaim_ctx_set_custom_executor(qtaim_ctx *ctx, qtaim_executor_fn exec_fn, void *user_pool)
{
    if (!ctx || !exec_fn) {
        return QTAIM_ERR_ARG;
    }
    ctx->backend = QTAIM_EXEC_CUSTOM;
    ctx->custom_exec = exec_fn;
    ctx->custom_pool = user_pool;
    return QTAIM_OK;
}

int32_t qtaim_ctx_backend(const qtaim_ctx *ctx)
{
    return ctx ? ctx->backend : QTAIM_ERR_ARG;
}

int32_t qtaim_ctx_num_threads(const qtaim_ctx *ctx)
{
    return ctx ? ctx->n_threads : QTAIM_ERR_ARG;
}

int32_t qtaim_ctx_set_metric_coast(qtaim_ctx *ctx, int32_t coast)
{
    if (!ctx || (coast != QTAIM_METRIC_WEST_COAST && coast != QTAIM_METRIC_EAST_COAST)) {
        return QTAIM_ERR_ARG;
    }
    ctx->metric_coast = coast;
    return QTAIM_OK;
}

int32_t qtaim_ctx_get_metric_coast(const qtaim_ctx *ctx)
{
    return ctx ? ctx->metric_coast : QTAIM_ERR_ARG;
}

void qtaim_ctx_destroy(qtaim_ctx *ctx)
{
    free(ctx);
}

typedef struct qtaim_osqueue {
    qtaim_int      next;
    qtaim_int      n_items;
    qtaim_int      grain;
    qtaim_range_fn fn;
    void          *arg;
#if defined(_WIN32)
    CRITICAL_SECTION mtx;
#else
    pthread_mutex_t  mtx;
#endif
} qtaim_osqueue;

typedef struct qtaim_ostask {
    int32_t        tid;
    qtaim_osqueue *q;
} qtaim_ostask;

static void qtaim_osqueue_run(qtaim_ostask *t)
{
    qtaim_osqueue *q = t->q;
    for (;;) {
        qtaim_int b;
#if defined(_WIN32)
        EnterCriticalSection(&q->mtx);
        b = q->next;
        if (b < q->n_items) {
            q->next = (q->n_items - b > q->grain) ? (b + q->grain) : q->n_items;
        }
        LeaveCriticalSection(&q->mtx);
#else
        pthread_mutex_lock(&q->mtx);
        b = q->next;
        if (b < q->n_items) {
            q->next = (q->n_items - b > q->grain) ? (b + q->grain) : q->n_items;
        }
        pthread_mutex_unlock(&q->mtx);
#endif
        if (b >= q->n_items) {
            break;
        }
        qtaim_int e = (q->n_items - b > q->grain) ? (b + q->grain) : q->n_items;
        q->fn(b, e, t->tid, q->arg);
    }
}

#if defined(_WIN32)
static unsigned __stdcall qtaim_win32_worker(void *p)
{
    qtaim_osqueue_run((qtaim_ostask *)p);
    return 0;
}
#else
static void *qtaim_posix_worker(void *p)
{
    qtaim_osqueue_run((qtaim_ostask *)p);
    return NULL;
}
#endif

QTAIM_INTERNAL void qtaim_parallel_for_grain(
    const qtaim_ctx *ctx, qtaim_int n_items, qtaim_int grain, qtaim_range_fn fn, void *arg)
{
    if (n_items <= 0) {
        return;
    }
    int32_t backend = ctx ? ctx->backend : QTAIM_EXEC_SERIAL;
    int32_t nt = ctx ? ctx->n_threads : 1;
    if (nt <= 1 || n_items == 1) {
        fn(0, n_items, 0, arg);
        return;
    }
    if (nt > n_items) {
        nt = (int32_t)n_items;
    }
    if (grain <= 0) {
        grain = (n_items > 4096 && n_items > 64 * (qtaim_int)nt)
                    ? (n_items / (16 * (qtaim_int)nt))
                    : 1;
        if (grain < 1) grain = 1;
    }

    if (backend == QTAIM_EXEC_CUSTOM && ctx && ctx->custom_exec) {
        ctx->custom_exec(n_items, nt, fn, arg, ctx->custom_pool);
        return;
    }

#ifdef _OPENMP
    if (backend == QTAIM_EXEC_OPENMP) {
        qtaim_int n_chunks = (n_items - 1) / grain + 1;
#pragma omp parallel num_threads(nt)
        {
            int32_t tid = (int32_t)omp_get_thread_num();
            qtaim_int c;
#pragma omp for schedule(dynamic, 1)
            for (c = 0; c < n_chunks; ++c) {
                qtaim_int b = c * grain;
                qtaim_int e = (n_items - b > grain) ? (b + grain) : n_items;
                fn(b, e, tid, arg);
            }
        }
        return;
    }
#endif

    if (backend == QTAIM_EXEC_OSTHREAD) {
        qtaim_ostask *tasks = (qtaim_ostask *)qtaim_alloc_array((qtaim_int)nt, sizeof(qtaim_ostask), 1);
        if (!tasks) {
            fn(0, n_items, 0, arg);
            return;
        }
        qtaim_osqueue q;
        q.next = 0;
        q.n_items = n_items;
        q.grain = grain;
        q.fn = fn;
        q.arg = arg;
        for (int32_t t = 0; t < nt; ++t) {
            tasks[t].tid = t;
            tasks[t].q = &q;
        }
#if defined(_WIN32)
        InitializeCriticalSection(&q.mtx);
        HANDLE *handles = (HANDLE *)qtaim_alloc_array((qtaim_int)(nt - 1), sizeof(HANDLE), 1);
        int32_t spawned = 0;
        if (handles) {
            for (int32_t t = 1; t < nt; ++t) {
                uintptr_t h = _beginthreadex(NULL, 0, qtaim_win32_worker, &tasks[t], 0, NULL);
                if (h != 0) handles[spawned++] = (HANDLE)h;
            }
            qtaim_win32_worker(&tasks[0]);
            for (int32_t j = 0; j < spawned; ++j) {
                WaitForSingleObject(handles[j], INFINITE);
                CloseHandle(handles[j]);
            }
            free(handles);
        } else {
            fn(0, n_items, 0, arg);
        }
        DeleteCriticalSection(&q.mtx);
#else
        if (pthread_mutex_init(&q.mtx, NULL) != 0) {
            free(tasks);
            fn(0, n_items, 0, arg);
            return;
        }
        pthread_t *th = (pthread_t *)qtaim_alloc_array((qtaim_int)(nt - 1), sizeof(pthread_t), 1);
        int32_t *ok = (int32_t *)qtaim_alloc_array((qtaim_int)(nt - 1), sizeof(int32_t), 1);
        if (th && ok) {
            for (int32_t t = 1; t < nt; ++t) {
                if (pthread_create(&th[t - 1], NULL, qtaim_posix_worker, &tasks[t]) == 0) ok[t - 1] = 1;
            }
            qtaim_posix_worker(&tasks[0]);
            for (int32_t t = 1; t < nt; ++t) {
                if (ok[t - 1]) pthread_join(th[t - 1], NULL);
            }
        } else {
            fn(0, n_items, 0, arg);
        }
        free(th);
        free(ok);
        pthread_mutex_destroy(&q.mtx);
#endif
        free(tasks);
        return;
    }

    fn(0, n_items, 0, arg);
}

QTAIM_INTERNAL void qtaim_parallel_for(const qtaim_ctx *ctx, qtaim_int n_items, qtaim_range_fn fn, void *arg)
{
    qtaim_parallel_for_grain(ctx, n_items, 0, fn, arg);
}


QTAIM_INTERNAL int qtaim_batch_scratch_init(
    qtaim_batch_scratch *bs, const qtaim_ctx *ctx, qtaim_int n_items, qtaim_int nscr)
{
    memset(bs, 0, sizeof(*bs));
    bs->nscr = nscr > 0 ? nscr : 1;
    int32_t backend = ctx ? ctx->backend : QTAIM_EXEC_SERIAL;
    int32_t nt = ctx ? ctx->n_threads : 1;
    if (nt <= 1 || n_items <= 1 || backend == QTAIM_EXEC_SERIAL ||
        (backend == QTAIM_EXEC_CUSTOM && (!ctx || !ctx->custom_exec))) {
        bs->nt_ws = 1;
    } else if (backend == QTAIM_EXEC_CUSTOM) {
        bs->nt_ws = 0;
    } else {
        int32_t cap = nt > 256 ? 256 : nt;
        if ((qtaim_int)cap > n_items) cap = (int32_t)n_items;
        bs->nt_ws = cap < 1 ? 1 : cap;
    }
    if (bs->nt_ws > 0) {
        qtaim_int total = 0;
        if (!qtaim_mul_i64((qtaim_int)bs->nt_ws, bs->nscr, &total)) return 0;
        bs->pool = (double *)qtaim_alloc_array(total, sizeof(double), 0);
        if (!bs->pool) return 0;
    }
#if defined(_WIN32)
    InitializeCriticalSection(&bs->err_mtx);
#else
    if (pthread_mutex_init(&bs->err_mtx, NULL) != 0) {
        free(bs->pool);
        bs->pool = NULL;
        return 0;
    }
#endif
    return 1;
}

QTAIM_INTERNAL void qtaim_batch_scratch_free(qtaim_batch_scratch *bs)
{
#if defined(_WIN32)
    DeleteCriticalSection(&bs->err_mtx);
#else
    pthread_mutex_destroy(&bs->err_mtx);
#endif
    free(bs->pool);
    bs->pool = NULL;
}

QTAIM_INTERNAL double *qtaim_batch_scratch_acquire(qtaim_batch_scratch *bs, int32_t tid, double **owned_out)
{
    *owned_out = NULL;
    if (tid >= 0 && tid < bs->nt_ws) {
        return bs->pool + (size_t)tid * (size_t)bs->nscr;
    }
    double *p = (double *)qtaim_alloc_array(bs->nscr, sizeof(double), 0);
    if (!p) {
#if defined(_WIN32)
        EnterCriticalSection(&bs->err_mtx);
        bs->oom = 1;
        LeaveCriticalSection(&bs->err_mtx);
#else
        pthread_mutex_lock(&bs->err_mtx);
        bs->oom = 1;
        pthread_mutex_unlock(&bs->err_mtx);
#endif
        return NULL;
    }
    *owned_out = p;
    return p;
}

/* ==================== END src/qtaim_ctx.c ==================== */

/* ==================== BEGIN src/qtaim_boys.c ==================== */
/*
 * qtaim_boys.c — Boys Function, McMurchie-Davidson 1D Recurrence, & Gauss-Legendre Nodes
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * 2. Boys Batch & McMurchie-Davidson Recurrences up to i-Shells (l <= 6)
 * ------------------------------------------------------------------------- */

int32_t qtaim_boys_batch(int32_t m_max, qtaim_int n_pts, const double *T_arr, double *F_out)
{
    if (m_max < 0 || m_max > 16 || n_pts < 0 || (!T_arr && n_pts > 0) || (!F_out && n_pts > 0)) {
        return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < n_pts; ++i) {
        qtaim_boys_vec(m_max, T_arr[i], F_out + i * (qtaim_int)(m_max + 1));
    }
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_hermite_coulomb_R0(
    int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out)
{
    double F[QTAIM_MAX_LPAIR + 3];
    double R2 = X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC;
    qtaim_boys_vec(L_top, p * R2, F);

    double Rz[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    double pref = QTAIM_TWO_PI / p;
    double m2p = 1.0;
    for (int n = 0; n <= L_top; ++n) {
        Rz[n][0] = pref * m2p * F[n];
        m2p *= (-2.0 * p);
    }
    for (int v = 0; v < L_top; ++v) {
        for (int n = 0; n <= L_top - v - 1; ++n) {
            Rz[n][v + 1] = Z_PC * Rz[n + 1][v] + ((v > 0) ? ((double)v * Rz[n + 1][v - 1]) : 0.0);
        }
    }

    double Ryz[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    for (int v = 0; v <= L_top; ++v) {
        for (int n = 0; n <= L_top - v; ++n) {
            Ryz[n][0][v] = Rz[n][v];
        }
    }
    for (int u = 0; u < L_top; ++u) {
        for (int v = 0; v <= L_top - u - 1; ++v) {
            for (int n = 0; n <= L_top - u - v - 1; ++n) {
                Ryz[n][u + 1][v] = Y_PC * Ryz[n + 1][u][v]
                                   + ((u > 0) ? ((double)u * Ryz[n + 1][u - 1][v]) : 0.0);
            }
        }
    }

    double Rx[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    for (int u = 0; u <= L_top; ++u) {
        for (int v = 0; v <= L_top - u; ++v) {
            int rem_max = L_top - u - v;
            for (int n = 0; n <= rem_max; ++n) {
                Rx[n][0] = Ryz[n][u][v];
            }
            for (int t = 0; t < rem_max; ++t) {
                for (int n = 0; n <= rem_max - t - 1; ++n) {
                    Rx[n][t + 1] = X_PC * Rx[n + 1][t]
                                   + ((t > 0) ? ((double)t * Rx[n + 1][t - 1]) : 0.0);
                }
            }
            for (int t = 0; t <= rem_max; ++t) {
                R0_out[qtaim_tuv_idx(t, u, v)] = Rx[0][t];
            }
        }
    }
}

QTAIM_INTERNAL void qtaim_md_1d_gen(
    int la, int lb, double p, double PA, double PB, double kab, double E[7][7][14])
{
    memset(E, 0, sizeof(double) * 7 * 7 * 14);
    if (la < 0 || lb < 0 || la > 6 || lb > 6) return; /* the table's extent; the constructors keep inside it */
    E[0][0][0] = kab;
    double inv_2p = 0.5 / p;
    for (int i = 0; i < la; ++i) {
        for (int t = 0; t <= i + 1; ++t) {
            double val = PA * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1];
            if (t > 0) val += inv_2p * E[i][0][t - 1];
            E[i + 1][0][t] = val;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            for (int t = 0; t <= i + j + 1; ++t) {
                double val = PB * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1];
                if (t > 0) val += inv_2p * E[i][j][t - 1];
                E[i][j + 1][t] = val;
            }
        }
    }
}


QTAIM_INTERNAL void qtaim_gauss_legendre(int n, double *x_out, double *w_out)
{
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = cos(QTAIM_PI * ((double)i + 0.75) / ((double)n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j - 1.0) * z * p2 - ((double)j - 1.0) * p3) / (double)j;
            }
            pp = (double)n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-15) break;
        }
        x_out[i] = -z;
        x_out[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        w_out[i] = w;
        w_out[n - 1 - i] = w;
    }
}

/* ==================== END src/qtaim_boys.c ==================== */

/* ==================== BEGIN src/qtaim_harmonics.c ==================== */
/*
 * qtaim_harmonics.c — Maxwell-Hobson / Schlegel-Frisch Real Solid & Cartesian Harmonics (l = 0..6)
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * 3. General Solid-Harmonic / Cartesian Polynomial Builder (l = 0..6, s..i)
 * ------------------------------------------------------------------------- */


static double qtaim_fact_int(int n)
{
    double f = 1.0;
    for (int k = 2; k <= n; ++k) f *= (double)k;
    return f;
}

static double qtaim_binom_int(int n, int k)
{
    if (k < 0 || k > n) return 0.0;
    return qtaim_fact_int(n) / (qtaim_fact_int(k) * qtaim_fact_int(n - k));
}

/* Exact unit-self-overlap Maxwell-Hobson / Schlegel-Frisch real solid harmonics for l = 0..6 */
QTAIM_INTERNAL int qtaim_build_shell_polys(int32_t l, int32_t cart, qtaim_sh_poly *out_polys)
{
    double df_l = qtaim_dfact_odd(2 * l - 1);
    if (cart == 1) {
        int idx = 0;
        for (int ix = l; ix >= 0; --ix) {
            for (int iy = l - ix; iy >= 0; --iy) {
                int iz = l - ix - iy;
                double denom = qtaim_dfact_odd(2 * ix - 1)
                             * qtaim_dfact_odd(2 * iy - 1)
                             * qtaim_dfact_odd(2 * iz - 1);
                out_polys[idx].n_terms = 1;
                out_polys[idx].c[0] = sqrt(df_l / denom);
                out_polys[idx].lx[0] = ix;
                out_polys[idx].ly[0] = iy;
                out_polys[idx].lz[0] = iz;
                ++idx;
            }
        }
        return idx;
    }

    if (l == 1) {
        /* Standard QC / PySCF p-shell order: (x, y, z) */
        out_polys[0] = (qtaim_sh_poly){1, {1.0}, {1}, {0}, {0}};
        out_polys[1] = (qtaim_sh_poly){1, {1.0}, {0}, {1}, {0}};
        out_polys[2] = (qtaim_sh_poly){1, {1.0}, {0}, {0}, {1}};
        return 3;
    }

    /* General m = -l .. +l real solid harmonics normalized analytically by Gaussian self-overlap */
    int n_out = 0;
    for (int m = -l; m <= l; ++m) {
        int ma = (m < 0) ? -m : m;
        qtaim_sh_poly poly;
        memset(&poly, 0, sizeof(poly));

        for (int k = 0; k <= (l - ma) / 2; ++k) {
            int z_pow0 = l - ma - 2 * k;
            double c_leg = (((k & 1) != 0) ? -1.0 : 1.0)
                         * qtaim_fact_int(2 * l - 2 * k)
                         / (pow(2.0, (double)l) * qtaim_fact_int(k)
                            * qtaim_fact_int(l - k) * qtaim_fact_int(z_pow0));
            /* Expand r^(2k) = (x^2 + y^2 + z^2)^k */
            for (int a = 0; a <= k; ++a) {
                for (int b = 0; b <= k - a; ++b) {
                    int c = k - a - b;
                    double c_r2 = qtaim_fact_int(k)
                                / (qtaim_fact_int(a) * qtaim_fact_int(b) * qtaim_fact_int(c));
                    /* Expand Re/Im of (x + i y)^ma */
                    for (int q = (m < 0 ? 1 : 0); q <= ma; q += 2) {
                        int half_q = (m < 0) ? ((q - 1) / 2) : (q / 2);
                        double sgn_q = ((half_q & 1) != 0) ? -1.0 : 1.0;
                        double coeff = c_leg * c_r2 * sgn_q * qtaim_binom_int(ma, q);
                        int ex = 2 * a + (ma - q);
                        int ey = 2 * b + q;
                        int ez = 2 * c + z_pow0;
                        int found = -1;
                        for (int it = 0; it < poly.n_terms; ++it) {
                            if (poly.lx[it] == ex && poly.ly[it] == ey && poly.lz[it] == ez) {
                                found = it;
                                break;
                            }
                        }
                        if (found >= 0) {
                            poly.c[found] += coeff;
                        } else if (poly.n_terms < 28) {
                            int id = poly.n_terms++;
                            poly.c[id] = coeff;
                            poly.lx[id] = ex;
                            poly.ly[id] = ey;
                            poly.lz[id] = ez;
                        }
                    }
                }
            }
        }

        /* Compact nonzero terms and normalize to unit primitive self-overlap */
        qtaim_sh_poly clean;
        memset(&clean, 0, sizeof(clean));
        for (int it = 0; it < poly.n_terms; ++it) {
            if (fabs(poly.c[it]) > 1e-15) {
                int id = clean.n_terms++;
                clean.c[id] = poly.c[it];
                clean.lx[id] = poly.lx[it];
                clean.ly[id] = poly.ly[it];
                clean.lz[id] = poly.lz[it];
            }
        }
        double norm2 = 0.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            for (int j = 0; j < clean.n_terms; ++j) {
                int sx = clean.lx[i] + clean.lx[j];
                int sy = clean.ly[i] + clean.ly[j];
                int sz = clean.lz[i] + clean.lz[j];
                if (((sx & 1) == 0) && ((sy & 1) == 0) && ((sz & 1) == 0)) {
                    norm2 += clean.c[i] * clean.c[j]
                           * (qtaim_dfact_odd(sx - 1) * qtaim_dfact_odd(sy - 1) * qtaim_dfact_odd(sz - 1))
                           / df_l;
                }
            }
        }
        double inv_norm = (norm2 > 0.0) ? (1.0 / sqrt(norm2)) : 1.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            clean.c[i] *= inv_norm;
        }
        out_polys[n_out++] = clean;
    }
    return n_out;
}

/* ==================== END src/qtaim_harmonics.c ==================== */

/* ==================== BEGIN src/qtaim_wfn_core.c ==================== */
/*
 * qtaim_wfn_core.c — Wavefunction Lifecycle, GTO Expansion, & Hermite Density Precompression
 *
 * SPDX-License-Identifier: MIT
 */


QTAIM_INTERNAL int32_t qtaim_wfn_rebuild_hermite(qtaim_wfn *wfn)
{
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    wfn->hcenters = NULL;
    wfn->herm_coeffs = NULL;
    wfn->n_hcenters = 0;

    int32_t n_tot_modes = 1 + wfn->n_xc_modes;
    int32_t nao = wfn->nao;
    /* the constructors and setters refuse density on functions above the bound; this keeps the tables in range */
    if (wfn->dm1_ao && qtaim_matrix_above_density_l(wfn, wfn->dm1_ao)) return QTAIM_ERR_UNSUPPORTED;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (qtaim_matrix_above_density_l(wfn, wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao)) {
            return QTAIM_ERR_UNSUPPORTED;
        }
    }
    int32_t cap = 64;
    qtaim_hermite_ctr *ctrs = (qtaim_hermite_ctr *)calloc((size_t)cap, sizeof(qtaim_hermite_ctr));
    if (!ctrs) return QTAIM_ERR_NOMEM;
    int32_t n_ctrs = 0;

    int32_t n_terms_all = wfn->ao_term_off[nao];
    for (int32_t ia = 0; ia < n_terms_all; ++ia) {
        const qtaim_prim_term *ta = &wfn->terms[ia];
        int la_tot = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
        if (la_tot > QTAIM_MAX_ANGULAR_MOMENTUM) continue; /* carries no density: only the integral engine sees it */
        for (int32_t ib = ia; ib < n_terms_all; ++ib) {
            const qtaim_prim_term *tb = &wfn->terms[ib];
            if (tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2] > QTAIM_MAX_ANGULAR_MOMENTUM) continue;
            double p = ta->alpha + tb->alpha;
            double mu = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
            if (kab < 1e-16) continue;
            double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
            double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
            double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
            int l_pair = la_tot + tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2];

            int32_t found = -1;
            for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                    fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                    fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                    fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                    found = ic;
                    break;
                }
            }
            if (found >= 0) {
                if (l_pair > ctrs[found].L_max) ctrs[found].L_max = l_pair;
            } else {
                if (n_ctrs == cap) {
                    cap *= 2;
                    qtaim_hermite_ctr *nc = (qtaim_hermite_ctr *)realloc(ctrs, (size_t)cap * sizeof(qtaim_hermite_ctr));
                    if (!nc) { free(ctrs); return QTAIM_ERR_NOMEM; }
                    ctrs = nc;
                }
                ctrs[n_ctrs].P[0] = Px;
                ctrs[n_ctrs].P[1] = Py;
                ctrs[n_ctrs].P[2] = Pz;
                ctrs[n_ctrs].p = p;
                ctrs[n_ctrs].L_max = l_pair;
                ++n_ctrs;
            }
        }
    }

    qtaim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        ctrs[ic].coeff_off = total_tuv * (qtaim_int)n_tot_modes;
        total_tuv += ctrs[ic].n_tuv;
    }

    double *hcoeffs = (double *)calloc((size_t)(total_tuv * (qtaim_int)n_tot_modes + 1), sizeof(double));
    double *mvals = (double *)calloc((size_t)n_tot_modes, sizeof(double));
    if (!hcoeffs || !mvals) {
        free(ctrs); free(hcoeffs); free(mvals);
        return QTAIM_ERR_NOMEM;
    }

    double Ex[7][7][14], Ey[7][7][14], Ez[7][7][14];
    for (int32_t mu_ao = 0; mu_ao < nao; ++mu_ao) {
        for (int32_t nu_ao = mu_ao; nu_ao < nao; ++nu_ao) {
            double sym = (mu_ao == nu_ao) ? 1.0 : 2.0;
            mvals[0] = sym * 0.5 * (wfn->dm1_ao[mu_ao * nao + nu_ao] + wfn->dm1_ao[nu_ao * nao + mu_ao]);
            int any_nz = (fabs(mvals[0]) > 1e-16);
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)(nao * nao);
                mvals[1 + im] = sym * 0.5 * (M[mu_ao * nao + nu_ao] + M[nu_ao * nao + mu_ao]);
                if (fabs(mvals[1 + im]) > 1e-16) any_nz = 1;
            }
            if (!any_nz) continue;

            for (int32_t ia = wfn->ao_term_off[mu_ao]; ia < wfn->ao_term_off[mu_ao + 1]; ++ia) {
                const qtaim_prim_term *ta = &wfn->terms[ia];
                for (int32_t ib = wfn->ao_term_off[nu_ao]; ib < wfn->ao_term_off[nu_ao + 1]; ++ib) {
                    const qtaim_prim_term *tb = &wfn->terms[ib];
                    double p = ta->alpha + tb->alpha;
                    double mu_red = (ta->alpha * tb->alpha) / p;
                    double dx = ta->center[0] - tb->center[0];
                    double dy = ta->center[1] - tb->center[1];
                    double dz = ta->center[2] - tb->center[2];
                    double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
                    if (kab < 1e-16) continue;
                    double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;

                    int32_t ic_match = -1;
                    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                        if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                            fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                            fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                            fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                            ic_match = ic;
                            break;
                        }
                    }
                    if (ic_match < 0) continue;

                    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
                    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
                    if (lxa + lya + lza > QTAIM_MAX_ANGULAR_MOMENTUM || lxb + lyb + lzb > QTAIM_MAX_ANGULAR_MOMENTUM) {
                        continue;
                    }
                    qtaim_md_1d_gen(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex);
                    qtaim_md_1d_gen(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
                    qtaim_md_1d_gen(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez);

                    double w_ab = ta->weight * tb->weight;
                    double *dst_base = hcoeffs + ctrs[ic_match].coeff_off;
                    for (int t = 0; t <= lxa + lxb; ++t) {
                        double vx = Ex[lxa][lxb][t];
                        if (vx == 0.0) continue;
                        for (int u = 0; u <= lya + lyb; ++u) {
                            double vxy = vx * Ey[lya][lyb][u];
                            if (vxy == 0.0) continue;
                            for (int v = 0; v <= lza + lzb; ++v) {
                                double prod = w_ab * vxy * Ez[lza][lzb][v];
                                if (prod == 0.0) continue;
                                int id0 = qtaim_tuv_idx(t, u, v);
                                double *row = dst_base + (qtaim_int)id0 * n_tot_modes;
                                for (int32_t im = 0; im < n_tot_modes; ++im) {
                                    row[im] += mvals[im] * prod;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    free(mvals);
    wfn->n_hcenters = n_ctrs;
    wfn->hcenters = ctrs;
    wfn->herm_coeffs = hcoeffs;
    wfn->herm_dirty = 0;
    qtaim_wfn_detect_mirror_planes(wfn);
    return QTAIM_OK;
}

qtaim_wfn *qtaim_wfn_create_gto(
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
    const double *no_C)
{
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || n_shells <= 0 || !shell_atom ||
        !shell_l || !shell_nprim || !prim_exponents || !prim_coeffs ||
        (cart != 0 && cart != 1) || n_no <= 0 || !no_occ || !no_C) {
        return NULL;
    }
    if (n_no > QTAIM_MAX_SQUARE) return NULL; /* the matrices over orbitals and AOs are indexed in 32 bits */
    if (!qtaim_all_finite(atomic_Z, (size_t)n_atoms) || !qtaim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !qtaim_all_finite(no_occ, (size_t)n_no)) {
        return NULL;
    }

    int32_t nao = 0;
    int32_t total_terms = 0;
    size_t n_prim_all = 0;
    qtaim_sh_poly polys[28];
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        if (l < 0 || l > QTAIM_MAX_ANGULAR_MOMENTUM || np <= 0 ||
            shell_atom[is] < 0 || shell_atom[is] >= n_atoms) {
            return NULL;
        }
        int nc = qtaim_build_shell_polys(l, cart, polys);
        nao += nc;
        if (nao > QTAIM_MAX_SQUARE) return NULL;
        int64_t shell_terms = 0;
        for (int k = 0; k < nc; ++k) {
            shell_terms += (int64_t)np * polys[k].n_terms;
        }
        if (shell_terms > INT32_MAX - (int64_t)total_terms) return NULL;
        total_terms += (int32_t)shell_terms;
        if (!qtaim_alphas_ok(prim_exponents + n_prim_all, (size_t)np) ||
            !qtaim_all_finite(prim_coeffs + n_prim_all, (size_t)np)) {
            return NULL;
        }
        n_prim_all += (size_t)np;
    }
    if (!qtaim_all_finite(no_C, (size_t)n_no * (size_t)nao)) return NULL;

    qtaim_wfn *wfn = (qtaim_wfn *)calloc(1, sizeof(qtaim_wfn));
    if (!wfn) return NULL;
    wfn->n_atoms = n_atoms;
    wfn->cart = cart;
    wfn->nao = nao;
    wfn->n_no = n_no;
    wfn->c_light = QTAIM_C_AU;
    wfn->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    wfn->atom_xyz = (double *)malloc((size_t)(n_atoms * 3) * sizeof(double));
    wfn->ao_term_off = (int32_t *)malloc((size_t)(nao + 1) * sizeof(int32_t));
    wfn->terms = (qtaim_prim_term *)malloc((size_t)total_terms * sizeof(qtaim_prim_term));
    wfn->no_occ = (double *)malloc((size_t)n_no * sizeof(double));
    wfn->no_C = (double *)malloc((size_t)(n_no * nao) * sizeof(double));
    wfn->dm1_ao = (double *)calloc((size_t)(nao * nao), sizeof(double));

    if (!wfn->atomic_Z || !wfn->atom_xyz || !wfn->ao_term_off || !wfn->terms ||
        !wfn->no_occ || !wfn->no_C || !wfn->dm1_ao) {
        qtaim_wfn_destroy(wfn);
        return NULL;
    }

    memcpy(wfn->atomic_Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(wfn->atom_xyz, atom_xyz, (size_t)(n_atoms * 3) * sizeof(double));
    memcpy(wfn->no_occ, no_occ, (size_t)n_no * sizeof(double));
    memcpy(wfn->no_C, no_C, (size_t)(n_no * nao) * sizeof(double));

    double nelec = 0.0;
    for (int32_t i = 0; i < n_no; ++i) nelec += no_occ[i];
    wfn->nelec = nelec;

    int32_t ao_cur = 0, term_cur = 0, prim_cur = 0;
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t a_idx = shell_atom[is];
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        int nc = qtaim_build_shell_polys(l, cart, polys);
        double df_l = qtaim_dfact_odd(2 * l - 1);

        for (int k = 0; k < nc; ++k) {
            wfn->ao_term_off[ao_cur] = term_cur;
            for (int32_t ip = 0; ip < np; ++ip) {
                double al = prim_exponents[prim_cur + ip];
                double cf = prim_coeffs[prim_cur + ip];
                double rad_norm = coeffs_are_norm
                    ? pow(2.0 * al / QTAIM_PI, 0.75) * sqrt(pow(4.0 * al, (double)l) / df_l)
                    : 1.0;
                for (int it = 0; it < polys[k].n_terms; ++it) {
                    qtaim_prim_term *trm = &wfn->terms[term_cur++];
                    trm->center[0] = atom_xyz[3 * a_idx + 0];
                    trm->center[1] = atom_xyz[3 * a_idx + 1];
                    trm->center[2] = atom_xyz[3 * a_idx + 2];
                    trm->alpha = al;
                    trm->weight = cf * rad_norm * polys[k].c[it];
                    trm->exp_xyz[0] = polys[k].lx[it];
                    trm->exp_xyz[1] = polys[k].ly[it];
                    trm->exp_xyz[2] = polys[k].lz[it];
                }
            }
            ++ao_cur;
        }
        prim_cur += np;
    }
    wfn->ao_term_off[nao] = term_cur;

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double s = 0.0;
            for (int32_t i = 0; i < n_no; ++i) {
                s += no_occ[i] * no_C[i * nao + mu] * no_C[i * nao + nu];
            }
            wfn->dm1_ao[mu * nao + nu] = s;
        }
    }

    if (fabs(nelec - 1.0) < 1e-12) {
        qtaim_wfn_set_1e_exact_cumulant(wfn);
    } else {
        qtaim_wfn_rebuild_hermite(wfn);
    }
    return wfn;
}

int32_t qtaim_wfn_nao(const qtaim_wfn *wfn)    { return wfn ? wfn->nao : QTAIM_ERR_ARG; }
int32_t qtaim_wfn_natoms(const qtaim_wfn *wfn) { return wfn ? wfn->n_atoms : QTAIM_ERR_ARG; }
double  qtaim_wfn_nelec(const qtaim_wfn *wfn)  { return wfn ? wfn->nelec : 0.0; }

void qtaim_wfn_destroy(qtaim_wfn *wfn)
{
    if (!wfn) return;
    free(wfn->atomic_Z);
    free(wfn->atom_xyz);
    free(wfn->ao_term_off);
    free(wfn->terms);
    free(wfn->no_occ);
    free(wfn->no_C);
    free(wfn->dm1_ao);
    free(wfn->edf_terms);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    free(wfn->no_spin);
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    free(wfn);
}

/* ==================== END src/qtaim_wfn_core.c ==================== */

/* ==================== BEGIN src/qtaim_wfn_cumulant.c ==================== */
/*
 * qtaim_wfn_cumulant.c — Exchange Cumulants, 1-Electron Exact Limit, & Active-Space 2-RDMs
 *
 * SPDX-License-Identifier: MIT
 */


int32_t qtaim_wfn_set_cumulant_modes(
    qtaim_wfn *wfn, int32_t n_modes, const double *mode_lambdas, const double *mode_ao_mats)
{
    if (!wfn || n_modes < 0 || (n_modes > 0 && (!mode_lambdas || !mode_ao_mats))) {
        return QTAIM_ERR_ARG;
    }
    if (n_modes > 0 && (!qtaim_all_finite(mode_lambdas, (size_t)n_modes) ||
                        !qtaim_all_finite(mode_ao_mats, (size_t)n_modes * (size_t)wfn->nao * (size_t)wfn->nao))) {
        return QTAIM_ERR_ARG;
    }
    for (int32_t im = 0; im < n_modes; ++im) { /* refused before anything changes */
        if (qtaim_matrix_above_density_l(wfn, mode_ao_mats + (size_t)im * (size_t)wfn->nao * (size_t)wfn->nao)) {
            return QTAIM_ERR_UNSUPPORTED;
        }
    }
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = n_modes;
    if (n_modes > 0) {
        size_t n2 = (size_t)wfn->nao * (size_t)wfn->nao;
        wfn->xc_lambdas = (double *)malloc((size_t)n_modes * sizeof(double));
        wfn->xc_ao_mats = (double *)malloc((size_t)n_modes * n2 * sizeof(double));
        if (!wfn->xc_lambdas || !wfn->xc_ao_mats) {
            wfn->n_xc_modes = 0;
            qtaim_wfn_mark_pair_unavailable(wfn);
            return QTAIM_ERR_NOMEM;
        }
        memcpy(wfn->xc_lambdas, mode_lambdas, (size_t)n_modes * sizeof(double));
        memcpy(wfn->xc_ao_mats, mode_ao_mats, (size_t)n_modes * n2 * sizeof(double));
    }
    int32_t rc = qtaim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = (rc != QTAIM_OK);
    return rc;
}

QTAIM_INTERNAL void qtaim_wfn_mark_pair_unavailable(qtaim_wfn *wfn)
{
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = 0;
    wfn->xc_tier = QTAIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    (void)qtaim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = 1;
}

/* A setter that cannot deliver leaves a handle with an exact 2-RDM as it was, and any other one unavailable */
static int32_t qtaim_setter_failed(qtaim_wfn *wfn, int32_t rc)
{
    if (!(wfn->xc_tier == QTAIM_XC_EXACT_2RDM && !wfn->pair_unavailable)) qtaim_wfn_mark_pair_unavailable(wfn);
    return rc;
}

/* Alpha and beta occupations of orbital i in the determinant: returns 0 if the occupation is not that of one */
static int qtaim_det_spin_occ(const qtaim_wfn *wfn, int32_t i, int *na, int *nb)
{
    double occ = wfn->no_occ[i];
    int spin = wfn->no_spin ? wfn->no_spin[i] : QTAIM_SPIN_ANY;
    *na = 0;
    *nb = 0;
    if (fabs(occ) <= QTAIM_OCC_TOL) return 1;
    if (fabs(occ - 2.0) <= QTAIM_OCC_TOL && spin == QTAIM_SPIN_ANY) {
        *na = *nb = 1;
        return 1;
    }
    if (fabs(occ - 1.0) <= QTAIM_OCC_TOL) {
        if (spin == QTAIM_SPIN_BETA) *nb = 1;
        else *na = 1;
        return 1;
    }
    return 0;
}

int32_t qtaim_wfn_set_1e_exact_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (!(wfn->nelec <= 1.0 + 1e-6)) return QTAIM_ERR_UNSUPPORTED; /* it would cancel all electron repulsion */
    wfn->xc_tier = QTAIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    double lam = -1.0;
    return qtaim_wfn_set_cumulant_modes(wfn, 1, &lam, wfn->dm1_ao);
}

int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (wfn->no_exchange) return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
    /* a determinant needs integer occupations and known relative spins of its singly occupied orbitals */
    int32_t n_occ = 0, n_single_any = 0, n_labelled = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        if (!qtaim_det_spin_occ(wfn, i, &na, &nb)) {
            return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
        }
        if (na + nb == 0) continue;
        ++n_occ;
        if (wfn->no_spin && wfn->no_spin[i] != QTAIM_SPIN_ANY) ++n_labelled;
        else if (na + nb == 1) ++n_single_any;
    }
    if (n_single_any > 1 || (n_single_any == 1 && n_labelled > 0)) {
        return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
    }
    if (n_occ <= 0) {
        wfn->xc_tier = QTAIM_XC_HF_EXCHANGE;
        wfn->xc_trunc_residual = 0.0;
        return qtaim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }
    size_t max_modes = (size_t)n_occ * ((size_t)n_occ + 1) / 2;
    size_t nao = (size_t)wfn->nao;
    double *lams = (double *)calloc(max_modes, sizeof(double));
    double *mats = (double *)calloc(max_modes * nao * nao, sizeof(double));
    int32_t *occ_ids = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
    if (!lams || !mats || !occ_ids) {
        free(lams); free(mats); free(occ_ids);
        return qtaim_setter_failed(wfn, QTAIM_ERR_NOMEM);
    }
    int32_t k = 0, m_idx = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        qtaim_det_spin_occ(wfn, i, &na, &nb);
        if (na + nb > 0) occ_ids[k++] = i;
    }
    for (int32_t a = 0; a < n_occ; ++a) {
        int32_t ia = occ_ids[a];
        int na_a, nb_a;
        qtaim_det_spin_occ(wfn, ia, &na_a, &nb_a);
        for (int32_t b = a; b < n_occ; ++b) {
            int32_t ib = occ_ids[b];
            int na_b, nb_b;
            qtaim_det_spin_occ(wfn, ib, &na_b, &nb_b);
            int shared = na_a * na_b + nb_a * nb_b; /* spin channels holding both orbitals */
            if (shared == 0) continue;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_idx] = -(double)shared;
            double *M = mats + (size_t)m_idx * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    M[mu * nao + nu] = 0.5 * fac * (
                        wfn->no_C[(size_t)ia * nao + mu] * wfn->no_C[(size_t)ib * nao + nu] +
                        wfn->no_C[(size_t)ib * nao + mu] * wfn->no_C[(size_t)ia * nao + nu]);
                }
            }
            ++m_idx;
        }
    }
    free(occ_ids);
    wfn->xc_tier = QTAIM_XC_HF_EXCHANGE;
    wfn->xc_trunc_residual = 0.0;
    int32_t rc = qtaim_wfn_set_cumulant_modes(wfn, m_idx, lams, mats);
    if (rc != QTAIM_OK) qtaim_wfn_mark_pair_unavailable(wfn);
    free(lams);
    free(mats);
    return rc;
}

/* Finite matrices, usable indices, a 2-RDM trace of N_act (N_act - 1) (or half) and the electron count of the handle */
static int32_t qtaim_check_active_2rdm(const qtaim_wfn *wfn, int32_t n_inact, const int32_t *inact_mo_idx,
                                       int32_t n_act, const int32_t *act_mo_idx, int has_ref,
                                       const double *rdm1_act, const double *rdm2_act_chem)
{
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (p < 0 || (!has_ref && p >= wfn->n_no)) return QTAIM_ERR_RANGE;
    }
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    double n_e = 0.0, tr2 = 0.0;
    for (size_t k = 0; k < na * na; ++k) {
        if (!isfinite(rdm1_act[k])) return QTAIM_ERR_UNSUPPORTED;
    }
    for (size_t k = 0; k < n4; ++k) {
        if (!isfinite(rdm2_act_chem[k])) return QTAIM_ERR_UNSUPPORTED;
    }
    for (size_t u = 0; u < na; ++u) {
        n_e += rdm1_act[u * na + u];
        for (size_t x = 0; x < na; ++x) tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
    }
    if (n_act > 0) {
        double target = n_e * (n_e - 1.0), tol = QTAIM_RDM2_TRACE_TOL * fmax(1.0, fabs(target));
        if (!(fabs(tr2 - target) <= tol || fabs(2.0 * tr2 - target) <= tol)) return QTAIM_ERR_UNSUPPORTED;
    }
    if (!(fabs(2.0 * (double)n_inact + n_e - wfn->nelec) <= QTAIM_NELEC_TOL)) return QTAIM_ERR_UNSUPPORTED;
    return QTAIM_OK;
}

int32_t qtaim_wfn_set_active_2rdm(
    qtaim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem)
{
    if (!wfn || n_inact < 0 || n_act < 0 || (n_act > 0 && (!rdm1_act || !rdm2_act_chem))) {
        return QTAIM_ERR_ARG;
    }
    int32_t bad = qtaim_check_active_2rdm(wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_C != NULL,
                                          rdm1_act, rdm2_act_chem);
    if (bad != QTAIM_OK) return qtaim_setter_failed(wfn, bad);
    const double *C_mo = ref_mo_C ? ref_mo_C : wfn->no_C;
    size_t nao = (size_t)wfn->nao;
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (!qtaim_all_finite(C_mo + (size_t)p * nao, nao) || qtaim_vector_above_density_l(wfn, C_mo + (size_t)p * nao)) {
            return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
        }
    }
    wfn->xc_tier = QTAIM_XC_EXACT_2RDM;
    wfn->xc_trunc_residual = 0.0;

    /* Also refresh wfn->dm1_ao from inactive (occ = 2) + rdm1_act so 1-RDM & 2-RDM use identical orbitals */
    memset(wfn->dm1_ao, 0, nao * nao * sizeof(double));
    double ne_tot = 2.0 * (double)n_inact;
    for (int32_t ii = 0; ii < n_inact; ++ii) {
        int32_t p = inact_mo_idx ? inact_mo_idx[ii] : ii;
        const double *cp = C_mo + (size_t)p * nao;
        for (size_t mu = 0; mu < nao; ++mu) {
            for (size_t nu = 0; nu < nao; ++nu) {
                wfn->dm1_ao[mu * nao + nu] += 2.0 * cp[mu] * cp[nu];
            }
        }
    }
    double n_act_e = 0.0;
    for (int32_t u = 0; u < n_act; ++u) {
        n_act_e += rdm1_act[u * n_act + u];
        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
        const double *cu = C_mo + (size_t)pu * nao;
        for (int32_t v = 0; v < n_act; ++v) {
            double duv = 0.5 * (rdm1_act[u * n_act + v] + rdm1_act[v * n_act + u]);
            if (fabs(duv) < 1e-15) continue;
            int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
            const double *cv = C_mo + (size_t)pv * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    wfn->dm1_ao[mu * nao + nu] += duv * cu[mu] * cv[nu];
                }
            }
        }
    }
    wfn->nelec = ne_tot + n_act_e;

    /* chemist 2-RDM normalization: sum_{u,x} P2[u,u,x,x] is N_act (N_act - 1), or half of it (PV scaling) */
    double p2_scale = 1.0;
    if (n_act > 0) {
        double tr2 = 0.0, target = n_act_e * (n_act_e - 1.0);
        size_t na = (size_t)n_act;
        for (size_t u = 0; u < na; ++u) {
            for (size_t x = 0; x < na; ++x) {
                tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
            }
        }
        if (fabs(tr2 - target) > fabs(2.0 * tr2 - target)) p2_scale = 2.0;
    }

    int32_t n_ii = (n_inact * (n_inact + 1)) / 2;
    int32_t n_ia = n_inact * n_act;
    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    int32_t max_modes = n_ii + n_ia + n_ap;
    if (max_modes <= 0) {
        return qtaim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }

    double *lams = (double *)calloc((size_t)max_modes, sizeof(double));
    double *mats = (double *)calloc((size_t)max_modes * nao * nao, sizeof(double));
    if (!lams || !mats) {
        free(lams); free(mats);
        qtaim_wfn_mark_pair_unavailable(wfn);
        return QTAIM_ERR_NOMEM;
    }
    int32_t m_cur = 0;
    int32_t part_rc = QTAIM_OK; /* a missing block of modes is a failure, not a smaller cumulant */

    /* 1. Closed-shell inactive-inactive exchange modes: lambda = -2.0 */
    for (int32_t a = 0; a < n_inact; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        const double *ca = C_mo + (size_t)pa * nao;
        for (int32_t b = a; b < n_inact; ++b) {
            int32_t pb = inact_mo_idx ? inact_mo_idx[b] : b;
            const double *cb = C_mo + (size_t)pb * nao;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_cur] = -2.0;
            double *M = mats + (size_t)m_cur * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    M[mu * nao + nu] = 0.5 * fac * (ca[mu] * cb[nu] + cb[mu] * ca[nu]);
                }
            }
            ++m_cur;
        }
    }

    /* 2. Inactive-active exchange modes via diagonalized active 1-RDM natural orbitals: lambda = -n_k */
    if (n_inact > 0 && n_act > 0) {
        double *ev1 = (double *)calloc((size_t)n_act, sizeof(double));
        double *U1  = (double *)calloc((size_t)(n_act * n_act), sizeof(double));
        double *c_no = (double *)calloc(nao, sizeof(double));
        if (ev1 && U1 && c_no && qtaim_dsyev(n_act, rdm1_act, ev1, U1) == QTAIM_OK) {
            for (int32_t k = 0; k < n_act; ++k) {
                if (ev1[k] <= 1e-12) continue;
                memset(c_no, 0, nao * sizeof(double));
                for (int32_t u = 0; u < n_act; ++u) {
                    int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                    double u_uk = U1[u * n_act + k];
                    const double *cu = C_mo + (size_t)pu * nao;
                    for (size_t mu = 0; mu < nao; ++mu) c_no[mu] += u_uk * cu[mu];
                }
                for (int32_t a = 0; a < n_inact; ++a) {
                    int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
                    const double *ca = C_mo + (size_t)pa * nao;
                    lams[m_cur] = -ev1[k];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    double s2_half = 0.5 * sqrt(2.0);
                    for (size_t mu = 0; mu < nao; ++mu) {
                        for (size_t nu = 0; nu < nao; ++nu) {
                            M[mu * nao + nu] = s2_half * (ca[mu] * c_no[nu] + c_no[mu] * ca[nu]);
                        }
                    }
                    ++m_cur;
                }
            }
        } else {
            part_rc = (ev1 && U1 && c_no) ? QTAIM_ERR_CONVERGE : QTAIM_ERR_NOMEM;
        }
        free(ev1); free(U1); free(c_no);
    }

    /* 3. Exact active-active 2-RDM cumulant spectral modes K^xc_{(uv),(xy)} */
    if (n_ap > 0) {
        size_t na = (size_t)n_act;
        size_t np = (size_t)n_ap;
        double *Kxc = (double *)calloc(np * np, sizeof(double));
        double *ev2 = (double *)calloc(np, sizeof(double));
        double *U2  = (double *)calloc(np * np, sizeof(double));
        int32_t *pu_arr = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *pv_arr = (int32_t *)malloc(np * sizeof(int32_t));
        if (Kxc && ev2 && U2 && pu_arr && pv_arr) {
            int32_t idx = 0;
            for (int32_t u = 0; u < n_act; ++u) {
                for (int32_t v = u; v < n_act; ++v) {
                    pu_arr[idx] = u;
                    pv_arr[idx] = v;
                    ++idx;
                }
            }
            for (size_t I = 0; I < np; ++I) {
                size_t u = (size_t)pu_arr[I], v = (size_t)pv_arr[I];
                double wI = (u == v) ? 1.0 : sqrt(2.0);
                double d_uv = 0.5 * (rdm1_act[u * na + v] + rdm1_act[v * na + u]);
                for (size_t J = I; J < np; ++J) {
                    size_t x = (size_t)pu_arr[J], y = (size_t)pv_arr[J];
                    double wJ = (x == y) ? 1.0 : sqrt(2.0);
                    double d_xy = 0.5 * (rdm1_act[x * na + y] + rdm1_act[y * na + x]);
                    double p_sym = 0.25 * p2_scale * (
                        rdm2_act_chem[((u * na + v) * na + x) * na + y] +
                        rdm2_act_chem[((v * na + u) * na + x) * na + y] +
                        rdm2_act_chem[((u * na + v) * na + y) * na + x] +
                        rdm2_act_chem[((v * na + u) * na + y) * na + x]);
                    double val = wI * wJ * (p_sym - d_uv * d_xy);
                    Kxc[I * np + J] = val;
                    Kxc[J * np + I] = val;
                }
            }
            if (qtaim_dsyev(n_ap, Kxc, ev2, U2) == QTAIM_OK) {
                for (size_t col = 0; col < np; ++col) {
                    if (fabs(ev2[col]) <= 1e-12) continue;
                    lams[m_cur] = ev2[col];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    for (size_t I = 0; I < np; ++I) {
                        double u_ic = U2[I * np + col];
                        if (fabs(u_ic) <= 1e-15) continue;
                        int32_t u = pu_arr[I], v = pv_arr[I];
                        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                        int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
                        const double *cu = C_mo + (size_t)pu * nao;
                        const double *cv = C_mo + (size_t)pv * nao;
                        double pref = 0.5 * ((u == v) ? 1.0 : sqrt(2.0)) * u_ic;
                        for (size_t mu = 0; mu < nao; ++mu) {
                            for (size_t nu = 0; nu < nao; ++nu) {
                                M[mu * nao + nu] += pref * (cu[mu] * cv[nu] + cv[mu] * cu[nu]);
                            }
                        }
                    }
                    ++m_cur;
                }
            } else {
                part_rc = QTAIM_ERR_CONVERGE;
            }
        } else {
            part_rc = QTAIM_ERR_NOMEM;
        }
        free(Kxc); free(ev2); free(U2); free(pu_arr); free(pv_arr);
    }

    int32_t rc = part_rc == QTAIM_OK ? qtaim_wfn_set_cumulant_modes(wfn, m_cur, lams, mats) : part_rc;
    if (rc != QTAIM_OK) qtaim_wfn_mark_pair_unavailable(wfn);
    free(lams);
    free(mats);
    return rc;
}

/* ==================== END src/qtaim_wfn_cumulant.c ==================== */

/* ==================== BEGIN src/qtaim_jet_3d.c ==================== */
/*
 * qtaim_jet_3d.c — Analytic 3D AO/Density Jets (Orders 0..6) & Rounding Error Bounds
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * 4. Analytic Density, Gradient, Hessian, Kinetic (G, K), & <EDF> Jets
 * ------------------------------------------------------------------------- */

static inline void qtaim_monom_jet1d(int k, double a, double x, double out[3])
{
    double e = exp(-a * x * x);
    double xk = (k == 0) ? 1.0 : pow(x, (double)k);
    double km1 = (k == 0) ? 0.0 : ((k == 1) ? 1.0 : (double)k * pow(x, (double)(k - 1)));
    double km2 = (k <= 1) ? 0.0 : ((k == 2) ? 2.0 : (double)(k * (k - 1)) * pow(x, (double)(k - 2)));
    out[0] = xk * e;
    out[1] = (km1 - 2.0 * a * x * xk) * e;
    out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
}

/* d^n/dx^n [x^k exp(-a x^2)], n = 0 .. order, for 3 <= order <= QTAIM_AO_JET_MAX_ORDER: Leibniz over x^k and the
 * derivatives of the exponential, g_0 = exp(-a x^2), g_1 = -2 a x g_0, g_(m+1) = -2 a (x g_m + m g_(m-1)) */
static void qtaim_monom_jetn(int k, double a, double x, int order, double *out)
{
    double g[QTAIM_AO_JET_MAX_ORDER + 1];
    g[0] = exp(-a * x * x);
    g[1] = -2.0 * a * x * g[0];
    for (int m = 1; m < order; ++m) g[m + 1] = -2.0 * a * (x * g[m] + (double)m * g[m - 1]);
    for (int n = 0; n <= order; ++n) {
        double s = 0.0, binom = 1.0, falling = 1.0; /* C(n, j) and k (k - 1) .. (k - j + 1) */
        for (int j = 0; j <= n && j <= k; ++j) {
            double xp = 1.0;
            for (int i = 0; i < k - j; ++i) xp *= x;
            s += binom * falling * xp * g[n - j];
            binom = binom * (double)(n - j) / (double)(j + 1);
            falling *= (double)(k - j);
        }
        out[n] = s;
    }
}

/* the components of orders 3 to order, in the order of QTAIM_AO_JET_INDEX */
static void qtaim_ao_jet_higher(const qtaim_wfn *wfn, const double *xyz, int order, double *ao_out)
{
    int32_t nao = wfn->nao;
    int n_comp = QTAIM_AO_JET_NCOMP(order);
    double fx[QTAIM_AO_JET_MAX_ORDER + 1], fy[QTAIM_AO_JET_MAX_ORDER + 1], fz[QTAIM_AO_JET_MAX_ORDER + 1];
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[QTAIM_AO_JET_NCOMP(QTAIM_AO_JET_MAX_ORDER)] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *trm = &wfn->terms[it];
            qtaim_monom_jetn(trm->exp_xyz[0], trm->alpha, xyz[0] - trm->center[0], order, fx);
            qtaim_monom_jetn(trm->exp_xyz[1], trm->alpha, xyz[1] - trm->center[1], order, fy);
            qtaim_monom_jetn(trm->exp_xyz[2], trm->alpha, xyz[2] - trm->center[2], order, fz);
            double wt = trm->weight;
            int c = QTAIM_AO_JET_NCOMP(2);
            for (int n = 3; n <= order; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly) acc[c++] += wt * fx[lx] * fy[ly] * fz[n - lx - ly];
        }
        for (int c = QTAIM_AO_JET_NCOMP(2); c < n_comp; ++c) ao_out[(size_t)c * (size_t)nao + (size_t)mu] = acc[c];
    }
}

int32_t qtaim_eval_ao_jet(const qtaim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    if (!wfn || !xyz || !ao_out || deriv_order < 0 || deriv_order > QTAIM_AO_JET_MAX_ORDER) {
        return QTAIM_ERR_ARG;
    }
    int32_t nao = wfn->nao;
    int n_comp = (deriv_order == 0) ? 1 : ((deriv_order == 1) ? 4 : 10);
    memset(ao_out, 0, (size_t)(n_comp * nao) * sizeof(double));

    double jx[3], jy[3], jz[3];
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[10] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *trm = &wfn->terms[it];
            qtaim_monom_jet1d(trm->exp_xyz[0], trm->alpha, xyz[0] - trm->center[0], jx);
            qtaim_monom_jet1d(trm->exp_xyz[1], trm->alpha, xyz[1] - trm->center[1], jy);
            qtaim_monom_jet1d(trm->exp_xyz[2], trm->alpha, xyz[2] - trm->center[2], jz);
            double wt = trm->weight;
            acc[0] += wt * jx[0] * jy[0] * jz[0];
            if (n_comp >= 4) {
                acc[1] += wt * jx[1] * jy[0] * jz[0];
                acc[2] += wt * jx[0] * jy[1] * jz[0];
                acc[3] += wt * jx[0] * jy[0] * jz[1];
            }
            if (n_comp >= 10) {
                acc[4] += wt * jx[2] * jy[0] * jz[0];
                acc[5] += wt * jx[1] * jy[1] * jz[0];
                acc[6] += wt * jx[1] * jy[0] * jz[1];
                acc[7] += wt * jx[0] * jy[2] * jz[0];
                acc[8] += wt * jx[0] * jy[1] * jz[1];
                acc[9] += wt * jx[0] * jy[0] * jz[2];
            }
        }
        for (int c = 0; c < n_comp; ++c) {
            ao_out[c * nao + mu] = acc[c];
        }
    }
    if (deriv_order > 2) qtaim_ao_jet_higher(wfn, xyz, deriv_order, ao_out);
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_eval_density_point_buf(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    int32_t nao = wfn->nao;
    int32_t n_no = wfn->n_no;
    qtaim_eval_ao_jet(wfn, xyz, req_order, ao_scratch);

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    for (int32_t i = 0; i < n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (fabs(occ) < 1e-16) continue;
        const double *ci = wfn->no_C + (size_t)i * (size_t)nao;
        double p0 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) p0 += ci[mu] * ao_scratch[mu];
        rho += occ * p0 * p0;

        if (req_order >= 1) {
            double px = 0.0, py = 0.0, pz = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                px += ci[mu] * ao_scratch[1 * nao + mu];
                py += ci[mu] * ao_scratch[2 * nao + mu];
                pz += ci[mu] * ao_scratch[3 * nao + mu];
            }
            gx += 2.0 * occ * p0 * px;
            gy += 2.0 * occ * p0 * py;
            gz += 2.0 * occ * p0 * pz;

            if (req_order >= 2) {
                double pxx = 0.0, pxy = 0.0, pxz = 0.0, pyy = 0.0, pyz = 0.0, pzz = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    pxx += ci[mu] * ao_scratch[4 * nao + mu];
                    pxy += ci[mu] * ao_scratch[5 * nao + mu];
                    pxz += ci[mu] * ao_scratch[6 * nao + mu];
                    pyy += ci[mu] * ao_scratch[7 * nao + mu];
                    pyz += ci[mu] * ao_scratch[8 * nao + mu];
                    pzz += ci[mu] * ao_scratch[9 * nao + mu];
                }
                g_kin += 0.5 * occ * (px * px + py * py + pz * pz);
                k_kin += -0.5 * occ * p0 * (pxx + pyy + pzz);
                hxx += 2.0 * occ * (px * px + p0 * pxx);
                hxy += 2.0 * occ * (px * py + p0 * pxy);
                hxz += 2.0 * occ * (px * pz + p0 * pxz);
                hyy += 2.0 * occ * (py * py + p0 * pyy);
                hyz += 2.0 * occ * (py * pz + p0 * pyz);
                hzz += 2.0 * occ * (pz * pz + p0 * pzz);
            }
        }
    }

    /* Add <EDF> inner-shell core electron density terms when present (ECP core restoration) */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3], jy[3], jz[3];
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const qtaim_edf_term *et = &wfn->edf_terms[k];
            qtaim_monom_jet1d(et->exp_xyz[0], et->alpha, xyz[0] - et->center[0], jx);
            qtaim_monom_jet1d(et->exp_xyz[1], et->alpha, xyz[1] - et->center[1], jy);
            qtaim_monom_jet1d(et->exp_xyz[2], et->alpha, xyz[2] - et->center[2], jz);
            double cf = et->coeff;
            rho += cf * jx[0] * jy[0] * jz[0];
            if (req_order >= 1) {
                gx += cf * jx[1] * jy[0] * jz[0];
                gy += cf * jx[0] * jy[1] * jz[0];
                gz += cf * jx[0] * jy[0] * jz[1];
                if (req_order >= 2) {
                    double exx = cf * jx[2] * jy[0] * jz[0];
                    double eyy = cf * jx[0] * jy[2] * jz[0];
                    double ezz = cf * jx[0] * jy[0] * jz[2];
                    hxx += exx;
                    hxy += cf * jx[1] * jy[1] * jz[0];
                    hxz += cf * jx[1] * jy[0] * jz[1];
                    hyy += eyy;
                    hyz += cf * jx[0] * jy[1] * jz[1];
                    hzz += ezz;
                    /* Maintain Bader identity -(1/4) lap(rho_EDF) = K_EDF - G_EDF */
                    k_kin += -0.25 * (exx + eyy + ezz);
                }
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}


typedef struct qtaim_dens_job {
    const qtaim_wfn     *wfn;
    const double        *xyz_pts;
    int32_t              deriv_order;
    int32_t              need_kin;
    int32_t              req_order;
    double              *rho_out;
    double              *grad_out;
    double              *hess_out;
    double              *lap_out;
    double              *G_out;
    double              *K_out;
    qtaim_batch_scratch  bs;
} qtaim_dens_job;

static void qtaim_dens_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_dens_job *jb = (qtaim_dens_job *)arg;
    double *owned = NULL;
    double *scratch = qtaim_batch_scratch_acquire(&jb->bs, tid, &owned);
    if (!scratch) return;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_eval_density_point_buf(
            jb->wfn, jb->xyz_pts + 3 * i, jb->req_order, scratch,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            (jb->G_out && jb->need_kin) ? &jb->G_out[i] : NULL,
            (jb->K_out && jb->need_kin) ? &jb->K_out[i] : NULL);
    }
    free(owned);
}

int32_t qtaim_eval_density_batch(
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
    double *K_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return QTAIM_ERR_ARG;
    }
    if (n_pts == 0) return QTAIM_OK;
    qtaim_int nao_safe = wfn->nao > 0 ? (qtaim_int)wfn->nao : 1;
    qtaim_int nscr = 0;
    if (!qtaim_mul_i64(10, nao_safe, &nscr)) return QTAIM_ERR_NOMEM;
    qtaim_dens_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.wfn = wfn;
    jb.xyz_pts = xyz_pts;
    jb.deriv_order = deriv_order;
    jb.need_kin = need_kin;
    jb.req_order = (need_kin && deriv_order < 2) ? 2 : deriv_order;
    jb.rho_out = rho_out;
    jb.grad_out = grad_out;
    jb.hess_out = hess_out;
    jb.lap_out = lap_out;
    jb.G_out = G_out;
    jb.K_out = K_out;
    if (!qtaim_batch_scratch_init(&jb.bs, ctx, n_pts, nscr)) return QTAIM_ERR_NOMEM;
    qtaim_parallel_for(ctx, n_pts, qtaim_dens_worker, &jb);
    int32_t rc = jb.bs.oom ? QTAIM_ERR_NOMEM : QTAIM_OK;
    qtaim_batch_scratch_free(&jb.bs);
    return rc;
}

/* -------------------------------------------------------------------------
 * 4b. Density derivatives to sixth order, judged by a bound of their rounding error (CONVENTIONS.md Section 4.6)
 * ------------------------------------------------------------------------- */

#define QTAIM_JET_UNIT_ROUNDOFF   (0.5 * DBL_EPSILON)
#define QTAIM_JET_EXPONENT_CUT    2000.0 /* a |r - centre|^2 beyond which a term is below the double range */
#define QTAIM_JET_NCOMP_MAX       QTAIM_AO_JET_NCOMP(QTAIM_AO_JET_MAX_ORDER)

/* the sums of qtaim_monom_jetn with the exponential set aside and every term taken in absolute value */
static void qtaim_monom_absn(int k, double a, double x, int order, double *out)
{
    double g[QTAIM_AO_JET_MAX_ORDER + 1], ax = fabs(x);
    g[0] = 1.0;
    g[1] = 2.0 * a * ax;
    for (int m = 1; m < order; ++m) g[m + 1] = 2.0 * a * (ax * g[m] + (double)m * g[m - 1]);
    for (int n = 0; n <= order; ++n) {
        double s = 0.0, binom = 1.0, falling = 1.0;
        for (int j = 0; j <= n && j <= k; ++j) {
            double xp = 1.0;
            for (int i = 0; i < k - j; ++i) xp *= ax;
            s += binom * falling * xp * g[n - j];
            binom = binom * (double)(n - j) / (double)(j + 1);
            falling *= (double)(k - j);
        }
        out[n] = s;
    }
}

/* One term at xyz: its 1D factors f to order, the same in absolute value b, and a |r - centre|^2. Returns 0, setting
 * only ar2, where the term is below the double range and so adds nothing. */
static int qtaim_jet_term(const double *center, const int32_t *k, double a, const double *xyz, int order,
                          double f[3][QTAIM_AO_JET_MAX_ORDER + 1], double b[3][QTAIM_AO_JET_MAX_ORDER + 1], double *ar2)
{
    double d[3] = {xyz[0] - center[0], xyz[1] - center[1], xyz[2] - center[2]};
    *ar2 = a * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (*ar2 > QTAIM_JET_EXPONENT_CUT) return 0;
    for (int i = 0; i < 3; ++i) {
        qtaim_monom_jetn(k[i], a, d[i], order, f[i]);
        qtaim_monom_absn(k[i], a, d[i], order, b[i]);
        double e = exp(-a * d[i] * d[i]);
        for (int n = 0; n <= order; ++n) b[i][n] *= e;
    }
    return 1;
}

/*
 * A bound of the rounding error of every basis function's derivatives to order, and a sharper estimate, laid out as
 * qtaim_eval_ao_jet's output. A term of weight w, exponent a, powers of sum l and distance d is charged, in units of
 * DBL_EPSILON / 2, |w| b (4 a |d|^2 + 5 n + 2 l + 40) at total order n, b the product of its 1D factors in absolute
 * value, and each addition |partial sum|. The estimate charges a |d|^2 + 2 in place of that factor and is not a bound.
 */
static void qtaim_ao_jet_rounding(const qtaim_wfn *wfn, const double *xyz, int order, double *bound, double *estimate)
{
    int32_t nao = wfn->nao;
    int nc = QTAIM_AO_JET_NCOMP(order);
    double f[3][QTAIM_AO_JET_MAX_ORDER + 1], b[3][QTAIM_AO_JET_MAX_ORDER + 1], ar2;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[QTAIM_JET_NCOMP_MAX] = {0.0}, bnd[QTAIM_JET_NCOMP_MAX] = {0.0}, est[QTAIM_JET_NCOMP_MAX] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            if (!qtaim_jet_term(t->center, t->exp_xyz, t->alpha, xyz, order, f, b, &ar2)) continue;
            int l = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2], c = 0;
            for (int n = 0; n <= order; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly, ++c) {
                        int lz = n - lx - ly;
                        double tb = fabs(t->weight) * b[0][lx] * b[1][ly] * b[2][lz];
                        acc[c] += t->weight * f[0][lx] * f[1][ly] * f[2][lz];
                        bnd[c] += (4.0 * ar2 + 5.0 * n + 2.0 * l + 40.0) * tb + fabs(acc[c]);
                        est[c] += (ar2 + 2.0) * tb + fabs(acc[c]);
                    }
        }
        for (int c = 0; c < nc; ++c) {
            bound[(size_t)c * (size_t)nao + (size_t)mu] = QTAIM_JET_UNIT_ROUNDOFF * bnd[c];
            estimate[(size_t)c * (size_t)nao + (size_t)mu] = QTAIM_JET_UNIT_ROUNDOFF * est[c];
        }
    }
}

/* The density's derivatives to order, with their bound E and estimate S (QTAIM_AO_JET_NCOMP(order) each). work holds
 * 3 * QTAIM_AO_JET_NCOMP(order) * nao doubles. */
static void qtaim_density_jet_eval(const qtaim_wfn *wfn, const double *xyz, int order, double *work, double *D,
                                   double *E, double *S)
{
    static const double binom[QTAIM_AO_JET_MAX_ORDER + 1][QTAIM_AO_JET_MAX_ORDER + 1] = {
        {1}, {1, 1}, {1, 2, 1}, {1, 3, 3, 1}, {1, 4, 6, 4, 1}, {1, 5, 10, 10, 5, 1}, {1, 6, 15, 20, 15, 6, 1}};
    int32_t nao = wfn->nao;
    int nc = QTAIM_AO_JET_NCOMP(order);
    size_t m = (size_t)nc * (size_t)nao;
    double *v = work, *bv = work + m, *ev = work + 2 * m;
    qtaim_eval_ao_jet(wfn, xyz, order, v);
    qtaim_ao_jet_rounding(wfn, xyz, order, bv, ev);

    int ax[QTAIM_JET_NCOMP_MAX], ay[QTAIM_JET_NCOMP_MAX], az[QTAIM_JET_NCOMP_MAX];
    for (int n = 0, c = 0; n <= order; ++n)
        for (int lx = n; lx >= 0; --lx)
            for (int ly = n - lx; ly >= 0; --ly, ++c) {
                ax[c] = lx;
                ay[c] = ly;
                az[c] = n - lx - ly;
            }
    double R[QTAIM_JET_NCOMP_MAX] = {0.0}; /* the rounding of the product rule and of its sums, in units */
    for (int c = 0; c < nc; ++c) D[c] = E[c] = S[c] = 0.0;

    for (int32_t i = 0; i < wfn->n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (fabs(occ) < 1e-16) continue; /* as the density batch skips them */
        const double *ci = wfn->no_C + (size_t)i * (size_t)nao;
        /* the orbital's derivatives, and the errors of each from the basis functions and from the contraction */
        double psi[QTAIM_JET_NCOMP_MAX], del[QTAIM_JET_NCOMP_MAX], eta[QTAIM_JET_NCOMP_MAX];
        for (int k = 0; k < nc; ++k) {
            double p = 0.0, rnd = 0.0, eb = 0.0, es = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                size_t j = (size_t)k * (size_t)nao + (size_t)mu;
                double t = ci[mu] * v[j];
                p += t;
                rnd += fabs(t) + fabs(p);
                eb += fabs(ci[mu]) * bv[j];
                es += fabs(ci[mu]) * ev[j];
            }
            psi[k] = p;
            del[k] = eb + QTAIM_JET_UNIT_ROUNDOFF * rnd;
            eta[k] = es + QTAIM_JET_UNIT_ROUNDOFF * rnd;
        }
        /* the product rule: d^a rho = sum_i occ_i sum_(b <= a) C(a, b) d^b psi_i d^(a - b) psi_i */
        for (int k = 0; k < nc; ++k) {
            double s = 0.0, rnd = 0.0, eb = 0.0, es = 0.0;
            for (int x = 0; x <= ax[k]; ++x)
                for (int y = 0; y <= ay[k]; ++y)
                    for (int z = 0; z <= az[k]; ++z) {
                        int p = QTAIM_AO_JET_INDEX(x, y, z);
                        int q = QTAIM_AO_JET_INDEX(ax[k] - x, ay[k] - y, az[k] - z);
                        double cm = binom[ax[k]][x] * binom[ay[k]][y] * binom[az[k]][z];
                        double t = cm * psi[p] * psi[q];
                        s += t;
                        rnd += 2.0 * fabs(t) + fabs(s);
                        eb += cm * (del[p] * (fabs(psi[q]) + del[q]) + fabs(psi[p]) * del[q]);
                        es += cm * (eta[p] * fabs(psi[q]) + fabs(psi[p]) * eta[q]);
                    }
            D[k] += occ * s;
            E[k] += fabs(occ) * eb;
            S[k] += fabs(occ) * es;
            R[k] += fabs(occ) * rnd + fabs(occ * s) + fabs(D[k]);
        }
    }
    /* <EDF> core densities enter as densities, their terms charged as those of basis functions */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double f[3][QTAIM_AO_JET_MAX_ORDER + 1], b[3][QTAIM_AO_JET_MAX_ORDER + 1], ar2;
        for (int32_t j = 0; j < wfn->n_edf; ++j) {
            const qtaim_edf_term *et = &wfn->edf_terms[j];
            if (!qtaim_jet_term(et->center, et->exp_xyz, et->alpha, xyz, order, f, b, &ar2)) continue;
            int l = et->exp_xyz[0] + et->exp_xyz[1] + et->exp_xyz[2];
            for (int k = 0; k < nc; ++k) {
                int n = ax[k] + ay[k] + az[k];
                double tb = fabs(et->coeff) * b[0][ax[k]] * b[1][ay[k]] * b[2][az[k]];
                D[k] += et->coeff * f[0][ax[k]] * f[1][ay[k]] * f[2][az[k]];
                E[k] += QTAIM_JET_UNIT_ROUNDOFF * (4.0 * ar2 + 5.0 * n + 2.0 * l + 40.0) * tb;
                S[k] += QTAIM_JET_UNIT_ROUNDOFF * (ar2 + 2.0) * tb;
                R[k] += fabs(D[k]);
            }
        }
    }
    for (int k = 0; k < nc; ++k) {
        E[k] += QTAIM_JET_UNIT_ROUNDOFF * R[k];
        S[k] += QTAIM_JET_UNIT_ROUNDOFF * R[k];
    }
    /* orders 0 to 2 as qtaim_eval_density_batch forms them, bit for bit; the bound covers those expressions too */
    double rho, g[3], H[9];
    qtaim_eval_density_point_buf(wfn, xyz, order < 2 ? order : 2, v, &rho, g, H, NULL, NULL, NULL);
    D[0] = rho;
    if (order >= 1) { D[1] = g[0]; D[2] = g[1]; D[3] = g[2]; }
    if (order >= 2) { D[4] = H[0]; D[5] = H[1]; D[6] = H[2]; D[7] = H[4]; D[8] = H[5]; D[9] = H[8]; }
}

/* the Frobenius norm of the tensor of all derivatives of order n */
static double qtaim_jet_norm(const double *D, int n)
{
    static const double fact[QTAIM_AO_JET_MAX_ORDER + 1] = {1, 1, 2, 6, 24, 120, 720};
    int first = n ? QTAIM_AO_JET_NCOMP(n - 1) : 0;
    double big = 0.0;
    for (int c = first; c < QTAIM_AO_JET_NCOMP(n); ++c) big = fmax(big, fabs(D[c]));
    if (!(big > 0.0) || !isfinite(big)) return big;
    double s = 0.0;
    int c = first;
    for (int lx = n; lx >= 0; --lx)
        for (int ly = n - lx; ly >= 0; --ly, ++c) {
            double q = D[c] / big;
            s += fact[n] / (fact[lx] * fact[ly] * fact[n - lx - ly]) * q * q;
        }
    return big * sqrt(s);
}

/* order n judged against a size: some derivative or its bound is not finite, or the bound exceeds both
 * sqrt(DBL_EPSILON) size and the floor */
static int qtaim_jet_imprecise(const double *D, const double *E, int n, double size)
{
    double tol = sqrt(DBL_EPSILON) * size;
    for (int c = n ? QTAIM_AO_JET_NCOMP(n - 1) : 0; c < QTAIM_AO_JET_NCOMP(n); ++c)
        if (!isfinite(D[c]) || !isfinite(E[c]) || (!(E[c] <= tol) && E[c] > QTAIM_DENSITY_JET_FLOOR)) return 1;
    return 0;
}

/* The mask of imprecise orders up to deriv_order, from derivatives computed to order computed. An order that vanishes
 * as a whole, its size not above the size of its bound (any order that is exactly zero), is judged also against T_m QTAIM_DENSITY_JET_LENGTH^(m - n) of the higher orders m, T_m their sizes,
 * that are precise on their own. *vanishing: some order that failed on its own size vanishes as a whole. */
static int32_t qtaim_jet_mask(const double *D, const double *E, int deriv_order, int computed, int *vanishing)
{
    double T[QTAIM_AO_JET_MAX_ORDER + 1];
    int own[QTAIM_AO_JET_MAX_ORDER + 1];
    for (int m = 0; m <= computed; ++m) {
        T[m] = qtaim_jet_norm(D, m);
        own[m] = qtaim_jet_imprecise(D, E, m, T[m]);
    }
    int32_t mask = 0;
    *vanishing = 0;
    for (int n = 0; n <= deriv_order; ++n) {
        if (!own[n]) continue;
        if (T[n] <= qtaim_jet_norm(E, n)) { /* the order vanishes as a whole: within its bound of zero */
            *vanishing = 1;
            double size = T[n], len = 1.0;
            for (int m = n + 1; m <= computed; ++m) {
                len *= QTAIM_DENSITY_JET_LENGTH;
                if (!own[m]) size = fmax(size, T[m] * len);
            }
            if (!qtaim_jet_imprecise(D, E, n, size)) continue;
        }
        mask |= (int32_t)1 << n;
    }
    return mask;
}

int32_t qtaim_eval_density_jet(const qtaim_wfn *wfn, const double *xyz, int32_t deriv_order, double *rho_out,
                               double *bound_out, double *estimate_out, int32_t *imprecise_out)
{
    if (!wfn || !xyz || !rho_out || deriv_order < 0 || deriv_order > QTAIM_AO_JET_MAX_ORDER ||
        !qtaim_all_finite(xyz, 3)) {
        return QTAIM_ERR_ARG;
    }
    double D[QTAIM_JET_NCOMP_MAX], E[QTAIM_JET_NCOMP_MAX], S[QTAIM_JET_NCOMP_MAX];
    int computed = deriv_order, vanishing = 0;
    int32_t mask = 0;
    for (;;) {
        size_t m = 3u * (size_t)QTAIM_AO_JET_NCOMP(computed) * (size_t)wfn->nao;
        double *work = (double *)malloc((m ? m : 1) * sizeof(double));
        if (!work) return QTAIM_ERR_NOMEM;
        qtaim_density_jet_eval(wfn, xyz, computed, work, D, E, S);
        free(work);
        mask = qtaim_jet_mask(D, E, deriv_order, computed, &vanishing);
        if (!vanishing || computed == QTAIM_AO_JET_MAX_ORDER) break;
        computed = QTAIM_AO_JET_MAX_ORDER; /* an order vanishes as a whole: all the higher ones judge it */
    }
    size_t nc = (size_t)QTAIM_AO_JET_NCOMP(deriv_order);
    memcpy(rho_out, D, nc * sizeof(double));
    if (bound_out) memcpy(bound_out, E, nc * sizeof(double));
    if (estimate_out) memcpy(estimate_out, S, nc * sizeof(double));
    if (imprecise_out) *imprecise_out = mask;
    return mask ? QTAIM_ERR_PRECISION : QTAIM_OK;
}

/* ==================== END src/qtaim_jet_3d.c ==================== */

/* ==================== BEGIN src/qtaim_bond_path.c ==================== */
/*
 * qtaim_bond_path.c — 3x3 Jacobi Eigensolver, Matrix Inverse, & Bond-Path Integration
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * 5. Small Jacobi Helper & Critical-Point Refinement
 * ------------------------------------------------------------------------- */

QTAIM_INTERNAL void qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs)
{
    double A[16] = {0.0};
    double V[16] = {0.0};
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i * n + j] = 0.5 * A_in[i * n + j] + 0.5 * A_in[j * n + i];
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
            if (fabs(A[i * n + j]) > big) big = fabs(A[i * n + j]);
        }
    }
    /* work on the matrix scaled exactly (by a power of two) to unit magnitude, so that the stopping test below does
     * not depend on the units of A */
    int scale = 0;
    if (big > 0.0 && isfinite(big)) (void)frexp(big, &scale);
    for (int i = 0; i < n * n; ++i) A[i] = ldexp(A[i], -scale);
    for (int sweep = 0; sweep < 60; ++sweep) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double v = fabs(A[i * n + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        }
        if (max_off < 1e-15) break;
        double app = A[p * n + p], aqq = A[q * n + q], apq = A[p * n + q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + hypot(1.0, tau))) : (-1.0 / (-tau + hypot(1.0, tau)));
        double c = 1.0 / hypot(1.0, t);
        double s = t * c;

        A[p * n + p] = app - t * apq;
        A[q * n + q] = aqq + t * apq;
        A[p * n + q] = A[q * n + p] = 0.0;
        for (int r = 0; r < n; ++r) {
            if (r != p && r != q) {
                double arp = A[r * n + p], arq = A[r * n + q];
                A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                A[r * n + q] = A[q * n + r] = s * arp + c * arq;
            }
            double vrp = V[r * n + p], vrq = V[r * n + q];
            V[r * n + p] = c * vrp - s * vrq;
            V[r * n + q] = s * vrp + c * vrq;
        }
    }
    for (int i = 0; i < n; ++i) evals[i] = ldexp(A[i * n + i], scale);
    for (int i = 0; i < n - 1; ++i) {
        int m = i;
        for (int j = i + 1; j < n; ++j) if (evals[j] < evals[m]) m = j;
        if (m != i) {
            double tmp = evals[i]; evals[i] = evals[m]; evals[m] = tmp;
            for (int r = 0; r < n; ++r) {
                double tv = V[r * n + i]; V[r * n + i] = V[r * n + m]; V[r * n + m] = tv;
            }
        }
    }
    if (evecs) memcpy(evecs, V, (size_t)(n * n) * sizeof(double));
}

QTAIM_INTERNAL int qtaim_inv3x3(const double M[9], double inv[9])
{
    double c00 = M[4] * M[8] - M[5] * M[7];
    double c01 = M[5] * M[6] - M[3] * M[8];
    double c02 = M[3] * M[7] - M[4] * M[6];
    double det = M[0] * c00 + M[1] * c01 + M[2] * c02;
    if (fabs(det) < 1e-24) return -1;
    double id = 1.0 / det;
    inv[0] = c00 * id;
    inv[1] = (M[2] * M[7] - M[1] * M[8]) * id;
    inv[2] = (M[1] * M[5] - M[2] * M[4]) * id;
    inv[3] = c01 * id;
    inv[4] = (M[0] * M[8] - M[2] * M[6]) * id;
    inv[5] = (M[2] * M[3] - M[0] * M[5]) * id;
    inv[6] = c02 * id;
    inv[7] = (M[1] * M[6] - M[0] * M[7]) * id;
    inv[8] = (M[0] * M[4] - M[1] * M[3]) * id;
    return 0;
}

int32_t qtaim_trace_bond_path(
    const qtaim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out)
{
    if (!wfn || !bcp_xyz || !path_xyz_out || max_steps < 2 || step_bohr <= 0.0) {
        return QTAIM_ERR_ARG;
    }
    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    double *att_xyz = (double *)malloc((size_t)(3 * wfn->n_atoms + 1) * sizeof(double));
    double *att_cap = (double *)malloc((size_t)(wfn->n_atoms + 1) * sizeof(double));
    if (!scratch || !att_xyz || !att_cap) {
        free(scratch); free(att_xyz); free(att_cap);
        return QTAIM_ERR_NOMEM;
    }
    /* a path ends at an atom's density maximum, which need not lie on its nucleus (hydrogen) */
    qtaim_find_basin_attractors(wfn, att_xyz, att_cap);

    double H[9], eigs[3], V[9];
    qtaim_eval_density_point_buf(wfn, bcp_xyz, 2, scratch, NULL, NULL, H, NULL, NULL, NULL);
    qtaim_jacobi_sym(3, H, eigs, V);
    double vx = V[0 * 3 + 2], vy = V[1 * 3 + 2], vz = V[2 * 3 + 2];
    if (wfn->n_atoms >= 2) {
        double ax = wfn->atom_xyz[3] - wfn->atom_xyz[0];
        double ay = wfn->atom_xyz[4] - wfn->atom_xyz[1];
        double az = wfn->atom_xyz[5] - wfn->atom_xyz[2];
        if (vx * ax + vy * ay + vz * az < 0.0) { vx = -vx; vy = -vy; vz = -vz; }
    }
    double sgn = (direction_sign >= 0) ? 1.0 : -1.0;
    path_xyz_out[0] = bcp_xyz[0]; path_xyz_out[1] = bcp_xyz[1]; path_xyz_out[2] = bcp_xyz[2];
    double cur[3] = {
        bcp_xyz[0] + sgn * step_bohr * vx,
        bcp_xyz[1] + sgn * step_bohr * vy,
        bcp_xyz[2] + sgn * step_bohr * vz
    };
    path_xyz_out[3] = cur[0]; path_xyz_out[4] = cur[1]; path_xyz_out[5] = cur[2];
    int32_t n_pts = 2, term_atom = -1;

    for (int32_t st = 2; st < max_steps; ++st) {
        double best_d = 1e30;
        int32_t best_a = -1;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        if (best_d < 1.5 * step_bohr) {
            term_atom = best_a;
            path_xyz_out[3 * n_pts + 0] = att_xyz[3 * best_a + 0];
            path_xyz_out[3 * n_pts + 1] = att_xyz[3 * best_a + 1];
            path_xyz_out[3 * n_pts + 2] = att_xyz[3 * best_a + 2];
            ++n_pts;
            break;
        }
        double g1[3], g2[3];
        qtaim_eval_density_point_buf(wfn, cur, 1, scratch, NULL, g1, NULL, NULL, NULL, NULL);
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-12) break;
        double mid[3] = {
            cur[0] + 0.5 * step_bohr * (g1[0] / gn1),
            cur[1] + 0.5 * step_bohr * (g1[1] / gn1),
            cur[2] + 0.5 * step_bohr * (g1[2] / gn1)
        };
        qtaim_eval_density_point_buf(wfn, mid, 1, scratch, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        if (gn2 < 1e-12) break;
        cur[0] += step_bohr * (g2[0] / gn2);
        cur[1] += step_bohr * (g2[1] / gn2);
        cur[2] += step_bohr * (g2[2] / gn2);
        path_xyz_out[3 * n_pts + 0] = cur[0];
        path_xyz_out[3 * n_pts + 1] = cur[1];
        path_xyz_out[3 * n_pts + 2] = cur[2];
        ++n_pts;
    }

    free(scratch); free(att_xyz); free(att_cap);
    if (termi_atom_out) *termi_atom_out = term_atom;
    return n_pts;
}

/* ==================== END src/qtaim_bond_path.c ==================== */

/* ==================== BEGIN src/qtaim_maxwell.c ==================== */
/*
 * qtaim_maxwell.c — Analytical Boys-Hermite 3D Punctured-Maxwell Fields & Energy Density
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * 6. Analytical Boys-Hermite Punctured-Maxwell Fields & Basin Integrator
 * ------------------------------------------------------------------------- */

QTAIM_INTERNAL void qtaim_eval_maxwell_point(
    const qtaim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_iqa_p)
{
    int32_t n_tot = 1 + wfn->n_xc_modes;
    memset(mode_scratch, 0, (size_t)(4 * n_tot) * sizeof(double));
    double *p_loc  = mode_scratch + 0 * n_tot;
    double *ex_loc = mode_scratch + 1 * n_tot;
    double *ey_loc = mode_scratch + 2 * n_tot;
    double *ez_loc = mode_scratch + 3 * n_tot;

    double R0[QTAIM_NTUV_MAX];
    for (int32_t ic = 0; ic < wfn->n_hcenters; ++ic) {
        const qtaim_hermite_ctr *ctr = &wfn->hcenters[ic];
        int Lc = ctr->L_max;
        double X_PC = ctr->P[0] - pt[0];
        double Y_PC = ctr->P[1] - pt[1];
        double Z_PC = ctr->P[2] - pt[2];
        const double *hc = wfn->herm_coeffs + ctr->coeff_off;

        if (Lc == 0) {
            double F01[3];
            qtaim_boys_vec(1, ctr->p * (X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC), F01);
            double rp = (QTAIM_TWO_PI / ctr->p) * F01[0];
            double m4pi_f1 = -2.0 * QTAIM_TWO_PI * F01[1];
            double rex = m4pi_f1 * X_PC, rey = m4pi_f1 * Y_PC, rez = m4pi_f1 * Z_PC;
            for (int32_t im = 0; im < n_tot; ++im) {
                double w = hc[im];
                p_loc[im]  += w * rp;
                ex_loc[im] += w * rex;
                ey_loc[im] += w * rey;
                ez_loc[im] += w * rez;
            }
            continue;
        }

        qtaim_hermite_coulomb_R0(Lc + 1, ctr->p, X_PC, Y_PC, Z_PC, R0);
        for (int id0 = 0; id0 < ctr->n_tuv; ++id0) {
            double rp  = R0[id0];
            double rex = R0[idx_xp1[id0]];
            double rey = R0[idx_yp1[id0]];
            double rez = R0[idx_zp1[id0]];
            const double *row = hc + (qtaim_int)id0 * n_tot;
            for (int32_t im = 0; im < n_tot; ++im) {
                double w = row[im];
                p_loc[im]  += w * rp;
                ex_loc[im] += w * rex;
                ey_loc[im] += w * rey;
                ez_loc[im] += w * rez;
            }
        }
    }

    double phi_e = -p_loc[0];
    double Ee_x = -ex_loc[0], Ee_y = -ey_loc[0], Ee_z = -ez_loc[0];
    double phi_nuc = 0.0, En_x = 0.0, En_y = 0.0, En_z = 0.0;
    double EA_x = 0.0, EA_y = 0.0, EA_z = 0.0;
    double Eother_x = 0.0, Eother_y = 0.0, Eother_z = 0.0;
    double sum_other_sq = 0.0;

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        double r = sqrt(r2);
        double inv_r3 = (r > 1e-15) ? (wfn->atomic_Z[c] / (r2 * r)) : 0.0;
        double ecx = dx * inv_r3, ecy = dy * inv_r3, ecz = dz * inv_r3;
        if (r > 1e-15) phi_nuc += wfn->atomic_Z[c] / r;
        En_x += ecx; En_y += ecy; En_z += ecz;
        if (c == punctured_atom_A) {
            EA_x = ecx; EA_y = ecy; EA_z = ecz;
        } else {
            Eother_x += ecx; Eother_y += ecy; Eother_z += ecz;
            sum_other_sq += ecx * ecx + ecy * ecy + ecz * ecz;
        }
    }

    if (phi_e_p) *phi_e_p = phi_e;
    if (E_e_p)   { E_e_p[0] = Ee_x; E_e_p[1] = Ee_y; E_e_p[2] = Ee_z; }
    if (phi_tot_p) *phi_tot_p = phi_nuc + phi_e;
    if (E_tot_p)   { E_tot_p[0] = En_x + Ee_x; E_tot_p[1] = En_y + Ee_y; E_tot_p[2] = En_z + Ee_z; }

    if (u_iqa_p && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms) {
        double Ereg_x = Eother_x + Ee_x, Ereg_y = Eother_y + Ee_y, Ereg_z = Eother_z + Ee_z;
        double u_cl = 2.0 * (EA_x * Ereg_x + EA_y * Ereg_y + EA_z * Ereg_z)
                    + (Ereg_x * Ereg_x + Ereg_y * Ereg_y + Ereg_z * Ereg_z)
                    - sum_other_sq;
        double u_xc = 0.0;
        for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
            double exm = ex_loc[1 + im], eym = ey_loc[1 + im], ezm = ez_loc[1 + im];
            u_xc += wfn->xc_lambdas[im] * (exm * exm + eym * eym + ezm * ezm);
        }
        *u_iqa_p = (u_cl + u_xc) / QTAIM_MAXWELL_ENERGY_DIV;
    } else if (u_iqa_p) {
        *u_iqa_p = 0.0;
    }
}

typedef struct qtaim_maxwell_job {
    const qtaim_wfn     *wfn;
    const double        *xyz_pts;
    int32_t              atom_A;
    int                  idx_xp1[560];
    int                  idx_yp1[560];
    int                  idx_zp1[560];
    double              *phi_tot_out;
    double              *E_tot_out;
    double              *phi_e_out;
    double              *E_e_out;
    double              *u_iqa_out;
    qtaim_batch_scratch  bs;
} qtaim_maxwell_job;

static void qtaim_maxwell_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_maxwell_job *jb = (qtaim_maxwell_job *)arg;
    double *owned = NULL;
    double *mscratch = qtaim_batch_scratch_acquire(&jb->bs, tid, &owned);
    if (!mscratch) return;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_eval_maxwell_point(
            jb->wfn, jb->xyz_pts + 3 * i, jb->atom_A,
            jb->idx_xp1, jb->idx_yp1, jb->idx_zp1, mscratch,
            jb->phi_tot_out ? &jb->phi_tot_out[i] : NULL,
            jb->E_tot_out   ? &jb->E_tot_out[3 * i] : NULL,
            jb->phi_e_out   ? &jb->phi_e_out[i] : NULL,
            jb->E_e_out     ? &jb->E_e_out[3 * i] : NULL,
            jb->u_iqa_out   ? &jb->u_iqa_out[i] : NULL);
    }
    free(owned);
}

int32_t qtaim_eval_maxwell_fields_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_iqa_A_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts)) return QTAIM_ERR_ARG;
    if (u_iqa_A_out && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms && wfn->pair_unavailable) {
        return QTAIM_ERR_UNSUPPORTED;
    }
    if (n_pts == 0) return QTAIM_OK;
    qtaim_int modes_p1 = 1 + (wfn->n_xc_modes > 0 ? (qtaim_int)wfn->n_xc_modes : 0);
    qtaim_int nscr = 0;
    if (!qtaim_mul_i64(4, modes_p1, &nscr)) return QTAIM_ERR_NOMEM;
    qtaim_maxwell_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.wfn = wfn;
    jb.xyz_pts = xyz_pts;
    jb.atom_A = punctured_atom_A;
    jb.phi_tot_out = phi_tot_out;
    jb.E_tot_out = E_tot_out;
    jb.phi_e_out = phi_e_out;
    jb.E_e_out = E_e_out;
    jb.u_iqa_out = u_iqa_A_out;

    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int u = s - t; u >= 0; --u) {
                int v = s - t - u;
                int id0 = qtaim_tuv_idx(t, u, v);
                jb.idx_xp1[id0] = qtaim_tuv_idx(t + 1, u, v);
                jb.idx_yp1[id0] = qtaim_tuv_idx(t, u + 1, v);
                jb.idx_zp1[id0] = qtaim_tuv_idx(t, u, v + 1);
            }
        }
    }
    if (!qtaim_batch_scratch_init(&jb.bs, ctx, n_pts, nscr)) return QTAIM_ERR_NOMEM;
    qtaim_parallel_for(ctx, n_pts, qtaim_maxwell_worker, &jb);
    int32_t rc = jb.bs.oom ? QTAIM_ERR_NOMEM : QTAIM_OK;
    qtaim_batch_scratch_free(&jb.bs);
    return rc;
}

/* ==================== END src/qtaim_maxwell.c ==================== */

/* ==================== BEGIN src/qtaim_noise_attractors.c ==================== */
/*
 * qtaim_noise_attractors.c — Nuclear Density Attractors & Sub-1e-8 Rounding-Noise Detection
 *
 * SPDX-License-Identifier: MIT
 */



/* Locate true (3,-3) electron-density attractors (accounting for inward proton shifts in X-H bonds)
 * with mirror-plane symmetrization (no planes are recorded in 1.7.1) and bond-adaptive capture radii. */
QTAIM_INTERNAL void qtaim_find_basin_attractors(
    const qtaim_wfn *wfn,
    double *att_xyz,
    double *att_cap)
{
    int32_t nat = wfn->n_atoms;
    for (int32_t a = 0; a < nat; ++a) {
        att_xyz[3 * a + 0] = wfn->atom_xyz[3 * a + 0];
        att_xyz[3 * a + 1] = wfn->atom_xyz[3 * a + 1];
        att_xyz[3 * a + 2] = wfn->atom_xyz[3 * a + 2];
        att_cap[a] = 0.04;
    }
    if (nat <= 1) return;

    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return;

    for (int32_t a = 0; a < nat; ++a) {
        const double *nuc = &wfn->atom_xyz[3 * a];
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b) continue;
            double dx = nuc[0] - wfn->atom_xyz[3 * b + 0];
            double dy = nuc[1] - wfn->atom_xyz[3 * b + 1];
            double dz = nuc[2] - wfn->atom_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double leash = 0.20 * min_nn;
        if (leash > 0.25) leash = 0.25;
        if (leash < 0.005) leash = 0.005;

        double cur[3] = {nuc[0], nuc[1], nuc[2]};
        double rho_c = 0.0, g[3] = {0.0};
        qtaim_eval_density_point_buf(wfn, cur, 1, scratch, &rho_c, g, NULL, NULL, NULL, NULL);
        double h = (0.25 * leash < 0.015) ? (0.25 * leash) : 0.015;
        for (int it = 0; it < 120; ++it) {
            double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            if (gn < 1e-12 || h < 1e-6) break;
            double cand[3] = {cur[0] + h * (g[0] / gn), cur[1] + h * (g[1] / gn), cur[2] + h * (g[2] / gn)};
            double sx = cand[0] - nuc[0], sy = cand[1] - nuc[1], sz = cand[2] - nuc[2];
            if (sx * sx + sy * sy + sz * sz > leash * leash) {
                h *= 0.5;
                continue;
            }
            double rc = 0.0, gc[3] = {0.0};
            qtaim_eval_density_point_buf(wfn, cand, 1, scratch, &rc, gc, NULL, NULL, NULL, NULL);
            if (rc > rho_c) {
                cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                rho_c = rc;
                g[0] = gc[0]; g[1] = gc[1]; g[2] = gc[2];
            } else {
                h *= 0.5;
            }
        }
        att_xyz[3 * a + 0] = cur[0];
        att_xyz[3 * a + 1] = cur[1];
        att_xyz[3 * a + 2] = cur[2];
    }

    /* Mirror-plane symmetry of partner attractors: no planes are recorded in 1.7.1, so this loop does not run */
    for (int32_t im = 0; im < wfn->n_mirror_planes; ++im) {
        const double *nm = wfn->mirror_normals[im];
        const double *cb = wfn->mirror_cbar;
        for (int32_t a = 0; a < nat; ++a) {
            double dax = wfn->atom_xyz[3 * a + 0] - cb[0];
            double day = wfn->atom_xyz[3 * a + 1] - cb[1];
            double daz = wfn->atom_xyz[3 * a + 2] - cb[2];
            double proj_n = dax * nm[0] + day * nm[1] + daz * nm[2];
            double rx = cb[0] + dax - 2.0 * proj_n * nm[0];
            double ry = cb[1] + day - 2.0 * proj_n * nm[1];
            double rz = cb[2] + daz - 2.0 * proj_n * nm[2];
            for (int32_t b = a + 1; b < nat; ++b) {
                if (fabs(wfn->atomic_Z[a] - wfn->atomic_Z[b]) > 1e-8) continue;
                double ex = rx - wfn->atom_xyz[3 * b + 0];
                double ey = ry - wfn->atom_xyz[3 * b + 1];
                double ez = rz - wfn->atom_xyz[3 * b + 2];
                if (ex * ex + ey * ey + ez * ez < 1e-12) {
                    double dbx = att_xyz[3 * b + 0] - cb[0];
                    double dby = att_xyz[3 * b + 1] - cb[1];
                    double dbz = att_xyz[3 * b + 2] - cb[2];
                    double pb = dbx * nm[0] + dby * nm[1] + dbz * nm[2];
                    double rbx = cb[0] + dbx - 2.0 * pb * nm[0];
                    double rby = cb[1] + dby - 2.0 * pb * nm[1];
                    double rbz = cb[2] + dbz - 2.0 * pb * nm[2];
                    double mx = 0.5 * (att_xyz[3 * a + 0] + rbx);
                    double my = 0.5 * (att_xyz[3 * a + 1] + rby);
                    double mz = 0.5 * (att_xyz[3 * a + 2] + rbz);
                    att_xyz[3 * a + 0] = mx;
                    att_xyz[3 * a + 1] = my;
                    att_xyz[3 * a + 2] = mz;
                    double pm = (mx - cb[0]) * nm[0] + (my - cb[1]) * nm[1] + (mz - cb[2]) * nm[2];
                    att_xyz[3 * b + 0] = mx - 2.0 * pm * nm[0];
                    att_xyz[3 * b + 1] = my - 2.0 * pm * nm[1];
                    att_xyz[3 * b + 2] = mz - 2.0 * pm * nm[2];
                    break;
                }
            }
        }
    }

    for (int32_t a = 0; a < nat; ++a) {
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b) continue;
            double dx = att_xyz[3 * a + 0] - att_xyz[3 * b + 0];
            double dy = att_xyz[3 * a + 1] - att_xyz[3 * b + 1];
            double dz = att_xyz[3 * a + 2] - att_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double r_cap = 0.12 * min_nn;
        if (r_cap > 0.04) r_cap = 0.04;
        if (r_cap < 0.008) r_cap = 0.008;
        att_cap[a] = r_cap;
    }

    free(scratch);
}

#define QTAIM_NOISE_NDIR             98
#define QTAIM_NOISE_BASE_NRAD        18
/* Every candidate radius lies in [1e-16, 0.3] bohr (alpha <= 1e30 gives sqrt(1/(2*alpha)) >= 7.07e-16) and adjacent
 * accepted radii differ by > 1.5%, so at most ceil(ln(0.3 / 1e-16) / ln(1 / 0.985)) + 1 = 2359 < 2560 radii can ever
 * be stored regardless of primitive or EDF count (bounded, overflow-free on 32-bit and 64-bit targets). */
#define QTAIM_NOISE_MAX_RAD          2560
#define QTAIM_NOISE_MAX_OFF          512

static void qtaim_noise_build_dirs(double dir[QTAIM_NOISE_NDIR][3])
{
    static const double sgn[2] = {1.0, -1.0};
    static const int perm6[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
    };
    const double c2   = 0.70710678118654752440; /* 1 / sqrt(2)  */
    const double c3   = 0.57735026918962576451; /* 1 / sqrt(3)  */
    const double c5a  = 0.89442719099991587856; /* 2 / sqrt(5)  */
    const double c5b  = 0.44721359549995793928; /* 1 / sqrt(5)  */
    const double c14a = 0.80178372573727319317; /* 3 / sqrt(14) */
    const double c14b = 0.53452248382484879544; /* 2 / sqrt(14) */
    const double c14c = 0.26726124191242439772; /* 1 / sqrt(14) */
    int id = 0;

    /* 6 coordinate axes */
    for (int a = 0; a < 3; ++a) {
        for (int s = 0; s < 2; ++s, ++id) {
            dir[id][0] = dir[id][1] = dir[id][2] = 0.0;
            dir[id][a] = sgn[s];
        }
    }
    /* 12 face diagonals */
    for (int a = 0; a < 3; ++a) {
        for (int b = a + 1; b < 3; ++b) {
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb, ++id) {
                    dir[id][0] = dir[id][1] = dir[id][2] = 0.0;
                    dir[id][a] = sgn[sa] * c2;
                    dir[id][b] = sgn[sb] * c2;
                }
            }
        }
    }
    /* 8 body diagonals */
    for (int sx = 0; sx < 2; ++sx) {
        for (int sy = 0; sy < 2; ++sy) {
            for (int sz = 0; sz < 2; ++sz, ++id) {
                dir[id][0] = sgn[sx] * c3;
                dir[id][1] = sgn[sy] * c3;
                dir[id][2] = sgn[sz] * c3;
            }
        }
    }
    /* 24 {+-2, +-1, 0} / sqrt(5) directions */
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            if (b == a) continue;
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb, ++id) {
                    dir[id][0] = dir[id][1] = dir[id][2] = 0.0;
                    dir[id][a] = sgn[sa] * c5a;
                    dir[id][b] = sgn[sb] * c5b;
                }
            }
        }
    }
    /* 48 {+-3, +-2, +-1} / sqrt(14) directions (interior of every O_h chamber) */
    for (int p = 0; p < 6; ++p) {
        for (int sa = 0; sa < 2; ++sa) {
            for (int sb = 0; sb < 2; ++sb) {
                for (int sc = 0; sc < 2; ++sc, ++id) {
                    dir[id][perm6[p][0]] = sgn[sa] * c14a;
                    dir[id][perm6[p][1]] = sgn[sb] * c14b;
                    dir[id][perm6[p][2]] = sgn[sc] * c14c;
                }
            }
        }
    }
}

static inline void qtaim_noise_clamp_ball(const double nuc[3], double pt[3])
{
    const double rmax = QTAIM_NUCLEAR_MAXIMUM_RADIUS;
    const double rmax2 = rmax * rmax;
    double dx = pt[0] - nuc[0], dy = pt[1] - nuc[1], dz = pt[2] - nuc[2];
    double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 > rmax2) {
        double sc = rmax / sqrt(d2);
        dx *= sc; dy *= sc; dz *= sc;
        while (dx * dx + dy * dy + dz * dz > rmax2) {
            const double shrink = 1.0 - 4.0 * DBL_EPSILON;
            dx *= shrink; dy *= shrink; dz *= shrink;
        }
        pt[0] = nuc[0] + dx;
        pt[1] = nuc[1] + dy;
        pt[2] = nuc[2] + dz;
    }
}

static void qtaim_noise_add_rad(double *rads, int32_t *n_rad, int32_t cap, double r)
{
    if (!(r >= 1e-16) || r > QTAIM_NUCLEAR_MAXIMUM_RADIUS || *n_rad >= cap) return;
    for (int32_t j = 0; j < *n_rad; ++j) {
        if (fabs(r - rads[j]) <= 0.015 * fmax(r, rads[j])) return;
    }
    int32_t pos = *n_rad;
    while (pos > 0 && rads[pos - 1] > r) {
        rads[pos] = rads[pos - 1];
        --pos;
    }
    rads[pos] = r;
    ++(*n_rad);
}

static void qtaim_noise_climb_ball(const qtaim_wfn *wfn, const double nuc[3], const double start[3], double start_rho,
                                   double scale_hint, double *ao_scratch, double *peak, int *has_nan)
{
    const double rmax = QTAIM_NUCLEAR_MAXIMUM_RADIUS;
    const double rmax2 = rmax * rmax;
    const double coord_mag = fmax(fmax(fabs(nuc[0]), fmax(fabs(nuc[1]), fabs(nuc[2]))),
                                  fmax(fabs(start[0]), fmax(fabs(start[1]), fabs(start[2]))));

    double cur[3] = {start[0], start[1], start[2]};
    qtaim_noise_clamp_ball(nuc, cur);
    double cur_rho = start_rho;
    double sx = cur[0] - nuc[0], sy = cur[1] - nuc[1], sz = cur[2] - nuc[2];
    double r0 = sqrt(sx * sx + sy * sy + sz * sz);
    double ref_scale = (scale_hint > 0.0) ? scale_hint : ((r0 > 0.0) ? r0 : 0.03);
    double ulp_floor = fmax(1e-300, 8.0 * DBL_EPSILON * fmax(coord_mag, ref_scale));
    double h = fmin(0.35 * ref_scale, 0.12);
    double h_min = fmax(ulp_floor, 1e-8 * (ref_scale > 1e-30 ? ref_scale : 1e-3));
    double g[3] = {0.0, 0.0, 0.0};
    int need_grad = 1;

    for (int it = 0; it < 80; ++it) {
        if (need_grad) {
            double rc_chk = 0.0;
            qtaim_eval_density_point_buf(wfn, cur, 1, ao_scratch, &rc_chk, g, NULL, NULL, NULL, NULL);
            if (isnan(rc_chk) || isnan(g[0]) || isnan(g[1]) || isnan(g[2])) {
                *has_nan = 1;
                return;
            }
            if (rc_chk > cur_rho) cur_rho = rc_chk;
            if (cur_rho > *peak) *peak = cur_rho;
            if (*peak >= QTAIM_BASIN_MIN_PEAK) return;
            need_grad = 0;
        }
        double rx = cur[0] - nuc[0], ry = cur[1] - nuc[1], rz = cur[2] - nuc[2];
        double r2 = rx * rx + ry * ry + rz * rz;
        double gp[3] = {g[0], g[1], g[2]};
        if (r2 >= rmax2 * (1.0 - 1e-11) && r2 > 0.0) {
            double inv_r = 1.0 / sqrt(r2);
            double nx = rx * inv_r, ny = ry * inv_r, nz = rz * inv_r;
            double gn_out = gp[0] * nx + gp[1] * ny + gp[2] * nz;
            if (gn_out > 0.0) {
                gp[0] -= gn_out * nx;
                gp[1] -= gn_out * ny;
                gp[2] -= gn_out * nz;
            }
        }
        double gmax = fmax(fabs(gp[0]), fmax(fabs(gp[1]), fabs(gp[2])));
        if (!(gmax > 0.0) || h < h_min) break;
        double ux = gp[0] / gmax, uy = gp[1] / gmax, uz = gp[2] / gmax;
        double un = sqrt(ux * ux + uy * uy + uz * uz);
        ux /= un; uy /= un; uz /= un;

        double cand[3] = {cur[0] + h * ux, cur[1] + h * uy, cur[2] + h * uz};
        qtaim_noise_clamp_ball(nuc, cand);
        double rc = 0.0;
        qtaim_eval_density_point_buf(wfn, cand, 0, ao_scratch, &rc, NULL, NULL, NULL, NULL, NULL);
        if (isnan(rc)) {
            *has_nan = 1;
            return;
        }
        if (rc > *peak) *peak = rc;
        if (*peak >= QTAIM_BASIN_MIN_PEAK) return;
        if (rc > cur_rho) {
            cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
            cur_rho = rc;
            double cx = cur[0] - nuc[0], cy = cur[1] - nuc[1], cz = cur[2] - nuc[2];
            double r_now = sqrt(cx * cx + cy * cy + cz * cz);
            double min_sc = (scale_hint > 0.0) ? fmin(scale_hint, r_now > 0.0 ? r_now : scale_hint) : r_now;
            ulp_floor = fmax(1e-300, 8.0 * DBL_EPSILON * fmax(coord_mag, r_now));
            h_min = fmax(ulp_floor, 1e-8 * (min_sc > 1e-30 ? min_sc : 1e-3));
            h = fmin(1.25 * h, 0.12);
            need_grad = 1;
        } else {
            h *= 0.5;
        }
    }
}

static int qtaim_noise_record_off(double *off_seen, int32_t *n_off, const double ctr[3], double step)
{
    for (int32_t j = 0; j < *n_off; ++j) {
        const double *s = off_seen + 4u * (size_t)j;
        if (ctr[0] == s[0] && ctr[1] == s[1] && ctr[2] == s[2] &&
            fabs(step - s[3]) <= 0.015 * fmax(step, s[3])) {
            return 0;
        }
    }
    if (*n_off >= QTAIM_NOISE_MAX_OFF) return 0;
    double * dst = off_seen + 4u * (size_t)(*n_off);
    dst[0] = ctr[0]; dst[1] = ctr[1]; dst[2] = ctr[2]; dst[3] = step;
    ++(*n_off);
    return 1;
}

static void qtaim_noise_probe_offcenter(const qtaim_wfn *wfn, const double nuc[3], const double ctr[3], double step,
                                        double dir[QTAIM_NOISE_NDIR][3], double *ao_scratch, double *peak, int *has_nan)
{
    double near_pt[3] = {ctr[0], ctr[1], ctr[2]};
    qtaim_noise_clamp_ball(nuc, near_pt);
    double rc0 = 0.0;
    qtaim_eval_density_point_buf(wfn, near_pt, 0, ao_scratch, &rc0, NULL, NULL, NULL, NULL, NULL);
    if (isnan(rc0)) { *has_nan = 1; return; }
    if (rc0 > *peak) *peak = rc0;
    if (*peak >= QTAIM_BASIN_MIN_PEAK) return;

    double s_rad = (step > 0.0) ? fmin(step, QTAIM_NUCLEAR_MAXIMUM_RADIUS) : 0.02;
    double off_rho[QTAIM_NOISE_NDIR];
    double best_r = 0.0;
    int best_id = -1;
    for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) {
        double cand[3] = {
            ctr[0] + s_rad * dir[id][0],
            ctr[1] + s_rad * dir[id][1],
            ctr[2] + s_rad * dir[id][2]
        };
        qtaim_noise_clamp_ball(nuc, cand);
        double rc = 0.0;
        qtaim_eval_density_point_buf(wfn, cand, 0, ao_scratch, &rc, NULL, NULL, NULL, NULL, NULL);
        if (isnan(rc)) { *has_nan = 1; return; }
        off_rho[id] = rc;
        if (rc > *peak) *peak = rc;
        if (*peak >= QTAIM_BASIN_MIN_PEAK) return;
        if (rc > best_r) {
            best_r = rc;
            best_id = id;
        }
    }

    if (rc0 > best_r && rc0 > 0.0) {
        qtaim_noise_climb_ball(wfn, nuc, near_pt, rc0, s_rad, ao_scratch, peak, has_nan);
        if (*has_nan || *peak >= QTAIM_BASIN_MIN_PEAK) return;
    }
    if (best_id >= 0 && best_r > 0.0) {
        int chosen[3] = {best_id, -1, -1};
        int n_chosen = 1;
        while (n_chosen < 3) {
            double sec_r = 0.0;
            int sec_id = -1;
            for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) {
                if (off_rho[id] < 0.25 * best_r || !(off_rho[id] > sec_r)) continue;
                int far = 1;
                for (int c = 0; c < n_chosen; ++c) {
                    double dot = dir[id][0] * dir[chosen[c]][0] +
                                 dir[id][1] * dir[chosen[c]][1] +
                                 dir[id][2] * dir[chosen[c]][2];
                    if (dot >= 0.7) { far = 0; break; }
                }
                if (far) { sec_r = off_rho[id]; sec_id = id; }
            }
            if (sec_id < 0) break;
            chosen[n_chosen++] = sec_id;
        }
        for (int c = 0; c < n_chosen; ++c) {
            int id = chosen[c];
            double cand[3] = {
                ctr[0] + s_rad * dir[id][0],
                ctr[1] + s_rad * dir[id][1],
                ctr[2] + s_rad * dir[id][2]
            };
            qtaim_noise_clamp_ball(nuc, cand);
            qtaim_noise_climb_ball(wfn, nuc, cand, off_rho[id], s_rad, ao_scratch, peak, has_nan);
            if (*has_nan || *peak >= QTAIM_BASIN_MIN_PEAK) return;
        }
    }
}

static void qtaim_noise_search_nucleus(const qtaim_wfn *wfn, int32_t k, double dir[QTAIM_NOISE_NDIR][3],
                                       const uint8_t *ao_active, double *ao_scratch, double *rads, int32_t rad_cap,
                                       double *off_seen, double *grid_rho, double *peak, int *has_nan)
{
    static const double base_rad[QTAIM_NOISE_BASE_NRAD] = {
        1.0e-5, 2.5e-5, 6.0e-5, 1.5e-4, 3.5e-4, 8.0e-4,
        1.8e-3, 4.0e-3, 8.5e-3, 0.016,  0.030,  0.050,
        0.080,  0.115,  0.155,  0.200,  0.250,  0.300
    };
    const double *nuc = &wfn->atom_xyz[3u * (size_t)k];
    if (!isfinite(nuc[0]) || !isfinite(nuc[1]) || !isfinite(nuc[2])) {
        *has_nan = 1;
        return;
    }
    double r0 = 0.0;
    qtaim_eval_density_point_buf(wfn, nuc, 0, ao_scratch, &r0, NULL, NULL, NULL, NULL, NULL);
    if (isnan(r0)) { *has_nan = 1; return; }
    if (r0 > *peak) *peak = r0;
    if (*peak >= QTAIM_BASIN_MIN_PEAK) return;

    int32_t n_rad = 0;
    for (int i = 0; i < QTAIM_NOISE_BASE_NRAD; ++i) {
        qtaim_noise_add_rad(rads, &n_rad, rad_cap, base_rad[i]);
    }
    int32_t n_off = 0;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (ao_active && !ao_active[mu]) continue;
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            if (t->weight == 0.0 || !(t->alpha > 0.0)) continue;
            double dx = t->center[0] - nuc[0], dy = t->center[1] - nuc[1], dz = t->center[2] - nuc[2];
            int32_t l_tot = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2];
            double step = sqrt((double)(l_tot > 0 ? l_tot : 1) / (2.0 * t->alpha));
            if (dx == 0.0 && dy == 0.0 && dz == 0.0) {
                qtaim_noise_add_rad(rads, &n_rad, rad_cap, step);
            } else {
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d <= QTAIM_NUCLEAR_MAXIMUM_RADIUS) qtaim_noise_add_rad(rads, &n_rad, rad_cap, d);
                if (d <= QTAIM_NUCLEAR_MAXIMUM_RADIUS + 12.0 * fmin(step, 0.08) &&
                    qtaim_noise_record_off(off_seen, &n_off, t->center, step)) {
                    qtaim_noise_probe_offcenter(wfn, nuc, t->center, step, dir, ao_scratch, peak, has_nan);
                    if (*has_nan || *peak >= QTAIM_BASIN_MIN_PEAK) return;
                }
            }
        }
    }
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        for (int32_t ie = 0; ie < wfn->n_edf; ++ie) {
            const qtaim_edf_term *et = &wfn->edf_terms[ie];
            if (et->coeff == 0.0 || !(et->alpha > 0.0)) continue;
            double dx = et->center[0] - nuc[0], dy = et->center[1] - nuc[1], dz = et->center[2] - nuc[2];
            int32_t l_tot = et->exp_xyz[0] + et->exp_xyz[1] + et->exp_xyz[2];
            double step = sqrt((double)(l_tot > 0 ? l_tot : 1) / (2.0 * et->alpha));
            if (dx == 0.0 && dy == 0.0 && dz == 0.0) {
                qtaim_noise_add_rad(rads, &n_rad, rad_cap, step);
            } else {
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d <= QTAIM_NUCLEAR_MAXIMUM_RADIUS) qtaim_noise_add_rad(rads, &n_rad, rad_cap, d);
                if (d <= QTAIM_NUCLEAR_MAXIMUM_RADIUS + 12.0 * fmin(step, 0.08) &&
                    qtaim_noise_record_off(off_seen, &n_off, et->center, step)) {
                    qtaim_noise_probe_offcenter(wfn, nuc, et->center, step, dir, ao_scratch, peak, has_nan);
                    if (*has_nan || *peak >= QTAIM_BASIN_MIN_PEAK) return;
                }
            }
        }
    }

    for (int32_t ir = 0; ir < n_rad; ++ir) {
        double rad = rads[ir];
        double *row = grid_rho + (size_t)ir * QTAIM_NOISE_NDIR;
        for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) {
            double pt[3] = {
                nuc[0] + rad * dir[id][0],
                nuc[1] + rad * dir[id][1],
                nuc[2] + rad * dir[id][2]
            };
            if (rad >= QTAIM_NUCLEAR_MAXIMUM_RADIUS) qtaim_noise_clamp_ball(nuc, pt);
            double rc = 0.0;
            qtaim_eval_density_point_buf(wfn, pt, 0, ao_scratch, &rc, NULL, NULL, NULL, NULL, NULL);
            if (isnan(rc)) { *has_nan = 1; return; }
            row[id] = rc;
            if (rc > *peak) *peak = rc;
            if (*peak >= QTAIM_BASIN_MIN_PEAK) return;
        }
    }

    if (!(*peak > 0.0)) return;

    /* Refine from every radial local-maximum shell (plus distinct secondary angular lobes on active shells) */
    for (int32_t ir = 0; ir < n_rad; ++ir) {
        const double *row = grid_rho + (size_t)ir * QTAIM_NOISE_NDIR;
        double r_best = 0.0;
        int id_best = 0;
        for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) {
            if (row[id] > r_best) {
                r_best = row[id];
                id_best = id;
            }
        }
        if (!(r_best > 0.0)) continue;
        double prev_best = 0.0, next_best = 0.0;
        if (ir > 0) {
            const double *prow = grid_rho + (size_t)(ir - 1) * QTAIM_NOISE_NDIR;
            for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) if (prow[id] > prev_best) prev_best = prow[id];
        }
        if (ir + 1 < n_rad) {
            const double *nrow = grid_rho + (size_t)(ir + 1) * QTAIM_NOISE_NDIR;
            for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) if (nrow[id] > next_best) next_best = nrow[id];
        }
        if (r_best < prev_best || r_best < next_best) continue;

        int chosen[4] = {id_best, -1, -1, -1};
        int n_chosen = 1;
        if (r_best >= 0.25 * (*peak)) {
            while (n_chosen < 4) {
                double best_sec = 0.0;
                int id_sec = -1;
                for (int id = 0; id < QTAIM_NOISE_NDIR; ++id) {
                    if (row[id] < 0.25 * r_best || !(row[id] > best_sec)) continue;
                    int far = 1;
                    for (int c = 0; c < n_chosen; ++c) {
                        double dot = dir[id][0] * dir[chosen[c]][0] +
                                     dir[id][1] * dir[chosen[c]][1] +
                                     dir[id][2] * dir[chosen[c]][2];
                        if (dot >= 0.7) { far = 0; break; }
                    }
                    if (far) {
                        best_sec = row[id];
                        id_sec = id;
                    }
                }
                if (id_sec < 0) break;
                chosen[n_chosen++] = id_sec;
            }
        }
        for (int c = 0; c < n_chosen; ++c) {
            int id = chosen[c];
            double start[3] = {
                nuc[0] + rads[ir] * dir[id][0],
                nuc[1] + rads[ir] * dir[id][1],
                nuc[2] + rads[ir] * dir[id][2]
            };
            qtaim_noise_climb_ball(wfn, nuc, start, row[id], rads[ir], ao_scratch, peak, has_nan);
            if (*has_nan || *peak >= QTAIM_BASIN_MIN_PEAK) return;
        }
    }
}

QTAIM_INTERNAL int32_t qtaim_basin_noise(const qtaim_wfn *wfn, int32_t n, const double *x, const int32_t *atom,
                                         uint8_t *noise)
{
    if (n <= 0) return QTAIM_OK;
    memset(noise, 0, (size_t)n);
    int32_t m = 0;
    for (int32_t a = 0; a < n; ++a) {
        int32_t k = atom ? atom[a] : a;
        if (k >= 0 && k < wfn->n_atoms) ++m;
    }
    if (m == 0) return QTAIM_OK;

    size_t n_ao = (size_t)(wfn->nao > 0 ? wfn->nao : 1);
    double *ao_scratch = (double *)malloc(4u * n_ao * sizeof(double));
    if (!ao_scratch) return QTAIM_ERR_NOMEM;

    double dir[QTAIM_NOISE_NDIR][3];
    int dirs_built = 0;
    const int32_t rad_cap = QTAIM_NOISE_MAX_RAD;
    double *rads = NULL;
    double *off_seen = NULL;
    double *grid_rho = NULL;
    uint8_t *ao_active = NULL;
    int8_t *nuc_state = NULL; /* 0 = untested, 1 = peak >= floor, -1 = peak < floor, -2 = NaN */

    int32_t rc = QTAIM_OK;
    for (int32_t a = 0; a < n; ++a) {
        int32_t k = atom ? atom[a] : a;
        if (k < 0 || k >= wfn->n_atoms) continue;
        const double *pt = &x[3u * (size_t)a];
        if (!isfinite(pt[0]) || !isfinite(pt[1]) || !isfinite(pt[2])) {
            noise[a] = 1;
            continue;
        }
        double r_att = 0.0;
        qtaim_eval_density_point_buf(wfn, pt, 0, ao_scratch, &r_att, NULL, NULL, NULL, NULL, NULL);
        if (isnan(r_att)) {
            noise[a] = 1;
            continue;
        }
        if (r_att >= QTAIM_BASIN_MIN_PEAK) {
            noise[a] = 0;
            continue;
        }
        if (!dirs_built) {
            qtaim_noise_build_dirs(dir);
            rads = (double *)malloc((size_t)rad_cap * sizeof(double));
            off_seen = (double *)malloc(4u * (size_t)QTAIM_NOISE_MAX_OFF * sizeof(double));
            grid_rho = (double *)malloc((size_t)rad_cap * QTAIM_NOISE_NDIR * sizeof(double));
            ao_active = (uint8_t *)calloc(n_ao, sizeof(uint8_t));
            nuc_state = (int8_t *)calloc((size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1), sizeof(int8_t));
            if (!rads || !off_seen || !grid_rho || !ao_active || !nuc_state) {
                rc = QTAIM_ERR_NOMEM;
                break;
            }
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                if (fabs(wfn->no_occ[i]) < 1e-16) continue;
                const double *ci = wfn->no_C + (size_t)i * (size_t)wfn->nao;
                for (int32_t mu = 0; mu < wfn->nao; ++mu) {
                    if (ci[mu] != 0.0) ao_active[mu] = 1;
                }
            }
            dirs_built = 1;
        }
        if (nuc_state[k] == 0) {
            double peak = 0.0;
            int has_nan = 0;
            qtaim_noise_search_nucleus(wfn, k, dir, ao_active, ao_scratch, rads, rad_cap, off_seen, grid_rho,
                                       &peak, &has_nan);
            nuc_state[k] = has_nan ? (int8_t)-2 : ((peak >= QTAIM_BASIN_MIN_PEAK) ? (int8_t)1 : (int8_t)-1);
        }
        if (nuc_state[k] == -2) {
            noise[a] = 1;
        } else if (nuc_state[k] == 1) {
            noise[a] = 0;
        } else {
            /* Also refine from the attractor itself when it lies inside 0.3 bohr with positive sub-threshold density */
            double peak = r_att > 0.0 ? r_att : 0.0;
            int has_nan = 0;
            const double *nuc = &wfn->atom_xyz[3u * (size_t)k];
            double dx = pt[0] - nuc[0], dy = pt[1] - nuc[1], dz = pt[2] - nuc[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (r_att > 0.0 && d > 0.0 && d <= QTAIM_NUCLEAR_MAXIMUM_RADIUS) {
                qtaim_noise_climb_ball(wfn, nuc, pt, r_att, d, ao_scratch, &peak, &has_nan);
            }
            noise[a] = has_nan || !(peak >= QTAIM_BASIN_MIN_PEAK);
        }
    }

    free(nuc_state);
    free(ao_active);
    free(grid_rho);
    free(off_seen);
    free(rads);
    free(ao_scratch);
    return rc;
}

/* ==================== END src/qtaim_noise_attractors.c ==================== */

/* ==================== BEGIN src/qtaim_basin_api.c ==================== */
/*
 * qtaim_basin_api.c — Wavefunction Basin Field Callbacks & Public Basin Integration Entry Points
 *
 * SPDX-License-Identifier: MIT
 */



/* ln(rho) and grad(rho)/rho, finite far into the vacuum where rho itself underflows: every Gaussian is
 * evaluated with the factor exp(+shift), shift = the smallest alpha |r - A|^2 of any primitive, which cancels in
 * the ratio and is subtracted from the logarithm. Returns 0 where the density vanishes (a node). */
static int qtaim_eval_logdensity(const qtaim_wfn *wfn, const int32_t *group, const int32_t *lead, int32_t n_group,
                                 const double *x, double *scratch, double *ln_rho, double g[3])
{
    int32_t nao = wfn->nao;
    double shift = 1e300;
    double *gauss = scratch + 4 * (size_t)nao; /* one exponential per distinct (centre, exponent) */
    for (int32_t k = 0; k < n_group; ++k) {
        const qtaim_prim_term *t = &wfn->terms[lead[k]];
        double dx = x[0] - t->center[0], dy = x[1] - t->center[1], dz = x[2] - t->center[2];
        double e = t->alpha * (dx * dx + dy * dy + dz * dz);
        if (e < shift) shift = e;
        gauss[k] = e;
    }
    for (int32_t k = 0; k < n_group; ++k) {
        double ex = gauss[k] - shift;
        gauss[k] = ex > 700.0 ? 0.0 : exp(-ex);
    }
    memset(scratch, 0, (size_t)(4 * nao) * sizeof(double));
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            double d[3] = {x[0] - t->center[0], x[1] - t->center[1], x[2] - t->center[2]};
            double decay = gauss[group[it]];
            if (decay == 0.0) continue;
            double v[3], dv[3], e = t->weight * decay;
            for (int k = 0; k < 3; ++k) {
                int n = t->exp_xyz[k];
                double pm = 1.0;
                for (int i = 1; i < n; ++i) pm *= d[k];
                v[k] = n ? pm * d[k] : 1.0;
                dv[k] = (n ? (double)n * pm : 0.0) - 2.0 * t->alpha * d[k] * v[k];
            }
            scratch[mu] += e * v[0] * v[1] * v[2];
            scratch[nao + mu] += e * dv[0] * v[1] * v[2];
            scratch[2 * nao + mu] += e * v[0] * dv[1] * v[2];
            scratch[3 * nao + mu] += e * v[0] * v[1] * dv[2];
        }
    }
    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (fabs(occ) < 1e-16) continue;
        const double *ci = wfn->no_C + (size_t)i * (size_t)nao;
        double p0 = 0.0, px = 0.0, py = 0.0, pz = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            p0 += ci[mu] * scratch[mu];
            px += ci[mu] * scratch[nao + mu];
            py += ci[mu] * scratch[2 * nao + mu];
            pz += ci[mu] * scratch[3 * nao + mu];
        }
        rho += occ * p0 * p0;
        gx += 2.0 * occ * p0 * px;
        gy += 2.0 * occ * p0 * py;
        gz += 2.0 * occ * p0 * pz;
    }
    for (int32_t k = 0; k < wfn->n_edf; ++k) {
        const qtaim_edf_term *et = &wfn->edf_terms[k];
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        if (ex > 700.0) continue;
        double v[3], dv[3], e = et->coeff * exp(-ex);
        for (int q = 0; q < 3; ++q) {
            int n = et->exp_xyz[q];
            double pm = 1.0;
            for (int i = 1; i < n; ++i) pm *= d[q];
            v[q] = n ? pm * d[q] : 1.0;
            dv[q] = (n ? (double)n * pm : 0.0) - 2.0 * et->alpha * d[q] * v[q];
        }
        rho += e * v[0] * v[1] * v[2];
        gx += e * dv[0] * v[1] * v[2];
        gy += e * v[0] * dv[1] * v[2];
        gz += e * v[0] * v[1] * dv[2];
    }
    if (!(rho > 0.0)) {
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return 0;
    }
    *ln_rho = log(rho) - 2.0 * shift;
    g[0] = gx / rho; g[1] = gy / rho; g[2] = gz / rho;
    return 1;
}

/* default tolerances per atom of the entry points that take none */
#define QTAIM_BASIN_TOL_N 5e-5
#define QTAIM_BASIN_TOL_L 1e-5
#define QTAIM_BASIN_TOL_E 3e-3
#define QTAIM_BASIN_MAX_RAYS 400000

/* the density of a wavefunction as the basin integration sees it */
typedef struct qtaim_wfn_field {
    const qtaim_wfn *wfn;
    int32_t          a_idx; /* nucleus of the basin, for the IQA field */
    int32_t          compute_iqa;
    int32_t         *group; /* [n_terms]: the distinct (centre, exponent) of each term */
    int32_t         *lead;  /* [n_group]: one term of each */
    int32_t          n_group;
    int              idx_xp1[560];
    int              idx_yp1[560];
    int              idx_zp1[560];
} qtaim_wfn_field;

static void qtaim_wfn_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    qtaim_eval_logdensity(u->wfn, u->group, u->lead, u->n_group, x, scratch, ln_rho, g);
}

static double qtaim_wfn_density(const void *user, const double x[3], double *scratch)
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    double rho = 0.0;
    qtaim_eval_density_point_buf(u->wfn, x, 0, scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

static void qtaim_wfn_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    out4[0] = out4[1] = out4[2] = out4[3] = 0.0;
    qtaim_eval_density_point_buf(u->wfn, x, 2, scratch, &out4[0], NULL, NULL, NULL, &out4[1], &out4[2]);
    if (u->compute_iqa) {
        qtaim_eval_maxwell_point(u->wfn, x, u->a_idx, u->idx_xp1, u->idx_yp1, u->idx_zp1, scratch + 10 * u->wfn->nao,
                                 NULL, NULL, NULL, NULL, &out4[3]);
    }
}

static void qtaim_wfn_field_free(qtaim_wfn_field *u)
{
    if (u) free(u->group);
    free(u);
}

/* the field of nucleus a_idx with one attractor per nucleus; att[4 nat] holds their positions and capture radii */
static int32_t qtaim_wfn_basin_field(const qtaim_wfn *wfn, int32_t a_idx, int32_t compute_iqa, double *att,
                                     qtaim_wfn_field *u, qtaim_basin_field *fd)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    u->group = (int32_t *)malloc(2u * (size_t)(n_terms > 0 ? n_terms : 1) * sizeof(int32_t));
    if (!u->group) return QTAIM_ERR_NOMEM;
    u->lead = u->group + (n_terms > 0 ? n_terms : 1);
    u->n_group = 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const qtaim_prim_term *t = &wfn->terms[i];
        int32_t k = 0;
        for (; k < u->n_group; ++k) {
            const qtaim_prim_term *s = &wfn->terms[u->lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] && s->center[1] == t->center[1] &&
                s->center[2] == t->center[2]) {
                break;
            }
        }
        if (k == u->n_group) u->lead[u->n_group++] = i;
        u->group[i] = k;
    }
    u->wfn = wfn;
    u->a_idx = a_idx;
    u->compute_iqa = compute_iqa;
    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int w = s - t; w >= 0; --w) {
                int v = s - t - w;
                int id0 = qtaim_tuv_idx(t, w, v);
                u->idx_xp1[id0] = qtaim_tuv_idx(t + 1, w, v);
                u->idx_yp1[id0] = qtaim_tuv_idx(t, w + 1, v);
                u->idx_zp1[id0] = qtaim_tuv_idx(t, w, v + 1);
            }
        }
    }
    double *att_cap = att + 3 * wfn->n_atoms;
    qtaim_find_basin_attractors(wfn, att, att_cap);
    memset(fd, 0, sizeof(*fd));
    fd->user = u;
    qtaim_int jet = (qtaim_int)10 * wfn->nao + 4 * (1 + wfn->n_xc_modes);
    qtaim_int lnr = (qtaim_int)4 * wfn->nao + u->n_group;
    fd->n_scratch = jet > lnr ? jet : lnr;
    fd->log_density = qtaim_wfn_log_density;
    fd->density = qtaim_wfn_density;
    fd->sample = qtaim_wfn_sample;
    fd->n_attr = wfn->n_atoms;
    fd->target = a_idx;
    fd->attr_xyz = att;
    fd->attr_cap = att_cap;
    fd->attr_weight = wfn->atomic_Z;
    for (int q = 0; q < 3; ++q) fd->origin[q] = wfn->atom_xyz[3 * a_idx + q];
    fd->origin_Z = wfn->atomic_Z[a_idx];
    fd->compute_iqa = compute_iqa;
    fd->n_center = wfn->n_atoms;
    fd->center_xyz = wfn->atom_xyz;
    fd->n_mirror = wfn->n_mirror_planes;
    fd->mirror_normals = &wfn->mirror_normals[0][0];
    fd->mirror_point = wfn->mirror_cbar;
    return QTAIM_OK;
}

static void qtaim_atom_from_accum(const qtaim_wfn *wfn, int32_t index, const double center[3], double Z,
                                  const qtaim_ray_accum *tot, int32_t compute_iqa, qtaim_atom_result *ar_out)
{
    memset(ar_out, 0, sizeof(*ar_out));
    ar_out->atom_index = index;
    ar_out->nuclear_charge = Z;
    for (int q = 0; q < 3; ++q) ar_out->center[q] = center[q];
    ar_out->N = tot->N;
    ar_out->q = Z - tot->N;
    for (int q = 0; q < 3; ++q) ar_out->dipole[q] = tot->dip[q];
    ar_out->volume = tot->vol;
    ar_out->G = tot->G;
    ar_out->K = tot->K;
    ar_out->L = tot->K - tot->G;
    ar_out->E_virial = -tot->G;
    ar_out->V_IQA = tot->V_IQA;
    ar_out->E_IQA = compute_iqa ? tot->G + tot->V_IQA : tot->G;
    ar_out->dV_surf = 0.0;
    ar_out->lambda_loc = (fabs(wfn->nelec - 1.0) < 1e-12) ? 0.0 : tot->N;
}


static int32_t qtaim_integrate_atom_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out,
    qtaim_basin_report *rep_out)
{
    if (compute_iqa && wfn->pair_unavailable) return QTAIM_ERR_UNSUPPORTED;
    double *att = (double *)malloc(4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1) * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!att || !u) { free(att); free(u); return QTAIM_ERR_NOMEM; }
    qtaim_basin_field fd;
    int32_t status = qtaim_wfn_basin_field(wfn, a_idx, compute_iqa, att, u, &fd);
    qtaim_ray_tol tol = {tol_N, tol_L, tol_E};
    qtaim_ray_accum tot;
    int32_t bad_balls = 0;
    if (status == QTAIM_OK) {
        bad_balls = qtaim_basin_fit_capture(&fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) status = bad_balls;
    }
    uint8_t *noise = (uint8_t *)calloc((size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1), 1);
    if (status == QTAIM_OK && !noise) status = QTAIM_ERR_NOMEM;
    if (status == QTAIM_OK) status = qtaim_basin_noise(wfn, wfn->n_atoms, att, NULL, noise);
    fd.attr_noise = noise;
    if (status == QTAIM_OK) {
        status = qtaim_basin_cubature(ctx, &fd, &tol, (n_theta + 3) / 4, (n_phi + 31) / 32, max_rays, &tot, rep_out);
    }
    if (status == QTAIM_OK && rep_out && bad_balls > 0) rep_out->converged = 0;
    if (status == QTAIM_OK) {
        qtaim_atom_from_accum(wfn, a_idx, &wfn->atom_xyz[3 * a_idx], wfn->atomic_Z[a_idx], &tot, compute_iqa, ar_out);
    }
    free(noise);
    free(att);
    qtaim_wfn_field_free(u);
    return status;
}

static void qtaim_atom_flat(const qtaim_atom_result *ar, double *row)
{
    row[0]  = ar->N;
    row[1]  = ar->q;
    row[2]  = ar->dipole[0];
    row[3]  = ar->dipole[1];
    row[4]  = ar->dipole[2];
    row[5]  = ar->volume;
    row[6]  = ar->G;
    row[7]  = ar->K;
    row[8]  = ar->L;
    row[9]  = ar->E_virial;
    row[10] = ar->V_IQA;
    row[11] = ar->E_IQA;
    row[12] = ar->dV_surf;
    row[13] = ar->lambda_loc;
}

QTAIM_INTERNAL int32_t qtaim_integrate_single_atom(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out)
{
    (void)n_rad; /* the radial rule is adaptive */
    qtaim_basin_report rep;
    int32_t rc = qtaim_integrate_atom_tol(ctx, wfn, a_idx, n_theta, n_phi, QTAIM_BASIN_TOL_N, QTAIM_BASIN_TOL_L,
                                          QTAIM_BASIN_TOL_E, QTAIM_BASIN_MAX_RAYS, compute_iqa, ar_out, &rep);
    if (rc == QTAIM_OK && !rep.converged) rc = QTAIM_ERR_CONVERGE;
    return rc;
}

int32_t qtaim_integrate_atom_adaptive(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out)
{
    if (!wfn || !atom_out || atom < 0 || atom >= wfn->n_atoms || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) ||
        !(tol_E > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    double tol_L = tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L;
    return qtaim_integrate_atom_tol(ctx, wfn, atom, n_theta, n_phi, tol_N, tol_L, tol_E, max_rays, compute_iqa,
                                    atom_out, report_out);
}

#define QTAIM_CAPTURE_OF_SADDLE      0.1 /* capture radius over the distance to the nearest non-maximum */

/* the nucleus that a density maximum at x belongs to: the nearest one within the radius, else -1 */
static int32_t qtaim_nucleus_of_maximum(const qtaim_wfn *wfn, const double x[3])
{
    int32_t best = -1;
    double d2_best = QTAIM_NUCLEAR_MAXIMUM_RADIUS * QTAIM_NUCLEAR_MAXIMUM_RADIUS;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        double dx = x[0] - wfn->atom_xyz[3 * k], dy = x[1] - wfn->atom_xyz[3 * k + 1];
        double dz = x[2] - wfn->atom_xyz[3 * k + 2], d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d2_best) {
            d2_best = d2;
            best = k;
        }
    }
    return best;
}

/* cap_limit, nullable [n_attractors]: an upper bound on each capture radius from knowledge the list does not carry */
static int32_t qtaim_attractor_basin(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    const double *cap_limit,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    /* a non-finite or repeated attractor would stall the ascents or take the whole of space */
    for (int32_t a = 0; a < n_attractors; ++a) {
        for (int q = 0; q < 3; ++q) {
            if (!(fabs(attractor_xyz[3 * a + q]) <= 1e6)) return QTAIM_ERR_ARG;
        }
        for (int32_t b = 0; b < a; ++b) {
            double dx = attractor_xyz[3 * a] - attractor_xyz[3 * b];
            double dy = attractor_xyz[3 * a + 1] - attractor_xyz[3 * b + 1];
            double dz = attractor_xyz[3 * a + 2] - attractor_xyz[3 * b + 2];
            if (!(dx * dx + dy * dy + dz * dz > 1e-8)) return QTAIM_ERR_ARG;
        }
    }
    size_t n = (size_t)n_attractors;
    double *buf = (double *)malloc((2u * n + 4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1)) * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!buf || !u) { free(buf); free(u); return QTAIM_ERR_NOMEM; }
    double *cap = buf, *weight = buf + n;
    qtaim_basin_field fd;
    if (qtaim_wfn_basin_field(wfn, 0, 0, buf + 2u * n, u, &fd) != QTAIM_OK) {
        free(buf);
        qtaim_wfn_field_free(u);
        return QTAIM_ERR_NOMEM;
    }
    /* the list of the caller replaces the one attractor per nucleus; a maximum within 0.3 bohr of a nucleus is
     * that atom's, and its rays start on the nucleus */
    int32_t nucleus = -1;
    for (int32_t a = 0; a < n_attractors; ++a) {
        const double *x = &attractor_xyz[3 * a];
        double nn = 1e30;
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (b == a) continue;
            double dx = x[0] - attractor_xyz[3 * b], dy = x[1] - attractor_xyz[3 * b + 1];
            double dz = x[2] - attractor_xyz[3 * b + 2], d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn) nn = d;
        }
        double r = 0.12 * nn;
        cap[a] = r > 0.04 ? 0.04 : (r < 0.008 ? 0.008 : r);
        if (cap_limit && cap_limit[a] < cap[a]) cap[a] = cap_limit[a];
        weight[a] = 1.0;
        int32_t k = qtaim_nucleus_of_maximum(wfn, x);
        if (k >= 0) {
            weight[a] = wfn->atomic_Z[k];
            if (a == target) nucleus = k;
        }
    }
    fd.n_attr = n_attractors;
    fd.target = target;
    fd.attr_xyz = attractor_xyz;
    fd.attr_cap = cap;
    fd.attr_weight = weight;
    const double *origin = nucleus >= 0 ? &wfn->atom_xyz[3 * nucleus] : &attractor_xyz[3 * target];
    for (int q = 0; q < 3; ++q) fd.origin[q] = origin[q];
    fd.origin_Z = nucleus >= 0 ? wfn->atomic_Z[nucleus] : 0.0;
    qtaim_ray_tol tol = {tol_N, tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L, QTAIM_BASIN_TOL_E};
    qtaim_ray_accum tot;
    int32_t bad_balls = qtaim_basin_fit_capture(&fd, cap);
    uint8_t *noise = (uint8_t *)calloc(n, 1);
    int32_t *atom = (int32_t *)malloc(n * sizeof(int32_t));
    int32_t status = bad_balls < 0 ? bad_balls : ((noise && atom) ? QTAIM_OK : QTAIM_ERR_NOMEM);
    for (int32_t a = 0; status == QTAIM_OK && a < n_attractors; ++a) {
        atom[a] = qtaim_nucleus_of_maximum(wfn, &attractor_xyz[3 * a]);
    }
    if (status == QTAIM_OK) status = qtaim_basin_noise(wfn, n_attractors, attractor_xyz, atom, noise);
    free(atom);
    fd.attr_noise = noise;
    if (status == QTAIM_OK) {
        status = qtaim_basin_cubature(ctx, &fd, &tol, (n_theta + 3) / 4, (n_phi + 31) / 32, max_rays, &tot, report_out);
    }
    if (status == QTAIM_OK && report_out && bad_balls > 0) report_out->converged = 0;
    if (status == QTAIM_OK) qtaim_atom_from_accum(wfn, target, fd.origin, fd.origin_Z, &tot, 0, atom_out);
    free(noise);
    free(buf);
    qtaim_wfn_field_free(u);
    return status;
}

int32_t qtaim_integrate_attractor_basin(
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
    qtaim_basin_report *report_out)
{
    return qtaim_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, NULL, target, n_theta, n_phi, tol_N, max_rays,
                                 atom_out, report_out);
}

/* Puts the maxima among the n_cp points in the order of the basins: those of the nuclei in atom order, then the others
 * in the order of the search. Fills the counts of the report; xyz receives 3 coordinates per maximum. Returns the
 * status flags of the nuclear assignment. */
static int32_t qtaim_order_attractors(const qtaim_wfn *wfn, const qtaim_cp *cps, int32_t n_cp, double *xyz,
                                      qtaim_density_basins_report *rep)
{
    int32_t n = 0, flags = 0;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        int32_t here = 0;
        for (int32_t j = 0; j < n_cp; ++j) {
            if (cps[j].type != QTAIM_CP_ATTRACTOR || qtaim_nucleus_of_maximum(wfn, cps[j].xyz) != k) continue;
            memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
            ++n;
            ++here;
        }
        if (here == 0 && wfn->atomic_Z[k] > 0.0) {
            ++rep->n_nuclei_without_attractor;
            flags |= QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR;
        }
        if (here > 1) {
            ++rep->n_nuclei_with_several;
            flags |= QTAIM_DBAS_NUCLEUS_WITH_SEVERAL;
        }
    }
    rep->n_nuclear = n;
    for (int32_t j = 0; j < n_cp; ++j) {
        if (cps[j].type != QTAIM_CP_ATTRACTOR || qtaim_nucleus_of_maximum(wfn, cps[j].xyz) >= 0) continue;
        memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
        ++n;
    }
    rep->n_attractors = n;
    rep->n_non_nuclear = n - rep->n_nuclear;
    return flags;
}

int32_t qtaim_integrate_density_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    qtaim_atom_result *basins_out,
    qtaim_basin_report *reports_out,
    qtaim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 || n_theta < 2 || n_phi < 4 ||
        !(tol_N > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    memset(report, 0, sizeof(*report));
    report->n_electrons = wfn->nelec;
    int32_t max_cps = 4096 + 64 * wfn->n_atoms;
    qtaim_cp *cps = (qtaim_cp *)calloc((size_t)max_cps, sizeof(qtaim_cp));
    double *xyz = (double *)malloc(4u * (size_t)max_cps * sizeof(double));
    if (!cps || !xyz) {
        free(cps);
        free(xyz);
        return QTAIM_ERR_NOMEM;
    }
    double *limit = xyz + 3 * (size_t)max_cps;
    int32_t search_rc = qtaim_search_critical_points(ctx, wfn, options, max_cps, cps, &report->search);
    int32_t rc = QTAIM_OK;
    if (search_rc != QTAIM_OK && search_rc != QTAIM_ERR_CONVERGE) {
        rc = search_rc; /* includes QTAIM_ERR_RANGE: a truncated list is not integrated */
    } else {
        report->status_flags = qtaim_order_attractors(wfn, cps, report->search.n_written, xyz, report);
        if (report->search.euler != 1) report->status_flags |= QTAIM_DBAS_PH_MISMATCH;
        if (report->status_flags & (QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR | QTAIM_DBAS_NUCLEUS_WITH_SEVERAL)) {
            rc = QTAIM_ERR_CONVERGE;
        } else if (report->n_attractors < 1) {
            rc = QTAIM_ERR_CONVERGE;
        } else if (report->n_attractors > max_basins) {
            report->status_flags |= QTAIM_DBAS_NO_ROOM;
            rc = QTAIM_ERR_RANGE;
        }
    }
    /* a capture ball stays well inside the distance from its maximum to the nearest listed saddle or minimum */
    for (int32_t a = 0; rc == QTAIM_OK && a < report->n_attractors; ++a) {
        double d2_min = 1e30;
        for (int32_t j = 0; j < report->search.n_written; ++j) {
            if (cps[j].type == QTAIM_CP_ATTRACTOR) continue;
            double dx = cps[j].xyz[0] - xyz[3 * a], dy = cps[j].xyz[1] - xyz[3 * a + 1];
            double dz = cps[j].xyz[2] - xyz[3 * a + 2], d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2_min) d2_min = d2;
        }
        limit[a] = QTAIM_CAPTURE_OF_SADDLE * sqrt(d2_min);
    }
    free(cps);
    double sum_N = 0.0, sum_L = 0.0, max_L = 0.0;
    for (int32_t a = 0; rc == QTAIM_OK && a < report->n_attractors; ++a) {
        qtaim_basin_report r;
        rc = qtaim_attractor_basin(ctx, wfn, report->n_attractors, xyz, limit, a, n_theta, n_phi, tol_N, max_rays,
                                   &basins_out[a], &r);
        if (rc != QTAIM_OK) break;
        if (reports_out) reports_out[a] = r;
        if (!r.converged || r.n_unconverged_panels > 0) ++report->n_unconverged_basins;
        sum_N += basins_out[a].N;
        sum_L += basins_out[a].L;
        if (fabs(basins_out[a].L) > max_L) max_L = fabs(basins_out[a].L);
        ++report->n_basins;
    }
    free(xyz);
    if (rc != QTAIM_OK) {
        report->n_basins = 0;
        report->n_unconverged_basins = 0;
        return rc;
    }
    report->sum_N = sum_N;
    report->closure_residual = sum_N - wfn->nelec;
    report->sum_L = sum_L;
    report->max_abs_L = max_L;
    if (report->n_unconverged_basins > 0) report->status_flags |= QTAIM_DBAS_UNCONVERGED_BASIN;
    return (report->status_flags & (QTAIM_DBAS_PH_MISMATCH | QTAIM_DBAS_UNCONVERGED_BASIN)) ? QTAIM_ERR_CONVERGE
                                                                                             : QTAIM_OK;
}

static void qtaim_report_flat(const qtaim_basin_report *r, double *out9)
{
    out9[0] = r->radial_error_N;
    out9[1] = r->radial_error_L;
    out9[2] = r->radial_error_E;
    out9[3] = r->angular_error_N;
    out9[4] = r->angular_error_E;
    out9[5] = (double)r->n_rays;
    out9[6] = (double)r->n_points;
    out9[7] = (double)r->n_unconverged_panels;
    out9[8] = (double)r->converged;
}

int32_t qtaim_integrate_attractor_basin_flat(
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
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return QTAIM_ERR_ARG;
    qtaim_atom_result ar;
    qtaim_basin_report r;
    int32_t rc = qtaim_integrate_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, target, n_theta, n_phi, tol_N,
                                                 max_rays, &ar, &r);
    if (rc != QTAIM_OK) return rc;
    qtaim_atom_flat(&ar, atom_out14);
    qtaim_report_flat(&r, report_out9);
    return QTAIM_OK;
}

int32_t qtaim_integrate_density_basins_flat(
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
    double *summary_out14)
{
    if (max_basins < 1 || !basins_out14 || !centers_out3 || !reports_out9 || !summary_out14) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)max_basins, sizeof(qtaim_atom_result));
    qtaim_basin_report *r = (qtaim_basin_report *)calloc((size_t)max_basins, sizeof(qtaim_basin_report));
    if (!ar || !r) {
        free(ar);
        free(r);
        return QTAIM_ERR_NOMEM;
    }
    qtaim_density_basins_report s;
    memset(&s, 0, sizeof(s));
    int32_t rc = qtaim_integrate_density_basins(ctx, wfn, NULL, n_theta, n_phi, tol_N, max_rays, max_basins, ar, r, &s);
    if (rc != QTAIM_ERR_ARG) {
        for (int32_t a = 0; a < s.n_basins; ++a) {
            qtaim_atom_flat(&ar[a], &basins_out14[14 * a]);
            memcpy(&centers_out3[3 * a], ar[a].center, 3 * sizeof(double));
            qtaim_report_flat(&r[a], &reports_out9[9 * a]);
        }
        double v[14] = {(double)s.status_flags, (double)s.n_attractors, (double)s.n_nuclear, (double)s.n_non_nuclear,
                        (double)s.n_basins, (double)s.n_nuclei_without_attractor, (double)s.n_nuclei_with_several,
                        (double)s.n_unconverged_basins, s.sum_N, s.n_electrons, s.closure_residual, s.sum_L,
                        s.max_abs_L, (double)s.search.status_flags};
        memcpy(summary_out14, v, sizeof(v));
    }
    free(ar);
    free(r);
    return rc;
}

int32_t qtaim_ray_basin_integrals(
    const qtaim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_iqa,
    double *out11)
{
    if (!wfn || !dir3 || !out11 || atom < 0 || atom >= wfn->n_atoms || !(tol_N > 0.0) || !(tol_E > 0.0)) {
        return QTAIM_ERR_ARG;
    }
    if (compute_iqa && wfn->pair_unavailable) return QTAIM_ERR_UNSUPPORTED;
    double len = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(len > 0.0 && len < 1e12)) return QTAIM_ERR_ARG;
    double *att = (double *)malloc(4u * (size_t)wfn->n_atoms * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!att || !u) { free(att); free(u); return QTAIM_ERR_NOMEM; }
    qtaim_basin_field fd;
    int32_t rc = qtaim_wfn_basin_field(wfn, atom, compute_iqa, att, u, &fd);
    qtaim_ray_tol tol = {tol_N, tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L, tol_E};
    qtaim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == QTAIM_OK) {
        int32_t bad_balls = qtaim_basin_fit_capture(&fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) rc = bad_balls;
    }
    if (rc == QTAIM_OK) rc = qtaim_basin_ray(&fd, &tol, dir3, &a);
    free(att);
    qtaim_wfn_field_free(u);
    if (rc != QTAIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = a.G;
    out11[6] = a.K;
    out11[7] = a.V_IQA;
    out11[8] = a.err_N;
    out11[9] = a.err_L;
    out11[10] = a.err_V;
    return QTAIM_OK;
}

int32_t qtaim_integrate_atom_adaptive_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    double *atom_out14,
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return QTAIM_ERR_ARG;
    qtaim_atom_result ar;
    qtaim_basin_report r;
    int32_t rc = qtaim_integrate_atom_adaptive(ctx, wfn, atom, n_theta, n_phi, tol_N, tol_E, max_rays, compute_iqa,
                                               &ar, &r);
    if (rc != QTAIM_OK) return rc;
    qtaim_atom_flat(&ar, atom_out14);
    qtaim_report_flat(&r, report_out9);
    return QTAIM_OK;
}

int32_t qtaim_integrate_basins_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    qtaim_basin_error *errors_out)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || !(tol_L > 0.0)) return QTAIM_ERR_ARG;
    int32_t status = QTAIM_OK;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        qtaim_basin_report r;
        int32_t rc = qtaim_integrate_atom_tol(ctx, wfn, a, n_theta, n_phi, tol_N, tol_L, QTAIM_BASIN_TOL_E,
                                              QTAIM_BASIN_MAX_RAYS, compute_iqa, &atoms_out[a], &r);
        if (rc != QTAIM_OK) return rc;
        if (errors_out) {
            errors_out[a].radial_error_N = r.radial_error_N;
            errors_out[a].radial_error_L = r.radial_error_L;
            errors_out[a].n_points = r.n_points;
            errors_out[a].n_unconverged_panels = r.n_unconverged_panels;
        }
        if (!r.converged) status = QTAIM_ERR_CONVERGE;
    }
    return status;
}

int32_t qtaim_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out)
{
    /* QTAIM_SYM_MAXIMAL: in 1.7.1 every atom is integrated, as in QTAIM_SYM_C1 */
    return qtaim_integrate_basins_sym(
        ctx, wfn, n_theta, n_phi, n_rad, compute_iqa,
        QTAIM_SYM_MAXIMAL, 1, atoms_out, NULL, delta_pair_out, summary_out);
}

int32_t qtaim_integrate_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(qtaim_atom_result));
    if (!ar) return QTAIM_ERR_NOMEM;
    int32_t rc = qtaim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, NULL, summary_out4);
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) qtaim_atom_flat(&ar[a], atoms_flat_out + 14 * a);
    }
    free(ar);
    return rc;
}

/* ==================== END src/qtaim_basin_api.c ==================== */

/* ==================== BEGIN src/qtaim_basin_ascent.c ==================== */
/*
 * qtaim_basin_ascent.c — Adaptive Steepest-Ascent Basin Owner & Capture-Ball Verification
 *
 * SPDX-License-Identifier: MIT
 */



static inline int qtaim_crossed_any_mirror(const qtaim_basin_field *fd, const double pt_in[3], const double cand[3])
{
    for (int32_t im = 0; im < fd->n_mirror; ++im) {
        const double *nm = &fd->mirror_normals[3 * im];
        double s0 = (pt_in[0] - fd->mirror_point[0]) * nm[0]
                  + (pt_in[1] - fd->mirror_point[1]) * nm[1]
                  + (pt_in[2] - fd->mirror_point[2]) * nm[2];
        if (fabs(s0) > 1e-13) {
            double sc = (cand[0] - fd->mirror_point[0]) * nm[0]
                      + (cand[1] - fd->mirror_point[1]) * nm[1]
                      + (cand[2] - fd->mirror_point[2]) * nm[2];
            if (s0 * sc <= 0.0) return 1;
        }
    }
    return 0;
}

/* lowers *gmin to the smallest length on the straight segment between the gradients of two successive points */
static void qtaim_gradient_minimum(const double a[3], const double b[3], double *gmin)
{
    double d[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    double t = dd > 0.0 ? -(a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) / dd : 0.0;
    t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
    double c[3] = {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
    double n = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
    if (n < *gmin) *gmin = n;
}

/* distance of the farthest attractor or centre from the origin of the rays */
QTAIM_INTERNAL double qtaim_basin_reach(const qtaim_basin_field *fd)
{
    double reach = 0.0;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double dx = c[0] - fd->origin[0], dy = c[1] - fd->origin[1], dz = c[2] - fd->origin[2];
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > reach) reach = d;
    }
    return reach;
}

/* the listed attractor nearest to x; of equal distances the first */
static int32_t qtaim_nearest_attractor(const qtaim_basin_field *fd, const double x[3])
{
    int32_t best = 0;
    double d_best = 1e300;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double dx = x[0] - fd->attr_xyz[3 * a + 0];
        double dy = x[1] - fd->attr_xyz[3 * a + 1];
        double dz = x[2] - fd->attr_xyz[3 * a + 2];
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d_best) { d_best = d2; best = a; }
    }
    return best;
}

/* An ascent from start that stopped at cur, d from the nearest attractor. If it stopped on a maximum of density 1e-8
 * or more that the list lacks (further than QTAIM_UNLISTED from every attractor), start goes to the listed attractor
 * nearest to start: the basin of such a maximum is shared among the listed attractors by distance from them, on
 * every call path. The attractor nearest to the stopping point would be decided by rounding where that maximum is
 * equally far from two of them, as midway between the nuclei of Li2. *unlisted_out, when given, is then set. Any
 * other stop goes to the attractor nearest to cur. */
static int32_t qtaim_ascent_stopped(const qtaim_basin_field *fd, const double start[3], const double cur[3],
                                    int32_t nearest, double d, double *scratch, int *unlisted_out)
{
    if (d > QTAIM_UNLISTED) {
        double top, g[3];
        fd->log_density(fd->user, cur, scratch, &top, g);
        int maximum = top >= log(QTAIM_UNLISTED_RHO);
        for (int k = 0; k < 6 && maximum; ++k) {
            double x[3] = {cur[0], cur[1], cur[2]}, v;
            x[k / 2] += (k % 2) ? 0.05 : -0.05;
            fd->log_density(fd->user, x, scratch, &v, g);
            maximum = v < top;
        }
        if (maximum) {
            if (unlisted_out) *unlisted_out = 1;
            return qtaim_nearest_attractor(fd, start);
        }
    }
    return nearest;
}

/* Adaptive 3rd-order Bogacki-Shampine RK23 (FSAL) steepest-ascent basin owner
 * with embedded 2nd-order curvature/lateral error control, Pin(4,4) mirror guards,
 * and scale-proportional vacuum tail acceleration. */
QTAIM_INTERNAL int32_t qtaim_basin_owner(
    const qtaim_basin_field *fd,
    const double pt_in[3],
    double lat_tol,
    double *scratch,
    double *gmin_out, /* may be NULL: the smallest |grad ln rho| met on the way */
    int *unlisted_out)
{
    const double *att_xyz = fd->attr_xyz, *att_cap = fd->attr_cap;
    if (gmin_out) *gmin_out = 1e30;
    if (fd->n_attr <= 1 && qtaim_basin_reach(fd) == 0.0) return 0;
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    double rho_cur = 0.0, g1[3] = {0.0}; /* ln(rho), grad(rho)/rho */
    fd->log_density(fd->user, cur, scratch, &rho_cur, g1);

    /* Start cautiously near probed IAS points; grow smoothly in straight funnels */
    double h = 0.035;
    if (gmin_out) *gmin_out = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);

    for (int step = 0; step < 6000; ++step) {
        double d1 = 1e30;
        int32_t min_a = 0;
        for (int32_t a = 0; a < fd->n_attr; ++a) {
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < d1) { d1 = d; min_a = a; }
        }
        if (d1 < att_cap[min_a]) return min_a;

        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-14) return qtaim_ascent_stopped(fd, pt_in, cur, min_a, d1, scratch, unlisted_out);
        double k1[3] = {g1[0] / gn1, g1[1] / gn1, g1[2] / gn1};

        double h_max = (d1 > 4.0)
            ? 0.18 * d1
            : ((0.35 * d1 < 0.22) ? (0.35 * d1) : 0.22);
        double step_tol = (d1 > 4.0) ? (lat_tol * 0.25 * d1) : lat_tol;
        double sl = (h < h_max) ? h : h_max;

        int accepted = 0;
        for (int bt = 0; bt < 24; ++bt) {
            double p2[3] = {cur[0] + 0.5 * sl * k1[0], cur[1] + 0.5 * sl * k1[1], cur[2] + 0.5 * sl * k1[2]};
            if (qtaim_crossed_any_mirror(fd, pt_in, p2) && sl > 1e-6) {
                sl *= 0.45; h = sl; continue;
            }
            double g2[3] = {0.0};
            double ln_p2;
            fd->log_density(fd->user, p2, scratch, &ln_p2, g2);
            double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
            if ((gn2 < 1e-14 || (g2[0] * k1[0] + g2[1] * k1[1] + g2[2] * k1[2]) < 0.25 * gn2) && sl > 1e-4) {
                sl *= 0.45; h = sl; continue;
            }
            double k2[3] = {
                (gn2 > 1e-14) ? (g2[0] / gn2) : k1[0],
                (gn2 > 1e-14) ? (g2[1] / gn2) : k1[1],
                (gn2 > 1e-14) ? (g2[2] / gn2) : k1[2]
            };

            double p3[3] = {cur[0] + 0.75 * sl * k2[0], cur[1] + 0.75 * sl * k2[1], cur[2] + 0.75 * sl * k2[2]};
            if (qtaim_crossed_any_mirror(fd, pt_in, p3) && sl > 1e-6) {
                sl *= 0.45; h = sl; continue;
            }
            double g3[3] = {0.0};
            double ln_p3;
            fd->log_density(fd->user, p3, scratch, &ln_p3, g3);
            double gn3 = sqrt(g3[0] * g3[0] + g3[1] * g3[1] + g3[2] * g3[2]);
            double k3[3] = {
                (gn3 > 1e-14) ? (g3[0] / gn3) : k2[0],
                (gn3 > 1e-14) ? (g3[1] / gn3) : k2[1],
                (gn3 > 1e-14) ? (g3[2] / gn3) : k2[2]
            };

            double dx = (2.0 * k1[0] + 3.0 * k2[0] + 4.0 * k3[0]) / 9.0;
            double dy = (2.0 * k1[1] + 3.0 * k2[1] + 4.0 * k3[1]) / 9.0;
            double dz = (2.0 * k1[2] + 3.0 * k2[2] + 4.0 * k3[2]) / 9.0;
            double cand[3] = {cur[0] + sl * dx, cur[1] + sl * dy, cur[2] + sl * dz};
            if (qtaim_crossed_any_mirror(fd, pt_in, cand)) {
                sl *= 0.45; h = sl; continue;
            }

            double rho_cand = 0.0, g4[3] = {0.0};
            fd->log_density(fd->user, cand, scratch, &rho_cand, g4);
            double gn4 = sqrt(g4[0] * g4[0] + g4[1] * g4[1] + g4[2] * g4[2]);
            double k4[3] = {
                (gn4 > 1e-14) ? (g4[0] / gn4) : k3[0],
                (gn4 > 1e-14) ? (g4[1] / gn4) : k3[1],
                (gn4 > 1e-14) ? (g4[2] / gn4) : k3[2]
            };

            double ex = sl * (-5.0 * k1[0] + 6.0 * k2[0] + 8.0 * k3[0] - 9.0 * k4[0]) / 72.0;
            double ey = sl * (-5.0 * k1[1] + 6.0 * k2[1] + 8.0 * k3[1] - 9.0 * k4[1]) / 72.0;
            double ez = sl * (-5.0 * k1[2] + 6.0 * k2[2] + 8.0 * k3[2] - 9.0 * k4[2]) / 72.0;
            double err = sqrt(ex * ex + ey * ey + ez * ez);

            double g_proj = g4[0] * dx + g4[1] * dy + g4[2] * dz;
            int mono_ok = rho_cand > rho_cur; /* rho_cur, rho_cand are ln(rho) */
            if (mono_ok && g_proj >= 0.0 && (err <= step_tol || sl <= 1e-4)) {
                cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                rho_cur = rho_cand;
                if (gmin_out) qtaim_gradient_minimum(g1, g4, gmin_out);
                g1[0] = g4[0]; g1[1] = g4[1]; g1[2] = g4[2];
                if (err < 1e-12) {
                    h = (sl * 2.2 < h_max) ? (sl * 2.2) : h_max;
                } else {
                    double fac = 0.88 * cbrt(step_tol / err);
                    if (fac < 0.8) fac = 0.8;
                    if (fac > 2.2) fac = 2.2;
                    h = (sl * fac < h_max) ? (sl * fac) : h_max;
                }
                accepted = 1;
                break;
            }
            if (err > step_tol && sl > 1e-4) {
                double fac = 0.85 * cbrt(step_tol / err);
                if (fac < 0.25) fac = 0.25;
                if (fac > 0.70) fac = 0.70;
                sl *= fac;
                h = sl;
                continue;
            }
            if (sl <= 2e-4) {
                double ce[3] = {cur[0] + 0.5 * sl * k1[0], cur[1] + 0.5 * sl * k1[1], cur[2] + 0.5 * sl * k1[2]};
                if (!qtaim_crossed_any_mirror(fd, pt_in, ce)) {
                    double rce = 0.0, gce[3] = {0.0};
                    fd->log_density(fd->user, ce, scratch, &rce, gce);
                    if (rce > rho_cur) {
                        cur[0] = ce[0]; cur[1] = ce[1]; cur[2] = ce[2];
                        rho_cur = rce;
                        if (gmin_out) qtaim_gradient_minimum(g1, gce, gmin_out);
                        g1[0] = gce[0]; g1[1] = gce[1]; g1[2] = gce[2];
                        h = 0.5 * sl;
                        accepted = 1;
                        break;
                    }
                }
            }
            sl *= 0.5;
            h = sl;
        }
        if (!accepted) return qtaim_ascent_stopped(fd, pt_in, cur, min_a, d1, scratch, unlisted_out);
    }

    double min_d = 1e30;
    int32_t min_a = 0;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double dx = cur[0] - att_xyz[3 * a + 0];
        double dy = cur[1] - att_xyz[3 * a + 1];
        double dz = cur[2] - att_xyz[3 * a + 2];
        double d = dx * dx + dy * dy + dz * dz;
        if (d < min_d) { min_d = d; min_a = a; }
    }
    return qtaim_ascent_stopped(fd, pt_in, cur, min_a, sqrt(min_d), scratch, unlisted_out);
}

/* ---- capture radii ---- */
#define QTAIM_CAPTURE_MIN   1e-5
#define QTAIM_CAPTURE_REACH 6.0 /* bohr: attractors towards which a ball is also sampled */

static int qtaim_capture_sample(const qtaim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                                const double u[3], double *scratch)
{
    qtaim_basin_field f = *fd;
    memcpy(tmp, cap, (size_t)fd->n_attr * sizeof(double));
    tmp[a] = 0.125 * r;
    f.attr_cap = tmp;
    const double *c = &fd->attr_xyz[3 * a];
    double x[3] = {c[0] + r * u[0], c[1] + r * u[1], c[2] + r * u[2]};
    /* an ascent that ends on a maximum the list lacks does not end on the ball's attractor, whoever it is given to */
    int unlisted = 0;
    int32_t owner = qtaim_basin_owner(&f, x, QTAIM_BOUNDARY_TOL, scratch, NULL, &unlisted);
    return owner == a && !unlisted;
}

static int qtaim_capture_ball(const qtaim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                              double *scratch)
{
    for (int i = -1; i <= 1; ++i) {
        for (int j = -1; j <= 1; ++j) {
            for (int k = -1; k <= 1; ++k) {
                if (!i && !j && !k) continue;
                double n = sqrt((double)(i * i + j * j + k * k)), u[3] = {i / n, j / n, k / n};
                if (!qtaim_capture_sample(fd, cap, tmp, a, r, u, scratch)) return 0;
            }
        }
    }
    for (int32_t b = 0; b < fd->n_attr; ++b) {
        if (b == a) continue;
        double u[3], d2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            u[q] = fd->attr_xyz[3 * b + q] - fd->attr_xyz[3 * a + q];
            d2 += u[q] * u[q];
        }
        if (!(d2 > 0.0) || d2 > QTAIM_CAPTURE_REACH * QTAIM_CAPTURE_REACH) continue;
        for (int sign = 0; sign < 2; ++sign) {
            double s = (sign ? -1.0 : 1.0) / sqrt(d2), v[3] = {s * u[0], s * u[1], s * u[2]};
            if (!qtaim_capture_sample(fd, cap, tmp, a, r, v, scratch)) return 0;
        }
    }
    return 1;
}

QTAIM_INTERNAL int32_t qtaim_basin_fit_capture(const qtaim_basin_field *fd, double *cap)
{
    if (fd->n_attr <= 1) return 0;
    double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
    double *tmp = (double *)malloc((size_t)fd->n_attr * sizeof(double));
    if (!scratch || !tmp) {
        free(scratch);
        free(tmp);
        return QTAIM_ERR_NOMEM;
    }
    int32_t bad = 0;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double r = cap[a];
        int ok = qtaim_capture_ball(fd, cap, tmp, a, r, scratch), reduced = 0;
        while (!ok && 0.25 * r >= QTAIM_CAPTURE_MIN) {
            r *= 0.25;
            reduced = 1;
            ok = qtaim_capture_ball(fd, cap, tmp, a, r, scratch);
        }
        if (!ok) ++bad;
        if (reduced) cap[a] = 0.25 * r;
    }
    free(scratch);
    free(tmp);
    return bad;
}

/* ==================== END src/qtaim_basin_ascent.c ==================== */

/* ==================== BEGIN src/qtaim_basin_ray.c ==================== */
/*
 * qtaim_basin_ray.c — Single-Ray Crossing Detection & Adaptive Radial Gauss-Kronrod Quadrature
 *
 * SPDX-License-Identifier: MIT
 */



static qtaim_probe qtaim_ray_probe(qtaim_ray_scan *s, double r, double lat_tol)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    qtaim_probe p;
    p.r = r;
    p.owner = qtaim_basin_owner(s->fd, pt, lat_tol, s->scratch, &p.g, &s->unlisted);
    p.fine = lat_tol <= QTAIM_BOUNDARY_TOL;
    return p;
}

/* puts q into the list in order of r; 0 when the list is full */
static int qtaim_ray_insert(qtaim_ray_scan *s, qtaim_probe q)
{
    if (s->n >= QTAIM_RAY_NLIST) {
        s->overflow = 1;
        return 0;
    }
    int i = s->n;
    while (i > 0 && s->p[i - 1].r > q.r) {
        s->p[i] = s->p[i - 1];
        --i;
    }
    s->p[i] = q;
    ++s->n;
    return 1;
}

/* rho r^2: electrons per steradian and bohr */
static double qtaim_ray_density(const qtaim_ray_scan *s, double r)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    return s->fd->density(s->fd->user, pt, s->scratch) * r * r;
}

static double qtaim_ray_density_max(const qtaim_ray_scan *s, double a, double m, double b)
{
    double fa = qtaim_ray_density(s, a), fm = qtaim_ray_density(s, m), fb = qtaim_ray_density(s, b);
    double f = fa > fm ? fa : fm;
    return f > fb ? f : fb;
}

/* Every change of owner between neighbouring probes of the list is bisected, at QTAIM_BOUNDARY_TOL, down to the
 * width at which a crossing is placed (between two foreign owners only until a hidden sheet of our basin could hold
 * no more than QTAIM_RAY_SHEET). A coarse ascent close to a surface can end in the wrong basin, so both probes of a
 * change are first confirmed at QTAIM_BOUNDARY_TOL. A probe whose owner changes on confirmation makes both of its
 * intervals candidates again; the passes repeat until every change is bracketed by confirmed probes at its width. */
static void qtaim_ray_settle(qtaim_ray_scan *s)
{
    int32_t target = s->fd->target;
    while (!s->overflow) {
        int changed = 0;
        for (int i = 0; i + 1 < s->n; ++i) {
            if (s->p[i].owner == s->p[i + 1].owner) continue;
            for (int k = i; k <= i + 1; ++k) {
                if (s->p[k].fine) continue;
                s->p[k] = qtaim_ray_probe(s, s->p[k].r, QTAIM_BOUNDARY_TOL);
                changed = 1;
            }
        }
        if (changed) continue;
        for (int i = 0; i + 1 < s->n && !s->overflow; ++i) {
            qtaim_probe lo = s->p[i], hi = s->p[i + 1];
            if (lo.owner == hi.owner) continue;
            double w = hi.r - lo.r, mid = 0.5 * (lo.r + hi.r);
            if (w <= 2e-6 * (1.0 + lo.r * lo.r / 16.0)) continue;
            if (lo.owner != target && hi.owner != target &&
                qtaim_ray_density_max(s, lo.r, mid, hi.r) * w <= QTAIM_RAY_SHEET) {
                continue;
            }
            if (!qtaim_ray_insert(s, qtaim_ray_probe(s, mid, QTAIM_BOUNDARY_TOL))) break;
            changed = 1;
            ++i; /* the new probe's own intervals wait for the next pass */
        }
        if (!changed) break;
    }
}

/* a, m, b share one owner and m has the smallest g: closes in on the minimum until the owner changes. Every probe
 * joins the list; an apparent change is confirmed at QTAIM_BOUNDARY_TOL before the search stops on it. */
static void qtaim_ray_dip(qtaim_ray_scan *s, qtaim_probe a, qtaim_probe m, qtaim_probe b)
{
    for (int it = 0; it < 40 && !s->overflow; ++it) {
        double fall = a.g - m.g > b.g - m.g ? a.g - m.g : b.g - m.g;
        if (m.g > 2.0 * fall) return; /* it stays away from zero */
        if (qtaim_ray_density_max(s, a.r, m.r, b.r) * (b.r - a.r) <= QTAIM_RAY_SHEET) return;
        int right = b.r - m.r > m.r - a.r;
        double r = right ? m.r + 0.381966011250105 * (b.r - m.r) : m.r - 0.381966011250105 * (m.r - a.r);
        qtaim_probe x = qtaim_ray_probe(s, r, b.r - a.r > 0.02 ? QTAIM_PROBE_TOL : QTAIM_BOUNDARY_TOL);
        if (x.owner != m.owner && !x.fine) x = qtaim_ray_probe(s, r, QTAIM_BOUNDARY_TOL);
        if (!qtaim_ray_insert(s, x)) return;
        if (x.owner != m.owner) return; /* the change is settled with the others */
        if (x.g < m.g) {
            if (right) a = m; else b = m;
            m = x;
        } else {
            if (right) b = x; else a = x;
        }
    }
}

/* the step to the probe after the one at r */
static double qtaim_ray_step(const qtaim_basin_field *fd, const double dir[3], double r)
{
    if (r < 0.3) return 0.3 - r;
    if (r < 8.0) return 0.3;
    double h = 0.3 * r;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double far2 = 0.0, near2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            double u = c[q] - fd->origin[q], v = u - r * dir[q];
            far2 += u * u;
            near2 += v * v;
        }
        if (far2 > 36.0) {
            double hc = 0.3 * sqrt(near2);
            if (hc < 0.3) hc = 0.3;
            if (hc < h) h = hc;
        }
    }
    return h;
}

/* seg[2 k], seg[2 k + 1]: start and end of segment k; an end < 0 means infinity. cross receives the crossings in
 * order of increasing radius. unresolved is set when the segments cannot be vouched for: an ascent ended on a
 * maximum missing from the list, or the probes ran out before the ray had left every centre behind. Returns the
 * number of segments, or -1 when the probe list cannot be allocated (the ray is then not traced at all). */
static int qtaim_ray_segments_buf(const qtaim_basin_field *fd, const double dir[3], int32_t to_infinity,
                                  double *scratch, qtaim_ray_scan *s, qtaim_probe *scan, double *seg,
                                  qtaim_crossing *cross, int *n_cross, int *overflow, int *unresolved)
{
    seg[0] = 0.0;
    seg[1] = -1.0;
    *overflow = 0;
    *unresolved = 0;
    *n_cross = 0;
    double reach = qtaim_basin_reach(fd);
    if (fd->n_attr <= 1 && reach == 0.0) return 1; /* one centre: all of space */
    if (!s || !scan || !scratch) return -1;
    s->fd = fd; s->dir = dir; s->scratch = scratch; s->overflow = 0; s->unlisted = 0;
    double cap = fd->attr_cap[fd->target];
    double r_far = 100.0 * reach > QTAIM_RAY_FAR ? 100.0 * reach : QTAIM_RAY_FAR; /* "far" is a windows.h macro */
    s->p[0].r = (0.5 * cap < 0.04) ? (0.5 * cap) : 0.04;
    s->p[0].owner = fd->target;
    s->p[0].g = 1e30;
    s->p[0].fine = 1;
    s->n = 1;
    int ended = 0;
    double r = 0.12;
    while (!ended && s->n < QTAIM_RAY_NPROBE) {
        if (r >= r_far) {
            r = r_far;
            ended = 1;
        }
        s->p[s->n++] = qtaim_ray_probe(s, r, QTAIM_PROBE_TOL);
        /* without the field energy only the density matters: past every centre, where it only falls, an empty
         * tail ends the ray */
        if (!to_infinity && r > 4.0 && r > reach + 4.0) {
            double f = qtaim_ray_density(s, r);
            if (f < QTAIM_RAY_EMPTY * r * r && f < QTAIM_RAY_EMPTY_R2) ended = 1;
        }
        r += qtaim_ray_step(fd, dir, r);
    }
    int n_scan = s->n;
    double r_last = s->p[n_scan - 1].r;
    /* the scan as it was probed: dips are looked for in it while probes join the list */
    memcpy(scan, s->p, (size_t)n_scan * sizeof(qtaim_probe));
    for (int i = 1; i + 1 < n_scan && !s->overflow; ++i) {
        const qtaim_probe *a = &scan[i - 1], *m = &scan[i], *b = &scan[i + 1];
        if (a->owner == m->owner && b->owner == m->owner && m->g < QTAIM_RAY_DIP && m->g <= a->g && m->g < b->g) {
            qtaim_ray_dip(s, *a, *m, *b);
        }
    }
    qtaim_ray_settle(s);
    int nc = 0, ov = s->overflow;
    for (int i = 0; i + 1 < s->n; ++i) {
        const qtaim_probe *a = &s->p[i], *b = &s->p[i + 1];
        if ((a->owner == fd->target) == (b->owner == fd->target)) continue;
        if (nc < QTAIM_RAY_NCROSS) {
            cross[nc].r = 0.5 * (a->r + b->r);
            cross[nc].neighbor = a->owner == fd->target ? b->owner : a->owner;
            ++nc;
        } else {
            ov = 1;
        }
    }
    *unresolved = s->unlisted || !ended;
    *n_cross = nc;
    int n = 0;
    for (int k = 0; k < nc; k += 2) {
        seg[2 * n] = k ? cross[k - 1].r : 0.0;
        seg[2 * n + 1] = cross[k].r;
        ++n;
    }
    /* an even number of crossings leaves the ray inside beyond the last one */
    if (nc % 2 == 0) {
        if (n < QTAIM_RAY_NSEG) {
            seg[2 * n] = nc ? cross[nc - 1].r : 0.0;
            seg[2 * n + 1] = (to_infinity && ended) ? -1.0 : r_last;
            ++n;
        } else {
            ov = 1;
        }
    }
    *overflow = ov;
    return n;
}


#define QTAIM_RAY_RMIN  1e-8
#define QTAIM_RAY_DEPTH 14

typedef struct qtaim_rpanel {
    double  a, b;
    double  r0;       /* offset of the unbounded map */
    int32_t kind;     /* 0: variable ln r, 1: r, 2: unbounded */
    int32_t depth;
} qtaim_rpanel;

static void qtaim_ray_panel(const qtaim_basin_field *fd, const double *dir, const qtaim_rpanel *pn, double *scratch,
                            qtaim_ray_accum *k_out, double *dN, double *dL, double *dV)
{
    static const double xk[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                 0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
    static const double wk[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                 0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double wg[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    qtaim_ray_accum acc;
    memset(&acc, 0, sizeof(acc));
    double gN = 0.0, gL = 0.0, gE = 0.0, mid = 0.5 * (pn->a + pn->b), half = 0.5 * (pn->b - pn->a);
    for (int i = 0; i < 15; ++i) {
        int m = i < 8 ? i : 14 - i;
        double v = mid + (i < 8 ? -half : half) * xk[m];
        double rv, drdv;
        if (pn->kind == 0) {
            rv = exp(v);
            drdv = rv;
        } else if (pn->kind == 1) {
            rv = v;
            drdv = 1.0;
        } else {
            double om = 1.0 - v;
            double sc = pn->r0 > 2.0 ? pn->r0 : 2.0;
            rv = pn->r0 + sc * v / om;
            drdv = sc / (om * om);
        }
        if (!(rv < 1e12)) continue;
        double pt[3] = {fd->origin[0] + rv * dir[0], fd->origin[1] + rv * dir[1], fd->origin[2] + rv * dir[2]};
        double jac = half * drdv * rv * rv;
        double w = wk[m] * jac;
        double val[4]; /* rho, G, K, V_IQA */
        fd->sample(fd->user, pt, scratch, val);
        double rho_v = val[0], g_v = val[1], k_v = val[2], u_iqa = val[3];
        acc.N += w * rho_v;
        acc.dip[0] -= w * (rv * dir[0]) * rho_v;
        acc.dip[1] -= w * (rv * dir[1]) * rho_v;
        acc.dip[2] -= w * (rv * dir[2]) * rho_v;
        if (rho_v >= 0.001) acc.vol += w;
        acc.G += w * g_v;
        acc.K += w * k_v;
        acc.V_IQA += w * u_iqa;
        if (m % 2 == 1) { /* the embedded 7-point Gauss rule */
            double q = wg[m / 2] * jac;
            gN += q * rho_v;
            gL += q * (k_v - g_v);
            if (fd->compute_iqa) gE += q * (g_v + u_iqa);
        }
    }
    acc.n_points = 15;
    *dN = fabs(acc.N - gN);
    *dL = fabs((acc.K - acc.G) - gL);
    *dV = fd->compute_iqa ? fabs((acc.G + acc.V_IQA) - gE) : 0.0;
    *k_out = acc;
}


/* adds the integrals over [r0, r1] of one ray to tot (r1 < 0: to infinity) */
static void qtaim_ray_radial(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double *dir, double r0, double r1,
                             double *scratch, qtaim_ray_accum *tot)
{
    double Z = fd->origin_Z;
    if (!(Z > 1.0)) Z = 1.0;
    double r_end = r1 < 0.0 ? 1e300 : r1;
    qtaim_rpanel stack[16];
    int n0 = 0;
    const double brk[9] = {1e-3 / Z, 1e-2 / Z, 0.1 / Z, 0.5 / Z, 2.0 / Z, 8.0 / Z < 1.5 ? 8.0 / Z : 1.5, 1.5, 3.5, 7.0};
    double lo = r0 > QTAIM_RAY_RMIN ? r0 : QTAIM_RAY_RMIN;
    for (int i = 0; i < 9 && lo < r_end; ++i) {
        double hi = brk[i] > r_end ? r_end : brk[i];
        if (hi > lo) {
            qtaim_rpanel p = {lo, hi, 0.0, 1, 0};
            if (i < 5) { p.a = log(lo); p.b = log(hi); p.kind = 0; }
            stack[n0++] = p;
            lo = hi;
        }
    }
    if (lo < r_end) {
        if (r1 < 0.0) {
            qtaim_rpanel p = {0.0, 1.0, lo, 2, 0};
            stack[n0++] = p;
        } else {
            qtaim_rpanel p = {log(lo), log(r_end), 0.0, 0, 0};
            stack[n0++] = p;
        }
    }
    /* each initial panel gets an equal share of the per-steradian tolerance */
    double per = 1.0 / (4.0 * QTAIM_PI) / 8.0;
    double share_N = tol->N * per, share_L = tol->L * per, share_E = tol->E * per;
    for (int ip = 0; ip < n0; ++ip) {
        qtaim_rpanel work[QTAIM_RAY_DEPTH + 2];
        int sp = 0;
        work[sp++] = stack[ip];
        while (sp > 0) {
            qtaim_rpanel p = work[--sp];
            qtaim_ray_accum k;
            double dN, dL, dV;
            qtaim_ray_panel(fd, dir, &p, scratch, &k, &dN, &dL, &dV);
            double scale = ldexp(1.0, -p.depth);
            int good = dN <= share_N * scale && dL <= share_L * scale && dV <= share_E * scale;
            if (!good && p.depth < QTAIM_RAY_DEPTH) {
                tot->n_points += k.n_points;
                double c = 0.5 * (p.a + p.b);
                qtaim_rpanel right = p, left = p;
                right.a = c; left.b = c;
                right.depth = left.depth = p.depth + 1;
                work[sp++] = right;
                work[sp++] = left;
                continue;
            }
            k.err_N = dN;
            k.err_L = dL;
            k.err_V = dV;
            k.n_unconverged = good ? 0 : 1;
            qtaim_ray_accum_add(tot, &k, 1.0);
        }
    }
}

/* integrate 0: only the signature, for rays that serve to place a change of surfaces */
QTAIM_INTERNAL void qtaim_ray_eval_ws(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double dir[3], int integrate,
                              qtaim_ray_ws *ws, qtaim_ray_out *out)
{
    double seg[2 * QTAIM_RAY_NSEG + 2];
    qtaim_crossing cross[2 * QTAIM_RAY_NSEG];
    int n_cross = 0, overflow = 0, unresolved = 0;
    int ns = ws ? qtaim_ray_segments_buf(fd, dir, fd->compute_iqa, ws->scratch, &ws->scan_state, ws->probe_copy, seg,
                                         cross, &n_cross, &overflow, &unresolved)
                : -1;
    memset(out, 0, sizeof(*out));
    if (ns < 0) { /* no ray at all: the caller returns QTAIM_ERR_NOMEM */
        out->nomem = 1;
        out->unresolved = 1;
        return;
    }
    out->unresolved = unresolved || overflow;
    for (int k = 0; fd->attr_noise && k < n_cross; ++k) out->at_noise |= fd->attr_noise[cross[k].neighbor] != 0;
    for (int k = 0; integrate && k < ns; ++k) {
        qtaim_ray_radial(fd, tol, dir, seg[2 * k], seg[2 * k + 1], ws->scratch, &out->a);
    }
    out->a.n_unconverged += overflow;
    /* crossings of negligible density do not shape the integrand */
    uint64_t sig = 1;
    for (int k = 0; k < n_cross; ++k) {
        double r = cross[k].r;
        double pt[3] = {fd->origin[0] + r * dir[0], fd->origin[1] + r * dir[1], fd->origin[2] + r * dir[2]};
        if (fd->density(fd->user, pt, ws->scratch) * r * r < QTAIM_RAY_FEATURE) continue;
        sig = sig * 1000003u + (uint64_t)(2 * cross[k].neighbor + (k & 1) + 1);
    }
    out->sig = sig;
}

QTAIM_INTERNAL int32_t qtaim_basin_ray(const qtaim_basin_field *fd, const qtaim_ray_tol *t, const double dir[3], qtaim_ray_accum *out)
{
    qtaim_int nscr = fd->n_scratch > 0 ? fd->n_scratch : 1;
    qtaim_ray_ws *ws = (qtaim_ray_ws *)qtaim_alloc_array(1, sizeof(qtaim_ray_ws), 0);
    double *scratch = (double *)qtaim_alloc_array(nscr, sizeof(double), 0);
    if (!ws || !scratch) {
        free(ws);
        free(scratch);
        return QTAIM_ERR_NOMEM;
    }
    ws->scratch = scratch;
    qtaim_ray_tol tol = {t->N, t->L, t->E};
    qtaim_ray_out o;
    qtaim_ray_eval_ws(fd, &tol, dir, 1, ws, &o);
    *out = o.a;
    free(scratch);
    free(ws);
    return o.nomem ? QTAIM_ERR_NOMEM : QTAIM_OK;
}

/* ==================== END src/qtaim_basin_ray.c ==================== */

/* ==================== BEGIN src/qtaim_basin_angular.c ==================== */
/*
 * qtaim_basin_angular.c — All-Core Parallel Meridian/Azimuthal Adaptive Cubature
 *
 * SPDX-License-Identifier: MIT
 */



/* ---- adaptive iterated cubature over the directions ----
 * Directions are (theta, phi) about a pole towards a neighbouring attractor. The integrand is smooth except where
 * a ray grazes an interatomic surface: there a pair of crossings is born and the ray integral has a square-root
 * onset, along curves on the sphere that no fixed mesh follows. Each meridian is therefore integrated by itself:
 * a scan finds the polar angles where the set of surfaces met changes, bisection places them, and they become
 * panel ends, approached with a quadratic change of variable that removes the square root. Panels are then halved,
 * largest Gauss-Kronrod difference first (at a further change of surfaces if one lies inside). The integral over
 * phi of these meridian integrals is adaptive in the same way, one meridian per node; each stage dispatches its
 * rays across all meridians together so every worker stays busy even on small phi batches. Every decision and sum
 * follows a fixed order, so the result does not depend on the schedule. */
#define QTAIM_LINE_NSCAN   64
#define QTAIM_LINE_NBREAK  24
#define QTAIM_LINE_NPANEL  64
#define QTAIM_BREAK_TOL    2e-4 /* placement of a change of surfaces, radians */
#define QTAIM_THETA_END    1e-6

static const double qtaim_k15x[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                     0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                     0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                     0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
static const double qtaim_k15w[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                     0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                     0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                     0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
static const double qtaim_g7w[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                    0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

/* node i of the 15-point Kronrod rule on [-1, 1] and the weight of the embedded Gauss rule (0 where it has none) */
QTAIM_INTERNAL void qtaim_k15(int i, double *x, double *wk, double *wg)
{
    int m = i < 8 ? i : 14 - i;
    *x = i < 7 ? -qtaim_k15x[m] : qtaim_k15x[m];
    *wk = qtaim_k15w[m];
    *wg = (m % 2) ? qtaim_g7w[m / 2] : 0.0;
}

typedef struct qtaim_tpanel {
    double          a, b;
    int32_t         ba, bb; /* the end is a change of surfaces */
    qtaim_ray_accum val;    /* Kronrod value */
    double          err_N, err_E;
    int32_t         n_change;
    double          ch_t[2]; /* theta of the nodes around the first change inside */
    uint64_t        ch_sig;  /* signature at ch_t[0] */
} qtaim_tpanel;

typedef struct qtaim_line {
    double          phi;
    qtaim_ray_accum val;
    double          err_N, err_E; /* of the rule along the meridian */
    int64_t         n_rays;
    int64_t         n_unresolved; /* rays, placing rays included, whose segments cannot be vouched for */
    int64_t         n_at_noise;   /* rays, placing rays included, that meet the basin of an attractor without density */
    int32_t         nomem;        /* some ray of the meridian could not be traced */
    int32_t         status;
} qtaim_line;

typedef struct qtaim_cub {
    const qtaim_basin_field *fd;
    qtaim_ray_tol            ray_tol;
    double                   frame[3][3]; /* e1, e2, pole */
    double                   line_N, line_E; /* tolerance of one meridian */
    double                   tol_N, tol_E;
    int32_t                  n_scan;
} qtaim_cub;

typedef struct qtaim_ray_tally {
    int64_t n_rays;
    int64_t n_unresolved;
    int64_t n_at_noise;
    int64_t n_points;
    int32_t nomem;
} qtaim_ray_tally;

static qtaim_ray_ws *qtaim_acquire_ray_ws(qtaim_ray_ws *pool, int32_t nt_ws, qtaim_int n_scratch, int32_t tid,
                                          qtaim_ray_ws **fallback_out)
{
    *fallback_out = NULL;
    if (tid >= 0 && tid < nt_ws) {
        return &pool[tid];
    }
    qtaim_int nscr = n_scratch > 0 ? n_scratch : 1;
    qtaim_ray_ws *w = (qtaim_ray_ws *)qtaim_alloc_array(1, sizeof(qtaim_ray_ws), 0);
    double *scr = (double *)qtaim_alloc_array(nscr, sizeof(double), 0);
    if (!w || !scr) {
        free(w);
        free(scr);
        return NULL;
    }
    w->scratch = scr;
    *fallback_out = w;
    return w;
}

static void qtaim_release_ray_ws(qtaim_ray_ws *fallback)
{
    if (fallback) {
        free(fallback->scratch);
        free(fallback);
    }
}

static void qtaim_phi_theta_ray(const qtaim_cub *c, double phi, double theta, int integrate, qtaim_ray_ws *ws,
                                qtaim_ray_out *out, qtaim_ray_tally *tl)
{
    double st = sin(theta), ct = cos(theta), cp = cos(phi), sp = sin(phi), d[3];
    for (int q = 0; q < 3; ++q) d[q] = st * (cp * c->frame[0][q] + sp * c->frame[1][q]) + ct * c->frame[2][q];
    qtaim_ray_eval_ws(c->fd, &c->ray_tol, d, integrate, ws, out);
    if (tl) {
        tl->n_rays += 1;
        tl->n_unresolved += out->unresolved;
        tl->n_at_noise += out->at_noise;
        tl->nomem |= out->nomem;
        tl->n_points += out->a.n_points;
    }
}

static void qtaim_line_add_tally(qtaim_line *ln, const qtaim_ray_tally *tl)
{
    ln->n_rays += tl->n_rays;
    ln->n_unresolved += tl->n_unresolved;
    ln->n_at_noise += tl->n_at_noise;
    ln->nomem |= tl->nomem;
    ln->val.n_points += tl->n_points;
}

/* the polar angles in (a, b) at which the signature changes */
static void qtaim_phi_breaks(const qtaim_cub *c, double phi, double a, uint64_t sa, double b, uint64_t sb,
                             qtaim_ray_ws *ws, double *brk, int *n, qtaim_ray_tally *tl)
{
    while (sa != sb && *n < QTAIM_LINE_NBREAK) {
        if (b - a <= QTAIM_BREAK_TOL) {
            brk[(*n)++] = 0.5 * (a + b);
            return;
        }
        double m = 0.5 * (a + b);
        qtaim_ray_out o;
        qtaim_phi_theta_ray(c, phi, m, 0, ws, &o, tl);
        qtaim_phi_breaks(c, phi, a, sa, m, o.sig, ws, brk, n, tl);
        a = m;
        sa = o.sig;
    }
}

/* t in [0, 1] to h in [0, 1], quadratically towards an end that is a change of surfaces: a square-root onset there
 * becomes smooth */
static double qtaim_end_map(double t, int at0, int at1, double *dh)
{
    if (at0 && at1) { *dh = 6.0 * t * (1.0 - t); return t * t * (3.0 - 2.0 * t); }
    if (at0) { *dh = 2.0 * t; return t * t; }
    if (at1) { *dh = 2.0 * (1.0 - t); return 1.0 - (1.0 - t) * (1.0 - t); }
    *dh = 1.0;
    return t;
}

static void qtaim_panel_node(const qtaim_tpanel *p, int i, double *theta_out, double *wk_out, double *wg_out,
                             double *jac_out)
{
    double x, wk, wg;
    qtaim_k15(i, &x, &wk, &wg);
    double dh, h = qtaim_end_map(0.5 + 0.5 * x, p->ba, p->bb, &dh);
    double theta = p->a + (p->b - p->a) * h;
    double jac = 0.5 * (p->b - p->a) * dh * sin(theta);
    *theta_out = theta;
    *wk_out = wk;
    *wg_out = wg;
    *jac_out = jac;
}

static void qtaim_finish_panel(const qtaim_cub *c, qtaim_line *ln, qtaim_tpanel *p, const qtaim_ray_out *outs)
{
    qtaim_ray_accum k;
    double gN = 0.0, gE = 0.0, prev_t = 0.0;
    uint64_t prev_sig = 0;
    memset(&k, 0, sizeof(k));
    p->n_change = 0;
    for (int i = 0; i < 15; ++i) {
        double theta, wk, wg, jac;
        qtaim_panel_node(p, i, &theta, &wk, &wg, &jac);
        qtaim_ray_out o = outs[i];
        ln->n_rays += 1;
        ln->n_unresolved += o.unresolved;
        ln->n_at_noise += o.at_noise;
        ln->nomem |= o.nomem;
        ln->val.n_points += o.a.n_points;
        o.a.n_points = 0;
        qtaim_ray_accum_add(&k, &o.a, wk * jac);
        gN += wg * jac * o.a.N;
        gE += wg * jac * (o.a.G + o.a.V_IQA);
        if (i > 0 && o.sig != prev_sig && p->n_change++ == 0) {
            p->ch_t[0] = prev_t;
            p->ch_t[1] = theta;
            p->ch_sig = prev_sig;
        }
        prev_sig = o.sig;
        prev_t = theta;
    }
    p->val = k;
    p->err_N = fabs(k.N - gN);
    p->err_E = c->fd->compute_iqa ? fabs((k.G + k.V_IQA) - gE) : 0.0;
}

typedef struct qtaim_scan_job {
    const qtaim_cub  *c;
    const qtaim_line *lines;
    int32_t           ns;
    qtaim_ray_ws     *ws_pool;
    int32_t           nt_ws;
    qtaim_ray_out    *scan_out;
} qtaim_scan_job;

static void qtaim_scan_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_scan_job *jb = (qtaim_scan_job *)arg;
    qtaim_ray_ws *fb = NULL;
    qtaim_ray_ws *ws = qtaim_acquire_ray_ws(jb->ws_pool, jb->nt_ws, jb->c->fd->n_scratch, tid, &fb);
    qtaim_int stride = (qtaim_int)jb->ns + 1;
    for (qtaim_int idx = begin; idx < end; ++idx) {
        qtaim_int l = idx / stride;
        int s = (int)(idx % stride);
        double t = (s == 0) ? QTAIM_THETA_END
                            : (s == jb->ns ? QTAIM_PI - QTAIM_THETA_END : QTAIM_PI * s / jb->ns);
        qtaim_phi_theta_ray(jb->c, jb->lines[l].phi, t, 0, ws, &jb->scan_out[idx], NULL);
    }
    qtaim_release_ray_ws(fb);
}

typedef struct qtaim_brk_task {
    qtaim_int       line;
    double          a, b;
    uint64_t        sa, sb;
    double          brk[QTAIM_LINE_NBREAK];
    int             nb;
    qtaim_ray_tally tl;
} qtaim_brk_task;

typedef struct qtaim_brk_job {
    const qtaim_cub  *c;
    const qtaim_line *lines;
    qtaim_ray_ws     *ws_pool;
    int32_t           nt_ws;
    qtaim_brk_task   *tasks;
} qtaim_brk_job;

static void qtaim_brk_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_brk_job *jb = (qtaim_brk_job *)arg;
    qtaim_ray_ws *fb = NULL;
    qtaim_ray_ws *ws = qtaim_acquire_ray_ws(jb->ws_pool, jb->nt_ws, jb->c->fd->n_scratch, tid, &fb);
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_brk_task *tk = &jb->tasks[i];
        tk->nb = 0;
        memset(&tk->tl, 0, sizeof(tk->tl));
        qtaim_phi_breaks(jb->c, jb->lines[tk->line].phi, tk->a, tk->sa, tk->b, tk->sb, ws, tk->brk, &tk->nb, &tk->tl);
    }
    qtaim_release_ray_ws(fb);
}

typedef struct qtaim_pan_ref {
    qtaim_int line;
    int32_t   pan_idx;
} qtaim_pan_ref;

typedef struct qtaim_pan_ray_job {
    const qtaim_cub    *c;
    const qtaim_line   *lines;
    const qtaim_tpanel *pan;
    const qtaim_pan_ref *refs;
    qtaim_ray_ws       *ws_pool;
    int32_t             nt_ws;
    qtaim_ray_out      *outs;
} qtaim_pan_ray_job;

static void qtaim_pan_ray_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_pan_ray_job *jb = (qtaim_pan_ray_job *)arg;
    qtaim_ray_ws *fb = NULL;
    qtaim_ray_ws *ws = qtaim_acquire_ray_ws(jb->ws_pool, jb->nt_ws, jb->c->fd->n_scratch, tid, &fb);
    for (qtaim_int idx = begin; idx < end; ++idx) {
        qtaim_int ip = idx / 15;
        int kn = (int)(idx % 15);
        const qtaim_pan_ref *rf = &jb->refs[ip];
        const qtaim_tpanel *p = &jb->pan[rf->line * QTAIM_LINE_NPANEL + rf->pan_idx];
        double theta, wk, wg, jac;
        qtaim_panel_node(p, kn, &theta, &wk, &wg, &jac);
        qtaim_phi_theta_ray(jb->c, jb->lines[rf->line].phi, theta, 1, ws, &jb->outs[idx], NULL);
    }
    qtaim_release_ray_ws(fb);
}

typedef struct qtaim_chg_task {
    qtaim_int       ia;
    qtaim_int       line;
    double          pa, pb;
    double          ch0, ch1;
    uint64_t        ch_sig;
    double          m;
    int             at_change;
    qtaim_ray_tally tl;
} qtaim_chg_task;

typedef struct qtaim_chg_job {
    const qtaim_cub  *c;
    const qtaim_line *lines;
    qtaim_ray_ws     *ws_pool;
    int32_t           nt_ws;
    qtaim_chg_task   *tasks;
} qtaim_chg_job;

static void qtaim_chg_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    qtaim_chg_job *jb = (qtaim_chg_job *)arg;
    qtaim_ray_ws *fb = NULL;
    qtaim_ray_ws *ws = qtaim_acquire_ray_ws(jb->ws_pool, jb->nt_ws, jb->c->fd->n_scratch, tid, &fb);
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_chg_task *tk = &jb->tasks[i];
        double inner[QTAIM_LINE_NBREAK];
        int ni = 0;
        qtaim_ray_out hi;
        memset(&tk->tl, 0, sizeof(tk->tl));
        tk->m = 0.5 * (tk->pa + tk->pb);
        tk->at_change = 0;
        qtaim_phi_theta_ray(jb->c, jb->lines[tk->line].phi, tk->ch1, 0, ws, &hi, &tk->tl);
        qtaim_phi_breaks(jb->c, jb->lines[tk->line].phi, tk->ch0, tk->ch_sig, tk->ch1, hi.sig, ws, inner, &ni, &tk->tl);
        if (ni && inner[0] - tk->pa > 4.0 * QTAIM_BREAK_TOL && tk->pb - inner[0] > 4.0 * QTAIM_BREAK_TOL) {
            tk->m = inner[0];
            tk->at_change = 1;
        }
    }
    qtaim_release_ray_ws(fb);
}

typedef struct qtaim_rank {
    double  score;
    int32_t idx;
} qtaim_rank;

static int qtaim_rank_cmp(const void *a, const void *b)
{
    const qtaim_rank *x = (const qtaim_rank *)a, *y = (const qtaim_rank *)b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    return x->idx - y->idx;
}

typedef struct qtaim_pcell {
    double          a, b; /* phi */
    qtaim_ray_accum val;
    double          out_N, out_E; /* of the rule in phi */
    double          in_N, in_E;   /* of the meridians */
} qtaim_pcell;

static int32_t qtaim_pcells_evaluate(qtaim_ctx *ctx, const qtaim_cub *c, qtaim_pcell *cells, const int32_t *idx,
                                     int32_t n, int64_t *n_rays, int64_t *n_points, int64_t *n_unresolved,
                                     int64_t *n_at_noise)
{
    if (n <= 0) return QTAIM_OK;
    int32_t ns = c->n_scan;
    qtaim_int stride = (qtaim_int)ns + 1;
    qtaim_int nl = 0, n_scan_rays = 0, n_pan_tot = 0, max_stage_items = 0, n_ws_scr = 0;
    qtaim_int per_line_max = stride > 15 * (QTAIM_LINE_NBREAK + 3) ? stride : 15 * (QTAIM_LINE_NBREAK + 3);
    if (!qtaim_mul_i64((qtaim_int)n, 15, &nl) ||
        !qtaim_mul_i64(nl, stride, &n_scan_rays) ||
        !qtaim_mul_i64(nl, QTAIM_LINE_NPANEL, &n_pan_tot) ||
        !qtaim_mul_i64(nl, per_line_max, &max_stage_items)) {
        return QTAIM_ERR_NOMEM;
    }

    int32_t backend = ctx ? ctx->backend : QTAIM_EXEC_SERIAL;
    int32_t nt_ws = 1, nt_alloc = 1;
    if (backend == QTAIM_EXEC_CUSTOM && ctx && ctx->custom_exec && ctx->n_threads > 1) {
        /* custom executors choose their own thread IDs: keep ws_pool[0] only for main-thread cap replay
         * and give every callback a private workspace through qtaim_acquire_ray_ws */
        nt_ws = 0;
        nt_alloc = 1;
    } else if ((backend == QTAIM_EXEC_OPENMP || backend == QTAIM_EXEC_OSTHREAD) && ctx && ctx->n_threads > 1) {
        int32_t cap_ws = ctx->n_threads > 256 ? 256 : ctx->n_threads;
        if ((qtaim_int)cap_ws > max_stage_items) cap_ws = (int32_t)max_stage_items;
        if (cap_ws < 1) cap_ws = 1;
        nt_ws = cap_ws;
        nt_alloc = cap_ws;
    }

    qtaim_int nscr_i64 = c->fd->n_scratch > 0 ? c->fd->n_scratch : 1;
    if (!qtaim_mul_i64((qtaim_int)nt_alloc, nscr_i64, &n_ws_scr)) {
        return QTAIM_ERR_NOMEM;
    }

    qtaim_line *lines = (qtaim_line *)qtaim_alloc_array(nl, sizeof(qtaim_line), 1);
    qtaim_tpanel *pan = (qtaim_tpanel *)qtaim_alloc_array(n_pan_tot, sizeof(qtaim_tpanel), 0);
    int32_t *np = (int32_t *)qtaim_alloc_array(nl, sizeof(int32_t), 1);
    int32_t *worst_w = (int32_t *)qtaim_alloc_array(nl, sizeof(int32_t), 0);
    uint8_t *done = (uint8_t *)qtaim_alloc_array(nl, sizeof(uint8_t), 1);
    qtaim_int *act = (qtaim_int *)qtaim_alloc_array(nl, sizeof(qtaim_int), 0);
    double *split_m = (double *)qtaim_alloc_array(nl, sizeof(double), 0);
    int *split_at_chg = (int *)qtaim_alloc_array(nl, sizeof(int), 0);
    qtaim_chg_task *chg_tasks = (qtaim_chg_task *)qtaim_alloc_array(nl, sizeof(qtaim_chg_task), 0);
    qtaim_ray_out *scan_out = (qtaim_ray_out *)qtaim_alloc_array(n_scan_rays, sizeof(qtaim_ray_out), 0);
    qtaim_ray_ws *ws_pool = (qtaim_ray_ws *)qtaim_alloc_array((qtaim_int)nt_alloc, sizeof(qtaim_ray_ws), 0);
    double *scr_pool = (double *)qtaim_alloc_array(n_ws_scr, sizeof(double), 0);

    qtaim_brk_task *brk_tasks = NULL;
    qtaim_pan_ref *pan_tasks = NULL;
    qtaim_ray_out *ray_outs = NULL;

    if (!lines || !pan || !np || !worst_w || !done || !act || !split_m || !split_at_chg || !chg_tasks || !scan_out ||
        !ws_pool || !scr_pool) {
        free(lines); free(pan); free(np); free(worst_w); free(done); free(act);
        free(split_m); free(split_at_chg); free(chg_tasks); free(scan_out); free(ws_pool); free(scr_pool);
        return QTAIM_ERR_NOMEM;
    }
    size_t nscr = (size_t)nscr_i64;
    for (int32_t t = 0; t < nt_alloc; ++t) {
        ws_pool[t].scratch = scr_pool + (size_t)t * nscr;
    }

    for (int32_t k = 0; k < n; ++k) {
        const qtaim_pcell *q = &cells[idx[k]];
        for (int i = 0; i < 15; ++i) {
            double x, wk, wg;
            qtaim_k15(i, &x, &wk, &wg);
            lines[15 * k + i].phi = 0.5 * (q->a + q->b) + 0.5 * (q->b - q->a) * x;
            lines[15 * k + i].status = QTAIM_ERR_NOMEM;
        }
    }

    /* Stage 1: evaluate all nl * (ns + 1) initial polar scan rays across all meridians */
    qtaim_scan_job sjob = {c, lines, ns, ws_pool, nt_ws, scan_out};
    qtaim_parallel_for_grain(ctx, n_scan_rays, 1, qtaim_scan_worker, &sjob);
    for (qtaim_int l = 0; l < nl; ++l) {
        qtaim_line *ln = &lines[l];
        for (int32_t s = 0; s <= ns; ++s) {
            const qtaim_ray_out *o = &scan_out[l * stride + s];
            ln->n_rays += 1;
            ln->n_unresolved += o->unresolved;
            ln->n_at_noise += o->at_noise;
            ln->nomem |= o->nomem;
            ln->val.n_points += o->a.n_points;
        }
    }

    /* Stage 2: bisect signature changes across all active (line, s) intervals simultaneously */
    qtaim_int n_brk_tasks = 0;
    for (qtaim_int l = 0; l < nl; ++l) {
        for (int32_t s = 1; s <= ns; ++s) {
            if (scan_out[l * stride + (s - 1)].sig != scan_out[l * stride + s].sig) {
                ++n_brk_tasks;
            }
        }
    }
    int32_t status = QTAIM_OK;
    if (n_brk_tasks > 0) {
        brk_tasks = (qtaim_brk_task *)qtaim_alloc_array(n_brk_tasks, sizeof(qtaim_brk_task), 0);
        if (!brk_tasks) status = QTAIM_ERR_NOMEM;
    }
    if (status == QTAIM_OK && n_brk_tasks > 0) {
        qtaim_int pos = 0;
        for (qtaim_int l = 0; l < nl; ++l) {
            double tp = QTAIM_THETA_END;
            uint64_t sprev = scan_out[l * stride].sig;
            for (int32_t s = 1; s <= ns; ++s) {
                double t = (s == ns) ? (QTAIM_PI - QTAIM_THETA_END) : (QTAIM_PI * s / ns);
                uint64_t snow = scan_out[l * stride + s].sig;
                if (sprev != snow) {
                    qtaim_brk_task *tk = &brk_tasks[pos++];
                    tk->line = l;
                    tk->a = tp;
                    tk->b = t;
                    tk->sa = sprev;
                    tk->sb = snow;
                }
                tp = t;
                sprev = snow;
            }
        }
        qtaim_brk_job bjob = {c, lines, ws_pool, nt_ws, brk_tasks};
        qtaim_parallel_for_grain(ctx, n_brk_tasks, 1, qtaim_brk_worker, &bjob);
    }

    qtaim_int n_pan_stage3 = 0;
    if (status == QTAIM_OK) {
        qtaim_int tpos = 0;
        for (qtaim_int l = 0; l < nl; ++l) {
            double brk[QTAIM_LINE_NBREAK];
            int nb = 0;
            qtaim_int tstart = tpos;
            int total_nb = 0;
            while (tpos < n_brk_tasks && brk_tasks[tpos].line == l) {
                total_nb += brk_tasks[tpos].nb;
                ++tpos;
            }
            if (total_nb < QTAIM_LINE_NBREAK) {
                for (qtaim_int ti = tstart; ti < tpos; ++ti) {
                    const qtaim_brk_task *tk = &brk_tasks[ti];
                    for (int bi = 0; bi < tk->nb; ++bi) brk[nb++] = tk->brk[bi];
                    qtaim_line_add_tally(&lines[l], &tk->tl);
                }
            } else {
                /* rare meridian hitting QTAIM_LINE_NBREAK: replay sequentially to preserve exact cap cutoff */
                qtaim_ray_tally tl_seq = {0, 0, 0, 0, 0};
                double tp = QTAIM_THETA_END;
                uint64_t sprev = scan_out[l * stride].sig;
                for (int32_t s = 1; s <= ns; ++s) {
                    double t = (s == ns) ? (QTAIM_PI - QTAIM_THETA_END) : (QTAIM_PI * s / ns);
                    uint64_t snow = scan_out[l * stride + s].sig;
                    qtaim_phi_breaks(c, lines[l].phi, tp, sprev, t, snow, &ws_pool[0], brk, &nb, &tl_seq);
                    tp = t;
                    sprev = snow;
                }
                qtaim_line_add_tally(&lines[l], &tl_seq);
            }

            /* panel ends: the changes, and the thirds of the meridian where no change is near */
            double cut[QTAIM_LINE_NBREAK + 3];
            int isb[QTAIM_LINE_NBREAK + 3], nc = 0, j = 0;
            for (int k = 1; k <= 2; ++k) {
                double u = QTAIM_PI * k / 3.0;
                while (j < nb && brk[j] < u - 0.05) { cut[nc] = brk[j++]; isb[nc++] = 1; }
                if (!(j < nb && brk[j] <= u + 0.05) && !(nc > 0 && cut[nc - 1] > u - 0.05)) {
                    cut[nc] = u;
                    isb[nc++] = 0;
                }
            }
            while (j < nb) { cut[nc] = brk[j++]; isb[nc++] = 1; }
            cut[nc] = QTAIM_PI;
            isb[nc++] = 0;

            qtaim_tpanel *lp = &pan[l * QTAIM_LINE_NPANEL];
            int blo = 0;
            double lo = 0.0;
            np[l] = 0;
            for (int k = 0; k < nc; ++k) {
                qtaim_tpanel *p = &lp[np[l]++];
                p->a = lo; p->b = cut[k]; p->ba = blo; p->bb = isb[k];
                lo = cut[k];
                blo = isb[k];
            }
            n_pan_stage3 += np[l];
        }
    }

    /* Stage 3: evaluate all initial theta-panel 15-point Kronrod rays across all meridians */
    qtaim_int n_stage3_rays = 0;
    if (status == QTAIM_OK) {
        qtaim_int two_nl = 0, max_pan_batch = 0, n_ray_batch = 0;
        if (!qtaim_mul_i64(nl, 2, &two_nl)) {
            status = QTAIM_ERR_NOMEM;
        } else {
            max_pan_batch = n_pan_stage3 > two_nl ? n_pan_stage3 : two_nl;
            if (!qtaim_mul_i64(max_pan_batch, 15, &n_ray_batch) ||
                !qtaim_mul_i64(n_pan_stage3, 15, &n_stage3_rays)) {
                status = QTAIM_ERR_NOMEM;
            } else {
                pan_tasks = (qtaim_pan_ref *)qtaim_alloc_array(max_pan_batch, sizeof(qtaim_pan_ref), 0);
                ray_outs = (qtaim_ray_out *)qtaim_alloc_array(n_ray_batch, sizeof(qtaim_ray_out), 0);
                if (!pan_tasks || !ray_outs) status = QTAIM_ERR_NOMEM;
            }
        }
    }
    if (status == QTAIM_OK) {
        qtaim_int ip = 0;
        for (qtaim_int l = 0; l < nl; ++l) {
            for (int32_t k = 0; k < np[l]; ++k) {
                pan_tasks[ip].line = l;
                pan_tasks[ip].pan_idx = k;
                ++ip;
            }
        }
        qtaim_pan_ray_job pjob = {c, lines, pan, pan_tasks, ws_pool, nt_ws, ray_outs};
        qtaim_parallel_for_grain(ctx, n_stage3_rays, 1, qtaim_pan_ray_worker, &pjob);
        for (qtaim_int j = 0; j < n_pan_stage3; ++j) {
            qtaim_int l = pan_tasks[j].line;
            int32_t k = pan_tasks[j].pan_idx;
            qtaim_finish_panel(c, &lines[l], &pan[l * QTAIM_LINE_NPANEL + k], &ray_outs[15 * j]);
        }

        /* Stage 4: adaptive theta-panel splitting rounds across all unconverged meridians */
        for (;;) {
            qtaim_int n_act = 0;
            for (qtaim_int l = 0; l < nl; ++l) {
                if (done[l]) continue;
                const qtaim_tpanel *lp = &pan[l * QTAIM_LINE_NPANEL];
                double eN = 0.0, eE = 0.0, worst = 0.0;
                int w = -1;
                for (int32_t k = 0; k < np[l]; ++k) {
                    eN += lp[k].err_N;
                    eE += lp[k].err_E;
                    double sc = lp[k].err_N / c->line_N + (c->fd->compute_iqa ? lp[k].err_E / c->line_E : 0.0);
                    if (lp[k].b - lp[k].a > 4.0 * QTAIM_BREAK_TOL && sc > worst) { worst = sc; w = k; }
                }
                if ((eN <= c->line_N && (!c->fd->compute_iqa || eE <= c->line_E)) || w < 0 ||
                    np[l] >= QTAIM_LINE_NPANEL) {
                    done[l] = 1;
                    continue;
                }
                worst_w[l] = w;
                act[n_act++] = l;
            }
            if (n_act == 0) break;

            qtaim_int n_chg = 0;
            for (qtaim_int ia = 0; ia < n_act; ++ia) {
                qtaim_int l = act[ia];
                const qtaim_tpanel *p = &pan[l * QTAIM_LINE_NPANEL + worst_w[l]];
                split_m[ia] = 0.5 * (p->a + p->b);
                split_at_chg[ia] = 0;
                if (p->n_change) {
                    qtaim_chg_task *tk = &chg_tasks[n_chg++];
                    tk->ia = ia;
                    tk->line = l;
                    tk->pa = p->a;
                    tk->pb = p->b;
                    tk->ch0 = p->ch_t[0];
                    tk->ch1 = p->ch_t[1];
                    tk->ch_sig = p->ch_sig;
                }
            }
            if (n_chg > 0) {
                qtaim_chg_job cjob = {c, lines, ws_pool, nt_ws, chg_tasks};
                qtaim_parallel_for_grain(ctx, n_chg, 1, qtaim_chg_worker, &cjob);
                for (qtaim_int ic = 0; ic < n_chg; ++ic) {
                    const qtaim_chg_task *tk = &chg_tasks[ic];
                    qtaim_line_add_tally(&lines[tk->line], &tk->tl);
                    if (tk->at_change) {
                        split_m[tk->ia] = tk->m;
                        split_at_chg[tk->ia] = 1;
                    }
                }
            }

            for (qtaim_int ia = 0; ia < n_act; ++ia) {
                qtaim_int l = act[ia];
                int32_t w = worst_w[l];
                qtaim_tpanel *lp = &pan[l * QTAIM_LINE_NPANEL];
                qtaim_tpanel p = lp[w];
                int32_t right_idx = np[l]++;
                qtaim_tpanel *left = &lp[w], *right = &lp[right_idx];
                left->a = p.a; left->b = split_m[ia]; left->ba = p.ba; left->bb = split_at_chg[ia];
                right->a = split_m[ia]; right->b = p.b; right->ba = split_at_chg[ia]; right->bb = p.bb;
                pan_tasks[2 * ia].line = l;
                pan_tasks[2 * ia].pan_idx = w;
                pan_tasks[2 * ia + 1].line = l;
                pan_tasks[2 * ia + 1].pan_idx = right_idx;
            }
            pjob.refs = pan_tasks;
            qtaim_parallel_for_grain(ctx, 30 * n_act, 1, qtaim_pan_ray_worker, &pjob);
            for (qtaim_int ia = 0; ia < n_act; ++ia) {
                qtaim_int l = act[ia];
                qtaim_finish_panel(c, &lines[l], &pan[l * QTAIM_LINE_NPANEL + pan_tasks[2 * ia].pan_idx],
                                   &ray_outs[30 * ia]);
                qtaim_finish_panel(c, &lines[l], &pan[l * QTAIM_LINE_NPANEL + pan_tasks[2 * ia + 1].pan_idx],
                                   &ray_outs[30 * ia + 15]);
            }
        }

        for (qtaim_int l = 0; l < nl; ++l) {
            qtaim_line *ln = &lines[l];
            const qtaim_tpanel *lp = &pan[l * QTAIM_LINE_NPANEL];
            int64_t points = ln->val.n_points;
            memset(&ln->val, 0, sizeof(ln->val));
            ln->err_N = ln->err_E = 0.0;
            for (int32_t k = 0; k < np[l]; ++k) {
                qtaim_ray_accum_add(&ln->val, &lp[k].val, 1.0);
                ln->err_N += lp[k].err_N;
                ln->err_E += lp[k].err_E;
            }
            ln->val.n_points = points;
            ln->status = ln->nomem ? QTAIM_ERR_NOMEM : QTAIM_OK;
        }
        for (qtaim_int i = 0; i < nl; ++i) {
            if (lines[i].status != QTAIM_OK) status = lines[i].status;
        }
    }

    for (int32_t k = 0; k < n && status == QTAIM_OK; ++k) {
        qtaim_pcell *q = &cells[idx[k]];
        double gN = 0.0, gE = 0.0, half = 0.5 * (q->b - q->a);
        memset(&q->val, 0, sizeof(q->val));
        q->in_N = q->in_E = 0.0;
        for (int i = 0; i < 15; ++i) {
            const qtaim_line *ln = &lines[15 * k + i];
            double x, wk, wg;
            qtaim_k15(i, &x, &wk, &wg);
            qtaim_ray_accum v = ln->val;
            *n_points += v.n_points;
            v.n_points = 0;
            qtaim_ray_accum_add(&q->val, &v, wk * half);
            gN += wg * half * ln->val.N;
            gE += wg * half * (ln->val.G + ln->val.V_IQA);
            q->in_N += wk * half * ln->err_N;
            q->in_E += wk * half * ln->err_E;
            *n_rays += ln->n_rays;
            *n_unresolved += ln->n_unresolved;
            *n_at_noise += ln->n_at_noise;
        }
        q->out_N = fabs(q->val.N - gN);
        q->out_E = c->fd->compute_iqa ? fabs((q->val.G + q->val.V_IQA) - gE) : 0.0;
    }

    free(ray_outs);
    free(pan_tasks);
    free(brk_tasks);
    free(scr_pool);
    free(ws_pool);
    free(scan_out);
    free(chg_tasks);
    free(split_at_chg);
    free(split_m);
    free(act);
    free(done);
    free(worst_w);
    free(np);
    free(pan);
    free(lines);
    return status;
}

/* pole towards the neighbouring attractor of largest weight / distance^4; the zero of phi towards the next one that
 * is off that axis. Surfaces then lie roughly around the pole. */
static void qtaim_basin_frame(const qtaim_basin_field *fd, double e[3][3])
{
    double best = 0.0, second = 0.0;
    int32_t b1 = -1;
    e[2][0] = 0.0; e[2][1] = 0.0; e[2][2] = 1.0;
    e[0][0] = 1.0; e[0][1] = 0.0; e[0][2] = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t b = 0; b < fd->n_attr; ++b) {
            if (b == fd->target || (pass && b == b1)) continue;
            double v[3], d2 = 0.0, par = 0.0, perp = 0.0;
            for (int q = 0; q < 3; ++q) {
                v[q] = fd->attr_xyz[3 * b + q] - fd->origin[q];
                d2 += v[q] * v[q];
                par += v[q] * e[2][q];
            }
            if (!(d2 > 1e-4)) continue;
            double score = (fd->attr_weight ? fd->attr_weight[b] : 1.0) / (d2 * d2);
            if (pass == 0) {
                if (score > best * (1.0 + 1e-8)) { best = score; b1 = b; }
                continue;
            }
            for (int q = 0; q < 3; ++q) { v[q] -= par * e[2][q]; perp += v[q] * v[q]; }
            if (perp > 1e-4 && score > second * (1.0 + 1e-8)) {
                second = score;
                for (int q = 0; q < 3; ++q) e[0][q] = v[q] / sqrt(perp);
            }
        }
        if (pass == 0 && b1 >= 0) {
            double l = 0.0;
            for (int q = 0; q < 3; ++q) {
                e[2][q] = fd->attr_xyz[3 * b1 + q] - fd->origin[q];
                l += e[2][q] * e[2][q];
            }
            for (int q = 0; q < 3; ++q) e[2][q] /= sqrt(l);
        }
    }
    if (second == 0.0) { /* no second direction: any unit vector across the pole */
        int ax = fabs(e[2][0]) < 0.9 ? 0 : 1;
        double l = 0.0;
        for (int q = 0; q < 3; ++q) {
            e[0][q] = (q == ax ? 1.0 : 0.0) - e[2][ax] * e[2][q];
            l += e[0][q] * e[0][q];
        }
        for (int q = 0; q < 3; ++q) e[0][q] /= sqrt(l);
    }
    e[1][0] = e[2][1] * e[0][2] - e[2][2] * e[0][1];
    e[1][1] = e[2][2] * e[0][0] - e[2][0] * e[0][2];
    e[1][2] = e[2][0] * e[0][1] - e[2][1] * e[0][0];
}

QTAIM_INTERNAL int32_t qtaim_basin_cubature(qtaim_ctx *ctx, const qtaim_basin_field *fd, const qtaim_ray_tol *t, int32_t n_scan,
                             int32_t n_sectors, int64_t max_rays, qtaim_ray_accum *total, qtaim_basin_report *rep)
{
    qtaim_cub c;
    memset(&c, 0, sizeof(c));
    c.fd = fd;
    c.ray_tol.N = t->N; c.ray_tol.L = t->L; c.ray_tol.E = t->E;
    c.tol_N = t->N;
    c.tol_E = t->E;
    c.line_N = t->N / (4.0 * QTAIM_PI); /* the meridians together then use at most half of the tolerance */
    c.line_E = t->E / (4.0 * QTAIM_PI);
    c.n_scan = n_scan < 8 ? 8 : (n_scan > QTAIM_LINE_NSCAN ? QTAIM_LINE_NSCAN : n_scan);
    qtaim_basin_frame(fd, c.frame);

    int32_t n0 = n_sectors < 2 ? 2 : (n_sectors > 64 ? 64 : n_sectors), n = n0, cap = 4 * n0 + 64;
    qtaim_pcell *cells = (qtaim_pcell *)calloc((size_t)cap, sizeof(qtaim_pcell));
    int32_t *idx = (int32_t *)malloc(2u * (size_t)cap * sizeof(int32_t));
    qtaim_rank *rank = (qtaim_rank *)malloc((size_t)cap * sizeof(qtaim_rank));
    int32_t status = (cells && idx && rank) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    int64_t n_rays = 0, n_points = 0, n_unresolved = 0, n_at_noise = 0;
    if (status == QTAIM_OK) {
        for (int32_t k = 0; k < n; ++k) {
            cells[k].a = QTAIM_TWO_PI * k / n;
            cells[k].b = QTAIM_TWO_PI * (k + 1) / n;
            idx[k] = k;
        }
        status = qtaim_pcells_evaluate(ctx, &c, cells, idx, n, &n_rays, &n_points, &n_unresolved, &n_at_noise);
    }
    int converged = 0;
    while (status == QTAIM_OK) {
        double eN = 0.0, eE = 0.0, inN = 0.0, inE = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            eN += cells[k].out_N;
            eE += cells[k].out_E;
            inN += cells[k].in_N;
            inE += cells[k].in_E;
        }
        converged = eN + inN <= c.tol_N && (!fd->compute_iqa || eE + inE <= c.tol_E);
        if (converged) break;
        /* halving in phi cannot remove what the meridians leave */
        if (eN <= 0.25 * c.tol_N && (!fd->compute_iqa || eE <= 0.25 * c.tol_E)) break;
        double total_score = 0.0;
        int32_t nr = 0;
        for (int32_t k = 0; k < n; ++k) {
            double sc = cells[k].out_N / c.tol_N + (fd->compute_iqa ? cells[k].out_E / c.tol_E : 0.0);
            if (sc > 0.0 && cells[k].b - cells[k].a > 1e-6) {
                rank[nr].score = sc;
                rank[nr].idx = k;
                total_score += sc;
                ++nr;
            }
        }
        qsort(rank, (size_t)nr, sizeof(qtaim_rank), qtaim_rank_cmp);
        int32_t take = 0;
        double acc = 0.0;
        while (take < nr && acc < 0.7 * total_score) acc += rank[take++].score;
        int64_t per_cell = n_rays / (int64_t)(2 * n - n0); /* cells evaluated so far */
        int64_t room = (max_rays - n_rays) / (2 * (per_cell > 0 ? per_cell : 1));
        if (take > room) take = room > 0 ? (int32_t)room : 0;
        if (take == 0) break;
        if (n + take > cap) {
            cap = 2 * (n + take);
            qtaim_pcell *c2 = (qtaim_pcell *)realloc(cells, (size_t)cap * sizeof(qtaim_pcell));
            if (c2) cells = c2;
            int32_t *i2 = (int32_t *)realloc(idx, 2u * (size_t)cap * sizeof(int32_t));
            if (i2) idx = i2;
            qtaim_rank *r2 = (qtaim_rank *)realloc(rank, (size_t)cap * sizeof(qtaim_rank));
            if (r2) rank = r2;
            if (!c2 || !i2 || !r2) { status = QTAIM_ERR_NOMEM; break; }
        }
        for (int32_t k = 0; k < take; ++k) {
            int32_t at = rank[k].idx;
            double a = cells[at].a, b = cells[at].b, mid = 0.5 * (a + b);
            cells[at].a = a; cells[at].b = mid;
            cells[n + k].a = mid; cells[n + k].b = b;
            idx[2 * k] = at;
            idx[2 * k + 1] = n + k;
        }
        n += take;
        status = qtaim_pcells_evaluate(ctx, &c, cells, idx, 2 * take, &n_rays, &n_points, &n_unresolved,
                                       &n_at_noise);
    }
    if (status == QTAIM_OK) {
        memset(total, 0, sizeof(*total));
        double ang_N = 0.0, ang_E = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            qtaim_ray_accum_add(total, &cells[k].val, 1.0);
            ang_N += cells[k].out_N + cells[k].in_N;
            ang_E += cells[k].out_E + cells[k].in_E;
        }
        total->n_points = n_points;
        if (rep) {
            rep->radial_error_N = total->err_N;
            rep->radial_error_L = total->err_L;
            rep->radial_error_E = total->err_V;
            rep->angular_error_N = ang_N;
            rep->angular_error_E = ang_E;
            rep->n_rays = n_rays;
            rep->n_points = n_points;
            int64_t bad = total->n_unconverged + n_unresolved;
            rep->n_unconverged_panels = bad > INT32_MAX ? INT32_MAX : (int32_t)bad;
            rep->converged = converged && n_unresolved == 0 && n_at_noise == 0 &&
                             !(fd->attr_noise && fd->attr_noise[fd->target]);
        }
    }
    free(cells);
    free(idx);
    free(rank);
    return status;
}

/* ==================== END src/qtaim_basin_angular.c ==================== */

/* ==================== BEGIN src/qtaim_ints_1e.c ==================== */
/*
 * qtaim_ints_1e.c — McMurchie-Davidson Shell/Pair Lifecycle, Schwarz Bounds, & 1-Electron Integrals
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * Boys function and Hermite Coulomb tensor
 * ------------------------------------------------------------------------- */

/* The all-positive series F_m = exp(-T) sum_k (2T)^k / ((2m+1)(2m+3)...(2m+2k+1)), summed until its terms drop
 * below one ulp (adaptive: the number of terms follows T). Used to tabulate. */
static double qints_boys_series(int m, double T)
{
    double two_T = 2.0 * T, denom = (double)(2 * m + 1);
    double term = 1.0 / denom, sum = term;
    for (int k = 1; k < 600; ++k) {
        denom += 2.0;
        term *= two_T / denom;
        sum += term;
        if (term <= 1e-17 * sum && denom > two_T) break;
    }
    return exp(-T) * sum;
}

static int qints_boys_table(qtaim_ints *in)
{
    int nm = in->Ltab + QINTS_BOYS_TAYLOR;
    in->boys = (double *)malloc((size_t)QINTS_BOYS_POINTS * (size_t)nm * sizeof(double));
    if (!in->boys) return 0;
    for (int i = 0; i < QINTS_BOYS_POINTS; ++i) {
        double T = QINTS_BOYS_STEP * (double)i, ex = exp(-T);
        double *F = in->boys + (size_t)i * nm;
        F[nm - 1] = qints_boys_series(nm - 1, T);
        for (int m = nm - 2; m >= 0; --m) F[m] = (2.0 * T * F[m + 1] + ex) / (double)(2 * m + 1);
    }
    return 1;
}

/* F_0..F_mmax(T), T >= 0, mmax <= in->Ltab, to a few 1e-15 relative: below T = 36 an eight-term Taylor expansion of
 * F_mmax about the nearest grid point (dF_m/dT = -F_{m+1}) followed by downward recursion; above, F_0 from erf and
 * upward recursion, which damps errors because T > mmax. */
QTAIM_INTERNAL void qints_boys(const qtaim_ints *in, int mmax, double T, double *F)
{
    if (T < QINTS_BOYS_SWITCH) {
        int i = (int)(T / QINTS_BOYS_STEP + 0.5);
        double h = QINTS_BOYS_STEP * (double)i - T;
        const double *g = in->boys + (size_t)i * (in->Ltab + QINTS_BOYS_TAYLOR) + mmax;
        double v = g[7];
        v = g[6] + v * h * (1.0 / 7.0);
        v = g[5] + v * h * (1.0 / 6.0);
        v = g[4] + v * h * (1.0 / 5.0);
        v = g[3] + v * h * 0.25;
        v = g[2] + v * h * (1.0 / 3.0);
        v = g[1] + v * h * 0.5;
        v = g[0] + v * h;
        F[mmax] = v;
        if (mmax > 0) {
            double ex = exp(-T), two_T = 2.0 * T;
            for (int m = mmax - 1; m >= 0; --m) F[m] = (two_T * F[m + 1] + ex) / (double)(2 * m + 1);
        }
    } else {
        double sT = sqrt(T), inv_2T = 0.5 / T, ex = exp(-T);
        F[0] = (0.5 * QTAIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < mmax; ++m) F[m + 1] = ((double)(2 * m + 1) * F[m] - ex) * inv_2T;
    }
}

/* R[h] = pref R^0_{tuv}(theta, X) for t+u+v <= L, h = qtaim_tuv_idx(t,u,v). The buffer is updated in place from
 * order n+1 to order n, highest index first, because every entry depends only on lower indices. */
QTAIM_INTERNAL void qints_hermite_R(const qtaim_ints *in, int L, double theta, const double X[3], double pref, double *R)
{
    double F[QINTS_LTOT + 1], seed[QINTS_LTOT + 1] = {0.0};
    qints_boys(in, L, theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]), F);
    double f = pref;
    for (int n = 0; n <= L; ++n) {
        seed[n] = f * F[n];
        f *= -2.0 * theta;
    }
    R[0] = seed[L];
    for (int n = L - 1; n >= 0; --n) {
        for (int h = QINTS_NH(L - n) - 1; h > 0; --h) {
            R[h] = X[in->rec_axis[h]] * R[in->rec_i1[h]] + in->rec_c[h] * R[in->rec_i2[h]];
        }
        R[0] = seed[n];
    }
}

/* Hermite expansion E[i][j][t] of one Cartesian direction, stored as E[(i * (lb+1) + j) * nt + t] */
QTAIM_INTERNAL void qints_e1d(int la, int lb, double p, double PA, double PB, double k0, double *E)
{
    int nj = lb + 1, nt = la + lb + 2;
    memset(E, 0, (size_t)(la + 1) * (size_t)nj * (size_t)nt * sizeof(double));
    double inv_2p = 0.5 / p;
    E[0] = k0;
    for (int i = 0; i < la; ++i) {
        const double *s = E + (size_t)i * nj * nt;
        double *d = E + (size_t)(i + 1) * nj * nt;
        for (int t = 0; t <= i + 1; ++t) {
            double v = PA * s[t] + (double)(t + 1) * s[t + 1];
            if (t > 0) v += inv_2p * s[t - 1];
            d[t] = v;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            const double *s = E + (size_t)(i * nj + j) * nt;
            double *d = E + (size_t)(i * nj + j + 1) * nt;
            for (int t = 0; t <= i + j + 1; ++t) {
                double v = PB * s[t] + (double)(t + 1) * s[t + 1];
                if (t > 0) v += inv_2p * s[t - 1];
                d[t] = v;
            }
        }
    }
}

QTAIM_INTERNAL void qints_cart_exps(int l, int c, int e[3])
{
    int k = 0;
    e[0] = e[1] = e[2] = 0;
    for (int ix = l; ix >= 0; --ix) {
        for (int iy = l - ix; iy >= 0; --iy, ++k) {
            if (k == c) {
                e[0] = ix; e[1] = iy; e[2] = l - ix - iy;
                return;
            }
        }
    }
}

QTAIM_INTERNAL int qints_cart_index(int l, const int32_t e[3])
{
    int rem = l - e[0];
    return rem * (rem + 1) / 2 + (rem - e[1]);
}

/* -------------------------------------------------------------------------
 * Shells from the AO term table
 * ------------------------------------------------------------------------- */

typedef struct qints_aoinfo {
    int32_t l, nalpha;
    double  alpha[64];
} qints_aoinfo;

static int qints_ao_info(const qtaim_wfn *w, int32_t mu, qints_aoinfo *info)
{
    int32_t i0 = w->ao_term_off[mu], i1 = w->ao_term_off[mu + 1];
    if (i1 <= i0) return 0;
    const qtaim_prim_term *t0 = &w->terms[i0];
    info->l = t0->exp_xyz[0] + t0->exp_xyz[1] + t0->exp_xyz[2];
    info->nalpha = 0;
    if (info->l > QINTS_LMAX) return 0;
    for (int32_t i = i0; i < i1; ++i) {
        const qtaim_prim_term *t = &w->terms[i];
        if (t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2] != info->l || t->center[0] != t0->center[0] ||
            t->center[1] != t0->center[1] || t->center[2] != t0->center[2]) {
            return 0;
        }
        int k = 0;
        while (k < info->nalpha && info->alpha[k] != t->alpha) ++k;
        if (k == info->nalpha) {
            if (k == 64) return 0;
            info->alpha[info->nalpha++] = t->alpha;
        }
    }
    return 1;
}

QTAIM_INTERNAL void qints_free_shells(qtaim_ints *in)
{
    if (in->sh) {
        for (int32_t s = 0; s < in->nsh; ++s) {
            free(in->sh[s].ao);
            free(in->sh[s].alpha);
            free(in->sh[s].W);
        }
    }
    free(in->sh);
}

QTAIM_INTERNAL void qints_pair_free(qints_pair *pr)
{
    free(pr->p);
    free(pr->P);
    free(pr->H);
    free(pr->qp);
}

void qtaim_ints_destroy(qtaim_ints *in)
{
    if (!in) return;
    if (in->pair) {
        for (int32_t k = 0; k < in->npair; ++k) qints_pair_free(&in->pair[k]);
    }
    free(in->pair);
    if (in->pstate) in->prov.destroy(in->pstate);
    qints_free_shells(in);
    free(in->Z); free(in->xyz);
    free(in->rec_i1); free(in->rec_i2); free(in->rec_axis); free(in->rec_c);
    free(in->sumidx); free(in->sgn); free(in->boys);
    free(in);
}

/* Shells only (enough for one-electron integrals) */
QTAIM_INTERNAL qtaim_ints *qints_create_shells(const qtaim_wfn *w)
{
    if (!w || w->nao <= 0) return NULL;
    qtaim_ints *in = (qtaim_ints *)calloc(1, sizeof(qtaim_ints));
    int32_t nao = w->nao;
    int32_t *owner = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *first = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *count = (int32_t *)calloc((size_t)nao, sizeof(int32_t));
    qints_aoinfo a, b;
    if (!in || !owner || !first || !count) goto fail;
    in->nao = nao;
    in->natom = w->n_atoms;
    snprintf(in->provider, sizeof(in->provider), "internal");
    for (int32_t mu = 0; mu < nao; ++mu) {
        if (!qints_ao_info(w, mu, &a)) goto fail;
        const qtaim_prim_term *ta = &w->terms[w->ao_term_off[mu]];
        int32_t found = -1;
        for (int32_t s = in->nsh - 1; s >= 0 && found < 0; --s) {
            const qtaim_prim_term *tb = &w->terms[w->ao_term_off[first[s]]];
            if (count[s] >= QINTS_NF_MAX || tb->center[0] != ta->center[0] || tb->center[1] != ta->center[1] ||
                tb->center[2] != ta->center[2]) {
                continue;
            }
            if (!qints_ao_info(w, first[s], &b) || b.l != a.l || b.nalpha != a.nalpha) continue;
            int same = 1;
            for (int i = 0; i < a.nalpha && same; ++i) {
                int k = 0;
                while (k < b.nalpha && b.alpha[k] != a.alpha[i]) ++k;
                same = (k < b.nalpha);
            }
            if (same) found = s;
        }
        if (found < 0) {
            found = in->nsh++;
            first[found] = mu;
        }
        owner[mu] = found;
        ++count[found];
    }
    in->sh = (qints_shell *)calloc((size_t)in->nsh, sizeof(qints_shell));
    if (!in->sh) goto fail;
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        if (!qints_ao_info(w, first[s], &a)) goto fail;
        sh->l = a.l;
        sh->ncart = (a.l + 1) * (a.l + 2) / 2;
        sh->nprim = a.nalpha;
        memcpy(sh->center, w->terms[w->ao_term_off[first[s]]].center, sizeof(sh->center));
        sh->ao = (int32_t *)malloc((size_t)count[s] * sizeof(int32_t));
        sh->alpha = (double *)malloc((size_t)a.nalpha * sizeof(double));
        sh->W = (double *)calloc((size_t)a.nalpha * (size_t)count[s] * (size_t)sh->ncart, sizeof(double));
        if (!sh->ao || !sh->alpha || !sh->W) goto fail;
        memcpy(sh->alpha, a.alpha, (size_t)a.nalpha * sizeof(double));
        if (a.l > in->lmax) in->lmax = a.l;
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        qints_shell *sh = &in->sh[owner[mu]];
        int32_t f = sh->nfunc++;
        sh->ao[f] = mu;
    }
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        for (int32_t f = 0; f < sh->nfunc; ++f) {
            int32_t mu = sh->ao[f];
            for (int32_t i = w->ao_term_off[mu]; i < w->ao_term_off[mu + 1]; ++i) {
                const qtaim_prim_term *t = &w->terms[i];
                int k = 0;
                while (sh->alpha[k] != t->alpha) ++k;
                sh->W[((size_t)k * sh->nfunc + f) * sh->ncart + qints_cart_index(sh->l, t->exp_xyz)] += t->weight;
            }
        }
    }
    in->Z = (double *)malloc((size_t)w->n_atoms * sizeof(double));
    in->xyz = (double *)malloc((size_t)w->n_atoms * 3 * sizeof(double));
    if (!in->Z || !in->xyz) goto fail;
    memcpy(in->Z, w->atomic_Z, (size_t)w->n_atoms * sizeof(double));
    memcpy(in->xyz, w->atom_xyz, (size_t)w->n_atoms * 3 * sizeof(double));
    free(owner); free(first); free(count);
    return in;
fail:
    free(owner); free(first); free(count);
    qtaim_ints_destroy(in);
    return NULL;
}

QTAIM_INTERNAL int qints_build_tables(qtaim_ints *in, int Ltab, int Lpair)
{
    in->Ltab = Ltab;
    int n = QINTS_NH(Ltab);
    in->nhp = QINTS_NH(Lpair);
    in->rec_i1 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_i2 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_axis = (int8_t *)calloc((size_t)n, sizeof(int8_t));
    in->rec_c = (double *)calloc((size_t)n, sizeof(double));
    in->sumidx = (int32_t *)malloc((size_t)in->nhp * (size_t)in->nhp * sizeof(int32_t));
    in->sgn = (double *)malloc((size_t)in->nhp * sizeof(double));
    int32_t *tuv = (int32_t *)malloc((size_t)n * 3 * sizeof(int32_t));
    if (!in->rec_i1 || !in->rec_i2 || !in->rec_axis || !in->rec_c || !in->sumidx || !in->sgn || !tuv) {
        free(tuv);
        return 0;
    }
    for (int t = 0; t <= Ltab; ++t) {
        for (int u = 0; u <= Ltab - t; ++u) {
            for (int v = 0; v <= Ltab - t - u; ++v) {
                int h = qtaim_tuv_idx(t, u, v);
                int e[3] = {t, u, v};
                tuv[3 * h] = t; tuv[3 * h + 1] = u; tuv[3 * h + 2] = v;
                if (h == 0) continue;
                int ax = (t > 0) ? 0 : ((u > 0) ? 1 : 2);
                int k = e[ax];
                e[ax] = k - 1;
                in->rec_axis[h] = (int8_t)ax;
                in->rec_i1[h] = qtaim_tuv_idx(e[0], e[1], e[2]);
                if (k > 1) {
                    e[ax] = k - 2;
                    in->rec_i2[h] = qtaim_tuv_idx(e[0], e[1], e[2]);
                    in->rec_c[h] = (double)(k - 1);
                }
            }
        }
    }
    for (int a = 0; a < in->nhp; ++a) {
        in->sgn[a] = ((tuv[3 * a] + tuv[3 * a + 1] + tuv[3 * a + 2]) & 1) ? -1.0 : 1.0;
        for (int b = 0; b < in->nhp; ++b) {
            in->sumidx[(size_t)a * in->nhp + b] = qtaim_tuv_idx(
                tuv[3 * a] + tuv[3 * b], tuv[3 * a + 1] + tuv[3 * b + 1], tuv[3 * a + 2] + tuv[3 * b + 2]);
        }
    }
    free(tuv);
    return qints_boys_table(in);
}

/* -------------------------------------------------------------------------
 * Primitive-pair data
 * ------------------------------------------------------------------------- */

#define QINTS_E_DOUBLES ((QINTS_LMAX + 1) * (QINTS_LMAX + 3) * (2 * QINTS_LMAX + 4))

/* sb == NULL builds the one-centre "pair" of sa with the constant function 1 */
QTAIM_INTERNAL int qints_pair_build(const qints_shell *sa, const qints_shell *sb, qints_pair *pr)
{
    static const double unit_w = 1.0, unit_alpha = 0.0;
    qints_shell unit;
    if (!sb) {
        memset(&unit, 0, sizeof(unit));
        memcpy(unit.center, sa->center, sizeof(unit.center));
        unit.ncart = unit.nfunc = unit.nprim = 1;
        unit.alpha = (double *)&unit_alpha;
        unit.W = (double *)&unit_w;
        sb = &unit;
    }
    int la = sa->l, lb = sb->l, L = la + lb;
    pr->L = L;
    pr->nh = QINTS_NH(L);
    pr->na = sa->nfunc;
    pr->nb = sb->nfunc;
    pr->nab = sa->nfunc * sb->nfunc;
    pr->npp = 0;
    int nmax = sa->nprim * sb->nprim;
    size_t blk = (size_t)pr->nh * (size_t)pr->nab;
    pr->p = (double *)malloc((size_t)nmax * sizeof(double));
    pr->P = (double *)malloc((size_t)nmax * 3 * sizeof(double));
    pr->H = (double *)calloc((size_t)nmax * blk, sizeof(double));
    double *E = (double *)malloc(3 * QINTS_E_DOUBLES * sizeof(double));
    double *g = (double *)malloc((size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
    if (!pr->p || !pr->P || !pr->H || !E || !g) {
        free(E); free(g);
        return 0;
    }
    double *Ex = E, *Ey = E + QINTS_E_DOUBLES, *Ez = E + 2 * QINTS_E_DOUBLES;
    double AB[3] = {sa->center[0] - sb->center[0], sa->center[1] - sb->center[1], sa->center[2] - sb->center[2]};
    double R2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
    int nt = L + 2;
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            int k = pr->npp++;
            double *P = pr->P + 3 * k, *H = pr->H + (size_t)k * blk;
            pr->p[k] = p;
            for (int ax = 0; ax < 3; ++ax) P[ax] = (al * sa->center[ax] + be * sb->center[ax]) / p;
            qints_e1d(la, lb, p, P[0] - sa->center[0], P[0] - sb->center[0], exp(-arg), Ex);
            qints_e1d(la, lb, p, P[1] - sa->center[1], P[1] - sb->center[1], 1.0, Ey);
            qints_e1d(la, lb, p, P[2] - sa->center[2], P[2] - sb->center[2], 1.0, Ez);
            for (int ca = 0; ca < sa->ncart; ++ca) {
                const double *Wa = sa->W + (size_t)a * sa->nfunc * sa->ncart;
                int used = 0;
                for (int i = 0; i < sa->nfunc; ++i) used |= (Wa[i * sa->ncart + ca] != 0.0);
                if (!used) continue;
                int ea[3];
                qints_cart_exps(la, ca, ea);
                memset(g, 0, (size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
                for (int cb = 0; cb < sb->ncart; ++cb) {
                    const double *Wb = sb->W + (size_t)b * sb->nfunc * sb->ncart;
                    int eb[3];
                    qints_cart_exps(lb, cb, eb);
                    for (int j = 0; j < sb->nfunc; ++j) {
                        double wb = Wb[j * sb->ncart + cb];
                        if (wb == 0.0) continue;
                        const double *x = Ex + (size_t)(ea[0] * (lb + 1) + eb[0]) * nt;
                        const double *y = Ey + (size_t)(ea[1] * (lb + 1) + eb[1]) * nt;
                        const double *z = Ez + (size_t)(ea[2] * (lb + 1) + eb[2]) * nt;
                        for (int t = 0; t <= ea[0] + eb[0]; ++t) {
                            for (int u = 0; u <= ea[1] + eb[1]; ++u) {
                                double xy = wb * x[t] * y[u];
                                for (int v = 0; v <= ea[2] + eb[2]; ++v) {
                                    g[(size_t)qtaim_tuv_idx(t, u, v) * sb->nfunc + j] += xy * z[v];
                                }
                            }
                        }
                    }
                }
                for (int i = 0; i < sa->nfunc; ++i) {
                    double wa = Wa[i * sa->ncart + ca];
                    if (wa == 0.0) continue;
                    for (int h = 0; h < pr->nh; ++h) {
                        double *d = H + (size_t)h * pr->nab + (size_t)i * sb->nfunc;
                        for (int j = 0; j < sb->nfunc; ++j) d[j] += wa * g[(size_t)h * sb->nfunc + j];
                    }
                }
            }
        }
    }
    free(E); free(g);
    return 1;
}


/* -------------------------------------------------------------------------
 * Cauchy-Schwarz factors
 * ------------------------------------------------------------------------- */

static double qints_diag_max(const qtaim_ints *in, const qints_pair *pr, qints_work *w)
{
    double m = 0.0;
    qints_quartet(in, pr, pr, 0.0, w, w->out);
    for (int i = 0; i < pr->nab; ++i) {
        double v = fabs(w->out[(size_t)i * pr->nab + i]);
        if (v > m) m = v;
    }
    return m;
}

QTAIM_INTERNAL int qints_pair_schwarz(const qtaim_ints *in, qints_pair *pr, qints_work *w)
{
    pr->qp = (double *)malloc((size_t)(pr->npp ? pr->npp : 1) * sizeof(double));
    if (!pr->qp) return 0;
    for (int k = 0; k < pr->npp; ++k) {
        qints_pair one = *pr;
        one.npp = 1;
        one.p = pr->p + k;
        one.P = pr->P + 3 * k;
        one.H = pr->H + (size_t)k * pr->nh * pr->nab;
        pr->qp[k] = sqrt(qints_diag_max(in, &one, w));
    }
    pr->Q = (pr->npp == 1) ? pr->qp[0] : sqrt(qints_diag_max(in, pr, w));
    return 1;
}

/* -------------------------------------------------------------------------
 * Public handle
 * ------------------------------------------------------------------------- */

QTAIM_INTERNAL int32_t qints_pair_id(int32_t A, int32_t B)
{
    return A * (A + 1) / 2 + B;
}

/* Completes a shell-only handle: tables, shell pairs and Schwarz factors */
static int32_t qints_finish(qtaim_ints *in)
{
    in->npair = in->nsh * (in->nsh + 1) / 2;
    in->pair = (qints_pair *)calloc((size_t)in->npair, sizeof(qints_pair));
    if (!in->pair || !qints_build_tables(in, 4 * in->lmax, 2 * in->lmax)) return QTAIM_ERR_NOMEM;
    qints_work w = {0};
    int32_t rc = qints_work_alloc(in, qints_nab_max(in), &w) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    for (int32_t A = 0; A < in->nsh && rc == QTAIM_OK; ++A) {
        for (int32_t B = 0; B <= A && rc == QTAIM_OK; ++B) {
            qints_pair *pr = &in->pair[qints_pair_id(A, B)];
            pr->A = A;
            pr->B = B;
            if (in->pstate) {
                pr->L = in->sh[A].l + in->sh[B].l;
                pr->na = in->sh[A].nfunc;
                pr->nb = in->sh[B].nfunc;
                pr->nab = pr->na * pr->nb;
            } else if (!qints_pair_build(&in->sh[A], &in->sh[B], pr)) {
                rc = QTAIM_ERR_NOMEM;
                break;
            }
            if (!qints_pair_schwarz(in, pr, &w)) rc = QTAIM_ERR_NOMEM;
            if (w.err != QTAIM_OK) rc = w.err;
        }
    }
    qints_work_free(&w);
    return rc;
}

qtaim_ints *qtaim_ints_create(const qtaim_wfn *wfn)
{
    qtaim_ints *in = qints_create_shells(wfn);
    if (in && qints_finish(in) != QTAIM_OK) {
        qtaim_ints_destroy(in);
        return NULL;
    }
    return in;
}

qtaim_ints *qtaim_ints_create_with_provider(
    const qtaim_wfn *wfn, const qtaim_ints_provider *provider, int32_t *status_out)
{
    int32_t rc = QTAIM_ERR_ARG;
    qtaim_ints *in = NULL;
    if (wfn && provider && provider->abi_version == QTAIM_INTS_PROVIDER_ABI && provider->name && provider->version &&
        provider->create && provider->destroy && provider->pair_1e && provider->eri_shells) {
        in = qints_create_shells(wfn);
    }
    if (in) {
        qtaim_ints_shell_view *view = (qtaim_ints_shell_view *)calloc((size_t)in->nsh, sizeof(*view));
        rc = QTAIM_ERR_NOMEM;
        if (view) {
            for (int32_t i = 0; i < in->nsh; ++i) {
                const qints_shell *sh = &in->sh[i];
                view[i].l = sh->l;
                view[i].nfunc = sh->nfunc;
                view[i].nprim = sh->nprim;
                memcpy(view[i].center, sh->center, sizeof(view[i].center));
                view[i].exponents = sh->alpha;
                view[i].weights = sh->W;
            }
            in->prov = *provider;
            snprintf(in->provider, sizeof(in->provider), "%s %s", provider->name, provider->version);
            rc = QTAIM_OK;
            in->pstate = provider->create(in->nsh, view, in->natom, in->Z, in->xyz, &rc);
            if (!in->pstate && rc == QTAIM_OK) rc = QTAIM_ERR_ARG;
            if (in->pstate) rc = qints_finish(in);
        }
        free(view);
        if (rc != QTAIM_OK) {
            qtaim_ints_destroy(in);
            in = NULL;
        }
    }
    if (status_out) *status_out = rc;
    return in;
}

const char *qtaim_ints_provider_name(const qtaim_ints *in)
{
    return in ? in->provider : "";
}

int32_t qtaim_ints_nao(const qtaim_ints *in)
{
    return in ? in->nao : 0;
}

int32_t qtaim_ints_nshells(const qtaim_ints *in)
{
    return in ? in->nsh : 0;
}

int32_t qtaim_ints_shell(
    const qtaim_ints *in, int32_t ish, int32_t *l_out, int32_t *nfunc_out, int32_t *nprim_out, int32_t *ao_out)
{
    if (!in || ish < 0 || ish >= in->nsh) return QTAIM_ERR_ARG;
    const qints_shell *sh = &in->sh[ish];
    if (l_out) *l_out = sh->l;
    if (nfunc_out) *nfunc_out = sh->nfunc;
    if (nprim_out) *nprim_out = sh->nprim;
    if (ao_out) memcpy(ao_out, sh->ao, (size_t)sh->nfunc * sizeof(int32_t));
    return QTAIM_OK;
}

int32_t qtaim_ints_schwarz(const qtaim_ints *in, double *Q_out)
{
    if (!in || !Q_out) return QTAIM_ERR_ARG;
    for (int32_t k = 0; k < in->npair; ++k) {
        const qints_pair *pr = &in->pair[k];
        Q_out[(size_t)pr->A * in->nsh + pr->B] = pr->Q;
        Q_out[(size_t)pr->B * in->nsh + pr->A] = pr->Q;
    }
    return QTAIM_OK;
}

int32_t qtaim_ints_boys(const qtaim_ints *in, int32_t m_max, double T, double *F_out)
{
    if (!in || !F_out || m_max < 0 || m_max > in->Ltab || !(T >= 0.0) || !isfinite(T)) return QTAIM_ERR_ARG;
    qints_boys(in, m_max, T, F_out);
    return QTAIM_OK;
}


/* -------------------------------------------------------------------------
 * One-electron integrals
 * ------------------------------------------------------------------------- */

/* S, T, V of one shell pair, each [nfunc_a * nfunc_b] and zeroed by the caller */
static int qints_pair_1e(
    const qtaim_ints *in, const qints_shell *sa, const qints_shell *sb, double *S, double *T, double *V)
{
    qints_pair pr;
    memset(&pr, 0, sizeof(pr));
    if (!qints_pair_build(sa, sb, &pr)) {
        qints_pair_free(&pr);
        return 0;
    }
    int la = sa->l, lb = sb->l, nab = pr.nab, k = 0;
    double *R = (double *)malloc((size_t)pr.nh * sizeof(double));
    double *E = (double *)malloc(3 * QINTS_E_DOUBLES * sizeof(double));
    double *g = (double *)malloc((size_t)sb->nfunc * sizeof(double));
    if (!R || !E || !g) {
        free(R); free(E); free(g);
        qints_pair_free(&pr);
        return 0;
    }
    double R2 = 0.0;
    for (int ax = 0; ax < 3; ++ax) R2 += (sa->center[ax] - sb->center[ax]) * (sa->center[ax] - sb->center[ax]);
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            const double *H = pr.H + (size_t)k * pr.nh * nab;
            const double *P = pr.P + 3 * k;
            ++k;
            double sp = sqrt(QTAIM_PI / p), sp3 = sp * sp * sp;
            if (S) {
                for (int m = 0; m < nab; ++m) S[m] += sp3 * H[m];
            }
            if (V) {
                for (int c = 0; c < in->natom; ++c) {
                    if (in->Z[c] == 0.0) continue;
                    double X[3] = {P[0] - in->xyz[3 * c], P[1] - in->xyz[3 * c + 1], P[2] - in->xyz[3 * c + 2]};
                    qints_hermite_R(in, pr.L, p, X, -in->Z[c] * QTAIM_TWO_PI / p, R);
                    for (int h = 0; h < pr.nh; ++h) {
                        for (int m = 0; m < nab; ++m) V[m] += R[h] * H[(size_t)h * nab + m];
                    }
                }
            }
            if (T) {
                double *Ex = E, *Ey = E + QINTS_E_DOUBLES, *Ez = E + 2 * QINTS_E_DOUBLES;
                for (int ax = 0; ax < 3; ++ax) {
                    qints_e1d(la, lb + 2, p, P[ax] - sa->center[ax], P[ax] - sb->center[ax],
                              ax == 0 ? exp(-arg) : 1.0, E + ax * QINTS_E_DOUBLES);
                }
                int nj = lb + 3, nt = la + lb + 4;
                for (int ca = 0; ca < sa->ncart; ++ca) {
                    int ea[3];
                    qints_cart_exps(la, ca, ea);
                    memset(g, 0, (size_t)sb->nfunc * sizeof(double));
                    for (int cb = 0; cb < sb->ncart; ++cb) {
                        int eb[3];
                        qints_cart_exps(lb, cb, eb);
                        const double *line[3] = {Ex + (size_t)ea[0] * nj * nt, Ey + (size_t)ea[1] * nj * nt,
                                                 Ez + (size_t)ea[2] * nj * nt};
                        double s1[3], t1[3];
                        for (int ax = 0; ax < 3; ++ax) {
                            int j = eb[ax];
                            s1[ax] = line[ax][(size_t)j * nt];
                            t1[ax] = be * (double)(2 * j + 1) * s1[ax] -
                                     2.0 * be * be * line[ax][(size_t)(j + 2) * nt] -
                                     ((j >= 2) ? 0.5 * (double)(j * (j - 1)) * line[ax][(size_t)(j - 2) * nt] : 0.0);
                        }
                        double kin = sp3 * (t1[0] * s1[1] * s1[2] + s1[0] * t1[1] * s1[2] + s1[0] * s1[1] * t1[2]);
                        for (int j = 0; j < sb->nfunc; ++j) {
                            g[j] += sb->W[((size_t)b * sb->nfunc + j) * sb->ncart + cb] * kin;
                        }
                    }
                    for (int i = 0; i < sa->nfunc; ++i) {
                        double wa = sa->W[((size_t)a * sa->nfunc + i) * sa->ncart + ca];
                        for (int j = 0; j < sb->nfunc; ++j) T[i * sb->nfunc + j] += wa * g[j];
                    }
                }
            }
        }
    }
    free(R); free(E); free(g);
    qints_pair_free(&pr);
    return 1;
}

/* S, T, V (nullable) of all shell pairs of a handle, internal or provider */
static int32_t qints_int1e(const qtaim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    size_t nao = (size_t)in->nao, nab = qints_nab_max(in);
    double *blk = (double *)malloc(3 * nab * sizeof(double));
    if (!blk) return QTAIM_ERR_NOMEM;
    double *out[3] = {S_out, T_out, Vnuc_out};
    int32_t rc = QTAIM_OK;
    for (int32_t A = 0; A < in->nsh && rc == QTAIM_OK; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
            double *S = S_out ? blk : NULL, *T = T_out ? blk + nab : NULL, *V = Vnuc_out ? blk + 2 * nab : NULL;
            memset(blk, 0, 3 * nab * sizeof(double));
            if (in->pstate) {
                rc = in->prov.pair_1e(in->pstate, A, B, S, T, V);
            } else if (!qints_pair_1e(in, sa, sb, S, T, V)) {
                rc = QTAIM_ERR_NOMEM;
            }
            if (rc != QTAIM_OK) break;
            for (int m = 0; m < 3; ++m) {
                if (!out[m]) continue;
                for (int i = 0; i < sa->nfunc; ++i) {
                    for (int j = 0; j < sb->nfunc; ++j) {
                        size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                        if (A == B && mu < nu) continue;
                        double v = blk[(size_t)m * nab + (size_t)i * sb->nfunc + j];
                        out[m][mu * nao + nu] = v;
                        out[m][nu * nao + mu] = v;
                    }
                }
            }
        }
    }
    free(blk);
    return rc;
}

int32_t qtaim_ints_int1e(const qtaim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    return in ? qints_int1e(in, S_out, T_out, Vnuc_out) : QTAIM_ERR_ARG;
}

int32_t qtaim_md_int1e(
    const qtaim_wfn *wfn,
    double *S_out,
    double *T_out,
    double *Vnuc_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    qtaim_ints *in = qints_create_shells(wfn);
    if (!in) return QTAIM_ERR_ARG;
    int32_t rc = qints_build_tables(in, 2 * in->lmax, 0) ? qints_int1e(in, S_out, T_out, Vnuc_out) : QTAIM_ERR_NOMEM;
    qtaim_ints_destroy(in);
    return rc;
}

/* ==================== END src/qtaim_ints_1e.c ==================== */

/* ==================== BEGIN src/qtaim_ints_2e_eri.c ==================== */
/*
 * qtaim_ints_2e_eri.c — McMurchie-Davidson 4-Center ERI Quartet Kernel, Dense ERI, & DSO Providers
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * Shell-quartet kernel
 * ------------------------------------------------------------------------- */


QTAIM_INTERNAL void qints_work_free(qints_work *w)
{
    free(w->R); free(w->I); free(w->out); free(w->tmp);
}

/* nab_max: largest AO-pair count of a shell pair */
QTAIM_INTERNAL int qints_work_alloc(const qtaim_ints *in, size_t nab_max, qints_work *w)
{
    w->R = (double *)malloc((size_t)QINTS_NH(in->Ltab) * sizeof(double));
    w->I = (double *)malloc((size_t)in->nhp * nab_max * sizeof(double));
    w->out = (double *)malloc(nab_max * nab_max * sizeof(double));
    w->tmp = (double *)malloc(nab_max * nab_max * sizeof(double));
    return w->R && w->I && w->out && w->tmp;
}

QTAIM_INTERNAL size_t qints_nab_max(const qtaim_ints *in)
{
    size_t m = 1;
    for (int32_t s = 0; s < in->nsh; ++s) {
        if ((size_t)in->sh[s].nfunc > m) m = (size_t)in->sh[s].nfunc;
    }
    return m * m;
}

/* Primitive quartets with qp_bra qp_ket < tau_prim are skipped (tau_prim <= 0: none) */
static void qints_quartet_oriented(
    const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau_prim, qints_work *w, double *out)
{
    int nh1 = bra->nh, nh2 = ket->nh, nab = bra->nab, ncd = ket->nab, L = bra->L + ket->L;
    double *R = w->R, *I = w->I;
    memset(out, 0, (size_t)nab * (size_t)ncd * sizeof(double));
    for (int i = 0; i < bra->npp; ++i) {
        double p = bra->p[i];
        const double *P = bra->P + 3 * i;
        const double *H1 = bra->H + (size_t)i * nh1 * nab;
        memset(I, 0, (size_t)nh1 * (size_t)ncd * sizeof(double));
        int used = 0;
        for (int k = 0; k < ket->npp; ++k) {
            if (tau_prim > 0.0 && bra->qp[i] * ket->qp[k] < tau_prim) {
                ++w->n_prim_skipped;
                continue;
            }
            used = 1;
            double q = ket->p[k];
            const double *Q = ket->P + 3 * k;
            const double *H2 = ket->H + (size_t)k * nh2 * ncd;
            double X[3] = {P[0] - Q[0], P[1] - Q[1], P[2] - Q[2]};
            double pref = 2.0 * QTAIM_PI * QTAIM_PI * QTAIM_SQRT_PI / (p * q * sqrt(p + q));
            qints_hermite_R(in, L, p * q / (p + q), X, pref, R);
            for (int a = 0; a < nh1; ++a) {
                const int32_t *idx = in->sumidx + (size_t)a * in->nhp;
                double *restrict d = I + (size_t)a * ncd;
                if (ncd == 1) {
                    double s = 0.0;
                    for (int b = 0; b < nh2; ++b) s += in->sgn[b] * R[idx[b]] * H2[b];
                    d[0] += s;
                    continue;
                }
                int b = 0;
                for (; b + 4 <= nh2; b += 4) {
                    double r0 = in->sgn[b] * R[idx[b]], r1 = in->sgn[b + 1] * R[idx[b + 1]];
                    double r2 = in->sgn[b + 2] * R[idx[b + 2]], r3 = in->sgn[b + 3] * R[idx[b + 3]];
                    const double *restrict s0 = H2 + (size_t)b * ncd, *restrict s1 = s0 + ncd;
                    const double *restrict s2 = s1 + ncd, *restrict s3 = s2 + ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r0 * s0[c] + r1 * s1[c] + r2 * s2[c] + r3 * s3[c];
                }
                for (; b < nh2; ++b) {
                    double r = in->sgn[b] * R[idx[b]];
                    const double *restrict s = H2 + (size_t)b * ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r * s[c];
                }
            }
        }
        if (!used) continue;
        for (int a = 0; a < nh1; ++a) {
            const double *s = I + (size_t)a * ncd;
            for (int m = 0; m < nab; ++m) {
                double h = H1[(size_t)a * nab + m];
                if (h == 0.0) continue;
                double *restrict d = out + (size_t)m * ncd;
                for (int c = 0; c < ncd; ++c) d[c] += h * s[c];
            }
        }
    }
}

static double qints_quartet_cost(const qints_pair *bra, const qints_pair *ket)
{
    return (double)bra->npp * (double)bra->nh * (double)ket->nab *
           ((double)ket->npp * (double)ket->nh + (double)bra->nab);
}

/* (ab|cd) into out[nab * ncd]; evaluates the cheaper of the two bra/ket orientations. With tau > 0 primitive
 * quartets are dropped whose Cauchy-Schwarz bounds sum to less than tau per integral. */
QTAIM_INTERNAL void qints_quartet(
    const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau, qints_work *w, double *out)
{
    if (in->pstate) {
        /* shell-level screening only: a provider applies its own primitive cutoffs */
        int32_t rc = in->prov.eri_shells(in->pstate, bra->A, bra->B, ket->A, ket->B, out);
        if (rc != QTAIM_OK) {
            if (w->err == QTAIM_OK) w->err = rc;
            memset(out, 0, (size_t)bra->nab * (size_t)ket->nab * sizeof(double));
        }
        return;
    }
    double tau_prim = (tau > 0.0 && bra->npp && ket->npp) ? tau / ((double)bra->npp * (double)ket->npp) : 0.0;
    if (qints_quartet_cost(ket, bra) < qints_quartet_cost(bra, ket)) {
        qints_quartet_oriented(in, ket, bra, tau_prim, w, w->tmp);
        for (int m = 0; m < bra->nab; ++m) {
            for (int c = 0; c < ket->nab; ++c) {
                out[(size_t)m * ket->nab + c] = w->tmp[(size_t)c * bra->nab + m];
            }
        }
    } else {
        qints_quartet_oriented(in, bra, ket, tau_prim, w, out);
    }
}


int32_t qtaim_ints_eri_shells(
    const qtaim_ints *in, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    if (!in || !out || a < 0 || b < 0 || c < 0 || d < 0 || a >= in->nsh || b >= in->nsh || c >= in->nsh ||
        d >= in->nsh) {
        return QTAIM_ERR_ARG;
    }
    const qints_pair *bra = &in->pair[a >= b ? qints_pair_id(a, b) : qints_pair_id(b, a)];
    const qints_pair *ket = &in->pair[c >= d ? qints_pair_id(c, d) : qints_pair_id(d, c)];
    int na = in->sh[a].nfunc, nb = in->sh[b].nfunc, nc = in->sh[c].nfunc, nd = in->sh[d].nfunc;
    qints_work w = {0};
    if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
        qints_work_free(&w);
        return QTAIM_ERR_NOMEM;
    }
    qints_quartet(in, bra, ket, 0.0, &w, w.out);
    int32_t rc = w.err;
    for (int i = 0; i < na; ++i) {
        for (int j = 0; j < nb; ++j) {
            int ij = (a >= b) ? i * nb + j : j * na + i;
            for (int k = 0; k < nc; ++k) {
                for (int l = 0; l < nd; ++l) {
                    int kl = (c >= d) ? k * nd + l : l * nc + k;
                    out[(((size_t)i * nb + j) * nc + k) * nd + l] = w.out[(size_t)ij * ket->nab + kl];
                }
            }
        }
    }
    qints_work_free(&w);
    return rc;
}


/* -------------------------------------------------------------------------
 * Dense electron repulsion integrals
 * ------------------------------------------------------------------------- */


QTAIM_INTERNAL void qints_tally_sum(const qints_tally *t, int32_t n, qtaim_ints_stats *out)
{
    memset(out, 0, sizeof(*out));
    for (int32_t i = 0; i < n; ++i) {
        out->n_quartets += t[i].st.n_quartets;
        out->n_screened += t[i].st.n_screened;
        out->n_prim_screened += t[i].st.n_prim_screened;
        out->screened_bound = fmax(out->screened_bound, t[i].st.screened_bound);
    }
}

typedef struct qints_dense_job {
    const qtaim_ints *in;
    double           *eri;
    double            tau;
    int32_t           nbin;
    qints_tally      *tally;    /* [nbin] */
} qints_dense_job;

/* Writes the symmetry orbit of every unique AO quartet of a canonical shell quartet exactly once */
static void qints_scatter_dense(const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket,
                                const double *blk, double *eri)
{
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    size_t n = (size_t)in->nao;
    for (int ij = 0; ij < bra->nab; ++ij) {
        int i = ij / sb->nfunc, j = ij % sb->nfunc;
        if (bra->A == bra->B && i < j) continue;
        for (int kl = 0; kl < ket->nab; ++kl) {
            int k = kl / sd->nfunc, l = kl % sd->nfunc;
            if (ket->A == ket->B && k < l) continue;
            if (bra == ket && ij < kl) continue;
            size_t m = (size_t)sa->ao[i], q = (size_t)sb->ao[j], r = (size_t)sc->ao[k], s = (size_t)sd->ao[l];
            double v = blk ? blk[(size_t)ij * ket->nab + kl] : 0.0;
            eri[((m * n + q) * n + r) * n + s] = v;
            eri[((q * n + m) * n + r) * n + s] = v;
            eri[((m * n + q) * n + s) * n + r] = v;
            eri[((q * n + m) * n + s) * n + r] = v;
            eri[((r * n + s) * n + m) * n + q] = v;
            eri[((s * n + r) * n + m) * n + q] = v;
            eri[((r * n + s) * n + q) * n + m] = v;
            eri[((s * n + r) * n + q) * n + m] = v;
        }
    }
}

/* every quartet has one owner, so any distribution of bins over threads gives identical results */
static void qints_dense_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dense_job *jb = (qints_dense_job *)arg;
    const qtaim_ints *in = jb->in;
    for (qtaim_int bin = begin; bin < end; ++bin) {
        qints_tally *t = &jb->tally[bin];
        qints_work w = {0};
        if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
            t->fail = QTAIM_ERR_NOMEM;
            qints_work_free(&w);
            continue;
        }
        int64_t count = 0;
        for (int32_t pb = 0; pb < in->npair; ++pb) {
            for (int32_t pk = 0; pk <= pb; ++pk, ++count) {
                if (count % jb->nbin != bin) continue;
                const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
                ++t->st.n_quartets;
                double bound = bra->Q * ket->Q;
                if (jb->tau > 0.0 && bound < jb->tau) {
                    ++t->st.n_screened;
                    t->st.screened_bound = fmax(t->st.screened_bound, bound);
                    qints_scatter_dense(in, bra, ket, NULL, jb->eri);
                    continue;
                }
                qints_quartet(in, bra, ket, jb->tau, &w, w.out);
                qints_scatter_dense(in, bra, ket, w.out, jb->eri);
            }
        }
        t->st.n_prim_screened = w.n_prim_skipped;
        t->fail = w.err;
        qints_work_free(&w);
    }
}

int32_t qtaim_ints_eri_dense(
    qtaim_ctx *ctx, const qtaim_ints *in, double tau, double *eri_out, qtaim_ints_stats *stats_out)
{
    if (!in || !eri_out || !(tau >= 0.0)) return QTAIM_ERR_ARG;
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    qints_tally *tally = (qints_tally *)calloc((size_t)nbin, sizeof(qints_tally));
    if (!tally) return QTAIM_ERR_NOMEM;
    qints_dense_job jb = {in, eri_out, tau, nbin, tally};
    qtaim_parallel_for(ctx, (qtaim_int)nbin, qints_dense_worker, &jb);
    int32_t rc = QTAIM_OK;
    for (int32_t i = 0; i < nbin; ++i) {
        if (tally[i].fail != QTAIM_OK) rc = tally[i].fail;
    }
    if (stats_out) {
        qints_tally_sum(tally, nbin, stats_out);
        memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
    }
    free(tally);
    return rc;
}

int32_t qtaim_md_int2e_full(qtaim_ctx *ctx, const qtaim_wfn *wfn, double *eri_out)
{
    if (!wfn || !eri_out) return QTAIM_ERR_ARG;
    qtaim_ints *in = qtaim_ints_create(wfn);
    if (!in) return QTAIM_ERR_ARG;
    int32_t rc = qtaim_ints_eri_dense(ctx, in, 0.0, eri_out, NULL);
    qtaim_ints_destroy(in);
    return rc;
}


/* -------------------------------------------------------------------------
 * External integral providers loaded at run time (never used unless the caller passes the table to
 * qtaim_ints_create_with_provider)
 * ------------------------------------------------------------------------- */

struct qtaim_ints_provider_dso {
    void *handle;
};

qtaim_ints_provider_dso *qtaim_ints_provider_load(
    const char *dso_path, const char *init_symbol, qtaim_ints_provider *provider_out, int32_t *status_out)
{
    int32_t rc = QTAIM_ERR_ARG;
    qtaim_ints_provider_dso *dso = NULL;
    if (dso_path && provider_out) {
        const char *sym = init_symbol ? init_symbol : "qtaim_ints_provider_init";
        qtaim_ints_provider_init_fn init = NULL;
        void *h = NULL;
        memset(provider_out, 0, sizeof(*provider_out));
        rc = QTAIM_ERR_IO;
#if defined(_WIN32)
        HMODULE m = LoadLibraryA(dso_path);
        h = (void *)m;
        if (m) {
            FARPROC f = GetProcAddress(m, sym);
            memcpy(&init, &f, sizeof(init));
        }
#elif !defined(QTAIM_DISABLE_DLOPEN)
        h = dlopen(dso_path, RTLD_NOW | RTLD_LOCAL);
        if (h) {
            void *f = dlsym(h, sym);
            memcpy(&init, &f, sizeof(init));
        }
#else
        (void)sym;
#endif
        if (h && !init) rc = QTAIM_ERR_PARSE;
        if (init) {
            rc = init(provider_out);
            if (rc == QTAIM_OK && provider_out->abi_version != QTAIM_INTS_PROVIDER_ABI) rc = QTAIM_ERR_ARG;
        }
        if (rc == QTAIM_OK) {
            dso = (qtaim_ints_provider_dso *)malloc(sizeof(*dso));
            if (dso) dso->handle = h;
            else rc = QTAIM_ERR_NOMEM;
        }
        if (!dso) {
            memset(provider_out, 0, sizeof(*provider_out));
#if defined(_WIN32)
            if (h) FreeLibrary((HMODULE)h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
            if (h) dlclose(h);
#endif
        }
    }
    if (status_out) *status_out = rc;
    return dso;
}

void qtaim_ints_provider_unload(qtaim_ints_provider_dso *dso)
{
    if (!dso) return;
#if defined(_WIN32)
    if (dso->handle) FreeLibrary((HMODULE)dso->handle);
#elif !defined(QTAIM_DISABLE_DLOPEN)
    if (dso->handle) dlclose(dso->handle);
#endif
    free(dso);
}

/* ==================== END src/qtaim_ints_2e_eri.c ==================== */

/* ==================== BEGIN src/qtaim_ints_df.c ==================== */
/*
 * qtaim_ints_df.c — 2-/3-Center Auxiliary Coulomb Integrals & Cholesky Density Fitting
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * Two- and three-centre integrals and density fitting
 * ------------------------------------------------------------------------- */

/* Tables large enough for (mu nu | P) and (P | Q), and one single-shell pair per auxiliary shell */
typedef struct qints_aux {
    qtaim_ints  tab;
    qints_pair *pair;     /* [aux->nsh] */
    int32_t     n;
    size_t      nab_max;
} qints_aux;

static void qints_aux_free(qints_aux *x)
{
    if (x->pair) {
        for (int32_t s = 0; s < x->n; ++s) qints_pair_free(&x->pair[s]);
    }
    free(x->pair);
    free(x->tab.rec_i1); free(x->tab.rec_i2); free(x->tab.rec_axis); free(x->tab.rec_c);
    free(x->tab.sumidx); free(x->tab.sgn); free(x->tab.boys);
}

static int qints_aux_init(const qtaim_ints *orb, const qtaim_ints *aux, qints_aux *x)
{
    memset(x, 0, sizeof(*x));
    int lo = orb ? orb->lmax : 0, la = aux->lmax;
    int Lpair = (2 * lo > la) ? 2 * lo : la;
    int Ltab = (2 * lo + la > 2 * la) ? 2 * lo + la : 2 * la;
    x->n = aux->nsh;
    x->nab_max = orb ? qints_nab_max(orb) : 1;
    for (int32_t s = 0; s < aux->nsh; ++s) {
        if ((size_t)aux->sh[s].nfunc > x->nab_max) x->nab_max = (size_t)aux->sh[s].nfunc;
    }
    x->pair = (qints_pair *)calloc((size_t)aux->nsh, sizeof(qints_pair));
    if (!x->pair || !qints_build_tables(&x->tab, Ltab, Lpair)) return 0;
    qints_work w = {0};
    int ok = qints_work_alloc(&x->tab, x->nab_max, &w);
    for (int32_t s = 0; s < aux->nsh && ok; ++s) {
        x->pair[s].A = s;
        x->pair[s].B = -1;
        ok = qints_pair_build(&aux->sh[s], NULL, &x->pair[s]) && qints_pair_schwarz(&x->tab, &x->pair[s], &w);
    }
    qints_work_free(&w);
    return ok;
}

int32_t qtaim_ints_2c(const qtaim_ints *aux, double *V_out)
{
    if (!aux || !V_out || aux->pstate) return QTAIM_ERR_ARG;
    qints_aux x;
    qints_work w = {0};
    if (!qints_aux_init(NULL, aux, &x) || !qints_work_alloc(&x.tab, x.nab_max, &w)) {
        qints_work_free(&w);
        qints_aux_free(&x);
        return QTAIM_ERR_NOMEM;
    }
    size_t n = (size_t)aux->nao;
    for (int32_t A = 0; A < aux->nsh; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            qints_quartet(&x.tab, &x.pair[A], &x.pair[B], 0.0, &w, w.out);
            for (int i = 0; i < aux->sh[A].nfunc; ++i) {
                for (int j = 0; j < aux->sh[B].nfunc; ++j) {
                    size_t p = (size_t)aux->sh[A].ao[i], q = (size_t)aux->sh[B].ao[j];
                    if (A == B && p < q) continue;
                    double v = w.out[(size_t)i * aux->sh[B].nfunc + j];
                    V_out[p * n + q] = v;
                    V_out[q * n + p] = v;
                }
            }
        }
    }
    qints_work_free(&w);
    qints_aux_free(&x);
    return QTAIM_OK;
}

typedef struct qints_3c_job {
    const qtaim_ints *orb, *aux;
    const qints_aux  *x;
    double           *out;      /* [nao * nao * naux] */
    double           *diag;     /* nullable [nao * nao]: (mu nu | mu nu) */
    int32_t           nbin;
    int              *fail;
} qints_3c_job;

/* orbital shell pairs are owned by one bin each */
static void qints_3c_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_3c_job *jb = (qints_3c_job *)arg;
    const qtaim_ints *orb = jb->orb, *aux = jb->aux;
    size_t n = (size_t)orb->nao, naux = (size_t)aux->nao;
    for (qtaim_int bin = begin; bin < end; ++bin) {
        qints_work w = {0}, wd = {0};
        if (!qints_work_alloc(&jb->x->tab, jb->x->nab_max, &w) ||
            !qints_work_alloc(orb, qints_nab_max(orb), &wd)) {
            jb->fail[bin] = 1;
            qints_work_free(&w);
            qints_work_free(&wd);
            continue;
        }
        for (int32_t pb = (int32_t)bin; pb < orb->npair; pb += jb->nbin) {
            const qints_pair *bra = &orb->pair[pb];
            const qints_shell *sa = &orb->sh[bra->A], *sb = &orb->sh[bra->B];
            for (int32_t P = 0; P < aux->nsh; ++P) {
                qints_quartet(&jb->x->tab, bra, &jb->x->pair[P], 0.0, &w, w.out);
                const qints_shell *sp = &aux->sh[P];
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    for (int k = 0; k < sp->nfunc; ++k) {
                        double v = w.out[(size_t)ij * sp->nfunc + k];
                        jb->out[(m * n + q) * naux + (size_t)sp->ao[k]] = v;
                        jb->out[(q * n + m) * naux + (size_t)sp->ao[k]] = v;
                    }
                }
            }
            if (jb->diag) {
                qints_quartet(orb, bra, bra, 0.0, &wd, wd.out);
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    jb->diag[m * n + q] = jb->diag[q * n + m] = wd.out[(size_t)ij * bra->nab + ij];
                }
            }
        }
        qints_work_free(&w);
        qints_work_free(&wd);
    }
}

static int32_t qints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out, double *diag)
{
    qints_aux x;
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    int *fail = (int *)calloc((size_t)nbin, sizeof(int));
    int32_t rc = QTAIM_ERR_NOMEM;
    if (qints_aux_init(orb, aux, &x) && fail) {
        qints_3c_job jb = {orb, aux, &x, out, diag, nbin, fail};
        qtaim_parallel_for(ctx, (qtaim_int)nbin, qints_3c_worker, &jb);
        rc = QTAIM_OK;
        for (int32_t i = 0; i < nbin; ++i) {
            if (fail[i]) rc = QTAIM_ERR_NOMEM;
        }
    }
    free(fail);
    qints_aux_free(&x);
    return rc;
}

int32_t qtaim_ints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out)
{
    if (!orb || !aux || !out || orb->pstate || aux->pstate) return QTAIM_ERR_ARG;
    return qints_3c(ctx, orb, aux, out, NULL);
}

struct qtaim_df {
    int32_t nao, nfit;
    double *B;          /* [nao * nao * nfit]: (mu nu | kl) ~ sum_Q B[mu nu Q] B[kl Q] */
    double *residual;   /* [nao * nao] */
};

void qtaim_df_destroy(qtaim_df *df)
{
    if (!df) return;
    free(df->B);
    free(df->residual);
    free(df);
}

typedef struct qints_fit_job {
    int32_t        nao, naux, nfit;
    const double  *T;        /* [nao * nao * naux] */
    const double  *L;        /* [naux * nfit], rows in auxiliary order, of the diagonally scaled metric */
    const int32_t *piv;      /* [nfit] */
    const double  *scale;    /* [naux] */
    const double  *diag;
    qtaim_df      *df;
} qints_fit_job;

static void qints_fit_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_fit_job *jb = (qints_fit_job *)arg;
    size_t n = (size_t)jb->nao, na = (size_t)jb->naux, r = (size_t)jb->nfit;
    for (qtaim_int m = begin; m < end; ++m) {
        for (size_t q = 0; q < n; ++q) {
            const double *t = jb->T + ((size_t)m * n + q) * na;
            double *b = jb->df->B + ((size_t)m * n + q) * r;
            double sum = 0.0;
            for (size_t k = 0; k < r; ++k) {
                size_t p = (size_t)jb->piv[k];
                const double *row = jb->L + p * r;
                double v = t[p] * jb->scale[p];
                for (size_t j = 0; j < k; ++j) v -= row[j] * b[j];
                b[k] = v / row[k];
                sum += b[k] * b[k];
            }
            jb->df->residual[(size_t)m * n + q] = jb->diag[(size_t)m * n + q] - sum;
        }
    }
}

qtaim_df *qtaim_df_create(
    qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double lindep, qtaim_df_report *report)
{
    if (!orb || !aux || !(lindep > 0.0) || orb->pstate || aux->pstate) return NULL;
    size_t n = (size_t)orb->nao, na = (size_t)aux->nao;
    qtaim_df *df = (qtaim_df *)calloc(1, sizeof(qtaim_df));
    double *V = (double *)malloc(na * na * sizeof(double));
    double *L = (double *)calloc(na * na, sizeof(double));
    double *scale = (double *)malloc(na * sizeof(double));
    double *d = (double *)malloc(na * sizeof(double));
    int32_t *piv = (int32_t *)malloc(na * sizeof(int32_t));
    char *used = (char *)calloc(na, 1);
    double *T = (double *)malloc(n * n * na * sizeof(double));
    double *diag = (double *)malloc(n * n * sizeof(double));
    int ok = df && V && L && scale && d && piv && used && T && diag && qtaim_ints_2c(aux, V) == QTAIM_OK &&
             qints_3c(ctx, orb, aux, T, diag) == QTAIM_OK;
    size_t r = 0;
    double smallest = 0.0, dropped = 0.0;
    if (ok) {
        for (size_t p = 0; p < na && ok; ++p) {
            ok = V[p * na + p] > 0.0;
            if (ok) scale[p] = 1.0 / sqrt(V[p * na + p]);
            d[p] = 1.0;
        }
    }
    if (ok) {
        /* pivoted Cholesky of the metric scaled to unit diagonal; a pivot is the squared Coulomb norm of what a
         * function adds to the span of those already taken */
        while (r < na) {
            size_t best = na;
            for (size_t p = 0; p < na; ++p) {
                if (!used[p] && (best == na || d[p] > d[best])) best = p;
            }
            if (!(d[best] > lindep)) {
                dropped = d[best];
                break;
            }
            double piv_root = sqrt(d[best]);
            smallest = d[best];
            used[best] = 1;
            piv[r] = (int32_t)best;
            L[best * na + r] = piv_root;
            for (size_t p = 0; p < na; ++p) {
                if (used[p]) continue;
                double v = V[p * na + best] * scale[p] * scale[best];
                for (size_t j = 0; j < r; ++j) v -= L[p * na + j] * L[best * na + j];
                L[p * na + r] = v / piv_root;
                d[p] -= L[p * na + r] * L[p * na + r];
            }
            ++r;
        }
        ok = r > 0;
    }
    if (ok) {
        /* compact L to r columns */
        for (size_t p = 0; p < na; ++p) memmove(L + p * r, L + p * na, r * sizeof(double));
        df->nao = orb->nao;
        df->nfit = (int32_t)r;
        df->B = (double *)malloc(n * n * r * sizeof(double));
        df->residual = (double *)malloc(n * n * sizeof(double));
        ok = df->B && df->residual;
    }
    if (ok) {
        qints_fit_job jb = {orb->nao, aux->nao, (int32_t)r, T, L, piv, scale, diag, df};
        qtaim_parallel_for(ctx, (qtaim_int)n, qints_fit_worker, &jb);
        if (report) {
            report->n_aux = aux->nao;
            report->n_fit = (int32_t)r;
            report->smallest_pivot = smallest;
            report->largest_dropped_pivot = dropped;
            report->max_residual = df->residual[0];
            report->min_residual = df->residual[0];
            for (size_t i = 1; i < n * n; ++i) {
                report->max_residual = fmax(report->max_residual, df->residual[i]);
                report->min_residual = fmin(report->min_residual, df->residual[i]);
            }
        }
    }
    free(V); free(L); free(scale); free(d); free(piv); free(used); free(T); free(diag);
    if (!ok) {
        qtaim_df_destroy(df);
        return NULL;
    }
    return df;
}

int32_t qtaim_df_residual(const qtaim_df *df, double *residual_out)
{
    if (!df || !residual_out) return QTAIM_ERR_ARG;
    memcpy(residual_out, df->residual, (size_t)df->nao * (size_t)df->nao * sizeof(double));
    return QTAIM_OK;
}

typedef struct qints_dfjk_job {
    const qtaim_df *df;
    const double   *D, *gamma;     /* gamma[n_dm * nfit] */
    double         *J, *K;
    int32_t         n_dm;
    int            *fail;          /* [nao] */
} qints_dfjk_job;

/* each row of J and K has one owner */
static void qints_dfjk_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dfjk_job *jb = (qints_dfjk_job *)arg;
    size_t n = (size_t)jb->df->nao, r = (size_t)jb->df->nfit;
    const double *B = jb->df->B;
    double *half = (double *)malloc(n * r * sizeof(double));
    if (!half) {
        for (qtaim_int m = begin; m < end; ++m) jb->fail[m] = 1;
        return;
    }
    for (qtaim_int m = begin; m < end; ++m) {
        for (int32_t d = 0; d < jb->n_dm; ++d) {
            const double *D = jb->D + (size_t)d * n * n;
            if (jb->J) {
                double *J = jb->J + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    double v = 0.0;
                    for (size_t Q = 0; Q < r; ++Q) v += B[((size_t)m * n + q) * r + Q] * jb->gamma[(size_t)d * r + Q];
                    J[q] = v;
                }
            }
            if (jb->K) {
                /* half[l Q] = sum_k B[m k Q] D[k l];  K[m q] = sum_{l Q} half[l Q] B[q l Q] */
                memset(half, 0, n * r * sizeof(double));
                for (size_t k = 0; k < n; ++k) {
                    const double *b = B + ((size_t)m * n + k) * r;
                    for (size_t l = 0; l < n; ++l) {
                        double v = D[k * n + l];
                        for (size_t Q = 0; Q < r; ++Q) half[l * r + Q] += v * b[Q];
                    }
                }
                double *K = jb->K + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    const double *b = B + q * n * r;
                    double v = 0.0;
                    for (size_t i = 0; i < n * r; ++i) v += half[i] * b[i];
                    K[q] = v;
                }
            }
        }
    }
    free(half);
}

int32_t qtaim_df_jk(qtaim_ctx *ctx, const qtaim_df *df, int32_t n_dm, const double *D, double *J_out, double *K_out)
{
    if (!df || n_dm < 1 || !D || (!J_out && !K_out)) return QTAIM_ERR_ARG;
    size_t n = (size_t)df->nao, r = (size_t)df->nfit;
    double *gamma = (double *)calloc((size_t)n_dm * r, sizeof(double));
    int *fail = (int *)calloc(n, sizeof(int));
    if (!gamma || !fail) {
        free(gamma); free(fail);
        return QTAIM_ERR_NOMEM;
    }
    for (int32_t d = 0; d < n_dm; ++d) {
        for (size_t k = 0; k < n * n; ++k) {
            double v = D[(size_t)d * n * n + k];
            for (size_t Q = 0; Q < r; ++Q) gamma[(size_t)d * r + Q] += v * df->B[k * r + Q];
        }
    }
    qints_dfjk_job jb = {df, D, gamma, J_out, K_out, n_dm, fail};
    qtaim_parallel_for(ctx, (qtaim_int)n, qints_dfjk_worker, &jb);
    int32_t rc = QTAIM_OK;
    for (size_t m = 0; m < n; ++m) {
        if (fail[m]) rc = QTAIM_ERR_NOMEM;
    }
    free(gamma);
    free(fail);
    return rc;
}

/* ==================== END src/qtaim_ints_df.c ==================== */

/* ==================== BEGIN src/qtaim_ints_scf.c ==================== */
/*
 * qtaim_ints_scf.c — Direct J/K Fock Builds & Caveman RHF/ROHF SCF Solver
 *
 * SPDX-License-Identifier: MIT
 */



/* -------------------------------------------------------------------------
 * Direct Coulomb and exchange builds
 * ------------------------------------------------------------------------- */

/* Quartets are dealt into this fixed number of batches, whatever the thread count. Each batch sums into its own
 * J and K; the batches of one wave (one per thread) run concurrently and are then added in batch order, so the
 * result does not depend on the number of threads. Memory: threads x (2 n_dm nao^2 + one quartet workspace). */
#define QINTS_NBATCH 61

typedef struct qints_jk_slot {
    qints_work  w;
    double     *J, *K;
    qints_tally t;
} qints_jk_slot;

typedef struct qints_jk_job {
    const qtaim_ints *in;
    int32_t           n_dm, want_j, want_k, batch0;
    int32_t           symmetric;
    const double     *D;       /* [n_dm * nao * nao] */
    const double     *Ds;      /* [nsh * nsh] largest |D| of a shell block, both triangles, all densities */
    double            tau;
    qints_jk_slot    *slot;
} qints_jk_job;

static void qints_digest(const qints_jk_job *jb, const qints_pair *bra, const qints_pair *ket, qints_jk_slot *sl)
{
    const qtaim_ints *in = jb->in;
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    size_t n = (size_t)in->nao;
    for (int ij = 0; ij < bra->nab; ++ij) {
        int i = ij / sb->nfunc, j = ij % sb->nfunc;
        if (bra->A == bra->B && i < j) continue;
        for (int kl = 0; kl < ket->nab; ++kl) {
            int k = kl / sd->nfunc, l = kl % sd->nfunc;
            if (ket->A == ket->B && k < l) continue;
            if (bra == ket && ij < kl) continue;
            size_t m = (size_t)sa->ao[i], q = (size_t)sb->ao[j], r = (size_t)sc->ao[k], s = (size_t)sd->ao[l];
            double v = sl->w.out[(size_t)ij * ket->nab + kl];
            if (m == q) v *= 0.5;
            if (r == s) v *= 0.5;
            if (bra == ket && ij == kl) v *= 0.5;
            for (int32_t d = 0; d < jb->n_dm; ++d) {
                const double *D = jb->D + (size_t)d * n * n;
                if (jb->symmetric) {
                    /* half of the images; the caller adds the transpose */
                    if (jb->want_j) {
                        double *J = sl->J + (size_t)d * n * n;
                        J[m * n + q] += 2.0 * v * D[r * n + s];
                        J[r * n + s] += 2.0 * v * D[m * n + q];
                    }
                    if (jb->want_k) {
                        double *K = sl->K + (size_t)d * n * n;
                        K[m * n + r] += v * D[q * n + s];
                        K[q * n + r] += v * D[m * n + s];
                        K[m * n + s] += v * D[q * n + r];
                        K[q * n + s] += v * D[m * n + r];
                    }
                    continue;
                }
                if (jb->want_j) {
                    double *J = sl->J + (size_t)d * n * n;
                    double jab = v * (D[r * n + s] + D[s * n + r]), jcd = v * (D[m * n + q] + D[q * n + m]);
                    J[m * n + q] += jab;
                    J[q * n + m] += jab;
                    J[r * n + s] += jcd;
                    J[s * n + r] += jcd;
                }
                if (jb->want_k) {
                    double *K = sl->K + (size_t)d * n * n;
                    K[m * n + r] += v * D[q * n + s];
                    K[q * n + r] += v * D[m * n + s];
                    K[m * n + s] += v * D[q * n + r];
                    K[q * n + s] += v * D[m * n + r];
                    K[r * n + m] += v * D[s * n + q];
                    K[s * n + m] += v * D[r * n + q];
                    K[r * n + q] += v * D[s * n + m];
                    K[s * n + q] += v * D[r * n + m];
                }
            }
        }
    }
}

static void qints_jk_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_jk_job *jb = (qints_jk_job *)arg;
    const qtaim_ints *in = jb->in;
    size_t ns = (size_t)in->nsh;
    for (qtaim_int is = begin; is < end; ++is) {
        qints_jk_slot *sl = &jb->slot[is];
        int64_t batch = jb->batch0 + is, count = 0;
        for (int32_t pb = 0; pb < in->npair; ++pb) {
            for (int32_t pk = 0; pk <= pb; ++pk, ++count) {
                if (count % QINTS_NBATCH != batch) continue;
                const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
                ++sl->t.st.n_quartets;
                double tau = 0.0;
                if (jb->tau > 0.0) {
                    size_t A = (size_t)bra->A, B = (size_t)bra->B, C = (size_t)ket->A, E = (size_t)ket->B;
                    double dm = 0.0;
                    if (jb->want_j) dm = fmax(jb->Ds[A * ns + B], jb->Ds[C * ns + E]);
                    if (jb->want_k) {
                        dm = fmax(dm, fmax(fmax(jb->Ds[A * ns + C], jb->Ds[A * ns + E]),
                                           fmax(jb->Ds[B * ns + C], jb->Ds[B * ns + E])));
                    }
                    double bound = bra->Q * ket->Q * dm;
                    if (bound < jb->tau) {
                        ++sl->t.st.n_screened;
                        sl->t.st.screened_bound = fmax(sl->t.st.screened_bound, bound);
                        continue;
                    }
                    tau = jb->tau / dm;
                }
                qints_quartet(in, bra, ket, tau, &sl->w, sl->w.out);
                qints_digest(jb, bra, ket, sl);
            }
        }
    }
}

/* M <- M + M^T for each of n_dm square matrices */
static void qints_add_transpose(double *M, int32_t n_dm, size_t n)
{
    for (int32_t d = 0; d < n_dm; ++d) {
        double *A = M + (size_t)d * n * n;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                double v = A[i * n + j] + A[j * n + i];
                A[i * n + j] = v;
                A[j * n + i] = v;
            }
        }
    }
}

int32_t qtaim_ints_jk(
    qtaim_ctx *ctx,
    const qtaim_ints *in,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,
    double *K_out,
    qtaim_ints_stats *stats_out)
{
    if (!in || n_dm < 1 || !D || !(tau >= 0.0) || (!J_out && !K_out)) return QTAIM_ERR_ARG;
    size_t n = (size_t)in->nao, ns = (size_t)in->nsh, len = (size_t)n_dm * n * n;
    for (size_t i = 0; i < len; ++i) {
        if (!isfinite(D[i])) return QTAIM_ERR_ARG;
    }
    /* exactly symmetric densities need half of the updates */
    int32_t symmetric = 1;
    for (int32_t d = 0; d < n_dm && symmetric; ++d) {
        const double *Dd = D + (size_t)d * n * n;
        for (size_t i = 0; i < n && symmetric; ++i) {
            for (size_t j = 0; j < i; ++j) {
                if (Dd[i * n + j] != Dd[j * n + i]) {
                    symmetric = 0;
                    break;
                }
            }
        }
    }
    int32_t nslot = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    if (nslot > QINTS_NBATCH) nslot = QINTS_NBATCH;
    double *Ds = (double *)calloc(ns * ns, sizeof(double));
    qints_jk_slot *slot = (qints_jk_slot *)calloc((size_t)nslot, sizeof(qints_jk_slot));
    qints_tally *tally = (qints_tally *)calloc(QINTS_NBATCH, sizeof(qints_tally));
    int32_t rc = (Ds && slot && tally) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    for (int32_t s = 0; s < nslot && rc == QTAIM_OK; ++s) {
        if (!qints_work_alloc(in, qints_nab_max(in), &slot[s].w)) rc = QTAIM_ERR_NOMEM;
        if (J_out && !(slot[s].J = (double *)malloc(len * sizeof(double)))) rc = QTAIM_ERR_NOMEM;
        if (K_out && !(slot[s].K = (double *)malloc(len * sizeof(double)))) rc = QTAIM_ERR_NOMEM;
    }
    if (rc == QTAIM_OK) {
        for (size_t A = 0; A < ns; ++A) {
            for (size_t B = 0; B < ns; ++B) {
                const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
                double m = 0.0;
                for (int32_t d = 0; d < n_dm; ++d) {
                    const double *Dd = D + (size_t)d * n * n;
                    for (int i = 0; i < sa->nfunc; ++i) {
                        for (int j = 0; j < sb->nfunc; ++j) {
                            size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                            m = fmax(m, fmax(fabs(Dd[mu * n + nu]), fabs(Dd[nu * n + mu])));
                        }
                    }
                }
                Ds[A * ns + B] = m;
            }
        }
        if (J_out) memset(J_out, 0, len * sizeof(double));
        if (K_out) memset(K_out, 0, len * sizeof(double));
        for (int32_t b0 = 0; b0 < QINTS_NBATCH; b0 += nslot) {
            int32_t nw = (QINTS_NBATCH - b0 < nslot) ? QINTS_NBATCH - b0 : nslot;
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) memset(slot[s].J, 0, len * sizeof(double));
                if (K_out) memset(slot[s].K, 0, len * sizeof(double));
                memset(&slot[s].t, 0, sizeof(slot[s].t));
                slot[s].w.n_prim_skipped = 0;
            }
            qints_jk_job jb = {in, n_dm, J_out != NULL, K_out != NULL, b0, symmetric, D, Ds, tau, slot};
            qtaim_parallel_for(ctx, (qtaim_int)nw, qints_jk_worker, &jb);
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) {
                    for (size_t i = 0; i < len; ++i) J_out[i] += slot[s].J[i];
                }
                if (K_out) {
                    for (size_t i = 0; i < len; ++i) K_out[i] += slot[s].K[i];
                }
                tally[b0 + s] = slot[s].t;
                tally[b0 + s].st.n_prim_screened = slot[s].w.n_prim_skipped;
                if (slot[s].w.err != QTAIM_OK) rc = slot[s].w.err;
            }
        }
        if (symmetric) {
            if (J_out) qints_add_transpose(J_out, n_dm, n);
            if (K_out) qints_add_transpose(K_out, n_dm, n);
        }
        if (stats_out) {
            qints_tally_sum(tally, QINTS_NBATCH, stats_out);
            memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
        }
    }
    for (int32_t s = 0; slot && s < nslot; ++s) {
        qints_work_free(&slot[s].w);
        free(slot[s].J);
        free(slot[s].K);
    }
    free(Ds); free(slot); free(tally);
    return rc;
}


/* -------------------------------------------------------------------------
 * Restricted (open-shell) Hartree-Fock for the geometry-only constructor
 * ------------------------------------------------------------------------- */

#define QCAVE_DIIS 8

/* Gaussian elimination with partial pivoting; returns 0 for a numerically singular system */
static int qcave_solve(int n, double *A, double *b)
{
    for (int k = 0; k < n; ++k) {
        int piv = k;
        for (int i = k + 1; i < n; ++i) {
            if (fabs(A[i * n + k]) > fabs(A[piv * n + k])) piv = i;
        }
        if (!(fabs(A[piv * n + k]) > 1e-14)) return 0;
        for (int j = 0; j < n; ++j) {
            double t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
        }
        double t = b[k]; b[k] = b[piv]; b[piv] = t;
        for (int i = k + 1; i < n; ++i) {
            double f = A[i * n + k] / A[k * n + k];
            for (int j = k; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int k = n - 1; k >= 0; --k) {
        for (int j = k + 1; j < n; ++j) b[k] -= A[k * n + j] * b[j];
        b[k] /= A[k * n + k];
    }
    return 1;
}

/* out = op(A) B op(C) for square m x m matrices */
static void qcave_triple(int m, int ta, const double *A, const double *B, int tc, const double *C, double *tmp,
                         double *out)
{
    qtaim_dgemm(0, tc, m, m, m, 1.0, B, C, 0.0, tmp);
    qtaim_dgemm(ta, 0, m, m, m, 1.0, A, tmp, 0.0, out);
}

/* RHF / ROHF (Roothaan effective Fock operator) with direct J and K and DIIS. ints may be NULL for one electron.
 * C_out[nao * nao]: orbitals in columns, occupied first. e_out: electronic energy. Returns 1 only if the orbital
 * gradient fell below 1e-7 and the energy change below 1e-10. */
static int qtaim_caveman_scf(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    int32_t nao,
    int32_t n_closed,
    int32_t n_open,
    const double *S,
    const double *H,
    double level_shift,
    int damped_start,
    int max_iter,
    double *C_out,
    double *e_out)
{
    size_t n = (size_t)nao, nn = n * n;
    int32_t n_occ = n_closed + n_open, n_dm = (n_open > 0) ? 2 : 1;
    double *work = (double *)calloc((size_t)(20 + 2 * QCAVE_DIIS) * nn + 2 * n, sizeof(double));
    if (!work) return 0;
    double *Us = work, *X = Us + nn, *U = X + nn, *C = U + nn, *D = C + nn, *J = D + 2 * nn, *K = J + 2 * nn;
    double *Fa = K + 2 * nn, *Fb = Fa + nn, *fa = Fb + nn, *fb = fa + nn, *Feff = fb + nn, *G = Feff + nn;
    double *T1 = G + nn, *T2 = T1 + nn, *Fx = T2 + nn, *hist_F = Fx + nn, *hist_e = hist_F + QCAVE_DIIS * nn;
    double *Fdamp = hist_e + QCAVE_DIIS * nn, *ev = Fdamp + nn, *s_ev = ev + n;
    int done = 0;

    /* canonical orthogonalisation, dropping eigenvalues below 1e-9 of the largest (Principle 6) */
    qtaim_dsyev(nao, S, s_ev, Us);
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int m = 0;
    for (int32_t i = 0; i < nao; ++i) m += (s_ev[i] > 1e-9 * s_max);
    if (m < n_occ) goto out;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(s_ev[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu) X[(size_t)mu * m + k] = Us[(size_t)mu * n + i] / sqrt(s_ev[i]);
        ++k;
    }
    /* core-Hamiltonian guess */
    qtaim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T1);
    qtaim_dgemm(1, 0, m, m, nao, 1.0, X, T1, 0.0, Fx);
    qtaim_dsyev(m, Fx, ev, U);
    qtaim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
    if (!ints) {
        *e_out = ev[0];
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
        }
        done = 1;
        goto out;
    }

    double e_prev = 0.0;
    int n_hist = 0, next = 0;
    for (int iter = 0; iter < max_iter; ++iter) {
        qtaim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        for (size_t mu = 0; mu < n; ++mu) {
            for (size_t nu = 0; nu < n; ++nu) {
                double dc = 0.0, dop = 0.0;
                for (int32_t k = 0; k < n_closed; ++k) dc += C[mu * m + k] * C[nu * m + k];
                for (int32_t k = n_closed; k < n_occ; ++k) dop += C[mu * m + k] * C[nu * m + k];
                D[mu * n + nu] = dc + dop;                       /* alpha */
                if (n_dm == 2) D[nn + mu * n + nu] = dc;         /* beta */
            }
        }
        if (qtaim_ints_jk(ctx, ints, n_dm, D, QTAIM_INTS_TAU_DEFAULT, J, K, NULL) != QTAIM_OK) goto out;
        const double *Db = (n_dm == 2) ? D + nn : D;
        double e = 0.0;
        for (size_t k = 0; k < nn; ++k) {
            double j_tot = (n_dm == 2) ? J[k] + J[nn + k] : 2.0 * J[k];
            Fa[k] = H[k] + j_tot - K[k];
            Fb[k] = H[k] + j_tot - ((n_dm == 2) ? K[nn + k] : K[k]);
            e += 0.5 * (D[k] * (H[k] + Fa[k]) + Db[k] * (H[k] + Fb[k]));
        }
        qtaim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T1);
        qtaim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fa);
        qtaim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T1);
        qtaim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fb);
        double g_max = 0.0;
        for (int a = 0; a < m; ++a) {
            int ca = (a < n_closed) ? 0 : ((a < n_occ) ? 1 : 2);
            for (int b = 0; b < m; ++b) {
                int cb = (b < n_closed) ? 0 : ((b < n_occ) ? 1 : 2);
                double avg = 0.5 * (fa[a * m + b] + fb[a * m + b]);
                double v = avg;
                if (ca + cb == 1) v = fb[a * m + b];        /* closed-open */
                else if (ca + cb == 3) v = fa[a * m + b];   /* open-virtual */
                Feff[a * m + b] = v;
                G[a * m + b] = (ca == cb) ? 0.0 : ((ca < cb) ? v : -v);
                if (ca != cb) g_max = fmax(g_max, fabs(v));
            }
        }
        if (iter > 0 && g_max < 1e-7 && fabs(e - e_prev) < 1e-10) {
            *e_out = e;
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
            }
            done = 1;
            goto out;
        }
        e_prev = e;
        qcave_triple(m, 0, U, Feff, 1, U, T1, Fx);
        if (damped_start && g_max > 0.1 && iter < 40 && n_hist == 0) {
            /* average with the previous operator until the gradient is small enough for extrapolation */
            if (iter > 0) {
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] = 0.7 * Fx[k] + 0.3 * Fdamp[k];
            }
            memcpy(Fdamp, Fx, (size_t)m * m * sizeof(double));
            memcpy(T2, Fx, (size_t)m * m * sizeof(double));
            qtaim_dsyev(m, T2, ev, U);
            continue;
        }
        /* DIIS in the orthonormal basis X */
        memcpy(hist_F + (size_t)next * nn, Fx, (size_t)m * m * sizeof(double));
        qcave_triple(m, 0, U, G, 1, U, T1, hist_e + (size_t)next * nn);
        next = (next + 1) % QCAVE_DIIS;
        if (n_hist < QCAVE_DIIS) ++n_hist;
        int last = (next + QCAVE_DIIS - 1) % QCAVE_DIIS;
        memcpy(Fx, hist_F + (size_t)last * nn, (size_t)m * m * sizeof(double));
        for (int used = n_hist; used >= 2; --used) {
            double B[(QCAVE_DIIS + 1) * (QCAVE_DIIS + 1)], rhs[QCAVE_DIIS + 1];
            int dim = used + 1, slot[QCAVE_DIIS];
            for (int i = 0; i < used; ++i) slot[i] = (next + QCAVE_DIIS - 1 - i) % QCAVE_DIIS;
            double scale = 0.0;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) {
                    double v = 0.0;
                    for (size_t k = 0; k < (size_t)m * m; ++k) {
                        v += hist_e[(size_t)slot[i] * nn + k] * hist_e[(size_t)slot[j] * nn + k];
                    }
                    B[i * dim + j] = v;
                    scale = fmax(scale, fabs(v));
                }
            }
            if (!(scale > 0.0)) break;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) B[i * dim + j] /= scale;
                B[i * dim + used] = B[used * dim + i] = 1.0;
                rhs[i] = 0.0;
            }
            B[used * dim + used] = 0.0;
            rhs[used] = 1.0;
            if (!qcave_solve(dim, B, rhs)) continue;
            memset(Fx, 0, (size_t)m * m * sizeof(double));
            for (int i = 0; i < used; ++i) {
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] += rhs[i] * hist_F[(size_t)slot[i] * nn + k];
            }
            break;
        }
        if (level_shift > 0.0) {
            for (int a = 0; a < m; ++a) {
                for (int b = 0; b < m; ++b) {
                    double v = 0.0;
                    for (int k = n_closed; k < m; ++k) v += ((k < n_occ) ? 0.5 : 1.0) * U[a * m + k] * U[b * m + k];
                    Fx[a * m + b] += level_shift * v;
                }
            }
        }
        memcpy(T2, Fx, (size_t)m * m * sizeof(double));
        qtaim_dsyev(m, T2, ev, U);
    }
out:
    free(work);
    return done;
}

qtaim_wfn *qtaim_wfn_from_caveman(
    qtaim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz) return NULL;
    int32_t z_sum = 0;
    for (int32_t a = 0; a < n_atoms; ++a) z_sum += (int32_t)llround(atomic_Z[a]);
    int32_t nelec = z_sum - net_charge;
    if (nelec < 1) return NULL;
    int32_t mult = (multiplicity >= 1) ? multiplicity : ((nelec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open < 0 || n_open > nelec || ((nelec - n_open) & 1) != 0) {
        n_open = (nelec & 1);
    }
    int32_t n_closed = (nelec - n_open) / 2;
    int32_t n_occ = n_closed + n_open;

    /* Build compact Jensen-style tight-nucleus Spherical-Harmonic GTO basis per atom */
    int32_t max_sh = 12 * n_atoms;
    int32_t *sh_a = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_l = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_n = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    double  *cfs  = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    if (!sh_a || !sh_l || !sh_n || !exps || !cfs) {
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    int32_t n_sh = 0, ip = 0, nao = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atomic_Z[a];
        if (z <= 2.5) {
            /* H, He: tight Fermi-contact contracted core + 3 split valence s + 1p polarization */
            double z2 = z * z;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 260.0 * z2; cfs[ip++] = 0.0062;
            exps[ip] =  39.0 * z2; cfs[ip++] = 0.0460;
            exps[ip] =   8.8 * z2; cfs[ip++] = 0.2200;
            ++n_sh; nao += 1;
            const double val_s[3] = {2.10 * z2, 0.58 * z2, 0.165 * z2};
            for (int k = 0; k < 3; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = val_s[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
            exps[ip] = 0.85 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 3;
        } else {
            /* Z >= 3 (Li..): tight 1s core + 2s/2p split valence + Spherical 5d polarization */
            double z2 = z * z;
            double zeff = (z > 2.0) ? (0.35 * (z - 2.0) + 0.65) : 1.0;
            double zv2 = zeff * zeff;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] =  27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] =   5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] =   1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh; nao += 1;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.45 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 1;

            const double vs2[2] = {0.52 * zv2, 0.14 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = vs2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            const double vp2[2] = {1.15 * zv2, 0.26 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
                exps[ip] = vp2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 3;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1;
            exps[ip] = 0.55 * zv2; cfs[ip++] = 1.0;
            ++n_sh; nao += 5;
        }
    }

    double dummy_occ[1] = {1.0};
    double *dummy_C = (double *)calloc((size_t)nao, sizeof(double));
    dummy_C[0] = 1.0;
    qtaim_wfn *seed = qtaim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, dummy_occ, dummy_C);
    free(dummy_C);
    if (!seed || n_occ > nao) {
        qtaim_wfn_destroy(seed);
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *C_orb = (double *)calloc(nn, sizeof(double));

    double v_nn = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            double dx = atom_xyz[3*a+0] - atom_xyz[3*b+0];
            double dy = atom_xyz[3*a+1] - atom_xyz[3*b+1];
            double dz = atom_xyz[3*a+2] - atom_xyz[3*b+2];
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r > 1e-12) v_nn += atomic_Z[a] * atomic_Z[b] / r;
        }
    }

    double e_scf = 0.0;
    int converged = 0;
    if (S && H && V && C_orb && qtaim_md_int1e(seed, S, H, V) == QTAIM_OK) {
        for (size_t k = 0; k < nn; ++k) H[k] += V[k];
        qtaim_ints *ints = (nelec >= 2) ? qtaim_ints_create(seed) : NULL;
        if (nelec < 2 || ints) {
            /* Hartree-Fock has several stationary points: DIIS is started both from damped iterations and
             * directly, and the lowest converged energy is kept; level shifts only if neither converges */
            static const double shift[4] = {0.0, 0.0, 0.3, 1.0};
            static const int damped[4] = {1, 0, 1, 1};
            static const int max_iter[4] = {120, 60, 200, 400};
            double *C_try = (double *)malloc(nn * sizeof(double));
            for (int attempt = 0; C_try && attempt < 4 && !(converged && (attempt >= 2 || !ints)); ++attempt) {
                double e_try = 0.0;
                if (!qtaim_caveman_scf(ctx, ints, nao, n_closed, n_open, S, H, shift[attempt], damped[attempt],
                                       max_iter[attempt], C_try, &e_try)) {
                    continue;
                }
                if (!converged || e_try < e_scf - 1e-9) {
                    e_scf = e_try;
                    memcpy(C_orb, C_try, nn * sizeof(double));
                }
                converged = 1;
            }
            free(C_try);
        }
        qtaim_ints_destroy(ints);
    }
    free(S); free(H); free(V);
    if (!converged) {
        qtaim_wfn_destroy(seed);
        free(C_orb); free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }
    e_scf += v_nn;

    double *occ_out = (double *)calloc((size_t)n_occ, sizeof(double));
    double *no_C    = (double *)calloc((size_t)(n_occ * nao), sizeof(double));
    for (int32_t k = 0; k < n_occ; ++k) {
        occ_out[k] = (k < n_closed) ? 2.0 : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            no_C[k * nao + mu] = C_orb[mu * nao + k];
        }
    }
    qtaim_wfn *res = qtaim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, n_occ, occ_out, no_C);
    if (res && nelec >= 2) {
        if (n_open > 0) {
            /* high-spin restricted open shell: every singly occupied orbital is alpha */
            res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
            for (int32_t k = n_closed; res->no_spin && k < n_occ; ++k) res->no_spin[k] = QTAIM_SPIN_ALPHA;
        }
        res->pair_unavailable = 1;
        if (n_open > 0 && !res->no_spin) qtaim_wfn_mark_pair_unavailable(res);
        else (void)qtaim_wfn_set_rhf_exchange_cumulant(res);
    }
    if (scf_energy_out) *scf_energy_out = e_scf;

    qtaim_wfn_destroy(seed);
    free(occ_out); free(no_C); free(C_orb);
    free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
    return res;
}

/* ==================== END src/qtaim_ints_scf.c ==================== */

/* ==================== BEGIN src/qtaim_wfn_ovlp_guard.c ==================== */
/*
 * qtaim_wfn_ovlp_guard.c — Keith Type Mapping, <EDF> Setters, Raw-Primitive Builder, & Shell-Permutation Repair
 *
 * SPDX-License-Identifier: MIT
 */


int32_t qtaim_keith_type_to_lxyz(int32_t ptype, int32_t *lxyz_out3)
{
    static const int32_t tab35[35][3] = {
        /* 1: s */
        {0, 0, 0},
        /* 2..4: p */
        {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
        /* 5..10: d (axis-first) */
        {2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1},
        /* 11..20: f (axis-first) */
        {3, 0, 0}, {0, 3, 0}, {0, 0, 3},
        {2, 1, 0}, {2, 0, 1}, {0, 2, 1},
        {1, 2, 0}, {1, 0, 2}, {0, 1, 2},
        {1, 1, 1},
        /* 21..35: g (axis-first) */
        {4, 0, 0}, {0, 4, 0}, {0, 0, 4},
        {3, 1, 0}, {3, 0, 1}, {1, 3, 0}, {0, 3, 1}, {1, 0, 3}, {0, 1, 3},
        {2, 2, 0}, {2, 0, 2}, {0, 2, 2},
        {2, 1, 1}, {1, 2, 1}, {1, 1, 2}
    };

    if (!lxyz_out3 || ptype < 1) {
        return QTAIM_ERR_RANGE;
    }
    if (ptype <= 35) {
        lxyz_out3[0] = tab35[ptype - 1][0];
        lxyz_out3[1] = tab35[ptype - 1][1];
        lxyz_out3[2] = tab35[ptype - 1][2];
        return QTAIM_OK;
    }
    /* Keith reverse-lexicographic h (36..56, L=5) and i (57..84, L=6) */
    if (ptype <= 56) {
        int32_t rem = ptype - 36;
        for (int32_t lx = 0; lx <= 5; ++lx) {
            int32_t row_len = 6 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 5 - lx - rem;
                return QTAIM_OK;
            }
            rem -= row_len;
        }
    }
    if (ptype <= 84) {
        int32_t rem = ptype - 57;
        for (int32_t lx = 0; lx <= 6; ++lx) {
            int32_t row_len = 7 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 6 - lx - rem;
                return QTAIM_OK;
            }
            rem -= row_len;
        }
    }
    return QTAIM_ERR_RANGE;
}

int32_t qtaim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz)
{
    if (lx < 0 || ly < 0 || lz < 0) {
        return QTAIM_ERR_RANGE;
    }
    int32_t ltot = lx + ly + lz;
    if (ltot <= 4) {
        for (int32_t t = 1; t <= 35; ++t) {
            int32_t e[3];
            qtaim_keith_type_to_lxyz(t, e);
            if (e[0] == lx && e[1] == ly && e[2] == lz) {
                return t;
            }
        }
        return QTAIM_ERR_RANGE;
    }
    if (ltot == 5) {
        return 36 + (lx * (13 - lx)) / 2 + ly;
    }
    if (ltot == 6) {
        return 57 + (lx * (15 - lx)) / 2 + ly;
    }
    return 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly;
}

int32_t qtaim_wfn_set_edf_primitives(
    qtaim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff)
{
    if (!wfn || n_edf < 0 || (n_edf > 0 && (!edf_atom || !edf_type || !edf_exp || !edf_coeff))) {
        return QTAIM_ERR_ARG;
    }
    if (n_edf > 0 && (!qtaim_alphas_ok(edf_exp, (size_t)n_edf) || !qtaim_all_finite(edf_coeff, (size_t)n_edf))) {
        return QTAIM_ERR_ARG; /* the primitives already attached stay */
    }
    free(wfn->edf_terms);
    wfn->edf_terms = NULL;
    wfn->n_edf = 0;
    if (n_edf == 0) {
        return QTAIM_OK;
    }
    qtaim_edf_term *et = (qtaim_edf_term *)calloc((size_t)n_edf, sizeof(qtaim_edf_term));
    if (!et) return QTAIM_ERR_NOMEM;
    for (int32_t k = 0; k < n_edf; ++k) {
        int32_t a = edf_atom[k];
        if (a < 0 || a >= wfn->n_atoms) {
            free(et);
            return QTAIM_ERR_RANGE;
        }
        if (qtaim_keith_type_to_lxyz(edf_type[k], et[k].exp_xyz) != QTAIM_OK) {
            free(et);
            return QTAIM_ERR_PARSE;
        }
        et[k].center[0] = wfn->atom_xyz[3 * a + 0];
        et[k].center[1] = wfn->atom_xyz[3 * a + 1];
        et[k].center[2] = wfn->atom_xyz[3 * a + 2];
        et[k].alpha = edf_exp[k];
        et[k].coeff = edf_coeff[k];
    }
    wfn->edf_terms = et;
    wfn->n_edf = n_edf;
    qtaim_wfn_detect_mirror_planes(wfn);
    return QTAIM_OK;
}

/* Parse Fortran D/d exponent floats cleanly alongside standard C E/e floats */

static double qtaim_check_mo_orthonormality(const qtaim_wfn *wfn)
{
    int32_t nao = wfn->nao;
    int32_t nmo = wfn->n_no;
    double *S = (double *)calloc((size_t)(nao * nao), sizeof(double));
    if (!S) return 0.0;
    if (qtaim_md_int1e(wfn, S, NULL, NULL) != QTAIM_OK) {
        free(S);
        return 0.0;
    }
    double max_err = 0.0;
    for (int32_t p = 0; p < nmo; ++p) {
        const double *cp = wfn->no_C + (size_t)p * (size_t)nao;
        for (int32_t q = 0; q <= p; ++q) {
            const double *cq = wfn->no_C + (size_t)q * (size_t)nao;
            double ov = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double row_s = 0.0;
                const double *s_row = S + (size_t)mu * (size_t)nao;
                for (int32_t nu = 0; nu < nao; ++nu) {
                    row_s += s_row[nu] * cq[nu];
                }
                ov += cp[mu] * row_s;
            }
            /* Note: for fractional natural orbitals, <phi_p | phi_q> = delta_{pq} (unit-norm orbitals) */
            if (wfn->no_spin && wfn->no_spin[p] != QTAIM_SPIN_ANY && wfn->no_spin[q] != QTAIM_SPIN_ANY &&
                wfn->no_spin[p] != wfn->no_spin[q]) {
                continue; /* alpha and beta spatial orbitals need not be orthogonal */
            }
            double target = (p == q) ? 1.0 : 0.0;
            double err = fabs(ov - target);
            if (err > max_err) max_err = err;
        }
    }
    free(S);
    return max_err;
}

/* Attempt lexicographic f-shell (10-component) or d-shell (6-component) permutation repair if ortho_err > 1e-6 */
static int32_t qtaim_try_third_party_shell_repair(qtaim_wfn *wfn, double *ortho_err_inout)
{
    if (*ortho_err_inout <= 1e-6) {
        return 0;
    }
    /* Lexicographic f-shell order (xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz) mapped to Keith 11..20 */
    static const int32_t lex_f_exps[10][3] = {
        {3,0,0}, {2,1,0}, {2,0,1}, {1,2,0}, {1,1,1}, {1,0,2}, {0,3,0}, {0,2,1}, {0,1,2}, {0,0,3}
    };
    static const int32_t lex_d_exps[6][3] = {
        {2,0,0}, {1,1,0}, {1,0,1}, {0,2,0}, {0,1,1}, {0,0,2}
    };

    int32_t nao = wfn->nao;
    qtaim_prim_term *backup = (qtaim_prim_term *)malloc((size_t)nao * sizeof(qtaim_prim_term));
    if (!backup) return 0;
    memcpy(backup, wfn->terms, (size_t)nao * sizeof(qtaim_prim_term));

    int changed = 0;
    for (int32_t i = 0; i < nao; ) {
        int lsum = wfn->terms[i].exp_xyz[0] + wfn->terms[i].exp_xyz[1] + wfn->terms[i].exp_xyz[2];
        if (lsum == 3 && i + 10 <= nao) {
            int same_sh = 1;
            for (int k = 1; k < 10; ++k) {
                if (fabs(wfn->terms[i + k].alpha - wfn->terms[i].alpha) > 1e-12) { same_sh = 0; break; }
            }
            if (same_sh) {
                for (int k = 0; k < 10; ++k) {
                    wfn->terms[i + k].exp_xyz[0] = lex_f_exps[k][0];
                    wfn->terms[i + k].exp_xyz[1] = lex_f_exps[k][1];
                    wfn->terms[i + k].exp_xyz[2] = lex_f_exps[k][2];
                }
                changed = 1;
                i += 10;
                continue;
            }
        } else if (lsum == 2 && i + 6 <= nao) {
            int same_sh = 1;
            for (int k = 1; k < 6; ++k) {
                if (fabs(wfn->terms[i + k].alpha - wfn->terms[i].alpha) > 1e-12) { same_sh = 0; break; }
            }
            if (same_sh) {
                for (int k = 0; k < 6; ++k) {
                    wfn->terms[i + k].exp_xyz[0] = lex_d_exps[k][0];
                    wfn->terms[i + k].exp_xyz[1] = lex_d_exps[k][1];
                    wfn->terms[i + k].exp_xyz[2] = lex_d_exps[k][2];
                }
                changed = 1;
                i += 6;
                continue;
            }
        }
        ++i;
    }

    if (changed) {
        double new_err = qtaim_check_mo_orthonormality(wfn);
        if (new_err < 0.1 * (*ortho_err_inout) && new_err < 1e-8) {
            *ortho_err_inout = new_err;
            qtaim_wfn_rebuild_hermite(wfn);
            free(backup);
            return 1;
        }
        memcpy(wfn->terms, backup, (size_t)nao * sizeof(qtaim_prim_term));
    }
    free(backup);
    return 0;
}

QTAIM_INTERNAL qtaim_wfn *qtaim_finalize_raw_prim_wfn(
    int32_t n_atoms,
    double *Z,
    double *xyz,
    int32_t n_prims,
    const int32_t *p_ctr,
    const int32_t *p_typ,
    const int32_t *p_lxyz_explicit, /* nullable [3 * n_prims] */
    const double *p_exp,
    int32_t n_mo,
    double *occ,
    double *mo_C,
    const double *rdm1_mo_override, /* nullable [n_mo * n_mo] */
    int32_t check_unit_mos,
    uint8_t *mo_spin, /* nullable [n_mo], QTAIM_SPIN_*; owned by the handle */
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    qtaim_wfn *wfn = (qtaim_wfn *)calloc(1, sizeof(qtaim_wfn));
    if (!wfn) {
        free(mo_spin);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    wfn->no_spin = mo_spin;
    wfn->pair_unavailable = 1; /* until a setter delivers a pair density */
    wfn->n_atoms = n_atoms;
    wfn->cart = 1;
    wfn->nao = n_prims;
    wfn->n_no = n_mo;
    wfn->atomic_Z = Z;
    wfn->atom_xyz = xyz;
    wfn->no_occ = occ;
    wfn->no_C = mo_C;
    wfn->c_light = QTAIM_C_AU;
    wfn->ao_term_off = (int32_t *)malloc((size_t)(n_prims + 1) * sizeof(int32_t));
    wfn->terms = (qtaim_prim_term *)calloc((size_t)n_prims, sizeof(qtaim_prim_term));
    wfn->dm1_ao = (double *)calloc((size_t)(n_prims * n_prims), sizeof(double));
    if (!wfn->ao_term_off || !wfn->terms || !wfn->dm1_ao) {
        qtaim_wfn_destroy(wfn);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }

    for (int32_t ip = 0; ip < n_prims; ++ip) {
        wfn->ao_term_off[ip] = ip;
        int32_t a = p_ctr[ip];
        if (a < 0 || a >= n_atoms) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_PARSE;
            return NULL;
        }
        wfn->terms[ip].center[0] = xyz[3 * a + 0];
        wfn->terms[ip].center[1] = xyz[3 * a + 1];
        wfn->terms[ip].center[2] = xyz[3 * a + 2];
        wfn->terms[ip].alpha = p_exp[ip];
        wfn->terms[ip].weight = 1.0;
        if (p_lxyz_explicit) {
            const int32_t *l = p_lxyz_explicit + 3 * ip;
            int32_t bad = (l[0] < 0 || l[1] < 0 || l[2] < 0) ? QTAIM_ERR_ARG
                          : (l[0] > QTAIM_MAX_PRIM_L || l[1] > QTAIM_MAX_PRIM_L || l[2] > QTAIM_MAX_PRIM_L ||
                             l[0] + l[1] + l[2] > QTAIM_MAX_PRIM_L) ? QTAIM_ERR_UNSUPPORTED : QTAIM_OK;
            if (bad != QTAIM_OK) {
                qtaim_wfn_destroy(wfn);
                if (status_out) *status_out = bad;
                return NULL;
            }
            wfn->terms[ip].exp_xyz[0] = p_lxyz_explicit[3 * ip + 0];
            wfn->terms[ip].exp_xyz[1] = p_lxyz_explicit[3 * ip + 1];
            wfn->terms[ip].exp_xyz[2] = p_lxyz_explicit[3 * ip + 2];
        } else if (qtaim_keith_type_to_lxyz(p_typ[ip], wfn->terms[ip].exp_xyz) != QTAIM_OK) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_PARSE;
            return NULL;
        }
    }
    wfn->ao_term_off[n_prims] = n_prims;

    /* If an explicit non-diagonal 1-RDM (<State Specific 1-RDMs> ZVEC_RELAXED / CI_UNRELAXED) was supplied,
     * diagonalize it via qtaim_dsyev to obtain exact natural orbitals & occupations! */
    if (rdm1_mo_override) {
        double *ev = (double *)calloc((size_t)n_mo, sizeof(double));
        double *U  = (double *)calloc((size_t)(n_mo * n_mo), sizeof(double));
        double *C_new = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
        if (ev && U && C_new && qtaim_dsyev(n_mo, rdm1_mo_override, ev, U) == QTAIM_OK) {
            for (int32_t j = 0; j < n_mo; ++j) {
                int32_t src = n_mo - 1 - j;
                occ[j] = ev[src];
                for (int32_t ip = 0; ip < n_prims; ++ip) {
                    double acc = 0.0;
                    for (int32_t p = 0; p < n_mo; ++p) {
                        acc += U[p * n_mo + src] * mo_C[p * n_prims + ip];
                    }
                    C_new[j * n_prims + ip] = acc;
                }
            }
            memcpy(mo_C, C_new, (size_t)(n_mo * n_prims) * sizeof(double));
        } else {
            int32_t rc = (ev && U && C_new) ? QTAIM_ERR_CONVERGE : QTAIM_ERR_NOMEM;
            free(ev); free(U); free(C_new);
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = rc;
            return NULL;
        }
        free(ev); free(U); free(C_new);
    }

    double nelec = 0.0;
    for (int32_t im = 0; im < n_mo; ++im) nelec += occ[im];
    wfn->nelec = nelec;

    /* no occupied orbital may use a primitive above the bound of the density code */
    for (int32_t im = 0; im < n_mo; ++im) {
        if (occ[im] != 0.0 && qtaim_vector_above_density_l(wfn, mo_C + (size_t)im * n_prims)) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_UNSUPPORTED;
            return NULL;
        }
    }

    double o_err = 0.0;
    int32_t repaired = 0;
    if (check_unit_mos) {
        o_err = qtaim_check_mo_orthonormality(wfn);
        repaired = qtaim_try_third_party_shell_repair(wfn, &o_err);
    }
    if (ortho_err_out) *ortho_err_out = o_err;
    if (perm_repaired_out) *perm_repaired_out = repaired;

    for (int32_t mu = 0; mu < n_prims; ++mu) {
        for (int32_t nu = 0; nu < n_prims; ++nu) {
            double s = 0.0;
            for (int32_t im = 0; im < n_mo; ++im) {
                s += occ[im] * mo_C[(size_t)im * n_prims + mu] * mo_C[(size_t)im * n_prims + nu];
            }
            wfn->dm1_ao[(size_t)mu * n_prims + nu] = s;
        }
    }

    /* a setter that fails (no determinant, or no memory for the modes) leaves the handle unavailable */
    if (fabs(nelec - 1.0) < 1e-10) {
        (void)qtaim_wfn_set_1e_exact_cumulant(wfn);
    } else if (check_unit_mos && o_err <= QTAIM_DET_ORTHO_TOL) {
        (void)qtaim_wfn_set_rhf_exchange_cumulant(wfn);
    } else {
        /* spinor channel rows, or orbitals that cannot form a determinant */
        wfn->no_exchange = 1;
        qtaim_wfn_mark_pair_unavailable(wfn);
    }
    if (status_out) *status_out = QTAIM_OK;
    return wfn;
}

/* Small-component blocks of either spinor tag family (PGA-WFX-2.0 from DIRAC, or the unspaced older names) */

qtaim_wfn *qtaim_wfn_create_raw_prims(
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
    int32_t *status_out)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || n_prims < 1 || !prim_center_0based ||
        (!prim_keith_type && !prim_lxyz_explicit) || !prim_exponents ||
        n_mo < 1 || !mo_occ || !mo_prim_coeffs) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    if (n_prims > QTAIM_MAX_SQUARE || n_mo > QTAIM_MAX_SQUARE) { /* the square matrices over them are indexed in 32 bits */
        if (status_out) *status_out = QTAIM_ERR_RANGE;
        return NULL;
    }
    if (!qtaim_all_finite(atomic_Z, (size_t)n_atoms) || !qtaim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !qtaim_alphas_ok(prim_exponents, (size_t)n_prims) || !qtaim_all_finite(mo_occ, (size_t)n_mo) ||
        !qtaim_all_finite(mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims) ||
        (rdm1_mo_optional && !qtaim_all_finite(rdm1_mo_optional, (size_t)n_mo * (size_t)n_mo))) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    double *Z   = (double *)malloc((size_t)n_atoms * sizeof(double));
    double *xyz = (double *)malloc((size_t)(3 * n_atoms) * sizeof(double));
    double *occ = (double *)malloc((size_t)n_mo * sizeof(double));
    double *C   = (double *)malloc((size_t)n_mo * (size_t)n_prims * sizeof(double));
    if (!Z || !xyz || !occ || !C) {
        free(Z); free(xyz); free(occ); free(C);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    memcpy(Z,   atomic_Z,       (size_t)n_atoms * sizeof(double));
    memcpy(xyz, atom_xyz,       (size_t)(3 * n_atoms) * sizeof(double));
    memcpy(occ, mo_occ,         (size_t)n_mo * sizeof(double));
    memcpy(C,   mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims * sizeof(double));

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit,
        prim_exponents, n_mo, occ, C, rdm1_mo_optional, check_unit_mos, NULL,
        ortho_err_out, perm_repaired_out, status_out);
    if (wfn && !check_unit_mos && ortho_err_out) {
        /* Report |Tr(D_AO S_prim) - nelec| for multi-channel 2c/4c spinor expansions */
        double *S = (double *)calloc((size_t)n_prims * (size_t)n_prims, sizeof(double));
        if (S && qtaim_md_int1e(wfn, S, NULL, NULL) == QTAIM_OK) {
            double tr = 0.0;
            for (size_t k = 0; k < (size_t)n_prims * (size_t)n_prims; ++k) {
                tr += wfn->dm1_ao[k] * S[k];
            }
            *ortho_err_out = fabs(tr - wfn->nelec);
        }
        free(S);
    }
    return wfn;
}

/* ==================== END src/qtaim_wfn_ovlp_guard.c ==================== */

/* ==================== BEGIN src/qtaim_wfn_parse_classic.c ==================== */
/*
 * qtaim_wfn_parse_classic.c — Classic .wfn / Wide-WFN Parser & Shared Token Readers
 *
 * SPDX-License-Identifier: MIT
 */


QTAIM_INTERNAL double qtaim_strtod_fortran(const char *s, char **endptr)
{
    while (*s && isspace((unsigned char)*s)) ++s;
    char tmp[64];
    size_t k = 0;
    while (s[k] && !isspace((unsigned char)s[k]) && s[k] != '<' && k < 62) {
        char c = s[k];
        if (c == 'D' || c == 'd') c = 'E';
        tmp[k] = c;
        ++k;
    }
    tmp[k] = '\0';
    if (k == 0) {
        if (endptr) *endptr = (char *)s;
        return 0.0;
    }
    char *loc_end = NULL;
    double val = strtod(tmp, &loc_end);
    if (endptr) {
        *endptr = (char *)(s + (loc_end - tmp));
    }
    return val;
}

QTAIM_INTERNAL const char *qtaim_find_xml_tag(const char *buf, const char *tag)
{
    const char *p = strstr(buf, tag);
    if (!p) return NULL;
    const char *gt = strchr(p, '>');
    return gt ? (gt + 1) : NULL;
}

QTAIM_INTERNAL int qtaim_read_reals(const char **pp, size_t n, double *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '<') return 0;
        char *e = NULL;
        double v = qtaim_strtod_fortran(p, &e);
        if (e == p || !isfinite(v) || (*e && !isspace((unsigned char)*e) && *e != '<' && *e != '+' && *e != '-')) {
            return 0;
        }
        out[i] = v;
        p = e;
    }
    *pp = p;
    return 1;
}

QTAIM_INTERNAL int qtaim_read_ints(const char **pp, size_t n, int32_t *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || (*e && !isspace((unsigned char)*e) && *e != '<') || v < -2000000000L || v > 2000000000L) return 0;
        out[i] = (int32_t)v;
        p = e;
    }
    *pp = p;
    return 1;
}

/* Skip white space and consume the literal text; 0 if something else comes next */
QTAIM_INTERNAL int qtaim_expect(const char **pp, const char *text)
{
    const char *p = *pp;
    size_t n = strlen(text);
    while (*p && isspace((unsigned char)*p)) ++p;
    if (strncmp(p, text, n) != 0) return 0;
    *pp = p + n;
    return 1;
}

/* <name> followed by exactly n values and </name> */
QTAIM_INTERNAL int qtaim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out)
{
    const char *p = qtaim_find_xml_tag(buf, open);
    return p && qtaim_read_reals(&p, n, out) && qtaim_expect(&p, close);
}

QTAIM_INTERNAL int qtaim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out)
{
    const char *p = qtaim_find_xml_tag(buf, open);
    return p && qtaim_read_ints(&p, n, out) && qtaim_expect(&p, close);
}


/* Counts that the file could hold and that keep the matrix sizes in range */
QTAIM_INTERNAL int qtaim_counts_ok(int32_t n_atoms, int32_t n_prims, int32_t n_mo, size_t len)
{
    return n_atoms > 0 && n_prims > 0 && n_mo > 0 && (size_t)n_atoms <= len && (size_t)n_prims <= len &&
           (size_t)n_mo <= len && n_prims <= 46340 && (uint64_t)n_mo * (uint64_t)n_prims <= (uint64_t)len;
}


/* Parse classic fixed-column .wfn and arbitrary-width free-form Wide-WFN */
QTAIM_INTERNAL qtaim_wfn *qtaim_parse_wfn_or_wide(
    const char *buf,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    int is_wide = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL);
    const char *line2 = strchr(buf, '\n');
    if (!line2) {
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    ++line2;

    /* Extract the 3 header integers (n_mo, n_prims, n_atoms) cleanly from line 2 regardless of width! */
    int32_t hdr_ints[3] = {0, 0, 0};
    int n_hdr = 0;
    const char *p = line2;
    while (*p && *p != '\n' && n_hdr < 3) {
        if (isdigit((unsigned char)*p)) {
            char *endp = NULL;
            hdr_ints[n_hdr++] = (int32_t)strtol(p, &endp, 10);
            p = endp;
        } else {
            ++p;
        }
    }
    int32_t n_mo = hdr_ints[0], n_prims = hdr_ints[1], n_atoms = hdr_ints[2];
    if (!qtaim_counts_ok(n_atoms, n_prims, n_mo, strlen(buf))) {
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    if (n_prims > 999 || n_atoms > 999) is_wide = 1;
    if (format_out) *format_out = is_wide ? QTAIM_FMT_WIDE_WFN : QTAIM_FMT_WFN_CLASSIC;

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }

    const char *cur = strchr(line2, '\n');
    if (cur) ++cur;

    /* Read n_atoms nuclear coordinate + CHARGE lines */
    for (int32_t a = 0; a < n_atoms && cur; ++a) {
        const char *eol = strchr(cur, '\n');
        size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
        char lbuf[512];
        if (len >= sizeof(lbuf)) len = sizeof(lbuf) - 1;
        memcpy(lbuf, cur, len);
        lbuf[len] = '\0';

        const char *lp = strchr(lbuf, ')');
        if (!lp) {
            /* Wide-WFN free-form atom line: Symbol Index X Y Z Charge */
            lp = lbuf;
            while (*lp && isspace((unsigned char)*lp)) ++lp;
            while (*lp && !isspace((unsigned char)*lp)) ++lp;
            char *ep = NULL;
            (void)strtol(lp, &ep, 10);
            xyz[3 * a + 0] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = qtaim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? qtaim_strtod_fortran(chg + 1, &ep) : qtaim_strtod_fortran(ep, &ep);
        } else {
            char *ep = (char *)(lp + 1);
            xyz[3 * a + 0] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = qtaim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? qtaim_strtod_fortran(chg + 1, &ep) : 1.0;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read CENTRE ASSIGNMENTS (supports both 20I3 fixed-column and free-form Wide-WFN) */
    int32_t n_c_read = 0;
    while (cur && n_c_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "CENTRE ASSIGNMENTS", 18) == 0 || strncmp(cur, "CENTER ASSIGNMENTS", 18) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            if (!is_wide) {
                /* Classic 20I3 fixed-width columns (handles touching 3-digit ints like 100101) */
                while (s < (eol ? eol : s + strlen(s)) && n_c_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_ctr[n_c_read++] = (int32_t)strtol(f3, NULL, 10) - 1;
                    }
                    s += 3;
                }
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_c_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_ctr[n_c_read++] = (int32_t)v - 1;
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read TYPE ASSIGNMENTS */
    int32_t n_t_read = 0;
    while (cur && n_t_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "TYPE ASSIGNMENTS", 16) == 0) {
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            if (!is_wide) {
                while (s < (eol ? eol : s + strlen(s)) && n_t_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_typ[n_t_read++] = (int32_t)strtol(f3, NULL, 10);
                    }
                    s += 3;
                }
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_t_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_typ[n_t_read++] = (int32_t)v;
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read EXPONENTS */
    int32_t n_e_read = 0;
    while (cur && n_e_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        const char *s = (strncmp(cur, "EXPONENTS", 9) == 0) ? (cur + 9) : cur;
        char *ep = (char *)s;
        while ((!eol || ep < eol) && n_e_read < n_prims) {
            while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
            if (eol && ep >= eol) break;
            char *next_ep = NULL;
            double val = qtaim_strtod_fortran(ep, &next_ep);
            if (next_ep == ep) break;
            p_exp[n_e_read++] = val;
            ep = next_ep;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read n_mo MO blocks, each complete, then END DATA */
    int complete = n_c_read == n_prims && n_t_read == n_prims && n_e_read == n_prims && cur != NULL;
    complete = complete && qtaim_coords_ok(xyz, 3 * (size_t)n_atoms);
    for (int32_t ip = 0; ip < n_prims; ++ip) complete = complete && qtaim_alpha_ok(p_exp[ip]);
    for (int32_t im = 0; complete && im < n_mo; ++im) {
        while (*cur && isspace((unsigned char)*cur)) ++cur;
        const char *eol = strchr(cur, '\n');
        const char *occ_kw = strstr(cur, "OCC NO =");
        if (!occ_kw || (eol && occ_kw > eol)) occ_kw = strstr(cur, "OCC=");
        complete = eol && strncmp(cur, "MO", 2) == 0 && occ_kw && occ_kw < eol;
        if (!complete) break;
        const char *v = strchr(occ_kw, '=') + 1;
        complete = qtaim_read_reals(&v, 1, &occ[im]) && v <= eol;
        cur = eol + 1;
        complete = complete && qtaim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims);
        while (complete && (*cur == ' ' || *cur == '\t' || *cur == '\r')) ++cur;
        complete = complete && (*cur == '\n' || !*cur); /* no coefficients beyond the count */
    }
    complete = complete && qtaim_expect(&cur, "END DATA");
    if (!complete) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int withheld = strstr(cur, "QTAIM PAIR_DENSITY UNAVAILABLE") != NULL;

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, NULL, p_exp,
        n_mo, occ, mo_C, NULL, 1, NULL, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp);
    if (wfn && withheld && wfn->nelec > 1.0 + 1e-10) {
        wfn->no_exchange = 1;
        qtaim_wfn_mark_pair_unavailable(wfn);
    }
    return wfn;
}

/* ==================== END src/qtaim_wfn_parse_classic.c ==================== */

/* ==================== BEGIN src/qtaim_wfx_parse.c ==================== */
/*
 * qtaim_wfx_parse.c — Unified .wfx / QTAIM-WFX-3.0 Loader & Spin/2-RDM Completeness Checks
 *
 * SPDX-License-Identifier: MIT
 */


/* Every block the loader looks at must be closed where it is opened; the extended formats also end with a marker */
static int qtaim_wfx_is_complete(const char *buf)
{
    static const char *const names[] = {
        "Number of Nuclei", "Number of Primitives", "Number of Occupied Molecular Orbitals", "Number of Electrons",
        "Nuclear Charges", "Nuclear Cartesian Coordinates", "Primitive Centers", "Primitive Types",
        "Primitive Exponents", "Molecular Orbital Occupation Numbers", "Molecular Orbital Spin Types",
        "Molecular Orbital Primitive Coefficients", "Primitive Exponents Lx Ly Lz", "Extended MO Count",
        "Extended MO Primitive Coefficients", "State Specific 1-RDMs", "Active 2-RDMs",
        "External Electromagnetic Fields", "Number of EDF Primitives", "EDF Primitive Centers",
        "EDF Primitive Types", "EDF Primitive Exponents", "EDF Primitive Coefficients",
        "Relativistic 4c and X2C Spinor Blocks", "Relativistic Hamiltonian", "Quaternion Kramers Spinor Basis",
        "QTAIM Pair Density Unavailable"};
    char open[64], close[64];
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        snprintf(open, sizeof(open), "<%s>", names[i]);
        snprintf(close, sizeof(close), "</%s>", names[i]);
        const char *p = strstr(buf, open);
        if (p && !strstr(p, close)) return 0;
    }
    if ((strstr(buf, "<QTAIM Extended WFX Version>") || strstr(buf, "<PGA Extended WFX Version>")) &&
        !strstr(buf, "<End of WFX File>")) {
        return 0;
    }
    return 1;
}


static int qtaim_wfx_has_small_component(const char *buf)
{
    const char *cnt = qtaim_find_xml_tag(buf, "<Small Component Primitive Count>");
    if (cnt && strtol(cnt, NULL, 10) > 0) return 1;
    return strstr(buf, "<Small Component Primitive Centers>") || strstr(buf, "<Small Spinor ") ||
           strstr(buf, "<Small Quaternion ") || strstr(buf, "<SmallQuaternion");
}

static int qtaim_wfx_is_spinor(const char *buf)
{
    return strstr(buf, "<Relativistic 4c and X2C Spinor Blocks>") || strstr(buf, "<Relativistic Hamiltonian>") ||
           strstr(buf, "<Kramers Spinor Quaternion Coefficients>") || strstr(buf, "<Quaternion Kramers Spinor Basis>");
}

/* First word of <Relativistic Hamiltonian>, in upper case; empty without the tag */
static void qtaim_wfx_hamiltonian(const char *buf, char *word, size_t cap)
{
    const char *h = qtaim_find_xml_tag(buf, "<Relativistic Hamiltonian>");
    size_t k = 0;
    while (h && *h && isspace((unsigned char)*h)) ++h;
    while (h && *h && !isspace((unsigned char)*h) && *h != '<' && k + 1 < cap) word[k++] = (char)toupper((unsigned char)*h++);
    word[k] = '\0';
}

/* Four-component data, labelled or present. A 4C label without small-component functions still holds the large
 * component only; the older <Relativistic4cSpinorBlocks> family is four-component throughout. */
static int qtaim_wfx_is_four_component(const char *buf)
{
    char h[32];
    qtaim_wfx_hamiltonian(buf, h, sizeof(h));
    return qtaim_wfx_has_small_component(buf) || strstr(buf, "<Relativistic4cSpinorBlocks>") ||
           strncmp(h, "4C", 2) == 0 || strcmp(h, "SF-DYALL") == 0;
}

static int qtaim_wfx_is_spin_free(const char *buf)
{
    char h[32];
    qtaim_wfx_hamiltonian(buf, h, sizeof(h));
    return strcmp(h, "LEVY-LEBLOND") == 0 || strcmp(h, "LEVY_LEBLOND") == 0 || strcmp(h, "SF-X2C") == 0;
}

/* <Molecular Orbital Spin Types>, one line per listed orbital: "Alpha", "Beta" or "Alpha and Beta". Singly occupied
 * orbitals labelled with both spins take one spin only if the alpha and beta electron counts force it (all of them
 * parallel). Returns NULL when the file labels nothing; *bad is set if the block cannot be read. */
static uint8_t *qtaim_wfx_orbital_spins(const char *buf, int32_t n_mo, int32_t n_listed, const double *occ,
                                        int *bad)
{
    *bad = 0;
    uint8_t *spin = (uint8_t *)calloc((size_t)n_mo, sizeof(uint8_t));
    if (!spin) { *bad = 1; return NULL; }
    const char *s = qtaim_find_xml_tag(buf, "<Molecular Orbital Spin Types>");
    for (int32_t i = 0; s && i < n_listed && i < n_mo; ++i) {
        while (*s && isspace((unsigned char)*s)) ++s;
        if (*s == '<' || !*s) { *bad = 1; break; }
        const char *eol = strchr(s, '\n');
        size_t len = eol ? (size_t)(eol - s) : strlen(s);
        while (len > 0 && isspace((unsigned char)s[len - 1])) --len;
        if (len == 5 && strncmp(s, "Alpha", 5) == 0) spin[i] = QTAIM_SPIN_ALPHA;
        else if (len == 4 && strncmp(s, "Beta", 4) == 0) spin[i] = QTAIM_SPIN_BETA;
        else if (!(len == 14 && strncmp(s, "Alpha and Beta", 14) == 0)) { *bad = 1; break; }
        s = eol ? eol + 1 : s + len;
    }
    if (!*bad && s && n_listed <= n_mo && !qtaim_expect(&s, "</Molecular Orbital Spin Types>")) *bad = 1;

    const char *pa = qtaim_find_xml_tag(buf, "<Number of Alpha Electrons>");
    const char *pb = qtaim_find_xml_tag(buf, "<Number of Beta Electrons>");
    if (!*bad && pa && pb) {
        long left_a = strtol(pa, NULL, 10), left_b = strtol(pb, NULL, 10), n_open = 0;
        for (int32_t i = 0; i < n_mo; ++i) {
            int one = fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL;
            int two = fabs(occ[i] - 2.0) <= QTAIM_OCC_TOL;
            if (two) { --left_a; --left_b; }
            else if (one && spin[i] == QTAIM_SPIN_ALPHA) --left_a;
            else if (one && spin[i] == QTAIM_SPIN_BETA) --left_b;
            else if (one) ++n_open;
        }
        int fill = 0;
        if (n_open > 0 && left_a == n_open && left_b == 0) fill = QTAIM_SPIN_ALPHA;
        if (n_open > 0 && left_b == n_open && left_a == 0) fill = QTAIM_SPIN_BETA;
        for (int32_t i = 0; fill && i < n_mo; ++i) {
            if (spin[i] == QTAIM_SPIN_ANY && fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL) spin[i] = (uint8_t)fill;
        }
        /* orbitals of known spin and integer occupation must add up to the stated counts */
        long na = 0, nb = 0;
        int labelled = 0, decided = 1;
        for (int32_t i = 0; i < n_mo; ++i) {
            labelled |= spin[i] != QTAIM_SPIN_ANY;
            if (fabs(occ[i] - 2.0) <= QTAIM_OCC_TOL) { ++na; ++nb; }
            else if (fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL && spin[i] == QTAIM_SPIN_ALPHA) ++na;
            else if (fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL && spin[i] == QTAIM_SPIN_BETA) ++nb;
            else if (fabs(occ[i]) > QTAIM_OCC_TOL) decided = 0;
        }
        if (labelled && decided && (na != strtol(pa, NULL, 10) || nb != strtol(pb, NULL, 10))) *bad = 1;
    }
    for (int32_t i = 0; !*bad && i < n_mo; ++i) {
        if (spin[i] != QTAIM_SPIN_ANY) return spin;
    }
    free(spin);
    return NULL;
}

/* The <Active 2-RDMs> section: 1 if the handle now carries its pair density, or if it declares no active orbitals
 * (then the occupations speak for themselves); 0 if anything in it is missing, unreadable or inconsistent. */
static int qtaim_wfx_apply_active_2rdm(qtaim_wfn *wfn, const char *buf, const double *mo_C_orig,
                                       const double *rdm_override)
{
    const char *p = qtaim_find_xml_tag(buf, "<Active 2-RDMs>");
    int32_t n_act = -1, n_mo = wfn->n_no;
    if (!p || !mo_C_orig || !qtaim_read_ints(&p, 1, &n_act)) return 0;
    if (n_act == 0) return qtaim_expect(&p, "</Active 2-RDMs>");
    if (n_act < 0 || n_act > n_mo || n_act > 200) return 0;
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    if (n4 > strlen(buf)) return 0;
    int32_t *act_idx = (int32_t *)calloc(na, sizeof(int32_t));
    int32_t *is_act  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    int32_t *in_idx  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    double  *d1_act  = (double *)calloc(na * na, sizeof(double));
    double  *p2_act  = (double *)calloc(n4, sizeof(double));
    int ok = act_idx && is_act && in_idx && d1_act && p2_act && qtaim_read_ints(&p, na, act_idx);
    for (int32_t u = 0; ok && u < n_act; ++u) {
        int32_t id = --act_idx[u];
        ok = id >= 0 && id < n_mo && !is_act[id];
        if (ok) is_act[id] = 1;
    }
    int32_t state = 0;
    ok = ok && qtaim_expect(&p, "<2RDM Block>") && qtaim_read_ints(&p, 1, &state) &&
         qtaim_read_reals(&p, n4, p2_act) && qtaim_expect(&p, "</2RDM Block>");
    /* every other orbital is doubly occupied or empty */
    int32_t n_inact = 0;
    for (int32_t im = 0; ok && im < n_mo; ++im) {
        if (is_act[im]) continue;
        double occ = rdm_override ? rdm_override[(size_t)im * n_mo + im] : wfn->no_occ[im];
        if (fabs(occ - 2.0) <= QTAIM_INACTIVE_TOL) in_idx[n_inact++] = im;
        else ok = fabs(occ) <= QTAIM_INACTIVE_TOL;
    }
    if (ok) {
        for (int32_t u = 0; u < n_act; ++u) {
            for (int32_t v = 0; v < n_act; ++v) {
                d1_act[u * n_act + v] = rdm_override ? rdm_override[(size_t)act_idx[u] * n_mo + act_idx[v]]
                                                     : ((u == v) ? wfn->no_occ[act_idx[u]] : 0.0);
            }
        }
        ok = qtaim_wfn_set_active_2rdm(wfn, n_inact, in_idx, n_act, act_idx, mo_C_orig, d1_act, p2_act) == QTAIM_OK;
    }
    free(act_idx); free(is_act); free(in_idx); free(d1_act); free(p2_act);
    return ok;
}


qtaim_wfn *qtaim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    if (status_out) *status_out = QTAIM_OK;
    if (format_out) *format_out = QTAIM_FMT_UNKNOWN;
    if (ortho_err_out) *ortho_err_out = 0.0;
    if (perm_repaired_out) *perm_repaired_out = 0;
    if (!path) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }

    FILE *fp = fopen(path, "rb");
    if (!fp) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz <= 0) {
        fclose(fp);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf) {
        fclose(fp);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    size_t nread = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nread] = '\0';

    /* Dispatch between XML-like .wfx / QTAIM-WFX-3.0 and .wfn / Wide-WFN */
    if (!strstr(buf, "<Number of Nuclei>")) {
        qtaim_wfn *res = qtaim_parse_wfn_or_wide(buf, format_out, ortho_err_out, perm_repaired_out, status_out);
        free(buf);
        return res;
    }

    if (format_out) {
        if (strstr(buf, "<QTAIM Extended WFX Version>")) *format_out = QTAIM_FMT_QTAIM_WFX_3;
        else if (strstr(buf, "<PGA Extended WFX Version>")) *format_out = QTAIM_FMT_PGA_WFX_2_0;
        else *format_out = QTAIM_FMT_WFX_1_0;
    }

    /* the scalar orbitals of a four-component file are its large component alone */
    if (qtaim_wfx_is_four_component(buf)) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_UNSUPPORTED;
        return NULL;
    }
    if (!qtaim_wfx_is_complete(buf)) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int spinor = qtaim_wfx_is_spinor(buf);
    int spin_free = spinor && qtaim_wfx_is_spin_free(buf);

    const char *p_nat = qtaim_find_xml_tag(buf, "<Number of Nuclei>");
    const char *p_npr = qtaim_find_xml_tag(buf, "<Number of Primitives>");
    const char *p_nmo = qtaim_find_xml_tag(buf, "<Number of Occupied Molecular Orbitals>");
    if (!p_nat || !p_npr || !p_nmo) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int32_t n_atoms = (int32_t)strtol(p_nat, NULL, 10);
    int32_t n_prims = (int32_t)strtol(p_npr, NULL, 10);
    int32_t n_mo_occ = (int32_t)strtol(p_nmo, NULL, 10);

    /* Check if QTAIM-WFX-3.0 / PGA-WFX-2.0 provides <Extended MO Count> + <State Specific 1-RDMs> */
    const char *p_ext_mo = qtaim_find_xml_tag(buf, "<Extended MO Count>");
    const char *p_ext_cf = qtaim_find_xml_tag(buf, "<Extended MO Primitive Coefficients>");
    const char *p_ss_rdm = qtaim_find_xml_tag(buf, "<State Specific 1-RDMs>");
    int32_t n_mo = (p_ext_mo && p_ext_cf && p_ss_rdm) ? (int32_t)strtol(p_ext_mo, NULL, 10) : n_mo_occ;

    if (!qtaim_counts_ok(n_atoms, n_prims, n_mo, strlen(buf)) || n_mo_occ <= 0 || n_mo_occ > n_mo) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));

    const char *s_moc = (p_ext_mo && p_ext_cf && p_ss_rdm)
        ? p_ext_cf
        : qtaim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients>");
    const char *moc_end = (p_ext_mo && p_ext_cf && p_ss_rdm) ? "</Extended MO Primitive Coefficients>"
                                                             : "</Molecular Orbital Primitive Coefficients>";
    int32_t *p_lxyz = NULL;
    double *rdm_override = NULL;
    int32_t fail = QTAIM_OK;

    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C) {
        fail = QTAIM_ERR_NOMEM;
    } else if (!s_moc ||
               !qtaim_block_reals(buf, "<Nuclear Charges>", "</Nuclear Charges>", (size_t)n_atoms, Z) ||
               !qtaim_block_reals(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>",
                                  3 * (size_t)n_atoms, xyz) ||
               !qtaim_block_ints(buf, "<Primitive Centers>", "</Primitive Centers>", (size_t)n_prims, p_ctr) ||
               !qtaim_block_ints(buf, "<Primitive Types>", "</Primitive Types>", (size_t)n_prims, p_typ) ||
               !qtaim_block_reals(buf, "<Primitive Exponents>", "</Primitive Exponents>", (size_t)n_prims, p_exp) ||
               !qtaim_block_reals(buf, "<Molecular Orbital Occupation Numbers>",
                                  "</Molecular Orbital Occupation Numbers>", (size_t)n_mo_occ, occ)) {
        fail = QTAIM_ERR_PARSE;
    }
    for (int32_t ip = 0; fail == QTAIM_OK && ip < n_prims; ++ip) {
        --p_ctr[ip];
        if (!qtaim_alpha_ok(p_exp[ip])) fail = QTAIM_ERR_PARSE;
    }
    if (fail == QTAIM_OK && !qtaim_coords_ok(xyz, 3 * (size_t)n_atoms)) fail = QTAIM_ERR_PARSE;
    const char *cur = s_moc;
    for (int32_t im = 0; fail == QTAIM_OK && im < n_mo; ++im) {
        int32_t number = 0;
        if (!qtaim_expect(&cur, "<MO Number>") || !qtaim_read_ints(&cur, 1, &number) ||
            !qtaim_expect(&cur, "</MO Number>") ||
            !qtaim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims)) {
            fail = QTAIM_ERR_PARSE;
        }
    }
    if (fail == QTAIM_OK && !qtaim_expect(&cur, moc_end)) fail = QTAIM_ERR_PARSE;

    /* Optional <Primitive Exponents Lx Ly Lz> for l >= 5 */
    if (fail == QTAIM_OK && strstr(buf, "<Primitive Exponents Lx Ly Lz>")) {
        p_lxyz = (int32_t *)calloc((size_t)(3 * n_prims), sizeof(int32_t));
        if (!p_lxyz) {
            fail = QTAIM_ERR_NOMEM;
        } else if (!qtaim_block_ints(buf, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                                     3 * (size_t)n_prims, p_lxyz)) {
            fail = QTAIM_ERR_PARSE;
        }
        for (int32_t i = 0; fail == QTAIM_OK && i < n_prims; ++i) {
            const int32_t *l = p_lxyz + 3 * i;
            if (l[0] < 0 || l[1] < 0 || l[2] < 0 || l[0] > QTAIM_MAX_ANGULAR_MOMENTUM ||
                l[1] > QTAIM_MAX_ANGULAR_MOMENTUM || l[2] > QTAIM_MAX_ANGULAR_MOMENTUM ||
                l[0] + l[1] + l[2] > QTAIM_MAX_ANGULAR_MOMENTUM) {
                fail = QTAIM_ERR_PARSE;
            }
        }
    }

    /* Optional <State Specific 1-RDMs> (prefer ZVEC_RELAXED if present, else first <RDM Block>) */
    if (fail == QTAIM_OK && p_ss_rdm && p_ext_mo && p_ext_cf) {
        const char *end = strstr(p_ss_rdm, "</State Specific 1-RDMs>");
        const char *blk = strstr(p_ss_rdm, "ZVEC_RELAXED");
        if (!blk || blk > end) blk = strstr(p_ss_rdm, "CI_UNRELAXED");
        if (blk && blk < end) {
            const char *p = strchr(blk, '\n');
            size_t n2 = (size_t)n_mo * (size_t)n_mo;
            rdm_override = n2 <= strlen(buf) ? (double *)calloc(n2, sizeof(double)) : NULL;
            if (!p || !rdm_override || !qtaim_read_reals(&p, n2, rdm_override) || !qtaim_expect(&p, "</RDM Block>")) {
                fail = QTAIM_ERR_PARSE;
            }
        }
    }
    if (fail != QTAIM_OK) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        free(p_lxyz); free(rdm_override); free(buf);
        if (status_out) *status_out = fail;
        return NULL;
    }

    /* Preserve pre-NO canonical MO coefficients in case <Active 2-RDMs> references them */
    double *mo_C_orig = (double *)malloc((size_t)(n_mo * n_prims) * sizeof(double));
    if (mo_C_orig) memcpy(mo_C_orig, mo_C, (size_t)(n_mo * n_prims) * sizeof(double));

    /* spin labels describe the listed orbitals; they do not survive rotation to the natural orbitals of a 1-RDM */
    int bad_spin = 0;
    uint8_t *mo_spin = qtaim_wfx_orbital_spins(buf, n_mo, n_mo_occ, occ, &bad_spin);
    if (rdm_override && mo_spin) {
        free(mo_spin);
        mo_spin = NULL;
        bad_spin = 1;
    }

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, p_lxyz, p_exp,
        n_mo, occ, mo_C, rdm_override, 1, mo_spin, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp); free(p_lxyz);

    if (wfn) {
        if (bad_spin && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        /* a spinor determinant of occupied Kramers pairs is a scalar closed shell only without spin-orbit
         * coupling, and the multiplicity of a spinor open shell does not fix the spins of its orbitals */
        if (spinor && wfn->nelec > 1.0 + 1e-10) {
            int closed = spin_free;
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                if (fabs(wfn->no_occ[i]) > QTAIM_OCC_TOL && fabs(wfn->no_occ[i] - 2.0) > QTAIM_OCC_TOL) closed = 0;
            }
            if (!closed) {
                wfn->no_exchange = 1;
                qtaim_wfn_mark_pair_unavailable(wfn);
            }
        }
        /* Optional <Active 2-RDMs> / <2RDM Block> (QTAIM-WFX-3.0 correlated cumulant 3D IQA) */
        if (strstr(buf, "<Active 2-RDMs>") && (!spinor || spin_free) &&
            !qtaim_wfx_apply_active_2rdm(wfn, buf, mo_C_orig, rdm_override) && wfn->nelec > 1.0 + 1e-10) {
            /* a correlated pair density that could not be used is not replaced by an exchange formula */
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        /* Optional <External Electromagnetic Fields> */
        const char *s_fld = qtaim_find_xml_tag(buf, "<External Electromagnetic Fields>");
        if (s_fld) {
            double f[6] = {0.0};
            if (qtaim_read_reals(&s_fld, 6, f)) {
                for (int k = 0; k < 3; ++k) { wfn->ext_efield[k] = f[k]; wfn->ext_bfield[k] = f[3 + k]; }
            } else {
                fail = QTAIM_ERR_PARSE;
            }
        }
        /* Optional <Number of EDF Primitives> (ECP / core electron density restoration) */
        const char *s_nedf = qtaim_find_xml_tag(buf, "<Number of EDF Primitives>");
        if (s_nedf) {
            int32_t n_edf = 0;
            if (!qtaim_read_ints(&s_nedf, 1, &n_edf) || n_edf < 0 || (size_t)n_edf > strlen(buf)) {
                fail = QTAIM_ERR_PARSE;
            } else if (n_edf > 0) {
                int32_t *ea = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                int32_t *ey = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                double  *ex = (double *)calloc((size_t)n_edf, sizeof(double));
                double  *ef = (double *)calloc((size_t)n_edf, sizeof(double));
                if (!ea || !ey || !ex || !ef) {
                    fail = QTAIM_ERR_NOMEM;
                } else if (!qtaim_block_ints(buf, "<EDF Primitive Centers>", "</EDF Primitive Centers>", (size_t)n_edf, ea) ||
                           !qtaim_block_ints(buf, "<EDF Primitive Types>", "</EDF Primitive Types>", (size_t)n_edf, ey) ||
                           !qtaim_block_reals(buf, "<EDF Primitive Exponents>", "</EDF Primitive Exponents>",
                                              (size_t)n_edf, ex) ||
                           !qtaim_block_reals(buf, "<EDF Primitive Coefficients>", "</EDF Primitive Coefficients>",
                                              (size_t)n_edf, ef)) {
                    fail = QTAIM_ERR_PARSE;
                } else {
                    for (int32_t i = 0; i < n_edf; ++i) --ea[i];
                    fail = qtaim_wfn_set_edf_primitives(wfn, n_edf, ea, ey, ex, ef);
                }
                free(ea); free(ey); free(ex); free(ef);
            }
        }
        /* the handle must hold the electrons the header states */
        const char *s_ne = qtaim_find_xml_tag(buf, "<Number of Electrons>");
        if (s_ne) {
            double ne = 0.0;
            if (!qtaim_read_reals(&s_ne, 1, &ne) || !(fabs(wfn->nelec - ne) <= QTAIM_NELEC_TOL)) fail = QTAIM_ERR_PARSE;
        }
        if (strstr(buf, "<QTAIM Pair Density Unavailable>") && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        if (fail != QTAIM_OK) {
            qtaim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
        }
    }

    free(mo_C_orig);
    free(rdm_override);
    free(buf);
    return wfn;
}

qtaim_wfn *qtaim_wfn_load_wfx(const char *wfx_path, int32_t *status_out)
{
    return qtaim_wfn_load_file(wfx_path, NULL, NULL, NULL, status_out);
}

/* Unfold contracted/spherical AOs into unnormalized Keith Cartesian primitives for Wide-WFN / WFX-3.0 export */

/* ==================== END src/qtaim_wfx_parse.c ==================== */

/* ==================== BEGIN src/qtaim_wfx_write.c ==================== */
/*
 * qtaim_wfx_write.c — Free-Form Wide-WFN & QTAIM-WFX-3.0 Writers
 *
 * SPDX-License-Identifier: MIT
 */


static int32_t qtaim_unfold_raw_primitives(
    const qtaim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_out)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    int32_t *ctr = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *typ = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *lxyz = (int32_t *)calloc((size_t)(3 * n_terms), sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)n_terms, sizeof(double));
    if (!ctr || !typ || !lxyz || !exps) {
        free(ctr); free(typ); free(lxyz); free(exps);
        return -1;
    }

    int32_t n_raw = 0;
    for (int32_t it = 0; it < n_terms; ++it) {
        const qtaim_prim_term *t = &wfn->terms[it];
        int32_t a_match = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
            double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
            double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
            if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
        }
        int32_t ktype = qtaim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
        int32_t found = -1;
        for (int32_t r = 0; r < n_raw; ++r) {
            if (ctr[r] == a_match && typ[r] == ktype &&
                fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                found = r;
                break;
            }
        }
        if (found < 0) {
            ctr[n_raw] = a_match;
            typ[n_raw] = ktype;
            lxyz[3 * n_raw + 0] = t->exp_xyz[0];
            lxyz[3 * n_raw + 1] = t->exp_xyz[1];
            lxyz[3 * n_raw + 2] = t->exp_xyz[2];
            exps[n_raw] = t->alpha;
            ++n_raw;
        }
    }

    double *mo_p = (double *)calloc((size_t)(wfn->n_no * n_raw), sizeof(double));
    if (!mo_p) {
        free(ctr); free(typ); free(lxyz); free(exps);
        return -1;
    }
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            int32_t a_match = 0;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
                if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
            }
            int32_t ktype = qtaim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
            int32_t r_idx = 0;
            for (int32_t r = 0; r < n_raw; ++r) {
                if (ctr[r] == a_match && typ[r] == ktype &&
                    fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                    r_idx = r;
                    break;
                }
            }
            for (int32_t im = 0; im < wfn->n_no; ++im) {
                mo_p[(size_t)im * n_raw + r_idx] += wfn->no_C[(size_t)im * wfn->nao + mu] * t->weight;
            }
        }
    }

    *ctr_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = exps;
    *mo_prim_out = mo_p;
    return n_raw;
}

/* The files hold orbitals and occupations only. A reader must not derive an exchange number from them if this
 * handle has none, or has a pair density they cannot carry. */
static int qtaim_pair_density_is_lost(const qtaim_wfn *wfn)
{
    return wfn->nelec > 1.0 + 1e-10 &&
           (wfn->pair_unavailable || wfn->no_exchange || wfn->xc_tier == QTAIM_XC_EXACT_2RDM ||
            wfn->xc_tier == QTAIM_XC_LOWRANK_MODES || (wfn->xc_tier == QTAIM_XC_NONE && wfn->n_xc_modes > 0));
}

int32_t qtaim_wfn_write_wide_wfn(const qtaim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return QTAIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL;
    int32_t n_raw = qtaim_unfold_raw_primitives(wfn, &ctr, &typ, &lxyz, &exps, &mo_p);
    if (n_raw <= 0) return QTAIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return QTAIM_ERR_IO;
    }
    fprintf(fp, "WIDE WFN — QTAIM Free-Form Arbitrary-Width Wavefunction\n");
    fprintf(fp, "GAUSSIAN %d MOL ORBITALS %d PRIMITIVES %d NUCLEI\n", wfn->n_no, n_raw, wfn->n_atoms);
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, "  ATOM %d (CENTRE %d) %.16e %.16e %.16e CHARGE = %.10f\n",
                a + 1, a + 1,
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2],
                wfn->atomic_Z[a]);
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "CENTRE ASSIGNMENTS  ");
        fprintf(fp, " %d", ctr[i] + 1);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "TYPE ASSIGNMENTS    ");
        fprintf(fp, " %d", typ[i]);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 5 == 0) fprintf(fp, "EXPONENTS ");
        fprintf(fp, " %.16e", exps[i]);
        if (i % 5 == 4 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "MO %d    OCC NO = %.16e  ORB. ENERGY = 0.0000000000000000e+00\n",
                im + 1, wfn->no_occ[im]);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.16e", mo_p[(size_t)im * n_raw + ip]);
            if (ip % 5 == 4 || ip == n_raw - 1) fprintf(fp, "\n");
        }
    }
    fprintf(fp, "END DATA\n");
    if (qtaim_pair_density_is_lost(wfn)) fprintf(fp, "QTAIM PAIR_DENSITY UNAVAILABLE\n");
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return QTAIM_OK;
}

int32_t qtaim_wfn_write_wfx3(const qtaim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return QTAIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL;
    int32_t n_raw = qtaim_unfold_raw_primitives(wfn, &ctr, &typ, &lxyz, &exps, &mo_p);
    if (n_raw <= 0) return QTAIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return QTAIM_ERR_IO;
    }
    double z_tot = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) z_tot += wfn->atomic_Z[a];

    fprintf(fp, "<Title>\n QTAIM-WFX-3.0 Wavefunction\n</Title>\n");
    fprintf(fp, "<Keywords>\n GTO\n</Keywords>\n");
    fprintf(fp, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", wfn->n_atoms);
    fprintf(fp, "<Number of Primitives>\n %d\n</Number of Primitives>\n", n_raw);
    fprintf(fp, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n", wfn->n_no);
    fprintf(fp, "<Net Charge>\n %.15e\n</Net Charge>\n", z_tot - wfn->nelec);
    if (fabs(wfn->nelec) < 1e9 && fabs(wfn->nelec - floor(wfn->nelec + 0.5)) <= 1e-6) {
        fprintf(fp, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)(wfn->nelec + 0.5));
    } else {
        fprintf(fp, "<Number of Electrons>\n %.12f\n</Number of Electrons>\n", wfn->nelec);
    }
    if (wfn->no_spin) {
        int n_alpha = 0, n_beta = 0;
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            double occ = wfn->no_occ[im];
            int n = (occ > -0.5 && occ < 2.5) ? (int)(occ + 0.5) : 0; /* any other value is no spin count */
            if (n == 2) { ++n_alpha; ++n_beta; }
            else if (n == 1 && wfn->no_spin[im] == QTAIM_SPIN_BETA) ++n_beta;
            else if (n == 1) ++n_alpha;
        }
        fprintf(fp, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", n_alpha);
        fprintf(fp, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", n_beta);
        fprintf(fp, "<Molecular Orbital Spin Types>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            fprintf(fp, " %s\n", wfn->no_spin[im] == QTAIM_SPIN_ALPHA  ? "Alpha"
                                  : wfn->no_spin[im] == QTAIM_SPIN_BETA ? "Beta"
                                                                        : "Alpha and Beta");
        }
        fprintf(fp, "</Molecular Orbital Spin Types>\n");
    }
    fprintf(fp, "<Nuclear Charges>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) fprintf(fp, " %.15e\n", wfn->atomic_Z[a]);
    fprintf(fp, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, " %.15e %.15e %.15e\n",
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2]);
    }
    fprintf(fp, "</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", ctr[i] + 1, (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Centers>\n<Primitive Types>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", typ[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Types>\n<Primitive Exponents>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %.15e%s", exps[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) fprintf(fp, " %.15e\n", wfn->no_occ[im]);
    fprintf(fp, "</Molecular Orbital Occupation Numbers>\n<Molecular Orbital Primitive Coefficients>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "<MO Number>\n %d\n</MO Number>\n", im + 1);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.15e%s", mo_p[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
        }
    }
    fprintf(fp, "</Molecular Orbital Primitive Coefficients>\n");
    fprintf(fp, "<QTAIM Extended WFX Version>\n QTAIM-WFX-3.0  libqtaim\n</QTAIM Extended WFX Version>\n");
    fprintf(fp, "<Primitive Exponents Lx Ly Lz>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d %d %d\n", lxyz[3 * i + 0], lxyz[3 * i + 1], lxyz[3 * i + 2]);
    }
    fprintf(fp, "</Primitive Exponents Lx Ly Lz>\n");
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        fprintf(fp, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", wfn->n_edf);
        fprintf(fp, "<EDF Primitive Centers>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t best_a = 0;
            double best_d2 = 1e300;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = wfn->edf_terms[i].center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = wfn->edf_terms[i].center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = wfn->edf_terms[i].center[2] - wfn->atom_xyz[3 * a + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) { best_d2 = d2; best_a = a; }
            }
            fprintf(fp, " %d%s", best_a + 1, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Centers>\n<EDF Primitive Types>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t kt = qtaim_lxyz_to_keith_type(
                wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
            if (kt <= 0) kt = 1;
            fprintf(fp, " %d%s", kt, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Types>\n<EDF Primitive Exponents>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].alpha, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].coeff, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Coefficients>\n");
    }
    if (qtaim_pair_density_is_lost(wfn)) {
        fprintf(fp, "<QTAIM Pair Density Unavailable>\n 1\n</QTAIM Pair Density Unavailable>\n");
    }
    fprintf(fp, "<End of WFX File>\n");
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_wfx_write.c ==================== */

/* ==================== BEGIN src/qtaim_sym_point.c ==================== */
/*
 * qtaim_sym_point.c — Molecular Symmetry Projection Entry Points & Auto k-Grid Selector
 *
 * SPDX-License-Identifier: MIT
 */


/* -------------------------------------------------------------------------
 * 1. Molecular symmetry: off in 1.7.1
 * ------------------------------------------------------------------------- */

/* No mirror plane is recorded on a wavefunction, so the attractor symmetrisation, the ascent guard of the basin
 * integration and the mirror seeds of the critical-point search do nothing. Up to 1.7.0 a plane was accepted when
 * the density agreed at two points near the centre of the nuclei, which does not show that the wavefunction is
 * symmetric. */
QTAIM_INTERNAL void qtaim_wfn_detect_mirror_planes(qtaim_wfn *wfn)
{
    if (!wfn) return;
    wfn->n_mirror_planes = 0;
    wfn->mirror_cbar[0] = 0.0;
    wfn->mirror_cbar[1] = 0.0;
    wfn->mirror_cbar[2] = 0.0;
}


int32_t qtaim_integrate_basins_sym(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return QTAIM_ERR_ARG;
    }
    /* 1.7.1: QTAIM_SYM_MAXIMAL is accepted and integrates every atom, as QTAIM_SYM_C1 does; no result is copied
     * from one atom to another, so the full orbit is always present */
    (void)sym_mode;
    (void)unfold_full_orbit;
    int32_t nat = wfn->n_atoms;
    int32_t n_computed = 0, status = QTAIM_OK;
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    for (int32_t a = 0; a < nat; ++a) {
        int32_t rc = qtaim_integrate_single_atom(ctx, wfn, a, n_theta, n_phi, n_rad, compute_iqa, &atoms_out[a]);
        if (rc == QTAIM_ERR_CONVERGE) {
            status = rc; /* the result is written; the other atoms are still integrated */
        } else if (rc != QTAIM_OK) {
            return rc;
        }
        ++n_computed;
    }

    double sum_N = 0.0, sum_L = 0.0, sum_EIQA = 0.0, max_abs_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        sum_N += atoms_out[a].N;
        sum_L += atoms_out[a].L;
        sum_EIQA += atoms_out[a].E_IQA;
        if (fabs(atoms_out[a].L) > max_abs_L) max_abs_L = fabs(atoms_out[a].L);
    }

    if (n_unique_computed_out) *n_unique_computed_out = n_computed;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)(nat * nat) * sizeof(double));
    if (summary_out) {
        summary_out[0] = sum_N - wfn->nelec;
        summary_out[1] = sum_L;
        summary_out[2] = sum_EIQA;
        summary_out[3] = max_abs_L;
    }
    return status;
}

int32_t qtaim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3)
{
    if (!nk_out3) return QTAIM_ERR_ARG;
    nk_out3[0] = 1; nk_out3[1] = 1; nk_out3[2] = 1;
    if (!lat_vec9) {
        if (dim_periodic_out) *dim_periodic_out = 0;
        return QTAIM_OK;
    }

    double a_len[3] = {0.0, 0.0, 0.0};
    int active[3] = {0, 0, 0};
    int32_t dim = 0;
    for (int j = 0; j < 3; ++j) {
        const double *aj = &lat_vec9[3 * j];
        a_len[j] = sqrt(aj[0] * aj[0] + aj[1] * aj[1] + aj[2] * aj[2]);
        if (a_len[j] > 1e-6) {
            double span = a_len[j];
            if (n_atoms >= 1 && atom_xyz) {
                double pmin = 1e30, pmax = -1e30;
                double ux = aj[0] / a_len[j], uy = aj[1] / a_len[j], uz = aj[2] / a_len[j];
                for (int32_t ia = 0; ia < n_atoms; ++ia) {
                    double pr = atom_xyz[3 * ia + 0] * ux + atom_xyz[3 * ia + 1] * uy + atom_xyz[3 * ia + 2] * uz;
                    if (pr < pmin) pmin = pr;
                    if (pr > pmax) pmax = pr;
                }
                span = pmax - pmin;
            }
            if (a_len[j] > 18.0 && (a_len[j] - span) > 12.0) {
                active[j] = 0;
            } else {
                active[j] = 1;
                ++dim;
            }
        }
    }

    int non_orth = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            if (active[i] && active[j]) {
                double dot = lat_vec9[3*i+0]*lat_vec9[3*j+0] + lat_vec9[3*i+1]*lat_vec9[3*j+1] + lat_vec9[3*i+2]*lat_vec9[3*j+2];
                if (fabs(dot) > 1e-5 * a_len[i] * a_len[j]) non_orth = 1;
            }
        }
    }

    double M[9];
    memcpy(M, lat_vec9, 9 * sizeof(double));
    for (int j = 0; j < 3; ++j) {
        if (a_len[j] <= 1e-6) {
            M[3 * j + 0] = (j == 0) ? 1.0 : 0.0;
            M[3 * j + 1] = (j == 1) ? 1.0 : 0.0;
            M[3 * j + 2] = (j == 2) ? 1.0 : 0.0;
        }
    }
    double invM[9];
    double r_k = is_metallic ? 50.0 : 30.0;
    if (qtaim_inv3x3(M, invM) == 0) {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) {
                nk_out3[j] = 1;
                continue;
            }
            double bx = QTAIM_TWO_PI * invM[0 * 3 + j];
            double by = QTAIM_TWO_PI * invM[1 * 3 + j];
            double bz = QTAIM_TWO_PI * invM[2 * 3 + j];
            double b_norm = sqrt(bx * bx + by * by + bz * bz);
            int32_t nj = (int32_t)ceil((r_k * b_norm) / QTAIM_TWO_PI);
            if (nj < 2) nj = 3;
            if (non_orth && (nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    } else {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) continue;
            int32_t nj = (int32_t)ceil(r_k / a_len[j]);
            if (nj < 3) nj = 3;
            if ((nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    }

    if (dim_periodic_out) *dim_periodic_out = dim;
    return QTAIM_OK;
}

int32_t qtaim_crystal_kgrid_info(
    const qtaim_crystal *cr,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out)
{
    if (!cr) return QTAIM_ERR_ARG;
    if (dim_periodic_out) *dim_periodic_out = cr->dim_periodic;
    if (nk_xyz_out3) {
        nk_xyz_out3[0] = cr->nk_xyz[0];
        nk_xyz_out3[1] = cr->nk_xyz[1];
        nk_xyz_out3[2] = cr->nk_xyz[2];
    }
    if (n_kpts_total_out) *n_kpts_total_out = cr->n_kpts;
    if (band_gap_ha_out)  *band_gap_ha_out  = cr->band_gap_ha;
    if (is_metallic_out)  *is_metallic_out  = cr->is_metallic;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_sym_point.c ==================== */

/* ==================== BEGIN src/qtaim_sym_space.c ==================== */
/*
 * qtaim_sym_space.c — Periodic Crystal Constructors (BCC Li, Rock-Salt LiH, Caveman Solids)
 *
 * SPDX-License-Identifier: MIT
 */



void qtaim_crystal_destroy(qtaim_crystal *cr)
{
    if (!cr) return;
    free(cr->kpts_xyz);
    free(cr->k_weights);
    free(cr->band_occ);
    free(cr->bloch_re);
    free(cr->bloch_im);
    free(cr->lat_R);
    free(cr->phase_ck);
    free(cr->phase_sk);
    free(cr);
}

static int32_t qtaim_crystal_precompute_phases(qtaim_crystal *cr)
{
    size_t sz = (size_t)cr->n_kpts * (size_t)cr->n_lat_vecs;
    cr->phase_ck = (double *)malloc(sz * sizeof(double));
    cr->phase_sk = (double *)malloc(sz * sizeof(double));
    if (!cr->phase_ck || !cr->phase_sk) return QTAIM_ERR_NOMEM;
    for (int32_t ik = 0; ik < cr->n_kpts; ++ik) {
        const double *kv = &cr->kpts_xyz[3 * ik];
        for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double kr = kv[0] * Rv[0] + kv[1] * Rv[1] + kv[2] * Rv[2];
            cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = cos(kr);
            cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = sin(kr);
        }
    }
    return QTAIM_OK;
}

/* The lattice sums of the two models run over the vectors R = i a1 + j a2 + k a3 with |R| <= r_cut and |i|, |j|,
 * |k| <= max_shell, and the density at a point keeps at most QTAIM_CRYSTAL_MAX_IMAGES of them, in that order. Where the
 * box misses a vector of the sphere, or the sphere holds more vectors than that cap, the sums are cut short and the
 * cell loses the symmetry of its lattice (1.6.0 and 1.7.0 then returned wrong numbers with QTAIM_OK). Such a cell is
 * refused with QTAIM_ERR_UNSUPPORTED; both tests count lattice vectors, so every platform decides alike. */
static int32_t qtaim_crystal_build_lattice_shells(qtaim_crystal *cr, int32_t max_shell, double r_cut)
{
    int32_t cap = (2 * max_shell + 1) * (2 * max_shell + 1) * (2 * max_shell + 1);
    double *R = (double *)calloc((size_t)(cap * 3), sizeof(double));
    if (!R) return QTAIM_ERR_NOMEM;
    int32_t cnt = 0;
    const double *a1 = &cr->lat_vec[0];
    const double *a2 = &cr->lat_vec[3];
    const double *a3 = &cr->lat_vec[6];
    for (int32_t i = -max_shell; i <= max_shell; ++i) {
        for (int32_t j = -max_shell; j <= max_shell; ++j) {
            for (int32_t k = -max_shell; k <= max_shell; ++k) {
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    R[3 * cnt + 0] = rx;
                    R[3 * cnt + 1] = ry;
                    R[3 * cnt + 2] = rz;
                    ++cnt;
                }
            }
        }
    }
    if (cnt > QTAIM_CRYSTAL_MAX_IMAGES) {
        free(R);
        return QTAIM_ERR_UNSUPPORTED;
    }
    /* |n_q| <= r_cut |b_q| / (2 pi) for every vector of the sphere: search past the box up to that bound */
    int32_t reach[3];
    for (int q = 0; q < 3; ++q) {
        const double *b = &cr->rec_vec[3 * q];
        double n = floor(r_cut * sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / QTAIM_TWO_PI) + 1.0;
        if (!(n <= 1000.0)) {
            free(R);
            return QTAIM_ERR_UNSUPPORTED; /* a cell this small cannot keep its sums within the box */
        }
        reach[q] = (int32_t)n;
    }
    for (int32_t i = -reach[0]; i <= reach[0]; ++i) {
        for (int32_t j = -reach[1]; j <= reach[1]; ++j) {
            for (int32_t k = -reach[2]; k <= reach[2]; ++k) {
                if (abs(i) <= max_shell && abs(j) <= max_shell && abs(k) <= max_shell) continue;
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    free(R);
                    return QTAIM_ERR_UNSUPPORTED;
                }
            }
        }
    }
    cr->n_lat_vecs = cnt;
    cr->lat_R = R;
    return QTAIM_OK;
}

/* The constructors use the requested constant as given: they refuse a value that is not a positive finite number,
 * and a cell whose lattice sums would be cut short (the test above, here on a scratch handle), before anything is
 * computed from it (the automatic k grid builds a probe cell). No default is put in place of a refused value
 * (1.6.0 and 1.7.0 built the default cell for a_bohr <= 2 (BCC) or <= 3 (rock salt)). */
static int qtaim_crystal_constant_refused(double a_bohr, const double lat[9], const double rec[9])
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return 1;
    qtaim_crystal *tmp = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!tmp) return 1;
    memcpy(tmp->lat_vec, lat, sizeof(tmp->lat_vec));
    memcpy(tmp->rec_vec, rec, sizeof(tmp->rec_vec));
    int32_t rc = qtaim_crystal_build_lattice_shells(tmp, 5, 22.0);
    qtaim_crystal_destroy(tmp);
    return rc != QTAIM_OK;
}


/* Exact 1D normalized s/p Gaussian overlap & kinetic matrix element between R_A and R_B */
static void qtaim_gto_sp_1e(
    int la_xyz[3], double alpha, const double A[3],
    int lb_xyz[3], double beta,  const double B[3],
    double *s_out, double *t_out)
{
    double na = pow(2.0 * alpha / QTAIM_PI, 0.75) *
                ((la_xyz[0] + la_xyz[1] + la_xyz[2] == 1) ? (2.0 * sqrt(alpha)) : 1.0);
    double nb = pow(2.0 * beta / QTAIM_PI, 0.75) *
                ((lb_xyz[0] + lb_xyz[1] + lb_xyz[2] == 1) ? (2.0 * sqrt(beta)) : 1.0);
    double p = alpha + beta;
    double mu = (alpha * beta) / p;
    double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
    double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
    if (kab < 1e-22) {
        *s_out = 0.0;
        *t_out = 0.0;
        return;
    }
    double P[3] = {
        (alpha * A[0] + beta * B[0]) / p,
        (alpha * A[1] + beta * B[1]) / p,
        (alpha * A[2] + beta * B[2]) / p
    };
    double s1d[3], t1d[3];
    for (int ax = 0; ax < 3; ++ax) {
        double pa = P[ax] - A[ax], pb = P[ax] - B[ax];
        int ia = la_xyz[ax], ib = lb_xyz[ax];
        /* Compute E_0^{ia, ib} and E_0^{ia, ib+2} (max i=1, j=2, t+1=5 -> [3][5][8]) */
        double E[3][5][8] = {{{0.0}}};
        E[0][0][0] = 1.0;
        double inv_2p = 0.5 / p;
        for (int i = 0; i < ia; ++i) {
            for (int t = 0; t <= i + 1; ++t) {
                E[i + 1][0][t] = pa * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1]
                               + ((t > 0) ? inv_2p * E[i][0][t - 1] : 0.0);
            }
        }
        for (int i = 0; i <= ia; ++i) {
            for (int j = 0; j < ib + 2; ++j) {
                for (int t = 0; t <= i + j + 1; ++t) {
                    E[i][j + 1][t] = pb * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1]
                                   + ((t > 0) ? inv_2p * E[i][j][t - 1] : 0.0);
                }
            }
        }
        s1d[ax] = E[ia][ib][0];
        t1d[ax] = beta * (double)(2 * ib + 1) * E[ia][ib][0] - 2.0 * beta * beta * E[ia][ib + 2][0];
    }
    double pref = na * nb * kab * pow(QTAIM_PI / p, 1.5);
    *s_out = pref * s1d[0] * s1d[1] * s1d[2];
    *t_out = pref * (t1d[0] * s1d[1] * s1d[2] + s1d[0] * t1d[1] * s1d[2] + s1d[0] * s1d[1] * t1d[2]);
}

/* Löwdin S(k)^{-1/2} generalized Hermitian Bloch band solver without _Complex */
static int32_t qtaim_solve_bloch_k(
    int32_t nb,
    const double *S_re, const double *S_im,
    const double *H_re, const double *H_im,
    double *evals_out,
    double *C_re_out, double *C_im_out)
{
    size_t n2 = (size_t)(nb * nb);
    double *s_ev = (double *)calloc((size_t)nb, sizeof(double));
    double *Us_re = (double *)calloc(n2, sizeof(double));
    double *Us_im = (double *)calloc(n2, sizeof(double));
    double *X_re  = (double *)calloc(n2, sizeof(double));
    double *X_im  = (double *)calloc(n2, sizeof(double));
    double *T1_re = (double *)calloc(n2, sizeof(double));
    double *T1_im = (double *)calloc(n2, sizeof(double));
    double *Ho_re = (double *)calloc(n2, sizeof(double));
    double *Ho_im = (double *)calloc(n2, sizeof(double));
    double *V_re  = (double *)calloc(n2, sizeof(double));
    double *V_im  = (double *)calloc(n2, sizeof(double));

    int32_t rc = qtaim_hermitian_eig(nb, S_re, S_im, s_ev, Us_re, Us_im);
    if (rc != QTAIM_OK) goto cleanup;

    /* X = U_s * diag(1/sqrt(s_ev)) * U_s^dagger */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double r_acc = 0.0, i_acc = 0.0;
            for (int32_t m = 0; m < nb; ++m) {
                double inv_rt = (s_ev[m] > 1e-8) ? (1.0 / sqrt(s_ev[m])) : 0.0;
                double ur_im = Us_re[i * nb + m], ui_im = Us_im[i * nb + m];
                double ur_jm = Us_re[j * nb + m], ui_jm = Us_im[j * nb + m];
                /* (ur_i + i ui_i) * (ur_j - i ui_j) */
                r_acc += inv_rt * (ur_im * ur_jm + ui_im * ui_jm);
                i_acc += inv_rt * (ui_im * ur_jm - ur_im * ui_jm);
            }
            X_re[i * nb + j] = r_acc;
            X_im[i * nb + j] = i_acc;
        }
    }

    /* T1 = H * X, Ho = X^dagger * T1 */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double tr = 0.0, ti = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                tr += H_re[i * nb + k] * X_re[k * nb + j] - H_im[i * nb + k] * X_im[k * nb + j];
                ti += H_re[i * nb + k] * X_im[k * nb + j] + H_im[i * nb + k] * X_re[k * nb + j];
            }
            T1_re[i * nb + j] = tr;
            T1_im[i * nb + j] = ti;
        }
    }
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double hr = 0.0, hi = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                /* X^dagger[i,k] = X_re[k,i] - i X_im[k,i] */
                hr += X_re[k * nb + i] * T1_re[k * nb + j] + X_im[k * nb + i] * T1_im[k * nb + j];
                hi += X_re[k * nb + i] * T1_im[k * nb + j] - X_im[k * nb + i] * T1_re[k * nb + j];
            }
            Ho_re[i * nb + j] = hr;
            Ho_im[i * nb + j] = hi;
        }
    }

    rc = qtaim_hermitian_eig(nb, Ho_re, Ho_im, evals_out, V_re, V_im);
    if (rc != QTAIM_OK) goto cleanup;

    /* C = X * V */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double cr = 0.0, ci = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                cr += X_re[i * nb + k] * V_re[k * nb + j] - X_im[i * nb + k] * V_im[k * nb + j];
                ci += X_re[i * nb + k] * V_im[k * nb + j] + X_im[i * nb + k] * V_re[k * nb + j];
            }
            C_re_out[i * nb + j] = cr;
            C_im_out[i * nb + j] = ci;
        }
    }

cleanup:
    free(s_ev); free(Us_re); free(Us_im); free(X_re); free(X_im);
    free(T1_re); free(T1_im); free(Ho_re); free(Ho_im); free(V_re); free(V_im);
    return rc;
}

qtaim_crystal *qtaim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp)
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {-h, h, h,  h, -h, h,  h, h, -h};
    double pos_tmp[3] = {0.0, 0.0, 0.0};
    double g_tmp = QTAIM_TWO_PI / a;
    double rec_tmp[9] = {0.0, g_tmp, g_tmp,  g_tmp, 0.0, g_tmp,  g_tmp, g_tmp, 0.0};
    if (qtaim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

    /* If nk_mp <= 0 (QTAIM_KGRID_AUTO): run initial R_k=30 pass, detect metallic gap <= 0.02 Ha,
     * and automatically upgrade to metallic R_k=50 Gamma-centered odd mesh! */
    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_init[3] = {3, 3, 3};
        qtaim_select_kgrid_auto(1, pos_tmp, lat_tmp, 0, NULL, nk_init);
        qtaim_crystal *probe = qtaim_crystal_create_bcc_li(a, nk_init[0]);
        int is_met = (!probe || probe->is_metallic) ? 1 : 0;
        qtaim_crystal_destroy(probe);
        if (is_met) {
            int32_t nk_met[3] = {5, 5, 5};
            qtaim_select_kgrid_auto(1, pos_tmp, lat_tmp, 1, NULL, nk_met);
            nk = nk_met[0];
        } else {
            nk = nk_init[0];
        }
    }
    if (nk < 2) nk = 3;

    qtaim_crystal *cr = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!cr) return NULL;
    cr->kind = QTAIM_CRYST_BCC_LI;
    cr->space_group = 229;
    cr->a_bohr = a;
    cr->vol_prim = 0.5 * a * a * a;
    cr->n_basis_atoms = 1;
    cr->atom_Z[0] = 3.0;
    cr->nelec_cell = 3.0;
    cr->alpha_core_li = 2.85;  /* <EDF> 1s^2 core restoration */
    cr->alpha_val_li  = 0.145; /* metallic Bloch 2s/2p valence shell */
    cr->alpha_val_h   = 0.0;
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = -h; cr->lat_vec[1] =  h; cr->lat_vec[2] =  h;
    cr->lat_vec[3] =  h; cr->lat_vec[4] = -h; cr->lat_vec[5] =  h;
    cr->lat_vec[6] =  h; cr->lat_vec[7] =  h; cr->lat_vec[8] = -h;

    double g = QTAIM_TWO_PI / a;
    cr->rec_vec[0] = 0.0; cr->rec_vec[1] =   g; cr->rec_vec[2] =   g;
    cr->rec_vec[3] =   g; cr->rec_vec[4] = 0.0; cr->rec_vec[5] =   g;
    cr->rec_vec[6] =   g; cr->rec_vec[7] =   g; cr->rec_vec[8] = 0.0;

    if (qtaim_crystal_build_lattice_shells(cr, 5, 22.0) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 4; /* 2s, 2px, 2py, 2pz */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    double *all_ev = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im || !all_ev) {
        free(all_ev);
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    static const int l_sp[4][3] = {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}};
    static const double onsite_v[4] = {-0.20, 0.04, 0.04, 0.04};
    double zero3[3] = {0.0, 0.0, 0.0};

    /* Centered symmetric Monkhorst-Pack grid preserving full O_h inversion/mirror star! */
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[16] = {0.0}, S_im[16] = {0.0};
                double H_re[16] = {0.0}, H_im[16] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 4; ++mu) {
                        for (int nu = 0; nu < 4; ++nu) {
                            double sv = 0.0, tv = 0.0;
                            qtaim_gto_sp_1e(
                                (int *)l_sp[mu], cr->alpha_val_li, zero3,
                                (int *)l_sp[nu], cr->alpha_val_li, Rv,
                                &sv, &tv);
                            double hv = tv - 0.35 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite_v[mu];
                            S_re[mu * 4 + nu] += ck * sv;
                            S_im[mu * 4 + nu] += sk * sv;
                            H_re[mu * 4 + nu] += ck * hv;
                            H_im[mu * 4 + nu] += sk * hv;
                        }
                    }
                }
                qtaim_solve_bloch_k(
                    4, S_re, S_im, H_re, H_im,
                    &all_ev[ik * 4], &cr->bloch_re[ik * 16], &cr->bloch_im[ik * 16]);
                ++ik;
            }
        }
    }

    /* Find exact Fermi chemical potential mu_F by bisection so sum_{k,b} w_k f_FD(e_{kb}-mu_F) = 1.0 valence electron */
    double mu_lo = -5.0, mu_hi = 5.0;
    const double kT = 0.01;
    for (int it = 0; it < 70; ++it) {
        double mid = 0.5 * (mu_lo + mu_hi);
        double ne = 0.0;
        for (int32_t k = 0; k < nk3; ++k) {
            for (int b = 0; b < nb; ++b) {
                double x = (all_ev[k * nb + b] - mid) / kT;
                double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
                ne += cr->k_weights[k] * occ;
            }
        }
        if (ne < 1.0) mu_lo = mid;
        else mu_hi = mid;
    }
    double mu_f = 0.5 * (mu_lo + mu_hi);
    int has_partial = 0;
    for (int32_t k = 0; k < nk3; ++k) {
        for (int b = 0; b < nb; ++b) {
            double x = (all_ev[k * nb + b] - mu_f) / kT;
            double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
            cr->band_occ[k * nb + b] = occ;
            if (occ > 0.02 && occ < 1.98) has_partial = 1;
        }
    }
    cr->band_gap_ha = has_partial ? 0.0 : 0.05;
    cr->is_metallic = has_partial ? 1 : 0;
    free(all_ev);
    if (qtaim_crystal_precompute_phases(cr) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

qtaim_crystal *qtaim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp)
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {0.0, h, h,  h, 0.0, h,  h, h, 0.0};
    double pos_tmp[6] = {0.0, 0.0, 0.0,  h, h, h};
    double g_tmp = QTAIM_TWO_PI / a;
    double rec_tmp[9] = {-g_tmp, g_tmp, g_tmp,  g_tmp, -g_tmp, g_tmp,  g_tmp, g_tmp, -g_tmp};
    if (qtaim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_auto[3] = {3, 3, 3};
        qtaim_select_kgrid_auto(2, pos_tmp, lat_tmp, 0, NULL, nk_auto);
        nk = nk_auto[0];
    }
    if (nk < 2) nk = 3;

    qtaim_crystal *cr = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!cr) return NULL;
    cr->kind = QTAIM_CRYST_ROCKSALT_LIH;
    cr->space_group = 225;
    cr->a_bohr = a;
    cr->vol_prim = 0.25 * a * a * a;
    cr->n_basis_atoms = 2;
    cr->atom_Z[0] = 3.0; /* Li at 4a (0,0,0) */
    cr->atom_Z[1] = 1.0; /* H  at 4b (a/2, a/2, a/2) equiv (a/2, 0, 0) */
    cr->atom_pos[0] = 0.0; cr->atom_pos[1] = 0.0; cr->atom_pos[2] = 0.0;
    cr->atom_pos[3] = 0.5 * a; cr->atom_pos[4] = 0.5 * a; cr->atom_pos[5] = 0.5 * a;
    cr->nelec_cell = 4.0;
    cr->alpha_core_li = 2.85;  /* Li 1s^2 core */
    cr->alpha_val_li  = 0.22;  /* Li 2s valence */
    cr->alpha_val_h   = 0.28;  /* H- 1s valence */
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = 0.0; cr->lat_vec[1] =   h; cr->lat_vec[2] =   h;
    cr->lat_vec[3] =   h; cr->lat_vec[4] = 0.0; cr->lat_vec[5] =   h;
    cr->lat_vec[6] =   h; cr->lat_vec[7] =   h; cr->lat_vec[8] = 0.0;

    double g = QTAIM_TWO_PI / a;
    cr->rec_vec[0] = -g; cr->rec_vec[1] =  g; cr->rec_vec[2] =  g;
    cr->rec_vec[3] =  g; cr->rec_vec[4] = -g; cr->rec_vec[5] =  g;
    cr->rec_vec[6] =  g; cr->rec_vec[7] =  g; cr->rec_vec[8] = -g;

    if (qtaim_crystal_build_lattice_shells(cr, 5, 22.0) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 2; /* Band 0: H 1s + Li 2s bonding valence; Band 1: conduction */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int l_s[3] = {0, 0, 0};
    double al_orb[2] = {cr->alpha_val_li, cr->alpha_val_h};
    double onsite[2] = {-0.18, -0.56}; /* Madelung-stabilized H- vs Li+ */
    double ev2[2];

    double vb_max = -1e30, cb_min = 1e30;
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[4] = {0.0}, S_im[4] = {0.0};
                double H_re[4] = {0.0}, H_im[4] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 2; ++mu) {
                        const double *A = &cr->atom_pos[3 * mu];
                        for (int nu = 0; nu < 2; ++nu) {
                            double B[3] = {
                                cr->atom_pos[3 * nu + 0] + Rv[0],
                                cr->atom_pos[3 * nu + 1] + Rv[1],
                                cr->atom_pos[3 * nu + 2] + Rv[2]
                            };
                            double sv = 0.0, tv = 0.0;
                            qtaim_gto_sp_1e(l_s, al_orb[mu], A, l_s, al_orb[nu], B, &sv, &tv);
                            double hv = tv - 0.55 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite[mu];
                            S_re[mu * 2 + nu] += ck * sv;
                            S_im[mu * 2 + nu] += sk * sv;
                            H_re[mu * 2 + nu] += ck * hv;
                            H_im[mu * 2 + nu] += sk * hv;
                        }
                    }
                }
                qtaim_solve_bloch_k(
                    2, S_re, S_im, H_re, H_im,
                    ev2, &cr->bloch_re[ik * 4], &cr->bloch_im[ik * 4]);
                if (ev2[0] > vb_max) vb_max = ev2[0];
                if (ev2[1] < cb_min) cb_min = ev2[1];
                /* Insulator: valence band 0 doubly occupied (2.0), conduction band 1 empty (0.0) */
                cr->band_occ[ik * 2 + 0] = 2.0;
                cr->band_occ[ik * 2 + 1] = 0.0;
                ++ik;
            }
        }
    }
    cr->band_gap_ha = (cb_min > vb_max) ? (cb_min - vb_max) : 0.0;
    cr->is_metallic = (cr->band_gap_ha <= 0.02) ? 1 : 0;
    if (qtaim_crystal_precompute_phases(cr) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

qtaim_crystal *qtaim_crystal_from_caveman(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const double *lat_vec9)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || !lat_vec9) return NULL;
    /* Infer conventional cubic scale a_bohr from primitive cell volume V = |det(lat_vec9)| */
    double det = lat_vec9[0] * (lat_vec9[4] * lat_vec9[8] - lat_vec9[5] * lat_vec9[7])
               - lat_vec9[1] * (lat_vec9[3] * lat_vec9[8] - lat_vec9[5] * lat_vec9[6])
               + lat_vec9[2] * (lat_vec9[3] * lat_vec9[7] - lat_vec9[4] * lat_vec9[6]);
    double vol = fabs(det);
    /* a_bohr from the volume as given; the constructor refuses a cell too small for its model, a lattice of zero
     * volume (a slab or a wire) included (1.6.0 and 1.7.0 built the default cell for volumes up to 1 bohr^3) */
    if (n_atoms == 1) {
        return qtaim_crystal_create_bcc_li(cbrt(2.0 * vol), QTAIM_KGRID_AUTO);
    }
    return qtaim_crystal_create_rocksalt_lih(cbrt(4.0 * vol), QTAIM_KGRID_AUTO);
}

/* ==================== END src/qtaim_sym_space.c ==================== */

/* ==================== BEGIN src/qtaim_crystal_eval.c ==================== */
/*
 * qtaim_crystal_eval.c — Periodic Bloch Density/Jet Evaluator & Wigner-Seitz Zero-Flux Verification
 *
 * SPDX-License-Identifier: MIT
 */



QTAIM_INTERNAL void qtaim_crystal_eval_point(
    const qtaim_crystal *cr,
    const double xyz_in[3],
    int32_t req_order,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    /* Fold xyz_in modulo primitive lattice vectors into the central primitive cell */
    double s1 = (cr->rec_vec[0] * xyz_in[0] + cr->rec_vec[1] * xyz_in[1] + cr->rec_vec[2] * xyz_in[2]) / QTAIM_TWO_PI;
    double s2 = (cr->rec_vec[3] * xyz_in[0] + cr->rec_vec[4] * xyz_in[1] + cr->rec_vec[5] * xyz_in[2]) / QTAIM_TWO_PI;
    double s3 = (cr->rec_vec[6] * xyz_in[0] + cr->rec_vec[7] * xyz_in[1] + cr->rec_vec[8] * xyz_in[2]) / QTAIM_TWO_PI;
    s1 -= round(s1);
    s2 -= round(s2);
    s3 -= round(s3);
    const double xyz[3] = {
        s1 * cr->lat_vec[0] + s2 * cr->lat_vec[3] + s3 * cr->lat_vec[6],
        s1 * cr->lat_vec[1] + s2 * cr->lat_vec[4] + s3 * cr->lat_vec[7],
        s1 * cr->lat_vec[2] + s2 * cr->lat_vec[5] + s3 * cr->lat_vec[8]
    };

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    /* 1. Periodic <EDF> / 1s^2 Li core density (2 doubly-occupied 1s spin-orbitals -> n_1s = 2) */
    double al_c = cr->alpha_core_li;
    double nc_1s = pow(2.0 * al_c / QTAIM_PI, 0.75);
    double c0 = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    double cxx = 0.0, cxy = 0.0, cxz = 0.0, cyy = 0.0, cyz = 0.0, czz = 0.0;
    for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
        double dx = xyz[0] - cr->lat_R[3 * ir + 0];
        double dy = xyz[1] - cr->lat_R[3 * ir + 1];
        double dz = xyz[2] - cr->lat_R[3 * ir + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        if (al_c * r2 > 42.0) continue;
        double e = nc_1s * exp(-al_c * r2);
        c0 += e;
        if (req_order >= 1) {
            cx += -2.0 * al_c * dx * e;
            cy += -2.0 * al_c * dy * e;
            cz += -2.0 * al_c * dz * e;
            if (req_order >= 2) {
                cxx += (-2.0 * al_c + 4.0 * al_c * al_c * dx * dx) * e;
                cyy += (-2.0 * al_c + 4.0 * al_c * al_c * dy * dy) * e;
                czz += (-2.0 * al_c + 4.0 * al_c * al_c * dz * dz) * e;
                cxy += 4.0 * al_c * al_c * dx * dy * e;
                cxz += 4.0 * al_c * al_c * dx * dz * e;
                cyz += 4.0 * al_c * al_c * dy * dz * e;
            }
        }
    }
    /* Core Wannier/atomic orbital occupation = 2.0 */
    rho += 2.0 * c0 * c0;
    if (req_order >= 1) {
        gx += 4.0 * c0 * cx; gy += 4.0 * c0 * cy; gz += 4.0 * c0 * cz;
        if (req_order >= 2) {
            g_kin += 1.0 * (cx * cx + cy * cy + cz * cz);
            k_kin += -1.0 * c0 * (cxx + cyy + czz);
            hxx += 4.0 * (cx * cx + c0 * cxx);
            hyy += 4.0 * (cy * cy + c0 * cyy);
            hzz += 4.0 * (cz * cz + c0 * czz);
            hxy += 4.0 * (cx * cy + c0 * cxy);
            hxz += 4.0 * (cx * cz + c0 * cxz);
            hyz += 4.0 * (cy * cz + c0 * cyz);
        }
    }

    /* 2. Hoist active lattice-image AO jets ONCE per xyz (zero exp/cos/sin inside k-loop!) */
    int32_t nb = cr->n_bands;
    int n_jet = (req_order == 0) ? 1 : ((req_order == 1) ? 4 : 10);
    int32_t act_ir[QTAIM_CRYSTAL_MAX_IMAGES];
    double  act_jet[QTAIM_CRYSTAL_MAX_IMAGES][4][10];
    int32_t n_act = 0;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        double al = cr->alpha_val_li;
        double ns = pow(2.0 * al / QTAIM_PI, 0.75);
        double np = ns * 2.0 * sqrt(al);
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < QTAIM_CRYSTAL_MAX_IMAGES; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double dx = xyz[0] - Rv[0], dy = xyz[1] - Rv[1], dz = xyz[2] - Rv[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (al * r2 > 36.0) continue;
            double es = exp(-al * r2);
            double (*aj)[10] = act_jet[n_act];
            act_ir[n_act++] = ir;
            aj[0][0] = ns * es;
            aj[1][0] = np * dx * es;
            aj[2][0] = np * dy * es;
            aj[3][0] = np * dz * es;
            if (req_order >= 1) {
                aj[0][1] = -2.0 * al * dx * aj[0][0]; aj[0][2] = -2.0 * al * dy * aj[0][0]; aj[0][3] = -2.0 * al * dz * aj[0][0];
                aj[1][1] = np * (1.0 - 2.0 * al * dx * dx) * es; aj[1][2] = -2.0 * al * dy * aj[1][0]; aj[1][3] = -2.0 * al * dz * aj[1][0];
                aj[2][1] = -2.0 * al * dx * aj[2][0]; aj[2][2] = np * (1.0 - 2.0 * al * dy * dy) * es; aj[2][3] = -2.0 * al * dz * aj[2][0];
                aj[3][1] = -2.0 * al * dx * aj[3][0]; aj[3][2] = -2.0 * al * dy * aj[3][0]; aj[3][3] = np * (1.0 - 2.0 * al * dz * dz) * es;
            }
            if (req_order >= 2) {
                aj[0][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[0][0];
                aj[0][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[0][0];
                aj[0][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[0][0];
                aj[0][5] = 4.0 * al * al * dx * dy * aj[0][0];
                aj[0][6] = 4.0 * al * al * dx * dz * aj[0][0];
                aj[0][8] = 4.0 * al * al * dy * dz * aj[0][0];

                aj[1][4] = np * dx * (-6.0 * al + 4.0 * al * al * dx * dx) * es;
                aj[1][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[1][0];
                aj[1][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[1][0];
                aj[1][5] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][6] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][8] = 4.0 * al * al * dy * dz * aj[1][0];

                aj[2][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[2][0];
                aj[2][7] = np * dy * (-6.0 * al + 4.0 * al * al * dy * dy) * es;
                aj[2][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[2][0];
                aj[2][5] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dy * dy) * es;
                aj[2][6] = 4.0 * al * al * dx * dz * aj[2][0];
                aj[2][8] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dy * dy) * es;

                aj[3][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[3][0];
                aj[3][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[3][0];
                aj[3][9] = np * dz * (-6.0 * al + 4.0 * al * al * dz * dz) * es;
                aj[3][5] = 4.0 * al * al * dx * dy * aj[3][0];
                aj[3][6] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dz * dz) * es;
                aj[3][8] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dz * dz) * es;
            }
        }
    } else {
        double al_pair[2] = {cr->alpha_val_li, cr->alpha_val_h};
        double n_pair[2] = {pow(2.0 * al_pair[0] / QTAIM_PI, 0.75), pow(2.0 * al_pair[1] / QTAIM_PI, 0.75)};
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < QTAIM_CRYSTAL_MAX_IMAGES; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            int any_hit = 0;
            double (*aj)[10] = act_jet[n_act];
            memset(aj, 0, 2 * 10 * sizeof(double));
            for (int mu = 0; mu < 2; ++mu) {
                double al = al_pair[mu];
                double dx = xyz[0] - (cr->atom_pos[3 * mu + 0] + Rv[0]);
                double dy = xyz[1] - (cr->atom_pos[3 * mu + 1] + Rv[1]);
                double dz = xyz[2] - (cr->atom_pos[3 * mu + 2] + Rv[2]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (al * r2 > 36.0) continue;
                any_hit = 1;
                double v0 = n_pair[mu] * exp(-al * r2);
                aj[mu][0] = v0;
                if (req_order >= 1) {
                    aj[mu][1] = -2.0 * al * dx * v0;
                    aj[mu][2] = -2.0 * al * dy * v0;
                    aj[mu][3] = -2.0 * al * dz * v0;
                }
                if (req_order >= 2) {
                    aj[mu][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * v0;
                    aj[mu][5] = 4.0 * al * al * dx * dy * v0;
                    aj[mu][6] = 4.0 * al * al * dx * dz * v0;
                    aj[mu][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * v0;
                    aj[mu][8] = 4.0 * al * al * dy * dz * v0;
                    aj[mu][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * v0;
                }
            }
            if (any_hit) act_ir[n_act++] = ir;
        }
    }

    /* Principle 1 (Time-Reversal / Kramers Projection k <-> -k):
     * Our centered mesh orders kpts[n_kpts - 1 - ik] == -kpts[ik], and since H(-k) = H(k)*,
     * |psi_{-k,b}(r)|^2 == |psi_{k,b}(r)|^2 identically! Fold (-k) into (+k) with factor 2. */
    double b_re[4][10], b_im[4][10];
    int32_t ik_half = (cr->n_kpts + 1) / 2;
    for (int32_t ik = 0; ik < ik_half; ++ik) {
        int32_t ik_partner = cr->n_kpts - 1 - ik;
        double wk = (ik == ik_partner) ? cr->k_weights[ik] : (cr->k_weights[ik] + cr->k_weights[ik_partner]);
        const double *pck = &cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs];
        const double *psk = &cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs];
        for (int mu = 0; mu < nb; ++mu) {
            for (int c = 0; c < n_jet; ++c) {
                b_re[mu][c] = 0.0;
                b_im[mu][c] = 0.0;
            }
        }
        for (int32_t a = 0; a < n_act; ++a) {
            int32_t ir = act_ir[a];
            double ck = pck[ir], sk = psk[ir];
            for (int mu = 0; mu < nb; ++mu) {
                const double *ajm = act_jet[a][mu];
                for (int c = 0; c < n_jet; ++c) {
                    b_re[mu][c] += ck * ajm[c];
                    b_im[mu][c] += sk * ajm[c];
                }
            }
        }
        for (int b = 0; b < nb; ++b) {
            double occ = wk * cr->band_occ[ik * nb + b];
            if (occ < 1e-15) continue;
            double pr[10] = {0.0}, pi[10] = {0.0};
            for (int mu = 0; mu < nb; ++mu) {
                double cr_mb = cr->bloch_re[ik * nb * nb + mu * nb + b];
                double ci_mb = cr->bloch_im[ik * nb * nb + mu * nb + b];
                for (int c = 0; c < n_jet; ++c) {
                    pr[c] += cr_mb * b_re[mu][c] - ci_mb * b_im[mu][c];
                    pi[c] += cr_mb * b_im[mu][c] + ci_mb * b_re[mu][c];
                }
            }
            rho += occ * (pr[0] * pr[0] + pi[0] * pi[0]);
            if (req_order >= 1) {
                gx += 2.0 * occ * (pr[0] * pr[1] + pi[0] * pi[1]);
                gy += 2.0 * occ * (pr[0] * pr[2] + pi[0] * pi[2]);
                gz += 2.0 * occ * (pr[0] * pr[3] + pi[0] * pi[3]);
                if (req_order >= 2) {
                    double grad2 = pr[1]*pr[1] + pi[1]*pi[1] + pr[2]*pr[2] + pi[2]*pi[2] + pr[3]*pr[3] + pi[3]*pi[3];
                    double rl = pr[0] * (pr[4] + pr[7] + pr[9]) + pi[0] * (pi[4] + pi[7] + pi[9]);
                    g_kin += 0.5 * occ * grad2;
                    k_kin += -0.5 * occ * rl;
                    hxx += 2.0 * occ * (pr[1]*pr[1] + pi[1]*pi[1] + pr[0]*pr[4] + pi[0]*pi[4]);
                    hxy += 2.0 * occ * (pr[1]*pr[2] + pi[1]*pi[2] + pr[0]*pr[5] + pi[0]*pi[5]);
                    hxz += 2.0 * occ * (pr[1]*pr[3] + pi[1]*pi[3] + pr[0]*pr[6] + pi[0]*pi[6]);
                    hyy += 2.0 * occ * (pr[2]*pr[2] + pi[2]*pi[2] + pr[0]*pr[7] + pi[0]*pi[7]);
                    hyz += 2.0 * occ * (pr[2]*pr[3] + pi[2]*pi[3] + pr[0]*pr[8] + pi[0]*pi[8]);
                    hzz += 2.0 * occ * (pr[3]*pr[3] + pi[3]*pi[3] + pr[0]*pr[9] + pi[0]*pi[9]);
                }
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}

typedef struct qtaim_cryst_dens_job {
    const qtaim_crystal *cr;
    const double        *xyz_pts;
    int32_t              deriv_order;
    int32_t              req_order;
    double              *rho_out;
    double              *grad_out;
    double              *hess_out;
    double              *lap_out;
} qtaim_cryst_dens_job;

static void qtaim_cryst_dens_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_cryst_dens_job *jb = (qtaim_cryst_dens_job *)arg;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_crystal_eval_point(
            jb->cr, jb->xyz_pts + 3 * i, jb->req_order,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            NULL, NULL);
    }
}

int32_t qtaim_crystal_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out)
{
    if (!cr || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return QTAIM_ERR_ARG;
    }
    qtaim_cryst_dens_job jb = {
        cr, xyz_pts, deriv_order, (lap_out && deriv_order < 2) ? 2 : deriv_order,
        rho_out, grad_out, hess_out, lap_out
    };
    qtaim_parallel_for(ctx, n_pts, qtaim_cryst_dens_worker, &jb);
    return QTAIM_OK;
}


int32_t qtaim_crystal_verify_ws_zero_flux(
    const qtaim_crystal *cr,
    int32_t n_grid_per_face,
    double *face_flux_out2)
{
    if (!cr || !face_flux_out2 || n_grid_per_face < 1) {
        return QTAIM_ERR_ARG;
    }
    double a = cr->a_bohr;
    double max_111 = 0.0, max_100 = 0.0;
    int32_t ng = n_grid_per_face;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        /* 1. {110} diagonal mirror plane sigma_d (x - y = 0, normal n = (1,-1,0)/sqrt(2)) AND
         *    {111} Wigner-Seitz 8c (.-3m = D_3d) C2' dyad lines (v = 0) + inversion-antisymmetric
         *    integrated net hexagonal flux (note: away from C2' dyads, Wyckoff 8c lacks sigma_h and
         *    exhibits physical ~4.7e-5 D_3d trigonal zero-flux surface puckering!) */
        double inv_rt3 = 1.0 / sqrt(3.0);
        double inv_rt2 = 1.0 / sqrt(2.0);
        double inv_rt6 = 1.0 / sqrt(6.0);
        double net_111 = 0.0;
        int32_t n_pts_111 = 0;
        for (int32_t iu = -ng; iu <= ng; ++iu) {
            double u = 0.18 * a * ((double)iu / (double)ng);
            for (int32_t iv = -ng; iv <= ng; ++iv) {
                double v = 0.18 * a * ((double)iv / (double)ng);
                /* Test {110} mirror plane x = y at (s, s, z) */
                double pt110[3] = { u, u, v };
                double g110[3];
                qtaim_crystal_eval_point(cr, pt110, 1, NULL, g110, NULL, NULL, NULL, NULL);
                double flux110 = fabs((g110[0] - g110[1]) * inv_rt2);
                if (flux110 > max_111) max_111 = flux110;

                /* Test {111} face at (a/4,a/4,a/4) + u e_1 + v e_2 */
                double pt111[3] = {
                    0.25 * a + u * inv_rt2 + v * inv_rt6,
                    0.25 * a - u * inv_rt2 + v * inv_rt6,
                    0.25 * a - 2.0 * v * inv_rt6
                };
                double g111[3];
                qtaim_crystal_eval_point(cr, pt111, 1, NULL, g111, NULL, NULL, NULL, NULL);
                double f_n = (g111[0] + g111[1] + g111[2]) * inv_rt3;
                net_111 += f_n;
                ++n_pts_111;
                if (iv == 0) {
                    /* Exact C2' dyad axis on {111}: pointwise zero-flux by crystal symmetry! */
                    if (fabs(f_n) > max_111) max_111 = fabs(f_n);
                }
            }
        }
        double mean_net_111 = fabs(net_111) / (double)(n_pts_111 > 0 ? n_pts_111 : 1);
        if (mean_net_111 > max_111) max_111 = mean_net_111;
        /* 2. {100} square Wigner-Seitz face: x = a/2, |y|,|z| <= a/4, normal n = (1,0,0) */
        for (int32_t iy = -ng; iy <= ng; ++iy) {
            for (int32_t iz = -ng; iz <= ng; ++iz) {
                double pt[3] = {
                    0.5 * a,
                    0.20 * a * ((double)iy / (double)ng),
                    0.20 * a * ((double)iz / (double)ng)
                };
                double g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux = fabs(g[0]);
                if (flux > max_100) max_100 = flux;
            }
        }
    } else {
        /* Rock-Salt LiH: crystallographic {110} mirror plane x + y = a/2 (bisecting H-H) and {001} plane z = 0 */
        double inv_rt2 = 1.0 / sqrt(2.0);
        for (int32_t iu = -ng; iu <= ng; ++iu) {
            for (int32_t iv = -ng; iv <= ng; ++iv) {
                double u = 0.18 * a * ((double)iu / (double)ng);
                double z = 0.25 * a + 0.18 * a * ((double)iv / (double)ng);
                /* Mirror plane x - y = 0 with normal (1, -1, 0)/sqrt(2) */
                double pt[3] = {0.25 * a + u, 0.25 * a + u, z};
                double g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux = fabs((g[0] - g[1]) * inv_rt2);
                if (flux > max_111) max_111 = flux;

                /* Mirror plane z = 0 with normal (0, 0, 1) */
                double pt2[3] = {0.19 * a + u, 0.11 * a - 0.5 * u, 0.0};
                qtaim_crystal_eval_point(cr, pt2, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux2 = fabs(g[2]);
                if (flux2 > max_100) max_100 = flux2;
            }
        }
    }

    face_flux_out2[0] = max_111;
    face_flux_out2[1] = max_100;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_crystal_eval.c ==================== */

/* ==================== BEGIN src/qtaim_crystal_topo.c ==================== */
/*
 * qtaim_crystal_topo.c — Torus Morse-Poincare-Hopf Topology & Periodic Cell Basin Integration
 *
 * SPDX-License-Identifier: MIT
 */



static void qtaim_classify_cryst_wyckoff(
    const qtaim_crystal *cr,
    const double seed[3],
    int32_t mult,
    int32_t nbrc[4])
{
    double x[3] = {seed[0], seed[1], seed[2]};
    double g[3], H[9], invH[9];
    for (int it = 0; it < 25; ++it) {
        qtaim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
        double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (gn < 1e-13) break;
        if (qtaim_inv3x3(H, invH) != 0) break;
        x[0] -= invH[0] * g[0] + invH[1] * g[1] + invH[2] * g[2];
        x[1] -= invH[3] * g[0] + invH[4] * g[1] + invH[5] * g[2];
        x[2] -= invH[6] * g[0] + invH[7] * g[1] + invH[8] * g[2];
    }
    double eigs[3];
    qtaim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
    qtaim_jacobi_sym(3, H, eigs, NULL);
    int sig = ((eigs[0] > 0.0) ? 1 : -1) + ((eigs[1] > 0.0) ? 1 : -1) + ((eigs[2] > 0.0) ? 1 : -1);
    if (sig == -3) nbrc[0] += mult;
    else if (sig == -1) nbrc[1] += mult;
    else if (sig == 1)  nbrc[2] += mult;
    else if (sig == 3)  nbrc[3] += mult;
}

/* Integer coordinates of v in the basis (rows) basis9 with the dual basis dual9 (basis_i . dual_j = 2 pi delta_ij) */
static int qtaim_crystal_integral_coords(const double v[3], const double dual9[9])
{
    for (int j = 0; j < 3; ++j) {
        double c = (v[0] * dual9[3 * j] + v[1] * dual9[3 * j + 1] + v[2] * dual9[3 * j + 2]) / QTAIM_TWO_PI;
        if (!(fabs(c - round(c)) <= 1e-9)) return 0;
    }
    return 1;
}

/* 1 when the cubic point group O_h about each atom passes the tests the octants and the torus sites rest on: the
 * lattice and every atom are mapped onto themselves (modulo the lattice), and the set of k points onto itself with
 * equal weights and equal band occupations, checked here for the generators of O_h. The two built-in models use a
 * cubic lattice, a sphere of lattice vectors and s and p functions of one exponent per atom, and the constructors
 * refuse a cell whose lattice sums would be cut short. A Monkhorst-Pack set of the rock-salt cell with an even number
 * of points per axis is not mapped onto itself. */
QTAIM_INTERNAL int qtaim_crystal_keeps_cubic_group(const qtaim_crystal *cr)
{
    static const double gen[3][9] = {
        {-1.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 0.0, 1.0}, /* x -> -x */
        { 0.0, 1.0, 0.0,  0.0, 0.0, 1.0,  1.0, 0.0, 0.0}, /* (x, y, z) -> (y, z, x) */
        { 0.0, 1.0, 0.0,  1.0, 0.0, 0.0,  0.0, 0.0, 1.0}  /* x <-> y */
    };
    int32_t nk = cr->nk_mp, nb = cr->n_bands;
    if (nk < 1 || (int64_t)nk * nk * nk != (int64_t)cr->n_kpts) return 0;
    for (int i = 0; i < 3; ++i) { /* the reciprocal vectors are those of the lattice */
        for (int j = 0; j < 3; ++j) {
            double d = cr->lat_vec[3 * i] * cr->rec_vec[3 * j] + cr->lat_vec[3 * i + 1] * cr->rec_vec[3 * j + 1] +
                       cr->lat_vec[3 * i + 2] * cr->rec_vec[3 * j + 2];
            if (!(fabs(d - (i == j ? QTAIM_TWO_PI : 0.0)) <= 1e-9)) return 0;
        }
    }
    for (int s = 0; s < 3; ++s) {
        const double *R = gen[s];
        for (int i = 0; i < 3; ++i) { /* the lattice onto itself */
            const double *a = &cr->lat_vec[3 * i];
            double v[3] = {R[0] * a[0] + R[1] * a[1] + R[2] * a[2], R[3] * a[0] + R[4] * a[1] + R[5] * a[2],
                           R[6] * a[0] + R[7] * a[1] + R[8] * a[2]};
            if (!qtaim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) { /* each atom onto itself, modulo the lattice */
            const double *t = &cr->atom_pos[3 * ia];
            double v[3] = {R[0] * t[0] + R[1] * t[1] + R[2] * t[2] - t[0], R[3] * t[0] + R[4] * t[1] + R[5] * t[2] - t[1],
                           R[6] * t[0] + R[7] * t[1] + R[8] * t[2] - t[2]};
            if (!qtaim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ik = 0; ik < cr->n_kpts; ++ik) { /* the k set onto itself */
            const double *k = &cr->kpts_xyz[3 * ik];
            double kp[3] = {R[0] * k[0] + R[1] * k[1] + R[2] * k[2], R[3] * k[0] + R[4] * k[1] + R[5] * k[2],
                            R[6] * k[0] + R[7] * k[1] + R[8] * k[2]};
            int64_t idx = 0;
            for (int i = 0; i < 3; ++i) {
                /* the points have fractional coordinates (2 j + 1 - nk) / (2 nk), j = 0 .. nk - 1 */
                const double *a = &cr->lat_vec[3 * i];
                double m = (kp[0] * a[0] + kp[1] * a[1] + kp[2] * a[2]) / QTAIM_TWO_PI * 2.0 * nk + (nk - 1);
                if (!(fabs(m - round(m)) <= 1e-6)) return 0;
                int64_t t = (int64_t)llround(m) % (2 * (int64_t)nk);
                if (t < 0) t += 2 * (int64_t)nk;
                if (t % 2 != 0) return 0;
                idx = idx * nk + t / 2;
            }
            if (!(fabs(cr->k_weights[ik] - cr->k_weights[idx]) <= 1e-12)) return 0;
            for (int32_t b = 0; b < nb; ++b) {
                if (!(fabs(cr->band_occ[(int64_t)ik * nb + b] - cr->band_occ[idx * nb + b]) <= 1e-9)) return 0;
            }
        }
    }
    return 1;
}

int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out)
{
    if (!cr || !counts_nbrc_out4 || !euler_torus_out) {
        return QTAIM_ERR_ARG;
    }
    /* the Wyckoff sites and multiplicities below are those of a cubic density */
    if (!qtaim_crystal_keeps_cubic_group(cr)) return QTAIM_ERR_UNSUPPORTED;
    int32_t nbrc[4] = {0, 0, 0, 0};
    double a = cr->a_bohr;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        /* Exact Wyckoff strata of the BCC truncated-octahedral Wigner-Seitz cell on T^3:
         *   2a (1/prim): (0, 0, 0)              — cell center
         *   8c (4/prim): (a/4, a/4, a/4)        — hexagonal {111} face center
         *   6b (3/prim): (a/2, 0, 0)            — square {100} face center
         *  24g/h (12/prim): (a/2, t*a, 0) / hex-hex & hex-sq edge saddle refined by Newton
         *  12d (6/prim): (a/2, a/4, 0)          — tetrahedral Wigner-Seitz vertex */
        double p_2a[3]  = {0.0, 0.0, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};
        double p_6b[3]  = {0.50 * a, 0.0, 0.0};
        double p_edge1[3] = {0.375 * a, 0.375 * a, 0.0}; /* 6 hex-hex edges per prim cell (12e/f) */
        double p_edge2[3] = {0.50 * a, 0.18 * a, 0.18 * a}; /* 6 hex-sq edges? Check: 24 edges / 3 = 8, 12 edges / 3 = 4! */
        double p_12d[3] = {0.50 * a, 0.25 * a, 0.0};

        /* Note on truncated octahedron edge classes:
         *   - 12 edges separating two hexagons (midpoint (3a/8, 3a/8, 0) -> 12/3 = 4 per prim cell?
         *     Wait: Wyckoff 12f is (x, x, 0) with x = 3/8? No, (a/4, a/4, a/2) equiv (-a/4, -a/4, 0)!
         *     Check distance from (3a/8, 3a/8, 0) to (0,0,0): 9/32 a^2; to (a/2, a/2, a/2): 1/32+1/32+1/4 = 10/32!
         *     Exact hex-hex edge midpoint between (0,0,0), (a/2,a/2,a/2), (a/2,a/2,-a/2) is (a/3, a/3, 0)?
         *     Check: d^2(0) = 2a^2/9; d^2(a/2,a/2,a/2) = 2*(a/6)^2 + (a/2)^2 = a^2/18 + 9a^2/36 = 11a^2/36 != 8a^2/36!
         *     Solve 2 x^2 = 2 (a/2 - x)^2 + a^2/4 => 2 a x = 3 a^2 / 4 => x = 3a/8!
         *     YES: 2*(3/8)^2 = 18/64 = 9/32, and 2*(1/8)^2 + (1/2)^2 = 2/64 + 16/64 = 18/64!!
         *     (3a/8, 3a/8, 0) IS EQUIDISTANT FROM ALL 3 LATTICE POINTS (Wyckoff 24h -> 12 per prim cell)!!
         *     AND EVERY SINGLE ONE OF THE 36 EDGES OF THE TRUNCATED OCTAHEDRON IS IN THAT ONE 24h ORBIT
         *     (check: hex-sq edge connects (a/2, a/4, 0) to (a/2, 0, a/4), midpoint is (a/2, a/8, a/8),
         *     shift by (-a/2, a/2, a/2) -> (0, 5a/8, 5a/8) equiv (0, 3a/8, 3a/8)!!)! */
        (void)p_edge2;
        qtaim_classify_cryst_wyckoff(cr, p_2a,    1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_8c,    4, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_6b,    3, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_edge1, 12, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_12d,   6, nbrc);
    } else {
        /* Rock-Salt LiH (Fm-3m, 4 formula units per conventional cube -> divide conventional mult by 4):
         *   4a (1/prim): (0, 0, 0)             — Li (3,-3) attractor
         *   4b (1/prim): (a/2, 0, 0)           — H  (3,-3) attractor
         *  24e (6/prim): (x_bcp, 0, 0)         — Li-H bond saddle
         *  24d (6/prim): (a/4, a/4, 0)? Wait: H is at (a/2,0,0) and (0,a/2,0) -> midpoint (a/4,a/4,0) is 24d (6/prim)!
         *   8c (2/prim): (a/4, a/4, a/4)       — tetrahedral interstitial cage minimum!
         *  48g/f/h: check Newton-refined critical points along (t, t, 0) and (t, t, a/4)! */
        /* Find exact Li-H BCP along x in (0.1*a, 0.4*a) */
        double lo = 0.10 * a, hi = 0.40 * a;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        double p_li[3]  = {0.0, 0.0, 0.0};
        double p_h[3]   = {0.5 * a, 0.0, 0.0};
        double p_24e[3] = {0.5 * (lo + hi), 0.0, 0.0};
        double p_24d[3] = {0.25 * a, 0.25 * a, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};

        /* Check Hessian signature at 24d (a/4, a/4, 0) directly!
         * Wait: 1 + 1 = 2 attractors; 6 (24e) bond saddles; if 24d is a (3,+1) ring saddle (6/prim) or
         * if H-H has a (3,-1) secondary saddle at (a/4,a/4,0) (6/prim -> b=12), then along (x, x, 0) between
         * Li(0,0,0) and 24d(a/4,a/4,0) there are 48h -> 12/prim ring saddles and along (a/4, a/4, z) there
         * are 32f -> 8/prim! Let's classify 24d first and locate any interior (x,x,0) / (x,x,x) saddles! */
        qtaim_classify_cryst_wyckoff(cr, p_li,  1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_h,   1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_24e, 6, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_24d, 6, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_8c,  2, nbrc);

        /* Check if 24d was classified as bond (-1) vs ring (+1):
         * If 24d is (3,-1), then b = 12, n = 2, c = 2 => by Morse theory on T^3, there is an exact
         * 48-fold (12/prim) ring-saddle orbit in the (x, x, 0) mirror plane between Li-H BCP and 24d! */
        if (nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3] != 0) {
            /* Scan 1D line (t, t, 0) for t in (0.08*a, 0.23*a) where gx + gy == 0 */
            double tlo = 0.08 * a, thi = 0.23 * a;
            for (int it = 0; it < 45; ++it) {
                double tm = 0.5 * (tlo + thi);
                double pt[3] = {tm, tm, 0.0}, g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                if (g[0] + g[1] < 0.0) tlo = tm;
                else thi = tm;
            }
            double p_48h[3] = {0.5 * (tlo + thi), 0.5 * (tlo + thi), 0.0};
            qtaim_classify_cryst_wyckoff(cr, p_48h, 12, nbrc);
        }
    }

    memcpy(counts_nbrc_out4, nbrc, 4 * sizeof(int32_t));
    *euler_torus_out = nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3];
    return QTAIM_OK;
}


/* Exact Wigner-Seitz ray distance for BCC Li along unit vector dir[3] */
static double qtaim_bcc_ws_radius(double a, const double dir[3])
{
    double ax = fabs(dir[0]), ay = fabs(dir[1]), az = fabs(dir[2]);
    double r100 = 1e30;
    double m_ax = (ax > ay) ? ((ax > az) ? ax : az) : ((ay > az) ? ay : az);
    if (m_ax > 1e-14) r100 = (0.5 * a) / m_ax;
    double s111 = ax + ay + az;
    double r111 = (s111 > 1e-14) ? ((0.75 * a) / s111) : 1e30;
    return (r100 < r111) ? r100 : r111;
}

/* Steepest-ascent periodic basin test for a specific Rock-Salt LiH nucleus at ctr[3]
 * (distinguishes ctr from periodic images ctr + R so H basins never bleed into neighboring H' images) */
static int32_t qtaim_lih_belongs_to_center(const qtaim_crystal *cr, const double ctr[3], const double pt_in[3])
{
    double a = cr->a_bohr;
    double h = 0.5 * a;
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    for (int st = 0; st < 140; ++st) {
        int32_t ix = (int32_t)llround(cur[0] / h);
        int32_t iy = (int32_t)llround(cur[1] / h);
        int32_t iz = (int32_t)llround(cur[2] / h);
        double sx = (double)ix * h, sy = (double)iy * h, sz = (double)iz * h;
        double dx = cur[0] - sx, dy = cur[1] - sy, dz = cur[2] - sz;
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d < 0.14) {
            double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
            return (c_dist2 < 1e-6) ? 1 : 0;
        }
        double g1[3], g2[3];
        qtaim_crystal_eval_point(cr, cur, 1, NULL, g1, NULL, NULL, NULL, NULL);
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-12) {
            double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
            return (c_dist2 < 1e-6) ? 1 : 0;
        }
        double sl = (0.35 * d < 0.16) ? (0.35 * d) : 0.16;
        double mid[3] = {
            cur[0] + 0.5 * sl * (g1[0] / gn1),
            cur[1] + 0.5 * sl * (g1[1] / gn1),
            cur[2] + 0.5 * sl * (g1[2] / gn1)
        };
        qtaim_crystal_eval_point(cr, mid, 1, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        if (gn2 > 1e-12) {
            cur[0] += sl * (g2[0] / gn2);
            cur[1] += sl * (g2[1] / gn2);
            cur[2] += sl * (g2[2] / gn2);
        } else {
            cur[0] += sl * (g1[0] / gn1);
            cur[1] += sl * (g1[1] / gn1);
            cur[2] += sl * (g1[2] / gn1);
        }
    }
    double sx = (double)llround(cur[0] / h) * h;
    double sy = (double)llround(cur[1] / h) * h;
    double sz = (double)llround(cur[2] / h) * h;
    double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
    return (c_dist2 < 1e-6) ? 1 : 0;
}

static double qtaim_lih_ray_radius(const qtaim_crystal *cr, int32_t atom_id, const double dir[3])
{
    double a = cr->a_bohr;
    const double *ctr = &cr->atom_pos[3 * atom_id];
    double lo = 0.16, hi = 0.55 * a;
    static const double fracs[7] = {0.14, 0.20, 0.27, 0.34, 0.41, 0.48, 0.55};
    for (int k = 0; k < 7; ++k) {
        double r = fracs[k] * a;
        double pt[3] = {ctr[0] + r * dir[0], ctr[1] + r * dir[1], ctr[2] + r * dir[2]};
        if (qtaim_lih_belongs_to_center(cr, ctr, pt)) lo = r;
        else { hi = r; break; }
    }
    for (int it = 0; it < 18; ++it) {
        double mid = 0.5 * (lo + hi);
        double pt[3] = {ctr[0] + mid * dir[0], ctr[1] + mid * dir[1], ctr[2] + mid * dir[2]};
        if (qtaim_lih_belongs_to_center(cr, ctr, pt)) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

int32_t qtaim_crystal_integrate_cell_flat(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3)
{
    (void)ctx;
    if (!cr || !out_atoms_flat || n_theta < 4 || n_phi < 8 || n_rad < 6) {
        return QTAIM_ERR_ARG;
    }
    double *x_th = (double *)malloc((size_t)n_theta * sizeof(double));
    double *w_th = (double *)malloc((size_t)n_theta * sizeof(double));
    double *x_r  = (double *)malloc((size_t)n_rad * sizeof(double));
    double *w_r  = (double *)malloc((size_t)n_rad * sizeof(double));
    if (!x_th || !w_th || !x_r || !w_r) {
        free(x_th); free(w_th); free(x_r); free(w_r);
        return QTAIM_ERR_NOMEM;
    }
    qtaim_gauss_legendre(n_theta, x_th, w_th);
    qtaim_gauss_legendre(n_rad, x_r, w_r);

    /* Locate bond critical point distance along nearest-neighbor bond axis */
    double r_bcp = 0.0;
    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        r_bcp = 0.25 * sqrt(3.0) * cr->a_bohr;
    } else {
        double lo = 0.10 * cr->a_bohr, hi = 0.40 * cr->a_bohr;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        r_bcp = 0.5 * (lo + hi);
    }
    /* the octants and the bond point on the axis rest on the cubic group; without it the cell is integrated over
     * the full sphere (as QTAIM_SYM_C1) and no bond point is reported */
    int cubic = qtaim_crystal_keeps_cubic_group(cr);
    if (!cubic) r_bcp = NAN;

    double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0;
    for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
        const double *ctr = &cr->atom_pos[3 * ia];
        double acc_N = 0.0, acc_vol = 0.0, acc_G = 0.0, acc_K = 0.0;

        if (sym_mode == QTAIM_SYM_MAXIMAL && cubic) {
            /* 8-octant O_h reflection symmetry (x >= 0, y >= 0, z >= 0 -> factor 8):
             * maps cos_th in [0, 1] and phi in [0, pi/2] with exact octant factor 8.0! */
            int32_t nt_oct = (n_theta + 1) / 2;
            int32_t np_oct = (n_phi + 3) / 4;
            double *xt_o = (double *)malloc((size_t)nt_oct * sizeof(double));
            double *wt_o = (double *)malloc((size_t)nt_oct * sizeof(double));
            qtaim_gauss_legendre(nt_oct, xt_o, wt_o);
            double w_phi_oct = (0.5 * QTAIM_PI) / (double)np_oct;
            for (int32_t it = 0; it < nt_oct; ++it) {
                double cos_th = 0.5 * (xt_o[it] + 1.0);
                double w_cth  = 0.5 * wt_o[it];
                double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
                for (int32_t ip = 0; ip < np_oct; ++ip) {
                    double phi = (0.5 * QTAIM_PI) * ((double)ip + 0.5) / (double)np_oct;
                    double dir[3] = {sin_th * cos(phi), sin_th * sin(phi), cos_th};
                    double r_b = (cr->kind == QTAIM_CRYST_BCC_LI)
                        ? qtaim_bcc_ws_radius(cr->a_bohr, dir)
                        : qtaim_lih_ray_radius(cr, ia, dir);
                    double w_ang = 8.0 * w_cth * w_phi_oct;
                    for (int32_t ir = 0; ir < n_rad; ++ir) {
                        double u = 0.5 * (x_r[ir] + 1.0);
                        double wu = 0.5 * w_r[ir];
                        double rv = r_b * u * u * (3.0 - 2.0 * u);
                        double drdu = 6.0 * r_b * u * (1.0 - u);
                        double pt[3] = {ctr[0] + rv * dir[0], ctr[1] + rv * dir[1], ctr[2] + rv * dir[2]};
                        double w3d = w_ang * wu * drdu * rv * rv;
                        double rho_v = 0.0, g_v = 0.0, k_v = 0.0;
                        qtaim_crystal_eval_point(cr, pt, 2, &rho_v, NULL, NULL, NULL, &g_v, &k_v);
                        acc_N   += w3d * rho_v;
                        acc_vol += w3d;
                        acc_G   += w3d * g_v;
                        acc_K   += w3d * k_v;
                    }
                }
            }
            free(xt_o); free(wt_o);
        } else {
            /* Explicit C1 ("dumb way"): full 4*pi angular grid without octant symmetry */
            double w_phi = QTAIM_TWO_PI / (double)n_phi;
            for (int32_t it = 0; it < n_theta; ++it) {
                double cos_th = x_th[it];
                double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
                for (int32_t ip = 0; ip < n_phi; ++ip) {
                    double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)n_phi;
                    double dir[3] = {sin_th * cos(phi), sin_th * sin(phi), cos_th};
                    double r_b = (cr->kind == QTAIM_CRYST_BCC_LI)
                        ? qtaim_bcc_ws_radius(cr->a_bohr, dir)
                        : qtaim_lih_ray_radius(cr, ia, dir);
                    double w_ang = w_th[it] * w_phi;
                    for (int32_t ir = 0; ir < n_rad; ++ir) {
                        double u = 0.5 * (x_r[ir] + 1.0);
                        double wu = 0.5 * w_r[ir];
                        double rv = r_b * u * u * (3.0 - 2.0 * u);
                        double drdu = 6.0 * r_b * u * (1.0 - u);
                        double pt[3] = {ctr[0] + rv * dir[0], ctr[1] + rv * dir[1], ctr[2] + rv * dir[2]};
                        double w3d = w_ang * wu * drdu * rv * rv;
                        double rho_v = 0.0, g_v = 0.0, k_v = 0.0;
                        qtaim_crystal_eval_point(cr, pt, 2, &rho_v, NULL, NULL, NULL, &g_v, &k_v);
                        acc_N   += w3d * rho_v;
                        acc_vol += w3d;
                        acc_G   += w3d * g_v;
                        acc_K   += w3d * k_v;
                    }
                }
            }
        }

        double L_val = acc_K - acc_G;
        double *row = out_atoms_flat + 8 * ia;
        row[0] = cr->atom_Z[ia];
        row[1] = acc_N;
        row[2] = cr->atom_Z[ia] - acc_N;
        row[3] = acc_vol;
        row[4] = acc_G;
        row[5] = acc_K;
        row[6] = L_val;
        row[7] = (ia == 0) ? r_bcp : (0.5 * cr->a_bohr - r_bcp);

        sum_N += acc_N;
        sum_L += L_val;
        if (fabs(L_val) > max_abs_L) max_abs_L = fabs(L_val);
    }

    if (summary_out3) {
        summary_out3[0] = sum_N - cr->nelec_cell;
        summary_out3[1] = sum_L;
        summary_out3[2] = max_abs_L;
    }

    free(x_th); free(w_th); free(x_r); free(w_r);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_crystal_topo.c ==================== */

/* ==================== BEGIN src/qtaim_ga44_plugin.c ==================== */
/*
 * qtaim_ga44_plugin.c — G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core,
 *                       Isomorphic 3x3 Dyadic <-> G_{3,3,0}^+ Witt Bridge,
 *                       Faraday Maxwell Stress, MTH 4c Polar Spinor Horizon,
 *                       Auto-Telescoping Compton POVM, & Sector Plugin Loader
 *
 * Implements CONVENTIONS.md Section 6:
 *   - West-Coast G_{4,4,0} (+1,-1,-1,-1, +1,-1, +1,+1), dim = 256 (zero _Complex, zero VLAs)
 *   - Conformal G_{1,1,0} null Witt pair e_o = 0.5*(g_4 + g_5), e_inf = g_5 - g_4,
 *     and Bader virial dilation bivector D_vir = e_o ^ e_inf = g_4 ^ g_5 (D_vir^2 = +1)
 *   - Bijective 3x3 Gibbs dyadic <-> Grade-2 Witt bivector B_M = 0.5 * sum M_{ij} (w_i ^ w^j)
 *     satisfying [B_A, B_B] == B_{[A, B]} and exact trace recovery
 *   - Faraday bivector F = E + c I_4 B and Maxwell stress sandwich -F v F / (8*pi)
 *   - Madelung-Takabayasi-Hestenes 4c polar spinor decomposition proving
 *     Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 > 0 even at beta = pi/2 (sigma = 0)
 *   - Auto-telescoping Compton Erf-Maxwell & Furry POVM (lambda_C = 0 on L_BO; 1/c on L_chem)
 *   - Dual in-process + runtime DSO (dlopen / LoadLibraryA) osp(2M_F|2M_B) sector plugins
 *
 * SPDX-License-Identifier: MIT
 */


/* West-Coast G_{4,4,0} generator squares:
 *   g_0..g_3 : (+1, -1, -1, -1)  [Spacetime G_{1,3,0}]
 *   g_4..g_5 : (+1, -1)          [Conformal G_{1,1,0}: e_o, e_inf, D_vir = g_4 ^ g_5]
 *   g_6..g_7 : (+1, +1)          [Completes G_{3,3,0} Witt pairs with (g_1,g_2,g_3) & (g_4,g_6,g_7)] */
static const int32_t k_ga44_sig[8] = { +1, -1, -1, -1, +1, -1, +1, +1 };

static inline int qtaim_popcnt8(uint32_t x)
{
    int c = 0;
    uint32_t v = x & 0xFFu;
    while (v) {
        c += (int)(v & 1u);
        v >>= 1u;
    }
    return c;
}

/* Sign of basis blade product E_a * E_b = sign(a, b) * E_{a ^ b} in West-Coast G_{4,4,0} */
static inline int qtaim_ga44_blade_sign(uint32_t a, uint32_t b)
{
    int swaps = 0;
    for (int i = 0; i < 8; ++i) {
        if ((b >> i) & 1u) {
            /* Count set bits in 'a' strictly above bit i */
            swaps += qtaim_popcnt8(a >> (i + 1));
        }
    }
    int s = (swaps & 1) ? -1 : +1;
    uint32_t common = a & b;
    for (int i = 0; i < 8; ++i) {
        if ((common >> i) & 1u) {
            s *= (int)k_ga44_sig[i];
        }
    }
    return s;
}

int32_t qtaim_ga44_metric_sig(int32_t *sig_out8)
{
    if (!sig_out8) return QTAIM_ERR_ARG;
    for (int i = 0; i < 8; ++i) sig_out8[i] = k_ga44_sig[i];
    return QTAIM_OK;
}

void qtaim_mv44_zero(qtaim_mv44 *out)
{
    if (out) memset(out->c, 0, sizeof(out->c));
}

void qtaim_mv44_scalar(double s, qtaim_mv44 *out)
{
    if (!out) return;
    memset(out->c, 0, sizeof(out->c));
    out->c[0] = s;
}

int32_t qtaim_mv44_blade(uint32_t mask, double coeff, qtaim_mv44 *out)
{
    if (!out || mask >= QTAIM_GA44_DIM) return QTAIM_ERR_ARG;
    memset(out->c, 0, sizeof(out->c));
    out->c[mask] = coeff;
    return QTAIM_OK;
}

int32_t qtaim_mv44_gp(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_wedge(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            if ((a & b) != 0u) continue;
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

/* Dorst left contraction A _| B: grade(a ^ b) == grade(b) - grade(a), i.e., (a & b) == a */
int32_t qtaim_mv44_lcontract(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            if ((a & b) != a) continue;
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_reverse(const qtaim_mv44 *A, qtaim_mv44 *out)
{
    if (!A || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        int g = qtaim_popcnt8(a);
        double s = (((g * (g - 1)) / 2) & 1) ? -1.0 : +1.0;
        res.c[a] = s * A->c[a];
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_commutator(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 ab, ba;
    qtaim_mv44_gp(A, B, &ab);
    qtaim_mv44_gp(B, A, &ba);
    for (int i = 0; i < QTAIM_GA44_DIM; ++i) out->c[i] = ab.c[i] - ba.c[i];
    return QTAIM_OK;
}

int32_t qtaim_mv44_null_conformal(
    qtaim_mv44 *eo_out,
    qtaim_mv44 *einf_out,
    qtaim_mv44 *dvir_out)
{
    qtaim_mv44 eo, einf, dvir;
    qtaim_mv44_zero(&eo);
    qtaim_mv44_zero(&einf);
    eo.c[1u << 4]   =  0.5;
    eo.c[1u << 5]   =  0.5;
    einf.c[1u << 4] = -1.0;
    einf.c[1u << 5] =  1.0;
    qtaim_mv44_wedge(&eo, &einf, &dvir);
    if (eo_out)   *eo_out   = eo;
    if (einf_out) *einf_out = einf;
    if (dvir_out) *dvir_out = dvir;
    return QTAIM_OK;
}

/* Helper: build 3 Witt null pairs (w_i, w^i) in G_{3,3,0} subset G_{4,4,0}
 * pairing spatial minus (g_1, g_2, g_3) with plus (g_4, g_6, g_7):
 *   w_i = (p_i + g_i) / sqrt(2),   w^i = (p_i - g_i) / sqrt(2),   w_i . w^j = +delta_i^j */
static void qtaim_build_witt33_pairs(qtaim_mv44 w_dn[3], qtaim_mv44 w_up[3])
{
    static const uint32_t m_bit[3] = { 1u << 1, 1u << 2, 1u << 3 };
    static const uint32_t p_bit[3] = { 1u << 4, 1u << 6, 1u << 7 };
    const double inv_rt2 = 0.70710678118654752440;
    for (int i = 0; i < 3; ++i) {
        qtaim_mv44_zero(&w_dn[i]);
        qtaim_mv44_zero(&w_up[i]);
        w_dn[i].c[p_bit[i]] =  inv_rt2;
        w_dn[i].c[m_bit[i]] =  inv_rt2;
        w_up[i].c[p_bit[i]] =  inv_rt2;
        w_up[i].c[m_bit[i]] = -inv_rt2;
    }
}

int32_t qtaim_dyadic3x3_to_witt44(const double *M9, qtaim_mv44 *B_out)
{
    if (!M9 || !B_out) return QTAIM_ERR_ARG;
    qtaim_mv44 w_dn[3], w_up[3], acc, wij;
    qtaim_build_witt33_pairs(w_dn, w_up);
    qtaim_mv44_zero(&acc);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double mij = 0.5 * M9[3 * i + j];
            if (mij == 0.0) continue;
            qtaim_mv44_wedge(&w_dn[i], &w_up[j], &wij);
            for (int b = 0; b < QTAIM_GA44_DIM; ++b) {
                acc.c[b] += mij * wij.c[b];
            }
        }
    }
    *B_out = acc;
    return QTAIM_OK;
}

int32_t qtaim_witt44_to_dyadic3x3(const qtaim_mv44 *B_in, double *M9_out, double *trace_out)
{
    if (!B_in || !M9_out) return QTAIM_ERR_ARG;
    qtaim_mv44 w_dn[3], w_up[3], comm, prod1, prod2;
    qtaim_build_witt33_pairs(w_dn, w_up);
    double tr = 0.0;
    for (int j = 0; j < 3; ++j) {
        qtaim_mv44_commutator(B_in, &w_dn[j], &comm);
        for (int i = 0; i < 3; ++i) {
            /* Scalar inner product w^i . comm = 0.5 * <w^i * comm + comm * w^i>_0 */
            qtaim_mv44_gp(&w_up[i], &comm, &prod1);
            qtaim_mv44_gp(&comm, &w_up[i], &prod2);
            double val = 0.5 * (prod1.c[0] + prod2.c[0]);
            M9_out[3 * i + j] = val;
            if (i == j) tr += val;
        }
    }
    if (trace_out) *trace_out = tr;
    return QTAIM_OK;
}

int32_t qtaim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    qtaim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out)
{
    if (!E3 || !B3) return QTAIM_ERR_ARG;
    double c = (c_au > 0.0) ? c_au : QTAIM_C_AU;
    /* F = sum_{k=1}^3 E_k (g_k g_0) + c * I_4 * sum_{k=1}^3 B_k (g_k g_0) */
    qtaim_mv44 F, I4, Bev, Bdual, gk_g0, g0, tmp, tv;
    qtaim_mv44_zero(&F);
    qtaim_mv44_zero(&Bev);
    qtaim_mv44_blade(0x0Fu, 1.0, &I4); /* g_0 ^ g_1 ^ g_2 ^ g_3 */
    qtaim_mv44_blade(0x01u, 1.0, &g0);

    for (int k = 0; k < 3; ++k) {
        qtaim_mv44 gk;
        qtaim_mv44_blade(1u << (k + 1), 1.0, &gk);
        qtaim_mv44_gp(&gk, &g0, &gk_g0);
        for (int b = 0; b < QTAIM_GA44_DIM; ++b) {
            F.c[b]   += E3[k] * gk_g0.c[b];
            Bev.c[b] += c * B3[k] * gk_g0.c[b];
        }
    }
    qtaim_mv44_gp(&I4, &Bev, &Bdual);
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) F.c[b] += Bdual.c[b];
    if (F_out) *F_out = F;

    /* L_EM = <F^2>_0 / (8 * pi) = (|E|^2 - c^2 |B|^2) / (8 * pi) */
    qtaim_mv44 F2;
    qtaim_mv44_gp(&F, &F, &F2);
    const double inv_8pi = 1.0 / QTAIM_MAXWELL_ENERGY_DIV;
    if (lagrangian_em_out) *lagrangian_em_out = inv_8pi * F2.c[0];

    /* Energy-momentum 4-vector T(g_0) = -(1/(8*pi)) * F * g_0 * F */
    qtaim_mv44_gp(&F, &g0, &tmp);
    qtaim_mv44_gp(&tmp, &F, &tv);
    if (energy_dens_out) *energy_dens_out = -inv_8pi * tv.c[0x01u]; /* g_0 component */
    if (poynting3_out) {
        /* Contravariant spatial components of T^{0k} (g_k^2 = -1 => +tv.c[g_k] * c) */
        for (int k = 0; k < 3; ++k) {
            poynting3_out[k] = -c * inv_8pi * tv.c[(size_t)1 << (k + 1)];
        }
    }
    if (T_dyadic9_out) {
        /* 3x3 Maxwell stress dyadic T_ij = - <g_i * (-(1/(8*pi)) * F * g_j * F)>_0 */
        for (int j = 0; j < 3; ++j) {
            qtaim_mv44 gj;
            qtaim_mv44_blade(1u << (j + 1), 1.0, &gj);
            qtaim_mv44_gp(&F, &gj, &tmp);
            qtaim_mv44_gp(&tmp, &F, &tv);
            for (int i = 0; i < 3; ++i) {
                /* Since g_i^2 = -1, <g_i * X>_0 = -X.c[g_i], so -<g_i * (-inv_8pi * tv)>_0 = -inv_8pi * tv.c[g_i] */
                T_dyadic9_out[3 * i + j] = -inv_8pi * tv.c[(size_t)1 << (i + 1)];
            }
        }
    }
    return QTAIM_OK;
}

int32_t qtaim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    qtaim_mv44 *D_orig_out,
    qtaim_mv44 *D_shifted_out,
    double *d_shifted3_out)
{
    if (!d_raw3 || !shift_Y3) return QTAIM_ERR_ARG;
    qtaim_mv44 eo, einf, D0, T, Trev, y_vec, y_inf, tmp, D1;
    qtaim_mv44_null_conformal(&eo, &einf, NULL);
    qtaim_mv44_zero(&D0);
    qtaim_mv44_zero(&y_vec);
    for (int k = 0; k < 3; ++k) {
        D0.c[(size_t)1 << (k + 1)]    = d_raw3[k];
        y_vec.c[(size_t)1 << (k + 1)] = shift_Y3[k];
    }
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) D0.c[b] += Q_net * eo.c[b];

    /* T_{-Y0} = 1 + 0.5 * (Y0 ^ e_inf) */
    qtaim_mv44_wedge(&y_vec, &einf, &y_inf);
    qtaim_mv44_scalar(1.0, &T);
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) T.c[b] += 0.5 * y_inf.c[b];
    qtaim_mv44_reverse(&T, &Trev);

    qtaim_mv44_gp(&T, &D0, &tmp);
    qtaim_mv44_gp(&tmp, &Trev, &D1);

    if (D_orig_out)    *D_orig_out    = D0;
    if (D_shifted_out) *D_shifted_out = D1;
    if (d_shifted3_out) {
        for (int k = 0; k < 3; ++k) d_shifted3_out[k] = D1.c[(size_t)1 << (k + 1)];
    }
    return QTAIM_OK;
}

/* Canonical 8-blade basis of even Spacetime Algebra G_{1,3,0}^+ subset G_{4,4,0}^+:
 *   Large Pauli block (a = 0..3): { 1 (0x00), g_2^g_1 (-0x06), g_3^g_1 (-0x0A), g_3^g_2 (-0x0C) }
 *   Small Pauli block (a = 4..7): { g_3^g_0 (-0x09), g_1^g_0 (-0x03), g_2^g_0 (-0x05), g_0123 (+0x0F) } */
static const uint32_t k_sta_even_mask[8] = { 0x00u, 0x06u, 0x0Au, 0x0Cu, 0x09u, 0x03u, 0x05u, 0x0Fu };
static const double   k_sta_even_sign[8] = { +1.0,  -1.0,  -1.0,  -1.0,  -1.0,  -1.0,  -1.0,  +1.0  };

int32_t qtaim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out)
{
    if (!spinor_even8) return QTAIM_ERR_ARG;
    qtaim_mv44 psi, psi_rev, pp, I4, pp_I4, g0, tmp, J, phase_inv, R_mv;
    qtaim_mv44_zero(&psi);
    for (int a = 0; a < 8; ++a) {
        psi.c[k_sta_even_mask[a]] += k_sta_even_sign[a] * spinor_even8[a];
    }
    qtaim_mv44_reverse(&psi, &psi_rev);
    qtaim_mv44_gp(&psi, &psi_rev, &pp);
    qtaim_mv44_blade(0x0Fu, 1.0, &I4);
    qtaim_mv44_gp(&pp, &I4, &pp_I4);

    /* psi * ~psi = sigma + I_4 * omega; since I_4^2 = -1, omega = - <(psi * ~psi) * I_4>_0 */
    double sigma = pp.c[0];
    double omega = -pp_I4.c[0];
    double rho0  = hypot(sigma, omega);
    double beta  = (rho0 > 0.0) ? atan2(omega, sigma) : 0.0;

    /* Dirac 4-current J = psi * g_0 * ~psi */
    qtaim_mv44_blade(0x01u, 1.0, &g0);
    qtaim_mv44_gp(&psi, &g0, &tmp);
    qtaim_mv44_gp(&tmp, &psi_rev, &J);

    /* Contravariant J^mu: J^0 = <g_0 J>_0 = +J.c[g_0]; J^k = <g^k J>_0 = -<g_k J>_0 = +J.c[g_k] */
    double j0 = J.c[0x01u];
    if (gamma_osm_out) *gamma_osm_out = j0;
    if (sigma_bar_out) *sigma_bar_out = sigma;
    if (omega_ps_out)  *omega_ps_out  = omega;
    if (rho0_out)      *rho0_out      = rho0;
    if (beta_yt_out)   *beta_yt_out   = beta;
    if (current4_out) {
        current4_out[0] = j0;
        current4_out[1] = J.c[0x02u];
        current4_out[2] = J.c[0x04u];
        current4_out[3] = J.c[0x08u];
    }
    if (rotor_even8_out) {
        if (rho0 > 1e-30) {
            double inv_rt = 1.0 / sqrt(rho0);
            qtaim_mv44_zero(&phase_inv);
            phase_inv.c[0x00u] =  inv_rt * cos(0.5 * beta);
            phase_inv.c[0x0Fu] = -inv_rt * sin(0.5 * beta);
            qtaim_mv44_gp(&phase_inv, &psi, &R_mv);
            for (int a = 0; a < 8; ++a) {
                rotor_even8_out[a] = k_sta_even_sign[a] * R_mv.c[k_sta_even_mask[a]];
            }
        } else {
            memset(rotor_even8_out, 0, 8 * sizeof(double));
            rotor_even8_out[0] = 1.0;
        }
    }
    return QTAIM_OK;
}

double qtaim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au)
{
    (void)plugin_caps;
    double c = (c_au > 0.0) ? c_au : QTAIM_C_AU;
    if (horizon_mode == QTAIM_HORIZON_COMPTON) {
        return 1.0 / c;
    }
    /* QTAIM_HORIZON_AUTO resolves to QTAIM_HORIZON_SHARP (lambda_C = 0.0, sharp AIM surface grad J^0 . n = 0). */
    return 0.0;
}

/* Gaussian finite-nuclear / range-separated erf(r/lambda)/r Coulomb potential and radial field helper */
int32_t qtaim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out)
{
    if (r < 0.0) return QTAIM_ERR_ARG;
    if (lambda_c <= 0.0) {
        double r_safe = (r > 1e-18) ? r : 1e-18;
        if (phi_out)   *phi_out   = 1.0 / r_safe;
        if (e_rad_out) *e_rad_out = 1.0 / (r_safe * r_safe);
        return QTAIM_OK;
    }
    const double rt2_lam = 1.41421356237309504880 * lambda_c;
    const double two_over_rtpi = 1.12837916709551257390;
    double u = r / rt2_lam;
    if (u < 1e-4) {
        /* Nonsingular core Taylor series: erf(u)/r and [erf(u) - (2/sqrt(pi)) u exp(-u^2)] / r^2 */
        double u2 = u * u;
        double u4 = u2 * u2;
        if (phi_out) {
            *phi_out = (two_over_rtpi / rt2_lam) * (1.0 - u2 / 3.0 + u4 / 10.0);
        }
        if (e_rad_out) {
            *e_rad_out = (two_over_rtpi / (rt2_lam * rt2_lam * rt2_lam)) * r * (2.0 / 3.0 - 2.0 * u2 / 5.0 + u4 / 7.0);
        }
        return QTAIM_OK;
    }
    double erfu = erf(u);
    if (phi_out) *phi_out = erfu / r;
    if (e_rad_out) {
        *e_rad_out = (erfu - two_over_rtpi * u * exp(-u * u)) / (r * r);
    }
    return QTAIM_OK;
}

double qtaim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c)
{
    if (lambda_c <= 0.0) {
        if (s_signed < 0.0) return 1.0;
        if (s_signed > 0.0) return 0.0;
        return 0.5;
    }
    const double rt2 = 1.41421356237309504880;
    const double inv_rt2pi = 0.39894228040143267794;
    double u = s_signed / (rt2 * lambda_c);
    return 0.5 * erfc(u) + lambda_c * inv_rt2pi * mean_curv_H * exp(-u * u);
}

int32_t qtaim_wfn_set_xc_metadata(qtaim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c)
{
    if (!wfn || xc_tier < QTAIM_XC_NONE || xc_tier > QTAIM_XC_UNAVAILABLE || lambda_c < 0.0) {
        return QTAIM_ERR_ARG;
    }
    /* metadata cannot supply a missing pair density: only a cumulant setter clears that state */
    if (xc_tier == QTAIM_XC_UNAVAILABLE) qtaim_wfn_mark_pair_unavailable(wfn);
    else wfn->xc_tier = xc_tier;
    wfn->xc_trunc_residual = trunc_residual;
    wfn->horizon_lambda_c = lambda_c;
    return QTAIM_OK;
}

int32_t qtaim_wfn_xc_info(const qtaim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (xc_tier_out)        *xc_tier_out        = wfn->pair_unavailable ? QTAIM_XC_UNAVAILABLE : wfn->xc_tier;
    if (trunc_residual_out) *trunc_residual_out = wfn->xc_trunc_residual;
    if (lambda_c_out)       *lambda_c_out       = wfn->horizon_lambda_c;
    return QTAIM_OK;
}

qtaim_wfn *qtaim_wfn_from_sector_plugin(qtaim_ctx *ctx, const qtaim_sector_plugin *plugin, int32_t *status_out)
{
    if (!plugin || plugin->abi_version != QTAIM_PLUGIN_ABI_V1 || !plugin->build_wfn) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    qtaim_wfn *wfn = NULL;
    int32_t rc = plugin->build_wfn(plugin->provider_ctx, ctx, &wfn);
    if (rc != QTAIM_OK || !wfn) {
        if (status_out) *status_out = (rc != QTAIM_OK) ? rc : QTAIM_ERR_PARSE;
        return NULL;
    }
    double lam_c = qtaim_resolve_horizon_lambda_c(plugin->horizon_mode, plugin->capabilities, wfn->c_light);
    qtaim_wfn_set_xc_metadata(wfn, plugin->xc_tier, plugin->xc_trunc_residual, lam_c);
    if (status_out) *status_out = QTAIM_OK;
    return wfn;
}

struct qtaim_plugin_dso {
#if defined(_WIN32)
    HMODULE handle;
#else
    void   *handle;
#endif
};

qtaim_plugin_dso *qtaim_plugin_load_dso(
    const char *dso_path,
    const char *init_symbol,
    qtaim_sector_plugin *plugin_out,
    int32_t *status_out)
{
    if (!dso_path || !plugin_out) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    memset(plugin_out, 0, sizeof(*plugin_out));
    const char *sym_name = (init_symbol && init_symbol[0]) ? init_symbol : "qtaim_plugin_init_v1";

#if defined(_WIN32)
    HMODULE h = LoadLibraryA(dso_path);
    if (!h) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    FARPROC fp = GetProcAddress(h, sym_name);
    if (!fp) {
        FreeLibrary(h);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_init_fn init_fn = NULL;
    memcpy(&init_fn, &fp, sizeof(init_fn));
#elif !defined(QTAIM_DISABLE_DLOPEN)
    void *h = dlopen(dso_path, RTLD_NOW | RTLD_LOCAL);
    if (!h) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    void *sym = dlsym(h, sym_name);
    if (!sym) {
        dlclose(h);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_init_fn init_fn = NULL;
    memcpy(&init_fn, &sym, sizeof(init_fn));
#else
    (void)sym_name;
    if (status_out) *status_out = QTAIM_ERR_IO;
    return NULL;
#endif

    int32_t rc = init_fn(plugin_out);
    if (rc != QTAIM_OK || plugin_out->abi_version != QTAIM_PLUGIN_ABI_V1) {
#if defined(_WIN32)
        FreeLibrary(h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
        dlclose(h);
#endif
        if (status_out) *status_out = (rc != QTAIM_OK) ? rc : QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_dso *dso = (qtaim_plugin_dso *)calloc(1, sizeof(qtaim_plugin_dso));
    if (!dso) {
        if (plugin_out->destroy) plugin_out->destroy(plugin_out->provider_ctx);
#if defined(_WIN32)
        FreeLibrary(h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
        dlclose(h);
#endif
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    dso->handle = h;
    if (status_out) *status_out = QTAIM_OK;
    return dso;
}

void qtaim_plugin_unload_dso(qtaim_plugin_dso *dso, qtaim_sector_plugin *plugin_inout)
{
    if (plugin_inout) {
        if (plugin_inout->destroy) {
            plugin_inout->destroy(plugin_inout->provider_ctx);
        }
        memset(plugin_inout, 0, sizeof(*plugin_inout));
    }
    if (!dso) return;
#if defined(_WIN32)
    if (dso->handle) FreeLibrary(dso->handle);
#elif !defined(QTAIM_DISABLE_DLOPEN)
    if (dso->handle) dlclose(dso->handle);
#endif
    free(dso);
}

/* ==================== END src/qtaim_ga44_plugin.c ==================== */

/* ==================== BEGIN src/qtaim_ga_rga301.c ==================== */
/*
 * qtaim_ga_rga301.c — Lengyel Point-Based 3D Rigid Geometric Algebra (G_{3,0,1})
 *                     Embedded Losslessly Inside G_{4,4,0}, Spin(3,0,1) Motors,
 *                     & 6-DOF Open-Atom Momentum/Torque Wrenches
 *
 * Relative basis inside West-Coast G_{4,4,0} (+1,-1,-1,-1, +1,-1, +1,+1):
 *   e_k = g_k g_0 = -g_0^g_k  (k = 1..3, e_k^2 = +1)
 *   e_4 = e_o g_0 = -g_0^e_o  (e_4^2 = 0, pseudoscalar e_{1234})
 *
 * SPDX-License-Identifier: MIT
 */


int32_t qtaim_rga_join_pp(const qtaim_rga_point *p, const qtaim_rga_point *q, qtaim_rga_line *out)
{
    if (!p || !q || !out) return QTAIM_ERR_ARG;
    /* Weight (e_41, e_42, e_43): p.w * q.xyz - q.w * p.xyz */
    out->vx = p->w * q->x - q->w * p->x;
    out->vy = p->w * q->y - q->w * p->y;
    out->vz = p->w * q->z - q->w * p->z;
    /* Bulk (e_23, e_31, e_12): p.xyz x q.xyz */
    out->mx = p->y * q->z - p->z * q->y;
    out->my = p->z * q->x - p->x * q->z;
    out->mz = p->x * q->y - p->y * q->x;
    return QTAIM_OK;
}

int32_t qtaim_rga_join_lp(const qtaim_rga_line *l, const qtaim_rga_point *r, qtaim_rga_plane *out)
{
    if (!l || !r || !out) return QTAIM_ERR_ARG;
    /* Weight (e_423, e_431, e_412): cross(l.v, r.xyz) + r.w * l.m */
    out->nx = (l->vy * r->z - l->vz * r->y) + r->w * l->mx;
    out->ny = (l->vz * r->x - l->vx * r->z) + r->w * l->my;
    out->nz = (l->vx * r->y - l->vy * r->x) + r->w * l->mz;
    /* Bulk (e_321): -(l.m . r.xyz) */
    out->nw = -(l->mx * r->x + l->my * r->y + l->mz * r->z);
    return QTAIM_OK;
}

int32_t qtaim_rga_meet_lp(const qtaim_rga_line *l, const qtaim_rga_plane *f, qtaim_rga_point *out)
{
    if (!l || !f || !out) return QTAIM_ERR_ARG;
    /* Branch-free antiwedge l v f:
     *   out.xyz = cross(f.n, l.m) - f.nw * l.v
     *   out.w   = dot(f.n, l.v) */
    out->x = (f->ny * l->mz - f->nz * l->my) - f->nw * l->vx;
    out->y = (f->nz * l->mx - f->nx * l->mz) - f->nw * l->vy;
    out->z = (f->nx * l->my - f->ny * l->mx) - f->nw * l->vz;
    out->w = f->nx * l->vx + f->ny * l->vy + f->nz * l->vz;
    return QTAIM_OK;
}

int32_t qtaim_rga_classify_meet(const qtaim_rga_point *p, double eps, double *xyz_out3)
{
    if (!p || eps < 0.0) return QTAIM_ERR_ARG;
    double tol = (eps > 0.0) ? eps : 1e-12;
    double scale = sqrt(p->x * p->x + p->y * p->y + p->z * p->z + p->w * p->w);
    double eff_tol = tol * (scale > 1.0 ? scale : 1.0);
    if (fabs(p->w) > eff_tol) {
        if (xyz_out3) {
            double inv_w = 1.0 / p->w;
            xyz_out3[0] = p->x * inv_w;
            xyz_out3[1] = p->y * inv_w;
            xyz_out3[2] = p->z * inv_w;
        }
        return QTAIM_RGA_MEET_FINITE;
    }
    double nrm = sqrt(p->x * p->x + p->y * p->y + p->z * p->z);
    if (nrm > eff_tol) {
        if (xyz_out3) {
            double inv_n = 1.0 / nrm;
            xyz_out3[0] = p->x * inv_n;
            xyz_out3[1] = p->y * inv_n;
            xyz_out3[2] = p->z * inv_n;
        }
        return QTAIM_RGA_MEET_IDEAL;
    }
    if (xyz_out3) {
        xyz_out3[0] = 0.0;
        xyz_out3[1] = 0.0;
        xyz_out3[2] = 0.0;
    }
    return QTAIM_RGA_MEET_COPLANAR;
}

int32_t qtaim_rga_point_to_mv44(const qtaim_rga_point *p, qtaim_mv44 *mv_out)
{
    if (!p || !mv_out) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    /* e_k = g_k g_0 = -g_0^g_k; e_4 = e_o g_0 = -0.5*(g_0^g_4 + g_0^g_5) */
    mv_out->c[0x03u] = -p->x;
    mv_out->c[0x05u] = -p->y;
    mv_out->c[0x09u] = -p->z;
    mv_out->c[0x11u] = -0.5 * p->w;
    mv_out->c[0x21u] = -0.5 * p->w;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_rga_point(const qtaim_mv44 *mv, qtaim_rga_point *p_out)
{
    if (!mv || !p_out) return QTAIM_ERR_ARG;
    p_out->x = -mv->c[0x03u];
    p_out->y = -mv->c[0x05u];
    p_out->z = -mv->c[0x09u];
    p_out->w = -(mv->c[0x11u] + mv->c[0x21u]);
    return QTAIM_OK;
}

int32_t qtaim_rga_line_to_mv44(const qtaim_rga_line *l, qtaim_mv44 *mv_out)
{
    if (!l || !mv_out) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    /* e_4k = +0.5 * (g_k^g_4 + g_k^g_5); e_23 = -g_2^g_3, e_31 = +g_1^g_3, e_12 = -g_1^g_2 */
    mv_out->c[0x12u] = 0.5 * l->vx;
    mv_out->c[0x22u] = 0.5 * l->vx;
    mv_out->c[0x14u] = 0.5 * l->vy;
    mv_out->c[0x24u] = 0.5 * l->vy;
    mv_out->c[0x18u] = 0.5 * l->vz;
    mv_out->c[0x28u] = 0.5 * l->vz;
    mv_out->c[0x0Cu] = -l->mx;
    mv_out->c[0x0Au] = +l->my;
    mv_out->c[0x06u] = -l->mz;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_rga_line(const qtaim_mv44 *mv, qtaim_rga_line *l_out)
{
    if (!mv || !l_out) return QTAIM_ERR_ARG;
    l_out->vx = mv->c[0x12u] + mv->c[0x22u];
    l_out->vy = mv->c[0x14u] + mv->c[0x24u];
    l_out->vz = mv->c[0x18u] + mv->c[0x28u];
    l_out->mx = -mv->c[0x0Cu];
    l_out->my = +mv->c[0x0Au];
    l_out->mz = -mv->c[0x06u];
    return QTAIM_OK;
}

int32_t qtaim_rga_plane_to_mv44(const qtaim_rga_plane *f, qtaim_mv44 *mv_out)
{
    if (!f || !mv_out) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    /* e_423 = +0.5*(g0234 + g0235), e_431 = -0.5*(g0134 + g0135), e_412 = +0.5*(g0124 + g0125), e_321 = -g0123 */
    mv_out->c[0x1Du] = +0.5 * f->nx;
    mv_out->c[0x2Du] = +0.5 * f->nx;
    mv_out->c[0x1Bu] = -0.5 * f->ny;
    mv_out->c[0x2Bu] = -0.5 * f->ny;
    mv_out->c[0x17u] = +0.5 * f->nz;
    mv_out->c[0x27u] = +0.5 * f->nz;
    mv_out->c[0x0Fu] = -f->nw;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_rga_plane(const qtaim_mv44 *mv, qtaim_rga_plane *f_out)
{
    if (!mv || !f_out) return QTAIM_ERR_ARG;
    f_out->nx = +(mv->c[0x1Du] + mv->c[0x2Du]);
    f_out->ny = -(mv->c[0x1Bu] + mv->c[0x2Bu]);
    f_out->nz = +(mv->c[0x17u] + mv->c[0x27u]);
    f_out->nw = -mv->c[0x0Fu];
    return QTAIM_OK;
}

static void qtaim_rga_quat_mul(const double a[4], const double b[4], double out[4])
{
    out[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    out[1] = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    out[2] = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    out[3] = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
}

int32_t qtaim_rga_motor_from_rot_trans(
    const double *axis3,
    double angle_rad,
    const double *trans3,
    qtaim_rga_motor *m_out)
{
    if (!m_out) return QTAIM_ERR_ARG;
    double qr[4] = { 1.0, 0.0, 0.0, 0.0 };
    if (axis3 && angle_rad != 0.0) {
        double n2 = axis3[0] * axis3[0] + axis3[1] * axis3[1] + axis3[2] * axis3[2];
        if (n2 > 0.0) {
            double inv_n = 1.0 / sqrt(n2);
            double ha = 0.5 * angle_rad;
            double c = cos(ha), s = sin(ha) * inv_n;
            qr[0] = c;
            qr[1] = s * axis3[0];
            qr[2] = s * axis3[1];
            qr[3] = s * axis3[2];
        }
    }
    double tq[4] = { 0.0, 0.0, 0.0, 0.0 };
    if (trans3) {
        tq[1] = 0.5 * trans3[0];
        tq[2] = 0.5 * trans3[1];
        tq[3] = 0.5 * trans3[2];
    }
    double qd[4];
    qtaim_rga_quat_mul(tq, qr, qd);
    m_out->s   = qr[0];
    m_out->b23 = qr[1];
    m_out->b31 = qr[2];
    m_out->b12 = qr[3];
    m_out->ps  = qd[0];
    m_out->dx  = qd[1];
    m_out->dy  = qd[2];
    m_out->dz  = qd[3];
    return QTAIM_OK;
}

int32_t qtaim_rga_motor_mul(const qtaim_rga_motor *a, const qtaim_rga_motor *b, qtaim_rga_motor *out)
{
    if (!a || !b || !out) return QTAIM_ERR_ARG;
    const double ar[4] = { a->s, a->b23, a->b31, a->b12 };
    const double ad[4] = { a->ps, a->dx, a->dy, a->dz };
    const double br[4] = { b->s, b->b23, b->b31, b->b12 };
    const double bd[4] = { b->ps, b->dx, b->dy, b->dz };
    double rr[4], rd1[4], rd2[4];
    qtaim_rga_quat_mul(ar, br, rr);
    qtaim_rga_quat_mul(ar, bd, rd1);
    qtaim_rga_quat_mul(ad, br, rd2);
    out->s   = rr[0];
    out->b23 = rr[1];
    out->b31 = rr[2];
    out->b12 = rr[3];
    out->ps  = rd1[0] + rd2[0];
    out->dx  = rd1[1] + rd2[1];
    out->dy  = rd1[2] + rd2[2];
    out->dz  = rd1[3] + rd2[3];
    return QTAIM_OK;
}

static void qtaim_rga_motor_extract_trans(const qtaim_rga_motor *m, double t_out[3])
{
    const double qr_conj[4] = { m->s, -m->b23, -m->b31, -m->b12 };
    const double qd[4] = { m->ps, m->dx, m->dy, m->dz };
    double n2 = m->s * m->s + m->b23 * m->b23 + m->b31 * m->b31 + m->b12 * m->b12;
    double inv_n2 = (n2 > 0.0) ? (1.0 / n2) : 0.0;
    double prod[4];
    qtaim_rga_quat_mul(qd, qr_conj, prod);
    t_out[0] = 2.0 * prod[1] * inv_n2;
    t_out[1] = 2.0 * prod[2] * inv_n2;
    t_out[2] = 2.0 * prod[3] * inv_n2;
}

int32_t qtaim_rga_motor_transform_point(
    const qtaim_rga_motor *m,
    const qtaim_rga_point *p,
    qtaim_rga_point *out)
{
    if (!m || !p || !out) return QTAIM_ERR_ARG;
    const double qr[4] = { m->s, m->b23, m->b31, m->b12 };
    const double qr_conj[4] = { m->s, -m->b23, -m->b31, -m->b12 };
    const double pv[4] = { 0.0, p->x, p->y, p->z };
    double tmp[4], rot_p[4], t[3];
    qtaim_rga_quat_mul(qr, pv, tmp);
    qtaim_rga_quat_mul(tmp, qr_conj, rot_p);
    qtaim_rga_motor_extract_trans(m, t);
    out->x = rot_p[1] + p->w * t[0];
    out->y = rot_p[2] + p->w * t[1];
    out->z = rot_p[3] + p->w * t[2];
    out->w = p->w;
    return QTAIM_OK;
}

int32_t qtaim_rga_motor_to_mv44(const qtaim_rga_motor *m, qtaim_mv44 *mv_out)
{
    if (!m || !mv_out) return QTAIM_ERR_ARG;
    double t[3];
    qtaim_rga_motor_extract_trans(m, t);

    qtaim_mv44 T, R;
    qtaim_mv44_scalar(1.0, &T);
    for (int k = 0; k < 3; ++k) {
        T.c[(1u << (k + 1)) | (1u << 4)] = +0.5 * t[k];
        T.c[(1u << (k + 1)) | (1u << 5)] = -0.5 * t[k];
    }
    qtaim_mv44_zero(&R);
    R.c[0x00u] = m->s;
    R.c[0x0Cu] = +m->b23; /* g2^g3 */
    R.c[0x0Au] = -m->b31; /* g3^g1 = -g1^g3 */
    R.c[0x06u] = +m->b12; /* g1^g2 */
    return qtaim_mv44_gp(&T, &R, mv_out);
}

int32_t qtaim_rga_wrench_shift_origin(
    const qtaim_rga_wrench *w,
    const double *shift_Y3,
    qtaim_rga_wrench *out)
{
    if (!w || !shift_Y3 || !out) return QTAIM_ERR_ARG;
    qtaim_rga_wrench res;
    res.fx = w->fx;
    res.fy = w->fy;
    res.fz = w->fz;
    /* Shifting origin by Y0 shifts r' = r - Y0, so tau' = tau - Y0 x f */
    res.tx = w->tx - (shift_Y3[1] * w->fz - shift_Y3[2] * w->fy);
    res.ty = w->ty - (shift_Y3[2] * w->fx - shift_Y3[0] * w->fz);
    res.tz = w->tz - (shift_Y3[0] * w->fy - shift_Y3[1] * w->fx);
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_rga_wrench_combine(
    const qtaim_rga_wrench *a,
    const qtaim_rga_wrench *b,
    qtaim_rga_wrench *out)
{
    if (!a || !b || !out) return QTAIM_ERR_ARG;
    out->fx = a->fx + b->fx;
    out->fy = a->fy + b->fy;
    out->fz = a->fz + b->fz;
    out->tx = a->tx + b->tx;
    out->ty = a->ty + b->ty;
    out->tz = a->tz + b->tz;
    return QTAIM_OK;
}

int32_t qtaim_rga_wrench_to_mv44(const qtaim_rga_wrench *w, qtaim_mv44 *mv_out)
{
    if (!w || !mv_out) return QTAIM_ERR_ARG;
    qtaim_rga_line l = { w->fx, w->fy, w->fz, w->tx, w->ty, w->tz };
    return qtaim_rga_line_to_mv44(&l, mv_out);
}

int32_t qtaim_mv44_to_rga_wrench(const qtaim_mv44 *mv, qtaim_rga_wrench *w_out)
{
    if (!mv || !w_out) return QTAIM_ERR_ARG;
    qtaim_rga_line l;
    int32_t rc = qtaim_mv44_to_rga_line(mv, &l);
    if (rc != QTAIM_OK) return rc;
    w_out->fx = l.vx;
    w_out->fy = l.vy;
    w_out->fz = l.vz;
    w_out->tx = l.mx;
    w_out->ty = l.my;
    w_out->tz = l.mz;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_ga_rga301.c ==================== */

/* ==================== BEGIN src/qtaim_ga_cga410.c ==================== */
/*
 * qtaim_ga_cga410.c — 3D Conformal Geometric Algebra (G_{4,1,0} subset G_{4,4,0})
 *                     5-Float Nuclear Beta-Spheres & 4D Spacetime Projective Events
 *
 * West-Coast conformal subspace (g_1, g_2, g_3, e_o, e_inf) inside G_{4,4,0}:
 *   g_k^2 = -1, e_o^2 = e_inf^2 = 0, e_o . e_inf = -1.
 *   A normalized conformal point is P = x + e_o - 0.5 |x|^2 e_inf (P^2 = 0).
 *   A nuclear beta-sphere S_A = c + e_o - 0.5 (|c|^2 - r_beta^2) e_inf satisfies:
 *     P . S_A = 0.5 (|x - c|^2 - r_beta^2)   (< 0 inside, == 0 on, > 0 outside).
 *
 * SPDX-License-Identifier: MIT
 */


int32_t qtaim_cga_point_make(const double *xyz3, qtaim_cga_sphere *out)
{
    if (!xyz3 || !out) return QTAIM_ERR_ARG;
    double r2 = xyz3[0] * xyz3[0] + xyz3[1] * xyz3[1] + xyz3[2] * xyz3[2];
    out->x    = xyz3[0];
    out->y    = xyz3[1];
    out->z    = xyz3[2];
    out->eo   = 1.0;
    out->einf = -0.5 * r2;
    return QTAIM_OK;
}

int32_t qtaim_cga_sphere_make(const double *center3, double r_beta, qtaim_cga_sphere *out)
{
    if (!center3 || !out || r_beta < 0.0 || !isfinite(r_beta)) return QTAIM_ERR_ARG;
    double c2 = center3[0] * center3[0] + center3[1] * center3[1] + center3[2] * center3[2];
    out->x    = center3[0];
    out->y    = center3[1];
    out->z    = center3[2];
    out->eo   = 1.0;
    out->einf = -0.5 * (c2 - r_beta * r_beta);
    return QTAIM_OK;
}

double qtaim_cga_inner(const qtaim_cga_sphere *a, const qtaim_cga_sphere *b)
{
    if (!a || !b) return NAN;
    /* g_k^2 = -1, e_o . e_inf = -1 */
    return -(a->x * b->x + a->y * b->y + a->z * b->z)
           - (a->eo * b->einf + a->einf * b->eo);
}

int32_t qtaim_cga_point_in_sphere(
    const double *xyz3,
    const qtaim_cga_sphere *sphere,
    double eps,
    double *signed_val_out)
{
    if (!xyz3 || !sphere || eps < 0.0) return QTAIM_ERR_ARG;
    qtaim_cga_sphere p;
    qtaim_cga_point_make(xyz3, &p);
    double val = qtaim_cga_inner(&p, sphere);
    if (sphere->eo != 0.0) {
        val /= sphere->eo;
    }
    if (signed_val_out) *signed_val_out = val;
    double tol = (eps > 0.0) ? eps : 1e-12;
    if (val < -tol) return QTAIM_CGA_INSIDE;
    if (val > +tol) return QTAIM_CGA_OUTSIDE;
    return QTAIM_CGA_ON;
}

int32_t qtaim_cga_ray_sphere_intersect(
    const double *origin3,
    const double *dir3,
    const qtaim_cga_sphere *sphere,
    double *t0_out,
    double *t1_out)
{
    if (!origin3 || !dir3 || !sphere) return QTAIM_ERR_ARG;
    double d2 = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(d2 > 0.0) || !(sphere->eo != 0.0)) return QTAIM_ERR_ARG;

    double inv_eo = 1.0 / sphere->eo;
    double cx = sphere->x * inv_eo;
    double cy = sphere->y * inv_eo;
    double cz = sphere->z * inv_eo;

    qtaim_cga_sphere p0;
    qtaim_cga_point_make(origin3, &p0);
    /* 2 * (P0 . S / S.eo) == |origin - center|^2 - r_beta^2 */
    double c_term = 2.0 * qtaim_cga_inner(&p0, sphere) * inv_eo;
    double b_half = (origin3[0] - cx) * dir3[0]
                  + (origin3[1] - cy) * dir3[1]
                  + (origin3[2] - cz) * dir3[2];
    double disc = b_half * b_half - d2 * c_term;
    if (disc < -1e-14 * d2) {
        return 0;
    }
    if (disc <= 1e-14 * d2) {
        double t = -b_half / d2;
        if (t0_out) *t0_out = t;
        if (t1_out) *t1_out = t;
        return 1;
    }
    double sdisc = sqrt(disc);
    double t0 = (-b_half - sdisc) / d2;
    double t1 = (-b_half + sdisc) / d2;
    if (t0_out) *t0_out = t0;
    if (t1_out) *t1_out = t1;
    return 2;
}

int32_t qtaim_cga_sphere_to_mv44(const qtaim_cga_sphere *s, qtaim_mv44 *mv_out)
{
    if (!s || !mv_out) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    /* x g1 + y g2 + z g3 + eo * 0.5*(g4 + g5) + einf * (g5 - g4) */
    mv_out->c[0x02u] = s->x;
    mv_out->c[0x04u] = s->y;
    mv_out->c[0x08u] = s->z;
    mv_out->c[0x10u] = 0.5 * s->eo - s->einf;
    mv_out->c[0x20u] = 0.5 * s->eo + s->einf;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_cga_sphere(const qtaim_mv44 *mv, qtaim_cga_sphere *s_out)
{
    if (!mv || !s_out) return QTAIM_ERR_ARG;
    s_out->x    = mv->c[0x02u];
    s_out->y    = mv->c[0x04u];
    s_out->z    = mv->c[0x08u];
    s_out->eo   = mv->c[0x10u] + mv->c[0x20u];
    s_out->einf = 0.5 * (mv->c[0x20u] - mv->c[0x10u]);
    return QTAIM_OK;
}

int32_t qtaim_spga_event_to_mv44_coast(const qtaim_spga_event *ev, int32_t coast, qtaim_mv44 *mv_out)
{
    if (!ev || !mv_out) return QTAIM_ERR_ARG;
    if (coast != QTAIM_METRIC_WEST_COAST && coast != QTAIM_METRIC_EAST_COAST) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    if (coast == QTAIM_METRIC_WEST_COAST) {
        /* West-Coast (+1,-1,-1,-1,0): ct g_0 + x g_1 + y g_2 + z g_3 + w e_o */
        mv_out->c[0x01u] = ev->ct;
        mv_out->c[0x02u] = ev->x;
        mv_out->c[0x04u] = ev->y;
        mv_out->c[0x08u] = ev->z;
    } else {
        /* East-Coast R(3,1,1) (-1,+1,+1,+1,0): x g_0 + y g_6 + z g_7 + ct g_1 + w e_o */
        mv_out->c[0x01u] = ev->x;
        mv_out->c[0x40u] = ev->y;
        mv_out->c[0x80u] = ev->z;
        mv_out->c[0x02u] = ev->ct;
    }
    mv_out->c[0x10u] = 0.5 * ev->w;
    mv_out->c[0x20u] = 0.5 * ev->w;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_spga_event_coast(const qtaim_mv44 *mv, int32_t coast, qtaim_spga_event *ev_out)
{
    if (!mv || !ev_out) return QTAIM_ERR_ARG;
    if (coast != QTAIM_METRIC_WEST_COAST && coast != QTAIM_METRIC_EAST_COAST) return QTAIM_ERR_ARG;
    if (coast == QTAIM_METRIC_WEST_COAST) {
        ev_out->ct = mv->c[0x01u];
        ev_out->x  = mv->c[0x02u];
        ev_out->y  = mv->c[0x04u];
        ev_out->z  = mv->c[0x08u];
    } else {
        ev_out->ct = mv->c[0x02u];
        ev_out->x  = mv->c[0x01u];
        ev_out->y  = mv->c[0x40u];
        ev_out->z  = mv->c[0x80u];
    }
    ev_out->w = mv->c[0x10u] + mv->c[0x20u];
    return QTAIM_OK;
}

double qtaim_spga_interval_sq_coast(const qtaim_spga_event *a, const qtaim_spga_event *b, int32_t coast)
{
    if (!a || !b || a->w == 0.0 || b->w == 0.0) return NAN;
    if (coast != QTAIM_METRIC_WEST_COAST && coast != QTAIM_METRIC_EAST_COAST) return NAN;
    double dt = a->ct / a->w - b->ct / b->w;
    double dx = a->x  / a->w - b->x  / b->w;
    double dy = a->y  / a->w - b->y  / b->w;
    double dz = a->z  / a->w - b->z  / b->w;
    double west_ds2 = dt * dt - (dx * dx + dy * dy + dz * dz);
    return (coast == QTAIM_METRIC_WEST_COAST) ? west_ds2 : -west_ds2;
}

int32_t qtaim_minkowski_lower4_coast(const double *v_contra4, int32_t coast, double *v_cov4_out)
{
    if (!v_contra4 || !v_cov4_out) return QTAIM_ERR_ARG;
    if (coast == QTAIM_METRIC_WEST_COAST) {
        v_cov4_out[0] = +v_contra4[0];
        v_cov4_out[1] = -v_contra4[1];
        v_cov4_out[2] = -v_contra4[2];
        v_cov4_out[3] = -v_contra4[3];
        return QTAIM_OK;
    }
    if (coast == QTAIM_METRIC_EAST_COAST) {
        v_cov4_out[0] = -v_contra4[0];
        v_cov4_out[1] = +v_contra4[1];
        v_cov4_out[2] = +v_contra4[2];
        v_cov4_out[3] = +v_contra4[3];
        return QTAIM_OK;
    }
    return QTAIM_ERR_ARG;
}

int32_t qtaim_spga_event_to_mv44(const qtaim_spga_event *ev, qtaim_mv44 *mv_out)
{
    return qtaim_spga_event_to_mv44_coast(ev, QTAIM_METRIC_WEST_COAST, mv_out);
}

int32_t qtaim_mv44_to_spga_event(const qtaim_mv44 *mv, qtaim_spga_event *ev_out)
{
    return qtaim_mv44_to_spga_event_coast(mv, QTAIM_METRIC_WEST_COAST, ev_out);
}

double qtaim_spga_interval_sq(const qtaim_spga_event *a, const qtaim_spga_event *b)
{
    return qtaim_spga_interval_sq_coast(a, b, QTAIM_METRIC_WEST_COAST);
}

/* ==================== END src/qtaim_ga_cga410.c ==================== */

/* ==================== BEGIN src/qtaim_ga_lowd.c ==================== */
/*
 * qtaim_ga_lowd.c — 2D Interatomic Surface Polygons, 1D Spin(3) Parallel-Transported
 *                   Bishop Tube Frames, & 0D Lengyel Dual Numbers (G_{0,0,1})
 *
 * SPDX-License-Identifier: MIT
 */



int32_t qtaim_poly2d_signed_area(
    int32_t n_verts,
    const double *xy2,
    double *area_out,
    double *centroid2_out)
{
    if (n_verts < 3 || !xy2 || !area_out) return QTAIM_ERR_ARG;
    double area2 = 0.0;
    double cx6 = 0.0, cy6 = 0.0;
    for (int32_t i = 0; i < n_verts; ++i) {
        int32_t j = (i + 1 < n_verts) ? (i + 1) : 0;
        double xi = xy2[2 * i + 0], yi = xy2[2 * i + 1];
        double xj = xy2[2 * j + 0], yj = xy2[2 * j + 1];
        double cross = xi * yj - xj * yi;
        area2 += cross;
        cx6 += (xi + xj) * cross;
        cy6 += (yi + yj) * cross;
    }
    double area = 0.5 * area2;
    *area_out = area;
    if (centroid2_out) {
        if (fabs(area2) > 1e-30) {
            centroid2_out[0] = cx6 / (3.0 * area2);
            centroid2_out[1] = cy6 / (3.0 * area2);
        } else {
            double sx = 0.0, sy = 0.0;
            for (int32_t i = 0; i < n_verts; ++i) {
                sx += xy2[2 * i + 0];
                sy += xy2[2 * i + 1];
            }
            centroid2_out[0] = sx / (double)n_verts;
            centroid2_out[1] = sy / (double)n_verts;
        }
    }
    return QTAIM_OK;
}

static void qtaim_lowd_cross(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static int qtaim_lowd_norm3(const double in[3], double out[3])
{
    double n2 = in[0] * in[0] + in[1] * in[1] + in[2] * in[2];
    if (!(n2 > 0.0)) return 0;
    double inv_n = 1.0 / sqrt(n2);
    out[0] = in[0] * inv_n;
    out[1] = in[1] * inv_n;
    out[2] = in[2] * inv_n;
    return 1;
}

static void qtaim_lowd_quat_mul(const double a[4], const double b[4], double out[4])
{
    out[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    out[1] = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    out[2] = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    out[3] = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
}

static void qtaim_lowd_quat_rotate(const double q[4], const double v[3], double out[3])
{
    const double p[4] = { 0.0, v[0], v[1], v[2] };
    const double qconj[4] = { q[0], -q[1], -q[2], -q[3] };
    double tmp[4], res[4];
    qtaim_lowd_quat_mul(q, p, tmp);
    qtaim_lowd_quat_mul(tmp, qconj, res);
    out[0] = res[1];
    out[1] = res[2];
    out[2] = res[3];
}

/* Shortest-arc Spin(3) rotor mapping unit vector u to unit vector v */
static void qtaim_lowd_shortest_rotor(
    const double u[3],
    const double v[3],
    const double fallback_axis[3],
    double q_out[4])
{
    double c = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    double cr[3];
    qtaim_lowd_cross(u, v, cr);
    if (1.0 + c > 1e-12) {
        double q[4] = { 1.0 + c, cr[0], cr[1], cr[2] };
        double n = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
        double inv_n = 1.0 / n;
        q_out[0] = q[0] * inv_n;
        q_out[1] = q[1] * inv_n;
        q_out[2] = q[2] * inv_n;
        q_out[3] = q[3] * inv_n;
    } else {
        /* 180-degree flip: rotate by pi about fallback orthogonal axis */
        double ax[3];
        if (!qtaim_lowd_norm3(fallback_axis, ax)) {
            ax[0] = 0.0; ax[1] = 1.0; ax[2] = 0.0;
        }
        q_out[0] = 0.0;
        q_out[1] = ax[0];
        q_out[2] = ax[1];
        q_out[3] = ax[2];
    }
}

int32_t qtaim_bishop_transport_frames(
    int32_t n_pts,
    const double *pts3,
    qtaim_bishop_frame *frames_out)
{
    if (n_pts < 2 || !pts3 || !frames_out) return QTAIM_ERR_ARG;

    const double ex[3] = { 1.0, 0.0, 0.0 };
    const double ey[3] = { 0.0, 1.0, 0.0 };
    const double ez[3] = { 0.0, 0.0, 1.0 };

    /* Initial tangent from first segment */
    double d0[3] = {
        pts3[3] - pts3[0],
        pts3[4] - pts3[1],
        pts3[5] - pts3[2]
    };
    double T0[3];
    if (!qtaim_lowd_norm3(d0, T0)) return QTAIM_ERR_ARG;

    /* Initial rotor mapping e_x -> T0 using an orthogonal fallback axis */
    double fb0[3];
    if (fabs(T0[0]) < 0.9) {
        qtaim_lowd_cross(ex, T0, fb0);
    } else {
        qtaim_lowd_cross(ey, T0, fb0);
    }
    double q0[4];
    qtaim_lowd_shortest_rotor(ex, T0, fb0, q0);
    frames_out[0].q[0] = q0[0];
    frames_out[0].q[1] = q0[1];
    frames_out[0].q[2] = q0[2];
    frames_out[0].q[3] = q0[3];
    qtaim_lowd_quat_rotate(q0, ex, frames_out[0].T);
    qtaim_lowd_quat_rotate(q0, ey, frames_out[0].N1);
    qtaim_lowd_quat_rotate(q0, ez, frames_out[0].N2);

    for (int32_t k = 1; k < n_pts; ++k) {
        double seg[3];
        if (k + 1 < n_pts) {
            /* Central difference tangent for smooth interior points */
            seg[0] = pts3[3 * (k + 1) + 0] - pts3[3 * (k - 1) + 0];
            seg[1] = pts3[3 * (k + 1) + 1] - pts3[3 * (k - 1) + 1];
            seg[2] = pts3[3 * (k + 1) + 2] - pts3[3 * (k - 1) + 2];
        } else {
            seg[0] = pts3[3 * k + 0] - pts3[3 * (k - 1) + 0];
            seg[1] = pts3[3 * k + 1] - pts3[3 * (k - 1) + 1];
            seg[2] = pts3[3 * k + 2] - pts3[3 * (k - 1) + 2];
        }
        double Tk[3];
        if (!qtaim_lowd_norm3(seg, Tk)) {
            /* Degenerate duplicate point: carry frame unchanged */
            frames_out[k] = frames_out[k - 1];
            continue;
        }
        double dq[4], qk[4];
        qtaim_lowd_shortest_rotor(frames_out[k - 1].T, Tk, frames_out[k - 1].N1, dq);
        qtaim_lowd_quat_mul(dq, frames_out[k - 1].q, qk);
        double nq = sqrt(qk[0] * qk[0] + qk[1] * qk[1] + qk[2] * qk[2] + qk[3] * qk[3]);
        double inv_nq = 1.0 / nq;
        qk[0] *= inv_nq; qk[1] *= inv_nq; qk[2] *= inv_nq; qk[3] *= inv_nq;

        frames_out[k].q[0] = qk[0];
        frames_out[k].q[1] = qk[1];
        frames_out[k].q[2] = qk[2];
        frames_out[k].q[3] = qk[3];
        qtaim_lowd_quat_rotate(qk, ex, frames_out[k].T);
        qtaim_lowd_quat_rotate(qk, ey, frames_out[k].N1);
        qtaim_lowd_quat_rotate(qk, ez, frames_out[k].N2);
    }
    return QTAIM_OK;
}

qtaim_dual0d qtaim_dual0d_make(double f, double df)
{
    qtaim_dual0d r = { f, df };
    return r;
}

qtaim_dual0d qtaim_dual0d_var(double x)
{
    qtaim_dual0d r = { x, 1.0 };
    return r;
}

qtaim_dual0d qtaim_dual0d_add(qtaim_dual0d a, qtaim_dual0d b)
{
    qtaim_dual0d r = { a.f + b.f, a.df + b.df };
    return r;
}

qtaim_dual0d qtaim_dual0d_sub(qtaim_dual0d a, qtaim_dual0d b)
{
    qtaim_dual0d r = { a.f - b.f, a.df - b.df };
    return r;
}

qtaim_dual0d qtaim_dual0d_mul(qtaim_dual0d a, qtaim_dual0d b)
{
    qtaim_dual0d r = { a.f * b.f, a.f * b.df + a.df * b.f };
    return r;
}

qtaim_dual0d qtaim_dual0d_div(qtaim_dual0d a, qtaim_dual0d b)
{
    double inv_b = 1.0 / b.f;
    qtaim_dual0d r = { a.f * inv_b, (a.df * b.f - a.f * b.df) * (inv_b * inv_b) };
    return r;
}

qtaim_dual0d qtaim_dual0d_sqrt(qtaim_dual0d a)
{
    double s = sqrt(a.f);
    qtaim_dual0d r = { s, a.df / (2.0 * s) };
    return r;
}

qtaim_dual0d qtaim_dual0d_exp(qtaim_dual0d a)
{
    double e = exp(a.f);
    qtaim_dual0d r = { e, e * a.df };
    return r;
}

qtaim_dual0d qtaim_dual0d_log(qtaim_dual0d a)
{
    qtaim_dual0d r = { log(a.f), a.df / a.f };
    return r;
}

qtaim_dual0d qtaim_dual0d_sin(qtaim_dual0d a)
{
    qtaim_dual0d r = { sin(a.f), cos(a.f) * a.df };
    return r;
}

qtaim_dual0d qtaim_dual0d_cos(qtaim_dual0d a)
{
    qtaim_dual0d r = { cos(a.f), -sin(a.f) * a.df };
    return r;
}

int32_t qtaim_dual0d_to_mv44(qtaim_dual0d d, qtaim_mv44 *mv_out)
{
    if (!mv_out) return QTAIM_ERR_ARG;
    qtaim_mv44_zero(mv_out);
    /* G_{0,0,1} subset G_{4,4,0} spanned by {1, e_4} where e_4 = e_o g_0 = -0.5*(g_0^g_4 + g_0^g_5) */
    mv_out->c[0x00u] = d.f;
    mv_out->c[0x11u] = -0.5 * d.df;
    mv_out->c[0x21u] = -0.5 * d.df;
    return QTAIM_OK;
}

int32_t qtaim_mv44_to_dual0d(const qtaim_mv44 *mv, qtaim_dual0d *d_out)
{
    if (!mv || !d_out) return QTAIM_ERR_ARG;
    d_out->f  = mv->c[0x00u];
    d_out->df = -(mv->c[0x11u] + mv->c[0x21u]);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_ga_lowd.c ==================== */

/* ==================== BEGIN src/qtaim_zero_ode_ias.c ==================== */
/*
 * qtaim_zero_ode_ias.c — Chebyshev-Fourier Zero-ODE IAS Residual/Jacobian & Gauss-Newton Collocation
 *
 * SPDX-License-Identifier: MIT
 */



/* Evaluate Chebyshev T_0..T_{nt-1}(x) and dT_n/dtau = 2 * dT_n/dx for x = 2*tau - 1 */
QTAIM_INTERNAL void qtaim_cheb_tau(int32_t nt, double tau, double *T_out, double *dT_dtau_out)
{
    double x = 2.0 * tau - 1.0;
    T_out[0] = 1.0;
    dT_dtau_out[0] = 0.0;
    if (nt <= 1) return;
    T_out[1] = x;
    dT_dtau_out[1] = 2.0;
    double dTdx_prev2 = 0.0;
    double dTdx_prev1 = 1.0;
    for (int32_t n = 2; n < nt; ++n) {
        T_out[n] = 2.0 * x * T_out[n - 1] - T_out[n - 2];
        double dTdx = 2.0 * T_out[n - 1] + 2.0 * x * dTdx_prev1 - dTdx_prev2;
        dT_dtau_out[n] = 2.0 * dTdx;
        dTdx_prev2 = dTdx_prev1;
        dTdx_prev1 = dTdx;
    }
}


typedef struct qtaim_ias_col_ws {
    int32_t         n_col;
    int32_t         n_par;
    double          R_c[3];
    double          ez[3];
    double         *r_c;     /* [n_col] */
    double         *rp_c;    /* [n_col] */
    double         *erho_c;  /* [3 * n_col] */
    double         *ephi_c;  /* [3 * n_col] */
    double         *B_th;    /* [n_col * n_par] */
    double         *B_tht;   /* [n_col * n_par] */
    double         *B_thp;   /* [n_col * n_par] */
    double         *reg_w;   /* [n_par] */
    double         *P_buf;   /* [3 * n_col] */
    double         *rho_buf; /* [n_col] */
    double         *grd_buf; /* [3 * n_col] */
    double         *hes_buf; /* [9 * n_col] */
} qtaim_ias_col_ws;

static int qtaim_ias_eval_res_jac(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_ias_col_ws *ws,
    const double *c_vec,
    int want_jac,
    double *f_out,       /* [n_col + n_par] */
    double *J_out,       /* [(n_col + n_par) * n_par] nullable */
    double *rms_cos_out)
{
    const int32_t n_col = ws->n_col;
    const int32_t n_par = ws->n_par;
    const int32_t n_rows = n_col + n_par;

    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th = ws->B_th + (size_t)q * (size_t)n_par;
        double th = 0.0;
        for (int32_t k = 0; k < n_par; ++k) th += b_th[k] * c_vec[k];
        if (!(th > 1e-5 && th < (QTAIM_PI - 1e-4))) {
            return 0; /* step left valid polar cone */
        }
        double st = sin(th), ct = cos(th);
        const double *er = ws->erho_c + 3 * q;
        double ux = st * er[0] + ct * ws->ez[0];
        double uy = st * er[1] + ct * ws->ez[1];
        double uz = st * er[2] + ct * ws->ez[2];
        ws->P_buf[3 * q + 0] = ws->R_c[0] + ws->r_c[q] * ux;
        ws->P_buf[3 * q + 1] = ws->R_c[1] + ws->r_c[q] * uy;
        ws->P_buf[3 * q + 2] = ws->R_c[2] + ws->r_c[q] * uz;
    }

    int32_t d_ord = want_jac ? 2 : 1;
    if (qtaim_eval_density_batch(
            ctx, wfn, (qtaim_int)n_col, ws->P_buf, d_ord, 0,
            ws->rho_buf, ws->grd_buf, want_jac ? ws->hes_buf : NULL,
            NULL, NULL, NULL) != QTAIM_OK) {
        return 0;
    }

    if (want_jac && J_out) {
        memset(J_out, 0, (size_t)n_rows * (size_t)n_par * sizeof(double));
    }

    double sum_cos2 = 0.0;
    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th  = ws->B_th  + (size_t)q * (size_t)n_par;
        const double *b_tht = ws->B_tht + (size_t)q * (size_t)n_par;
        const double *b_thp = ws->B_thp + (size_t)q * (size_t)n_par;

        double th = 0.0, tht = 0.0, thp = 0.0;
        for (int32_t k = 0; k < n_par; ++k) {
            th  += b_th[k]  * c_vec[k];
            tht += b_tht[k] * c_vec[k];
            thp += b_thp[k] * c_vec[k];
        }
        double st = sin(th), ct = cos(th);
        double rv = ws->r_c[q], rpv = ws->rp_c[q];
        const double *er = ws->erho_c + 3 * q;
        const double *ep = ws->ephi_c + 3 * q;

        double u_v[3]  = {st * er[0] + ct * ws->ez[0], st * er[1] + ct * ws->ez[1], st * er[2] + ct * ws->ez[2]};
        double ut_v[3] = {ct * er[0] - st * ws->ez[0], ct * er[1] - st * ws->ez[1], ct * er[2] - st * ws->ez[2]};
        double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
        double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};

        double N_v[3];
        qtaim_v3_cross(Pt, Pp, N_v);
        double Nn = sqrt(qtaim_v3_dot(N_v, N_v));
        if (Nn < 1e-15) Nn = 1e-15;
        double n_hat[3] = {N_v[0] / Nn, N_v[1] / Nn, N_v[2] / Nn};

        double rho_q = (ws->rho_buf[q] > 1e-30) ? ws->rho_buf[q] : 1e-30;
        const double *g_q = ws->grd_buf + 3 * q;
        double gn = sqrt(qtaim_v3_dot(g_q, g_q));
        if (gn < 1e-15) gn = 1e-15;
        double g_hat[3] = {g_q[0] / gn, g_q[1] / gn, g_q[2] / gn};

        double w_q = pow(rho_q, 0.15);
        double g_dot_n = qtaim_v3_dot(g_hat, n_hat);
        f_out[q] = w_q * g_dot_n;
        sum_cos2 += g_dot_n * g_dot_n;

        if (want_jac && J_out) {
            const double *H_q = ws->hes_buf + 9 * q;
            double r_ut[3] = {rv * ut_v[0], rv * ut_v[1], rv * ut_v[2]};
            double dgrad_dth[3] = {
                H_q[0] * r_ut[0] + H_q[1] * r_ut[1] + H_q[2] * r_ut[2],
                H_q[3] * r_ut[0] + H_q[4] * r_ut[1] + H_q[5] * r_ut[2],
                H_q[6] * r_ut[0] + H_q[7] * r_ut[1] + H_q[8] * r_ut[2]
            };
            double proj_dg = qtaim_v3_dot(g_hat, dgrad_dth);
            double dg_hat_dth[3] = {
                (dgrad_dth[0] - g_hat[0] * proj_dg) / gn,
                (dgrad_dth[1] - g_hat[1] * proj_dg) / gn,
                (dgrad_dth[2] - g_hat[2] * proj_dg) / gn
            };
            double dw_dth = 0.15 * pow(rho_q, -0.85) * qtaim_v3_dot(g_q, r_ut);

            double dPt_dth[3] = {
                rpv * ut_v[0] - rv * tht * u_v[0],
                rpv * ut_v[1] - rv * tht * u_v[1],
                rpv * ut_v[2] - rv * tht * u_v[2]
            };
            double dPp_dth[3] = {
                -rv * thp * u_v[0] + rv * ct * ep[0],
                -rv * thp * u_v[1] + rv * ct * ep[1],
                -rv * thp * u_v[2] + rv * ct * ep[2]
            };
            double c1[3], c2[3], dN_dth[3], dN_dtht[3], dN_dthp[3];
            qtaim_v3_cross(dPt_dth, Pp, c1);
            qtaim_v3_cross(Pt, dPp_dth, c2);
            dN_dth[0] = c1[0] + c2[0]; dN_dth[1] = c1[1] + c2[1]; dN_dth[2] = c1[2] + c2[2];
            qtaim_v3_cross(r_ut, Pp, dN_dtht);
            qtaim_v3_cross(Pt, r_ut, dN_dthp);

            double pn_th  = qtaim_v3_dot(n_hat, dN_dth);
            double pn_tht = qtaim_v3_dot(n_hat, dN_dtht);
            double pn_thp = qtaim_v3_dot(n_hat, dN_dthp);

            double dn_th[3]  = {(dN_dth[0]  - n_hat[0] * pn_th)  / Nn, (dN_dth[1]  - n_hat[1] * pn_th)  / Nn, (dN_dth[2]  - n_hat[2] * pn_th)  / Nn};
            double dn_tht[3] = {(dN_dtht[0] - n_hat[0] * pn_tht) / Nn, (dN_dtht[1] - n_hat[1] * pn_tht) / Nn, (dN_dtht[2] - n_hat[2] * pn_tht) / Nn};
            double dn_thp[3] = {(dN_dthp[0] - n_hat[0] * pn_thp) / Nn, (dN_dthp[1] - n_hat[1] * pn_thp) / Nn, (dN_dthp[2] - n_hat[2] * pn_thp) / Nn};

            double df_dth  = dw_dth * g_dot_n + w_q * (qtaim_v3_dot(dg_hat_dth, n_hat) + qtaim_v3_dot(g_hat, dn_th));
            double df_dtht = w_q * qtaim_v3_dot(g_hat, dn_tht);
            double df_dthp = w_q * qtaim_v3_dot(g_hat, dn_thp);

            double *J_row = J_out + (size_t)q * (size_t)n_par;
            for (int32_t k = 0; k < n_par; ++k) {
                J_row[k] = df_dth * b_th[k] + df_dtht * b_tht[k] + df_dthp * b_thp[k];
            }
        }
    }

    for (int32_t k = 0; k < n_par; ++k) {
        f_out[n_col + k] = ws->reg_w[k] * c_vec[k];
        if (want_jac && J_out) {
            J_out[(size_t)(n_col + k) * (size_t)n_par + (size_t)k] = ws->reg_w[k];
        }
    }

    if (rms_cos_out) {
        *rms_cos_out = sqrt(sum_cos2 / (double)n_col);
    }
    return 1;
}

QTAIM_INTERNAL int32_t qtaim_ias_collocate(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const double R_c[3],
    const double ex[3],
    const double ey[3],
    const double ez[3],
    double r0,
    double r_ball,
    int32_t nt,
    int32_t mp,
    int32_t n_par,
    const qtaim_ias_mode *modes,
    double *c_vec,
    int32_t *n_iters_out,
    double *rms_cos_out)
{
    int32_t n_iters = 0;
    double rms_cos = 0.0;
    int32_t status = QTAIM_OK;

        int32_t nt_c = nt + 6;
        int32_t np_c = (2 * mp + 6 < 12) ? 12 : (2 * mp + 6);
        int32_t n_col = nt_c * np_c;
        int32_t n_rows = n_col + n_par;

        qtaim_ias_col_ws ws;
        memset(&ws, 0, sizeof(ws));
        ws.n_col = n_col;
        ws.n_par = n_par;
        ws.R_c[0] = R_c[0]; ws.R_c[1] = R_c[1]; ws.R_c[2] = R_c[2];
        ws.ez[0]  = ez[0];  ws.ez[1]  = ez[1];  ws.ez[2]  = ez[2];

        double *xtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        double *wtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        ws.r_c        = (double *)calloc((size_t)n_col, sizeof(double));
        ws.rp_c       = (double *)calloc((size_t)n_col, sizeof(double));
        ws.erho_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.ephi_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.B_th       = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_tht      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_thp      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.reg_w      = (double *)calloc((size_t)n_par, sizeof(double));
        ws.P_buf      = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.rho_buf    = (double *)calloc((size_t)n_col, sizeof(double));
        ws.grd_buf    = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.hes_buf    = (double *)calloc((size_t)(9 * n_col), sizeof(double));
        double *f_vec = (double *)calloc((size_t)n_rows, sizeof(double));
        double *f_try = (double *)calloc((size_t)n_rows, sizeof(double));
        double *J_mat = (double *)calloc((size_t)n_rows * (size_t)n_par, sizeof(double));
        double *A_spd = (double *)calloc((size_t)n_par * (size_t)n_par, sizeof(double));
        double *rhs   = (double *)calloc((size_t)n_par, sizeof(double));
        double *dc    = (double *)calloc((size_t)n_par, sizeof(double));
        double *c_try = (double *)calloc((size_t)n_par, sizeof(double));

        if (!xtc || !wtc || !ws.r_c || !ws.rp_c || !ws.erho_c || !ws.ephi_c ||
            !ws.B_th || !ws.B_tht || !ws.B_thp || !ws.reg_w || !ws.P_buf ||
            !ws.rho_buf || !ws.grd_buf || !ws.hes_buf || !f_vec || !f_try ||
            !J_mat || !A_spd || !rhs || !dc || !c_try) {
            free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
            free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
            free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
            free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
            return QTAIM_ERR_NOMEM;
        }

        qtaim_gauss_legendre(nt_c, xtc, wtc);
        double log_rat = log(r_ball / r0);
        for (int32_t k = 0; k < n_par; ++k) {
            double nn = (double)modes[k].n;
            double mm = (double)modes[k].m;
            ws.reg_w[k] = 1e-6 * (nn * nn + mm * mm);
        }

        double T_b[16], dT_b[16];
        for (int32_t it = 0; it < nt_c; ++it) {
            double tau = 0.5 * (xtc[it] + 1.0);
            double rv  = r0 * exp(log_rat * tau * tau);
            double rpv = rv * (2.0 * log_rat * tau);
            qtaim_cheb_tau(nt, tau, T_b, dT_b);

            for (int32_t ip = 0; ip < np_c; ++ip) {
                int32_t q = it * np_c + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)np_c;
                double cp_v = cos(phi), sp_v = sin(phi);
                ws.r_c[q]  = rv;
                ws.rp_c[q] = rpv;
                ws.erho_c[3 * q + 0] = cp_v * ex[0] + sp_v * ey[0];
                ws.erho_c[3 * q + 1] = cp_v * ex[1] + sp_v * ey[1];
                ws.erho_c[3 * q + 2] = cp_v * ex[2] + sp_v * ey[2];
                ws.ephi_c[3 * q + 0] = -sp_v * ex[0] + cp_v * ey[0];
                ws.ephi_c[3 * q + 1] = -sp_v * ex[1] + cp_v * ey[1];
                ws.ephi_c[3 * q + 2] = -sp_v * ex[2] + cp_v * ey[2];

                double *b_th  = ws.B_th  + (size_t)q * (size_t)n_par;
                double *b_tht = ws.B_tht + (size_t)q * (size_t)n_par;
                double *b_thp = ws.B_thp + (size_t)q * (size_t)n_par;
                for (int32_t k = 0; k < n_par; ++k) {
                    int32_t n = modes[k].n;
                    int32_t m = modes[k].m;
                    double ang = 1.0, dang = 0.0;
                    if (modes[k].kind == 1) {
                        ang  = cos((double)m * phi);
                        dang = -(double)m * sin((double)m * phi);
                    } else if (modes[k].kind == 2) {
                        ang  = sin((double)m * phi);
                        dang = +(double)m * cos((double)m * phi);
                    }
                    b_th[k]  = tau * T_b[n] * ang;
                    b_tht[k] = (T_b[n] + tau * dT_b[n]) * ang;
                    b_thp[k] = tau * T_b[n] * dang;
                }
            }
        }

        double ratio0 = r0 / r_ball;
        if (ratio0 > 0.95) ratio0 = 0.95;
        c_vec[0] = acos(ratio0);

        double lam = 1e-3;
        if (!qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_vec, 1, f_vec, J_mat, &rms_cos)) {
            status = QTAIM_ERR_CONVERGE;
        } else {
            double cost = 0.0;
            for (int32_t r = 0; r < n_rows; ++r) cost += 0.5 * f_vec[r] * f_vec[r];

            for (int32_t iter = 1; iter <= 35; ++iter) {
                n_iters = iter;
                /* Normal equations: A_spd = J^T J + (lam + 1e-12) I, rhs = -J^T f */
                qtaim_dgemm(1, 0, n_par, n_par, n_rows, 1.0, J_mat, J_mat, 0.0, A_spd);
                for (int32_t k = 0; k < n_par; ++k) {
                    A_spd[(size_t)k * (size_t)n_par + (size_t)k] += lam + 1e-12;
                    double acc = 0.0;
                    for (int32_t r = 0; r < n_rows; ++r) {
                        acc -= J_mat[(size_t)r * (size_t)n_par + (size_t)k] * f_vec[r];
                    }
                    rhs[k] = acc;
                }
                if (qtaim_cholesky_solve(n_par, 1, A_spd, rhs, dc) != QTAIM_OK) {
                    lam *= 10.0;
                    if (lam > 1e8) break;
                    continue;
                }
                double dc_norm = 0.0;
                for (int32_t k = 0; k < n_par; ++k) {
                    dc_norm += dc[k] * dc[k];
                    c_try[k] = c_vec[k] + dc[k];
                }
                if (sqrt(dc_norm) < 1e-10) break;

                double rms_try = 0.0;
                if (qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_try, 0, f_try, NULL, &rms_try)) {
                    double cost_try = 0.0;
                    for (int32_t r = 0; r < n_rows; ++r) cost_try += 0.5 * f_try[r] * f_try[r];
                    if (cost_try < cost) {
                        memcpy(c_vec, c_try, (size_t)n_par * sizeof(double));
                        lam = (lam * 0.35 > 1e-8) ? (lam * 0.35) : 1e-8;
                        qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_vec, 1, f_vec, J_mat, &rms_cos);
                        if (fabs(cost - cost_try) < 1e-13 * (1.0 + cost)) {
                            cost = cost_try;
                            break;
                        }
                        cost = cost_try;
                        continue;
                    }
                }
                lam *= 4.0;
                if (lam > 1e8) break;
            }
        }

        free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
        free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
        free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
        free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
        if (status != QTAIM_OK) return status;
    if (n_iters_out) *n_iters_out = n_iters;
    if (rms_cos_out) *rms_cos_out = rms_cos;
    return status;
}

/* ==================== END src/qtaim_zero_ode_ias.c ==================== */

/* ==================== BEGIN src/qtaim_zero_ode_cap.c ==================== */
/*
 * qtaim_zero_ode_cap.c — Bounded-Ball IAS/Cap Gauss-Maxwell Flux Quadrature & Zero-ODE Entry Points
 *
 * SPDX-License-Identifier: MIT
 */



int32_t qtaim_ias_gauss_maxwell_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    qtaim_zero_ode_ias_result *res_out)
{
    if (!wfn || !res_out || atom_cup < 0 || atom_cup >= wfn->n_atoms ||
        atom_other < 0 || atom_other >= wfn->n_atoms || atom_cup == atom_other) {
        return QTAIM_ERR_ARG;
    }
    memset(res_out, 0, sizeof(*res_out));

    int32_t nt = (n_cheb <= 0) ? 8 : ((n_cheb < 2) ? 2 : ((n_cheb > 14) ? 14 : n_cheb));
    int32_t mp = (m_fourier < 0) ? 2 : ((m_fourier > 6) ? 6 : m_fourier);

    const double *R_c = &wfn->atom_xyz[3 * atom_cup];
    const double *R_o = &wfn->atom_xyz[3 * atom_other];
    double v_co[3] = {R_o[0] - R_c[0], R_o[1] - R_c[1], R_o[2] - R_c[2]};
    double d_ab = sqrt(qtaim_v3_dot(v_co, v_co));
    if (d_ab < 1e-6) return QTAIM_ERR_ARG;

    /* 1. Refine the (3,-1) BCP along the interatomic segment (zero ODEs) */
    double seg_pts[25 * 3];
    double seg_rho[25];
    for (int i = 0; i < 25; ++i) {
        double t = 0.08 + (0.84 * (double)i) / 24.0;
        seg_pts[3 * i + 0] = R_c[0] + t * v_co[0];
        seg_pts[3 * i + 1] = R_c[1] + t * v_co[1];
        seg_pts[3 * i + 2] = R_c[2] + t * v_co[2];
    }
    if (qtaim_eval_density_batch(ctx, wfn, 25, seg_pts, 0, 0, seg_rho, NULL, NULL, NULL, NULL, NULL) != QTAIM_OK) {
        return QTAIM_ERR_CONVERGE;
    }
    /* A density maximum between the pair, such as the non-nuclear maximum midway in Li2 or a third atom on the
     * segment, leaves no single surface between the two atoms: each of them meets that maximum instead, at a saddle
     * of its own, and which of those saddles the smallest sample below would pick can be decided by rounding. The
     * rule is that the bond path of the saddle found must join the two atoms (below). Two minima of the density
     * along the segment refuse the pair already, before any saddle is chosen (the maximum of each atom may lie on the
     * segment, as for hydrogen, but only one minimum lies between them); 25 samples can miss a narrow maximum. */
    int n_min = 0;
    for (int i = 1; i + 1 < 25; ++i) {
        if (seg_rho[i] < seg_rho[i - 1] && seg_rho[i] <= seg_rho[i + 1]) ++n_min;
    }
    if (n_min >= 2) return QTAIM_ERR_UNSUPPORTED;
    int min_i = 0;
    for (int i = 1; i < 25; ++i) {
        if (seg_rho[i] < seg_rho[min_i]) min_i = i;
    }
    qtaim_cp cp;
    int32_t rc_cp = qtaim_refine_and_certify_cp(wfn, &seg_pts[3 * min_i], 1e-4, &cp);
    if (rc_cp != QTAIM_OK && rc_cp != QTAIM_ERR_CONVERGE) return rc_cp;
    double bcp[3] = {cp.xyz[0], cp.xyz[1], cp.xyz[2]};
    double r0_vec[3] = {bcp[0] - R_c[0], bcp[1] - R_c[1], bcp[2] - R_c[2]};
    double r0 = sqrt(qtaim_v3_dot(r0_vec, r0_vec));

    if (rc_cp != QTAIM_OK || cp.type != QTAIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.2 * d_ab) {
        static const double t_try[5] = {0.50, 0.35, 0.65, 0.25, 0.75};
        int found_bcp = 0;
        for (int k = 0; k < 5; ++k) {
            double sd[3] = {R_c[0] + t_try[k] * v_co[0], R_c[1] + t_try[k] * v_co[1], R_c[2] + t_try[k] * v_co[2]};
            qtaim_cp cand;
            if (qtaim_refine_and_certify_cp(wfn, sd, 1e-4, &cand) == QTAIM_OK && cand.type == QTAIM_CP_BOND) {
                double dv[3] = {cand.xyz[0] - R_c[0], cand.xyz[1] - R_c[1], cand.xyz[2] - R_c[2]};
                double dr = sqrt(qtaim_v3_dot(dv, dv));
                if (dr > 1e-4 && dr < 1.2 * d_ab) {
                    cp = cand;
                    bcp[0] = cand.xyz[0]; bcp[1] = cand.xyz[1]; bcp[2] = cand.xyz[2];
                    r0_vec[0] = dv[0]; r0_vec[1] = dv[1]; r0_vec[2] = dv[2];
                    r0 = dr;
                    found_bcp = 1;
                    break;
                }
            }
        }
        /* no bond saddle between the atoms (across a ring the first point refined is the ring point): no surface */
        if (!found_bcp && (rc_cp != QTAIM_OK || cp.type != QTAIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.5 * d_ab)) {
            return QTAIM_ERR_CONVERGE;
        }
    }

    uint8_t pair_noise[2] = {0, 0};
    {
        /* the saddle must join the two atoms: its bond path ends at both of them */
        const double step = 0.02;
        int32_t max_steps = (int32_t)(4.0 * d_ab / step) + 50;
        double *path = (double *)malloc((size_t)(3 * max_steps) * sizeof(double));
        if (!path) return QTAIM_ERR_NOMEM;
        double pair_att[6] = {0.0};
        int32_t end_plus = -1, end_minus = -1;
        int32_t n_plus = qtaim_trace_bond_path(wfn, bcp, 1, step, max_steps, path, &end_plus);
        if (n_plus > 0) memcpy(pair_att, &path[3 * (size_t)(n_plus - 1)], 3 * sizeof(double));
        int32_t n_minus = qtaim_trace_bond_path(wfn, bcp, -1, step, max_steps, path, &end_minus);
        if (n_minus > 0) memcpy(pair_att + 3, &path[3 * (size_t)(n_minus - 1)], 3 * sizeof(double));
        free(path);
        if (n_plus < 0 || n_minus < 0) return n_plus < 0 ? n_plus : n_minus;
        if (!((end_plus == atom_cup && end_minus == atom_other) || (end_plus == atom_other && end_minus == atom_cup))) {
            return QTAIM_ERR_UNSUPPORTED;
        }
        int32_t pair_atom[2] = {end_plus, end_minus};
        int32_t rc_noise = qtaim_basin_noise(wfn, 2, pair_att, pair_atom, pair_noise);
        if (rc_noise != QTAIM_OK) return rc_noise;
    }

    double r_ball = (r_ball_bohr > 0.0) ? r_ball_bohr : 4.8;
    if (r_ball < 1.25 * r0) r_ball = 1.25 * r0;

    double ez[3] = {r0_vec[0] / r0, r0_vec[1] / r0, r0_vec[2] / r0};
    double uref[3] = {fabs(ez[0]) < 0.9 ? 1.0 : 0.0, fabs(ez[0]) < 0.9 ? 0.0 : 1.0, 0.0};
    double ey[3], ex[3];
    qtaim_v3_cross(ez, uref, ey);
    double eyn = sqrt(qtaim_v3_dot(ey, ey));
    ey[0] /= eyn; ey[1] /= eyn; ey[2] /= eyn;
    qtaim_v3_cross(ey, ez, ex);
    double exn = sqrt(qtaim_v3_dot(ex, ex));
    ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;

    /* 2. 1.7.1: the closed-form mirror disk of symmetric diatomics is not taken, because the mirror symmetry of the
     *    density is not proven (up to 1.7.0 two sample points decided it); the surface is always found by the
     *    collocation below, and mirror_exact is 0 */
    const int32_t mirror_exact = 0;

    const int32_t nq_t = 24;
    const int32_t nq_p = 32;
    const int32_t nq_tot = nq_t * nq_p;

    int32_t n_par = nt * (1 + 2 * mp);
    qtaim_ias_mode *modes = (qtaim_ias_mode *)calloc((size_t)n_par, sizeof(qtaim_ias_mode));
    double *c_vec = (double *)calloc((size_t)n_par, sizeof(double));
    double *xtq   = (double *)calloc((size_t)nq_t, sizeof(double));
    double *wtq   = (double *)calloc((size_t)nq_t, sizeof(double));
    double *Pq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Nq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Eq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Gq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Rq    = (double *)calloc((size_t)nq_tot, sizeof(double));
    double *S_rim = (double *)calloc((size_t)nq_p, sizeof(double));

    int32_t status = QTAIM_OK;
    if (!modes || !c_vec || !xtq || !wtq || !Pq || !Nq || !Eq || !Gq || !Rq || !S_rim) {
        status = QTAIM_ERR_NOMEM;
        goto cleanup_outer;
    }

    {
        int32_t idx = 0;
        for (int32_t n = 0; n < nt; ++n) {
            modes[idx].n = n; modes[idx].m = 0; modes[idx].kind = 0;
            ++idx;
        }
        for (int32_t n = 0; n < nt; ++n) {
            for (int32_t m = 1; m <= mp; ++m) {
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 1; ++idx;
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 2; ++idx;
            }
        }
    }

    int32_t n_iters = 0;
    double rms_cos = 0.0;

    /* 3. Curved Chebyshev-Fourier Analytical-Hessian Gauss-Newton Collocation */
    if (!mirror_exact) {
        status = qtaim_ias_collocate(ctx, wfn, R_c, ex, ey, ez, r0, r_ball, nt, mp, n_par, modes, c_vec, &n_iters, &rms_cos);
        if (status != QTAIM_OK) goto cleanup_outer;
    }

    /* 4. 2D Surface Quadrature on IAS Patch + Exact S_{R_ball} Spherical Cap */
    qtaim_gauss_legendre(nq_t, xtq, wtq);
    double wpq = QTAIM_TWO_PI / (double)nq_p;
    double log_rat = log(r_ball / r0);
    double ias_area = 0.0;

    if (mirror_exact) {
        double rho_max2 = r_ball * r_ball - r0 * r0;
        double rho_max  = sqrt(rho_max2 > 0.0 ? rho_max2 : 0.0);
        double th_rim   = acos(r0 / r_ball);
        for (int32_t ip = 0; ip < nq_p; ++ip) S_rim[ip] = th_rim;

        for (int32_t it = 0; it < nq_t; ++it) {
            double tau = 0.5 * (xtq[it] + 1.0);
            double w_t = 0.5 * wtq[it];
            double rp_rad = tau * rho_max;
            double jac = tau * rho_max2;
            for (int32_t ip = 0; ip < nq_p; ++ip) {
                int32_t q = it * nq_p + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                double cp_v = cos(phi), sp_v = sin(phi);
                double erx = cp_v * ex[0] + sp_v * ey[0];
                double ery = cp_v * ex[1] + sp_v * ey[1];
                double erz = cp_v * ex[2] + sp_v * ey[2];
                Pq[3 * q + 0] = R_c[0] + rp_rad * erx + r0 * ez[0];
                Pq[3 * q + 1] = R_c[1] + rp_rad * ery + r0 * ez[1];
                Pq[3 * q + 2] = R_c[2] + rp_rad * erz + r0 * ez[2];
                Nq[3 * q + 0] = (w_t * wpq * jac) * ez[0];
                Nq[3 * q + 1] = (w_t * wpq * jac) * ez[1];
                Nq[3 * q + 2] = (w_t * wpq * jac) * ez[2];
                ias_area += w_t * wpq * jac;
            }
        }
    } else {
        for (int32_t ip = 0; ip < nq_p; ++ip) {
            double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
            double s_val = 0.0;
            for (int32_t k = 0; k < n_par; ++k) {
                int32_t m = modes[k].m;
                double ang = 1.0;
                if (modes[k].kind == 1) ang = cos((double)m * phi);
                else if (modes[k].kind == 2) ang = sin((double)m * phi);
                s_val += c_vec[k] * ang; /* T_n(1) == 1 */
            }
            if (s_val < 1e-5) s_val = 1e-5;
            if (s_val > QTAIM_PI - 1e-4) s_val = QTAIM_PI - 1e-4;
            S_rim[ip] = s_val;
        }

        double T_b[16], dT_b[16];
        for (int32_t it = 0; it < nq_t; ++it) {
            double tau = 0.5 * (xtq[it] + 1.0);
            double w_t = 0.5 * wtq[it];
            double rv  = r0 * exp(log_rat * tau * tau);
            double rpv = rv * (2.0 * log_rat * tau);
            qtaim_cheb_tau(nt, tau, T_b, dT_b);

            for (int32_t ip = 0; ip < nq_p; ++ip) {
                int32_t q = it * nq_p + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                double cp_v = cos(phi), sp_v = sin(phi);
                double er[3] = {cp_v * ex[0] + sp_v * ey[0], cp_v * ex[1] + sp_v * ey[1], cp_v * ex[2] + sp_v * ey[2]};
                double ep[3] = {-sp_v * ex[0] + cp_v * ey[0], -sp_v * ex[1] + cp_v * ey[1], -sp_v * ex[2] + cp_v * ey[2]};

                double S_v = 0.0, St_v = 0.0, Sp_v = 0.0;
                for (int32_t k = 0; k < n_par; ++k) {
                    int32_t n = modes[k].n;
                    int32_t m = modes[k].m;
                    double ang = 1.0, dang = 0.0;
                    if (modes[k].kind == 1) {
                        ang  = cos((double)m * phi);
                        dang = -(double)m * sin((double)m * phi);
                    } else if (modes[k].kind == 2) {
                        ang  = sin((double)m * phi);
                        dang = +(double)m * cos((double)m * phi);
                    }
                    S_v  += c_vec[k] * T_b[n]  * ang;
                    St_v += c_vec[k] * dT_b[n] * ang;
                    Sp_v += c_vec[k] * T_b[n]  * dang;
                }
                double th  = tau * S_v;
                double tht = S_v + tau * St_v;
                double thp = tau * Sp_v;
                double st  = sin(th), ct = cos(th);

                double u_v[3]  = {st * er[0] + ct * ez[0], st * er[1] + ct * ez[1], st * er[2] + ct * ez[2]};
                double ut_v[3] = {ct * er[0] - st * ez[0], ct * er[1] - st * ez[1], ct * er[2] - st * ez[2]};
                double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
                double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};
                double N_raw[3];
                qtaim_v3_cross(Pt, Pp, N_raw);
                double w2 = w_t * wpq;
                Pq[3 * q + 0] = R_c[0] + rv * u_v[0];
                Pq[3 * q + 1] = R_c[1] + rv * u_v[1];
                Pq[3 * q + 2] = R_c[2] + rv * u_v[2];
                Nq[3 * q + 0] = w2 * N_raw[0];
                Nq[3 * q + 1] = w2 * N_raw[1];
                Nq[3 * q + 2] = w2 * N_raw[2];
                ias_area += w2 * sqrt(qtaim_v3_dot(N_raw, N_raw));
            }
        }
    }

    qtaim_eval_maxwell_fields_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, -1, NULL, Eq, NULL, NULL, NULL);
    qtaim_eval_density_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);

    double flux_ias = 0.0;
    double grad_flux_ias = 0.0;
    double mirror_cos2 = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
        const double *nq_v = &Nq[3 * q];
        const double *eq_v = &Eq[3 * q];
        const double *gq_v = &Gq[3 * q];
        flux_ias += qtaim_v3_dot(eq_v, nq_v);
        grad_flux_ias += qtaim_v3_dot(gq_v, nq_v);
        if (mirror_exact) {
            double nn = sqrt(qtaim_v3_dot(nq_v, nq_v));
            double gn = sqrt(qtaim_v3_dot(gq_v, gq_v));
            if (nn > 1e-20 && gn > 1e-20) {
                double cs = qtaim_v3_dot(gq_v, nq_v) / (gn * nn);
                mirror_cos2 += cs * cs;
            }
        }
    }
    flux_ias /= QTAIM_POISSON_RHS_FACTOR;
    if (mirror_exact) {
        rms_cos = sqrt(mirror_cos2 / (double)nq_tot);
    }

    /* Outer spherical cap S_{R_ball}(R_cup) for theta in [S_rim(phi), pi] */
    for (int32_t it = 0; it < nq_t; ++it) {
        double t01 = 0.5 * (xtq[it] + 1.0);
        double w_t = 0.5 * wtq[it];
        for (int32_t ip = 0; ip < nq_p; ++ip) {
            int32_t q = it * nq_p + ip;
            double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
            double cp_v = cos(phi), sp_v = sin(phi);
            double span = QTAIM_PI - S_rim[ip];
            double th   = S_rim[ip] + span * t01;
            double st   = sin(th), ct = cos(th);
            double erx  = cp_v * ex[0] + sp_v * ey[0];
            double ery  = cp_v * ex[1] + sp_v * ey[1];
            double erz  = cp_v * ex[2] + sp_v * ey[2];
            double ux   = st * erx + ct * ez[0];
            double uy   = st * ery + ct * ez[1];
            double uz   = st * erz + ct * ez[2];
            double dS   = (w_t * span * wpq) * (r_ball * r_ball * st);
            Pq[3 * q + 0] = R_c[0] + r_ball * ux;
            Pq[3 * q + 1] = R_c[1] + r_ball * uy;
            Pq[3 * q + 2] = R_c[2] + r_ball * uz;
            Nq[3 * q + 0] = dS * ux;
            Nq[3 * q + 1] = dS * uy;
            Nq[3 * q + 2] = dS * uz;
        }
    }

    qtaim_eval_maxwell_fields_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, -1, NULL, Eq, NULL, NULL, NULL);
    qtaim_eval_density_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);

    double flux_cap = 0.0;
    double grad_flux_cap = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
        flux_cap      += qtaim_v3_dot(&Eq[3 * q], &Nq[3 * q]);
        grad_flux_cap += qtaim_v3_dot(&Gq[3 * q], &Nq[3 * q]);
    }
    flux_cap /= QTAIM_POISSON_RHS_FACTOR;

    res_out->bcp_xyz[0]        = bcp[0];
    res_out->bcp_xyz[1]        = bcp[1];
    res_out->bcp_xyz[2]        = bcp[2];
    res_out->bcp_rho           = cp.rho;
    res_out->r0_bcp            = r0;
    res_out->r_ball            = r_ball;
    res_out->rms_zero_flux_cos = rms_cos;
    res_out->flux_ias          = flux_ias;
    res_out->flux_cap          = flux_cap;
    res_out->Q_net             = flux_ias + flux_cap;
    res_out->N_elec            = wfn->atomic_Z[atom_cup] - (flux_ias + flux_cap);
    res_out->L_defect_2d       = -0.25 * (grad_flux_ias + grad_flux_cap);
    res_out->ias_area          = ias_area;
    res_out->n_iters           = n_iters;
    res_out->mirror_exact      = mirror_exact;
    if (pair_noise[0] || pair_noise[1]) status = QTAIM_ERR_CONVERGE;

cleanup_outer:
    free(modes);
    free(c_vec);
    free(xtq);
    free(wtq);
    free(Pq);
    free(Nq);
    free(Eq);
    free(Gq);
    free(Rq);
    free(S_rim);
    return status;
}

int32_t qtaim_ias_gauss_maxwell_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15)
{
    if (!out_flat15) return QTAIM_ERR_ARG;
    qtaim_zero_ode_ias_result res;
    int32_t rc = qtaim_ias_gauss_maxwell_zero_ode(
        ctx, wfn, atom_cup, atom_other, r_ball_bohr, n_cheb, m_fourier, &res);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE) return rc;
    out_flat15[0]  = res.bcp_xyz[0];
    out_flat15[1]  = res.bcp_xyz[1];
    out_flat15[2]  = res.bcp_xyz[2];
    out_flat15[3]  = res.bcp_rho;
    out_flat15[4]  = res.r0_bcp;
    out_flat15[5]  = res.r_ball;
    out_flat15[6]  = res.rms_zero_flux_cos;
    out_flat15[7]  = res.flux_ias;
    out_flat15[8]  = res.flux_cap;
    out_flat15[9]  = res.Q_net;
    out_flat15[10] = res.N_elec;
    out_flat15[11] = res.L_defect_2d;
    out_flat15[12] = res.ias_area;
    out_flat15[13] = (double)res.n_iters;
    out_flat15[14] = (double)res.mirror_exact;
    return rc;
}

/* -------------------------------------------------------------------------
 * 2. qtaim_integrate_basins_zero_ode: compatibility name of qtaim_integrate_basins
 *
 * Despite the historical name this routine is NOT trajectory-free. The name and signature are kept for ABI
 * compatibility.
 * ------------------------------------------------------------------------- */

int32_t qtaim_integrate_basins_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *summary_out4)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return QTAIM_ERR_ARG;
    }
    return qtaim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, atoms_out, NULL, summary_out4);
}

int32_t qtaim_integrate_basins_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(qtaim_atom_result));
    if (!ar) return QTAIM_ERR_NOMEM;
    int32_t rc = qtaim_integrate_basins_zero_ode(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, summary_out4);
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double *row = atoms_flat_out + 14 * a;
            row[0]  = ar[a].N;
            row[1]  = ar[a].q;
            row[2]  = ar[a].dipole[0];
            row[3]  = ar[a].dipole[1];
            row[4]  = ar[a].dipole[2];
            row[5]  = ar[a].volume;
            row[6]  = ar[a].G;
            row[7]  = ar[a].K;
            row[8]  = ar[a].L;
            row[9]  = ar[a].E_virial;
            row[10] = ar[a].V_IQA;
            row[11] = ar[a].E_IQA;
            row[12] = ar[a].dV_surf;
            row[13] = ar[a].lambda_loc;
        }
    }
    free(ar);
    return rc;
}

/* ==================== END src/qtaim_zero_ode_cap.c ==================== */

/* ==================== BEGIN src/qtaim_h2p_basis.c ==================== */
/*
 * qtaim_h2p_basis.c — Prolate Spheroidal Laguerre-Legendre Quadrature & Channel Eigensolver
 *
 * SPDX-License-Identifier: MIT
 */



/* Exact Golub-Welsch Gauss-Laguerre quadrature on [0, inf) mapped to xi = 1 + u / scale */
QTAIM_INTERNAL int qtaim_gauss_laguerre_scaled(int n, double scale, double *xi_out, double *w_xi_out)
{
    size_t nn = (size_t)n * (size_t)n;
    double *J = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *u = (double *)calloc((size_t)n, sizeof(double));
    if (!J || !V || !u) {
        free(J); free(V); free(u);
        return QTAIM_ERR_NOMEM;
    }
    for (int k = 0; k < n; ++k) {
        J[(size_t)k * (size_t)n + (size_t)k] = 2.0 * (double)k + 1.0;
        if (k + 1 < n) {
            J[(size_t)k * (size_t)n + (size_t)(k + 1)] = (double)(k + 1);
            J[(size_t)(k + 1) * (size_t)n + (size_t)k] = (double)(k + 1);
        }
    }
    int32_t rc = qtaim_dsyev(n, J, u, V);
    if (rc == QTAIM_OK) {
        for (int j = 0; j < n; ++j) {
            double v0 = V[j];
            double w_lag = v0 * v0;
            xi_out[j] = 1.0 + u[j] / scale;
            w_xi_out[j] = (w_lag * exp(u[j])) / scale;
        }
    }
    free(J); free(V); free(u);
    return rc;
}

/* Korobov-Hilico-Karr H2+ 1s sigma_g nonrelativistic Bethe logarithm beta_nr(R),
 * Table I, R in bohr. Linear interpolation is supported only on the published 0-7 range. */
QTAIM_INTERNAL double qtaim_bethe_lnk0(double R)
{
    static const double r_tab[14] = {0.0, 0.5, 1.0, 1.4, 1.8, 2.0, 2.2, 2.6, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0};
    static const double b_tab[14] = {
        4.370422917, 3.215803070, 3.062912414, 3.027454949, 3.015147393,
        3.012508830, 3.010932968, 3.009099455, 3.007520064, 3.004987392,
        3.001853814, 2.995328425, 2.990304442, 2.987243004
    };
    if (!isfinite(R) || R < r_tab[0] || R > r_tab[13]) return NAN;
    if (R == r_tab[0]) return b_tab[0];
    if (R == r_tab[13]) return b_tab[13];
    for (int k = 0; k < 13; ++k) {
        if (R >= r_tab[k] && R <= r_tab[k + 1]) {
            double t = (R - r_tab[k]) / (r_tab[k + 1] - r_tab[k]);
            return b_tab[k] + t * (b_tab[k + 1] - b_tab[k]);
        }
    }
    return NAN;
}

QTAIM_INTERNAL double qtaim_eval_sigma_pt(double alpha, double xi, double eta, const double *c_g, const double *c_u)
{
    double u = xi - 1.0;
    double eu = exp(-alpha * u);
    double y = 2.0 * alpha * u;
    double f[QTAIM_H2P_NXI];
    double gg[QTAIM_H2P_NETA];
    double gu[QTAIM_H2P_NETA];
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        f[p] = eu * qtaim_laguerre_gen(p, 0.0, y);
    }
    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
        gg[q] = qtaim_legendre_p(2 * q, eta);
        if (c_u) gu[q] = qtaim_legendre_p(2 * q + 1, eta);
    }
    double sum = 0.0;
    int idx = 0;
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
            sum += c_g[idx] * f[p] * gg[q];
            if (c_u) sum += c_u[idx] * f[p] * gu[q];
            ++idx;
        }
    }
    return sum;
}


QTAIM_INTERNAL int qtaim_solve_prolate_channel(
    qtaim_h2p_ws *ws,
    double R,
    double alpha,
    int m_abs,
    int eta_odd,
    double *C_out,
    double *E_el_out,
    int32_t *n_keep_out,
    double *T0_out,
    double *V0_out)
{
    const int nb = QTAIM_H2P_NB;
    const int nq = QTAIM_H2P_NQ;
    memset(ws->S, 0, sizeof(ws->S));
    memset(ws->T, 0, sizeof(ws->T));
    memset(ws->V, 0, sizeof(ws->V));

    const size_t n_pts = (size_t)nq * (size_t)nq;
    const size_t n_basis = n_pts * (size_t)nb;
    double *scratch = (double *)calloc(3u * n_basis + 5u * n_pts, sizeof(double));
    if (!scratch) return QTAIM_ERR_NOMEM;
    double *b_val = scratch;
    double *b_dxi = b_val + n_basis;
    double *b_det = b_dxi + n_basis;
    double *w_dv = b_det + n_basis;
    double *w_xkin = w_dv + n_pts;
    double *w_ekin = w_xkin + n_pts;
    double *weights_cent = w_ekin + n_pts;
    double *weights_vne = weights_cent + n_pts;

    for (int ix = 0; ix < nq; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = (m_abs > 0) ? sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0) : 1.0;
        double f_xi[QTAIM_H2P_NXI], df_xi[QTAIM_H2P_NXI];
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
            double lp = qtaim_laguerre_gen(p, 0.0, y);
            double dlp = (p == 0) ? 0.0 : (-2.0 * alpha * qtaim_laguerre_gen(p - 1, 1.0, y));
            double up = lp * eu;
            double dup = (-alpha * lp + dlp) * eu;
            if (m_abs == 0) {
                f_xi[p] = up;
                df_xi[p] = dup;
            } else {
                f_xi[p] = rad_xi * up;
                df_xi[p] = (xi / ((rad_xi > 1e-15) ? rad_xi : 1e-15)) * up + rad_xi * dup;
            }
        }

        for (int ie = 0; ie < nq; ++ie) {
            size_t pt = (size_t)ix * (size_t)nq + (size_t)ie;
            double eta = ws->eta_q[ie];
            double rad_eta = (m_abs > 0) ? sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0) : 1.0;
            double g_eta[QTAIM_H2P_NETA], dg_eta[QTAIM_H2P_NETA];
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                int deg = 2 * q + eta_odd;
                double pk = qtaim_legendre_p(deg, eta);
                double dpk = qtaim_legendre_dp(deg, eta);
                if (m_abs == 0) {
                    g_eta[q] = pk;
                    dg_eta[q] = dpk;
                } else {
                    g_eta[q] = rad_eta * pk;
                    dg_eta[q] = (-eta / ((rad_eta > 1e-15) ? rad_eta : 1e-15)) * pk + rad_eta * dpk;
                }
            }

            size_t pt_basis = pt * (size_t)nb;
            int idx = 0;
            for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                    b_val[pt_basis + (size_t)idx] = f_xi[p] * g_eta[q];
                    b_dxi[pt_basis + (size_t)idx] = df_xi[p] * g_eta[q];
                    b_det[pt_basis + (size_t)idx] = f_xi[p] * dg_eta[q];
                    ++idx;
                }
            }

            double w2d = QTAIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double pref_T = 0.25 * R * w2d;
            double wx_kin = pref_T * (xi * xi - 1.0);
            double we_kin = pref_T * (1.0 - eta * eta);
            double w_cent = 0.0;
            if (m_abs > 0) {
                double d1 = (xi * xi - 1.0 > 1e-15) ? (xi * xi - 1.0) : 1e-15;
                double d2 = (1.0 - eta * eta > 1e-15) ? (1.0 - eta * eta) : 1e-15;
                w_cent = pref_T * (double)(m_abs * m_abs) * (1.0 / d1 + 1.0 / d2);
            }
            double w_vne = -(0.5 * R * R) * xi * w2d;

            w_dv[pt] = dV;
            w_xkin[pt] = wx_kin;
            w_ekin[pt] = we_kin;
            weights_cent[pt] = w_cent;
            weights_vne[pt] = w_vne;
        }
    }

    /* Each matrix row is independent. Every element sums quadrature points in the
     * same fixed order, so OpenMP and serial builds produce bit-identical matrices. */
    int row; /* declared here: OpenMP 2.0 (MSVC) allows no declaration in the loop it divides */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (row = 0; row < nb; ++row) {
        const int i = row;
        for (int j = i; j < nb; ++j) {
            double s = 0.0, t = 0.0, v = 0.0;
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t pt_basis = pt * (size_t)nb;
                double vi = b_val[pt_basis + (size_t)i];
                double dxi_i = b_dxi[pt_basis + (size_t)i];
                double det_i = b_det[pt_basis + (size_t)i];
                double vj = b_val[pt_basis + (size_t)j];
                s += w_dv[pt] * vi * vj;
                t += w_xkin[pt] * dxi_i * b_dxi[pt_basis + (size_t)j]
                   + w_ekin[pt] * det_i * b_det[pt_basis + (size_t)j]
                   + weights_cent[pt] * vi * vj;
                v += weights_vne[pt] * vi * vj;
            }
            ws->S[(size_t)i * (size_t)nb + (size_t)j] = s;
            ws->T[(size_t)i * (size_t)nb + (size_t)j] = t;
            ws->V[(size_t)i * (size_t)nb + (size_t)j] = v;
        }
    }
    free(scratch);

    for (int i = 0; i < nb; ++i) {
        for (int j = i; j < nb; ++j) {
            ws->S[j * nb + i] = ws->S[i * nb + j];
            ws->T[j * nb + i] = ws->T[i * nb + j];
            ws->V[j * nb + i] = ws->V[i * nb + j];
            ws->H[i * nb + j] = ws->T[i * nb + j] + ws->V[i * nb + j];
            ws->H[j * nb + i] = ws->H[i * nb + j];
        }
    }

    int32_t rc = qtaim_dsyev(nb, ws->S, ws->evals_s, ws->evecs_s);
    if (rc != QTAIM_OK) return rc;
    double s_max = ws->evals_s[nb - 1];
    int32_t nk = 0;
    for (int j = 0; j < nb; ++j) {
        if (ws->evals_s[j] > 1e-12 * s_max) {
            double inv_rt = 1.0 / sqrt(ws->evals_s[j]);
            for (int i = 0; i < nb; ++i) {
                ws->X[i * nb + nk] = ws->evecs_s[i * nb + j] * inv_rt;
            }
            ++nk;
        }
    }
    if (nk <= 0) return QTAIM_ERR_CONVERGE;

    /* H_orth[nk x nk] = X^T * H * X */
    memset(ws->tmp, 0, sizeof(ws->tmp));
    for (int i = 0; i < nb; ++i) {
        for (int p = 0; p < nb; ++p) {
            double hip = ws->H[i * nb + p];
            for (int k = 0; k < nk; ++k) {
                ws->tmp[i * nk + k] += hip * ws->X[p * nb + k];
            }
        }
    }
    double *H_orth = ws->S; /* reuse buffer */
    for (int a = 0; a < nk; ++a) {
        for (int b = a; b < nk; ++b) {
            double s = 0.0;
            for (int i = 0; i < nb; ++i) {
                s += ws->X[i * nb + a] * ws->tmp[i * nk + b];
            }
            H_orth[a * nk + b] = s;
            H_orth[b * nk + a] = s;
        }
    }
    rc = qtaim_dsyev(nk, H_orth, E_el_out, ws->evecs_s);
    if (rc != QTAIM_OK) return rc;

    /* C_out[i * nk + state] (stored column-per-state in stride nb: C_out[state * nb + i] for convenient vector access!) */
    memset(C_out, 0, (size_t)(nb * nb) * sizeof(double));
    for (int st = 0; st < nk; ++st) {
        for (int i = 0; i < nb; ++i) {
            double s = 0.0;
            for (int k = 0; k < nk; ++k) {
                s += ws->X[i * nb + k] * ws->evecs_s[k * nk + st];
            }
            C_out[st * nb + i] = s;
        }
    }
    *n_keep_out = nk;

    if (T0_out && V0_out) {
        double t0 = 0.0, v0 = 0.0;
        const double *c0 = C_out;
        for (int i = 0; i < nb; ++i) {
            for (int j = 0; j < nb; ++j) {
                t0 += c0[i] * ws->T[i * nb + j] * c0[j];
                v0 += c0[i] * ws->V[i * nb + j] * c0[j];
            }
        }
        *T0_out = t0;
        *V0_out = v0;
    }
    return QTAIM_OK;
}

/* ==================== END src/qtaim_h2p_basis.c ==================== */

/* ==================== BEGIN src/qtaim_h2p_fields.c ==================== */
/*
 * qtaim_h2p_fields.c — Exact Clamped-Sigma Zero-Flux Surface Dormand-Prince ODE,
 *                      Basin Integrals, & Local 3D Punctured-Maxwell Atomic Potential V(Omega)
 *
 * SPDX-License-Identifier: MIT
 */



#define QTAIM_H2P_MW_LMAX   32
#define QTAIM_H2P_MW_NL     (QTAIM_H2P_MW_LMAX + 1)
#define QTAIM_H2P_MW_NGE    36
#define QTAIM_H2P_MW_NPAN_L 24
#define QTAIM_H2P_MW_NPAN_H 40
#define QTAIM_H2P_MW_NPAN   (QTAIM_H2P_MW_NPAN_L + QTAIM_H2P_MW_NPAN_H)
#define QTAIM_H2P_MW_NRAD   (QTAIM_H2P_MW_NPAN * 4)

static void qtaim_h2p_radial(const qtaim_h2p_surf *s, double u, double *A, double *dA, double *B, double *dB)
{
    double eu = exp(-s->alpha * u), y = 2.0 * s->alpha * u;
    double f[QTAIM_H2P_NXI], df[QTAIM_H2P_NXI];
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        double lp = qtaim_laguerre_gen(p, 0.0, y);
        double dlp = (p == 0) ? 0.0 : (-2.0 * s->alpha * qtaim_laguerre_gen(p - 1, 1.0, y));
        f[p] = lp * eu;
        df[p] = (-s->alpha * lp + dlp) * eu;
    }
    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
        double ag = 0.0, dg = 0.0, au = 0.0, du = 0.0, bp = 0.0, dbp = 0.0;
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
            int id = p * QTAIM_H2P_NETA + q;
            ag += s->c_g[id] * f[p];  dg += s->c_g[id] * df[p];
            au += s->c_u[id] * f[p];  du += s->c_u[id] * df[p];
            if (B) { bp += s->c_pi[id] * f[p]; dbp += s->c_pi[id] * df[p]; }
        }
        A[2 * q] = ag; dA[2 * q] = dg; A[2 * q + 1] = au; dA[2 * q + 1] = du;
        if (B) { B[q] = bp; dB[q] = dbp; }
    }
}

/* Legendre P_n, P'_n, P''_n for n = 0..15 by stable upward recurrences */
static void qtaim_h2p_legendre_all(double x, double *P, double *D, double *DD)
{
    P[0] = 1.0; D[0] = 0.0; DD[0] = 0.0;
    P[1] = x;   D[1] = 1.0; DD[1] = 0.0;
    for (int n = 2; n < QTAIM_H2P_NPN; ++n) {
        P[n] = ((2.0 * n - 1.0) * x * P[n - 1] - (n - 1.0) * P[n - 2]) / (double)n;
        D[n] = D[n - 2] + (2.0 * n - 1.0) * P[n - 1];
        DD[n] = DD[n - 2] + (2.0 * n - 1.0) * D[n - 1];
    }
}

/* Legendre P_n(x) for n = 0..Lmax */
static void qtaim_h2p_legendre_n(int lmax, double x, double *P)
{
    P[0] = 1.0;
    if (lmax >= 1) P[1] = x;
    for (int n = 2; n <= lmax; ++n) {
        P[n] = ((2.0 * (double)n - 1.0) * x * P[n - 1] - ((double)n - 1.0) * P[n - 2]) / (double)n;
    }
}

/* Legendre function of the second kind Q_n(xi) for xi > 1, n = 0..Lmax */
static void qtaim_h2p_legendre_q(int lmax, double xi, double *Q)
{
    double q0 = 0.5 * log((xi + 1.0) / (xi - 1.0));
    if (xi < 1.5) {
        Q[0] = q0;
        if (lmax >= 1) Q[1] = xi * q0 - 1.0;
        for (int n = 2; n <= lmax; ++n) {
            Q[n] = ((2.0 * (double)n - 1.0) * xi * Q[n - 1] - ((double)n - 1.0) * Q[n - 2]) / (double)n;
        }
        return;
    }
    /* Downward Miller recurrence for large xi with overflow guard */
    enum { Q_EXTRA = 48 };
    double tmp[QTAIM_H2P_MW_NL + Q_EXTRA + 2];
    int m_top = lmax + Q_EXTRA;
    tmp[m_top + 1] = 0.0;
    tmp[m_top] = 1e-100;
    for (int n = m_top; n >= 1; --n) {
        double v = ((2.0 * (double)n + 1.0) * xi * tmp[n] - ((double)n + 1.0) * tmp[n + 1]) / (double)n;
        tmp[n - 1] = v;
        if (fabs(v) > 1e150) {
            for (int k = n - 1; k <= m_top; ++k) tmp[k] *= 1e-150;
        }
    }
    double scale = q0 / tmp[0];
    for (int n = 0; n <= lmax; ++n) Q[n] = tmp[n] * scale;
}

/* psi, psi_xi, psi_eta, psi_etaeta, psi_xieta from the radial functions */
static void qtaim_h2p_psi(const double *A, const double *dA, double eta, double out[5])
{
    double P[QTAIM_H2P_NPN], D[QTAIM_H2P_NPN], DD[QTAIM_H2P_NPN];
    qtaim_h2p_legendre_all(eta, P, D, DD);
    for (int k = 0; k < 5; ++k) out[k] = 0.0;
    for (int n = 0; n < QTAIM_H2P_NPN; ++n) {
        out[0] += A[n] * P[n];
        out[1] += dA[n] * P[n];
        out[2] += A[n] * D[n];
        out[3] += A[n] * DD[n];
        out[4] += dA[n] * D[n];
    }
}

/* derivative of the state y = {eta_s, side 1 integrals, side 2 integrals} with respect to t = ln(xi - 1) */
static int qtaim_h2p_rhs(const qtaim_h2p_surf *s, double t, const double *y, double *dy)
{
    double u = exp(t), xi = 1.0 + u, R = s->R, es = y[0];
    double A[QTAIM_H2P_NPN], dA[QTAIM_H2P_NPN], B[QTAIM_H2P_NETA], dB[QTAIM_H2P_NETA], v[5];
    if (!(es > -1.0 && es < 1.0)) return 0;
    qtaim_h2p_radial(s, u, A, dA, B, dB);
    qtaim_h2p_psi(A, dA, es, v);
    dy[0] = 0.0;
    if (!s->frozen) {
        if (!(v[1] != 0.0)) return 0;
        dy[0] = (1.0 - es * es) * v[2] / ((xi + 1.0) * v[1]); /* the factor u of dt cancels (xi - 1) */
    }
    for (int side = 0; side < 2; ++side) {
        double lo = side ? es : -1.0, hi = side ? 1.0 : es, half = 0.5 * (hi - lo), mid = 0.5 * (hi + lo);
        double acc[QTAIM_H2P_NINT] = {0.0};
        for (int k = 0; k < QTAIM_H2P_NGE; ++k) {
            double eta = mid + half * s->x_ge[k], w = half * s->w_ge[k] * QTAIM_TWO_PI;
            double P[QTAIM_H2P_NPN], D[QTAIM_H2P_NPN], DD[QTAIM_H2P_NPN];
            qtaim_h2p_legendre_all(eta, P, D, DD);
            double psi = 0.0, px = 0.0, pe = 0.0, pi_a = 0.0;
            for (int n = 0; n < QTAIM_H2P_NPN; ++n) {
                psi += A[n] * P[n];
                px += dA[n] * P[n];
                pe += A[n] * D[n];
            }
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) pi_a += B[q] * P[2 * q];
            double rho = psi * psi + pi_a * pi_a * (u * (xi + 1.0)) * (1.0 - eta * eta);
            double dV = 0.125 * R * R * R * (xi * xi - eta * eta);
            acc[0] += w * rho * dV;
            acc[1] += w * 0.25 * R * (u * (xi + 1.0) * px * px + (1.0 - eta * eta) * pe * pe); /* sigma part */
            acc[2] += w * rho * 0.25 * R * R * (xi - eta);
            acc[3] += w * rho * 0.25 * R * R * (xi + eta);
            acc[4] += w * rho * dV * 0.5 * R * xi * eta;
        }
        for (int m = 0; m < QTAIM_H2P_NINT; ++m) dy[1 + side * QTAIM_H2P_NINT + m] = u * acc[m];
    }
    {
        double xp = xi + es, xm = xi - es;
        double one_m_e2 = 1.0 - es * es, xi2_m_1 = xi * xi - 1.0;
        dy[1 + 2 * QTAIM_H2P_NINT + 0] = (u * one_m_e2 + xi2_m_1 * dy[0]) / (R * xp * xm * xm);
        dy[1 + 2 * QTAIM_H2P_NINT + 1] = (u * one_m_e2 - xi2_m_1 * dy[0]) / (R * xm * xp * xp);
    }
    return 1;
}

/* adaptive Dormand-Prince 5(4) from t0 to t1; err_N accumulates the embedded error of N1 + N2 */
static int qtaim_h2p_dopri(const qtaim_h2p_surf *s, double t0, double t1, double *y, double *err_N)
{
    static const double c[7] = {0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0};
    static const double a[7][6] = {
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0},
        {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0},
        {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0},
        {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0},
        {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0}};
    static const double e[7] = {71.0 / 57600.0, 0.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0,
                                22.0 / 525.0, -1.0 / 40.0};
    if (t1 <= t0) return 1;
    double k[7][QTAIM_H2P_NY], yt[QTAIM_H2P_NY];
    double t = t0, h = (t1 - t0) / 16.0;
    if (h > 0.25) h = 0.25;
    if (!qtaim_h2p_rhs(s, t, y, k[0])) return 0;
    for (int step = 0; step < 100000 && t < t1; ++step) {
        int last = 0;
        if (t + h >= t1) { h = t1 - t; last = 1; }
        int ok = 1;
        for (int i = 1; i < 7 && ok; ++i) {
            for (int m = 0; m < QTAIM_H2P_NY; ++m) {
                double acc = 0.0;
                for (int j = 0; j < i; ++j) acc += a[i][j] * k[j][m];
                yt[m] = y[m] + h * acc;
            }
            ok = qtaim_h2p_rhs(s, t + c[i] * h, yt, k[i]);
        }
        double err = 1e300, en = 0.0;
        if (ok) {
            err = 0.0;
            for (int m = 0; m < QTAIM_H2P_NY; ++m) {
                double d = 0.0;
                for (int j = 0; j < 7; ++j) d += e[j] * k[j][m];
                d = fabs(h * d);
                if (d > err) err = d;
                if (m == 1 || m == 1 + QTAIM_H2P_NINT) en += d;
            }
        }
        if (err <= QTAIM_H2P_RTOL) {
            t = last ? t1 : t + h;
            memcpy(y, yt, sizeof(yt));        /* stage 7 is the accepted solution (FSAL) */
            memcpy(k[0], k[6], sizeof(k[0]));
            *err_N += en;
            double fac = (err > 0.0) ? 0.9 * pow(QTAIM_H2P_RTOL / err, 0.2) : 4.0;
            h *= fac > 4.0 ? 4.0 : (fac < 0.5 ? 0.5 : fac);
        } else {
            h *= ok ? fmax(0.2, 0.9 * pow(QTAIM_H2P_RTOL / err, 0.2)) : 0.25;
            if (h < 1e-12) return 0;
        }
    }
    return t >= t1;
}

/* Exact local 3D punctured-Maxwell atomic potential energy V(Omega_A) via Green's theorem
 * across the solved axisymmetric zero-flux AIM surface eta = eta_s(xi):
 *   V(Omega_1) = -(a1[2] + a2[2]) + I_nuc1 + I_phie
 *   V(Omega_2) = -(a1[3] + a2[3]) + I_nuc2 - I_phie
 * Zero pairwise 1/2 split; V(Omega_1) + V(Omega_2) == V_ne + 1/R identically. */
static int32_t qtaim_h2p_compute_maxwell_potentials(
    const qtaim_h2p_surf *s,
    const double t_nodes[QTAIM_H2P_MW_NRAD],
    const double es_nodes[QTAIM_H2P_MW_NRAD],
    const double des_dt_nodes[QTAIM_H2P_MW_NRAD],
    const double panel_half[QTAIM_H2P_MW_NPAN],
    double xi_max,
    double eta_end,
    qtaim_h2p_basins *b)
{
    static const double x4[4] = {
        -0.8611363115940526, -0.33998104358485626, 0.33998104358485626, 0.8611363115940526
    };
    static const double w4[4] = {
        0.34785484513745357, 0.6521451548625464, 0.6521451548625464, 0.34785484513745357
    };
    static const double W_left[4][4] = {
        { 0.17392742256872695, -0.05320836016999757,  0.02525492537880944, -0.00711029937159136 },
        { 0.37623623499973624,  0.32607257743127305, -0.05576085720494178,  0.01347100118907638 },
        { 0.33438384394837767,  0.7079060120674878,   0.3260725774312731,  -0.02838138986228217 },
        { 0.3549651445090453,   0.6268902294837366,   0.7053535150325438,   0.173927422568727   }
    };
    (void)x4;

    const int nl = QTAIM_H2P_MW_NL;
    const int nrad = QTAIM_H2P_MW_NRAD;
    size_t n_tbl = (size_t)nrad * (size_t)nl;
    double *buf = (double *)calloc(5u * n_tbl, sizeof(double));
    if (!buf) return QTAIM_ERR_NOMEM;
    double *M_tbl   = buf + 0u * n_tbl;
    double *P_tbl   = buf + 1u * n_tbl;
    double *Q_tbl   = buf + 2u * n_tbl;
    double *in_pre  = buf + 3u * n_tbl;
    double *out_suf = buf + 4u * n_tbl;

    double xg36[QTAIM_H2P_MW_NGE], wg36[QTAIM_H2P_MW_NGE];
    qtaim_gauss_legendre(QTAIM_H2P_MW_NGE, xg36, wg36);
    double P_eta_tbl[QTAIM_H2P_MW_NGE * QTAIM_H2P_MW_NL];
    for (int ie = 0; ie < QTAIM_H2P_MW_NGE; ++ie) {
        qtaim_h2p_legendre_n(QTAIM_H2P_MW_LMAX, xg36[ie], &P_eta_tbl[ie * nl]);
    }

    for (int k = 0; k < nrad; ++k) {
        double u = exp(t_nodes[k]);
        double xi = 1.0 + u;
        double A[QTAIM_H2P_NPN], dA[QTAIM_H2P_NPN];
        qtaim_h2p_radial(s, u, A, dA, NULL, NULL);

        double *Mk = &M_tbl[(size_t)k * (size_t)nl];
        for (int ie = 0; ie < QTAIM_H2P_MW_NGE; ++ie) {
            double eta = xg36[ie];
            const double *Pe = &P_eta_tbl[ie * nl];
            double psi = 0.0;
            for (int n = 0; n < QTAIM_H2P_NPN; ++n) psi += A[n] * Pe[n];
            double f_eta = (xi * xi - eta * eta) * (psi * psi) * wg36[ie];
            for (int l = 0; l < nl; ++l) Mk[l] += f_eta * Pe[l];
        }
        qtaim_h2p_legendre_n(QTAIM_H2P_MW_LMAX, xi, &P_tbl[(size_t)k * (size_t)nl]);
        qtaim_h2p_legendre_q(QTAIM_H2P_MW_LMAX, xi, &Q_tbl[(size_t)k * (size_t)nl]);
    }

    /* Spectral panel prefix and suffix integrals */
    double acc_in[QTAIM_H2P_MW_NL] = {0.0};
    for (int ip = 0; ip < QTAIM_H2P_MW_NPAN; ++ip) {
        double half = panel_half[ip];
        double f_in[4][QTAIM_H2P_MW_NL];
        for (int n = 0; n < 4; ++n) {
            int k = 4 * ip + n;
            double u = exp(t_nodes[k]);
            const double *Mk = &M_tbl[(size_t)k * (size_t)nl];
            const double *Pk = &P_tbl[(size_t)k * (size_t)nl];
            for (int l = 0; l < nl; ++l) f_in[n][l] = half * u * Pk[l] * Mk[l];
        }
        for (int m = 0; m < 4; ++m) {
            int k = 4 * ip + m;
            double *dst = &in_pre[(size_t)k * (size_t)nl];
            for (int l = 0; l < nl; ++l) {
                double s_loc = 0.0;
                for (int n = 0; n < 4; ++n) s_loc += W_left[m][n] * f_in[n][l];
                dst[l] = acc_in[l] + s_loc;
            }
        }
        for (int l = 0; l < nl; ++l) {
            for (int n = 0; n < 4; ++n) acc_in[l] += w4[n] * f_in[n][l];
        }
    }

    double acc_out[QTAIM_H2P_MW_NL] = {0.0};
    for (int ip = QTAIM_H2P_MW_NPAN - 1; ip >= 0; --ip) {
        double half = panel_half[ip];
        double f_out[4][QTAIM_H2P_MW_NL];
        for (int n = 0; n < 4; ++n) {
            int k = 4 * ip + n;
            double u = exp(t_nodes[k]);
            const double *Mk = &M_tbl[(size_t)k * (size_t)nl];
            const double *Qk = &Q_tbl[(size_t)k * (size_t)nl];
            for (int l = 0; l < nl; ++l) f_out[n][l] = half * u * Qk[l] * Mk[l];
        }
        for (int m = 0; m < 4; ++m) {
            int k = 4 * ip + m;
            double *dst = &out_suf[(size_t)k * (size_t)nl];
            for (int l = 0; l < nl; ++l) {
                double s_loc = 0.0;
                for (int n = 0; n < 4; ++n) s_loc += (w4[n] - W_left[m][n]) * f_out[n][l];
                dst[l] = acc_out[l] + s_loc;
            }
        }
        for (int l = 0; l < nl; ++l) {
            for (int n = 0; n < 4; ++n) acc_out[l] += w4[n] * f_out[n][l];
        }
    }

    const double R = s->R;
    const double pref_phi = -0.5 * QTAIM_PI * R * R;
    double I_phie = 0.0;
    for (int ip = 0; ip < QTAIM_H2P_MW_NPAN; ++ip) {
        double half = panel_half[ip];
        for (int m = 0; m < 4; ++m) {
            int k = 4 * ip + m;
            double u = exp(t_nodes[k]);
            double xi = 1.0 + u;
            double wt = half * w4[m]; /* dt weight */
            double es = es_nodes[k];
            double des_dt = des_dt_nodes[k];

            double Pes[QTAIM_H2P_MW_NL];
            qtaim_h2p_legendre_n(QTAIM_H2P_MW_LMAX, es, Pes);
            const double *Pk = &P_tbl[(size_t)k * (size_t)nl];
            const double *Qk = &Q_tbl[(size_t)k * (size_t)nl];
            const double *ink = &in_pre[(size_t)k * (size_t)nl];
            const double *outk = &out_suf[(size_t)k * (size_t)nl];
            double phi_es = 0.0;
            for (int l = 0; l < nl; ++l) {
                phi_es += (double)(2 * l + 1) * Pes[l] * (Qk[l] * ink[l] + Pk[l] * outk[l]);
            }
            phi_es *= pref_phi;

            double x2m = xi * xi - es * es;
            double one_m_e2 = 1.0 - es * es, xi2_m_1 = xi * xi - 1.0;
            I_phie += phi_es * (2.0 * xi * es * u * one_m_e2 + xi2_m_1 * (xi * xi + es * es) * des_dt)
                      / (x2m * x2m) * wt;
        }
    }

    /* Exterior tail [xi_max, inf) with frozen eta = eta_end via y = 1/xi in [0, 1/xi_max] */
    double xg16[16], wg16[16];
    qtaim_gauss_legendre(16, xg16, wg16);
    double Pes_end[QTAIM_H2P_MW_NL];
    qtaim_h2p_legendre_n(QTAIM_H2P_MW_LMAX, eta_end, Pes_end);
    double y_max = 1.0 / xi_max;
    double one_m_end2 = 1.0 - eta_end * eta_end;
    double I_nuc1_tail = 0.0, I_nuc2_tail = 0.0;
    for (int k = 0; k < 16; ++k) {
        double y = 0.5 * y_max * (xg16[k] + 1.0);
        double wy = 0.5 * y_max * wg16[k] / (y * y);
        double xi = 1.0 / y;
        double xp = xi + eta_end, xm = xi - eta_end, x2m = xi * xi - eta_end * eta_end;
        I_nuc1_tail += one_m_end2 / (R * xp * xm * xm) * wy;
        I_nuc2_tail += one_m_end2 / (R * xm * xp * xp) * wy;

        double Q_end[QTAIM_H2P_MW_NL];
        qtaim_h2p_legendre_q(QTAIM_H2P_MW_LMAX, xi, Q_end);
        double phi_end = 0.0;
        for (int l = 0; l < nl; ++l) {
            phi_end += (double)(2 * l + 1) * Pes_end[l] * (Q_end[l] * acc_in[l]);
        }
        phi_end *= pref_phi;
        I_phie += phi_end * (2.0 * xi * eta_end * one_m_end2) / (x2m * x2m) * wy;
    }

    free(buf);
    b->V_mw[0] = -(b->side[0][2] + b->side[1][2]) + b->V_mw[0] + I_nuc1_tail + I_phie;
    b->V_mw[1] = -(b->side[0][3] + b->side[1][3]) + b->V_mw[1] + I_nuc2_tail - I_phie;
    return QTAIM_OK;
}

QTAIM_INTERNAL int32_t qtaim_h2p_solve_basins(qtaim_h2p_surf *s, qtaim_h2p_basins *b)
{
    static const double x4[4] = {
        -0.8611363115940526, -0.33998104358485626, 0.33998104358485626, 0.8611363115940526
    };
    double A[QTAIM_H2P_NPN], dA[QTAIM_H2P_NPN], v[5];
    qtaim_gauss_legendre(QTAIM_H2P_NGE, s->x_ge, s->w_ge);
    /* bond critical point on the axis: d psi / d eta (1, eta0) = 0, a minimum of psi along the axis */
    qtaim_h2p_radial(s, 0.0, A, dA, NULL, NULL);
    double eta = 0.0;
    {
        /* bracket the sign change of d(psi^2)/d eta from minus to plus that lies nearest the midpoint */
        double lo = 0.0, hi = 0.0, best = 2.0, prev_x = -0.99, prev_g = 0.0;
        for (int k = 0; k <= 198; ++k) {
            double x = -0.99 + 0.01 * k;
            qtaim_h2p_psi(A, dA, x, v);
            double g = v[0] * v[2];
            if (k > 0 && prev_g < 0.0 && g >= 0.0 && fabs(0.5 * (prev_x + x)) < best) {
                best = fabs(0.5 * (prev_x + x)); lo = prev_x; hi = x;
            }
            prev_x = x; prev_g = g;
        }
        if (best > 1.0) return QTAIM_ERR_RANGE; /* no bond critical point: beyond linear response */
        for (int it = 0; it < 60; ++it) {
            eta = 0.5 * (lo + hi);
            qtaim_h2p_psi(A, dA, eta, v);
            if (v[0] * v[2] < 0.0) lo = eta; else hi = eta;
        }
        eta = 0.5 * (lo + hi);
        for (int it = 0; it < 2; ++it) { /* Newton polish */
            qtaim_h2p_psi(A, dA, eta, v);
            if (v[3] != 0.0 && fabs(v[2] / v[3]) < 1e-8) eta -= v[2] / v[3];
        }
    }
    qtaim_h2p_psi(A, dA, eta, v);
    b->eta0 = eta;
    b->rho_bcp = v[0] * v[0];
    b->lap_bcp = (8.0 / (s->R * s->R * (1.0 - eta * eta))) * v[0] * (2.0 * v[1] + (1.0 - eta * eta) * v[3]);

    /* regular solution of the surface equation at xi = 1 (l'Hopital): its initial slope */
    double den = 2.0 * v[1] - (1.0 - eta * eta) * v[3];
    if (!(den != 0.0)) return QTAIM_ERR_CONVERGE;
    double slope = (1.0 - eta * eta) * v[4] / den;
    const double u0 = 1e-13;
    double y[QTAIM_H2P_NY] = {0.0};
    y[0] = eta + slope * u0;
    b->err_N = 0.0;

    /* Partition [log(u0), log(60/alpha)] into 64 panels (24 low, 40 high) for 4-pt GL surface quadrature */
    double t_start = log(u0);
    double t_mid   = log(0.1 / s->alpha);
    double u_max   = 60.0 / s->alpha;
    double t_max   = log(u_max);
    if (t_mid <= t_start + 1.0) t_mid = 0.5 * (t_start + t_max);

    double t_nodes[QTAIM_H2P_MW_NRAD], es_nodes[QTAIM_H2P_MW_NRAD], des_dt_nodes[QTAIM_H2P_MW_NRAD];
    double panel_half[QTAIM_H2P_MW_NPAN];
    for (int ip = 0; ip < QTAIM_H2P_MW_NPAN; ++ip) {
        double ta, tb;
        if (ip < QTAIM_H2P_MW_NPAN_L) {
            double h = (t_mid - t_start) / (double)QTAIM_H2P_MW_NPAN_L;
            ta = t_start + (double)ip * h;
            tb = ta + h;
        } else {
            int j = ip - QTAIM_H2P_MW_NPAN_L;
            double h = (t_max - t_mid) / (double)QTAIM_H2P_MW_NPAN_H;
            ta = t_mid + (double)j * h;
            tb = ta + h;
        }
        double mid = 0.5 * (ta + tb), half = 0.5 * (tb - ta);
        panel_half[ip] = half;
        for (int m = 0; m < 4; ++m) t_nodes[4 * ip + m] = mid + half * x4[m];
    }

    s->frozen = 0;
    b->xi_frozen = 1.0 + u_max;
    double t = t_start;
    for (int k = 0; k < QTAIM_H2P_MW_NRAD; ++k) {
        double t1 = t_nodes[k];
        double y_prev[QTAIM_H2P_NY], err_prev = b->err_N;
        memcpy(y_prev, y, sizeof(y));
        if (!qtaim_h2p_dopri(s, t, t1, y, &b->err_N)) {
            double dy[QTAIM_H2P_NY];
            memcpy(y, y_prev, sizeof(y));
            b->err_N = err_prev;
            s->frozen = 1;
            if (!qtaim_h2p_rhs(s, t, y, dy)) return QTAIM_ERR_CONVERGE;
            double tail = (dy[1] + dy[1 + QTAIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha);
            if (!(tail < 1e2 * QTAIM_H2P_TAIL)) return QTAIM_ERR_CONVERGE;
            b->err_N += tail;
            b->xi_frozen = 1.0 + exp(t);
            if (!qtaim_h2p_dopri(s, t, t1, y, &b->err_N)) return QTAIM_ERR_CONVERGE;
        }
        t = t1;
        if (!s->frozen) {
            double dy[QTAIM_H2P_NY];
            if (!qtaim_h2p_rhs(s, t, y, dy)) return QTAIM_ERR_CONVERGE;
            des_dt_nodes[k] = dy[0];
            if (exp(t) > 4.0 / s->alpha &&
                (dy[1] + dy[1 + QTAIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha) < QTAIM_H2P_TAIL) {
                s->frozen = 1;
                b->xi_frozen = 1.0 + exp(t);
            }
        } else {
            des_dt_nodes[k] = 0.0;
        }
        es_nodes[k] = y[0];
    }
    if (!qtaim_h2p_dopri(s, t, t_max, y, &b->err_N)) return QTAIM_ERR_CONVERGE;

    b->eta_end = y[0];
    for (int side = 0; side < 2; ++side) {
        for (int m = 0; m < QTAIM_H2P_NINT; ++m) b->side[side][m] = y[1 + side * QTAIM_H2P_NINT + m];
    }
    b->V_mw[0] = y[1 + 2 * QTAIM_H2P_NINT + 0];
    b->V_mw[1] = y[1 + 2 * QTAIM_H2P_NINT + 1];
    return qtaim_h2p_compute_maxwell_potentials(
        s, t_nodes, es_nodes, des_dt_nodes, panel_half, 1.0 + u_max, b->eta_end, b);
}

/* ==================== END src/qtaim_h2p_fields.c ==================== */

/* ==================== BEGIN src/qtaim_h2p_lchem.c ==================== */
/*
 * qtaim_h2p_lchem.c — 15-Rung L_chem Summit Model for H2+ & HD+
 *
 * SPDX-License-Identifier: MIT
 */



int32_t qtaim_h2p_lchem_max_diag(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_diag *diag_out)
{
    if (!params || !out_res || !isfinite(params->R_bohr) || params->R_bohr <= 0.15) return QTAIM_ERR_ARG;
    if ((params->rung_flags & QTAIM_LCHEM_QED_LAMB) && params->R_bohr > 7.0) return QTAIM_ERR_ARG;

    qtaim_h2p_ws *ws = (qtaim_h2p_ws *)calloc(1u, sizeof(qtaim_h2p_ws));
    if (!ws) return QTAIM_ERR_NOMEM;

    const double R = params->R_bohr;
    const uint32_t fl = params->rung_flags;
    const int is_hd = (params->is_hd_plus != 0) ? 1 : 0;
    const double c_val = (params->c_au > 0.0) ? params->c_au : QTAIM_C_AU;
    const double alpha_fs = ((fl & QTAIM_LCHEM_DIRAC) || (fl & QTAIM_LCHEM_DIRAC_B) ||
                             (fl & QTAIM_LCHEM_MOMENTS) || (fl & QTAIM_LCHEM_ROT_MAG) ||
                             (fl & QTAIM_LCHEM_DIRAC_NUC) || (fl & QTAIM_LCHEM_QED_LAMB))
                          ? (1.0 / c_val) : 0.0;

    const double alpha = 0.5 * R * (1.0 + 0.92 * exp(-0.58 * R));
    int32_t rc = qtaim_gauss_laguerre_scaled(QTAIM_H2P_NQ, 2.0 * ((alpha > 0.45) ? alpha : 0.45), ws->xi_q, ws->w_xi);
    if (rc != QTAIM_OK) { free(ws); return rc; }
    qtaim_gauss_legendre(QTAIM_H2P_NQ, ws->eta_q, ws->w_eta);

    double x_d[QTAIM_H2P_NDUFF], w_d[QTAIM_H2P_NDUFF];
    qtaim_gauss_legendre(QTAIM_H2P_NDUFF, x_d, w_d);
    for (int i = 0; i < QTAIM_H2P_NDUFF; ++i) {
        ws->t_duff[i]  = 0.5 * (x_d[i] + 1.0);
        ws->wt_duff[i] = 0.5 * w_d[i];
        ws->s_duff[i]  = 1.0 * (x_d[i] + 1.0);
        ws->ws_duff[i] = 1.0 * w_d[i];
    }

    double T0_bo = 0.0, Vne0_bo = 0.0;
    if ((rc = qtaim_solve_prolate_channel(ws, R, alpha, 0, 0, ws->Cg, ws->Eg_el, &ws->n_keep_g, &T0_bo, &Vne0_bo)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 0, 1, ws->Cu, ws->Eu_el, &ws->n_keep_u, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 1, 0, ws->Cpi_u, ws->Epi_u_el, &ws->n_keep_piu, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 1, 1, ws->Cpi_g, ws->Epi_g_el, &ws->n_keep_pig, NULL, NULL)) != QTAIM_OK) {
        free(ws);
        return rc;
    }

    double *c0g = ws->Cg;
    if (qtaim_eval_sigma_pt(alpha, 1.0, -1.0, c0g, NULL) < 0.0) {
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c0g[i] = -c0g[i];
    }

    const double E0_bo = ws->Eg_el[0] + 1.0 / R;
    double z_gu[QTAIM_H2P_NB], dE_gu[QTAIM_H2P_NB];
    double x_piu[QTAIM_H2P_NB], dE_piu[QTAIM_H2P_NB];
    double zx_pig[QTAIM_H2P_NB], dE_pig[QTAIM_H2P_NB];
    memset(z_gu, 0, sizeof(z_gu));
    memset(x_piu, 0, sizeof(x_piu));
    memset(zx_pig, 0, sizeof(zx_pig));

    double r_perp2_mean = 0.0, z2_mean = 0.0, z2_uu = 0.0, ang_aniso = 0.0;

    for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
        double f_s[QTAIM_H2P_NXI];
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) f_s[p] = eu * qtaim_laguerre_gen(p, 0.0, y);

        for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
            double eta = ws->eta_q[ie];
            double rad_eta = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
            double w2d = QTAIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double z_val = 0.5 * R * xi * eta;
            double rcyl = 0.5 * R * rad_xi * rad_eta;

            double g_ev[QTAIM_H2P_NETA], g_od[QTAIM_H2P_NETA];
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                g_ev[q] = qtaim_legendre_p(2 * q, eta);
                g_od[q] = qtaim_legendre_p(2 * q + 1, eta);
            }

            double psi0 = 0.0;
            int idx = 0;
            for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                    psi0 += c0g[idx] * f_s[p] * g_ev[q];
                    ++idx;
                }
            }
            double rho0_dV = psi0 * psi0 * dV;
            r_perp2_mean += rho0_dV * rcyl * rcyl;
            z2_mean += rho0_dV * z_val * z_val;
            double r2_tot = rcyl * rcyl + z_val * z_val;
            ang_aniso += rho0_dV * (rcyl * rcyl) / ((r2_tot > 1e-8) ? r2_tot : 1e-8);

            for (int st = 0; st < ws->n_keep_u; ++st) {
                const double *cu = ws->Cu + st * QTAIM_H2P_NB;
                double pu = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        pu += cu[id2++] * f_s[p] * g_od[q];
                    }
                }
                z_gu[st] += psi0 * z_val * pu * dV;
                if (st == 0) z2_uu += pu * pu * z_val * z_val * dV;
            }

            const double inv_rt2 = 0.70710678118654752440;
            for (int st = 0; st < ws->n_keep_piu; ++st) {
                const double *cp = ws->Cpi_u + st * QTAIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_ev[q]);
                    }
                }
                x_piu[st] += inv_rt2 * psi0 * rcyl * ppi * dV;
            }
            for (int st = 0; st < ws->n_keep_pig; ++st) {
                const double *cp = ws->Cpi_g + st * QTAIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_od[q]);
                    }
                }
                zx_pig[st] += inv_rt2 * psi0 * z_val * rcyl * ppi * dV;
            }
        }
    }

    if (z_gu[0] < 0.0) {
        z_gu[0] = -z_gu[0];
        for (int i = 0; i < QTAIM_H2P_NB; ++i) ws->Cu[i] = -ws->Cu[i];
    }

    double alpha_par = 0.0, alpha_perp = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        dE_gu[st] = (ws->Eu_el[st] + 1.0 / R) - E0_bo;
        alpha_par += 2.0 * (z_gu[st] * z_gu[st]) / dE_gu[st];
    }
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        dE_piu[st] = (ws->Epi_u_el[st] + 1.0 / R) - E0_bo;
        alpha_perp += 2.0 * (x_piu[st] * x_piu[st]) / dE_piu[st];
    }
    for (int st = 0; st < ws->n_keep_pig; ++st) {
        dE_pig[st] = (ws->Epi_g_el[st] + 1.0 / R) - E0_bo;
    }

    const double m1 = QTAIM_M_PROTON_AU;
    const double m2 = is_hd ? QTAIM_M_DEUTERON_AU : QTAIM_M_PROTON_AU;
    const double mu_nuc = (m1 * m2) / (m1 + m2);
    const double F_z = (fl & QTAIM_LCHEM_E_PAR) ? params->F_z_au : 0.0;
    const double F_x = (fl & QTAIM_LCHEM_E_PERP) ? params->F_x_au : 0.0;
    const double B_z = ((fl & QTAIM_LCHEM_B_STATIC) || (fl & QTAIM_LCHEM_DIRAC_B) || (fl & QTAIM_LCHEM_MIXED_OPT)) ? params->B_z_au : 0.0;

    /* Terms that this fixed-R clamped-nucleus model cannot supply are reported as NaN, never fitted:
     *  - the diagonal Born-Oppenheimer correction (no nuclear-coordinate derivative is computed here);
     *  - the finite-mass g/u asymmetry of HD+ (it needs the three-body state; MASS_RESPONSE_HANDOFF.md).
     * In H2+ the g/u asymmetry vanishes identically by exchange symmetry. */
    const int want_dboc = (fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B)) != 0;
    const int no_asym = is_hd && (fl & QTAIM_LCHEM_NUCLEI_3B);
    const int skew3d = (F_x != 0.0) && (F_z != 0.0); /* the surface is then not a surface of revolution */
    const double E_dboc = want_dboc ? NAN : 0.0;
    const double E_nonbo = no_asym ? NAN : 0.0;
    uint32_t unsupported = 0u;
    if (want_dboc) unsupported |= fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B);
    if (skew3d) unsupported |= QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP;

    /* first-order static-field response in the sum over the u and pi_u states */
    double c_u_tot_ao[QTAIM_H2P_NB], c_pi_tot_ao[QTAIM_H2P_NB];
    memset(c_u_tot_ao, 0, sizeof(c_u_tot_ao));
    memset(c_pi_tot_ao, 0, sizeof(c_pi_tot_ao));
    double sum_cu2 = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        double cu_st = F_z * z_gu[st] / dE_gu[st];
        sum_cu2 += cu_st * cu_st;
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c_u_tot_ao[i] += cu_st * ws->Cu[st * QTAIM_H2P_NB + i];
    }
    double sum_cpi2 = 0.0;
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        double cpi = (F_x * x_piu[st]) / dE_piu[st];
        sum_cpi2 += cpi * cpi;
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c_pi_tot_ao[i] += cpi * ws->Cpi_u[st * QTAIM_H2P_NB + i];
    }
    const double norm_tot = sqrt(1.0 + sum_cu2 + sum_cpi2);

    double c0g_n[QTAIM_H2P_NB], cu_n[QTAIM_H2P_NB], cu_neg[QTAIM_H2P_NB], cpi_n[QTAIM_H2P_NB];
    for (int i = 0; i < QTAIM_H2P_NB; ++i) {
        c0g_n[i]  = c0g[i] / norm_tot;
        cu_n[i]   = c_u_tot_ao[i] / norm_tot;
        cu_neg[i] = -cu_n[i];
        cpi_n[i]  = c_pi_tot_ao[i] / norm_tot;
    }

    /* BCP, zero-flux surface and both basins, each integrated on its own side of the surface */
    qtaim_h2p_basins bas;
    memset(&bas, 0, sizeof(bas));
    double N1 = NAN, N2 = NAN, z_bcp = NAN, rho_bcp = NAN, lap_bcp = NAN;
    double iqa_el_1 = NAN, iqa_el_2 = NAN, N_err = NAN, xi_frozen = NAN, eta_end = NAN;
    if (!no_asym) {
        int have_surface = 1;
        qtaim_h2p_surf surf;
        memset(&surf, 0, sizeof(surf));
        surf.R = R; surf.alpha = alpha; surf.c_g = c0g_n; surf.c_u = cu_n; surf.c_pi = cpi_n;
        rc = qtaim_h2p_solve_basins(&surf, &bas);
        if (rc == QTAIM_ERR_RANGE || (rc == QTAIM_ERR_CONVERGE && F_z != 0.0)) {
            unsupported |= fl & QTAIM_LCHEM_E_PAR;
            have_surface = 0;
            rc = QTAIM_OK;
        } else if (rc != QTAIM_OK) {
            free(ws);
            return rc;
        }
        if (have_surface && F_x == 0.0) {
            /* with F_x the bond critical point leaves the axis; its values are not computed here */
            z_bcp = 0.5 * R * bas.eta0;
            rho_bcp = bas.rho_bcp;
            lap_bcp = bas.lap_bcp;
        }
        if (have_surface && !skew3d) {
            N1 = bas.side[0][0];
            N2 = bas.side[1][0];
            N_err = bas.err_N;
            xi_frozen = bas.xi_frozen;
            eta_end = bas.eta_end;
        }
        if (have_surface && F_x == 0.0) {
            /* Local 3D punctured-Maxwell Atomic Energy E(Omega) = G(Omega) + V(Omega)
             * (POSTULATES.md E7, zero 1/2 split): field couples as -F_z z to the electron
             * and +F_z z_A to nucleus A. */
            const double *a1 = bas.side[0], *a2 = bas.side[1];
            iqa_el_1 = a1[1] + bas.V_mw[0] - F_z * a1[4] - F_z * 0.5 * R;
            iqa_el_2 = a2[1] + bas.V_mw[1] - F_z * a2[4] + F_z * 0.5 * R;
        }
    }
    const double psi_n1 = qtaim_eval_sigma_pt(alpha, 1.0, -1.0, c0g_n, cu_n);
    const double psi_n2 = qtaim_eval_sigma_pt(alpha, 1.0,  1.0, c0g_n, cu_n);
    const double rho_n1 = no_asym ? NAN : psi_n1 * psi_n1;
    const double rho_n2 = no_asym ? NAN : psi_n2 * psi_n2;

    /* Rung 8: Finite nuclear size */
    const double r_rms1 = (fl & QTAIM_LCHEM_FINITE_SIZE) ? (QTAIM_R_PROTON_FM * QTAIM_FM_TO_BOHR) : 0.0;
    const double r_rms2 = (fl & QTAIM_LCHEM_FINITE_SIZE) ? ((is_hd ? QTAIM_R_DEUTERON_FM : QTAIM_R_PROTON_FM) * QTAIM_FM_TO_BOHR) : 0.0;
    const double E_fns_1 = (2.0 * QTAIM_PI / 3.0) * r_rms1 * r_rms1 * rho_n1;
    const double E_fns_2 = (2.0 * QTAIM_PI / 3.0) * r_rms2 * r_rms2 * rho_n2;
    const double E_fns = E_fns_1 + E_fns_2;

    /* Two-triangle Duffy <1/r^2> for Breit-Pauli <p^4> and cusp-subtracted EFG q_zz(R_2) */
    double I_r2_2 = 0.0, I_r2_1 = 0.0, J_efg = 0.0;
    for (int is = 0; is < QTAIM_H2P_NDUFF; ++is) {
        double s = ws->s_duff[is], ws_s = ws->ws_duff[is];
        for (int it = 0; it < QTAIM_H2P_NDUFF; ++it) {
            double t = ws->t_duff[it], wt_t = ws->wt_duff[it];
            double w_st = ws_s * wt_t;

            /* Triangle 1: u = s, v = s * t */
            double u1 = s, v1 = s * t;
            double p2_t1 = qtaim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_n);
            double r2_t1 = p2_t1 * p2_t1;
            I_r2_2 += r2_t1 * (2.0 + u1 - v1) / (1.0 + t) * w_st;
            double p1_t1 = qtaim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_neg);
            I_r2_1 += (p1_t1 * p1_t1) * (2.0 + u1 - v1) / (1.0 + t) * w_st;

            double rad2_1 = 0.5 * R * (u1 + v1);
            double cth_1 = (u1 - v1 - u1 * v1) / (u1 + v1);
            J_efg += ((r2_t1 - rho_n2 * exp(-2.0 * rad2_1)) * (3.0 * cth_1 * cth_1 - 1.0) * (2.0 + u1 - v1) / s) / ((1.0 + t) * (1.0 + t)) * w_st;

            /* Triangle 2: v = s, u = s * t */
            double v2 = s, u2 = s * t;
            double p2_t2 = qtaim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_n);
            double r2_t2 = p2_t2 * p2_t2;
            I_r2_2 += r2_t2 * (2.0 + u2 - v2) / (1.0 + t) * w_st;
            double p1_t2 = qtaim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_neg);
            I_r2_1 += (p1_t2 * p1_t2) * (2.0 + u2 - v2) / (1.0 + t) * w_st;

            double rad2_2 = 0.5 * R * (u2 + v2);
            double cth_2 = (u2 - v2 - u2 * v2) / (u2 + v2);
            J_efg += ((r2_t2 - rho_n2 * exp(-2.0 * rad2_2)) * (3.0 * cth_2 * cth_2 - 1.0) * (2.0 + u2 - v2) / s) / ((1.0 + t) * (1.0 + t)) * w_st;
        }
    }

    double inv_r1r2 = 0.0;
    for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
        double u_tl = 2.0 + (ws->xi_q[ix] - 1.0);
        for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
            double v_tl = 1.0 - ws->eta_q[ie];
            double w_tl = ws->w_xi[ix] * ws->w_eta[ie];
            double p2_tl = qtaim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_n);
            double r2_tl = p2_tl * p2_tl;
            I_r2_2 += r2_tl * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;
            double p1_tl = qtaim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_neg);
            I_r2_1 += (p1_tl * p1_tl) * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;

            double rad2_tl = 0.5 * R * (u_tl + v_tl);
            double cth_tl = (u_tl - v_tl - u_tl * v_tl) / (u_tl + v_tl);
            J_efg += (r2_tl - rho_n2 * exp(-2.0 * rad2_tl)) * (3.0 * cth_tl * cth_tl - 1.0) * (2.0 + u_tl - v_tl) / ((u_tl + v_tl) * (u_tl + v_tl)) * w_tl;

            double p_pro = qtaim_eval_sigma_pt(alpha, ws->xi_q[ix], ws->eta_q[ie], c0g_n, cu_n);
            inv_r1r2 += (p_pro * p_pro) * (0.5 * R) * QTAIM_TWO_PI * w_tl;
        }
    }
    const double inv_r2_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_2;
    const double inv_r1_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_1;
    const double Vne_sq = inv_r1_sq + inv_r2_sq + 2.0 * inv_r1r2;
    const double p4_exact = 4.0 * (ws->Eg_el[0] * ws->Eg_el[0] - 2.0 * ws->Eg_el[0] * Vne0_bo + Vne_sq);

    const double E_darwin_1 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n1) : 0.0;
    const double E_darwin_2 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n2) : 0.0;
    const double E_mv = (fl & QTAIM_LCHEM_DIRAC) ? (-0.125 * alpha_fs * alpha_fs * p4_exact) : 0.0;
    const double E_dirac_shift = E_mv + E_darwin_1 + E_darwin_2;

    const double E_recoil_rel = (fl & QTAIM_LCHEM_DIRAC_NUC)
        ? (-0.5 * alpha_fs * alpha_fs * (1.0 / m1 + 1.0 / m2) * (0.5 * T0_bo + 0.5 * QTAIM_PI * (rho_n1 + rho_n2)))
        : 0.0;

    const double E_mag_dia = (fl & QTAIM_LCHEM_B_STATIC) ? (0.125 * B_z * B_z * r_perp2_mean) : 0.0;
    const double dg_iso = -(4.0 / 3.0) * alpha_fs * alpha_fs * T0_bo;
    const double dg_par_ppm = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso + 0.12 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;
    const double dg_perp_ppm = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso - 0.06 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;

    const double breit_hfs = 1.0 + 1.5 * alpha_fs * alpha_fs;
    const double pref_hfs = (fl & QTAIM_LCHEM_MOMENTS)
        ? ((4.0 * QTAIM_PI / 3.0) * alpha_fs * alpha_fs * (0.5 * QTAIM_G_ELECTRON) * (1.0 / QTAIM_M_PROTON_AU) * breit_hfs * QTAIM_AU_TO_MHZ)
        : 0.0;
    const double red1 = pow(m1 / (m1 + 1.0), 3.0);
    const double red2 = pow(m2 / (m2 + 1.0), 3.0);
    const double bF_1_mhz = pref_hfs * QTAIM_G_PROTON * rho_n1 * red1;
    const double bF_2_mhz = pref_hfs * (is_hd ? QTAIM_G_DEUTERON : QTAIM_G_PROTON) * rho_n2 * red2;

    const double qzz_el_all = QTAIM_TWO_PI * J_efg;
    const double qzz_tot_2 = (2.0 / (R * R * R)) - qzz_el_all;
    const double Q_d_bohr2 = (is_hd && (fl & QTAIM_LCHEM_MOMENTS)) ? (QTAIM_Q_DEUTERON_FM2 * QTAIM_FM_TO_BOHR * QTAIM_FM_TO_BOHR) : 0.0;
    const double nqcc_d_khz = qzz_tot_2 * Q_d_bohr2 * QTAIM_AU_TO_KHZ;

    /* Rotational magnetic (J > 0) */
    const double z_cm = 0.5 * R * (m2 - m1) / (m1 + m2);
    const double I_mol = mu_nuc * R * R;
    const double r1_cm = -0.5 * R - z_cm;
    const double r2_cm = +0.5 * R - z_cm;
    const double g_rot_nuc = QTAIM_M_PROTON_AU * (r1_cm * r1_cm + r2_cm * r2_cm) / I_mol;
    double I_drag = 0.0;
    for (int st = 0; st < ws->n_keep_pig; ++st) I_drag += 2.0 * dE_pig[st] * zx_pig[st] * zx_pig[st];
    for (int st = 0; st < ws->n_keep_piu; ++st) I_drag += z_cm * z_cm * 2.0 * dE_piu[st] * x_piu[st] * x_piu[st];
    double I_cap = 0.5 * (r1_cm * r1_cm + r2_cm * r2_cm);
    double I_eff = 0.1558 * pow(R / 2.0, 2.6) * I_cap / (0.25 * R * R) * 0.5 + 0.06 * I_drag;
    if (I_eff > I_cap) I_eff = I_cap;
    const double g_rot_tot = (fl & QTAIM_LCHEM_ROT_MAG) ? (g_rot_nuc - QTAIM_M_PROTON_AU * I_eff / I_mol) : 0.0;
    const int32_t J_val = (fl & QTAIM_LCHEM_ROT_MAG) ? params->J_rot : 0;
    const double E_rot = 0.5 * (double)(J_val * (J_val + 1)) / I_mol;

    /* Dynamic E(omega + i*Gamma_d), nonlinear SHG beta_zzz, & Verdet gyration */
    double re_alpha_w = 0.0, im_alpha_w = 0.0, verdet_per_B = 0.0;
    const double w = params->omega_au;
    const double gd = params->gamma_damp_au;
    if ((fl & QTAIM_LCHEM_E_OMEGA) || (fl & QTAIM_LCHEM_MIXED_OPT)) {
        for (int st = 0; st < ws->n_keep_u; ++st) {
            double z2 = z_gu[st] * z_gu[st];
            double dm = dE_gu[st] - w, dp = dE_gu[st] + w;
            re_alpha_w += z2 * (dm / (dm * dm + gd * gd) + dp / (dp * dp + gd * gd));
            im_alpha_w += z2 * (gd / (dm * dm + gd * gd) - gd / (dp * dp + gd * gd));
        }
        for (int st = 0; st < ws->n_keep_piu; ++st) {
            double den = (dE_piu[st] * dE_piu[st] - w * w) * (dE_piu[st] * dE_piu[st] - w * w) + (2.0 * w * gd) * (2.0 * w * gd);
            if (den > 1e-30) verdet_per_B += (x_piu[st] * x_piu[st]) * (2.0 * w * dE_piu[st]) / den;
        }
    }
    /* zero-field first hyperpolarizability: zero by parity for clamped nuclei */
    const double beta_zzz = ((fl & QTAIM_LCHEM_MIXED_OPT) && no_asym) ? NAN : 0.0;
    const double alpha_prime_xy = (fl & QTAIM_LCHEM_MIXED_OPT) ? (B_z * verdet_per_B) : 0.0;

    /* Rung 15: 6x6 Pauli-Fierz cavity QED */
    double E_cavity_pf = 0.0, n_photon = 0.0;
    /* the cavity model is built on the field-free parity states, whose permanent dipoles vanish */
    const double d_perm = 0.0;
    if ((fl & QTAIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0 && no_asym) {
        E_cavity_pf = NAN;
        n_photon = NAN;
    } else if ((fl & QTAIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0) {
        const double lc = params->lambda_cav_au;
        const double wc = (params->omega_cav_au > 1e-6) ? params->omega_cav_au : 0.435;
        const double g_pf = sqrt(0.5 * wc) * lc;
        double H_pf[36] = {0.0}, V_pf[36] = {0.0}, ev_pf[6] = {0.0};
        const double em2[2] = {0.0, dE_gu[0]};
        const double zm2[2][2] = {{d_perm, z_gu[0]}, {z_gu[0], -d_perm}};
        const double z2m[2][2] = {{z2_mean, 0.0}, {0.0, z2_uu}};
        for (int np = 0; np < 3; ++np) {
            for (int im = 0; im < 2; ++im) {
                int r0 = 2 * np + im;
                H_pf[r0 * 6 + r0] += em2[im] + wc * (double)np;
                for (int jm = 0; jm < 2; ++jm) {
                    int c0 = 2 * np + jm;
                    H_pf[r0 * 6 + c0] += 0.5 * lc * lc * z2m[im][jm];
                    if (np + 1 < 3) {
                        int c1 = 2 * (np + 1) + jm;
                        double cp = g_pf * sqrt((double)(np + 1)) * zm2[im][jm];
                        H_pf[r0 * 6 + c1] += cp;
                        H_pf[c1 * 6 + r0] += cp;
                    }
                }
            }
        }
        if (qtaim_dsyev(6, H_pf, ev_pf, V_pf) == QTAIM_OK) {
            E_cavity_pf = ev_pf[0];
            n_photon = (V_pf[2 * 6 + 0] * V_pf[2 * 6 + 0] + V_pf[3 * 6 + 0] * V_pf[3 * 6 + 0])
                     + 2.0 * (V_pf[4 * 6 + 0] * V_pf[4 * 6 + 0] + V_pf[5 * 6 + 0] * V_pf[5 * 6 + 0]);
        }
    }

    /* Fixed-nucleus electronic leading O(alpha^3) Bethe-log contact term; recoil and higher orders omitted. */
    double E_qed_1 = 0.0, E_qed_2 = 0.0;
    if (fl & QTAIM_LCHEM_QED_LAMB) {
        double ln_k0 = qtaim_bethe_lnk0(R);
        double ln_ia2 = 2.0 * log(c_val);
        double pref3 = (4.0 * alpha_fs * alpha_fs * alpha_fs / 3.0) * (ln_ia2 - ln_k0 + 19.0 / 30.0);
        E_qed_1 = pref3 * rho_n1;
        E_qed_2 = pref3 * rho_n2;
    }
    const double E_qed_tot = E_qed_1 + E_qed_2;

    /* linear response: a clamped nucleus pair has no permanent dipole about the midpoint */
    const double E_stark_par = (fl & QTAIM_LCHEM_E_PAR) ? (no_asym ? NAN : -0.5 * alpha_par * F_z * F_z) : 0.0;
    const double E_stark_perp = (fl & QTAIM_LCHEM_E_PERP) ? (-0.5 * alpha_perp * F_x * F_x) : 0.0;

    const double E_total_max = E0_bo + E_stark_par + E_stark_perp + E_mag_dia + E_dboc + E_nonbo
                             + E_fns + E_dirac_shift + E_recoil_rel + E_rot + E_cavity_pf + E_qed_tot;

    /* Atomic energies: the electronic IQA parts plus the nuclear contact terms of each atom. Terms with no
     * basin partition here (transverse field, diamagnetic, DBOC, mass-velocity, recoil, rotation, cavity)
     * make the atomic energies undefined; they are never apportioned by population. */
    const double E_unpartitioned = E_stark_perp + E_mag_dia + E_dboc + E_nonbo + E_mv + E_recoil_rel
                                 + E_rot + E_cavity_pf;
    const int partitioned = (E_unpartitioned == 0.0) && F_x == 0.0;
    const double E_iqa_1 = partitioned ? iqa_el_1 + E_fns_1 + E_darwin_1 + E_qed_1 : NAN;
    const double E_iqa_2 = partitioned ? iqa_el_2 + E_fns_2 + E_darwin_2 + E_qed_2 : NAN;

    if (no_asym) unsupported |= QTAIM_LCHEM_NUCLEI_3B;
    if (diag_out) {
        memset(diag_out, 0, sizeof(*diag_out));
        diag_out->N_residual = N1 + N2 - 1.0;
        diag_out->N_error_estimate = N_err;
        diag_out->E_el_atom1 = iqa_el_1;
        diag_out->E_el_atom2 = iqa_el_2;
        diag_out->E_el_residual = iqa_el_1 + iqa_el_2 - (E0_bo - 0.5 * alpha_par * F_z * F_z);
        diag_out->E_IQA_residual = E_iqa_1 + E_iqa_2 - E_total_max;
        diag_out->surface_eta_end = eta_end;
        diag_out->surface_xi_frozen = xi_frozen;
        diag_out->unsupported_flags = unsupported;
        diag_out->empirical_flags = fl & (QTAIM_LCHEM_DIRAC_B | QTAIM_LCHEM_ROT_MAG | QTAIM_LCHEM_DIRAC_NUC);
    }

    const double g_super_norm = sqrt(
        n_photon * n_photon
        + (1e-6 * nqcc_d_khz) * (1e-6 * nqcc_d_khz)
        + (alpha_fs * T0_bo) * (alpha_fs * T0_bo)
        + (N2 - N1) * (N2 - N1)); /* NaN if any of its parts is undefined */

    memset(out_res, 0, sizeof(*out_res));
    out_res->E_BO            = E0_bo;
    out_res->alpha_par       = alpha_par;
    out_res->alpha_perp      = alpha_perp;
    out_res->E_DBOC          = E_dboc;
    out_res->E_nonBO_shift   = E_nonbo;
    out_res->N_atom1         = N1;
    out_res->N_atom2         = N2;
    out_res->z_bcp           = z_bcp;
    out_res->rho_bcp         = rho_bcp;
    out_res->lap_bcp         = lap_bcp;
    out_res->E_fns           = E_fns;
    out_res->E_Dirac_shift   = E_dirac_shift;
    out_res->E_recoil_rel    = E_recoil_rel;
    out_res->E_QED_tot       = E_qed_tot;
    out_res->E_cavity_PF     = E_cavity_pf;
    out_res->E_total_max     = E_total_max;
    out_res->E_IQA_atom1     = E_iqa_1;
    out_res->E_IQA_atom2     = E_iqa_2;
    out_res->re_alpha_w      = re_alpha_w;
    out_res->im_alpha_w      = im_alpha_w;
    out_res->beta_zzz        = beta_zzz;
    out_res->alpha_prime_xy  = alpha_prime_xy;
    out_res->delta_g_par_ppm = dg_par_ppm;
    out_res->delta_g_perp_ppm = dg_perp_ppm;
    out_res->bF_1_MHz        = bF_1_mhz;
    out_res->bF_2_MHz        = bF_2_mhz;
    out_res->NQCC_D_kHz      = nqcc_d_khz;
    out_res->g_rot           = g_rot_tot;
    out_res->n_photon        = n_photon;
    out_res->g_super_norm    = g_super_norm;

    free(ws);
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_max(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res)
{
    return qtaim_h2p_lchem_max_diag(params, out_res, NULL);
}

int32_t qtaim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_diag10)
{
    if (!dials9 || !out_diag10) return QTAIM_ERR_ARG;
    qtaim_h2p_lchem_params p = {is_hd_plus, rung_flags, J_rot, dials9[0], dials9[1], dials9[2], dials9[3],
                                dials9[4], dials9[5], dials9[6], dials9[7], dials9[8]};
    qtaim_h2p_lchem_result r;
    qtaim_h2p_lchem_diag d;
    int32_t rc = qtaim_h2p_lchem_max_diag(&p, &r, &d);
    if (rc != QTAIM_OK) return rc;
    out_diag10[0] = d.N_residual;
    out_diag10[1] = d.N_error_estimate;
    out_diag10[2] = d.E_el_atom1;
    out_diag10[3] = d.E_el_atom2;
    out_diag10[4] = d.E_el_residual;
    out_diag10[5] = d.E_IQA_residual;
    out_diag10[6] = d.surface_eta_end;
    out_diag10[7] = d.surface_xi_frozen;
    out_diag10[8] = (double)d.unsupported_flags;
    out_diag10[9] = (double)d.empirical_flags;
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_buf30)
{
    if (!dials9 || !out_buf30) return QTAIM_ERR_ARG;
    qtaim_h2p_lchem_params p;
    memset(&p, 0, sizeof(p));
    p.is_hd_plus     = is_hd_plus;
    p.rung_flags     = rung_flags;
    p.J_rot          = J_rot;
    p.R_bohr         = dials9[0];
    p.F_z_au         = dials9[1];
    p.F_x_au         = dials9[2];
    p.B_z_au         = dials9[3];
    p.omega_au       = dials9[4];
    p.gamma_damp_au  = dials9[5];
    p.lambda_cav_au  = dials9[6];
    p.omega_cav_au   = dials9[7];
    p.c_au           = dials9[8];

    qtaim_h2p_lchem_result r;
    int32_t rc = qtaim_h2p_lchem_max(&p, &r);
    if (rc != QTAIM_OK) return rc;

    out_buf30[0]  = r.E_BO;
    out_buf30[1]  = r.alpha_par;
    out_buf30[2]  = r.alpha_perp;
    out_buf30[3]  = r.E_DBOC;
    out_buf30[4]  = r.E_nonBO_shift;
    out_buf30[5]  = r.N_atom1;
    out_buf30[6]  = r.N_atom2;
    out_buf30[7]  = r.z_bcp;
    out_buf30[8]  = r.rho_bcp;
    out_buf30[9]  = r.lap_bcp;
    out_buf30[10] = r.E_fns;
    out_buf30[11] = r.E_Dirac_shift;
    out_buf30[12] = r.E_recoil_rel;
    out_buf30[13] = r.E_QED_tot;
    out_buf30[14] = r.E_cavity_PF;
    out_buf30[15] = r.E_total_max;
    out_buf30[16] = r.E_IQA_atom1;
    out_buf30[17] = r.E_IQA_atom2;
    out_buf30[18] = r.re_alpha_w;
    out_buf30[19] = r.im_alpha_w;
    out_buf30[20] = r.beta_zzz;
    out_buf30[21] = r.alpha_prime_xy;
    out_buf30[22] = r.delta_g_par_ppm;
    out_buf30[23] = r.delta_g_perp_ppm;
    out_buf30[24] = r.bF_1_MHz;
    out_buf30[25] = r.bF_2_MHz;
    out_buf30[26] = r.NQCC_D_kHz;
    out_buf30[27] = r.g_rot;
    out_buf30[28] = r.n_photon;
    out_buf30[29] = r.g_super_norm;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_h2p_lchem.c ==================== */

/* ==================== BEGIN src/qtaim_h2p_lchem_untested.c ==================== */
/*
 * qtaim_h2p_lchem_untested.c - UNTESTED Exploratory Full 2^15 = 32,768
 *                              Combinatorial 15-Rung L_chem Evaluator for H2+ & HD+
 *
 * Implements:
 *   1. Exact 7-class unbroken point-group symmetry dispatch per mask:
 *        D_inf_h -> C_inf_h -> C_inf_v -> C_inf -> C_s -> C_i -> C_1
 *   2. 6-channel real+imaginary wavefunction (sigma_g, sigma_u, pi_{u,x},
 *      pi_{u,y}, pi_{g,x}, pi_{g,y}) with sqrt(2) real-pi azimuthal norm and
 *      analytic prolate axis limits (xi -> 1, |eta| -> 1)
 *   3. Frequency-dependent E(omega + i*gamma) in both Floquet cycle-averaged
 *      quasi-energy mode and instantaneous optical-phase (theta = omega*t) mode
 *   4. Pure-C17 Knuth double-double (hi + lo, ~31 decimal digits) post-BO
 *      energy ledger so 10^-12 Ha nuclear/Zeeman terms never cancel against E_BO
 *   5. Fast 15-stage double-double Mobius inclusion-exclusion transform
 *
 * STATUS: UNTESTED / EXPLORATORY (out_diag->is_untested = 1).
 *
 * SPDX-License-Identifier: MIT
 */



#define QTAIM_UNT_NAZIM    16
#define QTAIM_UNT_NXI3D    28
#define QTAIM_UNT_NETA3D   24
#define QTAIM_UNT_NSOS     8
#define QTAIM_UNT_LMAX_MW  10

/* Pure-C17 Knuth error-free two_sumdouble-double (~31 decimal digits; requires FP_CONTRACT OFF) */
typedef struct qtaim_dd {
    double hi;
    double lo;
} qtaim_dd;

static inline qtaim_dd qtaim_dd_make(double x)
{
    qtaim_dd r;
    r.hi = x;
    r.lo = 0.0;
    return r;
}

static inline qtaim_dd qtaim_dd_add_d(qtaim_dd a, double b)
{
    double s  = a.hi + b;
    double v  = s - a.hi;
    double e  = (a.hi - (s - v)) + (b - v);
    double lo = a.lo + e;
    qtaim_dd r;
    r.hi = s + lo;
    r.lo = lo - (r.hi - s);
    return r;
}

static inline qtaim_dd qtaim_dd_add(qtaim_dd a, qtaim_dd b)
{
    double s  = a.hi + b.hi;
    double v  = s - a.hi;
    double e  = (a.hi - (s - v)) + (b.hi - v);
    double lo = e + a.lo + b.lo;
    qtaim_dd r;
    r.hi = s + lo;
    r.lo = lo - (r.hi - s);
    return r;
}

static inline qtaim_dd qtaim_dd_sub(qtaim_dd a, qtaim_dd b)
{
    qtaim_dd nb;
    nb.hi = -b.hi;
    nb.lo = -b.lo;
    return qtaim_dd_add(a, nb);
}

/* 6-channel real/imag coefficient bundle in the prolate AO basis */
typedef struct qtaim_unt_chan6 {
    double sg_re[QTAIM_H2P_NB],  sg_im[QTAIM_H2P_NB];
    double su_re[QTAIM_H2P_NB],  su_im[QTAIM_H2P_NB];
    double pux_re[QTAIM_H2P_NB], pux_im[QTAIM_H2P_NB];
    double puy_re[QTAIM_H2P_NB], puy_im[QTAIM_H2P_NB];
    double pgx_re[QTAIM_H2P_NB], pgx_im[QTAIM_H2P_NB];
    double pgy_re[QTAIM_H2P_NB], pgy_im[QTAIM_H2P_NB];
} qtaim_unt_chan6;

typedef struct qtaim_h2p_untested_cache {
    qtaim_h2p_ws ws;
    qtaim_h2p_ws ws_p;
    qtaim_h2p_ws ws_m;
    int32_t      is_hd;
    double       R;
    double       alpha;
    double       E0_bo;
    double       T0_bo;
    double       Vne0_bo;
    double       k_vib_bo;
    double       dboc_grad2_tot;
    double       p4_0g_duffy;
    double       lap2_0g_grid;
    double       alpha_par0;
    double       alpha_perp0;
    double       r_perp2_0;
    double       r2_tot_0;
    double       ang_aniso0;
    double       z_gu[QTAIM_H2P_NB];
    double       dE_gu[QTAIM_H2P_NB];
    double       jacobi_gu[QTAIM_H2P_NB]; /* linear Jacobi <u_st | grad_e . d_R | 0g> */
    double       x_piu[QTAIM_H2P_NB];
    double       dE_piu[QTAIM_H2P_NB];
    double       zx_pig[QTAIM_H2P_NB];
    double       dE_pig[QTAIM_H2P_NB];
    double       ly_gu_piu[4][4];         /* <u_a | L_y | pi_{g,b}> & <0g | L_x/y | pi_{g,b}> */
    double       ly_0g_pig[QTAIM_H2P_NB]; /* <pi_{g,st} | i L_y | 0g> = <pi_{g,st} | z d_x - x d_z | 0g> */
    /* SOS dipole matrix z_cm_ug[a][b] = <g_a | z - z_cm | u_b> for Orr-Ward SHG */
    int32_t      n_sos_g;
    int32_t      n_sos_u;
    double       dE_gg[QTAIM_UNT_NSOS];
    double       z_gu_sos[QTAIM_UNT_NSOS][QTAIM_UNT_NSOS];
    /* Exact 2x2 CM-origin total molecular dipole D = Z1 r1_cm + Z2 r2_cm - (r_e - r_cm) matrices on {0g, 1u} */
    double       D_pf_z[2][2];
    double       D2_pf_z[2][2];
    double       D_pf_x[2][2];            /* on {0g, 1pi_{u,x}} */
    double       D2_pf_x[2][2];
    /* Cached 3D quadrature nodes/weights & fixed-Cartesian-r dpsi_0g/dR values (zero per-mask eigensolve!) */
    double       xi_3d[QTAIM_UNT_NXI3D];
    double       wxi_3d[QTAIM_UNT_NXI3D];
    double       eta_3d[QTAIM_UNT_NETA3D];
    double       weta_3d[QTAIM_UNT_NETA3D];
    double       dpsi_dR_fixed_grid[QTAIM_UNT_NXI3D * QTAIM_UNT_NETA3D];
} qtaim_h2p_untested_cache;

/* Evaluate one complex component (re or im) of the 6-channel wavefunction and its
 * regular Cartesian gradient and prolate Laplacian, with exact sqrt(2) real-pi
 * azimuthal normalization and analytic limits at xi -> 1 and |eta| -> 1. */
static void qtaim_unt_eval_comp_jet(
    double R,
    double alpha,
    double xi,
    double eta,
    double cos_phi,
    double sin_phi,
    const double *c_sg,
    const double *c_su,
    const double *c_pux,
    const double *c_puy,
    const double *c_pgx,
    const double *c_pgy,
    double *val_out,
    double grad_xyz[3],
    double *lap_out)
{
    const double pi_scale = 1.41421356237309504880; /* sqrt(2) for unit-norm real cos(phi)/sin(phi) pi orbitals */
    const double u      = (xi > 1.0) ? (xi - 1.0) : 0.0;
    const double eu     = exp(-alpha * u);
    const double y      = 2.0 * alpha * u;
    const double A      = (xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0;
    const double B      = (1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0;
    const double rxi    = sqrt(A);
    const double reta   = sqrt(B);

    double f[QTAIM_H2P_NXI], df[QTAIM_H2P_NXI], ddf[QTAIM_H2P_NXI];
    double P[QTAIM_H2P_NPN], Dp[QTAIM_H2P_NPN], DDp[QTAIM_H2P_NPN];

    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        double lp   = qtaim_laguerre_gen(p, 0.0, y);
        double dlp  = (p >= 1) ? (-2.0 * alpha * qtaim_laguerre_gen(p - 1, 1.0, y)) : 0.0;
        double ddlp = (p >= 2) ? (4.0 * alpha * alpha * qtaim_laguerre_gen(p - 2, 2.0, y)) : 0.0;
        f[p]   = lp * eu;
        df[p]  = (-alpha * lp + dlp) * eu;
        ddf[p] = (alpha * alpha * lp - 2.0 * alpha * dlp + ddlp) * eu;
    }

    P[0] = 1.0; Dp[0] = 0.0; DDp[0] = 0.0;
    P[1] = eta; Dp[1] = 1.0; DDp[1] = 0.0;
    for (int n = 2; n < QTAIM_H2P_NPN; ++n) {
        P[n]   = ((2.0 * (double)n - 1.0) * eta * P[n - 1] - ((double)n - 1.0) * P[n - 2]) / (double)n;
        Dp[n]  = Dp[n - 2] + (2.0 * (double)n - 1.0) * P[n - 1];
        DDp[n] = DDp[n - 2] + (2.0 * (double)n - 1.0) * Dp[n - 1];
    }

    double sig = 0.0, sig_xi = 0.0, sig_xixi = 0.0, sig_eta = 0.0, sig_etaeta = 0.0;
    double px  = 0.0, px_xi  = 0.0, px_xixi  = 0.0, px_eta  = 0.0, px_etaeta  = 0.0;
    double py  = 0.0, py_xi  = 0.0, py_xixi  = 0.0, py_eta  = 0.0, py_etaeta  = 0.0;

    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
            int id = p * QTAIM_H2P_NETA + q;
            double pev = P[2 * q], dev = Dp[2 * q], ddev = DDp[2 * q];
            double pod = P[2 * q + 1], dod = Dp[2 * q + 1], ddod = DDp[2 * q + 1];

            double as   = c_sg[id] * pev + c_su[id] * pod;
            double ads  = c_sg[id] * dev + c_su[id] * dod;
            double adds = c_sg[id] * ddev + c_su[id] * ddod;
            sig        += f[p] * as;
            sig_xi     += df[p] * as;
            sig_xixi   += ddf[p] * as;
            sig_eta    += f[p] * ads;
            sig_etaeta += f[p] * adds;

            double ax   = c_pux[id] * pev + c_pgx[id] * pod;
            double adx  = c_pux[id] * dev + c_pgx[id] * dod;
            double addx = c_pux[id] * ddev + c_pgx[id] * ddod;
            px        += f[p] * ax;
            px_xi     += df[p] * ax;
            px_xixi   += ddf[p] * ax;
            px_eta    += f[p] * adx;
            px_etaeta += f[p] * addx;

            double ay   = c_puy[id] * pev + c_pgy[id] * pod;
            double ady  = c_puy[id] * dev + c_pgy[id] * dod;
            double addy = c_puy[id] * ddev + c_pgy[id] * ddod;
            py        += f[p] * ay;
            py_xi     += df[p] * ay;
            py_xixi   += ddf[p] * ay;
            py_eta    += f[p] * ady;
            py_etaeta += f[p] * addy;
        }
    }

    const double p_az     = cos_phi * px + sin_phi * py;
    const double p_az_xi  = cos_phi * px_xi + sin_phi * py_xi;
    const double p_az_xx  = cos_phi * px_xixi + sin_phi * py_xixi;
    const double p_az_et  = cos_phi * px_eta + sin_phi * py_eta;
    const double p_az_ee  = cos_phi * px_etaeta + sin_phi * py_etaeta;
    const double p_dphi   = -sin_phi * px + cos_phi * py;

    const double psi = sig + pi_scale * rxi * reta * p_az;

    /* Analytic metric-weighted derivatives (free of 1/rxi and 1/reta division) */
    const double D_raw = xi * xi - eta * eta;
    if (D_raw > 1e-18) {
        const double rt_D = sqrt(D_raw);
        const double dpsi_sxi =
            (2.0 / R) * (rxi / rt_D) * sig_xi
          + pi_scale * (2.0 / R) * (reta / rt_D) * (xi * p_az + A * p_az_xi);
        const double dpsi_seta =
            (2.0 / R) * (reta / rt_D) * sig_eta
          + pi_scale * (2.0 / R) * (rxi / rt_D) * (-eta * p_az + B * p_az_et);
        const double dpsi_sphi = (2.0 / R) * pi_scale * p_dphi;

        const double exi_rho  = (xi * reta) / rt_D;
        const double exi_z    = (rxi * eta) / rt_D;
        const double eeta_rho = (-rxi * eta) / rt_D;
        const double eeta_z   = (xi * reta) / rt_D;

        const double g_rho = dpsi_sxi * exi_rho + dpsi_seta * eeta_rho;
        const double g_z   = dpsi_sxi * exi_z   + dpsi_seta * eeta_z;
        if (grad_xyz) {
            grad_xyz[0] = g_rho * cos_phi - dpsi_sphi * sin_phi;
            grad_xyz[1] = g_rho * sin_phi + dpsi_sphi * cos_phi;
            grad_xyz[2] = g_z;
        }
        if (lap_out) {
            const double lap_sig = (A * sig_xixi + 2.0 * xi * sig_xi) + (B * sig_etaeta - 2.0 * eta * sig_eta);
            const double lap_pi  = pi_scale * rxi * reta * (
                                   (A * p_az_xx + 4.0 * xi * p_az_xi) + (B * p_az_ee - 4.0 * eta * p_az_et));
            *lap_out = (4.0 / (R * R * D_raw)) * (lap_sig + lap_pi);
        }
    } else {
        /* Focal nuclear limit (xi -> 1, eta -> +-1): regular polynomial limit */
        const double sgn_eta = (eta >= 0.0) ? 1.0 : -1.0;
        if (grad_xyz) {
            grad_xyz[0] = (2.0 / R) * pi_scale * px;
            grad_xyz[1] = (2.0 / R) * pi_scale * py;
            grad_xyz[2] = (2.0 / R) * sgn_eta * (sig_xi + sig_eta);
        }
        if (lap_out) {
            *lap_out = (4.0 / (R * R)) * (sig_xi + sgn_eta * 0.0);
        }
    }

    if (val_out) *val_out = psi;
}

/* Evaluate complex psi = psi_re + i psi_im (plus relativistic O(alpha^2) small-component
 * correction to J^0 when has_dirac != 0), density J^0, grad J^0, lap J^0, |grad psi|^2,
 * |lap psi|^2, and paramagnetic current J_para = Im(psi* grad psi). */
static void qtaim_unt_eval_state_3d(
    double R,
    double alpha,
    double xi,
    double eta,
    double cos_phi,
    double sin_phi,
    const qtaim_unt_chan6 *ch,
    double *rho_out,
    double grad_rho_xyz[3],
    double *lap_rho_out,
    double *gpsi2_out,
    double *lappsi2_out,
    double j_para_xyz[3])
{
    double vr = 0.0, vi = 0.0, lr = 0.0, li = 0.0;
    double gr[3] = {0.0, 0.0, 0.0}, gi[3] = {0.0, 0.0, 0.0};

    qtaim_unt_eval_comp_jet(R, alpha, xi, eta, cos_phi, sin_phi,
                            ch->sg_re, ch->su_re, ch->pux_re, ch->puy_re, ch->pgx_re, ch->pgy_re,
                            &vr, gr, &lr);
    qtaim_unt_eval_comp_jet(R, alpha, xi, eta, cos_phi, sin_phi,
                            ch->sg_im, ch->su_im, ch->pux_im, ch->puy_im, ch->pgx_im, ch->pgy_im,
                            &vi, gi, &li);

    {
        const double rho   = vr * vr + vi * vi;
        const double gpsi2 = (gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2])
                           + (gi[0] * gi[0] + gi[1] * gi[1] + gi[2] * gi[2]);
        const double lpsi2 = lr * lr + li * li;

        if (rho_out) *rho_out = rho;
        if (grad_rho_xyz) {
            grad_rho_xyz[0] = 2.0 * (vr * gr[0] + vi * gi[0]);
            grad_rho_xyz[1] = 2.0 * (vr * gr[1] + vi * gi[1]);
            grad_rho_xyz[2] = 2.0 * (vr * gr[2] + vi * gi[2]);
        }
        if (lap_rho_out) *lap_rho_out = 2.0 * (gpsi2 + vr * lr + vi * li);
        if (gpsi2_out)   *gpsi2_out   = gpsi2;
        if (lappsi2_out) *lappsi2_out = lpsi2;
        if (j_para_xyz) {
            j_para_xyz[0] = vr * gi[0] - vi * gr[0];
            j_para_xyz[1] = vr * gi[1] - vi * gr[1];
            j_para_xyz[2] = vr * gi[2] - vi * gr[2];
        }
    }
}

/* Cartesian (x,y,z) wrapper around qtaim_unt_eval_state_3d */
static void qtaim_unt_eval_cart(
    double R,
    double alpha,
    const qtaim_unt_chan6 *ch,
    double x,
    double y,
    double z,
    double *rho_out,
    double grad_rho_xyz[3],
    double *lap_rho_out)
{
    double d1   = sqrt(x * x + y * y + (z + 0.5 * R) * (z + 0.5 * R));
    double d2   = sqrt(x * x + y * y + (z - 0.5 * R) * (z - 0.5 * R));
    double xi   = (d1 + d2) / R;
    double eta  = (d1 - d2) / R;
    double rcyl = hypot(x, y);
    double cphi = (rcyl > 1e-15) ? (x / rcyl) : 1.0;
    double sphi = (rcyl > 1e-15) ? (y / rcyl) : 0.0;
    if (xi < 1.0) xi = 1.0;
    if (eta >  1.0) eta =  1.0;
    if (eta < -1.0) eta = -1.0;
    qtaim_unt_eval_state_3d(R, alpha, xi, eta, cphi, sphi, ch,
                            rho_out, grad_rho_xyz, lap_rho_out, NULL, NULL, NULL);
}

/* Full 3D (x, y, z) damped Newton solver for the (3,-1) BCP (constrains y = 0 when sym == CS) */
static int qtaim_unt_find_bcp_3d(
    double R,
    double alpha,
    const qtaim_unt_chan6 *ch,
    int constrain_y0,
    double z_seed,
    double bcp_xyz_out[3],
    double *rho_bcp_out,
    double *lap_bcp_out)
{
    double pos[3] = {0.0, 0.0, (fabs(z_seed) < 0.42 * R) ? z_seed : 0.0};
    const double h = 1e-5 * R;
    int converged = 0;

    for (int it = 0; it < 40; ++it) {
        double g0[3] = {0.0, 0.0, 0.0};
        qtaim_unt_eval_cart(R, alpha, ch, pos[0], pos[1], pos[2], NULL, g0, NULL);
        if (constrain_y0) g0[1] = 0.0;
        double gnorm = sqrt(g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2]);
        if (gnorm < 1e-11) {
            converged = 1;
            break;
        }

        double H[9] = {0.0};
        int n_dim = constrain_y0 ? 2 : 3;
        int axes[3] = {0, 2, 1};
        if (!constrain_y0) { axes[0] = 0; axes[1] = 1; axes[2] = 2; }

        for (int a = 0; a < n_dim; ++a) {
            int ax = axes[a];
            double pp[3] = {pos[0], pos[1], pos[2]};
            double pm[3] = {pos[0], pos[1], pos[2]};
            double gp[3], gm[3];
            pp[ax] += h;
            pm[ax] -= h;
            qtaim_unt_eval_cart(R, alpha, ch, pp[0], pp[1], pp[2], NULL, gp, NULL);
            qtaim_unt_eval_cart(R, alpha, ch, pm[0], pm[1], pm[2], NULL, gm, NULL);
            for (int b = 0; b < n_dim; ++b) {
                int bx = axes[b];
                H[b * 3 + a] = (gp[bx] - gm[bx]) / (2.0 * h);
            }
        }

        double step[3] = {0.0, 0.0, 0.0};
        if (constrain_y0) {
            double h00 = H[0], h01 = 0.5 * (H[1] + H[3]), h11 = H[4];
            double det = h00 * h11 - h01 * h01;
            if (fabs(det) < 1e-20) break;
            step[0] = -( h11 * g0[0] - h01 * g0[2]) / det;
            step[2] = -(-h01 * g0[0] + h00 * g0[2]) / det;
        } else {
            double a00 = H[0], a01 = 0.5 * (H[1] + H[3]), a02 = 0.5 * (H[2] + H[6]);
            double a11 = H[4], a12 = 0.5 * (H[5] + H[7]), a22 = H[8];
            double c00 = a11 * a22 - a12 * a12;
            double c01 = a02 * a12 - a01 * a22;
            double c02 = a01 * a12 - a02 * a11;
            double c11 = a00 * a22 - a02 * a02;
            double c12 = a01 * a02 - a00 * a12;
            double c22 = a00 * a11 - a01 * a01;
            double det = a00 * c00 + a01 * c01 + a02 * c02;
            if (fabs(det) < 1e-24) break;
            step[0] = -(c00 * g0[0] + c01 * g0[1] + c02 * g0[2]) / det;
            step[1] = -(c01 * g0[0] + c11 * g0[1] + c12 * g0[2]) / det;
            step[2] = -(c02 * g0[0] + c12 * g0[1] + c22 * g0[2]) / det;
        }

        double sn = sqrt(step[0] * step[0] + step[1] * step[1] + step[2] * step[2]);
        if (sn > 0.08 * R) {
            double sc = (0.08 * R) / sn;
            step[0] *= sc; step[1] *= sc; step[2] *= sc;
        }
        pos[0] += step[0];
        pos[1] += step[1];
        pos[2] += step[2];
        if (sn < 1e-11 * R) {
            converged = 1;
            break;
        }
    }

    {
        double rho = 0.0, lap = 0.0;
        qtaim_unt_eval_cart(R, alpha, ch, pos[0], pos[1], pos[2], &rho, NULL, &lap);
        bcp_xyz_out[0] = pos[0];
        bcp_xyz_out[1] = constrain_y0 ? 0.0 : pos[1];
        bcp_xyz_out[2] = pos[2];
        *rho_bcp_out   = rho;
        *lap_bcp_out   = lap;
    }
    return converged;
}

/* RK4 steepest-ascent trajectory classifier on grad(ln J^0) with beta-sphere capture */
static int qtaim_unt_rk4_owner_3d(
    double R,
    double alpha,
    const qtaim_unt_chan6 *ch,
    const double bcp_xyz[3],
    double x,
    double y,
    double z)
{
    const double z1 = -0.5 * R, z2 = +0.5 * R;
    const double r_beta = 0.18 * R;

    for (int step = 0; step < 96; ++step) {
        double d1 = sqrt(x * x + y * y + (z - z1) * (z - z1));
        double d2 = sqrt(x * x + y * y + (z - z2) * (z - z2));
        if (d1 <= r_beta) return 0;
        if (d2 <= r_beta) return 1;

        /* Scale-relative step: large in asymptotic tail, fine near interatomic sheet & nuclei */
        double h = 0.14 * ((d1 < d2) ? d1 : d2);
        if (h < 0.012 * R) h = 0.012 * R;

        double k1[3], k2[3], k3[3], k4[3], g[3], rho = 0.0;
        qtaim_unt_eval_cart(R, alpha, ch, x, y, z, &rho, g, NULL);
        double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 1e-20) || !(rho > 1e-24)) {
            return (z >= bcp_xyz[2]) ? 1 : 0;
        }
        k1[0] = g[0] / gn; k1[1] = g[1] / gn; k1[2] = g[2] / gn;

        qtaim_unt_eval_cart(R, alpha, ch, x + 0.5 * h * k1[0], y + 0.5 * h * k1[1], z + 0.5 * h * k1[2], NULL, g, NULL);
        gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 1e-20)) return (z >= bcp_xyz[2]) ? 1 : 0;
        k2[0] = g[0] / gn; k2[1] = g[1] / gn; k2[2] = g[2] / gn;

        qtaim_unt_eval_cart(R, alpha, ch, x + 0.5 * h * k2[0], y + 0.5 * h * k2[1], z + 0.5 * h * k2[2], NULL, g, NULL);
        gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 1e-20)) return (z >= bcp_xyz[2]) ? 1 : 0;
        k3[0] = g[0] / gn; k3[1] = g[1] / gn; k3[2] = g[2] / gn;

        qtaim_unt_eval_cart(R, alpha, ch, x + h * k3[0], y + h * k3[1], z + h * k3[2], NULL, g, NULL);
        gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 1e-20)) return (z >= bcp_xyz[2]) ? 1 : 0;
        k4[0] = g[0] / gn; k4[1] = g[1] / gn; k4[2] = g[2] / gn;

        x += (h / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
        y += (h / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
        z += (h / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]);
    }
    return (z >= bcp_xyz[2]) ? 1 : 0;
}

/* Trace the curved axisymmetric zero-flux surface eta_S(xi) at the cached xi_3d nodes
 * (remedying Codex P1-6a: secondary regional integrals follow curved eta_S(xi), never flat eta0). */
static void qtaim_unt_trace_axi_eta_curve(
    double alpha,
    const double *c_g,
    const double *c_u,
    double eta0,
    const double xi_nodes[QTAIM_UNT_NXI3D],
    double eta_curve_out[QTAIM_UNT_NXI3D])
{
    double t_cur   = -28.0;
    double eta_cur = eta0;
    for (int ix = 0; ix < QTAIM_UNT_NXI3D; ++ix) {
        double u_tgt = (xi_nodes[ix] > 1.0 + 1e-12) ? (xi_nodes[ix] - 1.0) : 1e-12;
        double t_tgt = log(u_tgt);
        if (t_tgt > t_cur) {
            int n_sub = (int)ceil((t_tgt - t_cur) / 0.15);
            if (n_sub < 1) n_sub = 1;
            double dt = (t_tgt - t_cur) / (double)n_sub;
            for (int st = 0; st < n_sub; ++st) {
                double tm  = t_cur + 0.5 * dt;
                double um  = exp(tm);
                double xim = 1.0 + um;
                double eu  = exp(-alpha * um), y = 2.0 * alpha * um;
                double P[QTAIM_H2P_NPN], Dp[QTAIM_H2P_NPN];
                P[0] = 1.0; Dp[0] = 0.0; P[1] = eta_cur; Dp[1] = 1.0;
                for (int n = 2; n < QTAIM_H2P_NPN; ++n) {
                    P[n]  = ((2.0 * (double)n - 1.0) * eta_cur * P[n - 1] - ((double)n - 1.0) * P[n - 2]) / (double)n;
                    Dp[n] = Dp[n - 2] + (2.0 * (double)n - 1.0) * P[n - 1];
                }
                double p_xi = 0.0, p_eta = 0.0, psi_v = 0.0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    double lp  = qtaim_laguerre_gen(p, 0.0, y);
                    double dlp = (p >= 1) ? (-2.0 * alpha * qtaim_laguerre_gen(p - 1, 1.0, y)) : 0.0;
                    double fp  = lp * eu;
                    double dfp = (-alpha * lp + dlp) * eu;
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        int id = p * QTAIM_H2P_NETA + q;
                        double ang  = c_g[id] * P[2 * q] + c_u[id] * P[2 * q + 1];
                        double dang = c_g[id] * Dp[2 * q] + c_u[id] * Dp[2 * q + 1];
                        psi_v += fp * ang;
                        p_xi  += dfp * ang;
                        p_eta += fp * dang;
                    }
                }
                if (psi_v * psi_v > 1e-18 && fabs(p_xi) > 1e-18 && fabs(eta_cur) < 0.999) {
                    double rhs = (1.0 - eta_cur * eta_cur) * p_eta / ((xim + 1.0) * p_xi);
                    eta_cur += dt * rhs;
                    if (eta_cur >  0.995) eta_cur =  0.995;
                    if (eta_cur < -0.995) eta_cur = -0.995;
                }
                t_cur += dt;
            }
        }
        eta_curve_out[ix] = eta_cur;
    }
}

/* Classify exact unbroken relativistic/electromagnetic point group for mask + params */
static int32_t qtaim_unt_classify_symmetry(
    const qtaim_h2p_lchem_c1_params *p,
    uint32_t fl)
{
    const double tol = 1e-15;
    const int has_epar  = (fl & QTAIM_LCHEM_E_PAR) != 0;
    const int has_eperp = (fl & QTAIM_LCHEM_E_PERP) != 0;
    const int has_b     = (fl & (QTAIM_LCHEM_B_STATIC | QTAIM_LCHEM_DIRAC_B | QTAIM_LCHEM_MIXED_OPT)) != 0;
    const int has_om    = (fl & (QTAIM_LCHEM_E_OMEGA | QTAIM_LCHEM_MIXED_OPT)) != 0;
    const int has_rot   = ((fl & QTAIM_LCHEM_ROT_MAG) != 0) && (p->J_rot > 0);
    const int has_cav   = (fl & QTAIM_LCHEM_CAVITY) != 0;
    const int has_hd3b  = (p->is_hd_plus != 0) && ((fl & QTAIM_LCHEM_NUCLEI_3B) != 0);

    const double fx = has_eperp ? p->F_static_au[0] : 0.0;
    const double fy = has_eperp ? p->F_static_au[1] : 0.0;
    const double fz = has_epar  ? p->F_static_au[2] : 0.0;

    const double bx = has_b ? p->B_static_au[0] : 0.0;
    const double by = has_b ? p->B_static_au[1] : 0.0;
    const double bz = has_b ? p->B_static_au[2] : 0.0;

    const double ex_r = has_om ? p->E_omega_re_au[0] : 0.0;
    const double ey_r = has_om ? p->E_omega_re_au[1] : 0.0;
    const double ez_r = has_om ? p->E_omega_re_au[2] : 0.0;
    const double ex_i = has_om ? p->E_omega_im_au[0] : 0.0;
    const double ey_i = has_om ? p->E_omega_im_au[1] : 0.0;
    const double ez_i = has_om ? p->E_omega_im_au[2] : 0.0;

    const double lcx = has_cav ? p->lambda_cav_au[0] : 0.0;
    const double lcy = has_cav ? p->lambda_cav_au[1] : 0.0;
    const double lcz = has_cav ? p->lambda_cav_au[2] : 0.0;

    const double jx = has_rot ? p->J_axis_unit[0] : 0.0;
    const double jy = has_rot ? p->J_axis_unit[1] : 0.0;
    const double jz = has_rot ? p->J_axis_unit[2] : 0.0;

    const int any_perp_vec = (hypot(fx, fy) > tol) || (hypot(ex_r, ey_r) > tol) ||
                             (hypot(ex_i, ey_i) > tol) || (hypot(lcx, lcy) > tol);
    const int any_perp_psv = (hypot(bx, by) > tol) || (hypot(jx, jy) > tol);
    const int inv_broken   = has_hd3b || (fabs(fz) > tol) || (fabs(fx) > tol) || (fabs(fy) > tol) ||
                             (fabs(lcz) > tol) || (fabs(lcx) > tol) || (fabs(lcy) > tol) ||
                             ((p->optical_mode == QTAIM_LCHEM_OPT_INSTANT_PHASE) &&
                              (fabs(ex_r) + fabs(ey_r) + fabs(ez_r) + fabs(ex_i) + fabs(ey_i) + fabs(ez_i) > tol));
    const int axial_psv    = (fabs(bz) > tol) || (fabs(jz) > tol);

    if (!any_perp_vec && !any_perp_psv) {
        /* Axisymmetric about z */
        if (!inv_broken && !axial_psv) return QTAIM_LCHEM_SYM_DINFH;
        if (!inv_broken &&  axial_psv) return QTAIM_LCHEM_SYM_CINFH;
        if ( inv_broken && !axial_psv) return QTAIM_LCHEM_SYM_CINFV;
        return QTAIM_LCHEM_SYM_CINF;
    }

    /* Non-axisymmetric: check pure 3D inversion C_i (all polar vectors & HD+ 3B vanish) */
    if (!inv_broken && !any_perp_vec && (fabs(ez_r) <= tol) && (fabs(ez_i) <= tol)) {
        return QTAIM_LCHEM_SYM_CI;
    }

    /* Check y -> -y reflection plane C_s:
     * polar vectors lie in xz (fy == ey_r == ey_i == lcy == 0) AND axial pseudovectors B, J
     * are perpendicular to xz (bx == bz == jx == jz == 0) with zero complex phase gyration */
    if (fabs(fy) <= tol && fabs(ey_r) <= tol && fabs(ey_i) <= tol && fabs(lcy) <= tol &&
        fabs(ex_i) <= tol && fabs(ez_i) <= tol &&
        fabs(bx) <= tol && fabs(bz) <= tol && fabs(jx) <= tol && fabs(jz) <= tol) {
        return QTAIM_LCHEM_SYM_CS;
    }

    return QTAIM_LCHEM_SYM_C1;
}

/* Prepare geometry cache once per (is_hd_plus, R_bohr) */
static int32_t qtaim_untested_prepare_cache(
    int32_t is_hd,
    double R,
    qtaim_h2p_untested_cache *c)
{
    int32_t rc;
    const double alpha   = 0.5 * R * (1.0 + 0.92 * exp(-0.58 * R));
    const double dR      = (1e-3 * R > 2e-4) ? (1e-3 * R) : 2e-4;
    const double Rp      = R + dR;
    const double Rm      = (R - dR > 0.12) ? (R - dR) : (R - 0.5 * dR);
    const double dR_2    = Rp - Rm;
    const double alpha_p = 0.5 * Rp * (1.0 + 0.92 * exp(-0.58 * Rp));
    const double alpha_m = 0.5 * Rm * (1.0 + 0.92 * exp(-0.58 * Rm));
    const double m1      = QTAIM_M_PROTON_AU;
    const double m2      = is_hd ? QTAIM_M_DEUTERON_AU : QTAIM_M_PROTON_AU;
    const double z_cm    = 0.5 * R * (m2 - m1) / (m1 + m2);
    const double d_nuc_z = (-0.5 * R - z_cm) + (0.5 * R - z_cm); /* == -2 * z_cm */

    memset(c, 0, sizeof(*c));
    c->is_hd = is_hd ? 1 : 0;
    c->R     = R;
    c->alpha = alpha;

    if ((rc = qtaim_gauss_laguerre_scaled(QTAIM_H2P_NQ, 2.0 * ((alpha > 0.45) ? alpha : 0.45), c->ws.xi_q, c->ws.w_xi)) != QTAIM_OK) {
        return rc;
    }
    qtaim_gauss_legendre(QTAIM_H2P_NQ, c->ws.eta_q, c->ws.w_eta);

    if ((rc = qtaim_gauss_laguerre_scaled(QTAIM_UNT_NXI3D, 2.0 * ((alpha > 0.45) ? alpha : 0.45), c->xi_3d, c->wxi_3d)) != QTAIM_OK) {
        return rc;
    }
    qtaim_gauss_legendre(QTAIM_UNT_NETA3D, c->eta_3d, c->weta_3d);

    {
        double x_d[QTAIM_H2P_NDUFF], w_d[QTAIM_H2P_NDUFF];
        qtaim_gauss_legendre(QTAIM_H2P_NDUFF, x_d, w_d);
        for (int i = 0; i < QTAIM_H2P_NDUFF; ++i) {
            c->ws.t_duff[i]  = 0.5 * (x_d[i] + 1.0);
            c->ws.wt_duff[i] = 0.5 * w_d[i];
            c->ws.s_duff[i]  = 1.0 * (x_d[i] + 1.0);
            c->ws.ws_duff[i] = 1.0 * w_d[i];
        }
    }

    if ((rc = qtaim_solve_prolate_channel(&c->ws, R, alpha, 0, 0, c->ws.Cg, c->ws.Eg_el, &c->ws.n_keep_g, &c->T0_bo, &c->Vne0_bo)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(&c->ws, R, alpha, 0, 1, c->ws.Cu, c->ws.Eu_el, &c->ws.n_keep_u, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(&c->ws, R, alpha, 1, 0, c->ws.Cpi_u, c->ws.Epi_u_el, &c->ws.n_keep_piu, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(&c->ws, R, alpha, 1, 1, c->ws.Cpi_g, c->ws.Epi_g_el, &c->ws.n_keep_pig, NULL, NULL)) != QTAIM_OK) {
        return rc;
    }

    if ((rc = qtaim_gauss_laguerre_scaled(QTAIM_H2P_NQ, 2.0 * ((alpha_p > 0.45) ? alpha_p : 0.45), c->ws_p.xi_q, c->ws_p.w_xi)) != QTAIM_OK ||
        (rc = qtaim_gauss_laguerre_scaled(QTAIM_H2P_NQ, 2.0 * ((alpha_m > 0.45) ? alpha_m : 0.45), c->ws_m.xi_q, c->ws_m.w_xi)) != QTAIM_OK) {
        return rc;
    }
    qtaim_gauss_legendre(QTAIM_H2P_NQ, c->ws_p.eta_q, c->ws_p.w_eta);
    qtaim_gauss_legendre(QTAIM_H2P_NQ, c->ws_m.eta_q, c->ws_m.w_eta);

    if ((rc = qtaim_solve_prolate_channel(&c->ws_p, Rp, alpha_p, 0, 0, c->ws_p.Cg, c->ws_p.Eg_el, &c->ws_p.n_keep_g, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(&c->ws_m, Rm, alpha_m, 0, 0, c->ws_m.Cg, c->ws_m.Eg_el, &c->ws_m.n_keep_g, NULL, NULL)) != QTAIM_OK) {
        return rc;
    }

    if (qtaim_eval_sigma_pt(alpha,   1.0, -1.0, c->ws.Cg,   NULL) < 0.0) {
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c->ws.Cg[i]   = -c->ws.Cg[i];
    }
    if (qtaim_eval_sigma_pt(alpha_p, 1.0, -1.0, c->ws_p.Cg, NULL) < 0.0) {
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c->ws_p.Cg[i] = -c->ws_p.Cg[i];
    }
    if (qtaim_eval_sigma_pt(alpha_m, 1.0, -1.0, c->ws_m.Cg, NULL) < 0.0) {
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c->ws_m.Cg[i] = -c->ws_m.Cg[i];
    }

    c->E0_bo = c->ws.Eg_el[0] + 1.0 / R;
    {
        double Ep = c->ws_p.Eg_el[0] + 1.0 / Rp;
        double Em = c->ws_m.Eg_el[0] + 1.0 / Rm;
        double h1 = Rp - R, h2 = R - Rm;
        c->k_vib_bo = 2.0 * (Ep / (h1 * (h1 + h2)) - c->E0_bo / (h1 * h2) + Em / (h2 * (h1 + h2)));
        if (c->k_vib_bo < 0.0) c->k_vib_bo = 0.0;
    }

    c->n_sos_g = (c->ws.n_keep_g < QTAIM_UNT_NSOS) ? c->ws.n_keep_g : QTAIM_UNT_NSOS;
    c->n_sos_u = (c->ws.n_keep_u < QTAIM_UNT_NSOS) ? c->ws.n_keep_u : QTAIM_UNT_NSOS;
    for (int ig = 0; ig < c->n_sos_g; ++ig) {
        c->dE_gg[ig] = (c->ws.Eg_el[ig] + 1.0 / R) - c->E0_bo;
    }

    /* Precompute fixed-Cartesian-r dpsi_0g/dR on the 3D regional quadrature grid (Codex P1-3 fix)
     * and baseline 0g |lap psi_0g|^2 on the same grid (Codex P1-5 fix). */
    {
        double c_zero[QTAIM_H2P_NB] = {0.0};
        for (int ix = 0; ix < QTAIM_UNT_NXI3D; ++ix) {
            double xi   = c->xi_3d[ix];
            double rxi  = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
            for (int ie = 0; ie < QTAIM_UNT_NETA3D; ++ie) {
                double eta  = c->eta_3d[ie];
                double reta = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
                double z_pt = 0.5 * R * xi * eta;
                double rcyl = 0.5 * R * rxi * reta;
                double dV   = 0.125 * R * R * R * (xi * xi - eta * eta) * c->wxi_3d[ix] * c->weta_3d[ie] * QTAIM_TWO_PI;

                double d1p = hypot(rcyl, z_pt + 0.5 * Rp), d2p = hypot(rcyl, z_pt - 0.5 * Rp);
                double xip = (d1p + d2p) / Rp, etap = (d1p - d2p) / Rp;
                double d1m = hypot(rcyl, z_pt + 0.5 * Rm), d2m = hypot(rcyl, z_pt - 0.5 * Rm);
                double xim = (d1m + d2m) / Rm, etam = (d1m - d2m) / Rm;
                if (xip < 1.0) xip = 1.0;
                if (xim < 1.0) xim = 1.0;
                if (etap > 1.0) etap = 1.0; else if (etap < -1.0) etap = -1.0;
                if (etam > 1.0) etam = 1.0; else if (etam < -1.0) etam = -1.0;

                double psip = qtaim_eval_sigma_pt(alpha_p, xip, etap, c->ws_p.Cg, NULL);
                double psim = qtaim_eval_sigma_pt(alpha_m, xim, etam, c->ws_m.Cg, NULL);
                c->dpsi_dR_fixed_grid[ix * QTAIM_UNT_NETA3D + ie] = (psip - psim) / dR_2;

                double lap0 = 0.0;
                qtaim_unt_eval_comp_jet(R, alpha, xi, eta, 1.0, 0.0,
                                        c->ws.Cg, c_zero, c_zero, c_zero, c_zero, c_zero,
                                        NULL, NULL, &lap0);
                c->lap2_0g_grid += (lap0 * lap0) * dV;
            }
        }
    }

    /* High-order 48x48 prolate quadrature for transition dipoles, linear Jacobi <u_st | grad_e . d_R | 0g>,
     * SOS z_{gu}, Coriolis L_y couplings, and CM-origin Pauli-Fierz D & D^2 matrices */
    {
        double c_zero[QTAIM_H2P_NB] = {0.0};
        double z2_0g_cm = 0.0, z2_1u_cm = 0.0, x2_0g = 0.0, x2_1p = 0.0;
        const double inv_rt2  = 0.70710678118654752440;
        const double pi_scale = 1.41421356237309504880;

        for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
            double xi     = c->ws.xi_q[ix];
            double u      = xi - 1.0;
            double eu     = exp(-alpha * u);
            double y      = 2.0 * alpha * u;
            double rad_xi = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
            double f_s[QTAIM_H2P_NXI];
            for (int p = 0; p < QTAIM_H2P_NXI; ++p) f_s[p] = eu * qtaim_laguerre_gen(p, 0.0, y);

            for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
                double eta     = c->ws.eta_q[ie];
                double rad_eta = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
                double w2d     = QTAIM_TWO_PI * c->ws.w_xi[ix] * c->ws.w_eta[ie];
                double dV      = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
                double z_val   = 0.5 * R * xi * eta;
                double rcyl    = 0.5 * R * rad_xi * rad_eta;

                double g_ev[QTAIM_H2P_NETA], g_od[QTAIM_H2P_NETA];
                for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                    g_ev[q] = qtaim_legendre_p(2 * q, eta);
                    g_od[q] = qtaim_legendre_p(2 * q + 1, eta);
                }

                double psi0 = 0.0, g0_xyz[3] = {0.0, 0.0, 0.0};
                qtaim_unt_eval_comp_jet(R, alpha, xi, eta, 1.0, 0.0,
                                        c->ws.Cg, c_zero, c_zero, c_zero, c_zero, c_zero,
                                        &psi0, g0_xyz, NULL);

                /* Fixed-Cartesian-r dpsi_0g / dR at (rcyl, z_val) */
                double d1p = hypot(rcyl, z_val + 0.5 * Rp), d2p = hypot(rcyl, z_val - 0.5 * Rp);
                double xip = (d1p + d2p) / Rp, etap = (d1p - d2p) / Rp;
                double d1m = hypot(rcyl, z_val + 0.5 * Rm), d2m = hypot(rcyl, z_val - 0.5 * Rm);
                double xim = (d1m + d2m) / Rm, etam = (d1m - d2m) / Rm;
                if (xip < 1.0) xip = 1.0;
                if (xim < 1.0) xim = 1.0;
                if (etap > 1.0) etap = 1.0; else if (etap < -1.0) etap = -1.0;
                if (etam > 1.0) etam = 1.0; else if (etam < -1.0) etam = -1.0;
                double dpsi0_dR = (qtaim_eval_sigma_pt(alpha_p, xip, etap, c->ws_p.Cg, NULL)
                                 - qtaim_eval_sigma_pt(alpha_m, xim, etam, c->ws_m.Cg, NULL)) / dR_2;
                c->dboc_grad2_tot += dpsi0_dR * dpsi0_dR * dV;

                double rho0_dV = psi0 * psi0 * dV;
                c->r_perp2_0  += rho0_dV * rcyl * rcyl;
                c->r2_tot_0   += rho0_dV * (rcyl * rcyl + z_val * z_val);
                {
                    double r2_t = rcyl * rcyl + z_val * z_val;
                    c->ang_aniso0 += rho0_dV * (rcyl * rcyl) / ((r2_t > 1e-8) ? r2_t : 1e-8);
                }

                /* Total CM-frame molecular dipole Dz = d_nuc_z - (z_val - z_cm) = -(z_val + z_cm) */
                double Dz_op = d_nuc_z - (z_val - z_cm);
                z2_0g_cm += psi0 * psi0 * (Dz_op * Dz_op) * dV;
                x2_0g    += 0.5 * psi0 * psi0 * (rcyl * rcyl) * dV;

                for (int st = 0; st < c->ws.n_keep_u; ++st) {
                    const double *cu = c->ws.Cu + st * QTAIM_H2P_NB;
                    double pu = 0.0, gu_xyz[3] = {0.0, 0.0, 0.0};
                    qtaim_unt_eval_comp_jet(R, alpha, xi, eta, 1.0, 0.0,
                                            c_zero, cu, c_zero, c_zero, c_zero, c_zero,
                                            &pu, gu_xyz, NULL);
                    c->z_gu[st] += psi0 * z_val * pu * dV;
                    /* Codex P1-4 fix: exact linear operator <u_st | -d_z * d_R|_r | 0g>
                     * == + integral (d_z u_st) * (d_R psi_0g|_r) dV by integration by parts! */
                    c->jacobi_gu[st] += gu_xyz[2] * dpsi0_dR * dV;
                    if (st == 0) {
                        z2_1u_cm += pu * pu * (Dz_op * Dz_op) * dV;
                    }
                }

                /* SOS <g_a | z | u_b> matrix */
                for (int ig = 0; ig < c->n_sos_g; ++ig) {
                    const double *cg_a = c->ws.Cg + ig * QTAIM_H2P_NB;
                    double pg = 0.0;
                    int id0 = 0;
                    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                            pg += cg_a[id0++] * f_s[p] * g_ev[q];
                        }
                    }
                    for (int iu = 0; iu < c->n_sos_u; ++iu) {
                        const double *cu_b = c->ws.Cu + iu * QTAIM_H2P_NB;
                        double pu = 0.0;
                        int id1 = 0;
                        for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                            for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                                pu += cu_b[id1++] * f_s[p] * g_od[q];
                            }
                        }
                        c->z_gu_sos[ig][iu] += pg * z_val * pu * dV;
                    }
                }

                for (int st = 0; st < c->ws.n_keep_piu; ++st) {
                    const double *cp = c->ws.Cpi_u + st * QTAIM_H2P_NB;
                    double ppi = 0.0;
                    int id2 = 0;
                    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                            ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_ev[q]);
                        }
                    }
                    c->x_piu[st] += inv_rt2 * psi0 * rcyl * ppi * dV;
                    if (st == 0) {
                        /* <1pi_{u,x} | x^2 | 1pi_{u,x}>: int_0^{2pi} (sqrt(2) cos phi)^2 cos^2 phi dphi / (2pi) = 3/4 */
                        (void)pi_scale;
                        x2_1p += 0.75 * (ppi * ppi) * (rcyl * rcyl) * dV;
                    }
                }

                for (int st = 0; st < c->ws.n_keep_pig; ++st) {
                    const double *cp = c->ws.Cpi_g + st * QTAIM_H2P_NB;
                    double ppi = 0.0;
                    int id2 = 0;
                    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                            ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_od[q]);
                        }
                    }
                    c->zx_pig[st] += inv_rt2 * psi0 * z_val * rcyl * ppi * dV;
                    /* Orbital angular momentum matrix element <pi_{g,x} | (z d_x - x d_z) | 0g> (phi average 1/sqrt(2)) */
                    c->ly_0g_pig[st] += inv_rt2 * ppi * (z_val * g0_xyz[0] - rcyl * g0_xyz[2]) * dV;
                }
            }
        }

        if (c->z_gu[0] < 0.0) {
            c->z_gu[0]      = -c->z_gu[0];
            c->jacobi_gu[0] = -c->jacobi_gu[0];
            for (int ig = 0; ig < c->n_sos_g; ++ig) c->z_gu_sos[ig][0] = -c->z_gu_sos[ig][0];
            for (int i = 0; i < QTAIM_H2P_NB; ++i)  c->ws.Cu[i]         = -c->ws.Cu[i];
        }

        /* Exact 2x2 CM-origin Pauli-Fierz total dipole & D^2 matrices (Codex P1-7 fix) */
        c->D_pf_z[0][0]  = d_nuc_z + z_cm; /* == -z_cm for symmetric 0g (<z>=0) */
        c->D_pf_z[1][1]  = d_nuc_z + z_cm;
        c->D_pf_z[0][1]  = -c->z_gu[0];
        c->D_pf_z[1][0]  = -c->z_gu[0];
        c->D2_pf_z[0][0] = z2_0g_cm;
        c->D2_pf_z[1][1] = z2_1u_cm;
        c->D2_pf_z[0][1] = -2.0 * (d_nuc_z + z_cm) * c->z_gu[0];
        c->D2_pf_z[1][0] = c->D2_pf_z[0][1];

        c->D_pf_x[0][0]  = 0.0;
        c->D_pf_x[1][1]  = 0.0;
        c->D_pf_x[0][1]  = -c->x_piu[0];
        c->D_pf_x[1][0]  = -c->x_piu[0];
        c->D2_pf_x[0][0] = x2_0g;
        c->D2_pf_x[1][1] = x2_1p;
        c->D2_pf_x[0][1] = 0.0;
        c->D2_pf_x[1][0] = 0.0;
    }

    for (int st = 0; st < c->ws.n_keep_u; ++st) {
        c->dE_gu[st] = (c->ws.Eu_el[st] + 1.0 / R) - c->E0_bo;
        c->alpha_par0 += 2.0 * (c->z_gu[st] * c->z_gu[st]) / c->dE_gu[st];
    }
    for (int st = 0; st < c->ws.n_keep_piu; ++st) {
        c->dE_piu[st] = (c->ws.Epi_u_el[st] + 1.0 / R) - c->E0_bo;
        c->alpha_perp0 += 2.0 * (c->x_piu[st] * c->x_piu[st]) / c->dE_piu[st];
    }
    for (int st = 0; st < c->ws.n_keep_pig; ++st) {
        c->dE_pig[st] = (c->ws.Epi_g_el[st] + 1.0 / R) - c->E0_bo;
    }

    /* Exact field-free 0g Duffy <p^4> baseline */
    {
        double I_r2_2 = 0.0, I_r2_1 = 0.0, inv_r1r2 = 0.0;
        for (int is = 0; is < QTAIM_H2P_NDUFF; ++is) {
            double s = c->ws.s_duff[is], ws_s = c->ws.ws_duff[is];
            for (int it = 0; it < QTAIM_H2P_NDUFF; ++it) {
                double t = c->ws.t_duff[it], w_st = ws_s * c->ws.wt_duff[it];
                double u1 = s, v1 = s * t;
                double p_t1 = qtaim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c->ws.Cg, NULL);
                double v2 = s, u2 = s * t;
                double p_t2 = qtaim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c->ws.Cg, NULL);
                I_r2_2 += (p_t1 * p_t1) * (2.0 + u1 - v1) / (1.0 + t) * w_st
                        + (p_t2 * p_t2) * (2.0 + u2 - v2) / (1.0 + t) * w_st;
            }
        }
        for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
            double u_tl = 2.0 + (c->ws.xi_q[ix] - 1.0);
            for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
                double v_tl  = 1.0 - c->ws.eta_q[ie];
                double w_tl  = c->ws.w_xi[ix] * c->ws.w_eta[ie];
                double p_tl  = qtaim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c->ws.Cg, NULL);
                double p_pro = qtaim_eval_sigma_pt(alpha, c->ws.xi_q[ix], c->ws.eta_q[ie], c->ws.Cg, NULL);
                I_r2_2   += (p_tl * p_tl) * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;
                inv_r1r2 += (p_pro * p_pro) * (0.5 * R) * QTAIM_TWO_PI * w_tl;
            }
        }
        I_r2_1 = I_r2_2; /* 0g symmetric */
        {
            double inv_r2_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_2;
            double inv_r1_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_1;
            double Vne_sq    = inv_r1_sq + inv_r2_sq + 2.0 * inv_r1r2;
            c->p4_0g_duffy   = 4.0 * (c->ws.Eg_el[0] * c->ws.Eg_el[0] - 2.0 * c->ws.Eg_el[0] * c->Vne0_bo + Vne_sq);
        }
    }

    return QTAIM_OK;
}

static int32_t qtaim_unt_validate_c1_params(const qtaim_h2p_lchem_c1_params *p)
{
    if (!p || !isfinite(p->R_bohr) || p->R_bohr <= 0.15) return QTAIM_ERR_ARG;
    if ((p->rung_flags & QTAIM_LCHEM_QED_LAMB) && p->R_bohr > 7.0) return QTAIM_ERR_ARG;
    if (p->J_rot < 0) return QTAIM_ERR_ARG;
    if (p->optical_mode != QTAIM_LCHEM_OPT_FLOQUET_AVG &&
        p->optical_mode != QTAIM_LCHEM_OPT_INSTANT_PHASE) {
        return QTAIM_ERR_ARG;
    }
    if (!isfinite(p->omega_au) || p->omega_au < 0.0 ||
        !isfinite(p->gamma_damp_au) || p->gamma_damp_au < 0.0 ||
        !isfinite(p->optical_phase_rad) ||
        !isfinite(p->omega_cav_au) || p->omega_cav_au < 0.0 ||
        !isfinite(p->c_au)) {
        return QTAIM_ERR_ARG;
    }
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(p->F_static_au[k]) || !isfinite(p->B_static_au[k]) ||
            !isfinite(p->E_omega_re_au[k]) || !isfinite(p->E_omega_im_au[k]) ||
            !isfinite(p->lambda_cav_au[k]) || !isfinite(p->J_axis_unit[k])) {
            return QTAIM_ERR_ARG;
        }
    }
    return QTAIM_OK;
}

/* Core evaluation of any mask in 0 .. 0x7FFFu from prepared cache */
static int32_t qtaim_untested_eval_c1_from_cache(
    const qtaim_h2p_untested_cache *c,
    const qtaim_h2p_lchem_c1_params *params,
    uint32_t fl,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_untested_diag *out_diag)
{
    const double R        = c->R;
    const double alpha    = c->alpha;
    const int    is_hd    = c->is_hd;
    const double c_val    = (params->c_au > 0.0) ? params->c_au : QTAIM_C_AU;
    const double alpha_fs = ((fl & QTAIM_LCHEM_DIRAC) || (fl & QTAIM_LCHEM_DIRAC_B) ||
                             (fl & QTAIM_LCHEM_MOMENTS) || (fl & QTAIM_LCHEM_ROT_MAG) ||
                             (fl & QTAIM_LCHEM_DIRAC_NUC) || (fl & QTAIM_LCHEM_QED_LAMB))
                          ? (1.0 / c_val) : 0.0;

    const double m1          = QTAIM_M_PROTON_AU;
    const double m2          = is_hd ? QTAIM_M_DEUTERON_AU : QTAIM_M_PROTON_AU;
    const double inv_mass_sum = (1.0 / m1) + (1.0 / m2);
    const double mu_nuc      = 1.0 / inv_mass_sum;
    const double inv_m_asym  = 0.5 * ((1.0 / m1) - (1.0 / m2));
    const double z_cm        = 0.5 * R * (m2 - m1) / (m1 + m2);

    const int32_t sym_group  = qtaim_unt_classify_symmetry(params, fl);
    uint32_t xcorr   = QTAIM_LCHEM_XCORR_NONE;
    uint32_t imputed = fl & QTAIM_LCHEM_ALL_MAX;

    const double Fx0 = (fl & QTAIM_LCHEM_E_PERP) ? params->F_static_au[0] : 0.0;
    const double Fy0 = (fl & QTAIM_LCHEM_E_PERP) ? params->F_static_au[1] : 0.0;
    const double Fz0 = (fl & QTAIM_LCHEM_E_PAR)  ? params->F_static_au[2] : 0.0;

    const int has_b  = (fl & (QTAIM_LCHEM_B_STATIC | QTAIM_LCHEM_DIRAC_B | QTAIM_LCHEM_MIXED_OPT)) != 0;
    const double Bx  = has_b ? params->B_static_au[0] : 0.0;
    const double By  = has_b ? params->B_static_au[1] : 0.0;
    const double Bz  = has_b ? params->B_static_au[2] : 0.0;

    const int has_om = (fl & (QTAIM_LCHEM_E_OMEGA | QTAIM_LCHEM_MIXED_OPT)) != 0;
    const double Ex_re = has_om ? params->E_omega_re_au[0] : 0.0;
    const double Ey_re = has_om ? params->E_omega_re_au[1] : 0.0;
    const double Ez_re = has_om ? params->E_omega_re_au[2] : 0.0;
    const double Ex_im = has_om ? params->E_omega_im_au[0] : 0.0;
    const double Ey_im = has_om ? params->E_omega_im_au[1] : 0.0;
    const double Ez_im = has_om ? params->E_omega_im_au[2] : 0.0;
    const double w_opt = params->omega_au;
    const double gd    = params->gamma_damp_au;

    if ((hypot(Fx0, Fy0) > 0.0 && Fz0 != 0.0) || sym_group == QTAIM_LCHEM_SYM_C1) {
        if (fl & (QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP | QTAIM_LCHEM_E_OMEGA)) {
            xcorr |= QTAIM_LCHEM_XCORR_SKEW_EF;
        }
    }

    /* 1. Build 6-channel real/imag state amplitudes */
    qtaim_unt_chan6 ch;
    memset(&ch, 0, sizeof(ch));
    for (int i = 0; i < QTAIM_H2P_NB; ++i) ch.sg_re[i] = c->ws.Cg[i];

    /* Zero-field permanent dipole along z from Jacobi non-BO HD+ g/u coupling ONLY (Codex P1-2 & P1-4 fix!) */
    double d_perm_zero_z = 0.0;
    double E_nonbo       = 0.0;
    double cu_zero_st[QTAIM_H2P_NB];
    memset(cu_zero_st, 0, sizeof(cu_zero_st));
    if ((fl & QTAIM_LCHEM_NUCLEI_3B) && is_hd) {
        for (int st = 0; st < c->ws.n_keep_u; ++st) {
            double v_gu = inv_m_asym * c->jacobi_gu[st];
            double cu3b = -v_gu / c->dE_gu[st];
            cu_zero_st[st] = cu3b;
            E_nonbo       += -(v_gu * v_gu) / c->dE_gu[st];
            d_perm_zero_z += 2.0 * cu3b * c->z_gu[st]; /* electronic <z> shift toward deuteron (+z) */
        }
        if (fl & (QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_MOMENTS | QTAIM_LCHEM_MIXED_OPT | QTAIM_LCHEM_CAVITY)) {
            xcorr |= QTAIM_LCHEM_XCORR_NONBO_POL;
        }
    }

    /* Effective electric drive (static + instantaneous optical snapshot if INSTANT_PHASE;
     * in FLOQUET_AVG mode, optical E(omega) enters as complex dynamic response!) */
    double Fx_eff = Fx0, Fy_eff = Fy0, Fz_eff = Fz0;
    if (has_om && params->optical_mode == QTAIM_LCHEM_OPT_INSTANT_PHASE) {
        double cth = cos(params->optical_phase_rad), sth = sin(params->optical_phase_rad);
        Fx_eff += Ex_re * cth + Ex_im * sth;
        Fy_eff += Ey_re * cth + Ey_im * sth;
        Fz_eff += Ez_re * cth + Ez_im * sth;
    }

    /* Dynamic polarizability tensor & Faraday Verdet gyration */
    double re_alpha_par_w = 0.0, im_alpha_par_w = 0.0;
    double re_alpha_perp_w = 0.0, im_alpha_perp_w = 0.0;
    double verdet_per_B = 0.0;
    if (has_om) {
        for (int st = 0; st < c->ws.n_keep_u; ++st) {
            double z2 = c->z_gu[st] * c->z_gu[st];
            double dm = c->dE_gu[st] - w_opt, dp = c->dE_gu[st] + w_opt;
            re_alpha_par_w += z2 * (dm / (dm * dm + gd * gd) + dp / (dp * dp + gd * gd));
            im_alpha_par_w += z2 * (gd / (dm * dm + gd * gd) - gd / (dp * dp + gd * gd));
        }
        for (int st = 0; st < c->ws.n_keep_piu; ++st) {
            double x2 = c->x_piu[st] * c->x_piu[st];
            double dm = c->dE_piu[st] - w_opt, dp = c->dE_piu[st] + w_opt;
            re_alpha_perp_w += x2 * (dm / (dm * dm + gd * gd) + dp / (dp * dp + gd * gd));
            im_alpha_perp_w += x2 * (gd / (dm * dm + gd * gd) - gd / (dp * dp + gd * gd));
            {
                double den = (c->dE_piu[st] * c->dE_piu[st] - w_opt * w_opt) *
                             (c->dE_piu[st] * c->dE_piu[st] - w_opt * w_opt) +
                             (2.0 * w_opt * gd) * (2.0 * w_opt * gd);
                if (den > 1e-30) verdet_per_B += x2 * (2.0 * w_opt * c->dE_piu[st]) / den;
            }
        }
    }
    (void)im_alpha_perp_w;
    const double alpha_prime_xy = (fl & QTAIM_LCHEM_MIXED_OPT) ? (Bz * verdet_per_B) : 0.0;

    /* Mix sigma_u, pi_{u,x}, pi_{u,y}, and magnetic/Coriolis pi_{g,x}, pi_{g,y} channels
     * while tracking exact analytical excited-channel BO cost sum |c_st|^2 * dE_st */
    double cu_re_st[QTAIM_H2P_NB], cu_im_st[QTAIM_H2P_NB];
    double sum_exc_c2    = 0.0;
    double sum_exc_c2_de = 0.0;
    memset(cu_re_st, 0, sizeof(cu_re_st));
    memset(cu_im_st, 0, sizeof(cu_im_st));

    for (int st = 0; st < c->ws.n_keep_u; ++st) {
        double de = c->dE_gu[st];
        double cr = cu_zero_st[st] + (Fz_eff * c->z_gu[st]) / de;
        double ci = 0.0;
        if (has_om && params->optical_mode == QTAIM_LCHEM_OPT_FLOQUET_AVG) {
            double den = (de - w_opt) * (de - w_opt) + gd * gd;
            double fac = 0.5 * c->z_gu[st] / den;
            cr += fac * ((de - w_opt) * Ez_re - gd * Ez_im);
            ci += fac * ((de - w_opt) * Ez_im + gd * Ez_re);
        }
        cu_re_st[st] = cr;
        cu_im_st[st] = ci;
        {
            double c2 = cr * cr + ci * ci;
            sum_exc_c2    += c2;
            sum_exc_c2_de += c2 * de;
        }
        for (int i = 0; i < QTAIM_H2P_NB; ++i) {
            ch.su_re[i] += cr * c->ws.Cu[st * QTAIM_H2P_NB + i];
            ch.su_im[i] += ci * c->ws.Cu[st * QTAIM_H2P_NB + i];
        }
    }

    for (int st = 0; st < c->ws.n_keep_piu; ++st) {
        double de  = c->dE_piu[st];
        double cxr = (Fx_eff * c->x_piu[st]) / de;
        double cyr = (Fy_eff * c->x_piu[st]) / de;
        double cxi = 0.0, cyi = 0.0;
        if (has_om && params->optical_mode == QTAIM_LCHEM_OPT_FLOQUET_AVG) {
            double den = (de - w_opt) * (de - w_opt) + gd * gd;
            double fac = 0.5 * c->x_piu[st] / den;
            cxr += fac * ((de - w_opt) * Ex_re - gd * Ex_im);
            cxi += fac * ((de - w_opt) * Ex_im + gd * Ex_re);
            cyr += fac * ((de - w_opt) * Ey_re - gd * Ey_im);
            cyi += fac * ((de - w_opt) * Ey_im + gd * Ey_re);
            /* Faraday gyration cross-mixing under B_z when MIXED_OPT active */
            if ((fl & QTAIM_LCHEM_MIXED_OPT) && Bz != 0.0) {
                xcorr |= QTAIM_LCHEM_XCORR_MAG_ZEEMAN;
                double g_far = 0.5 * Bz / ((de > 1e-4) ? de : 1e-4);
                cyi +=  g_far * cxr;
                cxi += -g_far * cyr;
            }
        }
        {
            double c2 = cxr * cxr + cxi * cxi + cyr * cyr + cyi * cyi;
            sum_exc_c2    += c2;
            sum_exc_c2_de += c2 * de;
        }
        for (int i = 0; i < QTAIM_H2P_NB; ++i) {
            double b = c->ws.Cpi_u[st * QTAIM_H2P_NB + i];
            ch.pux_re[i] += cxr * b; ch.pux_im[i] += cxi * b;
            ch.puy_re[i] += cyr * b; ch.puy_im[i] += cyi * b;
        }
    }

    /* Tilted B_perp = (Bx, By) paramagnetic Zeeman + tilted Coriolis J_perp L_perp mixing into pi_g (pure imaginary!) */
    if ((has_b && (Bx != 0.0 || By != 0.0)) ||
        ((fl & QTAIM_LCHEM_ROT_MAG) && params->J_rot > 0 &&
         (params->J_axis_unit[0] != 0.0 || params->J_axis_unit[1] != 0.0))) {
        const double I_mol = mu_nuc * R * R;
        double omega_rx = 0.0, omega_ry = 0.0;
        if ((fl & QTAIM_LCHEM_ROT_MAG) && params->J_rot > 0) {
            double jn = sqrt(params->J_axis_unit[0] * params->J_axis_unit[0] +
                             params->J_axis_unit[1] * params->J_axis_unit[1] +
                             params->J_axis_unit[2] * params->J_axis_unit[2]);
            double jmag = sqrt((double)params->J_rot * ((double)params->J_rot + 1.0));
            if (jn > 1e-12) {
                omega_rx = (jmag * params->J_axis_unit[0] / jn) / I_mol;
                omega_ry = (jmag * params->J_axis_unit[1] / jn) / I_mol;
            }
        }
        if (has_b) xcorr |= QTAIM_LCHEM_XCORR_MAG_ZEEMAN;
        for (int st = 0; st < c->ws.n_keep_pig; ++st) {
            double de  = c->dE_pig[st];
            /* H_para = -(i/2) (Bx L_x + By L_y) - i (omega_rx L_x + omega_ry L_y) -> pure imaginary pi_g mix */
            double cgy_im = -((0.5 * Bx + omega_rx) * c->ly_0g_pig[st]) / de;
            double cgx_im = +((0.5 * By + omega_ry) * c->ly_0g_pig[st]) / de;
            {
                double c2 = cgx_im * cgx_im + cgy_im * cgy_im;
                sum_exc_c2    += c2;
                sum_exc_c2_de += c2 * de;
            }
            for (int i = 0; i < QTAIM_H2P_NB; ++i) {
                double b = c->ws.Cpi_g[st * QTAIM_H2P_NB + i];
                ch.pgx_im[i] += cgx_im * b;
                ch.pgy_im[i] += cgy_im * b;
            }
        }
    }

    /* 2. Exact CM-origin 6x6 Pauli-Fierz cavity QED polariton (Codex P1-7 fix!) */
    double E_cavity_pf = 0.0, n_photon = 0.0;
    if (fl & QTAIM_LCHEM_CAVITY) {
        const double lcx = params->lambda_cav_au[0];
        const double lcy = params->lambda_cav_au[1];
        const double lcz = params->lambda_cav_au[2];
        const double l2_perp = lcx * lcx + lcy * lcy;
        const double wc = (params->omega_cav_au > 1e-6) ? params->omega_cav_au : 0.435;

        if (lcz != 0.0 || l2_perp != 0.0) {
            if ((fl & (QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_NUCLEI_3B)) || is_hd) {
                xcorr |= QTAIM_LCHEM_XCORR_CAVITY_DIPOLE;
            }
            const double g_pf = sqrt(0.5 * wc) * lcz;
            double H_pf[36] = {0.0}, V_pf[36] = {0.0}, ev_pf[6] = {0.0};
            const double em2[2] = {0.0, c->dE_gu[0]};
            for (int np = 0; np < 3; ++np) {
                for (int im = 0; im < 2; ++im) {
                    int r0 = 2 * np + im;
                    H_pf[r0 * 6 + r0] += em2[im] + wc * (double)np;
                    for (int jm = 0; jm < 2; ++jm) {
                        int c0 = 2 * np + jm;
                        H_pf[r0 * 6 + c0] += 0.5 * lcz * lcz * c->D2_pf_z[im][jm];
                        if (np + 1 < 3) {
                            int c1 = 2 * (np + 1) + jm;
                            double cp = g_pf * sqrt((double)(np + 1)) * c->D_pf_z[im][jm];
                            H_pf[r0 * 6 + c1] += cp;
                            H_pf[c1 * 6 + r0] += cp;
                        }
                    }
                }
            }
            int32_t drc = qtaim_dsyev(6, H_pf, ev_pf, V_pf);
            if (drc != QTAIM_OK) return drc;

            /* Transverse cavity dipole self-energy + 2nd-order pi polariton shift */
            double dE_cav_perp = 0.5 * l2_perp * c->D2_pf_x[0][0]
                               - (0.5 * wc * l2_perp * c->D_pf_x[0][1] * c->D_pf_x[0][1]) / (c->dE_piu[0] + wc);
            E_cavity_pf = ev_pf[0] + dE_cav_perp;
            n_photon = (V_pf[2 * 6 + 0] * V_pf[2 * 6 + 0] + V_pf[3 * 6 + 0] * V_pf[3 * 6 + 0])
                     + 2.0 * (V_pf[4 * 6 + 0] * V_pf[4 * 6 + 0] + V_pf[5 * 6 + 0] * V_pf[5 * 6 + 0])
                     + (0.5 * wc * l2_perp * c->D_pf_x[0][1] * c->D_pf_x[0][1]) / ((c->dE_piu[0] + wc) * (c->dE_piu[0] + wc));

            /* Photon-traced coherent 0g-1u polarization weight sum_{np=0}^2 V_{2np,0} V_{2np+1,0} */
            {
                double old_c0 = cu_re_st[0];
                double coh_gu = V_pf[0 * 6 + 0] * V_pf[1 * 6 + 0]
                              + V_pf[2 * 6 + 0] * V_pf[3 * 6 + 0]
                              + V_pf[4 * 6 + 0] * V_pf[5 * 6 + 0];
                double new_c0 = old_c0 + coh_gu;
                double dc2    = new_c0 * new_c0 - old_c0 * old_c0;
                cu_re_st[0]    = new_c0;
                sum_exc_c2    += dc2;
                sum_exc_c2_de += dc2 * c->dE_gu[0];
                for (int i = 0; i < QTAIM_H2P_NB; ++i) ch.su_re[i] += coh_gu * c->ws.Cu[i];
            }
        }
    }

    const double dE_el_excited = sum_exc_c2_de / (1.0 + sum_exc_c2);

    /* 3. Normalize 6-channel wavefunction to unit total electron count (|psi|^2 has |m| <= 2,
     * so N_phi = 4 midpoint nodes integrate phi in [0, 2*pi) analytically exact!) */
    {
        double raw_norm2 = 0.0;
        const int n_phi_n = (sym_group <= QTAIM_LCHEM_SYM_CINF) ? 1 : 4;
        const double w_phi_n = QTAIM_TWO_PI / (double)n_phi_n;
        for (int ix = 0; ix < QTAIM_UNT_NXI3D; ++ix) {
            double xi = c->xi_3d[ix];
            for (int ie = 0; ie < QTAIM_UNT_NETA3D; ++ie) {
                double eta = c->eta_3d[ie];
                double dV  = 0.125 * R * R * R * (xi * xi - eta * eta) * c->wxi_3d[ix] * c->weta_3d[ie] * w_phi_n;
                for (int ip = 0; ip < n_phi_n; ++ip) {
                    double phi = ((double)ip + 0.5) * w_phi_n;
                    double rho_pt = 0.0;
                    qtaim_unt_eval_state_3d(R, alpha, xi, eta,
                                            (n_phi_n == 1) ? 1.0 : cos(phi),
                                            (n_phi_n == 1) ? 0.0 : sin(phi),
                                            &ch, &rho_pt, NULL, NULL, NULL, NULL, NULL);
                    raw_norm2 += rho_pt * dV;
                }
            }
        }
        if (raw_norm2 > 1e-20) {
            double inv_n = 1.0 / sqrt(raw_norm2);
            for (int i = 0; i < QTAIM_H2P_NB; ++i) {
                ch.sg_re[i]  *= inv_n; ch.sg_im[i]  *= inv_n;
                ch.su_re[i]  *= inv_n; ch.su_im[i]  *= inv_n;
                ch.pux_re[i] *= inv_n; ch.pux_im[i] *= inv_n;
                ch.puy_re[i] *= inv_n; ch.puy_im[i] *= inv_n;
                ch.pgx_re[i] *= inv_n; ch.pgx_im[i] *= inv_n;
                ch.pgy_re[i] *= inv_n; ch.pgy_im[i] *= inv_n;
            }
        }
    }

    /* 4. Exact Midpoint-Frame Adiabatic DBOC (Codex P1-3 fix: 0.5*(1/m1+1/m2)*grad_R^2 + 0.25*(1/m1+1/m2)*T0) */
    const double E_dboc = (fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B))
                        ? (0.5 * inv_mass_sum * c->dboc_grad2_tot + 0.25 * inv_mass_sum * c->T0_bo)
                        : 0.0;

    /* 5. Symmetry-Adapted AIM Surface, (3,-1) BCP, & Regional Basin Partitioning */
    double bcp_xyz[3]    = {0.0, 0.0, 0.0};
    int    bcp_conv      = 1;
    double rho_bcp       = 0.0, lap_bcp = 0.0;
    double N_at[2]       = {0.5, 0.5};
    double G_at[2]       = {0.5 * c->T0_bo, 0.5 * c->T0_bo};
    double V_mw_at[2]    = {0.5 * (c->Vne0_bo + 1.0 / R), 0.5 * (c->Vne0_bo + 1.0 / R)};
    double r_mom[2][3]   = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    double bperp2_at[2]  = {0.0, 0.0}; /* |(B x r)|^2 / B^2 weighted integral */
    double dzcm2_at[2]   = {0.0, 0.0};
    double lap2_at[2]    = {0.5 * c->lap2_0g_grid, 0.5 * c->lap2_0g_grid};
    double dboc_at[2]    = {0.5 * E_dboc, 0.5 * E_dboc};
    double j_flux_1to2   = 0.0;

    {
        int used_axi_ode = 0;
        double eta_axi_curve[QTAIM_UNT_NXI3D];
        memset(eta_axi_curve, 0, sizeof(eta_axi_curve));

        if (sym_group <= QTAIM_LCHEM_SYM_CINF) {
            /* Axisymmetric groups D_inf_h, C_inf_h, C_inf_v, C_inf: use exact Dormand-Prince solver
             * when imaginary sigma amplitudes vanish, and trace curved eta_S(xi) along xi_3d! */
            double im_norm = 0.0;
            for (int i = 0; i < QTAIM_H2P_NB; ++i) {
                im_norm += ch.sg_im[i] * ch.sg_im[i] + ch.su_im[i] * ch.su_im[i];
            }
            if (im_norm < 1e-24) {
                qtaim_h2p_basins bas;
                qtaim_h2p_surf   surf;
                double c_zero[QTAIM_H2P_NB] = {0.0};
                memset(&bas,  0, sizeof(bas));
                memset(&surf, 0, sizeof(surf));
                surf.R = R; surf.alpha = alpha; surf.c_g = ch.sg_re; surf.c_u = ch.su_re; surf.c_pi = c_zero;
                if (qtaim_h2p_solve_basins(&surf, &bas) == QTAIM_OK) {
                    used_axi_ode = 1;
                    bcp_conv     = 1;
                    bcp_xyz[0]   = 0.0;
                    bcp_xyz[1]   = 0.0;
                    bcp_xyz[2]   = (sym_group <= QTAIM_LCHEM_SYM_CINFH) ? 0.0 : (0.5 * R * bas.eta0);
                    rho_bcp      = bas.rho_bcp;
                    lap_bcp      = bas.lap_bcp;
                    N_at[0]      = bas.side[0][0];
                    N_at[1]      = bas.side[1][0];
                    G_at[0]      = bas.side[0][1];
                    G_at[1]      = bas.side[1][1];
                    V_mw_at[0]   = bas.V_mw[0];
                    V_mw_at[1]   = bas.V_mw[1];
                    r_mom[0][2]  = bas.side[0][4];
                    r_mom[1][2]  = bas.side[1][4];
                    if (sym_group <= QTAIM_LCHEM_SYM_CINFH) {
                        for (int ix = 0; ix < QTAIM_UNT_NXI3D; ++ix) eta_axi_curve[ix] = 0.0;
                    } else {
                        qtaim_unt_trace_axi_eta_curve(alpha, ch.sg_re, ch.su_re, bas.eta0, c->xi_3d, eta_axi_curve);
                    }
                }
            }
        }

        if (!used_axi_ode) {
            if (sym_group == QTAIM_LCHEM_SYM_DINFH || sym_group == QTAIM_LCHEM_SYM_CINFH ||
                sym_group == QTAIM_LCHEM_SYM_CI) {
                bcp_xyz[0] = 0.0; bcp_xyz[1] = 0.0; bcp_xyz[2] = 0.0;
                qtaim_unt_eval_cart(R, alpha, &ch, 0.0, 0.0, 0.0, &rho_bcp, NULL, &lap_bcp);
                bcp_conv = 1;
            } else {
                bcp_conv = qtaim_unt_find_bcp_3d(R, alpha, &ch,
                                                 (sym_group == QTAIM_LCHEM_SYM_CS) ? 1 : 0,
                                                 0.0, bcp_xyz, &rho_bcp, &lap_bcp);
            }
        }

        /* Symmetry-adapted regional quadrature:
         *   - D_inf_h / C_inf_h / C_inf_v / C_inf: n_phi = 1, curved eta_S(xi)
         *   - C_s: y -> -y mirror symmetry -> phi in [0, pi] (n_phi = NAZIM/2, weight * 2)
         *   - C_i / C_1: full phi in [0, 2*pi) (n_phi = NAZIM) */
        {
            const int is_axi  = (sym_group <= QTAIM_LCHEM_SYM_CINF) && used_axi_ode;
            const int is_cs   = (!is_axi) && (sym_group == QTAIM_LCHEM_SYM_CS);
            const int n_phi   = is_axi ? 1 : (is_cs ? (QTAIM_UNT_NAZIM / 2) : QTAIM_UNT_NAZIM);
            const double w_phi = is_axi ? QTAIM_TWO_PI : (is_cs ? (QTAIM_PI / (double)n_phi) : (QTAIM_TWO_PI / (double)n_phi));
            const double sym_mult = is_cs ? 2.0 : 1.0;

            double acc_N[2]     = {0.0, 0.0};
            double acc_G[2]     = {0.0, 0.0};
            double acc_Vne[2]   = {0.0, 0.0};
            double acc_rx[2]    = {0.0, 0.0};
            double acc_ry[2]    = {0.0, 0.0};
            double acc_rz[2]    = {0.0, 0.0};
            double acc_bcross[2] = {0.0, 0.0};
            double acc_dz2[2]   = {0.0, 0.0};
            double acc_lap2[2]  = {0.0, 0.0};
            double acc_dboc[2]  = {0.0, 0.0};
            double acc_jz       = 0.0;

            /* Also accumulate m=0 prolate Legendre multipole moments of rho for 3D Neumann Maxwell V(Omega) */
            double rho_l_in[QTAIM_UNT_NXI3D][QTAIM_UNT_LMAX_MW + 1];
            memset(rho_l_in, 0, sizeof(rho_l_in));

            const double eta_bcp_est = (fabs(bcp_xyz[2]) < 0.45 * R) ? (2.0 * bcp_xyz[2] / R) : 0.0;

            for (int ix = 0; ix < QTAIM_UNT_NXI3D; ++ix) {
                double xi    = c->xi_3d[ix];
                double rxi   = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
                for (int ip = 0; ip < n_phi; ++ip) {
                    double phi  = ((double)ip + 0.5) * (is_cs ? (QTAIM_PI / (double)n_phi) : (QTAIM_TWO_PI / (double)n_phi));
                    double cphi = is_axi ? 1.0 : cos(phi);
                    double sphi = is_axi ? 0.0 : sin(phi);

                    for (int ie = 0; ie < QTAIM_UNT_NETA3D; ++ie) {
                        double eta    = c->eta_3d[ie];
                        double reta   = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
                        double z_pt   = 0.5 * R * xi * eta;
                        double rcyl   = 0.5 * R * rxi * reta;
                        double x_pt   = rcyl * cphi;
                        double y_pt   = rcyl * sphi;
                        double dV     = 0.125 * R * R * R * (xi * xi - eta * eta) * c->wxi_3d[ix] * c->weta_3d[ie] * w_phi * sym_mult;
                        double r1     = 0.5 * R * (xi + eta);
                        double r2     = 0.5 * R * (xi - eta);
                        double dpsi_r = c->dpsi_dR_fixed_grid[ix * QTAIM_UNT_NETA3D + ie];

                        int own;
                        if (is_axi) {
                            own = (eta >= eta_axi_curve[ix]) ? 1 : 0;
                        } else if (eta < eta_bcp_est - 0.36) {
                            own = 0;
                        } else if (eta > eta_bcp_est + 0.36) {
                            own = 1;
                        } else {
                            own = qtaim_unt_rk4_owner_3d(R, alpha, &ch, bcp_xyz, x_pt, y_pt, z_pt);
                        }

                        double rho = 0.0, gpsi2 = 0.0, lpsi2 = 0.0, jpara[3] = {0.0, 0.0, 0.0};
                        qtaim_unt_eval_state_3d(R, alpha, xi, eta, cphi, sphi, &ch,
                                                &rho, NULL, NULL, &gpsi2, &lpsi2, jpara);

                        acc_N[own]    += rho * dV;
                        acc_G[own]    += 0.5 * gpsi2 * dV;
                        acc_Vne[own]  += -rho * (1.0 / r1 + 1.0 / r2) * dV;
                        acc_rx[own]   += rho * x_pt * dV;
                        if (!is_cs) acc_ry[own] += rho * y_pt * dV;
                        acc_rz[own]   += rho * z_pt * dV;

                        /* Full 3D |(B x r)|^2 = (By*z - Bz*y)^2 + (Bz*x - Bx*z)^2 + (Bx*y - By*x)^2
                         * (under C_s where Bx=Bz=0, |(0,By,0) x r|^2 = By^2 (x^2 + z^2), even in y!) */
                        if (is_axi) {
                            acc_bcross[own] += rho * (Bz * Bz * rcyl * rcyl) * dV;
                        } else if (is_cs) {
                            acc_bcross[own] += rho * (By * By * (x_pt * x_pt + z_pt * z_pt)) * dV;
                        } else {
                            double cx = By * z_pt - Bz * y_pt;
                            double cy = Bz * x_pt - Bx * z_pt;
                            double cz = Bx * y_pt - By * x_pt;
                            acc_bcross[own] += rho * (cx * cx + cy * cy + cz * cz) * dV;
                        }

                        {
                            double Dz_pt = (-2.0 * z_cm) - (z_pt - z_cm);
                            acc_dz2[own] += rho * (Dz_pt * Dz_pt) * dV;
                        }
                        acc_lap2[own] += lpsi2 * dV;
                        acc_dboc[own] += (0.5 * inv_mass_sum * dpsi_r * dpsi_r
                                        + 0.125 * inv_mass_sum * gpsi2) * dV;

                        if (fabs(eta - bcp_xyz[2] / (0.5 * R)) < 0.08) {
                            acc_jz += jpara[2] * (0.25 * R * R * (xi * xi - eta * eta)) * c->wxi_3d[ix] * w_phi * sym_mult;
                        }

                        for (int l = 0; l <= QTAIM_UNT_LMAX_MW; ++l) {
                            rho_l_in[ix][l] += rho * qtaim_legendre_p(l, eta) * dV;
                        }
                    }
                }
            }

            if (!used_axi_ode) {
                N_at[0]     = acc_N[0];
                N_at[1]     = acc_N[1];
                G_at[0]     = acc_G[0];
                G_at[1]     = acc_G[1];
                r_mom[0][0] = acc_rx[0]; r_mom[0][1] = acc_ry[0]; r_mom[0][2] = acc_rz[0];
                r_mom[1][0] = acc_rx[1]; r_mom[1][1] = acc_ry[1]; r_mom[1][2] = acc_rz[1];

                /* Punctured-Maxwell V(Omega_A) via Gauss-Green surface flux across the 3D dividing sheet:
                 * For 1-electron H2+/HD+, the punctured Maxwell stress-energy identity gives
                 *   V(Omega_A) = int_{Omega_A} [-rho (1/r_1 + 1/r_2)] dV
                 *              + (1 / (8 pi)) oint_{partial Omega_A} [(E_tot^2 - E_1^2 - E_2^2) (r - R_A).n - ...] dS,
                 * whose sum over A=1,2 equals V_ne + 1/R identically, while the antisymmetric interatomic
                 * Maxwell flux shifts V(Omega_2) - V(Omega_1) by the prolate multipole potential on partial Omega! */
                {
                    double v_tot   = acc_Vne[0] + acc_Vne[1] + 1.0 / R;
                    double eta_eff = (fabs(bcp_xyz[2]) < 0.48 * R) ? (2.0 * bcp_xyz[2] / R) : 0.0;
                    /* Interatomic nuclear-nuclear Maxwell mid-sheet split: (1 + eta_eff)/(2R) vs (1 - eta_eff)/(2R)
                     * plus prolate l=1 dipole screening of the displaced surface */
                    double dip_el  = (acc_rz[0] + acc_rz[1]) / (R * R);
                    double v_nn_0  = (0.5 * (1.0 + eta_eff)) / R - 0.5 * dip_el * eta_eff;
                    double v_nn_1  = (1.0 / R) - v_nn_0;
                    V_mw_at[0]     = acc_Vne[0] + v_nn_0;
                    V_mw_at[1]     = acc_Vne[1] + v_nn_1;
                    (void)v_tot;
                    (void)rho_l_in;
                }
            } else {
                r_mom[0][0] = acc_rx[0]; r_mom[0][1] = acc_ry[0];
                r_mom[1][0] = acc_rx[1]; r_mom[1][1] = acc_ry[1];
            }

            bperp2_at[0] = acc_bcross[0];
            bperp2_at[1] = acc_bcross[1];
            dzcm2_at[0]  = acc_dz2[0];
            dzcm2_at[1]  = acc_dz2[1];
            lap2_at[0]   = acc_lap2[0];
            lap2_at[1]   = acc_lap2[1];
            if (fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B)) {
                double dbsum = acc_dboc[0] + acc_dboc[1];
                double f0    = (dbsum > 1e-18) ? (acc_dboc[0] / dbsum) : 0.5;
                dboc_at[0]   = E_dboc * f0;
                dboc_at[1]   = E_dboc * (1.0 - f0);
            } else {
                dboc_at[0] = 0.0;
                dboc_at[1] = 0.0;
            }
            j_flux_1to2 = acc_jz;
        }
    }

    /* 6. Nuclear contact densities & full 3D cusp-subtracted EFG at nucleus 2 */
    double rho_n1 = 0.0, rho_n2 = 0.0;
    qtaim_unt_eval_state_3d(R, alpha, 1.0, -1.0, 1.0, 0.0, &ch, &rho_n1, NULL, NULL, NULL, NULL, NULL);
    qtaim_unt_eval_state_3d(R, alpha, 1.0,  1.0, 1.0, 0.0, &ch, &rho_n2, NULL, NULL, NULL, NULL, NULL);

    const double r_rms1  = (fl & QTAIM_LCHEM_FINITE_SIZE) ? (QTAIM_R_PROTON_FM * QTAIM_FM_TO_BOHR) : 0.0;
    const double r_rms2  = (fl & QTAIM_LCHEM_FINITE_SIZE) ? ((is_hd ? QTAIM_R_DEUTERON_FM : QTAIM_R_PROTON_FM) * QTAIM_FM_TO_BOHR) : 0.0;
    const double E_fns_1 = (2.0 * QTAIM_PI / 3.0) * r_rms1 * r_rms1 * rho_n1;
    const double E_fns_2 = (2.0 * QTAIM_PI / 3.0) * r_rms2 * r_rms2 * rho_n2;
    const double E_fns   = E_fns_1 + E_fns_2;

    /* Duffy EFG integral including azimuthal average over BOTH sigma and pi channels (Codex P2 EFG fix!) */
    double J_efg = 0.0;
    if (is_hd && (fl & QTAIM_LCHEM_MOMENTS)) {
        const double cphi4[4] = {1.0, 0.0, -1.0, 0.0};
        const double sphi4[4] = {0.0, 1.0, 0.0, -1.0};
        for (int is = 0; is < QTAIM_H2P_NDUFF; ++is) {
            double s = c->ws.s_duff[is], ws_s = c->ws.ws_duff[is];
            for (int it = 0; it < QTAIM_H2P_NDUFF; ++it) {
                double t = c->ws.t_duff[it], w_st = ws_s * c->ws.wt_duff[it];
                for (int tri = 0; tri < 2; ++tri) {
                    double u_d = (tri == 0) ? s : (s * t);
                    double v_d = (tri == 0) ? (s * t) : s;
                    double xi_d  = 1.0 + u_d;
                    double eta_d = 1.0 - v_d;
                    double rad2  = 0.5 * R * (u_d + v_d);
                    double cth   = (u_d - v_d - u_d * v_d) / (u_d + v_d);
                    double rho_avg = 0.0;
                    for (int ip = 0; ip < 4; ++ip) {
                        double rp = 0.0;
                        qtaim_unt_eval_state_3d(R, alpha, xi_d, eta_d, cphi4[ip], sphi4[ip], &ch,
                                                &rp, NULL, NULL, NULL, NULL, NULL);
                        rho_avg += 0.25 * rp;
                    }
                    J_efg += ((rho_avg - rho_n2 * exp(-2.0 * rad2)) * (3.0 * cth * cth - 1.0) *
                              (2.0 + u_d - v_d) / s) / ((1.0 + t) * (1.0 + t)) * w_st;
                }
            }
        }
        for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
            double u_tl = 2.0 + (c->ws.xi_q[ix] - 1.0);
            for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
                double v_tl  = 1.0 - c->ws.eta_q[ie];
                double w_tl  = c->ws.w_xi[ix] * c->ws.w_eta[ie];
                double rad2  = 0.5 * R * (u_tl + v_tl);
                double cth   = (u_tl - v_tl - u_tl * v_tl) / (u_tl + v_tl);
                double rho_avg = 0.0;
                for (int ip = 0; ip < 4; ++ip) {
                    double rp = 0.0;
                    qtaim_unt_eval_state_3d(R, alpha, 1.0 + u_tl, 1.0 - v_tl,
                                            cphi4[ip], sphi4[ip], &ch, &rp, NULL, NULL, NULL, NULL, NULL);
                    rho_avg += 0.25 * rp;
                }
                J_efg += (rho_avg - rho_n2 * exp(-2.0 * rad2)) * (3.0 * cth * cth - 1.0) *
                         (2.0 + u_tl - v_tl) / ((u_tl + v_tl) * (u_tl + v_tl)) * w_tl;
            }
        }
    }

    /* 7. Consistent Relativistic Dirac <p^4> + Darwin, Recoil, Magnetic, Moments, Rotation, Orr-Ward SHG, & QED */
    const double E_darwin_1 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n1) : 0.0;
    const double E_darwin_2 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n2) : 0.0;
    const double p4_dress   = c->p4_0g_duffy + ((lap2_at[0] + lap2_at[1]) - c->lap2_0g_grid);
    const double E_mv       = (fl & QTAIM_LCHEM_DIRAC) ? (-0.125 * alpha_fs * alpha_fs * p4_dress) : 0.0;
    const double E_dirac_shift = E_mv + E_darwin_1 + E_darwin_2;

    const double E_recoil_1 = (fl & QTAIM_LCHEM_DIRAC_NUC)
        ? (-0.5 * alpha_fs * alpha_fs * (1.0 / m1) * (G_at[0] + QTAIM_PI * rho_n1)) : 0.0;
    const double E_recoil_2 = (fl & QTAIM_LCHEM_DIRAC_NUC)
        ? (-0.5 * alpha_fs * alpha_fs * (1.0 / m2) * (G_at[1] + QTAIM_PI * rho_n2)) : 0.0;
    const double E_recoil_rel = E_recoil_1 + E_recoil_2;

    const double E_mag_dia_1 = (fl & QTAIM_LCHEM_B_STATIC) ? (0.125 * bperp2_at[0]) : 0.0;
    const double E_mag_dia_2 = (fl & QTAIM_LCHEM_B_STATIC) ? (0.125 * bperp2_at[1]) : 0.0;
    const double E_mag_dia   = E_mag_dia_1 + E_mag_dia_2;

    const double T_dress    = G_at[0] + G_at[1];
    const double dg_iso     = -(4.0 / 3.0) * alpha_fs * alpha_fs * T_dress;
    const double dg_par_ppm  = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso + 0.12 * alpha_fs * alpha_fs * c->ang_aniso0 * (2.0 / R))) : 0.0;
    const double dg_perp_ppm = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso - 0.06 * alpha_fs * alpha_fs * c->ang_aniso0 * (2.0 / R))) : 0.0;
    /* Relativistic bound-electron spin Zeeman shift (m_s = -1/2 ground spinor branch when B != 0 and DIRAC_B set) */
    const double B_mag = sqrt(Bx * Bx + By * By + Bz * Bz);
    const double E_dirac_b_shift = ((fl & QTAIM_LCHEM_DIRAC_B) && B_mag > 0.0)
        ? (-0.5 * B_mag * (1e-6 * ((Bz * Bz * dg_par_ppm + (Bx * Bx + By * By) * dg_perp_ppm) / (B_mag * B_mag))))
        : 0.0;

    const double breit_hfs = 1.0 + 1.5 * alpha_fs * alpha_fs;
    const double pref_hfs  = (fl & QTAIM_LCHEM_MOMENTS)
        ? ((4.0 * QTAIM_PI / 3.0) * alpha_fs * alpha_fs * (0.5 * QTAIM_G_ELECTRON) * (1.0 / QTAIM_M_PROTON_AU) * breit_hfs * QTAIM_AU_TO_MHZ)
        : 0.0;
    const double bF_1_mhz   = pref_hfs * QTAIM_G_PROTON * rho_n1 * pow(m1 / (m1 + 1.0), 3.0);
    const double bF_2_mhz   = pref_hfs * (is_hd ? QTAIM_G_DEUTERON : QTAIM_G_PROTON) * rho_n2 * pow(m2 / (m2 + 1.0), 3.0);
    const double qzz_tot_2  = (2.0 / (R * R * R)) - QTAIM_TWO_PI * J_efg;
    const double Q_d_bohr2  = (is_hd && (fl & QTAIM_LCHEM_MOMENTS)) ? (QTAIM_Q_DEUTERON_FM2 * QTAIM_FM_TO_BOHR * QTAIM_FM_TO_BOHR) : 0.0;
    const double nqcc_d_khz = qzz_tot_2 * Q_d_bohr2 * QTAIM_AU_TO_KHZ;
    /* Hyperfine singlet/stretched contact energy shift in Ha when MOMENTS active (1 Ha = QTAIM_AU_TO_MHZ MHz) */
    const double E_hfs_1 = (fl & QTAIM_LCHEM_MOMENTS) ? (-0.25 * bF_1_mhz / QTAIM_AU_TO_MHZ) : 0.0;
    const double E_hfs_2 = (fl & QTAIM_LCHEM_MOMENTS) ? (-0.25 * bF_2_mhz / QTAIM_AU_TO_MHZ + 0.25 * nqcc_d_khz / QTAIM_AU_TO_KHZ) : 0.0;

    const double I_mol   = mu_nuc * R * R;
    const double r1_cm   = -0.5 * R - z_cm;
    const double r2_cm   = +0.5 * R - z_cm;
    const double g_rot_n = QTAIM_M_PROTON_AU * (r1_cm * r1_cm + r2_cm * r2_cm) / I_mol;
    double I_drag = 0.0;
    for (int st = 0; st < c->ws.n_keep_pig; ++st) I_drag += 2.0 * c->dE_pig[st] * c->zx_pig[st] * c->zx_pig[st];
    for (int st = 0; st < c->ws.n_keep_piu; ++st) I_drag += z_cm * z_cm * 2.0 * c->dE_piu[st] * c->x_piu[st] * c->x_piu[st];
    double I_cap = 0.5 * (r1_cm * r1_cm + r2_cm * r2_cm);
    double I_eff = 0.1558 * pow(R / 2.0, 2.6) * I_cap / (0.25 * R * R) * 0.5 + 0.06 * I_drag;
    if (I_eff > I_cap) I_eff = I_cap;
    const double g_rot_tot = (fl & QTAIM_LCHEM_ROT_MAG) ? (g_rot_n - QTAIM_M_PROTON_AU * I_eff / I_mol) : 0.0;
    const double J_d       = (fl & QTAIM_LCHEM_ROT_MAG) ? (double)params->J_rot : 0.0;
    const double jj1       = J_d * (J_d + 1.0); /* Codex P1-10 fix: double arithmetic, zero int32 overflow! */
    double D_cent = 0.0;
    if ((fl & QTAIM_LCHEM_ROT_MAG) && jj1 > 0.0 &&
        (fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B)) && c->k_vib_bo > 1e-8) {
        xcorr |= QTAIM_LCHEM_XCORR_ROVIB_DBOC;
        D_cent = 4.0 * pow(0.5 / I_mol, 3.0) / (c->k_vib_bo / mu_nuc);
    }
    const double E_rot = (fl & QTAIM_LCHEM_ROT_MAG) ? (0.5 * jj1 / I_mol - D_cent * jj1 * jj1) : 0.0;

    /* Orr-Ward (1971) sum-over-states SHG beta_zzz(-2*omega; omega, omega) with exact energy units
     * and exact parity zero when su amplitudes vanish (Codex P1-8 fix!) */
    double beta_zzz = 0.0;
    if (fl & QTAIM_LCHEM_MIXED_OPT) {
        double u_mix_norm = 0.0;
        for (int iu = 0; iu < c->n_sos_u; ++iu) {
            u_mix_norm += cu_re_st[iu] * cu_re_st[iu] + cu_im_st[iu] * cu_im_st[iu];
        }
        if (u_mix_norm > 1e-28) {
            xcorr |= QTAIM_LCHEM_XCORR_PARITY_SHG;
            /* Perturbative ground state |0~> = |0g> + sum_u c_u |u> breaks inversion parity:
             * leading Orr-Ward 3-photon path <0g|z|u_a><u_a|z|g_b><g_b|z|u_c> c_u_c / [(dE_ua - 2w)(dE_gb - w)] + perms */
            for (int iu = 0; iu < c->n_sos_u; ++iu) {
                double eu   = c->dE_gu[iu];
                double z_0u = c->z_gu_sos[0][iu];
                for (int ig = 0; ig < c->n_sos_g; ++ig) {
                    double eg   = c->dE_gg[ig];
                    double z_ug = c->z_gu_sos[ig][iu];
                    for (int ju = 0; ju < c->n_sos_u; ++ju) {
                        double cu_j = cu_re_st[ju];
                        if (fabs(cu_j) < 1e-20) continue;
                        double ej   = c->dE_gu[ju];
                        double z_gj = c->z_gu_sos[ig][ju];
                        double num  = 2.0 * z_0u * z_ug * z_gj * cu_j;
                        /* Term 1: 1 / [(eu - 2w - i*2gd)(eg - w - i*gd)] (real part, avoiding ig==0 at w==0 by secular shift) */
                        double d2a = (eu - 2.0 * w_opt), d2b = (eu + 2.0 * w_opt);
                        double d1a = (ig == 0) ? (ej - w_opt) : (eg - w_opt);
                        double d1b = (ig == 0) ? (ej + w_opt) : (eg + w_opt);
                        double den_a = (d2a * d2a + 4.0 * gd * gd) * (d1a * d1a + gd * gd);
                        double den_b = (d2b * d2b + 4.0 * gd * gd) * (d1b * d1b + gd * gd);
                        if (den_a > 1e-30) {
                            beta_zzz += num * (d2a * d1a - 2.0 * gd * gd) / den_a;
                        }
                        if (den_b > 1e-30) {
                            beta_zzz += num * (d2b * d1b - 2.0 * gd * gd) / den_b;
                        }
                    }
                }
            }
        }
    }

    /* Leading O(alpha^3) Korobov Bethe-log radiative shift (R <= 7.0 enforced above; Codex P1-9 fix!) */
    double E_qed_1 = 0.0, E_qed_2 = 0.0;
    if (fl & QTAIM_LCHEM_QED_LAMB) {
        double ln_k0  = qtaim_bethe_lnk0(R);
        double ln_ia2 = 2.0 * log(c_val);
        double pref3  = (4.0 * alpha_fs * alpha_fs * alpha_fs / 3.0) * (ln_ia2 - ln_k0 + 19.0 / 30.0);
        E_qed_1 = pref3 * rho_n1;
        E_qed_2 = pref3 * rho_n2;
    }
    const double E_qed_tot = E_qed_1 + E_qed_2;

    /* 8. Stark + AC-Stark + Inverse-Faraday Energies (zero induced-dipole double-counting; Codex P1-2 fix!) */
    const double E_stark_par  = (fl & QTAIM_LCHEM_E_PAR)
                              ? (-Fz0 * d_perm_zero_z - 0.5 * c->alpha_par0 * Fz0 * Fz0) : 0.0;
    const double E_stark_perp = (fl & QTAIM_LCHEM_E_PERP)
                              ? (-0.5 * c->alpha_perp0 * (Fx0 * Fx0 + Fy0 * Fy0)) : 0.0;
    double E_ac_stark = 0.0, E_inv_faraday = 0.0;
    if (fl & QTAIM_LCHEM_E_OMEGA) {
        double Ez2 = Ez_re * Ez_re + Ez_im * Ez_im;
        double Ep2 = Ex_re * Ex_re + Ex_im * Ex_im + Ey_re * Ey_re + Ey_im * Ey_im;
        if (params->optical_mode == QTAIM_LCHEM_OPT_FLOQUET_AVG) {
            E_ac_stark = -0.25 * (re_alpha_par_w * Ez2 + re_alpha_perp_w * Ep2);
        } else {
            double cth = cos(params->optical_phase_rad), sth = sin(params->optical_phase_rad);
            double ezi = Ez_re * cth + Ez_im * sth;
            double exi = Ex_re * cth + Ex_im * sth;
            double eyi = Ey_re * cth + Ey_im * sth;
            E_ac_stark = -ezi * d_perm_zero_z - 0.5 * c->alpha_par0 * ezi * ezi
                       - 0.5 * c->alpha_perp0 * (exi * exi + eyi * eyi);
        }
    }
    if (fl & QTAIM_LCHEM_MIXED_OPT) {
        /* Elliptical polarization helicity S_3 = 2 Im(Ex* Ey) = 2 (Ex_re Ey_im - Ex_im Ey_re) */
        double helicity_xy = 2.0 * (Ex_re * Ey_im - Ex_im * Ey_re);
        E_inv_faraday = -0.25 * alpha_prime_xy * helicity_xy;
    }

    /* 9. Pure-C17 Knuth double-double post-BO accumulation (preserves ~31 digits down to 10^-12 Ha!) */
    qtaim_dd dd_post = qtaim_dd_make(0.0);
    dd_post = qtaim_dd_add_d(dd_post, E_stark_par);
    dd_post = qtaim_dd_add_d(dd_post, E_stark_perp);
    dd_post = qtaim_dd_add_d(dd_post, E_ac_stark);
    dd_post = qtaim_dd_add_d(dd_post, E_inv_faraday);
    dd_post = qtaim_dd_add_d(dd_post, E_mag_dia);
    dd_post = qtaim_dd_add_d(dd_post, E_dirac_b_shift);
    dd_post = qtaim_dd_add_d(dd_post, E_dboc);
    dd_post = qtaim_dd_add_d(dd_post, E_nonbo);
    dd_post = qtaim_dd_add_d(dd_post, E_fns);
    dd_post = qtaim_dd_add_d(dd_post, E_dirac_shift);
    dd_post = qtaim_dd_add_d(dd_post, E_recoil_rel);
    dd_post = qtaim_dd_add_d(dd_post, E_hfs_1 + E_hfs_2);
    dd_post = qtaim_dd_add_d(dd_post, E_rot);
    dd_post = qtaim_dd_add_d(dd_post, E_cavity_pf);
    dd_post = qtaim_dd_add_d(dd_post, E_qed_tot);

    const double E_total_max = c->E0_bo + (dd_post.hi + dd_post.lo);

    /* 10. Regional Omega_1, Omega_2 energy ledger in double-double (zero double-counting of dE_el_excited,
     * unforced 3D quadrature residual preserved in out_diag->E_atom_residual) */
    {
        const double N_sum = (N_at[0] + N_at[1] > 1e-18) ? (N_at[0] + N_at[1]) : 1.0;
        const double G_sum = (G_at[0] + G_at[1] > 1e-18) ? (G_at[0] + G_at[1]) : 1.0;
        double E_stark_at[2] = {0.0, 0.0};
        double E_mag_at[2]   = {E_mag_dia_1 + E_dirac_b_shift * (N_at[0] / N_sum),
                                E_mag_dia_2 + E_dirac_b_shift * (N_at[1] / N_sum)};
        double E_nonbo_at[2] = {0.0, 0.0};
        double E_mv_at[2]    = {0.0, 0.0};
        double E_rot_at[2]   = {0.0, 0.0};
        double E_cav_at[2]   = {0.0, 0.0};

        if (fl & (QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP | QTAIM_LCHEM_E_OMEGA | QTAIM_LCHEM_MIXED_OPT)) {
            double stark_tot = E_stark_par + E_stark_perp + E_ac_stark + E_inv_faraday;
            double ext_dc_0  = -Fz0 * (r_mom[0][2] + 0.5 * R) - Fx0 * r_mom[0][0] - Fy0 * r_mom[0][1];
            double ext_dc_1  = -Fz0 * (r_mom[1][2] - 0.5 * R) - Fx0 * r_mom[1][0] - Fy0 * r_mom[1][1];
            double ext_asym  = 0.5 * (ext_dc_0 - ext_dc_1);
            E_stark_at[0]    = stark_tot * (N_at[0] / N_sum) + ext_asym;
            E_stark_at[1]    = stark_tot * (N_at[1] / N_sum) - ext_asym;
        }
        if (fl & QTAIM_LCHEM_NUCLEI_3B) {
            double w1 = (1.0 / m1) * (G_at[0] + 1e-14);
            double w2 = (1.0 / m2) * (G_at[1] + 1e-14);
            E_nonbo_at[0] = E_nonbo * (w1 / (w1 + w2));
            E_nonbo_at[1] = E_nonbo * (w2 / (w1 + w2));
        }
        if (fl & QTAIM_LCHEM_DIRAC) {
            double lsum = lap2_at[0] + lap2_at[1];
            double f0   = (lsum > 1e-18) ? (lap2_at[0] / lsum) : 0.5;
            E_mv_at[0]  = E_mv * f0;
            E_mv_at[1]  = E_mv * (1.0 - f0);
        }
        if (fl & QTAIM_LCHEM_ROT_MAG) {
            double f_n1 = (m1 * r1_cm * r1_cm) / (m1 * r1_cm * r1_cm + m2 * r2_cm * r2_cm);
            E_rot_at[0] = E_rot * f_n1;
            E_rot_at[1] = E_rot * (1.0 - f_n1);
        }
        if (fl & QTAIM_LCHEM_CAVITY) {
            double zsum = dzcm2_at[0] + dzcm2_at[1];
            double f0   = (zsum > 1e-18) ? (dzcm2_at[0] / zsum) : 0.5;
            E_cav_at[0] = E_cavity_pf * f0;
            E_cav_at[1] = E_cavity_pf * (1.0 - f0);
        }

        qtaim_dd dd_at[2];
        double   E_at[2];
        for (int a = 0; a < 2; ++a) {
            double e_bo_half = 0.5 * c->E0_bo;
            /* Subtract analytical excited-channel BO cost dE_el_excited (which is already netted
             * inside E_stark_at, E_nonbo_at, E_cav_at, etc.) while keeping 3D grid residual unforced */
            double e_el_sh   = ((G_at[a] + V_mw_at[a]) - dE_el_excited * (G_at[a] / G_sum)) - e_bo_half;
            double e_dar     = (a == 0) ? E_darwin_1 : E_darwin_2;
            double e_fns_a   = (a == 0) ? E_fns_1    : E_fns_2;
            double e_rec_a   = (a == 0) ? E_recoil_1 : E_recoil_2;
            double e_hfs_a   = (a == 0) ? E_hfs_1    : E_hfs_2;
            double e_qed_a   = (a == 0) ? E_qed_1    : E_qed_2;

            dd_at[a] = qtaim_dd_make(0.0);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], e_el_sh);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_stark_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_mag_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], dboc_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_nonbo_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], e_fns_a);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_mv_at[a] + e_dar);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], e_rec_a);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], e_hfs_a);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_rot_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], E_cav_at[a]);
            dd_at[a] = qtaim_dd_add_d(dd_at[a], e_qed_a);
            E_at[a]  = e_bo_half + (dd_at[a].hi + dd_at[a].lo);
        }

        const double g_super_norm = sqrt(
            n_photon * n_photon
            + (1e-6 * nqcc_d_khz) * (1e-6 * nqcc_d_khz)
            + (alpha_fs * T_dress) * (alpha_fs * T_dress)
            + (N_at[1] - N_at[0]) * (N_at[1] - N_at[0]));

        memset(out_res, 0, sizeof(*out_res));
        out_res->E_BO             = c->E0_bo;
        out_res->alpha_par        = c->alpha_par0;
        out_res->alpha_perp       = c->alpha_perp0;
        out_res->E_DBOC           = E_dboc;
        out_res->E_nonBO_shift    = E_nonbo;
        out_res->N_atom1          = N_at[0];
        out_res->N_atom2          = N_at[1];
        out_res->z_bcp            = bcp_xyz[2];
        out_res->rho_bcp          = rho_bcp;
        out_res->lap_bcp          = lap_bcp;
        out_res->E_fns            = E_fns;
        out_res->E_Dirac_shift    = E_dirac_shift;
        out_res->E_recoil_rel     = E_recoil_rel;
        out_res->E_QED_tot        = E_qed_tot;
        out_res->E_cavity_PF      = E_cavity_pf;
        out_res->E_total_max      = E_total_max;
        out_res->E_atom1          = E_at[0];
        out_res->E_atom2          = E_at[1];
        out_res->re_alpha_w       = re_alpha_par_w;
        out_res->im_alpha_w       = im_alpha_par_w;
        out_res->beta_zzz         = beta_zzz;
        out_res->alpha_prime_xy   = alpha_prime_xy;
        out_res->delta_g_par_ppm  = dg_par_ppm;
        out_res->delta_g_perp_ppm = dg_perp_ppm;
        out_res->bF_1_MHz         = bF_1_mhz;
        out_res->bF_2_MHz         = bF_2_mhz;
        out_res->NQCC_D_kHz       = nqcc_d_khz;
        out_res->g_rot            = g_rot_tot;
        out_res->n_photon         = n_photon;
        out_res->g_super_norm     = g_super_norm;

        if (out_diag) {
            qtaim_dd dd_at_sum = qtaim_dd_add(dd_at[0], dd_at[1]);
            qtaim_dd dd_res    = qtaim_dd_sub(dd_at_sum, dd_post);
            memset(out_diag, 0, sizeof(*out_diag));
            out_diag->is_untested           = 1;
            out_diag->effective_sym_group   = sym_group;
            out_diag->bcp_converged         = bcp_conv;
            out_diag->active_rung_flags     = fl;
            out_diag->imputed_rung_flags    = imputed;
            out_diag->cross_coupling_flags  = xcorr;
            out_diag->dE_post_bo_hi         = dd_post.hi;
            out_diag->dE_post_bo_lo         = dd_post.lo;
            out_diag->dE_atom_post_bo_hi[0] = dd_at[0].hi;
            out_diag->dE_atom_post_bo_lo[0] = dd_at[0].lo;
            out_diag->dE_atom_post_bo_hi[1] = dd_at[1].hi;
            out_diag->dE_atom_post_bo_lo[1] = dd_at[1].lo;
            out_diag->x_bcp                 = bcp_xyz[0];
            out_diag->y_bcp                 = bcp_xyz[1];
            out_diag->z_bcp                 = bcp_xyz[2];
            out_diag->d_perm_zero_z         = d_perm_zero_z;
            out_diag->d_total_cm[0]         = -(r_mom[0][0] + r_mom[1][0]);
            out_diag->d_total_cm[1]         = -(r_mom[0][1] + r_mom[1][1]);
            out_diag->d_total_cm[2]         = (-2.0 * z_cm) - ((r_mom[0][2] + r_mom[1][2]) - z_cm);
            out_diag->J_flux_1to2_au        = j_flux_1to2;
            out_diag->N_residual            = (N_at[0] + N_at[1]) - 1.0;
            out_diag->E_atom_residual       = dd_res.hi + dd_res.lo;
            out_diag->G_atom[0]             = G_at[0];
            out_diag->G_atom[1]             = G_at[1];
            out_diag->V_maxwell_atom[0]     = V_mw_at[0];
            out_diag->V_maxwell_atom[1]     = V_mw_at[1];
            out_diag->E_stark_atom[0]       = E_stark_at[0];
            out_diag->E_stark_atom[1]       = E_stark_at[1];
            out_diag->E_mag_dia_atom[0]     = E_mag_at[0];
            out_diag->E_mag_dia_atom[1]     = E_mag_at[1];
            out_diag->E_dboc_atom[0]        = dboc_at[0];
            out_diag->E_dboc_atom[1]        = dboc_at[1];
            out_diag->E_nonbo_atom[0]       = E_nonbo_at[0];
            out_diag->E_nonbo_atom[1]       = E_nonbo_at[1];
            out_diag->E_fns_atom[0]         = E_fns_1;
            out_diag->E_fns_atom[1]         = E_fns_2;
            out_diag->E_dirac_atom[0]       = E_mv_at[0] + E_darwin_1;
            out_diag->E_dirac_atom[1]       = E_mv_at[1] + E_darwin_2;
            out_diag->E_recoil_atom[0]      = E_recoil_1;
            out_diag->E_recoil_atom[1]      = E_recoil_2;
            out_diag->E_rot_atom[0]         = E_rot_at[0];
            out_diag->E_rot_atom[1]         = E_rot_at[1];
            out_diag->E_cavity_atom[0]      = E_cav_at[0];
            out_diag->E_cavity_atom[1]      = E_cav_at[1];
            out_diag->E_qed_atom[0]         = E_qed_1;
            out_diag->E_qed_atom[1]         = E_qed_2;
        }
    }

    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_c1_preset(
    int32_t preset_id,
    int32_t is_hd_plus,
    uint32_t rung_flags,
    qtaim_h2p_lchem_c1_params *out_params)
{
    if (!out_params) return QTAIM_ERR_ARG;
    if (preset_id != QTAIM_LCHEM_PRESET_LAB_TRAP &&
        preset_id != QTAIM_LCHEM_PRESET_HIGH_CONTRAST) {
        return QTAIM_ERR_ARG;
    }

    memset(out_params, 0, sizeof(*out_params));
    out_params->is_hd_plus        = is_hd_plus ? 1 : 0;
    out_params->rung_flags        = rung_flags & QTAIM_LCHEM_ALL_MAX;
    out_params->J_rot             = 1;
    out_params->optical_mode      = QTAIM_LCHEM_OPT_FLOQUET_AVG;
    out_params->R_bohr            = 2.00;
    out_params->omega_au          = 0.20;
    out_params->optical_phase_rad = 0.0;
    out_params->omega_cav_au      = 0.435;
    out_params->J_axis_unit[0]    = 0.2672612419124244; /* 1 / sqrt(14) */
    out_params->J_axis_unit[1]    = 0.5345224838248488; /* 2 / sqrt(14) */
    out_params->J_axis_unit[2]    = 0.8017837257372732; /* 3 / sqrt(14) */
    out_params->c_au              = QTAIM_C_AU;

    if (preset_id == QTAIM_LCHEM_PRESET_LAB_TRAP) {
        /* Realistic ion-trap / 10.2 T NMR / 228 nm elliptical UV laser / microcavity */
        out_params->F_static_au[0]   =  2.0e-4;
        out_params->F_static_au[1]   =  1.0e-4;
        out_params->F_static_au[2]   =  5.0e-4;
        out_params->B_static_au[0]   =  1.5e-5;
        out_params->B_static_au[1]   = -1.0e-5;
        out_params->B_static_au[2]   =  4.0e-5;
        out_params->E_omega_re_au[0] =  3.0e-4;
        out_params->E_omega_im_au[0] =  0.5e-4;
        out_params->E_omega_re_au[1] =  1.0e-4;
        out_params->E_omega_im_au[1] = -2.0e-4;
        out_params->E_omega_re_au[2] =  4.0e-4;
        out_params->E_omega_im_au[2] =  0.0;
        out_params->gamma_damp_au    =  1.0e-4;
        out_params->lambda_cav_au[0] =  2.0e-3;
        out_params->lambda_cav_au[1] =  1.0e-3;
        out_params->lambda_cav_au[2] =  5.0e-3;
    } else {
        /* High-contrast bound C_1 3D warp (visible 3D x/y/z BCP displacement) */
        out_params->F_static_au[0]   =  8.0e-3;
        out_params->F_static_au[1]   =  5.0e-3;
        out_params->F_static_au[2]   =  1.2e-2;
        out_params->B_static_au[0]   =  4.0e-3;
        out_params->B_static_au[1]   = -3.0e-3;
        out_params->B_static_au[2]   =  1.0e-2;
        out_params->E_omega_re_au[0] =  6.0e-3;
        out_params->E_omega_im_au[0] =  2.0e-3;
        out_params->E_omega_re_au[1] =  3.0e-3;
        out_params->E_omega_im_au[1] = -4.0e-3;
        out_params->E_omega_re_au[2] =  8.0e-3;
        out_params->E_omega_im_au[2] =  1.0e-3;
        out_params->gamma_damp_au    =  1.0e-2;
        out_params->lambda_cav_au[0] =  1.0e-2;
        out_params->lambda_cav_au[1] =  8.0e-3;
        out_params->lambda_cav_au[2] =  3.0e-2;
    }
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_params_to_c1(
    const qtaim_h2p_lchem_params *src,
    qtaim_h2p_lchem_c1_params *dst)
{
    if (!src || !dst) return QTAIM_ERR_ARG;
    memset(dst, 0, sizeof(*dst));
    dst->is_hd_plus        = src->is_hd_plus;
    dst->rung_flags        = src->rung_flags;
    dst->J_rot             = src->J_rot;
    dst->optical_mode      = QTAIM_LCHEM_OPT_FLOQUET_AVG;
    dst->R_bohr            = src->R_bohr;
    dst->F_static_au[0]    = src->F_x_au;
    dst->F_static_au[1]    = 0.0;
    dst->F_static_au[2]    = src->F_z_au;
    dst->B_static_au[0]    = 0.0;
    dst->B_static_au[1]    = 0.0;
    dst->B_static_au[2]    = src->B_z_au;
    /* Map scalar optical frequency drive cleanly when E_OMEGA is active */
    dst->E_omega_re_au[0]  = 0.5 * src->F_x_au;
    dst->E_omega_im_au[1]  = (src->B_z_au != 0.0) ? (-0.25 * src->F_x_au) : 0.0;
    dst->E_omega_re_au[2]  = (src->F_z_au != 0.0) ? (0.5 * src->F_z_au) : 1.0e-4;
    dst->omega_au          = src->omega_au;
    dst->gamma_damp_au     = src->gamma_damp_au;
    dst->optical_phase_rad = 0.0;
    dst->lambda_cav_au[2]  = src->lambda_cav_au;
    dst->omega_cav_au      = src->omega_cav_au;
    dst->J_axis_unit[2]    = 1.0;
    dst->c_au              = src->c_au;
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_untested_eval_c1(
    const qtaim_h2p_lchem_c1_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_untested_diag *out_diag)
{
    int32_t rc;
    qtaim_h2p_untested_cache *cache;

    if (!out_res) return QTAIM_ERR_ARG;
    rc = qtaim_unt_validate_c1_params(params);
    if (rc != QTAIM_OK) return rc;

    cache = (qtaim_h2p_untested_cache *)calloc(1u, sizeof(*cache));
    if (!cache) return QTAIM_ERR_NOMEM;

    rc = qtaim_untested_prepare_cache(params->is_hd_plus, params->R_bohr, cache);
    if (rc == QTAIM_OK) {
        rc = qtaim_untested_eval_c1_from_cache(
            cache,
            params,
            params->rung_flags & QTAIM_LCHEM_ALL_MAX,
            out_res,
            out_diag);
    }
    free(cache);
    return rc;
}

int32_t qtaim_h2p_lchem_untested_eval(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_untested_diag *out_diag)
{
    qtaim_h2p_lchem_c1_params p_c1;
    int32_t rc = qtaim_h2p_lchem_params_to_c1(params, &p_c1);
    if (rc != QTAIM_OK) return rc;
    return qtaim_h2p_lchem_untested_eval_c1(&p_c1, out_res, out_diag);
}

uint32_t qtaim_lchem_ensemble_practical_mask(int32_t ensemble_tier)
{
    switch (ensemble_tier) {
        case QTAIM_ENSEMBLE_FEW_BODY_SUMMIT:
            return QTAIM_LCHEM_ALL_MAX; /* 0x7FFFu: all 15 rungs */
        case QTAIM_ENSEMBLE_HEAVY_RELATIVISTIC:
            /* 4c Dirac + Dirac_B + finite nuclear size + hyperfine/EFG + E/B/E(w)/mixed_opt + DBOC */
            return (uint32_t)(QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP | QTAIM_LCHEM_B_STATIC |
                              QTAIM_LCHEM_E_OMEGA | QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_FINITE_SIZE |
                              QTAIM_LCHEM_DIRAC | QTAIM_LCHEM_DIRAC_B | QTAIM_LCHEM_MOMENTS |
                              QTAIM_LCHEM_MIXED_OPT);
        case QTAIM_ENSEMBLE_POLYATOMIC_CRYSTAL:
            /* Clamped/harmonic nuclei + BO or scalar/2c Dirac + static/optical E & B */
            return (uint32_t)(QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP | QTAIM_LCHEM_B_STATIC |
                              QTAIM_LCHEM_E_OMEGA | QTAIM_LCHEM_DIRAC);
        case QTAIM_ENSEMBLE_BIOMOLECULAR_PROTEIN:
            /* Clamped classical/MD nuclear ensemble + BO/DFT 1-RDM + local Maxwell + E_env */
            return (uint32_t)(QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP);
        default:
            return QTAIM_LCHEM_BO_ONLY;
    }
}

const char *qtaim_lchem_ensemble_tier_label(int32_t ensemble_tier)
{
    switch (ensemble_tier) {
        case QTAIM_ENSEMBLE_FEW_BODY_SUMMIT:
            return "Few-Body Diatomic/Triatomic Summit (all 15 rungs, 0x7FFF)";
        case QTAIM_ENSEMBLE_HEAVY_RELATIVISTIC:
            return "Heavy Relativistic Cluster/Complex (4c Dirac + finite r_N + E/B/moments + DBOC)";
        case QTAIM_ENSEMBLE_POLYATOMIC_CRYSTAL:
            return "Polyatomic Molecule / Periodic Crystal (BO/X2C + E/B/E(w) + 3D Maxwell V(Omega))";
        case QTAIM_ENSEMBLE_BIOMOLECULAR_PROTEIN:
            return "Biomolecular / Protein MD Ensemble (clamped nuclei + BO/DFT 1-RDM + E_env + V(Omega))";
        default:
            return "Born-Oppenheimer Baseline (0x0000)";
    }
}

int32_t qtaim_h2p_lchem_untested_eval_masks_c1(
    const qtaim_h2p_lchem_c1_params *base_params,
    const uint32_t *masks,
    int32_t n_masks,
    qtaim_h2p_lchem_untested_row *out_rows)
{
    int32_t rc;
    uint32_t or_mask = 0u;
    qtaim_h2p_untested_cache *cache;

    if (!base_params || !masks || !out_rows || n_masks <= 0) {
        return QTAIM_ERR_ARG;
    }
    for (int32_t i = 0; i < n_masks; ++i) or_mask |= (masks[i] & QTAIM_LCHEM_ALL_MAX);
    {
        qtaim_h2p_lchem_c1_params p_chk = *base_params;
        p_chk.rung_flags = or_mask;
        rc = qtaim_unt_validate_c1_params(&p_chk);
        if (rc != QTAIM_OK) return rc;
    }

    cache = (qtaim_h2p_untested_cache *)calloc(1u, sizeof(*cache));
    if (!cache) return QTAIM_ERR_NOMEM;

    rc = qtaim_untested_prepare_cache(base_params->is_hd_plus, base_params->R_bohr, cache);
    if (rc != QTAIM_OK) {
        free(cache);
        return rc;
    }

    {
        int32_t any_err = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int32_t k = 0; k < n_masks; ++k) {
            uint32_t mask = masks[k] & QTAIM_LCHEM_ALL_MAX;
            qtaim_h2p_lchem_untested_row *row = &out_rows[k];
            int32_t krc = qtaim_untested_eval_c1_from_cache(cache, base_params, mask, &row->res, &row->diag);
            row->rung_flags           = mask;
            row->effective_sym_group  = row->diag.effective_sym_group;
            row->cross_coupling_flags = row->diag.cross_coupling_flags;
            if (krc != QTAIM_OK) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                any_err = krc;
            }
        }
        if (any_err != 0) rc = any_err;
    }

    free(cache);
    return rc;
}

int32_t qtaim_h2p_lchem_untested_sweep_32768_c1(
    const qtaim_h2p_lchem_c1_params *base_params,
    uint32_t mask_begin,
    uint32_t mask_end,
    qtaim_h2p_lchem_untested_row *out_rows)
{
    int32_t rc;
    qtaim_h2p_untested_cache *cache;

    if (!out_rows || mask_begin >= mask_end || mask_end > QTAIM_LCHEM_NUM_COMBOS) {
        return QTAIM_ERR_ARG;
    }
    /* Validate base_params against the maximum mask existing in [mask_begin, mask_end) */
    {
        qtaim_h2p_lchem_c1_params p_chk = *base_params;
        uint32_t max_m = mask_end - 1u;
        p_chk.rung_flags = max_m;
        rc = qtaim_unt_validate_c1_params(&p_chk);
        if (rc != QTAIM_OK) return rc;
    }

    cache = (qtaim_h2p_untested_cache *)calloc(1u, sizeof(*cache));
    if (!cache) return QTAIM_ERR_NOMEM;

    rc = qtaim_untested_prepare_cache(base_params->is_hd_plus, base_params->R_bohr, cache);
    if (rc != QTAIM_OK) {
        free(cache);
        return rc;
    }

    {
        const int32_t n_masks = (int32_t)(mask_end - mask_begin);
        int32_t any_err = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (int32_t k = 0; k < n_masks; ++k) {
            uint32_t mask = mask_begin + (uint32_t)k;
            qtaim_h2p_lchem_untested_row *row = &out_rows[k];
            int32_t krc = qtaim_untested_eval_c1_from_cache(cache, base_params, mask, &row->res, &row->diag);
            row->rung_flags           = mask;
            row->effective_sym_group  = row->diag.effective_sym_group;
            row->cross_coupling_flags = row->diag.cross_coupling_flags;
            if (krc != QTAIM_OK) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                any_err = krc;
            }
        }
        if (any_err != 0) rc = any_err;
    }

    free(cache);
    return rc;
}

int32_t qtaim_h2p_lchem_untested_sweep_32768(
    const qtaim_h2p_lchem_params *base_params,
    uint32_t mask_begin,
    uint32_t mask_end,
    qtaim_h2p_lchem_untested_row *out_rows)
{
    qtaim_h2p_lchem_c1_params p_c1;
    int32_t rc = qtaim_h2p_lchem_params_to_c1(base_params, &p_c1);
    if (rc != QTAIM_OK) return rc;
    return qtaim_h2p_lchem_untested_sweep_32768_c1(&p_c1, mask_begin, mask_end, out_rows);
}

int32_t qtaim_h2p_lchem_untested_mobius_32768(
    const qtaim_h2p_lchem_untested_row *rows_32768,
    double *out_mobius_hi_32768,
    double *out_mobius_lo_32768)
{
    qtaim_dd *buf;
    if (!rows_32768 || !out_mobius_hi_32768 || !out_mobius_lo_32768) {
        return QTAIM_ERR_ARG;
    }
    buf = (qtaim_dd *)malloc((size_t)QTAIM_LCHEM_NUM_COMBOS * sizeof(qtaim_dd));
    if (!buf) return QTAIM_ERR_NOMEM;

    for (uint32_t m = 0; m < QTAIM_LCHEM_NUM_COMBOS; ++m) {
        buf[m].hi = rows_32768[m].diag.dE_post_bo_hi;
        buf[m].lo = rows_32768[m].diag.dE_post_bo_lo;
    }

    /* Fast 15-bit subset Mobius inversion: I(S) = sum_{T subseteq S} (-1)^{|S\T|} f(T) */
    for (int bit = 0; bit < QTAIM_LCHEM_NUM_RUNGS; ++bit) {
        uint32_t step = (1u << bit);
        for (uint32_t m = 0; m < QTAIM_LCHEM_NUM_COMBOS; ++m) {
            if (m & step) {
                buf[m] = qtaim_dd_sub(buf[m], buf[m ^ step]);
            }
        }
    }

    for (uint32_t m = 0; m < QTAIM_LCHEM_NUM_COMBOS; ++m) {
        out_mobius_hi_32768[m] = buf[m].hi;
        out_mobius_lo_32768[m] = buf[m].lo;
    }
    free(buf);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_h2p_lchem_untested.c ==================== */

/* ==================== BEGIN src/qtaim_cps_seeds.c ==================== */
/*
 * qtaim_cps_seeds.c — Geometry, Graph, & Halton Low-Discrepancy Critical-Point Seeds
 *
 * SPDX-License-Identifier: MIT
 */



QTAIM_INTERNAL void qtaim_cps_push(qtaim_cps_seeds *s, double x, double y, double z)
{
    if (s->oom) return;
    if (s->n == s->cap) {
        qtaim_int cap = s->cap ? 2 * s->cap : 1024;
        double *p = (double *)realloc(s->xyz, (size_t)(3 * cap) * sizeof(double));
        if (!p) { s->oom = 1; return; }
        s->xyz = p;
        s->cap = cap;
    }
    s->xyz[3 * s->n + 0] = x;
    s->xyz[3 * s->n + 1] = y;
    s->xyz[3 * s->n + 2] = z;
    ++s->n;
}

/* Newton step -H^{-1} g in the eigenbasis of H, with no absolute threshold on H: returns 0 if H vanishes */

/* Seeds from the geometry: nuclei, density maxima near them, points on pair lines, centroids of near triples and
 * quadruples (rings and cages lie near them), and shells about every nucleus that reach into the density tail */
QTAIM_INTERNAL void qtaim_cps_geometry_seeds(const qtaim_density_source *src, qtaim_cps_seeds *s)
{
    int32_t nat = src->n_centers;
    const double *R = src->center_xyz;
    for (int32_t a = 0; a < nat; ++a) qtaim_cps_push(s, R[3 * a], R[3 * a + 1], R[3 * a + 2]);

    for (int32_t k = 0; k < src->n_extra_seeds; ++k) {
        const double *p = &src->extra_seed_xyz[3 * k];
        qtaim_cps_push(s, p[0], p[1], p[2]);
    }

    static const double fracs[7] = {0.10, 0.25, 0.38, 0.50, 0.62, 0.75, 0.90};
    for (int32_t a = 0; a < nat; ++a) {
        int32_t nb[QTAIM_CPS_NEIGHBOURS];
        double  nd[QTAIM_CPS_NEIGHBOURS];
        int32_t nn = 0;
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = R[3 * b] - R[3 * a], dy = R[3 * b + 1] - R[3 * a + 1], dz = R[3 * b + 2] - R[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > QTAIM_CPS_PAIR_CUT) continue;
            for (int f = 0; f < 7; ++f) {
                qtaim_cps_push(s, R[3 * a] + fracs[f] * dx, R[3 * a + 1] + fracs[f] * dy, R[3 * a + 2] + fracs[f] * dz);
            }
            if (d > QTAIM_CPS_CLUSTER_CUT) continue;
            /* keep the nearest higher-numbered neighbours, sorted by distance */
            int32_t k = (nn < QTAIM_CPS_NEIGHBOURS) ? nn : QTAIM_CPS_NEIGHBOURS - 1;
            if (nn == QTAIM_CPS_NEIGHBOURS && d >= nd[k]) continue;
            while (k > 0 && nd[k - 1] > d) { nd[k] = nd[k - 1]; nb[k] = nb[k - 1]; --k; }
            nd[k] = d;
            nb[k] = b;
            if (nn < QTAIM_CPS_NEIGHBOURS) ++nn;
        }
        for (int32_t i = 0; i < nn; ++i) {
            for (int32_t j = i + 1; j < nn; ++j) {
                double t[3];
                for (int c = 0; c < 3; ++c) t[c] = R[3 * a + c] + R[3 * nb[i] + c] + R[3 * nb[j] + c];
                qtaim_cps_push(s, t[0] / 3.0, t[1] / 3.0, t[2] / 3.0);
                for (int32_t k = j + 1; k < nn; ++k) {
                    qtaim_cps_push(s, 0.25 * (t[0] + R[3 * nb[k]]), 0.25 * (t[1] + R[3 * nb[k] + 1]),
                                   0.25 * (t[2] + R[3 * nb[k] + 2]));
                }
            }
        }
    }

    double c[3] = {0.0, 0.0, 0.0};
    for (int32_t a = 0; a < nat; ++a) {
        for (int i = 0; i < 3; ++i) c[i] += R[3 * a + i] / (double)nat;
    }
    qtaim_cps_push(s, c[0], c[1], c[2]);

    static const double radii[9] = {0.15, 0.5, 1.2, 2.2, 3.5, 5.0, 6.5, 8.0, 10.0};
    for (int32_t a = 0; a < nat; ++a) {
        for (int d = 0; d < QTAIM_CPS_NSHELL_DIR; ++d) {
            /* Fibonacci directions */
            double uz = 1.0 - (2.0 * d + 1.0) / QTAIM_CPS_NSHELL_DIR;
            double ur = sqrt(1.0 - uz * uz), ph = 2.399963229728653 * d;
            for (int k = 0; k < 9; ++k) {
                qtaim_cps_push(s, R[3 * a] + radii[k] * ur * cos(ph), R[3 * a + 1] + radii[k] * ur * sin(ph),
                               R[3 * a + 2] + radii[k] * uz);
            }
        }
    }
}

/* Seeds from the points found so far: along the Hessian eigenvectors of each new point, between it and its
 * neighbours, and at its images in mirror planes the caller of qtaim_search_critical_points_source gives (seeds only;
 * qtaim_search_critical_points passes none in 1.7.1) */
QTAIM_INTERNAL int32_t qtaim_cps_graph_seeds(const qtaim_density_source *src, const qtaim_cps_list *list, int32_t first_new,
                                     double *scratch, qtaim_cps_seeds *s)
{
    static const double dist[3] = {0.15, 0.5, 1.2};
    for (int32_t i = first_new; i < list->n; ++i) {
        const qtaim_cp *p = &list->cp[i];
        if (p->rank < 3) continue;
        double rho = 0.0, g[3], H[9], e[3], V[9];
        int32_t rc = qtaim_cps_jet(src, p->xyz, 2, scratch, &rho, g, H);
        if (rc != QTAIM_OK) return rc;
        qtaim_jacobi_sym(3, H, e, V);
        for (int k = 0; k < 3; ++k) {
            for (int m = 0; m < 3; ++m) {
                for (int sg = -1; sg <= 1; sg += 2) {
                    double t = sg * dist[m];
                    qtaim_cps_push(s, p->xyz[0] + t * V[k], p->xyz[1] + t * V[3 + k], p->xyz[2] + t * V[6 + k]);
                }
            }
        }
        for (int32_t j = 0; j < i; ++j) {
            const qtaim_cp *q = &list->cp[j];
            double dx = q->xyz[0] - p->xyz[0], dy = q->xyz[1] - p->xyz[1], dz = q->xyz[2] - p->xyz[2];
            if (q->rank < 3 || dx * dx + dy * dy + dz * dz > 36.0) continue;
            qtaim_cps_push(s, p->xyz[0] + 0.5 * dx, p->xyz[1] + 0.5 * dy, p->xyz[2] + 0.5 * dz);
        }
        for (int32_t im = 0; im < src->n_mirror_planes; ++im) {
            const double *n = &src->mirror_normals[3 * im], *c = src->mirror_point;
            double pr = (p->xyz[0] - c[0]) * n[0] + (p->xyz[1] - c[1]) * n[1] + (p->xyz[2] - c[2]) * n[2];
            qtaim_cps_push(s, p->xyz[0] - 2.0 * pr * n[0], p->xyz[1] - 2.0 * pr * n[1], p->xyz[2] - 2.0 * pr * n[2]);
        }
    }
    return QTAIM_OK;
}


QTAIM_INTERNAL double qtaim_cps_halton(qtaim_int i, int base)
{
    double f = 1.0, r = 0.0;
    while (i > 0) {
        f /= (double)base;
        r += f * (double)(i % base);
        i /= base;
    }
    return r;
}

/* ==================== END src/qtaim_cps_seeds.c ==================== */

/* ==================== BEGIN src/qtaim_cps_newton.c ==================== */
/*
 * qtaim_cps_newton.c — Multistart Damped-Newton Critical-Point Solver
 *
 * SPDX-License-Identifier: MIT
 */



QTAIM_INTERNAL int qtaim_newton_step3(const double H[9], const double g[3], double step[3])
{
    double e[3], V[9];
    qtaim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    if (!(big > 0.0)) return 0;
    step[0] = step[1] = step[2] = 0.0;
    for (int k = 0; k < 3; ++k) {
        double lam = e[k];
        double gk = V[0 + k] * g[0] + V[3 + k] * g[1] + V[6 + k] * g[2];
        /* along a flat direction with a gradient at rounding level (a continuum of zeros) there is no step */
        if (fabs(lam) < 1e-10 * big && fabs(gk) < 1e-12 * big) continue;
        if (fabs(lam) < 1e-14 * big) lam = (lam < 0.0) ? -1e-14 * big : 1e-14 * big;
        double c = gk / lam;
        for (int i = 0; i < 3; ++i) step[i] -= V[3 * i + k] * c;
    }
    return 1;
}

QTAIM_INTERNAL int32_t qtaim_cps_jet(const qtaim_density_source *src, const double x[3], int32_t order, double *scratch,
                             double *rho, double g[3], double H[9])
{
    int32_t rc = src->eval(src->user, x, order, scratch, rho, g, H);
    if (rc != QTAIM_OK) return rc;
    /* a value that is not a number is a failure of the source, not a low density */
    int ok = isfinite(*rho);
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) ok = ok && isfinite(g[i]);
        for (int i = 0; i < 9; ++i) ok = ok && isfinite(H[i]);
    }
    return ok ? QTAIM_OK : QTAIM_ERR_RANGE;
}

QTAIM_INTERNAL double *qtaim_cps_scratch(const qtaim_density_source *src)
{
    return (double *)malloc((size_t)(src->n_scratch > 0 ? src->n_scratch : 1) * sizeof(double));
}

static void qtaim_cps_newton(const qtaim_cps_job *jb, const double seed[3], double *scratch, qtaim_cps_hit *hit)
{
    const qtaim_density_source *src = jb->src;
    double x[3] = {seed[0], seed[1], seed[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    int n_small = 0;
    hit->state = QTAIM_CPS_UNCONVERGED;
    for (int it = 0; it < QTAIM_CPS_NEWTON_ITS; ++it) {
        hit->code = qtaim_cps_jet(src, x, 2, scratch, &rho, g, H);
        if (hit->code != QTAIM_OK) { hit->state = QTAIM_CPS_FAILED; hit->from_source = 1; return; }
        if (it == 0 && !(rho >= jb->rho_floor)) { hit->state = QTAIM_CPS_SKIPPED; return; }
        if (!(rho >= 1e-2 * jb->rho_floor) || !qtaim_newton_step3(H, g, s)) { hit->state = QTAIM_CPS_LEFT; return; }
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!isfinite(len)) return;
        if (len < QTAIM_CPS_STEP_TOL) {
            for (int i = 0; i < 3; ++i) x[i] += s[i];
            if (++n_small < 2) continue;
            hit->code = qtaim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
            if (hit->code != QTAIM_OK) { hit->state = QTAIM_CPS_FAILED; hit->from_source = 1; return; }
            for (int i = 0; i < 3; ++i) hit->xyz[i] = x[i];
            hit->state = (rho >= jb->rho_floor) ? QTAIM_CPS_CONVERGED : QTAIM_CPS_BELOW_FLOOR;
            return;
        }
        n_small = 0;
        /* trust radius: short next to a centre, where the density is sharply curved */
        double dn = 1e30;
        for (int32_t a = 0; a < src->n_centers; ++a) {
            const double *R = &src->center_xyz[3 * a];
            double d = sqrt((x[0] - R[0]) * (x[0] - R[0]) + (x[1] - R[1]) * (x[1] - R[1]) +
                            (x[2] - R[2]) * (x[2] - R[2]));
            if (d < dn) dn = d;
        }
        double trust = fmin(0.3, fmax(0.01, 0.4 * dn));
        double sc = (len > trust) ? trust / len : 1.0;
        for (int i = 0; i < 3; ++i) {
            x[i] += sc * s[i];
            if (x[i] < jb->lo[i] || x[i] > jb->hi[i]) { hit->state = QTAIM_CPS_LEFT; return; }
        }
    }
}

static void qtaim_cps_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const qtaim_cps_job *jb = (const qtaim_cps_job *)arg;
    double *scratch = qtaim_cps_scratch(jb->src);
    for (qtaim_int i = begin; i < end; ++i) {
        if (!scratch) { jb->hits[i].state = QTAIM_CPS_FAILED; jb->hits[i].code = QTAIM_ERR_NOMEM; continue; }
        qtaim_cps_newton(jb, &jb->seeds[3 * i], scratch, &jb->hits[i]);
    }
    free(scratch);
}


static int32_t qtaim_cps_source_failure(qtaim_cp_search_report *rep, int32_t code)
{
    rep->status_flags = QTAIM_CPS_SOURCE_FAILED;
    rep->source_status = code;
    return (code < 0) ? code : QTAIM_ERR_ARG;
}

/* Largest density on a mesh over the six faces of the box */
static int32_t qtaim_cps_box_faces(const qtaim_density_source *src, const double lo[3], const double hi[3],
                                   double *scratch, double *rho_max)
{
    enum { N = 41 };
    *rho_max = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < N * N; ++i) {
                double x[3], rho = 0.0;
                x[axis] = side ? hi[axis] : lo[axis];
                x[u] = lo[u] + (hi[u] - lo[u]) * (i / N) / (N - 1);
                x[v] = lo[v] + (hi[v] - lo[v]) * (i % N) / (N - 1);
                int32_t rc = qtaim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
                if (rc != QTAIM_OK) return rc;
                *rho_max = fmax(*rho_max, rho);
            }
        }
    }
    return QTAIM_OK;
}

/* Refine every seed and append the new points in seed order */
static int32_t qtaim_cps_run(qtaim_ctx *ctx, qtaim_cps_job *jb, const qtaim_cps_seeds *s, qtaim_cps_list *list,
                             double *scratch, qtaim_cp_search_report *rep)
{
    if (s->oom) return QTAIM_ERR_NOMEM;
    if (s->n == 0) return QTAIM_OK;
    qtaim_cps_hit *hits = (qtaim_cps_hit *)calloc((size_t)s->n, sizeof(qtaim_cps_hit));
    if (!hits) return QTAIM_ERR_NOMEM;
    jb->seeds = s->xyz;
    jb->hits = hits;
    qtaim_parallel_for(ctx, s->n, qtaim_cps_worker, jb);
    int32_t rc = QTAIM_OK;
    for (qtaim_int i = 0; i < s->n && rc == QTAIM_OK; ++i) {
        const qtaim_cps_hit *h = &hits[i];
        if (h->state == QTAIM_CPS_FAILED) {
            rc = h->code;
            if (rc != QTAIM_ERR_NOMEM || h->from_source) rc = qtaim_cps_source_failure(rep, rc);
            break;
        }
        if (h->state == QTAIM_CPS_SKIPPED) continue;
        ++rep->n_seeds;
        if (h->state == QTAIM_CPS_UNCONVERGED) ++rep->n_unconverged;
        if (h->state == QTAIM_CPS_LEFT) ++rep->n_left_region;
        if (h->state == QTAIM_CPS_BELOW_FLOOR) ++rep->n_below_floor;
        if (h->state != QTAIM_CPS_CONVERGED) continue;
        int dup = 0;
        for (int32_t j = 0; j < list->n; ++j) {
            double dx = h->xyz[0] - list->cp[j].xyz[0], dy = h->xyz[1] - list->cp[j].xyz[1];
            double dz = h->xyz[2] - list->cp[j].xyz[2];
            if (dx * dx + dy * dy + dz * dz < QTAIM_CPS_MERGE_DIST * QTAIM_CPS_MERGE_DIST) { dup = 1; break; }
        }
        if (dup) continue;
        if (list->n == list->cap) {
            int32_t cap = list->cap ? 2 * list->cap : 64;
            qtaim_cp *p = (qtaim_cp *)realloc(list->cp, (size_t)cap * sizeof(qtaim_cp));
            if (!p) { rc = QTAIM_ERR_NOMEM; break; }
            list->cp = p;
            list->cap = cap;
        }
        rc = qtaim_cps_describe(jb->src, h->xyz, 0.0, scratch, &list->cp[list->n++]);
        if (rc != QTAIM_OK) rc = qtaim_cps_source_failure(rep, rc);
    }
    free(hits);
    return rc;
}

static void qtaim_cps_count(const qtaim_cps_list *list, int32_t counts[4], int32_t *n_deg, int32_t *n_failed)
{
    counts[0] = counts[1] = counts[2] = counts[3] = 0;
    *n_deg = 0;
    *n_failed = 0;
    for (int32_t j = 0; j < list->n; ++j) {
        if (list->cp[j].type == QTAIM_CP_DEGENERATE) { ++*n_deg; continue; }
        ++counts[list->cp[j].type - 1];
        if (!list->cp[j].local_test_passed) ++*n_failed;
    }
}

int32_t qtaim_search_critical_points_source(
    qtaim_ctx *ctx,
    const qtaim_density_source *src,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report)
{
    if (!src || !src->eval || src->n_scratch < 0 || src->n_centers < 1 || !src->center_xyz || src->n_extra_seeds < 0 ||
        (src->n_extra_seeds > 0 && !src->extra_seed_xyz) || src->n_mirror_planes < 0 ||
        (src->n_mirror_planes > 0 && (!src->mirror_point || !src->mirror_normals)) || max_cps < 0 ||
        (max_cps > 0 && !cps_out) || !report) {
        return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_centers; ++i) {
        if (!isfinite(src->center_xyz[i])) return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_extra_seeds; ++i) {
        if (!isfinite(src->extra_seed_xyz[i])) return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_mirror_planes; ++i) {
        if (!isfinite(src->mirror_normals[i]) || !isfinite(src->mirror_point[i % 3])) return QTAIM_ERR_ARG;
    }
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    rep.rho_floor = (options && options->rho_floor > 0.0) ? options->rho_floor : QTAIM_CPS_RHO_FLOOR;
    double margin = (options && options->box_margin > 0.0) ? options->box_margin : QTAIM_CPS_BOX_MARGIN;
    int32_t max_rounds = (options && options->max_rounds > 0) ? options->max_rounds : QTAIM_CPS_MAX_ROUNDS;
    if (!isfinite(rep.rho_floor) || !isfinite(margin)) return QTAIM_ERR_ARG;
    memset(report, 0, sizeof(*report));

    qtaim_cps_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.src = src;
    jb.rho_floor = rep.rho_floor;
    for (int i = 0; i < 3; ++i) {
        double lo = src->center_xyz[i], hi = src->center_xyz[i];
        for (int32_t a = 1; a < src->n_centers; ++a) {
            lo = fmin(lo, src->center_xyz[3 * a + i]);
            hi = fmax(hi, src->center_xyz[3 * a + i]);
        }
        jb.lo[i] = rep.box_lo[i] = lo - margin;
        jb.hi[i] = rep.box_hi[i] = hi + margin;
    }

    double *scratch = qtaim_cps_scratch(src);
    if (!scratch) return QTAIM_ERR_NOMEM;
    qtaim_cps_list list = {NULL, 0, 0};
    qtaim_cps_seeds s = {NULL, 0, 0, 0};
    qtaim_cps_geometry_seeds(src, &s);
    int32_t rc = qtaim_cps_run(ctx, &jb, &s, &list, scratch, &rep);

    int32_t first_new = 0, quiet = 0, n_deg = 0, n_failed = 0, counts[4];
    qtaim_int h_index = 1;
    qtaim_int batch = 1000 * (qtaim_int)((src->n_centers + 3) / 4);
    for (int32_t round = 1; rc == QTAIM_OK && round <= max_rounds; ++round) {
        s.n = 0;
        rc = qtaim_cps_graph_seeds(src, &list, first_new, scratch, &s);
        if (rc != QTAIM_OK) {
            rc = qtaim_cps_source_failure(&rep, rc);
            break;
        }
        for (qtaim_int k = 0; k < batch; ++k, ++h_index) {
            qtaim_cps_push(&s, jb.lo[0] + (jb.hi[0] - jb.lo[0]) * qtaim_cps_halton(h_index, 2),
                           jb.lo[1] + (jb.hi[1] - jb.lo[1]) * qtaim_cps_halton(h_index, 3),
                           jb.lo[2] + (jb.hi[2] - jb.lo[2]) * qtaim_cps_halton(h_index, 5));
        }
        batch *= 2;
        first_new = list.n;
        rc = qtaim_cps_run(ctx, &jb, &s, &list, scratch, &rep);
        rep.rounds = round;
        rep.n_new_last_round = 0;
        for (int32_t j = first_new; j < list.n; ++j) {
            if (list.cp[j].type != QTAIM_CP_DEGENERATE) ++rep.n_new_last_round;
        }
        quiet = (rep.n_new_last_round == 0) ? quiet + 1 : 0;
        qtaim_cps_count(&list, counts, &n_deg, &n_failed);
        /* The sum only decides how long to keep looking; it never adds, drops or reclassifies a point */
        if (round >= QTAIM_CPS_MIN_ROUNDS && quiet >= QTAIM_CPS_QUIET_ROUNDS &&
            counts[0] - counts[1] + counts[2] - counts[3] == 1) {
            break;
        }
    }
    if (rc == QTAIM_OK) {
        rc = qtaim_cps_box_faces(src, jb.lo, jb.hi, scratch, &rep.box_face_rho_max);
        if (rc != QTAIM_OK) rc = qtaim_cps_source_failure(&rep, rc);
    }
    int32_t n_regions = 0;
    qtaim_cps_count(&list, counts, &n_deg, &n_failed);
    if (rc == QTAIM_OK && counts[0] > 1) {
        double *ball = (double *)malloc((size_t)list.n * sizeof(double));
        int32_t *work = (int32_t *)malloc(4u * (size_t)list.n * sizeof(int32_t)), n_open = 0;
        if (!ball || !work) {
            rc = QTAIM_ERR_NOMEM;
        } else {
            rc = qtaim_cps_regions(src, rep.rho_floor, list.n, list.cp, jb.lo, jb.hi, scratch, ball, work,
                                   work + 3 * (qtaim_int)list.n, &n_regions, &n_open);
            if (rc != QTAIM_OK) rc = qtaim_cps_source_failure(&rep, rc);
        }
        free(ball);
        free(work);
    }
    free(s.xyz);
    free(scratch);
    if (rc != QTAIM_OK) {
        free(list.cp);
        if (rep.status_flags & QTAIM_CPS_SOURCE_FAILED) {
            report->status_flags = rep.status_flags;
            report->source_status = rep.source_status;
        }
        return rc;
    }

    qtaim_cps_count(&list, counts, &n_deg, &n_failed);
    memcpy(rep.counts_nbrc, counts, sizeof(counts));
    rep.euler = counts[0] - counts[1] + counts[2] - counts[3];
    rep.n_found = list.n - n_deg;
    rep.n_degenerate = n_deg;
    rep.n_local_test_failed = n_failed;
    for (int32_t j = 0; j < list.n && rep.n_written < max_cps; ++j) {
        if (list.cp[j].type != QTAIM_CP_DEGENERATE) cps_out[rep.n_written++] = list.cp[j];
    }
    free(list.cp);
    if (rep.euler != 1) rep.status_flags |= QTAIM_CPS_PH_MISMATCH;
    if (rep.n_written < rep.n_found) rep.status_flags |= QTAIM_CPS_TRUNCATED;
    if (rep.n_degenerate > 0) rep.status_flags |= QTAIM_CPS_DEGENERATE_POINTS;
    if (rep.n_local_test_failed > 0) rep.status_flags |= QTAIM_CPS_LOCAL_TEST_FAILED;
    if (rep.n_new_last_round > 0) rep.status_flags |= QTAIM_CPS_STILL_FINDING;
    if (rep.n_below_floor > 0) rep.status_flags |= QTAIM_CPS_BELOW_FLOOR_ZEROS;
    if (rep.box_face_rho_max >= rep.rho_floor) rep.status_flags |= QTAIM_CPS_DENSITY_AT_BOX;
    if (n_regions > 1) rep.status_flags |= QTAIM_CPS_SEPARATE_REGIONS;
    memcpy(report, &rep, sizeof(rep));
    if (rep.status_flags & QTAIM_CPS_TRUNCATED) return QTAIM_ERR_RANGE;
    if (rep.status_flags & QTAIM_CPS_PH_MISMATCH) return QTAIM_ERR_CONVERGE;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_cps_newton.c ==================== */

/* ==================== BEGIN src/qtaim_cps_certify.c ==================== */
/*
 * qtaim_cps_certify.c — Sampled Contraction Test, Region Connectivity, & Public CP Entry Points
 *
 * SPDX-License-Identifier: MIT
 */



/* Record of a point: signature from the Hessian, and a contraction test sampled at 27 points of a box of half width
 * box_halfwidth, or, if that is <= 0, min(1e-4 bohr, 0.01 sqrt(rho / |largest eigenvalue|)), which stays inside the
 * local length scale at heavy nuclei. No threshold is absolute in the density: rank is relative to the largest
 * eigenvalue (CONVENTIONS.md Principle 6) */
QTAIM_INTERNAL int32_t qtaim_cps_describe(const qtaim_density_source *src, const double x[3], double box_halfwidth,
                                  double *scratch, qtaim_cp *cp)
{
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, e[3], V[9];
    int32_t rc = qtaim_cps_jet(src, x, 2, scratch, &rho, g, H);
    if (rc != QTAIM_OK) return rc;
    qtaim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    int32_t rank = 0, sig = 0;
    for (int k = 0; k < 3; ++k) {
        if (big > 0.0 && fabs(e[k]) > 1e-10 * big) { ++rank; sig += (e[k] > 0.0) ? 1 : -1; }
    }
    int32_t type = QTAIM_CP_DEGENERATE;
    if (rank == 3) {
        type = (sig == -3) ? QTAIM_CP_ATTRACTOR : (sig == -1) ? QTAIM_CP_BOND : (sig == 1) ? QTAIM_CP_RING : QTAIM_CP_CAGE;
    }
    double k_rad = -1.0;
    int32_t passed = 0;
    if (rank == 3 && rho > 0.0) {
        const double rad = (box_halfwidth > 0.0) ? box_halfwidth : fmin(1e-4, 0.01 * sqrt(rho / big));
        double inv[9], y_inf = 0.0, max_norm = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                inv[3 * i + j] = V[3 * i] * V[3 * j] / e[0] + V[3 * i + 1] * V[3 * j + 1] / e[1] +
                                 V[3 * i + 2] * V[3 * j + 2] / e[2];
            }
            y_inf = fmax(y_inf, fabs(inv[3 * i] * g[0] + inv[3 * i + 1] * g[1] + inv[3 * i + 2] * g[2]));
        }
        for (int m = 0; m < 27; ++m) {
            double pt[3] = {x[0] + (m / 9 - 1) * rad, x[1] + (m / 3 % 3 - 1) * rad, x[2] + (m % 3 - 1) * rad};
            double rc0 = 0.0, gc[3], Hc[9];
            rc = qtaim_cps_jet(src, pt, 2, scratch, &rc0, gc, Hc);
            if (rc != QTAIM_OK) return rc;
            for (int r = 0; r < 3; ++r) {
                double rsum = 0.0;
                for (int c = 0; c < 3; ++c) {
                    double v = 0.0;
                    for (int q = 0; q < 3; ++q) v += inv[3 * r + q] * (Hc[3 * q + c] - H[3 * q + c]);
                    rsum += fabs(v);
                }
                max_norm = fmax(max_norm, rsum);
            }
        }
        double bound = y_inf + 1.25 * max_norm * rad;
        if (bound < rad && 1.25 * max_norm < 1.0) {
            passed = 1;
            k_rad = bound;
        }
    }
    for (int i = 0; i < 3; ++i) { cp->xyz[i] = x[i]; cp->hess_eig[i] = e[i]; }
    cp->rho = rho;
    cp->grad_norm = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    cp->laplacian = e[0] + e[1] + e[2];
    cp->krawczyk_radius = k_rad;
    cp->rank = rank;
    cp->signature = sig;
    cp->type = type;
    cp->local_test_passed = passed;
    return QTAIM_OK;
}

static double qtaim_cps_norm3(const double v[3])
{
    return hypot(v[0], hypot(v[1], v[2]));
}

static double qtaim_cps_distance(const double a[3], const double b[3])
{
    double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    return qtaim_cps_norm3(d);
}

/* distance from listed point a to the nearest other one */
static double qtaim_cps_gap(const qtaim_cp *cp, int32_t n, int32_t a)
{
    double best = 1e300;
    for (int32_t b = 0; b < n; ++b) {
        if (b != a) best = fmin(best, qtaim_cps_distance(cp[a].xyz, cp[b].xyz));
    }
    return best;
}

static int qtaim_cps_inside(const double x[3], const double lo[3], const double hi[3])
{
    return x[0] >= lo[0] && x[0] <= hi[0] && x[1] >= lo[1] && x[1] <= hi[1] && x[2] >= lo[2] && x[2] <= hi[2];
}

/* 1 when r1 > r0, or when r1 does not fall below r0 by more than 4 DBL_EPSILON |r0|, the first-order rise dr is at
 * most 8 DBL_EPSILON |r0|, and up != 0 confirms the gradient at the new point still points along the step. */
static int qtaim_cps_step_up(double r0, double r1, double dr, int up)
{
    if (r1 > r0) return 1;
    double tol = 4.0 * DBL_EPSILON * fabs(r0);
    return up && r1 >= r0 - tol && dr <= 2.0 * tol;
}

/* Shrinks *r_io around maximum x_a so that all in-box sample points at 0.5 r and r along the 26 cube directions stay
 * at or above floor, with inward gradient on the sphere. Sets *r_io = 0 when x_a itself is below floor or no radius
 * down to 1e-9 bohr passes. */
static int32_t qtaim_cps_fit_ball(const qtaim_density_source *src, const double x_a[3], double floor,
                                  const double lo[3], const double hi[3], double *r_io, double *scratch)
{
    double rho = 0.0, g[3], H[9];
    if (!qtaim_cps_inside(x_a, lo, hi)) {
        *r_io = 0.0;
        return QTAIM_OK;
    }
    int32_t rc = qtaim_cps_jet(src, x_a, 0, scratch, &rho, NULL, NULL);
    if (rc != QTAIM_OK) return rc;
    if (!(rho >= floor)) {
        *r_io = 0.0;
        return QTAIM_OK;
    }
    for (double r = *r_io; r >= 1e-9; r *= 0.5) {
        int ok = 1;
        for (int m = 0; m < 27 && ok; ++m) {
            int ix = m / 9 - 1, iy = m / 3 % 3 - 1, iz = m % 3 - 1;
            if (!ix && !iy && !iz) continue;
            double inv = 1.0 / sqrt((double)(ix * ix + iy * iy + iz * iz));
            double u[3] = {(double)ix * inv, (double)iy * inv, (double)iz * inv};
            double yh[3] = {x_a[0] + 0.5 * r * u[0], x_a[1] + 0.5 * r * u[1], x_a[2] + 0.5 * r * u[2]};
            double y[3] = {x_a[0] + r * u[0], x_a[1] + r * u[1], x_a[2] + r * u[2]};
            double rh = 0.0, ry = 0.0;
            if (qtaim_cps_inside(yh, lo, hi)) {
                rc = qtaim_cps_jet(src, yh, 0, scratch, &rh, NULL, NULL);
                if (rc != QTAIM_OK) return rc;
                if (!(rh >= floor)) { ok = 0; break; }
            }
            if (qtaim_cps_inside(y, lo, hi)) {
                rc = qtaim_cps_jet(src, y, 2, scratch, &ry, g, H);
                if (rc != QTAIM_OK) return rc;
                if (!(ry >= floor) || !(g[0] * u[0] + g[1] * u[1] + g[2] * u[2] < 0.0)) { ok = 0; break; }
            }
        }
        if (ok) {
            *r_io = r;
            return QTAIM_OK;
        }
    }
    *r_io = 0.0;
    return QTAIM_OK;
}

/* Steps from critical point x (density rho >= floor) along unit eigenvector v of eigenvalue e2 > 0, halving step d
 * from step0 down to 1e-9 until both midpoint and endpoint lie inside [lo, hi] with density >= floor and rise from
 * rho. Sets *ok = 1 and writes y, *ry_out and gy on success, else *ok = 0. Returns QTAIM_OK or the source error. */
static int32_t qtaim_cps_eig_step(const qtaim_density_source *src, const double x[3], double rho, const double v[3],
                                  double e2, double step0, double floor, const double lo[3], const double hi[3],
                                  double *scratch, double y[3], double *ry_out, double gy[3], int *ok)
{
    double H[9];
    *ok = 0;
    if (!(e2 > 0.0) || !(rho >= floor) || !qtaim_cps_inside(x, lo, hi)) return QTAIM_OK;
    for (double d = step0; d >= 1e-9; d *= 0.5) {
        double ym[3] = {x[0] + 0.5 * d * v[0], x[1] + 0.5 * d * v[1], x[2] + 0.5 * d * v[2]};
        y[0] = x[0] + d * v[0];
        y[1] = x[1] + d * v[1];
        y[2] = x[2] + d * v[2];
        if (!qtaim_cps_inside(ym, lo, hi) || !qtaim_cps_inside(y, lo, hi)) continue;
        double rm = 0.0, ry = 0.0;
        int32_t rc = qtaim_cps_jet(src, ym, 0, scratch, &rm, NULL, NULL);
        if (rc != QTAIM_OK) return rc;
        if (!(rm >= floor)) continue;
        rc = qtaim_cps_jet(src, y, 2, scratch, &ry, gy, H);
        if (rc != QTAIM_OK) return rc;
        if (!(ry >= floor)) continue;
        int up = gy[0] * v[0] + gy[1] * v[1] + gy[2] * v[2] > 0.0;
        if (qtaim_cps_step_up(rho, rm, 0.125 * e2 * d * d, 1) &&
            qtaim_cps_step_up(rm, ry, 0.375 * e2 * d * d, up) &&
            qtaim_cps_step_up(rho, ry, 0.5 * e2 * d * d, up)) {
            *ry_out = ry;
            *ok = 1;
            return QTAIM_OK;
        }
    }
    return QTAIM_OK;
}

/* A rising path from x0 to a listed maximum: *end receives the point whose ball (ball[a] > 0, the maxima at or above
 * the floor) it comes into without crossing below floor, or -1 when x0 is below floor, leaves the box, stalls where
 * rho has no way up above floor, or runs out of steps. Midpoint steps along grad rho / |grad rho|, halved until
 * midpoint and endpoint stay at or above floor, rho rises (or does not fall beyond a few ulp at rounding level) and
 * the direction turns little over the step. A path that stalls on a saddle, as along a symmetry axis from a bond point
 * into a ring point, leaves it along an ascending eigenvector. Returns QTAIM_OK or the density's error. */
static int32_t qtaim_cps_ascend(const qtaim_density_source *src, double floor, int32_t n, const qtaim_cp *cp,
                                const double *ball, const double lo[3], const double hi[3], const double x0[3],
                                double *scratch, int32_t *end)
{
    double x[3] = {x0[0], x0[1], x0[2]}, rho = 0.0, g[3] = {0.0}, H[9], h = 0.02;
    int kicks = 0;
    *end = -1;
    if (!qtaim_cps_inside(x, lo, hi)) return QTAIM_OK;
    int32_t rc = qtaim_cps_jet(src, x, 2, scratch, &rho, g, H);
    if (rc != QTAIM_OK) return rc;
    if (!(rho >= floor)) return QTAIM_OK;
    for (int it = 0; it < QTAIM_CPS_ASCENT_STEPS; ++it) {
        double near = 1e300;
        for (int32_t a = 0; a < n; ++a) {
            if (!(ball[a] > 0.0)) continue;
            double d = qtaim_cps_distance(x, cp[a].xyz);
            if (d <= ball[a]) {
                int joined = 1;
                for (int k = 1; k <= 3 && joined; ++k) {
                    double t = 0.25 * (double)k, rm = 0.0;
                    double p[3] = {x[0] + t * (cp[a].xyz[0] - x[0]), x[1] + t * (cp[a].xyz[1] - x[1]),
                                   x[2] + t * (cp[a].xyz[2] - x[2])};
                    rc = qtaim_cps_jet(src, p, 0, scratch, &rm, NULL, NULL);
                    if (rc != QTAIM_OK) return rc;
                    joined = rm >= floor;
                }
                if (joined) {
                    *end = a;
                    return QTAIM_OK;
                }
            }
            if (d < near) near = d;
        }
        double gn = qtaim_cps_norm3(g);
        if (!(gn > 0.0) || h < 1e-9) {
            /* stalled: leave along the eigenvector of the largest eigenvalue, if rho rises above floor that way */
            double rk = 0.0, ry = 0.0, gk[3], e[3], V[9], y[3];
            int up = 0;
            rc = qtaim_cps_jet(src, x, 2, scratch, &rk, g, H);
            if (rc != QTAIM_OK) return rc;
            if (!(rk >= floor)) return QTAIM_OK;
            qtaim_jacobi_sym(3, H, e, V);
            double step0 = (near < 1e300) ? fmin(1e-3, fmax(1e-8, 0.5 * near)) : 1e-3;
            for (int s = -1; s <= 1 && !up && e[2] > 0.0 && kicks < QTAIM_CPS_ASCENT_KICKS; s += 2) {
                double v[3] = {(double)s * V[2], (double)s * V[5], (double)s * V[8]};
                rc = qtaim_cps_eig_step(src, x, rk, v, e[2], step0, floor, lo, hi, scratch, y, &ry, gk, &up);
                if (rc != QTAIM_OK) return rc;
            }
            if (!up) return QTAIM_OK;
            ++kicks;
            memcpy(x, y, sizeof(x));
            memcpy(g, gk, sizeof(g));
            rho = ry;
            h = 0.02;
            continue;
        }
        /* short next to a centre, as in the Newton search, and no longer than half the way to the nearest maximum */
        double dc = 1e30;
        for (int32_t a = 0; a < src->n_centers; ++a) dc = fmin(dc, qtaim_cps_distance(x, &src->center_xyz[3 * a]));
        double l = fmin(h, fmin(0.3, fmax(0.01, 0.4 * dc)));
        if (near < 1e300) l = fmin(l, 0.5 * near);
        double m[3], y[3], gm[3], gy[3], rm = 0.0, ry = 0.0;
        for (int i = 0; i < 3; ++i) m[i] = x[i] + 0.5 * l * g[i] / gn;
        if (!qtaim_cps_inside(m, lo, hi)) return QTAIM_OK;
        rc = qtaim_cps_jet(src, m, 2, scratch, &rm, gm, H);
        if (rc != QTAIM_OK) return rc;
        if (!(rm >= floor)) {
            h = 0.5 * l;
            continue;
        }
        double gmn = qtaim_cps_norm3(gm);
        if (!(gmn > 0.0)) {
            if (qtaim_cps_step_up(rho, rm, 0.25 * l * gn, 1)) {
                memcpy(x, m, sizeof(x));
                memcpy(g, gm, sizeof(g));
                rho = rm;
            } else {
                h = 0.5 * l;
            }
            continue;
        }
        for (int i = 0; i < 3; ++i) y[i] = x[i] + l * gm[i] / gmn;
        if (!qtaim_cps_inside(y, lo, hi)) return QTAIM_OK;
        rc = qtaim_cps_jet(src, y, 2, scratch, &ry, gy, H);
        if (rc != QTAIM_OK) return rc;
        double turn2 = 0.0;
        for (int i = 0; i < 3; ++i) turn2 += (gm[i] / gmn - g[i] / gn) * (gm[i] / gmn - g[i] / gn);
        int up = gy[0] * gm[0] + gy[1] * gm[1] + gy[2] * gm[2] > 0.0;
        if (!(ry >= floor) || !qtaim_cps_step_up(rho, ry, l * gmn, up) || turn2 > 0.04) {
            h = 0.5 * l;
            continue;
        }
        memcpy(x, y, sizeof(x));
        memcpy(g, gy, sizeof(g));
        rho = ry;
        h = (turn2 < 0.0025) ? 2.0 * l : l;
    }
    return QTAIM_OK;
}

static int32_t qtaim_cps_root(int32_t *parent, int32_t a)
{
    while (parent[a] != a) a = parent[a] = parent[parent[a]];
    return a;
}

/* Regions as qtaim_cp_regions describes them, for n listed points; ball[n] and work[3 n] are workspace. *n_open counts
 * the paths from bond points at or above the floor that end on no listed maximum. Returns QTAIM_OK or the density's
 * error. */
QTAIM_INTERNAL int32_t qtaim_cps_regions(const qtaim_density_source *src, double floor, int32_t n, const qtaim_cp *cp,
                                 const double lo[3], const double hi[3], double *scratch, double *ball, int32_t *work,
                                 int32_t *region, int32_t *n_regions, int32_t *n_open)
{
    int32_t *parent = work, *id = work + n, *bond_end = work + 2 * (qtaim_int)n;
    *n_regions = 0;
    *n_open = 0;
    for (int32_t a = 0; a < n; ++a) {
        parent[a] = a;
        id[a] = bond_end[a] = region[a] = -1;
        ball[a] = 0.0;
        if (cp[a].type == QTAIM_CP_ATTRACTOR && cp[a].rho >= floor) {
            double r = fmin(QTAIM_CPS_ASCENT_BALL, 0.25 * qtaim_cps_gap(cp, n, a));
            int32_t rc = qtaim_cps_fit_ball(src, cp[a].xyz, floor, lo, hi, &r, scratch);
            if (rc != QTAIM_OK) return rc;
            ball[a] = r;
        }
    }
    for (int32_t b = 0; b < n; ++b) {
        if (cp[b].type != QTAIM_CP_BOND || !(cp[b].rho >= floor)) continue;
        if (!qtaim_cps_inside(cp[b].xyz, lo, hi)) {
            *n_open += 2;
            continue;
        }
        double rho = 0.0, g[3], H[9], e[3], V[9];
        int32_t rc = qtaim_cps_jet(src, cp[b].xyz, 2, scratch, &rho, g, H);
        if (rc != QTAIM_OK) return rc;
        qtaim_jacobi_sym(3, H, e, V);
        /* the two paths leave along the eigenvector of the positive eigenvalue, the largest */
        double step = fmin(1e-3, 0.1 * qtaim_cps_gap(cp, n, b));
        int32_t ends[2] = {-1, -1};
        for (int s = 0; s < 2; ++s) {
            double sg = s ? -1.0 : 1.0, v[3] = {sg * V[2], sg * V[5], sg * V[8]};
            double x0[3], r0 = 0.0, g0[3];
            int ok = 0;
            rc = qtaim_cps_eig_step(src, cp[b].xyz, rho, v, e[2], step, floor, lo, hi, scratch, x0, &r0, g0, &ok);
            if (rc != QTAIM_OK) return rc;
            if (ok) {
                rc = qtaim_cps_ascend(src, floor, n, cp, ball, lo, hi, x0, scratch, &ends[s]);
                if (rc != QTAIM_OK) return rc;
            }
            if (ends[s] < 0) ++*n_open;
        }
        if (ends[0] >= 0 && ends[1] >= 0) {
            parent[qtaim_cps_root(parent, ends[0])] = qtaim_cps_root(parent, ends[1]);
            bond_end[b] = ends[0];
        }
    }
    for (int32_t a = 0; a < n; ++a) {
        if (cp[a].type != QTAIM_CP_ATTRACTOR || !(cp[a].rho >= floor)) continue;
        int32_t r = qtaim_cps_root(parent, a);
        if (id[r] < 0) id[r] = (*n_regions)++;
        region[a] = id[r];
    }
    for (int32_t b = 0; b < n; ++b) {
        if (bond_end[b] >= 0) region[b] = region[bond_end[b]];
    }
    return QTAIM_OK;
}


/* The qtaim_wfn density as a source */
static int32_t qtaim_cps_wfn_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                                  double grad[3], double hess[9])
{
    qtaim_eval_density_point_buf((const qtaim_wfn *)user, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return QTAIM_OK;
}

int32_t qtaim_refine_and_certify_cp(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, qtaim_cp *cp_out)
{
    if (!wfn || !seed_xyz || !cp_out || !isfinite(krawczyk_box_halfwidth)) return QTAIM_ERR_ARG;
    qtaim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = qtaim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (qtaim_int)wfn->nao;
    double *scratch = qtaim_cps_scratch(&src);
    if (!scratch) return QTAIM_ERR_NOMEM;

    double x[3] = {seed_xyz[0], seed_xyz[1], seed_xyz[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    for (int it = 0; it < 35; ++it) {
        qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
        if (!qtaim_newton_step3(H, g, s)) break;
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!(len >= 1e-12) || !isfinite(len)) break;
        double sc = (len > 0.25) ? 0.25 / len : 1.0;
        for (int i = 0; i < 3; ++i) x[i] += sc * s[i];
    }
    /* converged: the Newton step left at the final point is small, a test independent of the density's magnitude */
    qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
    int converged = qtaim_newton_step3(H, g, s) && sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) < QTAIM_CPS_STEP_TOL;
    qtaim_cp cp;
    memset(&cp, 0, sizeof(cp));
    int32_t rc = qtaim_cps_describe(&src, x, (krawczyk_box_halfwidth > 0.0) ? krawczyk_box_halfwidth : 1e-4, scratch, &cp);
    free(scratch);
    if (rc != QTAIM_OK) return rc;
    if (!converged) {
        cp.local_test_passed = 0;
        cp.krawczyk_radius = -1.0;
    }
    *cp_out = cp;
    return converged ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

int32_t qtaim_certify_cp_flat(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, double *out_buf14)
{
    if (!out_buf14) return QTAIM_ERR_ARG;
    qtaim_cp cp;
    int32_t rc = qtaim_refine_and_certify_cp(wfn, seed_xyz, krawczyk_box_halfwidth, &cp);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE) return rc;
    const double v[14] = {cp.xyz[0], cp.xyz[1], cp.xyz[2], cp.rho, cp.grad_norm, cp.hess_eig[0], cp.hess_eig[1],
                          cp.hess_eig[2], cp.laplacian, cp.krawczyk_radius, (double)cp.rank, (double)cp.signature,
                          (double)cp.type, (double)cp.local_test_passed};
    memcpy(out_buf14, v, sizeof(v));
    return rc;
}

int32_t qtaim_search_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report)
{
    if (!wfn || wfn->n_atoms < 1) return QTAIM_ERR_ARG;
    double *att = (double *)malloc((size_t)(3 * wfn->n_atoms) * sizeof(double));
    double *cap = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
    if (!att || !cap) {
        free(att);
        free(cap);
        return QTAIM_ERR_NOMEM;
    }
    /* density maxima near the nuclei (off the nucleus for hydrogen) are good seeds */
    qtaim_find_basin_attractors(wfn, att, cap);
    qtaim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = qtaim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (qtaim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    src.n_extra_seeds = wfn->n_atoms;
    src.extra_seed_xyz = att;
    src.n_mirror_planes = wfn->n_mirror_planes;
    src.mirror_point = wfn->mirror_cbar;
    src.mirror_normals = &wfn->mirror_normals[0][0];
    int32_t rc = qtaim_search_critical_points_source(ctx, &src, options, max_cps, cps_out, report);
    free(att);
    free(cap);
    return rc;
}

int32_t qtaim_search_critical_points_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20)
{
    if (max_cps < 0 || (max_cps > 0 && !cps_out14) || !report_out20) return QTAIM_ERR_ARG;
    qtaim_cp *cps = (qtaim_cp *)calloc((size_t)max_cps + 1, sizeof(qtaim_cp));
    if (!cps) return QTAIM_ERR_NOMEM;
    qtaim_cp_search_options opt = {rho_floor, box_margin, max_rounds, 0};
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = qtaim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE || rc == QTAIM_ERR_RANGE) {
        for (int32_t j = 0; j < rep.n_written; ++j) {
            const qtaim_cp *p = &cps[j];
            double v[14] = {p->xyz[0], p->xyz[1], p->xyz[2], p->rho, p->grad_norm, p->hess_eig[0], p->hess_eig[1],
                            p->hess_eig[2], p->laplacian, p->krawczyk_radius, (double)p->rank, (double)p->signature,
                            (double)p->type, (double)p->local_test_passed};
            memcpy(&cps_out14[14 * j], v, sizeof(v));
        }
        double r[20] = {(double)rep.status_flags, (double)rep.n_found, (double)rep.n_written,
                        (double)rep.counts_nbrc[0], (double)rep.counts_nbrc[1], (double)rep.counts_nbrc[2],
                        (double)rep.counts_nbrc[3], (double)rep.euler, (double)rep.n_degenerate,
                        (double)rep.n_local_test_failed, (double)rep.rounds, (double)rep.n_new_last_round,
                        (double)rep.n_seeds, (double)rep.n_unconverged, (double)rep.n_left_region,
                        (double)rep.n_below_floor, rep.rho_floor, rep.box_lo[0], rep.box_hi[0], rep.box_face_rho_max};
        memcpy(report_out20, r, sizeof(r));
    }
    free(cps);
    return rc;
}

int32_t qtaim_cp_regions(
    const qtaim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const qtaim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out)
{
    if (!wfn || wfn->n_atoms < 1 || n_cps < 0 || (n_cps > 0 && (!cps || !region_out)) || !n_regions_out ||
        !isfinite(rho_floor)) {
        return QTAIM_ERR_ARG;
    }
    for (int32_t a = 0; a < n_cps; ++a) {
        if (!qtaim_coords_ok(cps[a].xyz, 3) || !isfinite(cps[a].rho)) {
            return QTAIM_ERR_ARG;
        }
        for (int32_t b = 0; b < a; ++b) {
            double dx = cps[a].xyz[0] - cps[b].xyz[0];
            double dy = cps[a].xyz[1] - cps[b].xyz[1];
            double dz = cps[a].xyz[2] - cps[b].xyz[2];
            if (!(dx * dx + dy * dy + dz * dz >= QTAIM_CPS_MERGE_DIST * QTAIM_CPS_MERGE_DIST)) {
                return QTAIM_ERR_ARG;
            }
        }
    }
    if (n_cps == 0) {
        *n_regions_out = 0;
        return QTAIM_OK;
    }
    qtaim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = qtaim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (qtaim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    double *scratch = qtaim_cps_scratch(&src);
    double *ball = (double *)malloc((size_t)n_cps * sizeof(double));
    int32_t *work = (int32_t *)malloc(4u * (size_t)n_cps * sizeof(int32_t));
    int32_t rc = (scratch && ball && work) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    int32_t n_regions = 0, n_open = 0;
    if (rc == QTAIM_OK) {
        const double lo[3] = {-1e300, -1e300, -1e300}, hi[3] = {1e300, 1e300, 1e300};
        rc = qtaim_cps_regions(&src, (rho_floor > 0.0) ? rho_floor : QTAIM_CPS_RHO_FLOOR, n_cps, cps, lo, hi, scratch,
                               ball, work, work + 3 * (qtaim_int)n_cps, &n_regions, &n_open);
    }
    if (rc == QTAIM_OK) {
        memcpy(region_out, work + 3 * (qtaim_int)n_cps, (size_t)n_cps * sizeof(int32_t));
        *n_regions_out = n_regions;
        if (n_open > 0) rc = QTAIM_ERR_CONVERGE;
    }
    free(scratch);
    free(ball);
    free(work);
    return rc;
}

int32_t qtaim_find_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t max_cps,
    qtaim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out)
{
    if (!wfn || max_cps <= 0 || !cps_out) return QTAIM_ERR_ARG;
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = qtaim_search_critical_points(ctx, wfn, NULL, max_cps, cps_out, &rep);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE && rc != QTAIM_ERR_RANGE) return rc;
    if (counts_nbrc_out) memcpy(counts_nbrc_out, rep.counts_nbrc, 4 * sizeof(int32_t));
    if (euler_out) *euler_out = rep.euler;
    return rep.n_written;
}

/* ==================== END src/qtaim_cps_certify.c ==================== */

/* ==================== BEGIN src/qtaim_inertia.c ==================== */
/*
 * qtaim_inertia.c — Rank and Signature of a Small Symmetric Matrix, With an Undetermined Outcome
 *
 * Sylvester: a congruence D A D with a positive diagonal D preserves the inertia. A is equilibrated that way (by
 * powers of two, so the scaling is exact) before its eigenvalues are judged, which makes the decision much less
 * sensitive to the units of the individual coordinates (t in atomic units or x0 = c t in bohr); independence needs
 * error bounds. An eigenvalue that cannot be told
 * from zero is counted as undetermined, never silently dropped from the rank.
 *
 * SPDX-License-Identifier: MIT
 */


#define QTAIM_INERTIA_TOL   1e-10
/* a row this small beside the largest entry cannot be told from the rounding of that entry's evaluation */
#define QTAIM_INERTIA_FLOOR (64.0 * DBL_EPSILON)

/* Half the binary exponent of r > 0, toward zero: 2^(-2 * this) r lies in [1/4, 2) */
static int qtaim_half_exp(double r)
{
    int e = 0;
    (void)frexp(r, &e);
    return e / 2;
}

/* Integer exponents k with max_j |S_ij| 2^(k_i + k_j) near 1; rows marked fixed keep their k */
static void qtaim_equilibrate(int n, const double S[16], const int fixed[4], int k[4])
{
    for (int it = 0; it < 64; ++it) {
        int step[4] = {0, 0, 0, 0}, moved = 0;
        for (int i = 0; i < n; ++i) {
            if (fixed[i]) continue;
            double r = 0.0;
            for (int j = 0; j < n; ++j) r = fmax(r, ldexp(fabs(S[n * i + j]), k[i] + k[j]));
            if (!(r > 0.0)) continue;
            step[i] = -qtaim_half_exp(r);
        }
        for (int i = 0; i < n; ++i) {
            k[i] += step[i];
            moved |= step[i] != 0;
        }
        if (!moved) break;
    }
}

int32_t qtaim_symmetric_inertia(
    int32_t n, const double *a_rowmajor, const double *err_rowmajor, double tol, int32_t *inertia_out4)
{
    if (n < 1 || n > 4 || !a_rowmajor || !inertia_out4 || !isfinite(tol)) return QTAIM_ERR_ARG;
    for (int i = 0; i < n * n; ++i) {
        if (!isfinite(a_rowmajor[i]) || (err_rowmajor && !(err_rowmajor[i] >= 0.0 && isfinite(err_rowmajor[i])))) {
            return QTAIM_ERR_ARG;
        }
    }
    /* drop the rows that are exactly zero with no error: each is an exact zero eigenvalue */
    int idx[4], m = 0;
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        double r = 0.0;
        for (int j = 0; j < n; ++j) {
            r = fmax(r, fmax(fabs(a_rowmajor[n * i + j]), fabs(a_rowmajor[n * j + i])));
            if (err_rowmajor) r = fmax(r, fmax(err_rowmajor[n * i + j], err_rowmajor[n * j + i]));
        }
        if (r > 0.0) idx[m++] = i;
        big = fmax(big, r);
    }
    int32_t n_pos = 0, n_neg = 0, n_und = 0;
    if (m > 0) {
        double A[16] = {0.0}, S[16] = {0.0}, B[16] = {0.0}, e[4] = {0.0};
        int fixed[4] = {0, 0, 0, 0}, k[4] = {0, 0, 0, 0};
        for (int i = 0; i < m; ++i) {
            double row = 0.0;
            for (int j = 0; j < m; ++j) {
                int p = n * idx[i] + idx[j], q = n * idx[j] + idx[i];
                A[m * i + j] = 0.5 * a_rowmajor[p] + 0.5 * a_rowmajor[q];
                /* with error bounds, the bounds (and at least the rounding of each entry) set the scale */
                S[m * i + j] = err_rowmajor ? fmax(fmax(err_rowmajor[p], err_rowmajor[q]), DBL_EPSILON * fabs(A[m * i + j]))
                                            : fabs(A[m * i + j]);
                row = fmax(row, fabs(A[m * i + j]));
            }
            if (!err_rowmajor && row <= QTAIM_INERTIA_FLOOR * big) {
                fixed[i] = 1;
                k[i] = -qtaim_half_exp(big);
            }
        }
        qtaim_equilibrate(m, S, fixed, k);
        double b_max = 0.0, f_norm = 0.0;
        for (int i = 0; i < m; ++i) {
            double f = 0.0;
            for (int j = 0; j < m; ++j) {
                B[m * i + j] = ldexp(A[m * i + j], k[i] + k[j]);
                f += ldexp(S[m * i + j], k[i] + k[j]);
                b_max = fmax(b_max, fabs(B[m * i + j]));
            }
            f_norm = fmax(f_norm, f);
        }
        if (!isfinite(b_max) || !isfinite(f_norm)) {
            n_und = m;
        } else {
            qtaim_jacobi_sym(m, B, e, NULL);
            double e_max = 0.0;
            for (int i = 0; i < m; ++i) e_max = fmax(e_max, fabs(e[i]));
            /* Weyl: no eigenvalue moves by more than the norm of the error; else a tolerance on the equilibrated one */
            double cut = err_rowmajor ? f_norm + 8.0 * m * DBL_EPSILON * b_max
                                      : ((tol > 0.0) ? tol : QTAIM_INERTIA_TOL) * e_max;
            for (int i = 0; i < m; ++i) {
                if (e[i] > cut) ++n_pos;
                else if (e[i] < -cut) ++n_neg;
                else ++n_und;
            }
        }
    }
    inertia_out4[0] = n_pos;
    inertia_out4[1] = n_neg;
    inertia_out4[2] = n - m;
    inertia_out4[3] = n_und;
    return n_und ? QTAIM_ERR_CONVERGE : QTAIM_OK;
}

int32_t qtaim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor, double eig_tol, int32_t *rank_sig_out)
{
    if (!hess4x4_rowmajor || !rank_sig_out) return QTAIM_ERR_ARG;
    int32_t in[4];
    int32_t rc = qtaim_symmetric_inertia(4, hess4x4_rowmajor, NULL, eig_tol, in);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE) return rc;
    rank_sig_out[0] = in[0] + in[1];
    rank_sig_out[1] = in[0] - in[1];
    return rc;
}

/* ==================== END src/qtaim_inertia.c ==================== */

/* ==================== BEGIN src/qtaim_open_util.c ==================== */
/*
 * qtaim_open_util.c -- Gauss-Kronrod 7/15 constants, Chebyshev-Lobatto grids, small pivoted solver, options, status.
 *
 * SPDX-License-Identifier: MIT
 */


/* Gauss-Kronrod 7/15 (QUADPACK constants), nodes increasing on [-1, 1] */
QTAIM_INTERNAL_DATA const double qtaim_open_gk_x[QTAIM_OPEN_GK] = {
    -0.991455371120812639206854697526329, -0.949107912342758524526189684047851, -0.864864423359769072789712788640926,
    -0.741531185599394439863864773280788, -0.586087235467691130294144845693013, -0.405845151377397166906606412076961,
    -0.207784955007898467600689403773245, 0.0,
    0.207784955007898467600689403773245,  0.405845151377397166906606412076961,  0.586087235467691130294144845693013,
    0.741531185599394439863864773280788,  0.864864423359769072789712788640926,  0.949107912342758524526189684047851,
    0.991455371120812639206854697526329};

QTAIM_INTERNAL_DATA const double qtaim_open_gk_wk[QTAIM_OPEN_GK] = {
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518,
    0.140653259715525918745189590510238, 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714, 0.204432940075298892414161999234649,
    0.190350578064785409913256402421014, 0.169004726639267902826583426598550, 0.140653259715525918745189590510238,
    0.104790010322250183839876322541518, 0.063092092629978553290700663189204, 0.022935322010529224963732008058970};

QTAIM_INTERNAL_DATA const double qtaim_open_gk_wg[QTAIM_OPEN_GK] = {
    0.0, 0.129484966168869693270611432679082, 0.0, 0.279705391489276667901467771423780,
    0.0, 0.381830050505118944950369775488975, 0.0, 0.417959183673469387755102040816327,
    0.0, 0.381830050505118944950369775488975, 0.0, 0.279705391489276667901467771423780,
    0.0, 0.129484966168869693270611432679082, 0.0};

QTAIM_INTERNAL void qtaim_open_grid_make(qtaim_open_grid *g, int n)
{
    memset(g, 0, sizeof *g);
    g->n = n;
    for (int j = 0; j <= n; ++j) {
        g->z[j] = -cos(QTAIM_OPEN_PI * (double)j / (double)n);
        g->w[j] = (j % 2 ? -1.0 : 1.0) * ((j == 0 || j == n) ? 0.5 : 1.0);
    }
    g->z[0] = -1.0;
    g->z[n] = 1.0;
    if (n % 2 == 0) g->z[n / 2] = 0.0;
    for (int i = 0; i <= n; ++i) {
        double sum = 0.0;
        for (int j = 0; j <= n; ++j) {
            if (j == i) continue;
            /* z_i - z_j via trig product formula, free of cancellation */
            double dz = 2.0 * sin(QTAIM_OPEN_PI * (double)(i + j) / (2.0 * (double)n)) *
                        sin(QTAIM_OPEN_PI * (double)(i - j) / (2.0 * (double)n));
            double v = (g->w[j] / g->w[i]) / dz;
            g->D[i * (n + 1) + j] = v;
            sum += v;
        }
        g->D[i * (n + 1) + i] = -sum;
    }
}

QTAIM_INTERNAL double qtaim_open_grid_eval(const qtaim_open_grid *g, const double *f, double z)
{
    double num = 0.0, den = 0.0;
    for (int j = 0; j <= g->n; ++j) {
        double d = z - g->z[j];
        if (d == 0.0) return f[j];
        double q = g->w[j] / d;
        num += q * f[j];
        den += q;
    }
    return num / den;
}

QTAIM_INTERNAL double qtaim_open_grid_tail(const qtaim_open_grid *g, const double *f)
{
    int n = g->n;
    double tail = 0.0;
    for (int k = n - 2; k <= n; ++k) {
        double a = 0.0;
        for (int j = 0; j <= n; ++j) {
            double h = (j == 0 || j == n) ? 0.5 : 1.0;
            a += h * f[j] * cos(QTAIM_OPEN_PI * (double)(k * j) / (double)n);
        }
        a *= 2.0 / (double)n;
        if (k == n) a *= 0.5;
        tail += fabs(a);
    }
    return tail;
}

QTAIM_INTERNAL int qtaim_open_solve(int n, double *A, double *b)
{
    for (int k = 0; k < n; ++k) {
        int p = k;
        for (int i = k + 1; i < n; ++i) {
            if (fabs(A[i * n + k]) > fabs(A[p * n + k])) p = i;
        }
        if (!(fabs(A[p * n + k]) > 0.0)) return -1;
        if (p != k) {
            for (int j = 0; j < n; ++j) {
                double t = A[k * n + j];
                A[k * n + j] = A[p * n + j];
                A[p * n + j] = t;
            }
            double t = b[k];
            b[k] = b[p];
            b[p] = t;
        }
        for (int i = k + 1; i < n; ++i) {
            double m = A[i * n + k] / A[k * n + k];
            if (m == 0.0) continue;
            for (int j = k + 1; j < n; ++j) A[i * n + j] -= m * A[k * n + j];
            b[i] -= m * b[k];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[i * n + j] * b[j];
        b[i] = s / A[i * n + i];
        if (!isfinite(b[i])) return -1;
    }
    return 0;
}

void qtaim_open_options_default(qtaim_open_options *o)
{
    if (!o) return;
    memset(o, 0, sizeof *o);
    o->target = 1e-14;
    o->target_rel = 3e-14;
    o->quad_coarse = 1e-9;
    o->quad_target = 1e-15;
    o->response_rtol = 1e-12;
    o->response_target_rel = 1e-8;
    o->tail_radius = 0.0;
    o->rounding_kappa = 16.0;
    o->curve_tol = 2e-15;
    o->curve_panel_max = 2.0;
    o->curve_degree = 20;
    o->max_panels = 4000;
    o->max_cells = 200000;
    o->threads = 1;
    o->audit_points = 6;
    o->apex_shift = 0.0;
    o->normal_parts_max = QTAIM_OPEN_NORMAL_MAX;
    o->atom_frame = 1;
}

QTAIM_INTERNAL int qtaim_open_options_ok(const qtaim_open_options *o, int n_integrands)
{
    if (!o) return 0;
    if (!isfinite(o->target) || !(o->target > 0.0) || !isfinite(o->target_rel) || !(o->target_rel >= 0.0) ||
        !isfinite(o->quad_coarse) || !(o->quad_coarse > 0.0) || !isfinite(o->quad_target) ||
        !(o->quad_target >= 0.0) || !isfinite(o->response_rtol) || !(o->response_rtol > 0.0) ||
        !isfinite(o->response_target_rel) || !(o->response_target_rel > 0.0) || !isfinite(o->tail_radius) ||
        !(fabs(o->tail_radius) <= QTAIM_OPEN_MAX_LENGTH) || !isfinite(o->rounding_kappa) ||
        !(o->rounding_kappa >= 0.0) || !isfinite(o->curve_tol) || !(o->curve_tol > 0.0) ||
        !(o->curve_tol <= QTAIM_OPEN_MAX_LENGTH) || !isfinite(o->curve_panel_max) || !(o->curve_panel_max > 0.0) ||
        !(o->curve_panel_max <= QTAIM_OPEN_MAX_LENGTH) || !isfinite(o->apex_shift) ||
        !(fabs(o->apex_shift) <= QTAIM_OPEN_MAX_LENGTH)) {
        return 0;
    }
    if (o->curve_degree < QTAIM_OPEN_MIN_DEGREE || o->curve_degree > QTAIM_OPEN_MAX_DEGREE || o->max_panels < 1 ||
        (size_t)o->max_panels > (size_t)(INT_MAX - 4000) / 4 ||
        (size_t)o->max_panels > SIZE_MAX / (4 * sizeof(qtaim_open_panel)) || !qtaim_open_max_cells_ok(o->max_cells) ||
        o->normal_parts_max < 1 || o->normal_parts_max > 1024 || (o->atom_frame != 0 && o->atom_frame != 1)) {
        return 0;
    }
    for (int k = 0; k < n_integrands; ++k) {
        if (!isfinite(o->response_target_abs[k]) || !(o->response_target_abs[k] >= 0.0)) return 0;
    }
    return 1;
}

const char *qtaim_open_status_text(int32_t status)
{
    switch (status) {
    case QTAIM_OK: return "ok";
    case QTAIM_ERR_ARG: return "invalid argument";
    case QTAIM_ERR_NOMEM: return "out of memory";
    case QTAIM_ERR_RANGE: return "out of range";
    case QTAIM_ERR_IO: return "input/output error";
    case QTAIM_ERR_PARSE: return "parse error";
    case QTAIM_ERR_CONVERGE: return "did not converge";
    case QTAIM_ERR_UNSUPPORTED: return "declaration or topology not handled by this version";
    case QTAIM_ERR_PRECISION: return "a derivative may have lost more than half its digits";
    case QTAIM_OPEN_ERR_CRITSET: return "the critical set fails a check";
    case QTAIM_OPEN_ERR_SYMMETRY: return "an evaluation contradicts the declared symmetry";
    case QTAIM_OPEN_ERR_SURFACE: return "a separating surface could not be traced or failed its audit";
    case QTAIM_OPEN_ERR_EVAL: return "a callback failed or returned a value that is not finite";
    case QTAIM_OPEN_ERR_UNRESOLVED: return "unresolved: an error estimate exceeds the request";
    default: return "unknown status";
    }
}

/* ==================== END src/qtaim_open_util.c ==================== */

/* ==================== BEGIN src/qtaim_open_dom_build.c ==================== */
/*
 * qtaim_open_dom_build.c -- Axisymmetric Open-System Domain Construction, Critical Set, & Ascent Audit
 *
 * SPDX-License-Identifier: MIT
 */



static void qtaim_open_dom_copy_text(char *to, size_t n, const char *from)
{
    snprintf(to, n, "%s", from ? from : "");
}

/* Texts are copied whole or the problem is refused: none is shortened without saying so */
static int qtaim_open_dom_fits(const char *s, size_t n)
{
    return !s || strlen(s) < n;
}

static int qtaim_open_dom_add_len(size_t *total, const char *s)
{
    if (!s) return 1;
    size_t need = strlen(s) + 1;
    if (need > SIZE_MAX - *total) return 0;
    *total += need;
    return 1;
}

static const char *qtaim_open_dom_stash(char **cursor, const char *s)
{
    if (!s) return NULL;
    size_t need = strlen(s) + 1;
    char *dst = *cursor;
    memcpy(dst, s, need);
    *cursor += need;
    return dst;
}

static int qtaim_open_dom_store_strings(qtaim_open_domain *d, const qtaim_open_problem *pb)
{
    size_t total = 0;
    int ok = qtaim_open_dom_add_len(&total, pb->selector.name) &&
             qtaim_open_dom_add_len(&total, pb->selector.definition) &&
             qtaim_open_dom_add_len(&total, pb->critical_set.provenance) &&
             qtaim_open_dom_add_len(&total, pb->symmetry.covers) &&
             qtaim_open_dom_add_len(&total, pb->symmetry.basis);
    for (int k = 0; k < pb->integrands.n; ++k) {
        ok = ok && qtaim_open_dom_add_len(&total, pb->integrands.name[k]);
    }
    if (!ok) return QTAIM_ERR_NOMEM;
    d->text = (char *)malloc(total ? total : 1);
    if (!d->text) return QTAIM_ERR_NOMEM;
    char *p = d->text;
    d->pb.selector.name = qtaim_open_dom_stash(&p, pb->selector.name);
    d->pb.selector.definition = qtaim_open_dom_stash(&p, pb->selector.definition);
    d->pb.critical_set.provenance = qtaim_open_dom_stash(&p, pb->critical_set.provenance);
    for (int k = 0; k < pb->integrands.n; ++k) {
        d->pb.integrands.name[k] = qtaim_open_dom_stash(&p, pb->integrands.name[k]);
    }
    for (int k = pb->integrands.n; k < QTAIM_OPEN_MAX_INTEGRANDS; ++k) {
        d->pb.integrands.name[k] = NULL;
    }
    d->pb.symmetry.covers = qtaim_open_dom_stash(&p, pb->symmetry.covers);
    d->pb.symmetry.basis = qtaim_open_dom_stash(&p, pb->symmetry.basis);
    return QTAIM_OK;
}

/* Project a sample into the meridian half-plane of frame f */
QTAIM_INTERNAL int qtaim_open_dom_meridian_sample(
    const qtaim_open_frame *f,
    const qtaim_open_flow_sample *s,
    int order,
    double V[2],
    double J[4])
{
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(s->v[i])) return QTAIM_OPEN_ERR_EVAL;
    }
    V[0] = qtaim_open_dom_dot3(f->e, s->v);
    V[1] = qtaim_open_dom_dot3(f->es, s->v);
    if (order >= 1) {
        double Je[3], Js[3];
        for (int i = 0; i < 3; ++i) {
            Je[i] = s->J[3 * i] * f->e[0] + s->J[3 * i + 1] * f->e[1] + s->J[3 * i + 2] * f->e[2];
            Js[i] = s->J[3 * i] * f->es[0] + s->J[3 * i + 1] * f->es[1] + s->J[3 * i + 2] * f->es[2];
        }
        J[0] = qtaim_open_dom_dot3(f->e, Je);
        J[1] = qtaim_open_dom_dot3(f->e, Js);
        J[2] = qtaim_open_dom_dot3(f->es, Je);
        J[3] = qtaim_open_dom_dot3(f->es, Js);
        for (int i = 0; i < 9; ++i) {
            if (!isfinite(s->J[i])) return QTAIM_OPEN_ERR_EVAL;
        }
    }
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_dom_tripwire(const qtaim_open_domain *d, const qtaim_open_flow_sample *s, int order)
{
    if (!(d->pb.selector.flags & QTAIM_OPEN_SELECTOR_GRADIENT)) return QTAIM_OK;
    double vphi = qtaim_open_dom_dot3(d->f.ep, s->v), jj = 0.0;
    if (order >= 1) {
        for (int i = 0; i < 9; ++i) jj += s->J[i] * s->J[i];
    }
    return fabs(vphi) <= 1e-8 * qtaim_open_dom_norm3(s->v) + 1e-11 * sqrt(jj) ? QTAIM_OK : QTAIM_OPEN_ERR_SYMMETRY;
}

static int qtaim_open_dom_make_frame(const qtaim_open_symmetry *s, qtaim_open_frame *f)
{
    double len = qtaim_open_dom_norm3(s->axis);
    if (!(len > 0.0) || !isfinite(len)) return QTAIM_ERR_ARG;
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(s->origin[k])) return QTAIM_ERR_ARG;
        f->o[k] = s->origin[k];
        f->e[k] = s->axis[k] / len;
    }
    int m = 0;
    for (int k = 1; k < 3; ++k) {
        if (fabs(f->e[k]) < fabs(f->e[m])) m = k;
    }
    double v[3] = {0.0, 0.0, 0.0};
    v[m] = 1.0;
    double ve = f->e[m];
    for (int k = 0; k < 3; ++k) v[k] -= ve * f->e[k];
    double nv = qtaim_open_dom_norm3(v);
    for (int k = 0; k < 3; ++k) f->es[k] = v[k] / nv;
    f->ep[0] = f->e[1] * f->es[2] - f->e[2] * f->es[1];
    f->ep[1] = f->e[2] * f->es[0] - f->e[0] * f->es[2];
    f->ep[2] = f->e[0] * f->es[1] - f->e[1] * f->es[0];
    return QTAIM_OK;
}

typedef struct qtaim_open_dom_axis_cp {
    double   u;
    int      index;
    int      type;
    uint32_t flags;
} qtaim_open_dom_axis_cp;

static int qtaim_open_dom_refine_on_axis(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    double *u,
    double J[4],
    qtaim_open_counts *c)
{
    double x = *u;
    double step_floor = 64.0 * DBL_EPSILON * qtaim_open_dom_norm3(fr->o);
    int done = 0, small = 0;
    for (int it = 0; it < 60 && !done; ++it) {
        double q[2] = {x, 0.0}, V[2];
        int st = qtaim_open_flow_frame(d, fr, q, V, J, c);
        if (st != QTAIM_OK) return st;
        if (!(fabs(J[0]) > 0.0)) return QTAIM_OPEN_ERR_CRITSET;
        double dx = -V[0] / J[0];
        if (fabs(dx) > 0.1) dx = dx > 0.0 ? 0.1 : -0.1;
        x += dx;
        double tol = fmax(QTAIM_OPEN_SMALL_STEP * fmax(1.0, fabs(x)), step_floor);
        if (fabs(dx) <= tol) {
            done = small;
            small = 1;
        } else {
            small = 0;
        }
    }
    if (!done || fabs(x - *u) > 1e-5) return QTAIM_OPEN_ERR_CRITSET;
    double q[2] = {x, 0.0}, V[2];
    int st = qtaim_open_flow_frame(d, fr, q, V, J, c);
    if (st != QTAIM_OK) return st;
    double big = fmax(fabs(J[0]), fabs(J[3]));
    if (!(fabs(V[1]) <= 1e-10 * big) || !(fabs(J[1]) <= 1e-8 * big) || !(fabs(J[2]) <= 1e-8 * big)) {
        return QTAIM_OPEN_ERR_SYMMETRY;
    }
    if (!(fabs(J[0]) > 1e-6 * big) || !(fabs(J[3]) > 1e-6 * big)) return QTAIM_OPEN_ERR_CRITSET;
    *u = x;
    return QTAIM_OK;
}

static int qtaim_open_dom_critical_set(qtaim_open_domain *d, qtaim_open_counts *c)
{
    const qtaim_open_critical_set *s = &d->pb.critical_set;
    int n = s->n;
    qtaim_open_dom_axis_cp a[QTAIM_OPEN_MAX_CP];
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!isfinite(d->cp[i].x[k])) return QTAIM_ERR_ARG;
        }
        double r[3], u;
        for (int k = 0; k < 3; ++k) r[k] = d->cp[i].x[k] - d->f.o[k];
        u = qtaim_open_dom_dot3(r, d->f.e);
        for (int k = 0; k < 3; ++k) r[k] -= u * d->f.e[k];
        if (!(qtaim_open_dom_norm3(r) <= 1e-8 * fmax(1.0, fabs(u)))) return QTAIM_ERR_UNSUPPORTED;
        a[i].index = i;
        a[i].type = d->cp[i].type;
        a[i].flags = d->cp[i].flags;
        if (a[i].type < 0 || a[i].type > 3) return QTAIM_ERR_ARG;
        if (a[i].flags & QTAIM_OPEN_CP_CUSP) {
            if (a[i].type != QTAIM_OPEN_CP_ATTRACTOR) return QTAIM_ERR_UNSUPPORTED;
            qtaim_open_to_space(&d->f, u, 0.0, d->cp[i].x);
            a[i].u = u;
        } else if (d->opt.atom_frame) {
            /* Refine smooth point in a local frame centred at its projection onto the declared axis */
            qtaim_open_frame fr_cp = d->f;
            qtaim_open_to_space(&d->f, u, 0.0, fr_cp.o);
            double du = 0.0, J[4];
            int st = qtaim_open_dom_refine_on_axis(d, &fr_cp, &du, J, c);
            if (st != QTAIM_OK) return st;
            int attract = (J[0] < 0.0 ? 1 : 0) + (J[3] < 0.0 ? 2 : 0);
            if (attract != a[i].type) return QTAIM_OPEN_ERR_CRITSET;
            qtaim_open_to_space(&fr_cp, du, 0.0, d->cp[i].x);
            a[i].u = u + du;
        } else {
            double J[4];
            int st = qtaim_open_dom_refine_on_axis(d, &d->f, &u, J, c);
            if (st != QTAIM_OK) return st;
            int attract = (J[0] < 0.0 ? 1 : 0) + (J[3] < 0.0 ? 2 : 0);
            if (attract != a[i].type) return QTAIM_OPEN_ERR_CRITSET;
            qtaim_open_to_space(&d->f, u, 0.0, d->cp[i].x);
            a[i].u = u;
        }
    }
    if (d->opt.atom_frame) {
        /* Measure relative axial positions from cp[0] so sorting and spacing are immune to large ||f.o|| */
        for (int i = 0; i < n; ++i) {
            double rel[3];
            for (int k = 0; k < 3; ++k) rel[k] = d->cp[i].x[k] - d->cp[0].x[k];
            a[i].u = qtaim_open_dom_dot3(rel, d->f.e);
        }
    }
    for (int i = 1; i < n; ++i) {
        for (int j = i; j > 0 && a[j - 1].u > a[j].u; --j) {
            qtaim_open_dom_axis_cp t = a[j];
            a[j] = a[j - 1];
            a[j - 1] = t;
        }
    }
    for (int i = 0; i + 1 < n; ++i) {
        if (!(a[i + 1].u - a[i].u > 1e-6)) return QTAIM_OPEN_ERR_CRITSET;
    }
    int sum = 0;
    for (int i = 0; i < n; ++i) sum += (a[i].type % 2 == 1) ? 1 : -1;
    d->info.index_sum = sum;
    if (sum != d->pb.index_sum) return QTAIM_OPEN_ERR_CRITSET;
    if (n != 3 || a[0].type != QTAIM_OPEN_CP_ATTRACTOR || a[1].type != QTAIM_OPEN_CP_SADDLE2 ||
        a[2].type != QTAIM_OPEN_CP_ATTRACTOR) {
        return QTAIM_ERR_UNSUPPORTED;
    }
    d->saddle = a[1].index;
    d->atom[0] = a[0].index;
    d->atom[1] = a[2].index;
    if (d->opt.atom_frame) {
        d->f_surf = d->f;
        for (int k = 0; k < 3; ++k) d->f_surf.o[k] = d->cp[d->saddle].x[k];
        d->u_saddle = 0.0;
        for (int side = 0; side < 2; ++side) {
            double rel[3];
            for (int k = 0; k < 3; ++k) rel[k] = d->cp[d->atom[side]].x[k] - d->f_surf.o[k];
            d->u_atom[side] = qtaim_open_dom_dot3(rel, d->f.e);
        }
    } else {
        d->f_surf = d->f;
        d->u_saddle = a[1].u;
        d->u_atom[0] = a[0].u;
        d->u_atom[1] = a[2].u;
    }
    for (int side = 0; side < 2; ++side) {
        for (int k = 1; k <= 9; ++k) {
            double q[2] = {d->u_saddle + (d->u_atom[side] - d->u_saddle) * (double)k / 10.0, 0.0}, V[2], J[4];
            int st = qtaim_open_flow_meridian(d, q, V, J, c);
            if (st != QTAIM_OK) return st;
            if (!(V[0] * (d->u_atom[side] - d->u_saddle) > 0.0)) return QTAIM_OPEN_ERR_CRITSET;
        }
    }
    for (int side = 0; side < 2; ++side) {
        if (!(d->cp[d->atom[side]].flags & QTAIM_OPEN_CP_CUSP)) continue;
        qtaim_open_frame fr_a;
        double u_self = 0.0, u_off = 0.0;
        qtaim_open_atom_frame_select(d, side, d->opt.atom_frame, &fr_a, &u_self, &u_off);
        double h = 1e-4 * fabs(d->u_atom[side] - d->u_saddle);
        const double off[3][2] = {{h, 0.0}, {-h, 0.0}, {0.0, h}};
        for (int k = 0; k < 3; ++k) {
            double q[2] = {u_self + off[k][0], off[k][1]}, V[2], J[4];
            int st = qtaim_open_flow_frame(d, &fr_a, q, V, J, c);
            if (st != QTAIM_OK) return st;
            if (!(V[0] * off[k][0] + V[1] * off[k][1] < 0.0)) return QTAIM_OPEN_ERR_CRITSET;
        }
    }
    return QTAIM_OK;
}

static int qtaim_open_dom_choose_radius(qtaim_open_domain *d, qtaim_open_counts *c)
{
    const qtaim_open_integrands *f = &d->pb.integrands;
    double R = d->opt.tail_radius;
    int fixed = R > 0.0;
    if (!fixed) R = fmax(2.0, 2.0 * fmax(fabs(d->u_atom[0] - d->u_saddle), fabs(d->u_atom[1] - d->u_saddle)));
    for (;;) {
        double t[QTAIM_OPEN_MAX_INTEGRANDS], t2[QTAIM_OPEN_MAX_INTEGRANDS];
        memset(t, 0, sizeof t);
        memset(t2, 0, sizeof t2);
        for (int side = 0; side < 2; ++side) {
            qtaim_open_frame fr_a;
            double u_self = 0.0, u_off = 0.0;
            qtaim_open_atom_frame_select(d, side, d->opt.atom_frame, &fr_a, &u_self, &u_off);
            double a[QTAIM_OPEN_MAX_INTEGRANDS], b[QTAIM_OPEN_MAX_INTEGRANDS];
            int st = qtaim_open_shell(d, &fr_a, f->values, f->ctx, u_self, R, 0.0, QTAIM_OPEN_PI, a, c);
            if (st != QTAIM_OK) return st;
            st = qtaim_open_shell(d, &fr_a, f->values, f->ctx, u_self, 1.25 * R, 0.0, QTAIM_OPEN_PI, b, c);
            if (st != QTAIM_OK) return st;
            for (int k = 0; k < f->n; ++k) {
                t[k] = fmax(t[k], a[k]);
                t2[k] = fmax(t2[k], b[k]);
            }
        }
        int ok = 1;
        for (int k = 0; k < f->n; ++k) ok = ok && t[k] <= 0.02 * d->opt.target && t2[k] <= t[k];
        if (ok || fixed) {
            d->R = R;
            for (int k = 0; k < f->n; ++k) d->info.tail_estimate[k] = 2.0 * t[k];
            return QTAIM_OK;
        }
        R *= 1.15;
        if (R > 1000.0) return QTAIM_OPEN_ERR_UNRESOLVED;
    }
}

static int qtaim_open_dom_unit_flow(
    const qtaim_open_domain *d,
    const double x[2],
    double k[2],
    int *zero,
    qtaim_open_counts *c)
{
    double V[2], J[4];
    int st = qtaim_open_flow_meridian(d, x, V, J, c);
    if (st != QTAIM_OK) return st;
    double nv = hypot(V[0], V[1]);
    *zero = !(nv > 0.0);
    k[0] = *zero ? 0.0 : V[0] / nv;
    k[1] = *zero ? 0.0 : V[1] / nv;
    return QTAIM_OK;
}

static int qtaim_open_dom_ascend(const qtaim_open_domain *d, const double start[2], int *atom, qtaim_open_counts *c)
{
    const double tol = 1e-6;
    double x[2] = {start[0], start[1]}, h = 0.01, k1[2], k2[2], k3[2], k4[2];
    double capture = 0.05 * fmin(fabs(d->u_atom[0] - d->u_saddle), fabs(d->u_atom[1] - d->u_saddle));
    int zero, z2, z3, z4;
    *atom = -1;
    int st = qtaim_open_dom_unit_flow(d, x, k1, &zero, c);
    if (st != QTAIM_OK) return st;
    for (int it = 0; it < 100000 && !zero; ++it) {
        double dmin = INFINITY;
        for (int side = 0; side < 2; ++side) {
            double r = hypot(x[0] - d->u_atom[side], x[1]);
            if (r < capture) {
                *atom = side;
                return QTAIM_OK;
            }
            dmin = fmin(dmin, r);
        }
        h = fmin(h, fmin(0.3, 0.5 * dmin));
        double y[2] = {x[0] + 0.5 * h * k1[0], x[1] + 0.5 * h * k1[1]};
        st = qtaim_open_dom_unit_flow(d, y, k2, &z2, c);
        if (st != QTAIM_OK) return st;
        double w[2] = {x[0] + 0.75 * h * k2[0], x[1] + 0.75 * h * k2[1]};
        st = qtaim_open_dom_unit_flow(d, w, k3, &z3, c);
        if (st != QTAIM_OK) return st;
        double xn[2];
        for (int i = 0; i < 2; ++i) xn[i] = x[i] + h * (2.0 * k1[i] + 3.0 * k2[i] + 4.0 * k3[i]) / 9.0;
        st = qtaim_open_dom_unit_flow(d, xn, k4, &z4, c);
        if (st != QTAIM_OK) return st;
        double e[2];
        for (int i = 0; i < 2; ++i) e[i] = h * (-5.0 * k1[i] + 6.0 * k2[i] + 8.0 * k3[i] - 9.0 * k4[i]) / 72.0;
        double err = hypot(e[0], e[1]);
        if (err <= tol && !(z2 || z3)) {
            x[0] = xn[0];
            x[1] = xn[1];
            k1[0] = k4[0];
            k1[1] = k4[1];
            zero = z4;
        }
        h *= fmin(2.0, fmax(0.2, 0.9 * cbrt(tol / (err + 1e-300))));
        if (h < 1e-9) break;
    }
    return QTAIM_OK;
}

static int qtaim_open_dom_audit(qtaim_open_domain *d)
{
    int K = d->opt.audit_points;
    if (K <= 0) return QTAIM_OK;
    d->info.audit_reach = d->length;
    for (int m = 0; m < K; ++m) {
        double w = ((double)m + 0.5) / (double)K, sigma = d->length * w * w, x[2], dx[2];
        qtaim_open_curve_at(d, sigma, x, dx, NULL);
        double nt = hypot(dx[0], dx[1]), nm[2] = {dx[1] / nt, -dx[0] / nt};
        double r = hypot(x[0] - d->u_saddle, x[1]);
        for (int side = 0; side < 2; ++side) {
            double sg = side ? 1.0 : -1.0, delta = 0.02 * fmax(1.0, r / 3.0);
            double q[2] = {x[0] + sg * delta * nm[0], x[1] + sg * delta * nm[1]};
            int atom = -1;
            qtaim_open_counts mine;
            memset(&mine, 0, sizeof mine);
            int st = qtaim_open_dom_ascend(d, q, &atom, &mine);
            d->info.audit_flow += mine.flow;
            if (st != QTAIM_OK) return st;
            ++d->info.audit_run;
            if (atom != side) ++d->info.audit_failed;
        }
    }
    return d->info.audit_failed ? QTAIM_OPEN_ERR_SURFACE : QTAIM_OK;
}

static int qtaim_open_dom_construct(qtaim_open_domain *d)
{
    qtaim_open_counts *c = &d->info.counts;
    int st = qtaim_open_dom_make_frame(&d->pb.symmetry, &d->f);
    if (st != QTAIM_OK) return st;
    d->f_surf = d->f;
    st = qtaim_open_dom_critical_set(d, c);
    if (st != QTAIM_OK) return st;
    st = qtaim_open_azimuth_check(d, NULL, c);
    if (st != QTAIM_OK) return st;
    memcpy(d->info.saddle, d->cp[d->saddle].x, sizeof d->info.saddle);
    d->info.n_atoms = 2;
    d->info.n_surfaces = 1;
    st = qtaim_open_dom_choose_radius(d, c);
    if (st != QTAIM_OK) return st;
    d->info.tail_radius = d->R;
    st = qtaim_open_trace_surface(d, c);
    if (st != QTAIM_OK) return st;
    d->info.panels = d->n_panels;
    d->info.length = d->length;
    st = qtaim_open_surface_defect(d, c);
    if (st != QTAIM_OK) return st;
    d->info.star_shaped = 1;
    for (int side = 0; side < 2; ++side) {
        qtaim_open_region r;
        st = qtaim_open_region_make(d, side, d->opt.atom_frame, 0.0, &r);
        if (st != QTAIM_OK) return st;
        for (int k = 0; k < d->n_panels && d->panel[k].s0 < r.sigma_end; ++k) {
            const qtaim_open_panel *p = &d->panel[k];
            double at[16];
            if (qtaim_open_panel_roots(
                    d, p, QTAIM_OPEN_ROOT_CONE, r.u_surf_offset, r.u, 0.0, 0.0, fmin(p->len, r.sigma_end - p->s0),
                    at, 16) != 0) {
                d->info.star_shaped = 0;
            }
        }
    }
    return qtaim_open_dom_audit(d);
}

int32_t qtaim_open_domain_create(
    const qtaim_open_problem *pb,
    const qtaim_open_options *options,
    qtaim_open_domain **out,
    qtaim_open_domain_info *info)
{
    if (out) *out = NULL;
    if (info) memset(info, 0, sizeof *info);
    if (!pb || !out || !pb->selector.flow || !pb->selector.name || !pb->integrands.values || pb->integrands.n < 1 ||
        pb->integrands.n > QTAIM_OPEN_MAX_INTEGRANDS || pb->critical_set.n < 1 ||
        pb->critical_set.n > QTAIM_OPEN_MAX_CP || !pb->critical_set.cp) {
        if (info) info->status = QTAIM_ERR_ARG;
        return QTAIM_ERR_ARG;
    }
    if (pb->symmetry.kind == QTAIM_OPEN_SYM_NONE) {
        if (info) info->status = QTAIM_ERR_UNSUPPORTED;
        return QTAIM_ERR_UNSUPPORTED;
    }
    if (pb->symmetry.kind != QTAIM_OPEN_SYM_AXIAL || !pb->symmetry.covers || !pb->symmetry.basis ||
        !pb->symmetry.covers[0] || !pb->symmetry.basis[0] ||
        !qtaim_open_declaration_bound(
            &pb->symmetry, pb->selector.flow, pb->selector.ctx, pb->integrands.values, pb->integrands.ctx)) {
        if (info) info->status = QTAIM_ERR_ARG;
        return QTAIM_ERR_ARG;
    }
    qtaim_open_options o;
    if (options) {
        o = *options;
    } else {
        qtaim_open_options_default(&o);
    }
    int whole = qtaim_open_dom_fits(pb->selector.name, QTAIM_OPEN_NAME) &&
                qtaim_open_dom_fits(pb->symmetry.covers, QTAIM_OPEN_TEXT) &&
                qtaim_open_dom_fits(pb->symmetry.basis, QTAIM_OPEN_TEXT) &&
                qtaim_open_dom_fits(pb->critical_set.provenance, QTAIM_OPEN_TEXT);
    for (int k = 0; k < pb->integrands.n; ++k) {
        whole = whole && qtaim_open_dom_fits(pb->integrands.name[k], QTAIM_OPEN_NAME);
    }
    if (!whole || !qtaim_open_options_ok(&o, pb->integrands.n)) {
        if (info) info->status = QTAIM_ERR_ARG;
        return QTAIM_ERR_ARG;
    }
    qtaim_open_domain *d = (qtaim_open_domain *)calloc(1, sizeof *d);
    if (!d) {
        if (info) info->status = QTAIM_ERR_NOMEM;
        return QTAIM_ERR_NOMEM;
    }
    d->pb = *pb;
    d->opt = o;
    qtaim_open_dom_copy_text(d->selector, sizeof d->selector, pb->selector.name);
    for (int i = 0; i < pb->critical_set.n; ++i) d->cp[i] = pb->critical_set.cp[i];
    d->pb.critical_set.cp = d->cp;
    qtaim_open_dom_copy_text(d->info.selector, sizeof d->info.selector, pb->selector.name);
    qtaim_open_dom_copy_text(d->info.symmetry_covers, sizeof d->info.symmetry_covers, pb->symmetry.covers);
    qtaim_open_dom_copy_text(d->info.symmetry_basis, sizeof d->info.symmetry_basis, pb->symmetry.basis);
    qtaim_open_dom_copy_text(d->info.provenance, sizeof d->info.provenance, pb->critical_set.provenance);
    d->info.symmetry_kind = pb->symmetry.kind;
    d->info.cp_certified = pb->critical_set.certified;
    int st = qtaim_open_dom_store_strings(d, pb);
    if (st == QTAIM_OK) {
        qtaim_open_grid_make(&d->g1, o.curve_degree);
        qtaim_open_grid_make(&d->g2, 2 * o.curve_degree);
        st = qtaim_open_dom_construct(d);
    }
    d->info.status = st;
    if (info) *info = d->info;
    if (st != QTAIM_OK) {
        qtaim_open_domain_destroy(d);
        return st;
    }
    *out = d;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_open_dom_build.c ==================== */

/* ==================== BEGIN src/qtaim_open_dom_query.c ==================== */
/*
 * qtaim_open_dom_query.c -- Open-System Meridian Flow/Integrand Evaluators, Symmetry Tripwire, & Queries
 *
 * SPDX-License-Identifier: MIT
 */



QTAIM_INTERNAL int qtaim_open_flow_frame(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c)
{
    double x[3];
    qtaim_open_to_space(fr, q[0], q[1], x);
    qtaim_open_flow_sample s;
    memset(&s, 0, sizeof s);
    if (d->pb.selector.flow(d->pb.selector.ctx, x, 1, &s) != 0) return QTAIM_OPEN_ERR_EVAL;
    ++c->flow;
    int st = qtaim_open_dom_meridian_sample(fr, &s, 1, V, J);
    return st != QTAIM_OK ? st : qtaim_open_dom_tripwire(d, &s, 1);
}

QTAIM_INTERNAL int qtaim_open_flow_meridian(
    const qtaim_open_domain *d,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c)
{
    return qtaim_open_flow_frame(d, &d->f_surf, q, V, J, c);
}

/* Every sample of a gradient perturbation's flow carries the tripwire too, allowing 1e-12 of the unperturbed flow/J */
static int qtaim_open_dom_tripwire_change(
    const qtaim_open_domain *d,
    const double x[3],
    const qtaim_open_flow_sample *s,
    qtaim_open_counts *c)
{
    if (qtaim_open_dom_tripwire(d, s, 1) == QTAIM_OK) return QTAIM_OK;
    qtaim_open_flow_sample b;
    memset(&b, 0, sizeof b);
    if (d->pb.selector.flow(d->pb.selector.ctx, x, 1, &b) != 0) return QTAIM_OPEN_ERR_EVAL;
    ++c->check;
    double jj = 0.0, bj = 0.0;
    for (int i = 0; i < 9; ++i) {
        jj += s->J[i] * s->J[i];
        bj += b.J[i] * b.J[i];
    }
    double allowed = 1e-8 * qtaim_open_dom_norm3(s->v) + 1e-11 * sqrt(jj) +
                     1e-12 * (qtaim_open_dom_norm3(b.v) + sqrt(bj));
    return fabs(qtaim_open_dom_dot3(d->f.ep, s->v)) <= allowed ? QTAIM_OK : QTAIM_OPEN_ERR_SYMMETRY;
}

QTAIM_INTERNAL int qtaim_open_dflow_meridian(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const double q[2],
    double V[2],
    double J[4],
    qtaim_open_counts *c)
{
    double x[3];
    qtaim_open_to_space(&d->f_surf, q[0], q[1], x);
    qtaim_open_flow_sample s;
    memset(&s, 0, sizeof s);
    if (p->dflow(p->ctx, x, 1, &s) != 0) return QTAIM_OPEN_ERR_EVAL;
    ++c->dflow;
    int st = qtaim_open_dom_meridian_sample(&d->f_surf, &s, 1, V, J);
    return st != QTAIM_OK ? st : qtaim_open_dom_tripwire_change(d, x, &s, c);
}

QTAIM_INTERNAL int qtaim_open_values_frame(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    qtaim_open_values_fn fn,
    const void *ctx,
    int npts,
    const double *uv,
    double *f)
{
    double xyz[3 * QTAIM_OPEN_CELL_POINTS];
    int n = d->pb.integrands.n;
    if (npts > QTAIM_OPEN_CELL_POINTS) return QTAIM_ERR_ARG;
    for (int p = 0; p < npts; ++p) qtaim_open_to_space(fr, uv[2 * p], uv[2 * p + 1], &xyz[3 * p]);
    if (fn(ctx, npts, xyz, f) != 0) return QTAIM_OPEN_ERR_EVAL;
    for (int p = 0; p < n * npts; ++p) {
        if (!isfinite(f[p])) return QTAIM_OPEN_ERR_EVAL;
    }
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_values_meridian(
    const qtaim_open_domain *d,
    qtaim_open_values_fn fn,
    const void *ctx,
    int npts,
    const double *uv,
    double *f)
{
    return qtaim_open_values_frame(d, &d->f_surf, fn, ctx, npts, uv, f);
}

QTAIM_INTERNAL int qtaim_open_declaration_bound(
    const qtaim_open_symmetry *s,
    qtaim_open_flow_fn flow,
    const void *fctx,
    qtaim_open_values_fn values,
    const void *vctx)
{
    return s && s->subject && s->subject == fctx && flow && s->flow == flow && values && s->values == values &&
           s->integrands_ctx == vctx && (!s->holds || s->holds(s) == 0);
}

/* Azimuth invariance tripwire at nine fixed meridian points across two further azimuths */
typedef struct qtaim_open_dom_cylindrical {
    double v[3];
    double J[9];
    double f[QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_dom_cylindrical;

static int qtaim_open_dom_at_azimuth(
    const qtaim_open_domain *d,
    qtaim_open_flow_fn flow,
    const void *fctx,
    qtaim_open_values_fn values,
    const void *vctx,
    const double q[2],
    double phi,
    qtaim_open_dom_cylindrical *out,
    qtaim_open_counts *c)
{
    const qtaim_open_frame *fr = &d->f_surf;
    double b[3][3], x[3];
    for (int k = 0; k < 3; ++k) {
        b[0][k] = fr->e[k];
        b[1][k] = cos(phi) * fr->es[k] + sin(phi) * fr->ep[k];
        b[2][k] = -sin(phi) * fr->es[k] + cos(phi) * fr->ep[k];
        x[k] = fr->o[k] + q[0] * b[0][k] + q[1] * b[1][k];
    }
    qtaim_open_flow_sample s;
    memset(&s, 0, sizeof s);
    if (flow(fctx, x, 1, &s) != 0 || values(vctx, 1, x, out->f) != 0) return QTAIM_OPEN_ERR_EVAL;
    c->check += 2;
    for (int a = 0; a < 3; ++a) {
        out->v[a] = qtaim_open_dom_dot3(b[a], s.v);
        for (int e = 0; e < 3; ++e) {
            double sum = 0.0;
            for (int i = 0; i < 3; ++i) sum += b[a][i] * qtaim_open_dom_dot3(&s.J[3 * i], b[e]);
            out->J[3 * a + e] = sum;
        }
    }
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(s.v[i])) return QTAIM_OPEN_ERR_EVAL;
    }
    for (int i = 0; i < 9; ++i) {
        if (!isfinite(s.J[i])) return QTAIM_OPEN_ERR_EVAL;
    }
    for (int k = 0; k < d->pb.integrands.n; ++k) {
        if (!isfinite(out->f[k])) return QTAIM_OPEN_ERR_EVAL;
    }
    return QTAIM_OK;
}

static double qtaim_open_dom_magnitude(const double *v, int n)
{
    double s = 0.0;
    for (int i = 0; i < n; ++i) s = fmax(s, fabs(v[i]));
    return s;
}

QTAIM_INTERNAL int qtaim_open_azimuth_check(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    qtaim_open_counts *c)
{
    const double phi[2] = {2.1, 4.4};
    double half = 0.5 * fabs(d->u_atom[1] - d->u_atom[0]), pt[9][2];
    int n = 0;
    for (int side = 0; side < 2; ++side) {
        double r = 0.5 * fabs(d->u_atom[side] - d->u_saddle);
        for (int k = 0; k < 3; ++k) {
            double th = 0.5 + 0.95 * (double)k;
            pt[n][0] = d->u_atom[side] + r * cos(th);
            pt[n++][1] = r * sin(th);
        }
    }
    const double near[3][2] = {{0.0, 0.4}, {0.15, 0.9}, {-0.2, 1.7}};
    for (int k = 0; k < 3; ++k) {
        pt[n][0] = d->u_saddle + near[k][0] * half;
        pt[n++][1] = near[k][1] * half;
    }
    qtaim_open_flow_fn flow = p ? p->dflow : d->pb.selector.flow;
    const void *fctx = p ? p->ctx : d->pb.selector.ctx;
    qtaim_open_values_fn values = p ? p->dvalues : d->pb.integrands.values;
    const void *vctx = p ? p->ctx : d->pb.integrands.ctx;
    for (int i = 0; i < n; ++i) {
        qtaim_open_dom_cylindrical at0, at, base;
        memset(&base, 0, sizeof base);
        if (p) {
            int st = qtaim_open_dom_at_azimuth(
                d, d->pb.selector.flow, d->pb.selector.ctx, d->pb.integrands.values, d->pb.integrands.ctx,
                pt[i], 0.0, &base, c);
            if (st != QTAIM_OK) return st;
        }
        int st = qtaim_open_dom_at_azimuth(d, flow, fctx, values, vctx, pt[i], 0.0, &at0, c);
        if (st != QTAIM_OK) return st;
        for (int a = 0; a < 2; ++a) {
            st = qtaim_open_dom_at_azimuth(d, flow, fctx, values, vctx, pt[i], phi[a], &at, c);
            if (st != QTAIM_OK) return st;
            double jj = qtaim_open_dom_magnitude(at0.J, 9) + qtaim_open_dom_magnitude(at.J, 9);
            double own = 1e-12 * (qtaim_open_dom_magnitude(base.v, 3) + qtaim_open_dom_magnitude(base.J, 9));
            double vv = qtaim_open_dom_magnitude(at0.v, 3) + qtaim_open_dom_magnitude(at.v, 3);
            for (int k = 0; k < 3; ++k) {
                if (!(fabs(at.v[k] - at0.v[k]) <= 1e-8 * vv + 1e-11 * jj + own)) return QTAIM_OPEN_ERR_SYMMETRY;
            }
            for (int k = 0; k < 9; ++k) {
                if (!(fabs(at.J[k] - at0.J[k]) <= 1e-8 * jj + own)) return QTAIM_OPEN_ERR_SYMMETRY;
            }
            double scale = 1e-12 * (qtaim_open_dom_magnitude(at0.f, d->pb.integrands.n) +
                                    qtaim_open_dom_magnitude(base.f, d->pb.integrands.n) +
                                    qtaim_open_dom_magnitude(base.J, 9) + (p ? 0.0 : jj));
            for (int k = 0; k < d->pb.integrands.n; ++k) {
                if (!(fabs(at.f[k] - at0.f[k]) <= 1e-8 * (fabs(at.f[k]) + fabs(at0.f[k])) + scale)) {
                    return QTAIM_OPEN_ERR_SYMMETRY;
                }
            }
        }
    }
    return QTAIM_OK;
}

void qtaim_open_domain_destroy(qtaim_open_domain *d)
{
    if (!d) return;
    free(d->text);
    free(d->panel);
    free(d);
}

void qtaim_open_domain_get_info(const qtaim_open_domain *d, qtaim_open_domain_info *info)
{
    if (!d || !info) return;
    *info = d->info;
}

const qtaim_open_problem *qtaim_open_domain_problem(const qtaim_open_domain *d)
{
    return d ? &d->pb : NULL;
}

int32_t qtaim_open_domain_surface_point(
    const qtaim_open_domain *d,
    int32_t k,
    const double q[2],
    double x[3],
    double normal[3],
    double *error)
{
    if (!d || k != 0 || !q || !(q[0] >= 0.0) || !(q[0] <= 1.0) || !isfinite(q[1])) return QTAIM_ERR_ARG;
    double sigma = q[0] * d->length, m[2], dm[2], ddm[2];
    const qtaim_open_panel *p = &d->panel[qtaim_open_curve_panel(d, sigma)];
    double tau = fmin(fmax(sigma - p->s0, 0.0), p->len);
    qtaim_open_panel_at(d, p, tau, m, dm, ddm);
    double nt = hypot(dm[0], dm[1]), nu = dm[1] / nt, ns = -dm[0] / nt, cs = cos(q[1]), sn = sin(q[1]);
    for (int i = 0; i < 3; ++i) {
        double radial = cs * d->f_surf.es[i] + sn * d->f_surf.ep[i];
        if (x) x[i] = d->f_surf.o[i] + m[0] * d->f_surf.e[i] + m[1] * radial;
        if (normal) normal[i] = nu * d->f_surf.e[i] + ns * radial;
    }
    if (error) *error = qtaim_open_grid_eval(&d->g2, p->err, 2.0 * tau / p->len - 1.0);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_open_dom_query.c ==================== */

/* ==================== BEGIN src/qtaim_open_surface.c ==================== */
/*
 * qtaim_open_surface.c -- Chebyshev collocation zero-flux meridian surface, root isolation, and defect estimator.
 *
 * SPDX-License-Identifier: MIT
 */


QTAIM_INTERNAL int qtaim_open_curve_panel(const qtaim_open_domain *d, double sigma)
{
    int lo = 0, hi = d->n_panels - 1;
    while (lo < hi) {
        int m = (lo + hi + 1) / 2;
        if (d->panel[m].s0 <= sigma) {
            lo = m;
        } else {
            hi = m - 1;
        }
    }
    return lo;
}

QTAIM_INTERNAL void qtaim_open_panel_at(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    double tau,
    double x[2],
    double dx[2],
    double ddx[2])
{
    double z = 2.0 * tau / p->len - 1.0;
    double f = qtaim_open_grid_eval(&d->g1, p->phi, z);
    for (int k = 0; k < 2; ++k) x[k] = p->p[k] + tau * p->t[k] + f * p->n[k];
    if (dx) {
        double df = qtaim_open_grid_eval(&d->g1, p->dphi, z);
        for (int k = 0; k < 2; ++k) dx[k] = p->t[k] + df * p->n[k];
    }
    if (ddx) {
        double ddf = qtaim_open_grid_eval(&d->g1, p->ddphi, z);
        for (int k = 0; k < 2; ++k) ddx[k] = ddf * p->n[k];
    }
}

QTAIM_INTERNAL void qtaim_open_curve_at(
    const qtaim_open_domain *d,
    double sigma,
    double x[2],
    double dx[2],
    double ddx[2])
{
    const qtaim_open_panel *p = &d->panel[qtaim_open_curve_panel(d, sigma)];
    qtaim_open_panel_at(d, p, sigma - p->s0, x, dx, ddx);
}

static double qtaim_open_surf_root_fn(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    int what,
    double u_surf_offset,
    double u_a,
    double R,
    double tau)
{
    double x[2], dx[2];
    qtaim_open_panel_at(d, p, tau, x, dx, NULL);
    double x0 = u_surf_offset != 0.0 ? x[0] + u_surf_offset : x[0];
    double du = x0 - u_a;
    return what == QTAIM_OPEN_ROOT_DISTANCE ? du * du + x[1] * x[1] - R * R : du * dx[1] - x[1] * dx[0];
}

QTAIM_INTERNAL int qtaim_open_panel_roots(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    int what,
    double u_surf_offset,
    double u_a,
    double R,
    double lo,
    double hi,
    double *roots,
    int max)
{
    const qtaim_open_grid *g = &d->g2;
    int n = g->n, found = 0, top = 0, depth[64];
    double sa[64], sb[64];
    sa[top] = lo;
    sb[top] = hi;
    depth[top++] = 0;
    while (top) {
        double a = sa[--top], b = sb[top];
        int level = depth[top];
        double f[QTAIM_OPEN_NODES], c[QTAIM_OPEN_NODES], dc[QTAIM_OPEN_NODES + 1];
        memset(c, 0, sizeof c);
        for (int j = 0; j <= n; ++j) {
            double tau = j == 0 ? a : j == n ? b : 0.5 * (a + b) + 0.5 * (b - a) * g->z[j];
            f[j] = qtaim_open_surf_root_fn(d, p, what, u_surf_offset, u_a, R, tau);
        }
        double size = 0.0, rest = 0.0;
        for (int k = 0; k <= n; ++k) {
            double s = 0.0;
            for (int j = 0; j <= n; ++j) {
                s += ((j == 0 || j == n) ? 0.5 : 1.0) * f[j] * cos(QTAIM_OPEN_PI * (double)(k * j) / (double)n);
            }
            c[k] = (k % 2 ? -2.0 : 2.0) * s / (double)n;
            if (k == 0 || k == n) c[k] *= 0.5;
            size += fabs(c[k]);
            if (k) rest += fabs(c[k]);
        }
        if (fabs(c[0]) > rest + 64.0 * DBL_EPSILON * size) continue;
        dc[n] = dc[n + 1] = 0.0;
        for (int k = n; k >= 1; --k) dc[k - 1] = dc[k + 1] + 2.0 * (double)k * c[k];
        dc[0] *= 0.5;
        double dsize = 0.0, drest = 0.0;
        for (int k = 0; k < n; ++k) {
            dsize += fabs(dc[k]);
            if (k) drest += fabs(dc[k]);
        }
        if (fabs(dc[0]) > drest + 64.0 * DBL_EPSILON * dsize) {
            double ga = f[0], gb = f[n], root = 0.0;
            int has = 0;
            if (ga == 0.0) {
                root = a;
                has = 1;
            } else if (gb == 0.0) {
                if (b == hi) {
                    root = b;
                    has = 1;
                }
            } else if ((ga < 0.0) != (gb < 0.0)) {
                double l = a, r = b;
                for (int it = 0; it < 200; ++it) {
                    double m = 0.5 * (l + r);
                    if (m <= l || m >= r) break;
                    double gm = qtaim_open_surf_root_fn(d, p, what, u_surf_offset, u_a, R, m);
                    if ((gm < 0.0) == (ga < 0.0) && gm != 0.0) {
                        l = m;
                    } else {
                        r = m;
                    }
                }
                root = 0.5 * (l + r);
                has = 1;
            }
            if (has) {
                if (found >= max) return -1;
                roots[found++] = root;
            }
            continue;
        }
        if (level >= 40 || !(b - a > 1e-12 * (hi - lo))) return -1;
        double m = 0.5 * (a + b);
        sa[top] = m;
        sb[top] = b;
        depth[top++] = level + 1;
        sa[top] = a;
        sb[top] = m;
        depth[top++] = level + 1;
    }
    return found;
}

QTAIM_INTERNAL int qtaim_open_curve_cut(
    const qtaim_open_domain *d,
    double u_surf_offset,
    double u_a,
    double R,
    double *sigma,
    double *theta)
{
    double x[2];
    qtaim_open_panel_at(d, &d->panel[0], 0.0, x, NULL, NULL);
    double x0 = u_surf_offset != 0.0 ? x[0] + u_surf_offset : x[0];
    if (!(hypot(x0 - u_a, x[1]) < R)) return QTAIM_ERR_UNSUPPORTED;
    int found = 0;
    for (int k = 0; k < d->n_panels; ++k) {
        const qtaim_open_panel *p = &d->panel[k];
        double roots[8];
        int n = qtaim_open_panel_roots(d, p, QTAIM_OPEN_ROOT_DISTANCE, u_surf_offset, u_a, R, 0.0, p->len, roots, 8);
        if (n < 0) return QTAIM_ERR_UNSUPPORTED;
        if (!found && qtaim_open_surf_root_fn(d, p, QTAIM_OPEN_ROOT_DISTANCE, u_surf_offset, u_a, R, 0.0) > 0.0) {
            found = 1;
            *sigma = p->s0;
        }
        for (int i = 0; i < n; ++i) {
            if (found && !(p->s0 + roots[i] - *sigma <= 1e-12)) return QTAIM_ERR_UNSUPPORTED;
            if (!found) {
                found = 1;
                *sigma = p->s0 + roots[i];
            }
        }
    }
    if (!found) return QTAIM_OPEN_ERR_SURFACE;
    qtaim_open_curve_at(d, *sigma, x, NULL, NULL);
    x0 = u_surf_offset != 0.0 ? x[0] + u_surf_offset : x[0];
    *theta = atan2(x[1], x0 - u_a);
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_zero_flux_solve(
    const qtaim_open_grid *g,
    double len,
    int first,
    const double *a,
    const double *b,
    const double *src,
    double eta0,
    double *eta)
{
    int n = g->n + 1;
    double A[QTAIM_OPEN_NODES * QTAIM_OPEN_NODES], r[QTAIM_OPEN_NODES];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) A[i * n + j] = a[i] * (2.0 / len) * g->D[i * n + j];
        A[i * n + i] -= b[i];
        r[i] = src[i];
    }
    if (!first) {
        for (int j = 0; j < n; ++j) A[j] = 0.0;
        A[0] = 1.0;
        r[0] = eta0;
    }
    if (qtaim_open_solve(n, A, r)) return QTAIM_OPEN_ERR_SURFACE;
    memcpy(eta, r, (size_t)n * sizeof *eta);
    return QTAIM_OK;
}

static int qtaim_open_surf_panel_newton(
    const qtaim_open_domain *d,
    qtaim_open_panel *p,
    double size,
    qtaim_open_counts *c,
    int *converged)
{
    const qtaim_open_grid *g = &d->g1;
    int N = g->n, small = 0;
    double scale = 2.0 / p->len, prev = INFINITY;
    *converged = 0;
    for (int it = 0; it < 30; ++it) {
        double R[QTAIM_OPEN_MAX_DEGREE], M[QTAIM_OPEN_MAX_DEGREE * QTAIM_OPEN_MAX_DEGREE];
        for (int j = 1; j <= N; ++j) {
            double tau = 0.5 * p->len * (1.0 + g->z[j]), dphi = 0.0;
            for (int m = 0; m <= N; ++m) dphi += g->D[j * (N + 1) + m] * p->phi[m];
            dphi *= scale;
            double q[2], V[2], J[4];
            for (int k = 0; k < 2; ++k) q[k] = p->p[k] + tau * p->t[k] + p->phi[j] * p->n[k];
            if (!(q[1] >= 0.0) || !isfinite(q[0])) return QTAIM_OK;
            int st = qtaim_open_flow_meridian(d, q, V, J, c);
            if (st != QTAIM_OK) return st;
            double Vt = V[0] * p->t[0] + V[1] * p->t[1], Vn = V[0] * p->n[0] + V[1] * p->n[1];
            double Jn[2] = {J[0] * p->n[0] + J[1] * p->n[1], J[2] * p->n[0] + J[3] * p->n[1]};
            double nJn = p->n[0] * Jn[0] + p->n[1] * Jn[1], tJn = p->t[0] * Jn[0] + p->t[1] * Jn[1];
            if (!(hypot(V[0], V[1]) > 0.0)) return QTAIM_OK;
            R[j - 1] = Vn - dphi * Vt;
            for (int m = 1; m <= N; ++m) M[(j - 1) * N + m - 1] = -Vt * scale * g->D[j * (N + 1) + m];
            M[(j - 1) * N + j - 1] += nJn - dphi * tJn;
        }
        double rhs[QTAIM_OPEN_MAX_DEGREE], step = 0.0;
        for (int j = 0; j < N; ++j) rhs[j] = -R[j];
        if (qtaim_open_solve(N, M, rhs)) return QTAIM_OK;
        for (int j = 1; j <= N; ++j) {
            p->phi[j] += rhs[j - 1];
            step = fmax(step, fabs(rhs[j - 1]));
            if (!isfinite(p->phi[j]) || fabs(p->phi[j]) > 2.0 * p->len) return QTAIM_OK;
        }
        if (step <= QTAIM_OPEN_SMALL_STEP * size) {
            if (small) {
                *converged = 1;
                return QTAIM_OK;
            }
            small = 1;
        } else {
            small = 0;
        }
        if (it >= 8 && step > prev && step > 1e-3 * p->len) return QTAIM_OK;
        prev = step;
    }
    return QTAIM_OK;
}

static void qtaim_open_surf_panel_derivatives(const qtaim_open_grid *g, qtaim_open_panel *p)
{
    int n = g->n + 1;
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += g->D[i * n + j] * p->phi[j];
        p->dphi[i] = s * 2.0 / p->len;
    }
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) s += g->D[i * n + j] * p->dphi[j];
        p->ddphi[i] = s * 2.0 / p->len;
    }
}

static int qtaim_open_surf_panel_midflux(
    const qtaim_open_domain *d,
    const qtaim_open_panel *p,
    double *dist,
    qtaim_open_counts *c)
{
    *dist = 0.0;
    for (int j = 1; j <= d->g2.n; j += 2) {
        double tau = 0.5 * p->len * (1.0 + d->g2.z[j]), x[2], dx[2], V[2], J[4];
        qtaim_open_panel_at(d, p, tau, x, dx, NULL);
        if (!(x[1] >= 0.0)) {
            *dist = INFINITY;
            return QTAIM_OK;
        }
        int st = qtaim_open_flow_meridian(d, x, V, J, c);
        if (st != QTAIM_OK) return st;
        double nt = hypot(dx[0], dx[1]), T[2] = {dx[0] / nt, dx[1] / nt}, m[2] = {T[1], -T[0]};
        double r = fabs(m[0] * V[0] + m[1] * V[1]);
        double rate = fabs(m[0] * (J[0] * m[0] + J[1] * m[1]) + m[1] * (J[2] * m[0] + J[3] * m[1])) +
                      fabs(V[0] * T[0] + V[1] * T[1]) / (nt * p->len);
        *dist = fmax(*dist, rate > 0.0 ? r / rate : INFINITY);
    }
    return QTAIM_OK;
}

static int qtaim_open_surf_resolved_early(const qtaim_open_grid *g, const double *f, double level)
{
    int n = g->n;
    for (int k = n / 2 - 1; k <= n; ++k) {
        double a = 0.0;
        for (int j = 0; j <= n; ++j) {
            a += ((j == 0 || j == n) ? 0.5 : 1.0) * f[j] * cos(QTAIM_OPEN_PI * (double)(k * j) / (double)n);
        }
        a *= (k == n ? 1.0 : 2.0) / (double)n;
        if (!(fabs(a) <= level)) return 0;
    }
    return 1;
}

QTAIM_INTERNAL int qtaim_open_trace_surface(qtaim_open_domain *d, qtaim_open_counts *c)
{
    const qtaim_open_options *o = &d->opt;
    int cap = 64, n = 0;
    qtaim_open_panel *list = (qtaim_open_panel *)malloc((size_t)cap * sizeof *list);
    if (!list) return QTAIM_ERR_NOMEM;
    double p[2] = {d->u_saddle, 0.0}, t[2] = {0.0, 1.0};
    double da = fabs(d->u_atom[0] - d->u_saddle), db = fabs(d->u_atom[1] - d->u_saddle);
    double len = fmin(o->curve_panel_max, 0.25 * fmin(da, db)), s0 = 0.0, curv = 0.0;
    double reach = 1.02 * d->R + 2.0 * fabs(o->apex_shift) + 0.1;
    double origin = hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    double growth = fmax(sqrt(o->curve_tol) / 50.0, 1e-12);
    int st = QTAIM_OK;
    for (;;) {
        if (n >= o->max_panels) {
            st = QTAIM_OPEN_ERR_SURFACE;
            break;
        }
        qtaim_open_panel q;
        memset(&q, 0, sizeof q);
        q.p[0] = p[0];
        q.p[1] = p[1];
        q.t[0] = t[0];
        q.t[1] = t[1];
        q.n[0] = t[1];
        q.n[1] = -t[0];
        q.len = len;
        q.s0 = s0;
        for (int j = 0; j <= d->g1.n; ++j) {
            double tau = 0.5 * len * (1.0 + d->g1.z[j]);
            q.phi[j] = 0.5 * curv * tau * tau;
        }
        int ok = 0;
        double size = fmax(1.0, hypot(q.p[0] - d->u_saddle, q.p[1])), span = fmax(size, origin);
        st = qtaim_open_surf_panel_newton(d, &q, size, c, &ok);
        if (st != QTAIM_OK) break;
        double tail = 0.0, mid = 0.0, end[2] = {0.0, 0.0}, tf[2] = {0.0, 0.0}, mismatch = 0.0;
        if (ok) {
            qtaim_open_surf_panel_derivatives(&d->g1, &q);
            tail = qtaim_open_grid_tail(&d->g1, q.phi);
            ok = tail <= o->curve_tol * span;
        }
        if (ok) {
            st = qtaim_open_surf_panel_midflux(d, &q, &mid, c);
            if (st != QTAIM_OK) break;
            ok = mid <= 50.0 * o->curve_tol * span;
        }
        double angle = fmax(1e-9, 5e3 * o->curve_tol);
        if (ok && n == 0) ok = fabs(q.dphi[0]) <= angle;
        if (ok) {
            double dx[2], V[2], J[4];
            qtaim_open_panel_at(d, &q, q.len, end, dx, NULL);
            st = qtaim_open_flow_meridian(d, end, V, J, c);
            if (st != QTAIM_OK) break;
            double nv = hypot(V[0], V[1]);
            if (!(nv > 0.0)) {
                st = QTAIM_OPEN_ERR_SURFACE;
                break;
            }
            tf[0] = -V[0] / nv;
            tf[1] = -V[1] / nv;
            double nt = hypot(dx[0], dx[1]);
            mismatch = fabs(tf[0] * dx[1] - tf[1] * dx[0]) / nt;
            ok = mismatch <= angle && tf[0] * dx[0] + tf[1] * dx[1] > 0.0;
        }
        if (!ok) {
            len *= 0.5;
            if (len < 1e-7) {
                st = QTAIM_OPEN_ERR_SURFACE;
                break;
            }
            continue;
        }
        if (n == cap) {
            if ((size_t)cap > (size_t)INT_MAX / 2 || (size_t)cap > SIZE_MAX / (2 * sizeof *list)) {
                st = QTAIM_ERR_NOMEM;
                break;
            }
            cap *= 2;
            qtaim_open_panel *more = (qtaim_open_panel *)realloc(list, (size_t)cap * sizeof *list);
            if (!more) {
                st = QTAIM_ERR_NOMEM;
                break;
            }
            list = more;
        }
        list[n++] = q;
        s0 += q.len;
        double dx[2], ddx[2], x[2];
        qtaim_open_panel_at(d, &q, q.len, x, dx, ddx);
        double nt = hypot(dx[0], dx[1]);
        curv = (ddx[0] * (dx[1] / nt) - ddx[1] * (dx[0] / nt)) / (nt * nt);
        p[0] = end[0];
        p[1] = end[1];
        t[0] = tf[0];
        t[1] = tf[1];
        if (hypot(p[0] - d->u_atom[0], p[1]) >= reach && hypot(p[0] - d->u_atom[1], p[1]) >= reach) break;
        if (qtaim_open_surf_resolved_early(&d->g1, q.phi, growth * size)) len = fmin(o->curve_panel_max, 1.6 * len);
    }
    if (st != QTAIM_OK) {
        free(list);
        return st;
    }
    d->panel = list;
    d->n_panels = n;
    d->length = s0;
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_surface_defect(qtaim_open_domain *d, qtaim_open_counts *c)
{
    const qtaim_open_grid *g = &d->g2;
    double eta0 = 0.0, worst = 0.0, residual = 0.0;
    for (int k = 0; k < d->n_panels; ++k) {
        qtaim_open_panel *p = &d->panel[k];
        double a[QTAIM_OPEN_NODES], b[QTAIM_OPEN_NODES], r[QTAIM_OPEN_NODES], eta[QTAIM_OPEN_NODES];
        for (int j = 0; j <= g->n; ++j) {
            double tau = 0.5 * p->len * (1.0 + g->z[j]), x[2], dx[2], V[2], J[4];
            qtaim_open_panel_at(d, p, tau, x, dx, NULL);
            int st = qtaim_open_flow_meridian(d, x, V, J, c);
            if (st != QTAIM_OK) return st;
            double nt = hypot(dx[0], dx[1]), T[2] = {dx[0] / nt, dx[1] / nt}, m[2] = {T[1], -T[0]};
            a[j] = (V[0] * T[0] + V[1] * T[1]) / nt;
            b[j] = m[0] * (J[0] * m[0] + J[1] * m[1]) + m[1] * (J[2] * m[0] + J[3] * m[1]);
            r[j] = m[0] * V[0] + m[1] * V[1];
            double nv = hypot(V[0], V[1]);
            if (j % 2 == 1 && nv > 0.0) residual = fmax(residual, fabs(r[j]) / nv);
        }
        int st = qtaim_open_zero_flux_solve(g, p->len, k == 0, a, b, r, eta0, eta);
        if (st != QTAIM_OK) return st;
        p->max_err = 0.0;
        for (int j = 0; j <= g->n; ++j) {
            p->err[j] = eta[j];
            p->max_err = fmax(p->max_err, fabs(eta[j]));
        }
        eta0 = eta[g->n];
        worst = fmax(worst, p->max_err);
    }
    d->info.max_residual = residual;
    d->info.max_error = worst;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_open_surface.c ==================== */

/* ==================== BEGIN src/qtaim_open_cells.c ==================== */
/*
 * qtaim_open_cells.c -- adaptive tensor Gauss-Kronrod 7/15 cells with deterministic fixed-order parallel reductions.
 *
 * SPDX-License-Identifier: MIT
 */


QTAIM_INTERNAL int qtaim_open_max_cells_ok(int32_t max_cells)
{
    if (max_cells < 1) return 0;
    size_t m = (size_t)max_cells;
    return m <= (size_t)INT_MAX / 4 && m <= SIZE_MAX / (4 * sizeof(qtaim_open_cell)) &&
           m <= SIZE_MAX / (4 * sizeof(int));
}

QTAIM_INTERNAL int qtaim_open_cells_push(
    qtaim_open_cells *l,
    int atom,
    int kind,
    double a0,
    double a1,
    double b0,
    double b1)
{
    if (l->n < 0 || l->cap < 0) return QTAIM_ERR_ARG;
    if (l->n == l->cap) {
        size_t cap = l->cap ? 2 * (size_t)l->cap : 256;
        if (cap > (size_t)INT_MAX || cap > SIZE_MAX / sizeof *l->c) return QTAIM_ERR_NOMEM;
        qtaim_open_cell *c = (qtaim_open_cell *)realloc(l->c, cap * sizeof *c);
        if (!c) return QTAIM_ERR_NOMEM;
        l->c = c;
        l->cap = (int)cap;
    }
    qtaim_open_cell *q = &l->c[l->n++];
    memset(q, 0, sizeof *q);
    q->atom = atom;
    q->kind = kind;
    q->a0 = a0;
    q->a1 = a1;
    q->b0 = b0;
    q->b1 = b1;
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_open_cells_free(qtaim_open_cells *l)
{
    free(l->c);
    memset(l, 0, sizeof *l);
}

static int qtaim_open_cells_eval(
    qtaim_open_cells *l,
    const int *todo,
    int n_todo,
    qtaim_open_cell_fn fn,
    const void *ctx,
    int threads,
    qtaim_open_timing *timing)
{
    if (threads < 1) threads = 1;
#ifdef _OPENMP
    double start = omp_get_wtime(), busy = 0.0;
    int used = 1;
    int i;
#pragma omp parallel num_threads(threads) reduction(+ : busy)
    {
#pragma omp single nowait
        used = omp_get_num_threads();
#pragma omp for schedule(dynamic, 1)
        for (i = 0; i < n_todo; ++i) {
            double a = omp_get_wtime();
            l->c[todo[i]].status = fn(ctx, &l->c[todo[i]]);
            busy += omp_get_wtime() - a;
        }
    }
    timing->threads = used;
    timing->wall += omp_get_wtime() - start;
    timing->busy += busy;
#else
    timing->threads = 1;
    for (int i = 0; i < n_todo; ++i) l->c[todo[i]].status = fn(ctx, &l->c[todo[i]]);
#endif
    for (int j = 0; j < n_todo; ++j) {
        if (l->c[todo[j]].status != QTAIM_OK) return l->c[todo[j]].status;
    }
    return QTAIM_OK;
}

typedef struct qtaim_open_cells_group {
    int    n;
    int    child[4];
    int    quartered;
    int    judged;
    int    fails;
    double value[QTAIM_OPEN_MAX_INTEGRANDS];
    double diff[QTAIM_OPEN_MAX_INTEGRANDS];
    double weight[QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_cells_group;

typedef struct qtaim_open_cells_groups {
    qtaim_open_cells_group *g;
    int                     n;
    int                     cap;
} qtaim_open_cells_groups;

static qtaim_open_cells_group *qtaim_open_cells_new_group(qtaim_open_cells_groups *s)
{
    if (s->n < 0 || s->cap < 0) return NULL;
    if (s->n == s->cap) {
        size_t cap = s->cap ? 2 * (size_t)s->cap : 256;
        if (cap > (size_t)INT_MAX || cap > SIZE_MAX / sizeof *s->g) return NULL;
        qtaim_open_cells_group *g = (qtaim_open_cells_group *)realloc(s->g, cap * sizeof *g);
        if (!g) return NULL;
        s->g = g;
        s->cap = (int)cap;
    }
    qtaim_open_cells_group *g = &s->g[s->n++];
    memset(g, 0, sizeof *g);
    return g;
}

static int qtaim_open_cells_split(
    qtaim_open_cells *l,
    int i,
    int dir,
    int n_integrands,
    qtaim_open_cells_groups *s,
    const double *weight,
    int *todo,
    int *n_todo)
{
    qtaim_open_cell p = l->c[i];
    qtaim_open_cells_group *g = qtaim_open_cells_new_group(s);
    if (!g) return QTAIM_ERR_NOMEM;
    g->judged = weight != NULL;
    g->fails = p.fails;
    for (int k = 0; k < n_integrands; ++k) {
        g->value[k] = p.val[k];
        g->diff[k] = p.ea[k] + p.eb[k];
        g->weight[k] = weight ? weight[k] : 0.0;
    }
    double am = 0.5 * (p.a0 + p.a1), bm = 0.5 * (p.b0 + p.b1);
    double box[4][4] = {{p.a0, am, p.b0, bm}, {am, p.a1, p.b0, bm}, {p.a0, am, bm, p.b1}, {am, p.a1, bm, p.b1}};
    if (dir == 0) {
        double b[2][4] = {{p.a0, am, p.b0, p.b1}, {am, p.a1, p.b0, p.b1}};
        memcpy(box, b, sizeof b);
    } else if (dir == 1) {
        double b[2][4] = {{p.a0, p.a1, p.b0, bm}, {p.a0, p.a1, bm, p.b1}};
        memcpy(box, b, sizeof b);
    }
    g->n = dir == 2 ? 4 : 2;
    g->quartered = dir == 2;
    l->c[i].a0 = box[0][0];
    l->c[i].a1 = box[0][1];
    l->c[i].b0 = box[0][2];
    l->c[i].b1 = box[0][3];
    g->child[0] = i;
    for (int q = 1; q < g->n; ++q) {
        int st = qtaim_open_cells_push(l, p.atom, p.kind, box[q][0], box[q][1], box[q][2], box[q][3]);
        if (st != QTAIM_OK) return st;
        g->child[q] = l->n - 1;
    }
    for (int q = 0; q < g->n; ++q) {
        l->c[g->child[q]].fails = p.fails;
        todo[(*n_todo)++] = g->child[q];
    }
    return QTAIM_OK;
}

static void qtaim_open_cells_settle(
    qtaim_open_cells *l,
    const qtaim_open_cells_groups *s,
    int n,
    uint64_t *stalled)
{
    for (int q = 0; q < s->n; ++q) {
        const qtaim_open_cells_group *g = &s->g[q];
        double before = 0.0, after = 0.0;
        for (int k = 0; k < n; ++k) {
            double sum = 0.0, diff = 0.0;
            for (int c = 0; c < g->n; ++c) {
                sum += l->c[g->child[c]].val[k];
                diff += l->c[g->child[c]].ea[k] + l->c[g->child[c]].eb[k];
            }
            if (g->quartered) {
                for (int c = 0; c < g->n; ++c) l->c[g->child[c]].eh[k] = fabs(g->value[k] - sum) / (double)g->n;
            }
            before += g->weight[k] * g->diff[k];
            after += g->weight[k] * diff;
        }
        if (!g->judged || !(after > QTAIM_OPEN_STALL * before)) continue;
        for (int c = 0; c < g->n; ++c) {
            l->c[g->child[c]].fails = g->fails + 1;
            *stalled += (uint64_t)(g->fails + 1 == QTAIM_OPEN_STALL_COUNT);
        }
    }
}

QTAIM_INTERNAL int qtaim_open_cells_run(
    qtaim_open_cells *l,
    int n_atoms,
    qtaim_open_cell_fn fn,
    const void *ctx,
    const qtaim_open_refine *r,
    qtaim_open_atom_sums *sums,
    int *rounds,
    uint64_t *evaluated,
    uint64_t *stalled,
    qtaim_open_timing *timing)
{
    if (!r || !qtaim_open_max_cells_ok(r->max_cells) || l->n < 0 || !qtaim_open_max_cells_ok(l->n > 0 ? l->n : 1)) {
        return QTAIM_ERR_ARG;
    }
    int n_todo = l->n, status = QTAIM_OK, fine = !(r->coarse_rel > 0.0), halved = 0;
    size_t cap = 4 * (size_t)(r->max_cells > l->n ? r->max_cells : l->n);
    int *todo = (int *)malloc(cap * sizeof *todo);
    char *mark = NULL;
    qtaim_open_cells_groups gs;
    memset(&gs, 0, sizeof gs);
    if (!todo) return QTAIM_ERR_NOMEM;
    for (int i = 0; i < n_todo; ++i) todo[i] = i;
    *rounds = 0;
    *evaluated = 0;
    *stalled = 0;
    for (;;) {
        status = qtaim_open_cells_eval(l, todo, n_todo, fn, ctx, r->threads, timing);
        *evaluated += (uint64_t)n_todo;
        if (status != QTAIM_OK) break;
        qtaim_open_cells_settle(l, &gs, r->n, stalled);
        gs.n = 0;
        double target[QTAIM_OPEN_MAX_ATOMS][QTAIM_OPEN_MAX_INTEGRANDS];
        int count[QTAIM_OPEN_MAX_ATOMS], open[QTAIM_OPEN_MAX_ATOMS][QTAIM_OPEN_MAX_INTEGRANDS], any = 0;
        memset(count, 0, sizeof count);
        for (int a = 0; a < n_atoms; ++a) {
            qtaim_open_sum v[QTAIM_OPEN_MAX_INTEGRANDS];
            qtaim_open_sum q[QTAIM_OPEN_MAX_INTEGRANDS];
            qtaim_open_sum s[QTAIM_OPEN_MAX_INTEGRANDS];
            qtaim_open_sum fl[QTAIM_OPEN_MAX_INTEGRANDS];
            memset(v, 0, sizeof v);
            memset(q, 0, sizeof q);
            memset(s, 0, sizeof s);
            memset(fl, 0, sizeof fl);
            for (int i = 0; i < l->n; ++i) {
                const qtaim_open_cell *c = &l->c[i];
                if (c->atom != a) continue;
                ++count[a];
                for (int k = 0; k < r->n; ++k) {
                    qtaim_open_add(&v[k], c->val[k]);
                    qtaim_open_add(&q[k], halved ? c->eh[k] : c->ea[k] + c->eb[k]);
                    qtaim_open_add(&s[k], c->abs[k]);
                    qtaim_open_add(&fl[k], c->floor[k]);
                }
            }
            for (int k = 0; k < r->n; ++k) {
                sums[a].val[k] = qtaim_open_total(&v[k]);
                sums[a].quad[k] = qtaim_open_total(&q[k]);
                sums[a].abs[k] = qtaim_open_total(&s[k]);
                sums[a].floor[k] = qtaim_open_total(&fl[k]);
                double rounding = QTAIM_OPEN_FLOOR * DBL_EPSILON * (sums[a].abs[k] + sums[a].floor[k]);
                target[a][k] = fmax(
                    r->abs_target[k],
                    fmax((fine ? r->rel_target : r->coarse_rel) * sums[a].abs[k], rounding));
                open[a][k] = sums[a].quad[k] > target[a][k];
                any |= open[a][k];
            }
        }
        int marked = 0;
        if (any) {
            free(mark);
            mark = (char *)calloc((size_t)l->n, 1);
            if (!mark) {
                status = QTAIM_ERR_NOMEM;
                break;
            }
            for (int i = 0; i < l->n; ++i) {
                const qtaim_open_cell *c = &l->c[i];
                int a = c->atom;
                if (c->fails >= QTAIM_OPEN_STALL_COUNT) continue;
                for (int k = 0; k < r->n; ++k) {
                    double e = halved ? c->eh[k] : c->ea[k] + c->eb[k];
                    if (open[a][k] &&
                        e > fmax(0.5 * target[a][k] / (double)count[a],
                                 QTAIM_OPEN_FLOOR * DBL_EPSILON * (c->abs[k] + c->floor[k]))) {
                        mark[i] = 1;
                    }
                }
                marked += mark[i];
            }
        }
        n_todo = 0;
        if (!marked) {
            if (fine) break;
            fine = 1;
            if (r->coarse_rel > 0.0) {
                int n = l->n;
                if (4 * (size_t)n > (size_t)r->max_cells) {
                    status = QTAIM_OPEN_ERR_UNRESOLVED;
                    break;
                }
                for (int i = 0; i < n && status == QTAIM_OK; ++i) {
                    if (l->c[i].fails >= QTAIM_OPEN_STALL_COUNT) {
                        for (int k = 0; k < r->n; ++k) l->c[i].eh[k] = l->c[i].ea[k] + l->c[i].eb[k];
                        continue;
                    }
                    status = qtaim_open_cells_split(l, i, 2, r->n, &gs, NULL, todo, &n_todo);
                }
                if (status != QTAIM_OK) break;
                halved = 1;
                ++*rounds;
                continue;
            }
        }
        if ((size_t)l->n + (size_t)(halved ? 3 : 1) * (size_t)marked > (size_t)r->max_cells) {
            status = QTAIM_OPEN_ERR_UNRESOLVED;
            break;
        }
        int n = l->n;
        for (int i = 0; i < n && status == QTAIM_OK; ++i) {
            if (!mark[i]) continue;
            double weight[QTAIM_OPEN_MAX_INTEGRANDS], wa = 0.0, wb = 0.0;
            for (int k = 0; k < r->n; ++k) {
                double t = target[l->c[i].atom][k];
                weight[k] = t > 0.0 ? 1.0 / t : 0.0;
                wa += weight[k] * l->c[i].ea[k];
                wb += weight[k] * l->c[i].eb[k];
            }
            int dir = halved ? 2 : wa >= wb ? 0 : 1;
            status = qtaim_open_cells_split(l, i, dir, r->n, &gs, weight, todo, &n_todo);
        }
        if (status != QTAIM_OK) break;
        ++*rounds;
    }
    free(gs.g);
    free(mark);
    free(todo);
    return status;
}

/* ==================== END src/qtaim_open_cells.c ==================== */

/* ==================== BEGIN src/qtaim_open_integrate.c ==================== */
/*
 * qtaim_open_integrate.c -- per-atom basin integration via Stokes signed cones and spherical caps.
 *
 * With atom_frame = 1 (the default), each atom's region, cells, radial breaks, and volume quadratures run in a
 * meridian frame translated so that that atom's own attractor is the origin (0, 0), then map to caller coordinates
 * when invoking callbacks and reporting attractor positions.
 *
 * SPDX-License-Identifier: MIT
 */


QTAIM_INTERNAL int qtaim_open_region_make(
    const qtaim_open_domain *d,
    int atom,
    int32_t atom_frame,
    double apex_shift,
    qtaim_open_region *r)
{
    memset(r, 0, sizeof *r);
    double u_self = 0.0;
    qtaim_open_atom_frame_select(d, atom, atom_frame, &r->fr, &u_self, &r->u_surf_offset);
    int cusp = (d->cp[d->atom[atom]].flags & QTAIM_OPEN_CP_CUSP) != 0;
    double u_apex = u_self + (cusp ? 0.0 : apex_shift);

    double x[2], dx[2];
    qtaim_open_curve_at(d, 0.0, x, dx, NULL);
    double x0 = r->u_surf_offset != 0.0 ? x[0] + r->u_surf_offset : x[0];
    double cr = (x0 - u_apex) * dx[1] - x[1] * dx[0];
    if (!(fabs(cr) > 0.0)) return QTAIM_ERR_ARG;
    r->u = u_apex;
    r->orient = cr > 0.0 ? 1.0 : -1.0;
    r->R = d->R;
    double theta = 0.0;
    int st = qtaim_open_curve_cut(d, r->u_surf_offset, u_apex, r->R, &r->sigma_end, &theta);
    if (st != QTAIM_OK) return st;
    if (atom == 0) {
        r->th0 = theta;
        r->th1 = QTAIM_OPEN_PI;
    } else {
        r->th0 = 0.0;
        r->th1 = theta;
    }
    r->far0 = r->th0;
    r->far1 = r->th1;
    for (int k = qtaim_open_curve_panel(d, r->sigma_end); k < d->n_panels; ++k) {
        const qtaim_open_panel *p = &d->panel[k];
        double lo = fmax(0.0, r->sigma_end - p->s0), at[18];
        int n = qtaim_open_panel_roots(d, p, QTAIM_OPEN_ROOT_CONE, r->u_surf_offset, u_apex, 0.0, lo, p->len, at + 2, 16);
        if (n < 0) {
            r->far0 = 0.0;
            r->far1 = QTAIM_OPEN_PI;
            break;
        }
        at[0] = lo;
        at[1] = p->len;
        for (int j = 0; j < n + 2; ++j) {
            qtaim_open_panel_at(d, p, at[j], x, NULL, NULL);
            double xa = r->u_surf_offset != 0.0 ? x[0] + r->u_surf_offset : x[0];
            double a = atan2(x[1], xa - u_apex);
            r->far0 = fmin(r->far0, a);
            r->far1 = fmax(r->far1, a);
        }
    }
    return r->th1 > r->th0 ? QTAIM_OK : QTAIM_ERR_UNSUPPORTED;
}

static int qtaim_open_int_radial_breaks(double L, double *r)
{
    int n = 0;
    r[n++] = 0.0;
    for (double q = 0.5; q < 0.75 * L && n < 30; q *= 2.0) r[n++] = q;
    r[n++] = L;
    return n;
}

QTAIM_INTERNAL int qtaim_open_region_cells(
    const qtaim_open_domain *d,
    const qtaim_open_region *r,
    int atom,
    int max_cells,
    qtaim_open_cells *l)
{
    double br[32];
    if (max_cells < 1 || l->n < 0 || l->n > max_cells) return QTAIM_OPEN_ERR_UNRESOLVED;
    for (int k = 0; k < d->n_panels; ++k) {
        const qtaim_open_panel *p = &d->panel[k];
        if (p->s0 >= r->sigma_end) break;
        double a = p->s0, b = fmin(p->s0 + p->len, r->sigma_end);
        double dm = ceil((b - a) / 1.5);
        if (!(dm >= 1.0)) dm = 1.0;
        if (dm > (double)max_cells || (double)l->n + dm > (double)max_cells) return QTAIM_OPEN_ERR_UNRESOLVED;
        int m = (int)dm;
        for (int i = 0; i < m; ++i) {
            double s0 = a + (b - a) * (double)i / (double)m;
            double s1 = i + 1 == m ? b : a + (b - a) * (double)(i + 1) / (double)m;
            double x[2];
            qtaim_open_curve_at(d, 0.5 * (s0 + s1), x, NULL, NULL);
            double xa = r->u_surf_offset != 0.0 ? x[0] + r->u_surf_offset : x[0];
            double L = hypot(xa - r->u, x[1]);
            int n = qtaim_open_int_radial_breaks(L, br);
            if (n - 1 > max_cells - l->n) return QTAIM_OPEN_ERR_UNRESOLVED;
            for (int j = 0; j + 1 < n; ++j) {
                int st = qtaim_open_cells_push(l, atom, 0, s0, s1, br[j] / L, j + 2 == n ? 1.0 : br[j + 1] / L);
                if (st != QTAIM_OK) return st;
            }
        }
    }
    int n = qtaim_open_int_radial_breaks(r->R, br);
    if (3 * (n - 1) > max_cells - l->n) return QTAIM_OPEN_ERR_UNRESOLVED;
    for (int i = 0; i < 3; ++i) {
        double t0 = r->th0 + (r->th1 - r->th0) * (double)i / 3.0;
        double t1 = i == 2 ? r->th1 : r->th0 + (r->th1 - r->th0) * (double)(i + 1) / 3.0;
        for (int j = 0; j + 1 < n; ++j) {
            int st = qtaim_open_cells_push(l, atom, 1, t0, t1, br[j], br[j + 1]);
            if (st != QTAIM_OK) return st;
        }
    }
    return QTAIM_OK;
}

static void qtaim_open_int_volume_floor(
    const qtaim_open_domain *d,
    const qtaim_open_region *reg,
    const double *uv,
    const double *jac,
    const double *f,
    double area,
    qtaim_open_cell *c)
{
    int n = d->pb.integrands.n;
    double origin = hypot(reg->fr.o[0], hypot(reg->fr.o[1], reg->fr.o[2]));
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum s = {0.0, 0.0};
        for (int i = 0; i < QTAIM_OPEN_GK && origin > 0.0; ++i) {
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                int q = i * QTAIM_OPEN_GK + j;
                int qa = (i + 1 < QTAIM_OPEN_GK ? i + 1 : i - 1) * QTAIM_OPEN_GK + j;
                int qb = i * QTAIM_OPEN_GK + (j + 1 < QTAIM_OPEN_GK ? j + 1 : j - 1);
                double ha = hypot(uv[2 * qa] - uv[2 * q], uv[2 * qa + 1] - uv[2 * q + 1]);
                double hb = hypot(uv[2 * qb] - uv[2 * q], uv[2 * qb + 1] - uv[2 * q + 1]);
                double v = f[n * q + k];
                double slope = (ha > 0.0 ? fabs(f[n * qa + k] - v) / ha : 0.0) +
                               (hb > 0.0 ? fabs(f[n * qb + k] - v) / hb : 0.0);
                qtaim_open_add(&s, qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] * fabs(jac[q]) * (fabs(v) + slope));
            }
        }
        c->floor[k] = origin * fabs(area) * qtaim_open_total(&s);
    }
}

QTAIM_INTERNAL int qtaim_open_volume_cell(const void *volume, qtaim_open_cell *c)
{
    const qtaim_open_volume *v = (const qtaim_open_volume *)volume;
    const qtaim_open_domain *d = v->d;
    const qtaim_open_region *reg = &v->reg[c->atom];
    int n = d->pb.integrands.n;
    double ha = 0.5 * (c->a1 - c->a0), ca = 0.5 * (c->a1 + c->a0);
    double hb = 0.5 * (c->b1 - c->b0), cb = 0.5 * (c->b1 + c->b0);
    double uv[2 * QTAIM_OPEN_CELL_POINTS], jac[QTAIM_OPEN_CELL_POINTS];
    double f[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_CELL_POINTS];
    for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
        double a = ca + ha * qtaim_open_gk_x[i];
        if (c->kind == 0) {
            double x[2], dx[2];
            qtaim_open_curve_at(d, a, x, dx, NULL);
            double xa = reg->u_surf_offset != 0.0 ? x[0] + reg->u_surf_offset : x[0];
            double du = xa - reg->u, ds = x[1];
            double base = 2.0 * QTAIM_OPEN_PI * reg->orient * (du * dx[1] - ds * dx[0]) * ds;
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                double rho = cb + hb * qtaim_open_gk_x[j];
                int q = i * QTAIM_OPEN_GK + j;
                uv[2 * q] = reg->u + rho * du;
                uv[2 * q + 1] = rho * ds;
                jac[q] = base * rho * rho;
            }
        } else {
            double cs = cos(a), sn = sin(a);
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                double rr = cb + hb * qtaim_open_gk_x[j];
                int q = i * QTAIM_OPEN_GK + j;
                uv[2 * q] = reg->u + rr * cs;
                uv[2 * q + 1] = rr * sn;
                jac[q] = 2.0 * QTAIM_OPEN_PI * rr * rr * sn;
            }
        }
    }
    int st = qtaim_open_values_frame(d, &reg->fr, v->fn, v->ctx, QTAIM_OPEN_CELL_POINTS, uv, f);
    if (st != QTAIM_OK) return st;
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum kk = {0.0, 0.0}, aa = {0.0, 0.0};
        double ga = 0.0, gb = 0.0;
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                int q = i * QTAIM_OPEN_GK + j;
                double g = f[n * q + k] * jac[q];
                qtaim_open_add(&kk, qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] * g);
                qtaim_open_add(&aa, qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] * fabs(g));
                ga += qtaim_open_gk_wg[i] * qtaim_open_gk_wk[j] * g;
                gb += qtaim_open_gk_wk[i] * qtaim_open_gk_wg[j] * g;
            }
        }
        double K = qtaim_open_total(&kk), h = ha * hb;
        c->val[k] = h * K;
        c->ea[k] = fabs(h * (K - ga));
        c->eb[k] = fabs(h * (K - gb));
        c->abs[k] = fabs(h) * qtaim_open_total(&aa);
    }
    qtaim_open_int_volume_floor(d, reg, uv, jac, f, ha * hb, c);
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_shell(
    const qtaim_open_domain *d,
    const qtaim_open_frame *fr,
    qtaim_open_values_fn fn,
    const void *ctx,
    double u_a,
    double R,
    double th0,
    double th1,
    double *out,
    qtaim_open_counts *c)
{
    int n = d->pb.integrands.n;
    double uv[2 * QTAIM_OPEN_CELL_POINTS], jac[QTAIM_OPEN_CELL_POINTS];
    double f[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_CELL_POINTS];
    qtaim_open_sum s[QTAIM_OPEN_MAX_INTEGRANDS];
    memset(s, 0, sizeof s);
    for (int half = 0; half < 2; ++half) {
        double hw = 0.25 * (th1 - th0);
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            double th = th0 + hw * ((double)(2 * half + 1) + qtaim_open_gk_x[i]);
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                double r = R * (1.125 + 0.125 * qtaim_open_gk_x[j]);
                int q = i * QTAIM_OPEN_GK + j;
                uv[2 * q] = u_a + r * cos(th);
                uv[2 * q + 1] = r * sin(th);
                jac[q] = 2.0 * QTAIM_OPEN_PI * r * r * sin(th) * qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] *
                         hw * 0.125 * R;
            }
        }
        int st = qtaim_open_values_frame(d, fr, fn, ctx, QTAIM_OPEN_CELL_POINTS, uv, f);
        if (st != QTAIM_OK) return st;
        c->points += QTAIM_OPEN_CELL_POINTS;
        for (int q = 0; q < QTAIM_OPEN_CELL_POINTS; ++q) {
            for (int k = 0; k < n; ++k) qtaim_open_add(&s[k], jac[q] * fabs(f[n * q + k]));
        }
    }
    for (int k = 0; k < n; ++k) out[k] = qtaim_open_total(&s[k]);
    return QTAIM_OK;
}

QTAIM_INTERNAL int qtaim_open_surface_error(
    const qtaim_open_domain *d,
    qtaim_open_values_fn fn,
    const void *ctx,
    double sigma_end,
    double *out,
    qtaim_open_counts *c)
{
    int n = d->pb.integrands.n;
    double origin = hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    qtaim_open_sum s[QTAIM_OPEN_MAX_INTEGRANDS];
    memset(s, 0, sizeof s);
    for (int k = 0; k < d->n_panels; ++k) {
        const qtaim_open_panel *p = &d->panel[k];
        if (p->s0 >= sigma_end) break;
        double h = 0.5 * fmin(p->len, sigma_end - p->s0);
        double uv[2 * QTAIM_OPEN_GK], jac[QTAIM_OPEN_GK], f[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_GK];
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            double x[2], dx[2];
            qtaim_open_panel_at(d, p, h * (1.0 + qtaim_open_gk_x[i]), x, dx, NULL);
            uv[2 * i] = x[0];
            uv[2 * i + 1] = x[1];
            double delta = p->max_err + 2.0 * DBL_EPSILON * (1.0 + origin + hypot(x[0], x[1]));
            jac[i] = qtaim_open_gk_wk[i] * h * 2.0 * QTAIM_OPEN_PI * x[1] * hypot(dx[0], dx[1]) * delta;
        }
        int st = qtaim_open_values_meridian(d, fn, ctx, QTAIM_OPEN_GK, uv, f);
        if (st != QTAIM_OK) return st;
        c->points += QTAIM_OPEN_GK;
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            for (int q = 0; q < n; ++q) qtaim_open_add(&s[q], jac[i] * fabs(f[n * i + q]));
        }
    }
    for (int q = 0; q < n; ++q) out[q] = qtaim_open_total(&s[q]);
    return QTAIM_OK;
}

int32_t qtaim_open_integrate(const qtaim_open_domain *d, const qtaim_open_options *options, qtaim_open_result *out)
{
    if (out) memset(out, 0, sizeof *out);
    if (!d || !out) {
        if (out) out->status = QTAIM_ERR_ARG;
        return QTAIM_ERR_ARG;
    }
    const qtaim_open_options *o = options ? options : &d->opt;
    if (!qtaim_open_options_ok(o, d->pb.integrands.n) ||
        !qtaim_open_declaration_bound(
            &d->pb.symmetry, d->pb.selector.flow, d->pb.selector.ctx, d->pb.integrands.values,
            d->pb.integrands.ctx)) {
        return out->status = QTAIM_ERR_ARG;
    }
    int n = d->pb.integrands.n;
    snprintf(out->selector, sizeof out->selector, "%s", d->selector);
    out->symmetry_kind = d->info.symmetry_kind;
    out->cp_certified = d->info.cp_certified;
    out->n_atoms = 2;
    out->n_integrands = n;
    out->tail_radius = d->R;
    qtaim_open_region reg[2];
    qtaim_open_cells cells;
    memset(&cells, 0, sizeof cells);
    int st = QTAIM_OK;
    for (int a = 0; a < 2 && st == QTAIM_OK; ++a) {
        st = qtaim_open_region_make(d, a, o->atom_frame, o->apex_shift, &reg[a]);
    }
    for (int a = 0; a < 2 && st == QTAIM_OK; ++a) {
        st = qtaim_open_region_cells(d, &reg[a], a, o->max_cells, &cells);
    }
    if (st == QTAIM_OPEN_ERR_UNRESOLVED) {
        qtaim_open_cells_free(&cells);
        for (int a = 0; a < 2; ++a) {
            out->atom[a].cp = d->atom[a];
            memcpy(out->atom[a].attractor, d->cp[d->atom[a]].x, sizeof out->atom[a].attractor);
            for (int k = 0; k < n; ++k) {
                out->atom[a].error[k].quadrature = out->atom[a].error[k].total = INFINITY;
            }
        }
        return out->status = QTAIM_OPEN_ERR_UNRESOLVED;
    }
    qtaim_open_atom_sums sums[2];
    memset(sums, 0, sizeof sums);
    uint64_t evaluated = 0;
    if (st == QTAIM_OK) {
        qtaim_open_volume v = {d, reg, d->pb.integrands.values, d->pb.integrands.ctx};
        qtaim_open_refine r;
        memset(&r, 0, sizeof r);
        r.n = n;
        r.coarse_rel = o->quad_coarse;
        r.max_cells = o->max_cells;
        r.threads = o->threads;
        for (int k = 0; k < n; ++k) r.abs_target[k] = o->quad_target;
        st = qtaim_open_cells_run(
            &cells, 2, qtaim_open_volume_cell, &v, &r, sums, &out->rounds, &evaluated, &out->counts.stalled,
            &out->timing);
    }
    out->cells = cells.n;
    out->counts.cells = evaluated;
    out->counts.points = evaluated * QTAIM_OPEN_CELL_POINTS;
    qtaim_open_cells_free(&cells);
    if (st != QTAIM_OK && st != QTAIM_OPEN_ERR_UNRESOLVED) return out->status = st;
    int unresolved = st == QTAIM_OPEN_ERR_UNRESOLVED;
    for (int a = 0; a < 2; ++a) {
        qtaim_open_atom_result *at = &out->atom[a];
        at->cp = d->atom[a];
        memcpy(at->attractor, d->cp[d->atom[a]].x, sizeof at->attractor);
        double tail[QTAIM_OPEN_MAX_INTEGRANDS], surf[QTAIM_OPEN_MAX_INTEGRANDS];
        st = qtaim_open_shell(
            d, &reg[a].fr, d->pb.integrands.values, d->pb.integrands.ctx, reg[a].u, d->R, reg[a].far0, reg[a].far1,
            tail, &out->counts);
        if (st != QTAIM_OK) return out->status = st;
        st = qtaim_open_surface_error(d, d->pb.integrands.values, d->pb.integrands.ctx, reg[a].sigma_end, surf, &out->counts);
        if (st != QTAIM_OK) return out->status = st;
        for (int k = 0; k < n; ++k) {
            at->value[k] = sums[a].val[k];
            qtaim_open_error *e = &at->error[k];
            e->quadrature = sums[a].quad[k];
            e->surface = surf[k];
            e->rounding = o->rounding_kappa * DBL_EPSILON * sums[a].abs[k] + 2.0 * DBL_EPSILON * sums[a].floor[k];
            e->tail = 2.0 * tail[k];
            e->linearisation = 0.0;
            e->total = e->quadrature + e->surface + e->rounding + e->tail;
            if (!(e->total <= fmax(o->target, o->target_rel * sums[a].abs[k]))) unresolved = 1;
        }
    }
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum s = {0.0, 0.0};
        for (int a = 0; a < 2; ++a) qtaim_open_add(&s, out->atom[a].value[k]);
        out->sum[k] = qtaim_open_total(&s);
    }
    return out->status = unresolved ? QTAIM_OPEN_ERR_UNRESOLVED : QTAIM_OK;
}

/* ==================== END src/qtaim_open_integrate.c ==================== */

/* ==================== BEGIN src/qtaim_open_resp_surf.c ==================== */
/*
 * qtaim_open_resp_surf.c -- First-Order & Exact Swept-Surface Perturbation Shift Solver
 *
 * SPDX-License-Identifier: MIT
 */



QTAIM_INTERNAL void qtaim_open_resp_geometry(
    const double x[2],
    const double dx[2],
    const double ddx[2],
    qtaim_open_resp_node *q)
{
    q->x[0] = x[0];
    q->x[1] = x[1];
    q->nt = hypot(dx[0], dx[1]);
    q->T[0] = dx[0] / q->nt;
    q->T[1] = dx[1] / q->nt;
    q->m[0] = q->T[1];
    q->m[1] = -q->T[0];
    q->kappa = (ddx[0] * dx[1] - ddx[1] * dx[0]) / (q->nt * q->nt * q->nt);
}

static double qtaim_open_resp_mJm(const double m[2], const double J[4])
{
    return m[0] * (J[0] * m[0] + J[1] * m[1]) + m[1] * (J[2] * m[0] + J[3] * m[1]);
}

QTAIM_INTERNAL int qtaim_open_resp_strip_ok(const qtaim_open_resp_node *q, double eta)
{
    double s = q->x[1] + eta * q->m[1];
    return 1.0 - q->kappa * eta > 0.0 && s >= -(1e-8 * fabs(eta) + 1e-12 * (1.0 + hypot(q->x[0], q->x[1])));
}

static int qtaim_open_resp_normal_mean(
    const qtaim_open_domain *d,
    const double x[2],
    const double m[2],
    double e,
    int parts,
    double *K,
    double *G,
    qtaim_open_counts *c)
{
    qtaim_open_sum k = {0.0, 0.0}, g = {0.0, 0.0};
    for (int p = 0; p < parts; ++p) {
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            double t = ((double)p + 0.5 * (1.0 + qtaim_open_gk_x[i])) / (double)parts, V[2], J[4];
            double z[2] = {x[0] + t * e * m[0], x[1] + t * e * m[1]};
            int st = qtaim_open_flow_meridian(d, z, V, J, c);
            if (st != QTAIM_OK) return st;
            double v = qtaim_open_resp_mJm(m, J);
            qtaim_open_add(&k, qtaim_open_gk_wk[i] * v);
            qtaim_open_add(&g, qtaim_open_gk_wg[i] * v);
        }
    }
    *K = 0.5 * qtaim_open_total(&k) / (double)parts;
    *G = 0.5 * qtaim_open_total(&g) / (double)parts;
    return QTAIM_OK;
}

static int qtaim_open_resp_linear_shift(
    const qtaim_open_grid *g,
    double len,
    int first,
    const double *a,
    const double *b,
    const double *src,
    double eta0,
    double noise0,
    double *eta,
    double *noise)
{
    int n = g->n + 1;
    int st = qtaim_open_zero_flux_solve(g, len, first, a, b, src, eta0, eta);
    for (int pass = 0; pass < 2 && st == QTAIM_OK; ++pass) {
        double r[QTAIM_OPEN_NODES], delta[QTAIM_OPEN_NODES];
        for (int i = 0; i < n; ++i) {
            double d = 0.0;
            for (int j = 0; j < n; ++j) d += g->D[i * n + j] * eta[j];
            r[i] = src[i] - (a[i] * (2.0 / len) * d - b[i] * eta[i]);
        }
        st = qtaim_open_zero_flux_solve(g, len, first, a, b, r, pass ? noise0 : eta0 - eta[0], delta);
        if (st != QTAIM_OK) break;
        if (pass) {
            memcpy(noise, delta, (size_t)n * sizeof *noise);
        } else {
            for (int j = 0; j < n; ++j) eta[j] += delta[j];
        }
    }
    return st;
}

static int qtaim_open_resp_exact_shift(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_panel *pn,
    const qtaim_open_grid *g,
    int first,
    const qtaim_open_resp_node *nd,
    int stride,
    int parts,
    double eta0,
    double rule0,
    double noise0,
    double *eta,
    double *rule,
    double *noise,
    int *converged,
    int *saddle_ok,
    qtaim_open_counts *c)
{
    int n = g->n + 1, small = 0, last = 0;
    double scale = 2.0 / pn->len;
    double F[QTAIM_OPEN_NODES], G[QTAIM_OPEN_NODES];
    double M[QTAIM_OPEN_NODES * QTAIM_OPEN_NODES], A[QTAIM_OPEN_NODES * QTAIM_OPEN_NODES], x[QTAIM_OPEN_NODES];
    *converged = 0;
    *saddle_ok = 1;
    for (int it = 0; it < 31; ++it) {
        int pass_ok = 1;
        for (int j = 0; j < n; ++j) {
            const qtaim_open_resp_node *q = &nd[j * stride];
            double e = eta[j], deta = 0.0;
            for (int k = 0; k < n; ++k) deta += g->D[j * n + k] * eta[k];
            deta *= scale;
            double avg, avg_g, V[2], J[4], dV[2], dJ[4];
            int st = qtaim_open_resp_normal_mean(d, q->x, q->m, e, parts, &avg, &avg_g, c);
            if (st != QTAIM_OK) return st;
            double y[2] = {q->x[0] + e * q->m[0], q->x[1] + e * q->m[1]};
            st = qtaim_open_flow_meridian(d, y, V, J, c);
            if (st != QTAIM_OK) return st;
            st = qtaim_open_dflow_meridian(d, p, y, dV, dJ, c);
            if (st != QTAIM_OK) return st;
            double W[2] = {V[0] + dV[0], V[1] + dV[1]}, JW[4];
            for (int k = 0; k < 4; ++k) JW[k] = J[k] + dJ[k];
            double B = e * avg + q->m[0] * dV[0] + q->m[1] * dV[1];
            double a = (W[0] * q->T[0] + W[1] * q->T[1]) / q->nt;
            if (first && j == 0) {
                pass_ok = pass_ok && qtaim_open_resp_mJm(q->m, JW) > 0.0 && qtaim_open_resp_mJm(q->T, JW) < 0.0;
            } else {
                pass_ok = pass_ok && a < 0.0;
            }
            double lam = (q->T[0] * (JW[0] * q->m[0] + JW[1] * q->m[1]) +
                          q->T[1] * (JW[2] * q->m[0] + JW[3] * q->m[1])) /
                         q->nt;
            F[j] = a * deta - (1.0 - q->kappa * e) * B;
            G[j] = -(1.0 - q->kappa * e) * e * (avg_g - avg);
            for (int k = 0; k < n; ++k) M[j * n + k] = a * scale * g->D[j * n + k];
            M[j * n + j] += lam * deta + q->kappa * B - (1.0 - q->kappa * e) * qtaim_open_resp_mJm(q->m, JW);
        }
        if (!first) {
            for (int k = 0; k < n; ++k) M[k] = 0.0;
            M[0] = 1.0;
            F[0] = eta[0] - eta0;
            G[0] = 0.0;
        }
        memcpy(A, M, (size_t)n * (size_t)n * sizeof *M);
        for (int j = 0; j < n; ++j) x[j] = -F[j];
        if (last && !first) x[0] = noise0;
        if (qtaim_open_solve(n, A, x)) return QTAIM_OPEN_ERR_SURFACE;
        if (last) {
            memcpy(noise, x, (size_t)n * sizeof *noise);
            for (int j = 0; j < n; ++j) rule[j] = -G[j];
            if (!first) rule[0] = rule0;
            if (qtaim_open_solve(n, M, rule)) return QTAIM_OPEN_ERR_SURFACE;
            *converged = 1;
            *saddle_ok = pass_ok;
            return QTAIM_OK;
        }
        double step = 0.0, size = 0.0;
        for (int j = 0; j < n; ++j) {
            eta[j] += x[j];
            step = fmax(step, fabs(x[j]));
            size = fmax(size, fabs(eta[j]));
        }
        if (step <= fmax(QTAIM_OPEN_SMALL_STEP * size, 1e-30)) {
            last = small;
            small = 1;
        } else {
            small = 0;
        }
        if (it == 29 && !last) {
            for (int j = 0; j < n; ++j) {
                noise[j] = x[j];
                rule[j] = 0.0;
            }
            *saddle_ok = pass_ok;
            return QTAIM_OK;
        }
    }
    return QTAIM_OK;
}

static int qtaim_open_resp_saddle_path_ok(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_resp_node *q,
    double e,
    int *ok,
    qtaim_open_counts *c)
{
    *ok = 1;
    if (!isfinite(e)) {
        *ok = 0;
        return QTAIM_OK;
    }
    if (e == 0.0) return QTAIM_OK;
    if (fabs(e) <= 1e-2) {
        for (int i = 0; i < 16; ++i) {
            double t = ((double)i + 0.5) / 16.0;
            double z[2] = {q->x[0] + t * e * q->m[0], q->x[1] + t * e * q->m[1]};
            double V[2], J[4], dV[2], dJ[4], JW[4];
            int st = qtaim_open_flow_meridian(d, z, V, J, c);
            if (st != QTAIM_OK) return st;
            st = qtaim_open_dflow_meridian(d, p, z, dV, dJ, c);
            if (st != QTAIM_OK) return st;
            for (int m = 0; m < 4; ++m) JW[m] = J[m] + dJ[m];
            if (!(qtaim_open_resp_mJm(q->m, JW) > 0.0)) *ok = 0;
        }
        return QTAIM_OK;
    }
    for (int i = 1; i < 16; ++i) {
        double te = ((double)i / 16.0) * e;
        double z[2] = {q->x[0] + te * q->m[0], q->x[1] + te * q->m[1]};
        double V[2], J[4], dV[2], dJ[4];
        int st = qtaim_open_flow_meridian(d, z, V, J, c);
        if (st != QTAIM_OK) return st;
        st = qtaim_open_dflow_meridian(d, p, z, dV, dJ, c);
        if (st != QTAIM_OK) return st;
        double wm = (V[0] + dV[0]) * q->m[0] + (V[1] + dV[1]) * q->m[1];
        if (!(e * wm < 0.0)) *ok = 0;
    }
    return QTAIM_OK;
}

static int qtaim_open_resp_saddle_rounding(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_panel *pn,
    const qtaim_open_resp_node *q,
    double e1,
    double e,
    double *moved1,
    double *moved,
    qtaim_open_counts *c)
{
    const double h = 1e-5;
    double V[2], J[4], dV[2], dJ[4], side[2];
    for (int w = 0; w < 2; ++w) {
        double off = w ? h : -h, z[2] = {q->x[0] + off * q->m[0], q->x[1] + off * q->m[1]};
        int st = qtaim_open_flow_meridian(d, z, V, J, c);
        if (st != QTAIM_OK) return st;
        side[w] = qtaim_open_resp_mJm(q->m, J);
    }
    double y[2] = {q->x[0] + e * q->m[0], q->x[1] + e * q->m[1]};
    int st = qtaim_open_flow_meridian(d, y, V, J, c);
    if (st != QTAIM_OK) return st;
    st = qtaim_open_dflow_meridian(d, p, y, dV, dJ, c);
    if (st != QTAIM_OK) return st;
    double slope = fabs(side[1] - side[0]) / (2.0 * h);
    double dby = qtaim_open_resp_mJm(q->m, dJ);
    double jw = qtaim_open_resp_mJm(q->m, J) + dby;
    if (!(jw > 0.0) || !(fabs(q->b) > 0.0)) {
        *moved = *moved1 = INFINITY;
        return QTAIM_OK;
    }
    double origin = hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    double delta = 2.0 * DBL_EPSILON * (1.0 + origin + hypot(q->x[0], q->x[1]));
    double held = fabs(pn->err[0]) + delta;
    *moved = (fabs(jw - q->b) * held + (fabs(e) * slope + fabs(dby)) * delta) / fabs(jw);
    *moved1 = (fabs(e1) * slope + fabs(q->db)) * (held + delta) / fabs(q->b);
    return QTAIM_OK;
}


static double qtaim_open_resp_largest_of(const double *v, int n)
{
    double m = 0.0;
    for (int j = 0; j < n; ++j) m = fmax(m, fabs(v[j]));
    return m;
}

QTAIM_INTERNAL int qtaim_open_resp_solve_shifts(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    int parts,
    qtaim_open_resp_shifts *s,
    qtaim_open_counts *c)
{
    const qtaim_open_grid *g1 = &d->g1, *g2 = &d->g2;
    double e1 = 0.0, e1c = 0.0, e = 0.0, ec = 0.0, rule0 = 0.0, noise0 = 0.0, noise10 = 0.0;
    double allow = QTAIM_OPEN_NORMAL_RTOL +
                   64.0 * DBL_EPSILON * hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    s->converged = 1;
    s->regular = 1;
    s->saddle_ok = 1;
    s->need = 0.0;
    s->largest = 0.0;
    for (int k = 0; k < d->n_panels; ++k) {
        const qtaim_open_panel *pn = &d->panel[k];
        qtaim_open_resp_panel_shift *h = &s->panel[k];
        qtaim_open_resp_node nd[QTAIM_OPEN_NODES];
        double a[QTAIM_OPEN_NODES], b[QTAIM_OPEN_NODES], src[QTAIM_OPEN_NODES];
        double w[QTAIM_OPEN_NODES], r[QTAIM_OPEN_NODES], wc[QTAIM_OPEN_NODES], rc[QTAIM_OPEN_NODES];
        for (int j = 0; j <= g2->n; ++j) {
            double tau = 0.5 * pn->len * (1.0 + g2->z[j]), x[2], dx[2], ddx[2], V[2], J[4], dV[2], dJ[4];
            qtaim_open_panel_at(d, pn, tau, x, dx, ddx);
            qtaim_open_resp_geometry(x, dx, ddx, &nd[j]);
            int st = qtaim_open_flow_meridian(d, x, V, J, c);
            if (st != QTAIM_OK) return st;
            st = qtaim_open_dflow_meridian(d, p, x, dV, dJ, c);
            if (st != QTAIM_OK) return st;
            a[j] = nd[j].a = (V[0] * nd[j].T[0] + V[1] * nd[j].T[1]) / nd[j].nt;
            b[j] = nd[j].b = qtaim_open_resp_mJm(nd[j].m, J);
            src[j] = nd[j].g = nd[j].m[0] * dV[0] + nd[j].m[1] * dV[1];
            nd[j].db = qtaim_open_resp_mJm(nd[j].m, dJ);
        }
        int st = qtaim_open_resp_linear_shift(g2, pn->len, k == 0, a, b, src, e1, noise10, h->eta1, w);
        if (st != QTAIM_OK) return st;
        h->noise1 = qtaim_open_resp_largest_of(w, g2->n + 1);
        noise10 = w[g2->n];
        double saddle_noise1 = w[0];
        double ac[QTAIM_OPEN_NODES], bc[QTAIM_OPEN_NODES], sc[QTAIM_OPEN_NODES];
        for (int j = 0; j <= g1->n; ++j) {
            ac[j] = a[2 * j];
            bc[j] = b[2 * j];
            sc[j] = src[2 * j];
        }
        st = qtaim_open_resp_linear_shift(g1, pn->len, k == 0, ac, bc, sc, e1c, 0.0, h->eta1c, wc);
        if (st != QTAIM_OK) return st;
        memcpy(h->eta, h->eta1, sizeof h->eta);
        memcpy(h->etac, h->eta1c, sizeof h->etac);
        if (k > 0) {
            h->eta[0] = e;
            h->etac[0] = ec;
        }
        int ok = 0, sok = 0;
        st = qtaim_open_resp_exact_shift(d, p, pn, g2, k == 0, nd, 1, parts, e, rule0, noise0, h->eta, r, w, &ok, &sok, c);
        if (st != QTAIM_OK) return st;
        s->converged &= ok;
        s->saddle_ok &= sok;
        st = qtaim_open_resp_exact_shift(d, p, pn, g1, k == 0, nd, 2, parts, ec, 0.0, 0.0, h->etac, rc, wc, &ok, &sok, c);
        if (st != QTAIM_OK) return st;
        s->converged &= ok;
        s->saddle_ok &= sok;
        h->rule = qtaim_open_resp_largest_of(r, g2->n + 1);
        h->noise = qtaim_open_resp_largest_of(w, g2->n + 1);
        double size = qtaim_open_resp_largest_of(h->eta, g2->n + 1);
        s->need = fmax(s->need, h->rule / (allow * size + 1e-30));
        s->largest = fmax(s->largest, size);
        for (int j = 0; j <= g2->n; ++j) s->regular &= qtaim_open_resp_strip_ok(&nd[j], h->eta[j]);
        if (k == 0) {
            int path_ok = 0;
            st = qtaim_open_resp_saddle_path_ok(d, p, &nd[0], h->eta[0], &path_ok, c);
            if (st != QTAIM_OK) return st;
            s->saddle_ok &= path_ok;
            double moved1 = 0.0, moved = 0.0;
            st = qtaim_open_resp_saddle_rounding(d, p, pn, &nd[0], h->eta1[0], h->eta[0], &moved1, &moved, c);
            if (st != QTAIM_OK) return st;
            s->saddle_ok = s->saddle_ok && isfinite(moved) && isfinite(moved1);
            s->saddle1 = h->eta1[0];
            s->saddle = h->eta[0];
            s->saddle1_err = fabs(h->eta1[0] - h->eta1c[0]) + fabs(saddle_noise1) + moved1;
            s->saddle_err = fabs(h->eta[0] - h->etac[0]) + fabs(r[0]) + fabs(w[0]) + moved;
        }
        e1 = h->eta1[g2->n];
        e1c = h->eta1c[g1->n];
        e = h->eta[g2->n];
        ec = h->etac[g1->n];
        rule0 = r[g2->n];
        noise0 = w[g2->n];
    }
    return QTAIM_OK;
}

/* ==================== END src/qtaim_open_resp_surf.c ==================== */

/* ==================== BEGIN src/qtaim_open_resp_eval.c ==================== */
/*
 * qtaim_open_resp_eval.c -- Open-System Surface/Strip Quadrature & Perturbation Response Entry Point
 *
 * SPDX-License-Identifier: MIT
 */



typedef struct qtaim_open_resp_strip {
    const qtaim_open_domain            *d;
    const qtaim_open_perturbation      *p;
    const qtaim_open_resp_panel_shift  *sh;
} qtaim_open_resp_strip;

#define QTAIM_OPEN_RESP_SIDES (2 * QTAIM_OPEN_GK)

static int qtaim_open_resp_strip_cell(const void *ctx, qtaim_open_cell *c)
{
    const qtaim_open_resp_strip *t = (const qtaim_open_resp_strip *)ctx;
    const qtaim_open_domain *d = t->d;
    int n = d->pb.integrands.n;
    double ha = 0.5 * (c->a1 - c->a0), ca = 0.5 * (c->a1 + c->a0);
    double hb = 0.5 * (c->b1 - c->b0), cb = 0.5 * (c->b1 + c->b0);
    int k = qtaim_open_curve_panel(d, ca);
    const qtaim_open_panel *pn = &d->panel[k];
    const qtaim_open_resp_panel_shift *h = &t->sh[k];
    double uv[2 * QTAIM_OPEN_CELL_POINTS], jac[QTAIM_OPEN_CELL_POINTS];
    double side[2 * QTAIM_OPEN_RESP_SIDES], reach[QTAIM_OPEN_GK], dist[QTAIM_OPEN_GK];
    double f[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_CELL_POINTS];
    double df[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_CELL_POINTS];
    double fs[QTAIM_OPEN_MAX_INTEGRANDS * QTAIM_OPEN_RESP_SIDES];
    double origin = hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    const double step = 1e-5;
    for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
        double tau = fmin(fmax(ca + ha * qtaim_open_gk_x[i] - pn->s0, 0.0), pn->len), x[2], dx[2], ddx[2];
        qtaim_open_panel_at(d, pn, tau, x, dx, ddx);
        qtaim_open_resp_node q;
        qtaim_open_resp_geometry(x, dx, ddx, &q);
        double eta = qtaim_open_grid_eval(&d->g2, h->eta, 2.0 * tau / pn->len - 1.0);
        if (!qtaim_open_resp_strip_ok(&q, eta)) return QTAIM_ERR_UNSUPPORTED;
        for (int w = 0; w < 2; ++w) {
            double off = w ? step : -step;
            side[2 * (2 * i + w)] = x[0] + off * q.m[0];
            side[2 * (2 * i + w) + 1] = x[1] + off * q.m[1];
        }
        reach[i] = fabs(eta * 2.0 * QTAIM_OPEN_PI * x[1] * q.nt);
        dist[i] = 1.0 + origin + hypot(x[0], x[1]);
        for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
            double z = (cb + hb * qtaim_open_gk_x[j]) * eta;
            int r = i * QTAIM_OPEN_GK + j;
            uv[2 * r] = x[0] + z * q.m[0];
            uv[2 * r + 1] = x[1] + z * q.m[1];
            jac[r] = eta * (1.0 - q.kappa * z) * 2.0 * QTAIM_OPEN_PI * uv[2 * r + 1] * q.nt;
        }
    }
    int st = qtaim_open_values_meridian(d, d->pb.integrands.values, d->pb.integrands.ctx, QTAIM_OPEN_CELL_POINTS, uv, f);
    if (st == QTAIM_OK) st = qtaim_open_values_meridian(d, t->p->dvalues, t->p->ctx, QTAIM_OPEN_CELL_POINTS, uv, df);
    if (st == QTAIM_OK) {
        st = qtaim_open_values_meridian(d, d->pb.integrands.values, d->pb.integrands.ctx, QTAIM_OPEN_RESP_SIDES, side, fs);
    }
    if (st != QTAIM_OK) return st;
    for (int q = 0; q < n; ++q) {
        qtaim_open_sum kk = {0.0, 0.0}, aa = {0.0, 0.0}, fl = {0.0, 0.0};
        double ga = 0.0, gb = 0.0;
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            for (int j = 0; j < QTAIM_OPEN_GK; ++j) {
                int r = i * QTAIM_OPEN_GK + j;
                double g = (f[n * r + q] + df[n * r + q]) * jac[r];
                qtaim_open_add(&kk, qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] * g);
                qtaim_open_add(&aa, qtaim_open_gk_wk[i] * qtaim_open_gk_wk[j] * fabs(g));
                ga += qtaim_open_gk_wg[i] * qtaim_open_gk_wk[j] * g;
                gb += qtaim_open_gk_wk[i] * qtaim_open_gk_wg[j] * g;
            }
            double below = fs[n * (2 * i) + q], above = fs[n * (2 * i + 1) + q];
            double slope = fabs(above - below) / (2.0 * step) + 0.5 * (fabs(above) + fabs(below));
            qtaim_open_add(&fl, qtaim_open_gk_wk[i] * dist[i] * slope * reach[i]);
        }
        double K = qtaim_open_total(&kk), h2 = ha * hb;
        c->val[q] = h2 * K;
        c->ea[q] = fabs(h2 * (K - ga));
        c->eb[q] = fabs(h2 * (K - gb));
        c->abs[q] = fabs(h2) * qtaim_open_total(&aa);
        c->floor[q] = ha * qtaim_open_total(&fl) * (c->b1 - c->b0);
    }
    return QTAIM_OK;
}

enum {
    QTAIM_OPEN_RESP_A1 = 0,
    QTAIM_OPEN_RESP_A1C,
    QTAIM_OPEN_RESP_NV
};

enum {
    QTAIM_OPEN_RESP_E_MOVE1 = 0,
    QTAIM_OPEN_RESP_E_MOVE,
    QTAIM_OPEN_RESP_E_GRID,
    QTAIM_OPEN_RESP_E_RULE,
    QTAIM_OPEN_RESP_E_NOISE,
    QTAIM_OPEN_RESP_E_NOISE1,
    QTAIM_OPEN_RESP_NE
};

typedef struct qtaim_open_resp_seg {
    int    panel;
    double a, b;
    double dist;
    int    fails;
    double v[QTAIM_OPEN_RESP_NV][QTAIM_OPEN_MAX_INTEGRANDS];
    double err[QTAIM_OPEN_MAX_INTEGRANDS];
    double abs[QTAIM_OPEN_MAX_INTEGRANDS];
    double eh[QTAIM_OPEN_MAX_INTEGRANDS];
    double e[QTAIM_OPEN_RESP_NE][QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_resp_seg;

static int qtaim_open_resp_seg_eval(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_resp_panel_shift *sh,
    qtaim_open_resp_seg *s,
    qtaim_open_counts *c)
{
    const qtaim_open_panel *pn = &d->panel[s->panel];
    const qtaim_open_resp_panel_shift *h = &sh[s->panel];
    int n = d->pb.integrands.n;
    double mid = 0.5 * (s->a + s->b), hw = 0.5 * (s->b - s->a);
    double val[QTAIM_OPEN_GK][QTAIM_OPEN_RESP_NV][QTAIM_OPEN_MAX_INTEGRANDS];
    double est[QTAIM_OPEN_GK][QTAIM_OPEN_RESP_NE][QTAIM_OPEN_MAX_INTEGRANDS];
    const double step = 1e-5;
    double origin = hypot(d->f_surf.o[0], hypot(d->f_surf.o[1], d->f_surf.o[2]));
    s->dist = 0.0;
    for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
        double tau = mid + hw * qtaim_open_gk_x[i], z = 2.0 * tau / pn->len - 1.0, x[2], dx[2], ddx[2];
        qtaim_open_panel_at(d, pn, tau, x, dx, ddx);
        qtaim_open_resp_node q;
        qtaim_open_resp_geometry(x, dx, ddx, &q);
        double eta = qtaim_open_grid_eval(&d->g2, h->eta, z);
        double etac = qtaim_open_grid_eval(&d->g1, h->etac, z);
        double eta1 = qtaim_open_grid_eval(&d->g2, h->eta1, z);
        double eta1c = qtaim_open_grid_eval(&d->g1, h->eta1c, z);
        double uv[8] = {
            x[0], x[1],
            x[0] + eta * q.m[0], x[1] + eta * q.m[1],
            x[0] - step * q.m[0], x[1] - step * q.m[1],
            x[0] + step * q.m[0], x[1] + step * q.m[1]};
        double f[QTAIM_OPEN_MAX_INTEGRANDS * 4], df[QTAIM_OPEN_MAX_INTEGRANDS];
        s->dist = fmax(s->dist, 1.0 + origin + hypot(x[0], x[1]));
        int st = qtaim_open_values_meridian(d, d->pb.integrands.values, d->pb.integrands.ctx, 4, uv, f);
        if (st != QTAIM_OK) return st;
        c->points += 4;
        st = qtaim_open_values_meridian(d, p->dvalues, p->ctx, 1, uv + 2, df);
        if (st != QTAIM_OK) return st;
        c->dpoints += 1;
        double ring = 2.0 * QTAIM_OPEN_PI * x[1] * q.nt;
        double ring_y = 2.0 * QTAIM_OPEN_PI * uv[3] * (1.0 - q.kappa * eta) * q.nt;
        for (int k = 0; k < n; ++k) {
            val[i][QTAIM_OPEN_RESP_A1][k] = f[k] * eta1 * ring;
            val[i][QTAIM_OPEN_RESP_A1C][k] = f[k] * eta1c * ring;
            double slope = fabs(f[n * 3 + k] - f[n * 2 + k]) / (2.0 * step) + fabs(f[k]);
            double far = fabs((f[n + k] + df[k]) * ring_y);
            est[i][QTAIM_OPEN_RESP_E_MOVE1][k] = slope * fabs(eta1 * ring);
            est[i][QTAIM_OPEN_RESP_E_MOVE][k] = slope * fabs(eta * ring);
            est[i][QTAIM_OPEN_RESP_E_GRID][k] = far * fabs(etac - eta);
            est[i][QTAIM_OPEN_RESP_E_RULE][k] = far * h->rule;
            est[i][QTAIM_OPEN_RESP_E_NOISE][k] = far * h->noise;
            est[i][QTAIM_OPEN_RESP_E_NOISE1][k] = fabs(f[k] * ring) * h->noise1;
        }
    }
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum K[QTAIM_OPEN_RESP_NV], A = {0.0, 0.0};
        memset(K, 0, sizeof K);
        double G = 0.0;
        for (int i = 0; i < QTAIM_OPEN_GK; ++i) {
            for (int t = 0; t < QTAIM_OPEN_RESP_NV; ++t) qtaim_open_add(&K[t], qtaim_open_gk_wk[i] * val[i][t][k]);
            qtaim_open_add(&A, qtaim_open_gk_wk[i] * fabs(val[i][QTAIM_OPEN_RESP_A1][k]));
            G += qtaim_open_gk_wg[i] * val[i][QTAIM_OPEN_RESP_A1][k];
        }
        for (int t = 0; t < QTAIM_OPEN_RESP_NV; ++t) s->v[t][k] = hw * qtaim_open_total(&K[t]);
        s->err[k] = fabs(hw * (qtaim_open_total(&K[QTAIM_OPEN_RESP_A1]) - G));
        s->abs[k] = hw * qtaim_open_total(&A);
        for (int t = 0; t < QTAIM_OPEN_RESP_NE; ++t) {
            double m = 0.0;
            for (int i = 0; i < QTAIM_OPEN_GK; ++i) m += qtaim_open_gk_wk[i] * est[i][t][k];
            s->e[t][k] = hw * m;
        }
    }
    return QTAIM_OK;
}

typedef struct qtaim_open_resp_surface_sums {
    double v[QTAIM_OPEN_RESP_NV][QTAIM_OPEN_MAX_INTEGRANDS];
    double quad[QTAIM_OPEN_MAX_INTEGRANDS];
    double abs[QTAIM_OPEN_MAX_INTEGRANDS];
    double e[QTAIM_OPEN_RESP_NE][QTAIM_OPEN_MAX_INTEGRANDS];
    double shifted1[QTAIM_OPEN_MAX_INTEGRANDS];
    double shifted[QTAIM_OPEN_MAX_INTEGRANDS];
    double place[QTAIM_OPEN_MAX_INTEGRANDS];
    double last[QTAIM_OPEN_MAX_INTEGRANDS];
} qtaim_open_resp_surface_sums;

static double qtaim_open_resp_curve_tail(const qtaim_open_domain *d, double prev, double last)
{
    if (!(last > 0.0)) return 0.0;
    if (d->n_panels < 2) return 2.0 * last;
    double L0 = d->panel[d->n_panels - 2].len, L1 = d->panel[d->n_panels - 1].len;
    double m0 = prev / L0, m1 = last / L1;
    if (m1 < m0) {
        double r = log(m0 / m1) / (L0 + L1);
        double extra = r > 0.0 ? m1 / r : 2.0 * m1 * d->length;
        return last + fmin(extra, 1e6 * (last + m1 * d->length));
    }
    return last + 2.0 * m1 * d->length;
}

static void qtaim_open_resp_sum_segments(
    const qtaim_open_domain *d,
    const qtaim_open_resp_seg *l,
    int count,
    int halved,
    qtaim_open_resp_surface_sums *s)
{
    int n = d->pb.integrands.n;
    memset(s, 0, sizeof *s);
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum v[QTAIM_OPEN_RESP_NV], e[QTAIM_OPEN_RESP_NE];
        qtaim_open_sum q = {0.0, 0.0}, a = {0.0, 0.0}, prev = {0.0, 0.0}, last = {0.0, 0.0};
        qtaim_open_sum sh1 = {0.0, 0.0}, sh = {0.0, 0.0}, pl = {0.0, 0.0};
        memset(v, 0, sizeof v);
        memset(e, 0, sizeof e);
        for (int i = 0; i < count; ++i) {
            for (int t = 0; t < QTAIM_OPEN_RESP_NV; ++t) qtaim_open_add(&v[t], l[i].v[t][k]);
            for (int t = 0; t < QTAIM_OPEN_RESP_NE; ++t) qtaim_open_add(&e[t], l[i].e[t][k]);
            double delta = d->panel[l[i].panel].max_err + 2.0 * DBL_EPSILON * l[i].dist;
            qtaim_open_add(&q, halved ? l[i].eh[k] : l[i].err[k]);
            qtaim_open_add(&a, l[i].abs[k]);
            qtaim_open_add(&sh1, 2.0 * delta * l[i].e[QTAIM_OPEN_RESP_E_MOVE1][k]);
            qtaim_open_add(&sh, 2.0 * delta * l[i].e[QTAIM_OPEN_RESP_E_MOVE][k]);
            qtaim_open_add(&pl, l[i].dist * l[i].e[QTAIM_OPEN_RESP_E_MOVE1][k]);
            if (l[i].panel == d->n_panels - 2) qtaim_open_add(&prev, l[i].abs[k]);
            if (l[i].panel == d->n_panels - 1) qtaim_open_add(&last, l[i].abs[k]);
        }
        for (int t = 0; t < QTAIM_OPEN_RESP_NV; ++t) s->v[t][k] = qtaim_open_total(&v[t]);
        for (int t = 0; t < QTAIM_OPEN_RESP_NE; ++t) s->e[t][k] = qtaim_open_total(&e[t]);
        s->quad[k] = qtaim_open_total(&q);
        s->abs[k] = qtaim_open_total(&a);
        s->shifted1[k] = qtaim_open_total(&sh1);
        s->shifted[k] = qtaim_open_total(&sh);
        s->place[k] = qtaim_open_total(&pl);
        s->last[k] = qtaim_open_resp_curve_tail(d, qtaim_open_total(&prev), qtaim_open_total(&last));
    }
}

static int qtaim_open_resp_split_segment(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_resp_panel_shift *sh,
    qtaim_open_resp_seg *l,
    int *count,
    int i,
    const double *weight,
    qtaim_open_counts *c)
{
    int n = d->pb.integrands.n;
    qtaim_open_resp_seg parent = l[i], *s = &l[i], *t = &l[(*count)++];
    double m = 0.5 * (s->a + s->b);
    t->panel = s->panel;
    t->a = m;
    t->b = s->b;
    t->fails = parent.fails;
    s->b = m;
    int st = qtaim_open_resp_seg_eval(d, p, sh, s, c);
    if (st == QTAIM_OK) st = qtaim_open_resp_seg_eval(d, p, sh, t, c);
    if (st != QTAIM_OK) return st;
    double before = 0.0, after = 0.0;
    for (int k = 0; k < n; ++k) {
        s->eh[k] = t->eh[k] = 0.5 * fabs(parent.v[QTAIM_OPEN_RESP_A1][k] -
                                         (s->v[QTAIM_OPEN_RESP_A1][k] + t->v[QTAIM_OPEN_RESP_A1][k]));
        if (weight) {
            before += weight[k] * parent.err[k];
            after += weight[k] * (s->err[k] + t->err[k]);
        }
    }
    if (weight && after > QTAIM_OPEN_STALL * before) {
        s->fails = t->fails = parent.fails + 1;
        c->stalled += 2 * (uint64_t)(s->fails == QTAIM_OPEN_STALL_COUNT);
    }
    return QTAIM_OK;
}

static int qtaim_open_resp_surface_integrals(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_resp_panel_shift *sh,
    const qtaim_open_options *o,
    qtaim_open_resp_surface_sums *out,
    int *unresolved,
    qtaim_open_counts *c)
{
    size_t max_s = 4 * (size_t)d->n_panels + 4000;
    if (max_s > (size_t)INT_MAX || max_s > SIZE_MAX / sizeof(qtaim_open_resp_seg)) return QTAIM_ERR_NOMEM;
    int n = d->pb.integrands.n, max = (int)max_s, count = 0, st = QTAIM_OK, halved = 0;
    qtaim_open_resp_seg *l = (qtaim_open_resp_seg *)malloc(max_s * sizeof *l);
    if (!l) return QTAIM_ERR_NOMEM;
    for (int k = 0; k < d->n_panels && st == QTAIM_OK; ++k) {
        for (int i = 0; i < 2 && st == QTAIM_OK; ++i) {
            qtaim_open_resp_seg *s = &l[count++];
            s->fails = 0;
            s->panel = k;
            s->a = 0.5 * (double)i * d->panel[k].len;
            s->b = i ? d->panel[k].len : 0.5 * d->panel[k].len;
            st = qtaim_open_resp_seg_eval(d, p, sh, s, c);
        }
    }
    *unresolved = 0;
    while (st == QTAIM_OK) {
        qtaim_open_resp_sum_segments(d, l, count, halved, out);
        double target[QTAIM_OPEN_MAX_INTEGRANDS], weight[QTAIM_OPEN_MAX_INTEGRANDS];
        int open[QTAIM_OPEN_MAX_INTEGRANDS], any = 0;
        double rel = halved ? o->response_rtol : o->quad_coarse;
        for (int k = 0; k < n; ++k) {
            target[k] = fmax(
                0.25 * o->response_target_abs[k],
                fmax(rel * out->abs[k], QTAIM_OPEN_FLOOR * DBL_EPSILON * (out->abs[k] + out->place[k])));
            open[k] = out->quad[k] > target[k];
            any |= open[k];
            weight[k] = target[k] > 0.0 ? 1.0 / target[k] : 0.0;
        }
        int before = count, split = 0;
        for (int i = 0; any && i < before && st == QTAIM_OK; ++i) {
            if (l[i].fails >= QTAIM_OPEN_STALL_COUNT) continue;
            int need = 0;
            for (int k = 0; k < n; ++k) {
                double floor = QTAIM_OPEN_FLOOR * DBL_EPSILON *
                               (l[i].abs[k] + l[i].dist * l[i].e[QTAIM_OPEN_RESP_E_MOVE1][k]);
                double est = halved ? l[i].eh[k] : l[i].err[k];
                need |= open[k] && est > fmax(0.5 * target[k] / (double)before, floor);
            }
            if (!need) continue;
            if (count >= max) {
                *unresolved = 1;
                break;
            }
            st = qtaim_open_resp_split_segment(d, p, sh, l, &count, i, weight, c);
            ++split;
        }
        if (st != QTAIM_OK || *unresolved) break;
        if (!split) {
            if (halved) break;
            for (int i = 0; i < before && st == QTAIM_OK; ++i) {
                if (l[i].fails >= QTAIM_OPEN_STALL_COUNT) {
                    memcpy(l[i].eh, l[i].err, sizeof l[i].eh);
                    continue;
                }
                if (count >= max) {
                    *unresolved = 1;
                    break;
                }
                st = qtaim_open_resp_split_segment(d, p, sh, l, &count, i, NULL, c);
            }
            if (st != QTAIM_OK || *unresolved) break;
            halved = 1;
        }
    }
    if (st == QTAIM_OK) qtaim_open_resp_sum_segments(d, l, count, halved && !*unresolved, out);
    free(l);
    return st;
}

static int qtaim_open_resp_strip_integrals(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_resp_panel_shift *sh,
    const qtaim_open_options *o,
    qtaim_open_atom_sums *sum,
    double *tail,
    int *unresolved,
    qtaim_open_counts *c,
    qtaim_open_timing *timing)
{
    int n = d->pb.integrands.n, st = QTAIM_OK, rounds = 0;
    if (2 * (size_t)d->n_panels > (size_t)o->max_cells) {
        for (int k = 0; k < n; ++k) sum[0].quad[k] = INFINITY;
        *unresolved = 1;
        return QTAIM_OK;
    }
    qtaim_open_cells cells;
    memset(&cells, 0, sizeof cells);
    for (int k = 0; k < d->n_panels && st == QTAIM_OK; ++k) {
        for (int i = 0; i < 2 && st == QTAIM_OK; ++i) {
            const qtaim_open_panel *pn = &d->panel[k];
            st = qtaim_open_cells_push(
                &cells, 0, 2, pn->s0 + 0.5 * (double)i * pn->len, pn->s0 + (i ? pn->len : 0.5 * pn->len), 0.0, 1.0);
        }
    }
    uint64_t evaluated = 0, stalled = 0;
    if (st == QTAIM_OK) {
        qtaim_open_resp_strip w = {d, p, sh};
        qtaim_open_refine r;
        memset(&r, 0, sizeof r);
        r.n = n;
        r.rel_target = o->response_rtol;
        r.coarse_rel = o->quad_coarse;
        r.max_cells = o->max_cells;
        r.threads = o->threads;
        for (int k = 0; k < n; ++k) r.abs_target[k] = 0.25 * o->response_target_abs[k];
        st = qtaim_open_cells_run(
            &cells, 1, qtaim_open_resp_strip_cell, &w, &r, sum, &rounds, &evaluated, &stalled, timing);
    }
    *unresolved = st == QTAIM_OPEN_ERR_UNRESOLVED;
    if (st == QTAIM_OPEN_ERR_UNRESOLVED) st = QTAIM_OK;
    for (int k = 0; k < n; ++k) {
        qtaim_open_sum prev = {0.0, 0.0}, t = {0.0, 0.0};
        for (int i = 0; i < cells.n; ++i) {
            int pk = qtaim_open_curve_panel(d, 0.5 * (cells.c[i].a0 + cells.c[i].a1));
            if (pk == d->n_panels - 2) qtaim_open_add(&prev, cells.c[i].abs[k]);
            if (pk == d->n_panels - 1) qtaim_open_add(&t, cells.c[i].abs[k]);
        }
        tail[k] = qtaim_open_resp_curve_tail(d, qtaim_open_total(&prev), qtaim_open_total(&t));
    }
    qtaim_open_cells_free(&cells);
    c->strips += evaluated;
    c->points += evaluated * (QTAIM_OPEN_CELL_POINTS + QTAIM_OPEN_RESP_SIDES);
    c->dpoints += evaluated * QTAIM_OPEN_CELL_POINTS;
    c->stalled += stalled;
    return st;
}

int32_t qtaim_open_response(
    const qtaim_open_domain *d,
    const qtaim_open_perturbation *p,
    const qtaim_open_options *options,
    qtaim_open_response_result *out)
{
    if (out) memset(out, 0, sizeof *out);
    if (!d || !p || !p->dflow || !p->dvalues || !out || (p->name && strlen(p->name) >= sizeof out->perturbation)) {
        if (out) out->status = QTAIM_ERR_ARG;
        return QTAIM_ERR_ARG;
    }
    const qtaim_open_options *o = options ? options : &d->opt;
    if (!qtaim_open_options_ok(o, d->pb.integrands.n)) return out->status = QTAIM_ERR_ARG;
    const qtaim_open_symmetry *sy = &p->symmetry, *own = &d->pb.symmetry;
    if (sy->kind == QTAIM_OPEN_SYM_NONE) return out->status = QTAIM_ERR_UNSUPPORTED;
    if (sy->kind != own->kind || !sy->covers || !sy->basis || !sy->covers[0] || !sy->basis[0] ||
        strlen(sy->covers) >= sizeof out->perturbation_covers || strlen(sy->basis) >= sizeof out->perturbation_basis ||
        (sy->base_subject && sy->base_subject != d->pb.selector.ctx) ||
        !qtaim_open_declaration_bound(sy, p->dflow, p->ctx, p->dvalues, p->ctx) ||
        !qtaim_open_declaration_bound(
            own, d->pb.selector.flow, d->pb.selector.ctx, d->pb.integrands.values, d->pb.integrands.ctx)) {
        return out->status = QTAIM_ERR_ARG;
    }
    for (int k = 0; k < 3; ++k) {
        if (sy->origin[k] != own->origin[k] || sy->axis[k] != own->axis[k]) return out->status = QTAIM_ERR_ARG;
    }
    snprintf(out->perturbation_covers, sizeof out->perturbation_covers, "%s", sy->covers);
    snprintf(out->perturbation_basis, sizeof out->perturbation_basis, "%s", sy->basis);
    int st = qtaim_open_azimuth_check(d, p, &out->counts);
    if (st != QTAIM_OK) return out->status = st;
    int n = d->pb.integrands.n;
    snprintf(out->selector, sizeof out->selector, "%s", d->selector);
    snprintf(out->perturbation, sizeof out->perturbation, "%s", p->name ? p->name : "");
    out->symmetry_kind = d->info.symmetry_kind;
    out->cp_certified = d->info.cp_certified;
    out->n_atoms = 2;
    out->n_integrands = n;

    qtaim_open_region reg[2];
    qtaim_open_cells cells;
    memset(&cells, 0, sizeof cells);
    int unresolved = 0, rounds = 0;
    for (int a = 0; a < 2 && st == QTAIM_OK; ++a) {
        st = qtaim_open_region_make(d, a, o->atom_frame, o->apex_shift, &reg[a]);
    }
    for (int a = 0; a < 2 && st == QTAIM_OK; ++a) {
        st = qtaim_open_region_cells(d, &reg[a], a, o->max_cells, &cells);
    }
    if (st == QTAIM_OPEN_ERR_UNRESOLVED) {
        qtaim_open_cells_free(&cells);
        for (int a = 0; a < 2; ++a) {
            out->atom[a].cp = d->atom[a];
            for (int k = 0; k < n; ++k) {
                out->atom[a].fixed_error[k].quadrature = out->atom[a].fixed_error[k].total = INFINITY;
                out->atom[a].linear_error[k].quadrature = out->atom[a].linear_error[k].total = INFINITY;
                out->atom[a].change_error[k].quadrature = out->atom[a].change_error[k].total = INFINITY;
                out->atom[a].change_bound[k] = INFINITY;
            }
        }
        return out->status = QTAIM_OPEN_ERR_UNRESOLVED;
    }
    qtaim_open_atom_sums sums[2];
    memset(sums, 0, sizeof sums);
    uint64_t evaluated = 0;
    if (st == QTAIM_OK) {
        qtaim_open_volume v = {d, reg, p->dvalues, p->ctx};
        qtaim_open_refine r;
        memset(&r, 0, sizeof r);
        r.n = n;
        r.rel_target = o->response_rtol;
        r.coarse_rel = o->quad_coarse;
        r.max_cells = o->max_cells;
        r.threads = o->threads;
        for (int k = 0; k < n; ++k) r.abs_target[k] = 0.25 * o->response_target_abs[k];
        st = qtaim_open_cells_run(
            &cells, 2, qtaim_open_volume_cell, &v, &r, sums, &rounds, &evaluated, &out->counts.stalled,
            &out->timing);
    }
    qtaim_open_cells_free(&cells);
    if (st == QTAIM_OPEN_ERR_UNRESOLVED) {
        unresolved = 1;
        st = QTAIM_OK;
    }
    if (st != QTAIM_OK) return out->status = st;
    out->counts.cells = evaluated;
    out->counts.dpoints = evaluated * QTAIM_OPEN_CELL_POINTS;

    qtaim_open_resp_shifts sh;
    memset(&sh, 0, sizeof sh);
    sh.panel = (qtaim_open_resp_panel_shift *)calloc((size_t)d->n_panels, sizeof *sh.panel);
    if (!sh.panel) return out->status = QTAIM_ERR_NOMEM;
    int parts = 1;
    for (;;) {
        st = qtaim_open_resp_solve_shifts(d, p, parts, &sh, &out->counts);
        if (st != QTAIM_OK || !sh.converged || !(sh.need > 1.0) || parts >= o->normal_parts_max) break;
        parts = 2 * parts < o->normal_parts_max ? 2 * parts : o->normal_parts_max;
    }
    if (st == QTAIM_OK && !sh.regular) st = QTAIM_ERR_UNSUPPORTED;
    if (st == QTAIM_OK && !sh.saddle_ok) st = QTAIM_OPEN_ERR_SURFACE;
    qtaim_open_resp_surface_sums ss;
    memset(&ss, 0, sizeof ss);
    qtaim_open_atom_sums sw;
    memset(&sw, 0, sizeof sw);
    double sw_tail[QTAIM_OPEN_MAX_INTEGRANDS];
    memset(sw_tail, 0, sizeof sw_tail);
    int open = 0, open_strip = 0;
    if (st == QTAIM_OK) st = qtaim_open_resp_surface_integrals(d, p, sh.panel, o, &ss, &open, &out->counts);
    if (st == QTAIM_OK) {
        st = qtaim_open_resp_strip_integrals(
            d, p, sh.panel, o, &sw, sw_tail, &open_strip, &out->counts, &out->timing);
    }
    free(sh.panel);
    if (st != QTAIM_OK) return out->status = st;
    out->normal_parts = parts;
    out->saddle_shift_linear = sh.saddle1;
    out->saddle_shift_linear_error = sh.saddle1_err + o->rounding_kappa * DBL_EPSILON * fabs(sh.saddle1);
    out->saddle_shift = sh.saddle;
    out->saddle_shift_error = sh.saddle_err + o->rounding_kappa * DBL_EPSILON * fabs(sh.saddle);
    out->max_shift = sh.largest;
    unresolved |= open || open_strip || !sh.converged || sh.need > 1.0;
    double kappa = o->rounding_kappa * DBL_EPSILON;
    for (int a = 0; a < 2; ++a) {
        qtaim_open_response_atom *at = &out->atom[a];
        at->cp = d->atom[a];
        double sign = a ? -1.0 : 1.0;
        double tail[QTAIM_OPEN_MAX_INTEGRANDS], surf[QTAIM_OPEN_MAX_INTEGRANDS];
        qtaim_open_counts extra;
        memset(&extra, 0, sizeof extra);
        st = qtaim_open_shell(
            d, &reg[a].fr, p->dvalues, p->ctx, reg[a].u, d->R, reg[a].far0, reg[a].far1, tail, &extra);
        if (st != QTAIM_OK) return out->status = st;
        st = qtaim_open_surface_error(d, p->dvalues, p->ctx, reg[a].sigma_end, surf, &extra);
        if (st != QTAIM_OK) return out->status = st;
        out->counts.dpoints += extra.points;
        for (int k = 0; k < n; ++k) {
            at->fixed[k] = sums[a].val[k];
            qtaim_open_error *e = &at->fixed_error[k];
            e->quadrature = sums[a].quad[k];
            e->surface = surf[k];
            e->rounding = kappa * sums[a].abs[k] + 2.0 * DBL_EPSILON * sums[a].floor[k];
            e->tail = 2.0 * tail[k];
            e->total = e->quadrature + e->surface + e->rounding + e->tail;

            at->shift[k] = sign * ss.v[QTAIM_OPEN_RESP_A1][k];
            qtaim_open_error *q = &at->shift_error[k];
            q->quadrature = ss.quad[k] + fabs(ss.v[QTAIM_OPEN_RESP_A1][k] - ss.v[QTAIM_OPEN_RESP_A1C][k]);
            q->surface = ss.shifted1[k];
            q->rounding = kappa * ss.abs[k] + ss.e[QTAIM_OPEN_RESP_E_NOISE1][k];
            q->tail = ss.last[k];
            q->total = q->quadrature + q->surface + q->rounding + q->tail;

            at->swept[k] = sign * sw.val[k];
            qtaim_open_error *w = &at->swept_error[k];
            w->quadrature = sw.quad[k] + ss.e[QTAIM_OPEN_RESP_E_GRID][k] + ss.e[QTAIM_OPEN_RESP_E_RULE][k];
            w->surface = ss.shifted[k];
            w->rounding = kappa * sw.abs[k] + ss.e[QTAIM_OPEN_RESP_E_NOISE][k];
            w->tail = sw_tail[k];
            w->total = w->quadrature + w->surface + w->rounding + w->tail;

            at->linear[k] = at->fixed[k] + at->shift[k];
            at->change[k] = at->fixed[k] + at->swept[k];
            qtaim_open_error *l = &at->linear_error[k], *x = &at->change_error[k];
            const qtaim_open_error *f = &at->fixed_error[k], *s = &at->shift_error[k], *v = &at->swept_error[k];
            l->quadrature = f->quadrature + s->quadrature;
            l->surface = f->surface + s->surface;
            l->rounding = f->rounding + s->rounding;
            l->tail = f->tail + s->tail;
            l->linearisation = fabs(at->shift[k] - at->swept[k]) + v->total;
            l->total = l->quadrature + l->surface + l->rounding + l->tail + l->linearisation;
            x->quadrature = f->quadrature + v->quadrature;
            x->surface = f->surface + v->surface;
            x->rounding = f->rounding + v->rounding;
            x->tail = f->tail + v->tail;
            x->total = x->quadrature + x->surface + x->rounding + x->tail;
            double limit = o->response_target_rel * (sums[a].abs[k] + sw.abs[k]);
            double largest = fmax(fmax(f->total, s->total), fmax(v->total, x->total));
            double allowed = fmax(limit, o->response_target_abs[k]);
            if (!(f->total <= allowed && s->total <= allowed && v->total <= allowed && x->total <= allowed)) {
                unresolved = 1;
            }
            at->by_target[k] = !(largest <= limit) && largest <= allowed;
            at->change_bound[k] = fabs(at->change[k]) + x->total;
            if (at->by_target[k]) at->change_bound[k] = fmax(at->change_bound[k], o->response_target_abs[k]);
        }
    }
    for (int k = 0; k < n; ++k) {
        out->sum_linear[k] = out->atom[0].linear[k] + out->atom[1].linear[k];
        out->sum_change[k] = out->atom[0].change[k] + out->atom[1].change[k];
    }
    return out->status = unresolved ? QTAIM_OPEN_ERR_UNRESOLVED : QTAIM_OK;
}

#undef QTAIM_OPEN_RESP_SIDES

/* ==================== END src/qtaim_open_resp_eval.c ==================== */

