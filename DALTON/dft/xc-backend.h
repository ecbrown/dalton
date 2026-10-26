/* Optional libxc backend. Copyright (C) The Dalton Authors.
 * SPDX-License-Identifier: LGPL-2.1-or-later
 * This interface deliberately exposes no libxc types or Fortran integers.
 */
#ifndef DALTON_XC_BACKEND_H
#define DALTON_XC_BACKEND_H

#include <stddef.h>
#include "general.h"

typedef struct {
    int id;                 /* libxc C int, independent of VAR_INT64 */
    double weight;
    int parameter_set;      /* 0: library defaults; internal common-name preset */
} DaltonXCComponent;

/* Effective user settings, copied with the component configuration. Component
 * indices are one-based in the expanded selection printed by DFTREPORT.
 * Threshold order: density, sigma, zeta, tau; applied to every component.
 * Bounds keep the input and field-wise MPI representation explicit. */
#define DALTON_XC_MAX_PARAMETERS 64
#define DALTON_XC_PARAMETER_NAME 81
typedef struct {
    int component;
    char name[DALTON_XC_PARAMETER_NAME];
    double value;
} DaltonXCParameter;
typedef struct {
    double hf_weight, mp2_weight;
    int mp2_overridden, thresholds_set, parameter_count;
    double thresholds[4];
    DaltonXCParameter parameters[DALTON_XC_MAX_PARAMETERS];
} DaltonXCSettings;

enum DaltonXCStatus {
    DALTON_XC_OK = 0,
    DALTON_XC_ARGUMENT = 1,
    DALTON_XC_MEMORY = 2,
    DALTON_XC_FUNCTIONAL = 3,
    DALTON_XC_VERSION = 4,
    DALTON_XC_UNSUPPORTED = 5,
    DALTON_XC_NUMERICAL = 6
};

/* Configuration is copied and immutable until configure/reset; callers must
 * serialize these operations with evaluation. Failed configure leaves the
 * previous context intact. Polarized objects serve general spin variations;
 * owned unpolarized LDA/GGA objects serve explicitly singlet variations.
 * configure owns objects without activating SCF; select installs callbacks.
 * Defaults and alias presets are applied before user settings. Exchange and
 * derivative capabilities are derived after all parameters have been applied.
 */
int dalton_libxc_configure(size_t count, const DaltonXCComponent *components);
int dalton_libxc_configure_settings(size_t count,
    const DaltonXCComponent *components, const DaltonXCSettings *settings);
const DaltonXCSettings *dalton_libxc_settings(void);
/* Reconfigure the selected LIBXC backend transactionally and install matching
 * Dalton HF/PT2/range fields. Failed updates preserve the previous settings. */
int dalton_libxc_apply_settings(const DaltonXCSettings *settings);
void dalton_libxc_reset(void);
size_t dalton_libxc_count(void);
const DaltonXCComponent *dalton_libxc_configuration(void);
const char *dalton_libxc_version(void);
const char *dalton_libxc_component_name(size_t component);
/* Return the canonical fit name, or NULL when no parameterization matches.
 * Models: 0 D2, 1 D3(0), 2 D3(BJ). Optional output has five coefficients:
 * s6, alpha6, rs6/a1, rs8/a2, s8. Zero/negative coefficients are valid.
 * Identity includes every active component, preset and extra HF/MP2 weight;
 * arbitrary mixtures do not inherit constituent dispersion parameters. */
const char *dalton_libxc_dispersion(int model, double parameters[5]);

/* Metadata is copied out; no library objects escape the adapter. */
typedef struct {
    int family, kind, flags;
    int needs_gradient, needs_tau, needs_laplacian;
    int library_derivative_order, implemented_derivative_order;
    int response_derivative_order;
    double density_threshold, sigma_threshold, zeta_threshold, tau_threshold;
    double exact_exchange, omega, alpha, beta;
} DaltonXCMetadata;
int dalton_libxc_metadata(size_t component, DaltonXCMetadata *metadata);
/* Weighted exact exchange: [full_range + erf_weight*erf(omega*r)]/r.
 * Multiple nonzero erf contributions must share the same omega. */
typedef struct { double full_range, omega, erf_weight; } DaltonXCExchange;
int dalton_libxc_exchange(DaltonXCExchange *exchange);
/* Effective ingredient/order queries ignore zero-weight components, which
 * remain checked and stored in the configuration. An all-zero mixture is
 * the zero functional: no required ingredients and zero tensors through order
 * four, independent of inactive provider flags. Metadata stays per-component.
 * Minimum available/implemented order over nonzero components, or -1 if
 * unconfigured/unsupported. */
int dalton_libxc_derivative_order(void);
/* Available response order follows provider derivative capabilities.
 * Separate driver checks still protect unimplemented molecular operations. */
int dalton_libxc_response_derivative_order(void);

/* Ingredient queries are independent of the legacy LDA/GGA callback ABI. */
int dalton_libxc_needs_gradient(void);
int dalton_libxc_needs_tau(void);
int dalton_libxc_needs_meta(void);
int dalton_libxc_needs_laplacian(void);
/* Tau-only SCF interface; first derivatives of energy per volume in the
 * order rho_a,rho_b,sigma_aa,sigma_ab,sigma_bb,tau_a,tau_b.
 * No Laplacian placeholder is accepted for a functional requiring it.
 * Orders zero through two are implemented here; the Hessian uses
 * upper-triangle row order over the seven invariants. */
typedef struct { double rho[2], sigma[3], tau[2]; } DaltonXCIngredients;
typedef struct { double energy, first[7], second[28]; } DaltonXCSCFResult;
int dalton_libxc_evaluate_scf(size_t count, const DaltonXCIngredients *density,
                            int order, DaltonXCSCFResult *result);

/* Full meta-GGA API. The first seven invariants retain the tau API order;
 * lapl_a,lapl_b are appended. Hessian: upper-triangle row order, 45 entries.
 * Required Laplacians must be supplied explicitly, including their signs. */
typedef struct { double rho[2], sigma[3], tau[2], lapl[2]; } DaltonXCMGGAIngredients;
typedef struct { double energy, first[9], second[45]; } DaltonXCMGGAResult;
int dalton_libxc_evaluate_mgga(size_t count, const DaltonXCMGGAIngredients *density,
                             int order, DaltonXCMGGAResult *result);
/* Separate higher-order ABI: symmetric nondecreasing nine-invariant tuples.
 * The SCF result layout and its order-zero/two contract remain unchanged. */
typedef struct {
    DaltonXCMGGAResult base;
    double third[165], fourth[495];
} DaltonXCMGGAHigher;
int dalton_libxc_evaluate_mgga_higher(size_t count,
    const DaltonXCMGGAIngredients *density, int order, DaltonXCMGGAHigher *result);
/* Mixed Cartesian potential variations. Mask bits label up to three
 * independent perturbations; input/output [mask][spin][rho,gx,gy,gz,tau,lapl].
 * Mixed inputs are derivatives, not Taylor coefficients. Mask zero contains
 * the ground-state Cartesian ingredients. No spin projection or weight. */
void dalton_libxc_mgga_potential_jet(const DaltonXCMGGAHigher *derivatives,
    int perturbations, const double ingredients[8][2][6],
    double potential[8][2][6]);
/* Explicit tau-only closed-shell singlet contract, separate from spin tensors.
 * Derivatives of total rho, sigma, tau, lapl, in nondecreasing tuple order.
 * Provider thresholds are preserved with polarized projection near floors.
 * Production consumers retain the original spin arithmetic when regular()
 * rejects a tau_W block. Laplacian-dependent contexts remain polarized. */
typedef struct {
    double energy, first[4], second[10], third[20];
} DaltonXCMGGASinglet;
int dalton_libxc_mgga_singlet_available(void);
/* Retain the original spin arithmetic on ill-conditioned physical tau_W blocks. */
int dalton_libxc_mgga_singlet_regular(size_t, const DaltonXCMGGAIngredients *);
int dalton_libxc_evaluate_mgga_singlet(size_t count,
    const DaltonXCMGGAIngredients *density, int order, DaltonXCMGGASinglet *result);
void dalton_libxc_mgga_singlet_reduce(const DaltonXCMGGAHigher *, int order,
    DaltonXCMGGASinglet *);
/* Total Cartesian ingredients and potential; no grid weights or provider calls.
 * Mask zero is ground, 1/2 transitions, 3 their complete mixed variation. */
void dalton_libxc_mgga_singlet_jet(const DaltonXCMGGASinglet *, int perturbations,
    const double ingredients[4][6], double potential[4][6]);
/* Cartesian entries: rho,gradient_x/y/z,tau,lapl for each spin. */
void dalton_libxc_mgga_kernel(const DaltonXCMGGAResult *derivatives,
                             const double gradient[2][3],
                             const double transition[2][6],
                             double potential[2][6]);

/* Cartesian kernel applied to independent spin transitions. Each transition
 * and potential contains rho, three gradient components, then tau. Outputs
 * are the variation of the spin potential: contract the last entry with
 * grad(AO_mu).grad(AO_nu)/2. Includes the first-derivative sigma geometry. */
void dalton_libxc_tau_kernel(const DaltonXCSCFResult *derivatives,
                            const double gradient[2][3],
                            const double transition[2][5],
                            double potential[2][5]);

/* Per-point invariants are rho_a,rho_b,sigma_aa,sigma_ab,sigma_bb.
 * Hessian uses upper-triangle row order: 00,01,...04,11,...44.
 * Energy is per volume; gradients/Hessians differentiate that energy.
 * Each higher tensor enumerates nondecreasing variable-index tuples.
 * Evaluation overwrites outputs and uses bounded, call-local scratch.
 * Nonfinite provider results return DALTON_XC_NUMERICAL with a reproducer
 * diagnostic. Outputs must not be used after any failed evaluation. */
typedef struct {
    double energy;
    double first[5];
    double second[15];
    double third[35];
    double fourth[70];
} DaltonXCResult;
int dalton_libxc_evaluate(size_t count, const FunDensProp *density,
                         int order, DaltonXCResult *result);
/* Closed-shell quadratic response in Cartesian density/gradient variables.
 * y,z,yz contain a single-spin transition density followed by its three
 * gradient components. A triplet reverses the beta transition's sign.
 * Outputs differentiate the alpha/beta spin combination divided by two;
 * AO product-gradient contractions supply their usual additional factor.
 * Unlike ThirdDrv, this includes every nonlinear sigma-ab chain term and
 * does not divide by gradient magnitudes. */
typedef struct {
    double fock[4], y[4], z[4], yz[4];
} DaltonXCQuadratic;
void dalton_libxc_quadratic(const FunDensProp *density, double weight,
                           const double gradient[3], const double y[4],
                           const double z[4], const double yz[4],
                           int spin_y, int spin_z, DaltonXCQuadratic *result);
/* Independent alpha/beta Cartesian transitions, with spin signs already
 * applied by the caller. Each output is half the corresponding spin
 * potential/variation; the AO product-gradient contraction uses twice its
 * gradient entries. Ground-state gradients may be unequal or zero. */
void dalton_libxc_quadratic_ab(const FunDensProp *density, double weight,
                              const double gradient[2][3], const double y[2][4],
                              const double z[2][4], const double yz[2][4],
                              DaltonXCQuadratic result[2]);
/* Singlet derivatives of F(rho/2,rho/2,sigma/4,sigma/4,sigma/4),
 * used by cubic response without inverse gradient powers. */
void dalton_libxc_restricted_fourth(const FunDensProp *density, double weight,
                                  FourthDrv *result);
/* Pure applications of already evaluated tensors; no provider calls. */
void dalton_libxc_legacy_accumulate(void *, real, const FunDensProp *,
                                  const DaltonXCResult *, int);
void dalton_libxc_quadratic_ab_apply(const DaltonXCResult *, double,
    const double [2][3], const double [2][4], const double [2][4],
    const double [2][4], DaltonXCQuadratic [2]);
void dalton_libxc_quadratic_apply(const DaltonXCResult *, double,
    const double [3], const double [4], const double [4], const double [4],
    int, int, DaltonXCQuadratic *);
void dalton_libxc_restricted_fourth_apply(const DaltonXCResult *, double, FourthDrv *);
/* Total-density/squared-gradient tensors, packed by number of sigma indices
 * within each order. Only paired, parallel spin inputs are accepted. This is
 * an explicit singlet API: equal ground densities alone cannot authorize its
 * use for triplet variations. Results live only for the current block.
 * Provider threshold regions fall back to the polarized tensor reduction. */
typedef struct {
    double energy, first[2], second[3], third[4], fourth[5];
} DaltonXCRestricted;
int dalton_libxc_restricted_available(void);
int dalton_libxc_evaluate_restricted(size_t, const FunDensProp *, int,
                                    DaltonXCRestricted *);
void dalton_libxc_restricted_second_apply(const DaltonXCRestricted *, double,
                                         double, SecondDrv *);
void dalton_libxc_restricted_quadratic_apply(const DaltonXCRestricted *, double,
    const double [3], const double [4], const double [4], const double [4],
    DaltonXCQuadratic *);
void dalton_libxc_restricted_cubic_apply(const DaltonXCRestricted *, double, FourthDrv *);
/* Optional diagnostic counters; disabled during normal/timed evaluation.
 * Provider calls count configured components, not internal hybrid constituents.
 * API: 0 legacy, 1 invariant lower, 2 invariant higher, 3 restricted LDA/GGA singlet, 4 invariant singlet.
 * Family: LDA/GGA/MGGA.
 * Histogram includes genuine one-point requests and chunk tails. */
typedef struct {
    unsigned long long requests[5][5], points[5][5];
    unsigned long long provider[3][5][65];
} DaltonXCBatchStats;
void dalton_libxc_batch_stats_enable(int enabled);
void dalton_libxc_batch_stats_reset(void);
void dalton_libxc_batch_stats(DaltonXCBatchStats *);
/* Selection expands common names and consumes explicit components after LIBXC. */
int dalton_libxc_select(const char *components);
void dalton_libxc_require_order(int order);
void dalton_libxc_require_response_order(int order);
void dalton_libxc_require_excitation(int occupied, int open_shell);
void dalton_libxc_require_triplet(int occupied, int open_shell);
/* QR requires third derivatives; spin coupling limits live in the drivers. */
void dalton_libxc_require_quadratic_spin(int spin_y, int spin_z);
extern Functional LibxcFunctional;

#endif
