/* (C) 2026 Eric C. Brown */
/*
 * aim_host_basins.c -- host adapter over the basins of libaim 1.2.0.
 *
 * Without a replaced core there is one basin for every density maximum (tol_N = 5e-5 e, max 400000 rays):
 * aim_integrate_density_basins, or aim_integrate_density_basins_bie (tol_E = 3e-4 Ha) when interaction energies are
 * asked for (aim_host_density_basins). The library's rows are matched to the centres by their positions, each
 * aim_basin_report is unpacked into report_out9 and V_BIE and E_BIE are NaN without a pair density.
 *
 * Every nucleus needs a density maximum of its own within 0.3 bohr (AIM CONVENTIONS.md, K3); aim_host_check_maxima says
 * which nuclei have none and which maxima belong to no nucleus, and the host asks before it integrates. A maximum at no
 * nucleus gets a basin of its own.
 *
 * A centre whose core electrons the program replaced (core_replaced > 0, a pseudopotential) needs no density maximum
 * of its own: the full density always has a maximum at such a nucleus, only the valence density handed to the library
 * lacks it. Maxima within min(2.2, 0.48 d) bohr of it, d the distance to the nearest other nucleus, are its own shell
 * and belong to no other centre. All-electron nuclei keep their rules and are matched first.
 *
 * With a replaced core the library has one basin per nucleus (aim_host_integrate_basins, over
 * aim_integrate_basins_sym_tol): the density basins would give every maximum of a shell a row of its own (H2O with an
 * ECP: two rows around O, unconverged). A maximum at no nucleus outside the shells then has no basin, and the host
 * refuses the table.
 *
 * That holds only while the valence density has the molecule's basins, which two tests ask where a core was replaced.
 * Before anything is integrated, aim_host_check_shells asks for the shell of each such nucleus A: the density on the
 * line from A toward every other nucleus B must have a local maximum within min(2.2, 0.48 d) bohr of A, d = |A - B|
 * (a maximum at A counts). After the integration, the host refuses a basin with |L(Omega)| above 1e-4 hartree, whose
 * surfaces are not zero-flux surfaces of the density. Known limits of the shell test: it searches only the lines, and a
 * shell can be open beside them (the iodine valence shell of HI is open out to 40 degrees from the bond); the maximum
 * has no size threshold.
 *
 * SPDX-License-Identifier: MIT
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "aim.h"

#define HOST_TOL_N    5e-5 /* electrons per atom */
#define HOST_TOL_E    3e-4 /* hartree per atom */
#define HOST_MAX_RAYS 400000

#define HOST_NUCLEUS_RADIUS 0.3 /* bohr */
#define HOST_SHELL_RADIUS 2.2   /* bohr, the shell of maxima around a replaced core: at most this far, */
#define HOST_SHELL_FRACTION 0.48 /* and at most this fraction of the distance to the nearest other nucleus */
#define HOST_LINE_STEP 0.002     /* bohr */
#define AIM_HOST_REFUSED (-101) /* outside the library's status codes */

static double host_distance(const double *a, const double *b)
{
    return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

/* The number of all-electron nuclei without a maximum of their own, or AIM_ERR_NOMEM. A nucleus is a centre with atomic_number > 0
 * and a positive charge; ghost centres are none. The maxima are the (3,-3) points of the critical-point search; nuclei
 * and maxima are matched one to one, nearest pair first, and owned[i] is set for a maximum that a nucleus owns.
 * gap_out[4a] is -1 for a centre that needs nothing, else the distance to the nearest listed maximum (-2 when none is
 * listed), followed by its position. */
static int32_t host_nuclei_without_maximum(
    int32_t nat, const int32_t *atomic_number, const double *atomic_Z, const int32_t *core_replaced,
    const double *atom_xyz, int32_t n_cps, const aim_cp *cps, double *gap_out, int32_t *owned)
{
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    if (!owns) return AIM_ERR_NOMEM;
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_i = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0) || core_replaced[a] > 0) continue;
            for (int32_t i = 0; i < n_cps; ++i) {
                if (owned[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
                double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_i = i; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        owned[best_i] = 1;
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *gap = &gap_out[4 * a];
        gap[0] = -1.0;
        gap[1] = gap[2] = gap[3] = 0.0;
        if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0) || core_replaced[a] > 0) continue;
        ++missing;
        gap[0] = -2.0;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
            if (gap[0] < 0.0 || d < gap[0]) {
                gap[0] = d;
                memcpy(&gap[1], cps[i].xyz, 3u * sizeof(double));
            }
        }
    }
    free(owns);
    return missing;
}

/* Whether xyz lies in the shell of maxima of a nucleus whose core was replaced. */
static int host_in_replaced_core_shell(
    int32_t nat, const int32_t *atomic_number, const double *atomic_Z, const int32_t *core_replaced,
    const double *atom_xyz, const double *xyz)
{
    for (int32_t a = 0; a < nat; ++a) {
        if (core_replaced[a] <= 0 || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
        double radius = HOST_SHELL_RADIUS;
        for (int32_t b = 0; b < nat; ++b) {
            if (b == a || atomic_number[b] <= 0 || !(atomic_Z[b] > 0.0)) continue;
            double r = HOST_SHELL_FRACTION * host_distance(&atom_xyz[3 * a], &atom_xyz[3 * b]);
            if (r < radius) radius = r;
        }
        if (host_distance(xyz, &atom_xyz[3 * a]) <= radius) return 1;
    }
    return 0;
}

/* The densities at s = HOST_LINE_STEP (first + j), j < m, on the line from a toward b. */
static int32_t host_line_density(
    aim_ctx *ctx, const aim_wfn *wfn, const double *a, const double *b, int32_t first, int32_t m, double *rho)
{
    double d = host_distance(a, b);
    double *xyz = (double *)malloc(3u * (size_t)m * sizeof(*xyz));
    if (!xyz) return AIM_ERR_NOMEM;
    for (int32_t j = 0; j < m; ++j)
        for (int q = 0; q < 3; ++q) xyz[3 * j + q] = a[q] + HOST_LINE_STEP * (first + j) * (b[q] - a[q]) / d;
    int32_t rc = aim_eval_density_batch(ctx, wfn, m, xyz, 0, 0, rho, NULL, NULL, NULL, NULL, NULL);
    free(xyz);
    return rc;
}

/* 1 if the density on the line from a toward b has a local maximum within reach of a, 0 if not, or a library error.
 * depth_out is the density at the outermost such maximum over the density at the first minimum behind it toward b. */
static int32_t host_shell_toward(
    aim_ctx *ctx, const aim_wfn *wfn, const double *a, const double *b, double reach, double *depth_out)
{
    /* the samples start just behind the nucleus, so that a maximum at it is interior */
    int32_t first = -6, m = (int32_t)ceil(reach / HOST_LINE_STEP) + 2 - first, top = -1, rc;
    double d = host_distance(a, b);
    double *rho = (double *)malloc((size_t)m * sizeof(*rho));
    if (!rho) return AIM_ERR_NOMEM;
    rc = host_line_density(ctx, wfn, a, b, first, m, rho);
    if (rc != AIM_OK) goto done;
    for (int32_t j = 1; j < m - 1; ++j) {
        double s = HOST_LINE_STEP * (first + j);
        if (s >= -0.01 && s <= reach && rho[j] > rho[j - 1] && rho[j] >= rho[j + 1]) top = j;
    }
    if (top < 0) goto done;
    for (int32_t j = top;;) {
        while (j + 1 < m && rho[j + 1] <= rho[j]) ++j;
        if (j + 1 < m || HOST_LINE_STEP * (first + m - 1) >= d) { /* the minimum behind it, or b */
            *depth_out = rho[j] > 0.0 ? rho[top] / rho[j] : HUGE_VAL;
            break;
        }
        double *more = (double *)realloc(rho, (size_t)(m + 500) * sizeof(*rho));
        if (!more) { rc = AIM_ERR_NOMEM; goto done; }
        rho = more;
        rc = host_line_density(ctx, wfn, a, b, first + m, 500, rho + m);
        if (rc != AIM_OK) goto done;
        m += 500;
    }
done:
    free(rho);
    return rc != AIM_OK ? rc : top >= 0;
}

/* The number of nuclei with a replaced core whose shell is missing toward some other nucleus, or a library error. */
static int32_t host_cores_without_shell(
    aim_ctx *ctx, const aim_wfn *wfn, int32_t nat, const int32_t *atomic_number, const double *atomic_Z,
    const int32_t *core_replaced, const double *atom_xyz, double *shell_out)
{
    int32_t failing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *shell = &shell_out[4 * a];
        shell[0] = shell[1] = shell[2] = shell[3] = 0.0;
        if (core_replaced[a] <= 0 || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
        for (int32_t b = 0; b < nat; ++b) {
            if (b == a || atomic_number[b] <= 0 || !(atomic_Z[b] > 0.0)) continue;
            double reach = fmin(HOST_SHELL_RADIUS,
                                HOST_SHELL_FRACTION * host_distance(&atom_xyz[3 * a], &atom_xyz[3 * b]));
            double depth = 0.0;
            int32_t has = host_shell_toward(ctx, wfn, &atom_xyz[3 * a], &atom_xyz[3 * b], reach, &depth);
            if (has < 0) return has;
            if (!has) {
                shell[0] = b + 1;
                shell[1] = reach;
                ++failing;
                break;
            }
            if (shell[2] < 0.5 || depth < shell[3]) {
                shell[2] = b + 1;
                shell[3] = depth;
            }
        }
    }
    return failing;
}

/* The number of nuclei with a replaced core whose shell is missing toward some other nucleus, or a library error.
 * shell_out holds four numbers for each nucleus: the first partner without a shell (1-based, 0 for none) and the
 * radius, then the partner of its shallowest shell and that shell's depth, the density at its maximum over the density
 * at the first minimum behind it toward that partner (a diagnostic, no limit). */
AIM_API int32_t aim_host_check_shells(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t natom,
    const int32_t *atomic_number,   /* [natom], 0 for a ghost centre or a centre without basis functions */
    const double *atomic_Z,         /* [natom] */
    const int32_t *core_replaced,   /* [natom] */
    const double *atom_xyz,         /* [3 * natom] */
    double *shell_out);             /* [4 * natom] */

int32_t aim_host_check_shells(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t natom,
    const int32_t *atomic_number,
    const double *atomic_Z,
    const int32_t *core_replaced,
    const double *atom_xyz,
    double *shell_out)
{
    if (!wfn || natom <= 0 || !atomic_number || !atomic_Z || !core_replaced || !atom_xyz || !shell_out) {
        return AIM_ERR_ARG;
    }
    return host_cores_without_shell(ctx, wfn, natom, atomic_number, atomic_Z, core_replaced, atom_xyz, shell_out);
}

AIM_API int32_t aim_host_check_maxima(
    int32_t natom,
    const int32_t *atomic_number,   /* [natom], 0 for a ghost centre or a centre without basis functions */
    const double *atomic_Z,         /* [natom] */
    const int32_t *core_replaced,   /* [natom], core electrons the program replaced by a pseudopotential */
    const double *atom_xyz,         /* [3 * natom] */
    int32_t n_cps,                  /* what aim_find_critical_points returned */
    const aim_cp *cps,              /* [n_cps], its list */
    double *nucleus_gap_out,        /* [4 * natom] */
    int32_t max_extra,
    double *extra_out,              /* [4 * max_extra], maxima that belong to no nucleus: position and density */
    int32_t *n_extra_out);

/* Returns the number of all-electron nuclei without a maximum of their own (see above), a failed search's n_cps, or
 * AIM_ERR_NOMEM. *n_extra_out counts the listed maxima that no nucleus owns and that lie in no shell of a replaced
 * core; extra_out holds position and density of the first max_extra of them. */
int32_t aim_host_check_maxima(
    int32_t natom,
    const int32_t *atomic_number,
    const double *atomic_Z,
    const int32_t *core_replaced,
    const double *atom_xyz,
    int32_t n_cps,
    const aim_cp *cps,
    double *nucleus_gap_out,
    int32_t max_extra,
    double *extra_out,
    int32_t *n_extra_out)
{
    if (natom <= 0 || !atomic_number || !atomic_Z || !core_replaced || !atom_xyz || (n_cps > 0 && !cps) ||
        !nucleus_gap_out ||
        max_extra < 0 || (max_extra > 0 && !extra_out) || !n_extra_out) {
        return AIM_ERR_ARG;
    }
    *n_extra_out = 0;
    if (n_cps < 0) return n_cps;
    int32_t *owned = (int32_t *)calloc((size_t)n_cps + 1u, sizeof(*owned));
    if (!owned) return AIM_ERR_NOMEM;
    int32_t missing = host_nuclei_without_maximum(natom, atomic_number, atomic_Z, core_replaced, atom_xyz, n_cps, cps,
                                                  nucleus_gap_out, owned);
    for (int32_t i = 0; missing >= 0 && i < n_cps; ++i) {
        if (owned[i] || cps[i].type != AIM_CP_ATTRACTOR ||
            host_in_replaced_core_shell(natom, atomic_number, atomic_Z, core_replaced, atom_xyz, cps[i].xyz)) continue;
        if (*n_extra_out < max_extra) {
            memcpy(&extra_out[4 * *n_extra_out], cps[i].xyz, 3u * sizeof(double));
            extra_out[4 * *n_extra_out + 3] = cps[i].rho;
        }
        ++*n_extra_out;
    }
    free(owned);
    return missing;
}

/* The rows of nuclei are matched to the nuclei by position, nearest pair first; every other basin is that of a maximum
 * at no nucleus. row_atom[r] is the 1-based nucleus, 0 for such a maximum, -1 for a row that is no basin (a centre held
 * by the basin of another row, host_basin > 0) and -2 for a centre that no basin could be shown to contain
 * (host_basin < 0). Returns the number of nuclei without a basin, or AIM_ERR_NOMEM. */
static int32_t host_match_rows(
    int32_t nat, const int32_t *atomic_number, const double *atom_xyz,
    int32_t n_rows, const aim_atom_result *rows, int32_t *row_atom)
{
    int32_t *has = (int32_t *)calloc((size_t)nat, sizeof(*has));
    if (!has) return AIM_ERR_NOMEM;
    for (int32_t r = 0; r < n_rows; ++r) row_atom[r] = rows[r].host_basin > 0 ? -1 : (rows[r].host_basin < 0 ? -2 : 0);
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_r = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (has[a] || atomic_number[a] <= 0) continue;
            for (int32_t r = 0; r < n_rows; ++r) {
                if (row_atom[r] != 0) continue;
                double d = host_distance(rows[r].center, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_r = r; }
            }
        }
        if (best_a < 0) break;
        has[best_a] = 1;
        row_atom[best_r] = best_a + 1;
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (atomic_number[a] > 0 && !has[a]) ++missing;
    }
    free(has);
    return missing;
}

AIM_API int32_t aim_host_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t natom,
    const int32_t *atomic_number,   /* [natom], 0 for a ghost centre or a centre without basis functions */
    const double *atom_xyz,         /* [3 * natom] */
    int32_t compute_bie,
    int32_t max_rows,
    aim_atom_result *rows_out,      /* [max_rows] */
    int32_t *row_atom_out,          /* [max_rows], as host_match_rows gives it */
    double *report_out9,            /* [9 * max_rows], aim_basin_report members in order */
    int32_t *n_rows_out,
    double *summary_out3,           /* sum N, sum L, max |L| */
    int32_t *status_flags_out,      /* aim_density_basins_report.status_flags */
    int32_t *n_unconverged_out);

/* Returns AIM_OK; AIM_ERR_CONVERGE with the rows written, when a basin or the set did not converge;
 * AIM_ERR_UNSUPPORTED with the rows written but no V_BIE or E_BIE, when compute_bie is asked of a wavefunction without
 * a pair density; AIM_HOST_REFUSED when a nucleus has no basin; another failure of the library without rows. */
int32_t aim_host_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t natom,
    const int32_t *atomic_number,
    const double *atom_xyz,
    int32_t compute_bie,
    int32_t max_rows,
    aim_atom_result *rows_out,
    int32_t *row_atom_out,
    double *report_out9,
    int32_t *n_rows_out,
    double *summary_out3,
    int32_t *status_flags_out,
    int32_t *n_unconverged_out)
{
    if (!ctx || !wfn || natom <= 0 || !atomic_number || !atom_xyz || max_rows <= 0 || !rows_out || !row_atom_out ||
        !report_out9 || !n_rows_out || !summary_out3 || !status_flags_out || !n_unconverged_out) {
        return AIM_ERR_ARG;
    }
    *n_rows_out = 0;
    *status_flags_out = 0;
    *n_unconverged_out = 0;
    int32_t no_pair_density = 0;
    if (compute_bie) {
        int32_t tier = 0;
        int32_t rc_xc = aim_wfn_xc_info(wfn, &tier, NULL, NULL);
        if (rc_xc != AIM_OK) return rc_xc;
        if (tier == AIM_XC_UNAVAILABLE) {
            no_pair_density = 1;
            compute_bie = 0;
        }
    }
    memset(rows_out, 0, (size_t)max_rows * sizeof(*rows_out));
    memset(report_out9, 0, 9u * (size_t)max_rows * sizeof(double));
    aim_basin_report *reps = (aim_basin_report *)calloc((size_t)max_rows, sizeof(*reps));
    if (!reps) return AIM_ERR_NOMEM;

    aim_density_basins_report brep;
    memset(&brep, 0, sizeof(brep));
    int32_t rc = compute_bie
                     ? aim_integrate_density_basins_bie(ctx, wfn, NULL, HOST_TOL_N, HOST_TOL_E, HOST_MAX_RAYS, 1,
                                                        max_rows, rows_out, reps, &brep)
                     : aim_integrate_density_basins(ctx, wfn, NULL, HOST_TOL_N, HOST_MAX_RAYS, max_rows, rows_out,
                                                    reps, &brep);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        free(reps);
        return rc;
    }
    const int32_t n_rows = brep.n_basins < max_rows ? brep.n_basins : max_rows;
    const int32_t missing = host_match_rows(natom, atomic_number, atom_xyz, n_rows, rows_out, row_atom_out);
    if (missing != 0) {
        free(reps);
        return missing < 0 ? missing : AIM_HOST_REFUSED;
    }
    for (int32_t r = 0; r < n_rows; ++r) {
        double *rep = &report_out9[9 * r];
        rep[0] = reps[r].radial_error_N;
        rep[1] = reps[r].radial_error_L;
        rep[2] = reps[r].radial_error_E;
        rep[3] = reps[r].angular_error_N;
        rep[4] = reps[r].angular_error_E;
        rep[5] = (double)reps[r].n_rays;
        rep[6] = (double)reps[r].n_points;
        rep[7] = (double)reps[r].n_unconverged_panels;
        rep[8] = (double)reps[r].converged;
        if (!compute_bie) rows_out[r].V_BIE = rows_out[r].E_BIE = NAN;
        if (row_atom_out[r] != -1 && !reps[r].converged) ++*n_unconverged_out;
    }
    free(reps);
    *n_rows_out = n_rows;
    summary_out3[0] = brep.sum_N;
    summary_out3[1] = brep.sum_L;
    summary_out3[2] = brep.max_abs_L;
    *status_flags_out = (int32_t)brep.status_flags;
    return no_pair_density ? AIM_ERR_UNSUPPORTED : rc;
}

/* One basin per nucleus, for a molecule with a replaced core: its shell maxima stay with their nucleus. Returns AIM_OK
 * with every output written (also when basins did not converge; *n_unconverged_atoms_out counts them), or
 * AIM_ERR_UNSUPPORTED when compute_bie is asked of a wavefunction without a pair density. */
AIM_API int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,         /* [natom], or NULL */
    const double *atom_xyz,         /* [3 * natom], or NULL */
    int32_t compute_bie,
    int32_t sym_mode,               /* AIM_SYM_MAXIMAL or AIM_SYM_C1 */
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out, /* may be NULL */
    double *delta_pair_out,         /* may be NULL */
    double *summary_out4,           /* may be NULL */
    double *report_out9,            /* [9 * natom], aim_basin_report members in order */
    int32_t *n_unconverged_atoms_out);

int32_t aim_host_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t compute_bie,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out4,
    double *report_out9,
    int32_t *n_unconverged_atoms_out)
{
    if (!wfn || !atoms_out || !report_out9 || !n_unconverged_atoms_out) {
        return AIM_ERR_ARG;
    }
    *n_unconverged_atoms_out = 0;
    int32_t no_pair_density = 0;
    if (compute_bie) {
        int32_t tier = 0;
        int32_t rc_xc = aim_wfn_xc_info(wfn, &tier, NULL, NULL);
        if (rc_xc != AIM_OK) return rc_xc;
        if (tier == AIM_XC_UNAVAILABLE) {
            no_pair_density = 1;
            compute_bie = 0;
        }
    }
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat <= 0) return AIM_ERR_ARG;
    memset(atoms_out, 0, (size_t)nat * sizeof(aim_atom_result));
    memset(report_out9, 0, 9u * (size_t)nat * sizeof(double));

    aim_basin_report *reps = (aim_basin_report *)calloc((size_t)nat, sizeof(*reps));
    if (!reps) return AIM_ERR_NOMEM;

    int32_t rc = aim_integrate_basins_sym_tol(
        ctx, wfn, HOST_TOL_N, HOST_TOL_E, HOST_MAX_RAYS,
        compute_bie, sym_mode, unfold_full_orbit,
        atoms_out, reps, n_unique_computed_out, delta_pair_out, summary_out4);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        free(reps);
        return rc;
    }

    for (int32_t a = 0; a < nat; ++a) {
        double *rep = &report_out9[9 * a];
        rep[0] = reps[a].radial_error_N;
        rep[1] = reps[a].radial_error_L;
        rep[2] = reps[a].radial_error_E;
        rep[3] = reps[a].angular_error_N;
        rep[4] = reps[a].angular_error_E;
        rep[5] = (double)reps[a].n_rays;
        rep[6] = (double)reps[a].n_points;
        rep[7] = (double)reps[a].n_unconverged_panels;
        rep[8] = (double)reps[a].converged;

        if (atomic_Z) {
            /* A basin carries the charge of every nucleus inside it. The row of a nucleus held by the basin of another
             * row (host_basin > 0) is not a basin and carries none. */
            double z = atoms_out[a].host_basin > 0 ? 0.0 : atomic_Z[a];
            for (int32_t b = 0; b < nat; ++b) if (atoms_out[b].host_basin == a + 1) z += atomic_Z[b];
            atoms_out[a].nuclear_charge = z;
            atoms_out[a].q = z - atoms_out[a].N;
        }
        if (atom_xyz) memcpy(atoms_out[a].center, &atom_xyz[3 * a], 3u * sizeof(double));
        if (no_pair_density) { /* not computed: never E_BIE = G */
            atoms_out[a].V_BIE = atoms_out[a].E_BIE = NAN;
            rep[2] = rep[4] = NAN;
        }
        if (!reps[a].converged) ++*n_unconverged_atoms_out;
    }
    if (summary_out4 && no_pair_density) summary_out4[2] = NAN;
    free(reps);
    return no_pair_density ? AIM_ERR_UNSUPPORTED : AIM_OK;
}
