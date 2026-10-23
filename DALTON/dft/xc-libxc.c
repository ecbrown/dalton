/* Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later */
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <xc.h>
#include <xc_funcs.h>
#ifdef VAR_MPI
#include <mpi.h>
#endif

#include "xc-backend.h"
#include "general.h"
#include "xc-libxc-aliases.h"
#include "xc-libxc-dispersion.h"

#if XC_MAJOR_VERSION != 7
#error Dalton currently supports libxc 7.x
#endif

/* Packing and chain rules are generated from multi-indices, independently
 * of libxc/Fortran integer sizes. Offset assertions protect the legacy ABI. */
typedef struct { unsigned char order, target; unsigned short base;
                 unsigned char dimension, packed, lda; } XCRawEntry;
typedef struct { unsigned char order, index, coefficient, alpha_power, beta_power; } XCChainTerm;
typedef struct { size_t offset; unsigned short begin; unsigned char count; } XCLegacyEntry;
#include "xc-libxc-generated.h"
#include "xc-libxc-mgga-generated.h"

static double *result_order(DaltonXCResult *r, int order)
{
    switch (order) {
    case 1: return r->first;
    case 2: return r->second;
    case 3: return r->third;
    default: return r->fourth;
    }
}

static const double *result_order_const(const DaltonXCResult *r, int order)
{
    switch(order) {
    case 1: return r->first;
    case 2: return r->second;
    case 3: return r->third;
    default: return r->fourth;
    }
}

static size_t component_count;
static DaltonXCComponent *configuration;
static xc_func_type **objects, **restricted_objects;
static double restricted_density_threshold, restricted_sigma_threshold, restricted_tau_threshold;
static int restricted_conventional;
static int configured_order = -1;
static int configured_response_order = -1;
static DaltonXCExchange configured_exchange;
static DaltonXCSettings configured_settings;
static int configured_custom_parameters;
/* -2: not resolved, -1: no canonical dispersion identity. */
static int dispersion_fit = -2;

static int is_gga(const xc_func_type *);
static int is_mgga(const xc_func_type *);
static DaltonXCBatchStats batch_stats;
static int batch_counting, batch_diagnostics_initialized, batch_rank;
static void batch_report(void)
{
    const char *path=getenv("DALTON_LIBXC_BATCH_TRACE");
    if(!path || !*path)return;
    /* MPI ranks must not truncate/interleave the same diagnostic file.
     * Capture rank before finalization; the report runs from atexit. */
    char *rank_path=NULL;
    if(batch_rank) {
        rank_path=malloc(strlen(path)+32);
        if(!rank_path)return;
        sprintf(rank_path,"%s.rank%d",path,batch_rank);
    }
    FILE *file=fopen(rank_path ? rank_path : path,"w");
    free(rank_path);
    if(!file)return;
    for(int api=0;api<5;++api)for(int order=0;order<5;++order)
        if(batch_stats.requests[api][order])
            fprintf(file,"request %d %d %llu %llu\n",api,order,
                batch_stats.requests[api][order],batch_stats.points[api][order]);
    for(int family=0;family<3;++family)for(int order=0;order<5;++order)
        for(int n=1;n<=64;++n)if(batch_stats.provider[family][order][n])
            fprintf(file,"provider %d %d %d %llu\n",family,order,n,
                batch_stats.provider[family][order][n]);
    fclose(file);
}
void dalton_libxc_batch_stats_enable(int enabled) {batch_counting=enabled!=0;}
void dalton_libxc_batch_stats_reset(void) {memset(&batch_stats,0,sizeof(batch_stats));}
void dalton_libxc_batch_stats(DaltonXCBatchStats *out) {if(out)*out=batch_stats;}
static void batch_request(int api,int order,size_t count)
{
    if(!batch_diagnostics_initialized) {
        batch_diagnostics_initialized=1;
        const char *path=getenv("DALTON_LIBXC_BATCH_TRACE");
        if(path && *path){
#ifdef VAR_MPI
            int initialized;
            MPI_Initialized(&initialized);
            if(initialized)MPI_Comm_rank(MPI_COMM_WORLD,&batch_rank);
#endif
            batch_counting=1;atexit(batch_report);
        }
    }
    if(batch_counting && count) {
        ++batch_stats.requests[api][order];batch_stats.points[api][order]+=count;
    }
}
static void batch_provider(const xc_func_type *p,int order,size_t count)
{
    if(batch_counting && count<=64) {
        int family=is_mgga(p) ? 2 : is_gga(p) ? 1 : 0;
        ++batch_stats.provider[family][order][count];
    }
}

static void release(size_t count, xc_func_type **funcs, DaltonXCComponent *spec)
{
    size_t i;
    for (i = 0; i < count; ++i) {
        xc_func_end(funcs[i]);
        xc_func_free(funcs[i]);
    }
    free(funcs);
    free(spec);
}

void dalton_libxc_reset(void)
{
    if (restricted_objects) release(component_count, restricted_objects, NULL);
    restricted_objects = NULL;
    restricted_density_threshold = restricted_sigma_threshold = restricted_tau_threshold = 0;
    restricted_conventional=0;
    release(component_count, objects, configuration);
    component_count = 0;
    objects = NULL;
    configured_order = configured_response_order = -1;
    configuration = NULL;
    memset(&configured_settings, 0, sizeof(configured_settings));
    configured_custom_parameters = 0;
    dispersion_fit = -2;
    memset(&configured_exchange, 0, sizeof(configured_exchange));
}

static int compatible(const xc_func_type *object);
static int apply_parameters(xc_func_type *p, int preset)
{
    if (!preset) return 1;
    if (preset < 1 || preset > ELEMENTS(xc_parameter_presets)) return 0;
    const XCParameterPreset *params = &xc_parameter_presets[preset-1];
    const xc_func_info_type *info = xc_func_get_info(p);
    if (xc_functional_get_number(params->component) != xc_func_info_get_number(info)) return 0;
    for (int i = 0; i < params->count; ++i) {
        int found = 0;
        for (int j = 0; j < xc_func_info_get_n_ext_params(info); ++j)
            if (!strcmp(params->names[i], xc_func_info_get_ext_params_name(info, j))) found = 1;
        if (!found) return 0;
        xc_func_set_ext_params_name(p, params->names[i], params->values[i]);
    }
    return 1;
}
static int is_mgga(const xc_func_type *object)
{
    int family = xc_func_info_get_family(xc_func_get_info(object));
    return family == XC_FAMILY_MGGA || family == XC_FAMILY_HYB_MGGA;
}
static int is_gga(const xc_func_type *object)
{
    int family = xc_func_info_get_family(xc_func_get_info(object));
    return family == XC_FAMILY_GGA || family == XC_FAMILY_HYB_GGA;
}

static int exchange_for(size_t count, xc_func_type **funcs,
                        const DaltonXCComponent *spec, DaltonXCExchange *out)
{
    size_t i;
    memset(out, 0, sizeof(*out));
    for (i = 0; i < count; ++i) {
        double omega, alpha, beta, w = spec[i].weight;
        int flags = xc_func_info_get_flags(xc_func_get_info(funcs[i]));
        if (w == 0) continue;
        xc_hyb_cam_coef(funcs[i], &omega, &alpha, &beta);
        if (!isfinite(omega) || omega < 0 || !isfinite(alpha) || !isfinite(beta))
            return DALTON_XC_UNSUPPORTED;
        if (flags & (XC_FLAGS_HYB_CAMY | XC_FLAGS_HYB_LCY))
            return DALTON_XC_UNSUPPORTED;
        if (flags & (XC_FLAGS_HYB_CAM | XC_FLAGS_HYB_LC)) {
            out->full_range += w*(alpha + beta);
            if (omega != 0 && beta != 0) {
                if (out->omega != 0 && out->omega != omega) {
                    fun_printf("LIBXC: different nonzero range parameters cannot be combined in Dalton's single-omega exchange kernel.");
                    return DALTON_XC_UNSUPPORTED;
                }
                out->omega = omega;
                out->erf_weight -= w*beta;
            }
        } else {
            out->full_range += w*xc_hyb_exx_coef(funcs[i]);
        }
        if (!isfinite(out->full_range) || !isfinite(out->erf_weight))
            return DALTON_XC_ARGUMENT;
    }
    if (out->erf_weight == 0) out->omega = 0;
    return DALTON_XC_OK;
}

int dalton_libxc_exchange(DaltonXCExchange *exchange)
{
    if (!exchange || !component_count) return DALTON_XC_ARGUMENT;
    int status = exchange_for(component_count, objects, configuration, exchange);
    if (status == DALTON_XC_OK) exchange->full_range += configured_settings.hf_weight;
    return status;
}
static int object_derivative_order(const xc_func_type *object)
{
    const int bits[] = {XC_FLAGS_HAVE_EXC, XC_FLAGS_HAVE_VXC, XC_FLAGS_HAVE_FXC,
                        XC_FLAGS_HAVE_KXC, XC_FLAGS_HAVE_LXC};
    int i, flags = xc_func_info_get_flags(xc_func_get_info(object));
    if (!compatible(object)) return -1;
    for (i = 0; i < 5 && (flags & bits[i]); ++i) {}
    return i - 1;
}

/* Match the effective threshold policy of every contributing constituent.
 * Near density/sigma floors, polarized and unpolarized clipping need not
 * commute with restriction. Retain the original polarized result there. */
static void restricted_thresholds(const xc_func_type *p)
{
    if (p->dens_threshold > restricted_density_threshold)
        restricted_density_threshold=p->dens_threshold;
    if ((is_gga(p) || is_mgga(p)) && p->sigma_threshold > restricted_sigma_threshold)
        restricted_sigma_threshold=p->sigma_threshold;
    if (is_mgga(p) && p->tau_threshold > restricted_tau_threshold)
        restricted_tau_threshold=p->tau_threshold;
    for (int i=0;i<p->n_func_aux;++i)
        if (!p->mix_coef || p->mix_coef[i]!=0) restricted_thresholds(p->func_aux[i]);
}

static int settings_valid(size_t count, const DaltonXCSettings *s)
{
    if (!s || !isfinite(s->hf_weight) || !isfinite(s->mp2_weight) ||
        s->parameter_count < 0 || s->parameter_count > DALTON_XC_MAX_PARAMETERS ||
        (s->thresholds_set != 0 && s->thresholds_set != 1) ||
        (s->mp2_overridden != 0 && s->mp2_overridden != 1)) return 0;
    if (s->thresholds_set) {
        for (int j=0;j<4;++j)
            if (!isfinite(s->thresholds[j]) || s->thresholds[j] < 0) return 0;
        if (s->thresholds[2] >= 1) return 0;
    }
    for (int j=0;j<s->parameter_count;++j) {
        const DaltonXCParameter *p=s->parameters+j;
        if (p->component < 1 || (size_t)p->component > count ||
            !p->name[0] || !memchr(p->name,0,sizeof(p->name)) ||
            !isfinite(p->value)) return 0;
        for (int k=0;k<j;++k)
            if (s->parameters[k].component==p->component &&
                !strcmp(s->parameters[k].name,p->name)) return 0;
    }
    return 1;
}

static int apply_settings(xc_func_type *p, size_t component,
                          const DaltonXCSettings *s, int *changed)
{
    const xc_func_info_type *info=xc_func_get_info(p);
    for (int j=0;j<s->parameter_count;++j) {
        const DaltonXCParameter *value=s->parameters+j;
        if ((size_t)value->component != component+1) continue;
        int index;
        for (index=0;index<xc_func_info_get_n_ext_params(info);++index)
            if (!strcmp(value->name,xc_func_info_get_ext_params_name(info,index))) break;
        if (index==xc_func_info_get_n_ext_params(info)) {
            fun_printf("LIBXC: component %zu has no external parameter %s.",component+1,value->name);
            return 0;
        }
        if (!strncmp(value->name,"_omega",6) && value->value<0) {
            fun_printf("LIBXC: range parameter %s must be nonnegative.",value->name);
            return 0;
        }
        if (xc_func_get_ext_params_value(p,index) != value->value) *changed=1;
        xc_func_set_ext_params_name(p,value->name,value->value);
    }
    if (s->thresholds_set) {
        xc_func_set_dens_threshold(p,s->thresholds[0]);
        xc_func_set_sigma_threshold(p,s->thresholds[1]);
        xc_func_set_zeta_threshold(p,s->thresholds[2]);
        xc_func_set_tau_threshold(p,s->thresholds[3]);
    }
    return 1;
}

static int configure(size_t count, const DaltonXCComponent *components,
                     int require_compatible, const DaltonXCSettings *settings)
{
    size_t i;
    int major, minor, micro;
    static int exit_registered;
    xc_func_type **next;
    DaltonXCComponent *spec;
    DaltonXCExchange exchange = {0};
    /* The caller may supply the current settings, which reset releases. */
    if (!settings_valid(count,settings)) return DALTON_XC_ARGUMENT;
    DaltonXCSettings snapshot=*settings;
    int custom_parameters=0;

    /* Bounds also make counts safely transferable using MPI's C int ABI. */
    if (!count || !components || count > INT_MAX ||
        count > SIZE_MAX / sizeof(*next) || count > SIZE_MAX / sizeof(*spec))
        return DALTON_XC_ARGUMENT;
    for (i = 0; i < count; ++i) {
        if (components[i].id <= 0 ||
            !isfinite(components[i].weight))
            return DALTON_XC_ARGUMENT;
    }
    xc_version(&major, &minor, &micro);
    if (major != 7) return DALTON_XC_VERSION;
    next = calloc(count, sizeof(*next));
    spec = malloc(count * sizeof(*spec));
    if (!next || !spec) {
        free(next);
        free(spec);
        return DALTON_XC_MEMORY;
    }
    memcpy(spec, components, count * sizeof(*spec));
    for (i = 0; i < count; ++i) {
        /* libxc 7.0.0 allocates an info record before rejecting an unknown
         * ID, then loses that record. Validate IDs before calling init. */
        if (xc_family_from_id(spec[i].id, NULL, NULL) == XC_FAMILY_UNKNOWN) {
            release(i, next, spec);
            return DALTON_XC_FUNCTIONAL;
        }
        next[i] = xc_func_alloc();
        if (!next[i]) {
            release(i, next, spec);
            return DALTON_XC_MEMORY;
        }
        if (xc_func_init(next[i], spec[i].id, XC_POLARIZED) != 0) {
            /* Some failure paths in libxc already call end themselves. */
            if (xc_func_get_info(next[i])) xc_func_end(next[i]);
            xc_func_free(next[i]);
            release(i, next, spec);
            return DALTON_XC_FUNCTIONAL;
        }
        if (!apply_parameters(next[i], spec[i].parameter_set)) {
            release(i+1, next, spec);
            return DALTON_XC_ARGUMENT;
        }
        int changed=0;
        if (!apply_settings(next[i],i,&snapshot,&changed)) {
            release(i+1,next,spec);
            return DALTON_XC_ARGUMENT;
        }
        if (spec[i].weight != 0 && changed) custom_parameters=1;
    }
    if (require_compatible) {
        for (i = 0; i < count; ++i) {
            if (!compatible(next[i])) {
                fun_printf("LIBXC component %d (%s) is unsupported.",
                           spec[i].id, xc_func_info_get_name(xc_func_get_info(next[i])));
                fun_printf("Requires a 3D LDA/GGA/meta-GGA energy and potential; Yukawa kernels and nonlocal correlation are unsupported.");
                release(count, next, spec);
                return DALTON_XC_UNSUPPORTED;
            }
        }
        {
            int status = exchange_for(count, next, spec, &exchange);
            exchange.full_range += snapshot.hf_weight;
            if (!isfinite(exchange.full_range)) status = DALTON_XC_ARGUMENT;
            if (status != DALTON_XC_OK) {
                release(count, next, spec);
                return status;
            }
        }
    }
    if (!exit_registered) {
        if (atexit(dalton_libxc_reset) != 0) {
            release(count, next, spec);
            return DALTON_XC_MEMORY;
        }
        exit_registered = 1;
    }
    xc_func_type **singlet = NULL;
    int conventional = 1, singlet_compatible = 1;
    for (i=0;i<count;++i) if (spec[i].weight != 0) {
        if (is_mgga(next[i])) conventional=0;
        if (xc_func_info_get_flags(xc_func_get_info(next[i])) & XC_FLAGS_NEEDS_LAPLACIAN)
            singlet_compatible=0;
        if (!compatible(next[i])) conventional=singlet_compatible=0;
    }
    if (singlet_compatible) {
        singlet=calloc(count,sizeof(*singlet));
        if (!singlet) { release(count,next,spec); return DALTON_XC_MEMORY; }
        for (i=0;i<count;++i) {
            singlet[i]=xc_func_alloc();
            if (!singlet[i]) {
                release(i,singlet,NULL); release(count,next,spec);
                return DALTON_XC_MEMORY;
            }
            if (xc_func_init(singlet[i],spec[i].id,XC_UNPOLARIZED)) {
                if (xc_func_get_info(singlet[i])) xc_func_end(singlet[i]);
                xc_func_free(singlet[i]);
                release(i,singlet,NULL); release(count,next,spec);
                return DALTON_XC_FUNCTIONAL;
            }
            if (!apply_parameters(singlet[i], spec[i].parameter_set)) {
                release(i+1,singlet,NULL); release(count,next,spec);
                return DALTON_XC_ARGUMENT;
            }
            int changed=0;
            if (!apply_settings(singlet[i],i,&snapshot,&changed)) {
                release(i+1,singlet,NULL); release(count,next,spec);
                return DALTON_XC_ARGUMENT;
            }
        }
    }
    dalton_libxc_reset();
    restricted_objects=singlet;
    restricted_conventional=conventional;
    component_count = count;
    configuration = spec;
    objects = next;
    configured_exchange = exchange;
    configured_settings = snapshot;
    configured_custom_parameters = custom_parameters;
    /* Keep inactive components for reporting/reconstruction, but derive the
     * execution contract only from terms that contribute. An all-zero mixture
     * is the zero functional, with zero tensors through every adapter order. */
    configured_order = configured_response_order = 4;
    for (i = 0; i < count; ++i) {
        if (spec[i].weight == 0) continue;
        if (singlet) { restricted_thresholds(next[i]); restricted_thresholds(singlet[i]); }
        int order = object_derivative_order(next[i]);
        int response = order;
        if (order < configured_order) configured_order = order;
        if (response < configured_response_order) configured_response_order = response;
    }
    return DALTON_XC_OK;
}

int dalton_libxc_configure(size_t count, const DaltonXCComponent *components)
{
    const DaltonXCSettings defaults={0};
    return configure(count, components, 0, &defaults);
}

int dalton_libxc_configure_settings(size_t count,
    const DaltonXCComponent *components, const DaltonXCSettings *settings)
{ return configure(count,components,1,settings); }

const DaltonXCSettings *dalton_libxc_settings(void) { return &configured_settings; }

static void install_settings(void)
{
    fun_set_hf_weight(configured_exchange.full_range);
    fun_set_mp2_weight(configured_settings.mp2_weight);
    fun_set_cam_param(1,&configured_exchange.omega,&configured_exchange.erf_weight);
    LibxcFunctional.highest_tested_resp_order = configured_response_order-1;
}

int dalton_libxc_apply_settings(const DaltonXCSettings *settings)
{
    if (selected_func!=&LibxcFunctional) return DALTON_XC_ARGUMENT;
    int status=configure(component_count,configuration,1,settings);
    if (status==DALTON_XC_OK) install_settings();
    return status;
}

/* One effective settings path for legacy PT2 input and Libxc options. */
void FSYM(dftlibxcmp2)(const real *weight)
{
    DaltonXCSettings settings=configured_settings;
    settings.mp2_weight=*weight; settings.mp2_overridden=1;
    if (dalton_libxc_apply_settings(&settings)!=DALTON_XC_OK)
        dalton_quit("LIBXC: invalid .KSPT2 weight; expected a finite number.");
}

static int input_real(char *text, double *value)
{
    /* Retain ordinary Fortran D-exponent input at the C parser boundary. */
    for (char *p=text;*p;++p) if (*p=='D' || *p=='d') *p='e';
    char *end; errno=0; *value=strtod(text,&end);
    return !errno && end!=text && !*end && isfinite(*value);
}

void FSYM(dftlibxcoptions)(const integer *count, const integer *kind,
                           const char *lines, integer length)
{
    if (selected_func!=&LibxcFunctional)
        dalton_quit(".XCPARM/.XCTHR require a selected LIBXC functional.");
    if (*count<0 || *count>DALTON_XC_MAX_PARAMETERS || length<1 || length>1024)
        dalton_quit("LIBXC: invalid settings input block.");
    DaltonXCSettings settings=configured_settings;
    for (integer i=0;i<*count;++i) {
        char line[1025], token[4][81], extra;
        memcpy(line,lines+(size_t)i*length,(size_t)length); line[length]=0;
        char *comment=strpbrk(line,"!#");
        if (comment) *comment=0;
        if (kind[i]==1) {
            if (sscanf(line,"%80s %80s %80s %c",token[0],token[1],token[2],&extra)!=3)
                dalton_quit(".XCPARM expects component_index parameter_name value.");
            char *end; errno=0; long component=strtol(token[0],&end,10);
            double value=0;
            if (errno || end==token[0] || *end || component<1 ||
                (size_t)component>component_count || !input_real(token[2],&value))
                dalton_quit("LIBXC: invalid .XCPARM component index or finite value.");
            int j;
            for (j=0;j<settings.parameter_count;++j)
                if (settings.parameters[j].component==component &&
                    !strcmp(settings.parameters[j].name,token[1])) break;
            if (j==DALTON_XC_MAX_PARAMETERS)
                dalton_quit("LIBXC: too many external parameter overrides.");
            if (j==settings.parameter_count) ++settings.parameter_count;
            settings.parameters[j].component=(int)component;
            strcpy(settings.parameters[j].name,token[1]);
            settings.parameters[j].value=value;
        } else if (kind[i]==2) {
            if (sscanf(line,"%80s %80s %80s %80s %c",token[0],token[1],token[2],token[3],&extra)!=4)
                dalton_quit(".XCTHR expects density sigma zeta tau thresholds.");
            for (int j=0;j<4;++j)
                if (!input_real(token[j],settings.thresholds+j))
                    dalton_quit("LIBXC: .XCTHR requires finite thresholds.");
            settings.thresholds_set=1;
        } else dalton_quit("LIBXC: invalid settings directive.");
    }
    if (dalton_libxc_apply_settings(&settings)!=DALTON_XC_OK)
        dalton_quit("LIBXC settings rejected: check parameter names, nonnegative thresholds, zeta < 1 and compatible exchange ranges.");
}

size_t dalton_libxc_count(void) { return component_count; }
const DaltonXCComponent *dalton_libxc_configuration(void) { return configuration; }
const char *dalton_libxc_version(void) { return xc_version_string(); }
const char *dalton_libxc_component_name(size_t i)
{
    return i < component_count ? xc_func_info_get_name(xc_func_get_info(objects[i])) : NULL;
}

/* Explicit default-integer to C-int conversion at the Fortran boundary.
 * Status is returned in Dalton's default integer kind; no libxc pointer crosses
 * this boundary. Initialization alone does not activate functional callbacks.
 */
void FSYM(dftlibxcinit)(const integer *count, const integer *ids,
                       const real *weights, integer *status)
{
    size_t i;
    DaltonXCComponent *spec;
    *status = DALTON_XC_ARGUMENT;
    if (*count <= 0 || *count > INT_MAX || !ids || !weights ||
        (size_t)*count > SIZE_MAX / sizeof(*spec)) return;
    spec = calloc((size_t)*count, sizeof(*spec));
    if (!spec) { *status = DALTON_XC_MEMORY; return; }
    for (i = 0; i < (size_t)*count; ++i) {
        if (ids[i] <= 0 || ids[i] > INT_MAX) { free(spec); return; }
        spec[i].id = (int)ids[i];
        spec[i].weight = weights[i];
    }
    *status = (integer)dalton_libxc_configure((size_t)*count, spec);
    free(spec);
}

void FSYM(dftlibxcreset)(void) { dalton_libxc_reset(); }

/* Compatibility describes ingredients and kernels, not a functional allowlist.
 * All provider tensors are used as supplied, subject to advertised orders. */
static int compatible(const xc_func_type *object)
{
    const xc_func_info_type *info = xc_func_get_info(object);
    int family = xc_func_info_get_family(info);
    int flags = xc_func_info_get_flags(info);
    int kind = xc_func_info_get_kind(info);
    int needed = XC_FLAGS_HAVE_EXC | XC_FLAGS_HAVE_VXC;
    int forbidden = XC_FLAGS_VV10 | XC_FLAGS_HYB_CAMY | XC_FLAGS_HYB_LCY;
    return (family == XC_FAMILY_LDA || family == XC_FAMILY_HYB_LDA ||
            family == XC_FAMILY_GGA || family == XC_FAMILY_HYB_GGA ||
            family == XC_FAMILY_MGGA || family == XC_FAMILY_HYB_MGGA) &&
           (kind == XC_EXCHANGE || kind == XC_CORRELATION ||
            kind == XC_EXCHANGE_CORRELATION) &&
           (flags & needed) == needed && (flags & XC_FLAGS_3D) &&
           !(flags & forbidden);
}

int dalton_libxc_metadata(size_t i, DaltonXCMetadata *m)
{
    const xc_func_type *p;
    const xc_func_info_type *info;
    int bits[] = {XC_FLAGS_HAVE_EXC, XC_FLAGS_HAVE_VXC, XC_FLAGS_HAVE_FXC,
                  XC_FLAGS_HAVE_KXC, XC_FLAGS_HAVE_LXC};
    int j;
    if (i >= component_count || !m) return DALTON_XC_ARGUMENT;
    p = objects[i]; info = xc_func_get_info(p);
    memset(m, 0, sizeof(*m));
    m->family = xc_func_info_get_family(info);
    m->kind = xc_func_info_get_kind(info);
    m->flags = xc_func_info_get_flags(info);
    m->needs_gradient = m->family == XC_FAMILY_GGA || m->family == XC_FAMILY_HYB_GGA ||
                        m->family == XC_FAMILY_MGGA || m->family == XC_FAMILY_HYB_MGGA;
    m->needs_tau = !!(m->flags & XC_FLAGS_NEEDS_TAU);
    m->needs_laplacian = !!(m->flags & XC_FLAGS_NEEDS_LAPLACIAN);
    m->library_derivative_order = -1;
    for (j = 0; j < 5 && (m->flags & bits[j]); ++j)
        m->library_derivative_order = j;
    m->implemented_derivative_order = object_derivative_order(p);
    m->response_derivative_order = object_derivative_order(p);
    m->density_threshold = p->dens_threshold;
    m->sigma_threshold = p->sigma_threshold;
    m->zeta_threshold = p->zeta_threshold;
    m->tau_threshold = p->tau_threshold;
    m->exact_exchange = xc_hyb_exx_coef(p);
    xc_hyb_cam_coef(p, &m->omega, &m->alpha, &m->beta);
    return DALTON_XC_OK;
}

static int needs_flag(int flag)
{
    size_t i;
    for (i = 0; i < component_count; ++i)
        if (configuration[i].weight != 0 &&
            (xc_func_info_get_flags(xc_func_get_info(objects[i])) & flag)) return 1;
    return 0;
}
int dalton_libxc_needs_meta(void)
{
    for (size_t i = 0; i < component_count; ++i)
        if (configuration[i].weight != 0 && is_mgga(objects[i])) return 1;
    return 0;
}
int dalton_libxc_needs_tau(void) { return needs_flag(XC_FLAGS_NEEDS_TAU); }
int dalton_libxc_needs_laplacian(void) { return needs_flag(XC_FLAGS_NEEDS_LAPLACIAN); }
int dalton_libxc_needs_gradient(void)
{
    size_t i;
    for (i = 0; i < component_count; ++i)
        if (configuration[i].weight != 0 &&
            (is_gga(objects[i]) || is_mgga(objects[i]))) return 1;
    return 0;
}

int dalton_libxc_derivative_order(void) { return configured_order; }
int dalton_libxc_response_derivative_order(void) { return configured_response_order; }

/* Only conventional names ignore punctuation. Explicit libxc names and IDs
 * retain their original interpretation, including exchange-only components. */
static void common_key(const char *name, char key[81])
{
    size_t n = 0;
    for (; *name && n < 80; ++name)
        if (*name != '-' && *name != '_') key[n++] = toupper((unsigned char)*name);
    key[n] = '\0';
}

typedef struct {
    DaltonXCComponent components[40];
    size_t count, terms;
    double hf, mp2;
} XCSelection;

static int append_component(XCSelection *selection, int id, double weight)
{
    if (selection->count == ELEMENTS(selection->components) || !isfinite(weight)) return 0;
    selection->components[selection->count++] = (DaltonXCComponent){id, weight};
    return 1;
}

/* Discover common suffixes from the linked library rather than maintaining a
 * version-specific registry. Prefer a complete XC identity; otherwise combine
 * its exchange and correlation, even when they belong to different families.
 * Ambiguous suffixes must be spelled out using explicit libxc names. */
static int common_components(const char *key, XCSelection *selection, double weight)
{
    int count = xc_number_of_functionals(), found[3] = {0}, ambiguous[3] = {0};
    int *ids = malloc((size_t)count * sizeof(*ids));
    if (!ids) return 0;
    xc_available_functional_numbers(ids);
    for (int i = 0; i < count; ++i) {
        char *name = xc_functional_get_name(ids[i]);
        const char *suffix = NULL;
        int kind = -1;
        char normalized[81];
        if (name) {
            if ((suffix = strstr(name, "_xc_"))) { kind = 2; suffix += 4; }
            else if ((suffix = strstr(name, "_x_"))) { kind = 0; suffix += 3; }
            else if ((suffix = strstr(name, "_c_"))) { kind = 1; suffix += 3; }
            if (suffix) {
                common_key(suffix, normalized);
                if (!strcmp(key, normalized)) {
                    if (found[kind]) ambiguous[kind] = 1;
                    found[kind] = ids[i];
                }
            }
        }
        free(name);
    }
    free(ids);
    if (found[2]) return !ambiguous[2] && append_component(selection, found[2], weight);
    if (ambiguous[0] || ambiguous[1]) return 0;
    if (found[0] && !append_component(selection, found[0], weight)) return 0;
    if (found[1] && !append_component(selection, found[1], weight)) return 0;
    return found[0] || found[1];
}

static int parse_components(const char *line, double factor, XCSelection *selection, int depth)
{
    const char *cursor = line;
    if (depth > 8) return 0;
    while (*cursor) {
        char token[256], key[81], *name, *end;
        size_t length;
        long id;
        double weight = factor;
        while (isspace((unsigned char)*cursor)) ++cursor;
        if (!*cursor) break;
        length = strcspn(cursor, " \t\r\n");
        ++selection->terms;
        if (length >= sizeof(token)) return 0;
        memcpy(token, cursor, length); token[length] = '\0'; cursor += length;
        name = strchr(token, '*');
        if (name) {
            *name++ = '\0'; errno = 0;
            double value = strtod(token, &end);
            if (errno || end == token || *end || !isfinite(value)) return 0;
            weight *= value;
        } else name = token;
        if (!*name || strlen(name) > 80 || !isfinite(weight)) return 0;
        common_key(name, key);
        if (!strcmp(key, "HF") || !strcmp(key, "MP2")) {
            double *target = !strcmp(key, "HF") ? &selection->hf : &selection->mp2;
            *target += weight;
            if (!isfinite(*target)) return 0;
            continue;
        }
        errno = 0; id = strtol(name, &end, 10);
        if (end != name && !*end) {
            if (errno || id <= 0 || id > INT_MAX) return 0;
            if (!append_component(selection, (int)id, weight)) return 0;
            continue;
        }
        int preset = 0;
        char *at = strchr(name, '@');
        if (at) {
            if (!depth) return 0; /* Presets belong to alias definitions only. */
            *at++ = '\0'; errno = 0;
            long value = strtol(at, &end, 10);
            if (errno || end == at || *end || value < 1 || value > ELEMENTS(xc_parameter_presets)) return 0;
            preset = (int)value;
        }
        id = xc_functional_get_number(name);
        if (id > 0) {
            if (!append_component(selection, (int)id, weight)) return 0;
            selection->components[selection->count-1].parameter_set = preset;
            continue;
        }
        if (preset) return 0;
        /* Exact native spellings can distinguish a correction component
         * from a conventional full exchange name. Then normalize punctuation. */
        char exact[81];
        size_t length_name = strlen(name);
        for (size_t i = 0; i <= length_name; ++i) exact[i] = toupper((unsigned char)name[i]);
        size_t alias;
        for (alias = 0; alias < ELEMENTS(xc_aliases); ++alias)
            if (!strcmp(exact, xc_aliases[alias].name)) break;
        if (alias == ELEMENTS(xc_aliases)) {
            common_key(name, key);
            for (alias = 0; alias < ELEMENTS(xc_aliases); ++alias)
                if (!strcmp(key, xc_aliases[alias].name)) break;
        }
        if (alias < ELEMENTS(xc_aliases)) {
            if (!xc_aliases[alias].components) {
                fun_printf("LIBXC: native name %s has no equivalent libxc definition; use the native functional directly.", name);
                return 0;
            }
            if (!parse_components(xc_aliases[alias].components, weight, selection, depth+1)) return 0;
        } else if (!common_components(key, selection, weight)) {
            fun_printf("LIBXC: unknown or ambiguous common name %s; use explicit libxc component names or IDs.", name);
            return 0;
        }
    }
    return 1;
}

static int dispersion_equal(double a, double b)
{
    return fabs(a-b) <= 64*DBL_EPSILON*(1+fabs(a)+fabs(b));
}

/* Compare sums for every (ID,preset) in either configuration. This admits
 * reordered/split terms and exact cancellations, but never guesses a fit
 * from a single constituent or interpolates parameters for mixtures. */
static int dispersion_components_equal(size_t na, const DaltonXCComponent *a,
                                       size_t nb, const DaltonXCComponent *b)
{
    for (size_t k=0; k<na+nb; ++k) {
        const DaltonXCComponent *key = k<na ? a+k : b+k-na;
        double wa=0, wb=0;
        for (size_t i=0; i<na; ++i)
            if (a[i].id==key->id && a[i].parameter_set==key->parameter_set)
                wa += a[i].weight;
        for (size_t i=0; i<nb; ++i)
            if (b[i].id==key->id && b[i].parameter_set==key->parameter_set)
                wb += b[i].weight;
        if (!dispersion_equal(wa,wb)) return 0;
    }
    return 1;
}

const char *dalton_libxc_dispersion(int model, double parameters[5])
{
    if (model<0 || model>2 || !component_count) return NULL;
    /* A changed functional parameter has no verified canonical fit. Numerical
     * thresholds alone do not change the functional's dispersion identity. */
    if (configured_custom_parameters) return NULL;
    if (dispersion_fit == -2) {
        dispersion_fit = -1;
        for (size_t i=0; i<ELEMENTS(xc_dispersion_fits); ++i) {
            XCSelection candidate = {0};
            if (parse_components(xc_dispersion_fits[i].definition,1,&candidate,0) &&
                dispersion_equal(candidate.hf,configured_settings.hf_weight) &&
                dispersion_equal(candidate.mp2,configured_settings.mp2_weight) &&
                dispersion_components_equal(component_count,configuration,
                                            candidate.count,candidate.components)) {
                dispersion_fit = (int)i;
                break;
            }
        }
    }
    if (dispersion_fit<0) return NULL;
    const XCDispersionFit *fit = xc_dispersion_fits+dispersion_fit;
    if (fit->parameters[model][1]==0) return NULL;
    if (parameters) memcpy(parameters,fit->parameters[model],5*sizeof(*parameters));
    return fit->name;
}

/* LIBXC [weight*]COMMON_NAME_OR_COMPONENT ... (one 80-character input line).
 * Alias expansion has a separate bound; a long definition fits a short name.
 * Defaults are reconstructed from the original input on restart/MPI ranks. */
int dalton_libxc_select(const char *line)
{
    XCSelection selection = {0};
    if (!line || strlen(line) > 80 || !*line ||
        !parse_components(line, 1, &selection, 0)) goto bad_input;
    if (!selection.count) {
        if (!selection.terms) goto bad_input;
        if (!append_component(&selection, XC_LDA_X, 0)) goto bad_input;
    }
    /* Check total exchange before replacing the previous configuration. */
    DaltonXCSettings settings={0};
    settings.hf_weight=selection.hf; settings.mp2_weight=selection.mp2;
    if (configure(selection.count, selection.components, 1,
                  &settings) != DALTON_XC_OK) return 0;
    {
        extern int clear_funclist(void);
        clear_funclist();
        install_settings();
    }
    LibxcFunctional.highest_tested_resp_order = dalton_libxc_response_derivative_order() - 1;
    selected_func = &LibxcFunctional;
    return 1;
bad_input:
    fun_printf("LIBXC expects [weight*]COMMON_NAME_OR_COMPONENT terms on one line "
               "(maximum 80 characters); use .XCPARM/.XCTHR under *DFT INPUT for overrides.");
    return 0;
}

int dalton_libxc_evaluate(size_t count, const FunDensProp *density,
                         int order, DaltonXCResult *result)
{
    enum { BLOCK = 64 };
    size_t offset, component, i;
    double rho[2*BLOCK], sigma[3*BLOCK], scratch[XC_SCRATCH_COMPONENTS*BLOCK];
    xc_lda_out_params lda;
    xc_gga_out_params gga;
    if (order < 0 || order > 4) return DALTON_XC_UNSUPPORTED;
    if (!component_count || (count && (!density || !result))) return DALTON_XC_ARGUMENT;
    if (dalton_libxc_needs_meta())
        return DALTON_XC_UNSUPPORTED; /* Legacy ABI cannot carry tau. */
    if (order > dalton_libxc_derivative_order()) return DALTON_XC_UNSUPPORTED;
    batch_request(0,order,count);
    setup_xc_outputs(order, scratch, BLOCK, &lda, &gga);
    for (offset = 0; offset < count;) {
        size_t n = count - offset < BLOCK ? count - offset : BLOCK;
        for (i = 0; i < n; ++i) {
            const FunDensProp *d = &density[offset+i];
            rho[2*i] = d->rhoa; rho[2*i+1] = d->rhob;
            sigma[3*i] = d->grada*d->grada;
            sigma[3*i+1] = d->gradab;
            sigma[3*i+2] = d->gradb*d->gradb;
            memset(&result[offset+i], 0, sizeof(*result));
        }
        for (component = 0; component < component_count; ++component) {
            const xc_func_type *p = objects[component];
            double w = configuration[component].weight;
            int gga_family = is_gga(p);
            size_t entry;
            if (w == 0.0) continue;
            batch_provider(p,order,n);
            if (gga_family) xc_gga_new(p, order, n, rho, sigma, &gga);
            else xc_lda_new(p, order, n, rho, &lda);
            for (i = 0; i < n; ++i) {
                double energy = w*(rho[2*i]+rho[2*i+1])*scratch[i];
                if (!isfinite(energy) || !isfinite(result[offset+i].energy + energy))
                    goto nonfinite;
                result[offset+i].energy += energy;
            }
            for (entry = 0; entry < ELEMENTS(xc_raw_entries); ++entry) {
                const XCRawEntry *e = &xc_raw_entries[entry];
                if (e->order > order) break;
                if (!gga_family && !e->lda) continue;
                for (i = 0; i < n; ++i) {
                    double value = w*scratch[e->base*BLOCK + e->dimension*i + e->packed];
                    double *target = &result_order(&result[offset+i], e->order)[e->target];
                    if (!isfinite(value) || !isfinite(*target + value))
                        goto nonfinite;
                    *target += value;
                }
            }
        }
        offset += n;
    }
    return DALTON_XC_OK;
nonfinite:
    fun_printf("LIBXC %s: nonfinite result for component %d, point %zu, derivative order %d.",
               xc_version_string(), configuration[component].id, offset+i, order);
    fun_printf("  rho=(%.17g, %.17g), sigma=(%.17g, %.17g, %.17g); effective settings retained.",
               rho[2*i], rho[2*i+1], sigma[3*i], sigma[3*i+1], sigma[3*i+2]);
    return DALTON_XC_NUMERICAL;
}

void dalton_libxc_require_order(int order)
{
    int available = dalton_libxc_derivative_order();
    if (order < 0 || order > available)
        dalton_quit("LIBXC: derivative order %d unavailable; selected components provide orders 0-%d.", order, available);
}

void dalton_libxc_require_response_order(int order)
{
    dalton_libxc_require_order(order);
}

void dalton_libxc_require_excitation(int occupied, int open_shell)
{
    (void)occupied; (void)open_shell;
    dalton_libxc_require_response_order(2);
}

void dalton_libxc_require_triplet(int occupied, int open_shell)
{
    (void)occupied; (void)open_shell;
    dalton_libxc_require_response_order(2);
}

void dalton_libxc_require_quadratic_spin(int spin_y, int spin_z)
{
    (void)spin_y; (void)spin_z;
    dalton_libxc_require_response_order(3);
}

static DaltonXCResult evaluate_one(const FunDensProp *d, int order)
{
    DaltonXCResult r;
    if (dalton_libxc_needs_meta())
        dalton_quit("LIBXC meta-GGA legacy property callbacks lack tau ingredients.");
    dalton_libxc_require_order(order);
    if (dalton_libxc_evaluate(1, d, order, &r) != DALTON_XC_OK)
        dalton_quit("LIBXC numerical evaluation failed.");
    return r;
}

/* The invariant map is quadratic in Cartesian gradients. Its third
 * differential therefore contains F''' J J J and all three F'' H J
 * permutations. Keeping these together avoids the incomplete gamma
 * expansion in the historical ThirdDrv response interface. */
static void invariant_first(const double g[2][3], const double u[2][4],
                            double j[5])
{
    int axis;
    j[0] = u[0][0]; j[1] = u[1][0];
    j[2] = j[3] = j[4] = 0;
    for (axis = 0; axis < 3; ++axis) {
        j[2] += 2*g[0][axis]*u[0][axis+1];
        j[3] += g[0][axis]*u[1][axis+1] + g[1][axis]*u[0][axis+1];
        j[4] += 2*g[1][axis]*u[1][axis+1];
    }
}

static void invariant_second(const double u[2][4], const double v[2][4],
                             double h[5])
{
    int axis;
    memset(h, 0, 5*sizeof(*h));
    for (axis = 1; axis < 4; ++axis) {
        h[2] += 2*u[0][axis]*v[0][axis];
        h[3] += u[0][axis]*v[1][axis] + u[1][axis]*v[0][axis];
        h[4] += 2*u[1][axis]*v[1][axis];
    }
}

static double second_contract(const DaltonXCResult *r, const double h[5][5],
                              const double a[5], const double b[5],
                              const double ab[5])
{
    double sum = 0;
    int i, j;
    for (i = 0; i < 5; ++i) {
        sum += r->first[i]*ab[i];
        for (j = 0; j < 5; ++j) sum += h[i][j]*a[i]*b[j];
    }
    return sum;
}

void dalton_libxc_quadratic_ab_apply(const DaltonXCResult *given, double weight,
                              const double gradient[2][3], const double y[2][4],
                              const double z[2][4], const double yz[2][4],
                              DaltonXCQuadratic out[2])
{
    DaltonXCResult r = *given;
    double h[5][5], t[5][5][5];
    double jy[5], jz[5], jyz[5], hyz[5];
    int i, j, k, n = 0, axis, spin;
    for (i = 0; i < 5; ++i)
        for (j = i; j < 5; ++j) h[i][j] = h[j][i] = r.second[n++];
    n = 0;
    for (i = 0; i < 5; ++i)
        for (j = i; j < 5; ++j)
            for (k = j; k < 5; ++k) {
                double value = r.third[n++];
                t[i][j][k] = t[i][k][j] = t[j][i][k] =
                t[j][k][i] = t[k][i][j] = t[k][j][i] = value;
            }
    invariant_first(gradient, y, jy);
    invariant_first(gradient, z, jz);
    invariant_first(gradient, yz, jyz);
    invariant_second(y, z, hyz);
    for (spin = 0; spin < 2; ++spin) for (axis = 0; axis < 4; ++axis) {
        double u[2][4] = {{0}}, ju[5], huy[5], huz[5], huyz[5], sum;
        u[spin][axis] = 0.5;
        invariant_first(gradient, u, ju);
        invariant_second(u, y, huy);
        invariant_second(u, z, huz);
        invariant_second(u, yz, huyz);
        out[spin].fock[axis] = 0;
        for (i = 0; i < 5; ++i) out[spin].fock[axis] += weight*r.first[i]*ju[i];
        out[spin].y[axis] = weight*second_contract(&r, h, ju, jy, huy);
        out[spin].z[axis] = weight*second_contract(&r, h, ju, jz, huz);
        sum = second_contract(&r, h, ju, jyz, huyz);
        for (i = 0; i < 5; ++i)
            for (j = 0; j < 5; ++j) {
                sum += h[i][j]*(huy[i]*jz[j] + huz[i]*jy[j] + hyz[i]*ju[j]);
                for (k = 0; k < 5; ++k) sum += t[i][j][k]*ju[i]*jy[j]*jz[k];
            }
        out[spin].yz[axis] = weight*sum;
    }
}

void dalton_libxc_quadratic_ab(const FunDensProp *density, double weight,
                              const double gradient[2][3], const double y[2][4],
                              const double z[2][4], const double yz[2][4],
                              DaltonXCQuadratic out[2])
{
    DaltonXCResult r = evaluate_one(density, 3);
    dalton_libxc_quadratic_ab_apply(&r, weight, gradient, y, z, yz, out);
}

void dalton_libxc_quadratic_apply(const DaltonXCResult *given, double weight,
                           const double gradient[3], const double y[4],
                           const double z[4], const double yz[4],
                           int spin_y, int spin_z, DaltonXCQuadratic *out)
{
    double g[2][3], ya[2][4], za[2][4], yza[2][4];
    double sy = spin_y ? -1 : 1, sz = spin_z ? -1 : 1;
    DaltonXCQuadratic ab[2];
    int axis;
    memcpy(g[0], gradient, sizeof(g[0])); memcpy(g[1], gradient, sizeof(g[1]));
    for (axis = 0; axis < 4; ++axis) {
        ya[0][axis] = y[axis]; ya[1][axis] = sy*y[axis];
        za[0][axis] = z[axis]; za[1][axis] = sz*z[axis];
        yza[0][axis] = yz[axis]; yza[1][axis] = sy*sz*yz[axis];
    }
    dalton_libxc_quadratic_ab_apply(given, weight, g, ya, za, yza, ab);
    for (axis = 0; axis < 4; ++axis) {
        out->fock[axis] = ab[0].fock[axis] + ab[1].fock[axis];
        out->y[axis] = ab[0].y[axis] + sy*ab[1].y[axis];
        out->z[axis] = ab[0].z[axis] + sz*ab[1].z[axis];
        out->yz[axis] = ab[0].yz[axis] + sy*sz*ab[1].yz[axis];
    }
}

void dalton_libxc_quadratic(const FunDensProp *density, double weight,
                           const double gradient[3], const double y[4],
                           const double z[4], const double yz[4],
                           int spin_y, int spin_z, DaltonXCQuadratic *out)
{
    DaltonXCResult r = evaluate_one(density, 3);
    dalton_libxc_quadratic_apply(&r, weight, gradient, y, z, yz, spin_y, spin_z, out);
}

/* Reduce symmetric polarized tensors along the restricted rho and sigma
 * directions. Multiplicities count permutations within each direction,
 * independently of the provider's packed ordering. */
static void restricted_sum(const double *raw, int order, int depth, int start,
                           int count[5], int *index, double reduced[5][5])
{
    static const int factorial[5] = {1,1,2,6,24};
    int i;
    if (depth == order) {
        int nr = count[0]+count[1], nz = order-nr;
        double coefficient = factorial[nr]*factorial[nz];
        for (i = 0; i < 5; ++i) coefficient /= factorial[count[i]];
        coefficient *= ldexp(1.0, -nr-2*nz);
        reduced[nr][nz] += coefficient*raw[(*index)++];
        return;
    }
    for (i = start; i < 5; ++i) {
        ++count[i];
        restricted_sum(raw, order, depth+1, i, count, index, reduced);
        --count[i];
    }
}

static double *restricted_order(DaltonXCRestricted *r, int order)
{
    switch(order) {
    case 1: return r->first;
    case 2: return r->second;
    case 3: return r->third;
    default: return r->fourth;
    }
}
int dalton_libxc_restricted_available(void) { return restricted_objects && restricted_conventional; }

int dalton_libxc_evaluate_restricted(size_t count, const FunDensProp *density,
                                    int order, DaltonXCRestricted *result)
{
    enum { BLOCK=64 };
    if (!component_count || (count && (!density || !result))) return DALTON_XC_ARGUMENT;
    if (!dalton_libxc_restricted_available() || order<0 || order>4 || order>configured_order)
        return DALTON_XC_UNSUPPORTED;
    for (size_t i=0;i<count;++i) {
        const FunDensProp *d=density+i;
        double square=d->grada*d->grada;
        if (!isfinite(d->rhoa) || !isfinite(d->rhob) || !isfinite(square) ||
            !isfinite(d->gradb) || !isfinite(d->gradab) ||
            d->rhoa!=d->rhob ||
            fabs(d->grada-d->gradb)>8*DBL_EPSILON*fmax(d->grada,d->gradb) || d->grada<0 ||
            fabs(d->gradab-square)>8*DBL_EPSILON*fmax(square,fabs(d->gradab)))
            return DALTON_XC_ARGUMENT;
    }
    batch_request(3,order,count);
    for (size_t start=0;start<count;start+=BLOCK) {
        size_t n=count-start<BLOCK ? count-start : BLOCK, fast=0, slow=0;
        size_t fi[BLOCK],si[BLOCK];
        double rho[BLOCK],sigma[BLOCK],raw[15*BLOCK];
        FunDensProp boundary[BLOCK];
        memset(result+start,0,n*sizeof(*result));
        for (size_t i=0;i<n;++i) {
            const FunDensProp *d=density+start+i;
            double r=d->rhoa+d->rhob;
            double s=d->grada*d->grada+2*d->gradab+d->gradb*d->gradb;
            if (!isfinite(r) || !isfinite(s)) return DALTON_XC_NUMERICAL;
            if (r<=2*restricted_density_threshold || s<4*restricted_sigma_threshold) {
                si[slow]=i; boundary[slow++]=*d;
            } else { fi[fast]=i; rho[fast]=r; sigma[fast++]=s; }
        }
        if (fast) for (size_t c=0;c<component_count;++c) {
            const xc_func_type *p=restricted_objects[c];
            double w=configuration[c].weight;
            if (!w) continue;
            xc_lda_out_params l={0}; xc_gga_out_params g={0};
            l.zk=g.zk=raw;
            if (order>=1) { l.vrho=g.vrho=raw+BLOCK; g.vsigma=raw+2*BLOCK; }
            if (order>=2) {
                l.v2rho2=g.v2rho2=raw+3*BLOCK;
                g.v2rhosigma=raw+4*BLOCK; g.v2sigma2=raw+5*BLOCK;
            }
            if (order>=3) {
                l.v3rho3=g.v3rho3=raw+6*BLOCK;
                g.v3rho2sigma=raw+7*BLOCK; g.v3rhosigma2=raw+8*BLOCK; g.v3sigma3=raw+9*BLOCK;
            }
            if (order>=4) {
                l.v4rho4=g.v4rho4=raw+10*BLOCK;
                g.v4rho3sigma=raw+11*BLOCK; g.v4rho2sigma2=raw+12*BLOCK;
                g.v4rhosigma3=raw+13*BLOCK; g.v4sigma4=raw+14*BLOCK;
            }
            /* LDA leaves sigma outputs untouched. Zero only those slots. */
            int gga=is_gga(p);
            if (!gga) for(int k=1;k<=order;++k)for(int j=1;j<=k;++j)
                memset(raw+(k*(k+1)/2+j)*BLOCK,0,fast*sizeof(double));
            batch_provider(p,order,fast);
            if (gga) xc_gga_new(p,order,fast,rho,sigma,&g);
            else xc_lda_new(p,order,fast,rho,&l);
            for (size_t i=0;i<fast;++i) {
                DaltonXCRestricted *out=result+start+fi[i];
                double energy=w*rho[i]*raw[i];
                if (!isfinite(energy) || !isfinite(out->energy+energy)) return DALTON_XC_NUMERICAL;
                out->energy+=energy;
                for (int k=1;k<=order;++k)for(int j=0;j<=k;++j) {
                    double *target=restricted_order(out,k)+j;
                    double value=w*raw[(k*(k+1)/2+j)*BLOCK+i];
                    if (!isfinite(value) || !isfinite(*target+value)) return DALTON_XC_NUMERICAL;
                    *target+=value;
                }
            }
        }
        if (slow) {
            DaltonXCResult original[BLOCK];
            int status=dalton_libxc_evaluate(slow,boundary,order,original);
            if (status!=DALTON_XC_OK) return status;
            for (size_t i=0;i<slow;++i) {
                DaltonXCRestricted *out=result+start+si[i];
                double reduced[5][5]={{0}};
                out->energy=original[i].energy;
                for (int k=1;k<=order;++k) {
                    int counts[5]={0},index=0;
                    restricted_sum(result_order_const(original+i,k),k,0,0,counts,&index,reduced);
                    for (int j=0;j<=k;++j)restricted_order(out,k)[j]=reduced[k-j][j];
                }
            }
        }
    }
    return DALTON_XC_OK;
}

void dalton_libxc_restricted_second_apply(const DaltonXCRestricted *f, double w,
                                          double gradient, SecondDrv *v)
{
    memset(v,0,sizeof(*v));
    v->fR=w*f->first[0]; v->fZ=w*gradient*f->first[1]; v->fG=w*f->first[1];
    v->fRR=w*f->second[0]; v->fRZ=w*gradient*f->second[1]; v->fRG=w*f->second[1];
    v->fZZ=w*(f->first[1]+gradient*gradient*f->second[2]);
    v->fZG=w*gradient*f->second[2]; v->fGG=w*f->second[2];
}

/* Complete Cartesian chain rule, including the nonlinear second variation
 * of sigma and mixed density/gradient inputs. No division by a gradient. */
void dalton_libxc_restricted_quadratic_apply(const DaltonXCRestricted *f,double weight,
    const double spin_gradient[3],const double y[4],const double z[4],
    const double yz[4],DaltonXCQuadratic *out)
{
    double g[3],yg[3],zg[3],yzg[3],ys=0,zs=0,yzs=0;
    double yr=2*y[0],zr=2*z[0],yzr=2*yz[0];
    for(int a=0;a<3;++a) {
        g[a]=2*spin_gradient[a]; yg[a]=2*y[a+1]; zg[a]=2*z[a+1]; yzg[a]=2*yz[a+1];
        ys+=2*g[a]*yg[a]; zs+=2*g[a]*zg[a];
        yzs+=2*(g[a]*yzg[a]+yg[a]*zg[a]);
    }
    double dy=f->second[1]*yr+f->second[2]*ys;
    double dz=f->second[1]*zr+f->second[2]*zs;
    double dyz=f->second[1]*yzr+f->second[2]*yzs+f->third[1]*yr*zr+
        f->third[2]*(yr*zs+ys*zr)+f->third[3]*ys*zs;
    out->fock[0]=weight*f->first[0];
    out->y[0]=weight*(f->second[0]*yr+f->second[1]*ys);
    out->z[0]=weight*(f->second[0]*zr+f->second[1]*zs);
    out->yz[0]=weight*(f->second[0]*yzr+f->second[1]*yzs+f->third[0]*yr*zr+
        f->third[1]*(yr*zs+ys*zr)+f->third[2]*ys*zs);
    for(int a=0;a<3;++a) {
        out->fock[a+1]=2*weight*f->first[1]*g[a];
        out->y[a+1]=2*weight*(dy*g[a]+f->first[1]*yg[a]);
        out->z[a+1]=2*weight*(dz*g[a]+f->first[1]*zg[a]);
        out->yz[a+1]=2*weight*(dyz*g[a]+dy*zg[a]+dz*yg[a]+f->first[1]*yzg[a]);
    }
}
void dalton_libxc_restricted_cubic_apply(const DaltonXCRestricted *f,double w,FourthDrv *v)
{
    v->fR=w*f->first[0]; v->fZ=w*f->first[1];
    v->fRR=w*f->second[0]; v->fRZ=w*f->second[1]; v->fZZ=w*f->second[2];
    v->fRRR=w*f->third[0]; v->fRRZ=w*f->third[1]; v->fRZZ=w*f->third[2]; v->fZZZ=w*f->third[3];
    v->fRRRR=w*f->fourth[0]; v->fRRRZ=w*f->fourth[1]; v->fRRZZ=w*f->fourth[2];
    v->fRZZZ=w*f->fourth[3]; v->fZZZZ=w*f->fourth[4];
}

void dalton_libxc_restricted_fourth_apply(const DaltonXCResult *given, double weight,
                                  FourthDrv *out)
{
    DaltonXCResult r = *given;
    double reduced[5][5] = {{0}};
    int order;
    for (order = 1; order <= 4; ++order) {
        int count[5] = {0}, index = 0;
        restricted_sum(result_order(&r, order), order, 0, 0, count, &index, reduced);
    }
    out->fR = weight*reduced[1][0]; out->fZ = weight*reduced[0][1];
    out->fRR = weight*reduced[2][0]; out->fRZ = weight*reduced[1][1];
    out->fZZ = weight*reduced[0][2];
    out->fRRR = weight*reduced[3][0]; out->fRRZ = weight*reduced[2][1];
    out->fRZZ = weight*reduced[1][2]; out->fZZZ = weight*reduced[0][3];
    out->fRRRR = weight*reduced[4][0]; out->fRRRZ = weight*reduced[3][1];
    out->fRRZZ = weight*reduced[2][2]; out->fRZZZ = weight*reduced[1][3];
    out->fZZZZ = weight*reduced[0][4];
}

void dalton_libxc_restricted_fourth(const FunDensProp *density, double weight,
                                  FourthDrv *out)
{
    DaltonXCResult r = evaluate_one(density, 4);
    dalton_libxc_restricted_fourth_apply(&r, weight, out);
}

static integer libxc_is_gga(void)
{
    return dalton_libxc_needs_gradient();
}

static real libxc_energy(const FunDensProp *d) { return evaluate_one(d, 0).energy; }

/* Full multivariate square-gradient chain rule through fourth order.
 * The generated coefficients include all lower invariant derivatives.
 * No pointer cast between different legacy structs or gradient division. */
void dalton_libxc_legacy_accumulate(void *ds, real factor, const FunDensProp *d,
                              const DaltonXCResult *r, int order)
{
    double alpha[5] = {1}, beta[5] = {1};
    size_t i, j;
    for (i = 1; i < 5; ++i) {
        alpha[i] = alpha[i-1]*(2*d->grada);
        beta[i] = beta[i-1]*(2*d->gradb);
    }
    for (i = 0; i < xc_legacy_count[order]; ++i) {
        const XCLegacyEntry *e = &xc_legacy_entries[i];
        double value = 0;
        for (j = e->begin; j < e->begin + e->count; ++j) {
            const XCChainTerm *t = &xc_chain_terms[j];
            value += t->coefficient*alpha[t->alpha_power]*beta[t->beta_power]*
                     result_order_const(r, t->order)[t->index];
        }
        *(double *)((char *)ds + e->offset) += factor*value;
    }
}

#define LIBXC_CALLBACK(name, type, order) \
static void name(type *ds, real factor, const FunDensProp *d) \
{ \
    DaltonXCResult r = evaluate_one(d, order); \
    dalton_libxc_legacy_accumulate(ds, factor, d, &r, order); \
}
LIBXC_CALLBACK(libxc_first, FunFirstFuncDrv, 1)
LIBXC_CALLBACK(libxc_second, FunSecondFuncDrv, 2)
LIBXC_CALLBACK(libxc_third, FunThirdFuncDrv, 3)
LIBXC_CALLBACK(libxc_fourth, FunFourthFuncDrv, 4)
#undef LIBXC_CALLBACK

/* fort_print has a 128-byte line buffer. Wrap provider-supplied citations
 * before passing them to fun_printf so long author lists are not truncated. */
static void libxc_report_reference(const char *text)
{
    while (text && *text) {
        size_t length;
        while (isspace((unsigned char)*text)) ++text;
        if (!*text) break;
        length = strcspn(text, "\n");
        if (length > 80) {
            length = 80;
            while (length && !isspace((unsigned char)text[length]))
                --length;
            if (!length) length = 80;
        }
        fun_printf("       %.*s", (int)length, text);
        text += length;
    }
}

static void libxc_report(void)
{
    size_t i;
    fun_printf("     This calculation uses Libxc for exchange-correlation functionals.");
    fun_printf("     Libxc version %s", xc_version_string());
    fun_printf("     Libxc library reference (please cite):");
    libxc_report_reference(xc_reference());
    libxc_report_reference(xc_reference_doi());
    fun_printf("     Functional derivatives: 0-%d; %s.", dalton_libxc_derivative_order(),
               configured_settings.thresholds_set ? "user libxc thresholds" : "libxc thresholds retained");
    fun_printf("     Exact exchange: HFXFAC=%.17g HFXMU=%.17g HFXATT=%.17g",
               configured_exchange.full_range, configured_exchange.omega,
               configured_exchange.erf_weight);
    fun_printf("     Molecular response derivatives: 0-%d (libxc capabilities).",
               dalton_libxc_response_derivative_order());
    if (configured_settings.mp2_weight != 0 || configured_settings.mp2_overridden)
        fun_printf("     Perturbative correlation: MP2 weight %.17g%s", configured_settings.mp2_weight,
                   configured_settings.mp2_overridden ? " (.KSPT2 override)" : "");
    for (i = 0; i < component_count; ++i) {
        DaltonXCMetadata m;
        const xc_func_info_type *info = xc_func_get_info(objects[i]);
        char *name = xc_functional_get_name(configuration[i].id);
        int j, n = xc_func_info_get_n_ext_params(info);
        dalton_libxc_metadata(i, &m);
        fun_printf("     Component %zu:",i+1);
        fun_printf("     %s (ID %d), weight %.17g", name, configuration[i].id, configuration[i].weight);
        if (configuration[i].weight == 0)
            fun_printf("       Inactive: zero weight; excluded from ingredients and capability limits.");
        free(name);
        fun_printf("       %s", xc_func_info_get_name(info));
        if (configuration[i].weight != 0) {
            fun_printf("       Functional references (please cite):");
            for (j = 0; j < XC_MAX_REFERENCES; ++j) {
                const func_reference_type *reference =
                    xc_func_info_get_references(info, j);
                if (!reference) continue;
                libxc_report_reference(xc_func_reference_get_ref(reference));
                libxc_report_reference(xc_func_reference_get_doi(reference));
            }
        }
        fun_printf("       thresholds rho=%.17g sigma=%.17g",m.density_threshold,m.sigma_threshold);
        fun_printf("       thresholds zeta=%.17g tau=%.17g",m.zeta_threshold,m.tau_threshold);
        for (j = 0; j < n; ++j) {
            const char *name=xc_func_info_get_ext_params_name(info,j);
            int overridden=0;
            for (int k=0;k<configured_settings.parameter_count;++k)
                if (configured_settings.parameters[k].component==(int)i+1 &&
                    !strcmp(configured_settings.parameters[k].name,name)) overridden=1;
            fun_printf("       parameter %s=%.17g (%s)",
                       name,
                       xc_func_get_ext_params_value(objects[i], j),
                       overridden ? "user input" : configuration[i].parameter_set ? "alias definition" : "default");
        }
    }
}

Functional LibxcFunctional = {
    "LIBXC", libxc_is_gga, 1, NULL, libxc_report,
    libxc_energy, libxc_first, libxc_second, libxc_third, libxc_fourth
};

/* Restricted production SCF boundary: explicit conversion of the default
 * Fortran integer count; vectors are packed (3,n), potentials (2,n).
 * Energy and matrix use the same libxc density/sigma cutoff policy. */
void FSYM(dftlibxcksm)(const integer *count, const real *rho,
                       const real *gradient, const real *weight,
                       real *energy, real *potential)
{
    enum { BLOCK = 64 };
    FunDensProp density[BLOCK];
    DaltonXCRestricted result[BLOCK];
    size_t start, i, n;
    if (*count < 0 || *count > INT_MAX)
        dalton_quit("LIBXC: invalid restricted grid block size.");
    for (start = 0; start < (size_t)*count; start += n) {
        n = (size_t)*count - start;
        if (n > BLOCK) n = BLOCK;
        for (i = 0; i < n; ++i) {
            size_t p = start + i;
            double sigma = dalton_libxc_needs_gradient() ? 0.25*(gradient[3*p]*gradient[3*p] +
                gradient[3*p+1]*gradient[3*p+1] + gradient[3*p+2]*gradient[3*p+2]) : 0;
            density[i].rhoa = density[i].rhob = 0.5*rho[p];
            density[i].grada = density[i].gradb = sqrt(sigma);
            density[i].gradab = sigma;
        }
        if (dalton_libxc_evaluate_restricted(n, density, 1, result) != DALTON_XC_OK)
            dalton_quit("LIBXC: restricted grid block evaluation failed.");
        for (i = 0; i < n; ++i) {
            size_t p = start + i;
            *energy += weight[p]*result[i].energy;
            potential[2*p] = weight[p]*result[i].first[0];
            potential[2*p+1] = weight[p]*4*result[i].first[1];
        }
    }
}

/* Separate invariant SCF/kernel API: libxc's first derivatives already differentiate
 * energy per volume. Only exc is multiplied by the total density. Bounded
 * call-local buffers serve every component and batch tail without pointwise
 * allocation or initialization. */
int dalton_libxc_evaluate_mgga(size_t count, const DaltonXCMGGAIngredients *density,
                            int order, DaltonXCMGGAResult *result)
{
    enum { BLOCK = 64 };
    double rho[2*BLOCK], sigma[3*BLOCK], tau[2*BLOCK], lapl[2*BLOCK];
    double exc[BLOCK], vrho[2*BLOCK], vsigma[3*BLOCK], vtau[2*BLOCK], vlapl[2*BLOCK];
    double rr[3*BLOCK], rs[6*BLOCK], rt[4*BLOCK];
    double ss[6*BLOCK], st[6*BLOCK], tt[3*BLOCK];
    double rl[4*BLOCK], sl[6*BLOCK], tl[4*BLOCK], ll[3*BLOCK];
    size_t start, i, c;
    if (order < 0 || order > 2 || order > configured_order) return DALTON_XC_UNSUPPORTED;
    if (!component_count || (count && (!density || !result))) return DALTON_XC_ARGUMENT;
    batch_request(1,order,count);
    for (start = 0; start < count; start += BLOCK) {
        size_t n = count-start < BLOCK ? count-start : BLOCK;
        for (i = 0; i < n; ++i) {
            const DaltonXCMGGAIngredients *d = density+start+i;
            int k;
            for (k = 0; k < 2; ++k) {
                if (!isfinite(d->rho[k]) || !isfinite(d->tau[k]) || !isfinite(d->lapl[k])) return DALTON_XC_ARGUMENT;
                rho[2*i+k] = d->rho[k]; tau[2*i+k] = d->tau[k];
                lapl[2*i+k] = d->lapl[k];
            }
            for (k = 0; k < 3; ++k) {
                if (!isfinite(d->sigma[k])) return DALTON_XC_ARGUMENT;
                sigma[3*i+k] = d->sigma[k];
            }
            memset(result+start+i, 0, sizeof(*result));
        }
        for (c = 0; c < component_count; ++c) {
            const xc_func_type *p = objects[c];
            double w = configuration[c].weight;
            if (w == 0) continue;
            batch_provider(p,order,n);
            memset(vsigma, 0, sizeof(vsigma));
            memset(vtau, 0, sizeof(vtau)); memset(vlapl,0,sizeof(vlapl));
            memset(rl,0,sizeof(rl)); memset(sl,0,sizeof(sl));
            memset(tl,0,sizeof(tl)); memset(ll,0,sizeof(ll));
            memset(rr,0,sizeof(rr)); memset(rs,0,sizeof(rs)); memset(rt,0,sizeof(rt));
            memset(ss,0,sizeof(ss)); memset(st,0,sizeof(st)); memset(tt,0,sizeof(tt));
            if (is_mgga(p)) {
                if (order == 2) xc_mgga_exc_vxc_fxc(p,n,rho,sigma,lapl,tau,
                    exc,vrho,vsigma,vlapl,vtau,rr,rs,rl,rt,ss,sl,st,ll,tl,tt);
                else if (order) xc_mgga_exc_vxc(p,n,rho,sigma,lapl,tau,
                                          exc,vrho,vsigma,vlapl,vtau);
                else xc_mgga_exc(p,n,rho,sigma,lapl,tau,exc);
            } else if (is_gga(p)) {
                if (order == 2) xc_gga_exc_vxc_fxc(p,n,rho,sigma,exc,vrho,vsigma,rr,rs,ss);
                else if (order) xc_gga_exc_vxc(p,n,rho,sigma,exc,vrho,vsigma);
                else xc_gga_exc(p,n,rho,sigma,exc);
            } else {
                if (order == 2) xc_lda_exc_vxc_fxc(p,n,rho,exc,vrho,rr);
                else if (order) xc_lda_exc_vxc(p,n,rho,exc,vrho);
                else xc_lda_exc(p,n,rho,exc);
            }
            for (i = 0; i < n; ++i) {
                double values[9];
                int k;
                result[start+i].energy += w*(rho[2*i]+rho[2*i+1])*exc[i];
                if (!isfinite(result[start+i].energy)) goto nonfinite;
                if (!order) continue;
                values[0] = vrho[2*i]; values[1] = vrho[2*i+1];
                for (k = 0; k < 3; ++k) values[2+k] = vsigma[3*i+k];
                values[5] = vtau[2*i]; values[6] = vtau[2*i+1];
                values[7] = vlapl[2*i]; values[8] = vlapl[2*i+1];
                for (k = 0; k < 9; ++k) {
                    result[start+i].first[k] += w*values[k];
                    if (!isfinite(result[start+i].first[k])) goto nonfinite;
                }
                if (order == 2) {
                    /* Provider packs same-group symmetric pairs, and full
                     * row-major rectangular pairs between ingredient groups. */
                    int a,b,index=0;
                    static const int group[9]={0,0,1,1,1,2,2,3,3};
                    static const int begin[4]={0,2,5,7}, dim[4]={2,3,2,2};
                    const double *raw[4][4]={{rr,rs,rt,rl},{NULL,ss,st,sl},
                        {NULL,NULL,tt,tl},{NULL,NULL,NULL,ll}};
                    for (a=0;a<9;++a) for (b=a;b<9;++b) {
                        int ga=group[a],gb=group[b],x=a-begin[ga],y=b-begin[gb];
                        int offset=ga==gb ? x*dim[ga]-x*(x-1)/2+y-x : x*dim[gb]+y;
                        int size=ga==gb ? dim[ga]*(dim[ga]+1)/2 : dim[ga]*dim[gb];
                        /* Provider lapl/tau has the opposite group order. */
                        if (ga==2 && gb==3) offset=y*dim[ga]+x;
                        double value=w*raw[ga][gb][size*i+offset];
                        result[start+i].second[index] += value;
                        if (!isfinite(result[start+i].second[index++])) goto nonfinite;
                    }
                }
            }
        }
    }
    return DALTON_XC_OK;
nonfinite:
    fun_printf("LIBXC %s: nonfinite SCF result for component %d, point %zu.",
               xc_version_string(), configuration[c].id, start+i);
    fun_printf(" rho=(%.17g,%.17g), sigma=(%.17g,%.17g,%.17g), tau=(%.17g,%.17g), lapl=(%.17g,%.17g); settings retained.",
               rho[2*i],rho[2*i+1],sigma[3*i],sigma[3*i+1],sigma[3*i+2],tau[2*i],tau[2*i+1],lapl[2*i],lapl[2*i+1]);
    return DALTON_XC_NUMERICAL;
}

/* Near tau_W, large polarized derivatives can cancel only after the
 * Cartesian contraction. Projecting them earlier changes floating-point
 * cancellation even though the restriction is algebraically exact. Keep the
 * original evaluation and contraction order on these physical blocks. */
static int mgga_tau_boundary(size_t count,const DaltonXCMGGAIngredients *d)
{
    if (!dalton_libxc_needs_tau())return 0;
    for (size_t i=0;i<count;++i)for (int spin=0;spin<2;++spin) {
        double rho=d[i].rho[spin],tau=d[i].tau[spin];
        if (rho<=restricted_density_threshold)continue;
        double tw=d[i].sigma[spin ? 2 : 0]/(8*rho);
        if (tau-tw<=1e-10*fmax(fabs(tau),fabs(tw)))return 1;
    }
    return 0;
}
int dalton_libxc_mgga_singlet_regular(size_t count,const DaltonXCMGGAIngredients *d)
{ return restricted_objects && (!count || (d && !mgga_tau_boundary(count,d))); }

int dalton_libxc_evaluate_mgga_higher(size_t count,
    const DaltonXCMGGAIngredients *density, int order, DaltonXCMGGAHigher *result)
{
    enum { BLOCK=32 };
    double rho[2*BLOCK], sigma[3*BLOCK], lapl[2*BLOCK], tau[2*BLOCK];
    double raw[660*BLOCK];
    DaltonXCMGGAResult lower[BLOCK];
    size_t start,i,c,k;
    int status;
    if (order<0 || order>4 || order>configured_order) return DALTON_XC_UNSUPPORTED;
    if (!component_count || (count && (!density || !result))) return DALTON_XC_ARGUMENT;
    batch_request(2,order,count);
    for (start=0;start<count;start+=BLOCK) {
        size_t n=count-start<BLOCK ? count-start : BLOCK;
        status=dalton_libxc_evaluate_mgga(n,density+start,order<2 ? order : 2,lower);
        if (status!=DALTON_XC_OK) return status;
        for (i=0;i<n;++i) {
            memset(result+start+i,0,sizeof(*result));
            result[start+i].base=lower[i];
            memcpy(rho+2*i,density[start+i].rho,2*sizeof(double));
            memcpy(sigma+3*i,density[start+i].sigma,3*sizeof(double));
            memcpy(lapl+2*i,density[start+i].lapl,2*sizeof(double));
            memcpy(tau+2*i,density[start+i].tau,2*sizeof(double));
        }
        if (order<3) continue;
        for (c=0;c<component_count;++c) {
            const xc_func_type *p=objects[c];
            double w=configuration[c].weight;
            if (!w) continue;
            batch_provider(p,order,n);
            memset(raw,0,sizeof(raw));
            if (is_mgga(p)) {
                xc_mgga_out_params out={0};
                xc_mg_setup_mgga(&out,raw,n,order);
                xc_mgga_new(p,order,n,rho,sigma,lapl,tau,&out);
            } else if (is_gga(p)) {
                xc_gga_out_params out={0};
                xc_mg_setup_gga(&out,raw,n,order);
                xc_gga_new(p,order,n,rho,sigma,&out);
            } else {
                xc_lda_out_params out={0};
                xc_mg_setup_lda(&out,raw,n,order);
                xc_lda_new(p,order,n,rho,&out);
            }
            for (k=0;k<ELEMENTS(xc_mg_entries);++k) {
                const XCMGEntry *e=xc_mg_entries+k;
                if (e->order>order) continue;
                for (i=0;i<n;++i) {
                    double *dst=e->order==3 ? result[start+i].third : result[start+i].fourth;
                    dst[e->target]+=w*raw[e->base*n+i*e->size+e->offset];
                    if (!isfinite(dst[e->target])) {
                        fun_printf("LIBXC %s: nonfinite meta-GGA order %d tensor, component %d, point %zu (rho %.17g %.17g; sigma %.17g %.17g %.17g; tau %.17g %.17g; lapl %.17g %.17g).",
                            xc_version_string(),e->order,configuration[c].id,start+i,
                            rho[2*i],rho[2*i+1],sigma[3*i],sigma[3*i+1],sigma[3*i+2],
                            tau[2*i],tau[2*i+1],lapl[2*i],lapl[2*i+1]);
                        return DALTON_XC_NUMERICAL;
                    }
                }
            }
        }
    }
    return DALTON_XC_OK;
}

int dalton_libxc_mgga_singlet_available(void) { return restricted_objects != NULL; }

static double *mgga_singlet_order(DaltonXCMGGASinglet *r,int order)
{ return order==1 ? r->first : order==2 ? r->second : r->third; }

void dalton_libxc_mgga_singlet_reduce(const DaltonXCMGGAHigher *r,int order,
    DaltonXCMGGASinglet *out)
{
    memset(out,0,sizeof(*out));out->energy=r->base.energy;
    for (size_t k=0;k<ELEMENTS(xc_mg_singlet_entries);++k) {
        const XCMGSingletEntry *e=xc_mg_singlet_entries+k;
        if (e->order>order) break;
        const double *src=e->order==1 ? r->base.first : e->order==2 ? r->base.second : r->third;
        mgga_singlet_order(out,e->order)[e->target]+=e->factor*src[e->source];
    }
}

int dalton_libxc_evaluate_mgga_singlet(size_t count,
    const DaltonXCMGGAIngredients *density,int order,DaltonXCMGGASinglet *result)
{
    enum { BLOCK=64 };
    double rho[BLOCK],sigma[BLOCK],tau[BLOCK],lapl[BLOCK],raw[35*BLOCK];
    DaltonXCMGGAIngredients fallback[BLOCK];
    DaltonXCMGGAHigher original[32];
    size_t main_index[BLOCK],fallback_index[BLOCK];
    if (!restricted_objects || order<0 || order>3 || order>configured_order)
        return DALTON_XC_UNSUPPORTED;
    if (count && (!density || !result)) return DALTON_XC_ARGUMENT;
    batch_request(4,order,count);
    const int needs_tau=dalton_libxc_needs_tau();
    for (size_t start=0;start<count;start+=BLOCK) {
        size_t n=count-start<BLOCK ? count-start : BLOCK,used=0,near=0;
        for (size_t i=0;i<n;++i) {
            const DaltonXCMGGAIngredients *d=density+start+i;
            for (int j=0;j<2;++j)
                if (!isfinite(d->rho[j]) || !isfinite(d->tau[j]) || !isfinite(d->lapl[j]))
                    return DALTON_XC_ARGUMENT;
            for (int j=0;j<3;++j)if (!isfinite(d->sigma[j]))return DALTON_XC_ARGUMENT;
            /* Explicit singlet inputs are formed as identical spin channels.
             * Do not infer this contract from a spin-symmetric ground alone. */
            if (d->rho[0]!=d->rho[1] || d->tau[0]!=d->tau[1] || d->lapl[0]!=d->lapl[1] ||
                d->sigma[0]!=d->sigma[1] || d->sigma[0]!=d->sigma[2])return DALTON_XC_ARGUMENT;
            double r=2*d->rho[0],s=4*d->sigma[0],t=2*d->tau[0];
            double tw=r>0 ? s/(8*r) : 0;
            memset(result+start+i,0,sizeof(*result));
            /* Spin restriction and provider clipping do not commute at
             * density/sigma/tau floors. Preserve physical tau_W boundaries
             * too; the provider's original tensors remain the reference. */
            if (r<=2*restricted_density_threshold || s<=4*restricted_sigma_threshold ||
                (needs_tau && (t<=2*restricted_tau_threshold ||
                 t-tw<=1e-10*fmax(fabs(t),fabs(tw))))) {
                fallback[near]=*d;fallback_index[near++]=i;
            } else {
                main_index[used]=i;rho[used]=r;sigma[used]=s;tau[used]=t;
                lapl[used++]=2*d->lapl[0];
            }
        }
        for (size_t c=0;used && c<component_count;++c) {
            const xc_func_type *p=restricted_objects[c];double w=configuration[c].weight;
            if (!w)continue;
            memset(raw,0,(order==3 ? 35 : order==2 ? 15 : order==1 ? 5 : 1)*used*sizeof(double));
            batch_provider(p,order,used);
            if (is_mgga(p)) {
                xc_mgga_out_params out={0};xc_mg_setup_singlet_mgga(&out,raw,used,order);
                xc_mgga_new(p,order,used,rho,sigma,lapl,tau,&out);
            } else if (is_gga(p)) {
                xc_gga_out_params out={0};xc_mg_setup_singlet_gga(&out,raw,used,order);
                xc_gga_new(p,order,used,rho,sigma,&out);
            } else {
                xc_lda_out_params out={0};xc_mg_setup_singlet_lda(&out,raw,used,order);
                xc_lda_new(p,order,used,rho,&out);
            }
            for (size_t i=0;i<used;++i) {
                DaltonXCMGGASinglet *out=result+start+main_index[i];
                out->energy+=w*rho[i]*raw[i];
                if (!isfinite(out->energy))return DALTON_XC_NUMERICAL;
                for (size_t k=0;k<ELEMENTS(xc_mg_compact_entries);++k) {
                    const XCMGCompactEntry *e=xc_mg_compact_entries+k;
                    if (e->order>order)break;
                    double *target=mgga_singlet_order(out,e->order)+e->target;
                    *target+=w*raw[e->source*used+i];
                    if (!isfinite(*target))return DALTON_XC_NUMERICAL;
                }
            }
        }
        if (near) {
            for (size_t base=0;base<near;base+=32) {
                size_t length=near-base<32 ? near-base : 32;
                int status=dalton_libxc_evaluate_mgga_higher(length,fallback+base,order,original);
                if (status!=DALTON_XC_OK)return status;
                for (size_t i=0;i<length;++i)
                    dalton_libxc_mgga_singlet_reduce(original+i,order,result+start+fallback_index[base+i]);
            }
        }
    }
    return DALTON_XC_OK;
}

/* Complete square-free mixed chain rule in four total-density invariants.
 * Sigma includes mixed gradient products, even at a stationary ground. */
void dalton_libxc_mgga_singlet_jet(const DaltonXCMGGASinglet *r,int perturbations,
    const double u[4][6],double v[4][6])
{
    double x[4][4]={{0}},f[4][4]={{0}};
    memset(v,0,4*6*sizeof(double));
    if (perturbations<0 || perturbations>2)return;
    int masks=1<<perturbations;
    for (int m=0;m<masks;++m) {
        x[m][0]=u[m][0];x[m][2]=u[m][4];x[m][3]=u[m][5];
        for (int t=m;;t=(t-1)&m) {
            for (int k=1;k<4;++k)x[m][1]+=u[t][k]*u[m^t][k];
            if (!t)break;
        }
    }
    memcpy(f[0],r->first,sizeof(f[0]));
    for (int m=1;m<masks;++m)for (int a=0;a<4;++a) {
        for (int b=0;b<4;++b)f[m][a]+=r->second[xc_mg_compact_rank2[4*a+b]]*x[m][b];
        if (m==3)for (int b=0;b<4;++b)for (int c=0;c<4;++c)
            f[m][a]+=r->third[xc_mg_compact_rank3[16*a+4*b+c]]*x[1][b]*x[2][c];
    }
    for (int m=0;m<masks;++m) {
        v[m][0]=f[m][0];v[m][4]=f[m][2];v[m][5]=f[m][3];
        for (int t=m;;t=(t-1)&m) {
            for (int k=1;k<4;++k)v[m][k]+=2*f[t][1]*u[m^t][k];
            if (!t)break;
        }
    }
}

/* Square-free perturbation algebra: subset convolution is the mixed product
 * rule, so all first/second/third ingredient variations carry their physical
 * derivative normalization. Sigma alone has a nonlinear ingredient map. */
void dalton_libxc_mgga_potential_jet(const DaltonXCMGGAHigher *r,
    int perturbations, const double u[8][2][6], double v[8][2][6])
{
    double x[8][9]={{0}}, f[8][9]={{0}};
    int masks,m,s,k,a,b,c,t;
    memset(v,0,8*2*6*sizeof(double));
    if (perturbations<0 || perturbations>3) return;
    masks=1<<perturbations;
    for (m=0;m<masks;++m) {
        for (s=0;s<2;++s) {
            x[m][s]=u[m][s][0]; x[m][5+s]=u[m][s][4]; x[m][7+s]=u[m][s][5];
        }
        for (t=m;;t=(t-1)&m) {
            for (k=1;k<4;++k) {
                x[m][2]+=u[t][0][k]*u[m^t][0][k];
                x[m][3]+=u[t][0][k]*u[m^t][1][k];
                x[m][4]+=u[t][1][k]*u[m^t][1][k];
            }
            if (!t) break;
        }
    }
    memcpy(f[0],r->base.first,sizeof(f[0]));
    for (m=1;m<masks;++m) for (a=0;a<9;++a) {
        for (b=0;b<9;++b) f[m][a]+=r->base.second[xc_mg_rank2[9*a+b]]*x[m][b];
        /* Ordered bipartitions divided by 2 enumerate each set partition once. */
        for (t=(m-1)&m;t;t=(t-1)&m) if ((m^t)!=0)
            for (b=0;b<9;++b) for (c=0;c<9;++c)
                f[m][a]+=.5*r->third[xc_mg_rank3[81*a+9*b+c]]*x[t][b]*x[m^t][c];
        if (m==7) for (b=0;b<9;++b) for (c=0;c<9;++c) for (k=0;k<9;++k)
            f[m][a]+=r->fourth[xc_mg_rank4[729*a+81*b+9*c+k]]*x[1][b]*x[2][c]*x[4][k];
    }
    for (m=0;m<masks;++m) for (s=0;s<2;++s) {
        v[m][s][0]=f[m][s]; v[m][s][4]=f[m][5+s]; v[m][s][5]=f[m][7+s];
        for (t=m;;t=(t-1)&m) {
            for (k=1;k<4;++k) v[m][s][k]+=
                2*f[t][s ? 4 : 2]*u[m^t][s][k]+f[t][3]*u[m^t][1-s][k];
            if (!t) break;
        }
    }
}

/* Retain the seven-invariant tau ABI and its Hessian packing. A caller
 * without Laplacians cannot evaluate a functional which needs them. */
int dalton_libxc_evaluate_scf(size_t count, const DaltonXCIngredients *density,
                            int order, DaltonXCSCFResult *result)
{
    enum { BLOCK=64 };
    DaltonXCMGGAIngredients d[BLOCK]; DaltonXCMGGAResult r[BLOCK];
    size_t base,i; int a,b,k,status;
    if (dalton_libxc_needs_laplacian()) return DALTON_XC_UNSUPPORTED;
    if (count && (!density || !result)) return DALTON_XC_ARGUMENT;
    if (!count) return dalton_libxc_evaluate_mgga(0,NULL,order,NULL);
    for (base=0;base<count;base+=BLOCK) {
        size_t n=count-base<BLOCK ? count-base : BLOCK;
        memset(d,0,sizeof(d));
        for (i=0;i<n;++i) {
            memcpy(d[i].rho,density[base+i].rho,sizeof(d[i].rho));
            memcpy(d[i].sigma,density[base+i].sigma,sizeof(d[i].sigma));
            memcpy(d[i].tau,density[base+i].tau,sizeof(d[i].tau));
        }
        status=dalton_libxc_evaluate_mgga(n,d,order,r);
        if (status!=DALTON_XC_OK) return status;
        for (i=0;i<n;++i) {
            result[base+i].energy=r[i].energy;
            memcpy(result[base+i].first,r[i].first,sizeof(result[base+i].first));
            for (a=0,k=0;a<7;++a) for (b=a;b<7;++b)
                result[base+i].second[k++]=r[i].second[a*9-a*(a-1)/2+b-a];
        }
    }
    return DALTON_XC_OK;
}

/* Differentiate the Cartesian potential J^T F' as J^T F'' delta(x)
 * plus delta(J)^T F'. No division by a gradient magnitude is needed. */
void dalton_libxc_tau_kernel(const DaltonXCSCFResult *r,
                            const double g[2][3], const double u[2][5],
                            double v[2][5])
{
    double dx[7]={u[0][0],u[1][0],0,0,0,u[0][4],u[1][4]}, df[7]={0};
    int a,b,k,s,index=0;
    for (k=0;k<3;++k) {
        dx[2] += 2*g[0][k]*u[0][k+1];
        dx[3] += g[0][k]*u[1][k+1]+g[1][k]*u[0][k+1];
        dx[4] += 2*g[1][k]*u[1][k+1];
    }
    for (a=0;a<7;++a) for (b=a;b<7;++b) {
        double h=r->second[index++];
        df[a] += h*dx[b];
        if (a!=b) df[b] += h*dx[a];
    }
    for (s=0;s<2;++s) {
        int sigma=s ? 4 : 2;
        v[s][0]=df[s]; v[s][4]=df[5+s];
        for (k=0;k<3;++k)
            v[s][k+1]=2*df[sigma]*g[s][k]+df[3]*g[1-s][k]
                +2*r->first[sigma]*u[s][k+1]+r->first[3]*u[1-s][k+1];
    }
}

void dalton_libxc_mgga_kernel(const DaltonXCMGGAResult *r,
                            const double g[2][3], const double u[2][6],
                            double v[2][6])
{
    double dx[9]={u[0][0],u[1][0],0,0,0,u[0][4],u[1][4],u[0][5],u[1][5]}, df[9]={0};
    int a,b,k,s,index=0;
    for (k=0;k<3;++k) {
        dx[2] += 2*g[0][k]*u[0][k+1];
        dx[3] += g[0][k]*u[1][k+1]+g[1][k]*u[0][k+1];
        dx[4] += 2*g[1][k]*u[1][k+1];
    }
    for (a=0;a<9;++a) for (b=a;b<9;++b) {
        double h=r->second[index++];
        df[a] += h*dx[b];
        if (a!=b) df[b] += h*dx[a];
    }
    for (s=0;s<2;++s) {
        int sigma=s ? 4 : 2;
        v[s][0]=df[s]; v[s][4]=df[5+s]; v[s][5]=df[7+s];
        for (k=0;k<3;++k)
            v[s][k+1]=2*df[sigma]*g[s][k]+df[3]*g[1-s][k]
                +2*r->first[sigma]*u[s][k+1]+r->first[3]*u[1-s][k+1];
    }
}

/* Closed-shell total rho, gradient and tau -> polarized invariants.
 * Potential(1:2,:) follows DISTGGAB's nonsymmetric-then-average convention.
 * Potential(3:4,:) contains vtau/2 and vlapl for complete AO products. */
void FSYM(dftlibxcmggaksm)(const integer *count, const real *rho,
                        const real *gradient, const real *tau,
                        const real *lapl, const real *weight, real *energy, real *potential)
{
    enum { BLOCK = 64 };
    DaltonXCMGGAIngredients density[BLOCK];
    DaltonXCMGGASinglet result[BLOCK];
    DaltonXCMGGAResult original[BLOCK];
    size_t start, i;
    if (*count < 0 || *count > INT_MAX) dalton_quit("LIBXC: invalid tau grid block size.");
    for (start = 0; start < (size_t)*count; start += BLOCK) {
        size_t n = (size_t)*count-start < BLOCK ? (size_t)*count-start : BLOCK;
        for (i = 0; i < n; ++i) {
            size_t p = start+i;
            double sigma = .25*(gradient[3*p]*gradient[3*p] +
                gradient[3*p+1]*gradient[3*p+1]+gradient[3*p+2]*gradient[3*p+2]);
            density[i].rho[0] = density[i].rho[1] = .5*rho[p];
            density[i].tau[0] = density[i].tau[1] = .5*tau[p];
            density[i].lapl[0] = density[i].lapl[1] = .5*lapl[p];
            density[i].sigma[0] = density[i].sigma[1] = density[i].sigma[2] = sigma;
        }
        int singlet=dalton_libxc_mgga_singlet_regular(n,density);
        int status=singlet ? dalton_libxc_evaluate_mgga_singlet(n,density,1,result) :
            dalton_libxc_evaluate_mgga(n,density,1,original);
        if (status!=DALTON_XC_OK)
            dalton_quit("LIBXC: restricted tau grid block evaluation failed.");
        for (i = 0; i < n; ++i) {
            size_t p = start+i;
            *energy += weight[p]*(singlet ? result[i].energy : original[i].energy);
            potential[4*p] = weight[p]*(singlet ? result[i].first[0] : original[i].first[0]);
            potential[4*p+1] = weight[p]*(singlet ? 4*result[i].first[1] : 2*original[i].first[2]+original[i].first[3]);
            potential[4*p+2] = .5*weight[p]*(singlet ? result[i].first[2] : original[i].first[5]);
            potential[4*p+3] = weight[p]*(singlet ? result[i].first[3] : original[i].first[7]);
        }
    }
}

void FSYM(dftlibxctauksm)(const integer *count, const real *rho,
                        const real *gradient, const real *tau,
                        const real *weight, real *energy, real *potential)
{
    enum { BLOCK = 64 };
    DaltonXCMGGAIngredients density[BLOCK] = {0};
    DaltonXCMGGASinglet result[BLOCK];
    DaltonXCMGGAResult original[BLOCK];
    size_t start, i;
    if (dalton_libxc_needs_laplacian()) dalton_quit("LIBXC: tau-only SCF interface cannot supply Laplacians.");
    if (*count < 0 || *count > INT_MAX) dalton_quit("LIBXC: invalid tau grid block size.");
    for (start = 0; start < (size_t)*count; start += BLOCK) {
        size_t n = (size_t)*count-start < BLOCK ? (size_t)*count-start : BLOCK;
        for (i = 0; i < n; ++i) {
            size_t p = start+i;
            double sigma = .25*(gradient[3*p]*gradient[3*p] +
                gradient[3*p+1]*gradient[3*p+1]+gradient[3*p+2]*gradient[3*p+2]);
            density[i].rho[0] = density[i].rho[1] = .5*rho[p];
            density[i].tau[0] = density[i].tau[1] = .5*tau[p];
            density[i].sigma[0] = density[i].sigma[1] = density[i].sigma[2] = sigma;
        }
        int singlet=dalton_libxc_mgga_singlet_regular(n,density);
        int status=singlet ? dalton_libxc_evaluate_mgga_singlet(n,density,1,result) :
            dalton_libxc_evaluate_mgga(n,density,1,original);
        if (status!=DALTON_XC_OK)
            dalton_quit("LIBXC: restricted tau grid block evaluation failed.");
        for (i = 0; i < n; ++i) {
            size_t p = start+i;
            *energy += weight[p]*(singlet ? result[i].energy : original[i].energy);
            potential[3*p] = weight[p]*(singlet ? result[i].first[0] : original[i].first[0]);
            potential[3*p+1] = weight[p]*(singlet ? 4*result[i].first[1] : 2*original[i].first[2]+original[i].first[3]);
            potential[3*p+2] = .5*weight[p]*(singlet ? result[i].first[2] : original[i].first[5]);
        }
    }
}

/* The gradient needs the scalar energy at each point for weight variations.
 * Keep this separate from the SCF ABI, which accumulates a total energy. */
void FSYM(dftlibxcmggagrad)(const integer *n, const real *rho,
                          const real *grad, const real *tau,
                          const real *lapl, const real *w,
                          real *v, real *energy)
{
    enum { BLOCK=64 };
    DaltonXCMGGAIngredients density[BLOCK];
    DaltonXCMGGASinglet result[BLOCK];
    DaltonXCMGGAResult original[BLOCK];
    if (*n<0 || *n>INT_MAX) dalton_quit("LIBXC: invalid gradient grid block size.");
    for(size_t start=0;start<(size_t)*n;start+=BLOCK) {
        size_t count=(size_t)*n-start<BLOCK ? (size_t)*n-start : BLOCK;
        for(size_t i=0;i<count;++i) {
            size_t p=start+i;
            double sigma=.25*(grad[3*p]*grad[3*p]+grad[3*p+1]*grad[3*p+1]+grad[3*p+2]*grad[3*p+2]);
            density[i].rho[0]=density[i].rho[1]=.5*rho[p];
            density[i].tau[0]=density[i].tau[1]=.5*tau[p];
            density[i].lapl[0]=density[i].lapl[1]=.5*lapl[p];
            density[i].sigma[0]=density[i].sigma[1]=density[i].sigma[2]=sigma;
        }
        int singlet=dalton_libxc_mgga_singlet_regular(count,density);
        int status=singlet ? dalton_libxc_evaluate_mgga_singlet(count,density,1,result) :
            dalton_libxc_evaluate_mgga(count,density,1,original);
        if (status!=DALTON_XC_OK)
            dalton_quit("LIBXC: nuclear gradient grid evaluation failed.");
        for(size_t i=0;i<count;++i) {
            size_t p=start+i;
            energy[p]=(singlet ? result[i].energy : original[i].energy);
            v[4*p]=w[p]*(singlet ? result[i].first[0] : original[i].first[0]);
            v[4*p+1]=w[p]*(singlet ? 4*result[i].first[1] : 2*original[i].first[2]+original[i].first[3]);
            v[4*p+2]=.5*w[p]*(singlet ? result[i].first[2] : original[i].first[5]);
            v[4*p+3]=w[p]*(singlet ? result[i].first[3] : original[i].first[7]);
        }
    }
}

/* Independent spin densities. V(6,n,2) contains weighted Cartesian first
 * derivatives, so a vanishing spin/gradient needs no division or clamp. */
void FSYM(dftlibxcmggagradab)(const integer *n, const real *ra, const real *rb,
                            const real *ga, const real *gb,
                            const real *ta, const real *tb,
                            const real *la, const real *lb, const real *w,
                            real *v, real *energy)
{
    enum { BLOCK=64 };
    DaltonXCMGGAIngredients density[BLOCK];
    DaltonXCMGGAResult result[BLOCK];
    if (*n<0 || *n>INT_MAX) dalton_quit("LIBXC: invalid spin gradient grid block size.");
    for(size_t start=0;start<(size_t)*n;start+=BLOCK) {
        size_t count=(size_t)*n-start<BLOCK ? (size_t)*n-start : BLOCK;
        for(size_t i=0;i<count;++i) {
            size_t p=start+i;
            density[i].rho[0]=ra[p];density[i].rho[1]=rb[p];
            density[i].tau[0]=ta[p];density[i].tau[1]=tb[p];
            density[i].lapl[0]=la[p];density[i].lapl[1]=lb[p];
            memset(density[i].sigma,0,sizeof(density[i].sigma));
            for(int k=0;k<3;++k) {
                density[i].sigma[0]+=ga[3*p+k]*ga[3*p+k];
                density[i].sigma[1]+=ga[3*p+k]*gb[3*p+k];
                density[i].sigma[2]+=gb[3*p+k]*gb[3*p+k];
            }
        }
        if(dalton_libxc_evaluate_mgga(count,density,1,result)!=DALTON_XC_OK)
            dalton_quit("LIBXC: spin nuclear gradient grid evaluation failed.");
        for(size_t i=0;i<count;++i) {
            size_t p=start+i;
            energy[p]=result[i].energy;
            for(int spin=0;spin<2;++spin) {
                size_t offset=6*(p+spin*(size_t)*n);
                const real *g=spin?gb:ga,*other=spin?ga:gb;
                v[offset]=w[p]*result[i].first[spin];
                for(int k=0;k<3;++k)
                    v[offset+k+1]=w[p]*(2*result[i].first[spin?4:2]*g[3*p+k]
                                           +result[i].first[3]*other[3*p+k]);
                v[offset+4]=.5*w[p]*result[i].first[5+spin];
                v[offset+5]=w[p]*result[i].first[7+spin];
            }
        }
    }
}
