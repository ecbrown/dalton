/* Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later */
#ifndef DALTON_XC_MAGNETIC_H
#define DALTON_XC_MAGNETIC_H
#include "xc-backend.h"
/* Real AOs [value,x,y,z][AO][point], imaginary Hermitian density i Q
 * with Q_ij=Im(sum_occ n c_i c_j*), column-major. No PSD factorization.
 * Current is [point][xyz]. Matrix distribution is the exact adjoint:
 * sum_ij Q_ij M_ij = sum_point j(Q).v. No weights or spin factors. */
void dalton_current(int n,int nb,const int *active,const double *ao,
                    const double *q,double *current);
void dalton_current_adjoint(int n,int nb,const int *active,const double *ao,
                            const double *v,double *matrix);
/* Spin-local zero-field Dobson curvature. A physically empty spin has
 * zero current; no independently screened current or denominator floor. */
double dalton_dobson_coefficient(double rho,double vtau);
#endif
