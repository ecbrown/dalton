/* Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later */
#include <stdlib.h>
#include <string.h>
#include "xc-magnetic.h"

void dalton_current(int n,int nb,const int *active,const double *ao,
                    const double *q,double *current)
{
    memset(current,0,(size_t)3*n*sizeof(*current));
    for(int j=0;j<nb;++j)if(!active || active[j])
        for(int i=0;i<nb;++i)if(!active || active[i]) {
            double d=.5*(q[i+nb*j]-q[j+nb*i]);
            for(int a=0;a<3;++a)for(int p=0;p<n;++p)
                current[3*p+a]+=d*ao[j*n+p]*ao[(a+1)*n*nb+i*n+p];
        }
}
void dalton_current_adjoint(int n,int nb,const int *active,const double *ao,
                            const double *v,double *matrix)
{
    for(int j=0;j<nb;++j)if(!active || active[j])
        for(int i=0;i<j;++i)if(!active || active[i]) {
            double value=0;
            for(int a=0;a<3;++a)for(int p=0;p<n;++p)
                value+=.5*v[3*p+a]*(ao[j*n+p]*ao[(a+1)*n*nb+i*n+p]
                                  -ao[i*n+p]*ao[(a+1)*n*nb+j*n+p]);
            matrix[i+nb*j]+=value;matrix[j+nb*i]-=value;
        }
}
double dalton_dobson_coefficient(double rho,double vtau)
{
    /* Provider screening acts on vtau at the same physical ingredients. */
    if(rho==0 || vtau==0)return 0;
    if(rho<0)dalton_quit("LIBXC magnetic response: negative density.");
    return -vtau/rho;
}

typedef struct { double a,g[3],q[3],h[3][3]; } LondonAO;
static double dot(const double *a,const double *b)
{ return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
/* phi_i(B,r)=exp(i B.q_i(r)) chi_i(r), q_i=-R_i cross (r-O)/2.
 * h[B][xyz]=grad q[B]. Both phase and spatial phase derivatives matter. */
static void london_ao(LondonAO *o,const double *ao,int n,int nb,int p,int i,
                      const double *center,const double *r)
{
    o->a=ao[i*n+p];
    for(int k=0;k<3;++k)o->g[k]=ao[(k+1)*n*nb+i*n+p];
    for(int b=0;b<3;++b) {
        int y=(b+1)%3,z=(b+2)%3;
        o->q[b]=-.5*(center[y]*r[z]-center[z]*r[y]);
        for(int k=0;k<3;++k)o->h[b][k]=0;
        o->h[b][y]=.5*center[z];o->h[b][z]=-.5*center[y];
    }
}
/* Fixed-coefficient London XC RHS and energy Hessian. DM is TOTAL closed-shell
 * density, center coordinates [AO][xyz]. Ground potential is spin averaged.
 * No first scalar ingredient changes occur for time-odd perturbations, so
 * only provider first derivatives enter. Existing ABACUS overlap connection
 * and ordinary ground generalized-KS orbital curvature remain in their drivers.
 * mode=0: RHS matrix [B][AO][AO]; mode=1: Hessian [B][C]. */
void FSYM(dftlibxcmag)(const integer *count,const integer *basis,
    const integer *active_f,const real *centers,const real *origin,
    const real *coord,const real *ao,const real *rho,const real *grad,
    const real *tau,const real *weight,const real *dm,const integer *mode,
    real *out)
{
    int n=*count,nb=*basis;
    DaltonXCMGGAIngredients *d=calloc(n,sizeof(*d));
    DaltonXCMGGAResult *v=malloc(n*sizeof(*v));
    LondonAO *orb=calloc(nb,sizeof(*orb));
    if(!d || !v || !orb)dalton_quit("No memory for magnetic XC block.");
    if(dalton_libxc_needs_laplacian())
        dalton_quit("LIBXC Laplacian-dependent London contractions are not implemented.");
    for(int p=0;p<n;++p) {
        d[p].rho[0]=d[p].rho[1]=.5*rho[p];
        d[p].tau[0]=d[p].tau[1]=.5*tau[p];
        for(int k=0;k<3;++k)d[p].sigma[0]+=.25*grad[3*p+k]*grad[3*p+k];
        d[p].sigma[1]=d[p].sigma[2]=d[p].sigma[0];
    }
    if(dalton_libxc_evaluate_mgga(n,d,1,v)!=DALTON_XC_OK)
        dalton_quit("LIBXC magnetic ground block failed.");
    for(int p=0;p<n;++p) {
        double r[3],jb[3][3]={{0}},vg[3];
        double vr=.5*(v[p].first[0]+v[p].first[1]);
        double vt=.5*(v[p].first[5]+v[p].first[6]);
        double cc=dalton_dobson_coefficient(rho[p],vt);
        for(int k=0;k<3;++k) {
            r[k]=coord[3*p+k]-origin[k];
            vg[k]=.5*(v[p].first[2]+v[p].first[3]+v[p].first[4])*grad[3*p+k];
        }
        for(int i=0;i<nb;++i)if(active_f[i])
            london_ao(orb+i,ao,n,nb,p,i,centers+3*i,r);
        for(int j=0;j<nb;++j)if(active_f[j])
            for(int i=0;i<nb;++i)if(active_f[i]) {
                const LondonAO *a=orb+i,*b=orb+j;
                for(int x=0;x<3;++x)for(int k=0;k<3;++k)
                    jb[x][k]+=dm[i+nb*j]*b->a*((a->q[x]-b->q[x])*a->g[k]+a->h[x][k]*a->a);
            }
        for(int j=0;j<nb;++j)if(active_f[j])
            for(int i=0;i<nb;++i)if(active_f[i]) {
                const LondonAO *a=orb+i,*b=orb+j;
                double prod=a->a*b->a,gg=dot(a->g,b->g),gp[3],wedge[3];
                double delta[3],dh[3][3],t[3];
                for(int k=0;k<3;++k) {
                    gp[k]=a->g[k]*b->a+a->a*b->g[k];
                    wedge[k]=b->a*a->g[k]-a->a*b->g[k];
                }
                for(int x=0;x<3;++x) {
                    delta[x]=b->q[x]-a->q[x];
                    t[x]=b->a*dot(a->g,b->h[x])-a->a*dot(a->h[x],b->g);
                    for(int k=0;k<3;++k)dh[x][k]=b->h[x][k]-a->h[x][k];
                }
                if(!*mode)for(int x=0;x<3;++x) {
                    double scalar=delta[x]*(vr*prod+dot(vg,gp)+.5*vt*gg)
                        +prod*dot(vg,dh[x])+.5*vt*t[x]
                        +.5*cc*dot(jb[x],wedge);
                    out[x*nb*nb+i+nb*j]+=weight[p]*scalar;
                }
                else for(int x=0;x<3;++x)for(int y=0;y<3;++y) {
                    double scalar=-delta[x]*delta[y]*(vr*prod+dot(vg,gp)+.5*vt*gg)
                        -prod*(delta[x]*dot(vg,dh[y])+delta[y]*dot(vg,dh[x]))
                        +.5*vt*(-delta[x]*t[y]-delta[y]*t[x]
                        +prod*(dot(a->h[x],b->h[y])+dot(a->h[y],b->h[x])));
                    out[x+3*y]+=weight[p]*dm[i+nb*j]*scalar;
                }
            }
        if(*mode)for(int x=0;x<3;++x)for(int y=0;y<3;++y)
            out[x+3*y]+=weight[p]*cc*dot(jb[x],jb[y]);
    }
    free(d);free(v);free(orb);
}
