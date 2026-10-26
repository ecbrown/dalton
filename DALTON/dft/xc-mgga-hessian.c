/* Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later */
#include <stdlib.h>
#include <string.h>
#include "xc-backend.h"
#include "grid-gen.h"

typedef struct { double q[6],a[3][6],b[6][6]; } AOJet;
static const int pair[6][2]={{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
/* Scalar AO sets enumerate nondecreasing spatial tuples through fourth order. */
static int ao_index(int x,int y,int z)
{
    int n=x+y+z,base=(n*(n+1)*(n+2))/6,index=0,a,b;
    for(a=n;a>=0;--a)for(b=n-a;b>=0;--b,++index)
        if(a==x && b==y)return base+index;
    return -1;
}
static double ao_derivative(const real *ao,integer n,integer nb,integer p,
    integer i,const int power[3])
{ return ao[(size_t)ao_index(power[0],power[1],power[2])*n*nb+i*n+p]; }
static void ao_features(const real *ao,integer n,integer nb,integer p,integer i,
    int lapl,int order,int a,int b,double out[6])
{
    int power[3]={0},k;
    if(order>0)++power[a];
    if(order>1)++power[b];
    out[0]=ao_derivative(ao,n,nb,p,i,power);
    for(k=0;k<3;++k) {++power[k];out[k+1]=ao_derivative(ao,n,nb,p,i,power);--power[k];}
    out[4]=0;out[5]=0;
    if(lapl) for(k=0;k<3;++k) {power[k]+=2;out[5]+=ao_derivative(ao,n,nb,p,i,power);power[k]-=2;}
}
static void product(const double a[6],const double b[6],double out[6])
{
    int k;out[0]=a[0]*b[0];out[4]=0;
    out[5]=a[0]*b[5]+a[5]*b[0];
    for(k=1;k<4;++k) {
        out[k]=a[0]*b[k]+a[k]*b[0];
        out[4]+=.5*a[k]*b[k];out[5]+=2*a[k]*b[k];
    }
}
static void product_first(const AOJet *a,const AOJet *b,int k,int sa,int sb,double out[6])
{
    double x[6],y[6];int c;
    product(a->a[k],b->q,x);product(a->q,b->a[k],y);
    for(c=0;c<6;++c)out[c]=sa*x[c]+sb*y[c];
}
static void product_second(const AOJet *a,const AOJet *b,int k,int l,
    int sai,int saj,int sbi,int sbj,double out[6])
{
    double x[6],y[6],z[6],t[6];int c,index=0;
    for(c=0;c<6;++c)if((pair[c][0]==k && pair[c][1]==l)||(pair[c][0]==l && pair[c][1]==k))index=c;
    product(a->b[index],b->q,x);product(a->q,b->b[index],y);
    product(a->a[k],b->a[l],z);product(a->a[l],b->a[k],t);
    for(c=0;c<6;++c)out[c]=sai*saj*x[c]+sbi*sbj*y[c]+sai*sbj*z[c]+saj*sbi*t[c];
}
static double dot6(const double a[6],const double b[6])
{ double sum=0;for(int k=0;k<6;++k)sum+=a[k]*b[k];return sum; }

/* Static Hessian: Cartesian functional kernel acts on complete first nuclear
 * ingredients, including the orbital metric connection. The potential acts
 * on second basis/point variations. Dalton supplies second connection and
 * first-connection/basis cross terms in its existing reorthonormalization.
 * FCD/FDFTD use the same split as the native geometric RHS driver. */
void FSYM(dftlibxcmggahes)(const integer *n,const integer *nb,const integer *atoms,
    const integer *centers,const integer *active,const integer *start,const integer *atom,
    const integer *leading,const real *ao,const real *rho,const real *grad,
    const real *tau,const real *lapl,const real *weight,const real *dm,
    const real *connection,real *hessian,real *fcd,real *fd)
{
    integer dim=3*(*atoms),n2=(*nb)*(*nb),p,i,j,a,b,owner;
    int haslap=dalton_libxc_needs_laplacian(),static_hessian=*atom==0;
    AOJet *orb=calloc(*nb,sizeof(*orb));
    double *dw=malloc(dim*sizeof(double)),*d2w=malloc((size_t)dim*dim*sizeof(double));
    double (*basis)[6]=calloc(dim,sizeof(*basis)),(*u)[6]=calloc(dim,sizeof(*u)),(*v)[6]=calloc(dim,sizeof(*v));
    DaltonXCMGGAIngredients *ds=calloc(*n,sizeof(*ds));
    DaltonXCMGGAResult *rs=malloc(*n*sizeof(*rs));
    if(!orb || !dw || !d2w || !basis || !u || !v || !ds || !rs)dalton_quit("No memory for libxc Hessian contractions.");
    for(p=0;p<*n;++p) {
        for(int s=0;s<2;++s) {
            ds[p].rho[s]=.5*rho[p];ds[p].tau[s]=.5*tau[p];
            ds[p].lapl[s]=haslap ? .5*lapl[p] : 0;
        }
        for(int k=0;k<3;++k)ds[p].sigma[0]+=.25*grad[3*p+k]*grad[3*p+k];
        ds[p].sigma[1]=ds[p].sigma[2]=ds[p].sigma[0];
    }
    if(dalton_libxc_evaluate_mgga(*n,ds,2,rs)!=DALTON_XC_OK)
        dalton_quit("LIBXC Hessian functional evaluation failed.");
    for(p=0;p<*n;++p) {
        DaltonXCMGGAIngredients density=ds[p]; DaltonXCMGGAResult r=rs[p];
        double ground[8][2][6]={{{0}}},pot[8][2][6],first[6],g[2][3];
        grid_hessian_point(*start-1+p,*atoms,weight[p],&owner,dw,static_hessian ? d2w : NULL);
        for(int s=0;s<2;++s) {
            ground[0][s][0]=density.rho[s]=.5*rho[p];
            ground[0][s][4]=density.tau[s]=.5*tau[p];
            ground[0][s][5]=density.lapl[s]=haslap ? .5*lapl[p] : 0;
            for(int k=0;k<3;++k)ground[0][s][k+1]=g[s][k]=.5*grad[3*p+k];
        }
        {
            DaltonXCMGGAHigher higher={0};higher.base=r;
            dalton_libxc_mgga_potential_jet(&higher,0,ground,pot);
            for(int k=0;k<6;++k)first[k]=.5*(pot[0][0][k]+pot[0][1][k]);
        }
        for(i=0;i<*nb;++i) {
            if(!active[i]) {memset(orb+i,0,sizeof(*orb));continue;}
            ao_features(ao,*n,*nb,p,i,haslap,0,0,0,orb[i].q);
            for(int k=0;k<3;++k)ao_features(ao,*n,*nb,p,i,haslap,1,k,0,orb[i].a[k]);
            if(static_hessian)for(int k=0;k<6;++k)
                ao_features(ao,*n,*nb,p,i,haslap,2,pair[k][0],pair[k][1],orb[i].b[k]);
        }
        memset(basis,0,dim*sizeof(*basis));memset(u,0,dim*sizeof(*u));
        for(j=0;j<*nb;++j)for(i=0;i<*nb;++i) {
            if(!active[i] || !active[j])continue;
            double op[6];product(orb[i].q,orb[j].q,op);
            for(a=0;a<dim;++a) {
                double dop[6];
                int sa=(a/3==owner)-(a/3==centers[i]-1),sb=(a/3==owner)-(a/3==centers[j]-1);
                if(!static_hessian && a/3!=*atom-1)continue;
                product_first(orb+i,orb+j,a%3,sa,sb,dop);
                for(int k=0;k<6;++k) {
                    basis[a][k]+=dm[i+*nb*j]*dop[k];
                    u[a][k]-=connection[(static_hessian ? a : a%3)*n2+i+*nb*j]*op[k];
                }
                if(static_hessian && (sa || sb))for(b=a;b<dim;++b) {
                    int ta=(b/3==owner)-(b/3==centers[i]-1),tb=(b/3==owner)-(b/3==centers[j]-1);
                    if(ta || tb) {
                        double d2op[6];product_second(orb+i,orb+j,a%3,b%3,sa,ta,sb,tb,d2op);
                        hessian[a+*leading*b]+=weight[p]*dm[i+*nb*j]*dot6(first,d2op);
                    }
                }
                if(!static_hessian)fcd[(a%3)*n2+i+*nb*j]+=weight[p]*dot6(first,dop)+dw[a]*dot6(first,op);
            }
        }
        for(a=0;a<dim;++a) {
            double tr[2][6],kv[2][6];
            if(!static_hessian && a/3!=*atom-1)continue;
            for(int k=0;k<6;++k) {
                u[a][k]+=basis[a][k];tr[0][k]=tr[1][k]=.5*u[a][k];
            }
            dalton_libxc_mgga_kernel(&r,g,tr,kv);
            for(int k=0;k<6;++k)v[a][k]=.5*weight[p]*(kv[0][k]+kv[1][k]);
        }
        if(static_hessian) {
            for(a=0;a<dim;++a)for(b=a;b<dim;++b)
                hessian[a+*leading*b]+=dot6(u[a],v[b])+dw[a]*dot6(first,basis[b])
                    +dw[b]*dot6(first,basis[a])+d2w[a*dim+b]*r.energy;
        } else {
            for(j=0;j<*nb;++j)for(i=0;i<=j;++i) {
                if(!active[i] || !active[j])continue;
                double op[6];product(orb[i].q,orb[j].q,op);
                for(int k=0;k<3;++k)fd[k*n2+i+*nb*j]+=dot6(v[3*(*atom-1)+k],op);
            }
        }
    }
    free(orb);free(dw);free(d2w);free(basis);free(u);free(v);free(ds);free(rs);
}
