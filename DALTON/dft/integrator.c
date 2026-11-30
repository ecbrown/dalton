/*


!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  This program is free software; you can redistribute it and/or
!  modify it under the terms of the GNU Lesser General Public
!  License version 2.1 as published by the Free Software Foundation.
!
!  This program is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
!  Lesser General Public License for more details.
!
!  If a copy of the GNU LGPL v2.1 was not distributed with this
!  code, you can obtain one at https://www.gnu.org/licenses/old-licenses/lgpl-2.1.en.html.
!

!

*/
/*-*-mode: C; c-indentation-style: "bsd"; c-basic-offset: 4; -*-*/
/* The DFT integrator.
   (c) Pawel Salek, pawsa@theochem.kth.se.
   2001.07.13

   The WRKMEM memory block is not used since it should be deprecated.
   It might be therefore useful to enable memory overcommiting. On linux-2.4.x
   it can be done with echo 1 > /proc/sys/vm/overcommit_memory or a 
   sysctl call. We use it only to pass it to other Fortran routines we call.

   OPTIMIZATIONS: ordinary calculation uses approximately only 4%
   total CPU time in this code. Most likely, the optimizations should
   be sought somewhere else. The simple optimization path is though to
   use block structure of kappa matrices to reduce time by 2 for
   larger matrices.  

   integrator.c provides dft_integrator() routine. It is passed some
   standard DALTON parameters (CMO, WORK, LWORK), and a table of
   callbacks and associated closures (callback data). The callback
   gets the grid data for current point as well as its own closure.

   The grid file DALTON.cQUAD is assumed to be available on call to
   dft_integrator(). Otherwise, it is a black-box implementation.

*/

/* strictly conform to XOPEN ANSI C standard */
#if !defined(SYS_DEC)
/* XOPEN compliance is missing on old Tru64 4.0E Alphas */
#define _XOPEN_SOURCE          500
#define _XOPEN_SOURCE_EXTENDED 1
#endif

#include <math.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "general.h"

#define __CVERSION__
#include "integrator.h"
#include "functionals.h"
#include "grid-gen.h"
#include "inforb.h"

#if 0 && defined(VAR_MPI)
#include <mpi.h>
#include "infpar.h"
#endif /* VAR_MPI */

#if !defined __inline__
/* inline some stuff whenever possible */
#define __inline__
#endif

/* blocksz_t is a variable that matches the one used by the 
 * fortran runtime library to store the block size. This type
 * is compilator dependent but is usually integer or long int.
 */
#if defined(__gnu_linux__)
/* gnu compilers use this */
typedef long blocksz_t;
#else
/* safe default for all the other compilers */
typedef integer blocksz_t;
#endif

#define max(a,b) ((a)>(b)? (a):(b))

/* Fortran function prototypes. They should probably go to a DALTON
 * header interface file.
 */

extern void FSYM(setupsos)(const integer* geodrv, const integer* dolnd,
			   integer *ntypso, integer *lndoff);
extern void FSYM(getsos)(real* atv, real* coorx,
			 real* work, integer* lwork, const integer* nbast, 
			 const integer* dolnd, const integer* dogga,
			 const real* dfthri, const integer* iprint);
extern void FSYM2(dft_get_thresholds)(real* dfthri, real *dfthr0);


/* alloc_mat_MO: 
 * allocate space for a matrix or a set of matrices
 * transforming from one set of molecular orbitals to others
 * (basically, norbt*norbt with a twist for multiple symmetries).  
 */
real*
alloc_mat_MO(integer cnt)
{
  real* res = calloc(cnt*inforb_.n2orbx, sizeof(real));
  if(res == NULL) abort();
  return res;
}
  

/* dft_grid_new:
   initialize grid data.
*/
static const integer GRID_BUFF_SZ = 100000;  /* the DFT grid buffer length */
DftGrid*
dft_grid_new(integer needgrad, integer needlap, integer needgb)
{
    real dfthri, dfthr0;
    integer geodrv;
    DftGrid* grid = calloc(1,sizeof(DftGrid));
    
    grid->coor   = calloc(3*GRID_BUFF_SZ, sizeof(real));
    grid->weight = calloc(GRID_BUFF_SZ, sizeof(real));
    grid->needlap= needlap || dft_needs_laplacian();
    grid->needgb = needgb;
    grid->dogga  = dft_needs_gradient();
    grid->needtau = dft_needs_meta();
    grid->needgrad= needgrad || grid->dogga || grid->needtau;
    FSYM2(dft_get_thresholds)(&dfthri, &dfthr0);
    grid->dfthri = grid->needtau ? 0 : dfthri;
    grid->dfthr0 = dfthr0;

    geodrv = (grid->dogga || grid->needtau) ? 1 : 0;
    if(grid->needlap) geodrv=2;
    FSYM(setupsos)(&geodrv, &grid->needgb, &grid->ntypso, &grid->london_off);
    grid->atv   = calloc(grid->ntypso*inforb_.nbast, sizeof(real));
    grid->mov   = calloc(inforb_.norbt, sizeof(real));
    if(grid->needgrad) grid->mog = calloc(3*inforb_.norbt, sizeof(real));
    else grid->mog = NULL;
    grid->molapl = grid->needlap ? calloc(inforb_.norbt,sizeof(real)) : NULL;
    grid->grada[0] =  grid->grada[1] =  grid->grada[2] = 0;
    grid->gradb[0] =  grid->gradb[1] =  grid->gradb[2] = 0;
    grid->dp.rhoa =  grid->dp.grada = 0;
    grid->dp.rhob =  grid->dp.gradb = 0;

    return grid;
}

void
dft_grid_free(DftGrid* res)
{
  free(res->coor);
  free(res->weight);
  free(res->atv);
  free(res->mov);
  if(res->mog) free(res->mog);
  free(res->molapl);
  free(res);
}

static __inline__ void
dft_grid_getval(DftGrid* grid, integer ipnt, real* work, integer* lwork)
{
    real thrint = grid->needtau ? 0 : grid->dfthri/grid->weight[ipnt];
    FSYM(getsos)(grid->atv, &grid->coor[ipnt][0], 
		 work, lwork, &inforb_.nbast, &grid->needgb,
		 &grid->dogga, &thrint, &ONEI);
}

void 
printptr_(const char* str, void* ptr)
{
    fputs(str, stderr); fprintf(stderr, "%p\n", ptr);
}


#if 0 && defined(VAR_MPI)
static void
dft_integrate_collect_info(real *electrons)
{
    real tmp = *electrons;
    integer sz = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &sz);
    if(sz<=1) return;
    MPI_Reduce(&tmp, electrons, 1, MPI_DOUBLE, MPI_SUM, 
	       daltoninfpar_.master, MPI_COMM_WORLD);
}
#else /* VAR_MPI */
#define dft_integrate_collect_info(electrons)
#endif /* VAR_MPI */

#ifdef ENABLE_LIBXC
/* Retain AO/MO data for at most one Dalton block, without a second AO pass.
 * Results are evaluated before callbacks and discarded after each flush. */
typedef struct {
    integer count;
    DftGrid point[DFT_BLLEN];
    real *orbital;
    unsigned orders, singlet_orders;
} DftPointBlock;

static void point_block_init(DftPointBlock *b, DftGrid *g,
                              const DftCallbackData *cb, integer count)
{
    memset(b,0,sizeof(*b));
    for(integer i=0;i<count;++i)b->orders|=cb[i].xc_orders;
    if(selected_func!=&LibxcFunctional)b->orders=0;
    b->singlet_orders=dalton_libxc_restricted_available() ? b->orders : 0;
    for(integer i=0;i<count;++i)
        b->singlet_orders &= ~(cb[i].xc_orders & ~cb[i].xc_singlet_orders);
    if(b->orders) {
        size_t row=(size_t)g->ntypso*inforb_.nbast+inforb_.norbt*
            (1+(g->mog ? 3 : 0)+(g->molapl ? 1 : 0));
        b->orbital=dal_malloc(DFT_BLLEN*row*sizeof(real));
    }
}
static void point_block_flush(DftPointBlock *b, const DftCallbackData *cb, integer count)
{
    FunDensProp density[DFT_BLLEN];
    DaltonXCResult *r[5]={0};
    DaltonXCRestricted *restricted[5]={0};
    DaltonXCMGGAHigher *higher=NULL;
    DaltonXCMGGAResult *lower=NULL;
    if(!b->count)return;
    int invariant=b->point[0].needtau ||
        ((b->orders&16) &&
         (inforb_.nasht>0 || !(b->singlet_orders&16)));
    if(invariant) {
        DaltonXCMGGAIngredients d[DFT_BLLEN];
        int order=0;
        for(int k=0;k<5;++k)if(b->orders&(1u<<k))order=k;
        /* Invariant scalar callbacks each request one provider order. */

        for(integer i=0;i<b->count;++i) {
            DftGrid *g=b->point+i;
            memcpy(d[i].tau,g->tau,sizeof(d[i].tau));
            d[i].lapl[0]=g->needlap ? g->lapl[0] : 0;
            d[i].lapl[1]=g->needlap ? g->lapl[1] : 0;
            d[i].rho[0]=g->dp.rhoa;d[i].rho[1]=g->dp.rhob;
            d[i].sigma[0]=g->dp.grada*g->dp.grada;
            d[i].sigma[1]=g->dp.gradab;d[i].sigma[2]=g->dp.gradb*g->dp.gradb;
            if(order>2) {
                memset(d[i].sigma,0,sizeof(d[i].sigma));
                if(g->dogga || g->needtau)for(int k=0;k<3;++k) {
                    d[i].sigma[0]+=g->grada[k]*g->grada[k];
                    d[i].sigma[1]+=g->grada[k]*g->gradb[k];
                    d[i].sigma[2]+=g->gradb[k]*g->gradb[k];
                }
            }
        }
        if(order>2) {
            higher=dal_malloc(b->count*sizeof(*higher));
            if(dalton_libxc_evaluate_mgga_higher(b->count,d,order,higher)!=DALTON_XC_OK)
                dalton_quit("LIBXC: scalar driver invariant block failed.");
        } else {
            lower=dal_malloc(b->count*sizeof(*lower));
            if(dalton_libxc_evaluate_mgga(b->count,d,order,lower)!=DALTON_XC_OK)
                dalton_quit("LIBXC: scalar driver invariant block failed.");
        }
    } else for(int order=0;order<5;++order)if(b->orders&(1u<<order)) {
        for(integer i=0;i<b->count;++i) {
            density[i]=b->point[i].dp;
            for(integer c=0;c<count;++c)
                if((cb[c].xc_orders&(1u<<order)) && cb[c].xc_prepare)
                    cb[c].xc_prepare(density+i,order);
        }
        if (b->singlet_orders&(1u<<order)) {
            restricted[order]=dal_malloc(b->count*sizeof(**restricted));
            int status=dalton_libxc_evaluate_restricted(b->count,density,order,restricted[order]);
            if(status==DALTON_XC_OK)continue;
            if(status!=DALTON_XC_ARGUMENT)
                dalton_quit("LIBXC: scalar driver restricted block failed.");
            /* Independently formed AO/MO spin ingredients can differ beyond
             * roundoff. Keep their exact original polarized evaluation. */
            free(restricted[order]);restricted[order]=NULL;
        }
        r[order]=dal_malloc(b->count*sizeof(**r));
        if(dalton_libxc_evaluate(b->count,density,order,r[order])!=DALTON_XC_OK)
            dalton_quit("LIBXC: scalar driver block failed near original point %d.",
                        (int)b->point[0].curr_point);
    }
    for(integer i=0;i<b->count;++i) {
        DftGrid *g=b->point+i;
        for(int order=0;order<5;++order)g->xc_result[order]=r[order] ? r[order]+i : NULL;
        for(int order=0;order<5;++order)g->xc_restricted[order]=restricted[order] ? restricted[order]+i : NULL;
        g->xc_invariant=lower ? lower+i : higher ? &higher[i].base : NULL;
        g->xc_higher=higher ? higher+i : NULL;
        for(integer c=0;c<count;++c)cb[c].callback(g,cb[c].cb_data);
    }
    for(int k=0;k<5;++k) { free(r[k]); free(restricted[k]); }
    free(lower);free(higher);b->count=0;
}
static void point_block_add(DftPointBlock *b, DftGrid *g,
                             const DftCallbackData *cb, integer count)
{
    if(!b->orders) {
        for(integer c=0;c<count;++c)cb[c].callback(g,cb[c].cb_data);
        return;
    }
    size_t ao=(size_t)g->ntypso*inforb_.nbast,mo=inforb_.norbt;
    size_t row=ao+mo*(1+(g->mog ? 3 : 0)+(g->molapl ? 1 : 0));
    real *dst=b->orbital+b->count*row;
    DftGrid *p=b->point+b->count++;
    *p=*g;
    p->atv=dst;memcpy(dst,g->atv,ao*sizeof(real));dst+=ao;
    p->mov=dst;memcpy(dst,g->mov,mo*sizeof(real));dst+=mo;
    if(g->mog){p->mog=dst;memcpy(dst,g->mog,3*mo*sizeof(real));dst+=3*mo;}
    if(g->molapl){p->molapl=dst;memcpy(dst,g->molapl,mo*sizeof(real));}
    if(b->count==DFT_BLLEN)point_block_flush(b,cb,count);
}
#endif

/* dft_integrate:
   Integrate KS wave function in MO basis using provided set of callbacks.
   Returns integrated charge.
   FIXME: adapt to open-shell scheme.
 */
real
dft_integrate(real* cmo, real* work, integer* lwork, integer* iprint,
	      const DftCallbackData* cbarr, integer cbcount)
{
    integer npoints, ipnt, cbno;
    integer blocksz;
    real electrons;
    DftGrid* grid;
    integer isym;
    integer nbasi, norbi, nocci;
    real *atvi, *movi, *cmoi, *mogi;
    DftGridReader* rawgrid;

    grid = dft_grid_new(0, 0, 0);
#ifdef ENABLE_LIBXC
    DftPointBlock point_block;
    point_block_init(&point_block,grid,cbarr,cbcount);
#endif


    /* Unit alpha occupations include the active orbitals; beta occupies
     * only inactive orbitals on a libxc high-spin reference. */
    extern integer FSYM(fun_is_libxc)(void);
    int spin_resolved=FSYM(fun_is_libxc)() && inforb_.nasht>0;

    /* start integration */
    electrons  = 0.0;

    rawgrid = grid_open_cmo(inforb_.nbast, cmo, work, lwork, *iprint);
    npoints = 0;
    while( (blocksz=grid_getchunk_plain(rawgrid, GRID_BUFF_SZ,
                                        grid->coor, grid->weight)) >=0) {
	npoints += blocksz;
	
	for(ipnt= 0; ipnt<blocksz; ipnt++) {
	    grid->curr_point  = ipnt;
	    grid->curr_weight = grid->weight[ipnt];

	    dft_grid_getval(grid, ipnt, work, lwork);
            grid->dp.rhoa = grid->dp.rhob = 0;
            for (isym=0; isym<inforb_.nsym; isym++) {
               norbi=inforb_.norb[isym];
               if (norbi > 0) {
                  nbasi=inforb_.nbas[isym];
                  atvi=grid->atv + inforb_.ibas[isym];
                  movi=grid->mov + inforb_.iorb[isym];
                  cmoi=cmo + inforb_.icmo[isym];
                  FSYM(dgemv)("T",&nbasi, &norbi, &ONER,
                         cmoi, &nbasi, atvi, &ONEI, &ZEROR, movi, 
                         &ONEI);
                  nocci = inforb_.nocc[isym];
                  if (nocci > 0) {
		    grid->dp.rhoa +=
		      FSYM(ddot)(&nocci,movi, &ONEI, movi, &ONEI);
                  }
               }
            }
            for(isym=0;isym<inforb_.nsym;++isym) {
                integer occupied=spin_resolved ? inforb_.nish[isym] : inforb_.nocc[isym];
                movi=grid->mov+inforb_.iorb[isym];
                if(occupied>0)grid->dp.rhob+=FSYM(ddot)(&occupied,movi,&ONEI,movi,&ONEI);
            }
            electrons += grid->weight[ipnt]*(grid->dp.rhoa+grid->dp.rhob);
            if(grid->dp.rhoa+grid->dp.rhob<=grid->dfthr0) continue;

	    if(grid->dogga || grid->needtau) {
                real ngrad;
		/* transform grad vectors to molecular orbitals */
               grid->grada[0]=grid->grada[1]=grid->grada[2]=0;
               for (isym=0; isym<inforb_.nsym; isym++) {
                  norbi=inforb_.norb[isym];
                  if (norbi > 0) {
                     nbasi=inforb_.nbas[isym];
                     atvi=grid->atv + inforb_.nbast + inforb_.ibas[isym];
                     movi=grid->mov + inforb_.iorb[isym];
                     mogi=grid->mog + inforb_.iorb[isym];
                     cmoi=cmo + inforb_.icmo[isym];
                     FSYM(dgemm)("T", "N", &norbi, &THREEI, &nbasi,
                             &ONER, cmoi, &nbasi, 
                             atvi, &inforb_.nbast, &ZEROR, 
                             mogi, &inforb_.norbt);
                     nocci=inforb_.nocc[isym];
                     if (nocci > 0) {
		       FSYM(dgemv)("T", &nocci, &THREEI, &TWOR,
				   mogi, &inforb_.norbt, 
				   movi, &ONEI,  &ONER, grid->grada, &ONEI);
                     }
                  }
               }
               ngrad = sqrt(grid->grada[0]*grid->grada[0]+
                            grid->grada[1]*grid->grada[1]+
                            grid->grada[2]*grid->grada[2]); 
               grid->dp.grada = ngrad;
               memset(grid->gradb,0,sizeof(grid->gradb));
               for(isym=0;isym<inforb_.nsym;++isym) {
                   integer occupied=spin_resolved ? inforb_.nish[isym] : inforb_.nocc[isym];
                   movi=grid->mov+inforb_.iorb[isym];mogi=grid->mog+inforb_.iorb[isym];
                   if(occupied>0)FSYM(dgemv)("T",&occupied,&THREEI,&TWOR,mogi,&inforb_.norbt,
                       movi,&ONEI,&ONER,grid->gradb,&ONEI);
               }
               grid->dp.gradb=0;grid->dp.gradab=0;
               for(int axis=0;axis<3;++axis) {
                   grid->dp.gradb+=grid->gradb[axis]*grid->gradb[axis];
                   grid->dp.gradab+=grid->grada[axis]*grid->gradb[axis];
               }
               grid->dp.gradb=sqrt(grid->dp.gradb);
            }
            if (grid->needtau) {
                grid->tau[0]=grid->lapl[0]=0;
                if (grid->needlap) {
                    integer mu;
                    /* Work-free AO Laplacian: the scalar AO second-derivative
                     * sets are xx,xy,xz,yy,yz,zz. Transform one at a time. */
                    memset(grid->molapl,0,inforb_.norbt*sizeof(real));
                    for (isym=0;isym<inforb_.nsym;++isym) {
                        integer mo;
                        nbasi=inforb_.nbas[isym];norbi=inforb_.norb[isym];
                        for(mo=0;mo<norbi;++mo) for(mu=0;mu<nbasi;++mu) {
                            integer ao=inforb_.ibas[isym]+mu;
                            grid->molapl[inforb_.iorb[isym]+mo]+=cmo[inforb_.icmo[isym]+mo*nbasi+mu]*
                                (grid->atv[4*inforb_.nbast+ao]+grid->atv[7*inforb_.nbast+ao]+grid->atv[9*inforb_.nbast+ao]);
                        }
                    }
                }
                for (isym=0;isym<inforb_.nsym;++isym) {
                    integer mo,k;
                    for(mo=inforb_.iorb[isym];mo<inforb_.iorb[isym]+inforb_.nocc[isym];++mo) {
                        for(k=0;k<3;++k)grid->tau[0]+=.5*grid->mog[k*inforb_.norbt+mo]*grid->mog[k*inforb_.norbt+mo];
                        if(grid->needlap)grid->lapl[0]+=2*grid->mov[mo]*grid->molapl[mo];
                    }
                }
                if(grid->needlap)grid->lapl[0]+=4*grid->tau[0];
                grid->tau[1]=grid->lapl[1]=0;
                for(isym=0;isym<inforb_.nsym;++isym) {
                    integer occupied=spin_resolved ? inforb_.nish[isym] : inforb_.nocc[isym];
                    for(integer mo=inforb_.iorb[isym];mo<inforb_.iorb[isym]+occupied;++mo) {
                        for(integer k=0;k<3;++k)grid->tau[1]+=.5*grid->mog[k*inforb_.norbt+mo]*grid->mog[k*inforb_.norbt+mo];
                        if(grid->needlap)grid->lapl[1]+=2*grid->mov[mo]*grid->molapl[mo];
                    }
                }
                if(grid->needlap)grid->lapl[1]+=4*grid->tau[1];
            }
#ifdef ENABLE_LIBXC
            point_block_add(&point_block,grid,cbarr,cbcount);
#else
            for(cbno=0; cbno< cbcount; cbno++)
		(cbarr[cbno].callback)(grid, cbarr[cbno].cb_data);
#endif
	}
#ifdef ENABLE_LIBXC
        point_block_flush(&point_block,cbarr,cbcount);
#endif
    };
#ifdef ENABLE_LIBXC
    point_block_flush(&point_block,cbarr,cbcount);
    free(point_block.orbital);
#endif
    grid_close(rawgrid); 
    dft_grid_free(grid);
    dft_integrate_collect_info(&electrons); /* NO-OP for serial code */
    return electrons;
}

/* dft_integrate_ao:
   Integrate KS wave function in atomic orbital basis,
   using provided set of callbacks.
   needgrad - logical, whether callback will need first order derivatives
   (even if the functionals need only orbital values).
   needlap - logical, whether callback will need second order derivatives
   of orbitals wrt to coordinates.
   Returns integrated charge.
 */
real
dft_integrate_ao(DftDensity* dens, real* work, integer* lwork, integer* iprint,
                 integer needgrad, integer needlap, integer needgb, 
                 const DftCallbackData* cbarr, integer cbcount)
{
    integer npoints, ipnt, cbno;
    integer blocksz;
    real electrons;
    DftGrid* grid;
    real *dmagao, rho, *tau_factor = NULL;
    DftGridReader* rawgrid;
    dmagao = calloc(inforb_.nbast*2, sizeof(real));
    grid = dft_grid_new(needgrad, needlap, needgb);
#ifdef ENABLE_LIBXC
    DftPointBlock point_block;
    point_block_init(&point_block,grid,cbarr,cbcount);
#endif

    if (grid->needtau) {
        extern void FSYM(dfttau_factor)(const real *,real *);
        tau_factor = dal_malloc((dens->dmatb ? 2 : 1)*inforb_.n2basx*sizeof(real));
        FSYM(dfttau_factor)(dens->dmata,tau_factor);
        if (dens->dmatb) FSYM(dfttau_factor)(dens->dmatb,tau_factor+inforb_.n2basx);
    }

    /* start integration */
    electrons  = 0.0;
    /*printf("CALLING grid_open from dft_integrate_ao\n");*/
    rawgrid = grid_open(inforb_.nbast, dens->dmata, work, lwork, *iprint);
    npoints = 0;
    while( (blocksz=grid_getchunk_plain(rawgrid, GRID_BUFF_SZ,
                                        grid->coor, grid->weight)) >=0) {
	for(ipnt=0; ipnt<blocksz; ipnt++, npoints++) {
	    grid->curr_point  = ipnt;
	    grid->curr_weight = grid->weight[ipnt];
	    dft_grid_getval(grid, ipnt, work, lwork);
            dens->evaluate(dens, &grid->dp, grid, dmagao);
            if (grid->needtau) {
                int spin, axis;
                for (spin = 0; spin < 2; ++spin) {
                    const real *factor = tau_factor + (spin && dens->dmatb ? inforb_.n2basx : 0);
                    grid->tau[spin] = 0;
                    for (axis = 1; axis <= 3; ++axis) {
                        const real *g = grid->atv + axis*inforb_.nbast;
                        dgemv_("T",&inforb_.nbast,&inforb_.nbast,&ONER,factor,
                            &inforb_.nbast,g,&ONEI,&ZEROR,dmagao,&ONEI);
                        grid->tau[spin] += .5*ddot_(&inforb_.nbast,dmagao,&ONEI,dmagao,&ONEI);
                    }
                    if (!dens->dmatb) grid->tau[spin] *= .5;
                }
            }
            if (grid->needlap) {
                int spin,axis,j;
                for (spin=0;spin<2;++spin) {
                    const real *p=spin && dens->dmatb ? dens->dmatb : dens->dmata;
                    const double scale=dens->dmatb ? 1 : .5;
                    double value=0;
                    /* value/Laplacian cross terms, valid for nonsymmetric P */
                    for (j=0;j<inforb_.nbast;++j)
                        dmagao[j]=grid->atv[4*inforb_.nbast+j]+
                            grid->atv[7*inforb_.nbast+j]+grid->atv[9*inforb_.nbast+j];
                    dgemv_("N",&inforb_.nbast,&inforb_.nbast,&ONER,p,&inforb_.nbast,
                        grid->atv,&ONEI,&ZEROR,dmagao+inforb_.nbast,&ONEI);
                    value+=ddot_(&inforb_.nbast,dmagao,&ONEI,dmagao+inforb_.nbast,&ONEI);
                    dgemv_("T",&inforb_.nbast,&inforb_.nbast,&ONER,p,&inforb_.nbast,
                        grid->atv,&ONEI,&ZEROR,dmagao+inforb_.nbast,&ONEI);
                    value+=ddot_(&inforb_.nbast,dmagao,&ONEI,dmagao+inforb_.nbast,&ONEI);
                    for (axis=1;axis<=3;++axis) {
                        const real *g=grid->atv+axis*inforb_.nbast;
                        dgemv_("N",&inforb_.nbast,&inforb_.nbast,&ONER,p,&inforb_.nbast,
                            g,&ONEI,&ZEROR,dmagao,&ONEI);
                        value+=2*ddot_(&inforb_.nbast,dmagao,&ONEI,g,&ONEI);
                    }
                    grid->lapl[spin]=scale*value;
                }
            }
            rho = grid->dp.rhoa+grid->dp.rhob;
            electrons += grid->weight[ipnt]*rho;
	    if(rho<=grid->dfthr0) continue;
#ifdef ENABLE_LIBXC
            point_block_add(&point_block,grid,cbarr,cbcount);
#else
            for(cbno=0; cbno<cbcount; cbno++)
		(cbarr[cbno].callback)(grid, cbarr[cbno].cb_data);
#endif
	}
#ifdef ENABLE_LIBXC
        point_block_flush(&point_block,cbarr,cbcount);
#endif
    };
#ifdef ENABLE_LIBXC
    point_block_flush(&point_block,cbarr,cbcount);
    free(point_block.orbital);
#endif
    grid_close(rawgrid);
    free(dmagao);
    free(tau_factor);
    dft_grid_free(grid);
    dft_integrate_collect_info(&electrons); /* no-op for serial code */

    return electrons; 
}

/* =================================================================== */
/*                     BLOCKED INTEGRATORS                             */
/* =================================================================== */
/* Blocked integrator(s) have altered the block structure to enhance
 * data locality and increase length of internal loops. This should
 * increase performance even for small molecules and reach linear
 * scaling for large ones by enabling vector-like optimization and
 * enhancing data locality.
 */
/* dft_grid_blocked_new:
   initialize grid data.
   ndmat - number of density matrices handled at the same time 
           needed for temporary array.
   bllen - grid point batch length.
*/
DftIntegratorBl*
dft_integrator_bl_new(Functional* f, integer ndmat,
                      integer bllen, integer needlondon)
{
    real dfthri, dfthr0;
    integer geodrv, kmax;
    DftIntegratorBl* grid = dal_malloc(sizeof(DftIntegratorBl));

    grid->coor   = calloc(3*GRID_BUFF_SZ, sizeof(real));
    grid->weight = calloc(GRID_BUFF_SZ, sizeof(real));
    grid->dogga  = f->is_gga();
    grid->needtau = dft_needs_meta();
    FSYM2(dft_get_thresholds)(&dfthri, &dfthr0);
    grid->dfthri = grid->needtau ? 0 : dfthri;
    grid->needlap= dft_needs_laplacian();
    grid->needgb = needlondon;
    grid->nsym   = inforb_.nsym;
    grid->ndmat  = ndmat;

    kmax = FSYM2(ishell_cnt)();
    geodrv = (grid->dogga || grid->needtau) ? 1 : 0;
    if (grid->needlap) geodrv=2;
    FSYM(setupsos)(&geodrv, &grid->needgb, &grid->ntypso, &grid->london_off);
    grid->london_off--; /* convert from fortran offset type */
    grid->atv   = calloc(bllen*inforb_.nbast*grid->ntypso, sizeof(real));
    grid->shlblocks = dal_malloc(2*kmax*sizeof(integer));
    grid->basblocks = dal_malloc(2*kmax*8*sizeof(integer));

    /* Allocate memory for rho, taking advantage of the union. */
    grid->r.rho    = dal_malloc(ndmat*bllen*sizeof(real));
    grid->g.grad   = dal_malloc(ndmat*3*bllen*sizeof(real));
    grid->lapl = grid->needlap ? dal_malloc(ndmat*bllen*sizeof(real)) : NULL;
    grid->tau = grid->needtau ? dal_malloc(ndmat*bllen*sizeof(real)) : NULL;
    
    /* and set some aliases in case somebody needed them for open-shell. *
     * Observe that rho aliases with rhoa. */
    if(ndmat == 2) {
        grid->r.ho.b    = grid->r.ho.a  + bllen;
        grid->g.rad.b   = grid->g.rad.a + bllen;
    }
    return grid;
}

void
dft_integrator_bl_free(DftIntegratorBl *res)
{
  free(res->coor);
  free(res->weight);
  free(res->atv);
  free(res->r.rho);
  free(res->g.grad);
  free(res->tau);
  free(res->lapl);
  free(res->shlblocks);
  free(res->basblocks);
  free(res);
}

/* grid_blocked_getval:
   evaluates a block of bllen orbitals
*/
void FSYM(blgetsos)(integer *nvclen, real GSO[], real COOR[],
		    integer *NBLCNT, integer IBLCKS[],
		    real WORK[], integer *LWORK,
		    integer *NBAST, integer *DOLND, integer *DOGGA,
		    real *DFTHRI, const integer *IPRINT);

void __inline__
grid_blocked_getval(DftIntegratorBl* grid, integer ipnt, integer bllen,
                    real* work, integer *lwork)
{
    real thrint = grid->needtau ? 0 : grid->dfthri/grid->weight[ipnt];
    FSYM(blgetsos)(&bllen, grid->atv, &grid->coor[ipnt][0],
		   &grid->shl_bl_cnt, &grid->shlblocks[0][0],
		   work, lwork, &inforb_.nbast, &grid->needgb,
		   &grid->dogga, &thrint, &ONEI);
}
extern void
FSYM(shltoorb)(const integer* shlcnt, integer (*shlblocks)[2],
	       integer aocnt[], integer (*basblocks)[2],
	       const integer *iroidx);
extern void FSYM2(construct_ioridx)(integer *ioridx);

extern void
FSYM2(getrho_blocked_lda)(real*dmat, const real* atv, 
			  const integer *bas_bl_cnt, integer (*basblocks)[2],
			  const integer *shl,
			  real *tmp, const integer *bllen, real *rho);

extern void
FSYM2(getrho_blocked_gga)(real*dmat, const real* atv, 
			  const integer *bas_bl_cnt,
			  integer (*basblocks)[2], const integer *shl,
			  real *tmp, const integer * bllen,
			  real *rho, real (*grad)[3]);
#ifdef VAR_MPI
extern void FSYM(dftintcollect)(real *elenum);
#endif

real
dft_integrate_ao_bl(integer ndmat, real *dmat, real *work, integer *lwork, integer *iprint,
                    integer needlnd, DftBlockCallback cb, void *cb_data)
{
    integer npoints, ipnt, i, j;
    integer blocksz, lo, hi;
    integer *ioridx = dal_malloc(FSYM2(ishell_cnt)()*2*8*sizeof(real));
    real electrons; /* alpha electrons only most of the time */
    DftIntegratorBl* grid;
    real *dmagao, *tau_factor = NULL;
    DftGridReader* rawgrid;
    dmagao = dal_malloc(inforb_.nbast*DFT_BLLEN*sizeof(real));
    grid = dft_integrator_bl_new(selected_func, ndmat,
                                 DFT_BLLEN, needlnd);
    FSYM2(construct_ioridx)(ioridx);
    if (grid->needtau) {
        extern void FSYM(dfttau_factor)(const real *,real *);
        tau_factor = dal_malloc(ndmat*inforb_.n2basx*sizeof(real));
        for (i = 0; i < ndmat; ++i)
            FSYM(dfttau_factor)(dmat+i*inforb_.n2basx,tau_factor+i*inforb_.n2basx);
    }

    /* start integration */
    electrons  = 0.0;
    /*printf("CALLING grid_open from dft_integrate_ao_bl\n");*/
    rawgrid = grid_open(inforb_.nbast, dmat, work, lwork, *iprint);
    npoints = 0;
    while( (blocksz=grid_getchunk_blocked(rawgrid, GRID_BUFF_SZ,
                                          &grid->shl_bl_cnt, 
                                          &grid->shlblocks[0],
                                          &grid->coor[0],
                                          grid->weight)) >=0) {
      FSYM(shltoorb)(&grid->shl_bl_cnt, grid->shlblocks, 
		     grid->bas_bl_cnt, grid->basblocks, ioridx);

        for(ipnt=0; ipnt<blocksz; ipnt+=DFT_BLLEN) {
            integer len = ipnt+DFT_BLLEN<blocksz ? DFT_BLLEN : blocksz-ipnt;
            grid->curr_point  = ipnt;
            grid_blocked_getval(grid, ipnt, len, work, lwork);
            for(i=0; i<ndmat; i++) {
                integer doff = i*inforb_.n2basx;
                integer roff = i*DFT_BLLEN;
                if(grid->dogga)
                    FSYM2(getrho_blocked_gga)(dmat+doff, grid->atv, grid->bas_bl_cnt,
                                        grid->basblocks, &grid->shl_bl_cnt, 
                                        dmagao, &len,
                                        grid->r.rho  + roff, 
                                        grid->g.grad + roff);
                else
                    FSYM2(getrho_blocked_lda)(dmat+doff, grid->atv, grid->bas_bl_cnt,
                                        grid->basblocks, &grid->shl_bl_cnt,
                                        dmagao, &len, grid->r.rho+roff);
                if (grid->needtau) {
                    extern void FSYM(gettau_blocked_factored)(const real *,const real *,const integer *,
                        const integer *,const integer *,real *,const integer *,real *);
                    FSYM(gettau_blocked_factored)(tau_factor+doff,grid->atv,grid->bas_bl_cnt,
                        (const integer *)grid->basblocks,&grid->shl_bl_cnt,
                        dmagao,&len,grid->tau+roff);
                }
                if (grid->needlap) {
                    extern void FSYM(getexp_blocked_lapl)(const integer *,const real *,const real *,
                        const integer *,const integer *,const integer *,real *,const integer *,real *);
                    FSYM(getexp_blocked_lapl)(&ONEI,dmat+doff,grid->atv,grid->bas_bl_cnt,
                        (const integer *)grid->basblocks,&grid->shl_bl_cnt,
                        dmagao,&len,grid->lapl+roff);
                }
                for(j=0; j<len; j++)
                    electrons += grid->weight[ipnt+j]*grid->r.rho[j+roff];
            }
/*#if 0
            for(lo=0; lo<len && grid->rhoa[lo]<1e-10; lo++)
                ;
            for(hi=len-1; hi>lo && grid->rhoa[hi]<1e-10; hi--)
                ;
#else */
            lo = 0; hi = len-1;
/*#endif */
            npoints += len;
            if(lo<=hi)
                cb(grid, dmagao, len, lo, hi+1, cb_data);
        }
    }
    grid_close(rawgrid);
#ifdef VAR_MPI
/*
    printf("collecting e- \n");
*/
    FSYM(dftintcollect)(&electrons);
#endif
    free(dmagao);
    free(tau_factor);
    free(ioridx);
    dft_integrator_bl_free(grid);
    return electrons;
}

void dft_block_density(const DftIntegratorBl *grid, integer start, integer end,
                       FunDensProp *d)
{
    for (integer p=start;p<end;++p) {
        FunDensProp *v=d+p-start;
        memset(v,0,sizeof(*v));
        real scale=grid->ndmat==1 ? .5 : 1;
        v->rhoa=scale*grid->r.rho[p];
        v->rhob=scale*(grid->ndmat==1 ? grid->r.rho[p] : grid->r.ho.b[p]);
        if (grid->dogga) {
            const real *a=grid->ndmat==1 ? grid->g.grad[p] : grid->g.rad.a[p];
            const real *b=grid->ndmat==1 ? a : grid->g.rad.b[p];
            for (int k=0;k<3;++k) {
                v->grada+=a[k]*a[k]; v->gradb+=b[k]*b[k]; v->gradab+=a[k]*b[k];
            }
            v->grada=scale*sqrt(v->grada); v->gradb=scale*sqrt(v->gradb);
            v->gradab*=scale*scale;
        }
    }
}
void dft_block_functional(const DftIntegratorBl *grid, integer start, integer end,
                          int order, void *out, size_t stride, real *energy)
{
    FunDensProp d[DFT_BLLEN];
    if (start<0 || end<start || end>DFT_BLLEN) dalton_quit("Invalid XC AO block.");
    dft_block_density(grid,start,end,d);
    dft_functional_batch(end-start,d,order,grid->weight+grid->curr_point+start,
                          out,stride,energy);
}
#ifdef ENABLE_LIBXC
void dft_block_invariants(const DftIntegratorBl *grid, integer start, integer end,
                           DaltonXCMGGAIngredients *d)
{
    for (integer p=start;p<end;++p) {
        double scale=grid->ndmat==1 ? .5 : 1;
        const real *a=grid->ndmat==1 ? grid->g.grad[p] : grid->g.rad.a[p];
        const real *b=grid->ndmat==1 ? a : grid->g.rad.b[p];
        DaltonXCMGGAIngredients *v=d+p-start;
        memset(v,0,sizeof(*v));
        v->rho[0]=scale*grid->r.rho[p];
        v->rho[1]=scale*(grid->ndmat==1 ? grid->r.rho[p] : grid->r.ho.b[p]);
        for (int spin=0;spin<2;++spin) {
            integer q=p+(grid->ndmat==2 && spin ? DFT_BLLEN : 0);
            v->tau[spin]=grid->needtau ? scale*grid->tau[q] : 0;
            v->lapl[spin]=grid->needlap ? scale*grid->lapl[q] : 0;
        }
        if (grid->dogga) {
            for (int k=0;k<3;++k) {
                v->sigma[0]+=scale*scale*a[k]*a[k];
                v->sigma[1]+=scale*scale*a[k]*b[k];
                v->sigma[2]+=scale*scale*b[k]*b[k];
            }
            /* Closed shell: the singlet code requires bitwise identical spin
             * channels, which FMA/vectorization (e.g. -march=native) does not
             * guarantee for the three sums above. */
            if (b==a) v->sigma[1]=v->sigma[2]=v->sigma[0];
        }
    }
}
#endif

void dft_grid_first(const DftGrid *g, FunFirstFuncDrv *out)
{
    drv1_clear(out);
#ifdef ENABLE_LIBXC
    if(selected_func==&LibxcFunctional) {
        if(!g->xc_result[1])dalton_quit("Missing first-order XC block.");
        dalton_libxc_legacy_accumulate(out,g->curr_weight,&g->dp,
                                      g->xc_result[1],1);
        return;
    }
#endif
    selected_func->first(out,g->curr_weight,&g->dp);
}
void dft_grid_second(const DftGrid *g, FunSecondFuncDrv *out)
{
    drv2_clear(out);
#ifdef ENABLE_LIBXC
    if(selected_func==&LibxcFunctional) {
        if(!g->xc_result[2])dalton_quit("Missing second-order XC block.");
        dalton_libxc_legacy_accumulate(out,g->curr_weight,&g->dp,
                                      g->xc_result[2],2);
        return;
    }
#endif
    selected_func->second(out,g->curr_weight,&g->dp);
}
void dft_grid_pot0(const DftGrid *g, FirstDrv *out)
{
    FunFirstFuncDrv d;dft_grid_first(g,&d);dftpot0_apply(out,&d,&g->dp);
}
void dft_grid_pot1(const DftGrid *g, SecondDrv *out, const integer *triplet)
{
#ifdef ENABLE_LIBXC
    if(selected_func==&LibxcFunctional && !*triplet && g->xc_restricted[2]) {
        dalton_libxc_restricted_second_apply(g->xc_restricted[2],g->curr_weight,
            g->dp.grada+g->dp.gradb,out);
        if(g->dp.rhoa+g->dp.rhob<=1e-14)memset(out,0,sizeof(*out));
        return;
    }
#endif
    FunSecondFuncDrv d;drv2_clear(&d);
    if(g->dp.rhoa+g->dp.rhob>1e-14)dft_grid_second(g,&d);
    dftpot1_apply(out,&d,triplet);
}
real dft_grid_energy(const DftGrid *g)
{
#ifdef ENABLE_LIBXC
    if(selected_func==&LibxcFunctional) {
        if(!g->xc_result[0])dalton_quit("Missing energy XC block.");
        return g->xc_result[0]->energy;
    }
#endif
    return selected_func->func(&g->dp);
}
