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
/* The DFT Propery evaluators.
   (c) Pawel Salek, pawsa@theochem.kth.se.
   2002.04.05

   This file is written in C because it is easier to write portable
   programs in C than in Fortran due to more strict syntax checking and
   existing language standard that is actually obeyed by compiler writers
   (not to mention language features).

   This module evaluates DFT contribution to different properties, 
   in particular:
   a). DFT contribution to the Fock/KS matrix (dft_kohn_sham)
   b). DFT contribution to the linear response (dft_lin_resp)
   c). DFT contribution to the molecular gradient (dft_mol_grad)
*/
/* strictly conform to XOPEN ANSI C standard */
#define _XOPEN_SOURCE          500
#define _XOPEN_SOURCE_EXTENDED 1

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <sys/times.h>
#include <unistd.h>

#define __CVERSION__
#include "general.h"
#ifdef ENABLE_LIBXC
#include "xc-backend.h"
#include "xc-magnetic.h"
#include <string.h>
#endif
#include "integrator.h"
#ifdef ENABLE_LIBXC
extern void FSYM(dftpot1_block)(const integer *, const FunDensProp *,
    const real *, const integer *, SecondDrv *);
#endif
#include "functionals.h"

#include "inforb.h"

const static integer KOHNSH_DEBUG = 0;
const static integer DFTLR_DEBUG  = 0;
const static integer DFTMAG_DEBUG = 0;

#if defined(VAR_MPI)
#include <mpi.h>
#include <our_extra_mpi.h>
#define MASTER_NO 0
#endif
#if 0 && defined(VAR_MPI)

/* dft_kohn_sham_slave:
   this is a slave driver. It's task is to allocate memory needed by
   the main property evaluator (dft_kohn_sham in this case) and call it.
*/
void
dft_kohn_sham_slave(real* work, integer* lwork, integer* iprint)
{
    real* dmat = malloc(inforb_.n2basx*sizeof(real));
    real* ksm  = calloc(inforb_.n2basx,sizeof(real));
    integer iprint = 0;
    dft_kohn_sham_(dmat, ksm, work, lwork, &iprint);
    free(dmat);
    free(ksm);
}

static __inline__ void
dft_kohn_sham_sync_slaves(real* dmat)
{
    MPI_Bcast(dmat, inforb_.n2basx,MPI_DOUBLE,
	      MASTER_NO, MPI_COMM_WORLD);
}

static __inline__ void
dft_kohn_sham_collect_info(real*ksm, real* energy, real* work, integer lwork)
{
    real tmp = *energy;
    integer sz = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &sz);
    if(sz <=1) return;
    CHECK_WRKMEM(inforb_.n2basx, lwork);
    dcopy_(&inforb_.n2basx, ksm,&ONEI, work, &ONEI);
    MPI_Reduce(work, ksm, inforb_.n2basx, MPI_DOUBLE, MPI_SUM,
	       MASTER_NO, MPI_COMM_WORLD);
    MPI_Reduce(&tmp, energy, 1, MPI_DOUBLE, MPI_SUM,
	       MASTER_NO, MPI_COMM_WORLD);
}

#else /* VAR_MPI */
#define dft_kohn_sham_sync_slaves(dmat)
#define dft_kohn_sham_collect_info(myksm, ksm, energy,lwork)
#endif /* VAR_MPI */

static real energy = 0.0;

/* ------------------------------------------------------------------- */
/* ---------- DFT LINEAR RESPONSE CONTRIBUTION EVALUATOR ------------- */
/* ------------------------------------------------------------------- */
void FSYM(deq27)(const real* cmo, const real* ubo, const real* dv, 
                 real* dxcao, real* dxvao, real* wrk, integer* lfrsav);
void FSYM(autpv)(const integer*isym,const integer*jsym,
		 const real*u,const real* v, 
                 real*prpao, const integer*nbas,const integer*nbast, real*prpmo,
                 const integer*norb, const integer*norbt,
		 real* wrk,integer* lwrk);

#ifdef ENABLE_LIBXC
static void libxc_invariant_response_block(DftIntegratorBl *grid, real *tmp,
    integer bllen, integer start, integer end, integer symmetry, integer triplet,
    const real *kappa_a, const real *kappa_b, real *matrix_a, real *matrix_b, const DaltonXCMGGAResult *ground, const DaltonXCMGGASinglet *singlet_ground)
{
    enum { BLOCK=64 };
    real transition[2][DFT_BLLEN][4], tau[2][DFT_BLLEN]={{0}},lapl[2][DFT_BLLEN]={{0}};
    real coefficients[2][DFT_BLLEN][6];
    integer base,i,k,spin,first=start+1,last=end;
    int nspin=grid->ndmat==2 ? 2 : 1;
    extern void FSYM(getexp_blocked_tau)(const integer *,const real *,const real *,
        const integer *,const integer *,const integer *,real *,const integer *,real *);
    extern void FSYM(getexp_blocked_lapl)(const integer *,const real *,const real *,
        const integer *,const integer *,const integer *,real *,const integer *,real *);
    extern void FSYM(distmggakernel)(const integer *,const integer *,const integer *,
        const integer *,const integer *,const integer *,const integer *,const real *,
        const real *,real *);
    for (spin=0;spin<nspin;++spin) {
        const real *p=spin ? kappa_b : kappa_a;
        FSYM2(getexp_blocked_gga)(&symmetry,(real *)p,grid->atv,grid->bas_bl_cnt,
            grid->basblocks,&grid->shl_bl_cnt,tmp,&bllen,transition[spin]);
        if (grid->needtau) FSYM(getexp_blocked_tau)(&symmetry,p,grid->atv,grid->bas_bl_cnt,
            (const integer *)grid->basblocks,&grid->shl_bl_cnt,tmp,&bllen,tau[spin]);
        if (grid->needlap) FSYM(getexp_blocked_lapl)(&symmetry,p,grid->atv,grid->bas_bl_cnt,
            (const integer *)grid->basblocks,&grid->shl_bl_cnt,tmp,&bllen,lapl[spin]);
    }
    for (base=start;base<end;base+=BLOCK) {
        integer n=end-base<BLOCK ? end-base : BLOCK;
        for (i=0;i<n;++i) {
            integer p=base+i;
            double g[2][3],u[2][6],v[2][6];
            double weight=.5*grid->weight[grid->curr_point+p];
            for (spin=0;spin<2;++spin) {
                int source=nspin==1 ? 0 : spin;
                double sign=spin && triplet ? -1 : 1;
                const real *gradient=nspin==1 ? grid->g.grad[p] :
                    (spin ? grid->g.rad.b[p] : grid->g.rad.a[p]);
                for (k=0;k<3;++k) g[spin][k]=(nspin==1 ? .5 : 1)*gradient[k];
                for (k=0;k<4;++k) u[spin][k]=sign*transition[source][p][k];
                u[spin][4]=sign*tau[source][p];
                u[spin][5]=sign*lapl[source][p];
            }
            if (singlet_ground) {
                double total[4][6]={{0}},potential[4][6];
                for (k=0;k<3;++k)total[0][k+1]=2*g[0][k];
                for (k=0;k<6;++k)total[1][k]=2*u[0][k];
                dalton_libxc_mgga_singlet_jet(singlet_ground+p-start,1,total,potential);
                memcpy(v[0],potential[1],sizeof(v[0]));
                memcpy(v[1],potential[1],sizeof(v[1]));
            } else dalton_libxc_mgga_kernel(ground+p-start,g,u,v);
            for (spin=0;spin<nspin;++spin) {
                for (k=0;k<4;++k) coefficients[spin][p][k]=weight*v[spin][k];
                coefficients[spin][p][4]=.5*weight*v[spin][4];
                coefficients[spin][p][5]=weight*v[spin][5];
            }
        }
    }
    for (spin=0;spin<nspin;++spin)
        FSYM(distmggakernel)(&symmetry,&bllen,grid->bas_bl_cnt,
            (const integer *)grid->basblocks,&grid->shl_bl_cnt,&first,&last,
            &coefficients[spin][0][0],grid->atv,spin ? matrix_b : matrix_a);
}
#endif

typedef struct {
    real* dmat, *kappa, *res;
    real* dtgao;
    integer   trplet, ksymop;
} LinRespData;


static __inline__ real
min(real a, real b)
{ return a>b ? b : a; }
static __inline__ real
max(real a, real b)
{ return a>b ? a : b; }

/* dft_lin_resp_slave:
   this is a slave driver. It's task is to allocate memory needed by
   the main property evaluator (dft_lin_resp in this case) and call
   it.  The computed values are collected in the evaluater using
   dft_lin_resp_collect info and we can just drop the arrays on the
   floor when we are done.
   FIXME: we can use work for the temp data....
*/
#if defined(VAR_MPI)

extern void FSYM(dftlrsync)(void);
static void
dft_lin_resp_sync_slaves(real* cmo, integer *nvec, real **zymat,
                         integer* trplet, integer* ksymop,
                         real **work, integer lwork)
{
    static SyncData data2[] = 
    { {NULL, 0, MPI_DOUBLE}, {NULL, 0, MPI_DOUBLE}, {NULL, 0, fortran_MPI_INT},
      {NULL, 0, fortran_MPI_INT} };
    MPI_Bcast(nvec,  1, fortran_MPI_INT, MASTER_NO, MPI_COMM_WORLD);
    FSYM(dftlrsync)();
    {
        integer magnetic=dft_magnetic_response();
        MPI_Bcast(&magnetic,1,fortran_MPI_INT,MASTER_NO,MPI_COMM_WORLD);
        FSYM(dft_magnetic_context)(&magnetic);
    }
    if(*zymat == NULL) { /* we are a slave */
        if(lwork<*nvec*inforb_.n2orbx)
            dalton_quit("%s:  slave needs %d words for ZYMAT, available %d",
                        __FUNCTION__, *nvec*inforb_.n2orbx, lwork);
	*zymat = *work;
        *work += *nvec*inforb_.n2orbx;
    }
    data2[0].data = cmo;    data2[0].count = inforb_.ncmot;
    data2[1].data = *zymat; data2[1].count = *nvec*inforb_.n2orbx;
    data2[2].data = trplet; data2[2].count = 1;
    data2[3].data = ksymop; data2[3].count = 1;
    mpi_sync_data(data2, ELEMENTS(data2));
}

static __inline__ void
dft_lin_resp_collect_info(integer nvec, real* fmat, real*work, integer lwork)
{
    int sz_mpi = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &sz_mpi);
    if(sz_mpi<=1) return;

    integer sz = nvec*inforb_.n2basx;
    sz_mpi = sz;
    if(sz>lwork) {
        CHECK_WRKMEM(inforb_.n2basx,lwork);
        for(sz=0; sz<nvec; sz++) {
            dcopy_(&inforb_.n2basx, fmat + sz*inforb_.n2basx,
                   &ONEI, work, &ONEI);
            integer len_for_reduce = inforb_.n2basx;
            MPI_Reduce(work, fmat+sz*inforb_.n2basx, len_for_reduce,
                       MPI_DOUBLE, MPI_SUM, MASTER_NO, MPI_COMM_WORLD);
        }
    } else {
        CHECK_WRKMEM(sz, lwork);
        dcopy_(&sz, fmat, &ONEI, work, &ONEI);
        MPI_Reduce(work, fmat, sz_mpi, MPI_DOUBLE, MPI_SUM, 
                   MASTER_NO, MPI_COMM_WORLD);
    }
}

#else  /* VAR_MPI */
#define dft_lin_resp_sync_slaves(cmo,nvec,zymat,trplet,ksymop,work,lwork)
#define dft_lin_resp_collect_info(nvec,fmat,work,lwork)
#endif /* VAR_MPI */

static void
lin_resp_cb(DftGrid* grid, LinRespData* data)
{
    real b0, b3[3];
    integer isym, i, j;
    SecondDrv vxc;

    dgemv_("N",&inforb_.nbast,&inforb_.nbast,&ONER,
	   data->kappa,&inforb_.nbast,grid->atv,&ONEI,&ZEROR,
	   data->dtgao,&ONEI);
    b0 = ddot_(&inforb_.nbast,data->dtgao,&ONEI,grid->atv,&ONEI);
    if(grid->dogga) {
	real brg, brz, facr, facg, bmax, vt[4];
	real *atvX = &grid->atv[inforb_.nbast  ];
	real *atvY = &grid->atv[inforb_.nbast*2];
	real *atvZ = &grid->atv[inforb_.nbast*3];
        real ngrad = (grid->dp.grada + grid->dp.gradb);
	/* B3 = GAO1'*DTGAO; */
	dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX, &inforb_.nbast,
	       data->dtgao,&ONEI, &ZEROR, b3, &ONEI);
	/* DTGAO= DTRMAT'*GAO */
	dgemv_("T",&inforb_.nbast, &inforb_.nbast, &ONER, data->kappa,
	       &inforb_.nbast,grid->atv,&ONEI,&ZEROR,data->dtgao,&ONEI);
	/*  B3 = B3 + GAO1'*DTGAO */
	dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX,
	       &inforb_.nbast,data->dtgao,&ONEI,&ONER,b3,&ONEI);
	bmax = max(fabs(b0),max(fabs(b3[0]),max(fabs(b3[1]),fabs(b3[2]))));
	if(bmax<=grid->dfthri) return;
	brg = (b3[0]*grid->grada[0] +
               b3[1]*grid->grada[1] +
               b3[2]*grid->grada[2])*2;
        brz = brg/ngrad;

	dft_grid_pot1(grid,&vxc,&data->trplet);
        facr = vxc.fRZ*b0 + (vxc.fZZ-vxc.fZ/ngrad)*brz + vxc.fZG*brg;
        facr = 2*(facr/ngrad + (vxc.fRG*b0+vxc.fZG*brz +vxc.fGG*brg));
        facg = vxc.fZ/ngrad + vxc.fG;
        vt[0] = vxc.fRR*b0 + vxc.fRZ*brz+ vxc.fRG*brg;
        vt[1] = facr*grid->grada[0] + facg*b3[0];
        vt[2] = facr*grid->grada[1] + facg*b3[1];
        vt[3] = facr*grid->grada[2] + facg*b3[2];
	for(isym=0; isym<inforb_.nsym; isym++) {
	    integer istr = inforb_.ibas[isym];
	    integer iend = inforb_.ibas[isym] + inforb_.nbas[isym];
	    integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
	    if (isym>=jsym) {
		integer jstr = inforb_.ibas[jsym];
		integer jend = inforb_.ibas[jsym] + inforb_.nbas[jsym];
		for(i=istr; i<iend; i++) {
		    real g0 = grid->atv[i];
		    real gx = atvX[i];
		    real gy = atvY[i];
		    real gz = atvZ[i];
		    integer ioff = i*inforb_.nbast;
                    integer jtop = min(jend,i+1);
		    for(j=jstr; j<jtop; j++) {
			real a0 = g0*grid->atv[j];
			real ax = gx*grid->atv[j] + g0*atvX[j];
			real ay = gy*grid->atv[j] + g0*atvY[j];
			real az = gz*grid->atv[j] + g0*atvZ[j];
			data->res[j+ioff] +=  
                            vt[0]*a0 + vt[1]*ax +
                            vt[2]*ay + vt[3]*az;
		    }
		}
	    }
	}
    } else { /* dogga == FALSE */
	real vt;
	if(fabs(b0)<=grid->dfthri) return;
	dft_grid_pot1(grid,&vxc,&data->trplet);
	vt = vxc.fRR*b0;
	for(isym=0; isym<inforb_.nsym; isym++) {
	    integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
	    if(isym>=jsym) {
		integer istr = inforb_.ibas[isym];
		integer iend = inforb_.ibas[isym] + inforb_.nbas[isym];
		integer jstr = inforb_.ibas[jsym];
		integer jend = inforb_.ibas[jsym] + inforb_.nbas[jsym]-1;
		for(i=istr; i<iend; i++) {
		    integer ioff = i*inforb_.nbast;
		    real gvi = vt*grid->atv[i];
		    for(j=min(i,jend); j>=jstr; j--)
			data->res[j+ioff] += gvi*grid->atv[j];
		}
	    }
	}
    }
}

/* dft_lin_resp_:
   Main Linear Response evaluator.
   FMAT(NORBT,NORBT) - result added to FMAT.
   cmo -const
   zymat(NORBT,NORBT) - const response vector.
   trplet - triplet excitation? (bool)
*/
void
FSYM2(dft_lin_resp)(real* fmat, real *cmo, real *zymat, integer *trplet,
		    integer *ksymop, real* work, integer* lwork, integer* iprint)
{
    static const real DP5R = 0.5;
    struct tms starttm, endtm; clock_t utm;
    real electrons;
    LinRespData lr_data; /* linear response data */
    DftCallbackData cbdata[1] = {{0}};
    DftDensity dens = { dft_dens_restricted, NULL, NULL };
    real dummy;
    integer nvec1=1;
    integer i, j;

#ifdef ENABLE_LIBXC
    if (dft_needs_meta()) {
        FSYM2(dft_lin_respf)(&nvec1,fmat,cmo,zymat,trplet,ksymop,work,lwork,iprint);
        return;
    }
#endif

    /* WARNING: NO work MAY BE done before syncing slaves! */
    dft_wake_slaves((DFTPropEvalMaster)dft_lin_resp_);    /* NO-OP in serial */
    dft_lin_resp_sync_slaves(cmo,&nvec1,&zymat,trplet,ksymop,
                             &work, *lwork);              /* NO-OP in serial */

#ifdef ENABLE_LIBXC
    if (selected_func == &LibxcFunctional) dalton_libxc_require_response_order(2);
#endif
    times(&starttm);
    lr_data.dmat  = malloc(inforb_.n2basx*sizeof(real));
    lr_data.res   = calloc(inforb_.n2basx,sizeof(real));
    lr_data.kappa = calloc(inforb_.n2basx,sizeof(real));
    lr_data.dtgao = malloc(inforb_.nbast *sizeof(real));
    lr_data.trplet= *trplet;
    lr_data.ksymop = *ksymop;
    dens.dmata = lr_data.dmat;

    FSYM2(dft_get_ao_dens_mat)(cmo, lr_data.dmat, work, lwork);
    FSYM(deq27)(cmo,zymat,&dummy,lr_data.kappa,&dummy,work,lwork);
    dscal_(&inforb_.n2basx,&DP5R,lr_data.kappa,&ONEI);    
    if(DFTLR_DEBUG) {
        fort_print("kappa matrix in dft_lin_resp");
        outmat_(lr_data.kappa,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
    }

    cbdata[0].xc_orders = 4;
    cbdata[0].xc_singlet_orders = *trplet ? 0 : 4;
    cbdata[0].callback = (DftCallback)lin_resp_cb;
    cbdata[0].cb_data  = &lr_data;    
    electrons = dft_integrate_ao(&dens, work, lwork, iprint, 0, 0, 0,
				 cbdata, ELEMENTS(cbdata));

    if(DFTLR_DEBUG) {
        fort_print("AO Fock matrix contribution in dft_lin_resp");
        outmat_(lr_data.res,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
    }

    for(i=0; i<inforb_.nbast; i++) {
	integer ioff = i*inforb_.nbast;
	for(j=0; j<i; j++) {
	    integer joff = j*inforb_.nbast;
	    real averag = lr_data.res[i+joff] + lr_data.res[j+ioff];
	    lr_data.res[i+joff] = lr_data.res[j+ioff] = averag;
	}
    }

    if(DFTLR_DEBUG) {
        fort_print("MO Fock matrix contribution in dft_lin_resp");
        outmat_(work,&ONEI,&inforb_.norbt,&ONEI,&inforb_.norbt,
                &inforb_.norbt, &inforb_.norbt);
    }
    
    /* transform to MO Fock matrix contribution  */
    FSYM(lrao2mo)(cmo, ksymop, lr_data.res, fmat, work, lwork);

    /* FIXME: parallelization here! */
    free(lr_data.dmat);
    free(lr_data.kappa);
    free(lr_data.res);
    free(lr_data.dtgao);
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;
      fort_print("      Electrons: %f(%9.1g): LR-DFT eval. time: %9.1f s",
                 electrons, (electrons-2.0*inforb_.nrhft)/(2.0*inforb_.nrhft),
                 utm/(double)sysconf(_SC_CLK_TCK));
    }
}

/* ------------------------------------------------------------------- */
/* ---------- DFT LONDON ORBITAL TRANSFORMATION EVALUATOR ------------ */
/* ------------------------------------------------------------------- */
void
FSYM(dftmag)(real* excmat,const real* x,const real* y,const real* z,
	     const real* gao, const real* gao1,const real* gab1,
	     const real* gab2,const real* vxc, const real* vxb,
	     const real* rh, const integer* dogga,const integer* fromvx);

static void
london_cb(DftGrid* grid, real* d)
{
    FirstDrv drvs;
    integer lnd_off = grid->london_off*inforb_.nbast;

    dft_grid_pot0(grid,&drvs);
    if(grid->dogga) drvs.fZ *= 1.0/grid->dp.grada;
    /*
    fort_print("DFTMAG: (%9.4f,%9.4f,%9.4f): RHO=%g %g %g",
               grid->corx[grid->curr_point],
               grid->cory[grid->curr_point],
               grid->corz[grid->curr_point],
               grid->rho, 
               drvs.df1000, drvs.df0010);
    */
    dftmag_(d,&grid->coor[grid->curr_point][0],
	    &grid->coor[grid->curr_point][1],
	    &grid->coor[grid->curr_point][2],
	    grid->atv, &grid->atv[inforb_.nbast],
	    &grid->atv[lnd_off],&grid->atv[lnd_off+inforb_.nbast],
	    &drvs.fR, &drvs.fZ, grid->grada, &grid->dogga,
	    &ZEROI);
}

void
FSYM(stopit)(const char* sub,const char* place,
	     const integer* int1, const integer* int2,
	     integer sub_len, integer place_len);

void
FSYM2(dft_london)(real* fx, real* fy, real* fz, real* work,
		  integer* lwork, integer* iprint)
{
    DftCallbackData cbdata[1] = {{0}};
    DftDensity dens = { dft_dens_restricted, NULL, NULL };
    struct tms starttm, endtm; clock_t utm;
    real electrons;
    integer i, j;
    real* new_work, *xcmat, *dmat;
    extern void FSYM(dft_require_magnetic)(void);
    FSYM(dft_require_magnetic)();
#ifdef ENABLE_LIBXC
    if(dft_needs_meta()) {
        extern void FSYM(dftbrhs)(real *,real *,integer *,integer *);
        real *matrix=calloc(3*inforb_.n2basx,sizeof(real));
        if(!matrix)dalton_quit("No memory for London XC matrix.");
        FSYM(dftbrhs)(matrix,work,lwork,iprint);
        daxpy_(&inforb_.n2basx,&ONER,matrix,&ONEI,fx,&ONEI);
        daxpy_(&inforb_.n2basx,&ONER,matrix+inforb_.n2basx,&ONEI,fy,&ONEI);
        daxpy_(&inforb_.n2basx,&ONER,matrix+2*inforb_.n2basx,&ONEI,fz,&ONEI);
        free(matrix);
        return;
    }
#endif
    integer new_lwork, xc_sz=3*inforb_.n2basx;

    xcmat    = work;
    dmat     = work + 3*inforb_.n2basx;
    new_work = work + 4*inforb_.n2basx;
    new_lwork = *lwork-4*inforb_.n2basx;
    if (new_lwork<0) stopit_("DFTLND"," ", lwork, lwork, 6, 1);
    cbdata[0].xc_orders = 2;
    cbdata[0].callback = (DftCallback)london_cb;
    cbdata[0].cb_data  = xcmat;
    dens.dmata = dmat;

    times(&starttm);
    FSYM(dftdns)(dmat, work, &new_lwork, iprint);
    dzero_(xcmat, &xc_sz);
    electrons = dft_integrate_ao(&dens, new_work, &new_lwork, iprint, 0, 0, 1,
				 cbdata, ELEMENTS(cbdata));
    /* dft_mol_grad_collect_info(work);                  NO-OP in serial */
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;
      fort_print("      Electrons: %f (%9.1g): LONDON evaluation time: %10.2f s",
                 electrons, (double)(electrons-(integer)(electrons+0.5)),
	         (double)(utm/(double)sysconf(_SC_CLK_TCK)));
    }

    /* post-transformation: dftdrv stage */
    /*output_(xcmat,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
      &inforb_.nbast, &inforb_.nbast, &ONEI, &priunt_.lupri); */

    for(i=0; i<inforb_.nbast; i++)
	for(j=0; j<i; j++) {
            real averag = 0.5*(xcmat[i+j*inforb_.nbast]-
			       xcmat[j+i*inforb_.nbast]);
            xcmat[i+j*inforb_.nbast] =  averag;
            xcmat[j+i*inforb_.nbast] = -averag;
	}

    if(DFTMAG_DEBUG) {
        fort_print("DFT LDN contribution (x direction)");
        outmat_(xcmat,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
        fort_print("DFT LDN contribution (y direction)");
        outmat_(xcmat+inforb_.n2basx,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
        fort_print("DFT LDN contribution (z direction)");
        outmat_(xcmat+2*inforb_.n2basx,&ONEI,&inforb_.nbast,&ONEI,
                &inforb_.nbast, &inforb_.nbast, &inforb_.nbast);
    }

    /* post-transformation: dftlnd stage */
    daxpy_(&inforb_.n2basx, &ONER,xcmat,                 &ONEI,fx,&ONEI);
    daxpy_(&inforb_.n2basx, &ONER,xcmat+inforb_.n2basx,  &ONEI,fy,&ONEI);
    daxpy_(&inforb_.n2basx, &ONER,xcmat+inforb_.n2basx*2,&ONEI,fz,&ONEI);
    if(DFTMAG_DEBUG) {
        fort_print("FX (x direction)");
        outmat_(fx,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
        fort_print("FY (y direction)");
        outmat_(fy,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
        fort_print("FZ (z direction)");
        outmat_(fz,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
    }

}


/* ================================================================== */
/* Open shell versions of the dft property evaluators                 */
/* ================================================================== */
/* ZR alpha/beta version */
typedef struct {
    real *ksma, *ksmb;
    real energy;
} DftKohnShamU;

#if defined(VAR_MPI)
/* dft_kohn_sham_ab_slave:
   this is a slave driver. It's task is to allocate memory needed by
   the main property evaluator (dft_kohn_shamab in this case) and call it.
*/
void
dft_kohn_shamab_slave(real* work, integer* lwork, integer* iprint)
{
    real* dmat = malloc(2*inforb_.n2basx*sizeof(real));
    real* ksm  = calloc(2*inforb_.n2basx,sizeof(real));
    real edfty;
    FSYM2(dft_kohn_shamab)(dmat, ksm, &edfty, work, lwork, iprint);
    free(dmat);
    free(ksm);
}

static __inline__ void
dft_kohn_shamab_sync_slaves(real* dmat)
{
    MPI_Bcast(dmat, 2*inforb_.n2basx,MPI_DOUBLE,
	      MASTER_NO, MPI_COMM_WORLD);
}

static __inline__ void
dft_kohn_shamab_collect_info(real*ksm, real* energy, real* work, integer lwork)
{
    real tmp = *energy;
    int sz = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &sz);
    if(sz<=1) return;

    sz = 2*inforb_.n2basx;
    integer sz_ftn = sz;
    CHECK_WRKMEM(sz,lwork);
    dcopy_(&sz_ftn, ksm, &ONEI, work, &ONEI);
    MPI_Reduce(work, ksm, sz, MPI_DOUBLE, MPI_SUM,
	       MASTER_NO, MPI_COMM_WORLD);
    MPI_Reduce(&tmp, energy,  1, MPI_DOUBLE, MPI_SUM,
	       MASTER_NO, MPI_COMM_WORLD);
}

#else /* VAR_MPI */
#define dft_kohn_shamab_sync_slaves(dmat)
#define dft_kohn_shamab_collect_info(myksm, ksm, energy,lwork)
#endif /* VAR_MPI */

static void kohn_shamab_prepare(FunDensProp *d, int order)
{
    if(order!=1)return;
    if(d->rhob<1e-20)d->rhob=1e-20;
    if(d->gradb<1e-20)d->gradb=1e-20;
    if(d->gradab<1e-20)d->gradab=1e-20;
}

static void
kohn_shamab_cb(DftGrid* grid, DftKohnShamU* exc)
{
    FunFirstFuncDrv drvs;
    integer isym, i, j;

#ifdef ENABLE_LIBXC
    if (grid->needtau) {
        DaltonXCMGGAIngredients density;
        DaltonXCMGGAResult r;
        int spin, axis;
        double w = grid->curr_weight;
        density.rho[0] = grid->dp.rhoa; density.rho[1] = grid->dp.rhob;
        density.tau[0] = grid->tau[0]; density.tau[1] = grid->tau[1];
        density.lapl[0] = grid->needlap ? grid->lapl[0] : 0;
        density.lapl[1] = grid->needlap ? grid->lapl[1] : 0;
        density.sigma[0] = grid->dp.grada*grid->dp.grada;
        density.sigma[1] = grid->dp.gradab;
        density.sigma[2] = grid->dp.gradb*grid->dp.gradb;
        r=*grid->xc_invariant;
        exc->energy += w*r.energy;
        for (spin = 0; spin < 2; ++spin) {
            real *matrix = spin ? exc->ksmb : exc->ksma;
            const real *g = spin ? grid->gradb : grid->grada;
            const real *other = spin ? grid->grada : grid->gradb;
            double v[3];
            for (axis = 0; axis < 3; ++axis)
                v[axis] = w*(4*r.first[spin ? 4 : 2]*g[axis]+2*r.first[3]*other[axis]);
            for (isym = 0; isym < inforb_.nsym; ++isym) {
                integer start = inforb_.ibas[isym], end = start+inforb_.nbas[isym];
                for (j = start; j < end; ++j)
                    for (i = start; i < end; ++i) {
                        double value = w*r.first[spin]*grid->atv[i]*grid->atv[j];
                        for (axis = 0; axis < 3; ++axis) {
                            const real *ao = grid->atv+(axis+1)*inforb_.nbast;
                            value += v[axis]*grid->atv[i]*ao[j] +
                                .5*w*r.first[5+spin]*ao[i]*ao[j];
                        }
                        if (grid->needlap) {
                            double li=grid->atv[4*inforb_.nbast+i]+grid->atv[7*inforb_.nbast+i]+grid->atv[9*inforb_.nbast+i];
                            double lj=grid->atv[4*inforb_.nbast+j]+grid->atv[7*inforb_.nbast+j]+grid->atv[9*inforb_.nbast+j];
                            value+=w*r.first[7+spin]*(li*grid->atv[j]+grid->atv[i]*lj);
                            for (axis=1;axis<=3;++axis)
                                value+=2*w*r.first[7+spin]*grid->atv[axis*inforb_.nbast+i]*grid->atv[axis*inforb_.nbast+j];
                        }
                        matrix[i+j*inforb_.nbast] += value;
                    }
            }
        }
        return;
    }
#endif
    drv1_clear(&drvs);
    exc->energy += dft_grid_energy(grid)*grid->curr_weight;
    if(grid->dp.rhob<1e-20) grid->dp.rhob = 1e-20;
    if(grid->dp.gradb<1e-20) grid->dp.gradb = 1e-20;
    if(grid->dp.gradab<1e-20) /* so small that we can ignore direction */
      grid->dp.gradab = 1e-20;
    dft_grid_first(grid,&drvs);
    if(isnan(drvs.df1000) || isnan(drvs.df0100) || isinf(drvs.df0100) ||
       isnan(drvs.df0010) || isnan(drvs.df0001) ||
       isnan(drvs.df00001)) {
      fort_print("AAA: %g %g %g %g %g => %g %g %g %g %g",
                 grid->dp.rhoa, grid->dp.grada,
                 grid->dp.rhob, grid->dp.gradb, grid->dp.gradab,
                 drvs.df1000, drvs.df0100, drvs.df0010, drvs.df0001,
                 drvs.df00001);
    }
    if(grid->dogga) {
	real *atvX = &grid->atv[inforb_.nbast];
	real *atvY = &grid->atv[inforb_.nbast*2];
	real *atvZ = &grid->atv[inforb_.nbast*3];
	real fxa, fya, fza, fxb, fyb, fzb;
        /* add epsilon to avoid division by zero */
        real grada = fabs(grid->dp.grada)>1e-40 ? grid->dp.grada : 1e-40;
        real gradb = fabs(grid->dp.gradb)>1e-40 ? grid->dp.gradb : 1e-40;
        /* alpha  */ 
	drvs.df0010 *= 2.0/grada;
	fxa = drvs.df0010*grid->grada[0]+2.0*drvs.df00001*grid->gradb[0];
	fya = drvs.df0010*grid->grada[1]+2.0*drvs.df00001*grid->gradb[1];
	fza = drvs.df0010*grid->grada[2]+2.0*drvs.df00001*grid->gradb[2];
        /*beta */
	drvs.df0001 *= 2.0/gradb;
	fxb = drvs.df0001*grid->gradb[0]+2.0*drvs.df00001*grid->grada[0];
	fyb = drvs.df0001*grid->gradb[1]+2.0*drvs.df00001*grid->grada[1];
	fzb = drvs.df0001*grid->gradb[2]+2.0*drvs.df00001*grid->grada[2];

	for(isym=0; isym<inforb_.nsym; isym++) {
	    integer istr = inforb_.ibas[isym];
	    integer iend = inforb_.ibas[isym]+inforb_.nbas[isym];
	    for(j=istr; j<iend; j++) { 
		real fca = drvs.df1000*grid->atv[j]
		    +fxa*atvX[j] + fya*atvY[j] + fza*atvZ[j];
                real fcb = drvs.df0100*grid->atv[j]
		    +fxb*atvX[j] + fyb*atvY[j] + fzb*atvZ[j];
                integer joff = j*inforb_.nbast;
                for(i=istr; i<iend; i++)  
                    exc->ksma[i+joff] += fca*grid->atv[i];
                for(i=istr; i<iend; i++)  
                    exc->ksmb[i+joff] += fcb*grid->atv[i];
            }
	}
    } else {   
        for(isym=0; isym<inforb_.nsym; isym++) {
            integer istr = inforb_.ibas[isym];
            integer iend = inforb_.ibas[isym]+inforb_.nbas[isym];
            for(j=istr; j<iend; j++) { 
                real gvxca = 2.0*drvs.df1000*grid->atv[j];
                real gvxcb = 2.0*drvs.df0100*grid->atv[j];
                integer joff = j*inforb_.nbast;
                for(i=istr; i<j; i++)  
                    exc->ksma[i+joff] += gvxca*grid->atv[i];
                exc->ksma[j+joff] += 0.5*gvxca*grid->atv[j];
                for(i=istr; i<j; i++)  
                    exc->ksmb[i+joff] += gvxcb*grid->atv[i];
                exc->ksmb[j+joff] += 0.5*gvxcb*grid->atv[j];
            }
        }
    } 
}


/* ZR alpha/beta version:
 * we require that dmata and dmatb are aligned consecutively in memory
 * in order to reduce the MPI latency penalty.
 */
void
FSYM2(dft_kohn_shamab)(real* dmat, real* ksm, real *edfty,
		       real* work, integer *lwork, integer* iprint)
{
    integer nbast2, i, j;
    DftCallbackData cbdata[1] = {{0}};
    DftKohnShamU res; /* res like result */
    DftDensity dens = { dft_dens_unrestricted, NULL, NULL };
    struct tms starttm, endtm; clock_t utm;
    real electrons, exp_el = 2.0*inforb_.nrhft+inforb_.nasht;
    integer sz;

    /* WARNING: NO work MAY BE done before syncing slaves! */
    dft_wake_slaves((DFTPropEvalMaster)FSYM2(dft_kohn_shamab));/* NO-OP in serial */
    dft_kohn_shamab_sync_slaves(dmat);                   /* NO-OP in serial */

    dens.dmata = dmat; dens.dmatb = dmat + inforb_.n2basx;
    nbast2   = inforb_.nbast*inforb_.nbast;
    res.ksma = calloc(2*nbast2, sizeof(real));
    res.ksmb = res.ksma + nbast2;
    cbdata[0].xc_orders = dft_needs_meta() ? 2 : 3;
    cbdata[0].xc_prepare = kohn_shamab_prepare;
    cbdata[0].callback = (DftCallback)kohn_shamab_cb;
    cbdata[0].cb_data  = &res;

    times(&starttm);
    res.energy = 0.0;
    electrons = dft_integrate_ao(&dens, work, lwork, iprint, 0, 0, 0,
                                 cbdata, ELEMENTS(cbdata));
    dft_kohn_shamab_collect_info(res.ksma, &res.energy, work, *lwork);

    for(i=0; i<inforb_.nbast; i++) {
	integer ioff = i*inforb_.nbast;
	for(j=0; j<i; j++) {
	    integer joff = j*inforb_.nbast;
	    real averag = 0.5*(res.ksma[i+joff] + res.ksma[j+ioff]);
	    res.ksma[i+joff] = res.ksma[j+ioff] = averag;
            averag = 0.5*(res.ksmb[i+joff] + res.ksmb[j+ioff]);    
            res.ksmb[i+joff] = res.ksmb[j+ioff] = averag; 
	}
    }
    *edfty=res.energy;
    sz = 2*inforb_.n2basx;
    daxpy_(&sz, &ONER, res.ksma, &ONEI, ksm, &ONEI);

    free(res.ksma);
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;
      fort_print("      Electrons: %11.7f %9.1g: Energy %f KS time: %9.1f s",
                 electrons, (electrons-exp_el)/exp_el,
                 res.energy, utm/(double)sysconf(_SC_CLK_TCK));
    }
}

/* =================================================================== */
typedef struct {
    real* dmata, *dmatb, *kappaa, *kappab, *resa, *resb;
    real* dtgaoa, *dtgaob;
    integer trplet, ksymop;
} LinRespDataab;


#if defined(VAR_MPI)
void
dft_lin_respab_slave(real* work, integer* lwork, integer* iprint)
{
    real *fmat = calloc(2*inforb_.n2orbx,sizeof(real));            /* OUT */
    real *cmo  = malloc(inforb_.norbt*inforb_.nbast*sizeof(real)); /* IN  */
    real *zymat= malloc(2*inforb_.n2orbx*sizeof(real));            /* IN  */
    integer trplet;                         /* IN: will be synced from master */
    integer ksymop;                         /* IN: will be synced from master */
    FSYM2(dft_lin_respab)(fmat, fmat+inforb_.n2orbx, cmo, zymat, &trplet,
			  &ksymop, work, lwork, iprint);
    free(fmat);
    free(cmo);
    free(zymat); 
}

static __inline__ void
dft_lin_respab_collect_info(real* fmat, real*work, integer lwork)
{
    int sz = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &sz);
    if(sz<=1) return;

    sz = 2*inforb_.n2orbx; 
    integer sz_ftn =sz;
    CHECK_WRKMEM(sz,lwork);
    dcopy_(&sz_ftn, fmat, &ONEI, work, &ONEI);
    MPI_Reduce(work, fmat, sz, MPI_DOUBLE, MPI_SUM, 
	       MASTER_NO, MPI_COMM_WORLD);
}

#else  /* VAR_MPI */
#define dft_lin_respab_collect_info(fmat,work, lwork)
#endif /* VAR_MPI */


static void
compute_trans_rho(DftGrid* grid, LinRespDataab* data, real* rhowa, real* rhowb)
{
    dgemv_("N",&inforb_.nbast,&inforb_.nbast,&ONER,
	   data->kappaa,&inforb_.nbast,grid->atv,&ONEI,&ZEROR,
	   data->dtgaoa,&ONEI);
    *rhowa = ddot_(&inforb_.nbast,data->dtgaoa,&ONEI,grid->atv,&ONEI);
    dgemv_("N",&inforb_.nbast,&inforb_.nbast,&ONER,
	   data->kappab,&inforb_.nbast,grid->atv,&ONEI,&ZEROR,
	   data->dtgaob,&ONEI);
    *rhowb = ddot_(&inforb_.nbast,data->dtgaob,&ONEI,grid->atv,&ONEI);
}


/* lin_resp_cbab:
 * ZR alpa/beta version of the linear response evaluation routine.
 * triplet: hypotetical case of triplet excitations
 *          should work for general case....       */   
static void
lin_resp_cbab_gga(DftGrid* grid, LinRespDataab* data)
{
    /*    real b0a, b0b, b3a[3],b3b[3],gradab; */
    real rhowa,rhowb, gradwa[3], gradwb[3];  
    integer isym, i, j;
    integer jsym, istr, iend, jstr, jend, ioff;
    FunSecondFuncDrv vxc;    
    real zetaa, zetab, zetac; 
    real znva, rxa, rya, rza; 
    real znvb, rxb, ryb, rzb;
    real fac0, facr, facz;
    real ar, ab, arb, abw;
    real g0, gx, gy, gz;
    real a0, ax, ay, az;
    real *atvX = &grid->atv[inforb_.nbast];
    real *atvY = &grid->atv[inforb_.nbast*2];
    real *atvZ = &grid->atv[inforb_.nbast*3];

    compute_trans_rho(grid, data, &rhowa, &rhowb);
     if (data->trplet) rhowb = -rhowb; 
    /* gradwa evaluation */
    dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX, &inforb_.nbast,
           data->dtgaoa,&ONEI, &ZEROR, gradwa, &ONEI);
    dgemv_("T",&inforb_.nbast, &inforb_.nbast, &ONER, data->kappaa,
           &inforb_.nbast,grid->atv,&ONEI,&ZEROR,data->dtgaoa,&ONEI);
    dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX,
           &inforb_.nbast,data->dtgaoa,&ONEI,&ONER,gradwa,&ONEI);
    /* gradwb evaluation */ 
    dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX, &inforb_.nbast,
           data->dtgaob,&ONEI, &ZEROR, gradwb, &ONEI);
    dgemv_("T",&inforb_.nbast, &inforb_.nbast, &ONER, data->kappab,
           &inforb_.nbast,grid->atv,&ONEI,&ZEROR,data->dtgaob,&ONEI);
    dgemv_("T",&inforb_.nbast,&THREEI,&ONER,atvX,
           &inforb_.nbast,data->dtgaob,&ONEI,&ONER,gradwb,&ONEI); 
    if  (data->trplet) {
        gradwb[0]= -gradwb[0];
        gradwb[1]= -gradwb[1];
        gradwb[2]= -gradwb[2];
    }
    /* second derivatives calculation */
    drv2_clear(&vxc);
    dft_grid_second(grid,&vxc);
    /* alpha coeficients */
    /* add epsilon to avoid division by zero */
    znva = 1.0/(fabs(grid->dp.grada)>1e-40 ? grid->dp.grada : 1e-40);
    vxc.df0010 = znva*vxc.df0010; 
    rxa = znva*grid->grada[0];
    rya = znva*grid->grada[1];
    rza = znva*grid->grada[2];
    /* beta coeficients */
    znvb = 1.0/(fabs(grid->dp.gradb)>1e-40 ? grid->dp.gradb : 1e-40);
    vxc.df0001 = znvb*vxc.df0001; 
    rxb = znvb*grid->gradb[0];
    ryb = znvb*grid->gradb[1];
    rzb = znvb*grid->gradb[2]; 
    /* variations of functionals variables */
    zetaa = gradwa[0]*rxa + gradwa[1]*rya + gradwa[2]*rza;
    zetab = gradwb[0]*rxb + gradwb[1]*ryb + gradwb[2]*rzb;
    zetac = gradwa[0]*grid->gradb[0]+gradwa[1]*grid->gradb[1] + 
        gradwa[2]*grid->gradb[2]+gradwb[0]*grid->grada[0] +
        gradwb[1]*grid->grada[1]+gradwb[2]*grid->grada[2];  

    /* Derivatives can go in principle to infinity if evaluated at
     * inapriopriate points. Take precautions. */
    fac0 = vxc.df1010*zetaa+vxc.df1001*zetab +vxc.df10001*zetac;
    if(fabs(rhowa)>0) fac0 += vxc.df2000*rhowa;
    if(fabs(rhowa)>0) fac0 += vxc.df1100*rhowb;
    facr = vxc.df1010*rhowa+vxc.df0110*rhowb+vxc.df0020*zetaa
        +vxc.df0011*zetab
        +vxc.df00101*zetac;
    /* note: the mixed zetac derivatives not included in facr */ 
    facz = vxc.df10001*rhowa+vxc.df01001*rhowb
         + vxc.df00101*zetaa+vxc.df00011*zetab+vxc.df00002*zetac;
    /* note: the mixed zetac derivatives not included in facz */     
    for(isym=0; isym<inforb_.nsym; isym++) {
        istr = inforb_.ibas[isym];
        iend = inforb_.ibas[isym] + inforb_.nbas[isym];
        jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
        if (isym>=jsym) {
            jstr = inforb_.ibas[jsym];
            jend = inforb_.ibas[jsym] + inforb_.nbas[jsym];
            for(i=istr; i<iend; i++) {
                g0 = grid->atv[i];
                gx = atvX[i];
                gy = atvY[i];
                gz = atvZ[i];
                ioff = i*inforb_.nbast;
                for(j=min(i,jend); j>=jstr; j--) {
                    a0 = g0*grid->atv[j];
                    ax = gx*grid->atv[j] + g0*atvX[j];
                    ay = gy*grid->atv[j] + g0*atvY[j];
                    az = gz*grid->atv[j] + g0*atvZ[j];
                    ar = ax*rxa + ay*rya + az*rza;
                    ab = ax*gradwa[0]+ay*gradwa[1]+az*gradwa[2]-ar*zetaa;
                    arb = ax*grid->gradb[0]+ay*grid->gradb[1]+az*grid->gradb[2];  
                    abw = ax*gradwb[0]+ay*gradwb[1]+az*gradwb[2];
                    /* triplet: 
                       abw = -(ax*gradwb[0]+ay*gradwb[1]+az*gradwb[2]);  
                    */
                    data->resa[j+ioff] += 0.5*(fac0*a0+facr*ar+arb*facz+
                                               vxc.df0010*ab+abw*vxc.df00001);
                }
	    }
	}
    }           
    /* beta Fock contribution evaluation */
    fac0 = vxc.df0101*zetab+vxc.df0110*zetaa +vxc.df01001*zetac; 
    if(fabs(rhowb)>0) fac0 += vxc.df0200*rhowb;
    if(fabs(rhowa)>0) fac0 += vxc.df1100*rhowa;
    facr = vxc.df0101*rhowb+vxc.df1001*rhowa
        +vxc.df0002*zetab+vxc.df0011*zetaa+vxc.df00011*zetac;
    /* note: the mixed zetac derivatives not included in facr */
    facz = vxc.df10001*rhowa+vxc.df01001*rhowb
         + vxc.df00011*zetab+vxc.df00101*zetaa+vxc.df00002*zetac;
    /* note: the mixed zetac derivatives not included in facr */
    for(isym=0; isym<inforb_.nsym; isym++) {
        istr = inforb_.ibas[isym];
        iend = inforb_.ibas[isym] + inforb_.nbas[isym];
        jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
        if (isym>=jsym) {
            jstr = inforb_.ibas[jsym];
            jend = inforb_.ibas[jsym] + inforb_.nbas[jsym];
            for(i=istr; i<iend; i++) {
                g0 = grid->atv[i];
                gx = atvX[i];
                gy = atvY[i];
                gz = atvZ[i];
                ioff = i*inforb_.nbast;
                for(j=min(i,jend); j>=jstr; j--) {
                    a0 = g0*grid->atv[j];
                    ax = gx*grid->atv[j] + g0*atvX[j];
                    ay = gy*grid->atv[j] + g0*atvY[j];
                    az = gz*grid->atv[j] + g0*atvZ[j];
                    ar = ax*rxb + ay*ryb + az*rzb;
                    ab = ax*gradwb[0]+ay*gradwb[1]+az*gradwb[2]
                        -ar*zetab;
                    arb = ax*grid->grada[0]+ay*grid->grada[1]
                        +az*grid->grada[2];  
                    abw = ax*gradwa[0]+ay*gradwa[1]+az*gradwa[2];
                    data->resb[j+ioff] += 
                        0.5*(fac0*a0+facr*ar+arb*facz+
                             vxc.df0001*ab+abw*vxc.df00001); 
		}
	    }
	}
    }
}

/* lin_resp_cbab:
 * ZR alpa/beta version of the linear response evaluation routine.
 * triplet: hypotetical case of triplet excitations
 *          should work for general case....       */   
static void
lin_resp_cbab_nogga(DftGrid* grid, LinRespDataab* data)
{
    /*    real b0a, b0b, b3a[3],b3b[3],gradab; */
    real rhowa,rhowb;  
    integer isym, i, j;
    integer jsym, istr, iend, jstr, jend, ioff;
    FunSecondFuncDrv vxc;    
    real vt, gvi;

    compute_trans_rho(grid, data, &rhowa, &rhowb); 
    if (data->trplet) rhowb = -rhowb; 
    drv2_clear(&vxc);
    dft_grid_second(grid,&vxc);
    /* alpha Fock contribution */
    /* derivatives can in principle diverge, be cautious! */
    vt = 0;
    if(fabs(rhowa)>0) vt += 0.5*vxc.df2000*rhowa;
    if(fabs(rhowb)>0) vt += 0.5*vxc.df1100*rhowb;
    if(fabs(vt)>1e-15) {
        for(isym=0; isym<inforb_.nsym; isym++) {
            jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
            if(isym>=jsym) {
                istr = inforb_.ibas[isym];
                iend = inforb_.ibas[isym] + inforb_.nbas[isym];
                jstr = inforb_.ibas[jsym];
                jend = inforb_.ibas[jsym] + inforb_.nbas[jsym];
                for(i=istr; i<iend; i++) {
                    ioff = i*inforb_.nbast;
                    gvi = vt*grid->atv[i];
                    for(j=min(i,jend-1); j>=jstr; j--)
                        data->resa[j+ioff] += gvi*grid->atv[j];
                }
            }
        } 
    }
    /* beta Fock contribution */ 
    /* derivatives can in principle diverge, be cautious! */
    vt = 0;
    if(fabs(rhowb)>0) vt += 0.5*vxc.df0200*rhowb;
    if(fabs(rhowa)>0) vt += 0.5*vxc.df1100*rhowa;
    if(fabs(vt)>1e-15) {
        for(isym=0; isym<inforb_.nsym; isym++) {
            jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
            if(isym>=jsym) {
                istr = inforb_.ibas[isym];
                iend = inforb_.ibas[isym] + inforb_.nbas[isym];
                jstr = inforb_.ibas[jsym];
                jend = inforb_.ibas[jsym] + inforb_.nbas[jsym];
                for(i=istr; i<iend; i++) {
                    ioff = i*inforb_.nbast;
                    gvi = vt*grid->atv[i];
                    for(j=min(i,jend-1); j>=jstr; j--)
                        data->resb[j+ioff] += gvi*grid->atv[j];
                }
            }    
        }
    }
}

/* ZR linear response for open shell system:
   Evaluates DFT contributions:
   - core fock  matrix      i.e. FCONE
   - open shell fock matix  i.e  FVONE
 */

void
FSYM2(dft_lin_respab)(real* fmatc, real* fmato,  real *cmo, real *zymat, 
		      integer *trplet, integer *ksymop,
		      real* work, integer* lwork, integer* iprint)
{
    static const real DP5R = 0.5;
    static const real MONER = -1.0;
    real electrons = 13.0; 
    struct tms starttm, endtm; clock_t utm;
    LinRespDataab lr_data;
    DftCallbackData cbdata[1] = {{0}};
    integer i=1, j, ioff, joff, norbi, norbj;
    integer nvec1=1;
    real averag;
    real *fmata, *fmatb; 
    real *runit;
    DftDensity dens = { dft_dens_unrestricted, NULL, NULL };    
    integer isym, jsym;

#ifdef ENABLE_LIBXC
    if (selected_func == &LibxcFunctional) {
        FSYM2(dft_lin_respab_b)(&nvec1,fmatc,fmato,cmo,zymat,trplet,ksymop,work,lwork,iprint);
        return;
    }
#endif

    /* WARNING: NO work MAY BE done before syncing slaves! */
    dft_wake_slaves((DFTPropEvalMaster)FSYM2(dft_lin_respab)); /* NO-OP in serial */
    dft_lin_resp_sync_slaves(cmo,&nvec1,&zymat,trplet, ksymop,
                             &work, *lwork);              /* NO-OP in serial */

#ifdef ENABLE_LIBXC
    if (selected_func == &LibxcFunctional) dalton_libxc_require_response_order(2);
#endif
    times(&starttm);
    /* linear reponse data */
    dens.dmata = lr_data.dmata = malloc(inforb_.n2basx*sizeof(real));
    dens.dmatb = lr_data.dmatb = malloc(inforb_.n2basx*sizeof(real));
    lr_data.resa    = calloc(2*inforb_.n2basx,sizeof(real));
    lr_data.resb    = lr_data.resa + inforb_.n2basx; /* it's an alias only */
    lr_data.kappaa  = calloc(inforb_.n2basx,sizeof(real));
    lr_data.kappab  = calloc(inforb_.n2basx,sizeof(real));
    lr_data.dtgaoa  = malloc(inforb_.nbast *sizeof(real));  
    lr_data.dtgaob  = malloc(inforb_.nbast *sizeof(real)); 
    lr_data.trplet  = *trplet;
    lr_data.ksymop  = *ksymop;

    /* get alpha/beta densities and corresponding kappas */

    FSYM2(dft_get_ao_dens_matab)(cmo,lr_data.dmatb,lr_data.dmata,work,lwork);
    daxpy_(&inforb_.n2basx,&DP5R,lr_data.dmatb,&ONEI,lr_data.dmata,&ONEI);
    dscal_(&inforb_.n2basx,&DP5R,lr_data.dmatb,&ONEI);    
    runit=calloc(inforb_.n2ashx,sizeof(real));
    dunit_(runit,&inforb_.nasht);
    FSYM(deq27)(cmo,zymat,runit,lr_data.kappab,lr_data.kappaa,work,lwork); 
    dscal_(&inforb_.n2basx,&DP5R,lr_data.kappab,&ONEI);    
    free(runit);
    daxpy_(&inforb_.n2basx,&ONER,lr_data.kappab,&ONEI,lr_data.kappaa,&ONEI);
    
    cbdata[0].callback = 
        (DftCallback)(selected_func->is_gga() ? 
                      lin_resp_cbab_gga : lin_resp_cbab_nogga);
    cbdata[0].xc_orders = 4;
    cbdata[0].cb_data  = &lr_data;
    electrons = dft_integrate_ao(&dens,work, lwork, iprint, 0, 0, 0,
                                 cbdata,ELEMENTS(cbdata));

    dft_lin_respab_collect_info(lr_data.resa, work, *lwork);/*serial:NO-OP*/

    for(i=0; i<inforb_.nbast; i++) {
	ioff = i*inforb_.nbast;
	for(j=0; j<i; j++) {
	    joff = j*inforb_.nbast;
	    averag = lr_data.resa[i+joff] + lr_data.resa[j+ioff];
	    lr_data.resa[i+joff] = lr_data.resa[j+ioff] = averag;
            averag = lr_data.resb[i+joff] + lr_data.resb[j+ioff];
	    lr_data.resb[i+joff] = lr_data.resb[j+ioff] = averag;
	}
    }
    /*    fort_print("Ressa: ");
    output_(lr_data.resa,&ONEI,&inforb_.norbt,&ONEI,&inforb_.norbt,
    &inforb_.norbt, &inforb_.norbt, &ONEI, &priunt_.lupri);
    fort_print("Ressb");
    output_(lr_data.resb,&ONEI,&inforb_.norbt,&ONEI,&inforb_.norbt,
    &inforb_.norbt, &inforb_.norbt, &ONEI, &priunt_.lupri); */

    fmata=calloc(inforb_.n2orbx,sizeof(real));
    fmatb=calloc(inforb_.n2orbx,sizeof(real));   
    for(isym=1; isym<=inforb_.nsym; isym++) {
	jsym  = inforb_.muld2h[lr_data.ksymop-1][isym-1];
        norbi = inforb_.norb[isym-1];
	norbj = inforb_.norb[jsym-1];
	if(norbi>0 && norbj>0)
	    FSYM(autpv)(&isym,&jsym,&cmo[inforb_.icmo[isym-1]],
		   &cmo[inforb_.icmo[jsym-1]], lr_data.resa,
		   inforb_.nbas,&inforb_.nbast,fmata,
		   inforb_.norb,&inforb_.norbt,
		   work, lwork);
    }   
    for(isym=1; isym<=inforb_.nsym; isym++) {
	jsym  = inforb_.muld2h[lr_data.ksymop-1][isym-1];
        norbi = inforb_.norb[isym-1];
	norbj = inforb_.norb[jsym-1];
	if(norbi>0 && norbj>0)
	    FSYM(autpv)(&isym,&jsym,&cmo[inforb_.icmo[isym-1]],
		   &cmo[inforb_.icmo[jsym-1]], lr_data.resb,
		   inforb_.nbas,&inforb_.nbast,fmatb,
		   inforb_.norb,&inforb_.norbt,
		   work, lwork);
    }    
    daxpy_(&inforb_.n2orbx,&TWOR,fmata,&ONEI,fmatc,&ONEI);
    if (inforb_.nasht > 0) {
        if (*trplet) {
             daxpy_(&inforb_.n2orbx,&MONER,fmatb,&ONEI,fmato,&ONEI);
        } else {
             daxpy_(&inforb_.n2orbx,&ONER,fmatb,&ONEI,fmato,&ONEI);
        }
       daxpy_(&inforb_.n2orbx,&MONER,fmata,&ONEI,fmato,&ONEI);
    }
    free(fmata);
    free(fmatb);
    free(lr_data.dmata);
    free(lr_data.dmatb);
    free(lr_data.resa);
    free(lr_data.kappaa);
    free(lr_data.kappab);
    free(lr_data.dtgaoa);
    free(lr_data.dtgaob);
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;  
      fort_print("      Electrons: %f(%9.1g): LR-DFT evaluation time: %9.1f s",
                 electrons, (double)(electrons-(integer)(electrons+0.5)),
                 utm/(double)sysconf(_SC_CLK_TCK));
    }
}

/* =================================================================== */
/*                    BLOCKED PROPERTY EVALUATORS                      */
/* =================================================================== */
static void
distribute_lda_bl(DftIntegratorBl *grid, integer bllen, integer blstart, integer blend,
                  real * RESTRICT tmp, real *RESTRICT dR,
                  real * RESTRICT excmat)
{
    integer isym, jbl, j, ibl, i, k;
    real * RESTRICT aos = grid->atv;

    for(isym=0; isym<grid->nsym; isym++) {
        integer (*RESTRICT blocks)[2] = BASBLOCK(grid,isym);
        integer bl_cnt = grid->bas_bl_cnt[isym];

        for(jbl=0; jbl<bl_cnt; jbl++)
            for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) { 
                integer joff = j*bllen;
                for(k=blstart; k<blend; k++)
                    tmp[k+joff] = aos[k+joff]*dR[k];
            }
    
        for(jbl=0; jbl<bl_cnt; jbl++) {
            for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) { 
                real *RESTRICT tmpj = tmp + j*bllen; /* jth orbital */
                real *RESTRICT e_jcol = excmat + j*inforb_.nbast;
                for(ibl=0; ibl<bl_cnt; ibl++) {
                    integer top = blocks[ibl][1] < j
                        ? blocks[ibl][1] : j; 
                    for(i=blocks[ibl][0]-1; i<top; i++) { 
                        real *RESTRICT aosi = aos + i*bllen; /* ith orbital */
                        for(k=blstart; k<blend; k++)
                            e_jcol[i] += aosi[k]*tmpj[k];
                    }
                }
                for(k=blstart; k<blend; k++)
                    e_jcol[j] += 0.5*aos[k+j*bllen]*tmpj[k];
            }
        }
    }
}

static void
distribute_gga_bl(DftIntegratorBl *grid, integer bllen, integer blstart, integer blend,
                  real * RESTRICT tmp, real *RESTRICT dR, real *RESTRICT dZ,
                  real * RESTRICT excmat)
{
    integer isym, jbl, j, ibl, i, k;
    real * RESTRICT aox = grid->atv+bllen*inforb_.nbast;
    real * RESTRICT aoy = grid->atv+bllen*inforb_.nbast*2;
    real * RESTRICT aoz = grid->atv+bllen*inforb_.nbast*3;
    real * RESTRICT aos = grid->atv;

    for(isym=0; isym<grid->nsym; isym++) {
        integer (*RESTRICT blocks)[2] = BASBLOCK(grid,isym);
        integer nblocks = grid->bas_bl_cnt[isym];
        for(jbl=0; jbl<nblocks; jbl++)
            for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) { 
                integer joff = j*bllen;
                for(k=0; k<bllen; k++)
                    tmp[k+joff] = 
                        dR[k]* aos[k+j*bllen] +
                        dZ[k]*(aox[k+j*bllen]*grid->g.rad.a[k][0]+
                               aoy[k+j*bllen]*grid->g.rad.a[k][1]+
                               aoz[k+j*bllen]*grid->g.rad.a[k][2]);
        }
        
        for(jbl=0; jbl<nblocks; jbl++) {
            for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) { 
                real *RESTRICT tmpj = tmp + j*bllen; /* jth orbital */
                real *RESTRICT e_jcol = excmat + j*inforb_.nbast;
                for(ibl=0; ibl<nblocks; ibl++) {
                    for(i=blocks[ibl][0]-1; i<blocks[ibl][1]; i++) { 
                        for(k=0; k<bllen; k++)
                            e_jcol[i] += aos[k+i*bllen]*tmpj[k];
                    }
                }
            }
        }
    }
}

/* =================================================================== */
/*                 blocked density and KS evaluation                   */
/* =================================================================== */

struct ks_data {
  real* excmat;
  real* dR;
  real* dZ;
  real energy;
};
#ifdef ENABLE_LIBXC
/* Invariant meta-GGA SCF contraction, shared by the restricted and spin-blocked
 * C drivers. DISTGGAB builds the nonsymmetric rho/gradient matrix, then the
 * driver averages it. Add the complete tau and Laplacian AO products. */
static void libxc_tau_block(DftIntegratorBl *grid, integer bllen,
                           integer start, integer end, real *energy,
                           real *matrix_a, real *matrix_b)
{
    enum { BLOCK = 64 };
    DaltonXCMGGAIngredients density[BLOCK];
    DaltonXCMGGAResult r[BLOCK];
    real coef[2][DFT_BLLEN][2], grad[2][DFT_BLLEN][3], vtau[2][DFT_BLLEN],vlapl[2][DFT_BLLEN];
    integer base, i, spin, axis, first = start+1, last = end, stride = 1;
    int nspin = grid->ndmat == 2 ? 2 : 1;
    extern void FSYM(distggab)(const integer *,const integer *,const integer *,
        const integer *,const integer *,const integer *,const real *,const real *,
        const real *,real *);
    extern void FSYM(disttaub)(const integer *,const integer *,const integer *,
        const integer *,const integer *,const integer *,const real *,const integer *,
        const real *,real *);
    extern void FSYM(distlaplkernel)(const integer *,const integer *,const integer *,
        const integer *,const integer *,const integer *,const integer *,const real *,const integer *,
        const real *,real *);
    for (base = start; base < end; base += BLOCK) {
        integer n = end-base < BLOCK ? end-base : BLOCK;
        for (i = 0; i < n; ++i) {
            integer p = base+i;
            const real *a = grid->ndmat == 2 ? grid->g.rad.a[p] : grid->g.grad[p];
            const real *b = grid->ndmat == 2 ? grid->g.rad.b[p] : a;
            double scale = grid->ndmat == 2 ? 1 : .5;
            density[i].rho[0] = scale*grid->r.rho[p];
            density[i].rho[1] = scale*(grid->ndmat == 2 ? grid->r.ho.b[p] : grid->r.rho[p]);
            density[i].tau[0] = scale*grid->tau[p];
            density[i].tau[1] = scale*grid->tau[p+(grid->ndmat == 2 ? DFT_BLLEN : 0)];
            density[i].lapl[0] = grid->needlap ? scale*grid->lapl[p] : 0;
            density[i].lapl[1] = grid->needlap ? scale*grid->lapl[p+(grid->ndmat == 2 ? DFT_BLLEN : 0)] : 0;
            density[i].sigma[0] = density[i].sigma[1] = density[i].sigma[2] = 0;
            for (axis = 0; axis < 3; ++axis) {
                density[i].sigma[0] += scale*scale*a[axis]*a[axis];
                density[i].sigma[1] += scale*scale*a[axis]*b[axis];
                density[i].sigma[2] += scale*scale*b[axis]*b[axis];
            }
        }
        if (dalton_libxc_evaluate_mgga(n,density,1,r) != DALTON_XC_OK)
            dalton_quit("LIBXC: blocked tau SCF evaluation failed.");
        for (i = 0; i < n; ++i) {
            integer p = base+i;
            double w = grid->weight[grid->curr_point+p];
            *energy += w*r[i].energy;
            for (spin = 0; spin < nspin; ++spin) {
                const real *g = grid->ndmat == 1 ? grid->g.grad[p] :
                    (spin ? grid->g.rad.b[p] : grid->g.rad.a[p]);
                const real *other = grid->ndmat == 1 ? g :
                    (spin ? grid->g.rad.a[p] : grid->g.rad.b[p]);
                double scale = grid->ndmat == 1 ? .5 : 1;
                coef[spin][p][0] = w*r[i].first[spin];
                coef[spin][p][1] = 1;
                vtau[spin][p] = .5*w*r[i].first[5+spin];
                vlapl[spin][p] = w*r[i].first[7+spin];
                for (axis = 0; axis < 3; ++axis)
                    grad[spin][p][axis] = scale*w*(4*r[i].first[spin ? 4 : 2]*g[axis] +
                                                                  2*r[i].first[3]*other[axis]);
            }
        }
    }
    for (spin = 0; spin < nspin; ++spin) {
        real *matrix = spin ? matrix_b : matrix_a;
        FSYM(distggab)(&bllen,grid->bas_bl_cnt,(const integer *)grid->basblocks,
            &grid->shl_bl_cnt,&first,&last,&coef[spin][0][0],grid->atv,&grad[spin][0][0],matrix);
        FSYM(disttaub)(&bllen,grid->bas_bl_cnt,(const integer *)grid->basblocks,
            &grid->shl_bl_cnt,&first,&last,vtau[spin],&stride,grid->atv,matrix);
        if (grid->needlap) FSYM(distlaplkernel)(&ONEI,&bllen,grid->bas_bl_cnt,
            (const integer *)grid->basblocks,&grid->shl_bl_cnt,&first,&last,
            vlapl[spin],&stride,grid->atv,matrix);
    }
}
#endif

static void
kohn_sham_cb_b_lda(DftIntegratorBl *grid, real * RESTRICT tmp,
                   integer bllen, integer blstart, integer blend,
                   struct ks_data* data)
{
    FirstDrv drvs; 
    integer i;
    real * RESTRICT excmat = data->excmat;
    real * RESTRICT dR     = data->dR;
    FunDensProp dp = { 0 };
    
    assert(grid->ntypso >0);

#ifdef ENABLE_LIBXC
    FunFirstFuncDrv batch_drv[DFT_BLLEN]; real batch_energy[DFT_BLLEN];
    if (selected_func==&LibxcFunctional) {
        dft_block_functional(grid,blstart,blend,0,NULL,0,batch_energy);
        dft_block_functional(grid,blstart,blend,1,batch_drv,sizeof(batch_drv[0]),NULL);
    }
#endif
    for(i=blstart; i<bllen; i++) {
        real weight = grid->weight[grid->curr_point+i];
        dp.rhoa = dp. rhob = 0.5*grid->r.rho[i];
        #ifdef ENABLE_LIBXC
        if (selected_func==&LibxcFunctional) {
            data->energy+=batch_energy[i-blstart]*weight;
            dftpot0_apply(&drvs,batch_drv+i-blstart,&dp);
        } else
#endif
        {
            data->energy += selected_func->func(&dp)*weight;
            dftpot0_(&drvs, &weight, &dp);
        }
        dR[i] = 2*drvs.fR;
    }

    distribute_lda_bl(grid, bllen, blstart, blend, tmp, dR, excmat);
}

static void
kohn_sham_cb_b_gga(DftIntegratorBl* grid, real * RESTRICT tmp, 
                   integer bllen, integer blstart, integer blend,
                   struct ks_data* data)
{
    FirstDrv drvs;
    integer i;
    real * RESTRICT excmat = data->excmat;
    real * RESTRICT dR = data->dR;
    real * RESTRICT dZ = data->dZ;
    FunDensProp dp = { 0 };

    assert(grid->ntypso >0);
#ifdef ENABLE_LIBXC
    if (grid->needtau) {
        libxc_tau_block(grid,bllen,blstart,blend,&data->energy,data->excmat,NULL);
        return;
    }
#endif

#ifdef ENABLE_LIBXC
    FunFirstFuncDrv batch_drv[DFT_BLLEN]; real batch_energy[DFT_BLLEN];
    if (selected_func==&LibxcFunctional) {
        dft_block_functional(grid,blstart,blend,0,NULL,0,batch_energy);
        dft_block_functional(grid,blstart,blend,1,batch_drv,sizeof(batch_drv[0]),NULL);
    }
#endif
    for(i=0; i<bllen; i++) {
        real weight = grid->weight[grid->curr_point+i];
        dp.grada = 0.5*sqrt(grid->g.grad[i][0]*grid->g.grad[i][0]+
                            grid->g.grad[i][1]*grid->g.grad[i][1]+
                            grid->g.grad[i][2]*grid->g.grad[i][2]);
        dp. rhoa = dp. rhob = 0.5*grid->r.rho[i];
        dp.gradb  = dp.grada;
        dp.gradab = dp.grada*dp.gradb;
        #ifdef ENABLE_LIBXC
        if (selected_func==&LibxcFunctional) {
            data->energy+=batch_energy[i-blstart]*weight;
            dftpot0_apply(&drvs,batch_drv+i-blstart,&dp);
        } else
#endif
        {
            data->energy += selected_func->func(&dp)*weight;
            dftpot0_(&drvs, &weight, &dp);
        }
        dR[i] = drvs.fR;
        dZ[i] = drvs.fZ/dp.grada;
    }

    distribute_gga_bl(grid, bllen, blstart, blend, tmp, dR, dZ, excmat);
}

/* dft_kohn_sham:
   compute Fock matrix ksm corresponding to given density matrix dmat.
   fast version - uses memory bandwidth-efficient algorithm.
*/
void
FSYM2(dft_kohn_shamf)(real* dmat, real* ksm, real* edfty,
		      real* work, integer *lwork, integer* iprint)
{
    integer nbast2, i, j;
    struct tms starttm, endtm; clock_t utm;
    real electrons;
    struct ks_data ds;

    nbast2   = inforb_.nbast*inforb_.nbast;
    ds.excmat = calloc(nbast2, sizeof(real));
    ds.dR     = dal_malloc(DFT_BLLEN*sizeof(real));
    ds.dZ     = dal_malloc(DFT_BLLEN*sizeof(real));
        
    times(&starttm);
    ds.energy = 0.0;

    electrons = dft_integrate_ao_bl(1, dmat, work, lwork, iprint, 0,
                                    (DftBlockCallback)
                                    (selected_func->is_gga() ?
                                    kohn_sham_cb_b_gga : kohn_sham_cb_b_lda),
                                    &ds);

    for(i=0; i<inforb_.nbast; i++) {
	integer ioff = i*inforb_.nbast;
	for(j=0; j<i; j++) {
	    integer joff = j*inforb_.nbast;
	    real averag = 0.5*(ds.excmat[i+joff] + ds.excmat[j+ioff]);
	    ds.excmat[i+joff] = ds.excmat[j+ioff] = averag;
	}
    }

    *edfty=ds.energy;
    daxpy_(&inforb_.n2basx, &ONER, ds.excmat, &ONEI, ksm, &ONEI);
    if(KOHNSH_DEBUG) {
        fort_print("kohn sham matrix");
        outmat_(ds.excmat,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                &inforb_.nbast, &inforb_.nbast);
    }

    free(ds.excmat);
    free(ds.dR);
    free(ds.dZ);
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;
      fort_print("      Electrons: %11.7f %7.1g: Energy %f KS/B time: %9.1f s",
                 electrons, (electrons-2.0*inforb_.nrhft)/(2.0*inforb_.nrhft),
                 ds.energy, utm/(double)sysconf(_SC_CLK_TCK));
    }
}

/* ------------------------------------------------------------------- */
/* ------ blocked DFT LINEAR RESPONSE CONTRIBUTION EVALUATOR --------- */
/* ------------------------------------------------------------------- */

typedef struct {
    real* dmat, *kappa, *res;
    real* dtgao;
    real* vt; /* dimensioned [bllen] for LDA, [bllen][4] for GGA */
    integer trplet, ksymop;
    integer vecs_in_batch;
} LinRespBlData;

#ifdef ENABLE_LIBXC
/* Arbitrary TOTAL imaginary AO density, including the occupied--occupied
 * overlap connection which cannot be represented by a DEQ27 orbital trial. */
typedef struct { integer nvec; real *q,*matrix; } MagneticAOData;
static void magnetic_ao_cb(DftIntegratorBl *grid,real *tmp,integer n,
    integer start,integer end,MagneticAOData *data)
{
    DaltonXCMGGAIngredients density[DFT_BLLEN];
    DaltonXCMGGAResult ground[DFT_BLLEN];
    real current[3*DFT_BLLEN],potential[3*DFT_BLLEN];
    int *active=calloc(inforb_.nbast,sizeof(*active));
    if(!active)dalton_quit("No memory for magnetic AO response.");
    dft_block_invariants(grid,start,end,density);
    if(dalton_libxc_evaluate_mgga(end-start,density,1,ground)!=DALTON_XC_OK)
        dalton_quit("LIBXC magnetic AO ground evaluation failed.");
    for(integer b=0;b<grid->bas_bl_cnt[0];++b)
        for(integer i=BASBLOCK(grid,0)[b][0]-1;i<BASBLOCK(grid,0)[b][1];++i)active[i]=1;
    for(integer v=0;v<data->nvec;++v) {
        dalton_current(n,inforb_.nbast,active,grid->atv,data->q+v*inforb_.n2basx,current);
        memset(potential,0,sizeof(potential));
        for(integer p=start;p<end;++p) {
            real cc=grid->weight[grid->curr_point+p]*
                dalton_dobson_coefficient(grid->r.rho[p],
                    .5*(ground[p-start].first[5]+ground[p-start].first[6]));
            for(int a=0;a<3;++a)potential[3*p+a]=cc*current[3*p+a];
        }
        dalton_current_adjoint(n,inforb_.nbast,active,grid->atv,potential,
            data->matrix+v*inforb_.n2basx);
    }
    free(active);
}
/* Apply the full spin potential to supplied AO density derivatives. */
void FSYM(dft_mag_current_ao)(integer *nvec,real *cmo,real *q,real *matrix,
    real *scale,real *work,integer *lwork,integer *iprint)
{
    extern void FSYM(dft_require_magnetic)(void);
    MagneticAOData data;
    real *dm=dal_malloc(inforb_.n2basx*sizeof(real));
    dft_wake_slaves((DFTPropEvalMaster)FSYM(dft_mag_current_ao));
#ifdef VAR_MPI
    FSYM(dftlrsync)();
    MPI_Bcast(nvec,1,fortran_MPI_INT,MASTER_NO,MPI_COMM_WORLD);
    MPI_Bcast(scale,1,MPI_DOUBLE,MASTER_NO,MPI_COMM_WORLD);
#endif
    FSYM(dft_require_magnetic)();
    data.nvec=*nvec;
    integer size=*nvec*inforb_.n2basx;
    data.q=dal_malloc(size*sizeof(real));data.matrix=calloc(size,sizeof(real));
    if(!data.matrix)dalton_quit("No memory for magnetic AO kernel.");
    if(cmo) {
        FSYM2(dft_get_ao_dens_mat)(cmo,dm,work,lwork);
        for(integer i=0;i<size;++i)data.q[i]=*scale*q[i];
    }
#ifdef VAR_MPI
    MPI_Bcast(dm,inforb_.n2basx,MPI_DOUBLE,MASTER_NO,MPI_COMM_WORLD);
    MPI_Bcast(data.q,size,MPI_DOUBLE,MASTER_NO,MPI_COMM_WORLD);
#endif
    dft_integrate_ao_bl(1,dm,work,lwork,iprint,0,
        (DftBlockCallback)magnetic_ao_cb,&data);
    dft_lin_resp_collect_info(*nvec,data.matrix,work,*lwork);
    if(matrix)daxpy_(&size,&ONER,data.matrix,&ONEI,matrix,&ONEI);
    free(dm);free(data.q);free(data.matrix);
}
void dft_mag_current_ao_slave(real *work,integer *lwork,integer *iprint)
{
    integer nvec=0;real scale=0;
    FSYM(dft_mag_current_ao)(&nvec,NULL,NULL,NULL,&scale,work,lwork,iprint);
}
#endif

/* Helpers for the blocked linear-response callbacks (Dec 2026).
   The AO pair distribution excmat(j,i) += sum_k aos(k,j)*tmp(k,i) is done
   with one DGEMM over the AOs that are active for this block of grid
   points, instead of one ddot per (i,j) pair. */
typedef struct {
    integer *idxi, *idxj; /* active AO indices (0-based) */
    real *aoc;            /* [bllen][nj] gathered AO values */
    real *res;            /* [nj][ni] DGEMM result */
} LrDistWork;

static void
lr_dist_work_init(LrDistWork *w, integer bllen)
{
    integer nbast = inforb_.nbast;
    w->idxi = dal_malloc(2*nbast*sizeof(integer));
    w->idxj = w->idxi + nbast;
    w->aoc  = dal_malloc(bllen*nbast*sizeof(real));
    w->res  = dal_malloc(nbast*nbast*sizeof(real));
}

static void
lr_dist_work_free(LrDistWork *w)
{
    free(w->idxi); free(w->aoc); free(w->res);
}

static integer
lr_active_aos(DftIntegratorBl* grid, integer isym, integer *idx)
{
    integer (*RESTRICT blocks)[2] = BASBLOCK(grid,isym);
    integer bl, i, n = 0;
    for(bl=0; bl<grid->bas_bl_cnt[isym]; bl++)
        for(i=blocks[bl][0]-1; i<blocks[bl][1]; i++)
            idx[n++] = i;
    return n;
}

/* res(a,b) = sum_{k=blstart}^{blend-1} aos(k,idxj[a]) * tmp(k,b),
   where tmp holds ni columns of length bllen. */
static void
lr_dist_dgemm(LrDistWork *w, const real *aos, const real *tmp,
              integer ni, integer nj,
              integer bllen, integer blstart, integer blend)
{
    integer a, k, klen = blend-blstart;
    for(a=0; a<nj; a++) {
        const real *RESTRICT src = aos + w->idxj[a]*bllen;
        real *RESTRICT dst = w->aoc + a*bllen;
        for(k=blstart; k<blend; k++) dst[k] = src[k];
    }
    dgemm_("T", "N", &nj, &ni, &klen, &ONER, w->aoc+blstart, &bllen,
           tmp+blstart, &bllen, &ZEROR, w->res, &nj);
}

static void
lin_resp_cb_b_lda(DftIntegratorBl* grid, real * RESTRICT tmp,
                  integer bllen, integer blstart, integer blend,
                  LinRespBlData* data)
{
    real * RESTRICT aos = grid->atv;
    real * RESTRICT excmat = data->res;
    real (* RESTRICT vt) = data->vt; /* [bllen][4] */
    integer ibl, i, jbl, j, k, isym, ivec;
    FunDensProp dp = { 0 };
    integer blen = bllen;


#ifdef ENABLE_LIBXC
    SecondDrv batch_vxc[DFT_BLLEN] = {{0}};
    if (selected_func==&LibxcFunctional) {
        FunDensProp density[DFT_BLLEN];
        integer count=blend-blstart;
        dft_block_density(grid,blstart,blend,density);
        FSYM(dftpot1_block)(&count,density,grid->weight+grid->curr_point+blstart,
                            &data->trplet,batch_vxc);
    }
#endif
    LrDistWork w;
    lr_dist_work_init(&w, bllen);
    for(ivec=0; ivec<data->vecs_in_batch; ivec++) {
        /* compute vector of transformed densities vt */
        FSYM2(getexp_blocked_lda)(&data->ksymop, data->kappa + ivec*inforb_.n2basx,
                                  grid->atv, grid->bas_bl_cnt, grid->basblocks,
                                  &grid->shl_bl_cnt, tmp, &blen, vt);

        for(i=blstart; i<blend; i++) {
            SecondDrv vxc;
            real weight = grid->weight[grid->curr_point+i];
            dp.rhoa = dp.rhob = 0.5*grid->r.rho[i];
            #ifdef ENABLE_LIBXC
            if (selected_func==&LibxcFunctional) vxc=batch_vxc[i-blstart];
            else
#endif
            dftpot1_(&vxc, &weight, &dp, &data->trplet);
            vt[i] = vxc.fRR*vt[i]*2;
        }

        for(isym=0; isym<grid->nsym; isym++) {
            integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
            integer ni, nj, a, b;
            real *RESTRICT exv = excmat + ivec*inforb_.n2basx;
            if (isym<jsym) continue;
            ni = lr_active_aos(grid, isym, w.idxi);
            nj = lr_active_aos(grid, jsym, w.idxj);
            if (ni==0 || nj==0) continue;
            for(b=0; b<ni; b++) {
                const real *RESTRICT g0i = &aos[w.idxi[b]*bllen];
                real *RESTRICT tmpb = &tmp[b*bllen];
                for(k=blstart; k<blend; k++)
                    tmpb[k] = g0i[k]*vt[k];
            }
            lr_dist_dgemm(&w, aos, tmp, ni, nj, bllen, blstart, blend);
            /* lower triangle (j<i) plus half the diagonal, as before */
            for(b=0; b<ni; b++) {
                integer ii = w.idxi[b];
                integer ioff = ii*inforb_.nbast;
                for(a=0; a<nj; a++) {
                    integer jj = w.idxj[a];
                    if (jj<ii)
                        exv[jj+ioff] += w.res[a+b*nj];
                    else if (jj==ii)
                        exv[jj+ioff] += w.res[a+b*nj]*0.5;
                }
            }
        }
    }
    lr_dist_work_free(&w);
}

static void
lin_resp_cb_b_gga(DftIntegratorBl* grid, real * RESTRICT tmp,
                  integer bllen, integer blstart, integer blend,
                  LinRespBlData* data)
{
    integer ibl, i, jbl, j, k, isym, ivec;
    real (* RESTRICT vt3)[4] = (real(*)[4])data->vt; /* [bllen][4] */
    real * RESTRICT aos = grid->atv;
    real * RESTRICT aox = grid->atv+bllen*inforb_.nbast;
    real * RESTRICT aoy = grid->atv+bllen*inforb_.nbast*2;
    real * RESTRICT aoz = grid->atv+bllen*inforb_.nbast*3;
    real * RESTRICT excmat = data->res;
    FunDensProp dp = { 0 };
    integer blen = bllen;

#ifdef ENABLE_LIBXC
    if (grid->needtau) {
        DaltonXCMGGAIngredients density[DFT_BLLEN];
        DaltonXCMGGAResult ground[DFT_BLLEN];
        DaltonXCMGGASinglet compact[DFT_BLLEN];
        int magnetic=dft_magnetic_response();
        int singlet=!magnetic && !data->trplet && grid->ndmat==1 && dalton_libxc_mgga_singlet_available();
        dft_block_invariants(grid,blstart,blend,density);
        singlet=singlet && dalton_libxc_mgga_singlet_regular(blend-blstart,density);
        int status=singlet ? dalton_libxc_evaluate_mgga_singlet(blend-blstart,density,2,compact) :
            dalton_libxc_evaluate_mgga(blend-blstart,density,magnetic ? 1 : 2,ground);
        if (status!=DALTON_XC_OK)
            dalton_quit("LIBXC: response ground block failed.");

        if(magnetic) {
            int *active=calloc(inforb_.nbast,sizeof(*active));
            real current[3*DFT_BLLEN],potential[3*DFT_BLLEN];
            if(!active)dalton_quit("No memory for magnetic current block.");
            for(integer b=0;b<grid->bas_bl_cnt[0];++b)
                for(integer a=BASBLOCK(grid,0)[b][0]-1;a<BASBLOCK(grid,0)[b][1];++a)active[a]=1;
            for(ivec=0;ivec<data->vecs_in_batch;++ivec) {
                dalton_current(bllen,inforb_.nbast,active,grid->atv,
                    data->kappa+ivec*inforb_.n2basx,current);
                memset(potential,0,sizeof(potential));
                for(integer p=blstart;p<blend;++p) {
                    /* DEQ27 supplies a single-spin imaginary density.
                     * LRAO2MO supplies the remaining factor two in the
                     * physical imaginary potential. Electric response
                     * does not opt into this magnetic contract. */
                    real coefficient=.5*grid->weight[grid->curr_point+p]*
                        dalton_dobson_coefficient(.5*grid->r.rho[p],
                            .5*(ground[p-blstart].first[5]+ground[p-blstart].first[6]));
                    for(int a=0;a<3;++a)potential[3*p+a]=coefficient*current[3*p+a];
                }
                dalton_current_adjoint(bllen,inforb_.nbast,active,grid->atv,
                    potential,data->res+ivec*inforb_.n2basx);
            }
            free(active);
            return;
        }
        for (ivec=0;ivec<data->vecs_in_batch;++ivec)
            libxc_invariant_response_block(grid,tmp,bllen,blstart,blend,data->ksymop,
                data->trplet,data->kappa+ivec*inforb_.n2basx,NULL,
                data->res+ivec*inforb_.n2basx,NULL,singlet ? NULL : ground,singlet ? compact : NULL);
        return;
    }
#endif


#ifdef ENABLE_LIBXC
    SecondDrv batch_vxc[DFT_BLLEN] = {{0}};
    if (selected_func==&LibxcFunctional) {
        FunDensProp density[DFT_BLLEN];
        integer count=blend-blstart;
        dft_block_density(grid,blstart,blend,density);
        FSYM(dftpot1_block)(&count,density,grid->weight+grid->curr_point+blstart,
                            &data->trplet,batch_vxc);
    }
#endif
    LrDistWork w;
    lr_dist_work_init(&w, bllen);
    for(ivec=0; ivec<data->vecs_in_batch; ivec++) {
        /* compute vector of transformed densities and dens. gradients vt3 */
        FSYM2(getexp_blocked_gga)(&data->ksymop,data->kappa + ivec*inforb_.n2basx,
                                  grid->atv, grid->bas_bl_cnt,
                                  grid->basblocks, &grid->shl_bl_cnt, tmp,
				  &blen, vt3);
        for(i=blstart; i<blend; i++) {
            SecondDrv vxc;
            real facr, facg;
            real weight = grid->weight[grid->curr_point+i];
            real ngrad  = sqrt(grid->g.grad[i][0]*grid->g.grad[i][0]+
                               grid->g.grad[i][1]*grid->g.grad[i][1]+
                               grid->g.grad[i][2]*grid->g.grad[i][2]);
            real brg, brz, b0 = vt3[i][0];
            if(ngrad<1e-15|| grid->r.rho[i]<1e-15) {
                vt3[i][0] = vt3[i][1] = vt3[i][2] = vt3[i][3] = 0;
                continue;
            }
            brg = (vt3[i][1]*grid->g.grad[i][0] +
                   vt3[i][2]*grid->g.grad[i][1] +
                   vt3[i][3]*grid->g.grad[i][2]);
#ifdef ENABLE_LIBXC
            if (selected_func==&LibxcFunctional && !data->trplet && dalton_libxc_restricted_available()) {
                /* Direct total-sigma chain rule. The density row carries
                 * half the physical potential for this AO distributor;
                 * gradient rows carry its complete Cartesian variation. */
                vxc=batch_vxc[i-blstart];
                facr=4*(vxc.fRG*b0+2*vxc.fGG*brg);
                facg=4*vxc.fG;
                vt3[i][0]=vxc.fRR*b0+2*vxc.fRG*brg;
                for(integer axis=1;axis<4;++axis)
                    vt3[i][axis]=grid->g.grad[i][axis-1]*facr+facg*vt3[i][axis];
                continue;
            }
#endif
            brz = brg/ngrad;
            dp. rhoa = dp. rhob = 0.5*grid->r.rho[i];
            dp.grada = dp.gradb = 0.5*ngrad;
            dp.gradab = dp.grada*dp.gradb;
            #ifdef ENABLE_LIBXC
            if (selected_func==&LibxcFunctional) vxc=batch_vxc[i-blstart];
            else
#endif
            dftpot1_(&vxc, &weight, &dp, &data->trplet);
            facr = vxc.fRZ*b0 + (vxc.fZZ-vxc.fZ/ngrad)*brz + vxc.fZG*brg;
            facr = facr/ngrad + (vxc.fRG*b0+vxc.fZG*brz +vxc.fGG*brg);
            facg = vxc.fZ/ngrad + vxc.fG;
            vt3[i][0] = vxc.fRR*b0 + vxc.fRZ*brz+ vxc.fRG*brg;
            vt3[i][1] = (grid->g.grad[i][0]*facr + facg*vt3[i][1])*2;
            vt3[i][2] = (grid->g.grad[i][1]*facr + facg*vt3[i][2])*2;
            vt3[i][3] = (grid->g.grad[i][2]*facr + facg*vt3[i][3])*2;
        }

        for(isym=0; isym<grid->nsym; isym++) {
            integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
            integer ni, nj, a, b;
            real *RESTRICT exv = excmat + ivec*inforb_.n2basx;
            ni = lr_active_aos(grid, isym, w.idxi);
            nj = lr_active_aos(grid, jsym, w.idxj);
            if (ni==0 || nj==0) continue;
            for(b=0; b<ni; b++) {
                integer ii = w.idxi[b];
                const real *RESTRICT g0i = &aos[ii*bllen];
                const real *RESTRICT gxi = &aox[ii*bllen];
                const real *RESTRICT gyi = &aoy[ii*bllen];
                const real *RESTRICT gzi = &aoz[ii*bllen];
                real *RESTRICT tmpb = &tmp[b*bllen];
                for(k=blstart; k<blend; k++)
                    tmpb[k] = (vt3[k][0]*g0i[k] +
                               vt3[k][1]*gxi[k] +
                               vt3[k][2]*gyi[k] +
                               vt3[k][3]*gzi[k]);
            }
            lr_dist_dgemm(&w, aos, tmp, ni, nj, bllen, blstart, blend);
            for(b=0; b<ni; b++) {
                real *RESTRICT exi = exv + w.idxi[b]*inforb_.nbast;
                const real *RESTRICT resb = w.res + b*nj;
                for(a=0; a<nj; a++)
                    exi[w.idxj[a]] += resb[a];
            }
        }
    }
    lr_dist_work_free(&w);
}

/* dft_lin_respf_:
   Main Linear Response evaluator.
   FMAT(NORBT,NORBT,NOSIM) - result added to FMAT. Must not be referenced on slaves.
   cmo -const
   zymat(NORBT,NORBT,NOSIM) - const response vector.
   trplet - triplet excitation? (bool)
   NOSIM - number of simultaneously transformed response vectors.
*/
void
FSYM2(dft_lin_respf)(integer *nosim, real* fmat, real *cmo, real *zymat,
		     integer *trplet, integer *ksymop,
		     real* work, integer* lwork, integer* iprint)
{
    /* MAX_VEC determines the number of simultaneusly transformed
       vectors.  Set it to a small mumber (eg. 3) - the only operation
       that is saved is evaluation of orbitals and density and density
       gradients which is usually small compared to the time spent in
       actual vector transformation. Larger values will only increate
       memory utilization without positive impact on performance.
       FIXME: consider using work for this purpose.
       Dec 2026: raised from 5 to 12, so a typical batch of trial vectors
       (e.g. 5-6 roots) needs only one pass over the grid. Memory cost is
       2*N2BASX reals per vector. */
    static const integer MAX_VEC = 12;
    static const real DP5R = 0.5;
    struct tms starttm, endtm; clock_t utm;
    real electrons = 0;
    LinRespBlData lr_data; /* linear response data */
    real dummy;
    integer i, j, ivec, jvec;
    integer max_vecs;

    /* WARNING: NO work MAY BE done before syncing slaves! */
    dft_wake_slaves((DFTPropEvalMaster)FSYM2(dft_lin_respf)); /* NO-OP in serial */
    dft_lin_resp_sync_slaves(cmo,nosim,&zymat,trplet,ksymop,
                             &work, *lwork);              /* NO-OP in serial */

#ifdef ENABLE_LIBXC
    if (selected_func == &LibxcFunctional && dft_needs_meta() && *trplet)
        dalton_libxc_require_triplet(inforb_.nisht==1 ? 1 : 2,inforb_.nasht!=0);
    if (selected_func == &LibxcFunctional)
        dalton_libxc_require_response_order(dft_magnetic_response() && dft_needs_meta() ? 1 : 2);
#endif
    if(dft_magnetic_response() && dft_needs_meta()) {
        extern void FSYM(dft_require_magnetic)(void);
        FSYM(dft_require_magnetic)();
        if(*trplet)dalton_quit("LIBXC magnetic current response requires singlets.");
    }
    times(&starttm);
    max_vecs = *nosim>MAX_VEC ? MAX_VEC : *nosim;
    lr_data.dmat  = dal_malloc(inforb_.n2basx*sizeof(real));
    lr_data.res   = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
    lr_data.kappa = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
    lr_data.vt    = dal_malloc(DFT_BLLEN*4   *sizeof(real));
    lr_data.dtgao = dal_malloc(inforb_.nbast *sizeof(real));
    lr_data.trplet= *trplet;
    lr_data.ksymop= *ksymop;
    FSYM2(dft_get_ao_dens_mat)(cmo, lr_data.dmat, work, lwork);
    
    for(ivec=0; ivec<*nosim; ivec+=max_vecs) {
        integer sz;
        lr_data.vecs_in_batch = ivec + max_vecs > *nosim ? *nosim - ivec : max_vecs;
        sz = lr_data.vecs_in_batch * inforb_.n2basx;
        FSYM(dzero)(lr_data.kappa, &sz);
        for(jvec=0; jvec<lr_data.vecs_in_batch; jvec++){
            FSYM(deq27)(cmo,zymat+(ivec+jvec)*inforb_.n2orbx,&dummy,
                        lr_data.kappa+jvec*inforb_.n2basx, &dummy,work,lwork);
            dscal_(&inforb_.n2basx,&DP5R,lr_data.kappa+jvec*inforb_.n2basx,&ONEI);    
        }
        FSYM(dzero)(lr_data.res, &sz);
        electrons = dft_integrate_ao_bl(1, lr_data.dmat, work, lwork, iprint, 0,
                                        (DftBlockCallback)
                                        (selected_func->is_gga() ?
                                         lin_resp_cb_b_gga : lin_resp_cb_b_lda),
                                        &lr_data);
#ifdef VAR_MPI
        dft_lin_resp_collect_info(lr_data.vecs_in_batch,lr_data.res, work, *lwork);
	if(fmat == NULL)  /* The transformations below are done only by master. */
	    continue;
#endif
        if(DFTLR_DEBUG) {
            fort_print("AO Fock matrix contribution in dft_lin_respf");
            outmat_(lr_data.res,&ONEI,&inforb_.nbast,&ONEI,&inforb_.nbast,
                    &inforb_.nbast, &inforb_.nbast);
        }
        for(jvec=0; jvec<lr_data.vecs_in_batch; jvec++){
            for(i=0; i<inforb_.nbast; i++) {
                integer ioff = i*inforb_.nbast + jvec*inforb_.n2basx;
                for(j=0; j<i; j++) {
                    integer joff = j*inforb_.nbast + jvec*inforb_.n2basx;
                    real sign=dft_magnetic_response() && dft_needs_meta() ? -1 : 1;
                    real averag = 0.5*(lr_data.res[i+joff] +
                                       sign*lr_data.res[j+ioff]);
                    lr_data.res[i+joff] = averag;
                    lr_data.res[j+ioff] = sign*averag;
                }
            }
            /* transform to MO Fock matrix contribution  */
            FSYM(lrao2mo)(cmo, &lr_data.ksymop, lr_data.res+jvec*inforb_.n2basx,
                          fmat+(ivec+jvec)*inforb_.n2orbx, work, lwork);
        }
        if(DFTLR_DEBUG) {
            fort_print("MO Fock matrix contribution in dft_lin_resp");
            outmat_(fmat,&ONEI,&inforb_.norbt,&ONEI,&inforb_.norbt,
                    &inforb_.norbt, &inforb_.norbt);
        }
    }

    free(lr_data.dmat);
    free(lr_data.res);
    free(lr_data.kappa);
    free(lr_data.vt);
    free(lr_data.dtgao);
    if (*iprint>0) {
      times(&endtm);
      utm = endtm.tms_utime-starttm.tms_utime;
      fort_print("      Electrons: %f(%9.3g): LR-DFT*%d evaluation time: %9.1f s",
                 electrons, (double)(electrons-(integer)(electrons+0.5)), *nosim,
                 utm/(double)sysconf(_SC_CLK_TCK));
    }
}

void
dft_lin_respf_slave(real* work, integer* lwork, integer* iprint)
{
    real *cmo  = malloc(inforb_.norbt*inforb_.nbast*sizeof(real)); /* IN  */
    integer trplet;                     /* IN: will be synced from master */
    integer ksymop, nosim;
    FSYM2(dft_lin_respf)(&nosim, NULL, cmo, NULL,
                         &trplet, &ksymop, work, lwork, iprint);
    free(cmo);
}


/*====================================================================*/
/*                     BLOCKED OPEN-SHELL CODE                        */
/*                   Z. Rinkevicius, June 2008                        */
/*====================================================================*/

/*                    Kohn-Sham evaluator                             */ 

struct ks_data_ab {
  real *ksma, *ksmb; 
  real energy;
  real *dRa; 
  real *dRb; 
  real (*dZa);  
  real (*dZb);  
  real (*dZab); 
  real *tmpa, *tmpb; 
};


#if defined(VAR_MPI)
void
dft_kohn_shamab_b_slave(real* work, integer* lwork, integer* iprint)
{
  real* dmat = malloc(2*inforb_.n2basx*sizeof(real));
  FSYM2(dft_kohn_shamab_b)(dmat, NULL, NULL, work, lwork, iprint);
  free(dmat);
}

extern void FSYM(dftintbcast)(void); 

void
dft_kohn_shamab_b_sync_slaves(real* dmat)
{
  FSYM(dftintbcast)();
  MPI_Bcast(dmat,  2*inforb_.n2basx,MPI_DOUBLE,
            MASTER_NO, MPI_COMM_WORLD);
}

static void
dft_kohn_shamab_b_collect(real *energy, real *ksm, real* work, integer lwork)
{
  real tmp = *energy;
  int sz = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &sz);
  if(sz <=1) return; 
  sz = 2*inforb_.n2basx;
  integer sz_ftn = sz;
  CHECK_WRKMEM(sz, lwork);
  dcopy_(&sz_ftn, ksm,&ONEI, work, &ONEI);
  MPI_Reduce(work, ksm, sz, MPI_DOUBLE, MPI_SUM,
             MASTER_NO, MPI_COMM_WORLD);
  MPI_Reduce(&tmp, energy,  1, MPI_DOUBLE, MPI_SUM,
             MASTER_NO, MPI_COMM_WORLD);
}
#endif

static void
distribute_lda_ab_bl(DftIntegratorBl *grid, integer bllen, integer blstart, integer blend,
                     real * RESTRICT tmpa,real * RESTRICT tmpb,
                     real *RESTRICT dRa, real *RESTRICT dRb,
                     real * RESTRICT exc_a, real * RESTRICT exc_b)
{
  integer isym, jbl, j, ibl, i, k;
  real * RESTRICT aos = grid->atv;

  for(isym=0; isym<grid->nsym; isym++) {
    integer (*RESTRICT blocks)[2] = BASBLOCK(grid,isym);
    integer bl_cnt = grid->bas_bl_cnt[isym];
      
    for(jbl=0; jbl<bl_cnt; jbl++)
      for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) {
        integer joff = j*bllen;
        real *RESTRICT e_jcola = exc_a+ j*inforb_.nbast;
        real *RESTRICT e_jcolb = exc_b+ j*inforb_.nbast;
        for(k=blstart; k<blend; k++) {
          tmpa[k] = aos[k+joff]*dRa[k];
          tmpb[k] = aos[k+joff]*dRb[k];
        }      
        for(ibl=0; ibl<bl_cnt; ibl++) {
                    integer top = blocks[ibl][1] < j
                      ? blocks[ibl][1] : j;
                    for(i=blocks[ibl][0]-1; i<top; i++) {
                      real *RESTRICT aosi = aos + i*bllen; /* ith orbital */
                      for(k=blstart; k<blend; k++) {
                        e_jcola[i] += aosi[k]*tmpa[k];
                        e_jcolb[i] += aosi[k]*tmpb[k];
                      }
                    }
        }
        for(k=blstart; k<blend; k++) {
          e_jcola[j] += 0.5*aos[k+j*bllen]*tmpa[k];
          e_jcolb[j] += 0.5*aos[k+j*bllen]*tmpb[k];
        }
      }
  }
}

static void
distribute_gga_ab_bl(DftIntegratorBl *grid, integer bllen, integer blstart, integer blend,
                     real * RESTRICT tmpa, real * RESTRICT tmpb,
                     real *RESTRICT dRa, real *RESTRICT dRb,
                     real *RESTRICT dZa, real *RESTRICT dZb,
                     real *RESTRICT dZab,
                     real * RESTRICT exc_a, real * RESTRICT exc_b)
{
  integer isym, jbl, j, ibl, i, k;
  real * RESTRICT aox = grid->atv+bllen*inforb_.nbast;
  real * RESTRICT aoy = grid->atv+bllen*inforb_.nbast*2;
  real * RESTRICT aoz = grid->atv+bllen*inforb_.nbast*3;
  real * RESTRICT aos = grid->atv;

  for(isym=0; isym<grid->nsym; isym++) {
    integer (*RESTRICT blocks)[2] = BASBLOCK(grid,isym);
    integer nblocks = grid->bas_bl_cnt[isym];
    for(jbl=0; jbl<nblocks; jbl++)
      for(j=blocks[jbl][0]-1; j<blocks[jbl][1]; j++) {
        integer joff = j*bllen;
        real *RESTRICT e_jcola = exc_a + j*inforb_.nbast;
        real *RESTRICT e_jcolb = exc_b + j*inforb_.nbast;
        for(k=blstart; k<blend; k++) {
          tmpa[k] =
            dRa[k]* aos[k+joff]+
            dZa[k]*(aox[k+joff]*grid->g.rad.a[k][0]+
                    aoy[k+joff]*grid->g.rad.a[k][1]+
                    aoz[k+joff]*grid->g.rad.a[k][2])+
            dZab[k]*(aox[k+joff]*grid->g.rad.b[k][0]+
                     aoy[k+joff]*grid->g.rad.b[k][1]+
                     aoz[k+joff]*grid->g.rad.b[k][2]);
          tmpb[k] =
            dRb[k]* aos[k+joff]+
            dZb[k]*(aox[k+joff]*grid->g.rad.b[k][0]+
                    aoy[k+joff]*grid->g.rad.b[k][1]+
                    aoz[k+joff]*grid->g.rad.b[k][2])+
            dZab[k]*(aox[k+joff]*grid->g.rad.a[k][0]+
                     aoy[k+joff]*grid->g.rad.a[k][1]+
                     aoz[k+joff]*grid->g.rad.a[k][2]);
        }
        for(ibl=0; ibl<nblocks; ibl++) {
          for(i=blocks[ibl][0]-1; i<blocks[ibl][1]; i++) {
            for(k=blstart; k<blend; k++) {
              e_jcola[i] += aos[k+i*bllen]*tmpa[k];
              e_jcolb[i] += aos[k+i*bllen]*tmpb[k];
            }
          }
        }
      }
  }
}

#ifdef ENABLE_LIBXC
static void libxc_kohn_shamab_block(DftIntegratorBl *grid, integer start,
                                  integer end, struct ks_data_ab *data, int gga)
{
    enum { BLOCK = 64 };
    FunDensProp density[BLOCK];
    DaltonXCResult result[BLOCK];
    integer base, i, n;
    for (base = start; base < end; base += n) {
        n = end-base < BLOCK ? end-base : BLOCK;
        memset(density, 0, sizeof(density));
        for (i = 0; i < n; ++i) {
            integer p = base+i;
            density[i].rhoa = grid->r.ho.a[p];
            density[i].rhob = grid->r.ho.b[p];
            if (gga) {
                const real *a = grid->g.rad.a[p], *b = grid->g.rad.b[p];
                density[i].grada = sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
                density[i].gradb = sqrt(b[0]*b[0]+b[1]*b[1]+b[2]*b[2]);
                density[i].gradab = a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
            }
        }
        if (dalton_libxc_evaluate((size_t)n, density, 1, result) != DALTON_XC_OK)
            dalton_quit("LIBXC: open-shell grid block evaluation failed.");
        for (i = 0; i < n; ++i) {
            integer p = base+i;
            real w = grid->weight[grid->curr_point+p];
            data->energy += w*result[i].energy;
            data->dRa[p] = (gga ? 1.0 : 2.0)*w*result[i].first[0];
            data->dRb[p] = (gga ? 1.0 : 2.0)*w*result[i].first[1];
            if (gga) {
                data->dZa[p] = 4*w*result[i].first[2];
                data->dZab[p] = 2*w*result[i].first[3];
                data->dZb[p] = 4*w*result[i].first[4];
            }
        }
    }
}
#endif

static void
kohn_shamab_cb_b_lda(DftIntegratorBl *grid, real * RESTRICT tmp,
                     integer bllen, integer blstart, integer blend,
                     struct ks_data_ab* data)
{

  FunFirstFuncDrv drvs;
  integer i;
  real * RESTRICT exc_a  = data->ksma;
  real * RESTRICT exc_b  = data->ksmb;
  real * RESTRICT dRa    = data->dRa;
  real * RESTRICT dRb    = data->dRb;
  FunDensProp dp = { 0 };

  assert(grid->ntypso >0);
#ifdef ENABLE_LIBXC
  if (selected_func == &LibxcFunctional)
    libxc_kohn_shamab_block(grid, blstart, blend, data, 0);
  else
#endif
  for(i=blstart; i<blend; i++) {
    real weight = grid->weight[grid->curr_point+i];
    dp.rhoa = grid->r.ho.a[i];
    dp.rhob = grid->r.ho.b[i];
    data->energy += selected_func->func(&dp)*weight;
    drv1_clear(&drvs);
    selected_func->first(&drvs, weight, &dp);
    dRa[i] = 2.0*drvs.df1000;
    dRb[i] = 2.0*drvs.df0100;
  }
  distribute_lda_ab_bl(grid, bllen, blstart, blend, data->tmpa, data->tmpb,
                       dRa, dRb,  exc_a, exc_b);
}

static void
kohn_shamab_cb_b_gga(DftIntegratorBl* grid, real * RESTRICT tmp,
                     integer bllen, integer blstart, integer blend,
                     struct ks_data_ab* data)
{
  FunFirstFuncDrv drvs;
  integer i;
  real * RESTRICT exc_a   = data->ksma;
  real * RESTRICT exc_b   = data->ksmb;
  real * RESTRICT dRa     = data->dRa;
  real * RESTRICT dRb     = data->dRb;
  real * RESTRICT dZa     = data->dZa;
  real * RESTRICT dZb     = data->dZb;
  real * RESTRICT dZab    = data->dZab;
  FunDensProp dp = { 0 };

  assert(grid->ntypso >0);
#ifdef ENABLE_LIBXC
    if (grid->needtau) {
        libxc_tau_block(grid,bllen,blstart,blend,&data->energy,data->ksma,data->ksmb);
        return;
    }
#endif
#ifdef ENABLE_LIBXC
  if (selected_func == &LibxcFunctional)
    libxc_kohn_shamab_block(grid, blstart, blend, data, 1);
  else
#endif
  for(i=blstart; i<blend; i++) {
    real weight = grid->weight[grid->curr_point+i];
    dp.rhoa = grid->r.ho.a[i];
    dp.rhob = grid->r.ho.b[i];
    dp.grada = sqrt(grid->g.rad.a [i][0]*grid->g.rad.a [i][0]+
                    grid->g.rad.a [i][1]*grid->g.rad.a [i][1]+
                    grid->g.rad.a [i][2]*grid->g.rad.a [i][2]);
    dp.grada = fabs(dp.grada)>1e-40 ? dp.grada : 1e-40;
    dp.gradb = sqrt(grid->g.rad.b [i][0]*grid->g.rad.b [i][0]+
                    grid->g.rad.b [i][1]*grid->g.rad.b [i][1]+
                    grid->g.rad.b [i][2]*grid->g.rad.b [i][2]);
    dp.gradb  = fabs(dp.gradb)>1e-40 ? dp.gradb : 1e-40;
    dp.gradab = grid->g.rad.a [i][0]*grid->g.rad.b [i][0]+
                grid->g.rad.a [i][1]*grid->g.rad.b [i][1]+
      grid->g.rad.a [i][2]*grid->g.rad.b [i][2];
    data->energy += selected_func->func(&dp)*weight;
    drv1_clear(&drvs);
    selected_func->first(&drvs, weight, &dp);
    dRa[i]    = drvs.df1000;
    dRb[i]    = drvs.df0100;
    dZa[i]    = 2.0*drvs.df0010/dp.grada;
    dZb[i]    = 2.0*drvs.df0001/dp.gradb;
    dZab[i]   = 2.0*drvs.df00001;
  }
  distribute_gga_ab_bl(grid, bllen, blstart, blend, data->tmpa, data->tmpb,
                       dRa, dRb, dZa, dZb, dZab, exc_a, exc_b);
}

void
FSYM2(dft_kohn_shamab_b)(real* dmat, real* ksm, real *edfty,
                         real* work, integer *lwork, integer* iprint)
{
  integer i, j;
  integer sz;
  struct ks_data_ab result; /* res like result */
  struct tms starttm, endtm; clock_t utm;
  real electrons, exp_el = 2.0*inforb_.nrhft+inforb_.nasht;
  
  /* parallel code insert */
#if defined(VAR_MPI)
  dft_wake_slaves((DFTPropEvalMaster)FSYM2(dft_kohn_shamab_b)); 
  dft_kohn_shamab_b_sync_slaves(dmat);
#endif  
  /* memory allocation */
  result.ksma = calloc(2*inforb_.n2basx, sizeof(real));
  result.ksmb = result.ksma + inforb_.n2basx;
  result.dRa     = dal_malloc(DFT_BLLEN*sizeof(real));
  result.dRb     = dal_malloc(DFT_BLLEN*sizeof(real));
  result.dZa     = dal_malloc(DFT_BLLEN*sizeof(real));
  result.dZb     = dal_malloc(DFT_BLLEN*sizeof(real));
  result.dZab    = dal_malloc(DFT_BLLEN*sizeof(real));
  result.tmpa    = dal_malloc(DFT_BLLEN*sizeof(real));
  result.tmpb    = dal_malloc(DFT_BLLEN*sizeof(real));
  result.energy = 0.0;
  /* start timer*/
  times(&starttm);
  /* integeration */
  electrons = dft_integrate_ao_bl(2, dmat, work, lwork, iprint, 0,
                                  (DftBlockCallback)(selected_func->is_gga() ?
						     kohn_shamab_cb_b_gga:kohn_shamab_cb_b_lda),
                                  &result);
  /* parallel code insert */
#if defined(VAR_MPI)
  /* collect data */
  dft_kohn_shamab_b_collect(&result.energy,result.ksma, work, *lwork);
  /* free memory and leave if slave*/
  if (edfty == NULL) {
    free(result.ksma);
    free(result.dRa);
    free(result.dRb);
    free(result.dZa);
    free(result.dZb);
    free(result.dZab);
    free(result.tmpa);
    free(result.tmpb);
    return;
  }; 
#endif 
  /* average Kohn-Sham matrices */
  for(i=0; i<inforb_.nbast; i++) {
    integer ioff = i*inforb_.nbast;
    for(j=0; j<i; j++) {
      integer joff = j*inforb_.nbast;
      real averag = 0.5*(result.ksma[i+joff] + result.ksma[j+ioff]);
      result.ksma[i+joff] = result.ksma[j+ioff] = averag;
      averag = 0.5*(result.ksmb[i+joff] + result.ksmb[j+ioff]);
      result.ksmb[i+joff] = result.ksmb[j+ioff] = averag;
    }
  }
  /* results */
  *edfty=result.energy;
  sz = 2*inforb_.n2basx;
  FSYM(daxpy)(&sz, &ONER, result.ksma, &ONEI, ksm, &ONEI);
  /* free memory */
  free(result.ksma);
  free(result.dRa);
  free(result.dRb);
  free(result.dZa);
  free(result.dZb);
  free(result.dZab);
  free(result.tmpa);
  free(result.tmpb);
  /* timings & print out*/
  if (*iprint>0) {
    times(&endtm);
    utm = endtm.tms_utime-starttm.tms_utime;
    fort_print("      Electrons: %11.7f %9.1g: Energy %f KS-AB/B time: %9.1f s",
               electrons, (electrons-exp_el)/exp_el,
               result.energy, utm/(double)sysconf(_SC_CLK_TCK));
  }
}

/* Linear response contribution evaluator */

typedef struct {
  real* dmata, *dmatb;
  real* kappa_a, *kappa_b;
  real* res_a, *res_b;
  real* dtgaoa, *dtgaob;
  real* rhowa, *rhowb;
  real* vta, *vtb;
  real* tmpa, *tmpb;
  integer trplet, ksymop, vecs_in_batch;
} LinResp_ab_BlData;


#if defined(VAR_MPI)
void
dft_lin_respab_b_slave(real* work, integer* lwork, integer* iprint)
{
  real *cmo  = malloc(inforb_.norbt*inforb_.nbast*sizeof(real)); 
  integer trplet;                    
  integer ksymop, nosim;
  FSYM2(dft_lin_respab_b)(&nosim, NULL, NULL, cmo, NULL,
			  &trplet, &ksymop, work, lwork, iprint);
  free(cmo);
}

static  void
dft_lin_respab_b_collect(integer nvec, real* fmata, real* fmatb,  real *work, integer lwork)
{
  int sz = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &sz);
  if(sz<=1) return;

  sz = nvec*inforb_.n2basx;
  integer sz_ftn =sz;
  if(sz>lwork) {
    CHECK_WRKMEM(inforb_.n2basx,lwork);
    for(sz=0; sz<nvec; sz++) {
      dcopy_(&inforb_.n2basx, fmata + sz*inforb_.n2basx,
             &ONEI, work, &ONEI);
      MPI_Reduce(work, fmata+sz*inforb_.n2basx, inforb_.n2basx,
                 MPI_DOUBLE, MPI_SUM, MASTER_NO, MPI_COMM_WORLD);
    }
    for(sz=0; sz<nvec; sz++) {
      dcopy_(&inforb_.n2basx, fmatb + sz*inforb_.n2basx,
             &ONEI, work, &ONEI);
      MPI_Reduce(work, fmatb+sz*inforb_.n2basx, inforb_.n2basx,
                 MPI_DOUBLE, MPI_SUM, MASTER_NO, MPI_COMM_WORLD);
    }
  } else {
    CHECK_WRKMEM(sz, lwork);
    dcopy_(&sz_ftn, fmata, &ONEI, work, &ONEI);
    MPI_Reduce(work, fmata, sz, MPI_DOUBLE, MPI_SUM,
               MASTER_NO, MPI_COMM_WORLD);
    dcopy_(&sz_ftn, fmatb, &ONEI, work, &ONEI);
    MPI_Reduce(work, fmatb, sz, MPI_DOUBLE, MPI_SUM,
               MASTER_NO, MPI_COMM_WORLD); 
  }
}
#endif 

static void
lin_resp_cb_b_lda_ab(DftIntegratorBl* grid, real * RESTRICT tmp,
		     integer bllen, integer blstart, integer blend,
		     LinResp_ab_BlData* data)
{
  static const real MONER = -1.0;
  real * RESTRICT aos = grid->atv;
  real * RESTRICT rhowa = data->rhowa;
  real * RESTRICT rhowb = data->rhowb;
  real * RESTRICT exc_a = data->res_a;
  real * RESTRICT exc_b = data->res_b;
  real * RESTRICT vta   = data->vta;
  real * RESTRICT vtb   = data->vtb;
  real * RESTRICT tmpa  = data->tmpa;
  real * RESTRICT tmpb  = data->tmpb;
  integer ibl, i, jbl, j, k, isym, ivec;
  integer bl_size = DFT_BLLEN;
  FunSecondFuncDrv vxc;
  FunDensProp dp = { 0 };
  integer blen = bllen;

    

#ifdef ENABLE_LIBXC
    FunSecondFuncDrv batch_drv[DFT_BLLEN];
    if (selected_func==&LibxcFunctional)
        dft_block_functional(grid,blstart,blend,2,batch_drv,sizeof(batch_drv[0]),NULL);
#endif
  for(ivec=0; ivec<data->vecs_in_batch; ivec++) {
    /* evaluate transformed densities */
    FSYM2(getexp_blocked_lda)(&data->ksymop, data->kappa_a + ivec*inforb_.n2basx,
			      grid->atv, grid->bas_bl_cnt, grid->basblocks,
			      &grid->shl_bl_cnt, tmp, &blen, rhowa);
    FSYM2(getexp_blocked_lda)(&data->ksymop, data->kappa_b + ivec*inforb_.n2basx,
			      grid->atv, grid->bas_bl_cnt, grid->basblocks,
			      &grid->shl_bl_cnt, tmp, &blen, rhowb);
    /* change sign if triplet response */
    if (data->trplet) FSYM(dscal)(&bl_size,&MONER,rhowb,&ONEI);
    for(i=blstart; i<blend; i++) {
      real weight = grid->weight[grid->curr_point+i];
      dp.rhoa = grid->r.ho.a[i];
      dp.rhob = grid->r.ho.b[i];
      drv2_clear(&vxc);
      #ifdef ENABLE_LIBXC
      if (selected_func==&LibxcFunctional) vxc=batch_drv[i-blstart];
      else
#endif
      selected_func->second(&vxc,weight,&dp);
      vta[i] = vxc.df2000*rhowa[i]+vxc.df1100*rhowb[i];
      vtb[i] = vxc.df0200*rhowb[i]+vxc.df1100*rhowa[i];
    }
    for(isym=0; isym<grid->nsym; isym++) {
      integer (*RESTRICT iblocks)[2] = BASBLOCK(grid,isym);
      integer ibl_cnt = grid->bas_bl_cnt[isym];
      for(ibl=0; ibl<ibl_cnt; ibl++)
	for(i=iblocks[ibl][0]-1; i<iblocks[ibl][1]; i++) {
	  integer ioff = i*bllen;
	  for(k=blstart; k<blend; k++){
	    tmpa[k+ioff] = aos[k+ioff]*vta[k];
	    tmpb[k+ioff] = aos[k+ioff]*vtb[k];
	  }
	}
      for(ibl=0; ibl<ibl_cnt; ibl++) {
	for(i=iblocks[ibl][0]-1; i<iblocks[ibl][1]; i++) {
	  integer ioff = i*inforb_.nbast + ivec*inforb_.n2basx;
	  integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
	  integer (*RESTRICT jblocks)[2] = BASBLOCK(grid,jsym);
	  integer jbl_cnt = grid->bas_bl_cnt[jsym];
	  real *RESTRICT tmpai = &tmpa[i*bllen];
	  real *RESTRICT tmpbi = &tmpb[i*bllen];
	  if (isym<jsym) continue;
	  for(jbl=0; jbl<jbl_cnt; jbl++) {
	    integer jtop = min(jblocks[jbl][1],i);
	    for(j=jblocks[jbl][0]-1; j<jtop; j++) {
	      for(k=blstart; k<blend; k++) {
		exc_a[j+ioff] += aos[k+j*bllen]*tmpai[k];
		exc_b[j+ioff] += aos[k+j*bllen]*tmpbi[k];
	      }
	    }
	  }
	  for(k=blstart; k<blend; k++) {
	    exc_a[i+ioff] += aos[k+i*bllen]*tmpai[k]*0.5;
	    exc_b[i+ioff] += aos[k+i*bllen]*tmpbi[k]*0.5;
	  }
	}
      }
    }
  }
}

static void
lin_resp_cb_b_gga_ab(DftIntegratorBl* grid, real * RESTRICT tmp,
		     integer bllen, integer blstart, integer blend,
		     LinResp_ab_BlData* data)
{
  static const real MONER = -1.0;
  integer ibl, i, jbl, j, k, isym, ivec;
  integer bl_size = 4*DFT_BLLEN;
  real * RESTRICT aos        = grid->atv;
  real * RESTRICT aox        = grid->atv+bllen*inforb_.nbast;
  real * RESTRICT aoy        = grid->atv+bllen*inforb_.nbast*2;
  real * RESTRICT aoz        = grid->atv+bllen*inforb_.nbast*3;
  real (* RESTRICT rhowa)[4] = (real(*)[4])data->rhowa;
  real (* RESTRICT rhowb)[4] = (real(*)[4])data->rhowb;
  real (* RESTRICT vt3a)[4]  = (real(*)[4])data->vta; 
  real (* RESTRICT vt3b)[4]  = (real(*)[4])data->vtb; 
  real * RESTRICT exc_a      = data->res_a;
  real * RESTRICT exc_b      = data->res_b;
  real * RESTRICT tmpa       = data->tmpa;
  real * RESTRICT tmpb       = data->tmpb;
  FunDensProp dp = { 0 };
  FunSecondFuncDrv vxc;
  real znva, znvb;
  real zetaa, zetab, zetac;
  real fac0a, fac0b;
  real facra, facrb, facg;
  integer blen = bllen;

#ifdef ENABLE_LIBXC
    if (selected_func == &LibxcFunctional) {
        DaltonXCMGGAIngredients density[DFT_BLLEN];
        DaltonXCMGGAResult ground[DFT_BLLEN];
        dft_block_invariants(grid,blstart,blend,density);
        if (dalton_libxc_evaluate_mgga(blend-blstart,density,2,ground)!=DALTON_XC_OK)
            dalton_quit("LIBXC: response ground block failed.");

        for (ivec=0;ivec<data->vecs_in_batch;++ivec)
            libxc_invariant_response_block(grid,tmp,bllen,blstart,blend,data->ksymop,
                data->trplet,data->kappa_a+ivec*inforb_.n2basx,
                data->kappa_b+ivec*inforb_.n2basx,
                data->res_a+ivec*inforb_.n2basx,data->res_b+ivec*inforb_.n2basx,ground,NULL);
        return;
    }
#endif

  for(ivec=0; ivec<data->vecs_in_batch; ivec++) {
    /* compute vector of transformed densities and dens. gradients */
    FSYM2(getexp_blocked_gga)(&data->ksymop,data->kappa_a + ivec*inforb_.n2basx,
			      grid->atv, grid->bas_bl_cnt,
			      grid->basblocks, &grid->shl_bl_cnt, tmp, &blen, rhowa);
    FSYM2(getexp_blocked_gga)(&data->ksymop,data->kappa_b + ivec*inforb_.n2basx,
			      grid->atv, grid->bas_bl_cnt,
			      grid->basblocks, &grid->shl_bl_cnt, tmp, &blen, rhowb); 
    if (data->trplet) FSYM(dscal)(&bl_size,&MONER,(real*)rhowb,&ONEI);
    for(i=blstart; i<blend; i++) {          
      /* Compute density parameters at grid point */
      real weight = grid->weight[grid->curr_point+i];
      dp.rhoa = grid->r.ho.a[i];
      dp.rhob = grid->r.ho.b[i];
      dp.grada = sqrt(grid->g.rad.a [i][0]*grid->g.rad.a [i][0]+
                            grid->g.rad.a [i][1]*grid->g.rad.a [i][1]+
		      grid->g.rad.a [i][2]*grid->g.rad.a [i][2]);
      dp.gradb = sqrt(grid->g.rad.b [i][0]*grid->g.rad.b [i][0]+
                            grid->g.rad.b [i][1]*grid->g.rad.b [i][1]+
		      grid->g.rad.b [i][2]*grid->g.rad.b [i][2]);
            dp.gradab = grid->g.rad.a [i][0]*grid->g.rad.b [i][0]+
                        grid->g.rad.a [i][1]*grid->g.rad.b [i][1]+
	      grid->g.rad.a [i][2]*grid->g.rad.b [i][2];
            if(dp.grada<1e-20 || dp.rhoa<1e-20 || dp.gradb<1e-20 || dp.rhob<1e-20) {
	      vt3a[i][0] = vt3a[i][1] = vt3a[i][2] = vt3a[i][3] = 0;
	      vt3b[i][0] = vt3b[i][1] = vt3b[i][2] = vt3b[i][3] = 0;
	      continue; 
            }  
            if(dp.grada<1e-20) dp.grada = 1e-20;
            if(dp.gradb<1e-20) dp.gradb = 1e-20;
            /* second derivatives calculation */
            drv2_clear(&vxc);
            selected_func->second(&vxc,weight,&dp);
            /* compute zetas */
            znva = 1.0/dp.grada;
            znvb = 1.0/dp.gradb;
            zetaa = rhowa[i][1]*grid->g.rad.a [i][0]+
                    rhowa[i][2]*grid->g.rad.a [i][1]+
	            rhowa[i][3]*grid->g.rad.a [i][2];
            zetaa = zetaa*znva;
            zetab = rhowb[i][1]*grid->g.rad.b [i][0]+
                    rhowb[i][2]*grid->g.rad.b [i][1]+
	            rhowb[i][3]*grid->g.rad.b [i][2];
            zetab = zetab*znvb;
            zetac = rhowa[i][1]*grid->g.rad.b [i][0]+
                    rhowa[i][2]*grid->g.rad.b [i][1]+
                    rhowa[i][3]*grid->g.rad.b [i][2]+
                    rhowb[i][1]*grid->g.rad.a [i][0]+
                    rhowb[i][2]*grid->g.rad.a [i][1]+
	            rhowb[i][3]*grid->g.rad.a [i][2];
	    /* rhoa and rhob dependent prefactors */
            fac0a = vxc.df2000*rhowa[i][0]+vxc.df1100*rhowb[i][0]+ 
	            vxc.df1010*zetaa+vxc.df1001*zetab+vxc.df10001*zetac;
            fac0b = vxc.df0200*rhowb[i][0]+vxc.df1100*rhowa[i][0]+
	            vxc.df0101*zetab+vxc.df0110*zetaa+vxc.df01001*zetac;
            vt3a[i][0] = 0.5*fac0a;      
            vt3b[i][0] = 0.5*fac0b;
            /* grada and gradb dependent prefactors*/ 
            facra = vxc.df1010*rhowa[i][0]+vxc.df0110*rhowb[i][0]+ 
	            vxc.df0020*zetaa+vxc.df0011*zetab+vxc.df00101*zetac;
            facrb = vxc.df0101*rhowb[i][0]+vxc.df1001*rhowa[i][0]+ 
	            vxc.df0002*zetab+vxc.df0011*zetaa+vxc.df00011*zetac;
            facra = facra*znva; 
            facrb = facrb*znvb;
            facg  = vxc.df10001*rhowa[i][0]+vxc.df01001*rhowb[i][0]+
	            vxc.df00101*zetaa+vxc.df00011*zetab+vxc.df00002*zetac;
            vt3a[i][1] = grid->g.rad.a[i][0]*facra+ 
                         grid->g.rad.b[i][0]*facg+ 
                         znva*vxc.df0010*rhowa[i][1]-
                         znva*znva*zetaa*vxc.df0010*grid->g.rad.a[i][0]+ 
	                 rhowb[i][1]*vxc.df00001; 
            vt3b[i][1] = grid->g.rad.b[i][0]*facrb+
                         grid->g.rad.a[i][0]*facg+ 
                         znvb*vxc.df0001*rhowb[i][1]-
                         znvb*znvb*zetab*vxc.df0001*grid->g.rad.b[i][0]+ 
	                 rhowa[i][1]*vxc.df00001; 
            vt3a[i][2] = grid->g.rad.a[i][1]*facra+
                         grid->g.rad.b[i][1]*facg+
                         znva*vxc.df0010*rhowa[i][2]- 
                         znva*znva*zetaa*vxc.df0010*grid->g.rad.a[i][1]+         
	                 rhowb[i][2]*vxc.df00001; 
            vt3b[i][2] = grid->g.rad.b[i][1]*facrb+
                         grid->g.rad.a[i][1]*facg+
                         znvb*vxc.df0001*rhowb[i][2]-
                         znvb*znvb*zetab*vxc.df0001*grid->g.rad.b[i][1]+
	                 rhowa[i][2]*vxc.df00001; 
            vt3a[i][3] = grid->g.rad.a[i][2]*facra+ 
                         grid->g.rad.b[i][2]*facg+ 
                         znva*vxc.df0010*rhowa[i][3]- 
                         znva*znva*zetaa*vxc.df0010*grid->g.rad.a[i][2]+
	                 rhowb[i][3]*vxc.df00001; 
            vt3b[i][3] = grid->g.rad.b[i][2]*facrb+
                         grid->g.rad.a[i][2]*facg+
                         znvb*vxc.df0001*rhowb[i][3]- 
                         znvb*znvb*zetab*vxc.df0001*grid->g.rad.b[i][2]+
	                 rhowa[i][3]*vxc.df00001;  
    }

 
    for(isym=0; isym<grid->nsym; isym++) {
      integer (*RESTRICT iblocks)[2] = BASBLOCK(grid,isym);
      integer ibl_cnt = grid->bas_bl_cnt[isym];

      for(ibl=0; ibl<ibl_cnt; ibl++) {
	for(i=iblocks[ibl][0]-1; i<iblocks[ibl][1]; i++) { 
	  real *RESTRICT g0i = &aos[i*bllen];
	  real *RESTRICT gxi = &aox[i*bllen];
	  real *RESTRICT gyi = &aoy[i*bllen];
	  real *RESTRICT gzi = &aoz[i*bllen];
	  integer ioff = i*inforb_.nbast + ivec*inforb_.n2basx;
	  integer jsym = inforb_.muld2h[data->ksymop-1][isym]-1;
	  integer (*RESTRICT jblocks)[2] = BASBLOCK(grid,jsym);
	  integer jbl_cnt = grid->bas_bl_cnt[jsym];
	  for(k=blstart; k<blend; k++) {
                      tmpa[k] = vt3a[k][0]*g0i[k]+
                                vt3a[k][1]*gxi[k]+
                                vt3a[k][2]*gyi[k]+
			        vt3a[k][3]*gzi[k]; 
                      tmpb[k] = vt3b[k][0]*g0i[k]+
                                vt3b[k][1]*gxi[k]+
                                vt3b[k][2]*gyi[k]+
		        	vt3b[k][3]*gzi[k];     
	  } 
	  for(jbl=0; jbl<jbl_cnt; jbl++) {
	    integer jtop = jblocks[jbl][1];
	    for(j=jblocks[jbl][0]-1; j<jtop; j++) { 
	      real *RESTRICT g0j = &aos[j*bllen];
	      real sa = 0;
	      real sb = 0;
	      for(k=blstart; k<blend; k++) {
		sa += g0j[k]*tmpa[k];
		sb += g0j[k]*tmpb[k];
	      }
	      exc_a[j+ioff] += sa;
	      exc_b[j+ioff] += sb; 
	    }
	  }
	}
      }
    }
  }
}


void
FSYM2(dft_lin_respab_b)(integer *nosim, real* fmatc, real* fmato, real *cmo,
			real *zymat, integer *trplet, integer *ksymop, real* work,
			integer* lwork, integer* iprint)
{
  static const integer MAX_VEC = 5;
  static const real DP5R  = 0.5;
  static const real MDP5R = -0.5;

  struct tms starttm, endtm; clock_t utm;
  real electrons = 0;
  LinResp_ab_BlData lr_data;
  real *runit;
  integer max_vecs;
  integer i, j, jvec, ivec;
  real averag;
  real * fmata, * fmatb;

  /* parallel code insert */
#if defined(VAR_MPI)
  dft_wake_slaves((DFTPropEvalMaster)FSYM2(dft_lin_respab_b)); 
  dft_lin_resp_sync_slaves(cmo,nosim,&zymat,trplet,ksymop,
			   &work, *lwork);             
#endif     

  /* start timer and allocate memory */ 
#ifdef ENABLE_LIBXC
  if (selected_func == &LibxcFunctional) dalton_libxc_require_response_order(2);
#endif
  times(&starttm);
  max_vecs = *nosim>MAX_VEC ? MAX_VEC : *nosim;
  lr_data.dmata   = dal_malloc(2*inforb_.n2basx*sizeof(real));
  lr_data.dmatb   = lr_data.dmata+inforb_.n2basx;
  lr_data.res_a   = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
  lr_data.res_b   = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
  lr_data.kappa_a = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
  lr_data.kappa_b = dal_malloc(inforb_.n2basx*sizeof(real)*max_vecs);
  lr_data.tmpa    = dal_malloc(inforb_.nbast*DFT_BLLEN*sizeof(real));
  lr_data.tmpb    = dal_malloc(inforb_.nbast*DFT_BLLEN*sizeof(real));
  if (selected_func->is_gga()) {
    lr_data.rhowa    = dal_malloc(DFT_BLLEN*4*sizeof(real));
    lr_data.rhowb    = dal_malloc(DFT_BLLEN*4*sizeof(real));
    lr_data.vta      = dal_malloc(4*DFT_BLLEN*sizeof(real));
    lr_data.vtb      = dal_malloc(4*DFT_BLLEN*sizeof(real));  
  } else {
    lr_data.rhowa    = dal_malloc(DFT_BLLEN*sizeof(real));
    lr_data.rhowb    = dal_malloc(DFT_BLLEN*sizeof(real));
    lr_data.vta      = dal_malloc(DFT_BLLEN*sizeof(real));
    lr_data.vtb      = dal_malloc(DFT_BLLEN*sizeof(real)); 
  }
  lr_data.dtgaoa  = dal_malloc(inforb_.nbast*sizeof(real));
  lr_data.dtgaob  = dal_malloc(inforb_.nbast*sizeof(real));
  lr_data.trplet= *trplet;
  lr_data.ksymop= *ksymop;
  /* get density in AO basis*/
  FSYM2(dft_get_ao_dens_matab)(cmo,lr_data.dmatb,lr_data.dmata,work,lwork);
  FSYM(daxpy)(&inforb_.n2basx,&DP5R,lr_data.dmatb,&ONEI,lr_data.dmata,&ONEI);
  FSYM(dscal)(&inforb_.n2basx,&DP5R,lr_data.dmatb,&ONEI);
  /* get active density in MO basis */
  runit=dal_malloc(inforb_.n2ashx*sizeof(real));
  FSYM(dunit)(runit,&inforb_.nasht);
  /* MO alpha, beta Vxc contributions */
  integer sz1 = max_vecs*inforb_.n2orbx;
  integer sz1_int= sz1;
  fmata=dal_malloc(sz1_int*sizeof(real));
  fmatb=dal_malloc(sz1_int*sizeof(real));
  for(ivec=0; ivec<*nosim; ivec+=max_vecs) {
    integer sz;
    lr_data.vecs_in_batch = ivec + max_vecs > *nosim ? *nosim - ivec : max_vecs;
    sz = lr_data.vecs_in_batch * inforb_.n2basx;
    FSYM(dzero)(lr_data.kappa_a, &sz);
    FSYM(dzero)(lr_data.kappa_b, &sz);
    for(jvec=0; jvec<lr_data.vecs_in_batch; jvec++)
      FSYM(deq27)(cmo,zymat+(ivec+jvec)*inforb_.n2orbx,runit,
		  lr_data.kappa_b+jvec*inforb_.n2basx,
		  lr_data.kappa_a+jvec*inforb_.n2basx,
		  work,lwork);
    dscal_(&sz,&DP5R,lr_data.kappa_b,&ONEI);    
    FSYM(daxpy)(&sz,&ONER,lr_data.kappa_b,&ONEI,lr_data.kappa_a,&ONEI);
    FSYM(dzero)(lr_data.res_a, &sz);
    FSYM(dzero)(lr_data.res_b, &sz);
    electrons = dft_integrate_ao_bl(2, lr_data.dmata, work, lwork, iprint, 0,
				    (DftBlockCallback)(selected_func->is_gga() ?
				    lin_resp_cb_b_gga_ab : lin_resp_cb_b_lda_ab),
				    &lr_data);
#ifdef VAR_MPI
    dft_lin_respab_b_collect(lr_data.vecs_in_batch, lr_data.res_a, lr_data.res_b, work, *lwork);
    if(fmatc == NULL)  continue;
#endif
    FSYM(dzero)(fmata, &sz1);
    FSYM(dzero)(fmatb, &sz1);
    for(jvec=0; jvec<lr_data.vecs_in_batch; jvec++){
      for(i=0; i<inforb_.nbast; i++) {
	integer ioff = i*inforb_.nbast + jvec*inforb_.n2basx;
	for(j=0; j<i; j++) {
	  integer joff = j*inforb_.nbast + jvec*inforb_.n2basx;
	  averag = 0.5*(lr_data.res_a[i+joff] +
			lr_data.res_a[j+ioff]);
	  lr_data.res_a[i+joff] = lr_data.res_a[j+ioff] = averag;
	  averag = 0.5*(lr_data.res_b[i+joff] +
			lr_data.res_b[j+ioff]);
	  lr_data.res_b[i+joff] = lr_data.res_b[j+ioff] = averag;
	}
      }
      /* transform to MO Fock matrix contribution  */
      FSYM(lrao2mo)(cmo, &lr_data.ksymop, lr_data.res_a+jvec*inforb_.n2basx,
		    fmata+jvec*inforb_.n2orbx, work, lwork);
      FSYM(lrao2mo)(cmo, &lr_data.ksymop, lr_data.res_b+jvec*inforb_.n2basx,
		    fmatb+jvec*inforb_.n2orbx, work, lwork);
    }
    integer sz2 = inforb_.n2orbx*lr_data.vecs_in_batch;
    FSYM(daxpy)(&sz2,&ONER,fmata,&ONEI,fmatc+ivec*inforb_.n2orbx,&ONEI);
    if (inforb_.nasht > 0) {
      if (*trplet) {
	FSYM(daxpy)(&sz2,&MDP5R,fmatb,&ONEI,fmato+ivec*inforb_.n2orbx,&ONEI);
      } else {
	FSYM(daxpy)(&sz2,&DP5R,fmatb,&ONEI,fmato+ivec*inforb_.n2orbx,&ONEI);
      }
      FSYM(daxpy)(&sz2,&MDP5R,fmata,&ONEI,fmato+ivec*inforb_.n2orbx,&ONEI);
    }
  }
  free(runit);
  free(fmata);
  free(fmatb);
  free(lr_data.dmata);
  free(lr_data.res_a);
  free(lr_data.res_b);
  free(lr_data.kappa_a);
  free(lr_data.kappa_b);
  free(lr_data.rhowa);
  free(lr_data.rhowb);
  free(lr_data.vta);
  free(lr_data.vtb);
  free(lr_data.tmpa);
  free(lr_data.tmpb);
  free(lr_data.dtgaoa);
  free(lr_data.dtgaob);

  if (*iprint>0) {
    times(&endtm);
    utm = endtm.tms_utime-starttm.tms_utime;
    fort_print("      Electrons: %f(%9.3g): LR-AB-DFT*%d evaluation time: %9.1f s",
	       electrons, (double)(electrons-(integer)(electrons+0.5)), *nosim,
	       utm/(double)sysconf(_SC_CLK_TCK));
  }
}
