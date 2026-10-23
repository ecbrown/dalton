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
/* general.c:
   (c) Pawel Salek, pawsa@theochem.kth.se, 2001-08-02
   NOTES: Adding new functionals:
   a. use fun-slater.c as template.
   b. add 'extern Functional MyFunctional;' to functionals.h
   c. add '&MyFunctional' to available_functionals below.
   d. have a beer. Or some crackers, if you prefer.
*/

/* strictly conform to XOPEN ANSI C standard */
#if !defined(SYS_DEC)
/* XOPEN compliance is missing on old Tru64 4.0E Alphas */
#define _XOPEN_SOURCE          600
#define _XOPEN_SOURCE_EXTENDED 1
#endif

/* Use BSD's strncasecmp(); if there is a platform that has no strncasecmp()
 * ask pawsa@theochem.kth.se for replacement */
#define _DEFAULT_SOURCE 1

#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define __CVERSION__

#include "general.h"
#include "integrator.h"
#include "functionals.h"
#include "inforb.h"
#ifdef ENABLE_LIBXC
#include "xc-backend.h"
#endif

/* C-wide constants */
const integer ZEROI = 0,   ONEI = 1, THREEI = 3, FOURI = 4;
const real ZEROR = 0.0, ONER = 1.0, TWOR = 2.0, FOURR = 4.0;

/* stub subroutines for the functional code */
extern real dftgethf_(void);
extern void dftsethf_(real *w);
extern real dftgetmp2_(void);
extern void dftsetmp2_(real *w);
extern void dftsetcam_(const real *w, const real *b);
extern void dftgetcam_(real *w, real *b);

static real
dal_get_hf_weight(void) { return dftgethf_(); }
static void
dal_set_hf_weight(real w) { dftsethf_(&w); }

static real
dal_get_mp2_weight(void) { return dftgetmp2_(); }
static void
dal_set_mp2_weight(real w) { dftsetmp2_(&w); }

static void
dal_set_cam_param(integer cnt, const real *w, const real *be) {
  dftsetcam_(w, be);
}

/* =================================================================== */
/* dftinput:

   read DFT functional from given line. The calling convention assumes
   Sun-style passing parameters. ATLAS linear algebra package
   http://www.netlib.org/atlas/ or http://math-atlas.sourceforge.net/
   contains an elaborate discuttion of character type variable passing
   conventions, in particular little bit below
   http://math-atlas.sourceforge.net/errata.html#RH7.0
*/
static char* DftConfString = NULL;
static void dft_configuration_cleanup(void)
{
    free(DftConfString);
    DftConfString = NULL;
}

integer
FSYM(dftsetfunc)(const char* line, integer * inperr, integer len)
{
    integer i, off;
    char *configuration;
    static int cleanup_registered;

    /* set the functional code printf function and HF weight setting
       functions to the dalton version that appends the output to the
       DALTON.OUT file. */
    fun_printf        = fort_print;
    fun_set_hf_weight = dal_set_hf_weight;
    fun_get_hf_weight = dal_get_hf_weight;
    fun_set_mp2_weight = dal_set_mp2_weight;
    fun_get_mp2_weight = dal_get_mp2_weight;
    fun_set_cam_param = dal_set_cam_param;

    if (len < 0) { (*inperr)++; return 0; }
    for(i=len-1; i>=0 && isspace((unsigned char)line[i]); i--)
        ;
    i++;
    for(off=0; off < i && isspace((unsigned char)line[off]); off++)
        ;
    configuration = malloc((size_t)(i+1-off));
    if (!configuration) { (*inperr)++; return 0; }
    if (!cleanup_registered) {
        if (atexit(dft_configuration_cleanup) != 0) {
            free(configuration);
            (*inperr)++;
            return 0;
        }
        cleanup_registered = 1;
    }
    memcpy(configuration, line+off, (size_t)(i-off));
    configuration[i-off] = '\0';
    free(DftConfString);
    DftConfString = configuration;
    
    switch(fun_select_by_name(DftConfString)) {
    case FUN_OK: return 1; /* SUCCESS! */
    case FUN_UNKNOWN:
        fort_print("Unknown functional '%s'. Aborting.\n", DftConfString);
        dftlistfuncs_();
        break;
    case FUN_CONF_ERROR:
        fort_print("Functional configuration '%s' is not understood. "
                   "Aborting.\n", DftConfString);
        break;
    }
    (*inperr)++;
    return 0; /* failed to find */
}

/* =================================================================== */
/* transformations of functional derivatives from from unrestricted
 * ones to closed shell case. */
real
dftene_(const real *rho, const real *grad)
{
    FunDensProp dp;
    dp.rhoa  = dp.rhob  = *rho  *0.5;
    dp.grada = dp.gradb = *grad *0.5;
    dp.gradab = dp.grada*dp.gradb;
    return selected_func->func(&dp);
}

void
dftptf0_(real *rho, real *grad, real *wght, real *vx)
{
    FunFirstFuncDrv drvs;
    FunDensProp dp;
    dp.rhoa  = dp.rhob  = *rho *0.5;
    dp.grada = dp.gradb = *grad*0.5;
    if(dp.rhoa<1e-13) dp.rhoa = dp.rhob = 1e-13;
    if(dp.grada<1e-13) dp.grada = dp.gradb = 1e-13;
    dp.gradab = dp.grada*dp.gradb;
    drv1_clear(&drvs);
    selected_func->first(&drvs, *wght, &dp);
    vx[0] = drvs.df1000;
    vx[1] = drvs.df0010 + 0.5*drvs.df00001* (*grad);
}

/* Calculates v_xc using Hessians of the denstity */
static void
dftptfh_apply(const real *grada, const real *hes, real *vx, const FunSecondFuncDrv *given)
{
     FunSecondFuncDrv drvs;

    real fR,fZ,fRZ,fZZ,fG,fRG,fGG,fZG;

    real vv1,vv2,vv3,vv4;

    real ngrad;
    real hesgrad[3];

    real lap,ngradhesgrad;

    ngrad=sqrt(grada[0]*grada[0]+grada[1]*grada[1]+grada[2]*grada[2]);
    if (ngrad<1e-20) ngrad=1e-20;
    lap = hes[0]+hes[3]+hes[5];

    hesgrad[0]=hes[0]*grada[0]+hes[1]*grada[1]+hes[2]*grada[2];
    hesgrad[1]=hes[1]*grada[0]+hes[3]*grada[1]+hes[4]*grada[2];
    hesgrad[2]=hes[2]*grada[0]+hes[4]*grada[1]+hes[5]*grada[2];

    ngradhesgrad=grada[0]*hesgrad[0]+grada[1]*hesgrad[1]+grada[2]*hesgrad[2];

    drvs = *given;

    fR  = drvs.df0100;
    fZ  = drvs.df0010;
    fG  = 0.5*drvs.df00001;
    fRZ = 0.5*(drvs.df1010 + drvs.df1001);
    fRG = 0.5*drvs.df10001;
    fZZ = 0.5*(drvs.df0020 + drvs.df0011);
    fZG = 0.5*drvs.df00101;
    fGG = 0.25*drvs.df00002;

    vv1 = fR;
    vv2 = -ngrad * (fRZ+fRG*ngrad);
    vv3 = - fZ*lap/ngrad -fG*lap;
    vv4 = - (ngradhesgrad/(ngrad*ngrad))*(fZZ+fZG*2*ngrad+fGG*ngrad*ngrad-fZ/ngrad);
    vx[0] = vv1 + vv2 + vv3 + vv4;
    vx[1] = 0;
}

void
dftpot0_apply(FirstDrv *ds, const FunFirstFuncDrv *given, const FunDensProp *dp)
{
    FunFirstFuncDrv drvs = *given;
    ds->fR = drvs.df1000;
    ds->fZ = drvs.df0010 + 0.5*drvs.df00001* (dp->grada+dp->gradb);
}

void
dftpot0_(FirstDrv *ds, const real* weight, const FunDensProp* dp)
{
    FunFirstFuncDrv drvs;
    drv1_clear(&drvs);
    selected_func->first(&drvs, *weight, dp);
    dftpot0_apply(ds, &drvs, dp);
}

void
dftpot1_apply(SecondDrv *ds, const FunSecondFuncDrv *given, const integer *triplet)
{
    FunSecondFuncDrv drvs = *given;
    memset(ds,0,sizeof(*ds));
    if (*triplet) { /* triplet */  
        ds->fZ  = drvs.df0010;
        ds->fG  = -0.5*drvs.df00001;
        ds->fRR = 0.5*(drvs.df2000 - drvs.df1100);
        ds->fRZ = 0.5*(drvs.df1010 - drvs.df1001); 
        ds->fRG = 0.0;  
        ds->fZZ = 0.5*(drvs.df0020 - drvs.df0011); 
        ds->fZG = 0.0; 
        ds->fGG = 0.0; 
    } else { /* singlet */
        ds->fR  = 0.5*(drvs.df1000 + drvs.df0100);
        ds->fZ  = drvs.df0010;
        ds->fRR = 0.5*(drvs.df2000 + drvs.df1100);
        ds->fRZ = 0.5*(drvs.df1010 + drvs.df1001);
        ds->fZZ = 0.5*(drvs.df0020 + drvs.df0011); 
        ds->fRG = 0.5*drvs.df10001;   
        ds->fZG = 0.5*drvs.df00101;   
        ds->fGG = 0.25*drvs.df00002; 
        ds->fG  = 0.5*drvs.df00001;  
    }
}

void
dftpot1_(SecondDrv *ds, const real* w, const FunDensProp* dp,
         const integer* triplet)
{

    FunSecondFuncDrv drvs;

    drv2_clear(&drvs);
    if(dp->rhoa + dp->rhob>1e-14)
        selected_func->second(&drvs, *w, dp);
    dftpot1_apply(ds, &drvs, triplet);
}



/* dftpot2_:
   computes third order derivatives of selected functional with respect
   to rho and zeta=|\nabla\rho|
*/
void
dftpot2_apply(ThirdDrv *ds, const FunThirdFuncDrv *given, const FunDensProp *dp, integer isgga)
{
    FunThirdFuncDrv drvs = *given;
    /* transform to density from density_alpha derivatives below */
    /* This could be a separate function. */
    /* we treat singlet here */
    ds->fR   = (drvs.df1000);
    ds->fRR[0] = (drvs.df2000 + drvs.df1100);
    ds->fRR[1] = (drvs.df2000 - drvs.df1100);
    ds->fRRR[0] = (drvs.df3000 + 3*drvs.df2100);
    ds->fRRR[1] = (drvs.df3000 - drvs.df2100);

    if(isgga) { /* FORMULAE seem ok but were never really tested */
        real grada = dp->grada;
        real grada2= grada*grada;
        real grada3= grada2*grada;
	/* transform to closed shell, second time. Oh, I love this mess. */
        ds->fZ  = drvs.df0010/(2*grada);
        ds->fG = drvs.df00001;
        ds->fZZ[0]  = (drvs.df0020 + drvs.df0011)/(4*grada2) 
	    -drvs.df0010/(4*grada3);
        ds->fZZ[1]  = (drvs.df0020 - drvs.df0011)/(4*grada2) 
	    -drvs.df0010/(4*grada3);
        ds->fRZ[0]  = (drvs.df1010 + drvs.df1001)/(2*grada);
        ds->fRZ[1]  = (drvs.df1010 - drvs.df1001)/(2*grada);
        ds->fRG[0]  = 2*drvs.df10001;
        ds->fRG[1]  = 0.0;  
        ds->fRRZ[0][0] = (drvs.df2010+drvs.df2001+2*drvs.df1110)/(2*grada);
        ds->fRRZ[0][1] = (drvs.df2010+drvs.df2001-2*drvs.df1110)/(2*grada);
        ds->fRRZ[1][0] = (drvs.df2010-drvs.df2001)/(2*grada);
        ds->fRRZ[1][1] = ds->fRRZ[1][0];
        ds->fRRG[0] = drvs.df20001+drvs.df11001;
        ds->fRRG[1] = drvs.df20001-drvs.df11001;
        ds->fRRGX[0][0] = 2*(drvs.df20001+drvs.df11001);
        ds->fRRGX[1][1] = 2*(drvs.df20001-drvs.df11001);
        ds->fRRGX[1][0] = ds->fRRGX[0][1] = 0;
         
        ds->fRZZ[0][0] = (drvs.df1020+drvs.df0120+2*drvs.df1011)/(4*grada2) 
                      - (drvs.df1010+drvs.df1001)/(4*grada3);
        ds->fRZZ[0][1] = (drvs.df1020+drvs.df0120-2*drvs.df1011)/(4*grada2) 
                      - (drvs.df1010+drvs.df1001)/(4*grada3);
        ds->fRZZ[1][0] = (drvs.df1020-drvs.df0120)/(4*grada2) 
                      - (drvs.df1010-drvs.df1001)/(4*grada3);
        ds->fRZZ[1][1] = ds->fRZZ[1][0];
        ds->fZZZ[0] = ((drvs.df0030 + 3*drvs.df0021)/grada3 
                   -3*(drvs.df0020 + drvs.df0011)/(grada2*grada2)
                   +3*drvs.df0010/(grada3*grada2))/8.0; 
        ds->fZZZ[1] = ((drvs.df0030 - drvs.df0021)/grada3 
                   -(3*drvs.df0020 - drvs.df0011)/(grada2*grada2)
                   +3*drvs.df0010/(grada3*grada2))/8.0; 
    } else {
        ds->fZ = ds->fZZ[0] = ds->fZZ[1] = ds->fRZ[0] = ds->fRZ[1] = 0;
        ds->fRRZ[0][0] = ds->fRRZ[0][1]  = ds->fRRZ[1][0] = 0;
        ds->fRRZ[1][1] = ds->fRZZ[0][0] = ds->fRZZ[0][1] = 0;
        ds->fRZZ[1][0] = ds->fRZZ[1][1] = ds->fZZZ[0] = ds->fZZZ[1] = 0; 
        ds->fG = ds->fRG[0] = ds->fRG[1]= ds->fRRG[0] = ds->fRRG[1] = 0;
        ds->fRRGX[0][0] = ds->fRRGX[1][0] = 
	    ds->fRRGX[0][1] = ds->fRRGX[1][1] = 0;  
    }
}

void
dftpot2_(ThirdDrv *ds, real factor, const FunDensProp* dp, integer isgga,
         integer triplet)
{
    FunThirdFuncDrv drvs;

    drv3_clear(&drvs);
    selected_func->third(&drvs, factor, dp);
    dftpot2_apply(ds, &drvs, dp, isgga);
}

void
dftpot3ab_(FourthDrv *ds, const real *factor, const FunDensProp* dp,
	   const integer *isgga)
{
#ifdef ENABLE_LIBXC
     if (selected_func == &LibxcFunctional) {
         dalton_libxc_restricted_fourth(dp, *factor, ds);
         return;
     }
#endif
     FunFourthFuncDrv drvs;
     
     /* Initialize drvs */ 
     drv4_clear(&drvs);
     selected_func->fourth(&drvs, *factor, dp);

     /* Transform derivatives (drvs -> ds) */

     ds->fR = 0.5*(drvs.df1000 + drvs.df0100);
     ds->fRR = 0.25*(drvs.df2000 + 2.0*drvs.df1100 + drvs.df0200);
     ds->fRRR = 0.125*(drvs.df3000 + 3.0*drvs.df2100 + 
                       3.0*drvs.df1200 + drvs.df0300);
     ds->fRRRR = 0.0625*(drvs.df4000 + 4.0*drvs.df3100 + 
                         6.0*drvs.df2200 + 4.0*drvs.df1300 + drvs.df0400);
     
     if (*isgga) {
         real igroa, igrob;
         real igroa_p2, igrob_p2;
         real igroa_p3, igrob_p3;
         real igroa_p4, igrob_p4;
         real igroa_p5, igrob_p5;
         real igroa_p6, igrob_p6;
         real igroa_p7, igrob_p7;
         
         /* 1/groa, 1/grob and its powers */
         igroa = 1.0/(dp->grada);
         igrob = 1.0/(dp->gradb);
         
         igroa_p2=igroa*igroa;
         igroa_p3=igroa_p2*igroa;
         igroa_p4=igroa_p3*igroa;
         igroa_p5=igroa_p4*igroa;
         igroa_p6=igroa_p5*igroa;
         igroa_p7=igroa_p6*igroa;
         
         igrob_p2=igrob*igrob;
         igrob_p3=igrob_p2*igrob;
         igrob_p4=igrob_p3*igrob;
         igrob_p5=igrob_p4*igrob;
         igrob_p6=igrob_p5*igrob;
         igrob_p7=igrob_p6*igrob;
         
         
         /* 1st order */
         
         ds->fZ = 0.125*(igroa*drvs.df0010+2.0*drvs.df00001+igrob*drvs.df0001);
         
         /* 2nd order */
         
         ds->fRZ = 0.0625*(2*drvs.df01001 + 2*drvs.df10001 + drvs.df0110*igroa
                           +drvs.df1010*igroa + drvs.df0101*igrob
                           + drvs.df1001*igrob);
     
         ds->fZZ = 0.015625*(4*drvs.df00002 + 4*drvs.df00101*igroa + 
                     drvs.df0020*igroa_p2 - drvs.df0010*igroa_p3 + 
                     4*drvs.df00011*igrob + 2*drvs.df0011*igroa*igrob + 
                     drvs.df0002*igrob_p2 - drvs.df0001*igrob_p3);

      /* 3rd order */
     
     ds->fRRZ = 0.03125*(2*drvs.df02001 + 4*drvs.df11001 + 2*drvs.df20001 +
		     drvs.df0210*igroa + 2*drvs.df1110*igroa +
                     drvs.df2010*igroa + drvs.df0201*igrob +
                     2*drvs.df1101*igrob + drvs.df2001*igrob);

     ds->fRZZ = 0.0078125*(4*drvs.df01002 + 4*drvs.df10002 + 4*drvs.df01101*igroa + 
	             4*drvs.df10101*igroa + drvs.df0120*igroa_p2 +       
	             drvs.df1020*igroa_p2 - drvs.df0110*igroa_p3 -       
	             drvs.df1010*igroa_p3 + 4*drvs.df01011*igrob +       
	             4*drvs.df10011*igrob + 2*drvs.df0111*igroa*igrob +       
	             2*drvs.df1011*igroa*igrob + drvs.df0102*igrob_p2 +       
	             drvs.df1002*igrob_p2 - drvs.df0101*igrob_p3 -       
	             drvs.df1001*igrob_p3);

     ds->fZZZ = 0.001953125*(8*drvs.df00003 + 12*drvs.df00102*igroa + 
		     6*drvs.df00201*igroa_p2 - 6*drvs.df00101*igroa_p3 +       
		     drvs.df0030*igroa_p3 - 3*drvs.df0020*igroa_p4 +       
		     3*drvs.df0010*igroa_p5 + 12*drvs.df00012*igrob + 
		     12*drvs.df00111*igroa*igrob +3*drvs.df0021*igroa_p2*igrob-
		     3*drvs.df0011*igroa_p3*igrob + 
		     6*drvs.df00021*igrob_p2 + 3*drvs.df0012*igroa*igrob_p2 - 
		     6*drvs.df00011*igrob_p3 + drvs.df0003*igrob_p3 - 
		     3*drvs.df0011*igroa*igrob_p3 - 3*drvs.df0002*igrob_p4 + 
	  	     3*drvs.df0001*igrob_p5);

     /* 4th order */

     ds->fRRRZ = 0.015625*(2*drvs.df03001 + 6*drvs.df12001 + 6*drvs.df21001 + 
		     2*drvs.df30001 + drvs.df0310*igroa + 3*drvs.df1210*igroa +
		     3*drvs.df2110*igroa + drvs.df3010*igroa +
		     drvs.df0301*igrob + 3*drvs.df1201*igrob + 
		     3*drvs.df2101*igrob + drvs.df3001*igrob);
     
     ds->fRRZZ = 0.00390625*(4*drvs.df02002 + 8*drvs.df11002 + 4*drvs.df20002 +
	             4*drvs.df02101*igroa + 8*drvs.df11101*igroa + 
	             4*drvs.df20101*igroa + drvs.df0220*igroa_p2 + 
 	             2*drvs.df1120*igroa_p2 + drvs.df2020*igroa_p2 - 
	             drvs.df0210*igroa_p3 - 2*drvs.df1110*igroa_p3 - 
	             drvs.df2010*igroa_p3 + 4*drvs.df02011*igrob + 
	             8*drvs.df11011*igrob + 4*drvs.df20011*igrob + 
	             2*drvs.df0211*igroa*igrob + 4*drvs.df1111*igroa*igrob + 
	             2*drvs.df2011*igroa*igrob + drvs.df0202*igrob_p2 + 
	             2*drvs.df1102*igrob_p2 + drvs.df2002*igrob_p2 - 
	             drvs.df0201*igrob_p3 - 2*drvs.df1101*igrob_p3 - 
	             drvs.df2001*igrob_p3);

     ds->fRZZZ = 0.0009765625*(8*drvs.df01003 + 8*drvs.df10003 + 12*drvs.df01102*igroa + 
		     12*drvs.df10102*igroa + 6*drvs.df01201*igroa_p2 + 
		     6*drvs.df10201*igroa_p2 - 6*drvs.df01101*igroa_p3 + 
		     drvs.df0130*igroa_p3 - 6*drvs.df10101*igroa_p3 + 
		     drvs.df1030*igroa_p3 - 3*drvs.df0120*igroa_p4 - 
		     3*drvs.df1020*igroa_p4 + 3*drvs.df0110*igroa_p5 + 
		     3*drvs.df1010*igroa_p5 + 12*drvs.df01012*igrob + 
		     12*drvs.df10012*igrob + 12*drvs.df01111*igroa*igrob + 
		     12*drvs.df10111*igroa*igrob +3*drvs.df0121*igroa_p2*igrob+
		     3*drvs.df1021*igroa_p2*igrob - 
		     3*drvs.df0111*igroa_p3*igrob-3*drvs.df1011*igroa_p3*igrob+
		     6*drvs.df01021*igrob_p2 + 6*drvs.df10021*igrob_p2 + 
		     3*drvs.df0112*igroa*igrob_p2 + 3*drvs.df1012*igroa*igrob_p2 -
		     6*drvs.df01011*igrob_p3 + drvs.df0103*igrob_p3 - 
		     6*drvs.df10011*igrob_p3 + drvs.df1003*igrob_p3 - 
		     3*drvs.df0111*igroa*igrob_p3-3*drvs.df1011*igroa*igrob_p3-
		     3*drvs.df0102*igrob_p4 - 3*drvs.df1002*igrob_p4 + 
		     3*drvs.df0101*igrob_p5 + 3*drvs.df1001*igrob_p5);

     ds->fZZZZ = (1.0/4096.0)*(16*drvs.df00004 + 32*drvs.df00103*igroa + 
		     24*drvs.df00202*igroa_p2 - 24*drvs.df00102*igroa_p3 + 
		     8*drvs.df00301*igroa_p3 - 24*drvs.df00201*igroa_p4 + 
		     drvs.df0040*igroa_p4 + 24*drvs.df00101*igroa_p5 - 
		     6*drvs.df0030*igroa_p5 + 15*drvs.df0020*igroa_p6 - 
		     15*drvs.df0010*igroa_p7 + 32*drvs.df00013*igrob + 
		     48*drvs.df00112*igroa*igrob + 24*drvs.df00211*igroa_p2*igrob - 
		     24*drvs.df00111*igroa_p3*igrob +
		     4*drvs.df0031*igroa_p3*igrob - 12*drvs.df0021*igroa_p4*igrob + 
		     12*drvs.df0011*igroa_p5*igrob +
		     24*drvs.df00022*igrob_p2 + 24*drvs.df00121*igroa*igrob_p2+
		     6*drvs.df0022*igroa_p2*igrob_p2 - 6*drvs.df0012*igroa_p3*igrob_p2 -
		     24*drvs.df00012*igrob_p3 + 8*drvs.df00031*igrob_p3 - 
		     24*drvs.df00111*igroa*igrob_p3 + 
		     4*drvs.df0013*igroa*igrob_p3 - 6*drvs.df0021*igroa_p2*igrob_p3 +
		     6*drvs.df0011*igroa_p3*igrob_p3 - 
		     24*drvs.df00021*igrob_p4 + drvs.df0004*igrob_p4 - 
		     12*drvs.df0012*igroa*igrob_p4 + 24*drvs.df00011*igrob_p5 -
		     6*drvs.df0003*igrob_p5 + 12*drvs.df0011*igroa*igrob_p5 + 
		     15*drvs.df0002*igrob_p6 - 15*drvs.df0001*igrob_p7);
     }
}


void
vxcfab_(real *rhoa, real *rhob, real *grada, real *gradb, 
        real *gradab, real *wght, real *vx)
{
  FunFirstFuncDrv drvs;
  FunDensProp dp;
 
  dp.rhoa   = *rhoa;
  dp.rhob   = *rhob; 
  dp.grada  = *grada;
  dp.gradb  = *gradb;
  dp.gradab = *gradab;

  if(dp.rhoa<1e-13)   dp.rhoa   = 1e-13;
  if(dp.rhob<1e-13)   dp.rhob   = 1e-13;
  if(dp.grada<1e-13)  dp.grada  = 1e-13;
  if(dp.gradb<1e-13)  dp.gradb  = 1e-13;
  if(dp.gradab<1e-13) dp.gradab = 1e-13;

  drv1_clear(&drvs);
  selected_func->first(&drvs, *wght, &dp);

  vx[0] = drvs.df1000;
  vx[1] = drvs.df0100;
  vx[2] = drvs.df0010; 
  vx[3] = drvs.df0001;
  vx[4] = drvs.df00001; 
}



/* =================================================================== */
/*    DFT density evaluators for restricted and unrestricted cases.    */
/*    evaluate density properties                                      */
/* =================================================================== */
void
dft_dens_restricted(DftDensity* dens, FunDensProp* dp, DftGrid* grid,
                    real* tmp_vec)
{
    /* Note that dens->dmata is really the total density, i.e rho_a+rho_b */
    /* since this is the convention in the rest of dalton */
    real rho, ngrad;
    getrho_(dens->dmata, grid->atv, &rho, tmp_vec, &grid->dfthri);
    dp->rhoa = dp->rhob = 0.5*rho; 
    /* transform grad vectors to molecular orbitals */
    if(rho>grid->dfthr0 && grid->dogga) {
        /* compute only half density gradient, i.e only grad_alpha. */
      FSYM(dgemv)("T", &inforb_.nbast, &THREEI, &ONER,
		  &grid->atv[inforb_.nbast], &inforb_.nbast, tmp_vec,
		  &ONEI, &ZEROR, grid->grada, &ONEI);
        
        ngrad = sqrt(grid->grada[0]*grid->grada[0]+
                     grid->grada[1]*grid->grada[1]+
                     grid->grada[2]*grid->grada[2]);
        dp->grada = dp->gradb = ngrad;
        dp->gradab= dp->grada*dp->gradb;
    }
}

void
dft_dens_unrestricted(DftDensity* dens, FunDensProp* dp, DftGrid* grid,
                      real* tmp_vec)
{
    real *tmpa = tmp_vec, *tmpb = tmp_vec + inforb_.nbast;
    getrho_(dens->dmata, grid->atv, &dp->rhoa, tmpa, &grid->dfthri);
    getrho_(dens->dmatb, grid->atv, &dp->rhob, tmpb, &grid->dfthri);

    if (!dft_needs_meta()) {
        if(dp->rhoa<1e-40)          dp->rhoa = 1e-40;
        if(dp->rhob<dp->rhoa*1e-15) dp->rhob = dp->rhoa*1e-15;
    }

    if( (dp->rhoa+dp->rhob)>grid->dfthr0 && grid->dogga) {
        /* transform grad vectors to molecular orbitals */
        dgemv_("T", &inforb_.nbast, &THREEI, &TWOR,
               &grid->atv[inforb_.nbast], &inforb_.nbast, tmpa,
               &ONEI, &ZEROR, grid->grada, &ONEI);
        dp->grada = sqrt(grid->grada[0]*grid->grada[0]+
                         grid->grada[1]*grid->grada[1]+
                         grid->grada[2]*grid->grada[2]);
        dgemv_("T", &inforb_.nbast, &THREEI, &TWOR,
               &grid->atv[inforb_.nbast], &inforb_.nbast, tmpb,
               &ONEI, &ZEROR, grid->gradb, &ONEI);
        dp->gradb = sqrt(grid->gradb[0]*grid->gradb[0]+
                         grid->gradb[1]*grid->gradb[1]+
                         grid->gradb[2]*grid->gradb[2]);

        dp->gradab = grid->grada[0]*grid->gradb[0]+
            grid->grada[1]*grid->gradb[1]+grid->grada[2]*grid->gradb[2];
  }
}

#if defined(VAR_MPI)
#include <mpi.h>
#include <our_extra_mpi.h>
#define MASTER_NO 0
/* =================================================================== */
/* General parallel routines.
 * dft_lifesupport_sync - one-time sync of basic common block data
 *                   that is crucial for initialization.
 * dft_wake_slaves - wakes slaves for a specified DFT evaluator (perhaps this
 *                   can be generalized?). It gets a registered property
 *                   evaluator address as an argument and broadcasts a
 *                   message that will call corresponding slave code
 *                   via dft_cslave().
 * FIXME: use rather a register approach that does not require modification
 * of this file every time new property evaluator is added.
 */

struct {
    DFTPropEvalMaster master_func;
    DFTPropEvalSlave  slave_func;
} PropEvaluatorList[] = {
    { (DFTPropEvalMaster)FSYM2(dft_kohn_shamab),dft_kohn_shamab_slave },
    { (DFTPropEvalMaster)FSYM2(dft_lin_respab), dft_lin_respab_slave  },
    { (DFTPropEvalMaster)FSYM2(dft_lin_respf),  dft_lin_respf_slave },
#ifdef ENABLE_LIBXC
    { (DFTPropEvalMaster)FSYM(dft_mag_current_ao), dft_mag_current_ao_slave },
#endif
    { (DFTPropEvalMaster)dftqrcf_,              dft_qr_resp_slave   },
    { (DFTPropEvalMaster)FSYM2(dft_qr_respons), dft_qrbl_slave      },
    { (DFTPropEvalMaster)FSYM2(dft_qr_ab),      dft_qr_open_slave   },
    { (DFTPropEvalMaster)FSYM(dftcrcf),         dft_cr_resp_slave   },
    { (DFTPropEvalMaster)FSYM(numdso),          numdso_slave        }, 
    { (DFTPropEvalMaster)FSYM2(dft_kohn_shamab_b), dft_kohn_shamab_b_slave}, 
    { (DFTPropEvalMaster)FSYM2(dft_lin_respab_b),  dft_lin_respab_b_slave}
};

/* mpi_sync_data:
   sync given set of data with slaves.
*/
void
mpi_sync_data(const SyncData* data, integer count)
{
    integer i;
    for(i=0; i<count; i++) {
        MPI_Bcast(data[i].data, (int) data[i].count, data[i].type,
                  0, MPI_COMM_WORLD);
    }
}

extern void FSYM(dftintbcast)(void); 

/* defined parallel calculation types */
#include "iprtyp.h"
void
dft_wake_slaves(DFTPropEvalMaster evaluator)
{
    static integer iprtyp = DFT_C_WORK; /* magic DFT/C number */
    static integer iprint = 0;
    integer id;
    int mynum;

    MPI_Comm_rank(MPI_COMM_WORLD, &mynum);
    if(mynum != 0)
        return; /* slaves do not wake up other slaves */

    for(id=0; 
        id<ELEMENTS(PropEvaluatorList) && 
            PropEvaluatorList[id].master_func != evaluator;
        id++)
        ;
        
    if(id>=ELEMENTS(PropEvaluatorList)) {
        /* this would really be an programming error.... */
        fprintf(stderr, "Evaluator not registered. No slaves activated.\n");
        return;
    }
    /* ignore MPI errors */
#ifdef VAR_INT64      
/*        
    printf("waking up slaves with iprtyp %lld and iprint %lld \n",iprtyp, iprint);
    printf(" id is %lld \n",id);
*/
#else
/*        
    printf("waking up slaves with iprtyp %d and iprint %d \n",iprtyp, iprint);
    printf(" id is %d \n",id);
*/
#endif
      
    MPI_Bcast(&iprtyp,1, fortran_MPI_INT, MASTER_NO, MPI_COMM_WORLD);
    MPI_Bcast(&iprint,1, fortran_MPI_INT, MASTER_NO, MPI_COMM_WORLD);
    MPI_Bcast(&id,    1, fortran_MPI_INT, MASTER_NO, MPI_COMM_WORLD);
    /*
    printf("id %d bcast",id);
    */
    FSYM(dftintbcast)();
}

/* dft_cslave:
   a slave task handler. Receives the task ID and calls apropriate
   property evaluator.
   We broadcast also some basic properties and common block data
   that slaves should absolutely know but for some reason do not.
*/
void
FSYM2(dft_cslave)(real* work, integer*lwork,integer*iprint)
{
    int rank, size;
    if(MPI_Comm_rank(MPI_COMM_WORLD, &rank) ||
       MPI_Comm_size(MPI_COMM_WORLD, &size)) printf("MPI error\n");
    else {
        integer id;
        MPI_Bcast(&id, 1, fortran_MPI_INT, MASTER_NO, MPI_COMM_WORLD);
/*        
        printf("done id bcast: id = %i mynum = %i; size = %i .\n", id, rank, size);
*/        
        FSYM(dftintbcast)();
        (PropEvaluatorList[id].slave_func)(work, lwork, iprint);
    }
}
#else
void
FSYM2(dft_cslave)(real* work,integer*lwork,integer*iprint)
{
   fort_print("DFT slave called but does nothing now.");
}
#endif /* VAR_MPI */


extern void quit_(const char* str, integer len);
void
dalton_quit(const char* format, ...)
{
    char line[128];
    integer len;
    va_list a;
 
    va_start(a, format);
    vsnprintf(line, sizeof(line), format, a);
    va_end(a);
    len = strlen(line);
    quit_(line, len);
}

/* Helper functions. Could be bracketed with #ifdef DEBUG or something */
extern void FSYM2(fort_wrt)(const char* str, const integer* len, integer ln);
integer
fort_print(const char* format, ...)
{
    char line[128];
    integer len;
    integer l;
    va_list a;

    va_start(a, format);
    vsnprintf(line, sizeof(line), format, a);
    va_end(a);
    len = l = strlen(line);
    FSYM2(fort_wrt)(line, &len, l);
    return len;
}

/* ===================================================================
 * Parallel support.
 * =================================================================== */
#ifdef VAR_MPI
#include <mpi.h>

/* dftfuncsync synchronises the selected functional between all
 * nodes. */
void
FSYM(dftfuncsync)(integer *mynum, integer *nodes)
{
    int len = 0;
    real parameters[4];
    if (*mynum == 0) {
        size_t size = DftConfString ? strlen(DftConfString) + 1 : 0;
        if (size > INT_MAX) MPI_Abort(MPI_COMM_WORLD, 1);
        len = (int)size;
        parameters[0] = dal_get_hf_weight();
        parameters[1] = dal_get_mp2_weight();
        dftgetcam_(&parameters[2], &parameters[3]);
    }
    MPI_Bcast(&len, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(len>0) {
        char *line = malloc((size_t)len);
        if (!line) MPI_Abort(MPI_COMM_WORLD, 1);
        if(*mynum == 0)
            strcpy(line, DftConfString);
        MPI_Bcast(line, len, MPI_CHAR, 0, MPI_COMM_WORLD);
        if(*mynum != 0 && (!DftConfString || strcmp(line, DftConfString))) {
            integer res = 0;
            if (!FSYM(dftsetfunc)(line, &res, (integer)(len-1)))
                MPI_Abort(MPI_COMM_WORLD, 1);
        }
        free(line);
    }
    /* Retain root's explicit overrides as well as the functional defaults. */
    MPI_Bcast(parameters, 4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    if (*mynum != 0) {
        dal_set_hf_weight(parameters[0]);
        dal_set_mp2_weight(parameters[1]);
        dal_set_cam_param(1, &parameters[2], &parameters[3]);
    }
#ifdef ENABLE_LIBXC
    {
        int count = *mynum == 0 ? (int)dalton_libxc_count() : 0;
        int changed = 0, j;
        DaltonXCComponent *spec = NULL;
        const DaltonXCComponent *current = dalton_libxc_configuration();
        const DaltonXCSettings *current_settings = dalton_libxc_settings();
        DaltonXCSettings settings = {0};
        if (*mynum == 0) settings = *current_settings;
        MPI_Bcast(&count, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(&settings.hf_weight, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(&settings.mp2_weight, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(&settings.mp2_overridden, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(&settings.thresholds_set, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(settings.thresholds, 4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        MPI_Bcast(&settings.parameter_count, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (settings.parameter_count < 0 ||
            settings.parameter_count > DALTON_XC_MAX_PARAMETERS)
            MPI_Abort(MPI_COMM_WORLD, 1);
        if (count > 0) {
            spec = malloc((size_t)count * sizeof(*spec));
            if (!spec) MPI_Abort(MPI_COMM_WORLD, 1);
        }
        changed = dalton_libxc_count() != (size_t)count ||
            settings.hf_weight != current_settings->hf_weight ||
            settings.mp2_weight != current_settings->mp2_weight ||
            settings.mp2_overridden != current_settings->mp2_overridden ||
            settings.thresholds_set != current_settings->thresholds_set ||
            settings.parameter_count != current_settings->parameter_count;
        for (j=0;j<4;++j)
            if (settings.thresholds[j] != current_settings->thresholds[j]) changed=1;
        /* Transfer values explicitly: neither struct padding nor Dalton's
         * default integer kind is part of the portable settings contract. */
        for (j=0;j<settings.parameter_count;++j) {
            DaltonXCParameter *p=settings.parameters+j;
            MPI_Bcast(&p->component, 1, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(p->name, DALTON_XC_PARAMETER_NAME, MPI_CHAR, 0, MPI_COMM_WORLD);
            MPI_Bcast(&p->value, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            if (!changed && (p->component != current_settings->parameters[j].component ||
                p->value != current_settings->parameters[j].value ||
                strcmp(p->name,current_settings->parameters[j].name))) changed=1;
        }
        for (j = 0; j < count; ++j) {
            if (*mynum == 0) spec[j] = current[j];
            MPI_Bcast(&spec[j].id, 1, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(&spec[j].weight, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            MPI_Bcast(&spec[j].parameter_set, 1, MPI_INT, 0, MPI_COMM_WORLD);
            if (!changed && (spec[j].id != current[j].id ||
                             spec[j].weight != current[j].weight ||
                             spec[j].parameter_set != current[j].parameter_set)) changed = 1;
        }
        if (*mynum != 0 && changed) {
            if (!count) dalton_libxc_reset();
            else if (dalton_libxc_configure_settings((size_t)count, spec, &settings) != DALTON_XC_OK)
                MPI_Abort(MPI_COMM_WORLD, 1);
            else LibxcFunctional.highest_tested_resp_order = dalton_libxc_response_derivative_order()-1;
        }
        free(spec);
    }
#endif
}

#endif
 

/* Batch evaluation and legacy chain mapping. Native formulas retain their
 * scalar implementation; Libxc sees bounded blocks at the requested order. */
void dft_functional_batch(size_t count, const FunDensProp *density, int order,
                          const real *weight, void *output, size_t stride,
                          real *energy)
{
    enum { BLOCK=64 };
    static const size_t sizes[]={0,sizeof(FunFirstFuncDrv),sizeof(FunSecondFuncDrv),
        sizeof(FunThirdFuncDrv),sizeof(FunFourthFuncDrv)};
    if (order<0 || order>4) dalton_quit("Invalid XC batch derivative order.");
    if ((count && !density) || (output && stride<sizes[order]))
        dalton_quit("Invalid XC batch buffer layout.");
    for (size_t base=0;base<count;base+=BLOCK) {
        size_t n=count-base<BLOCK ? count-base : BLOCK;
#ifdef ENABLE_LIBXC
        DaltonXCResult r[BLOCK];
        if (selected_func==&LibxcFunctional &&
            dalton_libxc_evaluate(n,density+base,order,r)!=DALTON_XC_OK)
            dalton_quit("LIBXC: legacy block failed at original point %zu.",base);
#endif
        for (size_t j=0;j<n;++j) {
            size_t i=base+j;
            void *ds=output ? (char *)output+i*stride : NULL;
            real w=weight ? weight[i] : 1;
            if (ds) {
                switch(order) {
                case 1: drv1_clear(ds); break;
                case 2: drv2_clear(ds); break;
                case 3: drv3_clear(ds); break;
                case 4: drv4_clear(ds); break;
                }
            }
#ifdef ENABLE_LIBXC
            if (selected_func==&LibxcFunctional) {
                if (ds && order) dalton_libxc_legacy_accumulate(ds,w,density+i,r+j,order);
                if (energy) energy[i]=r[j].energy;
                continue;
            }
#endif
            if (energy) energy[i]=selected_func->func(density+i);
            if (!ds) continue;
            switch(order) {
            case 1: selected_func->first(ds,w,density+i); break;
            case 2: selected_func->second(ds,w,density+i); break;
            case 3: selected_func->third(ds,w,density+i); break;
            case 4: selected_func->fourth(ds,w,density+i); break;
            }
        }
    }
}


void dftptfh_(real *rho, real *grada, real *hes, real *weight, real *vx)
{
#ifdef ENABLE_LIBXC
    if (selected_func==&LibxcFunctional) dalton_libxc_require_response_order(2);
#endif
    FunDensProp d; FunSecondFuncDrv r;
    double g=sqrt(grada[0]*grada[0]+grada[1]*grada[1]+grada[2]*grada[2]);
    if(g<1e-20)g=1e-20;
    d.rhoa=d.rhob=*rho*.5;d.grada=d.gradb=g*.5;d.gradab=d.grada*d.gradb;
    if(d.rhoa<1e-20)d.rhoa=d.rhob=1e-20;
    if(d.grada<1e-20)d.grada=d.gradb=1e-20;
    drv2_clear(&r);
    if(d.rhoa+d.rhob>1e-20)selected_func->second(&r,*weight,&d);
    dftptfh_apply(grada,hes,vx,&r);
}

/* Dalton integers are converted only after checking the explicit count.
 * All bridges use bounded scratch and preserve the scalar input conventions. */
static size_t dft_batch_count(const integer *n)
{
    if(*n<0 || (uint64_t)*n>SIZE_MAX)dalton_quit("Invalid Fortran XC block length.");
    return (size_t)*n;
}
void FSYM(dftptf0_block)(const integer *count, const real *rho, const real *grad,
                        const real *w, real *v)
{
    enum { BLOCK=64 }; FunDensProp d[BLOCK]; FunFirstFuncDrv r[BLOCK];
    size_t total=dft_batch_count(count);
    for(size_t base=0;base<total;base+=BLOCK) {
        size_t n=total-base<BLOCK ? total-base : BLOCK;
        for(size_t i=0;i<n;++i) {
            size_t p=base+i;
            d[i].rhoa=d[i].rhob=.5*rho[p];
            if(d[i].rhoa<1e-13)d[i].rhoa=d[i].rhob=1e-13;
            d[i].grada=d[i].gradb=.5*grad[p];
            if(d[i].grada<1e-13)d[i].grada=d[i].gradb=1e-13;
            d[i].gradab=d[i].grada*d[i].gradb;
        }
#ifdef ENABLE_LIBXC
        if(selected_func==&LibxcFunctional && dalton_libxc_restricted_available()) {
            FunDensProp interior[BLOCK],clipped[BLOCK];
            size_t fast_index[BLOCK],slow_index[BLOCK],fast=0,slow=0;
            real clipped_weight[BLOCK];DaltonXCRestricted f[BLOCK];
            for(size_t i=0;i<n;++i) {
                if(grad[base+i]>=2e-13) { fast_index[fast]=i;interior[fast++]=d[i]; }
                else {
                    slow_index[slow]=i;clipped[slow]=d[i];
                    clipped_weight[slow++]=w[base+i];
                }
            }
            if(dalton_libxc_evaluate_restricted(fast,interior,1,f)!=DALTON_XC_OK)
                dalton_quit("LIBXC: restricted first block failed.");
            for(size_t i=0;i<fast;++i) {
                size_t p=base+fast_index[i];
                v[2*p]=w[p]*f[i].first[0];
                v[2*p+1]=2*w[p]*grad[p]*f[i].first[1];
            }
            /* The historical magnitude floor is applied before evaluation,
             * while the cross-spin term uses the original gradient. Retain
             * that exact convention rather than restricting a clipped jet. */
            dft_functional_batch(slow,clipped,1,clipped_weight,r,sizeof(*r),NULL);
            for(size_t i=0;i<slow;++i) {
                size_t p=base+slow_index[i];
                v[2*p]=r[i].df1000;
                v[2*p+1]=r[i].df0010+.5*r[i].df00001*grad[p];
            }
            continue;
        }
#endif
        dft_functional_batch(n,d,1,w+base,r,sizeof(*r),NULL);
        for(size_t i=0;i<n;++i) {
            size_t p=base+i;
            v[2*p]=r[i].df1000;
            v[2*p+1]=r[i].df0010+.5*r[i].df00001*grad[p];
        }
    }
}
void FSYM(dftene_block)(const integer *count, const real *rho, const real *grad, real *energy)
{
    enum { BLOCK=64 }; FunDensProp d[BLOCK];size_t total=dft_batch_count(count);
    for(size_t base=0;base<total;base+=BLOCK) {
        size_t n=total-base<BLOCK ? total-base : BLOCK;
        for(size_t i=0;i<n;++i) {
            d[i].rhoa=d[i].rhob=.5*rho[base+i];
            d[i].grada=d[i].gradb=.5*grad[base+i];d[i].gradab=d[i].grada*d[i].gradb;
        }
#ifdef ENABLE_LIBXC
        if(selected_func==&LibxcFunctional && dalton_libxc_restricted_available()) {
            DaltonXCRestricted f[BLOCK];
            int status=dalton_libxc_evaluate_restricted(n,d,0,f);
            if(status==DALTON_XC_OK) {
                for(size_t i=0;i<n;++i)energy[base+i]=f[i].energy;
                continue;
            }
            if(status!=DALTON_XC_ARGUMENT)dalton_quit("LIBXC: restricted energy block failed.");
        }
#endif
        dft_functional_batch(n,d,0,NULL,NULL,0,energy+base);
    }
}
void FSYM(dftpot1_block)(const integer *count, const FunDensProp *density,
                        const real *w, const integer *triplet, SecondDrv *v)
{
    enum { BLOCK=64 }; FunSecondFuncDrv r[BLOCK];size_t total=dft_batch_count(count);
    for(size_t base=0;base<total;base+=BLOCK) {
        size_t n=total-base<BLOCK ? total-base : BLOCK;
#ifdef ENABLE_LIBXC
        if (selected_func==&LibxcFunctional && !*triplet && dalton_libxc_restricted_available()) {
            DaltonXCRestricted f[BLOCK];
            int status=dalton_libxc_evaluate_restricted(n,density+base,2,f);
            if (status==DALTON_XC_OK) {
                for(size_t i=0;i<n;++i) {
                    dalton_libxc_restricted_second_apply(f+i,w[base+i],
                        density[base+i].grada+density[base+i].gradb,v+base+i);
                    if(density[base+i].rhoa+density[base+i].rhob<=1e-14)
                        memset(v+base+i,0,sizeof(*v));
                }
                continue;
            }
            if (status!=DALTON_XC_ARGUMENT) dalton_quit("LIBXC: restricted second block failed.");
        }
#endif
        dft_functional_batch(n,density+base,2,w+base,r,sizeof(*r),NULL);
        for(size_t i=0;i<n;++i) {
            if(density[base+i].rhoa+density[base+i].rhob<=1e-14)drv2_clear(r+i);
            memset(v+base+i,0,sizeof(*v));
            dftpot1_apply(v+base+i,r+i,triplet);
        }
    }
}
void FSYM(dftptfh_block)(const integer *count, const real *rho, const real *grad,
                        const real *hes, const real *w, real *v)
{
    enum { BLOCK=64 };FunDensProp d[BLOCK];FunSecondFuncDrv r[BLOCK];
    size_t total=dft_batch_count(count);
#ifdef ENABLE_LIBXC
    if(selected_func==&LibxcFunctional)dalton_libxc_require_response_order(2);
#endif
    for(size_t base=0;base<total;base+=BLOCK) {
        size_t n=total-base<BLOCK ? total-base : BLOCK;
        for(size_t i=0;i<n;++i) {
            size_t p=base+i;
            double g=sqrt(grad[3*p]*grad[3*p]+grad[3*p+1]*grad[3*p+1]+grad[3*p+2]*grad[3*p+2]);
            if(g<1e-20)g=1e-20;
            d[i].rhoa=d[i].rhob=.5*rho[p];d[i].grada=d[i].gradb=.5*g;
            d[i].gradab=d[i].grada*d[i].gradb;
            if(d[i].rhoa<1e-20)d[i].rhoa=d[i].rhob=1e-20;
            if(d[i].grada<1e-20)d[i].grada=d[i].gradb=1e-20;
        }
        dft_functional_batch(n,d,2,w+base,r,sizeof(*r),NULL);
        for(size_t i=0;i<n;++i) {
            size_t p=base+i;
            if(rho[p]>1e-13)dftptfh_apply(grad+3*p,hes+6*p,v+2*p,r+i);
            else v[2*p]=v[2*p+1]=0;
        }
    }
}

void FSYM(vxcfab_block)(const integer *count, const FunDensProp *density,
                        const real *weight, real *v)
{
    enum { BLOCK=64 };FunDensProp d[BLOCK];FunFirstFuncDrv r[BLOCK];
    size_t total=dft_batch_count(count);
    for(size_t base=0;base<total;base+=BLOCK) {
        size_t n=total-base<BLOCK ? total-base : BLOCK;
        for(size_t i=0;i<n;++i) {
            d[i]=density[base+i];
            if(d[i].rhoa<1e-13)d[i].rhoa=1e-13;
            if(d[i].rhob<1e-13)d[i].rhob=1e-13;
            if(d[i].grada<1e-13)d[i].grada=1e-13;
            if(d[i].gradb<1e-13)d[i].gradb=1e-13;
            if(d[i].gradab<1e-13)d[i].gradab=1e-13;
        }
        dft_functional_batch(n,d,1,weight+base,r,sizeof(*r),NULL);
        for(size_t i=0;i<n;++i) {
            size_t p=base+i;
            v[5*p]=r[i].df1000;v[5*p+1]=r[i].df0100;
            v[5*p+2]=r[i].df0010;v[5*p+3]=r[i].df0001;v[5*p+4]=r[i].df00001;
        }
    }
}
