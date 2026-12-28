!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  Fixed-form Fortran bridge between free-form F90 SA-MCSCF / SA-RESPONSE /
!  AIM-WFX modules and Dalton's fixed-form common-block headers.
!
      SUBROUTINE SAMCSCF_WRITE_IFC_HOOK(LUSIFC_IN,LAB123_IN)
      use sir_samcscf, only: samcscf_write_sirifc
      use sir_krgasscf, only: krgasscf_write_sirifc
#include "implicit.h"
#include "maxorb.h"
#include "infpar.h"
      INTEGER LUSIFC_IN
      CHARACTER*8 LAB123_IN(3)
      IF (MYNUM .NE. MASTER) RETURN
      CALL SAMCSCF_WRITE_SIRIFC(LUSIFC_IN,LAB123_IN)
      CALL KRGASSCF_WRITE_SIRIFC(LUSIFC_IN,LAB123_IN)
      RETURN
      END
C
      SUBROUTINE SAMC_GET_MPI_INFO(MYRANK_OUT,NUMPROCS_OUT)
#include "implicit.h"
#include "maxorb.h"
#include "infpar.h"
      INTEGER MYRANK_OUT, NUMPROCS_OUT
      MYRANK_OUT   = MYNUM - MASTER
      NUMPROCS_OUT = NODTOT + 1
      RETURN
      END
C
      SUBROUTINE SAMC_GET_ORB_DIMS(NSYM_O,NORBT_O,NBAST_O,NCMOT_O,
     &   NISHT_O,NASHT_O,NOCCT_O,NSSHT_O,NACTEL_O,MCTYPE_O,
     &   NWOPT_O,NWOPH_O,NNORBT_O,NNORBX_O,N2ORBX_O,NNASHX_O,N2ASHX_O,
     &   NNBASX_O,N2BASX_O,POTNUC_O,THRMC_O,MAXMAC_O,IMCCNO_O,
     &   LUPRI_O,LUW4_O,LUSIFC_O,
     &   NISH_O,NASH_O,NOCC_O,NSSH_O,NORB_O,NBAS_O,
     &   IORB_O,IBAS_O,ICMO_O,IIORB_O,IASH_O,
     &   ISX_O,ISW_O,ISMO_O,JWOP_O,MULD2H_O,REP_O)
#include "implicit.h"
#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infvar.h"
#include "infind.h"
#include "inftap.h"
#include "infpri.h"
#include "pgroup.h"
      INTEGER NISH_O(8),NASH_O(8),NOCC_O(8),NSSH_O(8),NORB_O(8),
     &        NBAS_O(8),IORB_O(8),IBAS_O(8),ICMO_O(8),IIORB_O(8),
     &        IASH_O(8),ISX_O(*),ISW_O(*),ISMO_O(*),JWOP_O(2,*),
     &        MULD2H_O(8,8)
      CHARACTER*3 REP_O(0:7)
C
      NSYM_O   = NSYM
      NORBT_O  = NORBT
      NBAST_O  = NBAST
      NCMOT_O  = NCMOT
      NISHT_O  = NISHT
      NASHT_O  = NASHT
      NOCCT_O  = NOCCT
      NSSHT_O  = NSSHT
      NACTEL_O = NACTEL
      MCTYPE_O = MCTYPE
      NWOPT_O  = NWOPT
      NWOPH_O  = NWOPH
      NNORBT_O = NNORBT
      NNORBX_O = NNORBX
      N2ORBX_O = N2ORBX
      NNASHX_O = NNASHX
      N2ASHX_O = N2ASHX
      NNBASX_O = NNBASX
      N2BASX_O = N2BASX
      POTNUC_O = POTNUC
      THRMC_O  = THRMC
      MAXMAC_O = MAXMAC
      IMCCNO_O = IMCCNO
      LUPRI_O  = LUPRI
      LUW4_O   = LUW4
      LUSIFC_O = LUSIFC
      DO I = 1, 8
         NISH_O(I)  = NISH(I)
         NASH_O(I)  = NASH(I)
         NOCC_O(I)  = NOCC(I)
         NSSH_O(I)  = NSSH(I)
         NORB_O(I)  = NORB(I)
         NBAS_O(I)  = NBAS(I)
         IORB_O(I)  = IORB(I)
         IBAS_O(I)  = IBAS(I)
         ICMO_O(I)  = ICMO(I)
         IIORB_O(I) = IIORB(I)
         IASH_O(I)  = IASH(I)
         REP_O(I-1) = REP(I-1)
         DO J = 1, 8
            MULD2H_O(J,I) = MULD2H(J,I)
         END DO
      END DO
      DO I = 1, NORBT
         ISX_O(I)  = ISX(I)
         ISW_O(I)  = ISW(I)
         ISMO_O(I) = ISMO(I)
      END DO
      DO I = 1, NWOPH
         JWOP_O(1,I) = JWOP(1,I)
         JWOP_O(2,I) = JWOP(2,I)
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_GET_CODATA_ALPHA(ALPHAC_O)
#include "implicit.h"
#include "codata.h"
      ALPHAC_O = ALPHAC
      RETURN
      END
C
      SUBROUTINE SAMC_GET_RSP_FREQS(NFREQ_O,FREQ_O,MAX_F)
#include "implicit.h"
#include "infrsp.h"
      INTEGER NFREQ_O, MAX_F
      REAL*8 FREQ_O(MAX_F)
      NFREQ_O = MIN(MAX(0,NFREQ), MAX_F)
      DO I = 1, NFREQ_O
         FREQ_O(I) = FREQ(I)
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_GET_EFIELD_INFO(NFLD_O,EFLD_O,LFLD_O,DIPNUC_O)
#include "implicit.h"
#include "maxorb.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "infinp.h"
#include "nuclei.h"
#include "symmet.h"
      REAL*8 EFLD_O(*), DIPNUC_O(3)
      CHARACTER*8 LFLD_O(*)
C
      NFLD_O = NFIELD
      DO I = 1, NFIELD
         EFLD_O(I) = EFIELD(I)
         LFLD_O(I) = LFIELD(I)
      END DO
      DIPNUC_O(1) = 0.0D0
      DIPNUC_O(2) = 0.0D0
      DIPNUC_O(3) = 0.0D0
      DO ICENT = 1, NUCIND
         DO IREP = 0, MAXREP
            IF (IAND(ISTBNU(ICENT),IREP) .EQ. 0) THEN
               DIPNUC_O(1) = DIPNUC_O(1)
     &            + PT(IAND(ISYMAX(1,1),IREP))*CORD(1,ICENT)
     &              *CHARGE(ICENT)
               DIPNUC_O(2) = DIPNUC_O(2)
     &            + PT(IAND(ISYMAX(2,1),IREP))*CORD(2,ICENT)
     &              *CHARGE(ICENT)
               DIPNUC_O(3) = DIPNUC_O(3)
     &            + PT(IAND(ISYMAX(3,1),IREP))*CORD(3,ICENT)
     &              *CHARGE(ICENT)
            END IF
         END DO
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_READ_INIT_CMO(CMO)
#include "implicit.h"
      DIMENSION CMO(*)
      CALL READMO(CMO,9)
      RETURN
      END
C
      SUBROUTINE SAMC_UPKWOP(NWOPT_IN,WOP_IN,UPWOP_OUT)
#include "implicit.h"
#include "inforb.h"
#include "infvar.h"
      DIMENSION WOP_IN(*), UPWOP_OUT(NORBT,NORBT)
      CALL DZERO(UPWOP_OUT,N2ORBX)
      IF (NWOPT_IN .GT. 0) THEN
         CALL UPKWOP(NWOPT_IN,JWOP,WOP_IN,UPWOP_OUT)
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_QUERY_GROUP_DIM(IGRPSYM,IGRPSPIN,NCONF_O,
     &                                NCDETS_O,LCINDX_O,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "infdim.h"
#include "infpri.h"
#include "spinfo.h"
      DIMENSION WRK(LFREE)
      LSYMSV   = LSYM
      ISPNSV   = ISPIN
      MS2SV    = MS2
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
      LSYM     = IGRPSYM
      ISPIN    = IGRPSPIN
      IF (FLAG(27)) THEN
         MS2 = ISPIN - 1
      ELSE
         MS2 = MOD(ISPIN - 1, 2)
      END IF
      SPIN  = 0.5D0*DBLE(ISPIN-1)
      MULTS = -999
      CALL SETCI(NCONF_O,NCDETS_O,IGRPSYM,WRK,LFREE,0)
      LCINDX_O = MAX(1,LCINDX)
      LSYM   = LSYMSV
      ISPIN  = ISPNSV
      MS2    = MS2SV
      MULTS  = -999
      SPIN   = 0.5D0*DBLE(ISPIN-1)
      IPRCIX = IPRCX_SV
      RETURN
      END
C
      SUBROUTINE SAMC_ACTIVATE_GROUP(IGRPSYM,IGRPSPIN,USE_DET_ONLY,
     &   NCONF_O,NCDETS_O,LCINDX_O,INDXCI,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infvar.h"
#include "infdim.h"
#include "inflin.h"
#include "infpri.h"
#include "spinfo.h"
#include "cbgetdis.h"
      LOGICAL USE_DET_ONLY, FLG27_SV
      DIMENSION INDXCI(*), WRK(LFREE)
C     (CI string information: REAL*8 work storage, like XNDXCI in SIRIUS)
      REAL*8 INDXCI
C
      FLG27_SV = FLAG(27)
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
      IF (USE_DET_ONLY) FLAG(27) = .TRUE.
      LSYM  = IGRPSYM
      ISPIN = IGRPSPIN
      IF (USE_DET_ONLY) THEN
         MS2 = MOD(NACTEL,2)
      ELSE IF (FLAG(27)) THEN
         MS2 = ISPIN - 1
      ELSE
         MS2 = MOD(ISPIN - 1, 2)
      END IF
      SPIN  = 0.5D0*DBLE(ISPIN-1)
      MULTS = -999
      CALL SETCI(NCONF_O,NCDETS_O,IGRPSYM,WRK,LFREE,0)
      NCONF    = NCONF_O
      NCDETS   = NCDETS_O
      NCONDI   = MAX(1,NCONF)
      NWOPDI   = MAX(1,NWOPT)
      JWOPSY   = 1
      LSYMRF   = LSYM
      LSYMPT   = 1
      LSYMST   = LSYM
      NCONRF   = NCONF
      NCONST   = NCONF
      NWOPPT   = NWOPT
      NVARPT   = NCONF + NWOPT
      NVAR     = NCONF + NWOPT
      NVARH    = NCONF + NWOPH
      IADH2    = -1
      IADH2X   = -1
      IADH2D   = -1
      DISTYP   = 1
      IADINT   = -1
      LCINDX_O = MAX(1,LCINDX)
      IF (NASHT .GT. 0 .AND. MCTYPE .GT. 0) THEN
         CALL GETCIX(INDXCI,IGRPSYM,IGRPSYM,WRK,LFREE,0)
      END IF
      IF (FLAG(27) .NEQV. FLG27_SV) MULTS = -999
      FLAG(27) = FLG27_SV
      IPRCIX   = IPRCX_SV
      RETURN
      END
C
      SUBROUTINE SAMC_TRANSFORM_INTS(ITRLVL_IN,CMO,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inftap.h"
#include "inftra.h"
      DIMENSION CMO(*), WRK(LFREE)
      LOGICAL USEDRC_SV
      USEDRC_SV = USEDRC
      USEDRC    = .TRUE.
      IF (LUINTM .LE. 0) THEN
         FLAG(14) = .TRUE.
         FLAG(34) = .FALSE.
         CALL SIR_INTOPEN
      END IF
      FLAG(14)  = .FALSE.
      FLAG(34)  = .FALSE.
      JTRLVL    = ITRLVL_IN
      CALL TRACTL(JTRLVL,CMO,WRK,LFREE)
      USEDRC    = USEDRC_SV
      RETURN
      END
C
      SUBROUTINE SAMC_EVAL_FOCK_H2_GRAD(CMO,DV,PV,EMY_O,EACT_O,
     &   FC,FV,FQ,FCAC,H2AC,ORDIAG_O,GORB_O,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infvar.h"
#include "infpri.h"
#include "cbgetdis.h"
      DIMENSION CMO(*),DV(*),PV(*),FC(*),FV(*),FQ(*),FCAC(*),H2AC(*),
     &          ORDIAG_O(*),GORB_O(*),WRK(LFREE)
C
      IADH2  = -1
      IADH2X = -1
      IADH2D = -1
      CALL FCKMAT((NASHT.EQ.0),DV,CMO,EMY_O,FC,FV,WRK,LFREE)
      IF (NASHT .EQ. 0) CALL DZERO(FV,NNORBT)
      IF (NWOPT .GT. 0) CALL DZERO(ORDIAG_O,NWOPT)
      IF (NASHT .GE. 1) CALL GETAC(FC,FCAC)
      IF (NASHT .GT. 1) THEN
         KUDV = 1
         KW2  = KUDV + MAX(1,N2ASHX)
         LW2  = LFREE - KW2 + 1
         CALL GETH2(DV,PV,H2AC,FQ,ORDIAG_O,.FALSE.,WRK(KW2),LW2)
         EACT_O = ENRACT(DV,FCAC,FQ)
      ELSE IF (NASHT .EQ. 1) THEN
         IF (NACTEL .GE. 2) THEN
            KUDV = 1
            KW2  = KUDV + MAX(1,N2ASHX)
            LW2  = LFREE - KW2 + 1
            CALL GETH2(DV,PV,H2AC,FQ,ORDIAG_O,.FALSE.,WRK(KW2),LW2)
         ELSE
            CALL DZERO(FQ,NORBT)
            H2AC(1) = 0.0D0
         END IF
         EACT_O = ENRACT(DV,FCAC,FQ)
      ELSE
         EACT_O = 0.0D0
      END IF
      IF (NWOPT .GT. 0) THEN
         CALL ORDIAG(DV,PV,FC,FV,FQ,H2AC,ORDIAG_O,.TRUE.,0)
         KUDV = 1
         IF (NASHT .GT. 0) CALL DSPTSI(NASHT,DV,WRK(KUDV))
         CALL DZERO(GORB_O,NWOPH)
         CALL ORBGRD(NWOPH,WRK(KUDV),FC,FV,FQ,GORB_O)
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_CIDIAG(ICSYM,FCAC,H2AC,INDXCI,DIAGC,WRK,LFREE)
#include "implicit.h"
#include "cbgetdis.h"
      DIMENSION FCAC(*),H2AC(*),INDXCI(*),DIAGC(*),WRK(LFREE)
      REAL*8 INDXCI
      DISTYP = 1
      IADINT = IADH2
      CALL CIDIAG(ICSYM,.FALSE.,FCAC,H2AC,INDXCI,DIAGC,WRK,LFREE)
      RETURN
      END
C
      SUBROUTINE SAMC_CISIGC(NSIM,BCVECS,SCVECS,NCONF_IN,FCAC,H2AC,
     &                       INDXCI,WRK,LFREE)
      use lucita_mcscf_ci_cfg
#include "implicit.h"
#include "cbgetdis.h"
      DIMENSION BCVECS(*),SCVECS(*),FCAC(*),H2AC(*),INDXCI(*),WRK(LFREE)
      REAL*8 INDXCI
      DISTYP = 1
      IADINT = IADH2
      cref_is_active_bvec_for_sigma = .true.
      CALL CISIGC(NSIM,BCVECS,SCVECS,NCONF_IN,FCAC,H2AC,INDXCI,
     &            WRK,LFREE)
      RETURN
      END
C
      SUBROUTINE SAMC_MAKE_STATE_RDMS(ICSYM,NCONF_IN,NCDETS_IN,
     &   CSFVEC,DETVEC,DV_PK,PV_PK,UDV_SQ,P2_CHEM,INDXCI,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
      DIMENSION CSFVEC(*),DETVEC(*),DV_PK(*),PV_PK(*),
     &          UDV_SQ(*),P2_CHEM(*),INDXCI(*),WRK(LFREE)
      REAL*8 INDXCI
C
      IF (NASHT .EQ. 0) THEN
         DETVEC(1) = CSFVEC(1)
         RETURN
      END IF
      IF (NASHT .EQ. 1 .AND. NACTEL .LT. 2) THEN
         DV_PK(1)   = DBLE(NACTEL)
         PV_PK(1)   = 0.0D0
         UDV_SQ(1)  = DBLE(NACTEL)
         P2_CHEM(1) = 0.0D0
         DETVEC(1)  = CSFVEC(1)
         RETURN
      END IF
C
      CALL MAKDM(CSFVEC,DV_PK,PV_PK,INDXCI,WRK,LFREE)
      CALL DSPTSI(NASHT,DV_PK,UDV_SQ)
C
      IF (NASHT .GT. 1 .AND. MCTYPE .GT. 0 .AND. .NOT.FLAG(27)) THEN
         CALL GETDETS(ICSYM,NCONF_IN,NCDETS_IN,INDXCI,CSFVEC,DETVEC,
     &                WRK,LFREE)
      ELSE
         CALL DCOPY(NCONF_IN,CSFVEC,1,DETVEC,1)
      END IF
C
      IF (NASHT .EQ. 1) THEN
         P2_CHEM(1) = 2.0D0*PV_PK(1)
      ELSE
         CALL DZERO(UDV_SQ,N2ASHX)
         CALL DZERO(P2_CHEM,N2ASHX*N2ASHX)
         KFREE = 1
         CALL DENSID(ICSYM,ICSYM,NCDETS_IN,NCDETS_IN,DETVEC,DETVEC,
     &               UDV_SQ,P2_CHEM,2,.FALSE.,.FALSE.,.FALSE.,0,0,
     &               .FALSE.,INDXCI,WRK,KFREE,LFREE)
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_ORBLIN(NOSIM,BOVECS,SOVECS_OUT,CMO,GORB,DV,PV,
     &                       FC,FV,WRK,LFREE)
#include "implicit.h"
#include "infvar.h"
      DIMENSION BOVECS(*),SOVECS_OUT(*),CMO(*),GORB(*),DV(*),PV(*),
     &          FC(*),FV(*),WRK(LFREE)
      KFREE = 1
      CALL ORBLIN(NOSIM,BOVECS,CMO,GORB,DV,PV,FC,FV,WRK,KFREE,LFREE)
      CALL DCOPY(NOSIM*NWOPT,WRK(1),1,SOVECS_OUT,1)
      RETURN
      END
C
      SUBROUTINE SAMC_KCO_VEC(BOVEC,KCO_OUT,NCONF_IN,CMO,CREF,EACT,
     &   GORB,DV,PV,FC,FV,FCAC,H2AC,INDXCI,WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
      DIMENSION BOVEC(*),KCO_OUT(*),CMO(*),CREF(*),GORB(*),DV(*),PV(*),
     &          FC(*),FV(*),FCAC(*),H2AC(*),INDXCI(*),WRK(LFREE)
C     (KCO_OUT holds the real CI part of the linear transformation)
      REAL*8 KCO_OUT, INDXCI
      KFREE = 1
      CALL LINTRN(0,1,DUMMY,BOVEC,CMO,CREF,EACT,GORB,DV,PV,
     &            FC,FV,FCAC,H2AC,INDXCI,WRK,KFREE,LFREE)
      CALL DCOPY(NCONF_IN,WRK(1),1,KCO_OUT,1)
      RETURN
      END
C
      SUBROUTINE SAMC_KOC_VEC(BCVEC,KOC_OUT,NCONF_IN,NWOPT_IN,CMO,
     &   CREF,EACT,GORB,DV,PV,FC,FV,FCAC,H2AC,INDXCI,WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
      DIMENSION BCVEC(*),KOC_OUT(*),CMO(*),CREF(*),GORB(*),DV(*),PV(*),
     &          FC(*),FV(*),FCAC(*),H2AC(*),INDXCI(*),WRK(LFREE)
C     (KOC_OUT holds the real orbital part of the linear transformation)
      REAL*8 KOC_OUT, INDXCI
      KFREE = 1
      CALL LINTRN(1,0,BCVEC,DUMMY,CMO,CREF,EACT,GORB,DV,PV,
     &            FC,FV,FCAC,H2AC,INDXCI,WRK,KFREE,LFREE)
      CALL DCOPY(NWOPT_IN,WRK(1+NCONF_IN),1,KOC_OUT,1)
      RETURN
      END
C
      SUBROUTINE SAMC_DET_TDM(ISYM_BRA,ISYM_KET,NDET_BRA,NDET_KET,
     &   DET_BRA,DET_KET,ISPIN1,ISPIN2,RHO1_OUT,WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infdim.h"
#include "infpri.h"
#include "spinfo.h"
      DIMENSION DET_BRA(*),DET_KET(*),RHO1_OUT(NASHT,NASHT),WRK(LFREE)
      LOGICAL FLG27_SV
C
      CALL DZERO(RHO1_OUT,N2ASHX)
      IF (NASHT .EQ. 0) RETURN
      IF (NASHT .EQ. 1 .AND. NACTEL .LT. 2) THEN
         IF (ISYM_BRA .EQ. ISYM_KET .AND. NACTEL .EQ. 1) THEN
            RHO1_OUT(1,1) = DET_BRA(1)*DET_KET(1)
         END IF
         RETURN
      END IF
C
      FLG27_SV = FLAG(27)
      LSYMSV   = LSYM
      ISPNSV   = ISPIN
      MS2SV    = MS2
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
C
      FLAG(27) = .TRUE.
      MS2      = MOD(NACTEL,2)
      ISPIN    = MS2 + 1
      SPIN     = 0.5D0*DBLE(ISPIN-1)
      LSYM     = ISYM_KET
      MULTS    = -999
      CALL SETCI(NCONF_DUM,NCDET_DUM,ISYM_KET,WRK,LFREE,0)
      KINDX = 1
      KW1   = KINDX + MAX(1,LCINDX)
      LW1   = LFREE - KW1 + 1
      CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_BRA,WRK(KW1),LW1,0)
C
C     Note DENSID computes <CR | E_alpha(IJ) + (-1)^(ISPIN1+ISPIN2) E_beta(IJ) | CL>,
C     so CL = DET_KET and CR = DET_BRA gives <DET_BRA | ... | DET_KET>.
C
      KFREE_D = 1
      CALL DENSID(ISYM_KET,ISYM_BRA,NDET_KET,NDET_BRA,DET_KET,DET_BRA,
     &            RHO1_OUT,DUMMY,2,.FALSE.,.FALSE.,.TRUE.,
     &            ISPIN1,ISPIN2,.TRUE.,WRK(KINDX),WRK(KW1),KFREE_D,LW1)
C
      FLAG(27) = FLG27_SV
      LSYM     = LSYMSV
      ISPIN    = ISPNSV
      MS2      = MS2SV
      MULTS    = -999
      SPIN     = 0.5D0*DBLE(ISPIN-1)
      IPRCIX   = IPRCX_SV
      RETURN
      END
C
      SUBROUTINE SAMC_SPIN_TDM_HIGHMS(ISYM_BRA,ISYM_KET,ICSPIN,
     &   NCONF_BRA_IN,NCONF_KET_IN,CSF_BRA,CSF_KET,RHO_SPIN_OUT,
     &   WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infdim.h"
#include "infpri.h"
#include "spinfo.h"
      DIMENSION CSF_BRA(*),CSF_KET(*),RHO_SPIN_OUT(NASHT,NASHT),
     &          WRK(LFREE)
      LOGICAL FLG27_SV
C
      CALL DZERO(RHO_SPIN_OUT,N2ASHX)
      IF (NASHT .EQ. 0 .OR. ICSPIN .LE. 1) RETURN
      IF (NASHT .EQ. 1 .AND. NACTEL .EQ. 1) THEN
         IF (ISYM_BRA .EQ. ISYM_KET) THEN
            RHO_SPIN_OUT(1,1) = CSF_BRA(1)*CSF_KET(1)
         END IF
         RETURN
      END IF
C
      FLG27_SV = FLAG(27)
      LSYMSV   = LSYM
      ISPNSV   = ISPIN
      MS2SV    = MS2
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
C
C     Convert both bra and ket CSFs to high-spin MS2 = ICSPIN - 1 determinants
C
      ISPIN = ICSPIN
      MS2   = ICSPIN - 1
      SPIN  = 0.5D0*DBLE(ICSPIN-1)
C
      FLAG(27) = FLG27_SV
      LSYM  = ISYM_BRA
      MULTS = -999
      CALL SETCI(NC_B,ND_B,ISYM_BRA,WRK,LFREE,0)
      LC_B = MAX(1,LCINDX)
C
      LSYM  = ISYM_KET
      MULTS = -999
      CALL SETCI(NC_K,ND_K,ISYM_KET,WRK,LFREE,0)
      LC_K = MAX(1,LCINDX)
C
      FLAG(27) = .TRUE.
      LSYM  = ISYM_KET
      MULTS = -999
      CALL SETCI(NC_DUM,ND_DUM,ISYM_KET,WRK,LFREE,0)
      LC_D = MAX(1,LCINDX)
      FLAG(27) = FLG27_SV
C
      KDET_B = 1
      KDET_K = KDET_B + MAX(1,ND_B)
      KINDX  = KDET_K + MAX(1,ND_K)
      KW1    = KINDX  + MAX(LC_B,MAX(LC_K,LC_D)) + 200
      LW1    = LFREE  - KW1 + 1
C
      IF (NASHT .GT. 1 .AND. MCTYPE .GT. 0 .AND. .NOT.FLG27_SV) THEN
         FLAG(27) = .FALSE.
         ISPIN    = ICSPIN
         MS2      = ICSPIN - 1
         LSYM     = ISYM_BRA
         MULTS    = -999
         CALL SETCI(NC_B,ND_B,ISYM_BRA,WRK(KW1),LW1,0)
         CALL GETCIX(WRK(KINDX),ISYM_BRA,ISYM_BRA,WRK(KW1),LW1,0)
         CALL GETDETS(ISYM_BRA,NCONF_BRA_IN,ND_B,WRK(KINDX),
     &                CSF_BRA,WRK(KDET_B),WRK(KW1),LW1)
      ELSE
         ND_B = NCONF_BRA_IN
         CALL DCOPY(ND_B,CSF_BRA,1,WRK(KDET_B),1)
      END IF
C
      IF (NASHT .GT. 1 .AND. MCTYPE .GT. 0 .AND. .NOT.FLG27_SV) THEN
         FLAG(27) = .FALSE.
         ISPIN    = ICSPIN
         MS2      = ICSPIN - 1
         LSYM     = ISYM_KET
         MULTS    = -999
         CALL SETCI(NC_K,ND_K,ISYM_KET,WRK(KW1),LW1,0)
         CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_KET,WRK(KW1),LW1,0)
         CALL GETDETS(ISYM_KET,NCONF_KET_IN,ND_K,WRK(KINDX),
     &                CSF_KET,WRK(KDET_K),WRK(KW1),LW1)
      ELSE
         ND_K = NCONF_KET_IN
         CALL DCOPY(ND_K,CSF_KET,1,WRK(KDET_K),1)
      END IF
C
      FLAG(27) = .TRUE.
      ISPIN    = ICSPIN
      MS2      = ICSPIN - 1
      LSYM     = ISYM_KET
      MULTS    = -999
      CALL SETCI(NC_DUM,ND_DUM,ISYM_KET,WRK(KW1),LW1,0)
      CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_BRA,WRK(KW1),LW1,0)
      KFREE_D = 1
      CALL DENSID(ISYM_KET,ISYM_BRA,ND_K,ND_B,WRK(KDET_K),WRK(KDET_B),
     &            RHO_SPIN_OUT,DUMMY,2,.FALSE.,.FALSE.,.TRUE.,
     &            1,0,.TRUE.,WRK(KINDX),WRK(KW1),KFREE_D,LW1)
C
      FLAG(27) = FLG27_SV
      LSYM     = LSYMSV
      ISPIN    = ISPNSV
      MS2      = MS2SV
      MULTS    = -999
      SPIN     = 0.5D0*DBLE(ISPIN-1)
      IPRCIX   = IPRCX_SV
      RETURN
      END
C
      SUBROUTINE SAMC_CSF_TO_DET(ICSYM,ICSPIN,NCONF_IN,NCDETS_IN,
     &                           CSFVEC,DETVEC,INDXCI,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infpri.h"
#include "spinfo.h"
      DIMENSION CSFVEC(*),DETVEC(*),INDXCI(*),WRK(LFREE)
      REAL*8 INDXCI
      IF (NASHT .GT. 1 .AND. MCTYPE .GT. 0 .AND. .NOT.FLAG(27)) THEN
         LSYMSV   = LSYM
         ISPNSV   = ISPIN
         MS2SV    = MS2
         IPRCX_SV = IPRCIX
         IPRCIX   = 0
         LSYM     = ICSYM
         ISPIN    = ICSPIN
         MS2      = MOD(ISPIN - 1, 2)
         SPIN     = 0.5D0*DBLE(ISPIN-1)
         MULTS    = -999
         CALL SETCI(NC_DUM,ND_DUM,ICSYM,WRK,LFREE,0)
         CALL GETDETS(ICSYM,NCONF_IN,NCDETS_IN,INDXCI,CSFVEC,DETVEC,
     &                WRK,LFREE)
         LSYM   = LSYMSV
         ISPIN  = ISPNSV
         MS2    = MS2SV
         MULTS  = -999
         SPIN   = 0.5D0*DBLE(ISPIN-1)
         IPRCIX = IPRCX_SV
      ELSE
         CALL DCOPY(NCONF_IN,CSFVEC,1,DETVEC,1)
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_CISIG1_CROSS(ISYM_KET,ISYM_BRA,ICSPIN,
     &   NCONF_KET_IN,C_KET_CSF,V_ACT,NCONF_BRA_O,SIG_BRA_CSF,
     &   WRK,LFREE)
C
C     SIG_BRA = V * C_KET for a one-electron operator V (active block V_ACT)
C     that takes the CI space of symmetry ISYM_KET to that of ISYM_BRA;
C     C_KET and SIG_BRA are CSF vectors of spin multiplicity ICSPIN.
C
C     The SIRIUS CI routines hold CSF information for one symmetry at a time,
C     the reference symmetry LSYM (980820-hjaaj, see GETCIX and CISIGD): a CI
C     vector of any other symmetry must be a determinant vector. When
C     ISYM_BRA .ne. ISYM_KET the ket is therefore first expanded in
C     determinants (LSYM = ISYM_KET), and the sigma vector is then formed with
C     LSYM = ISYM_BRA, so that CISIGD returns it in the CSFs of ISYM_BRA.
C     (Passing both vectors as CSF vectors made CISIGD stop with
C     "NCVEC/NHCVEC disagree with NCSASM(:) in cisigd" whenever the active
C     orbitals span more than one irrep.)
C
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infdim.h"
#include "infpri.h"
#include "spinfo.h"
      DIMENSION C_KET_CSF(*),V_ACT(NASHT,NASHT),SIG_BRA_CSF(*),
     &          WRK(LFREE)
      LOGICAL FLG27_SV
C
      NCONF_BRA_O = 0
      IF (NASHT .EQ. 0) RETURN
      FLG27_SV = FLAG(27)
      LSYMSV   = LSYM
      ISPNSV   = ISPIN
      MS2SV    = MS2
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
C
      ISPIN = ICSPIN
      MS2   = MOD(ICSPIN - 1, 2)
      SPIN  = 0.5D0*DBLE(ICSPIN-1)
      LSYM  = ISYM_BRA
      MULTS = -999
      CALL SETCI(NC_BRA,ND_BRA,ISYM_BRA,WRK,LFREE,0)
      LC_BRA = MAX(1,LCINDX)
      NCONF_BRA_O = NC_BRA
      IF (NC_BRA .LE. 0) GOTO 900
      CALL DZERO(SIG_BRA_CSF,NC_BRA)
C
      IF (NASHT .EQ. 1 .AND. NACTEL .LT. 2) THEN
         IF (ISYM_BRA .EQ. ISYM_KET .AND. NACTEL .EQ. 1) THEN
            SIG_BRA_CSF(1) = V_ACT(1,1)*C_KET_CSF(1)
         END IF
         GOTO 900
      END IF
C
      LSYM  = ISYM_KET
      MULTS = -999
      CALL SETCI(NC_KET,ND_KET,ISYM_KET,WRK,LFREE,0)
      LC_KET = MAX(1,LCINDX)
      IF (NCONF_KET_IN .NE. NC_KET) THEN
         WRITE (LUPRI,'(/A,2I3,A,2I10)')
     &      ' SAMC_CISIG1_CROSS: ket symmetry, spin',ISYM_KET,ICSPIN,
     &      ': CI vector length and CI space dimension',
     &      NCONF_KET_IN,NC_KET
         CALL QUIT('SAMC_CISIG1_CROSS: ket CI vector length mismatch')
      END IF
C
C     Transpose V_ACT because CISIGD evaluates <KET | V_TR | BRA> -> <BRA | V | KET>
C
      KVTR  = 1
      KINDX = KVTR  + N2ASHX
      KDKET = KINDX + MAX(LC_BRA,LC_KET) + 200
      KW1   = KDKET + MAX(1,ND_KET)
      LW1   = LFREE - KW1 + 1
      IF (LW1 .LT. 1) CALL ERRWRK('SAMC_CISIG1_CROSS',KW1,LFREE)
      DO J = 1, NASHT
         DO I = 1, NASHT
            WRK(KVTR + (J-1)*NASHT + I - 1) = V_ACT(J,I)
         END DO
      END DO
      IF (ISYM_BRA .EQ. ISYM_KET .OR. FLAG(27)) THEN
C        ... both vectors are in the expansion of LSYM = ISYM_KET (CSFs,
C            or determinants with .DETERMINANTS)
         CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_BRA,WRK(KW1),LW1,0)
         CALL CISIGD(ISYM_KET,ISYM_BRA,NCONF_KET_IN,NC_BRA,C_KET_CSF,
     &               SIG_BRA_CSF,WRK(KVTR),DUMMY,.TRUE.,.TRUE.,
     &               WRK(KINDX),0,0,WRK(KW1),LW1)
      ELSE
C        ... ket: CSFs -> determinants, with the CSF information of ISYM_KET
         CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_KET,WRK(KW1),LW1,0)
         CALL GETDETS(ISYM_KET,NCONF_KET_IN,ND_KET,WRK(KINDX),
     &                C_KET_CSF,WRK(KDKET),WRK(KW1),LW1)
C        ... sigma with LSYM = ISYM_BRA: CISIGD takes the determinant ket
C            and returns SIG_BRA in the CSFs of ISYM_BRA
         LSYM  = ISYM_BRA
         MULTS = -999
         CALL SETCI(NC_DUM,ND_DUM,ISYM_BRA,WRK(KW1),LW1,0)
         CALL GETCIX(WRK(KINDX),ISYM_KET,ISYM_BRA,WRK(KW1),LW1,0)
         CALL CISIGD(ISYM_KET,ISYM_BRA,ND_KET,NC_BRA,WRK(KDKET),
     &               SIG_BRA_CSF,WRK(KVTR),DUMMY,.TRUE.,.TRUE.,
     &               WRK(KINDX),0,0,WRK(KW1),LW1)
      END IF
C
  900 CONTINUE
      FLAG(27) = FLG27_SV
      LSYM     = LSYMSV
      ISPIN    = ISPNSV
      MS2      = MS2SV
      MULTS    = -999
      SPIN     = 0.5D0*DBLE(ISPIN-1)
      IPRCIX   = IPRCX_SV
      RETURN
      END
C
      SUBROUTINE SAMC_SIRFCK_ONE(NBAST_IN,DAO_IN,FAO_OUT,IOP_SYM,
     &                           IFCTYP_IN,WRK,LFREE)
#include "implicit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
      DIMENSION DAO_IN(NBAST_IN,NBAST_IN), FAO_OUT(NBAST_IN,NBAST_IN),
     &          WRK(LFREE)
      INTEGER ISYMDM_ARR(1), IFCTYP_ARR(1)
      CALL DZERO(FAO_OUT,N2BASX)
      ISYMDM_ARR(1) = IOP_SYM
      IFCTYP_ARR(1) = IFCTYP_IN
      CALL SIRFCK(FAO_OUT,DAO_IN,1,ISYMDM_ARR,IFCTYP_ARR,DIRFCK,
     &            WRK,LFREE)
      RETURN
      END
C
      SUBROUTINE SAMC_ROTATE_MOS(XKAP,CMO,WRK,LFREE)
#include "implicit.h"
#include "infvar.h"
      DIMENSION XKAP(*),CMO(*),WRK(LFREE)
      JWOPSY = 1
      CALL MO_ROTATE(XKAP,CMO,WRK,LFREE)
      RETURN
      END
C
      SUBROUTINE SAMC_REORTH_MOS(CMO,WRK,LFREE)
#include "implicit.h"
#include "priunit.h"
#include "inforb.h"
#include "infdim.h"
      DIMENSION CMO(*),WRK(LFREE)
      KSOVLP = 1
      KWRK2  = KSOVLP + NNBAST
      CALL RDONEL('OVERLAP ',.TRUE.,WRK(KSOVLP),NNBAST)
      DO ISYM = 1, NSYM
         NORBI = NORB(ISYM)
         IF (NORBI .GT. 0) THEN
            NBASI = NBAS(ISYM)
            ISTS  = KSOVLP + IIBAS(ISYM)
            ISTC  = 1 + ICMO(ISYM)
            CALL NORM(WRK(ISTS),CMO(ISTC),NBASI,NORBI,WRK(KWRK2),
     &                1.0D-4,IRETUR)
            IF (IRETUR .GE. 1) CALL QUIT('SAMC_REORTH_MOS: lin. dep.')
         END IF
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_SAVE_FINAL_FILES(LSYM_REF,ISPIN_REF,ISTATE_REF,
     &   EMCSCF_VAL,EMY_VAL,EACT_VAL,GRDNRM_VAL,ITMAC_VAL,
     &   CMO,CREF_REF,NCONF_REF,CIDIAG_REF,ORDIAG_IN,OCCUP,
     &   DV_AVG,PV_AVG,FC,FV,FQ,FCAC,H2AC,GORB_AVG,INDXCI_REF,
     &   WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infvar.h"
#include "infopt.h"
#include "inftap.h"
#include "infpri.h"
#include "exeinf.h"
#include "spinfo.h"
      DIMENSION CMO(*),CREF_REF(*),CIDIAG_REF(*),ORDIAG_IN(*),OCCUP(*),
     &          DV_AVG(*),PV_AVG(*),FC(*),FV(*),FQ(*),FCAC(*),H2AC(*),
     &          GORB_AVG(*),WRK(LFREE)
C     The CI index (string information) array is REAL*8 work storage in
C     both callers (sa_grp_indxci and SAMC_SAVE_KR_SIRIFC); it was
C     implicitly INTEGER here, a type mismatch with SAMC_SAVE_KR_SIRIFC
      REAL*8 INDXCI_REF(*)
      CHARACTER*8 LAB123(3), STAKEY
      DATA LAB123 /'********','********','********'/
C
      CALL GETDAT(LAB123(2),LAB123(3))
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
      LSYM   = LSYM_REF
      ISPIN  = ISPIN_REF
      MS2    = MOD(ISPIN_REF - 1, 2)
      SPIN   = 0.5D0*DBLE(ISPIN-1)
      MULTS  = -999
      CALL SETCI(NC_DUM,ND_DUM,LSYM_REF,WRK,LFREE,0)
      IPRCIX = IPRCX_SV
      ISTATE = ISTATE_REF
      EMCSCF = EMCSCF_VAL
      EMY    = EMY_VAL
      EACTIV = EACT_VAL
      GRDNRM = GRDNRM_VAL
      ITMAC  = ITMAC_VAL
      GNORM(1) = 0.0D0
      GNORM(2) = GRDNRM_VAL
      GNORM(3) = GRDNRM_VAL
C
      NC4    = MAX(4,NCONF_REF)
      NW4    = MAX(4,NWOPT)
      NORBT4 = MAX(4,NORBT)
      NCMOT4 = MAX(4,NCMOT)
      WRITE(STAKEY,'(2I4)') 1, -1
C
C     Write SIRIUS.RST (LUIT1) for SIROUT and SIRPOP
C
      CALL NEWIT1
      WRITE(LUIT1) LAB123(1),LAB123(2),'(SAMC)  ','OLDORB  '
      CALL WRITT(LUIT1,NCMOT4,CMO)
      WRITE(LUIT1) LAB123(1),STAKEY,'(SAMC)  ','STARTVEC'
      CALL WRITT(LUIT1,NC4,CREF_REF)
      WRITE(LUIT1) LAB123(1),LAB123(2),'(SAMC)  ','NATOCC  '
      CALL WRITT(LUIT1,NORBT4,OCCUP)
      WRITE(LUIT1) LAB123(1),LAB123(2),'(SAMC)  ','NEWORB  '
      CALL WRITT(LUIT1,NCMOT4,CMO)
      WRITE(LUIT1) LAB123(1),LAB123(2),LAB123(3),'EODATA  '
      REWIND LUIT1
      NEWCMO = .TRUE.
C
C     Write CIDIAG2 and ORBDIAG on LUIT2 for WR_SIRIFC
C
      IF (LUIT2 .LE. 0) THEN
         CALL GPOPEN(LUIT2,'SIRIUS.IT2','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      REWIND LUIT2
      IF (NCONF_REF .GT. 1) THEN
         WRITE(LUIT2) LAB123(1),LAB123(2),LAB123(3),'CIDIAG2 '
         CALL WRITT(LUIT2,NC4,CIDIAG_REF)
      END IF
      IF (NWOPT .GT. 0) THEN
         WRITE(LUIT2) LAB123(1),LAB123(2),LAB123(3),'ORBDIAG '
         CALL WRITT(LUIT2,NW4,ORDIAG_IN)
      END IF
      WRITE(LUIT2) LAB123(1),LAB123(2),LAB123(3),'EODATA  '
      REWIND LUIT2
C
C     Write SIRIFC (including the "SAMCSCF " record via hook in WR_SIRIFC)
C
      KERLM = 1
      KWRK  = KERLM + 2*MAX(1,NLMSOL)
      LWRK_IFC = LFREE - KWRK + 1
      CALL DZERO(WRK(KERLM),2*MAX(1,NLMSOL))
      IF (FLAG(25) .OR. INERSI) THEN
         CALL WR_SIRIFC(CMO,DV_AVG,PV_AVG,FC,FV,FQ,CREF_REF,FCAC,H2AC,
     &                  WRK(KWRK),LWRK_IFC,GORB_AVG,WRK(KERLM),
     &                  (NWOPT.GT.0),INDXCI_REF,.FALSE.)
      ELSE
         CALL WR_SIRIFC(CMO,DV_AVG,PV_AVG,FC,FV,FQ,CREF_REF,FCAC,H2AC,
     &                  WRK(KWRK),LWRK_IFC,GORB_AVG,WRK(KERLM),
     &                  (NWOPT.GT.0),INDXCI_REF,.TRUE.)
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_READ_STD_SIRIFC(FOUND_O,POTNUC_O,EMY_O,EACTIV_O,
     &   EMCSCF_O,ISTATE_O,ISPIN_O,NACTEL_O,LSYM_O,CMO_O,DV_O,FOCK_O,
     &   WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "inftap.h"
      LOGICAL FOUND_O, FNDLAB, FND_CMO, FND_DV, FND_FCK
      DIMENSION CMO_O(*), DV_O(*), FOCK_O(*), WRK(LFREE)
C
      FOUND_O = .FALSE.
      CALL ABA_UNSET()
      CALL SETSIR(.FALSE.,WRK,LFREE)
      IF (LUSIFC .LE. 0) THEN
         CALL GPOPEN(LUSIFC,'SIRIFC','OLD',' ','UNFORMATTED',IDUMMY,
     &               .FALSE.)
      END IF
      REWIND LUSIFC
      IF (.NOT.FNDLAB('SIR IPH ',LUSIFC)) THEN
         CALL GPCLOSE(LUSIFC,'KEEP')
         RETURN
      END IF
      READ (LUSIFC) POTNUC_O,EMY_O,EACTIV_O,EMCSCF_O,
     &              ISTATE_O,ISPIN_O,NACTEL_O,LSYM_O
      CALL RD_SIRIFC('CMO',FND_CMO,CMO_O)
      IF (NASHT .GT. 0) THEN
         CALL RD_SIRIFC('DV',FND_DV,DV_O)
      END IF
      CALL DZERO(FOCK_O,MAX(1,N2ORBT))
      CALL RD_SIRIFC('FOCK',FND_FCK,FOCK_O)
      FOUND_O = FND_CMO
      RETURN
      END
C
      SUBROUTINE SAMC_ENSURE_PROP_INTS(DO_SO,DO_HFC,DO_KIN,WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "inftap.h"
#include "gnrinf.h"
      LOGICAL DO_SO, DO_HFC, DO_KIN, FNDLB2, FNDLAB
      DIMENSION WRK(LFREE)
      CHARACTER*8 RTNLBL(2)
C
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
C     Missing integrals are appended to AOPROPER. NEWPRP is .TRUE. after
C     ABACUS (DALTON_EXEDRV sets it for a following HERMIT run), and with
C     it WRTPRO would start the file again and lose the integrals already
C     found on it (XDIPLEN was lost this way when **PROPERTIES ran before
C     **AIM); it is .TRUE. here only if AOPROPER has no data yet.
      REWIND LUPROP
      NEWPRP = .NOT. FNDLAB('EOFLABEL',LUPROP)
      REWIND LUPROP
      IF (.NOT.FNDLB2('XDIPLEN ',RTNLBL,LUPROP)) THEN
         CALL PR1INT('DIPLEN ',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,.FALSE.,
     &               0)
      END IF
      REWIND LUPROP
      IF (.NOT.FNDLB2('XDIPVEL ',RTNLBL,LUPROP)) THEN
         CALL PR1INT('DIPVEL ',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,.FALSE.,
     &               0)
      END IF
      REWIND LUPROP
      IF (.NOT.FNDLB2('XANGMOM ',RTNLBL,LUPROP)) THEN
         CALL PR1INT('ANGMOM ',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,.FALSE.,
     &               0)
      END IF
      IF (DO_KIN) THEN
         REWIND LUPROP
C        ... the kinetic energy integrals are labelled KINENERG
         IF (.NOT.FNDLB2('KINENERG',RTNLBL,LUPROP)) THEN
            CALL PR1INT('KINENER',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &                  .FALSE.,0)
         END IF
      END IF
      IF (DO_SO) THEN
         REWIND LUPROP
         IF (.NOT.FNDLB2('X1SPNORB',RTNLBL,LUPROP)) THEN
            CALL PR1INT('SPNORB ',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &                  .FALSE.,0)
         END IF
         REWIND LUPROP
         IF (.NOT.FNDLB2('X1SPNSCA',RTNLBL,LUPROP)) THEN
            CALL PR1INT('SOSCALE',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &                  .FALSE.,0)
         END IF
      END IF
      IF (DO_HFC) THEN
         REWIND LUPROP
         IF (.NOT.FNDLB2('FERMI C ',RTNLBL,LUPROP)) THEN
            CALL PR1INT('FERMI C',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &                  .FALSE.,0)
         END IF
         REWIND LUPROP
         IF (.NOT.FNDLB2('SD 001 x',RTNLBL,LUPROP)) THEN
            CALL PR1INT('SPIN-DI',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &                  .FALSE.,0)
         END IF
      END IF
      CALL GPCLOSE(LUPROP,'KEEP')
      RETURN
      END
C
      SUBROUTINE SAMC_GET_PRPMO(LABEL,CMO,PRPMO,KSYMP,ANTSYM,FOUND_OUT,
     &                          WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "inforb.h"
#include "inftap.h"
      CHARACTER*8 LABEL, RTNLBL(2)
      LOGICAL FOUND_OUT, FNDLB2
      DIMENSION CMO(*), PRPMO(NORBT,NORBT), WRK(LFREE)
C
      CALL DZERO(PRPMO,N2ORBX)
      FOUND_OUT = .FALSE.
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      REWIND LUPROP
      IF (.NOT.FNDLB2(LABEL,RTNLBL,LUPROP)) THEN
         CALL GPCLOSE(LUPROP,'KEEP')
         RETURN
      END IF
      CALL GPCLOSE(LUPROP,'KEEP')
      FOUND_OUT = .TRUE.
      KSYMP = -1
      CALL PRPGET(LABEL,CMO,PRPMO,KSYMP,ANTSYM,WRK,LFREE,0)
      RETURN
      END
C
      SUBROUTINE SAMC_GET_HFC_LABELS(MAX_ATM,N_IND_OUT,IND_TO_DEP,
     &   FC_LABELS,MAX_SD,N_SD_OUT,SD_LABELS,SD_IND_ATM,SD_C1,SD_C2)
#include "implicit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "nuclei.h"
#include "symmet.h"
#include "chrnos.h"
#include "chrxyz.h"
#include "priunit.h"
      INTEGER MAX_ATM, N_IND_OUT, IND_TO_DEP(MAX_ATM)
      CHARACTER*8 FC_LABELS(MAX_ATM)
      LOGICAL SD_FULL
      INTEGER MAX_SD, N_SD_OUT, SD_IND_ATM(MAX_SD), SD_C1(MAX_SD),
     &        SD_C2(MAX_SD)
      CHARACTER*8 SD_LABELS(MAX_SD)
C
      N_IND_OUT = MIN(NUCIND, MAX_ATM)
      N_SD_OUT  = 0
      SD_FULL   = .FALSE.
      DO IDX = 1, N_IND_OUT
         IND_TO_DEP(IDX) = NUCNUM(IDX, 1)
         JATOM = IPTNUC(IDX, 0)
         FC_LABELS(IDX) = 'FC '//NAMN(IDX)(1:2)
     &                    //CHRNOS(JATOM/100)
     &                    //CHRNOS(MOD(JATOM,100)/10)
     &                    //CHRNOS(MOD(JATOM,10))
         DO IREP = 0, MAXREP
            DO ICOOR1 = 1, 3
               ISCOR1 = IPTCNT(3*(IDX-1)+ICOOR1, IREP, 2)
               IF (ISCOR1 .GT. 0) THEN
                  DO ICOOR2 = 1, 3
                     IF (N_SD_OUT .LT. MAX_SD) THEN
                        N_SD_OUT = N_SD_OUT + 1
                        IFIRST = ISCOR1/100
                        ISECND = MOD(ISCOR1,100)/10
                        ITHIRD = MOD(ISCOR1,10)
                        SD_LABELS(N_SD_OUT) = 'SD '//CHRNOS(IFIRST)
     &                     //CHRNOS(ISECND)//CHRNOS(ITHIRD)//' '
     &                     //CHRXYZ(-ICOOR2)
                        SD_IND_ATM(N_SD_OUT) = IDX
                        SD_C1(N_SD_OUT) = ICOOR1
                        SD_C2(N_SD_OUT) = ICOOR2
                     ELSE
                        SD_FULL = .TRUE.
                     END IF
                  END DO
               END IF
            END DO
         END DO
      END DO
C     ... say so when the fixed label arrays drop atoms or operators
      IF (NUCIND .GT. MAX_ATM .OR. SD_FULL) THEN
         WRITE (LUPRI,'(/A,I5,A,I5,A)')
     &   '@ WARNING: hyperfine matrix elements only for the first',
     &   N_IND_OUT,' atoms and',N_SD_OUT,' spin-dipole operators'
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_EXTRACT_PRIMITIVES(MAX_NUC,MAX_PRIM,
     &   N_NUC_O,NUC_Z,NUC_CHG,NUC_XYZ,NUC_NAM,
     &   N_PRIM_O,PRIM_CENT,PRIM_LMN,PRIM_EXP,
     &   NBAST_IN,T_PRIM_SO,S_SO_OUT)
#include "implicit.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "aovec.h"
#include "nuclei.h"
#include "shells.h"
#include "primit.h"
#include "sphtrm.h"
#include "pincom.h"
#include "symmet.h"
#include "inforb.h"
      INTEGER MAX_NUC, MAX_PRIM, N_NUC_O, N_PRIM_O, NBAST_IN
      INTEGER NUC_Z(MAX_NUC), PRIM_CENT(MAX_PRIM), PRIM_LMN(3,MAX_PRIM)
      REAL*8  NUC_CHG(MAX_NUC), NUC_XYZ(3,MAX_NUC), PRIM_EXP(MAX_PRIM)
      REAL*8  T_PRIM_SO(MAX_PRIM,NBAST_IN), S_SO_OUT(NBAST_IN,NBAST_IN)
      CHARACTER*6 NUC_NAM(MAX_NUC)
      LOGICAL SPHRA
C
      INTEGER LVAL(MXAQN), MVAL(MXAQN), NVAL(MXAQN)
      REAL*8, ALLOCATABLE :: T_PRIM_AO(:,:), SPK(:), SPK2(:)
C
C     1. Symmetry-expanded nuclear centers (1..NUCDEP)
C
      IATOM = 0
      DO ICENT = 1, NUCIND
         DO IREP = 0, MAXREP
            IF (IAND(ISTBNU(ICENT),IREP) .EQ. 0) THEN
               IATOM = IATOM + 1
               IF (IATOM .GT. MAX_NUC) CALL QUIT('AIM: MAX_NUC small')
               NUC_Z(IATOM)   = IZATOM(ICENT)
               NUC_CHG(IATOM) = CHARGE(ICENT)
               NUC_XYZ(1,IATOM) = PT(IAND(ISYMAX(1,1),IREP))
     &                            *CORD(1,ICENT)
               NUC_XYZ(2,IATOM) = PT(IAND(ISYMAX(2,1),IREP))
     &                            *CORD(2,ICENT)
               NUC_XYZ(3,IATOM) = PT(IAND(ISYMAX(3,1),IREP))
     &                            *CORD(3,ICENT)
               NUC_NAM(IATOM) = NAMDEP(IATOM)
            END IF
         END DO
      END DO
      N_NUC_O = IATOM
C
C     2. Unfold contracted spherical/Cartesian shells to deduplicated
C        unnormalized Cartesian primitives and build T_PRIM_AO(N_PRIM, NBAST)
C
      ALLOCATE(T_PRIM_AO(MAX_PRIM, NBAST_IN))
      T_PRIM_AO = 0.0D0
      N_PRIM_O  = 0
C
      NSHELL_ORB = KMAX
      IF (NLRGSH .GT. 0 .AND. NLRGSH .LT. KMAX) NSHELL_ORB = NLRGSH
C
      IADR = 0
      DO ISHELA = 1, NSHELL_ORB
         NHKTA  = NHKT(ISHELA)
         KHKTA  = KHKT(ISHELA)
         KCKTA  = KCKT(ISHELA)
         SPHRA  = SPHR(ISHELA)
         NUMCFA = NUMCF(ISHELA)
         JSTA   = JSTRT(ISHELA)
         NUCA   = NUCO(ISHELA)
         MULA   = ISTBAO(ISHELA)
         ICENT  = NCENT(ISHELA)
         CALL LMNVAL(NHKTA, KCKTA, LVAL, MVAL, NVAL)
C
         DO ISYMOP = 0, MAXOPR
            IF (IAND(ISYMOP,MULA) .EQ. 0) THEN
               JATOM = NUCNUM(ICENT, ISYMOP + 1)
               DO JCART = 1, KCKTA
                  LX = LVAL(JCART)
                  MY = MVAL(JCART)
                  NZ = NVAL(JCART)
                  DO IPRI = JSTA + 1, JSTA + NUCA
                     ALPHA = PRIEXP(IPRI)
                     CCEF  = PRICCF(IPRI, NUMCFA)
                     IF (ABS(CCEF) .EQ. 0.0D0) CYCLE
C                    Deduplicate identical (JATOM, LX, MY, NZ, ALPHA)
                     KFOUND = 0
                     DO KP = 1, N_PRIM_O
                        IF (PRIM_CENT(KP) .EQ. JATOM .AND.
     &                      PRIM_LMN(1,KP) .EQ. LX .AND.
     &                      PRIM_LMN(2,KP) .EQ. MY .AND.
     &                      PRIM_LMN(3,KP) .EQ. NZ) THEN
                           IF (ABS(PRIM_EXP(KP) - ALPHA) .LE.
     &                         1.0D-12*(1.0D0 + ALPHA)) THEN
                              KFOUND = KP
                              EXIT
                           END IF
                        END IF
                     END DO
                     IF (KFOUND .EQ. 0) THEN
                        N_PRIM_O = N_PRIM_O + 1
                        IF (N_PRIM_O .GT. MAX_PRIM) THEN
                           CALL QUIT('AIM: MAX_PRIM exceeded')
                        END IF
                        KFOUND = N_PRIM_O
                        PRIM_CENT(KFOUND)  = JATOM
                        PRIM_LMN(1,KFOUND) = LX
                        PRIM_LMN(2,KFOUND) = MY
                        PRIM_LMN(3,KFOUND) = NZ
                        PRIM_EXP(KFOUND)   = ALPHA
                     END IF
C
                     IF (SPHRA) THEN
                        ISP0 = ISPADR(NHKTA)
                        DO ICOMP = 1, KHKTA
                           SPHFAC = CSP(ISP0 + (JCART-1)*KHKTA
     &                                  + ICOMP - 1)
                           T_PRIM_AO(KFOUND, IADR + ICOMP) =
     &                        T_PRIM_AO(KFOUND, IADR + ICOMP)
     &                        + CCEF * SPHFAC
                        END DO
                     ELSE
                        T_PRIM_AO(KFOUND, IADR + JCART) =
     &                     T_PRIM_AO(KFOUND, IADR + JCART) + CCEF
                     END IF
                  END DO
               END DO
               IADR = IADR + KHKTA
            END IF
         END DO
      END DO
C
C     3. Transform T_PRIM_AO -> T_PRIM_SO using exact DFTSOS symmetry rule
C
      T_PRIM_SO = 0.0D0
      IF (MAXREP .EQ. 0) THEN
         T_PRIM_SO(1:N_PRIM_O, 1:NBAST_IN) =
     &      T_PRIM_AO(1:N_PRIM_O, 1:NBAST_IN)
      ELSE
         ISTRA = 1
         DO IREPA = 0, MAXREP
            NORBA = NAOS(IREPA + 1)
            DO ISO = ISTRA, ISTRA + NORBA - 1
               IA    = IAND(ISHFT(IPIND(ISO), -16), 65535)
               NA    = IAND(ISHFT(IPIND(ISO),  -8),   255)
               NHKTA = NHKT(IA)
               KHKTA = KHKT(IA)
               MULA  = ISTBAO(IA)
               INDA  = KSTRT(IA) + NA - KHKTA
               DO ISYMA = 0, MAXOPR
                  IF (IAND(ISYMA, MULA) .EQ. 0) THEN
                     INDA = INDA + KHKTA
                     FAC  = PT(IAND(ISYMA, IEOR(IREPA,
     &                              ISYMAO(NHKTA, NA))))
                     T_PRIM_SO(1:N_PRIM_O, ISO) =
     &                  T_PRIM_SO(1:N_PRIM_O, ISO)
     &                  + FAC * T_PRIM_AO(1:N_PRIM_O, INDA)
                  END IF
               END DO
            END DO
            ISTRA = ISTRA + NORBA
         END DO
      END IF
C
C     4. Read exact HERMIT SO overlap matrix for cross-verification
C
      ALLOCATE(SPK(NNBASX), SPK2(NNBASX))
      SPK  = 0.0D0
      SPK2 = 0.0D0
      S_SO_OUT = 0.0D0
      CALL RDONEL('OVERLAP ',.TRUE.,SPK,NNBAST)
      CALL PKSYM1(SPK2,SPK,NBAS,NSYM,-1)
      CALL DSPTGE(NBAST_IN,SPK2,S_SO_OUT)
      DEALLOCATE(T_PRIM_AO, SPK, SPK2)
      RETURN
      END
C
      SUBROUTINE SAMC_BASIS_ARCHIVE_COUNTS(NREC_O,NPRIM_O)
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "shells.h"
#include "symmet.h"
      INTEGER NREC_O,NPRIM_O
C
C     Count orbital-shell records and their primitive capacity after the
C     same symmetry expansion used by SAMC_EXTRACT_PRIMITIVES.
C
      NREC_O  = 0
      NPRIM_O = 0
      NSHELL_ORB = KMAX
      IF (NLRGSH .GT. 0 .AND. NLRGSH .LT. KMAX) NSHELL_ORB = NLRGSH
      DO ISHELL = 1,NSHELL_ORB
         IF (NUCO(ISHELL) .LE. 0) CYCLE
         DO ISYMOP = 0,MAXOPR
            IF (IAND(ISYMOP,ISTBAO(ISHELL)) .EQ. 0) THEN
               NREC_O  = NREC_O  + 1
               NPRIM_O = NPRIM_O + NUCO(ISHELL)
            END IF
         END DO
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_EXTRACT_BASIS_ARCHIVE(MAXREC,MAXPRM,CENTER_O,
     &   L_O,CART_O,GROUP_O,NORM_O,OFF_O,EXP_O,COEF_O)
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "aovec.h"
#include "nuclei.h"
#include "shells.h"
#include "primit.h"
#include "symmet.h"
      INTEGER MAXREC,MAXPRM,CENTER_O(MAXREC),L_O(MAXREC)
      INTEGER CART_O(MAXREC),GROUP_O(MAXREC),NORM_O(MAXREC)
      INTEGER OFF_O(MAXREC+1)
      REAL*8 EXP_O(MAXPRM),COEF_O(MAXPRM)
      INTEGER, ALLOCATABLE :: SRC_BLOCK(:),SRC_MBSID(:)
      LOGICAL, ALLOCATABLE :: SRC_SEG(:)
      INTEGER NREC,NPRIM,NGROUP,NSHELL_ORB,ISHELL,ISYMOP,JATOM
      INTEGER IPRIM,IPRIM_KEEP,NZCOEF,NPREC,PREV,K,ISAME
      INTEGER NATIVE_L,NATIVE_CART
      REAL*8 CCF
      LOGICAL SAME_EXP
C
C     PRICCF stores normalized coefficients (CPRIM), including primitive
C     radial normalization. Preserve verbatim and mark normalized.
C     Group only non-segmented contractions from same NBCH and center.
C
      ALLOCATE(SRC_BLOCK(MAXREC),SRC_MBSID(MAXREC),SRC_SEG(MAXREC))
      NREC  = 0
      NPRIM = 0
      NGROUP = 0
      OFF_O(1) = 0
      NSHELL_ORB = KMAX
      IF (NLRGSH .GT. 0 .AND. NLRGSH .LT. KMAX) NSHELL_ORB = NLRGSH
      DO ISHELL = 1,NSHELL_ORB
         NPREC = NUCO(ISHELL)
         IF (NPREC .LE. 0) CYCLE
         NATIVE_L = NHKT(ISHELL) - 1
         NATIVE_CART = 1
         IF (SPHR(ISHELL)) NATIVE_CART = 0
         DO ISYMOP = 0,MAXOPR
            IF (IAND(ISYMOP,ISTBAO(ISHELL)) .NE. 0) CYCLE
            JATOM = NUCNUM(NCENT(ISHELL),ISYMOP+1)
            NPREC = NUCO(ISHELL)
            NZCOEF = 0
            IPRIM_KEEP = 0
            DO IPRIM = 1,NPREC
               CCF = PRICCF(JSTRT(ISHELL)+IPRIM,NUMCF(ISHELL))
               IF (CCF .NE. 0.0D0) THEN
                  NZCOEF = NZCOEF + 1
                  IPRIM_KEEP = IPRIM
               END IF
            END DO
            IF (NZCOEF .EQ. 1) NPREC = 1
            IF (NREC .GE. MAXREC .OR. NPRIM+NPREC .GT. MAXPRM) THEN
               CALL QUIT('AIM WFX: shell archive overflow')
            END IF
            NREC = NREC + 1
            CENTER_O(NREC) = JATOM
            L_O(NREC) = NATIVE_L
            CART_O(NREC) = NATIVE_CART
            NORM_O(NREC) = 1
            IF (NUCO(ISHELL) .EQ. 1 .AND.
     &          ABS(PRIEXP(JSTRT(ISHELL)+1)) .LE. 1.0D-10)
     &         NORM_O(NREC) = 0
            OFF_O(NREC) = NPRIM
            IF (NZCOEF .EQ. 1) THEN
               IPRIM = IPRIM_KEEP
               NPRIM = NPRIM + 1
               EXP_O(NPRIM) = PRIEXP(JSTRT(ISHELL)+IPRIM)
               COEF_O(NPRIM) = PRICCF(JSTRT(ISHELL)+IPRIM,
     &                                NUMCF(ISHELL))
            ELSE
               DO IPRIM = 1,NUCO(ISHELL)
                  NPRIM = NPRIM + 1
                  EXP_O(NPRIM) = PRIEXP(JSTRT(ISHELL)+IPRIM)
                  COEF_O(NPRIM) = PRICCF(JSTRT(ISHELL)+IPRIM,
     &                                   NUMCF(ISHELL))
               END DO
            END IF
            OFF_O(NREC+1) = NPRIM
            SRC_BLOCK(NREC) = NBCH(ISHELL)
            SRC_MBSID(NREC) = MBSID(ISHELL)
            SRC_SEG(NREC) = SEGM(ISHELL)
            ISAME = 0
            IF (.NOT. SEGM(ISHELL)) THEN
               DO PREV = 1,NREC-1
                  IF (SRC_SEG(PREV) .OR.
     &                SRC_BLOCK(PREV) .NE. NBCH(ISHELL) .OR.
     &                SRC_MBSID(PREV) .NE. MBSID(ISHELL) .OR.
     &                CENTER_O(PREV) .NE. JATOM .OR.
     &                L_O(PREV) .NE. NATIVE_L .OR.
     &                CART_O(PREV) .NE. NATIVE_CART .OR.
     &                NORM_O(PREV) .NE. NORM_O(NREC) .OR.
     &                OFF_O(PREV+1)-OFF_O(PREV) .NE. NPREC) CYCLE
                  SAME_EXP = .TRUE.
                  DO K = 1,NPREC
                     IF (EXP_O(OFF_O(PREV)+K) .NE.
     &                   EXP_O(OFF_O(NREC)+K)) SAME_EXP = .FALSE.
                  END DO
                  IF (SAME_EXP) THEN
                     ISAME = GROUP_O(PREV) + 1
                     EXIT
                  END IF
               END DO
            END IF
            IF (ISAME .GT. 0) THEN
               GROUP_O(NREC) = ISAME - 1
            ELSE
               GROUP_O(NREC) = NGROUP
               NGROUP = NGROUP + 1
            END IF
         END DO
      END DO
      DEALLOCATE(SRC_BLOCK,SRC_MBSID,SRC_SEG)
      RETURN
      END
C
      SUBROUTINE SAMC_FINALIZE_KR_SIRINP(LUPRI_OUT,NELEC_OUT,KRCORE_IN,
     &                                   MAXMAC_DEF_OUT)
#include "implicit.h"
#include "priunit.h"
#include "maxorb.h"
#include "gnrinf.h"
#include "infinp.h"
#include "inforb.h"
#include "spinfo.h"
      INTEGER LUPRI_OUT, NELEC_OUT, NPC_DUM
      LOGICAL KRCORE_IN, MAXMAC_DEF_OUT
      REAL*8 CHRGPC_DUM
C
C     Number of electrons of the molecule.  MOLCHR returns the nuclear
C     charge minus (2*NISHT + NACTEL) of the current CI space, so add
C     that back; KCHARG is Charge= of the .mol file.
C
      CALL MOLCHR(ICHARG, CHRGPC_DUM, NPC_DUM)
      NELEC_OUT  = ICHARG + 2*NISHT + NACTEL - KCHARG
      LUPRI_OUT  = LUPRI
C
C     .STATE and .MCAVER do not apply to KR-SA-GASSCF and would be
C     overwritten below; the KR roots are set by .KRROOTS/.KRWEIGHT.
C
      IF (ISTATE .GT. 1 .OR. NMCAVER .GT. 1) THEN
         WRITE (LUPRI,'(/A/A)')
     &   ' KR-SA-GASSCF input ERROR: .STATE and .MCAVER cannot be'//
     &   ' combined with',
     &   ' .KRCASSCF/.KRGASSCF/.KRRASSCF (use .KRROOTS, .KRWEIGHT).'
         CALL QUIT('KR-SA-GASSCF input: .STATE or .MCAVER given')
      END IF
C
C     Macro iteration limit: a value given with .MAX MACRO ITERATIONS
C     is used as given (MAXMAC .ge. 0).  Without it, the KR-SA-GASSCF
C     default is 80, or 120 with .KRCORE (set here, before SIRRDI
C     applies the general MCSCF default of 25/40).
C
      MAXMAC_DEF_OUT = MAXMAC .LT. 0
      IF (MAXMAC_DEF_OUT) THEN
         IF (KRCORE_IN) THEN
            MAXMAC = 120
         ELSE
            MAXMAC = 80
         END IF
      END IF
      DOMC       = .TRUE.
      FLAG(2)    = .TRUE.
      MCTYPE     = 1
      ISTATE     = 1
      NROOTS     = 1
      LROOTS     = 1
      NMCAVER    = 1
      IROOT(1)   = 1
      WEIGHT_MCAVER(1) = 1.0D0
      IF (NACTEL .LT. 0) THEN
         DO I = 1, 8
            NFRO(I) = 0
            NISH(I) = 0
            NASH(I) = 0
            NAS1(I) = 0
            NAS2(I) = 0
            NAS3(I) = 0
         END DO
         NASH(1) = 1
         NAS2(1) = 1
         NISHT   = 0
         NASHT   = 1
         NOCCT   = 1
         NACTEL  = 1
         LSYM    = 1
         ISPIN   = 2
         MULTS   = 2
         MS2     = 1
         SPIN    = 0.5D0
      ELSE
         MS2   = MOD(MAX(0, NACTEL), 2)
         ISPIN = MS2 + 1
         MULTS = ISPIN
         SPIN  = 0.5D0*DBLE(ISPIN - 1)
         IF (LSYM .LE. 0) LSYM = 1
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_GET_KR_INTEGRALS(CMO_0,NORBT_IN,NBAST_IN,
     &   H1_MO,WSO_MO,DIP_MO,ANG_MO,G2_MO,USE_MNF_IN,FOUND_MNF_OUT,
     &   IS_DKH_OUT,ALPHAC_OUT,POTNUC_OUT,NRHFEL_OUT,WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "gnrinf.h"
#include "infinp.h"
#include "inforb.h"
#include "infind.h"
#include "inftap.h"
#include "codata.h"
      INTEGER NORBT_IN, NBAST_IN, NRHFEL_OUT, LFREE
      LOGICAL USE_MNF_IN, FOUND_MNF_OUT, IS_DKH_OUT, FNDLB2, FND_P
      LOGICAL FOUND_MNF
      REAL*8 ALPHAC_OUT, POTNUC_OUT, ANTSYM
      REAL*8 CMO_0(*), H1_MO(NORBT_IN,NORBT_IN)
      REAL*8 WSO_MO(NORBT_IN,NORBT_IN,3), DIP_MO(NORBT_IN,NORBT_IN,3)
      REAL*8 ANG_MO(NORBT_IN,NORBT_IN,3)
      REAL*8 G2_MO(NORBT_IN,NORBT_IN,NORBT_IN,NORBT_IN), WRK(LFREE)
      CHARACTER*8 RTNLBL(2), DIP_L(3), ANG_L(3), MNF_L(3), BP1_L(3)
      INTEGER ISYMDM_B(64), IFCTYP_B(64), PAIR_C(64), PAIR_D(64)
      REAL*8, ALLOCATABLE :: H1PK(:), H1PK2(:), H1SQ(:,:), CSO(:,:)
      REAL*8, ALLOCATABLE :: TMP(:,:), DMAT_B(:,:,:), FMAT_B(:,:,:)
      REAL*8, ALLOCATABLE :: FMO_TMP(:,:)
      INTEGER NPC_DUM, KSYMP
      REAL*8 CHRGPC_DUM
C
      DIP_L = (/ 'XDIPLEN ', 'YDIPLEN ', 'ZDIPLEN ' /)
      ANG_L = (/ 'XANGMOM ', 'YANGMOM ', 'ZANGMOM ' /)
      MNF_L = (/ 'X1MNF-SO', 'Y1MNF-SO', 'Z1MNF-SO' /)
      BP1_L = (/ 'X1SPNORB', 'Y1SPNORB', 'Z1SPNORB' /)
C
      CALL MOLCHR(ICHARG, CHRGPC_DUM, NPC_DUM)
      NRHFEL_OUT = ICHARG + 2*NISHT + NACTEL - KCHARG
      IS_DKH_OUT = DKTRAN
      ALPHAC_OUT = ALPHAC
      POTNUC_OUT = POTNUC
C
C     1. Read starting scalar orbitals CMO_0 and orthonormalize exactly
C
      CALL READMO(CMO_0, 9)
      CALL SAMC_REORTH_MOS(CMO_0, WRK, LFREE)
C
      ALLOCATE(CSO(NBAST_IN, NORBT_IN), TMP(NBAST_IN, NORBT_IN))
      CSO = 0.0D0
      DO ISYM = 1, NSYM
         IF (NBAS(ISYM) .GT. 0 .AND. NORB(ISYM) .GT. 0) THEN
            DO J = 1, NORB(ISYM)
               DO I = 1, NBAS(ISYM)
                  CSO(IBAS(ISYM) + I, IORB(ISYM) + J) =
     &               CMO_0(ICMO(ISYM) + (J - 1)*NBAS(ISYM) + I)
               END DO
            END DO
         END IF
      END DO
C
C     2. Scalar 1e Hamiltonian (ONEHAMIL + .DOUGLAS-KROLL + .FIELD via SIRH1)
C
      ALLOCATE(H1PK(NNBASX), H1PK2(NNBASX), H1SQ(NBAST_IN, NBAST_IN))
      H1PK  = 0.0D0
      H1PK2 = 0.0D0
      H1SQ  = 0.0D0
      CALL SIRH1(H1PK, WRK, LFREE)
      CALL PKSYM1(H1PK2, H1PK, NBAS, NSYM, -1)
      CALL DSPTGE(NBAST_IN, H1PK2, H1SQ)
      CALL DGEMM('N', 'N', NBAST_IN, NORBT_IN, NBAST_IN, 1.0D0,
     &           H1SQ, NBAST_IN, CSO, NBAST_IN, 0.0D0, TMP, NBAST_IN)
      CALL DGEMM('T', 'N', NORBT_IN, NORBT_IN, NBAST_IN, 1.0D0,
     &           CSO, NBAST_IN, TMP, NBAST_IN, 0.0D0, H1_MO, NORBT_IN)
      DEALLOCATE(H1PK, H1PK2, H1SQ)
C
C     3. Property integrals (DIPLEN, ANGMOM, and MNF-SO or SPNORB)
C
      CALL SAMC_ENSURE_PROP_INTS(.TRUE., .FALSE., .TRUE., WRK, LFREE)
      FOUND_MNF = .FALSE.
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      REWIND LUPROP
      IF (FNDLB2('X1MNF-SO', RTNLBL, LUPROP)) FOUND_MNF = .TRUE.
      CALL GPCLOSE(LUPROP, 'KEEP')
C
C     Spin-orbit operator: the atomic mean-field integrals X/Y/Z1MNF-SO
C     (AMFI, .MNF-SO in **INTEGRALS) with .MNFSO, otherwise the
C     one-electron Breit-Pauli integrals X/Y/Z1SPNORB.  Both are used
C     with the same prefactor, as in RESPONSE (MNF-SO replaces SPNORB).
C
      IF (USE_MNF_IN .AND. .NOT. FOUND_MNF) THEN
         WRITE (LUPRI,'(/A/A)')
     &   ' .MNFSO ERROR: the mean-field spin-orbit integrals X1MNF-SO'//
     &   ' are not on AOPROPER;',
     &   ' add .MNF-SO to **INTEGRALS to compute them with AMFI.'
         CALL QUIT('.MNFSO requires .MNF-SO in **INTEGRALS')
      END IF
      IF (FOUND_MNF .AND. .NOT. USE_MNF_IN) THEN
         WRITE (LUPRI,'(/A/A)')
     &   ' NOTE: the mean-field spin-orbit integrals X/Y/Z1MNF-SO are'//
     &   ' on AOPROPER but are not used;',
     &   ' KR-SA-GASSCF uses X/Y/Z1SPNORB unless .MNFSO is given.'
      END IF
      FOUND_MNF_OUT = USE_MNF_IN
C
      WSO_MO = 0.0D0
      DIP_MO = 0.0D0
      ANG_MO = 0.0D0
      DO IC = 1, 3
         CALL SAMC_GET_PRPMO(DIP_L(IC), CMO_0, DIP_MO(1,1,IC), KSYMP,
     &                       ANTSYM, FND_P, WRK, LFREE)
         IF (.NOT. FND_P) CALL SAMC_MISSING_PRPINT(DIP_L(IC))
         CALL SAMC_GET_PRPMO(ANG_L(IC), CMO_0, ANG_MO(1,1,IC), KSYMP,
     &                       ANTSYM, FND_P, WRK, LFREE)
         IF (.NOT. FND_P) CALL SAMC_MISSING_PRPINT(ANG_L(IC))
         IF (USE_MNF_IN) THEN
            CALL SAMC_GET_PRPMO(MNF_L(IC), CMO_0, WSO_MO(1,1,IC), KSYMP,
     &                          ANTSYM, FND_P, WRK, LFREE)
            IF (.NOT. FND_P) CALL SAMC_MISSING_PRPINT(MNF_L(IC))
         ELSE
            CALL SAMC_GET_PRPMO(BP1_L(IC), CMO_0, WSO_MO(1,1,IC), KSYMP,
     &                          ANTSYM, FND_P, WRK, LFREE)
            IF (.NOT. FND_P) CALL SAMC_MISSING_PRPINT(BP1_L(IC))
         END IF
      END DO
C
C     4. Exact 4-index 2e ERI tensor G2_MO(a,b,c,d) = (ab|cd) via batched SIRFCK
C
      G2_MO = 0.0D0
      ALLOCATE(DMAT_B(NBAST_IN, NBAST_IN, 64),
     &         FMAT_B(NBAST_IN, NBAST_IN, 64),
     &         FMO_TMP(NORBT_IN, NORBT_IN))
      NB = 0
      DO IC = 1, NORBT_IN
         DO ID = 1, IC
            NB = NB + 1
            PAIR_C(NB) = IC
            PAIR_D(NB) = ID
            ISYMDM_B(NB) = MULD2H(ISMO(IC), ISMO(ID))
            IFCTYP_B(NB) = 11
            DMAT_B(:,:,NB) = 0.0D0
            IF (IC .EQ. ID) THEN
               DO MU = 1, NBAST_IN
                  IF (ABS(CSO(MU, IC)) .GT. 0.0D0) THEN
                     DO NU = 1, NBAST_IN
                        DMAT_B(NU, MU, NB) = CSO(NU, IC)*CSO(MU, IC)
                     END DO
                  END IF
               END DO
            ELSE
               DO MU = 1, NBAST_IN
                  DO NU = 1, NBAST_IN
                     DMAT_B(NU, MU, NB) = 0.5D0*(CSO(NU, IC)*CSO(MU, ID)
     &                  + CSO(NU, ID)*CSO(MU, IC))
                  END DO
               END DO
            END IF
C
            IF (NB .EQ. 64 .OR.
     &          (IC .EQ. NORBT_IN .AND. ID .EQ. NORBT_IN)) THEN
               FMAT_B(:,:,1:NB) = 0.0D0
               CALL SIRFCK(FMAT_B, DMAT_B, NB, ISYMDM_B, IFCTYP_B,
     &                     DIRFCK, WRK, LFREE)
               DO IB = 1, NB
                  JC = PAIR_C(IB)
                  JD = PAIR_D(IB)
                  CALL DGEMM('N', 'N', NBAST_IN, NORBT_IN, NBAST_IN,
     &                       1.0D0, FMAT_B(1,1,IB), NBAST_IN, CSO,
     &                       NBAST_IN, 0.0D0, TMP, NBAST_IN)
                  CALL DGEMM('T', 'N', NORBT_IN, NORBT_IN, NBAST_IN,
     &                       1.0D0, CSO, NBAST_IN, TMP, NBAST_IN,
     &                       0.0D0, FMO_TMP, NORBT_IN)
                  G2_MO(:, :, JC, JD) = FMO_TMP(:, :)
                  G2_MO(:, :, JD, JC) = FMO_TMP(:, :)
               END DO
               NB = 0
            END IF
         END DO
      END DO
C
      DEALLOCATE(CSO, TMP, DMAT_B, FMAT_B, FMO_TMP)
      RETURN
      END
C
      SUBROUTINE SAMC_SAVE_KR_SIRIFC(CMO_0,EMCSCF_VAL,EMY_VAL,EACT_VAL,
     &                               GRDNRM_VAL,ITMAC_VAL,OCCUP_SCAL,
     &                               WRK,LFREE)
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "inforb.h"
#include "infvar.h"
#include "infopt.h"
#include "inftap.h"
#include "infpri.h"
#include "exeinf.h"
#include "spinfo.h"
      REAL*8 EMCSCF_VAL, EMY_VAL, EACT_VAL, GRDNRM_VAL
      INTEGER ITMAC_VAL, LFREE
      REAL*8 CMO_0(*), OCCUP_SCAL(*), WRK(LFREE)
      REAL*8, ALLOCATABLE :: DV_D(:), PV_D(:), FC_D(:), FV_D(:), FQ_D(:)
      REAL*8, ALLOCATABLE :: FCAC_D(:), H2AC_D(:), GORB_D(:), CREF_D(:)
      REAL*8, ALLOCATABLE :: CID_D(:), ORD_D(:), INDX_D(:)
      INTEGER NC_D, ND_D
C
C     Suppress scalar SIROUT summary (KR-GASSCF prints its own spinor summary)
C
      FLAG(5) = .FALSE.
      IPRCX_SV = IPRCIX
      IPRCIX   = 0
      LSYM     = 1
      MS2      = MOD(MAX(0, NACTEL), 2)
      ISPIN    = MS2 + 1
      SPIN     = 0.5D0*DBLE(ISPIN - 1)
      MULTS    = -999
      CALL SETCI(NC_D, ND_D, 1, WRK, LFREE, 0)
      IPRCIX   = IPRCX_SV
C
      ALLOCATE(DV_D(MAX(4, NNASHX)), PV_D(MAX(4, NNASHX*NNASHX)),
     &         FC_D(MAX(4, NNORBT)), FV_D(MAX(4, NNORBT)),
     &         FQ_D(MAX(4, NORBT*MAX(1, NASHT))),
     &         FCAC_D(MAX(4, NNASHX)), H2AC_D(MAX(4, NNASHX*NNASHX)),
     &         GORB_D(MAX(4, NWOPH)), CREF_D(MAX(4, NC_D)),
     &         CID_D(MAX(4, NC_D)), ORD_D(MAX(4, NWOPT)),
     &         INDX_D(MAX(4, LCINDX)))
      DV_D = 0.0D0; PV_D = 0.0D0; FC_D = 0.0D0; FV_D = 0.0D0
      FQ_D = 0.0D0; FCAC_D = 0.0D0; H2AC_D = 0.0D0; GORB_D = 0.0D0
      CREF_D = 0.0D0; CID_D = 0.0D0; ORD_D = 0.0D0; INDX_D = 0.0D0
      CREF_D(1) = 1.0D0
      DV_D(1)   = 1.0D0
C
      CALL SAMC_SAVE_FINAL_FILES(1, ISPIN, 1, EMCSCF_VAL, EMY_VAL,
     &   EACT_VAL, GRDNRM_VAL, ITMAC_VAL, CMO_0, CREF_D, MAX(1, NC_D),
     &   CID_D, ORD_D, OCCUP_SCAL, DV_D, PV_D, FC_D, FV_D, FQ_D,
     &   FCAC_D, H2AC_D, GORB_D, INDX_D, WRK, LFREE)
C
      DEALLOCATE(DV_D, PV_D, FC_D, FV_D, FQ_D, FCAC_D, H2AC_D, GORB_D,
     &           CREF_D, CID_D, ORD_D, INDX_D)
      RETURN
      END
C
      SUBROUTINE SAMC_MISSING_PRPINT(LABEL)
C     Stop instead of continuing with zero property integrals
#include "implicit.h"
#include "priunit.h"
      CHARACTER*8 LABEL
      WRITE (LUPRI,'(/3A)') ' ERROR: property integrals ',LABEL,
     &   ' not found on AOPROPER'
      CALL QUIT('Required property integrals not found on AOPROPER')
      END
C
      SUBROUTINE SAMC_GET_LUPRI(LUPRI_OUT)
#include "implicit.h"
#include "priunit.h"
      INTEGER LUPRI_OUT
      LUPRI_OUT = LUPRI
      RETURN
      END
C
      SUBROUTINE SAMC_READ_STD_FCFV(FOUND_O,FC_O,FV_O)
C
C     Inactive and active Fock matrices FC and FV in the MO basis (packed,
C     symmetry blocked; records 8 and 9 after the "SIR IPH " label of
C     SIRIFC, see WR_SIRIFC). FC + FV has the orbital energies on its
C     diagonal, also for the secondary orbitals, unlike the generalized
C     Fock matrix FOCK (record 6), whose secondary columns are zero.
C     FV is zero when there are no active orbitals.
C
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "inforb.h"
#include "inftap.h"
      LOGICAL FOUND_O, FNDLAB
      DIMENSION FC_O(*), FV_O(*)
C
      FOUND_O = .FALSE.
      IF (LUSIFC .LE. 0) THEN
         CALL GPOPEN(LUSIFC,'SIRIFC','OLD',' ','UNFORMATTED',IDUMMY,
     &               .FALSE.)
      END IF
      REWIND LUSIFC
      IF (.NOT.FNDLAB('SIR IPH ',LUSIFC)) RETURN
      DO IREC = 1, 7
         READ (LUSIFC)
      END DO
      CALL READT(LUSIFC,NNORBT,FC_O)
      CALL READT(LUSIFC,NNORBT,FV_O)
      FOUND_O = .TRUE.
      RETURN
      END
C
      SUBROUTINE SAMC_GET_ANGMOM_MO(CMO,ANGMO,KSYM_O,RG_O,WRK,LFREE)
C
C     MO integrals of ANGMOM = -(r - R_G) x nabla (X, Y, Z; see Hermit.tex)
C     about the current gauge origin R_G = GAGORG, computed here, and R_G.
C     AOPROPER may hold ANGMOM integrals written earlier about another
C     origin (by **INTEGRALS, before **PROPERTIES moved GAGORG to the
C     centre of mass, for example), and its records do not say which.
C     The magnetic response and the diamagnetic current density must use
C     one origin, so the response takes its ANGMOM integrals from here and
C     records R_G. The integrals go to a private property file,
C     AOPROPER.RG, which is deleted afterwards.
C
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "maxorb.h"
#include "inforb.h"
#include "inftap.h"
#include "gnrinf.h"
#include "orgcom.h"
      DIMENSION CMO(*), ANGMO(NORBT,NORBT,3), WRK(LFREE), RG_O(3)
      INTEGER KSYM_O(3)
      CHARACTER*8 LBL(3)
      LOGICAL NEWSAV
      DATA LBL /'XANGMOM ','YANGMOM ','ZANGMOM '/
C
      RG_O(1) = GAGORG(1)
      RG_O(2) = GAGORG(2)
      RG_O(3) = GAGORG(3)
      IF (LUPROP .GT. 0) CALL GPCLOSE(LUPROP,'KEEP')
      NEWSAV = NEWPRP
      CALL GPOPEN(LUPROP,'AOPROPER.RG','UNKNOWN',' ','UNFORMATTED',
     &            IDUMMY,.FALSE.)
C     ... NEWPRP: WRTPRO starts a new property file
      NEWPRP = .TRUE.
      CALL PR1INT('ANGMOM ',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,.FALSE.,0)
      NEWPRP = NEWSAV
      CALL GPCLOSE(LUPROP,'KEEP')
      DO IC = 1, 3
C        ... PRPGET reads the open LUPROP and closes it
         CALL GPOPEN(LUPROP,'AOPROPER.RG','OLD',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
         KSYM_O(IC) = -1
         CALL PRPGET(LBL(IC),CMO,ANGMO(1,1,IC),KSYM_O(IC),ANTSYM,
     &               WRK,LFREE,0)
      END DO
      CALL GPOPEN(LUPROP,'AOPROPER.RG','OLD',' ','UNFORMATTED',
     &            IDUMMY,.FALSE.)
      CALL GPCLOSE(LUPROP,'DELETE')
      RETURN
      END
C
      SUBROUTINE SAMC_GET_GAGORG(GAGORG_OUT)
C     Gauge origin of the magnetic one-electron integrals (ANGMOM ...)
#include "implicit.h"
#include "orgcom.h"
      REAL*8 GAGORG_OUT(3)
      GAGORG_OUT(1) = GAGORG(1)
      GAGORG_OUT(2) = GAGORG(2)
      GAGORG_OUT(3) = GAGORG(3)
      RETURN
      END
C
      SUBROUTINE SAMC_GET_WF_FLAGS(IS_DFT,IS_SRDFT,IS_MP2,IS_CC,
     &                             IS_CI,IS_MC,N_ATOMS_O,HAS_AO1E)
C     Query wave-function model flags and nuclear count for AIM WFX export
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "infinp.h"
#include "gnrinf.h"
#include "nuclei.h"
      LOGICAL IS_DFT, IS_SRDFT, IS_MP2, IS_CC, IS_CI, IS_MC, HAS_AO1E
      INTEGER N_ATOMS_O
      IS_DFT   = DODFT
      IS_SRDFT = DOCISRDFT .OR. DOHFSRDFT .OR. DOMCSRDFT
      IS_MP2   = DOMP2
      IS_CC    = DOCCSD
      IS_CI    = DOCI .OR. DOCINO
      IS_MC    = DOMC
      N_ATOMS_O = NUCDEP
      INQUIRE(FILE='AOONEINT', EXIST=HAS_AO1E)
      RETURN
      END
C
      SUBROUTINE SAMC_RESET_CORR_ENERGY()
C     Forget the correlated total energies recorded by earlier jobs
#include "implicit.h"
      INTEGER MAXCRL
      PARAMETER (MAXCRL = 8)
      CHARACTER*10 CORLAB
      REAL*8  CORREF, CORTOT
      INTEGER NCORR
      COMMON /SAMCRL/ CORLAB(MAXCRL)
      COMMON /SAMCRD/ CORREF(MAXCRL), CORTOT(MAXCRL)
      COMMON /SAMCRI/ NCORR
      NCORR = 0
      RETURN
      END
C
      SUBROUTINE SAMC_SET_CORR_ENERGY(LABEL,EREF,ETOT)
C     Called by the MP2 and coupled-cluster energy codes: the model label,
C     the energy of the SCF reference and the correlated total energy.
C     The exported state stays the SCF reference; the AIM export records
C     these energies only as metadata.
#include "implicit.h"
      CHARACTER*(*) LABEL
      REAL*8  EREF, ETOT
      INTEGER MAXCRL
      PARAMETER (MAXCRL = 8)
      CHARACTER*10 CORLAB
      REAL*8  CORREF, CORTOT
      INTEGER NCORR, I
      COMMON /SAMCRL/ CORLAB(MAXCRL)
      COMMON /SAMCRD/ CORREF(MAXCRL), CORTOT(MAXCRL)
      COMMON /SAMCRI/ NCORR
      IF (NCORR .LT. 0 .OR. NCORR .GT. MAXCRL) NCORR = 0
      DO I = 1, NCORR
         IF (CORLAB(I) .EQ. LABEL) THEN
            CORREF(I) = EREF
            CORTOT(I) = ETOT
            RETURN
         END IF
      END DO
      IF (NCORR .GE. MAXCRL) RETURN
      NCORR = NCORR + 1
      CORLAB(NCORR) = LABEL
      CORREF(NCORR) = EREF
      CORTOT(NCORR) = ETOT
      RETURN
      END
C
      SUBROUTINE SAMC_GET_CORR_ENERGY(MAXN,N_O,LABELS,EREF_O,ETOT_O)
C     Correlated total energies recorded in this job (see above)
#include "implicit.h"
      INTEGER MAXN, N_O
      CHARACTER*10 LABELS(MAXN)
      REAL*8  EREF_O(MAXN), ETOT_O(MAXN)
      INTEGER MAXCRL
      PARAMETER (MAXCRL = 8)
      CHARACTER*10 CORLAB
      REAL*8  CORREF, CORTOT
      INTEGER NCORR, I
      COMMON /SAMCRL/ CORLAB(MAXCRL)
      COMMON /SAMCRD/ CORREF(MAXCRL), CORTOT(MAXCRL)
      COMMON /SAMCRI/ NCORR
      N_O = 0
      IF (NCORR .LT. 1 .OR. NCORR .GT. MAXCRL) RETURN
      DO I = 1, MIN(NCORR, MAXN)
         N_O = N_O + 1
         LABELS(N_O) = CORLAB(I)
         EREF_O(N_O) = CORREF(I)
         ETOT_O(N_O) = CORTOT(I)
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_GET_NUC_MODEL(MAX_NUC,N_NUC_O,IGAUSS,GEXP_O,
     &                              IECP_O,NCORE_O)
C     Nuclear model and effective core potentials of the symmetry-
C     expanded nuclei, in the order of SAMC_EXTRACT_PRIMITIVES:
C       IGAUSS : 1 for a Gaussian nuclear charge distribution
C       GEXP_O : its exponent (bohr**-2), zero for point nuclei
C       IECP_O : 1 for atoms with an ECP, NCORE_O: core electrons removed
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "nuclei.h"
#include "symmet.h"
      INTEGER MAX_NUC, N_NUC_O, IGAUSS
      REAL*8  GEXP_O(MAX_NUC)
      INTEGER IECP_O(MAX_NUC), NCORE_O(MAX_NUC)
      LOGICAL ISECP
      IGAUSS = 0
      IF (GAUNUC) IGAUSS = 1
      IATOM = 0
      DO ICENT = 1, NUCIND
         DO IREP = 0, MAXREP
            IF (IAND(ISTBNU(ICENT),IREP) .EQ. 0) THEN
               IATOM = IATOM + 1
               IF (IATOM .GT. MAX_NUC) CALL QUIT('AIM: MAX_NUC small')
               GEXP_O(IATOM) = 0.0D0
               IF (GAUNUC) GEXP_O(IATOM) = GNUEXP(ICENT)
               IECP_O(IATOM) = 0
               IF (ISECP(ICENT)) IECP_O(IATOM) = 1
               NCORE_O(IATOM) = NINT(DBLE(IZATOM(ICENT)) -
     &                               CHARGE(ICENT))
            END IF
         END DO
      END DO
      N_NUC_O = IATOM
      RETURN
      END
C
      SUBROUTINE SAMC_EXPAND_BLOCKED(NBAST_IN,PK,SQ)
C     Square matrix from a symmetric matrix stored symmetry block by
C     symmetry block, each block as a packed upper triangle (the layout of
C     ONEHAMIL on AOONEINT and of the totally symmetric records on AOPROPER)
#include "implicit.h"
#include "maxorb.h"
#include "inforb.h"
      INTEGER NBAST_IN
      REAL*8  PK(*), SQ(NBAST_IN,NBAST_IN)
      CALL DZERO(SQ,NBAST_IN*NBAST_IN)
      IOFF = 0
      DO ISYM = 1, NSYM
         DO J = 1, NBAS(ISYM)
            DO I = 1, J
               IOFF = IOFF + 1
               SQ(IBAS(ISYM)+I,IBAS(ISYM)+J) = PK(IOFF)
               SQ(IBAS(ISYM)+J,IBAS(ISYM)+I) = PK(IOFF)
            END DO
         END DO
      END DO
      RETURN
      END
C
      SUBROUTINE SAMC_NATIVE_ENERGY_TERMS(CMO,DMO,NORBT_IN,NBAST_IN,
     &                                    TERMS,IINFO,WRK,LFREE)
C     Energy pieces of the exported state for the AIM host manifest
C     <AIM Native Energy Terms>. DMO is the one-particle density matrix
C     of the exported state in the MO basis (trace = electron count).
C       TERMS(1) nuclear repulsion POTNUC
C       TERMS(2) Tr(D KINENERG)  nonrelativistic kinetic energy
C       TERMS(3) -Tr(D POTENERG) electron-nucleus attraction as integrated
C       TERMS(4) Tr(D ONEHAMIL)  one-electron Hamiltonian as stored
C       TERMS(5) Tr(D (SIRH1-ONEHAMIL)) finite-field coupling of electrons
C       TERMS(6) EDFTY + ESRDFTY effective xc energies
C       TERMS(7) ESOLT           environment (PCM/QM/MM/PE) energy slot
C       TERMS(8) EDISP           DFT-D dispersion correction
C       TERMS(9) HFXFAC
C     IINFO(1) DKTRAN, (2) ECP atoms present, (3) Gaussian nuclei,
C       (4) environment code: 0 none, 1 spherical cavity solvent, 2 PCM,
C       3 PCMSolver, 4 QM3, 5 QMMM, 6 QM/MM/PCM, 7 QMNPMM, 8 PElib,
C       (5) DFT-D active, (6) FDE embedding, (7) number of field terms,
C       (8) 1 when KINENERG, POTENERG and ONEHAMIL were all available
      use pelib_interface, only: use_pelib
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "gnrinf.h"
#include "infinp.h"
#include "inforb.h"
#include "infopt.h"
#include "inftap.h"
#include "nuclei.h"
#include "ecpinf.h"
#include "dfterg.h"
#include "dftcom.h"
#include "pcmdef.h"
#include "pcm.h"
#include "pcmlog.h"
#include "qm3.h"
      INTEGER NORBT_IN, NBAST_IN, LFREE
      REAL*8  CMO(*), DMO(NORBT_IN,NORBT_IN), TERMS(*), WRK(LFREE)
      INTEGER IINFO(*)
      CHARACTER*8 RTNLBL(2)
      LOGICAL FNDLB2, FNDLAB, FOUND_T, FOUND_V, ANTSYM
      INTEGER KSYMP, NDERIV
      REAL*8  EDISP, E_KIN, E_POT, E_H1, E_H1F
      REAL*8, ALLOCATABLE :: PRPMO(:,:), H1PK(:), H1PK0(:),
     &                       H1SQ(:,:), CSO(:,:), TMP(:,:), HMO(:,:)
C
      DO I = 1, 9
         TERMS(I) = 0.0D0
      END DO
      DO I = 1, 8
         IINFO(I) = 0
      END DO
C
C     Property integrals on AOPROPER: kinetic and potential energy
C
      CALL SAMC_ENSURE_PROP_INTS(.FALSE.,.FALSE.,.TRUE.,WRK,LFREE)
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      REWIND LUPROP
      NEWPRP = .NOT. FNDLAB('EOFLABEL',LUPROP)
      REWIND LUPROP
      IF (.NOT.FNDLB2('POTENERG',RTNLBL,LUPROP)) THEN
         CALL PR1INT('POTENER',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,
     &               .FALSE.,0)
      END IF
      ALLOCATE(PRPMO(NORBT_IN,NORBT_IN))
      CALL SAMC_GET_PRPMO('KINENERG',CMO,PRPMO,KSYMP,ANTSYM,FOUND_T,
     &                    WRK,LFREE)
      E_KIN = 0.0D0
      IF (FOUND_T) E_KIN = DDOT(NORBT_IN*NORBT_IN,DMO,1,PRPMO,1)
      CALL SAMC_GET_PRPMO('POTENERG',CMO,PRPMO,KSYMP,ANTSYM,FOUND_V,
     &                    WRK,LFREE)
      E_POT = 0.0D0
      IF (FOUND_V) E_POT = -DDOT(NORBT_IN*NORBT_IN,DMO,1,PRPMO,1)
      DEALLOCATE(PRPMO)
C
C     One-electron Hamiltonian as stored (ONEHAMIL) and as used by
C     SIRIUS (SIRH1: with the finite-field terms)
C
      ALLOCATE(H1PK(NNBASX), H1PK0(NNBASX), H1SQ(NBAST_IN,NBAST_IN),
     &         CSO(NBAST_IN,NORBT_IN), TMP(NBAST_IN,NORBT_IN),
     &         HMO(NORBT_IN,NORBT_IN))
      H1PK  = 0.0D0
      H1PK0 = 0.0D0
      CSO   = 0.0D0
      DO ISYM = 1, NSYM
         IF (NBAS(ISYM) .GT. 0 .AND. NORB(ISYM) .GT. 0) THEN
            DO J = 1, NORB(ISYM)
               DO I = 1, NBAS(ISYM)
                  CSO(IBAS(ISYM) + I, IORB(ISYM) + J) =
     &               CMO(ICMO(ISYM) + (J - 1)*NBAS(ISYM) + I)
               END DO
            END DO
         END IF
      END DO
      CALL RDONEL('ONEHAMIL',.TRUE.,H1PK0,NNBASX)
      CALL SIRH1(H1PK,WRK,LFREE)
      E_H1  = 0.0D0
      E_H1F = 0.0D0
      CALL SAMC_EXPAND_BLOCKED(NBAST_IN,H1PK0,H1SQ)
      CALL DGEMM('N','N',NBAST_IN,NORBT_IN,NBAST_IN,1.0D0,H1SQ,
     &           NBAST_IN,CSO,NBAST_IN,0.0D0,TMP,NBAST_IN)
      CALL DGEMM('T','N',NORBT_IN,NORBT_IN,NBAST_IN,1.0D0,CSO,
     &           NBAST_IN,TMP,NBAST_IN,0.0D0,HMO,NORBT_IN)
      E_H1 = DDOT(NORBT_IN*NORBT_IN,DMO,1,HMO,1)
      CALL SAMC_EXPAND_BLOCKED(NBAST_IN,H1PK,H1SQ)
      CALL DGEMM('N','N',NBAST_IN,NORBT_IN,NBAST_IN,1.0D0,H1SQ,
     &           NBAST_IN,CSO,NBAST_IN,0.0D0,TMP,NBAST_IN)
      CALL DGEMM('T','N',NORBT_IN,NORBT_IN,NBAST_IN,1.0D0,CSO,
     &           NBAST_IN,TMP,NBAST_IN,0.0D0,HMO,NORBT_IN)
      E_H1F = DDOT(NORBT_IN*NORBT_IN,DMO,1,HMO,1) - E_H1
      DEALLOCATE(H1PK, H1PK0, H1SQ, CSO, TMP, HMO)
C
C     DFT-D dispersion correction: the same call as in SIRDIIS
C
      EDISP = 0.0D0
      IF (DODFT .AND. DODFTD) THEN
         NDERIV = 0
         CALL DFT_D_DAL_IFC(EDISP,NDERIV,WRK,LFREE)
         IINFO(5) = 1
      END IF
C
      TERMS(1) = POTNUC
      TERMS(2) = E_KIN
      TERMS(3) = E_POT
      TERMS(4) = E_H1
      TERMS(5) = E_H1F
      TERMS(6) = EDFTY + ESRDFTY
      TERMS(7) = ESOLT
      TERMS(8) = EDISP
      TERMS(9) = HFXFAC
      IF (DKTRAN) IINFO(1) = 1
      IF (NTYECP .GT. 0) IINFO(2) = 1
      IF (GAUNUC) IINFO(3) = 1
      IF (DOFDE) IINFO(6) = 1
      IINFO(7) = NFIELD
      IF (FOUND_T .AND. FOUND_V) IINFO(8) = 1
C
C     Environment code, in the order SIRIUS prints its final results
C
      IINFO(4) = 0
      IF (FLAG(16)) THEN
         IINFO(4) = 1
      ELSE IF (PCM .AND. (.NOT.MMPCM)) THEN
         IINFO(4) = 2
      ELSE IF (QM3 .AND. (.NOT.MMPCM)) THEN
         IINFO(4) = 4
      ELSE IF (QMMM) THEN
         IINFO(4) = 5
      ELSE IF (MMPCM) THEN
         IINFO(4) = 6
      ELSE IF (QMNPMM) THEN
         IINFO(4) = 7
      ELSE IF (USE_PELIB()) THEN
         IINFO(4) = 8
      END IF
      RETURN
      END
C
      SUBROUTINE SAMC_GET_DFT_FLAGS(IS_DFT,IS_SRDFT)
C     Kohn-Sham and short-range DFT flags of the job
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "infinp.h"
#include "gnrinf.h"
      LOGICAL IS_DFT, IS_SRDFT
      IS_DFT   = DODFT
      IS_SRDFT = DOCISRDFT .OR. DOHFSRDFT .OR. DOMCSRDFT
      RETURN
      END
C
      SUBROUTINE SAMC_PROP_LAST_MO(LABEL,CMO,NORBT_IN,NBAST_IN,PMO,
     &                             FOUND,WRK,LFREE)
C     MO-basis matrix of the LAST totally symmetric AOPROPER record with
C     this label. Records with a repeated label are appended to AOPROPER
C     and the usual reader returns the first one.
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "inforb.h"
#include "inftap.h"
      INTEGER NORBT_IN, NBAST_IN, LFREE
      CHARACTER*8 LABEL, RTNLBL(2)
      LOGICAL FNDLB2, FOUND
      REAL*8  CMO(*), PMO(NORBT_IN,NORBT_IN), WRK(LFREE)
      REAL*8, ALLOCATABLE :: BUF(:), SAVEB(:), SQ(:,:),
     &                       CSO(:,:), TMP(:,:)
C
      CALL DZERO(PMO,NORBT_IN*NORBT_IN)
      FOUND = .FALSE.
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      ALLOCATE(BUF(NNBASX), SAVEB(NNBASX))
      REWIND LUPROP
   10 CONTINUE
      IF (FNDLB2(LABEL,RTNLBL,LUPROP)) THEN
         IF (RTNLBL(2) .EQ. 'SYMMETRI') THEN
            CALL READT(LUPROP,NNBASX,BUF)
            CALL DCOPY(NNBASX,BUF,1,SAVEB,1)
            FOUND = .TRUE.
            GO TO 10
         END IF
      END IF
      CALL GPCLOSE(LUPROP,'KEEP')
      IF (FOUND) THEN
         ALLOCATE(SQ(NBAST_IN,NBAST_IN),
     &            CSO(NBAST_IN,NORBT_IN), TMP(NBAST_IN,NORBT_IN))
         CALL SAMC_EXPAND_BLOCKED(NBAST_IN,SAVEB,SQ)
         CSO = 0.0D0
         DO ISYM = 1, NSYM
            IF (NBAS(ISYM) .GT. 0 .AND. NORB(ISYM) .GT. 0) THEN
               DO J = 1, NORB(ISYM)
                  DO I = 1, NBAS(ISYM)
                     CSO(IBAS(ISYM) + I, IORB(ISYM) + J) =
     &                  CMO(ICMO(ISYM) + (J - 1)*NBAS(ISYM) + I)
                  END DO
               END DO
            END IF
         END DO
         CALL DGEMM('N','N',NBAST_IN,NORBT_IN,NBAST_IN,1.0D0,SQ,
     &              NBAST_IN,CSO,NBAST_IN,0.0D0,TMP,NBAST_IN)
         CALL DGEMM('T','N',NORBT_IN,NORBT_IN,NBAST_IN,1.0D0,CSO,
     &              NBAST_IN,TMP,NBAST_IN,0.0D0,PMO,NORBT_IN)
         DEALLOCATE(SQ, CSO, TMP)
      END IF
      DEALLOCATE(BUF, SAVEB)
      RETURN
      END
C
      SUBROUTINE SAMC_FINITE_NUCLEUS_TERM(CMO,DMO,NORBT_IN,NBAST_IN,
     &                                    E_FIN,WRK,LFREE)
C     Tr(D (V_Gaussian-nuclei - V_point-nuclei)) of the electron-nucleus
C     attraction energy: the nuclear attraction
C     integrals POTENERG (the positive operator) evaluated with the Gaussian nuclear charge
C     distribution of the job minus the same integrals for point nuclei
C     (GNUEXP set to zero while they are computed, then restored).
#include "implicit.h"
#include "dummy.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "gnrinf.h"
#include "inforb.h"
#include "inftap.h"
#include "nuclei.h"
      INTEGER NORBT_IN, NBAST_IN, LFREE
      REAL*8  CMO(*), DMO(NORBT_IN,NORBT_IN), E_FIN, WRK(LFREE)
      REAL*8  GSAVE(MXCENT)
      LOGICAL FOUND_G, FOUND_P, FNDLAB, ANTSYM
      INTEGER KSYMP
      REAL*8, ALLOCATABLE :: VG(:,:), VP(:,:)
      E_FIN = 0.0D0
      IF (.NOT. GAUNUC) RETURN
      ALLOCATE(VG(NORBT_IN,NORBT_IN), VP(NORBT_IN,NORBT_IN))
C     Gaussian-nucleus integrals: the first POTENERG record on the file
      CALL SAMC_GET_PRPMO('POTENERG',CMO,VG,KSYMP,ANTSYM,FOUND_G,
     &                    WRK,LFREE)
      IF (.NOT. FOUND_G) THEN
         DEALLOCATE(VG, VP)
         RETURN
      END IF
C     point-nucleus integrals appended as a second POTENERG record
      DO I = 1, MXCENT
         GSAVE(I) = GNUEXP(I)
         GNUEXP(I) = 0.0D0
      END DO
      IF (LUPROP .LE. 0) THEN
         CALL GPOPEN(LUPROP,'AOPROPER','UNKNOWN',' ','UNFORMATTED',
     &               IDUMMY,.FALSE.)
      END IF
      REWIND LUPROP
      NEWPRP = .NOT. FNDLAB('EOFLABEL',LUPROP)
      REWIND LUPROP
      CALL PR1INT('POTENER',WRK,LFREE,IDUMMY,IDUMMY,.FALSE.,.FALSE.,0)
      DO I = 1, MXCENT
         GNUEXP(I) = GSAVE(I)
      END DO
      CALL SAMC_PROP_LAST_MO('POTENERG',CMO,NORBT_IN,NBAST_IN,VP,
     &                       FOUND_P,WRK,LFREE)
      IF (FOUND_P) THEN
         E_FIN = -(DDOT(NORBT_IN*NORBT_IN,DMO,1,VG,1) -
     &             DDOT(NORBT_IN*NORBT_IN,DMO,1,VP,1))
      END IF
      DEALLOCATE(VG, VP)
      RETURN
      END
