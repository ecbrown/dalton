#define SRMOLHES_DEBUG -1
!
! FILE: srdft/srdft_molhes.F
!
C*****************************************************************************
      SUBROUTINE SRDFT_MOLHES_DRIVER(WORK,LWORK,IPRINT_in)
C*****************************************************************************
C
C     This subroutine calculates the static srDFT contributions
C     to the molecular hessian. 
C
C     Jonas Mikkelsen & Hans Joergen Aa. Jensen. Spring 2020.
C
C     Erik R. Kjellgren: extended to GGA. Fall 2020.
C     hjaaj: extended to srdft_spindns true. Feb. 2021
C
C     It is based on the DFT routine by
C     O.B. Lutnaes, D.J. Wilson  Jan 2004 tuh Sep 2004
C
C*****************************************************************************
      implicit none
! mxcent.h : MXCOOR
! priunit.h: LUPRI
! inftap.h : LUSIFC,LBSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! energy.h : GRADFT(:)
! nuclei.h : NUCDEP
! dftcom.h : srdft_spindns, IPRDFT
! srdft_info.h : IATOM_GD
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "priunit.h"
#include "inftap.h"
#include "inforb.h"
#include "energy.h"
#include "nuclei.h"
#include "dftcom.h"
#include "srdft_info.h"

      integer, intent(in)   :: IPRINT_in, LWORK
      real*8, intent(inout) :: WORK(LWORK)
      real*8  :: EDFT(3)
      integer :: NDAO, KFREE, LFREE, KDAO, KDCAO, KDVAO, KCMO, KVXCMAT,
     &           KDV, KQTAO, KHESMOL, KCSTRA, KSCTRA, KLAST, IPRINT

      CALL QENTER('SRDFT_MOLHES_DRIVER')

      IPRINT = MAX(IPRINT_in, SRMOLHES_DEBUG )

      IF (IPRINT .GE. 4)
     &   CALL TITLER('Output from SRDFT_MOLHES_DRIVER','*',103)

      KFREE = 1
      LFREE = LWORK

      IATOM_GD = -1 ! signal to call SRDFT_MOLHES and not SRDFT_GD in each grid point

      IF (NASHT .GT. 0) THEN
         IF (SRDFT_SPINDNS) THEN
            NDAO = 2 ! DT=DC+DV and DS
         ELSE
            NDAO = 1 ! DT=DC+DV
         END IF
      ELSE
         NDAO = 1 ! DT=DC
      END IF
      CALL MEMGET2('REAL','DAO' ,KDAO,NDAO*N2BASX,WORK,KFREE,LFREE)
      ! allocation for MO reortho contribution QTAO (see comment below)
      CALL MEMGET2('REAL','QTAO',KQTAO,3*NUCDEP*N2BASX,
     &   WORK,KFREE,LFREE)

!     get mo coefficients in CMO, and DV, DS if needed
      CALL MEMGET2('REAL','CMO',KCMO,NCMOT,WORK,KFREE,LFREE)
      IF (LUSIFC .LE. 0) THEN
         CALL QUIT('SIRIFC not open in SRDFT_MOLHES_DRIVER')
      END IF
      REWIND LUSIFC
      CALL MOLLAB(LBSIFC,LUSIFC,LUPRI)
      READ (LUSIFC)
      READ (LUSIFC)
      CALL READT (LUSIFC,NCMOT,WORK(KCMO))

C     read DV (and DS, if SRDFT_SPINDNS)
      IF (NASHT .GT. 0) THEN
         CALL MEMGET2('REAL','DV',KDV,NDAO*NNASHX,WORK,KFREE,LFREE)
         READ (LUSIFC)
         CALL READT (LUSIFC,NDAO*NNASHX,WORK(KDV))
      END IF

C     calculate DTAO in WORK(KDAO) (and DSAO in WORK(KDAO+N2BASX), if SRDFT_SPINDNS)
      IF (NASHT .EQ. 0) THEN
         KDCAO = KDAO
         KDVAO = KDAO
      ELSE
         KDVAO = KDAO
         CALL MEMGET2('REAL','DCAO',KDCAO,N2BASX,WORK,KFREE,LFREE)
      END IF
      CALL FCKDEN((NISHT.GT.0),(NASHT.GT.0),
     &            WORK(KDCAO),WORK(KDVAO),WORK(KCMO),WORK(KDV),
     &            WORK(KFREE),LFREE)
      IF (NISHT .GT. 0 .AND. NASHT .GT. 0) THEN
         CALL DAXPY(N2BASX,1.0D0,WORK(KDCAO),1,WORK(KDVAO),1)
      END IF

!     Calculate all QTAO_a = SAO^(-1) * SAO_a
!     (later in SRDFT_MOLHES: V1AO_a_X = QTAO_a * DTAO_X; X=C,S)
!     (IATOM < 0 signals all derivatives)

      CALL SRDFT_GET_QTAO(-1,WORK(KCMO),WORK(KQTAO),
     &   WORK,KFREE,LFREE,IPRDFT)
!     CALL  SRDFT_GET_QTAO(IATOM, CMO, QTAO,
!    &   WORK, KFREE, LFREE, IPRINT_in)

!
      CALL MEMREL('after SRDFT_GET_QTAO',WORK,1,KCMO,KFREE,LFREE)
      CALL MEMGET2('REAL','MOLHES_DFT',KHESMOL,MXCOOR*MXCOOR,
     &             WORK,KFREE,LFREE)
      CALL DZERO(WORK(KHESMOL),MXCOOR*MXCOOR)

!     NOTE: when DO_MOLHES true and DOATR false, then
!     calculate static srDFT contributions to MOLHES.

!     NOTE: when DO_MOLHES is true, then
!     VxcMAT inside SRDFT is not modified by SRDFT,
!     instead VxcMAT used to pass QTAO in to SRDFT_MOLHES
      CALL SRDFT(NDAO,WORK(KQTAO),WORK(KDAO),EDFT,WORK(KHESMOL),
     &   .FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,
     &   WORK(KFREE),LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,VxcMAT,DMAT,EDFT(1:3),HESMOL,
C    &           DOERG,DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,
C    &           WORK,LWORK,IPRINT_in)

      CALL MEMREL('SRDFT_MOLHES_DRIVER',WORK,1,1,KFREE,LFREE)
      CALL ADDHES(WORK(KHESMOL))

CAMT  Add Grimme empirical dispersion correction
      IF (DODFTD) THEN
         call quit(
     &   'ERROR: srDFT_D not fully implemented for srDFT Hessian yet')
!        NDERIV=2 !Note hessians NYI, this will just cause a quit
!        CALL srDFT_D_DAL_IFC(EDISP,NDERIV,WORK(KLAST),LWORK)
      ENDIF
C
      IF (IPRINT .GE. 2) THEN
        KCSTRA = KFREE
        KSCTRA = KCSTRA +  MXCOOR*MXCOOR
        KLAST  = KSCTRA +  MXCOOR*MXCOOR
        CALL HEADER('srDFT static contribution to molecular Hessian',-1)
        CALL PRIHES(WORK(KHESMOL),'CENTERS',WORK(KCSTRA),WORK(KSCTRA))
        CALL HEADER('srDFT static contribution to molecular Gradient',
     &              -1)
        CALL PRIGRD(GRADFT,WORK(KCSTRA),WORK(KSCTRA))
      END IF
      CALL QEXIT('SRDFT_MOLHES_DRIVER')
      RETURN
      END ! SRDFT_MOLHES_DRIVER

C*****************************************************************************
      SUBROUTINE SRDFT_MOLHES(HESMOL, d1E, d2E, GAO, GAO1, GAO2, GAO3,
     &                        DMATGAOSR, DMAT_C, DMAT_S, QTAO, DOGGA)
C*****************************************************************************
!
! Author: Jonas Mikkelsen, SDU, DK (2020); LDA code
!
! intent(in):  (r = (x,y,z) of grid point)
!   d1E, d2E         : 1. and 2. derivatives of Exc(r)
!   GAO, GAO1, GAO2  : xhi_a(r), d(xhi_a)/dq, d2(xhi_a)/d(q_1)d(q_2); q = x,y,z
!   DMATGAOSR(i,1:2) : sum(j) DMAT_{C,S}(i,j) GAO(j)
!   DMAT_C, DMAT_S   : Charge and spin density AO density matrices
!   QTAO(:,:,q,a)    : Sao(inv) * Tao_{a,q}; q = x,y,z; a = atom number
!
! intent(inout):
!   HESMOL           : add contribution to mol.Hess. from this grid point
!   dftcom.h(GRADFT) : add contribution to mol.grad. from this grid point
C*****************************************************************************
        implicit none
! priunit.h: LUPRI
! energy.h : GRADFT()
! symmet.h : MAXREP, IPTCNT(), IPTSYM(), ?
! shells.h : KMAX, KHKT(), ?
! dftcom.h : SRDFT_SPINDNS
! inforb.h : NBAST, ?
! nuclei.h : NUCDEP
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
#include "priunit.h"
#include "energy.h"
#include "symmet.h"
#include "shells.h"
#include "dftcom.h"
#include "inforb.h"
#include "nuclei.h"
! aosotr.h : IPCEN()
#include "aosotr.h"

      LOGICAL, intent(in) :: DOGGA
      REAL*8, intent(in) :: d1E(9), d2E(45), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,6), GAO3(NBAST,10),
     &                      DMATGAOSR(NBAST,2), 
     &                      QTAO(NBAST,NBAST,3,NUCDEP),
     &                      DMAT_C(NBAST,NBAST), DMAT_S(NBAST, NBAST)
      REAL*8, intent(inout) :: HESMOL(MXCOOR,MXCOOR)
      INTEGER :: N1, IREPA, ISTR, IEND, IREPAX, IORBA, ISHELA, ISCOOR,
     &           ICOMPA, IA, KAX, IRPAXY, KAXY, IORBB, IRPBX, ICOMPB,
     &           ISHELB, IB, JSCOOR, KBX, N2, N12X, IATOM, I, N1i, N2i,
     &           N123X
      INTEGER, PARAMETER :: N12(3,3)=reshape([1,2,3,2,4,5,3,5,6],[3,3])
      INTEGER, PARAMETER :: N123(3,3,3)=
     &         reshape([1, 2, 3, 2, 4, 5, 3, 5, 6, 2, 4, 5, 4, 7, 8,
     &                  5, 8, 9, 3, 5, 6, 5, 8, 9, 6, 9, 10],
     &                 [3,3,3])
      REAL*8 :: drho_c(3), drho_s(3), dArho_c(3), dArho_s(3), 
     &          dABrho_c(3), dABrho_s(3), dBrho_c(3), dBrho_s(3),
     &          GAMCCGRADVEC(3*NUCDEP,2), 
     &          GAMSSGRADVEC(3*NUCDEP,2), GAMCSGRADVEC(3*NUCDEP,2)

! automatic arrays:
      REAL*8 :: RHOCGRADVEC(3*NUCDEP,2), RHOSGRADVEC(3*NUCDEP,2),
     &          TMP(NBAST)
      REAL*8 :: DDOT ! blas library function

#if SRMOLHES_DEBUG > 4
      integer, save :: ii = 0
      real*8, save  :: rhosum(1:6) = 0.0d0, rho2sum(1:6)=0.0d0
      ii = ii + 1
#endif

!     REAL*8, PARAMETER :: THR = 1.0D-7
!     If (srdft_spindns) Then
!     Else
!        IF (abs(d1E(1)).LT.THR.AND.abs(d2E(1)).LT.THR) RETURN
!     ENDIF

      RHOCGRADVEC(1:3*NUCDEP,1:2)  = 0.0D0
      RHOSGRADVEC(1:3*NUCDEP,1:2)  = 0.0D0
      GAMCCGRADVEC(1:3*NUCDEP,1:2) = 0.0D0
      GAMSSGRADVEC(1:3*NUCDEP,1:2) = 0.0D0
      GAMCSGRADVEC(1:3*NUCDEP,1:2) = 0.0D0
      drho_c(:)   = 0.0d0
      drho_s(:)   = 0.0d0
      dArho_c(:)  = 0.0d0
      dArho_s(:)  = 0.0d0
      dBrho_c(:)  = 0.0d0
      dBrho_s(:)  = 0.0d0
      dABrho_c(:) = 0.0d0
      dABrho_s(:) = 0.0d0

! calculate reortho contribution to RHOCGRADVEC & RHOSGRADVEC
      DO IATOM = 1, NUCDEP
         DO N1 = 1, 3
         CALL DGEMV('N',NBAST,NBAST,-1.0D0,
     &      QTAO(1,1,N1,IATOM),NBAST,
     &      DMATGAOSR(1,1),1, 0.0D0,TMP,1) ! TMP(NBAST)
            ISCOOR = IPTCNT(3*(IATOM - 1) + N1,0,1)
            RHOCGRADVEC(ISCOOR,2) = DDOT(NBAST,GAO,1,TMP,1)

         IF (srdft_spindns) THEN
            CALL DGEMV('N',NBAST,NBAST,-1.0D0,
     &      QTAO(1,1,N1,IATOM),NBAST,
     &      DMATGAOSR(1,2),1, 0.0D0,TMP,1) ! TMP(NBAST)
            RHOSGRADVEC(ISCOOR,2) = DDOT(NBAST,GAO,1,TMP,1)
         END IF

         END DO ! N1 = 1,3
      END DO ! IATOM = 1, NUCDEP

!     IF (MAXREP .EQ. 0 .and. .not. DOGGA) THEN
      if (.false.) then
         ! simpler code if no symmetry
         ! NB GGA not implemented here yet TODO

         ! Dervative contributions to RHOCGRADVEC & RHOSGRADVEC
         DO IA = 1, NBAST
            ISCOOR = 3*(IPCEN(IA)-1)
            RHOCGRADVEC(ISCOOR+1,1) = RHOCGRADVEC(ISCOOR+1,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,1)
            RHOCGRADVEC(ISCOOR+2,1) = RHOCGRADVEC(ISCOOR+2,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,2)
            RHOCGRADVEC(ISCOOR+3,1) = RHOCGRADVEC(ISCOOR+3,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,3)
         IF (SRDFT_SPINDNS) THEN
            RHOSGRADVEC(ISCOOR+1,1) = RHOSGRADVEC(ISCOOR+1,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,1)
            RHOSGRADVEC(ISCOOR+2,1) = RHOSGRADVEC(ISCOOR+2,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,2)
            RHOSGRADVEC(ISCOOR+3,1) = RHOSGRADVEC(ISCOOR+3,1)
     &          - 2.0D0 * DMATGAOSR(IA,1) * GAO1(IA,3)
         END IF
            DO N1 = 1,3
               DO N2 = 1,3
                  N12X=N12(N1,N2)
                  ! these terms only when xhi_b = xhi_a
                  ! (and thus also atom_b = atom_a)
                  HESMOL(ISCOOR+N1,ISCOOR+N2) =
     &            HESMOL(ISCOOR+N1,ISCOOR+N2) +
     &               d1E(1) * 2.0D0 * GAO2(IA,N12X) *
     &                DMATGAOSR(IA,1)
                  IF (srdft_spindns) THEN
                     HESMOL(ISCOOR+N1,ISCOOR+N2) =
     &               HESMOL(ISCOOR+N1,ISCOOR+N2) +
     &               d1E(2) * 2.0D0 * GAO2(IA,N12X) *
     &                DMATGAOSR(IA,2)
                  END IF !srdft_spindns
               DO IB = 1, NBAST
                  JSCOOR = 3*(IPCEN(IB)-1)
                  HESMOL(ISCOOR+N1,JSCOOR+N2) =
     &            HESMOL(ISCOOR+N1,JSCOOR+N2) +
     &               d1E(1) * 2.0D0 * GAO1(IA,N1) * GAO1(IB,N2) *
     &               DMAT_C(IB,IA)
                  IF (srdft_spindns) THEN
                     HESMOL(ISCOOR+N1,JSCOOR+N2) =
     &               HESMOL(ISCOOR+N1,JSCOOR+N2) +
     &               d1E(2) * 2.0D0 * GAO1(IA,N1) * GAO1(IB,N2) *
     &               DMAT_S(IB,IA)
                  END IF !srdft_spindns
               END DO ! IB
               END DO ! N2
            END DO ! N1
         END DO ! IA
         GO TO 1000 ! skip MAXREP > 0 code
      END IF ! MAXREP .eq. 0 (no symmetry)

        DO N1 = 1,3 ! x,y,z of nucleus A
          DO IREPA = 0, MAXREP
            ISTR = IBAS(IREPA+1) + 1
            IEND = IBAS(IREPA+1) + NBAS(IREPA+1)
            IREPAX = IEOR(IREPA,ISYMAX(N1,1))
            IORBA = 0
            DO ISHELA = 1, KMAX
              ISCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + N1,0,1)
              DO ICOMPA = 1, KHKT(ISHELA)
                IORBA = IORBA + 1
                IA = IPTSYM(IORBA,IREPA)
                KAX = IPTSYM(IORBA,IREPAX)
                IF (KAX.GT.0) THEN
! === LDA PART ===
                   RHOCGRADVEC(ISCOOR,1) = RHOCGRADVEC(ISCOOR,1)
     &              - 2.0D0 * DMATGAOSR(IA,1) * GAO1(KAX,N1)
                   IF (srdft_spindns) THEN
                      RHOSGRADVEC(ISCOOR,1) = RHOSGRADVEC(ISCOOR,1)
     &                - 2.0D0 * DMATGAOSR(IA,2) * GAO1(KAX,N1)
                   END IF !srdft_spindns
! === GGA part ===
                IF (DOGGA) THEN
                  DO IB = ISTR, IEND
                    DO i = 1,3
                      N12X = N12(N1,i)
                      dArho_c(i) = DMAT_C(IB,IA)
     &                             * (
     &                                GAO2(KAX,N12X)*GAO(IB)
     &                              + GAO1(KAX,i)*GAO1(IB,N1)
     &                               )
                      drho_c(i) = DMAT_C(IB,IA) * GAO1(KAX,i) * GAO(IB)
                      GAMCCGRADVEC(ISCOOR,1) = GAMCCGRADVEC(ISCOOR,1)
     &                                    - 4.0d0 * dArho_c(i)*drho_c(i)
     &                                    - 4.0d0 * dArho_c(i)*drho_c(i)
                      IF (srdft_spindns) THEN
                        dArho_s(i) = DMAT_S(IB,IA)
     &                              * (
     &                                 GAO2(KAX,N12X)*GAO(IB)
     &                               + GAO1(KAX,i)*GAO1(IB,N1)
     &                                )
                        drho_s(i) = DMAT_S(IB,IA) * GAO1(KAX,i)*GAO(IB)
                        GAMSSGRADVEC(ISCOOR,1) = GAMSSGRADVEC(ISCOOR,1)
     &                                    - 4.0d0 * dArho_s(i)*drho_s(i)
     &                                    - 4.0d0 * dArho_s(i)*drho_s(i)
                        GAMCSGRADVEC(ISCOOR,1) = GAMCSGRADVEC(ISCOOR,1)
     &                                    - 4.0d0 * dArho_c(i)*drho_s(i)
     &                                    - 4.0d0 * dArho_s(i)*drho_c(i)
                      END IF !spindns
                    END DO
                  END DO
                END IF !DOGGA
                END IF !KAX

                DO N2 = 1,3 ! x,y,z of nucleus B
                  N12X=N12(N1,N2)
!                 Using that IREPB = IREPA
                  IRPAXY = IEOR(IREPAX, ISYMAX(N2,1))
                  KAXY = IPTSYM(IORBA,IRPAXY)
                  IF (KAXY.GT.0) THEN
! === LDA PART ===
                    JSCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + N2,0,1)
                    HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &                               + d1E(1) * 2.0D0 * GAO2(KAXY,N12X)
     &                               * DMATGAOSR(IA,1)
                    IF (srdft_spindns) THEN
                      HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &                               + d1E(2) * 2.0D0 * GAO2(KAXY,N12X) 
     &                               * DMATGAOSR(IA,2)
                    END IF !srdft_spindns
! === GGA part ===
                  IF (DOGGA) THEN
                    DO i = 1,3
                      N1i = N12(N1,i)
                      dArho_c(i)=DMAT_C(KAXY,IA)*(GAO2(KAXY,N1i)*GAO(IA)
     &                           + GAO1(KAXY,i)*GAO1(IA,N1))
                      drho_c(i) = DMAT_C(KAXY,IA)*GAO1(KAXY,i) * GAO(IA)
                    END DO
                  END IF
                  END IF !KAXY
                  IORBB = 0
                  IRPBX = IEOR(IREPA,ISYMAX(N2,1))
                  DO ISHELB = 1, KMAX
                    JSCOOR = IPTCNT(3*(NCENT(ISHELB)-1) + N2,0,1)
                    DO ICOMPB = 1, KHKT(ISHELB)
                      IORBB = IORBB + 1
                      IB = IPTSYM(IORBB,IREPA)
                      KBX = IPTSYM(IORBB,IRPBX)
                      IF (KAX.GT.0 .and. KBX.GT.0) THEN
                        HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR) +
     &                  d1E(1) * 2.0D0 * GAO1(KAX,N1) * GAO1(KBX,N2) *
     &                  DMAT_C(IB,IA)
                      IF (srdft_spindns) THEN
                        HESMOL(ISCOOR,JSCOOR)= HESMOL(ISCOOR,JSCOOR) +
     &                    d1E(2) * 2.0D0 * GAO1(KAX,N1) * GAO1(KBX,N2)
     &                    * DMAT_S(IB,IA)
                        END IF !srdft_spindns
                      IF (DOGGA) THEN
                        DO i = 1,3
                          N1i = N12(N1,i)
                          N2i = N12(N2,i)
                          N123X = N123(N1,N2,i)
                          dBrho_c(i) = DMAT_C(IB,IA) 
     &                                 * (
     &                                    GAO2(KBX,N1i)*GAO(KAX) 
     &                                  + GAO1(KBX,i)*GAO1(KAX,N1)
     &                                   )
                         dABrho_c(i) = -4.0d0*DMAT_C(IB,IA)
     &                                 * (
     &                                    GAO1(KBX,i)*GAO1(KAX,N1)
     &                                  + GAO2(KBX,N1)*GAO(KAX)
     &                                   )
                         if (srdft_spindns) then
                           dBrho_s(i) = DMAT_S(IB,IA)
     &                                  * (
     &                                     GAO2(KBX,N1i)*GAO(KAX)
     &                                   + GAO1(KBX,i)*GAO1(KAX,N1)
     &                                    )
                           dABrho_s(i) = -4.0d0*DMAT_S(IB,IA)
     &                                   * (
     &                                      GAO1(KBX,i)*GAO1(KAX,N1)
     &                                    + GAO2(KBX,N1)*GAO(KAX)
     &                                     )
                         end if
                         IF (N1.EQ.N2) THEN
                           dABrho_c(i) = dABrho_c(i)+2.0d0*DMAT_C(IB,IA)
     &                                   * (
     &                                       GAO3(KBX,N123X)*GAO(KAX) 
     &                                     + GAO2(KBX,N1i)*GAO1(KAX,N2)
     &                                     + GAO2(KBX,N2i)*GAO1(KAX,N1)
     &                                     )
                           if (srdft_spindns) then
                             dABrho_s(i) = dABrho_s(i) 
     &                                     + 2.0d0*DMAT_S(IB,IA)
     &                                     * (
     &                                         GAO3(KBX,N123X)*GAO(KAX) 
     &                                      + GAO2(KBX,N1i)*GAO1(KAX,N2)
     &                                      + GAO2(KBX,N2i)*GAO1(KAX,N1)
     &                                       )
                           end if
                         END IF
                         HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR) 
     &                                          + d1E(3)
     &                                          * (
     &                                             dABrho_c(i)*drho_c(i)
     &                                           + dArho_c(i)*dBrho_c(i)
     &                                           + drho_c(i)*dABrho_c(i)
     &                                           + dBrho_c(i)*dArho_c(i)
     &                                            )
                          if (srdft_spindns) then
                            HESMOL(ISCOOR,JSCOOR) =HESMOL(ISCOOR,JSCOOR)
     &                                             + d1E(4)
     &                                             * (
     &                                             dABrho_s(i)*drho_s(i)
     &                                           + dArho_s(i)*dBrho_s(i)
     &                                           + drho_s(i)*dABrho_s(i)
     &                                           + dBrho_s(i)*dArho_s(i)
     &                                               )
                            HESMOL(ISCOOR,JSCOOR) =HESMOL(ISCOOR,JSCOOR)
     &                                             + d1E(5)
     &                                             * (
     &                                             dABrho_c(i)*drho_s(i)
     &                                           + dArho_c(i)*dBrho_s(i)
     &                                           + drho_c(i)*dABrho_s(i)
     &                                           + dBrho_c(i)*dArho_s(i)
     &                                               )
                          end if
                        END DO
                      END IF !DOGGA
                      END IF !KAX and KBX
                    END DO !ICOMPB
                  END DO !ISHELB
                END DO !N2
              END DO !ICOMPA
            END DO !ISHELA
          END DO !IREPA
        END DO !N1

 1000 CONTINUE ! goto here from special nsym=1 code above

      ! MOLGRAD static srDFT contribution (reortho term later)
      DO JSCOOR = 1,3*NUCDEP
        GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &                   + d1E(1)*RHOCGRADVEC(JSCOOR,1)
        IF (srdft_spindns) THEN
          GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &                     + d1E(2)*RHOSGRADVEC(JSCOOR,1)
        END IF
        IF (DOGGA) THEN
          GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &                     + d1E(3)*GAMCCGRADVEC(JSCOOR,1)
          IF (srdft_spindns) THEN
            GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &                       + d1E(4)*GAMSSGRADVEC(JSCOOR,1)
            GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &                       + d1E(5)*GAMCSGRADVEC(JSCOOR,1)
          END IF
        END IF
      END DO
      ! add reortho contribution needed for MOLHES term, but not for MOLGRAD
      RHOCGRADVEC(:,1) = RHOCGRADVEC(:,1) + RHOCGRADVEC(:,2)
      IF (srdft_spindns) THEN
        RHOSGRADVEC(:,1) = RHOSGRADVEC(:,1) + RHOSGRADVEC(:,2)
      END IF !srdft_spindns

      DO JSCOOR = 1,3*NUCDEP
        DO ISCOOR = 1,3*NUCDEP
          HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &          + d2E(1) * RHOCGRADVEC(ISCOOR,1) * RHOCGRADVEC(JSCOOR,1)
          IF (srdft_spindns) THEN
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &          + d2E(2) * RHOCGRADVEC(ISCOOR,1) * RHOSGRADVEC(JSCOOR,1)
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &          + d2E(2) * RHOSGRADVEC(JSCOOR,1) * RHOCGRADVEC(ISCOOR,1)
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &          + d2E(3) * RHOSGRADVEC(ISCOOR,1) * RHOSGRADVEC(JSCOOR,1)
          END IF !srdft_spindns
          IF (DOGGA) THEN
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(4) * GAMCCGRADVEC(ISCOOR,1) * GAMCCGRADVEC(JSCOOR,1)
            IF (srdft_spindns) THEN
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(5) * GAMCCGRADVEC(ISCOOR,1) * GAMSSGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(5) * GAMSSGRADVEC(ISCOOR,1) * GAMCCGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(6) * GAMSSGRADVEC(ISCOOR,1) * GAMSSGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(7) * GAMCCGRADVEC(ISCOOR,1) * GAMCSGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(7) * GAMCSGRADVEC(ISCOOR,1) * GAMCCGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(8) * GAMSSGRADVEC(ISCOOR,1) * GAMCSGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(8) * GAMCSGRADVEC(ISCOOR,1) * GAMSSGRADVEC(JSCOOR,1)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(9) * GAMCSGRADVEC(ISCOOR,1) * GAMCSGRADVEC(JSCOOR,1)
            END IF
          END IF
        END DO !ISCOOR
      END DO !JSCOOR
#if SRMOLHES_DEBUG > 4
      rhosum(1:6) = rhosum(1:6) + rhocgradvec(1:6,1)
      rho2sum(1:6) = rho2sum(1:6) + rhocgradvec(1:6,2)
      if (ii .eq. 27770) then
      ! mod(ii,1000) .eq. 0) then
        write(lupri,*) 'ii, rhocgradvec',ii,rhocgradvec(1:6,1)
        write(lupri,*) 'ii, rhosum ',ii,rhosum(1:6)
        write(lupri,*) 'ii, rho2sum',ii,rho2sum(1:6)
      end if
#endif
      END SUBROUTINE ! SRDFT_MOLHES

C*****************************************************************************
      SUBROUTINE SRDFT_GET_QTAO(IATOM, CMO, QTAO, WORK, KFREE, LFREE, 
     &                          IPRINT_in)
C*****************************************************************************
!
! intent(out) :
!   QTAO(:,:,q,a) = Sao^(-1) * Tao_{a,q}
!   where Tao is the connection matrix, q is coordinate, a is atom
!
! intent(in) :
!   IATOM < 0 : Geometrical derivatives of all atoms.
!   IATOM > 0 : Geometrical derivatives of atom number iatom..
!   IATOM = 0 : Magnetic-field derivatives.
!   CMO, IPRINT
!
! intent(inout) :
!   WORK, KFREE, LFREE
C*****************************************************************************
      implicit none
! inforb.h : NBAST,NSYM,N2BASX, ...
! nuclei.h : NUCDEP
! abainf.h : NODIFC
! oneadr.h : LABUFI
! inftap.h : LUDA1
#include "mxcent.h"
#include "priunit.h"
#include "inforb.h"
#include "nuclei.h"
#include "abainf.h"
#include "oneadr.h"
#include "inftap.h"

      integer, intent(in) :: IATOM, IPRINT_in
      real*8, intent(in) :: CMO(*)
      integer, intent(inout) :: KFREE, LFREE
      real*8, intent(inout) :: WORK(*)
      real*8, intent(out) :: QTAO(N2BASX,3,NUCDEP)
      logical :: OLDDX
      character :: KEY*4
      integer :: KFRSAV, ISYM, JSTRT, JSTOP, KTDAO, KTDAOx, KTDAOy,
     &           KTDAOz, KSAOINV, NBASI, NORBI, JATOM, KATOM, I,
     &           JTDAO, IPRINT
      real*8  :: FAC

      IPRINT = MAX( IPRINT_in, SRMOLHES_DEBUG )
      IF (NODIFC) THEN ! symmetric connection
         KEY = 'OMAT'
         FAC = 1.0D0
         IF (LUDA1.LT.0 .AND. IATOM.LT.0 ) THEN
            CALL GPOPEN(LUDA1,'ABACUS.DA1','OLD',
     &                  'DIRECT',' ',LABUFI,OLDDX)
         END IF
      ELSE ! natural connection
         KEY = 'DMAT'
         FAC = 2.0D0
      END IF

      IF (IATOM.GT.0) THEN ! geometric derivatives of one atom
         JSTRT = IATOM
         JSTOP = IATOM
      ELSE IF (IATOM .EQ. 0) THEN
         JSTRT = 0
         JSTOP = 0
      ELSE ! geometric derivatives of all atoms
         JSTRT = 1
         JSTOP = NUCIND
      END IF

      IF (IPRINT .GE. 5) THEN
         CALL TITLER('Output from SRDFT_GET_QTAO','*',103)
         WRITE(LUPRI,'(A,I0)') 'IATOM  = ',IATOM
         WRITE(LUPRI,'(A,L1)') 'NODIFC = ',NODIFC
      END IF

      KFRSAV = KFREE
      ! calculate Sao^(-1) = CMO * CMO^T
      CALL MEMGET2('REAL','SAO-1',KSAOINV,N2BASX,WORK,KFREE,LFREE)
      CALL DZERO(WORK(KSAOINV),N2BASX)
      DO ISYM = 1, NSYM
         NBASI = NBAS(ISYM)
         NORBI = NORB(ISYM)
         IF (NORBI .EQ. 0) CYCLE
         CALL DGEMM('N','T',NBASI,NBASI,NORBI,1.0D0,
     &                 CMO(1+ICMO(ISYM)),NBASI,
     &                 CMO(1+ICMO(ISYM)),NBASI,0.0D0,
     &                 WORK(KSAOINV+I2BAS(ISYM)),NBAST)
      END DO

      IF (IPRINT.GE.20) THEN
         CALL HEADER('Sao inverse matrix, SAOINV',-1)
         CALL OUTPUT(WORK(KSAOINV),1,NBAST,1,NBAST,
     &                NBAST,NBAST,-1,LUPRI)
      END IF

      CALL MEMGET2('REAL','TDAO',KTDAO,3*N2BASX,WORK,KFREE,LFREE)
      KTDAOx = KTDAO; KTDAOy = KTDAO + N2BASX; KTDAOz = KTDAOy + N2BASX

      KATOM = 0 ! atom index for QTAO
      DO JATOM = JSTRT, JSTOP
         KATOM = KATOM + 1
         CALL DZERO(WORK(KTDAO),3*N2BASX)
         CALL ONEDRL(KEY,WORK(KTDAOx),WORK(KTDAOy),WORK(KTDAOz),JATOM,
     &               .TRUE.,.TRUE.,.TRUE.,WORK(KFREE),LFREE,0,0)
         CALL DGEMM('N','N',NBAST,3*NBAST,NBAST,FAC,
     &              WORK(KSAOINV),NBAST,
     &              WORK(KTDAO),NBAST,0.0D0,
     &              QTAO(1,1,KATOM),NBAST) ! Sao^(-1) * (Sao_a,x Sao_a,y Sao_a,z)
         IF (IPRINT.GT.20) THEN
            DO I = 1, 3
               JTDAO = KTDAO + (I-1)*N2BASX
               CALL HEADER('Derivative connection matrix, TDAO',-1)
               WRITE (LUPRI,'(2X,A,2I5)') ' atom and coor:',JATOM,I
               CALL OUTPUT(WORK(JTDAO),1,NBAST,1,NBAST,
     &                     NBAST,NBAST,-1,LUPRI)
               CALL HEADER('Derivative connection matrix, QTAO',-1)
               WRITE (LUPRI,'(2X,A,2I5)') ' atom and coor:',JATOM,I
               CALL OUTPUT(QTAO(1,I,KATOM),1,NBAST,1,NBAST,
     &                     NBAST,NBAST,-1,LUPRI)
            END DO
         END IF
      END DO

      IF (NODIFC .AND. IATOM.LT.0) CALL GPCLOSE(LUDA1,'KEEP')

      CALL MEMREL('SRDFT_GET_QTAO',WORK,1,KFRSAV,KFREE,LFREE)
      END SUBROUTINE ! SRDFT_GET_QTAO


C*****************************************************************************
      SUBROUTINE SRDFT_GD_DRIVER(JATOM,FC_D,FDFT_D,WORK,LWORK,IPRINT_in)
C*****************************************************************************
!
! PURPOSE: add srDFT components to Fock derivative matrices, needed
!          for molhes reothonormalization and relaxation parts.
!
! intent(in)
!     JATOM  : which atom to calculate GD contributions for
!     LWORK  : available scratch space in WORK
!     IPRINT : print level
!
! intent(inout)
!     FC_D()   : in - H1D, out - H1D + VxcD; first for rho_C, second for rho_S, but only if SRDFT_SPNDNS
!
! intent(out)
!     FDFT_D() : first for rho_C, second for rho_S, but only if SRDFT_SPNDNS
!     (see SRDFT_GD for more explanation of srDFT FC_D and FDFT_D contributions)
!
! note: FC_D is in AO basis, FDFT_D is in MO basis.
!
! intent(scratch) :
!     WORK(LWORK)
C*****************************************************************************
      implicit none

! priunit.h : LUPRI
! inftap.h : LUSIFC,LBSIFC
! inforb.h : NCMOT, NBAST, N2BASX, NASHT, ...
! dftcom.h : srdft_spindns, IPRDFT
! srdft_info.h : IATOM_GD
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "priunit.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"
#include "srdft_info.h"

      integer, intent(in)   :: JATOM, LWORK, IPRINT_in
      real*8, intent(inout) :: WORK(LWORK)
      real*8, intent(inout) :: FC_D(N2BASX,3,2)
      real*8, intent(out)   :: FDFT_D(N2BASX,3,2)
      real*8  :: EDFT(3)
      integer :: IPRINT, KFREE, LFREE, I, KHESMOL
      integer :: KCMO, NDAO, KDAO,KDCAO,KDVAO,
     &           KDV,KV_MAT, KQTAO, KFC_D, KFDFT_D
      integer :: NFAO, N_V_mat, JFDFT_D

      CALL QENTER('SRDFT_GD_DRIVER')
      IPRINT = max(SRMOLHES_DEBUG,IPRINT_in)
      IF (IPRINT .GE. 5)
     &   CALL TITLER('Output from SRDFT_GD_DRIVER','*',103)

      IATOM_GD = JATOM ! transfer current atom to srdft_info.h

      KFREE = 1
      LFREE = LWORK

      IF (NASHT .GT. 0) THEN
         IF (SRDFT_SPINDNS) THEN
            NDAO = 2 ! DTao=DCao+DVao and DSao
            NFAO = 4 ! FC, FS, FCDFT, FSDFT
         ELSE
            NDAO = 1 ! DTao=DCao+DVao
            NFAO = 2 ! FC, FCDFT
         END IF
      ELSE
         NDAO = 1 ! DTao=DCao
         NFAO = 2 ! FC, FCDFT
      END IF
      CALL MEMGET2('REAL','DAO' ,KDAO,NDAO*N2BASX,WORK,KFREE,LFREE)
      ! allocation for MO reortho contribution QTAO (see comment below)
      N_V_mat = 3 + NFAO*3
      CALL MEMGET2('REAL','V_MAT',KV_MAT,N_V_mat*N2BASX,
     &   WORK,KFREE,LFREE)
      KQTAO   = KV_MAT
      KFC_D   = KQTAO  + 3*N2BASX
      KFDFT_D = KFC_D  + (NFAO/2)*3*N2BASX
      CALL DZERO(WORK(KV_MAT), N_V_mat*N2BASX)

!     get MO coefficients in CMO, and DV, DS if needed
      CALL MEMGET2('REAL','CMO',KCMO,NCMOT,WORK,KFREE,LFREE)
      IF (LUSIFC .LE. 0) THEN
         CALL QUIT('SIRIFC not open in SRDFT_GD_DRIVER')
      END IF
      REWIND LUSIFC
      CALL MOLLAB(LBSIFC,LUSIFC,LUPRI)
      READ (LUSIFC)
      READ (LUSIFC)
      CALL READT (LUSIFC,NCMOT,WORK(KCMO))

C     read DV (and DS, if SRDFT_SPINDNS)
      IF (NASHT .GT. 0) THEN
         CALL MEMGET2('REAL','DV',KDV,NDAO*NNASHX,WORK,KFREE,LFREE)
         READ (LUSIFC)
         CALL READT (LUSIFC,NDAO*NNASHX,WORK(KDV))
      ELSE
         CALL MEMGET2('REAL','DV',KDV,    0      ,WORK,KFREE,LFREE)
      END IF

C     calculate DTAO in WORK(KDAO) (and DSAO in WORK(KDAO+N2BASX), if SRDFT_SPINDNS)
      IF (NASHT .EQ. 0) THEN
         KDCAO = KDAO
         KDVAO = KDAO
      ELSE
         KDVAO = KDAO
         CALL MEMGET2('REAL','DCAO',KDCAO,N2BASX,WORK,KFREE,LFREE)
      END IF
      CALL FCKDEN((NISHT.GT.0),(NASHT.GT.0),
     &            WORK(KDCAO),WORK(KDVAO),WORK(KCMO),WORK(KDV),
     &            WORK(KFREE),LFREE)
      IF (NISHT .GT. 0 .AND. NASHT .GT. 0) THEN
         CALL DAXPY(N2BASX,1.0D0,WORK(KDCAO),1,WORK(KDVAO),1)
      END IF

!     Calculate QTAO_a = SAO^(-1) * SAO_a for atom a=IATOM_GD
!     (later in SRDFT_GD: V1AO_a_X = QTAO_a * DTAO_X; X=C,S)

      CALL SRDFT_GET_QTAO(IATOM_GD,WORK(KCMO),WORK(KQTAO),
     &   WORK,KFREE,LFREE,IPRDFT)

#if SRMOLHES_DEBUG > 20
         CALL HEADER('srDFT QTAO derivative matrix (x direction)',
     &      -1)
         CALL OUTPUT(WORK(KQTAO),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT QTAO derivative matrix (y direction)',
     &      -1)
         CALL OUTPUT(WORK(KQTAO+n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT QTAO derivative matrix (z direction)',
     &      -1)
         CALL OUTPUT(WORK(KQTAO+2*n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
#endif
!
      CALL MEMREL('after SRDFT_GET_QTAO',WORK,1,KDV,KFREE,LFREE)

!     NOTE: when DO_MOLHES and IATOM_GD .gt. 0, then
!     calculate srDFT contributions to FC_D and FDFT_D.

!     NOTE: V_MAT(N2BASX,1:3) are used to pass QTAO in to SRDFT_GD,
!     it is not modified by SRDFT,
!     V_MAT(N2BASX,4:6) contains srDFT contribution to FD_D after SRDFT,
!     V_MAT(N2BASX,7:9) contains FDFT_D after SRDFT,

      CALL MEMGET2('REAL','HESMOL',KHESMOL,0,WORK,KFREE,LFREE) ! zero length, not used in this case
      CALL SRDFT(NDAO,WORK(KV_MAT),WORK(KDAO),EDFT,WORK(KHESMOL),
     &   .FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,.FALSE.,
     &   WORK(KFREE),LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,VxcMAT,DMAT,EDFT(1:3),HESMOL,
C    &           DOERG,DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,
C    &           WORK,LWORK,IPRINT_in)

#if SRMOLHES_DEBUG > 40
         CALL HEADER('srDFT QTAO_x derivative matrix after SRDFT',
     &      -1)
         CALL OUTPUT(WORK(KQTAO),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT QTAO_y derivative matrix after SRDFT',
     &      -1)
         CALL OUTPUT(WORK(KQTAO+n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT QTAO_z derivative matrix after SRDFT',
     &      -1)
         CALL OUTPUT(WORK(KQTAO+2*n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
#endif
#if SRMOLHES_DEBUG > 30
         CALL HEADER('srDFT FC_D Fock derivative matrix (x direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (y direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D+n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (z direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D+2*n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (x direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (y direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D+N2BASX),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (z direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D+2*N2BASX),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
#endif

      ! finish FC_D and FCDFT_D
      CALL srFDFT_GD_SYM(WORK(KFC_D),WORK(KFDFT_D),NBAST)
      IF (SRDFT_SPINDNS) THEN
         ! finish FS_D and FSDFT_D
         CALL srFDFT_GD_SYM(WORK(KFC_D+N2BASX),WORK(KFDFT_D+N2BASX),
     &      NBAST)
      END IF
      CALL DAXPY(NDAO*3*N2BASX,1.0D0,WORK(KFC_D),1,FC_D,1) ! add to H1_D

#if SRMOLHES_DEBUG > 20
         CALL HEADER('srDFT FC_D Fock derivative matrix (x direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (y direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D+n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (z direction)',
     &      -1)
         CALL OUTPUT(WORK(KFC_D+2*n2basx),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (x direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (y direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D+N2BASX),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D AO basis (z direction)',-1)
         CALL OUTPUT(WORK(KFDFT_D+2*N2BASX),1,NBAST,1,NBAST,
     &      NBAST,NBAST,-1,LUPRI)
#endif

      ! transform FDFT_D to MO basis
      DO I = 1, 3
         JFDFT_D = KFDFT_D+(I-1)*N2BASX
         CALL ONETRA(WORK(KCMO),FDFT_D(1,I,1),WORK(JFDFT_D),
     &               WORK(KFREE),LFREE,IATOM_GD,I,IPRINT)
         IF (NDAO .GT. 1) THEN ! also srDFT_SPINDNS
            JFDFT_D = JFDFT_D + N2BASX
            CALL ONETRA(WORK(KCMO),FDFT_D(1,I,2),WORK(JFDFT_D),
     &                  WORK(KFREE),LFREE,IATOM_GD,I,IPRINT)
         END IF
      END DO

      CALL MEMREL('SRDFT_GD_DRIVER',WORK,1,1,KFREE,LFREE)

      IF (IPRINT.GT.10) THEN
         CALL HEADER('srDFT FC_D Fock derivative matrix (x direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,1,1),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (y direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,2,1),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FC_D Fock derivative matrix (z direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,3,1),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D MO basis (x direction)',-1)
         CALL OUTPUT(FDFT_D(1,1,1),1,NORBT,1,NORBT,NORBT,NORBT,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D MO basis (y direction)',-1)
         CALL OUTPUT(FDFT_D(1,2,1),1,NORBT,1,NORBT,NORBT,NORBT,-1,LUPRI)
         CALL HEADER('srDFT FDFT_D MO basis (z direction)',-1)
         CALL OUTPUT(FDFT_D(1,3,1),1,NORBT,1,NORBT,NORBT,NORBT,-1,LUPRI)
      IF (SRDFT_SPINDNS) THEN
         CALL HEADER('srDFT FS_D Fock derivative matrix (x direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,1,2),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FS_D Fock derivative matrix (y direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,2,2),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FS_D Fock derivative matrix (z direction)',
     &      -1)
         CALL OUTPUT(FC_D(1,3,2),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FSDFT_D MO basis (x direction)',-1)
         CALL OUTPUT(FDFT_D(1,1,2),1,NORBT,1,NORBT,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FSDFT_D MO basis (y direction)',-1)
         CALL OUTPUT(FDFT_D(1,2,2),1,NORBT,1,NORBT,NBAST,NBAST,-1,LUPRI)
         CALL HEADER('srDFT FSDFT_D MO basis (z direction)',-1)
         CALL OUTPUT(FDFT_D(1,3,2),1,NORBT,1,NORBT,NBAST,NBAST,-1,LUPRI)
      END IF ! SRDFT_SPINDNS
      END IF ! IPRINT test

      CALL QEXIT('SRDFT_GD_DRIVER')

      END SUBROUTINE ! SRDFT_GD_DRIVER

C*****************************************************************************
      SUBROUTINE SRDFT_GD(V_MAT, d1E, d2E, GAO, GAO1, GAO2,
     &                    DMATGAOSR, DMAT_C, DMAT_S, QTAO)
C*****************************************************************************
!
! PURPOSE: add srDFT component to Fock geometrical derivative matrices,
!          FC_D and FDFT_D, in each grid point; final matrices are
!          needed for molhes reorthonormalization and relaxation parts.
!
! intent(in):  (r = (x,y,z) of grid point)
!   d1E, d2E         : 1. and 2. derivatives of Exc(r)
!   GAO, GAO1, GAO2  : xhi_a(r), d(xhi_a)/dq, d2(xhi_a)/d(q_1)d(q_2); q = x,y,z
!   DMATGAOSR(i,1:2) : sum(j) DMAT_{C,S}(i,j) GAO(j)
!   DMAT_C, DMAT_S   : Charge and spin density AO density matrices
!   QTAO(:,:,1:3)    : Sao(inv) * Tao_{a,q}; 1:3 = x,y,z; a = atom number IATOM_GD
!
! intent(out):
!   V_MAT(:,1:3,1)   : = FC_D(:,1:3) for static srDFT contributions
!              to molecular hessian, that is, the srDFT contributions
!              to the derivative of the generalized fock matrix.
!              Reorthonormalization contributions are calculated in
!              ABARHS-ABATR1; 1:3=x,y,z components for IATOM_GD.
!   V_MAT(:,1:3,2or4): = FDFT_D(:,1:3) remaining srDFT terms
!              for total derivative fock matrix for calculation
!              of diffferentiated electronic GD gradients (needed for response calculation);
!              4:6=x,y,z components for IATOM_GD.
!   if (srDFT_SPINDNS) also FS_D and FSDFT_D in V_MAT, see below.
!
! intent(scratch)
!     WORK(LWORK)
C*****************************************************************************
        implicit none
! priunit.h: LUPRI
! symmet.h : MAXREP, IPTCNT(), IPTSYM(), ?
! shells.h : KMAX, KHKT(), ?
! dftcom.h : SRDFT_SPINDNS
! inforb.h : NBAST, ?
! nuclei.h : NUCDEP
! srdft_info.h : IATOM_GD
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
#include "priunit.h"
#include "symmet.h"
#include "shells.h"
#include "dftcom.h"
#include "inforb.h"
#include "nuclei.h"
#include "srdft_info.h"

      REAL*8, intent(in) :: d1E(9), d2E(45),
     &                      GAO(NBAST), GAO1(NBAST,3), GAO2(NBAST,6),
     &                      DMATGAOSR(NBAST,2),
     &                      QTAO(NBAST,NBAST,3),
     &                      DMAT_C(NBAST,NBAST), DMAT_S(NBAST,NBAST)
      REAL*8, intent(inout) :: V_MAT(NBAST,NBAST,3,*)

      INTEGER :: N1, ISTR, IEND, IREPAX, IORBA, IA, KAX, IB
      INTEGER :: IREPA, ISHELA, ICOMPA
      INTEGER :: j_FC, j_FS, j_FCDFT, j_FSDFT

! automatic arrays:
      REAL*8 :: RHOCGRADVEC(3), RHOSGRADVEC(3), TMP(NBAST)

      REAL*8  :: A_factor
      REAL*8  :: DDOT ! blas library function

#if SRMOLHES_DEBUG > 10
      integer, save :: ii, jatom_gd=-1
      real*8,  save :: rhosum(3) = 0.0d0

      if (iatom_gd .ne. jatom_gd) then
         write(lupri,*) 'new atom, rhosum, ii =',iatom_gd, rhosum, ii
         rhosum = 0.0d0
         ii = 0
         jatom_gd = iatom_gd
      end if
      ii = ii + 1
#endif

! Some matrices have different places in V_MAT depending
! on  spin density or not

      IF (srDFT_spindns) THEN
        j_FC    = 1
        j_FS    = 2
        j_FCDFT = 3
        j_FSDFT = 4
      ELSE
        j_FC    = 1
        j_FS    = 0
        j_FCDFT = 2
        j_FSDFT = 0
      END IF
!    V_MAT(i,j,1:3,j_FC):
!       FC_D(i,j,1:3,1) = FC_D(i,j,1:3,1)
!           - 2 * GAO1(i,1:3) * D1E(1) * GAO(j)
!    V_MAT(i,j,1:3,j_FCDFT):
!       FDFT_D(i,j,1:3,1) = FDFT_D(i,j,1:3,1)
!           + GAO(i) * D2E(1) * GAO(j) * RHOCGRADVEC(1:3)
!    if (srDFT_SPINDSN) then
!    V_MAT(i,j,1:3,j_FS):
!       FC_D(i,j,1:3,2) = FC_D(i,j,1:3,2)
!           - 2 * GAO1(i,1:3) * D1E(2) * GAO(j)
!    V_MAT(i,j,1:3,j_FSDFT):
!       FDFT_D(i,j,1:3,2) = FDFT_D(i,j,1:3,2)
!           + GAO(i) * D2E(1) * GAO(j) * RHOSGRADVEC(1:3)
!    end if
!
! where i = IA, j = IB below


      RHOCGRADVEC(1:3) = 0.0D0
      RHOSGRADVEC(1:3) = 0.0D0
      DO N1 = 1,3 ! x,y,z of nucleus A
C ====== RHOCGRADVEC AND RHOSGRADVEC REORTHO CONTRIBUTIONS
         CALL DGEMV('N',NBAST,NBAST,-1.0D0,QTAO(1,1,N1),
     &         NBAST,DMATGAOSR(1,1),1,0.0D0,TMP,1) !Skal der ændres i det her call?
         RHOCGRADVEC(N1) = RHOCGRADVEC(N1) + DDOT(NBAST,GAO,1,TMP,1)
         IF (srdft_spindns) THEN
            CALL DGEMV('N',NBAST,NBAST,-1.0D0,QTAO(1,1,N1),
     &           NBAST,DMATGAOSR(1,2),1,0.0D0,TMP,1) !Skal der ændres i det her call?
            RHOSGRADVEC(N1) = RHOSGRADVEC(N1) + DDOT(NBAST,GAO,1,TMP,1)
         END IF !spindns
      END DO !N1
      DO IREPA = 0, MAXREP
        ISTR = IBAS(IREPA+1) + 1
        IEND = IBAS(IREPA+1) + NBAS(IREPA+1)
        IREPAX = IEOR(IREPA,ISYMAX(N1,1))
        IORBA = 0
        DO ISHELA = 1, KMAX
          IF (IATOM_GD .NE. NCENT(ISHELA)) THEN
             IORBA = IORBA + KHKT(ISHELA)
             CYCLE
          END IF
          DO ICOMPA = 1, KHKT(ISHELA)
            IORBA = IORBA + 1
            IA = IPTSYM(IORBA,IREPA)
            KAX = IPTSYM(IORBA,IREPAX)
            IF (KAX.GT.0) THEN
              DO N1 = 1,3
C ====== DERIVATIVE CONTRIBUTIONS TO RHOCGRADVEC AND RHOSGRADVEC ======
                RHOCGRADVEC(N1) = RHOCGRADVEC(N1)
     &            - 2.0D0 * DMATGAOSR(IA,1) * GAO1(KAX,N1)
                A_factor = - 2.0D0*GAO1(KAX,N1)*D1E(1)
                CALL DAXPY(NBAST,A_factor,GAO,1,V_MAT(1,IA,N1,j_FC),1)

                IF (srdft_spindns) THEN
                  RHOSGRADVEC(N1) = RHOSGRADVEC(N1)
     &            - 2.0D0 * DMATGAOSR(IA,2) * GAO1(KAX,N1)
                  A_factor = - 2.0D0*GAO1(KAX,N1)*D1E(2)
                  CALL DAXPY(NBAST,A_factor,GAO,1,V_MAT(1,IA,N1,j_FS),1)
                END IF !srdft_spindns
              END DO !N1
            END IF !KAX
          END DO !ICOMPA

        END DO !ISHELA
      END DO !IREPA
      DO N1 = 1,3
        DO IA = 1,NBAST
          DO IB = 1,IA ! FCDFT and FSDFT are symmetric, the IB>IA
                       ! half is constructed in SRDFT_GD_DRIVER
             V_MAT(IB,IA,N1,j_FCDFT) = V_MAT(IB,IA,N1,j_FCDFT)
     &           + GAO(IB) * D2E(1) * GAO(IA) * RHOCGRADVEC(N1)
          IF (srdft_spindns) THEN
             V_MAT(IB,IA,N1,j_FSDFT) = V_MAT(IB,IA,N1,j_FSDFT)
     &           + GAO(IB) * D2E(2) * GAO(IA) * RHOSGRADVEC(N1)
          END IF !spindns
          END DO !IB
        END DO !IA
      END DO !N1

#if SRMOLHES_DEBUG > 10
      rhosum = rhosum + rhocgradvec
      if (ii .eq. 27770) then
!     if (mod(ii,1000) .eq. 0) then
        write(lupri,*) 'ii, rhocgradvec',ii,rhocgradvec(1:3)
        write(lupri,*) 'atom, rhosum =',iatom_gd, rhosum
      end if
#endif

      END SUBROUTINE ! SRDFT_GD


C*****************************************************************************
      PURE SUBROUTINE srFDFT_GD_SYM(FC_D, FDFT_D, NBAST)
C*****************************************************************************
      implicit none

      INTEGER, intent(in)   :: NBAST
      REAL*8, intent(inout) :: FC_D(NBAST,NBAST,3),FDFT_D(NBAST,NBAST,3)
      INTEGER :: IX,IA,IB
      REAL*8  :: AVE

      DO IX = 1, 3
         DO IB = 1, NBAST
            DO IA = 1, IB - 1
               AVE = 0.5D0*(FC_D(IA,IB,IX) + FC_D(IB,IA,IX))
               FC_D(IA,IB,IX) = AVE
               FC_D(IB,IA,IX) = AVE
            END DO
         END DO
         DO IB = 1, NBAST
            DO IA = IB + 1, NBAST
               FDFT_D(IA,IB,IX) = FDFT_D(IB,IA,IX)
            END DO
         END DO
      END DO
      RETURN
      END
! ... end of file srdft_molhes.F
