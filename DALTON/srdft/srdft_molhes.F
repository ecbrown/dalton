      SUBROUTINE SRDFT_MOLHES_DRIVER(WORK,LWORK,IPRINT)
C
C     This subroutine calculates the static srDFT contributions
C     to the molecular hessian
C
C     It is based on the DFT routine by
C     O.B. Lutnaes, D.J. Wilson  Jan 2004 tuh Sep 2004
C

      implicit none

! mxcent.h : MXCOOR
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
C
      integer, intent(in) :: iprint
      integer :: LWORK, ipnt, ipnt_st, ipnt_end
      real*8  :: WORK(LWORK), EDFT(3)
      integer :: NDAO, KFREE, LFREE, KDAO,KDCAO,KDVAO,KCMO,KEXCMAT,KDV
      integer :: KHESDFT, KCSTRA, KSCTRA, KLAST

! priunit.h : LUPRI
! inftap.h : LUSIFC,LBSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! dftcom.h : srdft_spindns, IPRDFT
#include "priunit.h"
!include "nuclei.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"
#include "energy.h"
!include "dftmolhes.h"
C
      CALL QENTER('SRDFT_MOLHES_DRIVER')

      IF (IPRINT .GE. 4)
     &   CALL TITLER('Output from SRDFT_MOLHES_DRIVER','*',103)

      KFREE = 1
      LFREE = LWORK

      IF (NASHT .GT. 0) THEN
         IF (SRDFT_SPINDNS) THEN
            NDAO = 2 ! DT=DC+DV and DS
         ELSE 
            NDAO = 1 ! DT=DC+DV
         END IF
      ELSE 
         NDAO = 1 ! DT=DC
      END IF
      CALL MEMGET2('REAL','DAO',KDAO,NDAO*N2BASX,WORK,KFREE,LFREE)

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
      CALL MEMREL('after FCKDEN',WORK,1,KCMO,KFREE,LFREE)
      CALL MEMGET2('REAL','EXCMAT',KEXCMAT,0,WORK,KFREE,LFREE)
      CALL MEMGET2('REAL','MOLHES_DFT',KHESDFT,MXCOOR*MXCOOR,
     &             WORK,KFREE,LFREE)
      CALL DZERO(WORK(KHESDFT),MXCOOR*MXCOOR)
      CALL SRDFT(NDAO,WORK(KEXCMAT),WORK(KDVAO),EDFT,WORK(KHESDFT),
     &   .FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,
     &   WORK(KFREE),LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,EXCMAT,DMAT,EDFT(1:3),HESMOL,
C    &           DOERG,DO_MOLGRAD,DO_MOLHES,DOATR,TRIPLET,
C    &           WORK,LWORK,IPRINT_in)
      CALL MEMREL('SRDFT_MOLHES_DRIVER',WORK,1,1,KFREE,LFREE)
C
!     KCMO   = 1
!     KDMAT  = KCMO   + NCMOT
!     KV1MAT = KDMAT  + N2BASX
!     KHESDFT= KV1MAT + 3*N2BASX*NUCDEP
!     KLAST  = KHESDFT+ MXCOOR*MXCOOR
!     LWRK   = LWORK  -  KLAST + 1
!     IF (KLAST .GT. LWORK) CALL STOPIT('DFTMOLHES',' ',KLAST,LWORK)
C
C     Calculate V1MAT = Sa * Dmat in AO basis
C
!     CALL GETV1MAT(0,WORK(KCMO),WORK(KDMAT),WORK(KV1MAT),
!    &              WORK(KLAST),LWRK,IPRINT)
C
!     CALL DZERO(WORK(KHESDFT),MXCOOR*MXCOOR)
! Jonas starter her
!     CALL KICK_SLAVES_HESSTAT(NBAST,WORK(KDMAT),WORK(KV1MAT),NUCDEP,
!    &                         IPRINT)
!     CALL DFTINT(WORK(KDMAT),1,2,.FALSE.,WORK(KLAST),LWRK,
!    &            DFTSTATHES,WORK(KDMAT),ELE)
!     CALL DFT_HESSTAT_COLLECT(WORK(KHESDFT),WORK(KLAST),LWRK)
! Jonas slutter her
!     CALL DFTHSSYM(WORK(KHESDFT),MXCOOR)
!     CALL ADDHES(WORK(KHESDFT))

CAMT  Add Grimme empirical dispersion correction
!     IF (DODFTD) THEN
!        call quit('ERROR: DFT_D not fully implemented for srDFT yet')
!        NDERIV=2 !Note hessians NYI, this will just cause a quit
!        CALL DFT_D_DAL_IFC(EDISP,NDERIV,WORK(KLAST),LWRK)
!     ENDIF

C
      IF (IPRINT.GT.0) THEN
        KCSTRA = KFREE
        KSCTRA = KCSTRA +  MXCOOR*MXCOOR
        KLAST  = KSCTRA +  MXCOOR*MXCOOR
        CALL HEADER('srDFT static contribution to molecular Hessian',-1)
        CALL PRIHES(WORK(KHESDFT),'CENTERS',WORK(KCSTRA),WORK(KSCTRA))
        CALL HEADER('srDFT static contribution to molecular Gradient',
     &              -1)
        CALL PRIGRD(GRADFT,WORK(KCSTRA),WORK(KSCTRA))
      END IF
      CALL QEXIT('SRDFT_MOLHES_DRIVER')
      RETURN
      END

      SUBROUTINE SRDFT_MOLHES(HESMOL,d1E, d2E, GAO, GAO1, GAO2,
     &                        DMATGAOSR, DMAT_C, DMAT_S)
!
! Author: Jonas Mikkelsen, SDU, DK (2020); LDA code
!
! intent in:  (r = (x,y,z) of grid point)
!   d1E, d2E         : 1. and 2. derivatives of Exc(r)
!   GAO, GAO1, GAO2  : xhi_a(r), d(xhi_a)/d(ksi), d2(xhi_a)/d(ksi_1)d(ksi_2)
!   DMATGAOSR(a,1:2) : sum(b) DMAT_{C,S}(a,b) GAO(b)
!   DMAT_C, DMAT_S   : Charge and spin density AO density matrices
!
! intent inout:
!   HESMOL           : add contribution to Hessian from this grid point

        implicit none

#include "priunit.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
#include "energy.h"
#include "symmet.h"
#include "shells.h"
#include "dftcom.h"
#include "inforb.h"
#include "nuclei.h"

      INTEGER :: N1, IREPA, ISTR, IEND, IREPAX, IORBA, ISHELA, ISCOOR,
     &           ICOMPA, IA, KAX, IRPAXY, KAXY, IORBB, IRPBX, ICOMPB,
     &           ISHELB, IB, IRPAX, JSCOOR, KBX, N2, N12X
      INTEGER, PARAMETER :: N12(3,3)=reshape([1,2,3,2,4,5,3,5,6],[3,3])
      REAL*8 :: RHOCGRADVEC(NUCDEP,2), RHOSGRADVEC(NUCDEP,2)
      REAL*8 :: HESMOL(MXCOOR,MXCOOR)
      REAL*8 :: DMATGAOSR(NBAST,2)
      REAL*8 :: d1E(9), d2E(45), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,6), DMAT_C(NBAST,NBAST),
     &                      DMAT_S(NBAST,NBAST), A, B, C, D, E, F, G, H
      REAL*8, PARAMETER :: THR = 1.0D-7
!      If (srdft_spindns) Then 
!      Else
!         IF (abs(d1E(1)).LT.THR.AND.abs(d2E(1)).LT.THR) RETURN
!      ENDIF
      RHOCGRADVEC(1:NUCDEP,1:2) = 0.0D0
      RHOSGRADVEC(1:NUCDEP,1:2) = 0.0D0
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
                KAX = IPTSYM(IORBA,IRPAX)
                IF (KAX.GT.0) THEN
C ====== LDA LOOP ======
                   RHOCGRADVEC(ISCOOR) = RHOCGRADVEC(ISCOOR)
     &              + 2.0D0 * DMATGAOSR(IA,1) * GAO1(KAX,N1)
                   IF (srdft_spindns) THEN
                      RHOSGRADVEC(ISCOOR) = RHOSGRADVEC(ISCOOR)
     &                + 2.0D0 * DMATGAOSR(IA,2) * GAO1(KAX,N1)
                   END IF !srdft_spindns
                END IF !KAX

                DO N2 = 1,3 ! x,y,z of nucleus B
                  N12X=N12(N1,N2)
C Using that IREPB = IREPA
                  IRPAXY = IEOR(IREPAX, ISYMAX(N2,1))
                  KAXY = IPTSYM(IORBA,IRPAXY)
                  IF (KAXY.GT.0) THEN
                    JSCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + N2,0,1)
                    HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR) +
     &                d1E(1) * 2.0D0 * GAO2(KAXY,N12X) *
     &                DMATGAOSR(IA,1)
                    IF (srdft_spindns) THEN
                      HESMOL(ISCOOR,JSCOOR)= HESMOL(ISCOOR,JSCOOR) +
     &                  d1E(2) * 2.0D0 * GAO2(KAXY,N12X) *
     &                  DMATGAOSR(IA,2)
                    END IF !srdft_spindns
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
                      END IF !KAX and KBX
                    END DO !ICOMPB
                  END DO !ISHELB
                END DO !N2
              END DO !ICOMPA
            END DO !ISHELA
          END DO !IREPA
        END DO !N1
        DO JSCOOR = 1,3*NUCDEP
          GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &    - d1E(1)*RHOCGRADVEC(JSCOOR) - d1E(2)*RHOSGRADVEC(JSCOOR)
          DO ISCOOR = 1,3*NUCDEP
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &      + d2E(1) * RHOCGRADVEC(ISCOOR) * RHOCGRADVEC(JSCOOR)
            IF (srdft_spindns) THEN
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOCGRADVEC(ISCOOR) * RHOSGRADVEC(JSCOOR)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOSGRADVEC(JSCOOR) * RHOCGRADVEC(ISCOOR)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(3) * RHOSGRADVEC(ISCOOR) * RHOSGRADVEC(JSCOOR)
            END IF !srdft_spindns
          END DO !ISCOOR
        END DO !JSCOOR
      END SUBROUTINE
