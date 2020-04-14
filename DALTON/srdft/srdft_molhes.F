      SUBROUTINE SRDFT_MOLHES_DRIVER(WORK,LWORK,IPRINT)
C
C     This subroutine calculates the static srDFT contributions
C     to the molecular hessian
C
C     It is based on the DFT routine by
C     O.B. Lutnaes, D.J. Wilson  Jan 2004 tuh Sep 2004
C
#include "implicit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "priunit.h"
C
      INTEGER   LWORK, IPRINT
      REAL*8    WORK(LWORK)
#include "nuclei.h"
#include "inforb.h"
#include "dftcom.h"
#include "dftmolhes.h"
C
      CALL QENTER('SRDFT_MOLHES_DRIVER')
      IF (IPRINT .GE. 5)
     &   CALL TITLER('Output from SRDFT_MOLHES_DRIVER','*',103)
C
      KCMO   = 1
      KDMAT  = KCMO   + NCMOT
      KV1MAT = KDMAT  + N2BASX
      KDFTHS = KV1MAT + 3*N2BASX*NUCDEP
      KLAST  = KDFTHS + MXCOOR*MXCOOR
      LWRK   = LWORK  -  KLAST + 1
      IF (KLAST .GT. LWORK) CALL STOPIT('DFTMOLHES',' ',KLAST,LWORK)
C
C     Calculate V1MAT = Sa * Dmat in AO basis
C
      CALL GETV1MAT(0,WORK(KCMO),WORK(KDMAT),WORK(KV1MAT),
     &              WORK(KLAST),LWRK,IPRINT)
C
      CALL DZERO(WORK(KDFTHS),MXCOOR*MXCOOR)
! Jonas starter her
      CALL KICK_SLAVES_HESSTAT(NBAST,WORK(KDMAT),WORK(KV1MAT),NUCDEP,
     &                         IPRINT)
      CALL DFTINT(WORK(KDMAT),1,2,.FALSE.,WORK(KLAST),LWRK,
     &            DFTSTATHES,WORK(KDMAT),ELE)
      CALL DFT_HESSTAT_COLLECT(WORK(KDFTHS),WORK(KLAST),LWRK)
! Jonas slutter her
      CALL DFTHSSYM(WORK(KDFTHS),MXCOOR)
      CALL ADDHES(WORK(KDFTHS))

CAMT  Add Grimme empirical dispersion correction
      IF (DODFTD) THEN
         call quit('ERROR: DFT_D not fully implemented for srDFT yet')
         NDERIV=2 !Note hessians NYI, this will just cause a quit
         CALL DFT_D_DAL_IFC(EDISP,NDERIV,WORK(KLAST),LWRK)
      ENDIF

C
      IF (IPRINT.GT.1) THEN
        KCSTRA = KLAST
        KSCTRA = KCSTRA +  MXCOOR*MXCOOR
        KLAST  = KSCTRA +  MXCOOR*MXCOOR
        CALL HEADER('srDFT static contribution to molecular Hessian',-1)
        CALL PRIHES(WORK(KDFTHS),'CENTERS',WORK(KCSTRA),WORK(KSCTRA))
      END IF
      CALL QEXIT('SRDFT_MOLHES_DRIVER')
      RETURN
      END

      SUBROUTINE SRDFT_MOLHES(d1E, d2E, GAO, GAO1, GAO2, DMAT_C, DMAT_S)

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
     &           ISHELB, IB, IRPAX, JSCOOR, KBX, N2
      REAL*8, DIMENSION(3*NUCDEP) :: RHOCGRADVEC, RHOSGRADVEC
      REAL*8 :: HES(3*NUCDEP,3*NUCDEP)
      REAL*8, INTENT(IN) :: d1E(9), d2E(45), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,3,3), DMAT_C(NBAST,NBAST),
     &                      DMAT_S(NBAST,NBAST)
        DO N1 = 1,3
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
                  DO IB = ISTR, IEND
                    RHOCGRADVEC(ISCOOR) = RHOCGRADVEC(ISCOOR)
     &              + 2.0D0 * GAO(IB) * DMAT_C(IB,IA) * GAO1(KAX,N1)
                    IF (dft_spindns) THEN
                      RHOSGRADVEC(ISCOOR) = RHOSGRADVEC(ISCOOR)
     &                + 2.0D0 * GAO(IB) * DMAT_S(IB,IA) * GAO1(KAX,N1)
                    END IF !dft_spindns
                  END DO !IB
                END IF !KAX
                DO N2 = 1,3
C Using that IREPB = IREPA
                  IRPAXY = IEOR(IREPAX, ISYMAX(N2,1))
                  KAXY = IPTSYM(IORBA,IRPAXY)
                  IORBB = 0
                  IRPBX = IEOR(IREPA,ISYMAX(N2,1))
                  DO ISHELB = 1, KMAX
                    JSCOOR = IPTCNT(3*(NCENT(ISHELB)-1) + N2,0,1)
                    DO ICOMPB = 1, KHKT(ISHELB)
                      IORBB = IORBB + 1
                      IB = IPTSYM(IORBB,IREPA)
                      KBX = IPTSYM(IORBB,IRPBX)
                      IF (KAXY.GT.0) THEN
                        HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR) +
     &                  d1E(1) * 2.0D0 * GAO2(KAXY,N1,N2) *
     &                  GAO1(IB,N1) * DMAT_S(IB,IA) !N1?
                        IF (dft_spindns) THEN
                          HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR) +
     &                    d1E(2) * 2.0D0 * GAO2(KAXY,N1,N2) *
     &                    GAO(IB) * DMAT_S(IB,IA) !gao eller gao1
                        END IF !dft_spindns
                      END IF !KAXY
                      IF (KAX.GT.0 .and. KBX.GT.0) THEN
                        HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR) +
     &                  d1E(1) * 2.0D0 * GAO1(KAX,N1) * GAO1(KBX,N2) *
     &                  DMAT_C(IB,IA)
                        IF (dft_spindns) THEN
                          HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR) +
     &                    d1E(2) * 2.0D0 * GAO1(KAX,N1) * GAO1(KBX,N2)
     &                    * DMAT_S(IB,IA)
                        END IF !dft_spindns
                      END IF !KAX and KBX
                    END DO !ICOMPB
                  END DO !ISHELB
                END DO !N2
              END DO !ICOMPA
            END DO !ISHELA
          END DO !IREPA
        END DO !N1
        DO JSCOOR = 1,3*NUCDEP
          DO ISCOOR = 1,3*NUCDEP
            HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR)
     &      + d2E(1) * RHOCGRADVEC(ISCOOR) * RHOCGRADVEC(JSCOOR)
            IF (dft_spindns) THEN
              HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOCGRADVEC(ISCOOR) * RHOSGRADVEC(JSCOOR)
              HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOSGRADVEC(JSCOOR) * RHOCGRADVEC(ISCOOR)
              HES(ISCOOR,JSCOOR) = HES(ISCOOR,JSCOOR)
     &        + d2E(3) * RHOSGRADVEC(ISCOOR) * RHOSGRADVEC(JSCOOR)
            END IF !dft_spindns
          END DO !ISCOOR
        END DO !JSCOOR
      END SUBROUTINE





C Spøsrgsmål
C 1. Argument for subroutine?
C 2. Hvad skal includes?
C 2. Hvor kommer MAXREP, NBAS, ISYMAX, KMAX, IPTCNT, NCENT, KHKT, dft_spindns fra?
C 3. Problemer med argumenter til GAO2? I molgrad er den GAO2(NBAST,6)
C.       Hvis det skal rettes, husk også linje 15!
C 4. Skal der stå dimesions i linje 11? Altså HES

C. Evt. ændre så C2 og S2 ikke bliver gemt direkte i hes, men istedet i en anden variabel
C.    Hvis man gør det, kan de/dp ganges på til sidst istedet for hvert led

C. Evt. benyt frederiks KX, KY, KZ og koden til argument af GAO1
