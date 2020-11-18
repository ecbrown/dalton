

C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD_DRIVER(WORK, LWORK, IPRINT)
C*****************************************************************************
C
C   Jan. 2020: driver routine for srDFT contributions to molecular gradient
C   Implemented by Frederik Kamper, Erik Kjellgren and HJAAJ
C
C*****************************************************************************
      implicit none

! priunit.h : LUPRI
! inftap.h : LUSIFC,LBSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! dftcom.h : srdft_spindns, IPRDFT
#include "priunit.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"
#include "dummy.h"

      integer, intent(in) :: iprint
      integer :: LWORK
      real*8  :: WORK(LWORK), EDFT(3)
      integer :: NDAO, KFREE, LFREE, KDAO,KDCAO,KDVAO,KCMO,KVxcMAT,KDV

      CALL QENTER('SRDFT_MOLGRAD_DRIVER')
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
         CALL QUIT('SIRIFC not open in SRDFT_MOLGRAD_DRIVER')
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
         CALL MEMGET2('REAL','DV',KDV, 0         ,WORK,KFREE,LFREE)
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
      CALL MEMGET2('REAL','VxcMAT',KVxcMAT,0,WORK,KFREE,LFREE)

      CALL SRDFT(NDAO,WORK(KVxcMAT),WORK(KDVAO),EDFT,VDUMMY,.FALSE.,
     &          .TRUE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,WORK(KFREE),
     &           LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,VxcMAT,DMAT,EDFT(1:3),HESDFT,DOERG,
C    &           DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,WORK,LWORK,IPRINT_in)

      CALL MEMREL('SRDFT_MOLGRAD_DRIVER',WORK,1,1,KFREE,LFREE)
      CALL QEXIT('SRDFT_MOLGRAD_DRIVER')
      RETURN
      END SUBROUTINE


C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD(d1E, GAO, GAO1, GAO2, DMAT_C, DMAT_S, 
     &                         rho_grad, DOGGA, do_metagga)
C*****************************************************************************
C
C   Jan. 2020, molecular gradient for srDFT LDA, GGA and MGGA.
C   Implemented by Frederik Kamper, Erik Kjellgren and HJAAJ
C
C*****************************************************************************
        implicit none
! inforb.h -> NBAST
#include "priunit.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
#include "energy.h"
#include "symmet.h"
#include "shells.h"
#include "dftcom.h"
#include "inforb.h"

      INTEGER :: KX, KY, KZ, IX, ISCOOR, IREPA, KA, ISTR, IEND, IA, IB,
     &           ICOMPA, ISHELA, IRPAX, IORBA, I


      REAL*8  :: FRC, GX_SS, GY_SS, GZ_SS, GX_CC, GY_CC, GZ_CC, GX_CS,
     &           GY_CS, GZ_CS, LDA_S_GRAD, LDA_C_GRAD, GA2_CC,
     &           GA2_SS, GAMMA_CC, GAMMA_SS, GAMMA_CS, TAU_C, TAU_S
      REAL*8, INTENT(IN) :: d1E(9), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,6), DMAT_C(NBAST, NBAST),
     &                      DMAT_S(NBAST,NBAST), RHO_GRAD(3,2)
      LOGICAL, INTENT(IN) :: DO_METAGGA, DOGGA
        DO IX = 1, 3
         IF (IX.EQ.1) THEN
            KX = 1
            KY = 2
            KZ = 3
         ELSE IF (IX.EQ.2) THEN
            KX = 2
            KY = 4
            KZ = 5
         ELSE
            KX = 3
            KY = 5
            KZ = 6
         END IF
         DO IREPA = 0, MAXREP
            ISTR = IBAS(IREPA+1) + 1
            IEND = IBAS(IREPA+1) + NBAS(IREPA+1)
            IRPAX = IEOR(IREPA,ISYMAX(IX,1))
            IORBA = 0
            DO ISHELA = 1, KMAX
               ISCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + IX,0,1)
               DO ICOMPA = 1, KHKT(ISHELA)
                  IORBA = IORBA + 1
                  IA = IPTSYM(IORBA,IREPA)
                  KA = IPTSYM(IORBA,IRPAX)
                  IF (KA.GT.0) THEN
C    ====== LDA LOOP ======
                     FRC = 0.0D0
                     LDA_S_GRAD = 0.0D0
                     LDA_C_GRAD = 0.0D0
                     DO IB = ISTR, IEND
                        if (srdft_spindns) then 
                           LDA_S_GRAD = LDA_S_GRAD + GAO(IB)
     &                                     * DMAT_S(IB,IA) * GAO1(KA,IX)
                        endif
                        LDA_C_GRAD = LDA_C_GRAD +GAO(IB) * DMAT_C(IB,IA)
     &                                                   * GAO1(KA,IX)
                     
                     END DO
                     FRC = FRC + 2.0D0*d1E(1) * LDA_C_GRAD 
     &                         + 2.0D0*d1E(2) * LDA_S_GRAD
C   ====== GGA LOOP ======
                     IF (DOGGA) THEN
                        GAMMA_CC = 0.0D0
                        GAMMA_SS = 0.0D0
                        GAMMA_CS = 0.0D0
                        GX_CC = 0.0D0
                        GX_SS = 0.0D0
                        GY_CC = 0.0D0
                        GY_SS = 0.0D0
                        GZ_CC = 0.0D0
                        GZ_SS = 0.0D0
                        GA2_CC = 0.0D0
                        GA2_SS = 0.0D0
                        GX_CC = RHO_GRAD(1,1)*GAO1(KA,IX)
                        GY_CC = RHO_GRAD(2,1)*GAO1(KA,IX)
                        GZ_CC = RHO_GRAD(3,1)*GAO1(KA,IX)
                        GX_SS = RHO_GRAD(1,2)*GAO1(KA,IX)
                        GY_SS = RHO_GRAD(2,2)*GAO1(KA,IX)
                        GZ_SS = RHO_GRAD(3,2)*GAO1(KA,IX)
                        GA2_CC = RHO_GRAD(1,1)*GAO2(KA,KX) 
     &                         + RHO_GRAD(2,1)*GAO2(KA,KY)
     &                         + RHO_GRAD(3,1)*GAO2(KA,KZ)
                        GA2_SS = RHO_GRAD(1,2)*GAO2(KA,KX) 
     &                         + RHO_GRAD(2,2)*GAO2(KA,KY)
     &                         + RHO_GRAD(3,2)*GAO2(KA,KZ)
                        DO IB = ISTR, IEND
                           GAMMA_CC = GAMMA_CC + DMAT_C(IB,IA)
     &                              * (GAO1(IB,1)*GX_CC
     &                              + GAO1(IB,2)*GY_CC
     &                              + GAO1(IB,3)*GZ_CC
     &                              + GAO(IB)*GA2_CC)
                           if (srdft_spindns) then
                              GAMMA_SS = GAMMA_SS + DMAT_S(IB,IA)
     &                                 * (GAO1(KA,IX)*GX_SS
     &                                 + GAO1(KA,IX)*GY_SS
     &                                 + GAO1(KA,IX)*GZ_SS
     &                                 + GAO(IB)*GA2_SS)
                              GAMMA_CS = GAMMA_CS + DMAT_S(IB,IA)
     &                                 * (GAO1(KA,IX)*GX_CC
     &                                 + GAO1(KA,IX)*GY_CC
     &                                 + GAO1(KA,IX)*GZ_CC)
     &                                 + DMAT_C(IB,IA)*GAO(IB)
     &                                 * GA2_SS
     &                                 + DMAT_S(IB,IA)*GAO(IB)
     &                                 * GA2_CC + DMAT_C(IB,IA)
     &                                 * (GAO1(KA,IX)*GX_SS
     &                                 + GAO1(KA,IX)*GY_SS
     &                                 + GAO1(KA,IX)*GZ_SS)
                           endif
                        END DO
                        FRC = FRC + 4.0D0*d1E(3)*GAMMA_CC
     &                            + 4.0D0*d1E(4)*GAMMA_SS
     &                            + 2.0D0*d1E(5)*GAMMA_CS
                     END IF
C   ====== metaGGA LOOP ======
                     IF (DO_METAGGA) THEN
                     TAU_C = 0.0D0
                     TAU_S = 0.0D0
                        DO IB = ISTR, IEND
                          TAU_C = TAU_C + DMAT_C(IB,IA) 
     &                          * (GAO2(KA,KX) * GAO1(IB,1)
     &                          + GAO2(KA,KY) * GAO1(IB,2)
     &                          + GAO2(KA,KZ) * GAO1(IB,3))
                          TAU_S = TAU_S + DMAT_S(IB,IA)
     &                          * (GAO2(KA,KX) * GAO1(IB,1)
     &                          + GAO2(KA,KY) * GAO1(IB,2)
     &                          + GAO2(KA,KZ) * GAO1(IB,3))
                        END DO
                     FRC = FRC + d1E(6)*TAU_C
     &                         + d1E(7)*TAU_S
                     END IF
                     GRADFT(ISCOOR) = GRADFT(ISCOOR) - FRC
                  END IF
               END DO
            END DO
         END DO 
        END DO
      RETURN
      END
