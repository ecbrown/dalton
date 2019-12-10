

C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD_DRIVER(WORK, LWORK, IPRINT)
C*****************************************************************************
C
C     Jan. 2019: driver routine for srDFT contributions to molecular gradient
C
C*****************************************************************************
      implicit none

! priunit.h : LUPRI
! inftap.h : LUSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! dftcom.h : dft_spindns, IPRDFT
#include "priunit.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"

      integer, intent(in) :: iprint
      integer :: LWORK, ipnt, ipnt_st, ipnt_end
      real*8  :: WORK(LWORK), EDFTY
      integer :: NDAO, KFREE, LFREE, KDAO,KDCAO,KDVAO,KCMO,KEXCMAT,KDV

      CALL QENTER('SRDFT_MOLGRAD_DRIVER')
      KFREE = 1
      LFREE = LWORK

      IF (NASHT .GT. 0) THEN
         IF (DFT_SPINDNS) THEN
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

C     read DV (and DS, if DFT_SPINDNS)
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

      CALL SRDFT(NDAO,WORK(KEXCMAT),WORK(KDVAO),EDFTY,.FALSE.,
     &           .TRUE.,.FALSE.,.FALSE.,WORK(KFREE),LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,EXCMAT,DMAT,EDFTY,DOERG,
C    &           DO_MOLGRAD,DOATR,TRIPLET,WORK,LWORK,IPRINT_in)

      CALL MEMREL('SRDFT_MOLGRAD_DRIVER',WORK,1,1,KFREE,LFREE)
      CALL QEXIT('SRDFT_MOLGRAD_DRIVER')
      RETURN
      END SUBROUTINE


C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD(d1E, GAO, GAO1, GAO2, DMAT_C, DMAT_S)
C*****************************************************************************
C
C     
C
C*****************************************************************************
        implicit none

! dftcom.h -> do_metagga, dogga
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

      integer :: K1, K2, K3, IX, iscoor, irepa, ka, istr, iend, ia, ib,
     &           icompa, ishela, irpax, iorba


      real*8  :: frc, GD_S, GF_S, GD_C, GF_C, LDA_S_GRAD, LDA_C_GRAD,
     &           ga2 
      real*8, intent(in) :: d1E(9), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,6), DMAT_C(NBAST, NBAST),
     &                      DMAT_S(NBAST,NBAST)
      logical :: do_metagga, dogga 
        DO IX = 1, 3
         IF (IX.EQ.1) THEN
            K1 = 1
            K2 = 2
            K3 = 3
         ELSE IF (IX.EQ.2) THEN
            K1 = 2
            K2 = 4
            K3 = 5
         ELSE
            K1 = 3
            K2 = 5
            K3 = 6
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
                     
                        LDA_S_GRAD = LDA_S_GRAD +GAO(IB) * DMAT_C(IB,IA)
     &                                                   * GAO1(KA,IX)
                        LDA_C_GRAD = LDA_C_GRAD +GAO(IB) * DMAT_S(IB,IA)
     &                                                   * GAO1(KA,IX)
                     
                     END DO
                     FRC = FRC  + 2.0D0*d1E(1) * LDA_S_GRAD 
     &                          + 2.0D0*d1E(2) * LDA_C_GRAD
C   ====== GGA LOOP ======
                     IF (DOGGA) THEN
                        WRITE(LUPRI,*)'*********DOGGA*********'
                        FRC = 0.0D0
                        GA2 = 0.0D0
                        GD_C = 0.0D0
                        GD_S = 0.0D0
                        GF_C = 0.0D0
                        GF_S = 0.0D0
C                        GA2 = GAO2(KA,1)*GAO(IB)
C     &                      + GAO2(KA,2)*GAO(IB)
C     &                      + GAO2(KA,3)*GAO(IB)

                        DO IB = ISTR, IEND
                           GA2 = GAO2(KA,1)*GAO(IB)
     &                         + GAO2(KA,2)*GAO(IB)
     &                         + GAO2(KA,3)*GAO(IB)

                           GD_C = GD_C + DMAT_C(IB,IA)
     &                          * (GAO1(KA,1)**2 + GAO1(KA,2)**2
     &                          + GAO1(KA,3)**2) + DMAT_C(IB,IA) * GA2

                           GD_S = GD_S + DMAT_S(IB,IA)
     &                          * (GAO1(KA,1)**2 + GAO1(KA,2)**2
     &                          + GAO1(KA,3)**2) + DMAT_S(IB,IA) * GA2


                           GF_S = GF_S + DMAT_S(IB,IA)*GAO1(KA,IB)
     &                                                * GAO(IB)
                           GF_C = GF_C + DMAT_C(IB,IA)*GAO1(KA,IB)
     &                                                * GAO(IB)
  
                         
                        END DO
                        FRC = FRC + 2.0D0*d1E(3)*(GD_C * GF_C)
     &                            + 2.0D0*d1E(4)*(GD_S * GF_S)
     &                            + d1E(5)*(GD_C*GF_S 
     &                            + GD_S*GF_C)

C   ====== metaGGA LOOP ======
                     else if (do_metagga) then
                     Call QUIT("Not implemented yet")
                     end if
                     GRADFT(ISCOOR) = GRADFT(ISCOOR) - FRC
                  end if
               end do
           end do         
        end do
      end do 
      RETURN
      END
