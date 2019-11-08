

C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD_DRIVER(WORK, LWORK, IPRINT)
C*****************************************************************************
C
C     Jan. 2019: driver routine for srDFT contributions to molecular gradient
C
C*****************************************************************************
      implicit none
! dftinf.h -> ipnt_st, ipnt_end
#include "dftinf.h"
      integer, intent(in) :: iprint
      integer :: LWORK
      real*8 :: WORK(LWORK)

      CALL QUIT('SRDFT_MOLGRAD not implemented yet')

      RETURN
      END


C*****************************************************************************
      SUBROUTINE SRDFT_MOLGRAD(rho, gamma_xy, laplace, tau, d1E, GAO,
     &                         GAO1, GAO2, DMAT_C, DMAT_S)
C*****************************************************************************
C
C     
C
C*****************************************************************************
      implicit none
! dftcom.h -> do_metagga, dogga
#include "dftcom.h"
      real*8, intent(in) :: rho(4), gamma_xy(6), laplace, tau(4),
     &                      d1E(9), GAO(NBAST), GAO1(NBAST,3),
     &                      GAO2(NBAST,6), DMAT_C(NBAST, NBAST),
     &                      DMAT_S(NBAST,NBAST)
      logical :: do_metagga, dogga
      integer :: isym, IX, K1, K2, K3, IREPRA, ISTR, IEND, IRPAX,
     &           ISHELA, ICOMPA, IORBA, IA, KA
      real*8 :: frc, GD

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
                     GD = 0.0D0
                     do ib = istr, iend
                        GD = GD + GAO(IB)*DMAT_C(IB,IA)
                     end do
                     frc = 2.0D0*d1E(1)*GD*GAO1(KA,IX)  

                     if (dogga) then
                        !GAX = RHX*GAO1(KA,IX)
                        !GAY = RHY*GAO1(KA,IX)
                        !GAZ = RHZ*GAO1(KA,IX)
                        GD = 0.0D0
                        GF = 0.0D0
                        GA2 = GAO2(KA,K1) + GAO2(KA,K2)
     &                                    + GAO2(KA,K3)

                        do IB = ISTR, IEND
                                GD = GD + DMAT_C(IB,IA) * GAO1(IA,IX)
     &                                                  * GAO1(IB,IX)

                                GF = GF + DMAT_C(IB,IA) * GA2 * GAO(IB)
                         
                        end do
                        FRC = FRC - 2*(GD + GF) 
                     else if (do_metagga) then
                     end if
                     GRADFT(ISCOOR) = GRADFT(ISCOOR) - FRC 
                  end if
               end do
           end do         
        end do
                
     
      RETURN
      END
