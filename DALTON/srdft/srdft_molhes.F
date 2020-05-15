
!
! FILE: srdft/srdft_molhes.F
!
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
      integer :: NDAO, KFREE, LFREE, KDAO,KDCAO,KDVAO,KCMO,KVXCMAT,KDV
      integer :: KQTAO, KHESDFT, KCSTRA, KSCTRA, KLAST

! priunit.h : LUPRI
! inftap.h : LUSIFC,LBSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! dftcom.h : srdft_spindns, IPRDFT
! nuclei.h : NUCDER
#include "priunit.h"
!include "nuclei.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"
#include "nuclei.h"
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

!     Calculate QTAO_a = SAO^(-1) * SAO_a
!     (later in SRDFT_MOLHES: V1AO_a_X = QTAO_a * DTAO_X; X=C,S)

      CALL SRDFT_GET_QTAO(0,WORK(KCMO),WORK(KDAO),WORK(KQTAO),
     &   WORK,KFREE,LFREE,IPRDFT)

!
      CALL MEMREL('after SRDFT_GET_QTAO',WORK,1,KCMO,KFREE,LFREE)
      CALL MEMGET2('REAL','MOLHES_DFT',KHESDFT,MXCOOR*MXCOOR,
     &             WORK,KFREE,LFREE)
      CALL DZERO(WORK(KHESDFT),MXCOOR*MXCOOR)
!     note: when DO_MOLHES is true, then
!     no VXCMAT is calculated by SRDFT,
!     instead VXCMAT used to pass QTAO in to SRDFT_MOLHES
      CALL SRDFT(NDAO,WORK(KQTAO),WORK(KDAO),EDFT,WORK(KHESDFT),
     &   .FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,
     &   WORK(KFREE),LFREE,IPRDFT)
C     CALL SRDFT(ND_SIM,VXCMAT,DMAT,EDFT(1:3),HESMOL,
C    &           DOERG,DO_MOLGRAD,DO_MOLHES,DOATR,TRIPLET,
C    &           WORK,LWORK,IPRINT_in)

      CALL MEMREL('SRDFT_MOLHES_DRIVER',WORK,1,1,KFREE,LFREE)

CAMT  Add Grimme empirical dispersion correction
      IF (DODFTD) THEN
         call quit(
     &   'ERROR: DFT_D not fully implemented for srDFT Hessian yet')
!        NDERIV=2 !Note hessians NYI, this will just cause a quit
!        CALL DFT_D_DAL_IFC(EDISP,NDERIV,WORK(KLAST),LWORK)
      ENDIF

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
      END ! SRDFT_MOLHES_DRIVER

      SUBROUTINE SRDFT_MOLHES(HESMOL, d1E, d2E, GAO, GAO1, GAO2,
     &                        DMATGAOSR, DMAT_C, DMAT_S, QTAO)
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
     &           ISHELB, IB, IRPAX, JSCOOR, KBX, N2, N12X, IATOM
      INTEGER, PARAMETER :: N12(3,3)=reshape([1,2,3,2,4,5,3,5,6],[3,3])
      REAL*8 :: HESMOL(MXCOOR,MXCOOR)
      REAL*8 :: DMATGAOSR(NBAST,2), QTAO(NBAST,NBAST,3,NUCDEP),
     &          DMAT_C(NBAST,NBAST), DMAT_S(NBAST,NBAST)
      REAL*8 :: d1E(9), d2E(45),
     &          GAO(NBAST), GAO1(NBAST,3),GAO2(NBAST,6)
      REAL*8 :: DDOT ! blas library function

! automatic arrays:
      REAL*8 :: RHOCGRADVEC(3*NUCDEP,2), RHOSGRADVEC(3*NUCDEP,2),
     &          TMP(NBAST,3)

      REAL*8, PARAMETER :: THR = 1.0D-7
!      If (srdft_spindns) Then 
!      Else
!         IF (abs(d1E(1)).LT.THR.AND.abs(d2E(1)).LT.THR) RETURN
!      ENDIF
      RHOCGRADVEC(1:3*NUCDEP,1:2) = 0.0D0
      RHOSGRADVEC(1:3*NUCDEP,1:2) = 0.0D0

! calculate reortho contribution to RHO?GRADVEC
      DO IATOM = 1, NUCDEP
         CALL DGEMV('T',NBAST,3*NBAST,-2.0D0,
     &      QTAO(1,1,1,IATOM),NBAST,
     &      DMATGAOSR(1,1),1, 0.0D0,TMP,1) ! TMP(NBAST,3)
         DO N1 = 1, 3
            ISCOOR = IPTCNT(3*(IATOM - 1) + N1,0,1)
            RHOCGRADVEC(ISCOOR,2) = DDOT(NBAST,GAO,1,TMP(1,N1),1)
         END DO ! N1 = 1,3
      IF (srdft_spindns) THEN
         CALL DGEMV('T',NBAST,3*NBAST,-2.0D0,
     &      QTAO(1,1,1,IATOM),NBAST,
     &      DMATGAOSR(1,2),1, 0.0D0,TMP,1) ! TMP(NBAST,3)
         DO N1 = 1, 3
            ISCOOR = IPTCNT(3*(IATOM - 1) + N1,0,1)
            RHOSGRADVEC(ISCOOR,2) = DDOT(NBAST,GAO,1,TMP(1,N1),1)
         END DO ! N1 = 1,3
      END IF
      END DO ! IATOM = 1, NUCDEP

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
                   RHOCGRADVEC(ISCOOR,1) = RHOCGRADVEC(ISCOOR,1)
     &              - 2.0D0 * DMATGAOSR(IA,1) * GAO1(KAX,N1)
                   IF (srdft_spindns) THEN
                      RHOSGRADVEC(ISCOOR,1) = RHOSGRADVEC(ISCOOR,1)
     &                - 2.0D0 * DMATGAOSR(IA,2) * GAO1(KAX,N1)
                   END IF !srdft_spindns
                END IF !KAX

                DO N2 = 1,3 ! x,y,z of nucleus B
                  N12X=N12(N1,N2)
!                 Using that IREPB = IREPA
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

      ! MOLGRAD static srDFT contribution (reortho term later)
      DO JSCOOR = 1,3*NUCDEP
         GRADFT(JSCOOR) = GRADFT(JSCOOR)
     &    + d1E(1)*RHOCGRADVEC(JSCOOR,1) + d1E(2)*RHOSGRADVEC(JSCOOR,1)
      END DO
      ! add reortho contribution needed for MOLHES term, but not for MOLGRAD
      RHOCGRADVEC(:,1) = RHOCGRADVEC(:,1) + RHOCGRADVEC(:,2)
      IF (srdft_spindns)
     &RHOSGRADVEC(:,1) = RHOSGRADVEC(:,1) + RHOSGRADVEC(:,2)

      DO JSCOOR = 1,3*NUCDEP
         DO ISCOOR = 1,3*NUCDEP
            HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &      + d2E(1) * RHOCGRADVEC(ISCOOR,2) * RHOCGRADVEC(JSCOOR,2)
            IF (srdft_spindns) THEN
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOCGRADVEC(ISCOOR,2) * RHOSGRADVEC(JSCOOR,2)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(2) * RHOSGRADVEC(JSCOOR,2) * RHOCGRADVEC(ISCOOR,2)
              HESMOL(ISCOOR,JSCOOR) = HESMOL(ISCOOR,JSCOOR)
     &        + d2E(3) * RHOSGRADVEC(ISCOOR,2) * RHOSGRADVEC(JSCOOR,2)
            END IF !srdft_spindns
         END DO !ISCOOR
      END DO !JSCOOR
      END SUBROUTINE ! SRDFT_MOLHES

      SUBROUTINE SRDFT_GET_QTAO(IATOM,CMO,DTAO,QTAO,
     &   WORK,KFREE,LFREE,IPRINT)
!
! intent(out) :
!   QTAO(:,:,q,a) = Sao^(-1) * Tao_{a,q}
!   where Tao is the connection matrix
!
! intent(in) :
!   IATOM, CMO, DTAO, IPRINT
!
! intent(inout) :
!   WORK, KFREE, LFREE

      implicit none

! inforb.h : NBAST,NSYM,N2BASX, ...
! nuclei.h : NUCDEP
! abainf.h : NODIFC
! oneadr.h : LABUFI
! inftap.h : LUDA1
!
#include "mxcent.h"
#include "priunit.h"
#include "inforb.h"
#include "nuclei.h"
#include "abainf.h"
#include "oneadr.h"
#include "inftap.h"

      integer :: IATOM, KFREE, LFREE, IPRINT
      real*8  :: CMO(*), DTAO(NBAST,NBAST), QTAO(N2BASX,3,NUCDEP)
      real*8  :: WORK(*)

      integer :: KFRSAV, ISYM, JSTRT, JSTOP
      integer :: KTDAO, KTDAOx, KTDAOy, KTDAOz, KSAOINV
      integer :: NBASI, NORBI, JATOM, KATOM, I, KI
      logical :: OLDDX
      real*8  :: FAC
      character :: KEY*4

      IF (NODIFC) THEN ! symmetric connection
         KEY = 'OMAT'
         FAC = 1.0D0
         LUDA1 = -1
         IF(IATOM.EQ.0) CALL GPOPEN(LUDA1,'ABACUS.DA1','OLD',
     &                              'DIRECT',' ',LABUFI,OLDDX)
      ELSE ! natural connection
         KEY = 'DMAT'
         FAC = 2.0D0
      END IF

      IF (IATOM.NE.0) THEN ! geometric derivatives of one atom
         JSTRT = IATOM
         JSTOP = IATOM
      ELSE ! geometric derivatives of all atoms
         JSTRT = 1
         JSTOP = NUCIND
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

      CALL MEMGET2('REAL','TDAO',KTDAO,3*N2BASX,WORK,KFREE,LFREE)
      KTDAOx = KTDAO; KTDAOy = KTDAO + N2BASX; KTDAOz = KTDAOy + N2BASX

      KATOM = 0 ! atom index for QTAO
      DO JATOM = JSTRT, JSTOP
         KATOM = KATOM + 1
         CALL DZERO(WORK(KTDAO),3*N2BASX)
         CALL ONEDRL(KEY,WORK(KTDAOx),WORK(KTDAOy),WORK(KTDAOz),JATOM,
     &               .TRUE.,.TRUE.,.TRUE.,WORK(KFREE),LFREE,0,0)
         CALL DGEMM('N','N',NBAST,NBAST,3*NBAST,1.0D0,
     &              WORK(KSAOINV),NBAST,
     &              WORK(KTDAO),NBAST,0.0D0,
     &              WORK(KFREE),NBAST) ! Sao^(-1) * (Sao_a,x Sao_a,y Sao_a,z)
         DO I = 1, 3
            KI = KFREE + (I-1)*N2BASX
            IF (IPRINT.GT.20) THEN
               CALL HEADER('Derivative connection matrix, QTAO',-1)
               WRITE (LUPRI,'(2X,A,2I5)') ' atom and coor:',JATOM,I
               CALL OUTPUT(QTAO(1,I,KATOM),1,NBAST,1,NBAST,
     &                     NBAST,NBAST,-1,LUPRI)
            END IF
         END DO
      END DO

      IF (NODIFC .AND. IATOM.EQ.0) CALL GPCLOSE(LUDA1,'KEEP')

      CALL MEMREL('SRDFT_GET_QTAO',WORK,1,KFRSAV,KFREE,LFREE)

      END SUBROUTINE ! SRDFT_GET_QTAO

      SUBROUTINE SRDFT_GD_DRIVER(IATOM,FCD,FDFTD,WORK,LWORK,IPRINT)
!
! PURPO ! intent(in)
!     IATOM  : which atom to calculate GD contributions for
!     LWORK  : available scratch space in WORK
!     IPRINT : print level
!
! intent(inout)
!     FCD()   : in - H1D, out - H1D + VxcD
!
! intent(out)
!     FDFTD() : (zero on in)
!
! intent(scratch) :
!     WORK(LWORK)

      implicit none

! inforb.h : NBAST
#include "inforb.h"

      integer :: IATOM, LWORK, IPRINT
      real*8  :: FCD(NBAST,NBAST,3), FDFTD(NBAST,NBAST,*), WORK(LWORK)

      integer :: KFREE, LFREE

      KFREE = 1
      LFREE = LWORK


      END SUBROUTINE ! SRDFT_GD
! ... end of file srdft_molhes.F
