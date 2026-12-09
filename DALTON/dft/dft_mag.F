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
C

c /* Deck dftlnd */
      SUBROUTINE DFTBRHS(FD,WORK,LWORK,IPRINT)
C
C     T. Helgaker Jan 2004
C
#include "implicit.h"
#include "priunit.h"
      PARAMETER (D1 = 1.0D0, DP5 = 0.5D0)
#include "inforb.h"
#include "dftbrhs.h"
      DIMENSION FD(N2BASX,3), WORK(LWORK)
#include "mxcent.h"
#include "nuclei.h"
#include "dftacb.h"
      EXTERNAL DFTBRHS1,DFTMGMAGRHS
      LOGICAL DFT_NEED_META
      EXTERNAL DFT_NEED_META
      LOGICAL DFT_ISGGA
      EXTERNAL DFT_ISGGA

      IF (NASHT .GT. 0) THEN
         CALL QUIT('ERROR: open-shell DFT '//
     &      'not implemented for external magnetic field property')
      END IF
C
C      DOVB = DFT_ISGGA() .AND. .NOT.DFTPOT
C
      CALL DFT_REQUIRE_MAGNETIC()
      DOVB = DFT_ISGGA()

      KDMAT = 1
      KFMAT = KDMAT +   N2BASX
      KLAST = KFMAT + 3*N2BASX
      LWRK  = LWORK - KLAST + 1
      IF(KLAST.GT.LWORK) CALL QUIT('NOMEM IN DFTBRHS')
      CALL DFTDNS(WORK(KDMAT),WORK(KLAST),LWRK,0)
      CALL DZERO(WORK(KFMAT),3*N2BASX)
      IF(DOVB) THEN
         NGEODRV = 1
      ELSE
         NGEODRV = 0
      END IF
      IF (LDFTVXC) NGEODRV = 2
      CALL KICK_SLAVES_BRHS(NGEODRV,DOVB,NBAST,WORK(KDMAT),IPRINT)
      IF (DFT_NEED_META()) THEN
         CALL DFT_REQUIRE_MAGNETIC()
         CALL DFTINTMGMAG(WORK(KDMAT),WORK(KLAST),LWRK,
     &        DFTMGMAGRHS,WORK(KDMAT),ELE)
      ELSE
         CALL DFTINT(WORK(KDMAT),1,NGEODRV,.TRUE.,WORK(KLAST),LWRK,
     &               DFTBRHS1,WORK(KFMAT),ELE)
      END IF
      CALL DFT_BRHS_COLLECT(WORK(KFMAT),N2BASX,WORK(KLAST),LWRK)
      DO K = 1, 3
         DO I = 1, NBAST
         DO J = 1, I - 1
            IJADR = KFMAT + N2BASX*(K-1) + NBAST*(J-1) + I - 1
            JIADR = KFMAT + N2BASX*(K-1) + NBAST*(I-1) + J - 1
            AVERAG = DP5*(WORK(IJADR) - WORK(JIADR))
            WORK(IJADR) =   AVERAG
            WORK(JIADR) = - AVERAG
         END DO
         END DO
      END DO
      CALL DAXPY(3*N2BASX,D1,WORK(KFMAT),1,FD,1)
C
      IF (IPRINT.GT.10) THEN
         CALL HEADER('DMAT in DFTBRHS ',-1)
         CALL OUTPUT(WORK(KDMAT),1,NBAST,1,NBAST,NBAST,NBAST,1,LUPRI)
         CALL HEADER('x component of FMAT in DFTBRHS ',-1)
         CALL OUTPUT(WORK(KFMAT          ),1,NBAST,1,NBAST,NBAST,NBAST,
     &               1,LUPRI)
         CALL HEADER('y component of FMAT in DFTBRHS ',-1)
         CALL OUTPUT(WORK(KFMAT +  N2BASX),1,NBAST,1,NBAST,NBAST,NBAST,
     &               1,LUPRI)
         CALL HEADER('z component of FMAT in DFTBRHS ',-1)
         CALL OUTPUT(WORK(KFMAT +2*N2BASX),1,NBAST,1,NBAST,NBAST,NBAST,
     &               1,LUPRI)
      END IF
      RETURN
      END
C
      SUBROUTINE DFTBRHS1(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,RHOA,GRADA,
     &                    DST,VFA,XCPOT,COORD,WGHT,FMAT)
#include "implicit.h"
#include "inforb.h"
#include "mxcent.h"
#include "nuclei.h"
      DIMENSION GAO(NBLEN,NBAST,*), COORD(3,NBLEN),WGHT(NBLEN),
     &          RHOA(NBLEN), GRADA(3,NBLEN),
     &          NBLCNT(8),NBLOCKS(2,LDAIB,8),
     &          FMAT(NBAST,NBAST,3), DST(NATOMS), VFA(NBLEN),
     &          XCPOT(NBLEN)
#include "dftinf.h"
C
      CALL DFTBRHS2(NBLEN,NBLCNT,NBLOCKS,LDAIB,
     &              GAO(1,1,1),GAO(1,1,2),GAO(1,1,NSOB),GAO(1,1,NSOB1),
     &              RHOA,GRADA,COORD,WGHT,FMAT)
C
      END
      SUBROUTINE DFTBRHS2(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,GAO1,GAB1,GAB2,
     &                    RHOA,GRADA,COORD,WGHT,FMAT)
C
C     T. Helgaker sep 99/ oct 00 / feb 01 / jan 04
C
C     Exchange-correlation contribution to Kohn-Sham matrix
C     differentiated with respect to magnetic field
C
#include "implicit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
C
      PARAMETER (D0 = 0.0D0, D1 = 1.0D0, D2 = 2.0D0)
C
#include "dftbrhs.h"
#include "inforb.h"
#include "nuclei.h"
#include "energy.h"
#include "orgcom.h"
#include "symmet.h"
C
      DIMENSION COORD(3,NBLEN),WGHT(NBLEN),
     &          RHOA(NBLEN), GRADA(3,NBLEN),
     &          NBLCNT(8),NBLOCKS(2,LDAIB,8),
     &          FMAT(NBAST,NBAST,3)
      DIMENSION BGRAD(NBLEN), BVX(2,NBLEN)
      DIMENSION GAO(NBLEN,NBAST), GAO1(NBLEN,NBAST,3),
     &          GAB1(NBLEN,NBAST,3), GAB2(NBLEN,NBAST,3,3)
      DIMENSION VXC(NBLEN), VXB(NBLEN), GRAVB(3), ISTA(9)
      INTEGER, ALLOCATABLE :: LST(:)
      REAL*8,  ALLOCATABLE :: A(:,:), B(:,:), R(:,:)
      LOGICAL DFT_ISGGA
      EXTERNAL DFT_ISGGA
C     DOVB is local in dftbrhs.h, so initialize it in this callback.
      DOVB = DFT_ISGGA()
C
      DO I = 1, NBLEN
         BGRAD(I) = 0D0
         IF (DOVB) BGRAD(I) = SQRT(GRADA(1,I)**2
     &                     + GRADA(2,I)**2 + GRADA(3,I)**2)
      END DO
      CALL DFTPTF0_BLOCK(NBLEN,RHOA,BGRAD,WGHT,BVX)
      IF (.NOT.DOVB) THEN
         DO I = 1, NBLEN
            VXC(I) = D2*BVX(1,I)
         END DO
      ELSE
         DO I = 1, NBLEN
            GRDNRM = SQRT(GRADA(1,I)**2 + GRADA(2,I)**2 + GRADA(3,I)**2)
            VXC(I) = D2*BVX(1,I)
            VXB(I) = D2*BVX(2,I)/GRDNRM
         END DO
      END IF
C
C     Dec 2026: the sums over grid points are done with DGEMM,
C        FMAT(I,J,K) += sum_n,t A(n,t,I) B(n,t,J),
C     with A(:,1,I) = GAO(:,I) (LDA), and for GGA in addition
C     A(:,2,I) = GAB1(:,I,KZ), A(:,3,I) = GAB1(:,I,KY);
C     B(:,1,J) = FYZ, B(:,2,J) = FY, B(:,3,J) = -FZ (see below).
C     (Before: rank-one update of FMAT for every grid point.)
C
      IF (DOVB) THEN
         NT = 3
      ELSE
         NT = 1
      END IF
C     ... active AOs, ordered by symmetry: LST(ISTA(ISYM)+1:ISTA(ISYM+1))
      ALLOCATE(LST(NBAST))
      NACT = 0
      NBMAX = 0
      DO ISYM = 1, NSYM
         ISTA(ISYM) = NACT
         DO IBLB = 1, NBLCNT(ISYM)
            DO IB = NBLOCKS(1,IBLB,ISYM), NBLOCKS(2,IBLB,ISYM)
               NACT = NACT + 1
               LST(NACT) = IB
            END DO
         END DO
         NBMAX = MAX(NBMAX,NACT-ISTA(ISYM))
      END DO
      ISTA(NSYM+1) = NACT
      IF (NBMAX .EQ. 0) THEN
         DEALLOCATE(LST)
         RETURN
      END IF
      LDA = NT*NBLEN
      ALLOCATE(A(LDA,NBMAX),B(LDA,NBMAX),R(NBMAX,NBMAX))
      DO K = 1, 3
         IF (K.EQ.1) THEN
            KY = 2
            KZ = 3
         ELSE IF (K.EQ.2) THEN
            KY = 3
            KZ = 1
         ELSE
            KY = 1
            KZ = 2
         END IF
         DO JSYM = 1, NSYM
            ISYM = MULD2H(JSYM,ISYMAX(K,2) + 1)
            NJ = ISTA(JSYM+1) - ISTA(JSYM)
            NI = ISTA(ISYM+1) - ISTA(ISYM)
            IF (NI.EQ.0 .OR. NJ.EQ.0) CYCLE
            DO J = 1, NJ
               JB = LST(ISTA(JSYM)+J)
               IF (.NOT.DOVB) THEN
                  DO N = 1, NBLEN
                     G10Z = VXC(N)*(COORD(KY,N) - ORIGIN(KY))
                     G10Y = VXC(N)*(COORD(KZ,N) - ORIGIN(KZ))
                     B(N,J) = G10Y*GAB1(N,JB,KY) - G10Z*GAB1(N,JB,KZ)
                  END DO
               ELSE
                  DO N = 1, NBLEN
                     GRAVB(1) = VXB(N)*GRADA(1,N)
                     GRAVB(2) = VXB(N)*GRADA(2,N)
                     GRAVB(3) = VXB(N)*GRADA(3,N)
                     PY = COORD(KY,N) - ORIGIN(KY)
                     PZ = COORD(KZ,N) - ORIGIN(KZ)
                     G10Z = VXC(N)*PY + GRAVB(KY)
                     G10Y = VXC(N)*PZ + GRAVB(KZ)
                     FYZ = G10Y*GAB1(N,JB,  KY) - G10Z*GAB1(N,JB,  KZ)
     &                + PZ*GRAVB(1)*GAB2(N,JB,1,KY)
     &                - PY*GRAVB(1)*GAB2(N,JB,1,KZ)
     &                + PZ*GRAVB(2)*GAB2(N,JB,2,KY)
     &                - PY*GRAVB(2)*GAB2(N,JB,2,KZ)
     &                + PZ*GRAVB(3)*GAB2(N,JB,3,KY)
     &                - PY*GRAVB(3)*GAB2(N,JB,3,KZ)
                     GD = GRAVB(1)*GAO1(N,JB,1) + GRAVB(2)*GAO1(N,JB,2)
     &                                          + GRAVB(3)*GAO1(N,JB,3)
                     B(N,J)         = FYZ
                     B(NBLEN+N,J)   = PY*GD
                     B(2*NBLEN+N,J) = -PZ*GD
                  END DO
               END IF
            END DO
            DO I = 1, NI
               IB = LST(ISTA(ISYM)+I)
               DO N = 1, NBLEN
                  A(N,I) = GAO(N,IB)
               END DO
               IF (DOVB) THEN
                  DO N = 1, NBLEN
                     A(NBLEN+N,I)   = GAB1(N,IB,KZ)
                     A(2*NBLEN+N,I) = GAB1(N,IB,KY)
                  END DO
               END IF
            END DO
            CALL DGEMM('T','N',NI,NJ,LDA,D1,A,LDA,B,LDA,D0,R,NBMAX)
            DO J = 1, NJ
               JB = LST(ISTA(JSYM)+J)
               DO I = 1, NI
                  IB = LST(ISTA(ISYM)+I)
                  FMAT(IB,JB,K) = FMAT(IB,JB,K) + R(I,J)
               END DO
            END DO
         END DO
      END DO
      DEALLOCATE(LST,A,B,R)
C
      RETURN
      END
      SUBROUTINE DFTMAG(EXCMAT,COORX,COORY,COORZ,GAO,GAO1,GAB1,
     &                  GAB2,VXC,VXB,RH,DOGGA,FROMVX)
C
C     T. Helgaker sep 99/ oct 00 / feb 01
C
C     Exchange-correlation contribution to Kohn-Sham matrix
C     differentiated with respect to magnetic field
C
#include "implicit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
C
      PARAMETER (D2 = 2.0D0)
C
#include "inforb.h"
#include "nuclei.h"
#include "energy.h"
#include "orgcom.h"
#include "symmet.h"
C
      LOGICAL FROMVX, DOGGA
      DIMENSION GAO(NBAST), GAO1(NBAST,3),
     &          GAB1(NBAST,3), GAB2(NBAST,3,3),
     &          EXCMAT(NBAST,NBAST,3), RH(3)
C
      POX = COORX - ORIGIN(1)
      POY = COORY - ORIGIN(2)
      POZ = COORZ - ORIGIN(3)
C
      DO K = 1, 3
         KSYM = ISYMAX(K,2) + 1
         IF (K.EQ.1) THEN
            KY = 2
            KZ = 3
            PY = POY
            PZ = POZ
            RY = RH(2)
            RZ = RH(3)
         ELSE IF (K.EQ.2) THEN
            KY = 3
            KZ = 1
            PY = POZ
            PZ = POX
            RY = RH(3)
            RZ = RH(1)
         ELSE
            KY = 1
            KZ = 2
            PY = POX
            PZ = POY
            RY = RH(1)
            RZ = RH(2)
         END IF
         IF (.NOT.(DOGGA .AND. .NOT.FROMVX)) THEN
            G10Z = D2*VXC*PY
            G10Y = D2*VXC*PZ
            DO JSYM = 1, NSYM
               ISYM = MULD2H(JSYM,KSYM)
               JSTR = IBAS(JSYM) + 1
               JEND = IBAS(JSYM) + NBAS(JSYM)
               ISTR = IBAS(ISYM) + 1
               IEND = IBAS(ISYM) + NBAS(ISYM)
               DO J = JSTR, JEND
                  FYZ = G10Y*GAB1(J,KY) - G10Z*GAB1(J,KZ)
                  DO I = ISTR, IEND
                     EXCMAT(I,J,K) = EXCMAT(I,J,K) + FYZ*GAO(I)
                  END DO
               END DO
            END DO
         ELSE
            G10Z = D2*VXC*PY + VXB*RY
            G10Y = D2*VXC*PZ + VXB*RZ
            G21Z = VXB*PY*RH(1)
            G21Y = VXB*PZ*RH(1)
            G22Z = VXB*PY*RH(2)
            G22Y = VXB*PZ*RH(2)
            G23Z = VXB*PY*RH(3)
            G23Y = VXB*PZ*RH(3)
            IF (NSYM.EQ.1) THEN
               DO J = 1, NBAST
                  FYZ = G10Y*GAB1(J,  KY) - G10Z*GAB1(J,  KZ)
     &                + G21Y*GAB2(J,1,KY) - G21Z*GAB2(J,1,KZ)
     &                + G22Y*GAB2(J,2,KY) - G22Z*GAB2(J,2,KZ)
     &                + G23Y*GAB2(J,3,KY) - G23Z*GAB2(J,3,KZ)
                  GD = VXB*(RH(1)*GAO1(J,1)+RH(2)*GAO1(J,2)
     $                 +RH(3)*GAO1(J,3))
                  FY = PY*GD
                  FZ = PZ*GD
                  DO I = 1, NBAST
                     EXCMAT(I,J,K) = EXCMAT(I,J,K) + FYZ*GAO(I)
     &                             + FY*GAB1(I,KZ) - FZ*GAB1(I,KY)
                  END DO
               END DO
            ELSE
               DO JSYM = 1, NSYM
                  ISYM = MULD2H(JSYM,KSYM)
                  JSTR = IBAS(JSYM) + 1
                  JEND = IBAS(JSYM) + NBAS(JSYM)
                  ISTR = IBAS(ISYM) + 1
                  IEND = IBAS(ISYM) + NBAS(ISYM)
                  DO J = JSTR, JEND
                     FYZ = G10Y*GAB1(J,  KY) - G10Z*GAB1(J,  KZ)
     &                   + G21Y*GAB2(J,1,KY) - G21Z*GAB2(J,1,KZ)
     &                   + G22Y*GAB2(J,2,KY) - G22Z*GAB2(J,2,KZ)
     &                   + G23Y*GAB2(J,3,KY) - G23Z*GAB2(J,3,KZ)
                     GD = VXB*(RH(1)*GAO1(J,1) + RH(2)*GAO1(J,2)
     &                                       + RH(3)*GAO1(J,3))
                     FY = PY*GD
                     FZ = PZ*GD
                     DO I = ISTR, IEND
                        EXCMAT(I,J,K) = EXCMAT(I,J,K) + FYZ*GAO(I)
     &                                + FY*GAB1(I,KZ) - FZ*GAB1(I,KY)
                     END DO
                  END DO
               END DO
            END IF
         END IF
      END DO
      RETURN
      END
C
C /* Deck dftbhes */
      SUBROUTINE DFTBHES(SUSCP,WORK,LWORK,IPRINT)

C     This subroutine calculates the static DFT contributions
C     to the magnetizability (second derivative of the energy
C     with respect to the magnetic field).
C
C     D.J. Wilson, T. Helgaker  May 2004
C
#include "implicit.h"
      DIMENSION SUSCP(3,3)
#include "inforb.h"
      DIMENSION WORK(LWORK)
      PARAMETER (D0 = 0.0D0, D1 = 1.0D0, D2 = 2.0D0)
      EXTERNAL DFTBHES1,DFTMGMAGHES
      LOGICAL DFT_NEED_META
      EXTERNAL DFT_NEED_META

      IF (NASHT .GT. 0) THEN
         CALL QUIT('ERROR: open-shell DFT '//
     &      'not implemented for external magnetic field property')
      END IF
C
      IF (IPRINT.GE.5) CALL TITLER('Output from DFTBHES','*',103)
C
      KDMAT  = 1
      KSUSDF = KDMAT  +  N2BASX
      KLAST  = KSUSDF +  9
      LWRK   = LWORK  -  KLAST + 1
      IF (KLAST .GT. LWORK) CALL STOPIT('DFTBHES',' ',KLAST,LWORK)
      CALL DFTDNS(WORK(KDMAT),WORK(KLAST),LWRK,0)
      CALL DZERO(WORK(KSUSDF),9)
      CALL KICK_SLAVES_SUSCEP(N2BASX,WORK(KDMAT),IPRINT)
      CALL DFT_REQUIRE_MAGNETIC()
      IF (DFT_NEED_META()) THEN
         CALL DFTINTMGMAG(WORK(KDMAT),WORK(KLAST),LWRK,
     &        DFTMGMAGHES,WORK(KDMAT),ELE)
      ELSE
         CALL DFTINT(WORK(KDMAT),1,0,.TRUE.,WORK(KLAST),LWRK,
     &               DFTBHES1,WORK(KDMAT),ELE)
      END IF
      CALL DFT_SUSCEP_COLLECT(WORK(KSUSDF),WORK(KLAST),LWRK)
C
C add dft contribution to the result (SUSCP=SUSDFT probably) and print
C
      DO I = 1, 3
      DO J = 1, 3
         SUSCP(J,I) = WORK(KSUSDF + (I-1)*3 + J - 1)
      END DO
      END DO
      IF (IPRINT.GT.10) THEN
         CALL HEADER('SUSDFT contribution to magnetizability (au)',-1)
         CALL DSCAL(9,-D1,WORK(KSUSDF),1)
         CALL POLPRI(WORK(KSUSDF),'   ',-2)
         CALL DSCAL(9,-D1,WORK(KSUSDF),1)
      END IF
      RETURN
      END
C
C /* Deck dftbhes1 */
      SUBROUTINE DFTBHES1(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,RHOA,GRADA,
     &                    DST,VFA,XCPOT,COORD,WGHT,BDATA)
C
C     D.J.Wilson May 04
C
#include "implicit.h"
#include "inforb.h"
#include "mxcent.h"
#include "nuclei.h"
      DIMENSION GAO(NBLEN,NBAST,*), COORD(3,NBLEN), WGHT(NBLEN),
     &          RHOA(NBLEN), GRADA(3,NBLEN),
     &          NBLCNT(8), NBLOCKS(2,LDAIB,8),
     &          BDATA(9 + N2BASX), DST(NATOMS), VFA(NBLEN),
     &          XCPOT(NBLEN)
      KDMAT  = 1
      KSUSDF = KDMAT  + N2BASX
      KLAST  = KSUSDF + 9
      CALL DFTBHES2(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO(1,1,1),GAO(1,1,2),
     &              RHOA,GRADA,COORD,WGHT,BDATA(KDMAT),BDATA(KSUSDF))
      RETURN
      END
C
C /* Deck dftbhes2 */
      SUBROUTINE DFTBHES2(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,GAO1,
     &                    RHOA,GRADA,COORD,WGHT,DMAT,SUSDFT)
C
#include "implicit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
      PARAMETER (D0 = 0.0D0, DP25 = 0.25D0, DP5 = 0.5D0, D2 = 2.0D0)
#include "inforb.h"
#include "orgcom.h"
#include "symmet.h"
#include "shells.h"
C
      DIMENSION NBLOCKS(2,LDAIB,8), COORD(3,NBLEN), NBLCNT(8),
     &          WGHT(NBLEN), RHOA(NBLEN), GRADA(3,NBLEN),
     &          DMAT(NBAST,NBAST), GAO(NBLEN,NBAST),
     &          GAO1(NBLEN,NBAST,3)
      DIMENSION PHASE(3), RXRHO(3), SUSDFT(3,3)
      DIMENSION BDENS(5,NBLEN), BVX(9,NBLEN)
      DIMENSION VXC(NBLEN), VXB(NBLEN), VX(9), DENS(5)
C
      LOGICAL ACTIVE(NBAST)
      LOGICAL DFT_ISGGA, DOGGA
      EXTERNAL DFT_ISGGA
      DOGGA = DFT_ISGGA()
C
      DO I = 1, NBAST
         ACTIVE(I) = .FALSE.
      END DO
      DO ISYM = 1, NSYM
         DO IBLA = 1, NBLCNT(ISYM)
         DO I = NBLOCKS(1,IBLA,ISYM), NBLOCKS(2,IBLA,ISYM)
            ACTIVE(I) = .TRUE.
         END DO
         END DO
      END DO
C
      CALL DZERO(DENS,5)
      CALL DZERO(VX,9)
      CALL DZERO(BDENS,5*NBLEN)
      DO I = 1, NBLEN
         BDENS(1,I) = DP5*RHOA(I)
         BDENS(2,I) = DP5*RHOA(I)
         IF (DOGGA) THEN
            GRDNRM = SQRT(GRADA(1,I)**2+GRADA(2,I)**2+GRADA(3,I)**2)
            BDENS(3,I) = DP5*GRDNRM
            BDENS(4,I) = DP5*GRDNRM
            BDENS(5,I) = BDENS(3,I)*BDENS(4,I)
         END IF
      END DO
      CALL DFTPOT1_BLOCK(NBLEN,BDENS,WGHT,.FALSE.,BVX)
      IF (DOGGA) THEN
         DO I = 1, NBLEN
            GRDNRM = SQRT(GRADA(1,I)**2+GRADA(2,I)**2+GRADA(3,I)**2)
            DENS(1) = DP5*RHOA(I)
            DENS(2) = DP5*RHOA(I)
            DENS(3) = DP5*GRDNRM
            DENS(4) = DP5*GRDNRM
            DENS(5) = DENS(3)*DENS(4)
            CALL DCOPY(9,BVX(1,I),1,VX,1)
            VXC(I)  = DP25*VX(1)
            VXB(I)  = DP5*(VX(2)/GRDNRM + VX(9))
         END DO
      ELSE
         DO I = 1, NBLEN
            DENS(1) = DP5*RHOA(I)
            DENS(2) = DP5*RHOA(I)
            CALL DCOPY(9,BVX(1,I),1,VX,1)
            VXC(I) = DP25*VX(1)
         END DO
      END IF
C
      DO ISYM = 1, NSYM
         IORBA = 0
         DO ISHELA = 1, KMAX
            CORAX  = CENT(ISHELA,1,1)
            CORAY  = CENT(ISHELA,2,1)
            CORAZ  = CENT(ISHELA,3,1)
            DO ICOMPA = 1, KHKT(ISHELA)
               IORBA = IORBA + 1
               IA = IPTSYM(IORBA,ISYM-1)
               IF (IA.GT.0 .AND. ACTIVE(IA)) THEN
                  IORBB = 0
                  DO ISHELB = 1, KMAX
                     CORBX  = CENT(ISHELB,1,1)
                     CORBY  = CENT(ISHELB,2,1)
                     CORBZ  = CENT(ISHELB,3,1)
                     ABX = CORAX - CORBX
                     ABY = CORAY - CORBY
                     ABZ = CORAZ - CORBZ
                     DO ICOMPB = 1, KHKT(ISHELB)
                        IORBB = IORBB + 1
                        IB = IPTSYM(IORBB,ISYM-1)
                        IF (IB.GT.0 .AND. ACTIVE(IB)) THEN
                           DBA = DMAT(IB,IA)
                           DO I = 1, NBLEN
                              DG   = DBA*GAO(I,IA)
                              DGVC = VXC(I)*DG*GAO(I,IB)
                              RX = COORD(1,I) - ORIGIN(1)
                              RY = COORD(2,I) - ORIGIN(2)
                              RZ = COORD(3,I) - ORIGIN(3)
                              PHASE(1) = ABY*RZ - ABZ*RY
                              PHASE(2) = ABZ*RX - ABX*RZ
                              PHASE(3) = ABX*RY - ABY*RX
                              IF (DOGGA) THEN
                                 DGVB = VXB(I)*DG*GAO(I,IB)
                                 VGA  = VXB(I)*DG*
     &                                        (GRADA(1,I)*GAO1(I,IB,1)
     &                                       + GRADA(2,I)*GAO1(I,IB,2)
     &                                       + GRADA(3,I)*GAO1(I,IB,3))
                                 RXRHO(1) = ABY*GRADA(3,I)
     &                                                  - ABZ*GRADA(2,I)
                                 RXRHO(2) = ABZ*GRADA(1,I)
     &                                                  - ABX*GRADA(3,I)
                                 RXRHO(3) = ABX*GRADA(2,I)
     &                                                  - ABY*GRADA(1,I)
                              END IF
                              DO M = 1, 3
                              DO N = 1, 3
                                 SUSDFT(M,N) = SUSDFT(M,N)
     &                                       - PHASE(M)*PHASE(N)*DGVC
                                 IF (DOGGA) THEN
                                    SUSDFT(M,N) = SUSDFT(M,N)
     &                                   - RXRHO(M)*PHASE(N)*DGVB
     &                                   - PHASE(M)*PHASE(N)*VGA
                                 END IF
                              END DO
                              END DO
                           END DO
                        END IF
                     END DO
                  END DO
               END IF
            END DO
         END DO
      END DO
C
      RETURN
      END
C
      SUBROUTINE KICK_SLAVES_BRHS(NGEODRV,DOVB,NBAST,DMAT,IPRINT)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
#include "infpar.h"
C defined parallel calculation types
#include "iprtyp.h"
C
      LOGICAL DOVB
      DIMENSION DMAT(NBAST,NBAST)
C
      IF (MYNUM .EQ. MASTER) THEN
         IPRTYP = DFT_BRHS_WORK
         CALL MPI_BCAST(IPRTYP,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(IPRINT,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(DOVB,1,my_MPI_LOGICAL,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(NGEODRV,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL DFTINTBCAST
         CALL KSMSYNC(DMAT)
      END IF
      RETURN
#endif
      END
C
#if defined (VAR_MPI)
      SUBROUTINE DFT_BRHS_SLAVE(WORK,LWORK,IPRINT)
      use dalton_mpi_interface
#include "implicit.h"
#include "infpar.h"
#include "inforb.h"
#include "dftbrhs.h"
C
      DIMENSION WORK(LWORK)
      EXTERNAL DFTBRHS1,DFTMGMAGRHS
      LOGICAL DFT_NEED_META
      EXTERNAL DFT_NEED_META
      LOGICAL DFT_ISGGA
      EXTERNAL DFT_ISGGA
C
      KDMAT = 1
      KFMAT = KDMAT + N2BASX
      KLAST = KFMAT + N2BASX*3
      LWRK  = LWORK - KLAST + 1
      IF (KLAST .GT. LWORK) CALL QUIT('Out of memory in DFT_BRHS_SLAVE')
      CALL MPI_BCAST(DOVB,1,my_MPI_LOGICAL,MASTER,MPI_COMM_WORLD,IERR)
      CALL MPI_BCAST(NGEODRV,1,my_MPI_INTEGER,MASTER,
     &               MPI_COMM_WORLD,IERR)
      CALL DFTINTBCAST
      CALL KSMSYNC(WORK(KDMAT))
      CALL DZERO(WORK(KFMAT),3*N2BASX)
      IF (DFT_NEED_META()) THEN
         CALL DFT_REQUIRE_MAGNETIC()
         CALL DFTINTMGMAG(WORK(KDMAT),WORK(KLAST),LWRK,
     &        DFTMGMAGRHS,WORK(KDMAT),ELE)
      ELSE
         CALL DFTINT(WORK(KDMAT),1,NGEODRV,.TRUE.,WORK(KLAST),LWRK,
     &               DFTBRHS1,WORK(KFMAT),ELE)
      END IF
      CALL DFT_BRHS_COLLECT(WORK(KFMAT),N2BASX,WORK(KLAST),LWRK)
      RETURN
      END
#endif
C
      SUBROUTINE DFT_BRHS_COLLECT(FMAT,N2BASX,WORK,LWORK)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
      DIMENSION FMAT(3*N2BASX), WORK(LWORK)
      CALL DCOPY(3*N2BASX,FMAT,1,WORK,1)
      CALL MPI_REDUCE(WORK,FMAT,3*N2BASX,MPI_DOUBLE_PRECISION,
     &                MPI_SUM,0,MPI_COMM_WORLD,IERR)
      RETURN
#endif
      END
C
      SUBROUTINE KICK_SLAVES_SUSCEP(N2BASX,DMAT,IPRINT)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
#include "infpar.h"
C defined parallel calculation types
#include "iprtyp.h"
C
      DIMENSION DMAT(N2BASX)
      IF (MYNUM .EQ. MASTER) THEN
         IPRTYP = DFT_SUSCEP_WORK
         CALL MPI_BCAST(IPRTYP,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(IPRINT,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL DFTINTBCAST
         CALL KSMSYNC(DMAT)
      END IF
      RETURN
#endif
      END
C
#if defined (VAR_MPI)
      SUBROUTINE DFT_SUSCEP_SLAVE(WORK,LWORK,IPRINT)
#include "implicit.h"
#include "inforb.h"
C
      DIMENSION WORK(LWORK)
      EXTERNAL DFTBHES1,DFTMGMAGHES
      LOGICAL DFT_NEED_META
      EXTERNAL DFT_NEED_META
C
      KDMAT  = 1
      KSUSDF = KDMAT  +  N2BASX
      KLAST  = KSUSDF +  9
      LWRK   = LWORK  -  KLAST + 1
      IF (KLAST .GT. LWORK) CALL STOPIT('DFT_SUSCEP_SLAVE',' ',
     &                                  KLAST,LWORK)
      CALL DFTINTBCAST
      CALL KSMSYNC(WORK(KDMAT))
      CALL DZERO(WORK(KSUSDF),9)
      CALL DFT_REQUIRE_MAGNETIC()
      IF (DFT_NEED_META()) THEN
         CALL DFTINTMGMAG(WORK(KDMAT),WORK(KLAST),LWRK,
     &        DFTMGMAGHES,WORK(KDMAT),ELE)
      ELSE
         CALL DFTINT(WORK(KDMAT),1,0,.TRUE.,WORK(KLAST),LWRK,
     &               DFTBHES1,WORK(KDMAT),ELE)
      END IF
      CALL DFT_SUSCEP_COLLECT(WORK(KSUSDF),WORK(KLAST),LWRK)
      RETURN
      END
#endif
C
      SUBROUTINE DFT_SUSCEP_COLLECT(SUSCEP,WORK,LWORK)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
      DIMENSION SUSCEP(3,3), WORK(LWORK)
      CALL DCOPY(9,SUSCEP,1,WORK,1)
      CALL MPI_REDUCE(WORK,SUSCEP,9,MPI_DOUBLE_PRECISION,MPI_SUM,0,
     &                MPI_COMM_WORLD,IERR)
      RETURN
#endif
      END

C     Magnetic tau callbacks construct complete London phase jets from
C     AO centers. Only real AO values/gradients are needed at zero field.
      SUBROUTINE DFTMGMAGRHS(N,NBC,NBS,LDAIB,AO,RHO,GRAD,
     &                      TAU,LAPL,COORD,W,DAT)
#include "implicit.h"
      REAL*8 LAPL(*)
      DIMENSION NBC(*),NBS(*),AO(*),RHO(*),GRAD(*),TAU(*),
     &          COORD(*),W(*),DAT(*)
      CALL DFTMGMAGBLOCK(N,NBC,NBS,LDAIB,AO,RHO,GRAD,
     &                     TAU,COORD,W,DAT,0)
      END

      SUBROUTINE DFTMGMAGHES(N,NBC,NBS,LDAIB,AO,RHO,GRAD,
     &                      TAU,LAPL,COORD,W,DAT)
#include "implicit.h"
      REAL*8 LAPL(*)
      DIMENSION NBC(*),NBS(*),AO(*),RHO(*),GRAD(*),TAU(*),
     &          COORD(*),W(*),DAT(*)
      CALL DFTMGMAGBLOCK(N,NBC,NBS,LDAIB,AO,RHO,GRAD,
     &                     TAU,COORD,W,DAT,1)
      END

      SUBROUTINE DFTMGMAGBLOCK(N,NBC,NBS,LDAIB,AO,RHO,GRAD,
     &                        TAU,COORD,W,DAT,MODE)
#include "implicit.h"
#include "maxorb.h"
#include "inforb.h"
#include "shells.h"
#include "orgcom.h"
      DIMENSION NBC(8),NBS(2,LDAIB,8),AO(*),RHO(*),GRAD(*),
     &          TAU(*),COORD(*),W(*),DAT(*)
      DIMENSION CENTERS(3,NBAST),ACTIVE(NBAST)
      INTEGER ACTIVE
      CALL DFT_REQUIRE_MAGNETIC()
      CALL IZERO(ACTIVE,NBAST)
      DO IBL=1,NBC(1)
         DO I=NBS(1,IBL,1),NBS(2,IBL,1)
            ACTIVE(I)=1
         END DO
      END DO
      IA=0
      DO ISH=1,KMAX
         DO I=1,KHKT(ISH)
            IA=IA+1
            DO K=1,3
               CENTERS(K,IA)=CENT(ISH,K,1)
            END DO
         END DO
      END DO
#ifdef ENABLE_LIBXC
      CALL DFTLIBXCMAG(N,NBAST,ACTIVE,CENTERS,ORIGIN,COORD,
     &     AO,RHO,GRAD,TAU,W,DAT,MODE,DAT(1+N2BASX))
#endif
      END

      SUBROUTINE DFT_MAGNETIC_SCOPE()
#include "implicit.h"
#include "inforb.h"
#include "abainf.h"
      IF (NASHT.GT.0) CALL QUIT(
     &   'LIBXC meta-GGA magnetic response requires closed shells')
      IF (NSYM.NE.1) CALL QUIT(
     &   'LIBXC meta-GGA magnetic response requires NoSymmetry')
      IF (NOLOND) CALL QUIT(
     &   'LIBXC meta-GGA magnetic response requires London orbitals')
      IF (VCD.OR.SPNSPN.OR.SPINRO.OR.ECD.OR.OPTROT.OR.
     &    VERDET.OR.MCD) CALL QUIT(
     &   'LIBXC meta-GGA magnetic response supports shieldings, '
     &   //'magnetizabilities and rotational g tensors only')
      END
