! Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later
      PROGRAM TEST_DIIS_RECOVERY
      IMPLICIT NONE
#include "priunit.h"
      INTEGER, PARAMETER :: MAXV=4, NERR=3, NF=2, LWORK=2000
      DOUBLE PRECISION B(MAXV*MAXV), C(MAXV+1), ERR(NERR,MAXV)
      DOUBLE PRECISION F(NF,MAXV,2), EG(2,MAXV), WORK(LWORK)
      DOUBLE PRECISION LAMBDA
      INTEGER NEVC, INDEVC, JTDIIS, NDROP, INFO
      INTEGER IFORM, ICURRENT, I, ISLOT
      LOGICAL ONLYFC
C
      LUPRI = 6
      LUW4 = 6
      CALL QINIT
      CALL MEMINI(6,6)
C
C     A nonsingular solve must retain its history and coefficients.
      CALL RESET
      NEVC=2
      INDEVC=2
      JTDIIS=2
      ERR(1,1)=1.0D0
      ERR(2,2)=2.0D0
      CALL GRAM
      CALL SOLVE(.FALSE.,.FALSE.)
      CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.0,'healthy status')
      CALL CHECK(NEVC.EQ.2.AND.INDEVC.EQ.2.AND.JTDIIS.EQ.2,
     &           'healthy history')
      CALL CLOSE(C(1),0.8D0,'healthy coefficient 1')
      CALL CLOSE(C(2),0.2D0,'healthy coefficient 2')
C     The C2 eigenvalue route must also retain its original behavior.
      CALL SOLVE(.TRUE.,.FALSE.)
      CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.0,'C2 status')
      CALL CLOSE(C(1),1.0D0,'C2 coefficient 1')
      CALL CLOSE(C(2),0.0D0,'C2 coefficient 2')
C
C     Test an unwrapped history and both Fock storage layouts.
      DO IFORM=1,2
         ONLYFC=IFORM.EQ.1
         CALL RESET
         NEVC=3
         INDEVC=3
         JTDIIS=3
         ERR(1,1:2)=1.0D0
         ERR(2,3)=2.0D0
         DO I=1,3
            CALL TAG(I,I)
         END DO
         CALL GRAM
         CALL SOLVE(.FALSE.,ONLYFC)
         CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.1,'unwrapped recovery')
         CALL CHECK(NEVC.EQ.2.AND.INDEVC.EQ.2.AND.JTDIIS.EQ.2,
     &              'unwrapped indices')
         CALL SAVED(1,2,ONLYFC)
         CALL SAVED(2,3,ONLYFC)
         CALL CLOSE(C(1),0.8D0,'recovered coefficient 1')
         CALL CLOSE(C(2),0.2D0,'recovered coefficient 2')
      END DO
C
C     Every position of a full circular buffer: chronological entries
C     1 and 2 are duplicates; dropping 1 must retain entries 2, 3, 4.
      DO ICURRENT=1,MAXV
         DO IFORM=1,2
            ONLYFC=IFORM.EQ.1
            CALL RESET
            NEVC=MAXV
            INDEVC=ICURRENT
            JTDIIS=MAXV+ICURRENT
            DO I=1,MAXV
               ISLOT=MOD(ICURRENT+I-1,MAXV)+1
               CALL TAG(ISLOT,I)
               IF (I.LE.2) ERR(1,ISLOT)=1.0D0
               IF (I.EQ.3) ERR(2,ISLOT)=1.0D0
               IF (I.EQ.4) ERR(3,ISLOT)=2.0D0
            END DO
            CALL GRAM
            CALL SOLVE(.FALSE.,ONLYFC)
            CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.1,'wrapped recovery')
            CALL CHECK(NEVC.EQ.3.AND.INDEVC.EQ.3.AND.JTDIIS.EQ.3,
     &                 'wrapped indices')
            DO I=1,3
               CALL SAVED(I,I+1,ONLYFC)
            END DO
            CALL CLOSE(C(1),4.0D0/9.0D0,'wrapped coefficient 1')
            CALL CLOSE(C(2),4.0D0/9.0D0,'wrapped coefficient 2')
            CALL CLOSE(C(3),1.0D0/9.0D0,'wrapped coefficient 3')
C           Append an independent affine entry after recovery. Its zero
C           error gives unit weight and exercises the next ring insertion.
            JTDIIS=JTDIIS+1
            INDEVC=MOD(JTDIIS-1,MAXV)+1
            NEVC=MIN(MAXV,JTDIIS)
            ERR(:,INDEVC)=0.0D0
            CALL TAG(INDEVC,5)
            CALL SOLVE(.FALSE.,ONLYFC)
            CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.0,'next insertion')
            CALL CLOSE(SUM(ABS(C(1:3))),0.0D0,'old weights')
            CALL CLOSE(C(4),1.0D0,'new weight')
         END DO
      END DO
C
C     Repeated singular solves reduce to the current entry, including
C     a zero error vector. This is bounded by the original history size.
      DO ICURRENT=1,MAXV
         CALL RESET
         NEVC=MAXV
         INDEVC=ICURRENT
         JTDIIS=MAXV+ICURRENT
         ERR(1,:)=1.0D0
         DO I=1,MAXV
            CALL TAG(I,I)
         END DO
         CALL GRAM
         CALL SOLVE(.FALSE.,.FALSE.)
         CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.MAXV-1,'full restart')
         CALL CHECK(NEVC.EQ.1.AND.INDEVC.EQ.1.AND.JTDIIS.EQ.1,
     &              'restart indices')
         CALL SAVED(1,ICURRENT,.FALSE.)
         CALL CLOSE(C(1),1.0D0,'restart weight')
         ERR(:,1)=0.0D0
         CALL SOLVE(.FALSE.,.FALSE.)
         CALL CHECK(INFO.EQ.0.AND.NDROP.EQ.0,'zero-error entry')
         CALL CLOSE(C(1),1.0D0,'zero-error weight')
      END DO
      WRITE(6,'(A)') 'DIIS recovery checks passed'
      CONTAINS
      SUBROUTINE RESET
      B=0.0D0
      C=0.0D0
      ERR=0.0D0
      F=-999.0D0
      EG=0.0D0
      WORK=0.0D0
      END SUBROUTINE
      SUBROUTINE TAG(SLOT,ID)
      INTEGER SLOT,ID
      F(:,SLOT,1)=DBLE(ID)
      F(:,SLOT,2)=DBLE(10*ID)
      EG(1,SLOT)=DBLE(100*ID)
      EG(2,SLOT)=DBLE(1000*ID)
      END SUBROUTINE
      SUBROUTINE SAVED(SLOT,ID,CLOSED)
      INTEGER SLOT,ID
      LOGICAL CLOSED
      CALL CLOSE(MAXVAL(ABS(F(:,SLOT,1)-DBLE(ID))),0.0D0,
     &           'saved inactive Fock')
      IF (.NOT.CLOSED)
     & CALL CLOSE(MAXVAL(ABS(F(:,SLOT,2)-DBLE(10*ID))),0.0D0,
     &            'saved active Fock')
      CALL CLOSE(EG(1,SLOT),DBLE(100*ID),'saved energy')
      CALL CLOSE(EG(2,SLOT),DBLE(1000*ID),'saved gradient norm')
      END SUBROUTINE
      SUBROUTINE GRAM
      INTEGER J,K
      DO J=1,NEVC
         DO K=1,J
            B(J*(J-1)/2+K)=SUM(ERR(:,J)*ERR(:,K))
         END DO
      END DO
      END SUBROUTINE
      SUBROUTINE SOLVE(C2,CLOSED)
      LOGICAL C2,CLOSED
      DOUBLE PRECISION FCLOSED(NF,MAXV)
      FCLOSED=F(:,:,2)
      CALL DIIS_RETRY(C2,B,INDEVC,NEVC,JTDIIS,MAXV,
     &                0.0D0,0.01D0,C,LAMBDA,ERR,NERR,
     &                F,NF,CLOSED,EG,NDROP,INFO,
     &                WORK,1,LWORK,0)
      CALL CLOSE(SUM(C(1:NEVC)),1.0D0,'coefficient sum')
      IF (CLOSED)
     & CALL CLOSE(MAXVAL(ABS(F(:,:,2)-FCLOSED)),0.0D0,
     &            'closed-shell active storage untouched')
      END SUBROUTINE
      SUBROUTINE CHECK(OK,LABEL)
      LOGICAL OK
      CHARACTER*(*) LABEL
      IF (.NOT.OK) THEN
         WRITE(6,*) 'DIIS recovery check failed: ',LABEL
         STOP 1
      END IF
      END SUBROUTINE
      SUBROUTINE CLOSE(A,BREF,LABEL)
      DOUBLE PRECISION A,BREF
      CHARACTER*(*) LABEL
      CALL CHECK(ABS(A-BREF).LT.1.0D-12,LABEL)
      END SUBROUTINE
      END PROGRAM
