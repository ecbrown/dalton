#ifndef SIRUPD_DEBUG
#define SIRUPD_DEBUG -1
#endif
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
! Original version Oct 1985 by Poul Jørgensen and Hans Jørgen Aa. Jensen
!
! hjaaj Dec 2026: first order MCSCF (.1STORDER) revised.
! The default algorithm is now: SR1 update of the inverse Hessian
! (subroutine UPDQN), restart of the update from the current point
! with a fresh Hessian diagonal if the new step is uphill or nearly
! orthogonal to the gradient (cos(step,-gradient) .le. 0.05), and a
! trust radius as in NEO (max. STPMXU, .MAX STEP under *UPDATE),
! relative to the length of the step actually taken, with extrapolation
! after a step reduced by the trust radius with good ratio.
!
! Setting SIRUPD_DEBUG > 0 (e.g. -DSIRUPD_DEBUG=1 at compile time)
! activates the environment variables below, which were used in the
! development and fine-tuning of the default algorithm, for a future
! developer who wants to experiment further.  Test cases were H2CO
! 6-31G CAS (four active spaces, HF start orbitals) and H2O CAS
! (cc-pVDZ to d-aug-cc-pVTZ, also with spherical cavity solvation).
! Defaults in brackets.
!
! DALTON_UPD_SR1 = 0 : Broyden inverse update instead of SR1 [1].
!    Broyden was clearly worse: very long steps, many reversals, and
!    without restart the update converged in none of the H2CO tests.
! DALTON_UPD_THRSR1 = x : SR1 update skipped if
!    | t(k)T l(k) | .lt. x |t(k)| |l(k)| [1.0D-8].
!    1.0D-4, 1.0D-2, 1.0D-1 tested; no improvement.
! DALTON_UPD_SR1SKIP = 1 : also skip SR1 update if the new step would
!    be uphill (step is then -H(k-1) g(k)) [0].  Worse than restart.
! DALTON_UPD_RESTART = 0 : no restart of the update [1].  Restart from
!    the current point (new expansion point, H0 from new diagonal, no
!    t,q pairs) is essential for convergence from poor start orbitals.
! DALTON_UPD_RSTDIAG = 0 : keep old Hessian diagonal at restart [1].
!    A fresh diagonal (GRAD) at restart is clearly better.
! DALTON_UPD_RSTNO = 1 : transform to natural orbitals at restart
!    (implies fresh diagonal) [0].  About the same as fresh diagonal
!    (tested only with an earlier version of the step control).
! DALTON_UPD_COSMIN = x : restart if cos(step,-gradient) .le. x for
!    the new step, also after a back step if x .gt. 0 [0.05].
!    0 (restart only for uphill step from accepted point) leaves the
!    optimization stuck in some cases, 0.1 gives too many restarts.
!    Restart only for clearly uphill steps (x .lt. 0, reversing less
!    uphill steps) was tested and stagnated completely: restart also
!    for small positive cos is necessary.
! DALTON_UPD_XEXTRA = x : max. factor for extrapolation of the trust
!    radius after a step reduced by the trust radius with good ratio,
!    to the minimum of the parabola along the step [10].  This was a
!    major improvement after back steps; 1000 was not better than 10.
! DALTON_UPD_STPMX = x : level shift of the initial H0 diagonal such
!    that the first step is at most x [0, no level shift].  Tested only
!    with an earlier version of the step control; the trust radius now
!    takes care of too long first steps.
!
! Other tested modifications, not kept in the code:
! - back step with trust radius at the minimum of the parabola along
!   the rejected step, 1/(2(1-D1RAT)) times the step: same results as
!   the simpler STPRED**2 (times STPRED for RATIO .lt. -1) now used;
! - Shanno-Phua scaling of H0 at restart, gamma = sT y / yT H0 y: worse
!   (gamma mostly .lt. 1; the short steps after a restart are due to a
!   single soft direction, which a scalar cannot fix);
! - GRISE (back step if gradient norm increased by a factor GRISE)
!   removed, the energy ratio is the merit function for ground states.
!
! Possible future improvement: keep the older t,q pairs at a restart
! (they describe soft directions); needs transformation of the pairs to
! the new expansion point and PC representation.
! Excited states (.STATE > 1) do not converge with the first order
! method (Dec 2026); not yet investigated.
!
C  /* Deck updqn */
      SUBROUTINE UPDQN(LUIT7,KIT,NPAIR0,NTVAR,VECK,VECG,VECT,VECQ,
     *                 WRK1,WRK2,BROYIT,BCKSTP)
C
C ORIGINAL VERSION BROYDN 23-OCT-1985 PJ + HJAaJ, implemented Broyden updates
C Version Dec. 2026 HJAaJ: Replaced Broyden with SR1, with the help of Claude.
C
C PURPOSE:
C  Carry out quasi-Newton inverse update iteration no. k,
C  symmetric rank-one (SR1) update (since Dec 2026), or Broyden
C  inverse update (original 1985 method, now only if SIRUPD_DEBUG > 0
C  and DALTON_UPD_SR1 = 0), both of the form
C
C    H(k) = H(0) - SUM(i=1,k) t(i) * q(i)T
C
C  where
C
C    t(k) = H(k-1) * l(k) - k(k)
C         if k(k) is Broyden step then
C         = H(k-1) * g(k)
C
C    l(k) = g(k) - g(k-1)
C
C    k(k) = x(k) - x(k-1)
C
C  and for the Broyden inverse update (H(k) not symmetric)
C
C    q(k) = H(k-1)T * k(k) / (NORM)
C
C    NORM = k(k)T * H(k-1) * l(k)
C         if k(k) is Broyden step then
C         = k(k)T * ( t(k) + k(k) )
C
C  and for the SR1 update (H(k) symmetric if H(0) symmetric)
C
C    q(k) = t(k) / ( t(k)T * l(k) )
C
C  i.e. H(k) = H(k-1) - t(k) t(k)T / ( t(k)T l(k) ).  Both updates
C  fulfill the secant condition H(k) l(k) = k(k).  The SR1 update is
C  skipped, q(k) = 0, if | t(k)T l(k) | .lt. THRSR1 |t(k)| |l(k)|
C  (THRSR1 = 1.0D-8), see Conn, Gould and Toint, Math. Prog. 50 (1991)
C  177, and Byrd, Khalfan and Schnabel, SIAM J. Optim. 6 (1996) 1025.
C  The SR1 inverse Hessian may be indefinite; the calling routine
C  (SIRUPD) restarts the update if the new step is uphill or nearly
C  orthogonal to the gradient.
C
C  BFGS (if FLAG(60), keyword .BFGS under *UPDATE, Dec 2026):
C  with y(k) = l(k), s(k) = k(k), rho = 1 / s(k)T y(k)
C
C    H(k) = (1 - rho s yT) H(k-1) (1 - rho y sT) + rho s sT
C         = H(k-1) - s q1T - (H(k-1) y) q2T
C
C  with q1 = rho H(k-1) y - rho (1 + rho yT H(k-1) y) s, q2 = rho s,
C  i.e. two t,q pairs, t1 = s and t2 = H(k-1) y, per update.
C  H(k) stays positive definite if H(k-1) is and sT y .gt. 0;
C  the update is skipped (q1 = q2 = 0) if sT y .le. 1.0D-8 |s| |y|.
C  In the 79 MCSCF tests BFGS used about the same number of
C  iterations as SR1 (fixed rsp_dckerr, where SR1 got stuck, but
C  did not converge energy_1storder HFstart cas3220).
C
C   and where
C
C   H(0) IS THE INITIAL APPROXIMATION TO THE INVERSE JACOBIAN
C   H(k) IS THE APPROXIMATION TO THE INVERSE JACOBIAN IN ITERATION k
C   x(k) IS MC POINT IN ITERATION k
C   g(k) = VECG IS THE GRADIENT AT ITERATION k
C
C   -----
C
C   delta x(k) IS THE BROYDEN STEP TO x(k+1):
C
C   delta x(k) = k(k+1) = -H(k) * g(k)
C         if k(k) is Broyden step then
C         = (- 1 + q(k)T * g(k) ) t(k)
C
C   -----
C
C   If (BCKSTP) the previous step, k(k), has been rejected by the
C   controlling program.  We update the Jacobian information using the
C   rejected step, reset the expansion point (i.e. x(k) := x(k-1)),
C   and evaluate a revised step, k(k+1), from x(k) = x(k-1).
C
C INPUT:
C   KIT   = k, THE ITERATION NUMBER IN BROYDEN UPDATE
C   NPAIR0 = number of t,q pairs on LUIT3/LUIT5 from UPDST (one pair
C           from the NEO iteration, also for BFGS), zero after UPDST1
C   NTVAR = DIMENSIONS OF VECTOR SPACE
C   VECK  = k(k), THE STEP INCREMENT TO REACH ITERATION POINT
C   VECG  = g(k), THE GRADIENT AT ITERATION POINT KIT
C   VECT  = H(0)*VECG
C   VECQ  = H(0)*VECK
C   LUIT7 HAS H(0) AS FIRST RECORD,
C         THE BROYDEN STEP -H(k-1)*g(k-1) AS SECOND RECORD, AND
C         THE GRADIENT g(k-1) AS THIRD RECORD
C   t(1),q(1),t(2),q(2),..,t(KIT-1),q(KIT-1) ARE STORED AS
C         (NREDH +I, I=1,KIT-1) RECORDS ON LUIT3 AND LUIT5 RESPECTIVELY.
C         (LUIT3 is positioned at t(1) and LUIT5 at q(1) when UPDQN
C          called.)
C
C OUTPUT:
C   k(k+1) , the Broyden step, in VECT
C   t(k)   appended to LUIT3 and q(k) to LUIT5
C   k(k+1) and g(k) on LUIT7
C   VECK   unchanged
C   VECG   if not BCKSTP then unchanged (i.e. g(k)),
C          else reset ot g(k-1).
C
#include "implicit.h"
#include "priunit.h"
C
      DIMENSION VECK(*),VECG(*),VECT(*),VECQ(*),WRK1(*),WRK2(*)
      LOGICAL BROYIT,BCKSTP
      PARAMETER ( D1 = 1.0D0, DM1 = -1.0D0, THRBFG = 1.0D-8 )
C     Dec 2026 hjaaj: SR1 update always used, unless SIRUPD_DEBUG > 0
C     and environment variable DALTON_UPD_SR1 = 0 (see top of file,
C     also for DALTON_UPD_THRSR1 and DALTON_UPD_SR1SKIP).
      LOGICAL     FIRST, USE_SR1, SR1SKP, USEBFG
      CHARACTER*40 ENVVAL
      SAVE        FIRST, USE_SR1, THRSR1, SR1SKP
      DATA        FIRST /.TRUE./
C
#include "maxorb.h"
#include "infinp.h"
#include "inftap.h"
C
      IF (IPRSTAT .GE. 5)
     *   WRITE(LUSTAT,'(/A,I4)')' ******** UPDQN BEGIN, KIT =',KIT
      USEBFG = FLAG(60)
C     number of t,q pairs on LUIT3/LUIT5 (two per BFGS update)
      IF (USEBFG) THEN
         NPAIR = NPAIR0 + 2*(KIT-1-NPAIR0)
      ELSE
         NPAIR = KIT-1
      END IF
      IF (IPRSTAT .GT. 16) THEN
         WRITE(LUSTAT,'(/A,I5)')' VECK, NTVAR=',NTVAR
         WRITE(LUSTAT,'(1X,5F15.8)')(VECK(I),I=1,NTVAR)
         WRITE(LUSTAT,'(/A)')' VECG'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECG(I),I=1,NTVAR)
         WRITE(LUSTAT,'(/A)')' G(0) g(k)'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NTVAR)
         WRITE(LUSTAT,'(/A)')' G(0)T k(k)'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NTVAR)
      END IF
C
C     CONSTRUCT VECT = H(k-1) * g(k) AND VECQ = H(k-1)T * k(k)
C
      DO 200 I = 1, NPAIR
         CALL READT(LUIT3,NTVAR,WRK1)
         CALL READT(LUIT5,NTVAR,WRK2)
         XT = -DDOT(NTVAR,WRK2,1,VECG,1)
         XQ = -DDOT(NTVAR,WRK1,1,VECK,1)
         CALL DAXPY(NTVAR,XT,WRK1,1,VECT,1)
         CALL DAXPY(NTVAR,XQ,WRK2,1,VECQ,1)
 200  CONTINUE
      IF (IPRSTAT .GT. 15) THEN
         WRITE(LUSTAT,'(/A)')' H(k-1) g(k)'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NTVAR)
         WRITE(LUSTAT,'(/A)')' H(k-1)T k(k)'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NTVAR)
      END IF
C
C     Finish t(k) in VECT and q(k) in VECQ.
C
      IF (BROYIT) THEN
         XQNOR =  DDOT(NTVAR,VECK,1,VECT,1) + DDOT(NTVAR,VECK,1,VECK,1)
         IF (IPRSTAT .GE. 5) THEN
            WRITE(LUSTAT,'(/A)')' Last step was a Broyden step'
            WRITE(LUSTAT,*)'Variable metric :',XQNOR
         END IF
      ELSE
         REWIND(LUIT7)
         READ  (LUIT7)
         CALL DCOPY(NTVAR,VECT,1,WRK1,1)
         CALL READT(LUIT7,NTVAR,WRK2)
         CALL DAXPY(NTVAR,D1,WRK2,1,VECT,1)
         XQNOR = DDOT(NTVAR,VECT,1,VECK,1)
         IF (IPRSTAT .GE. 5) THEN
            WRITE(LUSTAT,'(/A)')' Last step was NOT the Broyden step'
            WRITE(LUSTAT,*)'Variable metric :',XQNOR
         END IF
         CALL DAXPY(NTVAR,DM1,VECK,1,VECT,1)
      END IF
      IF (FIRST) THEN
         FIRST   = .FALSE.
         USE_SR1 = .TRUE.
         THRSR1  = 1.0D-8
         SR1SKP  = .FALSE.
#if SIRUPD_DEBUG > 0
! This section contains environment options for experimental testing of
! modifications of the first-order algorithm
         CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_SR1',ENVVAL,
     &                                 STATUS=ISTAT)
         IF (ISTAT .EQ. 0) USE_SR1 = ENVVAL(1:1) .NE. '0'
         CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_THRSR1',ENVVAL,
     &                                 STATUS=ISTAT)
         IF (ISTAT .EQ. 0) READ (ENVVAL,*) THRSR1
         CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_SR1SKIP',ENVVAL,
     &                                 STATUS=ISTAT)
         IF (ISTAT .EQ. 0) SR1SKP = USE_SR1 .AND. ENVVAL(1:1) .EQ. '1'
         IF (SR1SKP) WRITE (LUPRI,'(A)')
     &   ' SIRUPD: SR1 update also skipped if new step is uphill'
#endif
         IF (USE_SR1) WRITE (LUPRI,'(/A,1P,D10.2)')
     &   ' SIRUPD: using symmetric rank-one (SR1) update,'//
     &   ' skip threshold is',THRSR1
      END IF
      IF (USEBFG) THEN
C        BFGS update, see above.
C        H(k-1) g(k) in WRK1 (if BROYIT, t(k) = VECT = H(k-1) g(k))
         IF (BROYIT) CALL DCOPY(NTVAR,VECT,1,WRK1,1)
C        H(k-1) y = t(k) + k(k) in VECT
         CALL DAXPY(NTVAR,D1,VECK,1,VECT,1)
C        stored step in WRK2, y = g(k) - g(k-1) in VECQ
         REWIND(LUIT7)
         READ  (LUIT7)
         CALL READT(LUIT7,NTVAR,WRK2)
         CALL READT(LUIT7,NTVAR,VECQ)
         CALL DSCAL(NTVAR,DM1,VECQ,1)
         CALL DAXPY(NTVAR,D1,VECG,1,VECQ,1)
         XSY  = DDOT(NTVAR,VECK,1,VECQ,1)
         XYHY = DDOT(NTVAR,VECQ,1,VECT,1)
         XSN  = DNRM2(NTVAR,VECK,1)
         XYN  = DNRM2(NTVAR,VECQ,1)
         IF (XSY .GT. THRBFG*XSN*XYN) THEN
            RHO = D1/XSY
         ELSE
            WRITE (LUPRI,'(/A,1P,3D12.3)')
     &      ' SIRUPD: BFGS update skipped, sT y, |s|, |y| =',
     &      XSY,XSN,XYN
            RHO = 0.0D0
         END IF
         IF (IPRSTAT .GE. 5) WRITE(LUSTAT,*) 'BFGS: sT y =',XSY
C        new step from x(k), or from x(k-1) if back step:
C        gv = g(k) or g(k-1), - H(k) gv = - H(k-1) gv + C1 s + C2 H y
         IF (BCKSTP) THEN
C           H(k-1) g(k-1) = - stored step
            CALL DCOPY(NTVAR,WRK2,1,WRK1,1)
            CALL DSCAL(NTVAR,DM1,WRK1,1)
            REWIND(LUIT7)
            READ  (LUIT7)
            READ  (LUIT7)
            CALL READT(LUIT7,NTVAR,VECG)
         END IF
         XHYG = DDOT(NTVAR,VECT,1,VECG,1)
         XSG  = DDOT(NTVAR,VECK,1,VECG,1)
         C1   = RHO*XHYG - RHO*(D1+RHO*XYHY)*XSG
         C2   = RHO*XSG
C        pair 1: t1 = s, q1
         CALL WRITT(LUIT3,NTVAR,VECK)
         CALL DCOPY(NTVAR,VECT,1,VECQ,1)
         CALL DSCAL(NTVAR,RHO,VECQ,1)
         CALL DAXPY(NTVAR,-RHO*(D1+RHO*XYHY),VECK,1,VECQ,1)
         CALL WRITT(LUIT5,NTVAR,VECQ)
C        pair 2: t2 = H(k-1) y, q2 = rho s
         CALL WRITT(LUIT3,NTVAR,VECT)
         CALL DCOPY(NTVAR,VECK,1,VECQ,1)
         CALL DSCAL(NTVAR,RHO,VECQ,1)
         CALL WRITT(LUIT5,NTVAR,VECQ)
C        new step in VECT
         CALL DSCAL(NTVAR,C2,VECT,1)
         CALL DAXPY(NTVAR,C1,VECK,1,VECT,1)
         CALL DAXPY(NTVAR,DM1,WRK1,1,VECT,1)
         GO TO 700
      END IF
      IF (USE_SR1) THEN
C        l(k) = g(k) - g(k-1) in VECQ (g(k-1) is third record on LUIT7)
         REWIND(LUIT7)
         READ  (LUIT7)
         READ  (LUIT7)
         CALL READT(LUIT7,NTVAR,VECQ)
         CALL DSCAL(NTVAR,DM1,VECQ,1)
         CALL DAXPY(NTVAR,D1,VECG,1,VECQ,1)
         XTL = DDOT(NTVAR,VECT,1,VECQ,1)
         XTN = DNRM2(NTVAR,VECT,1)
         XLN = DNRM2(NTVAR,VECQ,1)
         IF (ABS(XTL) .GT. THRSR1*XTN*XLN) THEN
            CALL DCOPY(NTVAR,VECT,1,VECQ,1)
            CALL DSCAL(NTVAR,D1/XTL,VECQ,1)
            IF (SR1SKP .AND. .NOT. BCKSTP) THEN
C              g(k)T k(k+1) for the new step, see construction below:
C              (q g - 1) g t if Broyden step, else q g g t - g H(k-1) g
               XQG = DDOT(NTVAR,VECQ,1,VECG,1)
               XGT = DDOT(NTVAR,VECG,1,VECT,1)
               IF (BROYIT) THEN
                  STPG = (XQG - D1)*XGT
               ELSE
                  STPG = XQG*XGT - DDOT(NTVAR,VECG,1,WRK1,1)
               END IF
               IF (STPG .GE. 0.0D0) THEN
                  WRITE (LUPRI,'(/A,1P,D12.3)')
     &            ' SIRUPD: SR1 update skipped, uphill step, gT k =',
     &            STPG
                  CALL DZERO(VECQ,NTVAR)
               END IF
            END IF
         ELSE
            WRITE (LUPRI,'(/A,1P,3D12.3)')
     &      ' SIRUPD: SR1 update skipped, tT l, |t|, |l| =',XTL,XTN,XLN
            CALL DZERO(VECQ,NTVAR)
         END IF
         IF (IPRSTAT .GE. 5) WRITE(LUSTAT,*) 'SR1: tT l =',XTL
C        position LUIT7 after second record, as expected below
         REWIND(LUIT7)
         READ  (LUIT7)
         READ  (LUIT7)
      ELSE
         XQNOR = D1/XQNOR
         CALL DSCAL(NTVAR,XQNOR,VECQ,1)
      END IF
C
C     Write t(k) and q(k) vectors on LUIT3 and LUIT5, resp.
C
      CALL WRITT(LUIT3,NTVAR,VECT)
      CALL WRITT(LUIT5,NTVAR,VECQ)
C
C     CONSTRUCT BROYDEN STEP VECTOR IN VECT.
C     If (BCKSTP) reset VECG to g(k-1).
C
      IF (BCKSTP) THEN
         IF (BROYIT) THEN
            REWIND (LUIT7)
            READ   (LUIT7)
            CALL READT(LUIT7,NTVAR,WRK2)
         END IF
         IF (IPRSTAT .GE. 5) THEN
            XQNOR = DDOT(NTVAR,VECQ,1,VECG,1)
            WRITE(LUSTAT,'(/A)')'*** THIS IS A BACK STEP ***'
            WRITE(LUSTAT,*)' < q(k) / g(k) >   =',XQNOR
         END IF
         CALL READT(LUIT7,NTVAR,VECG)
      END IF
      XQNOR = DDOT(NTVAR,VECQ,1,VECG,1)
      IF (BCKSTP) THEN
         CALL DSCAL(NTVAR,XQNOR,VECT,1)
         CALL DAXPY(NTVAR,D1,WRK2,1,VECT,1)
      ELSE IF (BROYIT) THEN
         CALL DSCAL(NTVAR,(XQNOR-D1),VECT,1)
      ELSE
         CALL DSCAL(NTVAR,XQNOR,VECT,1)
         CALL DAXPY(NTVAR,DM1,WRK1,1,VECT,1)
      END IF
      IF (IPRSTAT .GE. 5) THEN
         IF (BCKSTP) THEN
            WRITE(LUSTAT,*)' < q(k) / g(k-1) > =',XQNOR
         ELSE
            WRITE(LUSTAT,*)' < q(k) / g(k) > =',XQNOR
         END IF
      END IF
C
C     WRITE BROYDEN STEP VECTOR AND THE GRADIENT ON LUIT7
C
  700 CONTINUE
      REWIND(LUIT7)
      READ  (LUIT7)
      CALL WRITT(LUIT7,NTVAR,VECT)
      CALL WRITT(LUIT7,NTVAR,VECG)
C
      IF (IPRSTAT .GT. 11) THEN
         WRITE(LUSTAT,'(/A)')' Broyden step returned'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NTVAR)
         WRITE(LUSTAT,'(/A)')
     *      ' q vector returned (has been divided by var. metric)'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NTVAR)
      END IF
C
      RETURN
C
C     End of UPDQN.
C
      END
C  /* Deck gctopc */
      SUBROUTINE GCTOPC(NTVAR,CREF,C,GRD,CSCAL,GSCAL)
C
C PROJECT REFERENCE VECTOR COMPONENTS OUT OF C-VECTOR AND GRADIENT
C AND SCALE TO X REPRESENTATION'
C
C CSCAL = norm of C after scaling to unit CREF component.
C
C GSCAL = gradient scale factor to give correct first order
C         energy prediction in PC representation.
C
#include "implicit.h"
      PARAMETER( D1=1.0D0 , DM1=-1.0D0 )
      DIMENSION CREF(*),C(*),GRD(*)
C
      FAC   = DDOT(NTVAR,CREF,1,C,1)
      CSCAL = D1/FAC
      CALL DSCAL(NTVAR,CSCAL,C,1)
      CALL DAXPY(NTVAR,DM1,CREF,1,C,1)
C
      CALL DSCAL(NTVAR,FAC,GRD,1)
      GSCAL = D1
C
      FAC = -DDOT(NTVAR,CREF,1,GRD,1)
      CALL DAXPY(NTVAR,FAC,CREF,1,GRD,1)
      RETURN
      END
C  /* Deck pctoc */
      SUBROUTINE PCTOC(NTVAR,CREF,C)
C
C TRANSFORM FROM X REPRESENTATION TO C REPRESENTATION
C
#include "implicit.h"
      DIMENSION CREF(*),C(*)
      PARAMETER ( D1=1.0D0 )
C
      CALL DAXPY(NTVAR,D1,CREF,1,C,1)
      XNOR = D1/DNRM2(NTVAR,C,1)
      CALL DSCAL(NTVAR,XNOR,C,1)
      RETURN
      END
C  /* Deck sirupd */
      SUBROUTINE SIRUPD(ICONV,MAXIT,REF1,GRD,CMO1,INDXCI,FIRST1,EACT0,
     &                  WRK,LFREE)
C
C ORIGINAL VERSION 23-OCT-1985 PJ + HJAaJ
C               Nov 2026 hjaaj: FIRST1 for first order optimization
C
C PURPOSE:
C  Do a Broyden inverse update optimization.
C
C  If (FIRST1) then first order optimization from current point
C     (REF1 = CREF, GRD = gradient, CMO1 = orbitals, EACT0 = active energy),
C     starting with the projected inverse diagonal Hessian;
C  else start from a second order NEO iteration (local region).
C
C  ICONV = 1 converged, 0 not converged in MAXIT iterations,
C         -1 (only if not FIRST1) update stopped because of stagnation
C            (Dec 2026), SIROPT continues with NEO iterations.
C
#include "implicit.h"
      DIMENSION REF1(*),GRD(*),CMO1(*),INDXCI(*),WRK(*)
      LOGICAL   FIRST1
C
      PARAMETER ( D0=0.0D0, D1=1.0D0, DM1=-1.0D0, DP5=0.5D0 )
#include "dummy.h"
C
C used from common blocks:
C    INFINP : ISTATE,POTNUC,FLAG(*),DODFT,?
C    INFOPT : EMCOLD,EMCSCF,GNORM(3),
C             RTRUST,RATMIN,RATGOD,STPINC,STPRED,STPMXU
C    INFDIM : MAXRL
C    INFPRI : P4FLAG(*),P6FLAG(*)
C    INFTAP : LUINF, ...
C    dfterg.h : EDFTY, ESRDFTY
C    dftcom.h : SRDFT_SPINDNS
C    itinfo.h : IINFO, DINFO
C    gnrinf.h : EMBEDDING
C
#include "maxorb.h"
#include "priunit.h"
#include "infvar.h"
#include "infinp.h"
#include "inforb.h"
#include "infopt.h"
#include "infdim.h"
#include "infpri.h"
#include "inftap.h"
#include "dfterg.h"
#include "dftcom.h"
#include "itinfo.h"
#include "gnrinf.h"
C
      LOGICAL BCKSTP, BROYIT, DOTRA, HESFIX, LSAVE
C     Dec 2026 hjaaj: UPDRST (restart), RSTDIA (fresh diagonal at
C     restart), RSTNO (natural orbitals at restart), XEXTRA (max.
C     extrapolation factor for trust radius), COSMIN (restart if
C     cos(step,-gradient) .le. COSMIN); defaults below, environment
C     variables if SIRUPD_DEBUG > 0, see top of file.
      LOGICAL UPDRST, RSTDIA, RSTNO
C     RSTSTG: stagnation if gradient norm at a restart is more than
C     RSTSTG times the gradient norm two restarts before (*UPDATE)
      PARAMETER ( RSTSTG = 0.75D0 )
      CHARACTER*40 ENVVAL
C
      CALL QENTER('SIRUPD')
      TIMUPD = SECOND()
      call header('MC optimization control switched to '//
     &   'first-order quasi-Newton method',10)
C
      if (DODFT) then
         DP1LIM_local = 1.d-8 ! more numerical noise in DFT energy calculations from grid
      else
         DP1LIM_local = 1.d-10
      end if
C
      HESFIX = FLAG(56)
      IF (HESFIX) THEN
         write(lupri,'(10X,A/)')
     &   'Method: fixed Hessian diagonal; step = - H0(inv) * g'
      ELSE IF (FLAG(60)) THEN
         write(lupri,'(10X,A/)')
     &   'Method: quasi-Newton update (BFGS) of'//
     &   ' approximate inverse Hessian matrix'
      ELSE
         write(lupri,'(10X,A/)')
     &   'Method: quasi-Newton update (SR1) of'//
     &   ' approximate inverse Hessian matrix'
      END IF
C
      UPDRST = .TRUE.
      RSTNO  = .FALSE.
      RSTDIA = .TRUE.
      XEXTRA = 10.0D0
      COSMIN = 0.05D0
#if SIRUPD_DEBUG > 0
! This section contains environment options for experimental testing of
! modifications of the first-order algorithm
      CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_RESTART',ENVVAL,
     &                              STATUS=ISTAT)
      IF (ISTAT .EQ. 0) UPDRST = ENVVAL(1:1) .NE. '0'
      CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_RSTNO',ENVVAL,
     &                              STATUS=ISTAT)
      IF (ISTAT .EQ. 0) RSTNO = ENVVAL(1:1) .EQ. '1'
      CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_RSTDIAG',ENVVAL,
     &                              STATUS=ISTAT)
      IF (ISTAT .EQ. 0) RSTDIA = ENVVAL(1:1) .NE. '0'
      RSTDIA = RSTDIA .OR. RSTNO
      CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_XEXTRA',ENVVAL,
     &   STATUS=ISTAT)
      IF (ISTAT .EQ. 0) READ (ENVVAL,*) XEXTRA
      CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_COSMIN',ENVVAL,
     &   STATUS=ISTAT)
      IF (ISTAT .EQ. 0) READ (ENVVAL,*) COSMIN
#endif
C     ... EACT0 (for diagonal on LUIT2) only defined if FIRST1;
C     Dec 2026 hjaaj: also restart in *UPDATE after NEO (not FIRST1)
C     if fresh diagonal (RSTDIA: GRAD gives EACT and the diagonal on
C     LUIT2), ground state only: for excited states the CI diagonal
C     has negative elements and every step would give a restart.
C     (Without restart nothing in *UPDATE catches an uphill step.)
      UPDRST = UPDRST .AND.
     &        (FIRST1 .OR. (RSTDIA .AND. ISTATE .EQ. 1))
      IF (UPDRST .AND. RSTDIA) WRITE (LUPRI,'(10X,A)')
     &   'Fresh Hessian diagonal at restart'
      IF (UPDRST .AND. RSTNO) WRITE (LUPRI,'(10X,A)')
     &   'EXPERIMENTAL: natural orbitals at restart'
      IF (UPDRST) WRITE (LUPRI,'(10X,A)')
     &   'Restart of update if uphill step'
      IF (UPDRST .AND. COSMIN .GT. D0) WRITE (LUPRI,'(10X,A,F8.4)')
     &   'Restart if cos(step,-gradient) .le.',COSMIN
      NRST = 0
      GRST1 = D0
      GRST2 = D0
C
C     ALLOCATE WORK SPACE
C
      KREDI =1
      KIBNDX=KREDI+MAXRL*MAXRL
      KREF0 =KIBNDX+MAXRL
      KCMO0 =KREF0+NVAR
      KRSTC =KCMO0+NCMOT
      KRSTG =KRSTC+NVAR
C     Dec 2026 hjaaj: DV(:,2) = DS for open-shell srDFT
C     (SRDFT_SPINDNS), as in SIROPT
      IF (SRDFT_SPINDNS) THEN
         NDV = 2
      ELSE
         NDV = 1
      END IF
      KDV   =KRSTG+NVAR
      KPV   =KDV  +NDV*NNASHX
      KCOR  =KPV  +NNASHX*NNASHX
      LCOR  =LFREE -KCOR
C
C     ALLOCATE WORK SPACE FOR UPDST AND UPDQN
C
      KVECT =KCOR
      KVECQ =KVECT+NVAR
      KWRK1 =KVECQ+NVAR
      KWRK2 =KWRK1+NVAR
      KTOT  =KWRK2+MAX(NVAR,4*MAXRL,MAXRL*(MAXRL+1)/2)
      IF(KTOT.GT.LFREE) CALL ERRWRK('SIRUPD',KTOT,LFREE)
C
      KCREF0=KCOR
      KFC   =KCREF0 +NVAR
      KFV   =KFC    +NNORBT
C     Dec 2026 hjaaj: as in SIROPT, FV(:,2) = FS if SRDFT_SPINDNS, and
C     one more NNORBT matrix after FV (and FS) if SRHYBR and MCTYPE > 0
      NFV   = NDV
      IF (SRHYBR .AND. MCTYPE .GT. 0) NFV = NFV + 1
      KFQ   =KFV    +NFV*NNORBT
      KXKAP =KFQ    +NASHT*NORBT
      KERLM =KXKAP  +NWOPT
      IF (FLAG(16)) THEN
         KCORX =KERLM +2*NLMSOL
      ELSE
         KCORX =KERLM
      END IF
      LCORX =LFREE  -KCORX
C
C     SET UP INITIAL CONDITIONS IN UPDST
C
      LUIT7 = -1
      CALL GPOPEN(LUIT7,'UPDQN_file','UNKNOWN',' ','UNFORMATTED',IDUMMY,
     &            .FALSE.)
      TIM = SECOND()
      EACTST = EACT0
      IF (FIRST1) THEN
         CALL DCOPY(NCMOT,CMO1,1,WRK(KCMO0),1)
         CALL UPDST1(LUIT7,WRK(KREDI),WRK(KIBNDX),WRK(KREF0),
     $           REF1,GRD,EACT0,WRK(KVECT),WRK(KVECQ),
     $           WRK(KWRK1),WRK(KWRK2),CSCAL,GSCAL)
C        CALL UPDST1(LUIT7,REDINV,IBNDX,REF0,CREF,VECG,EACT,
C    &               VECT,VECQ,G0,VECX,CSCAL,GSCAL)
C        ... no t,q pairs yet
         KIT = 0
         KITB = 0
         NPAIR0 = 0
      ELSE
         CALL UPDST(LUIT7,WRK(KREDI),WRK(KIBNDX),WRK(KREF0),WRK(KCMO0),
     $           REF1,GRD,WRK(KVECT),WRK(KVECQ),
     $           WRK(KWRK1),WRK(KWRK2),CSCAL,GSCAL)
C        CALL UPDST(LUIT7,REDINV,IBNDX,REF0,CMO,VECK,VECG,
C    *              VECT,VECQ,G0,VECX,CSCAL,GSCAL)
C        ... one t,q pair from the NEO iteration
         KIT = 1
         KITB = 1
         NPAIR0 = 1
      END IF
C
      TIM = SECOND() - TIM
      WRITE (LUPRI,'(/A,T40,F12.2)') ' Time for UPDST: ',TIM
C
C     INITIALIZE VARIABLES USED IN BROYDEN ITERATIONS;
C     NO INTEGRAL TRANSFORMATION IF RHF.
C
      DP1EC  = D0
      DP1EO  = D0
      XCUPD  = D0
      XOUPD  = D0
      BROYIT = .FALSE.
      BCKSTP = .FALSE.
      DOTRA = .NOT. FLAG(34)
      IF (ISTATE .EQ. 1) THEN
         D1RLOW = 0.D0
         D1RHGH = 1.D5
      ELSE
         D1RLOW = 0.2D0
         D1RHGH = 1.2D0
      END IF
C
C INITIAL TRUST RADIUS (MAXIMUM ALLOWED STEP) IN UPDATE
C Dec 2026 hjaaj: trust radius XMAX updated as in NEO (see SIROPT),
C    but with maximum STPMXU (.MAX STEP under *UPDATE, default 0.4)
C    instead of STPMAX (0.7, appropriate for second order steps).
C    After a back step XMAX = STPRED * MIN(XMAX, rejected step length).
C
      IF (FIRST1) THEN
         XMAX = STPMXU
      ELSE
C        continue with trust radius from previous NEO iteration
         XMAX = MIN(RTRUST,STPMXU)
      END IF
      RATVGD = D1 - 0.1D0*(D1 - RATGOD)
      WRITE (LUPRI,'(/A,F10.5)') ' Initial trust radius in update',XMAX
      GNOLD= D0
C     ... to avoid compiler messages
C
C START NEXT UPDATE ITERATION
C
 500  KIT = KIT + 1
      KITB = KITB + 1
      TIMKIT = SECOND()
      IF (NCONF .GT. 1) THEN
         WRITE(LUPRI,'(/A,I5,A)')' ***** MCSCF UPDATE ITERATION NUMBER',
     &   KIT,' *****'
      ELSE
         WRITE(LUPRI,'(/A,I5,A)')' ***** SCF UPDATE ITERATION NUMBER',
     &   KIT,' *****'
      END IF

      DINFO(:) = 0.0D0
      IINFO(:) = 0
C
C     CALCULATE FIRST ORDER PREDICTED ENERGY CHANGE, NO SCALING
C
      IF (NCONF .GT. 1) THEN
         DP1EC = GSCAL * DDOT(NCONF,GRD,1,WRK(KVECT),1)
         XCUPD = DNRM2(NCONF,WRK(KVECT),1)
      END IF
      IF (NWOPT .GT. 0) THEN
         DP1EO = DDOT(NWOPT,GRD(1+NCONF),1,WRK(KVECT+NCONF),1)
         XOUPD = DNRM2(NWOPT,WRK(KVECT+NCONF),1)
      END IF
      DP1EMC = DP1EC + DP1EO
      XUPD  = SQRT(XCUPD**2 + XOUPD**2)
C     XUPD0: length of the proposed (unscaled) update step;
C     COSGS: cosine between the proposed step and minus the gradient
      XUPD0 = XUPD
      IF (XUPD .GT. D0 .AND. GNORM(3) .GT. D0) THEN
         COSGS = -DP1EMC / (GNORM(3)*XUPD)
      ELSE
         COSGS = D0
      END IF
      WRITE (LUPRI,'(2(/A,T36,2F18.12),/A,T36,F18.12)')
     *   ' UPDATE STEP LENGTH, MAX STEP',XUPD,XMAX,
     *   ' - CSF AND ORBITAL STEP LENGTHS',XCUPD,XOUPD,
     *   ' - cos(step, -gradient)',COSGS
C
      XSCAL = D1
      IF (XUPD .GT. XMAX) THEN
         WRITE (LUPRI,'(A,T36,F18.12)') ' - STEP REDUCED TO',XMAX
         XSCAL  = XMAX/XUPD
         XUPD   = XMAX
      END IF
      IF (XSCAL .NE. D1) THEN
         DP1EMC = XSCAL * DP1EMC
         CALL DSCAL(NVAR,XSCAL,WRK(KVECT),1)
         BROYIT = .FALSE.
      END IF
C
C     FIND NEW ORBITAL AND CSF PARAMETERS
C
      IF (IPRSTAT.GT.14) THEN
         WRITE(LUSTAT,'(/A)')' STEP VECTOR IN VECT SIRUPD'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KVECT-1+I),I=1,NVAR)
         WRITE(LUSTAT,'(/A)')' REF0, THE CURRENT MC POINT (BEFORE STEP)'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KREF0-1+I),I=1,NVAR)
      END IF
      DO 400 I=1,NVAR
         REF1(I) = WRK(KVECT-1+I) + WRK(KREF0-1+I)
 400  CONTINUE
C
C     Read in reference vector
C
      REWIND(LUIT3)
      CALL READT(LUIT3,NCONF,WRK(KCREF0))
      CALL PCTOC(NCONF,WRK(KCREF0),REF1)
      CALL DCOPY(NCONF,REF1,1,WRK(KCORX),1)
      CALL DCOPY(NWOPT,REF1(1+NCONF),1,WRK(KXKAP),1)
C
C     Save current expansion point
C     890705: disable SIRCNO call, transformation to natural orbitals,
C     which would make update algorithm meaningless.
C
C     CMO1 is updated to new MO coefficients in SIRSAV, based on CMO0.
C     We must therefore restore CMO0 in CMO1 before calling SIRSAV.
C
      CALL DCOPY(NCMOT,WRK(KCMO0),1,CMO1,1)
C
      LSAVE = FLAG(15)
      FLAG(15) = .FALSE.
      CALL SIRSAV('UPDSAVE',CMO1,DUMMY,DUMMY,DUMMY,WRK(KXKAP),
     &            INDXCI,WRK(KCORX),LCORX)
      FLAG(15) = LSAVE
C     CALL SIRSAV(KEYWRD,CMO,IBNDX,REDL,EVEC,XKAP,INDXCI,WRK,LFREE)
C
      TIMITR = SECOND()
      IF (DOTRA) CALL TRACTL(ITRLVL,CMO1,WRK(KCORX),LCORX)
C                CALL TRACTL(ITRLVL,CMO,WRK,LFREE)
      TIMITR = SECOND() - TIMITR
C
      IF (.NOT. BCKSTP) GNOLD = GNORM(3)
      IGRTYP = 0 ! CI vector has changed, recalculate DV and PV
      CALL UPDGRD(IGRTYP,REF1,CMO1,WRK(KDV),WRK(KPV),GRD,EMY,EACTIV,
     *            WRK(KFC),WRK(KFV),WRK(KFQ),
     *            DUMMY,INDXCI,WRK(KCORX),LCORX)
C     Dec 2026 hjaaj: embedding contributions to energy and gradient
      IF (EMBEDDING) THEN
         CALL GRAD_EMBEDDING(REF1,CMO1,INDXCI,WRK(KDV),GRD,ESOLT,
     &                       WRK(KERLM),WRK(KCORX),LCORX)
      ELSE
         ESOLT = D0
      END IF
      CALL GRDINF(GNORM,GRD) ! calculate GNORM and store gradient info for statistics.
C
      EMCOLD = EMCSCF
      EMCSCF = POTNUC + EMY + EACTIV + EDFTY + ESRDFTY + ESOLT
      DEMC   = EMCSCF - EMCOLD
      D1RAT  = DEMC / DP1EMC
C     ratio to second order prediction (assuming H(k) is the inverse
C     Hessian); this is the ratio used in NEO step control (SIROPT)
      RATIO  = D1RAT / (D1 - DP5*XSCAL)
      IF (NCONF .GT. 1) THEN
         WRITE (LUPRI,1010) EMCSCF,KIT
      ELSE
         WRITE (LUPRI,1011) EMCSCF,KIT
      END IF
      IF (P4FLAG(2) .OR. P6FLAG(1)) WRITE (LUPRI,1015) POTNUC,EMY,EACTIV
      WRITE (LUPRI,1020) GNORM(3),GNORM(1),GNORM(2)
 1010 FORMAT(//' Total MCSCF energy       :',F25.15,T60,
     *         '(UPD    ',I3,')')
 1011 FORMAT(//' Total SCF energy         :',F25.15,T60,
     *         '(UPD    ',I3,')')
 1015 FORMAT(//' - Nuclear repulsion      :',F25.15,
     *        /' - Inactive energy        :',F25.15,
     *        /' - Active energy          :',F25.15)
 1020 FORMAT( /' Norm of total gradient   :',F22.12,
     *        /' -    of CI gradient      :',F22.12,
     *        /' -    of orbital gradient :',F22.12)
C
      WRITE (LUPRI,'(/A,F20.15/A,F10.5/A,F10.5)')
     *' First order predicted energy change                   :',DP1EMC,
     *' Ratio between energy change and first order prediction:',D1RAT,
     *' Ratio from approximate second order prediction        :',RATIO
      IF (NCONF .GT. 1) WRITE (LUPRI,'(A,F10.5)')
     *' Norm of wave function in PC representation            :',CSCAL

C     Dec 2026 hjaaj: reset only if also the actual energy change is
C     small; a reliable uphill energy change must give a back step.
      IF (ABS(DP1EMC) .LT. DP1LIM_local*ABS(EMCSCF) .AND.
     &    ABS(DEMC)   .LT. DP1LIM_local*ABS(EMCSCF)) THEN
         D1RAT = D1
         RATIO = D1
         WRITE (LUPRI,'(/A)') ' Both ratios reset to one because'//
     *      ' energy difference unreliable this close to convergence.'
      END IF
C
C     Statistics for this update iteration (before EMCSCF is reset
C     if back step, and before convergence test so the last iteration
C     is included); DINFO(11:15) set in GRDINF.
C
      IINFO(1)  = -KIT ! negative number for update iterations
      DINFO(1)  = EMY
      DINFO(2)  = EACTIV
      DINFO(3)  = EMCSCF
      DINFO(4)  = DP1EMC
      DINFO(5)  = DEMC
      DINFO(6)  = D1RAT
      DINFO(8)  = XUPD
      DINFO(16) = SECOND() - TIMKIT
      DINFO(18) = TIMITR
      WRITE (LUINF) DINFO,IINFO
C
C CHECK IF BACKSTEP
C
      IF (D1RAT .LE. D1RLOW .OR. D1RAT .GE. D1RHGH) THEN
         BCKSTP = .TRUE.
C        Reduce trust radius to STPRED**2 times the rejected step,
C        and once more by STPRED for a very bad ratio.
         XMAX = STPRED*STPRED * MIN(XMAX,XUPD)
         IF (RATIO .lt. -1.0d0) XMAX = STPRED * XMAX ! very bad ratio
         EMCSCF = EMCOLD
         WRITE (LUPRI,'(//A/)')
     &      ' *** BACK STEP -- THIS UPDATE STEP IS REJECTED ***'
      ELSE
         BCKSTP = .FALSE.
C        trust radius update as in NEO (SIROPT), but relative to
C        the length of the step actually taken
         XMAX = MIN(XMAX,XUPD)
         IF (ISTATE .EQ. 1 .AND. .NOT. FLAG(35)) THEN
C        (case 1: ground state optimization)
            IF (RATIO .LT. RATMIN) THEN
               XMAX = STPRED * XMAX
            ELSE IF (RATIO .GT. RATGOD) THEN
               XMAX = MIN(STPMXU,STPINC*XMAX)
               IF (RATIO .GT. RATVGD) XMAX = MIN(STPMXU,STPINC*XMAX)
               IF (XSCAL .GT. D0 .AND. XSCAL .LT. D1) THEN
C              Step was reduced by the trust radius and the ratio is
C              good: extrapolate to the minimum of
C              the parabola along the step through E(0), the slope
C              DP1EMC, and the actual energy change D1RAT*DP1EMC,
C              alpha = 1/(2(1-D1RAT)), at most XEXTRA times the step,
C              and not beyond the proposed step.
                  ALPHA = 0.5D0 / MAX(1.0D-10, D1 - D1RAT)
                  ALPHA = MIN(XEXTRA, ALPHA)
                  XMAX = MAX(XMAX, MIN(STPMXU, XUPD0, ALPHA*XUPD))
               END IF
            END IF
         ELSE
C        (case 2: excited state optimization)
            IF (RATIO .LT. RATMIN .OR. RATIO .GT. (2.0D0-RATMIN)) THEN
               XMAX = STPRED * XMAX
            ELSE IF (RATIO.GT.RATGOD .AND. RATIO.LT.(2.0D0-RATGOD)) THEN
               XMAX = MIN(STPMXU,STPINC*XMAX)
               IF (RATIO .GT. RATVGD .AND. RATIO .LT. (2.0D0-RATVGD))
     &            XMAX = MIN(STPMXU,STPINC*XMAX)
            END IF
         END IF
      END IF
      WRITE (LUPRI,'(/A,F10.5)') ' New trust radius:',XMAX
C
C PRINT GRADIENT, IF REQUESTED
C
      IF (P4FLAG(15) .AND. NCONF.GT.1) THEN
CHJ: in future version maybe CALL PRWF here (and above for CREF)
         PTEST = MAX(1.D-10,GNORM(1)*THRCGR)
         WRITE (LUPRI,3010) KIT, PTEST
         CALL PRVEC(NCONF,GRD,1,-PTEST,200,LUPRI)
         CALL PRMGN(NCONF,GRD,1,12,LUPRI)
#if defined (VAR_OLDCODE) || defined (VAR_SECSEC)
         DO 301 I = 1,NCONF
            GCI = GRD(I)
            IF (ABS(GCI) .GE. PTEST) WRITE (LUPRI,3011) I,GCI
  301    CONTINUE
 3011 FORMAT(I16,F20.10)
#endif
      END IF
      IF (P4FLAG(14)) THEN
         WRITE (LUPRI,3020) KIT
         IF (MPRI4.GT.100) THEN
            PRFAC = 0.0D0
         ELSE IF (MPRI4.GT.10) THEN
            PRFAC = 0.1D0
         ELSE
            PRFAC = 0.2D0
         END IF
         CALL PRKAP (NWOPT,GRD(NCONF+1),PRFAC,LUPRI)
      END IF
 3010 FORMAT(/' Configuration gradient update it.no.',I3,
     *       /' ---------------------------------------'
     *      //' Cutoff for print:',1P,D10.2,
     *      //' Configuration no.           value'
     *       /' -----------------           -----')
 3020 FORMAT(/' Orbital gradient update it.no.',I3,
     *       /' ---------------------------------')
C
      CALL FLSHFO(LUPRI)
C
C TEST FOR CONVERGENCE
C   GNORM(1) = GCI  NORM
C   GNORM(2) = GORB NORM
C   GNORM(3) = GRAD NORM
C
      IF(GNORM(3) .LT. THRGRD) GO TO 8000
      IF(KIT .GE. MAXIT) GO TO 8010
C
C     Restart: save point and gradient in C representation
C     (REF1, GRD may be needed for UPDST1 below)
C
      IF (UPDRST .AND. .NOT. BCKSTP) THEN
         CALL DCOPY(NVAR,REF1,1,WRK(KRSTC),1)
         CALL DCOPY(NVAR,GRD,1,WRK(KRSTG),1)
      END IF
C
C TRANSFORM CSF PART OF GRADIENT AND CSF COEFFICIENTS
C TO PC REPRESENTATION
C
      CALL GCTOPC(NCONF,WRK(KCREF0),REF1,GRD,CSCAL,GSCAL)
C
C PUT ITERATED PARAMETER SET IN REF0 AND STEP INCREMENT IN REF1
C
      IF (BCKSTP) THEN
         CALL DAXPY(NVAR,DM1,WRK(KREF0),1,REF1,1)
      ELSE
         CALL DSWAP(NVAR,WRK(KREF0),1,REF1,1)
         CALL DAXPY(NVAR,DM1,WRK(KREF0),1,REF1,1)
         CALL DSCAL(NVAR,DM1,REF1,1)
      END IF
C
C *** DETERMINE STEP
C
C  A) H0 (inv) * g
C
      CALL UPDH0(LUIT7,WRK(KIBNDX),WRK(KREDI),REF1,GRD,
     *           WRK(KVECT),WRK(KVECQ),WRK(KWRK1),WRK(KWRK2))
C     CALL UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,VECT,VECQ,WRKX,WRK)
C
C
C B1) FIXED HESSIAN ( i.e.  - H0 (inv) * g ) or
C B2) BROYDEN UPDATE
C
      IF ( HESFIX ) THEN
         CALL DSCAL(NVAR,DM1,WRK(KVECT),1)
      ELSE
         CALL UPDQN(LUIT7,KITB,NPAIR0,NVAR,REF1,GRD,WRK(KVECT),
     $              WRK(KVECQ),WRK(KWRK1),WRK(KWRK2),BROYIT,BCKSTP)
C        CALL UPDQN(LUIT7,KIT,NPAIR0,NTVAR,VECK,VECG,VECT,VECQ,
C    *              WRK1,WRK2,BROYIT,BCKSTP)
      END IF
C
      BROYIT = .TRUE.
C
C     Restart if uphill step from accepted point:
C     the current point is the new expansion point.
C     If COSMIN .gt. 0: also restart if cos(step,-gradient) .le. COSMIN,
C     also after a back step (then restart from the accepted point,
C     GRD is g(k-1) after UPDQN).
C
      IF (UPDRST .AND. .NOT. HESFIX .AND.
     &   (COSMIN .GT. D0 .OR. .NOT. BCKSTP)) THEN
         DP1NEW = GSCAL*DDOT(NCONF,GRD,1,WRK(KVECT),1)
     &          + DDOT(NWOPT,GRD(1+NCONF),1,WRK(KVECT+NCONF),1)
         GNRNEW = SQRT( (GSCAL*DNRM2(NCONF,GRD,1))**2
     &                + DNRM2(NWOPT,GRD(1+NCONF),1)**2 )
         XNRNEW = DNRM2(NVAR,WRK(KVECT),1)
         IF (GNRNEW .GT. D0 .AND. XNRNEW .GT. D0) THEN
            COSNEW = -DP1NEW / (GNRNEW*XNRNEW)
         ELSE
            COSNEW = D1
         END IF
         IF (COSNEW .LE. COSMIN) THEN
            NRST = NRST + 1
            WRITE (LUPRI,'(/A,I4,A,1P,D12.3,A,0P,F8.4)')
     &      ' *** Restart no.',NRST,
     &      ' of update, predicted energy change',DP1NEW,
     &      ', cos(step,-gradient)',COSNEW
            IF (BCKSTP) THEN
C              restore orbitals (and integrals) of the accepted point
               WRITE (LUPRI,'(A)')
     &         '     (restart from accepted point after back step)'
               CALL DCOPY(NWOPT,WRK(KREF0+NCONF),1,WRK(KXKAP),1)
               CALL DCOPY(NCONF,WRK(KRSTC),1,WRK(KCORX),1)
               CALL DCOPY(NCMOT,WRK(KCMO0),1,CMO1,1)
               LSAVE = FLAG(15)
               FLAG(15) = .FALSE.
               CALL SIRSAV('UPDSAVE',CMO1,DUMMY,DUMMY,DUMMY,WRK(KXKAP),
     &                     INDXCI,WRK(KCORX),LCORX)
               FLAG(15) = LSAVE
               IF (DOTRA) CALL TRACTL(ITRLVL,CMO1,WRK(KCORX),LCORX)
            END IF
C           Dec 2026 hjaaj: stagnation test for *UPDATE after NEO
C           (not for .1STORDER, there is no NEO to return to):
C           if the gradient norm at this restart point is more than
C           RSTSTG times the gradient norm two restarts ago, then
C           the update is stuck in a cycle of restarts (rsp_dckerr:
C           restart every second iteration, uphill SR1 steps, the
C           gradient norm decreased only 5 percent per cycle).
C           Exit with the current (accepted) point and let SIROPT
C           continue with NEO iterations.
            IF (BCKSTP) THEN
               GRSTN = GNOLD
            ELSE
               GRSTN = GNORM(3)
            END IF
            IF (.NOT. FIRST1 .AND. NRST .GE. 3 .AND.
     &          GRSTN .GT. RSTSTG*GRST2) THEN
               WRITE (LUPRI,'(/A,1P,D10.2,A,D10.2,A)')
     &         ' *** Update stagnates: gradient norm',GRSTN,
     &         ' at this restart,',GRST2,' two restarts ago.'
               CALL DCOPY(NVAR,WRK(KRSTC),1,REF1,1)
               GO TO 8020
            END IF
            GRST2 = GRST1
            GRST1 = GRSTN
            IF (RSTNO) THEN
C              transform CMO1 and CI vector to natural orbitals
               CALL DZERO(WRK(KXKAP),NWOPT)
               CALL DCOPY(NCONF,WRK(KRSTC),1,WRK(KCORX),1)
               LSAVE = FLAG(15)
               FLAG(15) = .TRUE.
               CALL SIRSAV('UPDSAVE',CMO1,DUMMY,DUMMY,DUMMY,WRK(KXKAP),
     &                     INDXCI,WRK(KCORX),LCORX)
               FLAG(15) = LSAVE
               IF (NCONF .GT. 1) THEN
                  REWIND LUIT1
                  CALL MOLLAB('STARTVEC',LUIT1,LUPRI)
                  CALL READT(LUIT1,NCONF,WRK(KRSTC))
               END IF
               IF (DOTRA) CALL TRACTL(ITRLVL,CMO1,WRK(KCORX),LCORX)
            END IF
            IF (RSTDIA) THEN
C              fresh gradient and Hessian diagonal (on LUIT2)
               KFCAC = KCORX
               KH2AC = KFCAC + 2*NNASHX
               KWG   = KH2AC + NNASHX*NNASHX
               LWG   = LFREE - KWG
               IF (LWG .LE. 0) CALL ERRWRK('SIRUPD restart',KWG,LFREE)
C              Dec 2026 hjaaj: the exact orbital Hessian diagonal
C              (.EXACTDIAGONAL, FLAG(12)) needs more MO integrals than
C              the level 0 transformation in update iterations; use
C              the Fock type diagonal at restart (NXTH2M error before).
               LSAVE = FLAG(12)
               FLAG(12) = .FALSE.
               CALL GRAD(WRK(KRSTC),CMO1,INDXCI,WRK(KDV),WRK(KPV),
     &                   WRK(KFC),WRK(KFV),WRK(KFQ),WRK(KFCAC),
     &                   WRK(KH2AC),WRK(KRSTG),EMY,EACTIV,.FALSE.,
     &                   WRK(KWG),LWG)
               FLAG(12) = LSAVE
               IF (EMBEDDING) CALL GRAD_EMBEDDING(WRK(KRSTC),CMO1,
     &            INDXCI,WRK(KDV),WRK(KRSTG),ESOLT,WRK(KERLM),
     &            WRK(KWG),LWG)
               EACTST = EACTIV
            END IF
            CALL DCOPY(NCMOT,CMO1,1,WRK(KCMO0),1)
            CALL DCOPY(NVAR,WRK(KRSTC),1,REF1,1)
            CALL DCOPY(NVAR,WRK(KRSTG),1,GRD,1)
            CALL UPDST1(LUIT7,WRK(KREDI),WRK(KIBNDX),WRK(KREF0),
     $           REF1,GRD,EACTST,WRK(KVECT),WRK(KVECQ),
     $           WRK(KWRK1),WRK(KWRK2),CSCAL,GSCAL)
            KITB   = 0
            NPAIR0 = 0
            BROYIT = .FALSE.
         END IF
      END IF
      TIMKIT = SECOND() - TIMKIT
      WRITE (LUPRI,'(/A,T40,F12.2)')
     &   ' CPU time for this update iteration:',TIMKIT
C
      GO TO 500
C
 8000 CONTINUE
      IF (NCONF .GT. 1) THEN
         WRITE(LUPRI,7000) KIT,GNORM(3)
      ELSE
         WRITE(LUPRI,7001) KIT,GNORM(3)
      END IF
C     (first line without numbers, for test filters)
 7000 FORMAT(/' First order MCSCF optimization converged.',
     &       /' MCSCF has converged in ',I0,' update iterations,',
     &        ' norm of gradient is = ',1P,D10.3)
 7001 FORMAT(/' First order SCF optimization converged.',
     &       /' SCF has converged in ',I0,' update iterations,',
     &        ' norm of gradient is = ',1P,D10.3)
      ICONV = 1
      GO TO 9000
C
C
 8010 CONTINUE
      NWARN = NWARN + 1
      IF (NCONF .GT. 1) THEN
         WRITE(LUPRI,7010) MAXIT,GNORM(3)
      ELSE
         WRITE(LUPRI,7011) MAXIT,GNORM(3)
      END IF
 7010 FORMAT(/' **WARNING**  MCSCF did not converge in ',I0,
     &        ' update iterations, norm of gradient is = ',1P,D10.3)
 7011 FORMAT(/' **WARNING**  SCF did not converge in ',I0,
     &        ' update iterations, norm of gradient is = ',1P,D10.3)
      ICONV = 0
C
C     Dec 2026 hjaaj: stagnation of update, return to NEO (ICONV = -1)
C
 8020 CONTINUE
      WRITE (LUPRI,'(/A,I0,A/A)')
     &   ' Update iterations stopped after ',KIT,
     &   ' iterations because of stagnation,',
     &   ' the optimization continues with NEO iterations.'
      ICONV = -1
C
C
C
 9000 CONTINUE
      CALL GPCLOSE(LUIT7,'DELETE') ! delete Broyden information

! Nov 2026 hjaaj: save the final values, and do now a transformation to
!  natural or canonical orbitals (unless .NOTRACI), because we have now finished update iterations.
      if (nwopt .gt. 0) call dzero(wrk(kXKAP),NWOPT) ! no orbital rotation
      if (nconf .gt. 0) call dcopy(NCONF,REF1,1,WRK(KCORX),1) ! restore CREF in WRK(KCORX)
      CALL SIRSAV('UPDSAVE',CMO1,DUMMY,DUMMY,DUMMY,WRK(KXKAP),
     &            INDXCI,WRK(KCORX),LCORX)

      TIMUPD = SECOND() - TIMUPD
      WRITE (LUPRI,'(/A,T40,F12.2)')
     *    ' Total time for update: ',TIMUPD
      CALL QEXIT('SIRUPD')
      RETURN
C
C     End of SIRUPD.
C
      END
C  /* Deck updst */
      SUBROUTINE UPDST(LUIT7,REDINV,IBNDX,REF0,CMO,VECK,VECG,
     *                 VECT,VECQ,G0,VECX,CSCAL,GSCAL)
C
C THIS ROUTINE ASSUME THAT A LOCAL SECOND ORDER ITERATION IS CARRIED OUT
C
C ITERATION POINT ZERO IS THE EXPANSION POINT
C ITERATION POINT ONE  IS THE POINT THAT RESULT FROM CARRYING OUT THE
C                      SECOND ORDER ITERATION
C
C AS APPROXIMATE INVERSE HESSIAN IS USED THE INVERSE REDUCED HESSIAN
C AT IT POINT ZERO TO WHICH IS ADDED THE INVERSE DIAGONAL HESSIAN.
C THE INVERSE DIAGONAL HESSIAN IS PROJECTED FOR REFERENCE COMPONENT
C AND COMPONENTS CONTAINED IN REDUCED HESSIAN.
C
C PURPOSE:
C   1)CONSTRUCT INFORMATION WHICH ARE REQUIRED TO START UPDATE
C   2)PUT T AND Q VECTORS ON LUIT3 AND LUIT5
C   3)RETURN STEP VECTOR IN VECT .GIVES ITERATION POINT TWO WHEN
C     ADDED TO PC PARAMETERS AT ITERATION POINT 2
C
#include "implicit.h"
#include "priunit.h"
C
      DIMENSION REDINV(*),IBNDX(*),REF0(*),CMO(*)
      DIMENSION VECK(*),VECG(*),VECT(*),VECQ(*),VECX(*),G0(*)
      PARAMETER ( D0=0.0D0 , D1=1.0D0, D2=2.0D0, DM1=-1.0D0)
#include "dummy.h"
C
C  INFINP : FLAG(*)
C  INFTAP : LUIT1,?
C
#include "maxorb.h"
#include "infinp.h"
#include "inftap.h"
#include "infvar.h"
#include "inforb.h"
C
C
      LOGICAL HESFIX
C
C
      HESFIX = FLAG(56)
C
C READ IN MOLECULAR ORBITALS AT EXPANSION POINT (KAPPA=0)
C
      REWIND LUIT1
      CALL MOLLAB('OLDORB  ',LUIT1,lupri)
      CALL READT(LUIT1,NCMOT,CMO)
C
C READ IN KAPPA VECTOR WHICH REPRESENT THE NEW EXPANSION
C
      IF (NWOPT.GT.0)THEN
         CALL MOLLAB('ROTKAPPA',LUIT1,lupri)
         CALL READT(LUIT1,NWOPT,VECK(1+NCONF))
      END IF
C
C READ IN CSF COEFFICIENTS AT EXPANSION POINT (KAPPA=0)
C
C
      REWIND LUIT3
      IF (NCONF.GT.1) THEN
         CALL READT(LUIT3,NCONF,REF0)
      ELSE
         REF0(1) = D1
      END IF
C
C READ IN GRADIENT AT EXPANSION POINT IN VECT
C
      REWIND LUIT5
      IF (NCONF .GT. 1) THEN
         CALL READT(LUIT5,NCONF,VECT)
      ELSE
         VECT(1) = D0
      END IF
      IF (NWOPT .GT. 0) CALL READT(LUIT5,NWOPT,VECT(1+NCONF))
C
C
C TRANSFORM CSF COEFFICIENTS AND GRADIENT AT ITERATION POINT ONE
C TO PC REPRESENTATION
C
      IF (NCONF.GT.1) THEN
         CALL GCTOPC(NCONF,REF0,VECK,VECG,CSCAL,GSCAL)
      ELSE
         REF0(1) = D0
         VECK(1) = D0
         VECG(1) = D0
      END IF
C
C CONSTRUCT INFORMATION WHICH ARE REQUIRED BEFORE UPDATE CAN BE STARTED
C
C
      CALL UPDINI(LUIT7,REDINV,IBNDX,G0,VECX,.FALSE.,DUMMY,VECG)
C     CALL UPDINI(LUIT7,REDINV,IBNDX,G0,WRK,FIRST1,EACT0,VECG)
C
C CONSTRUCT T AND Q VECTORS AND WRITE ON LUIT3 AND LUIT5
C
C IF (FIXED HESSIAN)  step = - H0(inv) * g(1)
C
C ELSE                t(1) = H0(inv) * ( g(1) - g(0) )
C                     g(1) is saved in REF0, g(0) was saved in VECT.
C
      IF (.NOT.HESFIX) THEN
         CALL DCOPY(NVAR,VECG,1,REF0,1)
         CALL DAXPY(NVAR,DM1,VECT,1,VECG,1)
      END IF
      CALL UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,VECT,VECQ,G0,VECX)
C     CALL UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,VECT,VECQ,WRKX,WRK)
C
      IF (HESFIX) THEN
         CALL DSCAL(NVAR,DM1,VECT,1)
         GO TO 725
      END IF
C
C PUT GRADIENT AND PARAMETERS AT NEW POINT IN VECG AND REF0
C
      XQNOR = D1/DDOT(NVAR,VECT,1,VECK,1)
      CALL DSCAL(NVAR,XQNOR,VECQ,1)
      CALL DAXPY(NVAR,DM1,VECK,1,VECT,1)
      CALL WRITT(LUIT3,NVAR,VECT)
      CALL WRITT(LUIT5,NVAR,VECQ)
      IF (IPRSTAT .GT. 11) THEN
         WRITE(LUSTAT,'(/A)')' UPDST: VECT 1 WRITTEN ON LUIT3'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NVAR)
         WRITE(LUSTAT,'(/A)')' UPDST: VECQ 1 WRITTEN ON LUIT5'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NVAR)
      END IF
C
C FIND UPDQN STEP AND WRITE STEP AS SECOND RECORD ON LUIT7
C
      CALL DCOPY(NVAR,REF0,1,VECG,1)
      XQG = DDOT(NVAR,VECQ,1,VECG,1)
      IF (IPRSTAT.GE.8) WRITE (LUSTAT,'(/A,F15.8)') ' < Q1 / F1 > =',XQG
      CALL DSCAL(NVAR,XQG,VECT,1)
      CALL UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,REF0,VECQ,G0,VECX)
      CALL DAXPY(NVAR,DM1,REF0,1,VECT,1)
      REWIND(LUIT7)
      READ  (LUIT7)
      CALL WRITT(LUIT7,NVAR,VECT)
      CALL WRITT(LUIT7,NVAR,VECG)
      IF (IPRSTAT .GT. 11) THEN
         WRITE(LUSTAT,'(/A)')' UPDST: STEP VECTOR 1 WRITTEN ON LUIT7'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NVAR)
      END IF
C
C     STEP VECTOR IS IN VECK IN PC REPRESENTATION
C     ( AT EXPANSION POINT KAPPA AND PC COMPONENTS ARE ZERO )
C     COPY COEFFICIENTS AT NEW ITERATION POINT TO REF0
C
 725  CONTINUE
      CALL DCOPY(NVAR,VECK,1,REF0,1)
C
      RETURN
C     End of UPDST.
      END
C  /* Deck updst1 */
      SUBROUTINE UPDST1(LUIT7,REDINV,IBNDX,REF0,CREF,VECG,EACT,
     &                  VECT,VECQ,G0,VECX,CSCAL,GSCAL)
C
C Nov 2026 hjaaj
C
C PURPOSE:
C   Start first order (Broyden update) MCSCF optimization from the
C   current point, without a previous second order NEO iteration.
C   (UPDST assumes a NEO iteration has been carried out.)
C
C   The current point is the expansion point, thus the PC and kappa
C   parameters are zero.  The approximate inverse Hessian H0 is the
C   inverse diagonal Hessian with the reference vector projected out;
C   CREF is the only "reduced space" vector.
C
C INPUT:
C   CREF  : CI vector at the current point
C   VECG  : gradient at the current point (C representation)
C   EACT  : active energy at the current point
C   GRAD must have written the diagonal Hessian to LUIT2
C
C OUTPUT:
C   REF0  : zero (current point in PC representation)
C   VECG  : gradient in PC representation
C   VECT  : first step, - H0(inv) g
C   CREF  : destroyed (the CI part is zero in PC representation)
C   LUIT3 : CREF;  LUIT5 : H0(diag inv) CREF;  NREDL = 1
C   LUIT7 : H0(diag inv), the step, and the gradient
C
#include "implicit.h"
#include "priunit.h"
C
      DIMENSION REDINV(*),IBNDX(*),REF0(*),CREF(*)
      DIMENSION VECG(*),VECT(*),VECQ(*),VECX(*),G0(*)
C
#include "ibndxdef.h"
#include "maxorb.h"
#include "infopt.h"
#include "inftap.h"
#include "infvar.h"
C
C     CREF is the reference vector in the projections (UPDH0, GCTOPC)
C
      REWIND LUIT3
      CALL WRITT(LUIT3,NCONF,CREF)
      NREDL    = 1
      IBNDX(1) = JBCNDX
C
C     Gradient to PC representation (VECX is scratch here)
C
      CALL DCOPY(NCONF,CREF,1,VECX,1)
      CALL GCTOPC(NCONF,VECX,CREF,VECG,CSCAL,GSCAL)
C
C     H0(diag inv) on LUIT7, H0(diag inv) CREF on LUIT5,
C     and < CREF | H0(diag inv) | CREF > in REDINV
C
      CALL UPDINI(LUIT7,REDINV,IBNDX,G0,VECX,.TRUE.,EACT,VECG)
C     CALL UPDINI(LUIT7,REDINV,IBNDX,G0,WRK,FIRST1,EACT0,VECG)
C
C     First step = - H0(inv) g  (REF0 is zero step, VECQ not used)
C
      CALL DZERO(REF0,NVAR)
      CALL UPDH0(LUIT7,IBNDX,REDINV,REF0,VECG,VECT,VECQ,G0,VECX)
C     CALL UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,VECT,VECQ,WRKX,WRK)
      CALL DSCAL(NVAR,-1.0D0,VECT,1)
C
C     Step as second and gradient as third record on LUIT7 (for UPDQN)
C
      REWIND(LUIT7)
      READ  (LUIT7)
      CALL WRITT(LUIT7,NVAR,VECT)
      CALL WRITT(LUIT7,NVAR,VECG)
      IF (IPRSTAT .GT. 11) THEN
         WRITE(LUSTAT,'(/A)')' UPDST1: STEP VECTOR 1 WRITTEN ON LUIT7'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NVAR)
      END IF
      RETURN
C     End of UPDST1.
      END
C  /* Deck updh0 */
      SUBROUTINE UPDH0(LUIT7,IBNDX,REDINV,VECK,VECG,VECT,VECQ,WRKX,WRK)
C
C PURPOSE:
C   MULTIPLY ZEROTH ORDER APPROXIMATION TO THE INVERSE HESSIAN
C   ONTO VECG (RETURNED IN VECT) AND ONTO VECK (RETURNED IN VECQ)
C
#include "implicit.h"
#include "priunit.h"
C
      DIMENSION IBNDX(*),REDINV(NREDL,*),VECK(*),VECG(*),VECT(*),VECQ(*)
      DIMENSION WRKX(*),WRK(*)
C
#include "ibndxdef.h"
#include "infopt.h"
#include "infvar.h"
#include "inftap.h"
C
C     DEFINE WORK SPACE
C
      KYVECG=1
      KYVECK=KYVECG+NREDL
      KRVECG=KYVECK+NREDL
      KRVECK=KRVECG+NREDL
C
C     MULTIPLY VECG AND VECK ON VECTORS ON LUIT3
C
      REWIND(LUIT3)
      DO 1000 I=1,NREDL
         IF (IBNDX(I).EQ.JBONDX) THEN
            NTOT=NWOPT
            IOFF=NCONF+1
         ELSE
            NTOT=NCONF
            IOFF=1
         END IF
         CALL READT(LUIT3,NTOT,WRKX)
         WRK(KYVECG-1+I)=DDOT(NTOT,VECG(IOFF),1,WRKX,1)
         WRK(KYVECK-1+I)=DDOT(NTOT,VECK(IOFF),1,WRKX,1)
 1000 CONTINUE
C
C     MULTIPLY REDINV ON YVECG AND YVECK
C     (we have used YVECK (RVECK) follows YVECG (RVECG) in core)
C
      CALL DGEMM('N','N',NREDL,2,NREDL,1.D0,
     &           REDINV,NREDL,
     &           WRK(KYVECG),NREDL,0.D0,
     &           WRK(KRVECG),NREDL)
      IF (IPRSTAT .GE. 10) THEN
         WRITE(LUSTAT,'(/A)')' (UPDH0) YVECG'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KYVECG-1+I),I=1,NREDL)
         WRITE(LUSTAT,'(/A)')' YVECK'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KYVECK-1+I),I=1,NREDL)
         WRITE(LUSTAT,'(/A)')' RVECG'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KRVECG-1+I),I=1,NREDL)
         WRITE(LUSTAT,'(/A)')' RVECK'
         WRITE(LUSTAT,'(1X,5F15.8)')(WRK(KRVECK-1+I),I=1,NREDL)
      END IF
C
C READ IN DIAGONAL INVERSE HESSIAN
C
      REWIND(LUIT7)
      CALL READT(LUIT7,NVAR,WRKX)
C
C MULTIPLY ZEROTH ORDER INVERSE HESSIAN MULTIPLIED ON VECG (RETURNED
C IN VECT) AND ON VECK (RETURNED IN VECQ)
C
      DO 1030 I=1,NVAR
         VECT(I)=VECG(I)*WRKX(I)
         VECQ(I)=VECK(I)*WRKX(I)
 1030 CONTINUE
      IF (IPRSTAT .GT. 15) THEN
         WRITE(LUSTAT,'(/A)')' T VECTOR AFTER DIAGONAL INVERSE HESSIAN'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NVAR)
         WRITE(LUSTAT,'(/A)')' Q VECTOR AFTER DIAGONAL INVERSE HESSIAN'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NVAR)
      END IF
      REWIND LUIT3
      REWIND LUIT5
      DO 1040 I=1,NREDL
         IF (IBNDX(I).EQ.JBONDX )THEN
            NTOT=NWOPT
            IOFF=NCONF+1
         ELSE
            NTOT=NCONF
            IOFF=1
         END IF
         CALL READT(LUIT5,NTOT,WRKX)
         CALL DAXPY(NTOT,-WRK(KYVECG-1+I),WRKX,1,VECT(IOFF),1)
         CALL DAXPY(NTOT,-WRK(KYVECK-1+I),WRKX,1,VECQ(IOFF),1)
         FACT=WRK(KRVECG-1+I)-DDOT(NTOT,WRKX,1,VECG(IOFF),1)
         FACQ=WRK(KRVECK-1+I)-DDOT(NTOT,WRKX,1,VECK(IOFF),1)
         CALL READT(LUIT3,NTOT,WRKX)
         CALL DAXPY(NTOT,FACT,WRKX,1,VECT(IOFF),1)
         CALL DAXPY(NTOT,FACQ,WRKX,1,VECQ(IOFF),1)
 1040 CONTINUE
      IF (IPRSTAT .GT. 14) THEN
         WRITE(LUSTAT,'(/A)')' T VECTOR AFTER UPDH0'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECT(I),I=1,NVAR)
         WRITE(LUSTAT,'(/A)')' Q VECTOR AFTER UPDH0'
         WRITE(LUSTAT,'(1X,5F15.8)')(VECQ(I),I=1,NVAR)
      END IF
      RETURN
C     End of UPDH0.
      END
C  /* Deck updini */
      SUBROUTINE UPDINI(LUIT7,REDINV,IBNDX,G0,WRK,FIRST1,EACT0,VECG)
C
C 17-Oct-1985 PJ
C Nov 2026 hjaaj: FIRST1 for start of first order optimization (UPDST1):
C    NREDL = 1 (CREF on LUIT3) and active energy EACT0 from input
C    instead of reduced Hessian and RESTART information on LUIT1.
C
C PURPOSE:
C  1) STORE THE INVERSE DIAGONAL HESSIAN AS FIRST RECORD ON LUIT7
C  2) STORE THE INVERSE DIAGONAL HESSIAN MULTIPLIED WITH THE TRIAL
C     VECTORS ON LUIT3  ON LUIT5
C  3) ADD TO INVERSE REDUCED HESSIAN THE INVERSE DIAGONAL
C     HESSIAN
C
#include "implicit.h"
#include "priunit.h"
C
      DIMENSION REDINV(*),IBNDX(*),G0(*),WRK(*),VECG(*)
      LOGICAL   FIRST1
      CHARACTER*40 ENVVAL
C
#include "ibndxdef.h"
C
      PARAMETER ( D0=0.0D0 , D1=1.0D0 ,D2=2.0D0 )
      PARAMETER ( DTEST=1.0D-3, DPOSMN=0.1D0 )
C
C   INFINP : FLAG(*)
C   INFTAP : LUIT1,?
C   pcmlog.h, gnrinf.h : PCM, QM3
C
#include "maxorb.h"
#include "infinp.h"
#include "infvar.h"
#include "infopt.h"
#include "inftap.h"
#include "pcmlog.h"
#include "gnrinf.h"
C
C
      LOGICAL HESIVD
      CHARACTER*8 TABLE(3)
C
C --  data:
C
      DATA TABLE/'xxxxxxxx','RESTART ','LREDUCED'/
C
C
      HESIVD = FLAG(57)
      IF (FIRST1) THEN
         NREDL = 1
         EACT  = EACT0
         GO TO 525
      END IF
C
C     RECOVER REDUCED (PROJECTED) HESSIAN FROM PREVIOUS MACRO ITERATION
C
      REWIND LUIT1
      CALL MOLLAB(TABLE(2),LUIT1,lupri)
      IF (HESIVD) THEN
         NREDL = 1
         READ (LUIT1)
      ELSE
         READ (LUIT1) DUM,DUM,DUM,DUM,DUM,IDUM,
     *                MREDL,(IBNDX(I),I=1,MREDL)
         IF (MREDL.NE.NREDL) THEN
            WRITE (LUSTAT,'(/1X,A,2I5/1X,A)')
     *      'UPDINI: NREDL on LUIT1 inconsistent with NREDL in common:',
     *      MREDL,NREDL,
     *      '--> INVERSE DIAGONAL USED AS APPROXIMATE INVERSE HESSIAN.'
C           CALL QTRACE(LUSTAT)
C           CALL QUIT('***ERROR*** UPDINI: NREDL on LUIT1 inconsistent')
            NREDL = 1
         END IF
      END IF
      NNREDL=NREDL*(NREDL+1)/2
      READ (LUIT1) DUM,EACT
      IF (IPRSTAT .GE. 5)
     *   WRITE (LUSTAT,'(/A,F25.15)') ' UPDINI: Active energy:',EACT
      IF (HESIVD) GO TO 525
      CALL MOLLAB(TABLE(3),LUIT1,lupri)
      CALL READT(LUIT1,NNREDL,WRK(1))
      IF (IPRSTAT .GE. 8) THEN
         WRITE (LUSTAT,*) 'Reduced L matrix, dimension ',NREDL
         CALL OUTPAK(WRK,NREDL,1,LUSTAT)
      END IF
C
C     PACK REDUCED HESSIAN IN TWO DIMENSIONAL ARRAY
C     (PROJECT REFERENCE VECTOR OUT)
C
      IJ=0
      DO 500 I=1,NREDL
         DO 501 J=1,I
            IJ=IJ+1
            KIJ=(I-1)*NREDL+J
            KJI=(J-1)*NREDL+I
            REDINV(KIJ)=WRK(IJ)
            REDINV(KJI)=WRK(IJ)
 501     CONTINUE
         REDINV((I-1)*NREDL+1)=D0
         REDINV(I)=D0
 500  CONTINUE
      REDINV(1)=D1
      IF (IPRSTAT .GE. 10) THEN
         WRITE(LUSTAT,'(/A)')' REDUCED HESSIAN REF0 PROJECTED OUT'
         CALL OUTPUT(REDINV,1,NREDL,1,NREDL,NREDL,NREDL,1,LUSTAT)
      END IF
C
C     INVERS OF REDUCED HESSIAN
C
      CALL DGEINV(NREDL,REDINV,REDINV,WRK(1),WRK(1+NREDL),INFO)
      IF (INFO .NE. 0) THEN
         WRITE (LUSTAT,'(//A/T6,A,I5/T6,A/)') ' *** ERROR (UPDINI) ***',
     *      ' Reduced Hessian singular, INFO from DGEINV =',INFO,
     *      ' Only diagonal elements used for H0.'
         NREDL = 1
      END IF
 525  CONTINUE
      REDINV(1)=D0
      IF (IPRSTAT .GE. 10) THEN
         WRITE(LUSTAT,'(/A)')
     *      ' REDUCED INVERSE HESSIAN, REF0 PROJECTED OUT'
         CALL OUTPUT(REDINV,1,NREDL,1,NREDL,NREDL,NREDL,1,LUSTAT)
      END IF
C
C     READ IN DIAGONAL L-MATRIX (ACTIVE ENERGY IS NOT SUBTRACTED)
C
      REWIND LUIT2
      IF (NWOPT.GT.0) THEN
         CALL MOLLAB('ORBDIAG ',LUIT2,lupri)
         CALL READT(LUIT2,NWOPT,G0(NCONF+1))
      END IF
      IF (NCONF.GT.1)THEN
         CALL MOLLAB('CIDIAG2 ',LUIT2,lupri)
         CALL READT(LUIT2,NCONF,G0(1))
      ELSE
         G0(1) = D0
      END IF
C
C     Dec 2026 hjaaj: add embedding contributions to the Hessian
C     diagonal (label SOLVDIAG on LUIT2, written in GRAD_EMBEDDING).
C     CI part: half is added, because G0(1:NCONF) is half the
C     CI Hessian diagonal plus EACT (see DO 1025 below), as in SIRPHP.
C     Orbital part: as in SIRNEO.
C
      IF (EMBEDDING) THEN
         REWIND LUIT2
         CALL MOLLAB('SOLVDIAG',LUIT2,lupri)
         IF (NCONF .GT. 1) THEN
            CALL READT(LUIT2,NCONF,WRK)
            CALL DAXPY(NCONF,0.5D0,WRK,1,G0(1),1)
         END IF
         IF (NWOPT .GT. 0) THEN
            CALL READT(LUIT2,NWOPT,WRK)
            CALL DAXPY(NWOPT,D1,WRK,1,G0(NCONF+1),1)
         END IF
      END IF
      IF (IPRSTAT .GT. 12) THEN
         WRITE(LUSTAT,'(/A)') ' Diagonal L matrix'
         WRITE(LUSTAT,'(1X,5F15.8)')(G0(I),I=1,NVAR)
      END IF
C PHPMAERKE : Oct90/hjaaj: implement PHP here ?

#if SIRUPD_DEBUG > 0
! This section contains environment options for experimental testing of
! modifications of the first-order algorithm

C     Dec 2026 hjaaj, EXPERIMENTAL: level shift of the H0 diagonal at
C     the start of first order optimization (FIRST1, from UPDST1),
C     in the spirit of restricted step in NEO: the shift makes all
C     diagonal elements at least DPOSMN, and it is increased further
C     (bisection) until the first step -(D + SHIFT)**(-1) g has length
C     at most STPMX.  The CI element of the dominant reference CSF is
C     excluded.  STPMX from environment variable DALTON_UPD_STPMX
C     (not set or zero: no level shift).
C
      STPMX = D0
      IF (FIRST1) THEN
         CALL GET_ENVIRONMENT_VARIABLE('DALTON_UPD_STPMX',ENVVAL,
     &                                 STATUS=ISTAT)
         IF (ISTAT .EQ. 0) READ (ENVVAL,*) STPMX
      END IF
      IF (STPMX .GT. D0) THEN
         REWIND LUIT3
         CALL READT(LUIT3,NCONF,WRK)
         IREF = IDAMAX(NCONF,WRK,1)
         DMIN = 1.0D10
         DO J = 1,NVAR
            IF (J .LE. NCONF) THEN
               WRK(J) = (G0(J)-EACT)*D2
            ELSE
               WRK(J) = G0(J)
            END IF
            IF (J .NE. IREF) DMIN = MIN(DMIN,WRK(J))
         END DO
         WRK(IREF) = 1.0D10
         SHIFT = MAX(D0, DPOSMN - DMIN)
         STP0  = UPDSLN(NVAR,WRK,VECG,D0)
         STP   = UPDSLN(NVAR,WRK,VECG,SHIFT)
         IF (STP .GT. STPMX) THEN
            SHLOW = SHIFT
            SHHGH = SHIFT + DNRM2(NVAR,VECG,1)/STPMX + DPOSMN
            DO ITBIS = 1,100
               SHIFT = 0.5D0*(SHLOW+SHHGH)
               STP   = UPDSLN(NVAR,WRK,VECG,SHIFT)
               IF (STP .GT. STPMX) THEN
                  SHLOW = SHIFT
               ELSE
                  SHHGH = SHIFT
               END IF
               IF (SHHGH-SHLOW .LT. 1.0D-10*SHHGH) EXIT
            END DO
            SHIFT = SHHGH
            STP   = UPDSLN(NVAR,WRK,VECG,SHIFT)
         END IF
         WRITE (LUPRI,'(/A,F10.5/A,F15.8/A,F15.8/A,2F15.8)')
     &   ' UPDINI: level shift of H0 for max. first step',STPMX,
     &   '   lowest diagonal element (ref. CSF excluded)',DMIN,
     &   '   level shift                                ',SHIFT,
     &   '   step length without and with level shift   ',STP0,STP
         DO J = 1,NCONF
            G0(J) = G0(J) + 0.5D0*SHIFT
         END DO
         DO J = NCONF+1,NVAR
            G0(J) = G0(J) + SHIFT
         END DO
      END IF
#endif
C
C     CONSTRUCT INVERSE DIAGONAL HESSIAN AND STORE ON LUIT7
CPHPMAERKE: PHP could be used here 901028/hjaaj
C
      DO 1025 J=1,NCONF
         D=(G0(J)-EACT)*D2
         IF (ABS(D).LT.DTEST) THEN
            G0(J)=D1/SIGN(DTEST,D)
         ELSE
            G0(J)=D1/D
         END IF
 1025 CONTINUE
C     Dec 2026 hjaaj: a floor of 0.05 (instead of DTEST) for the
C     orbital diagonal elements, to limit the steps along flat
C     inactive-active / active-secondary directions (extreme active
C     occupations), was tested: clearly worse, e.g. for MC-srDFT with
C     .1STORDER (rsp_srdft_fermi_medium 7 -> 29 iterations,
C     energy_srpbe_nevpt2 and pemcsrdft not converged).
      DO 1026 J=(1+NCONF),NVAR
         D=G0(J)
         IF (ABS(D).LT.DTEST) THEN
            G0(J)=D1/SIGN(DTEST,D)
         ELSE
            G0(J)=D1/D
         END IF
 1026 CONTINUE
      IF (IPRSTAT .GT. 11) THEN
         WRITE(LUSTAT,'(/A)')'DIAGONAL INVERSE  HESSIAN'
         WRITE(LUSTAT,'(1X,5F15.8)')(G0(I),I=1,NVAR)
      END IF
      REWIND LUIT7
      CALL WRITT(LUIT7,NVAR,G0)
C
C     LUIT5 IS USED TO SAVE INVERSE DIAGONAL HESSIAN MULTIPLIED BY
C     THE TRIAL VECTORS STORED ON LUIT3
C     VECTORS ON LUIT3 DENOTED Y
C     VECTORS ON LUIT5 DENOTED X
C
      REWIND LUIT3
      REWIND LUIT5
      DO 1000 I=1,NREDL
         IF (IBNDX(I).EQ.JBONDX) THEN
            NTOT=NWOPT
            IOFF=NCONF
         ELSE
            NTOT=NCONF
            IOFF=0
         END IF
         CALL READT(LUIT3,NTOT,WRK(1))
         DO 1010 J=1,NTOT
            WRK(J)=WRK(J)*G0(IOFF+J)
 1010    CONTINUE
         CALL WRITT(LUIT5,NTOT,WRK(1))
 1000 CONTINUE
C
C     ADD <X(I)/Y(J)> CONTRIBUTION TO INVERSE REDUCED HESSIAN
C     (i.e. to REDINV(I,J))
C
      REWIND LUIT3
      DO 1030 I=1,NREDL
         IF (IBNDX(I).EQ.JBONDX) THEN
            NTOT=NWOPT
         ELSE
            NTOT=NCONF
         END IF
         CALL READT(LUIT3,NTOT,WRK)
         REWIND LUIT5
         DO 1040 J=1,I
            IF (IBNDX(I).EQ.IBNDX(J)) THEN
               CALL READT(LUIT5,NTOT,G0)
               IJ=(J-1)*NREDL+I
               JI=(I-1)*NREDL+J
               REDINV(JI)=REDINV(JI)+DDOT(NTOT,WRK(1),1,G0,1)
               REDINV(IJ)=REDINV(JI)
            ELSE
               READ(LUIT5)
            END IF
 1040    CONTINUE
 1030 CONTINUE
      IF (IPRSTAT .GE. 10) THEN
         WRITE(LUSTAT,'(/A)')
     *      ' REDUCED INVERSE HESSIAN WITH YX CONTRIBUTION ADDED'
         CALL OUTPUT(REDINV,1,NREDL,1,NREDL,NREDL,NREDL,1,LUSTAT)
      END IF
      RETURN
C     End of UPDINI.
      END
#if SIRUPD_DEBUG > 0
C  /* Deck updsln */
      FUNCTION UPDSLN(NVAR,D,G,SHIFT)
C
C Dec 2026 hjaaj, EXPERIMENTAL: length of step -(D + SHIFT)**(-1) g
C     for diagonal D (used for level shift in UPDINI)
C
#include "implicit.h"
      DIMENSION D(NVAR), G(NVAR)
      SUM = 0.0D0
      DO J = 1,NVAR
         SUM = SUM + (G(J)/(D(J)+SHIFT))**2
      END DO
      UPDSLN = SQRT(SUM)
      RETURN
      END
#endif
!  --- end of sirupd.F ---
