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
C  /* Deck getrho */
      SUBROUTINE GETRHO(DMAT,GSO,RHO,DMAGAO,DFTHRI)
C
C     T. Helgaker feb 01
C
#include "implicit.h"
#include "priunit.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
      PARAMETER (D0 = 0.0D0, D1 = 1.0D0, D2 = 2.0D0,
     &           DP5 = 0.5D0)
#include "inforb.h"
C
      DIMENSION DMAT(NBAST,NBAST), GSO(NBAST,*), DMAGAO(NBAST)
C
#include "symmet.h"
C
C
      IF (NSYM.EQ.1) THEN
         CALL DSYMV('U',NBAST,D1,DMAT,NBAST,GSO,1,D0,DMAGAO,1)
      ELSE
         CALL DZERO(DMAGAO,NBAST)
         DO ISYM = 1, NSYM
            ISTR = IBAS(ISYM) + 1
            IEND = IBAS(ISYM) + NBAS(ISYM)
            DO J = ISTR, IEND 
               GSOJ = GSO(J,1)
               IF (DABS(GSOJ).GT.DFTHRI) THEN
                  DO I = ISTR, IEND 
                     DMAGAO(I) = DMAGAO(I) + GSOJ*DMAT(I,J)
                  END DO
               END IF
            END DO
         END DO
      END IF
      RHO   = DDOT(NBAST,GSO,1,DMAGAO,1)
      RETURN
      END      
C /* Deck dftrhh */
      SUBROUTINE DFTRHH(DMAT,DMAGAO,GAO,GAO1,GAO2,RH,RHOLAP,RHOGHG)
C
C     T. Helgaker oct 2000
C
#include "implicit.h"
      PARAMETER (D0 = 0.0D0, D2 = 2.0D0) 
C
#include "inforb.h"
C
      DIMENSION DMAT(NBAST,NBAST), DMAGAO(NBAST),RH(3),
     &          GAO(NBAST), GAO1(NBAST,3), GAO2(NBAST,6)
C    GAO2 projected onto DMGAO
      DIMENSION GAO2PR(6)
C
      RXX = D0
      RXY = D0
      RXZ = D0
      RYY = D0
      RYZ = D0
      RZZ = D0
      DO J = 1, NBAST
         GJX  = GAO1(J,1)
         GJY  = GAO1(J,2)
         GJZ  = GAO1(J,3)
         DGIX = DDOT(NBAST,DMAT(1,J),1,GAO1(1,1),1)
         DGIY = DDOT(NBAST,DMAT(1,J),1,GAO1(1,2),1)
         DGIZ = DDOT(NBAST,DMAT(1,J),1,GAO1(1,3),1)
         RXX = RXX + D2*GJX*DGIX
         RXY = RXY + DGIX*GJY + DGIY*GJX
         RXZ = RXZ + DGIX*GJZ + DGIZ*GJX
         RYY = RYY + D2*GJY*DGIY
         RYZ = RYZ + DGIY*GJZ + DGIZ*GJY
         RZZ = RZZ + D2*GJZ*DGIZ
      END DO
      CALL DGEMV('T',NBAST,6,D2,GAO2,NBAST,DMAGAO,1,0D0,GAO2PR,1)
      RXX = RXX + GAO2PR(1)
      RXY = RXY + GAO2PR(2)
      RXZ = RXZ + GAO2PR(3)
      RYY = RYY + GAO2PR(4)
      RYZ = RYZ + GAO2PR(5)
      RZZ = RZZ + GAO2PR(6)
      RHOLAP = RXX + RYY + RZZ
      RHOGHG = RH(1)*RXX*RH(1) + RH(2)*RYY*RH(2) + RH(3)*RZZ*RH(3)
     &   + D2*(RH(1)*RXY*RH(2) + RH(1)*RXZ*RH(3) + RH(2)*RYZ*RH(3))
      END
c
c ===================================================================
c BLOCKED VERSION OF PROPERTY EVALUATION ROUTINES
c Written by Pawel Salek, closely based on the above.
c ===================================================================
      SUBROUTINE getrho_blocked_lda(DMAT,GAO,NBLOCKS,IBLOCKS,LDAIB,
     &                              TMP,NVCLEN,RHO)
c     computes  <o|dmat|o'>
c     i.e rho_a where dmat is a density matrix.
#include "implicit.h"
#include "inforb.h"
#include "maxorb.h"
#include "shells.h"
      DIMENSION DMAT(NBAST,NBAST), GAO(NVCLEN,NBAST,*)
      DIMENSION NBLOCKS(NSYM), IBLOCKS(2,LDAIB,NSYM), RHO(NVCLEN)
      DIMENSION TMP(NVCLEN,NBAST)
#include "priunit.h"
c
      CALL zeroorbs(TMP,NBLOCKS,IBLOCKS,LDAIB,NVCLEN)
c      CALL DZERO(TMP,NVCLEN*NBAST)
      DO ISYM=1,NSYM
         DO IBL=1, NBLOCKS(ISYM)
         DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
            DO JBL=1, NBLOCKS(ISYM)
            JTOP = MIN(IBLOCKS(2,JBL,ISYM),IDX-1)
            DO JDX=IBLOCKS(1,JBL,ISYM), JTOP
               DO K = 1, NVCLEN
                  TMP(K,JDX) = TMP(K,JDX) + GAO(K,IDX,1)*DMAT(IDX,JDX)
               END DO
            END DO
            END DO
            DO K = 1, NVCLEN
               TMP(K,IDX) = TMP(K,IDX) + GAO(K,IDX,1)*DMAT(IDX,IDX)*0.5
            END DO
         END DO
         END DO
      END DO
      call dzero(RHO, NVCLEN)
      DO ISYM=1,NSYM
         DO IBL=1, NBLOCKS(ISYM)
         DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
            DO K = 1, NVCLEN
               RHO(K) = RHO(K) + GAO(K,IDX,1)*TMP(K,IDX)*2D0
            END DO
         END DO
         END DO
      END DO
      END
c      getexp_blocked_lda does almost the same thing as getrho
c     but it does not use the simplification that the DMAT is symmetric.
      SUBROUTINE getexp_blocked_lda(IDSYM,DMAT,GAO,NBLOCKS,IBLOCKS,
     &                              LDAIB,TMP,NVCLEN,RHO)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST), GAO(NVCLEN,NBAST,*)
      DIMENSION NBLOCKS(NSYM), IBLOCKS(2,LDAIB,NSYM), RHO(NVCLEN)
      DIMENSION TMP(NVCLEN,NBAST)
#include "priunit.h"
c
      IF (NVCLEN.LE.0) RETURN
      CALL zeroorbs(TMP,NBLOCKS,IBLOCKS,LDAIB,NVCLEN)
c     CALL DZERO(TMP,NVCLEN*NBAST)
      DO ISYM = 1, NSYM
      JSYM = MULD2H(ISYM,IDSYM)
      DO IBL=1, NBLOCKS(ISYM)
         ISTART = IBLOCKS(1,IBL,ISYM)
         ILEN = IBLOCKS(2,IBL,ISYM)-ISTART+1
         DO JBL=1, NBLOCKS(JSYM)
            JSTART = IBLOCKS(1,JBL,JSYM)
            JLEN = IBLOCKS(2,JBL,JSYM)-JSTART+1
C           Arbitrary transition matrix: do not symmetrize or factor it.
C           Accumulate each active AO block into the existing temporary.
            CALL DGEMM('N','N',NVCLEN,JLEN,
     &         ILEN,1D0,GAO(1,ISTART,1),NVCLEN,
     &         DMAT(ISTART,JSTART),NBAST,1D0,TMP(1,JSTART),NVCLEN)
         END DO
      END DO
      END DO
      DO K = 1, NVCLEN
         RHO(K) = 0D0
      END DO
      DO ISYM = 1, NSYM
      DO IBL=1, NBLOCKS(ISYM)
      DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
         DO K = 1, NVCLEN
            RHO(K) = RHO(K) + GAO(K,IDX,1)*TMP(K,IDX)
         END DO
      END DO
      END DO
      END DO
      RETURN
      END
      SUBROUTINE getrho_blocked_gga(DMAT,GAO,NBLOCKS,IBLOCKS,LDAIB,
     &                              TMP,NVCLEN,RHO,GRAD)
c     computes  <o|dmat|o'>
c     i.e rho_a where dmat is a density matrix (it can be a total
c     density end then one will get total density, or it can be an
c     alpha/beta density.
c     assert(NTYPSO>=NRHO)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST), GAO(NVCLEN,NBAST,*)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM)
      DIMENSION RHO(NVCLEN), GRAD(3,NVCLEN),TMP(NVCLEN,NBAST)
#include "priunit.h"
c
      CALL zeroorbs(TMP,NBLOCKS,IBLOCKS,LDAIB,NVCLEN)
c     CALL DZERO(TMP,NVCLEN*NBAST)
      DO ISYM = 1, NSYM
         DO IBL=1, NBLOCKS(ISYM)
            ISTART=IBLOCKS(1,IBL,ISYM)
            ILEN=IBLOCKS(2,IBL,ISYM)-ISTART+1
            DO JBL=1, NBLOCKS(ISYM)
               JSTART=IBLOCKS(1,JBL,ISYM)
               JLEN=IBLOCKS(2,JBL,ISYM)-JSTART+1
               call dgemm('N','N',NVCLEN,JLEN,ILEN,1.0d0,
     &                    GAO(1,ISTART,1),NVCLEN,
     &                    DMAT(ISTART,JSTART),NBAST,1.0d0,
     &                    TMP(1,JSTART),NVCLEN)
            END DO
         END DO
      END DO
      call dzero(RHO, NVCLEN)
      call dzero(GRAD, 3*NVCLEN)
      DO ISYM = 1, NSYM
      DO IBL=1, NBLOCKS(ISYM)
      DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
         DO K = 1, NVCLEN
            RHO(K)    = RHO(K)    + GAO(K,IDX,1)*TMP(K,IDX)
            GRAD(1,K) = GRAD(1,K) + 2*GAO(K,IDX,2)*TMP(K,IDX)
            GRAD(2,K) = GRAD(2,K) + 2*GAO(K,IDX,3)*TMP(K,IDX)
            GRAD(3,K) = GRAD(3,K) + 2*GAO(K,IDX,4)*TMP(K,IDX)
         END DO
      END DO
      END DO
      END DO
      END
c
      SUBROUTINE getexp_blocked_gga(IDSYM,DMAT,GAO,NBLOCKS,IBLOCKS,
     &                              LDAIB,TMP,NVCLEN,GRAD)
c     very similar to getrho_blocked_gga but the computed values
c     are symmetrized i.e it computes <o|dmat|o'> + <o'|dmat|o>
c     GRAD(1,:) contains rho.
c     GRAD(2:4,:) contains gradient components.
c     assert(NTYPSO>=NRHO)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST), GAO(NVCLEN,NBAST,*)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM), GRAD(4,NVCLEN)
      DIMENSION TMP(NVCLEN,NBAST)
      real*8, allocatable :: dmat_sym(:,:)
#include "priunit.h"
      allocate(dmat_sym(nbast,nbast))
c
      CALL zeroorbs(TMP,NBLOCKS,IBLOCKS,LDAIB,NVCLEN)
c      CALL DZERO(TMP,NVCLEN*NBAST)
      do i = 1,nbast
         do j = 1,nbast
            dmat_sym(j,i) = dmat(j,i) + dmat(i,j)
         end do
      end do
      DO ISYM = 1, NSYM
      DO IBL=1, NBLOCKS(ISYM)
         IDX_1 = IBLOCKS(1,IBL,ISYM)
         L_IDX = IBLOCKS(2,IBL,ISYM) - IDX_1 + 1
         JSYM = MULD2H(ISYM,IDSYM)
         DO JBL=1, NBLOCKS(JSYM)
!           DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
!              DO JDX=IBLOCKS(1,JBL,JSYM), IBLOCKS(2,JBL,JSYM)
!                 DIJSYM = DMAT(IDX,JDX) + DMAT(JDX,IDX)
!                 DO K = 1, NVCLEN
!                    TMP(K,JDX) = TMP(K,JDX) + GAO(K,IDX,1)*DIJSYM
!                 END DO
!              END DO
!           END DO
            JDX_1 = IBLOCKS(1,JBL,JSYM)
            L_JDX = IBLOCKS(2,JBL,JSYM) - JDX_1 + 1
            CALL DGEMM('N','N',NVCLEN,L_JDX,L_IDX,1.0D0,
     &         GAO(1,IDX_1,1),NVCLEN,
     &         DMAT_sym(IDX_1,JDX_1),NBAST, 1.0D0,
     &         TMP(1,JDX_1),NVCLEN)
         END DO
      END DO
      END DO
      call dzero(GRAD, 4*NVCLEN)
      DO ISYM = 1, NSYM
      DO IBL=1, NBLOCKS(ISYM)
      DO IDX=IBLOCKS(1,IBL,ISYM), IBLOCKS(2,IBL,ISYM)
         DO K = 1, NVCLEN
            GRAD(1,K) = GRAD(1,K) + GAO(K,IDX,1)*TMP(K,IDX)*0.5d0
            GRAD(2,K) = GRAD(2,K) + GAO(K,IDX,2)*TMP(K,IDX)
            GRAD(3,K) = GRAD(3,K) + GAO(K,IDX,3)*TMP(K,IDX)
            GRAD(4,K) = GRAD(4,K) + GAO(K,IDX,4)*TMP(K,IDX)
         END DO
      END DO
      END DO
      END DO
      deallocate(dmat_sym)
      END
c
      SUBROUTINE GETBLOCKS(CENTER,CELLSZ,RSHEL,NBLCNT,IBLCKS)
c     get blocks of active SHELLS in cube of CELLSZ size centered at
C     CENTER.
c
c     RSHEL2 - precomputed shell extents (squared).
C     NBLCNT (output) - number of active blocks
c     IBLCKS (output) - pairs of (startindex, stopindex)
c     
c     symmetry handling takes some effort.
c
#include "implicit.h"
#include "mxcent.h"
#include "nuclei.h"
#include "aovec.h"
#include "maxorb.h"
#include "primit.h"
#include "shells.h"
#include "dftcom.h"
#include "inforb.h"
#include "maxaqn.h"
#include "symmet.h"
      DIMENSION CENTER(3), RSHEL(KMAX), IBLCKS(2,NBAST)
      DIMENSION  ISSS(KMAX)


!#define NO_SHELL_SCREENING
#ifdef NO_SHELL_SCREENING
      NBLCNT = 1
      IBLCKS(1,1) = 1
      IBLCKS(2,1) = KMAX
      RETURN
#endif

      ISHLEN = 0
      NBLCNT = 0
      IPREV = -1111
      CELLDG = CELLSZ*0.5D0*SQRT(3D0)
      DO ISHELA=1,KMAX
         ICENT = NCENT(ISHELA)
         MULCNT = ISTBNU(ICENT)
c        
c        try different symmetry equivalent atoms:
c        
         DO ISYMOP = 0, MAXOPR         
            IF (IAND(ISYMOP,MULCNT) .EQ. 0) THEN
               CORX = PT(IAND(ISYMAX(1,1),ISYMOP))*CORD(1,ICENT)
               CORY = PT(IAND(ISYMAX(2,1),ISYMOP))*CORD(2,ICENT)
               CORZ = PT(IAND(ISYMAX(3,1),ISYMOP))*CORD(3,ICENT)
               PX = center(1)-CORX
               PY = center(2)-CORY
               PZ = center(3)-CORZ
               DST = SQRT(PX*PX + PY*PY + PZ*PZ)
c              RSHEL2(ISHELA)
               IF(DST.LE.RSHEL(ISHELA)+CELLDG) THEN
c                 accepted...
                  IF(ISHELA.NE.IPREV+1) THEN
                     NBLCNT = NBLCNT + 1
                     IBLCKS(1,NBLCNT) = ISHELA
                  END IF
                  IPREV = ISHELA
                  IBLCKS(2,NBLCNT) = ISHELA
                  ISSS(ISHELA) = ISYMOP
c
c                 since this shell has been accepted, there is
c                 no reason to try other symmetry-dependent
c                 atoms.
c         print "('shell',2I3,' at ',3F6.2,' rad. ',F6.2,' accepted')",
c     &        ISHELA,ICENT,CORD(1,ICENT),CORD(2,ICENT),CORD(3,ICENT),
c     &        SQRT(RSHEL2(ISHELA))
                  GO TO 10
               END IF
            END IF
         END DO
c         print "('shell',2I3,' at ',3F6.2,' rad. ',F6.2,' rejected')",
c     &        ISHELA,ICENT,CORD(1,ICENT),CORD(2,ICENT),CORD(3,ICENT),
c     &        RSHEL(ISHELA)
 10   CONTINUE
      END DO   ! ISHELA=1,KMAX
c      print "('cell at:',3F15.5,' blocks:',I3)", CENTER,NBLCNT
c      print "(8('[',2I3,']'))", ((IBLCKS(I,J),I=1,2),J=1,NBLCNT)
      END
c
      SUBROUTINE GTEXTS(RSHEL)
c     get radii of all shells as defined by specified threshold DFTHRI.
#include "implicit.h"
#include "aovec.h"
#include "maxorb.h"
#include "primit.h"
#include "shells.h"
#include "priunit.h"
#include "dftcom.h"
cdebug below
#include "mxcent.h"
#include "nuclei.h"
      DIMENSION FACL(10)
      DATA FACL /1D0,1.3333D0,1.6D0,1.83D0,2.03D0,
     &     2.22D0,2.39D0,2.55D0,2.70D0,2.84D0/
      DIMENSION RSHEL(KMAX)
      LOGICAL DFT_NEED_META,DFT_NEED_LAPLACIAN
      THLOG = LOG(DFTHRI)
      DO ISHELA=1,KMAX
         JSTA = JSTRT(ISHELA)
         RSHEL(ISHELA) =  0D0
         NUMCFA = NUMCF(ISHELA)
         DO IAOS = JSTA+1, JSTA + NUCO(ISHELA)
            IF(ABS(PRICCF(IAOS,NUMCFA)).GT.0D0) THEN
               R2 = (LOG(ABS(PRICCF(IAOS,NUMCFA)))-THLOG)/PRIEXP(IAOS)
               IF(RSHEL(ISHELA).LT.R2) RSHEL(ISHELA) = R2
            END IF
         END DO
      END DO
      DO ISHELA=1,KMAX
         RSHEL(ISHELA) = SQRT(RSHEL(ISHELA))*FACL(NHKT(ISHELA))
         IF (DFT_NEED_META().OR.DFT_NEED_LAPLACIAN())
     &      CALL TAUSHELL_EXTENT(ISHELA,
     &                                          RSHEL(ISHELA))
      END DO
      END
c
c     transform shell block indices to orbital block indices.
c     IORIDX contains preprocessed information about
c     where given shell begins and ends in given symmetry.

      SUBROUTINE SHLTOORB(NSHLBL,shlblock,NORBBL,orbblock,IORIDX)
#include "implicit.h"
#include "inforb.h"
      INTEGER SHLBLOCK(2,NSHLBL), ORBBLOCK(2,NSHLBL,NSYM)
      INTEGER IORIDX(2,KMAX,NSYM), NORBBL(NSYM)
#include "maxorb.h"
#include "shells.h"
#include "mxcent.h"
#include "nuclei.h"
      ILO = 0
      IHI = 0
      DO ISYM = 1, NSYM
         NORBBL(ISYM) = 0
         DO I = 1, NSHLBL
            DO ISHELL = SHLBLOCK(1,I), SHLBLOCK(2,I)
               ILO = IORIDX(1,ISHELL,ISYM)
               IF(ILO.NE.0) GO TO 10
            END DO
 10         continue
            DO ISHELL = SHLBLOCK(2,I), SHLBLOCK(1,I),-1
               IHI = IORIDX(2,ISHELL,ISYM)
               IF(IHI.GT.0) GO TO 20
            END DO
 20         continue
#if 0
            print '(I2,":shell ",2I4," translated to orbital ",2I4)',
     &           ISYM, SHLBLOCK(1,I), SHLBLOCK(2,I),ILO,IHI
#endif
            IF(ILO.LE.IHI) THEN
               NORBBL(ISYM) = NORBBL(ISYM) + 1
               INI = NORBBL(ISYM)
               ORBBLOCK(1,INI,ISYM) = ILO
               ORBBLOCK(2,INI,ISYM) = IHI
            END IF
         END DO
      END DO
      END

C     Tau of the supplied (total or spin) AO density matrix. Reuse the
C     symmetric screened density product for each AO derivative; an AO
C     value can be zero while its derivative contributes to tau.
      SUBROUTINE GETTAU_BLOCKED(DMAT,GAO,NBLOCKS,IBLOCKS,LDAIB,
     &                          TMP,NVCLEN,TAU)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST),GAO(NVCLEN,NBAST,4)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM)
      DIMENSION TMP(NVCLEN,NBAST),TAU(NVCLEN),PART(NVCLEN)
      CALL DZERO(TAU,NVCLEN)
      DO IAX = 2,4
         CALL GETRHO_BLOCKED_LDA(DMAT,GAO(1,1,IAX),NBLOCKS,
     &                          IBLOCKS,LDAIB,TMP,NVCLEN,PART)
         CALL DAXPY(NVCLEN,0.5D0,PART,1,TAU,1)
      END DO
      END

C     Bound AO values AND first derivatives outside a shell radius. Use
C     absolute primitive coefficients and the actual spherical row norm,
C     so contractions and angular nodes cannot defeat derivative screening.
      SUBROUTINE TAUSHELL_EXTENT(ISHEL,RADIUS)
#include "implicit.h"
#include "aovec.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "primit.h"
#include "shells.h"
#include "sphtrm.h"
#include "dftcom.h"
      L = NHKT(ISHEL)-1
      CMAX = 1D0
      IF (SPHR(ISHEL)) THEN
         DO I = 1,KHKT(ISHEL)
            CSUM = 0D0
            DO J = 1,KCKT(ISHEL)
               CSUM = CSUM + ABS(CSP(ISPADR(NHKT(ISHEL))
     &                          +(J-1)*KHKT(ISHEL)+I-1))
            END DO
            CMAX = MAX(CMAX,CSUM)
         END DO
      END IF
C     Envelopes through fourth order decrease beyond this peak.
      RLO = MAX(1D0,RADIUS)
      JFIRST = JSTRT(ISHEL)+1
      JLAST = JSTRT(ISHEL)+NUCO(ISHEL)
      DO J = JFIRST,JLAST
         RLO = MAX(RLO,SQRT((L+4D0)/(2D0*PRIEXP(J))))
      END DO
      RHI = RLO
  100 CALL TAUSHELL_BOUND(ISHEL,L,CMAX,RHI,BOUND)
      IF (BOUND.GT.DFTHRI) THEN
         RHI = RHI*1.5D0
         GO TO 100
      END IF
      DO ITER = 1,40
         RMID = .5D0*(RLO+RHI)
         CALL TAUSHELL_BOUND(ISHEL,L,CMAX,RMID,BOUND)
         IF (BOUND.GT.DFTHRI) THEN
            RLO = RMID
         ELSE
            RHI = RMID
         END IF
      END DO
      RADIUS = MAX(RADIUS,RHI)
      END

      SUBROUTINE TAUSHELL_BOUND(ISHEL,L,CMAX,R,BOUND)
#include "implicit.h"
#include "aovec.h"
#include "maxorb.h"
#include "primit.h"
#include "shells.h"
      LOGICAL DFT_NEED_LAPLACIAN
      BOUND = 0D0
      DO J = JSTRT(ISHEL)+1,JSTRT(ISHEL)+NUCO(ISHEL)
         A = PRIEXP(J)
         FAC = ABS(PRICCF(J,NUMCF(ISHEL)))*EXP(-A*R*R)
         BOUND = BOUND + FAC*(R**L + L*R**MAX(0,L-1)
     &                                      + 2D0*A*R**(L+1))
         BOUND = BOUND + FAC*
     &      (L*MAX(0,L-1)*R**MAX(0,L-2)
     &       +2D0*A*(2*L+1)*R**L+4D0*A*A*R**(L+2))
C        Conservative third-order envelope for Laplacian gradients.
         IF (DFT_NEED_LAPLACIAN()) BOUND=BOUND+FAC*
     &      (L*MAX(0,L-1)*MAX(0,L-2)*R**MAX(0,L-3)
     &       +6D0*A*MAX(1,L*L)*R**MAX(0,L-1)
     &       +12D0*A*A*(L+1)*R**(L+1)+8D0*A**3*R**(L+3))
C        Fourth-order envelope; mixed derivatives obey the same radial bound.
         IF (DFT_NEED_LAPLACIAN()) BOUND=BOUND+FAC*
     &      (L*MAX(0,L-1)*MAX(0,L-2)*MAX(0,L-3)*R**MAX(0,L-4)
     &       +4D0*A*MAX(1,L*(L-1)*(2*L-1))*R**MAX(0,L-2)
     &       +12D0*A*A*(2*L*L+2*L+1)*R**L
     &       +16D0*A**3*(2*L+3)*R**(L+2)+16D0*A**4*R**(L+4))
      END DO
      BOUND = CMAX*BOUND
      END

C     Stable positive-semidefinite factor of the physical SCF density.
C     Form once per integration, never at a grid point/block. Zero occupied
C     subspaces otherwise leave cancellation-sized spurious tau at orbital
C     stationary points. Remove only roundoff eigenvalues of this SCF matrix;
C     provider ingredients/thresholds and functional derivatives are unchanged.
      SUBROUTINE DFTTAU_FACTOR(DMAT,FACTOR)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST),FACTOR(NBAST,NBAST)
      DIMENSION EVAL(NBAST),EWORK(3*NBAST)
      CALL DZERO(FACTOR,NBAST*NBAST)
      DO ISYM = 1,NSYM
         ISTART = IBAS(ISYM)+1
         N = NBAS(ISYM)
         IF (N.EQ.0) CYCLE
         DO J = ISTART,ISTART+N-1
            DO I = ISTART,ISTART+N-1
               FACTOR(I,J) = DMAT(I,J)
            END DO
         END DO
         CALL DSYEV('V','U',N,FACTOR(ISTART,ISTART),NBAST,
     &              EVAL,EWORK,3*NBAST,IERR)
         IF (IERR.NE.0) CALL QUIT('SCF tau density factor failed')
         TOL = 64D0*EPSILON(1D0)*N*MAX(ABS(EVAL(N)),1D0)
         IF (EVAL(1).LT.-TOL) CALL QUIT(
     &      'SCF tau density matrix is not positive semidefinite')
         DO J = 1,N
            SCALE = 0D0
            IF (EVAL(J).GT.TOL) SCALE = SQRT(EVAL(J))
            DO I = ISTART,ISTART+N-1
               FACTOR(I,ISTART+J-1) = FACTOR(I,ISTART+J-1)*SCALE
            END DO
         END DO
      END DO
      END

      SUBROUTINE GETTAU_BLOCKED_FACTORED(FACTOR,GAO,NBLOCKS,
     &                              IBLOCKS,LDAIB,TMP,NVCLEN,TAU)
#include "implicit.h"
#include "inforb.h"
      DIMENSION FACTOR(NBAST,NBAST),GAO(NVCLEN,NBAST,4)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM)
      DIMENSION TMP(NVCLEN,NBAST),TAU(NVCLEN)
      CALL DZERO(TAU,NVCLEN)
      DO IAX = 2,4
         CALL DZERO(TMP,NVCLEN*NBAST)
         DO ISYM = 1,NSYM
            ISTART = IBAS(ISYM)+1
            N = NBAS(ISYM)
            DO IBL = 1,NBLOCKS(ISYM)
               IAO = IBLOCKS(1,IBL,ISYM)
               NAO = IBLOCKS(2,IBL,ISYM)-IAO+1
               CALL DGEMM('N','N',NVCLEN,N,NAO,1D0,
     &              GAO(1,IAO,IAX),NVCLEN,FACTOR(IAO,ISTART),NBAST,
     &              1D0,TMP(1,ISTART),NVCLEN)
            END DO
            DO J = ISTART,ISTART+N-1
               DO K = 1,NVCLEN
                  TAU(K) = TAU(K) + .5D0*TMP(K,J)**2
               END DO
            END DO
         END DO
      END DO
      END

C     Transition tau is linear in a possibly indefinite/nonsymmetric trial
C     matrix. Use the requested operator symmetry, never PSD factorization.
      SUBROUTINE GETEXP_BLOCKED_TAU(IDSYM,DMAT,GAO,NBLOCKS,
     &                             IBLOCKS,LDAIB,TMP,NVCLEN,TAU)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST),GAO(NVCLEN,NBAST,4)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM)
      DIMENSION TMP(NVCLEN,NBAST),TAU(NVCLEN),PART(NVCLEN)
      IF (NVCLEN.LE.0) RETURN
      CALL DZERO(TAU,NVCLEN)
      DO IAX = 2,4
         CALL GETEXP_BLOCKED_LDA(IDSYM,DMAT,GAO(1,1,IAX),
     &        NBLOCKS,IBLOCKS,LDAIB,TMP,NVCLEN,PART)
         CALL DAXPY(NVCLEN,0.5D0,PART,1,TAU,1)
      END DO
      END

C     Density Laplacian, linear in an arbitrary (also nonsymmetric) matrix.
C     AO second derivatives are xx,xy,xz,yy,yz,zz in sets 5:10.
C     Symmetrize by multiplying both P and P^T; no full-matrix temporary.
      SUBROUTINE GETEXP_BLOCKED_LAPL(IDSYM,DMAT,GAO,NBLOCKS,
     &                              IBLOCKS,LDAIB,TMP,NVCLEN,LAPL)
#include "implicit.h"
#include "inforb.h"
      DIMENSION DMAT(NBAST,NBAST),GAO(NVCLEN,NBAST,10)
      DIMENSION NBLOCKS(NSYM),IBLOCKS(2,LDAIB,NSYM)
      REAL*8 LAPL
      DIMENSION TMP(NVCLEN,NBAST),LAPL(NVCLEN)
      CALL DZERO(LAPL,NVCLEN)
      DO IAX = 1,4
         CALL ZEROORBS(TMP,NBLOCKS,IBLOCKS,LDAIB,NVCLEN)
         DO ISYM = 1,NSYM
            JSYM = MULD2H(ISYM,IDSYM)
            DO IBL = 1,NBLOCKS(ISYM)
               ISTART = IBLOCKS(1,IBL,ISYM)
               ILEN = IBLOCKS(2,IBL,ISYM)-ISTART+1
               DO JBL = 1,NBLOCKS(JSYM)
                  JSTART = IBLOCKS(1,JBL,JSYM)
                  JLEN = IBLOCKS(2,JBL,JSYM)-JSTART+1
                  CALL DGEMM('N','N',NVCLEN,JLEN,ILEN,1D0,
     &                 GAO(1,ISTART,IAX),NVCLEN,
     &                 DMAT(ISTART,JSTART),NBAST,1D0,
     &                 TMP(1,JSTART),NVCLEN)
                  CALL DGEMM('N','T',NVCLEN,JLEN,ILEN,1D0,
     &                 GAO(1,ISTART,IAX),NVCLEN,
     &                 DMAT(JSTART,ISTART),NBAST,1D0,
     &                 TMP(1,JSTART),NVCLEN)
               END DO
            END DO
         END DO
         DO ISYM = 1,NSYM
            DO IBL = 1,NBLOCKS(ISYM)
               DO I = IBLOCKS(1,IBL,ISYM),IBLOCKS(2,IBL,ISYM)
                  DO K = 1,NVCLEN
                     IF (IAX.EQ.1) THEN
                        LAPL(K) = LAPL(K) + TMP(K,I)*
     &                     (GAO(K,I,5)+GAO(K,I,8)+GAO(K,I,10))
                     ELSE
                        LAPL(K) = LAPL(K)+TMP(K,I)*GAO(K,I,IAX)
                     END IF
                  END DO
               END DO
            END DO
         END DO
      END DO
      END
