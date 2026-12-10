#define SIRFCK_DEBUG -1 
! ???? define Esr_cicorrection(1:2) = ECSRY, EVSRY ??
!
!  Dalton, a molecular electronic structure program
!  Copyright (C) by the authors of Dalton.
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
! -- FILE: DALTON/sirius/sirfck_srdft.F --
C
C
      SUBROUTINE SIRFCK_srdft(FMAT,DMAT,NDMAT,ECSRY,EVSRY,
     &   DOATR, DO_SPINDNS, TRIPLET,
     &   WORK,LWORK)
C
C     srDFT part extracted from SIRFCK in sirfck.F Aug. 2021 hjaaj
C
C PURPOSE : Driver routine for the calculation of the srDFT
C           energy and srDFT potential contributions to Fock matrices.
C           We assume the densities and Fock matrices are full
C           squares and without symmetry reduction.
C
C  input:
C     DOATR     : second order derivative, for Hessian times vector
C                 DMAT is DXC,DXV,DXS or DTC,DTV,DTS
C     DOERG = .not.DOATR:
C                 calculate srDFT energy and srDFT first derivative potential matrix )
C                 DMAT is DC, DV, DS
C     DO_SPINDNS: we have spin-density terms
C     TRIPLET   : this must be triplet response for a singlet wave function
C     FMAT      :  NDMAT Fock matrices
C     DMAT      :  NDMAT density matrices
C     NDMAT     :  number of density matrices and Fock matrices
C
C output:
C     FMAT      :  NDMAT Fock matrices with Vsr contribution added
C     ECSRY, EVSRY
C     ESRDFT(1:3) in dfterg.h
C
      implicit none
!include "implicit.h"
      LOGICAL   DOATR, DO_SPINDNS, TRIPLET
      INTEGER   NDMAT, LWORK
      REAL*8    FMAT(N2BASX,NDMAT), DMAT(N2BASX,*), ECSRY, EVSRY
      REAL*8    WORK(*)

C
C Used from common blocks
C  infinp.h : ADDSRI,SKIP_SRDFT,HSROHF,?
C  inforb.h : NBAST, N2BASX
C  infpri.h : IPRFCK
C  dftcom.h : SRDFT_SPINDNS, ??
C  dfterg.h : ESRDFT(3)
C
#include "maxorb.h"
#include "priunit.h"
#include "infinp.h"
#include "inforb.h"
#include "infpri.h"
#include "dftcom.h"
#include "dfterg.h"
C

      INTEGER  IPRSRDFT
      INTEGER  NSR_DMAT, NDCandDV, NSRAO, NDOFF
      INTEGER  KSRAO, KLAST, LFREE,  I
      INTEGER  JDAO, JDXAO, JDSAO, JDXSAO, JSRMAT
      LOGICAL  DOERG, SRDFT_SPINDNS_SAVE
      REAL*8   T0, T1, W0, W1
      REAL*8   DDOT

#include "dummy.h"

! for SRDFT-LONDON implementation, dolnd in srdft call
! is not used there (yet) /Feb. 2021
      logical, parameter :: dolnd = .false.

      logical, save :: SFIRST = .TRUE.

      CALL QENTER('SIRFCK_srdft')
      CALL GETTIM(T0,W0)

      iprfck = max(iprfck, SIRFCK_DEBUG)
      iprsrdft = iprfck

#if SIRFCK_DEBUG > 0
      write(lupri,*)'SIRFCK_srdft: entering; dumping qenter call tree'
      call qdump(lupri)
      write(lupri,*)'iprfck,iprsrdft =',iprfck,iprsrdft
      write(lupri,*)'SIRFCK_srdft: NDMAT=', NDMAT
      write(lupri,*)
     &'SIRFCK_srdft: DO_SPINDNS,TRIPLET = ',
     & DO_SPINDNS,TRIPLET
#endif

      IF (.NOT. ADDSRI) THEN
         CALL QUIT('ERROR: sirfck_srdft called but ADDSRI is false')
      END IF

      DOERG = .NOT. DOATR

      IF (DO_SPINDNS .AND. TRIPLET) THEN
         CALL QUIT('ERROR sirfck_srdft: '//
     &   ' DO_SPINDNS and TRIPLET must not both be true')
      END IF

      IF (SKIP_SRDFT) THEN
         CALL QUIT('ERROR: sirfck_srdft called but SKIP_SRDFT is true')
      END IF

      IF (SRHYBR .AND. DO_SPINDNS) THEN
         call quit('Hybrid srDFT only for singlet MC-srDFT')
      END IF

      IF (NDMAT.EQ.0) THEN
         write(lupri,'(//A//)')
     &      'INFO: SIRFCK_srdft called with NDMAT = 0'
         GO TO 9999
      END IF


C
      IF (DO_SPINDNS) THEN
C        DC, DV, DS or DXC, DXV, DXS
         NSR_DMAT = NDMAT / 3
         NDCandDV = NSR_DMAT * 2
         IF (NSR_DMAT*3 .ne. NDMAT) THEN
C        ... check if programming was OK
            write(lupri,*)'Inconsistency(1), NSR_DMAT*3 ne NDMAT'
            write(lupri,*)'SIRFCK_srdft: NDMAT,NSR_DMAT=',NDMAT,NSR_DMAT
            CALL QUIT('Inconsistency(1), NSR_DMAT*3 ne NDMAT')
         END IF
         IF (NSR_DMAT .gt. 1) THEN
C        off-sets below assume DXC1, DXC2, DXV1, DXV2
C        but the correct order is DXC1, DXV1, DXC2, DXV2
           call quit(
     &     'hjaaj: not correct off-sets in SIRFCK_srdft DO_SPINDNS')
C        REMEMBER ALSO zero the spin-density FMAT, because that is not done
C        in the calculation of the long-range contribution
         END IF
      ELSE IF (NASHT .EQ. 0 .OR. NDMAT .EQ. 1) THEN
C        ... NDMAT typically .eq. 1 for CI or CI-srDFT,
C       DC or DXC (closed shell SCF) / Dtot
         NSR_DMAT = NDMAT
         NDCandDV = NDMAT
      ELSE
C        DC, DV or DXC, DXV
         NSR_DMAT = NDMAT / 2
         NDCandDV = NDMAT
         IF (NSR_DMAT*2 .ne. NDMAT) THEN
            write(lupri,*)'Inconsistency(2), NSR_DMAT*2 ne NDMAT'
            write(lupri,*)'SIRFCK_srdft: NDMAT,NSR_DMAT=',NDMAT,NSR_DMAT
            CALL QUIT('Inconsistency(2), NSR_DMAT*2 ne NDMAT')
         END IF
      END IF

         IF (DOERG .AND. NSR_DMAT .GT. 1) THEN
            WRITE(LUPRI,*) 'SIRFCK_SRDFT only for one SRMAT when DOERG',
     &         NSR_DMAT
            CALL QUIT(
     &      'SIRFCK_srdft ERROR: nsr_dmat > 1 for sr gradient call')
         END IF

#if SIRFCK_DEBUG > 1
CFRAN 17/02/2010
      WRITE(LUPRI,*) 'SRHYBR = ', SRHYBR
CFRAN 17/02/2010 END
#endif
C
C     ***************** ADD SR-DFT contribution if MCSCF-DFT or if HF-SRDFT
C
      IF (DOHFSRDFT.OR.DOMCSRDFT) THEN
         IF (DO_SPINDNS) THEN
            NSRAO = 2
            NDOFF = 3
C           3 because DC, DV, DS or DXC, DXV, DXS
         ELSE IF (NASHT.GT.0 .AND. (.NOT.DOCISRDFT))THEN
C           ... get total DMAT = DC + DV if NASHT.gt.0
C               for xc sr term
            NSRAO = 1
            NDOFF = 2
C           2 because DC, DV or DXC, DXV
         ELSE
            NSRAO = 1
            NDOFF = 1
C           1 because DC or DXC
         END IF
#if SIRFCK_DEBUG > 4
         write(lupri,*) 'SIRFCK_srdft: NSRAO, NDOFF',NSRAO,NDOFF
         write(lupri,*) 'SIRFCK_srdft: nbast, n2basx',nbast,n2basx
         do i = 1,ndmat+1
            write(lupri,*) 'SIRFCK_srdft: DMAT no.',i,' out of',ndmat+1
            call output(DMAT(1,i),1,nbast,1,nbast,nbast,nbast,-1,lupri)
         end do
#endif
         IF (SRHYBR) THEN
            IF (NDMAT .NE. 2) THEN
               write(lupri,*) 'ERROR SRHYBR: NDMAT.ne.2 but is ',NDMAT
               CALL QUIT('NDMAT .ne. 2 for SRHYBR')
            END IF
            NSRAO = NSRAO + 1
C           ... one more EXCMAT from SRDFT when SRHYBR
            NDOFF  = 2
         END IF

         KSRAO = 1
         KLAST = KSRAO + NSRAO*N2BASX
         LFREE = LWORK - KLAST + 1

         JDAO   = 0 ! initialize JD*AO to avoid compiler warnings
         JDXAO  = 0
         JDXSAO = 0
         IF (DOATR) THEN
            JDAO = NDMAT + 1
C           ... DTOTAO is in DMAT(1,NDMAT+1) from TR1FCK or RSPOLI
C           For SRHYBR we also need DVAO in DMAT(1,NDMAT+2) from TR1FCK.:
            IF (SRHYBR) THEN
               JDXAO = JDAO + 2
            ELSE
               JDXAO = JDAO + 1
            END IF
            IF (DO_SPINDNS) THEN
C              DT, DXT, DS, DXS
               JDSAO  = JDXAO + 1
               JDXSAO = JDSAO + 1
            ELSE
C              DT, DXT
            END IF
         END IF   ! IF (DOATR)
C
!
! Manu november 2011: rewrote specific code for MCSCF-srDFT linear
!                     response when we need to compute srxc Kernel
!                     contributions for more than one root. In this case
!                     DMAT looks like
!
!  DXCAO1 DXCAO2 ... DXVAO1 DXVAO2 ... DTCAO1 DTCAO2 ... DTVAO1 DTVAO2 ... DTOT
!  <---------------> <---------------> <---------------> <--------------->
!      NOSIM              NOSIM             NCSIM             NCSIM         1
!
!  where NOSIM > 1 or NCSIM > 1
!
! Note: spin polarization and SRHYBR option are not considered. Should be done
! later on ...
!
! NB! specific code for more than one root removed again April 2012 / hjaaj
!
!
C            loop over NSR_DMAT output matrices (later do the loop inside SRDFT for
C            efficiency!!!!!) /hjaaj June 2009
C
#if SIRFCK_DEBUG > 0
           write(lupri,*) 'SIRFCK_srDFT: nsr_dmat,doatr', nsr_dmat,doatr
           write(lupri,*) 'JDXAO   = ', JDXAO
           write(lupri,*) 'TRIPLET = ', TRIPLET
#endif
         DO JSRMAT = 1, NSR_DMAT
          IF (DOATR) THEN
#if SIRFCK_DEBUG > 4
              write(lupri,*) 'DOATR true, jsrmat =',jsrmat
              WRITE(LUPRI,*) 'DMAT(1,JSRMAT) = DCMAT(JSRMAT)'
              call output(DMAT(1,JSRMAT),1,NBAST,1,NBAST,NBAST,
     &                    NBAST,-1,lupri)
           if (nasht.gt.0) then
              WRITE(LUPRI,*) 'DMAT(1,JSRMAT+NSR_DMAT) = DVMAT(JSRMAT)'
              call output(DMAT(1,JSRMAT+NSR_DMAT),1,NBAST,1,NBAST,NBAST,
     &                NBAST,-1,lupri)
           end if
#endif
C           we need the symmetric part of DXTOTAO in DMAT(1,JDXAO) for SRDFT :
                  IF (NDOFF .EQ. 1) THEN
C              closed shell SCF case
                       CALL DGETSI(NBAST,DMAT(1,JSRMAT),DMAT(1,JDXAO))
                  ELSE ! MC-srDFT
                       CALL DCOPY(N2BASX,DMAT(1,JSRMAT),1,
     &                            DMAT(1,JDXAO),1)
                       IF (.NOT.HSROHF) ! for HSROHF DXCAO is already DXCAO+DXVAO
     &                 CALL DAXPY(N2BASX,1.0D0,
     &                            DMAT(1,JSRMAT+NSR_DMAT),1,
     &                            DMAT(1,JDXAO),1)
C              ... DXTOTAO = DXCAO + DXVAO
                       CALL DGETSI(NBAST,DMAT(1,JDXAO),DMAT(1,JDXAO))
C              ... extract symmetric component (matrix is assumed
C              symmetric in SRDFT, and it will in general not have any
C              matrix symmetry e.g. when SIRFCK is called from RSPOLI)
                       IF (DO_SPINDNS) THEN
                          CALL DGETSI(NBAST,DMAT(1,JSRMAT+2*NSR_DMAT),
     &                                DMAT(1,JDXSAO))
C              ... extract symmetric component of DXSAO
                       END IF
                       IF (SRHYBR) THEN
                          CALL DGETSI(NBAST,DMAT(1,JSRMAT+1),
     &                                DMAT(1,JDXAO+1))
C                 ... copy symmetric part of DXVAO
                  END IF ! if (NDOFF.eq.1) then ... else ...
            END IF
          ELSE ! (.not. DOATR, i.e. DOERG)
            JDAO = JSRMAT
            IF (NDOFF.NE.1 .AND. .NOT.HSROHF) ! for HSROHF DC is already DC+DV
     &      CALL DAXPY(N2BASX,1.0D0,DMAT(1,JDAO+1),1,DMAT(1,JDAO),1)
C           ... get total DMAT = DC + DV if NASHT .gt. 0
C           ... spin DMAT: DS is expected in JDAO + 2
          END IF
#if SIRFCK_DEBUG > 0
      WRITE(LUPRI,*) 'SIRFCK_srDFT: calling SRDFT, DOERG,DOATR,NSRAO',
     &             DOERG,DOATR,NSRAO  !JT
#if SIRFCK_DEBUG > 1
          WRITE(LUPRI,*) 'DT: DMAT(1,JDAO), JDAO =',JDAO
          call output(DMAT(1,JDAO),1,NBAST,1,NBAST,NBAST,NBAST,-1,lupri)
          IF (DOATR) THEN
             WRITE(LUPRI,*) 'DXT: DMAT(1,JDAO+1), JDAO+1 =',JDAO+1
             call output(DMAT(1,JDAO+1),1,NBAST,1,NBAST,NBAST,
     &                NBAST,-1,lupri)
          END IF
#endif
          WRITE(LUPRI,*) 'SIRFCK_srdft: DO_SPINDNS = ', DO_SPINDNS,
     &                   'BEFORE SRDFT'
          IF (DO_SPINDNS) THEN
            WRITE(LUPRI,*) 'DS: DMAT(1,JDAO+2), JDAO+2 =',JDAO+2
            call output(DMAT(1,JDAO+2),1,NBAST,1,NBAST,NBAST,NBAST,
     &                      -1,lupri)
            IF (DOATR) THEN
               WRITE(LUPRI,*) 'DXS: DMAT(1,JDAO+3), JDAO+3 =',JDAO+3
               call output(DMAT(1,JDAO+3),1,NBAST,1,NBAST,NBAST,
     &                     NBAST,-1,lupri)
            END IF
          END IF
#endif
          CALL DZERO(WORK(KSRAO),NSRAO*N2BASX)
          SRDFT_SPINDNS_SAVE = SRDFT_SPINDNS
          SRDFT_SPINDNS = DO_SPINDNS ! transfer DO_SPINDNS to SRDFT_SPINDNS in dftcom.h

          CALL SRDFT(1,WORK(KSRAO),DMAT(1,JDAO),ESRDFT,VDUMMY,
     &               DOERG,.FALSE.,.FALSE.,DOLND,DOATR,
     &               TRIPLET,WORK(KLAST),LFREE,IPRSRDFT)
C              SRDFT(NDMAT,EXCMAT,DMAT,ESRDFT,HESMOL,
C                    DOERG,DOGRD,DOHES,DOLND,DOATR,
C                    TRIPLET,WORK,LWORK,IPRINT)

          SRDFT_SPINDNS = SRDFT_SPINDNS_SAVE

C         IF (DOATR)
C    &      ESRLTR = ESRLTR + DDOT(N2BASX,WORK(KSRAO),1,DMAT(1,JDAO),1)
C           ... for MCSRDFT csf sigma-vectors : - 2 ESRLTR cref(i)
C               NOT NEEDED because we project out CREF component in sigma vectors
C
#if SIRFCK_DEBUG > 2
          write(lupri,*) 'EXCMAT before DAXPY'
          call output(WORK(ksrao),1,10,1,10,nbast,nbast,1,lupri)
          write(lupri,*) 'FMAT before DAXPY, jsrmat=', JSRMAT
          call output(fmat(1,jsrmat),1,10,1,10,nbast,nbast,1,lupri)
#endif

                CALL DAXPY(N2BASX,1.0d0,WORK(KSRAO),1,FMAT(1,JSRMAT),1) ! add VXsr/VTsr to FXCAO

#if SIRFCK_DEBUG > 2
         write(lupri,*) 'FMAT after DAXPY, jsrmat=', JSRMAT
          call output(fmat(1,jsrmat),1,10,1,10,nbast,nbast,1,lupri)
#endif
                IF (DO_SPINDNS)
     &             CALL DAXPY(N2BASX,1.0d0,WORK(KSRAO+N2BASX),1,
     &                        FMAT(1,JSRMAT+2*NSR_DMAT),1)              !  add VXSsr/VTSsr to FXSAO

                IF (SRHYBR)
     &             CALL DCOPY(N2BASX,WORK(KSRAO+N2BASX),1,
     &                        FMAT(1,JSRMAT+1),1)
C
            END DO  ! JSRMAT = 1, NSR_DMAT
C
C
         IF (DOERG) THEN
            IF (NDOFF.NE.1 .AND. .NOT.HSROHF)
     &         CALL DAXPY(N2BASX,-1.0D0,DMAT(1,2),1,DMAT(1,1),1)
C        ... restore DC = DTOT - DV

C ECSRY and EVSRY are needed for CIGRAD, see comment in SIRFCK
C           ECSRY = -0.5*Tr( Vxcsr Dc )
C           EVSRY =     -Tr( Vxcsr Dv )
            ECSRY = -0.5D0*DDOT(N2BASX,DMAT(1,1),1,WORK(KSRAO),1)
            IF (NASHT.GT.0) THEN
               EVSRY = -DDOT(N2BASX,DMAT(1,2),1,WORK(KSRAO),1)
            ELSE
               EVSRY = 0.0D0
            END IF
            IF (HSROHF) THEN
               EVSRY = -EVSRY ! DMAT(,2) is -DV for HSROHF
               ECSRY = ECSRY - 0.5D0*EVSRY ! DMAT(,1) is DT = DC + DV for HSROHF
            END IF
         END IF ! (DOERG)
         IF (IPRFCK .GT. 1) THEN
            CALL GETTIM(T1,W1)
            WRITE(LUPRI,'(/A,2F10.3)')
     &   ' SIRFCK_srdft: CPU and WALL time used for srDFT terms       ',
     &      T1-T0,W1-W0
         END IF
#if SIRFCK_DEBUG > 2
       do i = 1,NDCandDV
         write(lupri,*) 'SIRFCK_srdft: Final FMAT no.',i
         call output(FMAT(1,i),1,nbast,1,nbast,nbast,nbast,-1,lupri)
       end do
#endif
      END IF ! (DOHFSRDFT.OR.DOMCSRDFT)
C
#if defined (VAR_OLDCODE)
--- keep print option here ??? 921201-hjaaj
C
C------------------------------------------------------
C     Write out densities and associated fock matrices.
C------------------------------------------------------
C
      IF (IPRFCK.GT.2) THEN
         CALL HEADER('Density and Fock matrices in SIRFCK_srdft',-1)
         DO I = 1, NDMAT
            WRITE (LUPRI,'(//A,I3)') ' Density matrix No.',I
            CALL OUTPUT(DMAT(1,I),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
            WRITE (LUPRI,'(//A,I3)') ' Fock matrix No.',I
            CALL OUTPUT(FMAT(1,I),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         END DO
      END IF
#endif
C
C
#if SIRFCK_DEBUG > 0
      write(lupri,*) 'Leaving SIRFCK_srdft'; flush(lupri)
#endif
 9999 CALL QEXIT('SIRFCK_srdft')
      RETURN
C
      END ! subroutine SIRFCK_srdft

#define SIRFCK_DEBUG -1
! -- end of sirius/sirfck_srdft.F --
