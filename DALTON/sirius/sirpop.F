#define SIRPOP_DEBUG -1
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
C File: sirius/sirpop.F
C
C
C  /* Deck sirpop */
      SUBROUTINE SIRPOP(INP_POPKEY,DV_in,WRK,LFREE_INPUT)
C
C Major revision March 2011 Hans Joergen Aa. Jensen
C Old version: Nov-10-85 Hans Agren, revised 910708-hjaaj/0710-hjaaj
C
C Purpose :
C    To control calculations of certain properties from SIRIUS wave function
C
C MOTECC-90: This module, SIRPOP, is described in the input/ouput
C            Documentation of MOTECC-90.
C
#include "implicit.h"
      CHARACTER*(*)  INP_POPKEY
      REAL*8         DV_in(*), WRK(*)
C
C   INFINP : IPOPTYP, FLAG(*)
C   INFIND : ISX()
C   INFORB : NBAST,...
C   INFTAP : LUIT1
C
#include "maxorb.h"
#include "mxcent.h"
#include "priunit.h"
#include "infinp.h"
#include "infind.h"
#include "inforb.h"
#include "inftap.h"
#include "infpri.h"
! nuclei: NATOMS
#include "nuclei.h"
C
C
      LOGICAL DIPOLM, QUADRM, MULLKM, FOUND
      LOGICAL FNDLAB
      CHARACTER*6  POPKEY
      CHARACTER*12 POPANA_TYPE
      REAL*8 :: DV(NNASHX), AOCC(NASHT), OCCUP(NORBT) ! automatic arrays

#if SIRPOP_DEBUG > 1
      logical first_call
      data first_call/.true./
#endif
C
C
      CALL QENTER('SIRPOP')
C
      POPKEY = INP_POPKEY
      IPRMUL_SAVE  = IPRMUL
C IPOPTYP in infinp.h: select type of population analysis
      IPOPTYP_SAVE = IPOPTYP
      IF (IPOPTYP .LE. 0) IPOPTYP = 1
      IF (POPKEY(1:4) .EQ. 'DIIS') THEN
         iprmul = -lim_poppri
         DIPOLM = .false.
         QUADRM = .false.
         MULLKM = .true.
      ELSE IF (POPKEY(1:6) .EQ. 'MCITER') THEN
         iprmul = -lim_poppri
         DIPOLM = .false.
         QUADRM = .false.
         MULLKM = .true.
      ELSE IF (POPKEY(1:5) .EQ. 'FINAL') THEN
         IF (IPRMUL .LT. 0) GO TO 9999 ! suppress all popana output
         CALL TITLER('--- SIRIUS Population Analysis ---',' ',200)
         DIPOLM = FLAG(71)
         QUADRM = FLAG(72)
         MULLKM = .true. ! Oct 26: now always make minimum popana
      ELSE
         CALL QUIT('Unrecognized POPKEY in SIRPOP: '//POPKEY)
      END IF

#if SIRPOP_DEBUG > 1
      if (first_call) then
         write (lupri,'(//A)')
     &   '  *** TEST DEBUG OUTPUT SIRPOP FIRST CALL ***'
         iprmul = 21 ! DEBUG !!!!
         first_call = .false.
      end if
#endif

C
C  *****   core allocations  *****
C
C     ***---VIRIAL---POPTRA---***
C
C     The structure of the working area will be
C
C       1) CMO      MO coefficients
C       2) T or S   kinetic energy matrix, overlap matrix
C       3) CMOCGT   MO coefficients in cgto basis
C       4) SS       overlap matrix in cgto basis
C
      KFREE_INPUT = 1
      KFREE = KFREE_INPUT
      LFREE = LFREE_INPUT
      CALL MEMGET('REAL',KCMO  ,NCMOT ,WRK,KFREE,LFREE)
C
      CALL MEMGET2('REAL','OVLP',  KOVLP  ,N2BASX,WRK,KFREE,LFREE)
      CALL MEMGET2('REAL','CMOCGT',KCMOCGT,NBAST*NOCCT,WRK,KFREE,LFREE)
      CALL MEMGET2('REAL','SS',    KSS    ,N2BASX,WRK,KFREE,LFREE)
C
C     ***** Get the MO coefficients and NO occupation numbers
C
      REWIND LUIT1
      CALL READMO (WRK(KCMO),9)
      OCCUP(1:NORBT) = 0.0D0
      DO I = 1, NISHT
         IX = ISX(I)
         OCCUP(IX) = 2.0D0
      END DO

      IF (HSROHF .OR. NASHT .LE. 1) THEN
         IF (HSROHF) THEN
            DO I = NISHT+1, NOCCT
               IX = ISX(I)
               OCCUP(IX) = 1.0D0
            END DO
         ELSE IF (NASHT .EQ. 1) THEN
            IX = ISX(NISHT+1)
            OCCUP(IX) = NACTEL
         END IF
      ELSE
         IF (POPKEY(1:6) .EQ. 'MCITER') THEN ! for 'MCITER', DV is transferred in call
            DV(1:NNASHX) = DV_in(1:NNASHX)
         ELSE IF (POPKEY(1:5) .EQ. 'FINAL') THEN
            CALL RD_SIRIFC('DV',FOUND,DV)
            IF (.NOT.FOUND) THEN
               NINFO = NINFO + 1
               WRITE (LUPRI,'(//A/)')
     &        ' INFO, occupation of active orbitals not available'//
     &        ' on SIRIFC, population analysis aborted.'
               GO TO 9999
            END IF
         ELSE
            NWARN = NWARN + 1
            WRITE (LUPRI,'(//3A/)') ' WARNING: '//
     &     ' Population analysis internal keyword "',POPKEY,
     &     '" undefined, population analysis aborted.'
            GO TO 9999
         END IF

         CALL TRA_MO_TO_NO(DV,WRK(KFREE),WRK(KCMO),AOCC,IPRMUL) ! NO or diagonalizing FDAC
C        CALL TRA_MO_TO_NO(DV,UNO,CMO,AOCC,IPRINT)

         DO I = 1, NASHT
            IX = ISX(NISHT+I)
            OCCUP(IX) = AOCC(I)
         END DO
      END IF

      IF (IPRMUL .GT. 10) THEN
         write(lupri,'(A)') 'POPANA: Occupation of all orbitals:'
         write(lupri,'(10F10.6)') OCCUP(1:NORBT)
      ELSE IF (IPRMUL .GE. 0) THEN
         write(lupri,'(A)') 'POPANA: Occupation of active orbitals:'
         write(lupri,'(10F10.6)') AOCC(1:NASHT)
      END IF
C
C     *****     Perform energy analysis
C
      CALL VIRIAL (WRK(KCMO),OCCUP,WRK(KOVLP))
C
C     *****     Transform from symmetry orbital basis to cgto basis
C
      CALL POPTRA(POPANA_TYPE,WRK(KCMO),1,NOCCT,WRK(KCMOCGT),WRK(KSS))
      IF (IPRMUL .GT. 20) THEN
         WRITE (LUPRI,'(/A)') 'SIRPOP: occuppied MOs in AO basis:'
         CALL OUTPUT(WRK(KCMOCGT),1,NBAST,1,NOCCT,NBAST,NOCCT,-1,LUPRI)
         WRITE (LUPRI,'(/A)') 'SIRPOP: Overlap matrix in SO basis:'
         CALL OUTPUT(WRK(KOVLP),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
         WRITE (LUPRI,'(/A)') 'SIRPOP: Overlap matrix in AO basis:'
         CALL OUTPUT(WRK(KSS),1,NBAST,1,NBAST,NBAST,NBAST,-1,LUPRI)
      END IF
      call memchk('after virial',wrk,1)
C
C     *****     Perform Mulliken-type population analysis
C
      IF (MULLKM) THEN
C
C     *)  POP***   matrices for accumulation of contributions
C                  to various forms of population analysis
C
         CALL MEMGET('REAL',KPOPNAB,NATOMS*NATOMS,WRK,KFREE,LFREE)
         CALL MEMGET('REAL',KPOPABI,NATOMS*NATOMS,WRK,KFREE,LFREE)
         CALL MEMGET('REAL',KPOPC  ,NBAST*NOCCT,WRK,KFREE,LFREE)
!        reuse allocation for "OVLP" for VIRIAL and MULLIKEN to "POPNET" in MULLIKEN
         KPOPNET = KOVLP
         CALL MULLIKEN (POPANA_TYPE,OCCUP,WRK(KCMOCGT),
     *                  WRK(KPOPNAB),WRK(KPOPABI),WRK(KPOPC),
     *                  WRK(KSS),WRK(KPOPNET))
      END IF
C
C     *****     Dipole moment analysis
C
      IF (IPRMUL .ge. 0) then
         KDIPM  = KFREE
         KWRK3D = KDIPM  + N2BASX*3
         CALL POP_DIPMOM (DIPOL,DIPOLM,WRK(KCMO),OCCUP, ! if DIPOLM true, then print more
     &      WRK(KDIPM),WRK(KWRK3D))
      end if
C
C     *****     Quadrupole moment analysis
C
      IF (QUADRM) THEN
         KQUMAT = KFREE
         KWRK3Q = KQUMAT + N2BASX*6
         CALL POP_QUADRP(DIPOL,WRK(KCMO),OCCUP,WRK(KQUMAT),WRK(KWRK3Q))
      END IF
C
 9999 CONTINUE
      CALL MEMREL('SIRPOP',WRK,1,1,KFREE,LFREE)
      CALL QEXIT('SIRPOP')
      IPRMUL  = IPRMUL_SAVE
      IPOPTYP = IPOPTYP_SAVE
      RETURN
      END
C  /* Deck virial */
      SUBROUTINE VIRIAL (CMO,OCCUP,T)
C
C Purpose:
C      Form the kinetic energy and print an energy analysis
C
#include "implicit.h"
C
      DIMENSION CMO(NCMOT),OCCUP(NORBT),T(NNBAST)
C
C   INFINP : POTNUC,
C   INFORB : NBAST,
C   INFOPT : EMCSCF,
C
#include "maxorb.h"
#include "priunit.h"
#include "infinp.h"
#include "inforb.h"
#include "infopt.h"
#include "infpri.h"
C
      LOGICAL   FOUND
C
C     **********     Kinetic energy
C     Read kinetic energy matrix from AOONEINT (unit LUONEL)
C
      FOUND = .FALSE.
      CALL RDONEL('KINETINT',FOUND,T,NNBAST)
      IF ( .NOT. FOUND) THEN
         WRITE (LUPRI,'(//A/A/)')
     *     ' *** Label "KINETINT" not found on AOONEINT,',
     *     '     basic information for VIRIAL routine is missing.'
         RETURN
      END IF
C
C
C     **********     Compute kinetic energy     **********
C
C              TK = Sum N  Sum C  * C  * <j/T/k>
C                    p   p j,k  pj   pk
C
C     where p goes over occupied mo's and j and k over symmetry
C     orbitals. note that only occupied orbitals are included in
C     the matrix cmo, so no skip over secondary mo's is needed.
C
C     MATBLK indicates where the current symmetry block in T matrix
C            starts.
C     IST    tells where the appropriate line in the T matrix starts.
C
      IF (IPRMUL .GE. 2) THEN
         WRITE(LUPRI,'(/A)')
     &   'Kinetic energy expectation value of each occupied MO'//
     &   ' and multiplied with occupation number'
      END IF
      TK = 0.0D0
      IP = 0
      MATBLK = 0
C
      DO 50 ISYM = 1,NSYM
         NBASI = NBAS(ISYM)
         NOCCI = NOCC(ISYM)
         IORBI = IORB(ISYM)
         IPSTRT = ICMO(ISYM)
C
         DO 40 ICC = 1,NOCCI
            IP  = IP + 1
            OCCUP_I = OCCUP(IORBI+ICC)
            IST = MATBLK
            TK_ICC = 0.0D0
C
            DO 30 J = 1,NBASI
               JORB = IPSTRT + J
               FAC  = 2.0D0*CMO(JORB)
               DO K = 1,J-1
                  TK_ICC = TK_ICC + FAC*CMO(IPSTRT+K)*T(IST+K)
               END DO
C              Take care of the case j = k
               TK_ICC = TK_ICC + CMO(JORB)*CMO(JORB)*T(IST+J)
               IST = IST + J
   30       CONTINUE
C
            IF (IPRMUL .GE. 2) THEN
               WRITE(LUPRI,'(A,I4,2F15.10)')
     &         'Kinetic energy MO',ip,TK_ICC,TK_ICC*OCCUP_I
            END IF
            TK = TK + TK_ICC * OCCUP_I
            IPSTRT = IPSTRT + NBASI
   40    CONTINUE
C
         MATBLK = MATBLK + NBASI*(NBASI + 1)/2
   50 CONTINUE
C
C     **********     Energy analysis and virial theorem     **********
C
      V   = EMCSCF - TK
      VIR = -V/TK
      IF (IPRMUL .GE. 0 .OR. IPRMUL .LT. -30) THEN
         WRITE(LUPRI,1001) EMCSCF,TK,V,POTNUC,VIR
      ELSE IF (IPRMUL .NE. 0) THEN
         WRITE(LUPRI,'(T7,A,F14.6)') 'Virial theorem: -V/T =',VIR
      END IF
 1001 FORMAT(/ 8X,'               Energy analysis'
     &       / 8X,58('-')
     &       /11X,'Total energy',T40,F18.10
     &       /11X,'Kinetic energy',T40,F18.10
     &       /11X,'Potential energy',T40,F18.10
     &       /11X,'Nuclear repulsion energy',T40,F18.10
     &       /11X,'-V/T',T40,F14.6
     &       / 8X,58('-'))
      RETURN
      END
C  /* Deck poptra */
      SUBROUTINE POPTRA (POPANA_TYPE,CMO,MO_FIRST,MO_LAST,CMOCGT,SS)
C
C Purpose: transform the mo coefficients and overlap matrix
C          from symmetry orbital basis to cgto basis.
C          Called from SIRPOP and ORBPOP
C Output:
C   CMOCGT : mo coefficients in cgto basis, order inactive,active,secondary
C   SS     : overlap matrix in cgto basis
C
#include "implicit.h"
C
      CHARACTER*12 POPANA_TYPE
      REAL*8    CMO(NCMOT)
      INTEGER   MO_FIRST,MO_LAST
      REAL*8    CMOCGT(NBAST,*), SS(NBAST,NBAST)

!   infinp.h : IPOPTYP
!   infind.h : ISX(:), ISMO(:)
!   inforb.h : NBAST,NNBAST,...
!   infpri.h : IPRMUL
!   aosotr.h : CTRAN, ITRAN, JTRAN

#include "priunit.h"
#include "maxorb.h"
#include "infinp.h"
#include "infind.h"
#include "inforb.h"
#include "infpri.h"
#include "aosotr.h"

      REAL*8, allocatable :: S(:,:) !S(NBAST,NBAST) overlap in sym.orb. b asis
      LOGICAL ANTSYM

!     Check if input is valid
      IF (MO_FIRST .LT. 1 .OR. MO_LAST .GT. NORBT .OR.
     &    MO_FIRST .GT. MO_LAST) THEN
         WRITE(LUPRI,*) 'Error POPTRA: MO range ', MO_FIRST,MO_LAST,
     &    ' is outside valid interval',1,NORBT
         CALL QUIT('Error POPTRA: MO range outside valid interval')
      END IF
C
C     Read (modified) AO integrals for population analysis
C
      allocate( S(nbast,nbast) )
      JPOPTYP = ABS(IPOPTYP)
      JPOPTYP = MOD(JPOPTYP,10)
      IF (JPOPTYP .LE. 1) THEN
C     *****   Read in overlap integrals from AOPROPER (unit LUPROP)
         CALL RDPROP('OVERLAP ',SS,ANTSYM) ! trangular, symmetric
         CALL DSPTGE(NBAST,SS,S)
         POPANA_TYPE = '   MULPOP   '
      ELSE IF (JPOPTYP .EQ. 3) THEN
C     *****   Read in modified overlap integrals from AOPROPER (unit LUPROP)
         CALL RDPROP('HJPOPOVL',S,ANTSYM) ! square
         POPANA_TYPE = '   HJPOP    '
      ELSE
         write(lupri,*) 'POPTRA: unknown IPOPTYP',IPOPTYP
         call quit('POPTRA: unknown IPOPTYP')
      END IF
C
      if (iprmul .ge. 25) then
         write (lupri,*) 'Population overlap matrix type ',
     &      popana_type, ipoptyp
         call output(S,1,nbast,1,nbast,nbast,nbast,-1,lupri)
      end if
C
C     *****     TRANSFORM THE MO COEFFICIENTS
C
C     for each mo you have nbas(isym) symmetry coefficients (cmo).
C     for each cmo you have a number of cgto coefficients (cmocgt)
C     so the transformation reads
C
C               C'  = C  * D
C                pa    pk   ka
C
C     where p indicates the mo and k the symmetry orbital. a indexes
C     the cgto's. For each k, all values of a as found in ITRAN are
C     examined.
C
      N_MOS = MO_LAST - MO_FIRST + 1
      CALL DZERO(CMOCGT,N_MOS*NBAST)

      DO IP = 1, N_MOS
         IPW  = MO_FIRST -1 + IP  ! MO number sorted inact-act-sec
         IPX  = ISX( IPW )        ! MO number sorted after symmetry
         ISYM = ISMO( IPX )
         ICC   = IPX - IORB(ISYM) ! number in symmetry

         IBASI = IBAS(ISYM)
         NBASI = NBAS(ISYM)
         ICMOI = ICMO(ISYM) + (ICC-1)*NBASI
         DO K = 1,NBASI
            KK = IBASI + K
            J  = JTRAN(KK)
            DO JJ = 1,J
               IA = ITRAN(KK,JJ)
               CMOCGT(IA,IP) =
     &            CMO(ICMOI+K)*CTRAN(KK,JJ)
            END DO
         END DO
      END DO
C
C     *****     Transform the integrals
C
C     Here we have
C
C             LOOP <a/b> = SUM D  * <k/l> * D
C              a,b         k,l  ka           lb
C
C     The order of the loops is k,a,l,b.
C
      CALL DZERO(SS,N2BASX)
C
      KLSTRT = 0
C
      DO 120 ISYM = 1,NSYM
         NBASI = NBAS(ISYM)
C
         DO 110 K=1,NBASI
            KK   = KLSTRT + K
            J    = JTRAN(KK)
            FACKA= J
            FACKA= 1.0D0/FACKA
C
            DO 100 JJ = 1,J
               IA  = ITRAN(KK,JJ)
C
               DO 90 L = 1,NBASI
                  LL = KLSTRT + L
                  M  = JTRAN(LL)
                  FACLB = M
                  FACLB = 1.0D0/FACLB
C
                  DO 80 MM = 1,M
                     IB  = ITRAN(LL,MM)
                     FAC = SIGN(FACKA,CTRAN(KK,JJ))
     &                   * SIGN(FACLB,CTRAN(LL,MM))
                     SS(IA,IB) = SS(IA,IB) + S(KK,LL)*FAC
   80             CONTINUE
   90          CONTINUE
  100       CONTINUE
  110    CONTINUE
         KLSTRT = KLSTRT + NBASI
  120 CONTINUE
C
      deallocate( S )
      RETURN
      END
C  /* Deck mulliken */
      SUBROUTINE MULLIKEN (POPANA_TYPE,OCCUP,CMOCGT,
     &                     POPNAB,POPABI,POPC,SS,POPNET)
C
C  Purpose:
C         Given the mo coefficients and overlap integrals in cgto basis,
C         to compute and print out a population analysis.
C
#include "implicit.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
C

      CHARACTER*12 POPANA_TYPE
      REAL*8    OCCUP(NORBT),CMOCGT(NBAST,NOCCT)
      REAL*8    POPNAB(NATOMS,NATOMS),POPABI(NATOMS,NATOMS),
     &          POPC(NBAST,NOCCT),
     &          SS(NBAST,NBAST),POPNET(NBAST,NBAST)
C
C Used from common blocks:
! codata.h : DEBYE, DIPSI
! infind.h : ISX(:), ISMO(:)
! inforb.h : NBAST,...
! aosotr.h : AOINFO(:,3)
! nuclei.h : NAMDEP(:), NATOMS, CHARGE(:), NUCDEG(:)
! symmet.h : FMULT(), ISYMAX()
! ccom.h   : GTOTYP(:)
!
#include "codata.h"
#include "infind.h"
#include "inforb.h"
#include "infpri.h"
#include "aosotr.h"
#include "nuclei.h"
#include "symmet.h"
#include "ccom.h"

      ! Number of GTO types:
      ! spherical: s-1, sp-4, spd-9, spdf-16, spdfg-25, spdfgh-36, spdfghi-48
      ! cartesian: s-1, sp-4, spd-10, spdf-20, spdfg-35
      REAL*8, allocatable :: POPTSM(:,:), POPNUC(:)   ! POPTSM(natoms,2), POPNUC(natoms)
      REAL*8, allocatable :: POPTYP(:,:), POPTY(:,:)  ! POPTYP(maxtypes,natoms),POPTY(maxtypes,natoms)
      REAL*8, allocatable :: POPCGT(:)                ! POPCGT(nbast)
      REAL*8      DIPTOT(3)
      CHARACTER*1 SPDCAR ! external function

      IF (IPRMUL.GE.10) THEN
         WRITE(LUPRI,'(//A/)')
     &      ' IAOINFO(1:NBAST,1:3) (shell, center, type)'
         DO IA = 1,NBAST
            WRITE(LUPRI,'(I10," : ",3I10)') IA,IAOINFO(IA,1:3)
         END DO
      END IF
C
C     *****     Prepare the raw material
C
C     at this stage
C
C         POPNAB will contain the net and overlap populations between
C                nuclei A and B, summed over all mo's
C         POPABI will be the same as popnab, but resolved for each
C                mo separately (these are written out on tape)
C         POPC   will be the same as previous, but resolved for each
C                mo separately. one line of length nbast is reserved
C                for each mo in core
C         POPNET will contain net and overlap populations between
C                cgto basis functions, summed over all MO's
C
C
C   Initialize the matrices where populations will be accumulated
C
      N2ATOMS = NATOMS*NATOMS
      CALL DZERO(POPNAB,N2ATOMS)
      CALL DZERO(POPC,  NBAST*NOCCT )
      CALL DZERO(POPNET,N2BASX)

      IF (IPRMUL .GE. 5) THEN
         LUTEMP = -99
         CALL GPOPEN(LUTEMP,' ','UNKNOWN',' ','UNFORMATTED',IDUMMY,
     &               .FALSE.)
         REWIND LUTEMP
      END IF

      DO 80 IP = 1,NOCCT
         IPX = ISX(IP)
         OCCUP_I = OCCUP(IPX)
         CALL DZERO(POPABI,N2ATOMS)
C
         DO 75 IA = 1,NBAST
            POPAB_FAC = CMOCGT(IA,IP)*OCCUP_I
            NUCA = IAOINFO(IA,2)
         IF (NUCA .GT. NATOMS) GO TO 75 ! skip auxiliary basis centers
         IF (ABS(POPAB_FAC) .LT. 1.0D-10) GO TO 75
            DO 70 IB = 1,NBAST
C
               NUCB = IAOINFO(IB,2)
            IF (NUCB .GT. NATOMS) GO TO 70 ! skip auxiliary basis centers
C
C              hjaaj Mar 2006: The factor in her1int:POPOVLINT corresponds
C                              to using SS(IB,IA) here.
               POPAB = POPAB_FAC * CMOCGT(IB,IP) * SS(IB,IA)
C
C              Distribute
C
               POPABI(NUCA,NUCB) = POPABI(NUCA,NUCB) + POPAB
               POPNAB(NUCA,NUCB) = POPNAB(NUCA,NUCB) + POPAB
               POPNET(IA,IB)     = POPNET(IA,IB)     + POPAB
C
C              (gross populations follow)
C
               POPC(IA,IP) = POPC(IA,IP) + POPAB
   70       CONTINUE ! DO 70 IB = 1,NBAST
   75    CONTINUE ! DO 75 IA = 1,NBAST
C
#if SIRPOP_DEBUG > 2
         write (lupri,*) 'popabi for orbital ',IP
         call output (popabi, 1,NATOMS,1,NATOMS,NATOMS,NATOMS,-1,lupri)
         write (lupri,*) 'popnab after orbital ',IP
         call output (popnab, 1,NATOMS,1,NATOMS,NATOMS,NATOMS,-1,lupri)
#endif
         IF (IPRMUL .GE. 5) WRITE (LUTEMP) POPABI
C
   80 CONTINUE ! DO 80 IP = 1,NOCCT
C
C     *****     compute some refined results
C
C     Now   POPTYP will contain gross populations on the cgto's
C                  of type t on center a, summed over all mo's
C           POPCGT will contain the gross populations on each cgto,
C                  summed over all mo's
C           POPNUC will contain the gross populations on each atom,
C                  summed over all mo's
C
      MAX_ITYP = 0
      DO IA = 1,NBAST
         ITYP = IAOINFO(IA,3)
         MAX_ITYP = MAX(MAX_ITYP, ITYP)
      END DO

      allocate( POPTYP(MAX_ITYP,NATOMS), POPTY(MAX_ITYP,NATOMS),
     &          POPCGT(NBAST), POPNUC(NATOMS) )

      CALL DZERO(POPTYP, NATOMS*MAX_ITYP)
      CALL DZERO(POPCGT, NBAST)
C
      DO IA = 1,NBAST
         NUC  = IAOINFO(IA,2)
         ITYP = IAOINFO(IA,3)
         DO IP = 1,NOCCT
            POPTYP(ITYP,NUC) = POPTYP(ITYP,NUC) + POPC(IA,IP)
            POPCGT(IA)       = POPCGT(IA)       + POPC(IA,IP)
         END DO
      END DO
C
      DO NUCA = 1,NATOMS
         POPA_TOT= 0.0D0
         DO NUCB = 1,NATOMS
            POPA_TOT = POPA_TOT + POPNAB(NUCA,NUCB)
         END DO
         POPNUC(NUCA) = POPA_TOT
      END DO
C
C     *****     Now just write everything out in neat order
C
C     Populations between centers
C
      if (iprmul .ge. 1) then
      WRITE (LUPRI,1004) POPANA_TYPE
 1004 FORMAT(//6X,'Total net, overlap, and gross populations,',
     &            ' summed over all MOs',/6X,'Type:',A)
C
      IEND = 0
    5    IST  = IEND + 1
         IEND = MIN(NATOMS, IEND + 10)
         IF (IEND .EQ. NATOMS) THEN
            WRITE (LUPRI,1009) (NAMDEP(NUC),NUC=IST,IEND),'Gross '
         ELSE
            WRITE (LUPRI,1009) (NAMDEP(NUC),NUC=IST,IEND)
         END IF
         WRITE (LUPRI,'()')
         DO 140 NUCA = 1,NATOMS
            POPNAB_MAX = MAXVAL(POPNAB(NUCA,IST:IEND))
            POPNAB_MIN = MINVAL(POPNAB(NUCA,IST:IEND))
         IF (POPNAB_MAX .LT. 1.0D-4 .AND. POPNAB_MIN .GT. -1.0D-4)
     &      GO TO 140
            IF (IEND .EQ. NATOMS) THEN
               WRITE (LUPRI,1012)
     &         NAMDEP(NUCA),(POPNAB(NUCA,NUCB),NUCB=IST,IEND),
     &         POPNUC(NUCA)
            ELSE
               WRITE (LUPRI,1012)
     &         NAMDEP(NUCA),(POPNAB(NUCA,NUCB),NUCB=IST,IEND)
            END IF
  140    CONTINUE
      IF (IEND.LT.NATOMS)   GO TO 5
      end if
C
      IF ( IPRMUL .GE. 5 ) THEN
         WRITE (LUPRI,1001) POPANA_TYPE
 1001    FORMAT(//6X,'Net, overlap, and gross populations, '
     &              ,' contributions from individual MOs'
     &           /6X,'Type:',A)
         REWIND LUTEMP
         ISYM = 1
         DO 130 IP = 1,NOCCT
            IPX = ISX(IP)
            IP_SYM = ISMO( IPX )
            WRITE (LUPRI,1002) IP, OCCUP(IPX), IP_SYM
 1002       FORMAT (/6X,'Molecular orbital number',I4,
     &      ', occupation',F8.5,', symmetry',I3)
C
            READ (LUTEMP) POPABI
            IEND = 0
    3          IST  = IEND + 1
               IEND = MIN(NATOMS, IEND + 10)
               IF (IEND .EQ. NATOMS) THEN
                  WRITE (LUPRI,1009) (NAMDEP(NUC),NUC=IST,IEND),'Gross '
               ELSE
                  WRITE (LUPRI,1009) (NAMDEP(NUC),NUC=IST,IEND)
               END IF
               WRITE (LUPRI,'()')
               DO NUCA = 1,NATOMS
                  POPABI_MAX = MAXVAL(POPABI(NUCA,IST:IEND))
                  POPABI_MIN = MINVAL(POPABI(NUCA,IST:IEND))
               IF (POPABI_MAX .LT. 1.0D-4 .AND. POPABI_MIN .GT. -1.0D-4)
     &            CYCLE
                  IF (IEND .EQ. NATOMS) THEN
                     PAI = DSUM(NATOMS,POPABI(NUCA,1),NATOMS)
                     WRITE (LUPRI,1012)
     &               NAMDEP(NUCA),(POPABI(NUCA,NUCB),NUCB=IST,IEND),PAI
                  ELSE
                     WRITE (LUPRI,1012)
     &               NAMDEP(NUCA),(POPABI(NUCA,NUCB),NUCB=IST,IEND)
                  END IF
               END DO
            IF (IEND.LT.NATOMS)   GO TO 3
  130    CONTINUE
         CALL GPCLOSE(LUTEMP,'DELETE')
      END IF
C
C     Gross populations of cgto's
C
      IF (IPRMUL.GE.10) THEN
         WRITE (LUPRI,1005) POPANA_TYPE
 1005    FORMAT (//6X,'Partial orbital gross populations:',
     &   /6X,'Gross populations of AO basis functions for each MO',
     &   /6X,'Type:',A)
         DO 160 IP = 1,NOCCT
            IPX = ISX(IP)
            IP_SYM = ISMO( IPX )
            WRITE (LUPRI,1002) IP, OCCUP(IPX), IP_SYM
            WRITE (LUPRI,1006) (IA,POPC(IA,IP),IA=1,NBAST)
  160    CONTINUE
 1006    FORMAT (10(I4,F8.4))
      END IF
C
      if (iprmul .ge. 4) then
         WRITE (LUPRI,1007) POPANA_TYPE
         !old! WRITE (LUPRI,1006) (IA,POPCGT(IA),IA = 1,NBAST)
         N_ZERO = 0
         DO IA = 1, NBAST
            NUC  = IAOINFO(IA,2)
            ITYP = IAOINFO(IA,3)
            IF (ABS(POPCGT(IA)) .LT. 1.0D-5) THEN
               N_ZERO = N_ZERO + 1
               WRITE(LUPRI,'(I5,2X,A,2X,2A)')
     &         IA, NAMDEP(NUC), GTOTYP(ITYP),' Less than 1.0e-5'
            ELSE
               WRITE(LUPRI,'(I5,2X,A,2X,A,F10.4)')
     &         IA, NAMDEP(NUC), GTOTYP(ITYP),POPCGT(IA)
            END IF
         END DO
         POPTOT = DSUM(NBAST,POPCGT,1)
         WRITE (LUPRI,'(/A,F10.4/A,I5,A,I5)')
     &   ' Sum = total electronic charge  :',POPTOT,
     &   ' No. of AOs with gross population < 1.0e-5:',N_ZERO,
     &   ' out of',NBAST
      end if
 1007 FORMAT(//6X,'Total gross populations of AO basis functions,',
     &            ' summed over all MOs'/6X,'Type:',A)
C
C     GROSS POPULATIONS OF ORBITAL TYPES
C
      IF (IPRMUL.GE.5) THEN
         WRITE (LUPRI,1008) POPANA_TYPE
 1008    FORMAT(//6X,'Partial gross population of AO basis',
     &              ' functions for each MO',
     &           /6X,'distributed over AO types for each center',
     &           /6X,'Type:',A)
         DO 200 IP = 1,NOCCT
            IPX = ISX(IP)
            IP_SYM = ISMO( IPX )
            WRITE (LUPRI,1002) IP,OCCUP(IPX),IP_SYM
C
            CALL DZERO(POPTY, MAX_ITYP*NATOMS)
C
            NTYP = 0
            DO IA = 1,NBAST
               NUC  = IAOINFO(IA,2)
               ITYP = IAOINFO(IA,3)
               NTYP = MAX(NTYP,ITYP)
               POPTY(ITYP,NUC) = POPTY(ITYP,NUC) + POPC(IA,IP)
            END DO
C
            IEND = 0
    7       IST  = IEND + 1
            IEND = MIN(NATOMS,IEND + 10)
            WRITE (LUPRI,1009) (NAMDEP(NUC),NUC = IST,IEND)
            WRITE (LUPRI,'()')
            DO 190 ITYP = 1,NTYP
               POPTY_MAX = MAXVAL(POPTY(ITYP,IST:IEND))
               POPTY_MIN = MINVAL(POPTY(ITYP,IST:IEND))
            IF (POPTY_MAX .LT. 1.0D-4 .AND. POPTY_MIN .GT. -1.0D-4)
     &         GO TO 190
               WRITE (LUPRI,1010)
     &         GTOTYP(ITYP),(POPTY(ITYP,NUC), NUC=IST,IEND)
  190       CONTINUE
            IF (IEND.LT.NATOMS)   GO TO 7
  200    CONTINUE
      END IF

 1009 FORMAT (/11X,A6,(11(4X,A6)))
 1010 FORMAT (3X,A4,10F10.4)
 1012 FORMAT (1X,A6,10F10.4)
C
      if (iprmul .gt. 0) then

      allocate( POPTSM(natoms,2) )

      WRITE (LUPRI,1013) POPANA_TYPE
 1013 FORMAT(/6X,'Total gross population of AO basis',
     &           ' functions, summed over all MOs',
     &       /6X,'distributed over AO types for each center',
     &       /6X,'Type:',A)

      IEND = 0
    9 IST  = IEND + 1
      IEND = MIN(NATOMS, IEND + 10)
      WRITE (LUPRI,1009) (NAMDEP(NUC),NUC = IST,IEND)
      WRITE (LUPRI,'()')
      LQ = 0
      POPTSM(IST:IEND,1:2) = 0.0D0
      DO 210 ITYP = 1,MAX_ITYP
         DO NUC = IST,IEND
            POPTSM(NUC,2) = POPTSM(NUC,2) + POPTYP(ITYP,NUC)
         END DO
         IF (LQ .GT. 0) THEN
            POPTYP_MAX = MAXVAL(POPTYP(ITYP,IST:IEND))
            POPTYP_MIN = MINVAL(POPTYP(ITYP,IST:IEND))
            IF (POPTYP_MAX .GE. 1.0D-4 .OR. POPTYP_MIN .LE. -1.0D-4)
     &         WRITE (LUPRI,1010)
     &         GTOTYP(ITYP),(POPTYP(ITYP,NUC),NUC=IST,IEND)
         END IF

      IF (GTOTYP(ITYP+1)(1:1) .EQ. GTOTYP(ITYP)(1:1)) GO TO 210
C        for cartesian GTOTYP(*)(1:1) will be 's', 'p', etc.
C        for spherical GTOTYP(*)(1:1) will be '1', '2', etc.
C        thus: when char 1 changes so does l quantum number and
C        using GTOTYP to decide works both for cartesian and spherical

         WRITE (LUPRI,1010) SPDCAR(LQ),(POPTSM(NUC,2), NUC=IST,IEND)
         WRITE (LUPRI,'()')
         POPTSM(IST:IEND,1) = POPTSM(IST:IEND,1) + POPTSM(IST:IEND,2)
         POPTSM(IST:IEND,2) = 0.0D0
         LQ = LQ + 1
  210 CONTINUE
      WRITE (LUPRI,1010) 'All',(POPTSM(NUC,1), NUC=IST,IEND)
      IF (IEND.LT.NATOMS)   GO TO 9
      deallocate( poptsm )

      end if ! iprmul .gt. 0
C
C     POPULATION at EACH center
C
      IF (IPRMUL.GE.6) THEN
        WRITE (LUPRI,1014) POPANA_TYPE
 1014 FORMAT (/6X,'Partial gross population of the centers',
     *            ' from each MO'/6X,'Type:',A)
C
        DO 240 IP = 1,NOCCT
          POPABI(1:NATOMS,1) = 0.0D0
          DO IA = 1,NBAST
            NUC = IAOINFO(IA,2)
            POPABI(NUC,1) = POPABI(NUC,1) + POPC(IA,IP)
          ENDDO
C
          IPX = ISX(IP)
          IP_SYM = ISMO( IPX )
          WRITE (LUPRI,1002) IP, OCCUP(IPX), IP_SYM
          WRITE (LUPRI,1015) (NAMDEP(NUC),POPABI(NUC,1),NUC=1,NATOMS)
c1015     FORMAT (4(1X,A6,F10.4))
 1015     FORMAT (5(1X,A6,F8.2,' ;'))
  240 CONTINUE
      END IF
C
      POPTOT_E = DSUM(NATOMS,POPNUC,1)
C
C     Add effective nuclear charges (nuclear charge minus ECP charge)
C     Calculate dipole moment based on atomic charges
C
      DIPTOT(1:3) = 0.0D0
      NUC = 0
      DO IATOM = 1, NUCIND

         Q_EFF = CHARGE(IATOM)
         N_DEG = NUCDEG(IATOM)
         DO I = 1, N_DEG
            NUC = NUC + 1
            POPNUC(NUC) = Q_EFF - POPNUC(NUC)
         END DO

         FAC = FMULT(ISTBNU(IATOM))*POPNUC(NUC)
         DO ICOOR = 1,3
            IF (ISYMAX(ICOOR,1) .EQ. 0) THEN
               DIPTOT(ICOOR) = DIPTOT(ICOOR) + FAC*CORD(ICOOR,IATOM)
            END IF
         END DO

      END DO

      POPTOT = DSUM(NATOMS,POPNUC,1)
      DIPMOM = SQRT(DIPTOT(1)**2 + DIPTOT(2)**2 + DIPTOT(3)**2)

 2015 FORMAT ('@ ',A12,10(A6,F6.2,'; ')/,('@',T15,10(A6,F6.2,'; ')))
      IF (iprmul .lt. 0) then
C     ... only print max -iprmul populations in each iteration

         mnuc = min(NATOMS,-iprmul)
         WRITE (LUPRI,2015) POPANA_TYPE,
     &      (NAMDEP(NUC),POPNUC(NUC),NUC=1,mnuc)

      else

         CALL HEADER('Total atomic gross populations',5)
         WRITE (LUPRI,2015) POPANA_TYPE,
     &      (NAMDEP(NUC),POPNUC(NUC),NUC=1,NATOMS)
         WRITE (LUPRI,'(/A,F10.4)')
     &   '     Sum = total charge:',POPTOT

       IF (IPRMUL .GE. 2) THEN
       ! note: DIPMOM cannot be expected to be accurate, it will only
       ! be accurate if the local dipole moments on each atom are zero.
       ! /hjaaj Mar 2017
         WRITE (LUPRI,'(/A)')
     &   ' Molecular dipole moment calculated from gross populations'
         WRITE (LUPRI,'(17X,A,15X,A,10X,A,4(/A,3F19.6))')
     &             'au','Debye','C m (/(10**-30)',
     &             ' x ',DIPTOT(1),DEBYE*DIPTOT(1),DIPSI*DIPTOT(1),
     &             ' y ',DIPTOT(2),DEBYE*DIPTOT(2),DIPSI*DIPTOT(2),
     &             ' z ',DIPTOT(3),DEBYE*DIPTOT(3),DIPSI*DIPTOT(3),
     &             'Tot',DIPMOM, DEBYE*DIPMOM, DIPSI*DIPMOM
      END IF

      end if
C
C     NET and overlap populations between cgto basis functions - sum

      IF (IPRMUL.GE.8) THEN
         WRITE (LUPRI,1017) POPANA_TYPE
 1017    FORMAT(//6X,'Total net and overlap populations between the AO',
     &          ' basis functions'
     &          /6X,'Summed over all MOs'/6X,'Type:',A)
C
         IEND = 0
   12    IST  = IEND + 1
         IEND = MIN(NBAST, IEND + 10)
         WRITE (LUPRI,1018) (IB,IB=IST,IEND)
 1018    FORMAT (/8X,'AO',10I9)
         WRITE (LUPRI,'(A)') '     AO'
         DO IA=1,NBAST
            POPNET_MAX = MAXVAL(POPNET(IA,IST:IEND))
            POPNET_MIN = MINVAL(POPNET(IA,IST:IEND))
         IF (POPNET_MAX .LT. 1.0D-4 .AND. POPNET_MIN .GT. -1.0D-4)
     &      CYCLE
            WRITE(LUPRI,'(I7,5X,10F9.4)') IA,(POPNET(IA,IB),IB=IST,IEND)
         END DO
         IF (IEND.LT.NBAST)   GO TO 12
      END IF
C
      deallocate( POPTYP, POPTY, POPCGT, POPNUC )
C
      RETURN
      END
C  /* Deck pop_dipmom */
      SUBROUTINE POP_DIPMOM (DIPOL,FULL_PRINT,CMO,OCCUP,DIPMAT,WRK)
C
C PURPOSE:
C     Compute the electronic and total dipole moments
C
#include "implicit.h"
#include "priunit.h"
C
      REAL*8  DIPOL(3) ! out
      REAL*8  CMO(NCMOT), OCCUP(NORBT) ! in
      REAL*8  DIPMAT(NBAST,NBAST,3), WRK(*) ! scratch
      LOGICAL FULL_PRINT
C
C inforb.h : NBAST,...
C nuclei.h : CHRN, COOO
C
#include "inforb.h"
#include "mxcent.h"
#include "nuclei.h"
C
      REAL*8  DIPNUC(3)
      LOGICAL ANTSYM
C
      CALL HEADER('Dipole moment analysis',5)
C
C     *****     READ IN THE DIPOLE MOMENT INTEGRALS
C
      CALL RDPROP('XDIPLEN ',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,DIPMAT(1,1,1))
      CALL RDPROP('YDIPLEN ',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,DIPMAT(1,1,2))
      CALL RDPROP('ZDIPLEN ',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,DIPMAT(1,1,3))
C
C     *****     Compute the electronic contribution to dipole moment
C
      IF (FULL_PRINT) WRITE (LUPRI,1002)
 1002 FORMAT(6X,'Orbital',4X,'Sym.',6X,'X',11X,'Y',11X,'Z',
     &   5X,'Occ.number')

      DIPOL(1:3) = 0.0D0
C
      DO 50 ISYM = 1,NSYM
         NBASI = NBAS(ISYM)
         NOCCI = NOCC(ISYM)
         IORBI = IORB(ISYM)
         IBASI = IBAS(ISYM)
C
         DO 40 ICC = 1,NOCCI
            JCMO  = ICMO(ISYM) + (ICC-1)*NBASI
            OCCUP_I = OCCUP(IORBI+ICC)
            DX = 0.0D0
            DY = 0.0D0
            DZ = 0.0D0
C
            DO 30 J=1,NBASI
               FAC = CMO(JCMO+J)*OCCUP_I
C
               DO 20 K = 1,(J-1)
                  DENS = 2.0D0*FAC*CMO(JCMO+K)
                  DX = DX + DENS*DIPMAT(IBASI+K,IBASI+J,1)
                  DY = DY + DENS*DIPMAT(IBASI+K,IBASI+J,2)
                  DZ = DZ + DENS*DIPMAT(IBASI+K,IBASI+J,3)
   20          CONTINUE
C
C              Case k = j, divide by two
C              because no (j,k) permutation exist
C
               DENS = FAC*CMO(JCMO+J)
               DX = DX + DENS*DIPMAT(IBASI+J,IBASI+J,1)
               DY = DY + DENS*DIPMAT(IBASI+J,IBASI+J,2)
               DZ = DZ + DENS*DIPMAT(IBASI+J,IBASI+J,3)
   30       CONTINUE
C
            IF (ABS(DX) .LT. 1.d-12)   DX = 0.0D0
            IF (ABS(DY) .LT. 1.d-12)   DY = 0.0D0
            IF (ABS(DZ) .LT. 1.d-12)   DZ = 0.0D0
            DIPOL(1) = DIPOL(1) - DX
            DIPOL(2) = DIPOL(2) - DY
            DIPOL(3) = DIPOL(3) - DZ
            IF (FULL_PRINT) THEN
               IP = IORBI + ICC
               WRITE (LUPRI,1003) IP,ISYM,DX,DY,DZ,OCCUP_I
 1003          FORMAT(3X,2I8,4F12.6)
            END IF
C
   40    CONTINUE ! ICC = 1, NOCCI
C
   50 CONTINUE
C
C     To obtain exactly zero results in cases where symmetry
C     dictates that the dipole moment must vanish, explicitly
C     set the components to zero
C
      IF (ABS(DIPOL(1)) .LT. 1.d-12)   DIPOL(1) = 0.0D0
      IF (ABS(DIPOL(2)) .LT. 1.d-12)   DIPOL(2) = 0.0D0
      IF (ABS(DIPOL(3)) .LT. 1.d-12)   DIPOL(3) = 0.0D0

      ! calculate DIPNUC(1:3) nuclear contribution to dipole moment
      DIPNUC(1:3) = 0.0D0
      DO I = 1, NUCDEP
         DIPNUC(1) = DIPNUC(1) + COOO(1,I)*CHRN(I)
         DIPNUC(2) = DIPNUC(2) + COOO(2,I)*CHRN(I)
         DIPNUC(3) = DIPNUC(3) + COOO(3,I)*CHRN(I)
      END DO
C
C     *****     Print out the total dipole moments
C
      WRITE(LUPRI,'()')
      WRITE(LUPRI,1005) 'Electronic',(DIPOL(I),I=1,3)
      WRITE(LUPRI,1005) 'Nuclear   ',(DIPNUC(I),I=1,3)
      DIPOL(1:3) = DIPOL(1:3) + DIPNUC(1:3) ! add nuclear dipole moment
      WRITE(LUPRI,1005) 'Total     ',(DIPOL(I),I=1,3)
 1005 FORMAT(9X,A,3F12.6)
C
C     MAGNITUDE
C
      DIPITO = DIPOL(1)**2 + DIPOL(2)**2 + DIPOL(3)**2
      DIPITO = SQRT(DIPITO)
      DIPITD = DIPITO * 2.5415D0
      WRITE (LUPRI,1006) DIPITO,DIPITD
 1006 FORMAT (/15X,'Total dipole moment (a.u.)  = ',F10.6,
     *        /15X,'Total dipole moment (Debye) = ',F10.6)
C
      RETURN
      END
C  /* Deck pop_quadrp */
      SUBROUTINE POP_QUADRP (DIPOL,CMO,OCCUP,QUMAT,WRK)
C
C  Purpose: Compute the quadrupole moments
C
C based on release 82 09 01
C 900709-hjaaj: corrected error in diagonalization of quadrupole tensor
C    relative to mass center (off-diagonal elements were from tensor
C    relative to origo).  Print <r2>.
C
#include "implicit.h"
#include "priunit.h"
C
      REAL*8    DIPOL(3),CMO(NCMOT),OCCUP(NORBT) ! in
      REAL*8    QUMAT(NBAST,NBAST,6),WRK(*) ! scratch
C
C inforb.h : NCMOT,NORBT,NBAST,...
C infpri.h : IPRMUL
C nuclei.h : CHRN, COOO
C
#include "inforb.h"
#include "infpri.h"
#include "mxcent.h"
#include "nuclei.h"
#include "orgcom.h"
C
      REAL*8    QUPOL(6),ELQPOL(6)
      REAL*8    A(6),EIVR(3,3),QOPOL(6),QQFAC(3)
      REAL*8    QPOL_nuc(6),QPOL_tot(6)
C
      LOGICAL ANTSYM, also_CMXYZ
C
      CALL HEADER('Quadrupole moment analysis',5)
C
C     *****     Read in the quadrupole moment integrals
C
      CALL RDPROP('XXSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,1))
      CALL RDPROP('YYSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,2))
      CALL RDPROP('ZZSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,3))
      CALL RDPROP('XYSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,4))
      CALL RDPROP('XZSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,5))
      CALL RDPROP('YZSECMOM',WRK,ANTSYM)
      CALL DSPTGE(NBAST,WRK,QUMAT(1,1,6))
C
C     *****     Compute the electronic contribution to quadrupole moment
C
      QQFAC(1:3) = CMXYZ(1:3) - DIPORG(1:3)
#if SIRPOP_DEBUG > 0
      write(lupri,*) 'DIPORG',DIPORG(1:3)
      write(lupri,*) 'CMXYZ ',CMXYZ(1:3)
      write(lupri,*) 'QQFAC ',QQFAC(1:3)
      write(lupri,*) 'DIPOL ',DIPOL(1:3)
#endif
      QQsum = DASUM(3,QQFAC,1)
      also_CMXYZ = QQsum .gt. 1.d-6 ! only calculate for CMXYZ if DIPORG is not center-of-mass
      IF (also_CMXYZ) THEN
         WRITE(LUPRI,'(A,3(1X,F10.5),A)')
     &   ' Origin of second order moments:', DIPORG(1:3), ' bohr'
      ELSE
         WRITE(LUPRI,'(A,3(1X,F10.5),A)')
     &   ' Second order moments are relative to center-of-mass:',
     &   CMXYZ(1:3), ' bohr'
      END IF
!     IF (IPRMUL .GE. 1) THEN
         WRITE(LUPRI,1002)
!     END IF
 1002 FORMAT(/' Occupation weighted orbital second order moments',
     *       /' (except <r2> which shows spatial extent of orbital)'
     *      //' Orbital',6X,'XX',8X,'YY',8X,'ZZ',8X,'XY',8X,'XZ',
     *         8X,'YZ',8X,'RR         <r2>',/)
C
      ELQPOL(1:6) = 0.0D0
C
      DO 90 ISYM = 1,NSYM
         NBASI = NBAS(ISYM)
         NOCCI = NOCC(ISYM)
         IORBI = IORB(ISYM)
         IBASI = IBAS(ISYM)
C
         DO 80 ICC = 1,NOCCI
            JCMO  = ICMO(ISYM) + (ICC-1)*NBASI
            OCCUP_I = OCCUP(IORBI+ICC)
            QUPOL(1:6) = 0.0D0
C
            DO 60 J=1,NBASI
               JORB = JCMO + J
C
               DO 40 K = 1,(J-1)
                  FAC = 2.0D0*CMO(JORB)*CMO(JCMO+K)
                  DO 40 ICOMP = 1,6
                     QUPOL(ICOMP) = QUPOL(ICOMP)
     1                            + FAC*QUMAT(IBASI+K,IBASI+J,ICOMP)
   40          CONTINUE
C
C              CASE J = K, DIVIDE BY TWO BECAUSE
C              NO (J,K) PERMUTATION EXIST
C
               FAC = CMO(JORB)*CMO(JORB)
               DO 50 ICOMP = 1,6
                  QUPOL(ICOMP) = QUPOL(ICOMP)
     1                         + FAC*QUMAT(IBASI+J,IBASI+J,ICOMP)
   50          CONTINUE
   60       CONTINUE
C
C           R2 = < r**2 > for this orbital
            R2 = QUPOL(1) + QUPOL(2) + QUPOL(3)
C
            IF (ABS(QUPOL(4)).LT.1.D-12)   QUPOL(4) = 0.0D0
            IF (ABS(QUPOL(5)).LT.1.D-12)   QUPOL(5) = 0.0D0
            IF (ABS(QUPOL(6)).LT.1.D-12)   QUPOL(6) = 0.0D0
            DO 70 ICOMP = 1,6
               QUPOL(ICOMP)  = QUPOL(ICOMP)*OCCUP_I
               ELQPOL(ICOMP) = ELQPOL(ICOMP) - QUPOL(ICOMP)
   70       CONTINUE
            RR = QUPOL(1) + QUPOL(2) + QUPOL(3)
            IF (IPRMUL .GE. 0) THEN
               IP = IORBI + ICC
               WRITE (LUPRI,1003) IP,(QUPOL(ICOMP),ICOMP=1,6),RR,R2
 1003          FORMAT(I5,6X,7(1X,F9.4),1X,F11.4)
            END IF
C
   80    CONTINUE ! ICC = 1, NOCCI
C
   90 CONTINUE

! calculate QPOL_nuc(1:6), the nuclear contribution to qaudrupole moment

      QPOL_nuc(1:6) = 0.0D0
      DO I = 1, NUCDEP
         QPOL_nuc(1) = QPOL_nuc(1) + CHRN(I)*COOO(1,I)*COOO(1,I)
         QPOL_nuc(2) = QPOL_nuc(2) + CHRN(I)*COOO(2,I)*COOO(2,I)
         QPOL_nuc(3) = QPOL_nuc(3) + CHRN(I)*COOO(3,I)*COOO(3,I)
         QPOL_nuc(4) = QPOL_nuc(4) + CHRN(I)*COOO(1,I)*COOO(2,I)
         QPOL_nuc(5) = QPOL_nuc(5) + CHRN(I)*COOO(1,I)*COOO(3,I)
         QPOL_nuc(6) = QPOL_nuc(6) + CHRN(I)*COOO(2,I)*COOO(3,I)
      END DO
C
C     *****     Print out the total electronic quadrupole moments
C     *****     Print out the nuclear quadrupole moments
C     *****     Print out the total quadrupole moments
C
 1004 FORMAT(A,6(1X,F9.4),'    trace =',1X,F9.4)
      SUM_e = ELQPOL(1) + ELQPOL(2) + ELQPOL(3)
      SUM_n = QPOL_nuc(1) + QPOL_nuc(2) + QPOL_nuc(3)
      QPOL_tot(1:6) = QPOL_nuc(1:6) + ELQPOL(1:6)
      SUM_tot = QPOL_tot(1) + QPOL_tot(2) + QPOL_tot(3)
      WRITE(LUPRI,1004) ' Electronic',ELQPOL,SUM_e
      WRITE(LUPRI,1004) ' Nuclear   ',QPOL_nuc,SUM_n
      WRITE(LUPRI,1004) ' Total     ',QPOL_tot,SUM_tot
C
C
C     *****     Quadrupole moments relative to mass center
C
      if (also_CMXYZ) then
         QOPOL(1)=QPOL_tot(1)-2*QQFAC(1)*DIPOL(1)
         QOPOL(2)=QPOL_tot(2)-2*QQFAC(2)*DIPOL(2)
         QOPOL(3)=QPOL_tot(3)-2*QQFAC(3)*DIPOL(3)
         QOPOL(4)=QPOL_tot(4)-  QQFAC(1)*DIPOL(2)-QQFAC(2)*DIPOL(1)
         QOPOL(5)=QPOL_tot(5)-  QQFAC(1)*DIPOL(3)-QQFAC(3)*DIPOL(1)
         QOPOL(6)=QPOL_tot(6)-  QQFAC(2)*DIPOL(3)-QQFAC(3)*DIPOL(2)
         SUMR    =QOPOL(1) + QOPOL(2) + QOPOL(3)
         WRITE(LUPRI,1007) CMXYZ(1:3),QOPOL,SUMR
 1007 FORMAT(/10X,'Quadrupole moments relative to mass center',
     *       3(1X,F10.6),//10X,6(1X,F9.4),'; Trace',1X,F9.4)
      end if ! also_CMXYZ
C
C     *****     Diagonalize quadrupole moment tensor
C
      IF (also_CMXYZ) THEN
         ITURN = 1 ! first DIPORG, then CMXYZ
      ELSE
         ITURN = 2 ! already CMXYZ
      END IF
      A(1)=0.5D0*(3.0D0*QPOL_tot(1)-SUM_tot)
      A(3)=0.5D0*(3.0D0*QPOL_tot(2)-SUM_tot)
      A(6)=0.5D0*(3.0D0*QPOL_tot(3)-SUM_tot)
      A(2)=QPOL_tot(4)*1.5D0
      A(4)=QPOL_tot(5)*1.5D0
      A(5)=QPOL_tot(6)*1.5D0
C
  145 IF (ITURN .EQ. 1) THEN
         WRITE(LUPRI,1008) DIPORG(1:3)
      ELSE
         WRITE(LUPRI,1009) CMXYZ(1:3)
      END IF
 1008 FORMAT(/6X,'Diagonalization of quadrupole tensor, origin',
     &          3(1X,F10.6))
 1009 FORMAT(/6X,'Diagonalization of quadrupole tensor relative',
     &          ' to mass center',3(1X,F10.6))
      WRITE(LUPRI,'(6X,A)') 'The quadrupole tensor:'
      call outpak(a,3,1,lupri)
      CALL DUNIT(EIVR,3)
      CALL JACO_THR(A,EIVR,3,3,3,0.0D0)
      A(2)=A(3)
      A(3)=A(6)
      WRITE(LUPRI,140)
  140 FORMAT(/15X,'Eigenvalues',16X,'Eigenvectors')
      IEND=0
      DO 141 I=1,3
         IST =IEND+1
         IEND=IEND+3
         WRITE(LUPRI,142)A(I),EIVR(1:3,I)
  142    FORMAT(5X,F20.6,10X,3F10.6)
  141 CONTINUE

      IF (ITURN.EQ.1) THEN
         ITURN = 2
C
         A(1)=0.5D0*(3.0D0*QOPOL(1)-SUMR)
         A(3)=0.5D0*(3.0D0*QOPOL(2)-SUMR)
         A(6)=0.5D0*(3.0D0*QOPOL(3)-SUMR)
         A(2)=QOPOL(4)*1.5D0
         A(4)=QOPOL(5)*1.5D0
         A(5)=QOPOL(6)*1.5D0
         GO TO 145
C     ^-----------
      END IF
C
      WRITE(LUPRI,'(/6X,A)') 'End of quadrupole moment analysis'
      RETURN
      END

      SUBROUTINE ORBPOP(CMO,A_OCC,MO_first,MO_last, print_threshold)
!
!  Hans Jørgen Aa. Jensen, Sep. 2026. Based on subroutine mulliken.
!
!  Purpose:
!     Print occupation of each cgto shell for requested MOs
!
#include "implicit.h"
#include "priunit.h"

      INTEGER   :: MO_first,   MO_last
      REAL*8    :: CMO(NCMOT), A_OCC(NASHT), print_threshold

! Used from common blocks:
!   infinp.h : IPOPTYP
!   infind.h : ISX(:), ISMO(:)
!   inforb.h : NBAST,..
!   aosotr.h : AOINFO(:,3)
!   nuclei.h : NAMDEP(:), NATOMS
!   ccom.h   : GTOTYP(:)
#include "mxcent.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "infinp.h"
#include "infind.h"
#include "inforb.h"
#include "aosotr.h"
#include "nuclei.h"
#include "ccom.h"
!

      INTEGER, parameter  :: NMO_perline = 10 ! number of MOs printed per line
      INTEGER             :: IPX(NMO_perline), IPX_sym(NMO_perline)
      REAL*8              :: OCCUP(NMO_perline)
      INTEGER             :: N_MOS, NAO_types

      CHARACTER*12 POPANA_TYPE ! MULPOP or HJPOP, set in POPTRA
      ! Number of GTO types:
      ! spherical: s-1, sp-4, spd-9, spdf-16, spdfg-25, spdfgh-36, spdfghi-48
      ! cartesian: s-1, sp-4, spd-10, spdf-20, spdfg-35
      REAL*8, allocatable :: SS(:,:), POP_mos(:,:)     ! SS(NBAST,NBAST), POP_mos(NBAST,N_MOS)
      REAL*8, allocatable :: CMO_cgto(:,:)             ! CMO_cgto(NBAST,N_MOS)
      REAL*8, allocatable :: POPTYP_mo(:,:)            ! POPTYP_mo(NAO_types,NMO_perline)

      REAL*8, allocatable :: POPABI(:,:,:)             ! POPABI(NATOMS,NATOMS,N_MOS)

      INTEGER, allocatable      :: IAO_type(:)
      CHARACTER*11, allocatable :: NAMTYP_AO(:)

      CHARACTER*1 SPDCAR ! external function

#if SIRPOP_DEBUG > 2
         WRITE(LUPRI,'(//A/)')
     &      ' ORBPOP: IAOINFO(1:NBAST,1:3) (shell, center, type)'
         DO IA = 1,NBAST
            WRITE(LUPRI,'(I10," : ",3I10)') IA,IAOINFO(IA,1:3)
         END DO
#endif

!     Step 1: get (modified) overlap SS and CMO_cgto, mo coefficients in cgto basis,
!             check if range MO_first:MO_last is valid

      N_MOS = MO_last - MO_first + 1
      allocate( CMO_cgto(NBAST,N_MOS), SS(NBAST,NBAST) )
      CALL POPTRA(POPANA_TYPE,CMO,MO_first,MO_last,CMO_cgto,SS)

#if SIRPOP_DEBUG > 5
      write(lupri,*) POPANA_type,' modified overlap matrix'
      call output(SS,1,nbast,1,nbast,nbast,nbast,-1,lupri)
#endif

!     Step 2: generate list of (nuc,gtotyp) types, assign each AO to one of them

      allocate( IAO_type(NBAST), NAMTYP_AO(NBAST) )
      MAX_ITYP = 0
      DO IA = 1,NBAST
         ITYP = IAOINFO(IA,3)
         MAX_ITYP = MAX(MAX_ITYP, ITYP)
      END DO

      IAO_type(1:NBAST) = -1 ! if not changed below, -1 means an auxiliary basis function
      NAO_types = 0
      DO NUC = 1, NATOMS
         DO ITYP = 1, MAX_ITYP
            N = 0
            DO IA = 1, NBAST
               IF (IAOINFO(IA,2) .NE. NUC) CYCLE
               IF (IAOINFO(IA,3) .NE. ITYP) CYCLE
               IF (N .EQ. 0) THEN ! new (nuc,gtotyp) type
                  NAO_types = NAO_types + 1
                  NAMTYP_AO(NAO_types) = NAMDEP(NUC)//' '//GTOTYP(ITYP)
               END IF
               N = N + 1
               IAO_type(IA) = NAO_types
            END DO
         END DO
      END DO

!     Step 3: Prepare the raw material
!         POP_mos will contain the gross population of each AO, resolved for each
!                 mo separately. One line of length nbast is reserved for each mo in core

      allocate( POP_mos(NBAST,N_MOS) )
      CALL DZERO(POP_mos,NBAST*N_MOS )

!     POPABI  will contain the net and overlap populations between nuclei A and B, for each MO separately
      N2ATOMS = NATOMS*NATOMS
      allocate( POPABI(NATOMS,NATOMS,N_MOS) )
      CALL DZERO(POPABI,N_MOS*N2ATOMS)

      DO IP = 1, N_MOS

         DO 75 IA = 1,NBAST
            POPAB_FAC = CMO_cgto(IA,IP)
         IF (ABS(POPAB_FAC) .LT. 1.0D-10) GO TO 75
            NUCA = IAOINFO(IA,2)
         IF (NUCA .GT. NATOMS) GO TO 75 ! skip auxiliary basis centers
            DO 70 IB = 1,NBAST
               NUCB = IAOINFO(IB,2)
            IF (NUCB .GT. NATOMS) GO TO 70 ! skip auxiliary basis centers

               POPAB = POPAB_FAC * CMO_cgto(IB,IP) * SS(IB,IA)

!              Distribute

               POP_mos(IA,IP) = POP_mos(IA,IP) + POPAB
               POPABI(NUCA,NUCB,IP) = POPABI(NUCA,NUCB,IP) + POPAB
   70       CONTINUE ! DO 70 IB = 1,NBAST
   75    CONTINUE ! DO 75 IA = 1,NBAST

      END DO ! DO IP = 1, N_MOS

#if SIRPOP_DEBUG > 2
      write(lupri,*) 'POP_mos(cgto,mo):'
      call output(pop_mos,1,nbast,1,n_mos,nbast,n_mos,-1,lupri)
#endif
#if SIRPOP_DEBUG > 10
      do ip = 1, N_MOS
         write (lupri,*) 'popabi for orbital ',IP
         call output(popabi(1,1,IP),
     &      1,NATOMS,1,NATOMS,NATOMS,NATOMS,-1,lupri)
      end do
#endif

C
C     GROSS POPULATIONS OF ORBITAL TYPES for each MO
C
      IF (IPOPTYP .GT. 10) THEN
         ! prepared for selection of net populations in popinp
         ! However, I am not sure that is useful for this? /hjaaj sep 26
         WRITE (LUPRI,1008) 'net',print_threshold,POPANA_TYPE
      ELSE
         WRITE (LUPRI,1008) 'gross',print_threshold,POPANA_TYPE
      END IF
 1008 FORMAT(//6X,'MO ',A,' populations of atomic GTO shells >',1P,D8.2,
     &        /6X,'Type:',A)
      L_POPTYP_mo = NAO_types*NMO_perline
      allocate( POPTYP_mo(NAO_types,NMO_perline) )
      DO IP = MO_first,MO_last,NMO_perline ! group of MOs to print
         CALL DZERO(POPTYP_mo, L_POPTYP_mo)
         IP_END = MIN(MO_last,IP-1+NMO_perline)
         NMO_print = IP_end + 1 - IP
         DO JP = IP, IP_END
            JPX = JP + 1 - IP
            JPY = JP + 1 - MO_first
            IPX(JPX) = ISX(JP)
            IPX_SYM(JPX) = ISMO( ISX(JP) )
            IF (JP .LE. NISHT) THEN
               OCCUP(JPX) = 2.0D0
            ELSE IF (JP .LE. NOCCT) THEN
               OCCUP(JPX) = A_OCC(JP-NISHT)
            ELSE
               OCCUP(JPX) = 0.0D0
            END IF
C
            DO IA = 1,NBAST
               ITYP = IAO_type(IA)
               POPTYP_mo(ITYP,JPX) = POPTYP_mo(ITYP,JPX)
     &                             + POP_mos(IA,JPY)
            END DO
         END DO ! JP

         WRITE(LUPRI,'(/A,I8,9I10)') 'MO number  ',IPX(1:NMO_print)
         IF (NSYM .GT. 1)
     &   WRITE(LUPRI,'( A,I8,9I10)') 'Symmetry   ',IPX_sym(1:NMO_print)
         WRITE(LUPRI,'( A,10F10.6)') 'Occupation ',OCCUP(1:NMO_print)
         WRITE(LUPRI,'( A,10A10  )') '========== ',
     &      ('  ========',I=1,NMO_print)

         DO IA = 1,NAO_types
            POPTYP_max = MAXVAL(POPTYP_mo(IA,1:NMO_print))
            POPTYP_min = MINVAL(POPTYP_mo(IA,1:NMO_print))
            IF (POPTYP_max .GT. print_threshold .OR.
     &         -POPTYP_min .GT. print_threshold) THEN
               WRITE(LUPRI,'(A,10F10.4)')
     &            NAMTYP_AO(IA),POPTYP_mo(IA,1:NMO_print)
            END IF
         END DO

      END DO ! IP
      WRITE(LUPRI,'(/6X,A)') 'End of orbital population output'

      deallocate(SS, CMO_cgto, IAO_type, NAMTYP_AO, POP_mos, POPTYP_mo)
      deallocate(POPABI)
C
      RETURN
      END ! subroutine ORBPOP
C -- end of sirpop.F --
