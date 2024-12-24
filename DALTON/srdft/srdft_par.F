#define SRDFT_PAR_DEBUG -1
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
!  FILE: DALTON/srdft/srdft_par.F
!  (c) Copyright Hans Joergen Aa. Jensen, hjj@sdu.dk (2017)


C*****************************************************************************
#ifdef VAR_MPI
      SUBROUTINE SRDFT_PAR_MASTER(ND_SIM,DMAT,EDFT,HESDFT,
     &                 DOERG,DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,
     &                 WORK,LWORK,IPRINT_in)
C*****************************************************************************
C     srdft_par.F master and slave routines
C
C  Written by Hans Joergen Aa. Jensen 2017
C
C  Master driver for parallel integration over srdft functional.
C
C  Parameter list same as for subroutine SRDFT,
C  see SRDFT for an explanation of the parameters.
C
C*****************************************************************************
      implicit none

#include "priunit.h"
#include "mxcent.h"

      logical :: DOERG,DO_MOLGRAD,DOATR,TRIPLET,DO_MOLHES, DOLND
      integer :: ND_SIM, LWORK, IPRINT_in
      real*8 :: DMAT(N2BASX,*),EDFT(3),
     &          WORK(LWORK), HESDFT(MXCOOR,MXCOOR)

!  mpif.h   : for MPI
#include "mpif.h"

! Used from include files:
!  gnrinf.h : CHIVAL
!  infinp.h : /LOGINP/ for DOHFSRDFT, SRHYBR, ?
!  infvar.h : JWOPSY
!  inforb.h : N2BASX, ?
!  inftap.h : LUQUAD
!  infpar.h : MYNUM, MASTER
!  dftcom.h : /DFTCOM/ transferred to slaves
!  iprtyp.h : PAR_SRDFT_INTEGRATION

#include "maxorb.h"
#include "maxash.h"
#include "gnrinf.h"
#include "infinp.h"
#include "infvar.h"
#include "inforb.h"
#include "inftap.h"
#include "infpar.h"
#include "dftcom.h"
#include "iprtyp.h"

C     variables for SRCPBERI
      real*8   mu_0, mu_0_m6, mu_0_m7, mu_0_m4
      common /cb_srcpbe_RI/ mu_0, mu_0_m6, mu_0_m7, mu_0_m4

      integer IPRTYP, IPRINT, IPRINT_slaves, IWHO, NWHO
      integer KFREE, LFREE
      integer NDMAT, NVxcMAT, N_COMP, LUQUAD

      integer(mpi_integer_kind) :: bytesize_mpi, ierr_mpi

      call qenter('SRDFT_PAR_MASTER')

      IPRINT = max(SRDFT_PAR_DEBUG,iprint_in)

      IF (ND_SIM .NE. 1) THEN ! ND_SIM > 1 not implemented yet
         WRITE(LUPRI,*) 'SRDFT_PAR_MASTER: illegal ND_SIM ',ND_SIM
         CALL QUIT('SRDFT_PAR_MASTER ERROR: illegal ND_SIM value')
      END IF

!     start nodes on the distributed 2-electron integral transformation task

      IPRTYP = PAR_SRDFT_INTEGRATION ! get code number from iprtyp.h
      call MPIXBCAST(IPRTYP,1,'INTEGER',MASTER)
      IPRINT_slaves = IPRINT ! TODO set print level in input?
      call MPIXBCAST(IPRINT_slaves,1,'INTEGER',MASTER)

!     Now nodes are in subroutine SRDFT_PAR_NODE.

!     1) Make sure basis set information is known to nodes
      KFREE = 1
      LFREE = LWORK
      CALL HER_sendreceive_molinfo(IPRINT_slaves,WORK,KFREE,LFREE)

!     2) Make sure general information in gnrinf.h is known to nodes
!        (need at least CHIVAL and ERFEXP(:))
      call getbytespan(GRADML, GNRINFlast, bytesize_mpi)
      call mpi_bcast(GRADML, bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     3) Make sure dft information in dftcom.h is known to nodes
      call getbytespan(HFXFAC, DFTCOMlast, bytesize_mpi)
      call mpi_bcast(HFXFAC, bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     4) Make sure /LOGINP/ in infinp.h is known to nodes
!        (need at least DOHFSRDFT and SRHYBR)
      call getbytespan(FLAG(1), LOGINPlast, bytesize_mpi)
      call mpi_bcast(FLAG(1), bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     5) Transfer input control variables
      CALL MPI_BCAST(DOERG,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DO_MOLGRAD,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DO_MOLHES,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DOLND,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DOATR,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(TRIPLET,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(JWOPSY,1,my_MPI_INTEGER,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(mu_0,1,MPI_DOUBLE_PRECISION,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)

!     6) Transfer density matrices
      IF (DOLND) THEN
         N_COMP = 3  ! B_x, B_y, B_z
      ELSE
         N_COMP = 1
      END IF
      IF (SRDFT_SPINDNS) THEN
         NVxcMAT = 2*N_COMP
         NDMAT   = 3
      ELSE
         NVxcMAT = 1*N_COMP
         NDMAT   = 1
      END IF
      IF (DOATR) NDMAT = NDMAT + 1
      CALL MPI_BCAST(NDMAT,1,my_MPI_INTEGER,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DMAT,NDMAT*N2BASX,MPI_DOUBLE_PRECISION,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)

!     7) finally, transfer the srDFT integration grid
      open(newunit=LUQUAD,file='DALTON.QUAD',status='OLD',
     &     access='SEQUENTIAL',form='UNFORMATTED')
      CALL GET_srDFTGRID_XYZW_old(WORK,LUQUAD,NTOT_DFTGRID)
!     CALL GET_srDFTGRID_XYZW_old(XYZW,LUQUAD,NTOT_DFTGRID)
      close(LUQUAD)
      CALL MPI_BCAST(WORK,4*NTOT_DFTGRID,MPI_DOUBLE_PRECISION,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)

      IF (iprint .gt. 5) then
      write (*,*) 'SRDFT_PAR_MASTER has started slaves, lupri', lupri
      write (lupri,*) 'SRDFT_PAR_MASTER has started slaves'
      write (lupri,*) 'IPRTYP,IPRINT_slaves=',IPRTYP,IPRINT_slaves
      flush(lupri)
      end if

      call qexit('SRDFT_PAR_MASTER')
      return
      end subroutine SRDFT_PAR_MASTER


C*****************************************************************************
      subroutine SRDFT_PAR_NODE(WORK,LWORK,IPRINT_in)
C*****************************************************************************
C
C  Written by Hans Joergen Aa. Jensen 2017
C
C  Node (slave) driver for parallel integration over srdft functional.
C
C*****************************************************************************
      implicit none
      integer :: LWORK, IPRINT_in
      real*8 :: WORK(LWORK)
!  mpif.h   : for MPI
#include "mpif.h"
#include "mxcent.h"

      logical :: DOERG,DO_MOLGRAD,DOATR,TRIPLET, DO_MOLHES, DOLND
      integer :: ND_SIM, NDMAT, NVxcMAT, NDMAT_in, IPRINT, N_COMP
      integer :: KFREE, LFREE, KDMAT, KVxcMAT
      real*8 :: EDFT(3), HESDFT(MXCOOR,MXCOOR)

      logical, save :: first_call
      DATA      first_call/.true./

#include "priunit.h"

! Used from include files:
!  gnrinf.h : CHIVAL
!  infinp.h : /LOGINP/ for DOHFSRDFT, SRHYBR, ?
!  infvar.h : JWOPSY
!  inforb.h : N2BASX, ?
!  infpar.h : MYNUM, MASTER
!  dftcom.h : /DFTCOM/ transferred to slaves

#include "maxorb.h"
#include "maxash.h"
#include "gnrinf.h"
#include "infinp.h"
#include "infvar.h"
#include "inforb.h"
#include "infpar.h"
#include "dftcom.h"

C     variables for SRCPBERI
      real*8   mu_0, mu_0_m6, mu_0_m7, mu_0_m4
      common /cb_srcpbe_RI/ mu_0, mu_0_m6, mu_0_m7, mu_0_m4

      integer(mpi_integer_kind) :: bytesize_mpi, ierr_mpi

      call qenter('SRDFT_PAR_NODE')
      IPRINT = max(SRDFT_PAR_DEBUG,iprint_in)
      if (iprint .ge. 2) then
         write(lupri,*)
     &      'Hello from SRDFT_PAR_NODE mynum, lwork, iprint, first_call'
     &      ,MYNUM,LWORK,IPRINT,first_call
         call qdump(lupri)
      end if

!     ==================
!     Retrieve information from master
!     ==================

!     1) Make sure basis set information is known to nodes
      KFREE = 1
      LFREE = LWORK
      CALL HER_sendreceive_molinfo(IPRINT,WORK,KFREE,LFREE)
      CALL SETORB ! define many inforb.h variables

!     2) Make sure general information in gnrinf.h is known to nodes
!        (need at least CHIVAL and ERFEXP(:))
      call getbytespan(GRADML, GNRINFlast, bytesize_mpi)
      call mpi_bcast(GRADML, bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     3) Make sure dft information in dftcom.h is known to nodes
      call getbytespan(HFXFAC, DFTCOMlast, bytesize_mpi)
      call mpi_bcast(HFXFAC, bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     4) Make sure /LOGINP/ in infinp.h is known to nodes
!        (need at least DOHFSRDFT and SRHYBR)
      call getbytespan(FLAG(1), LOGINPlast, bytesize_mpi)
      call mpi_bcast(FLAG(1), bytesize_mpi, mpi_byte,
     &   MASTER, mpi_comm_world, ierr_mpi)

!     5) Transfer input control variables
      CALL MPI_BCAST(DOERG,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DO_MOLGRAD,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DO_MOLHES,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DOLND,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(DOATR,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(TRIPLET,1,my_MPI_LOGICAL,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(JWOPSY,1,my_MPI_INTEGER,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      CALL MPI_BCAST(mu_0,1,MPI_DOUBLE_PRECISION,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)

!     6) Receive density matrices from master
      IF (DOLND) THEN
         N_COMP = 3  ! B_x, B_y, B_z
      ELSE
         N_COMP = 1
      END IF
      IF (SRDFT_SPINDNS) THEN
         NVxcMAT = 2*N_COMP
         NDMAT   = 3
      ELSE
         NVxcMAT = 1*N_COMP
         NDMAT   = 1
      END IF
      IF (DOATR) NDMAT = NDMAT + 1
      CALL MPI_BCAST(NDMAT_in,1,my_MPI_INTEGER,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)
      IF (NDMAT .NE. NDMAT_in) THEN
         WRITE(LUERR,*) 'ERROR: MYNUM, NDMAT, NDMAT_in:',
     &   MYNUM, NDMAT,NDMAT_in
         WRITE(LUPRI,*) 'ERROR: NDMAT, NDMAT_in:',NDMAT,NDMAT_in
         CALL QUIT('NDMAT error')
      END IF

      KFREE = 1
      LFREE = LWORK
      call MEMGET2('REAL','DMAT', KDMAT,NDMAT*N2BASX,
     &     WORK,KFREE,LFREE)
      call MEMGET2('REAL','VxcMAT', KVxcMAT,NVxcMAT*N2BASX,
     &     WORK,KFREE,LFREE)

      CALL MPI_BCAST(WORK(KDMAT),NDMAT*N2BASX,MPI_DOUBLE_PRECISION,
     &     MASTER,MPI_COMM_WORLD,ierr_mpi)

!     7) A check
#if SRDFT_PAR_DEBUG > 1
      write (lupri,*)
     &'SRDFT_PAR_NODE has started, MYNYM =',MYNUM
      write (lupri,*) 'DOERG,DO_MOLGRAD,DOATR',DOERG,DO_MOLGRAD,DOATR
      write (lupri,*) 'NBAST, N2BASX, NDMAT, NVxcMAT =',
     &   NBAST, N2BASX, NDMAT, NVxcMAT
      write (lupri,*) 'KDMAT,KVxcMAT,KFREE,LFREE',
     &                 KDMAT,KVxcMAT,KFREE,LFREE
      flush(lupri)
#endif

      IF (N2BASX .LE. 0) THEN
         CALL QUIT(
     &   'ERROR: Basis set information not transferred to slaves.')
      END IF

!     ==================
!     Do work
!     and transfer results to master in SRDFT
!     ==================

      ND_SIM = 1 
      EDFT(1:3)  = 0.0D0
      CALL DZERO(WORK(KVxcMAT),NVxcMAT*N2BASX)
      CALL SRDFT(
     &      ND_SIM,WORK(KVxcMAT),WORK(KDMAT),EDFT,HESDFT,
     &      DOERG,DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,
     &      WORK(KFREE),LFREE,IPRINT)
!     SUBROUTINE SRDFT(ND_SIM,VxcMAT,DMAT,EDFT(1:3),HESDFT,
!    &                 DOERG,DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,
!    &                 WORK,LWORK,IPRINT)

      if (iprint .ge. 5) then
         write(lupri,*) 'Bye from SRDFT_PAR_NODE'
         flush(lupri)
      end if
      first_call = .false.
      call qexit('SRDFT_PAR_NODE')
      return
      end subroutine SRDFT_PAR_NODE
#else
      subroutine dummy_srdft_par
      ! to quench loader warnings for no symbols
      end
#endif   /* VAR_MPI */

! -- end of DALTON/sirius/srdft_par.F --
