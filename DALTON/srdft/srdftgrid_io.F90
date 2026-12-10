#define SRDFTGRID_IO_DEBUG 10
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
!  Lesser General Public License for more details.  !  !  If a copy of the GNU LGPL v2.1 was not distributed with this !  code, you can obtain one at https://www.gnu.org/licenses/old-licenses/lgpl-2.1.en.html.
!
!

! layout of DALTON.srDFTGRID:
!   1       : label with date and time
!   info_pos: start adress of info
!   
module srDFTGRID

      implicit none

#include "priunit.h"

      integer(4), save :: LU_grid = -1, N_tot_srDFTGRID
      integer(4), save :: info_pos, grid_pos=-1, last_pos=-1
      real(8), allocatable :: atom_info(:,:) ! (4,N_atoms)

      character*42 :: label='********                 srDFTGRID stream '

contains

      SUBROUTINE srdftgrid_open(NAT,ZAN,C,RADINT,ANGINT)
      implicit none
      integer     :: NAT, ZAN(NAT), ANGINT ! default integers (8 bytes with -i8)
      real(8)     :: C(3,NAT), RADINT
      logical     :: FEXIST
      character*8 :: LDATE, LTIME

      call GETDAT(ldate,ltime)
      write(label(9:24),'(2A8)') LDATE, LTIME

      inquire(file='DALTON.srDFTGRID',exist=FEXIST)
      if (FEXIST) THEN
         open(newunit=LU_grid, file='DALTON.srDFTGRID',form='unformatted',access='stream',status='OLD')
         ! later insert consistency check if OK and can be reused? Maybe call check_srDFTGRID ?
      else
         open(newunit=LU_grid, file='DALTON.srDFTGRID',form='unformatted',access='stream',status='NEW')
      end if

      write(LU_grid,pos=1) label
      inquire(LU_grid,pos=info_pos)
      last_pos = info_pos

      N_tot_srDFTGRID = 0
      ! NAT, ZAN, ANGINT are written as 4-byte integers, independent of default integer size
      write(lu_grid) N_tot_srDFTGRID,last_pos, RADINT,int(ANGINT,4),int(NAT,4),int(ZAN,4),C
      inquire(LU_grid,pos=grid_pos)
      last_pos = grid_pos

#if SRDFTGRID_IO_DEBUG>0
      write(LUPRI,*) 'srdftgrid label    :',label
      write(LUPRI,*) 'srdftgrid NAT,ZAN():',NAT,ZAN(1:NAT)
      write(LUPRI,*) 'srdftgrid info_pos, last_pos :',info_pos, last_pos
#endif

      end ! srDFTGRID_open

      SUBROUTINE srDFTGRID_close(FSTATUS)
      implicit none
      character*(*) :: FSTATUS
      logical  :: FEXIST, FOPEN
      inquire(file='DALTON.srDFTGRID',exist=FEXIST,opened=FOPEN)

#if SRDFTGRID_IO_DEBUG>0
         write(lupri,*) 'srDFTGRID_close: DALTON.srDFTGRID exist and open?',FEXIST,FOPEN
         write(lupri,*) 'srDFTGRID_close: DALTON.srDFTGRID LU_grid, FSTATUS = ',LU_grid,FSTATUS
         write(lupri,*) 'srDFTGRID_close: info_pos ',info_pos
#endif

      if (FEXIST .and. FOPEN) then
         close(LU_grid, status=FSTATUS)
         LU_grid = -1
      else
!        write(lupri,*) 'srDFTGRID_close: DALTON.srDFTGRID exist and open?',FEXIST,FOPEN
      end if
      end ! srDFTGRID_close

      SUBROUTINE srDFTGRID_add(NPOINTS,XYZW)
      implicit none
      integer :: NPOINTS
      real(8) :: XYZW(4,NPOINTS) ! Xg, Yg, Z, Wg in each grid point
      
      write(lupri,*) 'srDFTGRID_add, npoints, last_pos', npoints, last_pos
      write(LU_grid, pos=last_pos) XYZW
      N_tot_srDFTGRID = N_tot_srDFTGRID + NPOINTS
      inquire(LU_grid, pos=last_pos)

      write(lupri,*) 'srDFTGRID_add, new last_pos, N_tot', last_pos, N_tot_srDFTGRID

      end ! srDFTGRID_add

      SUBROUTINE srDFTGRID_finish(NTOTAL)

      integer :: NTOTAL

      NTOTAL = N_tot_srDFTGRID

      write(LU_grid, pos=info_pos) N_tot_srDFTGRID, last_pos
      write(lupri,*) 'srDFTGRID_finish, # grid points',N_tot_srDFTGRID

      end ! srDFTGRID_finish

      SUBROUTINE srDFTGRID_get_grid(I1, Iend, XYZW)

      integer    :: I1, Iend
      real(8)    :: XYZW(4,*)
      integer(4) :: I1_pos, N

      read(LU_grid, pos=info_pos) N
      if (N .ne. N_tot_srDFTGRID) call quit('N .ne. N_tot_srDFTGRID')
      if (Iend .gt. N) then
         write(lupri,*) 'error, Iend, N', Iend, N
         call quit('Iend .gt. N_tot_srDFTGRID error')
      end if
      i1_pos = grid_pos + (I1-1)*32
      N = 4*(Iend-I1+1)
      read(LU_grid, pos=i1_pos) XYZW(4,N)

      end ! srDFTGRID_get_grid

end module srDFTGRID
