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

module srDFTGRID

      integer, save :: g_pos=-1


contains

      SUBROUTINE srDFTGRID_OPEN(LUQUAD)
      implicit none
      integer  :: luquad
      logical  :: fexist
      character*24 :: label='********                 DFTGRID'
      character*8  :: LDATE, LTIME

      call GETDAT(ldate,ltime)
      write(label(9:),'(2A)') LDATE, LTIME
      write(6,*) 'dftgrid label :',label
      write(6,*) 'dftgrid g_pos :',g_pos

      inquire(file='DALTON.srDFTGRID',exist=FEXIST)
      if (FEXIST) THEN
         open(newunit=LUQUAD, file='DALTON.srDFTGRID',form='unformatted',access='stream',status='OLD')
      else
         open(newunit=LUQUAD, file='DALTON.srDFTGRID',form='unformatted',access='stream',status='NEW')
      end if
      end ! srDFTGRID_open

end module srDFTGRID
