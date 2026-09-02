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
! FILE: sirbkd.F
! PURPOSE: initialize some variables in sirius common blocks

      BLOCK DATA SIR_BLOCK_DATA

#include "inforb.h"
#include "cbgetdis.h"
#include "inftra.h"
#include "infdim.h"

C     Initialize MULD2H in common block /INFORB/
C
C     MULD2H is MULTIPLICATION TABLE FOR SYMMETRIES in D2h and subgroups
C
      DATA MULD2H/1,2,3,4,5,6,7,8,
     *            2,1,4,3,6,5,8,7,
     *            3,4,1,2,7,8,5,6,
     *            4,3,2,1,8,7,6,5,
     *            5,6,7,8,1,2,3,4,
     *            6,5,8,7,2,1,4,3,
     *            7,8,5,6,3,4,1,2,
     *            8,7,6,5,4,3,2,1/

C 900302-hjaaj : Define default values for CBGETD
      DATA DISTYP,IADINT,IADH2,IADH2X,IADH2D /1,4*-1/

C 951130-hjaaj : Initialize variables in /INFTRA/
C   Initialization moved to here because NEWTRA may be set
C   both in dalton and sirius input modules.
C
      DATA FCKTRA_TYPE/-1/, NEWTRA /.FALSE./,  THRP /-1.0D0/

C Initialize MWORK in infdim.h
      DATA MWORK /8 000 000/
C
C     Re MWORK:
C     default 8 mill. words for number of simultaneous AO distributions
C     in "old" integral transformation - defined for SORTA. The size
C     should not be bigger than resident memory, to avoid paging.
C     If MWORK too big, then SORTA may define more simult. dist. than
C     can be treated at later calls to TRACTL !!! /Mar 2001 hjaaj
C
      END ! sirbkd.F
