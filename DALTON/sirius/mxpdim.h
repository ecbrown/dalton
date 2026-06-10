! FILE : DALTON/sirius/mxpdim.h -- used in Jeppe Olsens SIRIUS-CI routines in sirius

!. MXPST : max number of strings needed in local arrays in CISIG9/DENSIT
!. MXPTP : max number of RAS types
!. MXOCTP: max number of occupation types
      INTEGER   MXPST, MXPTP, MXOCTP
      PARAMETER (MXPST = 40 000, MXPTP = 50, MXOCTP = 100)
!     MAXASH = maximum number of active orbitals
      INTEGER MAXASH
      PARAMETER ( MAXASH = 255 )
! -- end of mxpdim.h --
