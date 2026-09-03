! infloc.h: common block for sirlocsel.F
      INTEGER, PARAMETER :: MXBOYS = 10
      INTEGER NBOYS(8),BOYSORB(MXBOYS,8)
      COMMON /CLOCAL/ NBOYS, BOYSORB
