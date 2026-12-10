      INTEGER, PARAMETER :: NCSP = ((MXQN+2)*(MXQN+1) * 
     &                             (3*MXQN**2+6*MXQN+1)*MXQN)/60
      INTEGER :: ISPADR(MXQN)
      REAL*8 :: CSP(NCSP)
      COMMON /SPHTRM/ CSP, ISPADR
