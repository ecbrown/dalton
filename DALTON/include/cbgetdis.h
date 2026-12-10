!     File: cbgetdis.h - info for SIRIUS-CI routines (GETIN2 and GETFIJ)
!     -----------------------------------------------------------------
!     Purpose of /CBGETD/: transfer information to GETIN2 and GETFIJ
!     about how the "H2AC" integrals are available.
!     The distribution type DISTYP tells about packing and index symmetry,
!        see subroutine GETIN2 for explanation.
!     IADINT .lt. 0 means integrals are in-core.
!     IADINT .ge. 0 is offset for reading an active-active distribution
!        from disk using LUH2AC.
!     IADH2, IADH2X, IADH2D are used for off-sets for
!     H2AC, H2XAC, and H2DAC, resp. (H2DAC from ABACUS).
!     IADINT will be set to the relevant one of IADH2, IADH2X, IADH2D
!        before calling CISIG routines.
      INTEGER         DISTYP, IADINT,IADH2,IADH2X,IADH2D
      COMMON /CBGETD/ DISTYP, IADINT,IADH2,IADH2X,IADH2D
!     -----------------------------------------------------------------
