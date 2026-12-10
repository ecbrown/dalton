! srdft_info.h - l.r. 20-May-202 hjaaj
! Transfer srdft related info to kernel routines called in each grid point.
      LOGICAL DO_srGGA, DO_srMETAGGA
      COMMON /srDFT_cgL/ DO_srGGA, DO_srmetaGGA

      INTEGER IATOM_GD ! for srdft_molhes contribution to GD from atom no. IATOM_GD
      COMMON /srDFT_cbI/ IATOM_GD
! end of srdft_info.h
