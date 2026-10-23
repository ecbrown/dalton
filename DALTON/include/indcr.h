      PARAMETER ( MXLRCR = MAXLBL , MXEXCR = MAXLBL )
      CHARACTER*8 CRLBL,CRLB2
      COMMON /INDCR/ JEXCR(MXEXCR),ISEXCR(MXEXCR),IEXCR(8),
     *               EXCIT2(8,MXEXCR),ILRCR(8),NLRCR(8),
     *               CRFREQ(MXLRCR),CRFRQ2(MXLRCR,2),
     *               ISYMCR(MXLRCR),ISMCR2(MXLRCR,3),
     *               CRLBL(MXLRCR),CRLB2(MXLRCR,2),
     *               NLRLB2,NEXCR(8)
C     Cubic disk keys use symmetry + 16 + 8*spin rank, isolating them
C     from legacy LR/QR records that do not identify input spin ranks.
C     Old cubic records are recomputed; transition moments keep old keys.
C     Collinear spin ranks for one- and two-index cubic response vectors.
      COMMON /CRSPIN/ ISPCR(MXLRCR),ISPCR2(MXLRCR,3)
