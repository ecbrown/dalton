C  -- infmp2.h -- Do not change without checking with Hans Joergen Aa. Jensen  /l.r. Nov 2009, hjaaj/
C
C     Information for ".MP2" (sirius/sirmp2.F) and ".SOPPA" in RESPONS (rsp/rspsoppa.F)
C     Also used for ".SOPPA" in abacus/abadrv.F.
C
C     Off-set to (bj) block of kappa(ai,bj) is IADR1(B,J), which is calculated when needed.
C
C     MP2_LSHIFT      = 0.0d0 ! level shift for 2p-2h orbital energy difference
C     MP2_SCALEFAC(1) = 2.0d0 ! p_s+p_T, scale factor on (ia|jb)**2
C     MP2_SCALEFAC(2) =-1.0d0 !    -p_T, scale factor on (ia|jb)*(ib|ja)
C     MP2_SCALED    = .FALSE. ! true if MP2_SCALEFAC .ne. 1, 1
C     MP2_SCS       = .FALSE. ! Grimme's SCS scale factors (
C     MP2_SOS       = .FALSE. ! Head-Gordon's SOS scale factors
C     MP2_TDA       = .FALSE. ! save info for SOPPA(TDA)
C     MP2_NO_OCCVIR = .FALSE. ! ignore occ-vir block of MP2 density matrix
C     SRMP2_SELFCONSISTENT = .FALSE. ! self-consistent iterations on occ-vir block of srMP2 density matrix
C     SRMP2_SRINTS  = .FALSE. ! calculate both sr-sr and lr-lr MP2 energies - advanced option for study of MP2 energy contributions
C     LAMSR                   ! fraction of srHFX and lr-sr MP2 coupling in the RSDHf energy
C     THRP_MP2                ! threshold for neglect of two-electron MO integrals
C     MP2_FRZ_EORB  = 0.0D0   ! if negative: freeze (in MP2) the occupied SCF orbitals with
C                             ! orbital energy below MP2_FRZ_EORB, unless .MP2 FROZEN in input
C                             ! (.EFROZEN in *MP2 INPUT; .MP2-MC default -10.0D0, Dec 2026)
C     MP2_FRZTRA              ! old transformation (TRACTL_1) without the frozen MP2 orbitals,
C                             ! the readers then use NEEDTP = -1 (Dec 2026)
C
C     DCPT2       : degeneracy corrected PT2
C     SAVE_MP2WF1 : calculate and save MP2 coefficients on SIRIFC
C
      REAL*8  MP2_SCALEFAC, MP2_LSHIFT, LAMSR, THRP_MP2, MP2_FRZ_EORB
      INTEGER IPRMP2, NFRMP2, NPHSYM, NPHMAX, NP, NH,
     &        IPHORD, INDXPH, IFRMP2, NPHTOT
      LOGICAL MP2FRO, MP2_SOS, MP2_SCS, MP2_TDA, MP2_NO_OCCVIR,
     &        MP2_SCALED, SRMP2_SELFCONSISTENT, SRMP2_SRINTS,
     &        DCPT2, DO_RSDHF, SAVE_MP2WF1, MP2_ASSIGN, MP2_FRZTRA
      COMMON /INFMP2/ MP2_SCALEFAC(2), MP2_LSHIFT, LAMSR, THRP_MP2,
     &        MP2_FRZ_EORB,
     &        IPRMP2, NFRMP2(8), NPHSYM(8), NPHMAX, NP, NH,
     &        IPHORD(MXCORB), INDXPH(MXCORB), IFRMP2(MXCORB), NPHTOT(8),
     &        MP2FRO, MP2_SOS, MP2_SCS, MP2_TDA, MP2_NO_OCCVIR,
     &        MP2_SCALED, SRMP2_SELFCONSISTENT, SRMP2_SRINTS,
     &        DCPT2, DO_RSDHF, SAVE_MP2WF1, MP2_ASSIGN, MP2_FRZTRA
C  -- end of infmp2.h --
