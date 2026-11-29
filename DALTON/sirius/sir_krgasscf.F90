!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  Variational 2-Component Kramers-Restricted (KR) and Finite-B
!  Kramers-Unrestricted (KU) State-Averaged GASSCF / RASSCF / CASSCF
!  Module in SIRIUS (N_GAS = 1..8, even & odd electron counts).
!
module sir_krgasscf
  use sir_samcscf, only: lsamcscf
  implicit none
  private

  integer, parameter, public :: MAX_KR_GAS    = 8
  integer, parameter, public :: MAX_KR_ROOTS  = 64
  integer, parameter         :: MAX_EXACT_DET = 700

  !---------------------------------------------------------------------------
  ! User input configuration flags & parameters
  !---------------------------------------------------------------------------
  logical, public :: lkrgasscf      = .false.
  logical, public :: lkumag         = .false.
  logical, public :: lkrforce       = .false.
  logical, public :: lkr_mnfso      = .false.
  logical, public :: lkr_corehole   = .false.
  logical, public :: lkr_weights_in = .false.

  ! Bookkeeping for one read of the input (reset at the end of
  ! KRGASSCF_FINALIZE_SIRINP), used to reject input that would otherwise be
  ! ignored or silently overridden
  logical          :: kr_main_seen   = .false.   ! .KRCASSCF/.KRGASSCF/.KRRASSCF read
  logical          :: kr_option_seen = .false.   ! some other KR keyword read
  character(len=7) :: kr_option_name = '       '  ! the first such keyword
  integer          :: kr_nweights_in = 0         ! number of .KRWEIGHT values read
  ! .MAX MACRO ITERATIONS not given: the KR-SA-GASSCF default limit is used
  logical, public  :: kr_maxmac_default = .false.
  ! Iterative CI resolvent solves that ended above the residual tolerance
  integer, public  :: kr_ci_resolvent_unconv = 0

  integer, public :: kr_ninact_in   = 0
  integer, public :: kr_nactel_in   = 0
  integer, public :: kr_ngas        = 0
  integer, public :: kr_nroots      = 1
  integer, public :: kr_gas_mpair(MAX_KR_GAS)   = 0
  integer, public :: kr_gas_min_cum(MAX_KR_GAS) = 0
  integer, public :: kr_gas_max_cum(MAX_KR_GAS) = 0
  real(8), public :: kr_weights(MAX_KR_ROOTS)   = 0.0d0
  real(8), public :: kr_bfield(3)               = 0.0d0
  real(8), public :: kr_so_scale                = 1.0d0

  !---------------------------------------------------------------------------
  ! Converged KR/KU-SA-GASSCF state in memory & serialized on SIRIFC
  !---------------------------------------------------------------------------
  logical, public :: kr_active      = .false.
  logical, public :: kr_is_ku       = .false.
  logical, public :: kr_used_mnfso  = .false.
  logical, public :: kr_is_dkh      = .false.

  integer, public :: kr_norbt       = 0   ! M_K spatial orbitals
  integer, public :: kr_nbast       = 0   ! AO/SO basis dimension
  integer, public :: kr_ncmot       = 0   ! scalar CMO array length
  integer, public :: kr_nspinor     = 0   ! 2 * M_K 2-component spinors
  integer, public :: kr_ninact      = 0   ! M_inact Kramers pairs
  integer, public :: kr_mact        = 0   ! M_act = sum(kr_gas_mpair) Kramers pairs
  integer, public :: kr_msec        = 0   ! M_sec = M_K - M_inact - M_act
  integer, public :: kr_nact_sp     = 0   ! 2 * M_act active spinors
  integer, public :: kr_nactel      = 0   ! active electrons
  integer, public :: kr_nelec_tot   = 0   ! 2 * M_inact + kr_nactel
  integer, public :: kr_ndet        = 0   ! GAS spinor determinant count
  integer, public :: kr_norb_param  = 0   ! non-redundant real orbital parameters

  real(8), public :: kr_alphac      = 7.297352568d-3
  real(8), public :: kr_c_au        = 137.035999084d0
  real(8), public :: kr_g_elec      = 2.00231930436182d0
  real(8), public :: kr_potnuc      = 0.0d0
  real(8), public :: kr_ecore       = 0.0d0
  real(8), public :: kr_e_avg       = 0.0d0
  real(8), public :: kr_grdnrm      = 0.0d0

  ! Orbital subspace index of each spinor r = 1..2*M_K:
  !   0 = inactive, 1..kr_ngas = GAS_g, -1 = secondary
  integer, allocatable, public :: kr_sp_space(:)
  integer, allocatable, public :: kr_orb_perm(:)     ! sorted pair a -> original CMO_0 MO index

  ! Scalar reference CMO_0 (length kr_ncmot) and sorted spatial matrices (M_K x M_K)
  real(8), allocatable, public :: kr_cmo_0(:)
  real(8), allocatable, public :: kr_h1_0(:,:)
  real(8), allocatable, public :: kr_wso_0(:,:,:)
  real(8), allocatable, public :: kr_dip_0(:,:,:)
  real(8), allocatable, public :: kr_ang_0(:,:,:)
  real(8), allocatable, public :: kr_g2_0(:,:,:,:)

  ! Reference 2c Hamiltonian h^0 (N_sp x N_sp) and converged unitary U_spinor (N_sp x N_sp)
  complex(8), allocatable, public :: kr_h2c_0(:,:)
  complex(8), allocatable, public :: kr_u_spinor(:,:)
  real(8),    allocatable, public :: kr_eps_spinor(:)
  real(8),    allocatable, public :: kr_occ_spinor(:)

  ! Current transformed spinor integrals h_sp (N_sp x N_sp) and g2_sp (N_sp^4)
  complex(8), allocatable, public :: kr_h_sp(:,:)
  complex(8), allocatable, public :: kr_g2_sp(:,:,:,:)
  complex(8), allocatable, public :: kr_fcore_sp(:,:)

  ! Non-redundant skew-Hermitian basis descriptors (alpha = 1..kr_norb_param)
  integer, allocatable, public :: kr_par_p(:)     ! pair/spinor row index
  integer, allocatable, public :: kr_par_q(:)     ! pair/spinor col index
  integer, allocatable, public :: kr_par_comp(:)  ! 1..4 for KR, 1..2 for KU

  ! GAS spinor determinant bitmasks & CI eigenstates / RDMs
  integer(8), allocatable, public :: kr_det_bits(:)
  real(8),    allocatable, public :: kr_state_eact(:)
  real(8),    allocatable, public :: kr_state_etot(:)
  complex(8), allocatable, public :: kr_ci_vecs(:,:)        ! (kr_ndet, kr_nroots)
  complex(8), allocatable, public :: kr_rdm1_act(:,:,:)     ! (kr_nact_sp, kr_nact_sp, kr_nroots)
  complex(8), allocatable, public :: kr_rdm2_act(:,:,:,:,:) ! (nact, nact, nact, nact, kr_nroots)
  complex(8), allocatable, public :: kr_dspinor_unrel(:,:,:)! (kr_nspinor, kr_nspinor, kr_nroots)
  real(8),    allocatable, public :: kr_gorb_state(:,:)     ! (kr_norb_param, kr_nroots)
  real(8),    allocatable, public :: kr_gorb_avg(:)         ! (kr_norb_param)

  ! Full CI spectrum cache (when kr_ndet <= MAX_EXACT_DET) for exact CI resolvents
  logical, public :: kr_has_full_ci = .false.
  real(8),    allocatable, public :: kr_full_ci_evals(:)
  complex(8), allocatable, public :: kr_full_ci_evecs(:,:)

  ! Public entry points
  public :: krgasscf_reset_job
  public :: krgasscf_read_keyword
  public :: krgasscf_read_section
  public :: krgasscf_finalize_sirinp
  public :: krgasscf_print_input
  public :: siropt_krgasscf
  public :: krgasscf_write_sirifc
  public :: krgasscf_read_sirifc
  public :: kr_hamiltonian_label

  ! Public algebraic helpers shared with rsp_krgasscf
  public :: kr_build_skew_k
  public :: kr_eval_gen_fock_and_grad
  public :: kr_solve_ci_resolvent
  public :: kr_ci_sigma_1body_2body
  public :: kr_make_trans_rdm1_act
  public :: kr_hessvec_coupled
  public :: kr_build_full_coupled_hessian

contains

  !---------------------------------------------------------------------------
  ! Reset per-job state
  !---------------------------------------------------------------------------
  subroutine krgasscf_reset_job()
    lkrgasscf      = .false.
    lkumag         = .false.
    lkrforce       = .false.
    lkr_mnfso      = .false.
    lkr_corehole   = .false.
    lkr_weights_in = .false.
    kr_ninact_in   = 0
    kr_nactel_in   = 0
    kr_ngas        = 0
    kr_nroots      = 1
    kr_gas_mpair   = 0
    kr_gas_min_cum = 0
    kr_gas_max_cum = 0
    kr_weights     = 0.0d0
    kr_bfield      = 0.0d0
    kr_so_scale    = 1.0d0
    kr_maxmac_default      = .false.
    kr_ci_resolvent_unconv = 0
    call kr_reset_read_bookkeeping()
    call krgasscf_free_arrays()
  end subroutine krgasscf_reset_job

  subroutine kr_reset_read_bookkeeping()
    kr_main_seen   = .false.
    kr_option_seen = .false.
    kr_option_name = '       '
    kr_nweights_in = 0
  end subroutine kr_reset_read_bookkeeping

  ! A main keyword (.KRCASSCF/.KRGASSCF/.KRRASSCF) sets the GAS table and the
  ! number of roots; only one may be given, and it invalidates earlier weights.
  subroutine kr_begin_main_keyword(word, lupri)
    character(len=7), intent(in) :: word
    integer, intent(in)          :: lupri
    if (kr_main_seen) then
      write(lupri, '(/3A/A)') ' KR-SA-GASSCF input ERROR: ', word, &
        ' follows another of .KRCASSCF, .KRGASSCF, .KRRASSCF;', &
        ' give only one of them.'
      call quit('KR-SA-GASSCF input: more than one main keyword')
    end if
    kr_main_seen   = .true.
    lkrgasscf      = .true.
    lkr_weights_in = .false.
    kr_nweights_in = 0
  end subroutine kr_begin_main_keyword

  ! .GASSPC, .KRROOTS and .KRWEIGHT modify what the main keyword sets, so they
  ! must come after it (a later main keyword would overwrite them).
  subroutine kr_require_main_keyword(word, lupri)
    character(len=7), intent(in) :: word
    integer, intent(in)          :: lupri
    if (.not. kr_main_seen) then
      write(lupri, '(/3A/A)') ' KR-SA-GASSCF input ERROR: ', word, &
        ' must come after .KRCASSCF, .KRGASSCF or .KRRASSCF,', &
        ' which sets the GAS table and the number of roots.'
      call quit('KR-SA-GASSCF input: '//trim(word)//' before the main keyword')
    end if
  end subroutine kr_require_main_keyword

  subroutine kr_note_option(word)
    character(len=7), intent(in) :: word
    if (.not. kr_option_seen) then
      kr_option_seen = .true.
      kr_option_name = word
    end if
  end subroutine kr_note_option

  !---------------------------------------------------------------------------
  ! Label of the two-component Hamiltonian actually used (also written to the
  ! <Relativistic Hamiltonian> section of the .wfx file):
  !   2C-[DKH-]BP1E   one-electron Breit-Pauli spin-orbit integrals X/Y/Z1SPNORB
  !   2C-[DKH-]MNFSO  atomic mean-field spin-orbit integrals X/Y/Z1MNF-SO (.MNFSO)
  !   2C-[DKH-]SF     spin-free (.SOSCAL 0)
  ! DKH- is present only when the scalar Hamiltonian is Douglas-Kroll.
  ! A spin-orbit scale factor .SOSCAL lambda other than 0 and 1 is appended as
  ! -SOSCAL<lambda> (plain decimal, trailing zeros removed), e.g.
  ! 2C-BP1E-SOSCAL0.5 or 2C-DKH-MNFSO-SOSCAL2.0. The label is one token without
  ! blanks: the .wfx readers take the first token as the name and the second
  ! as the speed of light.
  !---------------------------------------------------------------------------
  function kr_hamiltonian_label() result(lbl)
    character(len=64) :: lbl
    character(len=8)  :: so_part
    if (kr_so_scale == 0.0d0) then
      so_part = 'SF'
    else if (kr_used_mnfso) then
      so_part = 'MNFSO'
    else
      so_part = 'BP1E'
    end if
    if (kr_is_dkh) then
      lbl = '2C-DKH-'//trim(so_part)
    else
      lbl = '2C-'//trim(so_part)
    end if
    if (kr_so_scale /= 0.0d0 .and. kr_so_scale /= 1.0d0) then
      lbl = trim(lbl)//'-SOSCAL'//trim(kr_scale_text(kr_so_scale))
    end if
  end function kr_hamiltonian_label

  ! A real number as a short blank-free decimal string (0.5, 2.0, -0.25, 1.0E-08)
  function kr_scale_text(x) result(txt)
    real(8), intent(in) :: x
    character(len=32)   :: txt
    integer :: k
    if (abs(x) >= 1.0d-6 .and. abs(x) < 1.0d6) then
      write(txt, '(F26.15)') x
      txt = adjustl(txt)
      k = len_trim(txt)
      do while (k > 1 .and. txt(k:k) == '0')
        k = k - 1
      end do
      if (txt(k:k) == '.') k = k + 1
      txt = txt(1:k)
      if (txt(1:1) == '.') txt = '0'//trim(txt)
      if (txt(1:2) == '-.') txt = '-0'//trim(txt(2:))
    else
      write(txt, '(ES22.14)') x
      txt = adjustl(txt)
    end if
  end function kr_scale_text

  subroutine krgasscf_free_arrays()
    kr_active      = .false.
    kr_has_full_ci = .false.
    if (allocated(kr_sp_space))       deallocate(kr_sp_space)
    if (allocated(kr_orb_perm))       deallocate(kr_orb_perm)
    if (allocated(kr_cmo_0))          deallocate(kr_cmo_0)
    if (allocated(kr_h1_0))           deallocate(kr_h1_0)
    if (allocated(kr_wso_0))          deallocate(kr_wso_0)
    if (allocated(kr_dip_0))          deallocate(kr_dip_0)
    if (allocated(kr_ang_0))          deallocate(kr_ang_0)
    if (allocated(kr_g2_0))           deallocate(kr_g2_0)
    if (allocated(kr_h2c_0))          deallocate(kr_h2c_0)
    if (allocated(kr_u_spinor))       deallocate(kr_u_spinor)
    if (allocated(kr_eps_spinor))     deallocate(kr_eps_spinor)
    if (allocated(kr_occ_spinor))     deallocate(kr_occ_spinor)
    if (allocated(kr_h_sp))           deallocate(kr_h_sp)
    if (allocated(kr_g2_sp))          deallocate(kr_g2_sp)
    if (allocated(kr_fcore_sp))       deallocate(kr_fcore_sp)
    if (allocated(kr_par_p))          deallocate(kr_par_p)
    if (allocated(kr_par_q))          deallocate(kr_par_q)
    if (allocated(kr_par_comp))       deallocate(kr_par_comp)
    if (allocated(kr_det_bits))       deallocate(kr_det_bits)
    if (allocated(kr_state_eact))     deallocate(kr_state_eact)
    if (allocated(kr_state_etot))     deallocate(kr_state_etot)
    if (allocated(kr_ci_vecs))        deallocate(kr_ci_vecs)
    if (allocated(kr_rdm1_act))       deallocate(kr_rdm1_act)
    if (allocated(kr_rdm2_act))       deallocate(kr_rdm2_act)
    if (allocated(kr_dspinor_unrel))  deallocate(kr_dspinor_unrel)
    if (allocated(kr_gorb_state))     deallocate(kr_gorb_state)
    if (allocated(kr_gorb_avg))       deallocate(kr_gorb_avg)
    if (allocated(kr_full_ci_evals))  deallocate(kr_full_ci_evals)
    if (allocated(kr_full_ci_evecs))  deallocate(kr_full_ci_evecs)
  end subroutine krgasscf_free_arrays

  !---------------------------------------------------------------------------
  ! Parse individual .KR* keywords from LUCMD (usable from *SIRIUS, *GENERA,
  ! or *OPTIMIZATION)
  !---------------------------------------------------------------------------
  subroutine krgasscf_read_keyword(word_in, lucmd, lupri, handled)
    character(len=7), intent(in) :: word_in
    integer, intent(in)          :: lucmd, lupri
    logical, intent(out)         :: handled

    character(len=7) :: word
    integer :: g, m1, m2, m3, max_h1, max_e3, mcas

    word = word_in
    call upcase(word)
    handled = .true.

    select case (word)
    case ('.KRGASS')
      call kr_begin_main_keyword(word, lupri)
      read(lucmd, *) kr_ninact_in, kr_nactel_in, kr_ngas, kr_nroots
      if (kr_ngas < 1 .or. kr_ngas > MAX_KR_GAS) then
        write(lupri, '(/A,I6)') ' .KRGASSCF ERROR: NGAS out of range 1..8:', kr_ngas
        call quit('.KRGASSCF ERROR: invalid NGAS')
      end if
      do g = 1, kr_ngas
        read(lucmd, *) kr_gas_mpair(g), kr_gas_min_cum(g), kr_gas_max_cum(g)
      end do

    case ('.KRRASS')
      call kr_begin_main_keyword(word, lupri)
      kr_ngas   = 3
      read(lucmd, *) kr_ninact_in, kr_nactel_in, m1, m2, m3, max_h1, max_e3, kr_nroots
      kr_gas_mpair(1)   = m1
      kr_gas_mpair(2)   = m2
      kr_gas_mpair(3)   = m3
      kr_gas_min_cum(1) = max(0, 2 * m1 - max_h1)
      kr_gas_max_cum(1) = min(kr_nactel_in, 2 * m1)
      kr_gas_min_cum(2) = max(kr_gas_min_cum(1), kr_nactel_in - max_e3)
      kr_gas_max_cum(2) = min(kr_nactel_in, 2 * (m1 + m2))
      kr_gas_min_cum(3) = kr_nactel_in
      kr_gas_max_cum(3) = kr_nactel_in

    case ('.KRCASS')
      call kr_begin_main_keyword(word, lupri)
      kr_ngas   = 1
      read(lucmd, *) kr_ninact_in, kr_nactel_in, mcas, kr_nroots
      kr_gas_mpair(1)   = mcas
      kr_gas_min_cum(1) = kr_nactel_in
      kr_gas_max_cum(1) = kr_nactel_in

    case ('.KRROOT')
      ! wave-function input: number of roots (.KRROOTS); in **RESPONSE the
      ! target root is .KRTARG (rspmai.F)
      call kr_require_main_keyword(word, lupri)
      if (kr_nweights_in > 0) then
        write(lupri, '(/A/A)') &
          ' KR-SA-GASSCF input ERROR: .KRROOTS after .KRWEIGHT; the weights', &
          ' were read for the previous number of roots. Give .KRROOTS first.'
        call quit('KR-SA-GASSCF input: .KRROOTS after .KRWEIGHT')
      end if
      read(lucmd, *) kr_nroots

    case ('.KRWEIG')
      call kr_require_main_keyword(word, lupri)
      if (kr_nroots < 1 .or. kr_nroots > MAX_KR_ROOTS) then
        call quit('.KRWEIGHT ERROR: specify .KRGASSCF/.KRROOTS before .KRWEIGHT')
      end if
      read(lucmd, *) (kr_weights(g), g = 1, kr_nroots)
      if (any(kr_weights(1:kr_nroots) < 0.0d0)) then
        write(lupri, '(/A)') ' KR-SA-GASSCF input ERROR: negative weight in .KRWEIGHT'
        call quit('KR-SA-GASSCF input: negative .KRWEIGHT weight')
      end if
      lkr_weights_in = .true.
      kr_nweights_in = kr_nroots

    case ('.GASSPC')
      call kr_require_main_keyword(word, lupri)
      read(lucmd, *) kr_ngas
      if (kr_ngas < 1 .or. kr_ngas > MAX_KR_GAS) call quit('.GASSPC ERROR: invalid NGAS')
      do g = 1, kr_ngas
        read(lucmd, *) kr_gas_mpair(g), kr_gas_min_cum(g), kr_gas_max_cum(g)
      end do

    case ('.KUMAG ')
      call kr_note_option(word)
      lkumag = .true.

    case ('.KRFORC')
      call kr_note_option(word)
      lkrforce = .true.

    case ('.BFIELD')
      call kr_note_option(word)
      read(lucmd, *) kr_bfield(1), kr_bfield(2), kr_bfield(3)

    case ('.SOSCAL')
      call kr_note_option(word)
      read(lucmd, *) kr_so_scale

    case ('.MNFSO ')
      ! use the atomic mean-field spin-orbit integrals X/Y/Z1MNF-SO
      ! (computed with .MNF-SO in **INTEGRALS) instead of X/Y/Z1SPNORB
      call kr_note_option(word)
      lkr_mnfso = .true.

    case ('.KRCORE')
      call kr_note_option(word)
      lkr_corehole = .true.

    case default
      handled = .false.
    end select
  end subroutine krgasscf_read_keyword

  !---------------------------------------------------------------------------
  ! Dedicated *SIRIUS / *KRGASSCF input section reader in SIR_NEWINP
  !---------------------------------------------------------------------------
  subroutine krgasscf_read_section(word_io, lucmd, lupri)
    character(len=7), intent(inout) :: word_io
    integer, intent(in)             :: lucmd, lupri
    character(len=7) :: w
    logical :: ok
    integer :: ios

    do
      read(lucmd, '(A7)', iostat=ios) w
      if (ios /= 0) then
        word_io = '*END OF'
        exit
      end if
      if (len_trim(w) == 0) cycle
      if (w(1:1) == '!' .or. w(1:1) == '#') cycle
      call upcase(w)
      if (w(1:1) == '*') then
        word_io = w
        exit
      end if
      call krgasscf_read_keyword(w, lucmd, lupri, ok)
      if (.not. ok) then
        write(lupri, '(/3A)') ' Unknown keyword in *KRGASSCF/*SIRIUS section: ', w
        call quit('Illegal keyword in *KRGASSCF/*SIRIUS input')
      end if
    end do
  end subroutine krgasscf_read_section

  !---------------------------------------------------------------------------
  ! Finalize & normalize KR-SA-GASSCF input at end of SIRINP
  !---------------------------------------------------------------------------
  subroutine krgasscf_finalize_sirinp()
    ! Called after every read of the **WAVE FUNCTIONS input (also without a
    ! KR main keyword, to reject KR options that would have no effect).
    integer :: lupri, nelec_mol, g
    logical :: maxmac_def
    real(8) :: wsum

    if (.not. lkrgasscf) then
      if (kr_option_seen) then
        call samc_get_lupri(lupri)
        write(lupri, '(/3A/A)') ' KR-SA-GASSCF input ERROR: ', kr_option_name, &
          ' was given without .KRCASSCF, .KRGASSCF or .KRRASSCF,', &
          ' so it would have no effect.'
        call quit('KR-SA-GASSCF option '//trim(kr_option_name)//' given without a main keyword')
      end if
      call kr_reset_read_bookkeeping()
      return
    end if

    call samc_get_lupri(lupri)
    if (lsamcscf) then
      write(lupri, '(/A/A)') &
        ' KR-SA-GASSCF input ERROR: .SAMCSCF cannot be combined with .KRCASSCF,', &
        ' .KRGASSCF or .KRRASSCF (the KR roots and weights are .KRROOTS and .KRWEIGHT).'
      call quit('KR-SA-GASSCF input: .SAMCSCF given together with a KR main keyword')
    end if
    ! Sets up the SIRIUS placeholder for the KR run, rejects .STATE/.MCAVER, and
    ! sets the KR default iteration limit if .MAX MACRO ITERATIONS was not given
    call samc_finalize_kr_sirinp(lupri, nelec_mol, lkr_corehole, maxmac_def)
    if (maxmac_def) kr_maxmac_default = .true.

    if (kr_nroots < 1 .or. kr_nroots > MAX_KR_ROOTS) then
      call quit('.KRGASSCF ERROR: NROOTS out of range 1..64')
    end if

    if (kr_ninact_in < 0 .or. kr_nactel_in < 0 .or. &
        2 * kr_ninact_in + kr_nactel_in /= nelec_mol) then
      write(lupri, '(/A,I5,A,I5,A,I5,A/A,I5,A)') &
        ' KR-SA-GASSCF input ERROR: 2*M_INACT + N_ACTEL = 2*', kr_ninact_in, &
        ' +', kr_nactel_in, ' =', 2 * kr_ninact_in + kr_nactel_in, ' electrons,', &
        ' but the molecule (nuclear charges and Charge= in the .mol file) has', &
        nelec_mol, ' electrons.'
      call quit('KR-SA-GASSCF input: electron count does not match the molecule')
    end if

    if (lkr_weights_in .and. kr_nweights_in /= kr_nroots) then
      write(lupri, '(/A,I4,A,I4)') ' KR-SA-GASSCF input ERROR: .KRWEIGHT gave', &
        kr_nweights_in, ' weights, but the number of roots is', kr_nroots
      call quit('KR-SA-GASSCF input: number of .KRWEIGHT weights /= number of roots')
    end if

    if (.not. lkr_weights_in) then
      kr_weights(1:kr_nroots) = 1.0d0 / dble(kr_nroots)
    else
      wsum = sum(kr_weights(1:kr_nroots))
      if (wsum <= 0.0d0) call quit('.KRGASSCF ERROR: sum of .KRWEIGHT <= 0')
      kr_weights(1:kr_nroots) = kr_weights(1:kr_nroots) / wsum
    end if

    ! Enable KU automatically under finite magnetic field unless .KRFORCE set
    if (sum(abs(kr_bfield)) > 1.0d-14 .and. .not. lkrforce) then
      lkumag = .true.
    end if

    ! All active electrons are in GAS 1..NGAS, so the accumulated limits of the
    ! last GAS are set to N_ACTEL; this leaves the determinant space unchanged
    ! only if the given limits contain N_ACTEL, so reject them otherwise.
    if (kr_ngas >= 1) then
      g = kr_ngas
      if (kr_gas_min_cum(g) > kr_nactel_in .or. kr_gas_max_cum(g) < kr_nactel_in) then
        write(lupri, '(/A,I2,A,I4,A,I4,A/A,I4,A)') &
          ' KR-SA-GASSCF input ERROR: the accumulated electron limits of the last GAS (', &
          g, ') are [', kr_gas_min_cum(g), ',', kr_gas_max_cum(g), ']', &
          ' but must contain N_ACTEL =', kr_nactel_in, ' (all active electrons are in GAS 1..NGAS).'
        call quit('KR-SA-GASSCF input: last GAS limits exclude N_ACTEL')
      end if
      kr_gas_min_cum(g) = kr_nactel_in
      kr_gas_max_cum(g) = kr_nactel_in
    end if
    call kr_reset_read_bookkeeping()
  end subroutine krgasscf_finalize_sirinp

  subroutine krgasscf_print_input(iwunit)
    integer, intent(in) :: iwunit
    integer :: g
    character(len=2) :: mode_str

    if (.not. lkrgasscf) return
    if (lkumag) then
      mode_str = 'KU'
    else
      mode_str = 'KR'
    end if
    write(iwunit, '(/A,A2,A,I2,A,I3,A)') &
      '@    2-Component ', mode_str, '-SA-GASSCF over ', kr_ngas, &
      ' GAS space(s) and ', kr_nroots, ' spinor root(s):'
    write(iwunit, '(A,I4,A,I4,A,F8.4)') &
      '@      Inactive Kramers pairs:', kr_ninact_in, &
      '   Active electrons:', kr_nactel_in, '   SO scale:', kr_so_scale
    if (sum(abs(kr_bfield)) > 1.0d-14) then
      write(iwunit, '(A,3F12.6)') '@      External B-field (au) :', kr_bfield
    end if
    do g = 1, kr_ngas
      write(iwunit, '(A,I2,A,I4,A,I4,A,I4,A)') &
        '@      GAS ', g, ' :  pairs =', kr_gas_mpair(g), &
        '   cum_elec = [', kr_gas_min_cum(g), ',', kr_gas_max_cum(g), ']'
    end do
    if (lkr_mnfso) then
      write(iwunit, '(A)') &
        '@      Spin-orbit operator: atomic mean-field X/Y/Z1MNF-SO (.MNFSO)'
    end if
    if (kr_maxmac_default) then
      if (lkr_corehole) then
        write(iwunit, '(A)') '@      Macro iteration limit: KR-SA-GASSCF default 120 (.KRCORE)'
      else
        write(iwunit, '(A)') '@      Macro iteration limit: KR-SA-GASSCF default 80'
      end if
    end if
  end subroutine krgasscf_print_input

  !---------------------------------------------------------------------------
  ! Enumerate all valid 64-bit GAS spinor determinants in ascending bitmask order
  !---------------------------------------------------------------------------
  subroutine generate_gas_determinants(lupri)
    integer, intent(in) :: lupri
    integer(8), allocatable :: tmp_list(:)
    integer :: max_cap, count_det

    if (kr_nact_sp > 30) then
      call quit('.KRGASSCF ERROR: active spinor count > 30 exceeds direct GAS table')
    end if
    max_cap = 262144
    allocate(tmp_list(max_cap))
    count_det = 0
    call rec_enum_gas(1, 0, 0_8, count_det, max_cap, tmp_list)

    if (count_det < kr_nroots) then
      write(lupri, '(/A,I8,A,I4)') &
        ' .KRGASSCF ERROR: generated NDET =', count_det, ' < NROOTS =', kr_nroots
      call quit('.KRGASSCF ERROR: NDET < NROOTS')
    end if

    kr_ndet = count_det
    allocate(kr_det_bits(max(1, kr_ndet)))
    ! Sort ascending so binary search is exact O(log2 NDET)
    call sort_int8(count_det, tmp_list)
    kr_det_bits(1:kr_ndet) = tmp_list(1:kr_ndet)
    deallocate(tmp_list)
  end subroutine generate_gas_determinants

  recursive subroutine rec_enum_gas(ig, cum_prev, mask_prev, cnt, cap, out_arr)
    integer, intent(in)       :: ig, cum_prev, cap
    integer(8), intent(in)    :: mask_prev
    integer, intent(inout)    :: cnt
    integer(8), intent(inout) :: out_arr(cap)

    integer :: nsp_g, offset_sp, nel_g, nel_min, nel_max, rem_sp
    integer(8), allocatable :: comb_masks(:)
    integer :: ncomb, ic

    if (ig > kr_ngas) then
      if (cum_prev == kr_nactel) then
        cnt = cnt + 1
        if (cnt > cap) call quit('generate_gas_determinants: exceeded cap 262144')
        out_arr(cnt) = mask_prev
      end if
      return
    end if

    nsp_g = 2 * kr_gas_mpair(ig)
    offset_sp = 2 * sum(kr_gas_mpair(1:ig-1))
    rem_sp = 2 * sum(kr_gas_mpair(ig+1:kr_ngas))

    nel_min = max(0, kr_gas_min_cum(ig) - cum_prev, kr_nactel - cum_prev - rem_sp)
    nel_max = min(nsp_g, kr_gas_max_cum(ig) - cum_prev, kr_nactel - cum_prev)

    allocate(comb_masks(max(1, 65536)))
    do nel_g = nel_min, nel_max
      ncomb = 0
      call gen_k_subsets(nsp_g, nel_g, 0, 0, 0_8, ncomb, comb_masks)
      do ic = 1, ncomb
        call rec_enum_gas(ig + 1, cum_prev + nel_g, &
                          ior(mask_prev, ishft(comb_masks(ic), offset_sp)), &
                          cnt, cap, out_arr)
      end do
    end do
    deallocate(comb_masks)
  end subroutine rec_enum_gas

  recursive subroutine gen_k_subsets(n_tot, k_need, pos, chosen, cur_m, n_out, arr_out)
    integer, intent(in)       :: n_tot, k_need, pos, chosen
    integer(8), intent(in)    :: cur_m
    integer, intent(inout)    :: n_out
    integer(8), intent(inout) :: arr_out(*)

    if (chosen == k_need) then
      n_out = n_out + 1
      arr_out(n_out) = cur_m
      return
    end if
    if (pos >= n_tot) return
    if (chosen + (n_tot - pos) < k_need) return

    ! Include bit pos
    call gen_k_subsets(n_tot, k_need, pos + 1, chosen + 1, ibset(cur_m, pos), n_out, arr_out)
    ! Exclude bit pos
    call gen_k_subsets(n_tot, k_need, pos + 1, chosen, cur_m, n_out, arr_out)
  end subroutine gen_k_subsets

  subroutine sort_int8(n, arr)
    integer, intent(in)       :: n
    integer(8), intent(inout) :: arr(n)
    integer :: i, j
    integer(8) :: key
    do i = 2, n
      key = arr(i)
      j = i - 1
      do while (j >= 1)
        if (arr(j) <= key) exit
        arr(j + 1) = arr(j)
        j = j - 1
      end do
      arr(j + 1) = key
    end do
  end subroutine sort_int8

  ! idx(1:n) such that key(idx(1)) <= key(idx(2)) <= ... (heapsort, O(n log n);
  ! ties keep no particular order)
  subroutine kr_sort_index(n, key, idx)
    integer, intent(in)  :: n
    real(8), intent(in)  :: key(n)
    integer, intent(out) :: idx(n)
    integer :: i, iend, itmp
    do i = 1, n
      idx(i) = i
    end do
    do i = n / 2, 1, -1
      call sift_down(i, n)
    end do
    do iend = n, 2, -1
      itmp = idx(1); idx(1) = idx(iend); idx(iend) = itmp
      call sift_down(1, iend - 1)
    end do
  contains
    subroutine sift_down(istart, iend_h)
      integer, intent(in) :: istart, iend_h
      integer :: iroot, ichild, iswap
      iroot = istart
      do while (2 * iroot <= iend_h)
        ichild = 2 * iroot
        if (ichild < iend_h) then
          if (key(idx(ichild + 1)) > key(idx(ichild))) ichild = ichild + 1
        end if
        if (key(idx(ichild)) > key(idx(iroot))) then
          iswap = idx(iroot); idx(iroot) = idx(ichild); idx(ichild) = iswap
          iroot = ichild
        else
          exit
        end if
      end do
    end subroutine sift_down
  end subroutine kr_sort_index

  pure integer function find_det_idx(mask) result(idx)
    integer(8), intent(in) :: mask
    integer :: lo, hi, mid
    idx = 0
    lo  = 1
    hi  = kr_ndet
    do while (lo <= hi)
      mid = (lo + hi) / 2
      if (kr_det_bits(mid) == mask) then
        idx = mid
        return
      else if (kr_det_bits(mid) < mask) then
        lo = mid + 1
      else
        hi = mid - 1
      end if
    end do
  end function find_det_idx

  ! Count occupied bits strictly between p and q (1-based spinor indices)
  pure real(8) function fermi_phase_1(mask, p, q) result(sgn)
    integer(8), intent(in) :: mask
    integer, intent(in)    :: p, q
    integer :: lo, hi, r, cnt
    if (p == q) then
      sgn = 1.0d0
      return
    end if
    lo = min(p, q)
    hi = max(p, q)
    cnt = 0
    do r = lo + 1, hi - 1
      if (btest(mask, r - 1)) cnt = cnt + 1
    end do
    if (mod(cnt, 2) == 0) then
      sgn = 1.0d0
    else
      sgn = -1.0d0
    end if
  end function fermi_phase_1

  !---------------------------------------------------------------------------
  ! Exact Slater-Condon action:
  !   sig = (sum_{tu} h1_act(t,u) a^+_t a_u
  !        + 1/2 sum_{tuvw} g2_act(t,u,v,w) a^+_t a^+_v a_w a_u) * c_in
  !---------------------------------------------------------------------------
  subroutine kr_ci_sigma_1body_2body(h1_act, g2_act, c_in, sig_out)
    complex(8), intent(in)  :: h1_act(kr_nact_sp, kr_nact_sp)
    complex(8), intent(in)  :: g2_act(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp)
    complex(8), intent(in)  :: c_in(kr_ndet)
    complex(8), intent(out) :: sig_out(kr_ndet)

    integer :: idet, jdet, nocc, a, b, u, w, t, v
    integer :: occ_list(32), vir_list(32), nvir, ia, ib
    integer(8) :: d0, d1, d2
    real(8) :: ph_tu, ph_w, ph_u, ph_v, ph_t
    complex(8) :: ci_val, diag_val, h_eff, v_asym

    sig_out = dcmplx(0.0d0, 0.0d0)
    if (kr_nact_sp == 0 .or. kr_nactel == 0) return

    do idet = 1, kr_ndet
      ci_val = c_in(idet)
      if (abs(dble(ci_val)) + abs(aimag(ci_val)) < 1.0d-16) cycle
      d0 = kr_det_bits(idet)

      nocc = 0
      nvir = 0
      do t = 1, kr_nact_sp
        if (btest(d0, t - 1)) then
          nocc = nocc + 1
          occ_list(nocc) = t
        else
          nvir = nvir + 1
          vir_list(nvir) = t
        end if
      end do

      ! 1. Diagonal element <D0 | H | D0>
      diag_val = dcmplx(0.0d0, 0.0d0)
      do a = 1, nocc
        u = occ_list(a)
        diag_val = diag_val + h1_act(u, u)
        do b = 1, nocc
          w = occ_list(b)
          diag_val = diag_val + 0.5d0 * (g2_act(u, u, w, w) - g2_act(u, w, w, u))
        end do
      end do
      sig_out(idet) = sig_out(idet) + diag_val * ci_val

      ! 2. Single excitations u -> t (u in occ, t in vir)
      do a = 1, nocc
        u = occ_list(a)
        do ia = 1, nvir
          t = vir_list(ia)
          d1 = ibset(ibclr(d0, u - 1), t - 1)
          jdet = find_det_idx(d1)
          if (jdet <= 0) cycle
          ph_tu = fermi_phase_1(d0, t, u)
          h_eff = h1_act(t, u)
          do b = 1, nocc
            w = occ_list(b)
            if (w == u) cycle
            h_eff = h_eff + (g2_act(t, u, w, w) - g2_act(t, w, w, u))
          end do
          sig_out(jdet) = sig_out(jdet) + ph_tu * h_eff * ci_val
        end do
      end do

      ! 3. Double excitations (u < w in occ) -> (t < v in vir)
      ! Note: sum_{t<v, u<w} ((tu|vw) - (tw|vu)) a^+_t a^+_v a_w a_u |D0>
      do a = 1, nocc - 1
        u = occ_list(a)
        do b = a + 1, nocc
          w = occ_list(b)
          ! Annihilate u then w: a_w a_u |D0>
          ph_u = dsgn_prefix(d0, u)
          d1   = ibclr(d0, u - 1)
          ph_w = dsgn_prefix(d1, w)
          d1   = ibclr(d1, w - 1)

          do ia = 1, nvir - 1
            t = vir_list(ia)
            do ib = ia + 1, nvir
              v = vir_list(ib)
              d2 = ibset(ibset(d1, v - 1), t - 1)
              jdet = find_det_idx(d2)
              if (jdet <= 0) cycle
              ! Create v then t: a^+_t a^+_v (a_w a_u |D0>)
              ph_v = dsgn_prefix(d1, v)
              ph_t = dsgn_prefix(ibset(d1, v - 1), t)
              v_asym = g2_act(t, u, v, w) - g2_act(t, w, v, u)
              sig_out(jdet) = sig_out(jdet) + (ph_u * ph_w * ph_v * ph_t) * v_asym * ci_val
            end do
          end do
        end do
      end do
    end do
  end subroutine kr_ci_sigma_1body_2body

  ! Prefix phase (-1)^{#{occupied bits < p}} for a_p or a^+_p on ascending bitmask
  pure real(8) function dsgn_prefix(mask, p) result(sgn)
    integer(8), intent(in) :: mask
    integer, intent(in)    :: p
    integer :: r, cnt
    cnt = 0
    do r = 1, p - 1
      if (btest(mask, r - 1)) cnt = cnt + 1
    end do
    if (mod(cnt, 2) == 0) then
      sgn = 1.0d0
    else
      sgn = -1.0d0
    end if
  end function dsgn_prefix

  !---------------------------------------------------------------------------
  ! Active transition 1-RDM: gamma_{t,u} = <c_bra | a^+_t a_u | c_ket>
  !---------------------------------------------------------------------------
  subroutine kr_make_trans_rdm1_act(c_bra, c_ket, rdm1_out)
    complex(8), intent(in)  :: c_bra(kr_ndet), c_ket(kr_ndet)
    complex(8), intent(out) :: rdm1_out(kr_nact_sp, kr_nact_sp)

    integer :: idet, jdet, u, t
    integer(8) :: d0, d1
    complex(8) :: ck
    real(8) :: ph

    rdm1_out = dcmplx(0.0d0, 0.0d0)
    if (kr_nact_sp == 0 .or. kr_nactel == 0) return

    do idet = 1, kr_ndet
      ck = c_ket(idet)
      if (abs(dble(ck)) + abs(aimag(ck)) < 1.0d-16) cycle
      d0 = kr_det_bits(idet)
      do u = 1, kr_nact_sp
        if (.not. btest(d0, u - 1)) cycle
        rdm1_out(u, u) = rdm1_out(u, u) + conjg(c_bra(idet)) * ck
        do t = 1, kr_nact_sp
          if (t == u .or. btest(d0, t - 1)) cycle
          d1 = ibset(ibclr(d0, u - 1), t - 1)
          jdet = find_det_idx(d1)
          if (jdet > 0) then
            ph = fermi_phase_1(d0, t, u)
            rdm1_out(t, u) = rdm1_out(t, u) + ph * conjg(c_bra(jdet)) * ck
          end if
        end do
      end do
    end do
  end subroutine kr_make_trans_rdm1_act

  !---------------------------------------------------------------------------
  ! Active transition 1-RDM & chemist's 2-RDM:
  !   rdm2(t,u,v,w) = <c_bra | a^+_t a^+_v a_w a_u | c_ket>
  !---------------------------------------------------------------------------
  subroutine kr_make_rdm1_rdm2_act(c_bra, c_ket, rdm1_out, rdm2_out)
    complex(8), intent(in)  :: c_bra(kr_ndet), c_ket(kr_ndet)
    complex(8), intent(out) :: rdm1_out(kr_nact_sp, kr_nact_sp)
    complex(8), intent(out) :: rdm2_out(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp)

    integer :: idet, jdet, nocc, nvir, a, b, ia, ib, u, w, t, v
    integer :: occ_list(32), vir_list(32)
    integer(8) :: d0, d1, d2
    real(8) :: ph_tu, ph_u, ph_w, ph_v, ph_t, ph_tot
    complex(8) :: ck, wt

    call kr_make_trans_rdm1_act(c_bra, c_ket, rdm1_out)
    rdm2_out = dcmplx(0.0d0, 0.0d0)
    if (kr_nact_sp == 0 .or. kr_nactel < 2) return

    do idet = 1, kr_ndet
      ck = c_ket(idet)
      if (abs(dble(ck)) + abs(aimag(ck)) < 1.0d-16) cycle
      d0 = kr_det_bits(idet)

      nocc = 0
      nvir = 0
      do t = 1, kr_nact_sp
        if (btest(d0, t - 1)) then
          nocc = nocc + 1
          occ_list(nocc) = t
        else
          nvir = nvir + 1
          vir_list(nvir) = t
        end if
      end do

      ! 1. Diagonal 2-body terms (d2 == d0)
      wt = conjg(c_bra(idet)) * ck
      if (abs(dble(wt)) + abs(aimag(wt)) > 1.0d-18) then
        do a = 1, nocc
          u = occ_list(a)
          do b = 1, nocc
            if (b == a) cycle
            w = occ_list(b)
            rdm2_out(u, u, w, w) = rdm2_out(u, u, w, w) + wt
            rdm2_out(u, w, w, u) = rdm2_out(u, w, w, u) - wt
          end do
        end do
      end if

      ! 2. Single-replacement 2-body terms: u -> t with spectator w
      do a = 1, nocc
        u = occ_list(a)
        do ia = 1, nvir
          t = vir_list(ia)
          d1 = ibset(ibclr(d0, u - 1), t - 1)
          jdet = find_det_idx(d1)
          if (jdet <= 0) cycle
          wt = fermi_phase_1(d0, t, u) * conjg(c_bra(jdet)) * ck
          if (abs(dble(wt)) + abs(aimag(wt)) <= 1.0d-18) cycle
          do b = 1, nocc
            w = occ_list(b)
            if (w == u) cycle
            rdm2_out(t, u, w, w) = rdm2_out(t, u, w, w) + wt
            rdm2_out(w, w, t, u) = rdm2_out(w, w, t, u) + wt
            rdm2_out(t, w, w, u) = rdm2_out(t, w, w, u) - wt
            rdm2_out(w, u, t, w) = rdm2_out(w, u, t, w) - wt
          end do
        end do
      end do

      ! 3. Double-replacement 2-body terms: (u < w) -> (t < v)
      do a = 1, nocc - 1
        u = occ_list(a)
        ph_u = dsgn_prefix(d0, u)
        d1   = ibclr(d0, u - 1)
        do b = a + 1, nocc
          w = occ_list(b)
          ph_w = dsgn_prefix(d1, w)
          do ia = 1, nvir - 1
            t = vir_list(ia)
            do ib = ia + 1, nvir
              v = vir_list(ib)
              d2 = ibset(ibset(ibclr(d1, w - 1), v - 1), t - 1)
              jdet = find_det_idx(d2)
              if (jdet <= 0) cycle
              ph_v   = dsgn_prefix(ibclr(d1, w - 1), v)
              ph_t   = dsgn_prefix(ibset(ibclr(d1, w - 1), v - 1), t)
              ph_tot = ph_u * ph_w * ph_v * ph_t
              wt     = ph_tot * conjg(c_bra(jdet)) * ck
              rdm2_out(t, u, v, w) = rdm2_out(t, u, v, w) + wt
              rdm2_out(v, w, t, u) = rdm2_out(v, w, t, u) + wt
              rdm2_out(t, w, v, u) = rdm2_out(t, w, v, u) - wt
              rdm2_out(v, u, t, w) = rdm2_out(v, u, t, w) - wt
            end do
          end do
        end do
      end do
    end do
  end subroutine kr_make_rdm1_rdm2_act

  !---------------------------------------------------------------------------
  ! Solve complex Hermitian GAS CI eigenproblem for lowest kr_nroots states
  !---------------------------------------------------------------------------
  subroutine solve_gas_ci(fcore_act, g2_act)
    complex(8), intent(in) :: fcore_act(kr_nact_sp, kr_nact_sp)
    complex(8), intent(in) :: g2_act(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp)

    ! Block-Davidson: iteration limit, residual-norm threshold, and the norm
    ! below which a new direction counts as linearly dependent
    integer, parameter :: MAX_DAV_ITER = 500
    real(8), parameter :: DAV_TOL      = 1.0d-10
    real(8), parameter :: DAV_TOL_BUF  = 1.0d-6
    real(8), parameter :: DAV_LINDEP   = 1.0d-6
    ! Determinants in the P space of the Davidson start vectors
    integer, parameter :: NPSPACE      = 400
    integer :: j, info, lwork_z, max_sub, nsub, iter_dav, nadd, i, idx_min, lu_w
    integer :: nkeep, n_restart, n_iter, n_unconv, npsp, n_dav
    logical :: dav_conv
    real(8) :: rmax_buf
    complex(8), allocatable :: hmat(:,:), e_col(:), s_col(:), zwork(:)
    real(8),    allocatable :: evals(:), rwork(:), hdiag(:), r_root(:)
    complex(8), allocatable :: bsub(:,:), ssub(:,:), hred(:,:), vred(:,:), rvec(:), tvec(:)
    complex(8), allocatable :: hpp(:,:), vpp(:,:), zwork_p(:)
    real(8),    allocatable :: evpp(:), rwork_p(:)
    integer,    allocatable :: idx_sort(:)
    complex(8) :: ovlp
    real(8)    :: dznrm2, rmax, r_norm, denom, emin

    if (kr_ndet == 1) then
      kr_ci_vecs(1, 1) = dcmplx(1.0d0, 0.0d0)
      if (kr_nact_sp > 0 .and. kr_nactel > 0) then
        allocate(e_col(1), s_col(1))
        e_col(1) = dcmplx(1.0d0, 0.0d0)
        call kr_ci_sigma_1body_2body(fcore_act, g2_act, e_col, s_col)
        kr_state_eact(1) = dble(s_col(1))
        deallocate(e_col, s_col)
      else
        kr_state_eact(1) = 0.0d0
      end if
      kr_has_full_ci = .true.
      kr_full_ci_evals(1) = kr_state_eact(1)
      kr_full_ci_evecs(1, 1) = dcmplx(1.0d0, 0.0d0)
      return
    end if

    if (kr_ndet <= MAX_EXACT_DET) then
      allocate(hmat(kr_ndet, kr_ndet), e_col(kr_ndet), s_col(kr_ndet), &
               evals(kr_ndet), zwork(max(1, 4 * kr_ndet)), rwork(max(1, 3 * kr_ndet)))
      hmat = dcmplx(0.0d0, 0.0d0)
      do j = 1, kr_ndet
        e_col = dcmplx(0.0d0, 0.0d0)
        e_col(j) = dcmplx(1.0d0, 0.0d0)
        call kr_ci_sigma_1body_2body(fcore_act, g2_act, e_col, s_col)
        hmat(:, j) = s_col(:)
      end do
      ! Enforce exact Hermiticity
      do j = 1, kr_ndet
        hmat(j, j) = dcmplx(dble(hmat(j, j)), 0.0d0)
        do i = j + 1, kr_ndet
          ovlp = 0.5d0 * (hmat(i, j) + conjg(hmat(j, i)))
          hmat(i, j) = ovlp
          hmat(j, i) = conjg(ovlp)
        end do
      end do
      lwork_z = 4 * kr_ndet
      call zheev('V', 'U', kr_ndet, hmat, kr_ndet, evals, zwork, lwork_z, rwork, info)
      if (info /= 0) call quit('solve_gas_ci: ZHEEV failed')

      ! Stabilize complex phase of each root (align with previous or make largest component real > 0)
      do j = 1, kr_ndet
        idx_min = 1
        do i = 2, kr_ndet
          if (abs(hmat(i, j)) > abs(hmat(idx_min, j))) idx_min = i
        end do
        if (abs(hmat(idx_min, j)) > 1.0d-14) then
          ovlp = conjg(hmat(idx_min, j)) / abs(hmat(idx_min, j))
          hmat(:, j) = ovlp * hmat(:, j)
        end if
        if (j <= kr_nroots) then
          kr_state_eact(j)  = evals(j)
          kr_ci_vecs(:, j)  = hmat(:, j)
        end if
      end do
      kr_has_full_ci = .true.
      kr_full_ci_evals(1:kr_ndet) = evals(1:kr_ndet)
      kr_full_ci_evecs(1:kr_ndet, 1:kr_ndet) = hmat(1:kr_ndet, 1:kr_ndet)
      deallocate(hmat, e_col, s_col, evals, zwork, rwork)
      return
    end if

    ! Complex Hermitian block-Davidson solver for kr_ndet > MAX_EXACT_DET.
    ! When the subspace is full it is collapsed onto the nkeep lowest Ritz
    ! vectors (thick restart; their sigma vectors follow by linearity, so the
    ! restart costs no sigma vectors), and the iterations go on until the
    ! residual norms of all kr_nroots roots are below DAV_TOL.
    ! The n_dav = kr_nroots + n_buf lowest Ritz pairs are refined: the extra
    ! (buffer) roots are converged to DAV_TOL_BUF only. Correcting only the
    ! kr_nroots lowest Ritz pairs lets the iterations converge onto a root
    ! above one that the subspace still represents poorly (in practice the
    ! last root of a near-degenerate multiplet), with all residuals small.
    kr_has_full_ci = .false.
    n_dav   = min(kr_ndet, kr_nroots + max(4, kr_nroots / 2))
    max_sub = min(kr_ndet, max(6 * n_dav + 32, 96))
    nsub    = min(kr_ndet, max(2 * n_dav + 8, 24))
    nkeep   = min(max_sub - n_dav, max(2 * n_dav, n_dav + 8))
    allocate(hdiag(kr_ndet), bsub(kr_ndet, max_sub), &
             ssub(kr_ndet, max_sub), hred(max_sub, max_sub), &
             vred(max_sub, max_sub), evals(max_sub), rvec(kr_ndet), &
             tvec(kr_ndet), r_root(n_dav), &
             zwork(4 * max_sub), rwork(3 * max_sub))

    ! Diagonal of H_CI
    idet_loop: do j = 1, kr_ndet
      hdiag(j) = 0.0d0
      do i = 1, kr_nact_sp
        if (btest(kr_det_bits(j), i - 1)) then
          hdiag(j) = hdiag(j) + dble(fcore_act(i, i))
          do idx_min = 1, kr_nact_sp
            if (btest(kr_det_bits(j), idx_min - 1)) then
              hdiag(j) = hdiag(j) + 0.5d0 * dble(g2_act(i, i, idx_min, idx_min) - &
                                                 g2_act(i, idx_min, idx_min, i))
            end if
          end do
        end if
      end do
    end do idet_loop

    ! Initial subspace: the nsub lowest eigenvectors of H in the P space of
    ! the npsp determinants with the lowest diagonal elements (extended to all
    ! determinants degenerate with the last one), not single determinants.
    ! A block-Davidson never generates a component (a symmetry block, say)
    ! that is missing from its start vectors, so unit-vector guesses can miss
    ! a low root even though every residual converges. The P-space matrix
    ! costs npsp sigma vectors of unit vectors, each of which touches one
    ! determinant only.
    allocate(idx_sort(kr_ndet))
    call kr_sort_index(kr_ndet, hdiag, idx_sort)
    npsp = min(kr_ndet, max(nsub, NPSPACE))
    do while (npsp < min(kr_ndet, 2 * NPSPACE))
      if (hdiag(idx_sort(npsp + 1)) - hdiag(idx_sort(npsp)) > 1.0d-8) exit
      npsp = npsp + 1
    end do
    allocate(hpp(npsp, npsp), vpp(npsp, npsp), evpp(npsp), &
             e_col(kr_ndet), s_col(kr_ndet), &
             zwork_p(max(1, 4 * npsp)), rwork_p(max(1, 3 * npsp)))
    do j = 1, npsp
      e_col = dcmplx(0.0d0, 0.0d0)
      e_col(idx_sort(j)) = dcmplx(1.0d0, 0.0d0)
      call kr_ci_sigma_1body_2body(fcore_act, g2_act, e_col, s_col)
      do i = 1, npsp
        hpp(i, j) = s_col(idx_sort(i))
      end do
    end do
    do j = 1, npsp
      vpp(j, j) = dcmplx(dble(hpp(j, j)), 0.0d0)
      do i = j + 1, npsp
        ovlp = 0.5d0 * (hpp(i, j) + conjg(hpp(j, i)))
        vpp(i, j) = ovlp
        vpp(j, i) = conjg(ovlp)
      end do
    end do
    call zheev('V', 'U', npsp, vpp, npsp, evpp, zwork_p, 4 * npsp, rwork_p, info)
    if (info /= 0) call quit('solve_gas_ci: ZHEEV of the Davidson P-space failed')
    bsub = dcmplx(0.0d0, 0.0d0)
    do j = 1, nsub
      do i = 1, npsp
        bsub(idx_sort(i), j) = vpp(i, j)
      end do
      call kr_ci_sigma_1body_2body(fcore_act, g2_act, bsub(1, j), ssub(1, j))
    end do
    deallocate(idx_sort, hpp, vpp, evpp, e_col, s_col, zwork_p, rwork_p)

    n_restart = 0
    n_iter    = 0
    dav_conv  = .false.
    do iter_dav = 1, MAX_DAV_ITER
      n_iter = iter_dav
      call kr_dav_rayleigh_ritz()

      ! Residual norms of the n_dav lowest Ritz pairs (kr_nroots + buffer)
      n_unconv = 0
      do j = 1, n_dav
        rvec = matmul(ssub(:, 1:nsub), vred(1:nsub, j)) - &
               evals(j) * matmul(bsub(:, 1:nsub), vred(1:nsub, j))
        r_root(j) = dznrm2(kr_ndet, rvec, 1)
        if (r_root(j) > dav_tol_root(j)) n_unconv = n_unconv + 1
      end do
      rmax = maxval(r_root(1:kr_nroots))
      if (n_unconv == 0) then
        dav_conv = .true.
        exit
      end if

      ! Thick restart when there is no room for one new direction per
      ! unconverged root: keep the nkeep lowest Ritz vectors and their sigma
      ! vectors (S V by linearity), re-orthonormalized together
      if (nsub + n_unconv > max_sub) then
        bsub(:, 1:nkeep) = matmul(bsub(:, 1:nsub), vred(1:nsub, 1:nkeep))
        ssub(:, 1:nkeep) = matmul(ssub(:, 1:nsub), vred(1:nsub, 1:nkeep))
        do j = 1, nkeep
          do i = 1, j - 1
            ovlp = dot_product(bsub(1:kr_ndet, i), bsub(1:kr_ndet, j))
            bsub(:, j) = bsub(:, j) - ovlp * bsub(:, i)
            ssub(:, j) = ssub(:, j) - ovlp * ssub(:, i)
          end do
          r_norm = dznrm2(kr_ndet, bsub(1, j), 1)
          bsub(:, j) = bsub(:, j) / r_norm
          ssub(:, j) = ssub(:, j) / r_norm
        end do
        nsub = nkeep
        n_restart = n_restart + 1
        cycle
      end if

      ! One new direction per unconverged root: the Davidson (diagonal)
      ! preconditioned residual, normalized and then orthogonalized twice
      ! against the subspace; if it lies (numerically) in the subspace, the
      ! residual itself, which is orthogonal to it
      nadd = 0
      do j = 1, n_dav
        if (r_root(j) <= dav_tol_root(j)) cycle
        rvec = matmul(ssub(:, 1:nsub), vred(1:nsub, j)) - &
               evals(j) * matmul(bsub(:, 1:nsub), vred(1:nsub, j))
        do i = 1, kr_ndet
          denom = hdiag(i) - evals(j)
          if (abs(denom) < 1.0d-3) denom = sign(1.0d-3, denom + 1.0d-16)
          tvec(i) = -rvec(i) / denom
        end do
        call kr_dav_orth_new(tvec, nsub + nadd, r_norm)
        if (r_norm <= DAV_LINDEP) then
          tvec = rvec
          call kr_dav_orth_new(tvec, nsub + nadd, r_norm)
        end if
        if (r_norm > DAV_LINDEP) then
          nadd = nadd + 1
          bsub(:, nsub + nadd) = tvec
          call kr_ci_sigma_1body_2body(fcore_act, g2_act, &
                                       bsub(1, nsub + nadd), ssub(1, nsub + nadd))
        end if
      end do
      if (nadd == 0) exit
      nsub = nsub + nadd
    end do

    ! Ritz pairs of the final subspace (it may just have been collapsed)
    if (.not. dav_conv) then
      call kr_dav_rayleigh_ritz()
      dav_conv = .true.
      do j = 1, n_dav
        rvec = matmul(ssub(:, 1:nsub), vred(1:nsub, j)) - &
               evals(j) * matmul(bsub(:, 1:nsub), vred(1:nsub, j))
        r_root(j) = dznrm2(kr_ndet, rvec, 1)
        if (r_root(j) > dav_tol_root(j)) dav_conv = .false.
      end do
      rmax = maxval(r_root(1:kr_nroots))
    end if
    rmax_buf = 0.0d0
    if (n_dav > kr_nroots) rmax_buf = maxval(r_root(kr_nroots + 1:n_dav))
    call samc_get_lupri(lu_w)
    if (dav_conv) then
      write(lu_w, '(A,I5,A,I4,A,1P,D10.2)') &
        ' KR-SA-GASSCF CI block-Davidson converged in', n_iter, &
        ' iterations,', n_restart, ' subspace restarts, max residual', rmax
    else
      write(lu_w, '(A,1P,D10.2,A,D10.2,0P,A,I5,A,I4,A)') &
        '@  WARNING: KR-SA-GASSCF CI block-Davidson not converged: max residual', rmax, &
        ' (buffer roots', rmax_buf, ') after', n_iter, ' iterations (', n_restart, &
        ' subspace restarts)'
    end if

    ! Same phase convention as the full diagonalization: largest component real > 0
    do j = 1, kr_nroots
      kr_state_eact(j) = evals(j)
      rvec = matmul(bsub(:, 1:nsub), vred(1:nsub, j))
      idx_min = 1
      do i = 2, kr_ndet
        if (abs(rvec(i)) > abs(rvec(idx_min))) idx_min = i
      end do
      if (abs(rvec(idx_min)) > 1.0d-14) then
        ovlp = conjg(rvec(idx_min)) / abs(rvec(idx_min))
        rvec = ovlp * rvec
      end if
      kr_ci_vecs(:, j) = rvec
    end do
    deallocate(hdiag, bsub, ssub, hred, vred, evals, rvec, tvec, r_root, &
               zwork, rwork)

  contains

    ! Residual threshold of Ritz pair j: the kr_nroots roots, then the buffer
    pure real(8) function dav_tol_root(jroot)
      integer, intent(in) :: jroot
      if (jroot <= kr_nroots) then
        dav_tol_root = DAV_TOL
      else
        dav_tol_root = DAV_TOL_BUF
      end if
    end function dav_tol_root

    ! Hermitian reduced matrix of the current subspace and its eigenpairs
    subroutine kr_dav_rayleigh_ritz()
      integer :: ii, jj, info_rr
      complex(8) :: hij
      do jj = 1, nsub
        do ii = 1, jj
          hij = 0.5d0 * (dot_product(bsub(1:kr_ndet, ii), ssub(1:kr_ndet, jj)) + &
                         conjg(dot_product(bsub(1:kr_ndet, jj), ssub(1:kr_ndet, ii))))
          hred(ii, jj) = hij
          hred(jj, ii) = conjg(hij)
        end do
      end do
      vred(1:nsub, 1:nsub) = hred(1:nsub, 1:nsub)
      call zheev('V', 'U', nsub, vred, max_sub, evals, zwork, 4 * max_sub, rwork, info_rr)
      if (info_rr /= 0) call quit('solve_gas_ci: Davidson ZHEEV failed')
    end subroutine kr_dav_rayleigh_ritz

    ! Normalize v, orthogonalize it twice (classical Gram-Schmidt) against
    ! bsub(:, 1:nb), normalize again; v_norm is its norm before the last step
    subroutine kr_dav_orth_new(v, nb, v_norm)
      complex(8), intent(inout) :: v(kr_ndet)
      integer, intent(in)       :: nb
      real(8), intent(out)      :: v_norm
      integer :: ipass, ii
      complex(8) :: proj
      v_norm = dznrm2(kr_ndet, v, 1)
      if (v_norm <= 0.0d0) return
      v = v / v_norm
      do ipass = 1, 2
        do ii = 1, nb
          proj = dot_product(bsub(1:kr_ndet, ii), v(1:kr_ndet))
          v = v - proj * bsub(:, ii)
        end do
      end do
      v_norm = dznrm2(kr_ndet, v, 1)
      if (v_norm > DAV_LINDEP) v = v / v_norm
    end subroutine kr_dav_orth_new

  end subroutine solve_gas_ci

  !---------------------------------------------------------------------------
  ! Solve projected Hermitian CI resolvent:
  !   Q_ref (H_CI - eact_ref * I) Q_ref z_out = scale_fac * Q_ref rhs_in
  !---------------------------------------------------------------------------
  subroutine kr_solve_ci_resolvent(eact_ref, c_ref, rhs_in, scale_fac, z_out)
    real(8),    intent(in)  :: eact_ref, scale_fac
    complex(8), intent(in)  :: c_ref(kr_ndet), rhs_in(kr_ndet)
    complex(8), intent(out) :: z_out(kr_ndet)

    integer :: m, it
    real(8) :: de, dznrm2, rz_old, rz_new, pap, alpha_cg, beta_cg, rhs_nrm, res_fin
    complex(8) :: proj
    complex(8), allocatable :: r(:), p(:), ap(:), fcore_act(:,:), g2_act(:,:,:,:)
    integer :: off_a

    z_out = dcmplx(0.0d0, 0.0d0)
    if (kr_ndet <= 1 .or. kr_nact_sp == 0) return

    if (kr_has_full_ci .and. kr_ndet <= MAX_EXACT_DET) then
      do m = 1, kr_ndet
        de = kr_full_ci_evals(m) - eact_ref
        if (abs(de) > 1.0d-10) then
          proj = scale_fac * dot_product(kr_full_ci_evecs(1:kr_ndet, m), rhs_in(1:kr_ndet)) / de
          z_out = z_out + proj * kr_full_ci_evecs(:, m)
        end if
      end do
      proj  = dot_product(c_ref(1:kr_ndet), z_out(1:kr_ndet))
      z_out = z_out - proj * c_ref
      return
    end if

    off_a = 2 * kr_ninact
    allocate(r(kr_ndet), p(kr_ndet), ap(kr_ndet), &
             fcore_act(kr_nact_sp, kr_nact_sp), &
             g2_act(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp))
    fcore_act = kr_fcore_sp(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp)
    g2_act    = kr_g2_sp(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp, &
                         off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp)

    r = scale_fac * rhs_in
    do m = 1, kr_nroots
      if (abs(kr_state_eact(m) - eact_ref) <= 1.0d-10) then
        proj = dot_product(kr_ci_vecs(1:kr_ndet, m), r(1:kr_ndet))
        r = r - proj * kr_ci_vecs(:, m)
      end if
    end do
    proj = dot_product(c_ref(1:kr_ndet), r(1:kr_ndet))
    r = r - proj * c_ref
    p = r
    rz_old = dble(dot_product(r(1:kr_ndet), r(1:kr_ndet)))
    rhs_nrm = sqrt(max(0.0d0, rz_old))

    do it = 1, min(200, kr_ndet)
      if (sqrt(max(0.0d0, rz_old)) < 1.0d-12) exit
      call kr_ci_sigma_1body_2body(fcore_act, g2_act, p, ap)
      ap = ap - eact_ref * p
      do m = 1, kr_nroots
        if (abs(kr_state_eact(m) - eact_ref) <= 1.0d-10) then
          proj = dot_product(kr_ci_vecs(1:kr_ndet, m), ap(1:kr_ndet))
          ap = ap - proj * kr_ci_vecs(:, m)
        end if
      end do
      proj = dot_product(c_ref(1:kr_ndet), ap(1:kr_ndet))
      ap = ap - proj * c_ref
      pap = dble(dot_product(p(1:kr_ndet), ap(1:kr_ndet)))
      if (abs(pap) < 1.0d-20) exit
      alpha_cg = rz_old / pap
      z_out = z_out + alpha_cg * p
      r     = r - alpha_cg * ap
      rz_new = dble(dot_product(r(1:kr_ndet), r(1:kr_ndet)))
      if (rz_old < 1.0d-28) exit
      beta_cg = rz_new / rz_old
      p = r + beta_cg * p
      rz_old = rz_new
    end do
    res_fin = dznrm2(kr_ndet, r, 1)
    if (res_fin > 1.0d-6 * max(1.0d0, rhs_nrm)) then
      kr_ci_resolvent_unconv = kr_ci_resolvent_unconv + 1
    end if
    proj  = dot_product(c_ref(1:kr_ndet), z_out(1:kr_ndet))
    z_out = z_out - proj * c_ref
    deallocate(r, p, ap, fcore_act, g2_act)
  end subroutine kr_solve_ci_resolvent

  !---------------------------------------------------------------------------
  ! Enumerate non-redundant orbital rotation parameters in sp(M_K) or u(2*M_K)
  !---------------------------------------------------------------------------
  subroutine setup_orbital_parameter_space()
    integer :: p, q, sp_p, sp_q, npar, icomp

    allocate(kr_sp_space(kr_nspinor))
    kr_sp_space = -1
    do p = 1, 2 * kr_ninact
      kr_sp_space(p) = 0
    end do
    sp_p = 2 * kr_ninact
    do q = 1, kr_ngas
      do p = 1, 2 * kr_gas_mpair(q)
        sp_p = sp_p + 1
        kr_sp_space(sp_p) = q
      end do
    end do

    npar = 0
    if (.not. kr_is_ku) then
      ! KR mode: 4 real quaternion parameters per inter-subspace pair (p > q)
      do q = 1, kr_norbt
        sp_q = kr_sp_space(2 * q - 1)
        do p = q + 1, kr_norbt
          sp_p = kr_sp_space(2 * p - 1)
          if (sp_p == sp_q) cycle
          npar = npar + 4
        end do
      end do
      kr_norb_param = npar
      allocate(kr_par_p(max(1, npar)), kr_par_q(max(1, npar)), kr_par_comp(max(1, npar)))
      npar = 0
      do q = 1, kr_norbt
        sp_q = kr_sp_space(2 * q - 1)
        do p = q + 1, kr_norbt
          sp_p = kr_sp_space(2 * p - 1)
          if (sp_p == sp_q) cycle
          do icomp = 1, 4
            npar = npar + 1
            kr_par_p(npar)    = p
            kr_par_q(npar)    = q
            kr_par_comp(npar) = icomp
          end do
        end do
      end do
    else
      ! KU mode: 2 real parameters (Re, Im) per inter-subspace spinor pair (p > q)
      do q = 1, kr_nspinor
        sp_q = kr_sp_space(q)
        do p = q + 1, kr_nspinor
          sp_p = kr_sp_space(p)
          if (sp_p == sp_q) cycle
          npar = npar + 2
        end do
      end do
      kr_norb_param = npar
      allocate(kr_par_p(max(1, npar)), kr_par_q(max(1, npar)), kr_par_comp(max(1, npar)))
      npar = 0
      do q = 1, kr_nspinor
        sp_q = kr_sp_space(q)
        do p = q + 1, kr_nspinor
          sp_p = kr_sp_space(p)
          if (sp_p == sp_q) cycle
          do icomp = 1, 2
            npar = npar + 1
            kr_par_p(npar)    = p
            kr_par_q(npar)    = q
            kr_par_comp(npar) = icomp
          end do
        end do
      end do
    end if
  end subroutine setup_orbital_parameter_space

  !---------------------------------------------------------------------------
  ! Unpack real orbital vector x(1:kr_norb_param) -> skew-Hermitian K(N_sp, N_sp)
  !---------------------------------------------------------------------------
  subroutine kr_build_skew_k(x_vec, k_mat)
    real(8),    intent(in)  :: x_vec(*)
    complex(8), intent(out) :: k_mat(kr_nspinor, kr_nspinor)

    integer :: idx, p, q, icomp, r1, r2, c1, c2
    real(8) :: v

    k_mat = dcmplx(0.0d0, 0.0d0)
    if (kr_norb_param <= 0) return

    if (.not. kr_is_ku) then
      do idx = 1, kr_norb_param
        v = x_vec(idx)
        if (abs(v) == 0.0d0) cycle
        p     = kr_par_p(idx)
        q     = kr_par_q(idx)
        icomp = kr_par_comp(idx)
        r1 = 2 * p - 1; r2 = 2 * p
        c1 = 2 * q - 1; c2 = 2 * q
        select case (icomp)
        case (1) ! Re(alpha_{pq})
          k_mat(r1, c1) = k_mat(r1, c1) + dcmplx(v, 0.0d0)
          k_mat(r2, c2) = k_mat(r2, c2) + dcmplx(v, 0.0d0)
          k_mat(c1, r1) = k_mat(c1, r1) - dcmplx(v, 0.0d0)
          k_mat(c2, r2) = k_mat(c2, r2) - dcmplx(v, 0.0d0)
        case (2) ! Im(alpha_{pq})
          k_mat(r1, c1) = k_mat(r1, c1) + dcmplx(0.0d0, +v)
          k_mat(r2, c2) = k_mat(r2, c2) + dcmplx(0.0d0, -v)
          k_mat(c1, r1) = k_mat(c1, r1) + dcmplx(0.0d0, +v)
          k_mat(c2, r2) = k_mat(c2, r2) + dcmplx(0.0d0, -v)
        case (3) ! Re(beta_{pq})
          k_mat(r1, c2) = k_mat(r1, c2) + dcmplx(+v, 0.0d0)
          k_mat(r2, c1) = k_mat(r2, c1) + dcmplx(-v, 0.0d0)
          k_mat(c2, r1) = k_mat(c2, r1) - dcmplx(+v, 0.0d0)
          k_mat(c1, r2) = k_mat(c1, r2) - dcmplx(-v, 0.0d0)
        case (4) ! Im(beta_{pq})
          k_mat(r1, c2) = k_mat(r1, c2) + dcmplx(0.0d0, +v)
          k_mat(r2, c1) = k_mat(r2, c1) + dcmplx(0.0d0, +v)
          k_mat(c2, r1) = k_mat(c2, r1) + dcmplx(0.0d0, +v)
          k_mat(c1, r2) = k_mat(c1, r2) + dcmplx(0.0d0, +v)
        end select
      end do
    else
      do idx = 1, kr_norb_param
        v = x_vec(idx)
        if (abs(v) == 0.0d0) cycle
        p     = kr_par_p(idx)
        q     = kr_par_q(idx)
        icomp = kr_par_comp(idx)
        if (icomp == 1) then
          k_mat(p, q) = k_mat(p, q) + dcmplx(+v, 0.0d0)
          k_mat(q, p) = k_mat(q, p) + dcmplx(-v, 0.0d0)
        else
          k_mat(p, q) = k_mat(p, q) + dcmplx(0.0d0, +v)
          k_mat(q, p) = k_mat(q, p) + dcmplx(0.0d0, +v)
        end if
      end do
    end if
  end subroutine kr_build_skew_k

  !---------------------------------------------------------------------------
  ! Contract generalized Fock matrix F_gen(q, m) -> real gradient g_orb(alpha)
  !   g_orb(alpha) = 2 * Re( sum_{m,q} B^{(alpha)}_{m,q} * F_gen(q,m) )
  !---------------------------------------------------------------------------
  subroutine contract_fgen_to_grad(f_gen, g_orb)
    complex(8), intent(in)  :: f_gen(kr_nspinor, kr_nspinor)
    real(8),    intent(out) :: g_orb(*)

    integer :: idx, p, q, icomp, r1, r2, c1, c2
    complex(8) :: d11, d22, d12, d21

    if (kr_norb_param <= 0) return
    g_orb(1:kr_norb_param) = 0.0d0

    if (.not. kr_is_ku) then
      do idx = 1, kr_norb_param
        p     = kr_par_p(idx)
        q     = kr_par_q(idx)
        icomp = kr_par_comp(idx)
        r1 = 2 * p - 1; r2 = 2 * p
        c1 = 2 * q - 1; c2 = 2 * q
        select case (icomp)
        case (1)
          d11 = f_gen(c1, r1) - conjg(f_gen(r1, c1))
          d22 = f_gen(c2, r2) - conjg(f_gen(r2, c2))
          g_orb(idx) = 2.0d0 * dble(d11 + d22)
        case (2)
          d11 = f_gen(c1, r1) - conjg(f_gen(r1, c1))
          d22 = f_gen(c2, r2) - conjg(f_gen(r2, c2))
          g_orb(idx) = 2.0d0 * (-aimag(d11) + aimag(d22))
        case (3)
          d12 = f_gen(c2, r1) - conjg(f_gen(r1, c2))
          d21 = f_gen(c1, r2) - conjg(f_gen(r2, c1))
          g_orb(idx) = 2.0d0 * dble(d12 - d21)
        case (4)
          d12 = f_gen(c2, r1) - conjg(f_gen(r1, c2))
          d21 = f_gen(c1, r2) - conjg(f_gen(r2, c1))
          g_orb(idx) = 2.0d0 * (-aimag(d12) - aimag(d21))
        end select
      end do
    else
      do idx = 1, kr_norb_param
        p     = kr_par_p(idx)
        q     = kr_par_q(idx)
        icomp = kr_par_comp(idx)
        d11   = f_gen(q, p) - conjg(f_gen(p, q))
        if (icomp == 1) then
          g_orb(idx) = 2.0d0 * dble(d11)
        else
          g_orb(idx) = -2.0d0 * aimag(d11)
        end if
      end do
    end if
  end subroutine contract_fgen_to_grad

  !---------------------------------------------------------------------------
  ! Unitary matrix exponential U_new = U_old * exp(K(x_vec)) via ZHEEV on i*K
  !---------------------------------------------------------------------------
  subroutine update_spinor_unitary(u_old, x_vec, u_new)
    complex(8), intent(in)  :: u_old(kr_nspinor, kr_nspinor)
    real(8),    intent(in)  :: x_vec(*)
    complex(8), intent(out) :: u_new(kr_nspinor, kr_nspinor)

    complex(8) :: k_mat(kr_nspinor, kr_nspinor), h_k(kr_nspinor, kr_nspinor)
    complex(8) :: exp_k(kr_nspinor, kr_nspinor), v_sc(kr_nspinor, kr_nspinor)
    real(8)    :: eig_k(kr_nspinor), rwork(3 * kr_nspinor)
    complex(8) :: zwork(4 * kr_nspinor), ph
    integer    :: j, p, a, info

    call kr_build_skew_k(x_vec, k_mat)
    ! H_K = i * K is Hermitian since K^+ = -K; K = -i * V * diag(eig) * V^+
    h_k = dcmplx(0.0d0, 1.0d0) * k_mat
    call zheev('V', 'U', kr_nspinor, h_k, kr_nspinor, eig_k, zwork, &
               4 * kr_nspinor, rwork, info)
    if (info /= 0) call quit('update_spinor_unitary: ZHEEV failed')

    do j = 1, kr_nspinor
      ph = dcmplx(cos(eig_k(j)), -sin(eig_k(j)))
      v_sc(:, j) = h_k(:, j) * ph
    end do
    exp_k = matmul(v_sc, conjg(transpose(h_k)))
    u_new = matmul(u_old, exp_k)

    ! In KR mode, enforce exact Kramers partner relation U(:, 2p) = J * conjg(U(:, 2p-1))
    if (.not. kr_is_ku) then
      do p = 1, kr_norbt
        do a = 1, kr_norbt
          u_new(2 * a - 1, 2 * p) = -conjg(u_new(2 * a,     2 * p - 1))
          u_new(2 * a,     2 * p) = +conjg(u_new(2 * a - 1, 2 * p - 1))
        end do
      end do
    end if
  end subroutine update_spinor_unitary

  !---------------------------------------------------------------------------
  ! Fast O(M_K^2 * N_sp^2) transformation of h^0 and g^0 to spinor basis U
  !---------------------------------------------------------------------------
  subroutine transform_spinor_integrals(u_mat)
    complex(8), intent(in) :: u_mat(kr_nspinor, kr_nspinor)

    integer :: m2, sp2, a, b, p, q, ab, pq
    complex(8), allocatable :: m_pair(:,:), g_cplx(:,:), v_mid(:,:), g_flat(:,:)

    ! 1. 1e spinor Hamiltonian: h_sp = U^+ * h2c_0 * U
    kr_h_sp = matmul(conjg(transpose(u_mat)), matmul(kr_h2c_0, u_mat))
    kr_h_sp = 0.5d0 * (kr_h_sp + conjg(transpose(kr_h_sp)))

    ! 2. 2e spinor integrals via spin-summed spatial pair density M_{(ab),(pq)}
    m2  = kr_norbt * kr_norbt
    sp2 = kr_nspinor * kr_nspinor
    allocate(m_pair(m2, sp2), g_cplx(m2, m2), v_mid(m2, sp2), g_flat(sp2, sp2))

    do q = 1, kr_nspinor
      do p = 1, kr_nspinor
        pq = (q - 1) * kr_nspinor + p
        do b = 1, kr_norbt
          do a = 1, kr_norbt
            ab = (b - 1) * kr_norbt + a
            m_pair(ab, pq) = conjg(u_mat(2*a - 1, p)) * u_mat(2*b - 1, q) + &
                             conjg(u_mat(2*a,     p)) * u_mat(2*b,     q)
          end do
        end do
      end do
    end do

    do b = 1, kr_norbt
      do a = 1, kr_norbt
        ab = (b - 1) * kr_norbt + a
        do q = 1, kr_norbt
          do p = 1, kr_norbt
            pq = (q - 1) * kr_norbt + p
            g_cplx(ab, pq) = dcmplx(kr_g2_0(a, b, p, q), 0.0d0)
          end do
        end do
      end do
    end do

    call zgemm('N', 'N', m2, sp2, m2, dcmplx(1.0d0, 0.0d0), g_cplx, m2, &
               m_pair, m2, dcmplx(0.0d0, 0.0d0), v_mid, m2)
    call zgemm('T', 'N', sp2, sp2, m2, dcmplx(1.0d0, 0.0d0), m_pair, m2, &
               v_mid, m2, dcmplx(0.0d0, 0.0d0), g_flat, sp2)

    kr_g2_sp = reshape(g_flat, (/ kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor /))
    deallocate(m_pair, g_cplx, v_mid, g_flat)

    ! 3. Core Fock matrix f^core and core energy E_core
    kr_fcore_sp = kr_h_sp
    do a = 1, 2 * kr_ninact
      do q = 1, kr_nspinor
        do p = 1, kr_nspinor
          kr_fcore_sp(p, q) = kr_fcore_sp(p, q) + &
                              (kr_g2_sp(p, q, a, a) - kr_g2_sp(p, a, a, q))
        end do
      end do
    end do
    kr_fcore_sp = 0.5d0 * (kr_fcore_sp + conjg(transpose(kr_fcore_sp)))

    kr_ecore = 0.0d0
    do a = 1, 2 * kr_ninact
      kr_ecore = kr_ecore + 0.5d0 * dble(kr_h_sp(a, a) + kr_fcore_sp(a, a))
    end do
  end subroutine transform_spinor_integrals

  !---------------------------------------------------------------------------
  ! Evaluate Generalized Spinor Fock Matrix F_gen(q, m) and real orbital
  ! gradient g_orb(1:kr_norb_param) for any (h_in, g2_in, rdm1_in, rdm2_in)
  !---------------------------------------------------------------------------
  subroutine kr_eval_gen_fock_and_grad(h_in, g2_in, inact_scale, rdm1_in, rdm2_in, &
                                       f_gen_out, g_orb_out)
    complex(8), intent(in)  :: h_in(kr_nspinor, kr_nspinor)
    complex(8), intent(in)  :: g2_in(kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor)
    real(8),    intent(in)  :: inact_scale ! 1.0d0 for full state/SA, 0.0d0 for pure delta-RDM
    complex(8), intent(in)  :: rdm1_in(kr_nact_sp, kr_nact_sp)
    complex(8), intent(in)  :: rdm2_in(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp)
    complex(8), intent(out) :: f_gen_out(kr_nspinor, kr_nspinor)
    real(8),    intent(out) :: g_orb_out(*)

    integer :: nin_sp, off_a, p, m, i, t, u, v, w
    complex(8) :: fc_loc(kr_nspinor, kr_nspinor), fa_loc(kr_nspinor, kr_nspinor)

    nin_sp = 2 * kr_ninact
    off_a  = nin_sp
    f_gen_out = dcmplx(0.0d0, 0.0d0)

    ! Core Fock fc_loc(p, m) = h_in(p, m) + sum_{i in inact} [(pm|ii) - (im|pi)]
    ! Note: inact_scale (1.0 for state/SA, 0.0 for pure delta-RDM) multiplies ONLY the
    ! inactive-only term in inactive rows 1..nin_sp; active rows ALWAYS contract rdm1_in * fc_loc!
    fc_loc = h_in
    do i = 1, nin_sp
      do m = 1, kr_nspinor
        do p = 1, kr_nspinor
          fc_loc(p, m) = fc_loc(p, m) + (g2_in(p, m, i, i) - g2_in(i, m, p, i))
        end do
      end do
    end do

    ! Active Fock fa_loc(q, m) = sum_{t,u} rdm1_in(t,u) [(qm|tu) - (tm|qu)]
    fa_loc = dcmplx(0.0d0, 0.0d0)
    if (kr_nact_sp > 0) then
      do u = 1, kr_nact_sp
        do t = 1, kr_nact_sp
          if (abs(dble(rdm1_in(t, u))) + abs(aimag(rdm1_in(t, u))) < 1.0d-18) cycle
          do m = 1, kr_nspinor
            do p = 1, nin_sp
              fa_loc(p, m) = fa_loc(p, m) + rdm1_in(t, u) * &
                             (g2_in(p, m, off_a + t, off_a + u) - &
                              g2_in(off_a + t, m, p, off_a + u))
            end do
          end do
        end do
      end do
    end if

    ! 1. Inactive rows q = 1..nin_sp
    do p = 1, nin_sp
      f_gen_out(p, :) = inact_scale * fc_loc(p, :) + fa_loc(p, :)
    end do

    ! 2. Active rows q = off_a + u (u = 1..kr_nact_sp)
    if (kr_nact_sp > 0) then
      do u = 1, kr_nact_sp
        do t = 1, kr_nact_sp
          if (abs(dble(rdm1_in(t, u))) + abs(aimag(rdm1_in(t, u))) > 1.0d-18) then
            f_gen_out(off_a + u, :) = f_gen_out(off_a + u, :) + &
                                      rdm1_in(t, u) * fc_loc(off_a + t, :)
          end if
        end do
      end do

      block
        integer :: n_tvw, idx_tvw
        complex(8) :: gv
        complex(8), allocatable :: r2_mat(:,:), f_act_mat(:,:)
        n_tvw = kr_nact_sp * kr_nact_sp * kr_nact_sp
        allocate(r2_mat(kr_nact_sp, n_tvw), f_act_mat(kr_nact_sp, kr_nspinor))
        idx_tvw = 0
        do w = 1, kr_nact_sp
          do v = 1, kr_nact_sp
            do t = 1, kr_nact_sp
              idx_tvw = idx_tvw + 1
              r2_mat(:, idx_tvw) = rdm2_in(t, :, v, w)
            end do
          end do
        end do
        f_act_mat = dcmplx(0.0d0, 0.0d0)
        do m = 1, kr_nspinor
          idx_tvw = 0
          do w = 1, kr_nact_sp
            do v = 1, kr_nact_sp
              do t = 1, kr_nact_sp
                idx_tvw = idx_tvw + 1
                gv = g2_in(off_a + t, m, off_a + v, off_a + w)
                if (abs(dble(gv)) + abs(aimag(gv)) > 1.0d-18) then
                  f_act_mat(:, m) = f_act_mat(:, m) + r2_mat(:, idx_tvw) * gv
                end if
              end do
            end do
          end do
        end do
        f_gen_out(off_a + 1 : off_a + kr_nact_sp, :) = &
          f_gen_out(off_a + 1 : off_a + kr_nact_sp, :) + f_act_mat(:, :)
        deallocate(r2_mat, f_act_mat)
      end block
    end if

    call contract_fgen_to_grad(f_gen_out, g_orb_out)
  end subroutine kr_eval_gen_fock_and_grad

  !---------------------------------------------------------------------------
  ! Evaluate all CI roots, RDMs, state energies, and gradients at current U
  !---------------------------------------------------------------------------
  subroutine evaluate_kr_at_unitary(u_mat, compute_state_grads)
    complex(8), intent(in) :: u_mat(kr_nspinor, kr_nspinor)
    logical,    intent(in) :: compute_state_grads

    integer :: off_a, ir, i, t, u
    real(8) :: dnrm2
    complex(8), allocatable :: fcore_act(:,:), g2_act(:,:,:,:)
    complex(8), allocatable :: rdm1_sa(:,:), rdm2_sa(:,:,:,:), f_gen(:,:)

    call transform_spinor_integrals(u_mat)

    off_a = 2 * kr_ninact
    allocate(fcore_act(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             g2_act(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                    max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             rdm1_sa(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             rdm2_sa(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                     max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             f_gen(kr_nspinor, kr_nspinor))

    if (kr_nact_sp > 0) then
      fcore_act = kr_fcore_sp(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp)
      g2_act    = kr_g2_sp(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp, &
                           off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp)
      call solve_gas_ci(fcore_act, g2_act)
    else
      kr_state_eact = 0.0d0
      kr_ci_vecs    = dcmplx(1.0d0, 0.0d0)
    end if

    rdm1_sa  = dcmplx(0.0d0, 0.0d0)
    rdm2_sa  = dcmplx(0.0d0, 0.0d0)
    kr_e_avg = 0.0d0
    kr_dspinor_unrel = dcmplx(0.0d0, 0.0d0)

    do ir = 1, kr_nroots
      kr_state_etot(ir) = kr_potnuc + kr_ecore + kr_state_eact(ir)
      kr_e_avg = kr_e_avg + kr_weights(ir) * kr_state_etot(ir)

      if (kr_nact_sp > 0) then
        call kr_make_rdm1_rdm2_act(kr_ci_vecs(1, ir), kr_ci_vecs(1, ir), &
                                   kr_rdm1_act(1, 1, ir), kr_rdm2_act(1, 1, 1, 1, ir))
        rdm1_sa = rdm1_sa + kr_weights(ir) * kr_rdm1_act(:, :, ir)
        rdm2_sa = rdm2_sa + kr_weights(ir) * kr_rdm2_act(:, :, :, :, ir)
      end if

      do i = 1, 2 * kr_ninact
        kr_dspinor_unrel(i, i, ir) = dcmplx(1.0d0, 0.0d0)
      end do
      do u = 1, kr_nact_sp
        do t = 1, kr_nact_sp
          kr_dspinor_unrel(off_a + t, off_a + u, ir) = kr_rdm1_act(t, u, ir)
        end do
      end do
    end do

    ! State-averaged orbital gradient
    kr_gorb_avg = 0.0d0
    if (kr_norb_param > 0) then
      call kr_eval_gen_fock_and_grad(kr_h_sp, kr_g2_sp, 1.0d0, rdm1_sa, rdm2_sa, &
                                     f_gen, kr_gorb_avg)
      kr_grdnrm = dnrm2(kr_norb_param, kr_gorb_avg, 1)
    else
      kr_grdnrm = 0.0d0
    end if

    ! Per-state orbital gradients (for coupled Z-vector Lagrangian)
    if (compute_state_grads .and. kr_norb_param > 0) then
      do ir = 1, kr_nroots
        call kr_eval_gen_fock_and_grad(kr_h_sp, kr_g2_sp, 1.0d0, &
                                       kr_rdm1_act(1, 1, ir), &
                                       kr_rdm2_act(1, 1, 1, 1, ir), &
                                       f_gen, kr_gorb_state(1, ir))
      end do
    end if

    ! Spinor diagonal effective energies & SA occupations
    kr_occ_spinor = 0.0d0
    do i = 1, 2 * kr_ninact
      kr_occ_spinor(i) = 1.0d0
    end do
    do t = 1, kr_nact_sp
      kr_occ_spinor(off_a + t) = dble(rdm1_sa(t, t))
    end do
    do i = 1, kr_nspinor
      kr_eps_spinor(i) = dble(kr_fcore_sp(i, i))
      do u = 1, kr_nact_sp
        do t = 1, kr_nact_sp
          kr_eps_spinor(i) = kr_eps_spinor(i) + dble(rdm1_sa(t, u) * &
            (kr_g2_sp(i, i, off_a + t, off_a + u) - kr_g2_sp(off_a + t, i, i, off_a + u)))
        end do
      end do
    end do

    deallocate(fcore_act, g2_act, rdm1_sa, rdm2_sa, f_gen)
  end subroutine evaluate_kr_at_unitary

  !---------------------------------------------------------------------------
  ! Exact Analytical Coupled Orbital-CI Hessian-Vector Product:
  !   s_out = d/dt|_{t=0} g_orb^SA(U_0 * exp(t * K(b_in)))
  !---------------------------------------------------------------------------
  subroutine kr_hessvec_coupled(b_in, s_out)
    real(8), intent(in)  :: b_in(*)
    real(8), intent(out) :: s_out(*)

    integer :: nin_sp, off_a, n_occ_sp, i, p, q, r, s, ir
    complex(8), allocatable :: k_mat(:,:), h1_k(:,:), g2_k(:,:,:,:)
    complex(8), allocatable :: fc1_act(:,:), g2_1_act(:,:,:,:), sig1(:), dc(:)
    complex(8), allocatable :: rdm1_sa(:,:), rdm2_sa(:,:,:,:)
    complex(8), allocatable :: drdm1(:,:), drdm2(:,:,:,:), drdm1_tot(:,:), drdm2_tot(:,:,:,:)
    complex(8), allocatable :: f_gen1(:,:), f_gen2(:,:)
    real(8),    allocatable :: g_part1(:), g_part2(:)
    real(8) :: dznrm2

    if (kr_norb_param <= 0) return
    s_out(1:kr_norb_param) = 0.0d0

    nin_sp   = 2 * kr_ninact
    off_a    = nin_sp
    n_occ_sp = nin_sp + kr_nact_sp

    allocate(k_mat(kr_nspinor, kr_nspinor), &
             h1_k(kr_nspinor, kr_nspinor), &
             g2_k(kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor))
    call kr_build_skew_k(b_in, k_mat)

    ! 1. Sparse 1-index-transformed h^{[1]} = h * K - K * h and g2^{[1]}(:,:,1:n_occ_sp,1:n_occ_sp)
    h1_k = dcmplx(0.0d0, 0.0d0)
    g2_k = dcmplx(0.0d0, 0.0d0)
    block
      integer :: ia, ib
      complex(8) :: kv
      do ib = 1, kr_nspinor
        do ia = 1, kr_nspinor
          kv = k_mat(ia, ib)
          if (abs(dble(kv)) + abs(aimag(kv)) == 0.0d0) cycle
          h1_k(:, ib) = h1_k(:, ib) + kr_h_sp(:, ia) * kv
          h1_k(ia, :) = h1_k(ia, :) - kv * kr_h_sp(ib, :)
          do s = 1, n_occ_sp
            do r = 1, n_occ_sp
              g2_k(:, ib, r, s) = g2_k(:, ib, r, s) + kr_g2_sp(:, ia, r, s) * kv
              g2_k(ia, :, r, s) = g2_k(ia, :, r, s) - kv * kr_g2_sp(ib, :, r, s)
            end do
          end do
          if (ib <= n_occ_sp) then
            do r = 1, n_occ_sp
              g2_k(:, :, r, ib) = g2_k(:, :, r, ib) + kr_g2_sp(:, :, r, ia) * kv
            end do
          end if
          if (ia <= n_occ_sp) then
            do s = 1, n_occ_sp
              g2_k(:, :, ia, s) = g2_k(:, :, ia, s) - kv * kr_g2_sp(:, :, ib, s)
            end do
          end if
        end do
      end do
    end block

    allocate(rdm1_sa(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             rdm2_sa(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                     max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             drdm1_tot(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             drdm2_tot(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                       max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             f_gen1(kr_nspinor, kr_nspinor), f_gen2(kr_nspinor, kr_nspinor), &
             g_part1(kr_norb_param), g_part2(kr_norb_param))

    rdm1_sa   = dcmplx(0.0d0, 0.0d0)
    rdm2_sa   = dcmplx(0.0d0, 0.0d0)
    drdm1_tot = dcmplx(0.0d0, 0.0d0)
    drdm2_tot = dcmplx(0.0d0, 0.0d0)

    do ir = 1, kr_nroots
      if (kr_nact_sp > 0) then
        rdm1_sa = rdm1_sa + kr_weights(ir) * kr_rdm1_act(:, :, ir)
        rdm2_sa = rdm2_sa + kr_weights(ir) * kr_rdm2_act(:, :, :, :, ir)
      end if
    end do

    ! Part 1: Direct orbital-integral derivative at fixed CI vectors
    call kr_eval_gen_fock_and_grad(h1_k, g2_k, 1.0d0, rdm1_sa, rdm2_sa, f_gen1, g_part1)

    ! Part 2: Coupled-perturbed CI response delta_c_I for each weighted root
    g_part2 = 0.0d0
    if (kr_nact_sp > 0 .and. kr_ndet > 1) then
      allocate(fc1_act(kr_nact_sp, kr_nact_sp), &
               g2_1_act(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp), &
               sig1(kr_ndet), dc(kr_ndet), &
               drdm1(kr_nact_sp, kr_nact_sp), &
               drdm2(kr_nact_sp, kr_nact_sp, kr_nact_sp, kr_nact_sp))

      do q = 1, kr_nact_sp
        do p = 1, kr_nact_sp
          fc1_act(p, q) = h1_k(off_a + p, off_a + q)
          do i = 1, nin_sp
            fc1_act(p, q) = fc1_act(p, q) + &
              (g2_k(off_a + p, off_a + q, i, i) - g2_k(i, off_a + q, off_a + p, i))
          end do
        end do
      end do
      g2_1_act = g2_k(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp, &
                      off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp)

      do ir = 1, kr_nroots
        if (kr_weights(ir) <= 1.0d-14) cycle
        call kr_ci_sigma_1body_2body(fc1_act, g2_1_act, kr_ci_vecs(1, ir), sig1)
        call kr_solve_ci_resolvent(kr_state_eact(ir), kr_ci_vecs(1, ir), sig1, -1.0d0, dc)
        if (dznrm2(kr_ndet, dc, 1) > 1.0d-15) then
          call kr_make_rdm1_rdm2_act(dc, kr_ci_vecs(1, ir), drdm1, drdm2)
          drdm1_tot = drdm1_tot + kr_weights(ir) * (drdm1 + conjg(transpose(drdm1)))
          do s = 1, kr_nact_sp
            do r = 1, kr_nact_sp
              do q = 1, kr_nact_sp
                do p = 1, kr_nact_sp
                  drdm2_tot(p, q, r, s) = drdm2_tot(p, q, r, s) + &
                    kr_weights(ir) * (drdm2(p, q, r, s) + conjg(drdm2(q, p, s, r)))
                end do
              end do
            end do
          end do
        end if
      end do

      call kr_eval_gen_fock_and_grad(kr_h_sp, kr_g2_sp, 0.0d0, drdm1_tot, drdm2_tot, &
                                     f_gen2, g_part2)
      deallocate(fc1_act, g2_1_act, sig1, dc, drdm1, drdm2)
    end if

    s_out(1:kr_norb_param) = g_part1 + g_part2
    deallocate(k_mat, h1_k, g2_k, rdm1_sa, rdm2_sa, drdm1_tot, drdm2_tot, &
               f_gen1, f_gen2, g_part1, g_part2)
  end subroutine kr_hessvec_coupled

  !---------------------------------------------------------------------------
  ! Assemble exact symmetrized coupled Hessian H_SA (kr_norb_param x kr_norb_param)
  !---------------------------------------------------------------------------
  subroutine kr_build_full_coupled_hessian(h_sa_out)
    real(8), intent(out) :: h_sa_out(kr_norb_param, kr_norb_param)
    integer :: j, i
    real(8), allocatable :: e_vec(:), col_vec(:)
    real(8) :: v

    h_sa_out = 0.0d0
    if (kr_norb_param <= 0) return
    allocate(e_vec(kr_norb_param), col_vec(kr_norb_param))
    do j = 1, kr_norb_param
      e_vec = 0.0d0
      e_vec(j) = 1.0d0
      call kr_hessvec_coupled(e_vec, col_vec)
      h_sa_out(:, j) = col_vec(:)
    end do
    do j = 1, kr_norb_param
      do i = j + 1, kr_norb_param
        v = 0.5d0 * (h_sa_out(i, j) + h_sa_out(j, i))
        h_sa_out(i, j) = v
        h_sa_out(j, i) = v
      end do
    end do
    deallocate(e_vec, col_vec)
  end subroutine kr_build_full_coupled_hessian

  !---------------------------------------------------------------------------
  ! Solve coupled orbital step via Steihaug-Toint PCG (or SVD saddle NR for core-hole)
  !---------------------------------------------------------------------------
  subroutine solve_kr_orbital_step(damping, trust_rad, x_step, depred, n_hv, &
                                   have_h_cache, h_cache)
    real(8), intent(in)    :: damping, trust_rad
    real(8), intent(out)   :: x_step(*), depred
    integer, intent(out)   :: n_hv
    logical, intent(inout) :: have_h_cache
    real(8), intent(inout) :: h_cache(max(1, kr_norb_param), max(1, kr_norb_param))

    integer :: nw, i, it, max_cg, info, rank_svd, lwork_svd
    integer, allocatable :: iwork_svd(:)
    real(8) :: ddot, dnrm2, g_norm, r_norm, rz_old, rz_new, php, alpha_cg, beta_cg
    real(8) :: x_n2, p_n2, xp, disc, tau, d_est
    real(8), allocatable :: r(:), z(:), p(:), hp(:), precond(:)
    real(8), allocatable :: h_full(:,:), s_vals(:), work_svd(:), rhs_nr(:)

    nw = kr_norb_param
    x_step(1:max(1, nw)) = 0.0d0
    depred = 0.0d0
    n_hv   = 0
    if (nw <= 0) return

    if (lkr_corehole .or. (nw <= 400 .and. dnrm2(nw, kr_gorb_avg, 1) < 1.0d-3)) then
      ! Exact symmetric eigensystem Tikhonov trust-region Newton-Raphson:
      !   x_rot(i) = -(lam_i / (lam_i^2 + mu^2)) * g_rot(i)
      ! Works identically for positive-definite minima and indefinite core-hole saddles,
      ! projects out exact inter-GAS zero modes, and decouples ultra-flat modes cleanly.
      block
        integer :: lwork_ev, ibis
        real(8) :: wk_ev(1), lam_max, mu_min, mu_lo, mu_hi, mu_cur, sn2, lk, xk
        real(8), allocatable :: q_ev(:,:), lam_ev(:), work_ev(:), g_rot(:), x_rot(:)
        allocate(q_ev(nw, nw), lam_ev(nw), g_rot(nw), x_rot(nw))
        if (.not. have_h_cache) then
          call kr_build_full_coupled_hessian(h_cache)
          have_h_cache = .true.
          n_hv = nw
        end if
        q_ev = h_cache(1:nw, 1:nw)
        call dsyev('V', 'U', nw, q_ev, nw, lam_ev, wk_ev, -1, info)
        lwork_ev = max(4 * nw, int(wk_ev(1)) + 64)
        allocate(work_ev(lwork_ev))
        q_ev = h_cache(1:nw, 1:nw)
        call dsyev('V', 'U', nw, q_ev, nw, lam_ev, work_ev, lwork_ev, info)
        if (info /= 0) call quit('solve_kr_orbital_step: DSYEV failed')

        g_rot   = matmul(transpose(q_ev), kr_gorb_avg(1:nw))
        lam_max = max(1.0d-12, maxval(abs(lam_ev)))
        g_norm  = dnrm2(nw, kr_gorb_avg, 1)
        mu_min  = max(1.0d-14, min(1.0d-5, 1.0d-2 * g_norm))
        mu_cur  = mu_min

        sn2 = 0.0d0
        do i = 1, nw
          lk = lam_ev(i)
          if (abs(lk) <= 1.0d-12 * lam_max) then
            x_rot(i) = 0.0d0
          else
            x_rot(i) = -(lk / (lk * lk + mu_cur * mu_cur)) * g_rot(i)
            sn2 = sn2 + x_rot(i) * x_rot(i)
          end if
        end do

        ! By AM-GM, |lk/(lk^2 + mu^2)| <= 1/(2*mu), so ||x(mu_hi)|| <= 0.5 * trust_rad
        if (sqrt(sn2) > trust_rad) then
          mu_lo = mu_min
          mu_hi = max(1.0d0, g_norm / max(trust_rad, 1.0d-12))
          do ibis = 1, 50
            mu_cur = 0.5d0 * (mu_lo + mu_hi)
            sn2 = 0.0d0
            do i = 1, nw
              lk = lam_ev(i)
              if (abs(lk) > 1.0d-12 * lam_max) then
                xk = -(lk / (lk * lk + mu_cur * mu_cur)) * g_rot(i)
                sn2 = sn2 + xk * xk
              end if
            end do
            if (sqrt(sn2) > trust_rad) then
              mu_lo = mu_cur
            else
              mu_hi = mu_cur
            end if
          end do
          mu_cur = mu_hi
          do i = 1, nw
            lk = lam_ev(i)
            if (abs(lk) <= 1.0d-12 * lam_max) then
              x_rot(i) = 0.0d0
            else
              x_rot(i) = -(lk / (lk * lk + mu_cur * mu_cur)) * g_rot(i)
            end if
          end do
        end if

        x_step(1:nw) = matmul(q_ev, x_rot)
        depred = ddot(nw, kr_gorb_avg, 1, x_step, 1) + &
                 0.5d0 * ddot(nw, x_step, 1, matmul(h_cache(1:nw, 1:nw), x_step(1:nw)), 1)
        deallocate(q_ev, lam_ev, work_ev, g_rot, x_rot)
      end block
      return
    end if

    allocate(r(nw), z(nw), p(nw), hp(nw), precond(nw))
    do i = 1, nw
      if (.not. kr_is_ku) then
        d_est = 4.0d0 * abs(kr_eps_spinor(2 * kr_par_p(i) - 1) - &
                            kr_eps_spinor(2 * kr_par_q(i) - 1)) * &
                abs(kr_occ_spinor(2 * kr_par_q(i) - 1) - &
                    kr_occ_spinor(2 * kr_par_p(i) - 1)) + damping
      else
        d_est = 2.0d0 * abs(kr_eps_spinor(kr_par_p(i)) - kr_eps_spinor(kr_par_q(i))) * &
                abs(kr_occ_spinor(kr_par_q(i)) - kr_occ_spinor(kr_par_p(i))) + damping
      end if
      precond(i) = max(d_est, 0.25d0)
    end do

    r = -kr_gorb_avg(1:nw)
    g_norm = dnrm2(nw, r, 1)
    if (g_norm <= 1.0d-15) then
      deallocate(r, z, p, hp, precond)
      return
    end if

    z = r / precond
    p = z
    rz_old = ddot(nw, r, 1, z, 1)
    max_cg = min(nw, 45)

    do it = 1, max_cg
      call kr_hessvec_coupled(p, hp)
      n_hv = n_hv + 1
      if (damping > 0.0d0) hp = hp + damping * p

      php = ddot(nw, p, 1, hp, 1)
      p_n2 = ddot(nw, p, 1, p, 1)
      if (php <= 1.0d-10 * p_n2) then
        ! Only step along genuinely negative curvature; stop cleanly on zero/redundant modes
        if (php < -1.0d-5 * p_n2) then
          x_n2 = ddot(nw, x_step, 1, x_step, 1)
          xp   = ddot(nw, x_step, 1, p, 1)
          disc = max(0.0d0, xp*xp + p_n2 * (trust_rad*trust_rad - x_n2))
          tau  = (-xp + sqrt(disc)) / max(p_n2, 1.0d-30)
          if (it == 1) tau = min(tau, 0.35d0 * trust_rad / max(sqrt(p_n2), 1.0d-30))
          x_step(1:nw) = x_step(1:nw) + tau * p
        end if
        exit
      end if

      alpha_cg = rz_old / php
      if (dnrm2(nw, x_step(1:nw) + alpha_cg * p, 1) >= trust_rad) then
        x_n2 = ddot(nw, x_step, 1, x_step, 1)
        p_n2 = ddot(nw, p, 1, p, 1)
        xp   = ddot(nw, x_step, 1, p, 1)
        disc = max(0.0d0, xp*xp + p_n2 * (trust_rad*trust_rad - x_n2))
        tau  = (-xp + sqrt(disc)) / max(p_n2, 1.0d-30)
        x_step(1:nw) = x_step(1:nw) + tau * p
        exit
      end if

      x_step(1:nw) = x_step(1:nw) + alpha_cg * p
      r = r - alpha_cg * hp
      r_norm = dnrm2(nw, r, 1)
      if (r_norm <= min(1.0d-2, 0.1d0 * g_norm) * g_norm .and. r_norm <= 1.0d-12) exit
      if (r_norm <= 1.0d-3 * g_norm .and. it >= 5) exit

      z = r / precond
      rz_new = ddot(nw, r, 1, z, 1)
      if (abs(rz_old) < 1.0d-30) exit
      beta_cg = rz_new / rz_old
      p = z + beta_cg * p
      rz_old = rz_new
    end do

    call kr_hessvec_coupled(x_step, hp)
    n_hv = n_hv + 1
    depred = ddot(nw, kr_gorb_avg, 1, x_step, 1) + 0.5d0 * ddot(nw, x_step, 1, hp, 1)
    deallocate(r, z, p, hp, precond)
  end subroutine solve_kr_orbital_step

  !---------------------------------------------------------------------------
  ! Main SIRIUS 2-Component KR/KU-SA-GASSCF Optimization Driver
  !---------------------------------------------------------------------------
  subroutine siropt_krgasscf(wrk, lfree, iconv)
    integer, intent(in)    :: lfree
    real(8), intent(inout) :: wrk(lfree)
    integer, intent(out)   :: iconv

    integer :: nsym, nisht, nasht, nocct, nssht, nactel_d, mctype_d
    integer :: nwopt_d, nwoph_d, nnorbt, nnorbx, n2orbx, nnashx, n2ashx
    integer :: nnbasx, n2basx, maxmac, imccno, lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: thrmc

    integer :: a, b, c, d, r1, r2, c1, c2, n_occ_rhf, itmac, itback, n_hv, n_hv_tot, ir
    real(8) :: xi_so, trust_rad, damping, e_prev, g_prev, depred, de_act, ratio, stplen, dnrm2
    real(8), allocatable :: h1_raw(:,:), wso_raw(:,:,:), dip_raw(:,:,:), ang_raw(:,:,:)
    real(8), allocatable :: g2_raw(:,:,:,:), eps_rhf(:), occ_scal(:), x_step(:), h_cache(:,:)
    complex(8), allocatable :: u_trial(:,:), l_sp(:,:), s_sp(:,:)
    complex(8) :: lz_val, sz_val, jz_val
    logical :: used_orb(2048), have_h_cache
    integer :: best_a

    call samc_get_orb_dims(nsym, kr_norbt, kr_nbast, kr_ncmot, &
                           nisht, nasht, nocct, nssht, &
                           nactel_d, mctype_d, nwopt_d, nwoph_d, &
                           nnorbt, nnorbx, n2orbx, nnashx, n2ashx, &
                           nnbasx, n2basx, kr_potnuc, thrmc, maxmac, &
                           imccno, lupri, luw4, lusifc, &
                           nish, nash, nocc, nssh, norb, nbas, &
                           iorb, ibas, icmo, iiorb, iash, &
                           isx, isw, ismo, jwop, muld2h, rep)

    call krgasscf_free_arrays()
    kr_ci_resolvent_unconv = 0
    kr_active   = .true.
    kr_is_ku    = lkumag
    kr_ninact   = kr_ninact_in
    kr_nactel   = kr_nactel_in
    kr_mact     = sum(kr_gas_mpair(1:kr_ngas))
    kr_msec     = kr_norbt - kr_ninact - kr_mact
    kr_nspinor  = 2 * kr_norbt
    kr_nact_sp  = 2 * kr_mact
    kr_nelec_tot = 2 * kr_ninact + kr_nactel
    iconv       = 0

    if (kr_msec < 0) then
      write(lupri, '(/A,I4,A,I4,A,I4)') &
        ' .KRGASSCF ERROR: NINACT + sum(MGAS) =', kr_ninact + kr_mact, &
        ' > NORBT =', kr_norbt
      call quit('.KRGASSCF ERROR: NINACT + MACT > NORBT')
    end if

    allocate(kr_cmo_0(max(4, kr_ncmot)), &
             h1_raw(kr_norbt, kr_norbt), &
             wso_raw(kr_norbt, kr_norbt, 3), &
             dip_raw(kr_norbt, kr_norbt, 3), &
             ang_raw(kr_norbt, kr_norbt, 3), &
             g2_raw(kr_norbt, kr_norbt, kr_norbt, kr_norbt))

    call samc_get_kr_integrals(kr_cmo_0, kr_norbt, kr_nbast, &
                               h1_raw, wso_raw, dip_raw, ang_raw, g2_raw, &
                               lkr_mnfso, kr_used_mnfso, kr_is_dkh, &
                               kr_alphac, kr_potnuc, nactel_d, wrk, lfree)
    kr_c_au = 137.035999084d0

    ! Sort orthonormal spatial reference orbitals by ascending RHF/core Fock energy
    ! so C1 and D2h irreps produce identical physical (core, GAS_1..NGAS, virtual) ordering!
    allocate(kr_orb_perm(kr_norbt), eps_rhf(kr_norbt))
    n_occ_rhf = min(kr_norbt, max(kr_ninact, (kr_nelec_tot + 1) / 2))
    do a = 1, kr_norbt
      eps_rhf(a) = h1_raw(a, a)
      do b = 1, n_occ_rhf
        eps_rhf(a) = eps_rhf(a) + (2.0d0 * g2_raw(a, a, b, b) - g2_raw(a, b, b, a))
      end do
    end do
    used_orb = .false.
    do a = 1, kr_norbt
      best_a = 1
      do b = 1, kr_norbt
        if (.not. used_orb(b)) then
          best_a = b
          exit
        end if
      end do
      do b = best_a + 1, kr_norbt
        if (.not. used_orb(b) .and. eps_rhf(b) < eps_rhf(best_a) - 1.0d-10) then
          best_a = b
        end if
      end do
      used_orb(best_a) = .true.
      kr_orb_perm(a)   = best_a
    end do
    deallocate(eps_rhf)

    allocate(kr_h1_0(kr_norbt, kr_norbt), &
             kr_wso_0(kr_norbt, kr_norbt, 3), &
             kr_dip_0(kr_norbt, kr_norbt, 3), &
             kr_ang_0(kr_norbt, kr_norbt, 3), &
             kr_g2_0(kr_norbt, kr_norbt, kr_norbt, kr_norbt))

    do b = 1, kr_norbt
      do a = 1, kr_norbt
        kr_h1_0(a, b)      = h1_raw(kr_orb_perm(a), kr_orb_perm(b))
        kr_wso_0(a, b, :)  = wso_raw(kr_orb_perm(a), kr_orb_perm(b), :)
        kr_dip_0(a, b, :)  = dip_raw(kr_orb_perm(a), kr_orb_perm(b), :)
        kr_ang_0(a, b, :)  = ang_raw(kr_orb_perm(a), kr_orb_perm(b), :)
        do d = 1, kr_norbt
          do c = 1, kr_norbt
            kr_g2_0(a, b, c, d) = g2_raw(kr_orb_perm(a), kr_orb_perm(b), &
                                         kr_orb_perm(c), kr_orb_perm(d))
          end do
        end do
      end do
    end do
    deallocate(h1_raw, wso_raw, dip_raw, ang_raw, g2_raw)

    ! Build exact 2-component reference Hamiltonian kr_h2c_0(2*M_K, 2*M_K):
    ! Note: on Dalton's AOPROPER, X/Y/Z1SPNORB = sum_C Z_C <chi_mu | (r_C x grad)/r_C^3 | chi_nu>,
    ! so sum_C Z_C l_C / r_C^3 = -i * 1SPNORB, hence (alpha^2/4) h_SO . sigma uses xi_so = -eta * alpha^2 / 4!
    allocate(kr_h2c_0(kr_nspinor, kr_nspinor))
    kr_h2c_0 = dcmplx(0.0d0, 0.0d0)
    xi_so    = -kr_so_scale * (kr_alphac * kr_alphac) / 4.0d0

    do b = 1, kr_norbt
      c1 = 2 * b - 1; c2 = 2 * b
      do a = 1, kr_norbt
        r1 = 2 * a - 1; r2 = 2 * a
        ! Scalar + spin-orbit quaternion block
        kr_h2c_0(r1, c1) = dcmplx(kr_h1_0(a, b), +xi_so * kr_wso_0(a, b, 3))
        kr_h2c_0(r2, c2) = dcmplx(kr_h1_0(a, b), -xi_so * kr_wso_0(a, b, 3))
        kr_h2c_0(r1, c2) = dcmplx(+xi_so * kr_wso_0(a, b, 2), +xi_so * kr_wso_0(a, b, 1))
        kr_h2c_0(r2, c1) = dcmplx(-xi_so * kr_wso_0(a, b, 2), +xi_so * kr_wso_0(a, b, 1))

        ! Orbital Zeeman 1/2 B . L = 1/2 B . (i * ANGMOM) (x) I_2
        if (sum(abs(kr_bfield)) > 1.0d-15) then
          lz_val = dcmplx(0.0d0, 0.5d0 * (kr_bfield(1) * kr_ang_0(a, b, 1) + &
                                          kr_bfield(2) * kr_ang_0(a, b, 2) + &
                                          kr_bfield(3) * kr_ang_0(a, b, 3)))
          kr_h2c_0(r1, c1) = kr_h2c_0(r1, c1) + lz_val
          kr_h2c_0(r2, c2) = kr_h2c_0(r2, c2) + lz_val
          if (a == b) then
            ! Spin Zeeman 1/2 g_e B . (sigma / 2) = (g_e / 4) B . sigma
            kr_h2c_0(r1, c1) = kr_h2c_0(r1, c1) + dcmplx(0.25d0 * kr_g_elec * kr_bfield(3), 0.0d0)
            kr_h2c_0(r2, c2) = kr_h2c_0(r2, c2) - dcmplx(0.25d0 * kr_g_elec * kr_bfield(3), 0.0d0)
            kr_h2c_0(r1, c2) = kr_h2c_0(r1, c2) + &
              0.25d0 * kr_g_elec * dcmplx(kr_bfield(1), -kr_bfield(2))
            kr_h2c_0(r2, c1) = kr_h2c_0(r2, c1) + &
              0.25d0 * kr_g_elec * dcmplx(kr_bfield(1), +kr_bfield(2))
          end if
        end if
      end do
    end do
    kr_h2c_0 = 0.5d0 * (kr_h2c_0 + conjg(transpose(kr_h2c_0)))

    ! Generate GAS determinant space & orbital rotation space
    call generate_gas_determinants(lupri)
    call setup_orbital_parameter_space()

    ! Allocate spinor state arrays
    allocate(kr_u_spinor(kr_nspinor, kr_nspinor), &
             kr_eps_spinor(kr_nspinor), &
             kr_occ_spinor(kr_nspinor), &
             kr_h_sp(kr_nspinor, kr_nspinor), &
             kr_g2_sp(kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor), &
             kr_fcore_sp(kr_nspinor, kr_nspinor), &
             kr_state_eact(kr_nroots), &
             kr_state_etot(kr_nroots), &
             kr_ci_vecs(kr_ndet, kr_nroots), &
             kr_rdm1_act(max(1, kr_nact_sp), max(1, kr_nact_sp), kr_nroots), &
             kr_rdm2_act(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                         max(1, kr_nact_sp), max(1, kr_nact_sp), kr_nroots), &
             kr_dspinor_unrel(kr_nspinor, kr_nspinor, kr_nroots), &
             kr_gorb_state(max(1, kr_norb_param), kr_nroots), &
             kr_gorb_avg(max(1, kr_norb_param)), &
             kr_full_ci_evals(min(MAX_EXACT_DET, max(1, kr_ndet))), &
             kr_full_ci_evecs(min(MAX_EXACT_DET, max(1, kr_ndet)), &
                              min(MAX_EXACT_DET, max(1, kr_ndet))))

    kr_u_spinor = dcmplx(0.0d0, 0.0d0)
    do a = 1, kr_nspinor
      kr_u_spinor(a, a) = dcmplx(1.0d0, 0.0d0)
    end do
    kr_ci_vecs  = dcmplx(0.0d0, 0.0d0)
    kr_rdm1_act = dcmplx(0.0d0, 0.0d0)
    kr_rdm2_act = dcmplx(0.0d0, 0.0d0)

    write(lupri, '(//A/A)') &
      ' ====================================================================', &
      '   SIRIUS 2-Component Kramers Spinor SA-GASSCF Optimization Driver'
    write(lupri, '(A,L2,A,I3,A,I4,A,I7,A,I5)') &
      '   KU_mode:', kr_is_ku, '   N_GAS:', kr_ngas, '   Roots:', kr_nroots, &
      '   N_det(spinor):', kr_ndet, '   N_orb_param:', kr_norb_param
    if (kr_is_dkh) then
      write(lupri, '(A)') '   Scalar one-electron Hamiltonian : Douglas-Kroll (.DOUGLAS-KROLL)'
    else
      write(lupri, '(A)') '   Scalar one-electron Hamiltonian : non-relativistic'
    end if
    if (kr_used_mnfso) then
      write(lupri, '(A,F10.6)') '   Spin-orbit operator             : atomic mean-field '// &
        'X/Y/Z1MNF-SO (.MNFSO), times .SOSCAL =', kr_so_scale
    else
      write(lupri, '(A,F10.6)') '   Spin-orbit operator             : one-electron Breit-Pauli '// &
        'X/Y/Z1SPNORB, times .SOSCAL =', kr_so_scale
    end if
    write(lupri, '(2A)') '   Hamiltonian label (.wfx)        : ', trim(kr_hamiltonian_label())
    if (kr_maxmac_default) then
      write(lupri, '(A,I5,A)') '   Macro iteration limit           :', maxmac, &
        ' (KR-SA-GASSCF default; .MAX MACRO ITERATIONS not given)'
    else
      write(lupri, '(A,I5,A)') '   Macro iteration limit           :', maxmac, &
        ' (.MAX MACRO ITERATIONS)'
    end if
    write(lupri, '(A)') &
      ' ===================================================================='

    allocate(u_trial(kr_nspinor, kr_nspinor), x_step(max(1, kr_norb_param)), &
             h_cache(max(1, kr_norb_param), max(1, kr_norb_param)))
    if (lkr_corehole) then
      trust_rad = 0.20d0
    else
      trust_rad = 0.45d0
    end if
    damping  = 0.0d0
    n_hv_tot = 0

    call evaluate_kr_at_unitary(kr_u_spinor, .true.)

    ! The limit is .MAX MACRO ITERATIONS as given; without it the KR default
    ! (80, or 120 with .KRCORE) was set in KRGASSCF_FINALIZE_SIRINP.
    do itmac = 1, max(1, maxmac)
      write(lupri, '(/A,I4,A,F22.12,A,1P,D13.5)') &
        ' --- KR-GASSCF Macro', itmac, ' :  E_SA =', kr_e_avg, &
        '   ||g_orb^SA|| =', kr_grdnrm
      flush(lupri)

      if (kr_grdnrm <= thrmc .or. kr_norb_param == 0) then
        iconv = 1
        exit
      end if
      if (itmac >= maxmac) exit

      e_prev = kr_e_avg
      g_prev = kr_grdnrm
      damping = 0.0d0
      have_h_cache = .false.
      if (.not. lkr_corehole .and. kr_grdnrm > 5.0d-2) damping = 0.05d0

      do itback = 0, 8
        call solve_kr_orbital_step(damping, trust_rad, x_step, depred, n_hv, &
                                   have_h_cache, h_cache)
        n_hv_tot = n_hv_tot + n_hv
        stplen   = dnrm2(kr_norb_param, x_step, 1)

        call update_spinor_unitary(kr_u_spinor, x_step, u_trial)
        call evaluate_kr_at_unitary(u_trial, .true.)

        de_act = kr_e_avg - e_prev
        if (lkr_corehole .or. (kr_norb_param <= 400 .and. g_prev < 1.0d-3)) then
          ! Saddle-point / local-quadratic Tikhonov-Newton merit function: decrease ||g_orb^SA||
          if (kr_grdnrm < 0.9999d0 * g_prev .or. kr_grdnrm <= thrmc) then
            kr_u_spinor = u_trial
            if (kr_grdnrm < 0.75d0 * g_prev .or. abs(stplen - trust_rad) < 1.0d-6) then
              trust_rad = min(0.35d0, max(1.6d0 * trust_rad, 2.0d0 * stplen))
            end if
            exit
          else
            trust_rad = max(1.0d-6, 0.5d0 * min(trust_rad, stplen))
            call evaluate_kr_at_unitary(kr_u_spinor, .true.)
          end if
        else
          if (abs(depred) > 1.0d-16) then
            ratio = de_act / depred
          else
            ratio = 1.0d0
          end if
          if (de_act <= 1.0d-11 .or. kr_grdnrm <= thrmc) then
            kr_u_spinor = u_trial
            if (ratio > 0.75d0 .and. abs(stplen - trust_rad) < 1.0d-3) then
              trust_rad = min(0.65d0, 1.5d0 * trust_rad)
            else if (ratio < 0.25d0) then
              trust_rad = max(0.02d0, 0.5d0 * trust_rad)
            end if
            exit
          else
            trust_rad = max(1.0d-4, 0.5d0 * min(trust_rad, stplen))
            damping   = max(0.10d0, 3.0d0 * damping + 0.10d0)
            call evaluate_kr_at_unitary(kr_u_spinor, .true.)
          end if
        end if
      end do
    end do

    ! Compute <L_z>, <S_z>, and <J_z = L_z + S_z> in converged spinor basis for summary
    allocate(l_sp(kr_nspinor, kr_nspinor), s_sp(kr_nspinor, kr_nspinor))
    l_sp = dcmplx(0.0d0, 0.0d0)
    s_sp = dcmplx(0.0d0, 0.0d0)
    do b = 1, kr_norbt
      do a = 1, kr_norbt
        l_sp(2*a-1, 2*b-1) = dcmplx(0.0d0, kr_ang_0(a, b, 3))
        l_sp(2*a,   2*b  ) = dcmplx(0.0d0, kr_ang_0(a, b, 3))
      end do
      s_sp(2*b-1, 2*b-1) = dcmplx(+0.5d0, 0.0d0)
      s_sp(2*b,   2*b  ) = dcmplx(-0.5d0, 0.0d0)
    end do
    l_sp = matmul(conjg(transpose(kr_u_spinor)), matmul(l_sp, kr_u_spinor))
    s_sp = matmul(conjg(transpose(kr_u_spinor)), matmul(s_sp, kr_u_spinor))

    write(lupri, '(/A)') &
      ' ===================================================================='
    if (iconv == 1) then
      write(lupri, '(A,I4,A,I6,A)') &
        '@  KR-SA-GASSCF converged in', itmac, ' macro iterations (', &
        n_hv_tot, ' Hessian-vector products).'
    else
      write(lupri, '(A,I4,A)') &
        '@  WARNING: KR-SA-GASSCF did NOT converge in', maxmac, ' macro iterations!'
    end if
    if (kr_ci_resolvent_unconv > 0) then
      write(lupri, '(A,I8,A/A)') '@  WARNING:', kr_ci_resolvent_unconv, &
        ' iterative CI resolvent solves ended with a relative residual above 1.0D-06;', &
        '@           the CI-relaxed orbital Hessian-vector products are not fully converged.'
    end if
    write(lupri, '(A,F22.12)') '@  Final KR-SA-GASSCF energy         :', kr_e_avg
    write(lupri, '(A,1P,D18.8)') '@  Final KR orbital gradient norm    :', kr_grdnrm
    write(lupri, '(/A)') &
      '@  Root    Weight          Total Energy (au)       dE (cm^-1)       <L_z>        <S_z>        <J_z>'
    do ir = 1, kr_nroots
      lz_val = sum(l_sp * kr_dspinor_unrel(:, :, ir))
      sz_val = sum(s_sp * kr_dspinor_unrel(:, :, ir))
      jz_val = lz_val + sz_val
      write(lupri, '(A,I5,F11.6,F25.12,F16.4,3F13.6)') &
        '@', ir, kr_weights(ir), kr_state_etot(ir), &
        (kr_state_etot(ir) - kr_state_etot(1)) * 219474.6313705d0, &
        dble(lz_val), dble(sz_val), dble(jz_val)
    end do
    write(lupri, '(A/)') &
      ' ===================================================================='

    deallocate(u_trial, x_step, h_cache, l_sp, s_sp)

    ! Save standard SIRIFC + "KRGASSCF" labeled record on MPI master rank only
    block
      integer :: myrank_mpi, nprocs_mpi
      call samc_get_mpi_info(myrank_mpi, nprocs_mpi)
      if (myrank_mpi == 0) then
        allocate(occ_scal(max(4, kr_norbt)))
        occ_scal = 0.0d0
        do a = 1, kr_norbt
          occ_scal(kr_orb_perm(a)) = kr_occ_spinor(2*a - 1) + kr_occ_spinor(2*a)
        end do
        call samc_save_kr_sirifc(kr_cmo_0, kr_e_avg, kr_ecore, &
                                 kr_e_avg - kr_potnuc - kr_ecore, &
                                 kr_grdnrm, itmac, occ_scal, wrk, lfree)
        deallocate(occ_scal)
      end if
    end block
  end subroutine siropt_krgasscf

  !---------------------------------------------------------------------------
  ! Serialize / Deserialize "KRGASSCF" record on LUSIFC (SIRIFC)
  !---------------------------------------------------------------------------
  subroutine krgasscf_write_sirifc(lusifc, lab123)
    integer, intent(in)          :: lusifc
    character(len=8), intent(in) :: lab123(3)

    if (.not. kr_active) return
    write(lusifc) lab123, 'KRGASSCF'
    write(lusifc) kr_is_ku, kr_used_mnfso, kr_is_dkh, lkr_corehole, kr_has_full_ci, &
                  kr_norbt, kr_nbast, kr_ncmot, kr_nspinor, kr_ninact, kr_mact, &
                  kr_msec, kr_nact_sp, kr_nactel, kr_nelec_tot, kr_ngas, kr_nroots, &
                  kr_ndet, kr_norb_param
    write(lusifc) kr_gas_mpair, kr_gas_min_cum, kr_gas_max_cum, &
                  kr_weights(1:kr_nroots), kr_bfield, kr_so_scale, &
                  kr_alphac, kr_c_au, kr_g_elec, kr_potnuc, kr_ecore, &
                  kr_e_avg, kr_grdnrm
    write(lusifc) kr_sp_space, kr_orb_perm, kr_par_p, kr_par_q, kr_par_comp, kr_det_bits
    write(lusifc) kr_cmo_0, kr_h1_0, kr_wso_0, kr_dip_0, kr_ang_0, kr_g2_0
    write(lusifc) kr_h2c_0, kr_u_spinor, kr_eps_spinor, kr_occ_spinor, &
                  kr_h_sp, kr_g2_sp, kr_fcore_sp
    write(lusifc) kr_state_eact, kr_state_etot, kr_ci_vecs, &
                  kr_rdm1_act, kr_rdm2_act, kr_dspinor_unrel, &
                  kr_gorb_state, kr_gorb_avg
    if (kr_has_full_ci) then
      write(lusifc) kr_full_ci_evals, kr_full_ci_evecs
    end if
  end subroutine krgasscf_write_sirifc

  subroutine krgasscf_read_sirifc(lusifc, found_out)
    integer, intent(in)  :: lusifc
    logical, intent(out) :: found_out
    logical :: fndlab
    external :: fndlab
    integer :: idum

    if (kr_active .and. kr_nroots > 0 .and. allocated(kr_u_spinor)) then
      found_out = .true.
      return
    end if
    found_out = .false.
    if (lusifc <= 0) then
      call gpopen(lusifc, 'SIRIFC', 'OLD', ' ', 'UNFORMATTED', idum, .false.)
    end if
    rewind(lusifc)
    if (.not. fndlab('KRGASSCF', lusifc)) return

    call krgasscf_free_arrays()
    read(lusifc) kr_is_ku, kr_used_mnfso, kr_is_dkh, lkr_corehole, kr_has_full_ci, &
                 kr_norbt, kr_nbast, kr_ncmot, kr_nspinor, kr_ninact, kr_mact, &
                 kr_msec, kr_nact_sp, kr_nactel, kr_nelec_tot, kr_ngas, kr_nroots, &
                 kr_ndet, kr_norb_param
    read(lusifc) kr_gas_mpair, kr_gas_min_cum, kr_gas_max_cum, &
                 kr_weights(1:kr_nroots), kr_bfield, kr_so_scale, &
                 kr_alphac, kr_c_au, kr_g_elec, kr_potnuc, kr_ecore, &
                 kr_e_avg, kr_grdnrm

    allocate(kr_sp_space(kr_nspinor), kr_orb_perm(kr_norbt), &
             kr_par_p(max(1, kr_norb_param)), kr_par_q(max(1, kr_norb_param)), &
             kr_par_comp(max(1, kr_norb_param)), kr_det_bits(max(1, kr_ndet)))
    read(lusifc) kr_sp_space, kr_orb_perm, kr_par_p, kr_par_q, kr_par_comp, kr_det_bits

    allocate(kr_cmo_0(max(4, kr_ncmot)), &
             kr_h1_0(kr_norbt, kr_norbt), &
             kr_wso_0(kr_norbt, kr_norbt, 3), &
             kr_dip_0(kr_norbt, kr_norbt, 3), &
             kr_ang_0(kr_norbt, kr_norbt, 3), &
             kr_g2_0(kr_norbt, kr_norbt, kr_norbt, kr_norbt))
    read(lusifc) kr_cmo_0, kr_h1_0, kr_wso_0, kr_dip_0, kr_ang_0, kr_g2_0

    allocate(kr_h2c_0(kr_nspinor, kr_nspinor), &
             kr_u_spinor(kr_nspinor, kr_nspinor), &
             kr_eps_spinor(kr_nspinor), &
             kr_occ_spinor(kr_nspinor), &
             kr_h_sp(kr_nspinor, kr_nspinor), &
             kr_g2_sp(kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor), &
             kr_fcore_sp(kr_nspinor, kr_nspinor))
    read(lusifc) kr_h2c_0, kr_u_spinor, kr_eps_spinor, kr_occ_spinor, &
                 kr_h_sp, kr_g2_sp, kr_fcore_sp

    allocate(kr_state_eact(kr_nroots), kr_state_etot(kr_nroots), &
             kr_ci_vecs(kr_ndet, kr_nroots), &
             kr_rdm1_act(max(1, kr_nact_sp), max(1, kr_nact_sp), kr_nroots), &
             kr_rdm2_act(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                         max(1, kr_nact_sp), max(1, kr_nact_sp), kr_nroots), &
             kr_dspinor_unrel(kr_nspinor, kr_nspinor, kr_nroots), &
             kr_gorb_state(max(1, kr_norb_param), kr_nroots), &
             kr_gorb_avg(max(1, kr_norb_param)))
    read(lusifc) kr_state_eact, kr_state_etot, kr_ci_vecs, &
                 kr_rdm1_act, kr_rdm2_act, kr_dspinor_unrel, &
                 kr_gorb_state, kr_gorb_avg

    allocate(kr_full_ci_evals(min(MAX_EXACT_DET, max(1, kr_ndet))), &
             kr_full_ci_evecs(min(MAX_EXACT_DET, max(1, kr_ndet)), &
                              min(MAX_EXACT_DET, max(1, kr_ndet))))
    if (kr_has_full_ci) then
      read(lusifc) kr_full_ci_evals, kr_full_ci_evecs
    end if
    kr_active = .true.
    lkrgasscf = .true.
    found_out = .true.
  end subroutine krgasscf_read_sirifc

end module sir_krgasscf
