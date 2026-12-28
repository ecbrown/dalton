!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!  (C) 2026 Eric C. Brown
!
!  AIM-WFX-3.0 export helpers of the Dalton **AIM module:
!    - <AIM Native Energy Terms>: the complete term-by-term decomposition of the
!      reported total energy of the exported state (same tag and names as DIRAC),
!    - <Dalton One-Electron Operator> and <AIM Native Environment>: the operator the
!      SCF/MCSCF actually used (nonrelativistic or DKH kinetic energy, nuclear
!      model, ECP, finite field, solvent/embedding, dispersion),
!    - <AIM Correlated Energy Metadata>: correlated total energies of MP2/CC runs,
!      recorded beside the SCF-reference state that is exported,
!    - <AIM RDM State Catalog> with generic rank-one tensor records for the
!      state-averaged MCSCF roots and their ensemble average.
!
module dalton_aim_terms
  implicit none
  private

  integer, parameter, public :: AIM_MAX_NT = 24

  type, public :: aim_native_terms_t
    logical :: valid = .false.
    integer :: n = 0
    character(len=32)  :: name(AIM_MAX_NT) = ' '
    real(8)            :: val(AIM_MAX_NT) = 0.0d0
    character(len=32)  :: state = ' '
    character(len=256) :: identity = ' '
  end type aim_native_terms_t

  type, public :: aim_operator_t
    logical :: valid = .false.
    logical :: dkh = .false.
    logical :: ecp = .false.
    logical :: gauss = .false.
    logical :: dft = .false.
    logical :: srdft = .false.
    logical :: dispersion = .false.
    integer :: n_field = 0
    integer :: env = 0
    real(8) :: hfx = 0.0d0
  end type aim_operator_t

  public :: aim_build_native_terms
  public :: aim_write_native_terms
  public :: aim_write_operator_record
  public :: aim_write_corr_metadata
  public :: aim_write_sa_catalog

contains

  !---------------------------------------------------------------------------
  ! Energy decomposition of the exported state. dmo is the electronic one-particle
  ! density matrix of the state in the MO basis of cmo; e_total is the energy that
  ! the file reports. The two-electron term is what remains of the total after every
  ! other term has been evaluated, so the terms sum to e_total exactly.
  !---------------------------------------------------------------------------
  subroutine aim_build_native_terms(norbt, nbast, cmo, dmo, e_total, dipnuc, e_ext, nfld, &
                                    wrk, lfree, state_label, terms, op)
    integer, intent(in)    :: norbt, nbast, lfree, nfld
    real(8), intent(in)    :: cmo(*), dmo(norbt, norbt), e_total, dipnuc(3), e_ext(3)
    real(8), intent(inout) :: wrk(lfree)
    character(len=*), intent(in) :: state_label
    type(aim_native_terms_t), intent(out) :: terms
    type(aim_operator_t), intent(out)     :: op

    real(8) :: t(9), one_nr, corr_h, e_field, two_e, finite_nuc, e_other_env
    real(8) :: e_pcm, e_solv, e_qmmm, e_pe, e_dkh, e_ecp, e_hcorr_other, e_acc
    integer :: info(8), k
    character(len=32) :: hcorr_name

    t = 0.0d0
    info = 0
    call samc_native_energy_terms(cmo, dmo, norbt, nbast, t, info, wrk, lfree)
    if (info(8) /= 1) return

    op%valid = .true.
    op%dkh   = info(1) == 1
    op%ecp   = info(2) == 1
    op%gauss = info(3) == 1
    op%env   = info(4)
    op%dispersion = info(5) == 1
    op%n_field = info(7)
    call samc_get_dft_flags(op%dft, op%srdft)
    op%hfx = t(9)

    one_nr  = t(2) + t(3)
    corr_h  = t(4) - one_nr
    e_field = 0.0d0
    if (nfld > 0) e_field = t(5) - dot_product(dipnuc, e_ext)

    finite_nuc = 0.0d0
    if (op%gauss) then
      call samc_finite_nucleus_term(cmo, dmo, norbt, nbast, finite_nuc, wrk, lfree)
      one_nr = one_nr - finite_nuc
    end if

    e_dkh = 0.0d0
    e_ecp = 0.0d0
    e_hcorr_other = 0.0d0
    hcorr_name = ' '
    if (abs(corr_h) > 1.0d-10) then
      if (op%dkh .and. op%ecp) then
        hcorr_name = 'dkh_ecp_one_electron_correction'
        e_dkh = corr_h
      else if (op%dkh) then
        e_dkh = corr_h
      else if (op%ecp) then
        e_ecp = corr_h
      else
        e_hcorr_other = corr_h
      end if
    end if

    e_solv = 0.0d0
    e_pcm  = 0.0d0
    e_qmmm = 0.0d0
    e_pe   = 0.0d0
    select case (op%env)
    case (1)
      e_solv = t(7)
    case (2, 3)
      e_pcm = t(7)
    case (4, 5, 6, 7)
      e_qmmm = t(7)
    case (8)
      e_pe = t(7)
    case default
      e_other_env = t(7)
      if (abs(e_other_env) > 1.0d-10) e_solv = e_other_env
    end select

    e_acc = t(1) + one_nr + finite_nuc + e_dkh + e_ecp + e_hcorr_other + e_field + t(6) + t(8) &
            + e_solv + e_pcm + e_qmmm + e_pe
    two_e = e_total - e_acc

    k = 0
    call put('total', e_total)
    call put('nuclear_repulsion', t(1))
    call put('one_electron', one_nr)
    call put('two_electron', two_e)
    call put('exchange_correlation', t(6))
    call put('dispersion_correction', t(8))
    call put('external_field', e_field)
    if (len_trim(hcorr_name) > 0) then
      call put(trim(hcorr_name), e_dkh)
    else
      call put('dkh_one_electron_correction', e_dkh)
    end if
    call put('ecp', e_ecp)
    call put('finite_nucleus', finite_nuc)
    call put('solvent', e_solv)
    call put('pcm', e_pcm)
    call put('qmmm', e_qmmm)
    call put('pe_total', e_pe)
    if (abs(e_hcorr_other) > 0.0d0) call put('one_electron_other_correction', e_hcorr_other)
    terms%n = k
    terms%state = state_label
    terms%identity = 'total = nuclear_repulsion + one_electron + two_electron + exchange_correlation' // &
         ' + dispersion_correction + external_field + dkh_one_electron_correction + ecp' // &
         ' + finite_nucleus + solvent + pcm + qmmm + pe_total'
    terms%valid = .true.
  contains
    subroutine put(nm, v)
      character(len=*), intent(in) :: nm
      real(8), intent(in) :: v
      k = k + 1
      terms%name(k) = nm
      terms%val(k)  = v
    end subroutine put
  end subroutine aim_build_native_terms

  !---------------------------------------------------------------------------
  subroutine aim_write_native_terms(iu, terms)
    integer, intent(in) :: iu
    type(aim_native_terms_t), intent(in) :: terms
    integer :: i
    if (.not. terms%valid .or. terms%n <= 0) return
    write(iu, '(A)') '<AIM Native Energy Terms>'
    write(iu, '(A)') ' STATE ' // trim(terms%state)
    write(iu, '(A)') ' IDENTITY ' // trim(terms%identity)
    do i = 1, terms%n
      write(iu, '(1X,A,1X,ES24.16)') trim(terms%name(i)), terms%val(i)
    end do
    write(iu, '(A)') '</AIM Native Energy Terms>'
  end subroutine aim_write_native_terms

  !---------------------------------------------------------------------------
  ! The one-electron operator and environment the energy of the file was computed with
  !---------------------------------------------------------------------------
  subroutine aim_write_operator_record(iu, op, n_nuc, gexp, iecp, ncore, nuc_chg)
    integer, intent(in) :: iu, n_nuc
    type(aim_operator_t), intent(in) :: op
    real(8), intent(in) :: gexp(*), nuc_chg(*)
    integer, intent(in) :: iecp(*), ncore(*)
    character(len=24) :: env_txt
    integer :: i, n_ecp, n_core

    ! Dalton's own tag: aim's <AIM One-Electron Operator> (aim CONVENTIONS.md 4.11.15)
    ! is defined for X2C operators only, and aim refuses any other content.  aim learns
    ! of a scalar DKH or ECP operator from the <Model> label instead.
    write(iu, '(A)') '<Dalton One-Electron Operator>'
    if (op%dkh) then
      write(iu, '(A)') ' KINETIC DKH'
      write(iu, '(A)') ' DKH_ORDER 2'
    else
      write(iu, '(A)') ' KINETIC NONRELATIVISTIC'
      write(iu, '(A)') ' DKH_ORDER 0'
    end if
    if (op%gauss) then
      write(iu, '(A)') ' NUCLEAR_MODEL GAUSSIAN'
    else
      write(iu, '(A)') ' NUCLEAR_MODEL POINT'
    end if
    n_ecp = 0
    n_core = 0
    do i = 1, n_nuc
      if (iecp(i) == 1) n_ecp = n_ecp + 1
      n_core = n_core + max(0, ncore(i))
    end do
    if (op%ecp) then
      write(iu, '(A,I0)') ' ECP_ATOMS ', n_ecp
      write(iu, '(A,I0)') ' ECP_CORE_ELECTRONS ', n_core
    else
      write(iu, '(A)') ' ECP NONE'
    end if
    write(iu, '(A,I0)') ' EXTERNAL_FIELD_OPERATORS ', op%n_field
    write(iu, '(A)') '</Dalton One-Electron Operator>'

    if (op%gauss) then
      write(iu, '(A)') '<Nuclear Charge Distribution>'
      write(iu, '(A)') ' GAUSSIAN'
      write(iu, '(A)') '</Nuclear Charge Distribution>'
      write(iu, '(A)') '<Nuclear Gaussian Exponents>'
      write(iu, '(5(1X,ES24.16E3))') (gexp(i), i = 1, n_nuc)
      write(iu, '(A)') '</Nuclear Gaussian Exponents>'
    end if

    select case (op%env)
    case (1);  env_txt = 'SOLVENT_CAVITY'
    case (2);  env_txt = 'PCM'
    case (3);  env_txt = 'PCMSOLVER'
    case (4);  env_txt = 'QM3'
    case (5);  env_txt = 'QMMM'
    case (6);  env_txt = 'QMMM_PCM'
    case (7);  env_txt = 'QMNPMM'
    case (8);  env_txt = 'PE'
    case default; env_txt = 'NONE'
    end select
    write(iu, '(A)') '<AIM Native Environment>'
    write(iu, '(A)') ' ENVIRONMENT ' // trim(env_txt)
    if (op%dispersion) then
      write(iu, '(A)') ' DISPERSION DFT-D'
    else
      write(iu, '(A)') ' DISPERSION NONE'
    end if
    if (op%srdft) then
      write(iu, '(A)') ' XC SRDFT'
    else if (op%dft) then
      write(iu, '(A)') ' XC DFT'
    else
      write(iu, '(A)') ' XC NONE'
    end if
    write(iu, '(A,ES24.16E3)') ' HF_EXCHANGE_FRACTION ', op%hfx
    write(iu, '(A)') '</AIM Native Environment>'
  end subroutine aim_write_operator_record

  !---------------------------------------------------------------------------
  ! A correlated method (MP2, CC) ran on top of the SCF whose state is exported: say so
  !---------------------------------------------------------------------------
  subroutine aim_write_corr_metadata(iu, flag_mp2, flag_cc, e_scf)
    integer, intent(in) :: iu
    logical, intent(in) :: flag_mp2, flag_cc
    real(8), intent(in) :: e_scf
    integer, parameter :: MAXN = 8
    character(len=10) :: lab(MAXN)
    real(8) :: eref(MAXN), etot(MAXN)
    integer :: n, i
    n = 0
    call samc_get_corr_energy(MAXN, n, lab, eref, etot)
    if (.not. (flag_mp2 .or. flag_cc) .and. n == 0) return
    write(iu, '(A)') '<AIM Correlated Energy Metadata>'
    write(iu, '(A)') ' STATE_DENSITY SCF_REFERENCE'
    write(iu, '(A)') ' CORRELATED_DENSITY_EXPORTED 0'
    write(iu, '(A,ES24.16)') ' REFERENCE_ENERGY_HARTREE ', e_scf
    if (flag_mp2) write(iu, '(A)') ' METHOD_REQUESTED MP2'
    if (flag_cc)  write(iu, '(A)') ' METHOD_REQUESTED CC'
    do i = 1, n
      write(iu, '(A,A,1X,ES24.16)') ' TOTAL_ENERGY_HARTREE ', trim(lab(i)), etot(i)
      write(iu, '(A,A,1X,ES24.16)') ' CORRELATION_ENERGY_HARTREE ', trim(lab(i)), etot(i) - eref(i)
    end do
    if (n == 0) write(iu, '(A)') ' CORRELATED_ENERGY NOT_RECORDED'
    write(iu, '(A)') '</AIM Correlated Energy Metadata>'
  end subroutine aim_write_corr_metadata

  !---------------------------------------------------------------------------
  ! State catalog of a state-averaged MCSCF export: one identity record per root and one
  ! for the ensemble average (when that is the exported state), each linked to its
  ! unrelaxed one-particle density as a generic rank-one tensor in the MO basis. The
  ! primitive-to-MO coefficient map is shared by all states. The ZVEC_RELAXED, spin and
  ! active rank-two blocks keep their legacy blocks and are listed as metadata-only links.
  !---------------------------------------------------------------------------
  subroutine aim_write_sa_catalog(iu, n_prim, norbt, c_prim, n_states, state_mult, state_irrep, &
                                  state_root, state_w, state_e, state_label, dmo_roots, d_ens, e_ens, &
                                  n_elec, use_ens, k_target, converged, has_zvec, has_spin, has_2rdm, &
                                  ensemble_ord)
    integer, intent(in) :: iu, n_prim, norbt, n_states, n_elec, k_target, ensemble_ord
    real(8), intent(in) :: c_prim(n_prim, norbt)
    integer, intent(in) :: state_mult(n_states), state_root(n_states)
    character(len=*), intent(in) :: state_irrep(n_states), state_label(n_states)
    real(8), intent(in) :: state_w(n_states), state_e(n_states), e_ens
    real(8), intent(in) :: dmo_roots(norbt, norbt, n_states), d_ens(norbt, norbt)
    logical, intent(in) :: use_ens, converged, has_zvec, has_2rdm
    logical, intent(in) :: has_spin(n_states)

    integer :: n_rec, i, p, q, rec_id, state_id, n_cat, sel
    real(8) :: wsum, tr_val

    n_cat = n_states
    if (use_ens) n_cat = n_states + 1
    sel = k_target
    if (use_ens) sel = n_states + 1
    wsum = sum(state_w(1:n_states))
    if (wsum <= 0.0d0) wsum = 1.0d0

    write(iu, '(A)') '<AIM RDM WFX Orbital Basis ID>'
    write(iu, '(A)') ' mo_basis'
    write(iu, '(A)') '</AIM RDM WFX Orbital Basis ID>'
    write(iu, '(A)') '<AIM RDM State Catalog>'
    do i = 1, n_cat
      state_id = i - 1
      rec_id = i - 1
      write(iu, '(A)') '<AIM State Identity Record>'
      write(iu, '(A)') '<AIM State ID>'
      write(iu, '(1X,I0)') state_id
      write(iu, '(A)') '</AIM State ID>'
      call text_tag('AIM Producer', 'DALTON')
      call text_tag('AIM Method', 'SA-CASSCF')
      if (i <= n_states) then
        call flag_tag('AIM Has Native Root', 1)
        call int_tag('AIM Native Root', state_root(i))
        call int_tag('AIM Native Root Index Base', 1)
        call int_tag('AIM Native Root Resolved', 1)
        call text_tag('AIM State Symmetry', trim(adjustl(state_irrep(i))))
        call flag_tag('AIM Has State Multiplicity', 1)
        call int_tag('AIM State Multiplicity', state_mult(i))
        call text_tag('AIM State Label', trim(state_label(i)))
      else
        call flag_tag('AIM Has Native Root', 0)
        call flag_tag('AIM Has State Multiplicity', 1)
        call int_tag('AIM State Multiplicity', state_mult(max(1, min(n_states, k_target))))
        call text_tag('AIM State Label', 'ENSEMBLE')
      end if
      call flag_tag('AIM Has State Spin Projection', 0)
      call flag_tag('AIM Has State Energy', 1)
      if (i <= n_states) then
        call real_tag('AIM State Energy Hartree', state_e(i))
      else
        call real_tag('AIM State Energy Hartree', e_ens)
      end if
      ! Roots of the state-averaged calculation are members of ensemble 0 (zero-weight roots included).  The
      ! ensemble-averaged density record is labelled by the ensemble but is not itself a member: AIM refuses an
      ! ensemble ID or weight on a non-member.
      call text_tag('AIM Ensemble Label', 'SA-MCSCF')
      if (i <= n_states) then
        call flag_tag('AIM Has Ensemble ID', 1)
        call int_tag('AIM Ensemble ID', 0)
        call flag_tag('AIM Has Ensemble Member', 1)
        call int_tag('AIM Ensemble Member', 1)
        call flag_tag('AIM Has Ensemble Weight', 1)
        call real_tag('AIM Ensemble Weight', state_w(i) / wsum)
      else
        call flag_tag('AIM Has Ensemble ID', 0)
        call flag_tag('AIM Has Ensemble Member', 1)
        call int_tag('AIM Ensemble Member', 0)
        call flag_tag('AIM Has Ensemble Weight', 0)
      end if
      call int_tag('AIM State Solved', 1)
      call int_tag('AIM State Converged', merge(1, 0, converged))
      call int_tag('AIM State Selected', merge(1, 0, i == sel))
      call text_tag('AIM State Data Status', &
        'rank-1 tensor; rank-2 in legacy Active 2-RDMs (active orbitals); spin density in Dalton section')
      ! rank-one expectation density as a generic tensor record
      call link_block(rec_id, 1, 'CI_UNRELAXED', merge(ensemble_ord, i, i > n_states), 'RDM_BLOCK')
      if (has_zvec) call link_block(-1, 1, 'ZVEC_RELAXED', merge(ensemble_ord, i, i > n_states), 'METADATA_ONLY')
      if (i <= n_states) then
        if (has_spin(i)) call link_block(-1, 1, 'SPIN_DENSITY', i, 'METADATA_ONLY')
      end if
      if (has_2rdm) call link_block(-1, 2, 'CI_UNRELAXED', merge(ensemble_ord, i, i > n_states), 'METADATA_ONLY')
      write(iu, '(A)') '</AIM State Identity Record>'
    end do
    write(iu, '(A)') '</AIM RDM State Catalog>'

    write(iu, '(A)') '<AIM RDM Basis Maps>'
    write(iu, '(A)') '<AIM RDM Basis Root>'
    write(iu, '(A)') '<AIM RDM Basis ID>'
    write(iu, '(A)') ' primitive_basis'
    write(iu, '(A)') '</AIM RDM Basis ID>'
    write(iu, '(A)') '<AIM RDM Basis Function Count>'
    write(iu, '(1X,I0)') n_prim
    write(iu, '(A)') '</AIM RDM Basis Function Count>'
    write(iu, '(A)') '</AIM RDM Basis Root>'
    write(iu, '(A)') '<AIM RDM Basis Map>'
    write(iu, '(A)') '<AIM RDM Basis ID>'
    write(iu, '(A)') ' mo_basis'
    write(iu, '(A)') '</AIM RDM Basis ID>'
    write(iu, '(A)') '<AIM RDM Parent Basis ID>'
    write(iu, '(A)') ' primitive_basis'
    write(iu, '(A)') '</AIM RDM Parent Basis ID>'
    write(iu, '(A)') '<AIM State ID>'
    write(iu, '(A)') ' -1'
    write(iu, '(A)') '</AIM State ID>'
    write(iu, '(A)') '<AIM RDM Parent Function Count>'
    write(iu, '(1X,I0)') n_prim
    write(iu, '(A)') '</AIM RDM Parent Function Count>'
    write(iu, '(A)') '<AIM RDM Function Count>'
    write(iu, '(1X,I0)') norbt
    write(iu, '(A)') '</AIM RDM Function Count>'
    write(iu, '(A)') '<AIM RDM Coefficients Real>'
    do p = 1, n_prim
      write(iu, '(5(1X,ES24.16E3))') (c_prim(p, q), q = 1, norbt)
    end do
    write(iu, '(A)') '</AIM RDM Coefficients Real>'
    write(iu, '(A)') '</AIM RDM Basis Map>'
    write(iu, '(A)') '</AIM RDM Basis Maps>'

    write(iu, '(A)') '<AIM RDM Tensor Blocks>'
    do i = 1, n_cat
      state_id = i - 1
      rec_id = i - 1
      write(iu, '(A)') '<AIM RDM Tensor Block>'
      call int_tag('AIM RDM Record ID', rec_id)
      call int_tag('AIM Bra State ID', state_id)
      call int_tag('AIM Ket State ID', state_id)
      call int_tag('AIM RDM Rank', 1)
      call text_tag('AIM RDM Species Axis', 'electron')
      call text_tag('AIM RDM Species Axis', 'electron')
      call text_tag('AIM RDM Basis Axis', 'mo_basis')
      call text_tag('AIM RDM Basis Axis', 'mo_basis')
      call int_tag('AIM RDM Axis Dimension', norbt)
      call int_tag('AIM RDM Axis Dimension', norbt)
      call text_tag('AIM RDM Density Kind', 'CI_UNRELAXED')
      call text_tag('AIM RDM Normalization', 'particle_counting')
      call text_tag('AIM RDM Basis Scope', 'full')
      call text_tag('AIM RDM Representation', 'real')
      call text_tag('AIM RDM Index Convention', 'aim.rdm.normal_ordered.v1')
      call text_tag('AIM RDM Metric Convention', 'orthonormal_delta')
      ! Trace of the tensor written below, compared with the electron number; Verified records the comparison.
      tr_val = 0.0d0
      if (i <= n_states) then
        do p = 1, norbt
          tr_val = tr_val + dmo_roots(p, p, i)
        end do
      else
        do p = 1, norbt
          tr_val = tr_val + d_ens(p, p)
        end do
      end if
      call int_tag('AIM RDM Has Trace', 1)
      write(iu, '(A)') '<AIM RDM Trace>'
      write(iu, '(1X,ES24.16E3,1X,ES24.16E3)') tr_val, 0.0d0
      write(iu, '(A)') '</AIM RDM Trace>'
      call int_tag('AIM RDM Has Expected Trace', 1)
      write(iu, '(A)') '<AIM RDM Expected Trace>'
      write(iu, '(1X,ES24.16E3,1X,ES24.16E3)') dble(n_elec), 0.0d0
      write(iu, '(A)') '</AIM RDM Expected Trace>'
      call real_tag('AIM RDM Trace Tolerance', 1.0d-8)
      call int_tag('AIM RDM Trace Verified', merge(1, 0, abs(tr_val - dble(n_elec)) <= 1.0d-8))
      write(iu, '(A)') '<AIM RDM Real Values>'
      if (i <= n_states) then
        do p = 1, norbt
          write(iu, '(5(1X,ES24.16E3))') (dmo_roots(p, q, i), q = 1, norbt)
        end do
      else
        do p = 1, norbt
          write(iu, '(5(1X,ES24.16E3))') (d_ens(p, q), q = 1, norbt)
        end do
      end if
      write(iu, '(A)') '</AIM RDM Real Values>'
      write(iu, '(A)') '</AIM RDM Tensor Block>'
    end do
    write(iu, '(A)') '</AIM RDM Tensor Blocks>'
    n_rec = n_cat
    if (n_rec < 0) return
  contains
    subroutine text_tag(tag, v)
      character(len=*), intent(in) :: tag, v
      if (len_trim(v) == 0) return
      write(iu, '(A)') '<' // tag // '>'
      write(iu, '(A)') ' ' // trim(v)
      write(iu, '(A)') '</' // tag // '>'
    end subroutine text_tag
    subroutine int_tag(tag, v)
      character(len=*), intent(in) :: tag
      integer, intent(in) :: v
      write(iu, '(A)') '<' // tag // '>'
      write(iu, '(1X,I0)') v
      write(iu, '(A)') '</' // tag // '>'
    end subroutine int_tag
    subroutine flag_tag(tag, v)
      character(len=*), intent(in) :: tag
      integer, intent(in) :: v
      call int_tag(tag, v)
    end subroutine flag_tag
    subroutine real_tag(tag, v)
      character(len=*), intent(in) :: tag
      real(8), intent(in) :: v
      write(iu, '(A)') '<' // tag // '>'
      write(iu, '(1X,ES24.16E3)') v
      write(iu, '(A)') '</' // tag // '>'
    end subroutine real_tag
    subroutine link_block(rid, rank, kind, ordinal, storage)
      integer, intent(in) :: rid, rank, ordinal
      character(len=*), intent(in) :: kind, storage
      write(iu, '(A)') '<AIM RDM Block Link>'
      call int_tag('AIM RDM Record ID', rid)
      call int_tag('AIM RDM Rank', rank)
      call text_tag('AIM Density Kind', kind)
      call int_tag('AIM WFX State Ordinal', ordinal)
      call text_tag('AIM RDM Storage', storage)
      write(iu, '(A)') '</AIM RDM Block Link>'
    end subroutine link_block
  end subroutine aim_write_sa_catalog

end module dalton_aim_terms
