!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  Multi-Spin State-Interaction, Coupled-Perturbed SA-MCSCF Z-Vector Relaxed
!  1-RDMs, Wigner-Eckart Spin-Orbit / Spin-Dipole / Fermi-Contact Couplings,
!  and Generalized SA / RHF Frequency-Dependent Linear Response (RESPONSE).
!
module rsp_samcscf
  use sir_samcscf
  implicit none
  private

  integer, parameter, public :: MAX_SAFREQ = 32
  integer, parameter, public :: MAX_LRBLK  = 256
  integer, parameter, public :: MAX_SIME   = 8192

  logical, public :: lsamcrsp       = .false.
  logical, public :: lsamc_mag_lr   = .false.
  integer, public :: saroot_target  = 0
  integer, public :: nfreq_sa       = 0
  real(8), public :: freq_sa(MAX_SAFREQ) = 0.0d0
  real(8), public :: damp_sa        = 0.0d0

  logical, public :: rsp_samc_ready = .false.
  logical, public :: rsp_lr_ready   = .false.

  ! Coupled Z-vector relaxed 1-RDMs & state spin densities
  real(8), allocatable, public :: rsp_dmo_rel(:,:,:)
  real(8), allocatable, public :: rsp_dmo_spin(:,:,:)
  logical, allocatable, public :: rsp_has_spin(:)
  real(8), allocatable, public :: rsp_dip_unrel(:,:)
  real(8), allocatable, public :: rsp_dip_rel(:,:)

  ! Spin-conserving (Delta S = 0) Transition 1-RDMs
  integer, public :: rsp_ntdm = 0
  integer, allocatable, public :: rsp_tdm_bra(:)
  integer, allocatable, public :: rsp_tdm_ket(:)
  integer, allocatable, public :: rsp_tdm_mult(:)
  real(8), allocatable, public :: rsp_tdm_dmo(:,:,:)

  ! Spin-changing (|2S_I - 2S_J| == 2) Wigner-Eckart WE-1-RDMs
  integer, public :: rsp_nwetdm = 0
  integer, allocatable, public :: rsp_wetdm_bra(:)
  integer, allocatable, public :: rsp_wetdm_ket(:)
  integer, allocatable, public :: rsp_wetdm_bmult(:)
  integer, allocatable, public :: rsp_wetdm_kmult(:)
  real(8), allocatable, public :: rsp_wetdm_dmo(:,:,:)

  ! State-Interaction Matrix Elements
  integer, public :: rsp_nsime = 0
  integer, allocatable, public :: rsp_sime_bra(:)
  integer, allocatable, public :: rsp_sime_ket(:)
  character(len=24), allocatable, public :: rsp_sime_op(:)
  real(8), allocatable, public :: rsp_sime_val(:,:)

  ! Spin-Orbit + Field Multiplet Eigenvalues
  integer, public :: rsp_nmult_so = 0
  real(8), allocatable, public :: rsp_evals_so(:)

  ! Frequency-dependent Linear Response 1-RDMs & Polarizabilities
  integer, public :: rsp_nlr = 0
  character(len=8), allocatable, public :: rsp_lr_pert(:)
  character(len=8), allocatable, public :: rsp_lr_part(:)
  real(8), allocatable, public :: rsp_lr_omega(:)
  real(8), allocatable, public :: rsp_lr_gamma(:)
  real(8), allocatable, public :: rsp_lr_dmo(:,:,:)
  real(8), public :: rsp_alpha_ten(3, 3, MAX_SAFREQ) = 0.0d0
  ! Gauge origin R_G of the ANGMOM integrals of the BX/BY/BZ response 1-RDMs
  ! (GAGORG when they were computed); **AIM uses it for the diamagnetic current
  real(8), public :: rsp_lr_gauge(3) = 0.0d0
  ! Iterative CI response solves that ended above the residual tolerance
  integer, public :: rsp_ci_lr_unconv = 0
  integer, public :: rsp_nfreq_used = 0
  real(8), public :: rsp_freq_used(MAX_SAFREQ) = 0.0d0

  public :: samcrsp_reset_job
  public :: samcrsp_free_arrays
  public :: samcrsp_set_saroot
  public :: samcrsp_read_safreq
  public :: samcrsp_drv
  public :: samcrsp_compute_rhf_lr

contains

  subroutine samcrsp_free_arrays()
    if (allocated(rsp_dmo_rel))     deallocate(rsp_dmo_rel)
    if (allocated(rsp_dmo_spin))    deallocate(rsp_dmo_spin)
    if (allocated(rsp_has_spin))    deallocate(rsp_has_spin)
    if (allocated(rsp_dip_unrel))   deallocate(rsp_dip_unrel)
    if (allocated(rsp_dip_rel))     deallocate(rsp_dip_rel)
    if (allocated(rsp_tdm_bra))     deallocate(rsp_tdm_bra)
    if (allocated(rsp_tdm_ket))     deallocate(rsp_tdm_ket)
    if (allocated(rsp_tdm_mult))    deallocate(rsp_tdm_mult)
    if (allocated(rsp_tdm_dmo))     deallocate(rsp_tdm_dmo)
    if (allocated(rsp_wetdm_bra))   deallocate(rsp_wetdm_bra)
    if (allocated(rsp_wetdm_ket))   deallocate(rsp_wetdm_ket)
    if (allocated(rsp_wetdm_bmult)) deallocate(rsp_wetdm_bmult)
    if (allocated(rsp_wetdm_kmult)) deallocate(rsp_wetdm_kmult)
    if (allocated(rsp_wetdm_dmo))   deallocate(rsp_wetdm_dmo)
    if (allocated(rsp_sime_bra))    deallocate(rsp_sime_bra)
    if (allocated(rsp_sime_ket))    deallocate(rsp_sime_ket)
    if (allocated(rsp_sime_op))     deallocate(rsp_sime_op)
    if (allocated(rsp_sime_val))    deallocate(rsp_sime_val)
    if (allocated(rsp_evals_so))    deallocate(rsp_evals_so)
    if (allocated(rsp_lr_pert))     deallocate(rsp_lr_pert)
    if (allocated(rsp_lr_part))     deallocate(rsp_lr_part)
    if (allocated(rsp_lr_omega))    deallocate(rsp_lr_omega)
    if (allocated(rsp_lr_gamma))    deallocate(rsp_lr_gamma)
    if (allocated(rsp_lr_dmo))      deallocate(rsp_lr_dmo)
    rsp_ntdm       = 0
    rsp_nwetdm     = 0
    rsp_nsime      = 0
    rsp_nmult_so   = 0
    rsp_nlr        = 0
    rsp_nfreq_used = 0
    rsp_lr_gauge   = 0.0d0
    rsp_samc_ready = .false.
    rsp_lr_ready   = .false.
  end subroutine samcrsp_free_arrays

  !---------------------------------------------------------------------------
  ! Perturbation matrix M of the orbital Zeeman operator for the magnetic
  ! linear response. Dalton's ANGMOM integrals are -<chi|(r - R_G) x nabla|chi>
  ! (Hermit.tex), so L = -i (r - R_G) x nabla = i ANGMOM, and a unit field
  ! along k gives 1/2 B.L = (i/2) ANGMOM_k = -i M with M = -1/2 ANGMOM_k;
  ! solve_general_fock_rpa and add_samc_ci_lr_response take an imaginary
  ! perturbation as -i M (is_imag_anti). The response 1-RDM is then
  ! D(B) = D0 + i B D_imag with D_imag the IMAG block BX/BY/BZ, which gives
  ! the current density of eval_magnetic_current in **AIM.
  ! (Before: +1/2 ANGMOM for RHF, the response to -B, and +ANGMOM for SA-MCSCF,
  ! -2 times the response. Check: H2/aug-cc-pVDZ, B along the bond, gauge
  ! origin 1 bohr off the axis, where J at the BCP must stay ~0: 3.06 au
  ! before, 0.010 au now, with the diamagnetic part 0.130 au.)
  !---------------------------------------------------------------------------
  pure function samc_zeeman_pert(ang) result(m)
    real(8), intent(in) :: ang(:,:,:)
    real(8) :: m(size(ang, 1), size(ang, 2), size(ang, 3))
    m = -0.5d0 * ang
  end function samc_zeeman_pert

  subroutine samcrsp_reset_job()
    lsamcrsp      = .false.
    lsamc_mag_lr  = .false.
    saroot_target = 0
    nfreq_sa      = 0
    freq_sa       = 0.0d0
    damp_sa       = 0.0d0
    call samcrsp_free_arrays()
  end subroutine samcrsp_reset_job

  subroutine samcrsp_set_saroot(lucmd)
    integer, intent(in) :: lucmd
    integer :: lupri
    read(lucmd, *) saroot_target
    if (saroot_target < 1) then
      call samc_get_lupri(lupri)
      write(lupri, '(/A,I8)') ' .SAROOT ERROR: the target state must be >= 1, got', &
        saroot_target
      call quit('.SAROOT: invalid target state')
    end if
    lsamcrsp = .true.
  end subroutine samcrsp_set_saroot

  subroutine samcrsp_read_safreq(lucmd)
    integer, intent(in) :: lucmd
    integer :: i, nf_in, lupri
    read(lucmd, *) nf_in
    if (nf_in < 1 .or. nf_in > MAX_SAFREQ) then
      call samc_get_lupri(lupri)
      write(lupri, '(/A,I8,A,I3,A)') ' .SAFREQ ERROR: number of frequencies', nf_in, &
        ' is outside 1 ..', MAX_SAFREQ, ' (no frequency is dropped silently).'
      call quit('.SAFREQ: number of frequencies outside 1..32')
    end if
    nfreq_sa = nf_in
    read(lucmd, *) (freq_sa(i), i = 1, nfreq_sa)
    lsamcrsp = .true.
  end subroutine samcrsp_read_safreq

  subroutine push_sime(ibra, iket, op_lbl, vx, vy, vz, fnorm_override)
    integer, intent(in)          :: ibra, iket
    character(len=*), intent(in) :: op_lbl
    real(8), intent(in)          :: vx, vy, vz
    real(8), intent(in), optional :: fnorm_override
    real(8) :: fn
    integer :: ncap
    integer,           allocatable :: ibuf(:)
    character(len=24), allocatable :: cbuf(:)
    real(8),           allocatable :: rbuf(:,:)

    ! Grow the storage instead of dropping matrix elements (the .wfx file,
    ! the spin-orbit table and **AIM get all of them)
    if (rsp_nsime >= size(rsp_sime_bra)) then
      ncap = 2 * size(rsp_sime_bra)
      allocate(ibuf(ncap)); ibuf(1:rsp_nsime) = rsp_sime_bra(1:rsp_nsime)
      call move_alloc(ibuf, rsp_sime_bra)
      allocate(ibuf(ncap)); ibuf(1:rsp_nsime) = rsp_sime_ket(1:rsp_nsime)
      call move_alloc(ibuf, rsp_sime_ket)
      allocate(cbuf(ncap)); cbuf(1:rsp_nsime) = rsp_sime_op(1:rsp_nsime)
      call move_alloc(cbuf, rsp_sime_op)
      allocate(rbuf(4, ncap)); rbuf(:, 1:rsp_nsime) = rsp_sime_val(:, 1:rsp_nsime)
      call move_alloc(rbuf, rsp_sime_val)
    end if
    if (present(fnorm_override)) then
      fn = fnorm_override
    else
      fn = sqrt(vx*vx + vy*vy + vz*vz)
    end if
    rsp_nsime = rsp_nsime + 1
    rsp_sime_bra(rsp_nsime)   = ibra
    rsp_sime_ket(rsp_nsime)   = iket
    rsp_sime_op(rsp_nsime)    = trim(op_lbl)
    rsp_sime_val(1, rsp_nsime) = vx
    rsp_sime_val(2, rsp_nsime) = vy
    rsp_sime_val(3, rsp_nsime) = vz
    rsp_sime_val(4, rsp_nsime) = fn
  end subroutine push_sime

  !---------------------------------------------------------------------------
  ! Frequencies of the SA and internal linear response: those of .SAFREQ, else
  ! those of .FREQUE in *LINEAR, else omega = 0 only
  !---------------------------------------------------------------------------
  ! Room for one more response 1-RDM block (stop instead of dropping blocks)
  logical function lr_slot_ok()
    if (rsp_nlr >= MAX_LRBLK) then
      call quit('linear response: more than MAX_LRBLK = 256 response 1-RDM blocks')
    end if
    lr_slot_ok = .true.
  end function lr_slot_ok

  subroutine samc_select_lr_freqs()
    integer :: nf_rsp
    real(8) :: freq_rsp(MAX_SAFREQ)
    if (nfreq_sa > 0) then
      rsp_nfreq_used = nfreq_sa
      rsp_freq_used(1:rsp_nfreq_used) = freq_sa(1:rsp_nfreq_used)
    else
      call samc_get_rsp_freqs(nf_rsp, freq_rsp, MAX_SAFREQ)
      if (nf_rsp > 0) then
        rsp_nfreq_used = nf_rsp
        rsp_freq_used(1:rsp_nfreq_used) = freq_rsp(1:rsp_nfreq_used)
      else
        rsp_nfreq_used = 1
        rsp_freq_used(1) = 0.0d0
      end if
    end if
  end subroutine samc_select_lr_freqs

  !---------------------------------------------------------------------------
  ! Preconditioned CG solver for H_SA^coupled * lambda_o = rhs_o
  !---------------------------------------------------------------------------
  subroutine solve_sa_zvec_orb(cmo, rhs_o, lam_o, r_norm_out, n_iter_out, wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(in)    :: cmo(*), rhs_o(*)
    real(8), intent(out)   :: lam_o(*), r_norm_out
    integer, intent(out)   :: n_iter_out
    real(8), intent(inout) :: wrk(lfree)

    integer :: nw, i, it, max_it
    real(8) :: ddot, dnrm2, rhs_norm, rz_old, rz_new, pap, alpha_cg, beta_cg, diag_i
    real(8), allocatable :: r(:), z(:), p(:), ap(:), precond(:)

    nw = sa_nwopt
    lam_o(1:max(1, nw)) = 0.0d0
    r_norm_out = 0.0d0
    n_iter_out = 0
    if (nw <= 0) return

    rhs_norm = dnrm2(nw, rhs_o, 1)
    if (rhs_norm <= 1.0d-14) return

    allocate(r(nw), z(nw), p(nw), ap(nw), precond(nw))
    do i = 1, nw
      diag_i = abs(sa_ordiag(i))
      if (diag_i < 0.20d0) diag_i = 0.20d0
      precond(i) = diag_i
    end do

    r(1:nw) = rhs_o(1:nw)
    z = r / precond
    p = z
    rz_old = ddot(nw, r, 1, z, 1)
    max_it = min(4 * nw + 20, 200)

    do it = 1, max_it
      r_norm_out = dnrm2(nw, r, 1)
      if (r_norm_out <= max(1.0d-11, 1.0d-11 * rhs_norm)) exit
      n_iter_out = it
      call samcscf_hessvec_orb(cmo, p, ap, wrk, lfree)
      pap = ddot(nw, p, 1, ap, 1)
      if (abs(pap) <= 1.0d-20) exit
      alpha_cg = rz_old / pap
      lam_o(1:nw) = lam_o(1:nw) + alpha_cg * p
      r = r - alpha_cg * ap
      z = r / precond
      rz_new = ddot(nw, r, 1, z, 1)
      if (abs(rz_old) <= 1.0d-30) exit
      beta_cg = rz_new / rz_old
      p = z + beta_cg * p
      rz_old = rz_new
    end do

    r_norm_out = dnrm2(nw, r, 1)
    deallocate(r, z, p, ap, precond)
  end subroutine solve_sa_zvec_orb

  !---------------------------------------------------------------------------
  ! General-symmetry Casida / Coupled-Fock RPA Linear Response Solver
  ! Works for closed-shell RHF (NASHT=0) and general orbital-pair response
  ! across any Abelian irrep iop_sym = 1..NSYM and frequency omega!
  !---------------------------------------------------------------------------
  subroutine solve_general_fock_rpa(norbt, nbast, nsym, nish, nash, nssh, &
                                    iorb, ibas, icmo, norb, nbas, muld2h, &
                                    cmo, d0_mo, f0_mo, v_mo, iop_sym, &
                                    is_imag_anti, omega, d1_mo_out, wrk, lfree)
    integer, intent(in)    :: norbt, nbast, nsym, iop_sym, lfree
    integer, intent(in)    :: nish(8), nash(8), nssh(8), iorb(8), ibas(8)
    integer, intent(in)    :: icmo(8), norb(8), nbas(8), muld2h(8, 8)
    real(8), intent(in)    :: cmo(*), d0_mo(norbt, norbt), f0_mo(norbt, norbt)
    real(8), intent(in)    :: v_mo(norbt, norbt), omega
    logical, intent(in)    :: is_imag_anti
    real(8), intent(out)   :: d1_mo_out(norbt, norbt)
    real(8), intent(inout) :: wrk(lfree)

    integer :: npair, isym_p, isym_q, p, q, ip, iq, idx, jdx, ndim, info, lu_err
    real(8) :: occ_p, occ_q, docc
    integer, allocatable :: pair_p(:), pair_q(:), ipiv(:)
    real(8), allocatable :: pair_docc(:), lhs(:,:), rhs(:), d_trial(:,:)
    real(8), allocatable :: dao(:,:), fao(:,:), fmo(:,:), tmp_ao(:,:)

    d1_mo_out = 0.0d0

    ! Enumerate non-redundant orbital pairs (p > q) with MULD2H(sym_p, sym_q) == iop_sym
    ! and |n_q - n_p| > 1e-8 (generalized occupied-virtual / fractional-NO pairs)
    npair = 0
    do q = 1, norbt
      occ_q = d0_mo(q, q)
      isym_q = 1
      do idx = 1, nsym
        if (q > iorb(idx) .and. q <= iorb(idx) + norb(idx)) isym_q = idx
      end do
      do p = q + 1, norbt
        isym_p = 1
        do idx = 1, nsym
          if (p > iorb(idx) .and. p <= iorb(idx) + norb(idx)) isym_p = idx
        end do
        if (muld2h(isym_p, isym_q) /= iop_sym) cycle
        occ_p = d0_mo(p, p)
        if (abs(occ_q - occ_p) > 1.0d-6) npair = npair + 1
      end do
    end do

    if (npair == 0) return

    allocate(pair_p(npair), pair_q(npair), pair_docc(npair))
    npair = 0
    do q = 1, norbt
      occ_q = d0_mo(q, q)
      isym_q = 1
      do idx = 1, nsym
        if (q > iorb(idx) .and. q <= iorb(idx) + norb(idx)) isym_q = idx
      end do
      do p = q + 1, norbt
        isym_p = 1
        do idx = 1, nsym
          if (p > iorb(idx) .and. p <= iorb(idx) + norb(idx)) isym_p = idx
        end do
        if (muld2h(isym_p, isym_q) /= iop_sym) cycle
        occ_p = d0_mo(p, p)
        if (abs(occ_q - occ_p) > 1.0d-6) then
          npair = npair + 1
          pair_p(npair) = p
          pair_q(npair) = q
          pair_docc(npair) = occ_q - occ_p
        end if
      end do
    end do

    ndim = 2 * npair
    allocate(lhs(ndim, ndim), rhs(ndim), ipiv(ndim), &
             d_trial(norbt, norbt), dao(nbast, nbast), fao(nbast, nbast), &
             fmo(norbt, norbt), tmp_ao(nbast, norbt))
    lhs = 0.0d0
    rhs = 0.0d0

    ! Build exact Casida / Generalized-Fock RPA matrix in (X_{pq}, Y_{pq}) basis
    ! where D^{(1)}_{p,q} = (n_q - n_p) X_{pq}, D^{(1)}_{q,p} = (n_q - n_p) Y_{pq}.
    do jdx = 1, ndim
      d_trial = 0.0d0
      if (jdx <= npair) then
        p = pair_p(jdx)
        q = pair_q(jdx)
        docc = pair_docc(jdx)
        d_trial(p, q) = docc
      else
        p = pair_p(jdx - npair)
        q = pair_q(jdx - npair)
        docc = pair_docc(jdx - npair)
        d_trial(q, p) = docc
      end if

      ! Transform d_trial (MO) -> dao (SO/AO): dao = C * d_trial * C^T
      dao = 0.0d0
      do isym_p = 1, nsym
        isym_q = muld2h(isym_p, iop_sym)
        if (norb(isym_p) > 0 .and. norb(isym_q) > 0 .and. &
            nbas(isym_p) > 0 .and. nbas(isym_q) > 0) then
          call dgemm('N', 'N', nbas(isym_p), norb(isym_q), norb(isym_p), &
                     1.0d0, cmo(icmo(isym_p) + 1), nbas(isym_p), &
                     d_trial(iorb(isym_p) + 1, iorb(isym_q) + 1), norbt, &
                     0.0d0, tmp_ao, nbas(isym_p))
          call dgemm('N', 'T', nbas(isym_p), nbas(isym_q), norb(isym_q), &
                     1.0d0, tmp_ao, nbas(isym_p), &
                     cmo(icmo(isym_q) + 1), nbas(isym_q), &
                     1.0d0, dao(ibas(isym_p) + 1, ibas(isym_q) + 1), nbast)
        end if
      end do

      call samc_sirfck_one(nbast, dao, fao, iop_sym, 3, wrk, lfree)

      ! Transform fao (SO/AO) -> fmo (MO): fmo = C^T * fao * C
      fmo = 0.0d0
      do isym_p = 1, nsym
        isym_q = muld2h(isym_p, iop_sym)
        if (norb(isym_p) > 0 .and. norb(isym_q) > 0 .and. &
            nbas(isym_p) > 0 .and. nbas(isym_q) > 0) then
          call dgemm('N', 'N', nbas(isym_p), norb(isym_q), nbas(isym_q), &
                     1.0d0, fao(ibas(isym_p) + 1, ibas(isym_q) + 1), nbast, &
                     cmo(icmo(isym_q) + 1), nbas(isym_q), &
                     0.0d0, tmp_ao, nbas(isym_p))
          call dgemm('T', 'N', norb(isym_p), norb(isym_q), nbas(isym_p), &
                     1.0d0, cmo(icmo(isym_p) + 1), nbas(isym_p), &
                     tmp_ao, nbas(isym_p), &
                     0.0d0, fmo(iorb(isym_p) + 1, iorb(isym_q) + 1), norbt)
        end if
      end do

      ! Add 1-index Fock commutator [f0_mo, X] + 2e Fock response fmo
      do idx = 1, npair
        ip = pair_p(idx)
        iq = pair_q(idx)
        lhs(idx, jdx)         = fmo(ip, iq)
        lhs(npair + idx, jdx) = fmo(iq, ip)
      end do
      if (jdx <= npair) then
        ip = pair_p(jdx)
        iq = pair_q(jdx)
        lhs(jdx, jdx) = lhs(jdx, jdx) + (f0_mo(ip, ip) - f0_mo(iq, iq)) - omega
      else
        ip = pair_p(jdx - npair)
        iq = pair_q(jdx - npair)
        lhs(jdx, jdx) = lhs(jdx, jdx) + (f0_mo(ip, ip) - f0_mo(iq, iq)) + omega
      end if
    end do

    ! Right-hand side:
    ! - Real symmetric V: -(V_{pq}, V_{qp})
    ! - Imaginary antisymmetric V = -i M (M_{qp} = -M_{pq}), D^{(1)} = i D_imag:
    !   +(M_{pq}, -M_{pq}) = +(V_{pq}, V_{qp})
    do idx = 1, npair
      ip = pair_p(idx)
      iq = pair_q(idx)
      if (is_imag_anti) then
        rhs(idx)         =  v_mo(ip, iq)
        rhs(npair + idx) =  v_mo(iq, ip)
      else
        rhs(idx)         = -v_mo(ip, iq)
        rhs(npair + idx) = -v_mo(iq, ip)
      end if
    end do

    call dgesv(ndim, 1, lhs, ndim, ipiv, rhs, ndim, info)
    if (info /= 0) then
      ! a singular RPA matrix (omega at an excitation energy) has no solution;
      ! do not return a zero response density as if it were one
      call samc_get_lupri(lu_err)
      write(lu_err, '(/A,I6,A,F12.6,A,I3)') ' RPA linear response ERROR: DGESV info =', &
        info, ' (singular RPA matrix) at omega =', omega, ' for perturbation symmetry', &
        iop_sym
      call quit('SA/RHF linear response: singular RPA equations')
    end if
    do idx = 1, npair
      ip = pair_p(idx)
      iq = pair_q(idx)
      docc = pair_docc(idx)
      d1_mo_out(ip, iq) = docc * rhs(idx)
      d1_mo_out(iq, ip) = docc * rhs(npair + idx)
    end do

    deallocate(pair_p, pair_q, pair_docc, lhs, rhs, ipiv, &
               d_trial, dao, fao, fmo, tmp_ao)
  end subroutine solve_general_fock_rpa

  !---------------------------------------------------------------------------
  ! Add multi-group CI state-sum / resolvent linear response contribution
  ! for perturbation V_MO (symmetry iop_sym) at frequency omega!
  !---------------------------------------------------------------------------
  subroutine add_samc_ci_lr_response(norbt, nsym, nish, nash, iorb, iash, &
                                     muld2h, v_mo, iop_sym, is_imag_anti, &
                                     omega, d1_mo_inout, wrk, lfree)
    integer, intent(in)    :: norbt, nsym, iop_sym, lfree
    integer, intent(in)    :: nish(8), nash(8), iorb(8), iash(8), muld2h(8, 8)
    real(8), intent(in)    :: v_mo(norbt, norbt), omega
    logical, intent(in)    :: is_imag_anti
    real(8), intent(inout) :: d1_mo_inout(norbt, norbt)
    real(8), intent(inout) :: wrk(lfree)

    integer :: ist, igrp, isym_0, ispin_0, isym_1, nconf_0, nconf_1, ncdet_1, lcindx_1
    integer :: nconf_chk
    integer :: isym, i, j, p_i, q_j, m, it
    real(8) :: ddot, dnrm2, v_core, coeff, de_p, de_m, w_ist
    real(8) :: rz_old, rz_new, pap, alpha_cg, beta_cg, rhs_nrm
    real(8), allocatable :: v_act(:,:), vc_1(:), c_plus(:), c_minus(:)
    real(8), allocatable :: indx_1(:), det_0(:), det_1(:), rho_tmp(:,:)
    real(8), allocatable :: hmat(:,:), unit_b(:,:), sig_b(:,:), ev_1(:), work_ev(:)
    real(8), allocatable :: r(:), z(:), p(:), ap(:), cdiag(:)
    integer :: ib, nb, nbatch, lwork_ev, info

    if (sa_nasht <= 0) return

    allocate(v_act(sa_nasht, sa_nasht), rho_tmp(sa_nasht, sa_nasht))
    v_act = 0.0d0
    v_core = 0.0d0
    if (iop_sym == 1 .and. .not. is_imag_anti) then
      do isym = 1, nsym
        do i = 1, nish(isym)
          p_i = iorb(isym) + i
          v_core = v_core + 2.0d0 * v_mo(p_i, p_i)
        end do
      end do
    end if
    do isym = 1, nsym
      j = muld2h(isym, iop_sym)
      if (nash(isym) > 0 .and. nash(j) > 0) then
        do p_i = 1, nash(isym)
          do q_j = 1, nash(j)
            v_act(iash(isym) + p_i, iash(j) + q_j) = &
              v_mo(iorb(isym) + nish(isym) + p_i, iorb(j) + nish(j) + q_j)
          end do
        end do
      end if
    end do

    do ist = 1, sa_nstates
      w_ist = sa_state_w(ist)
      if (w_ist <= 1.0d-14) cycle
      igrp    = sa_state_grp(ist)
      isym_0  = sa_state_sym(ist)
      ispin_0 = sa_state_spin(ist)
      nconf_0 = sa_state_nconf(ist)
      isym_1  = muld2h(isym_0, iop_sym)

      ! V|C_0> lies in the CI space of the perturbed symmetry isym_1; size it
      ! from that space (its CSF count can exceed that of every SA group)
      call samc_query_group_dim(isym_1, ispin_0, nconf_1, ncdet_1, lcindx_1, wrk, lfree)
      if (nconf_1 <= 0) cycle
      allocate(vc_1(nconf_1))
      vc_1 = 0.0d0
      call samc_cisig1_cross(isym_0, isym_1, ispin_0, nconf_0, &
                             sa_csf_vec(1, ist), v_act, nconf_chk, vc_1, wrk, lfree)
      if (nconf_chk /= nconf_1) then
        call quit('add_samc_ci_lr_response: CI dimension of the perturbed symmetry changed')
      end if
      if (isym_1 == isym_0) then
        if (abs(v_core) > 0.0d0) then
          vc_1(1:nconf_0) = vc_1(1:nconf_0) + v_core * sa_csf_vec(1:nconf_0, ist)
        end if
        coeff = ddot(nconf_0, sa_csf_vec(1, ist), 1, vc_1, 1)
        vc_1(1:nconf_0) = vc_1(1:nconf_0) - coeff * sa_csf_vec(1:nconf_0, ist)
      end if

      if (dnrm2(nconf_1, vc_1, 1) <= 1.0d-14) then
        deallocate(vc_1)
        cycle
      end if

      allocate(c_plus(nconf_1), c_minus(nconf_1))
      c_plus  = 0.0d0
      c_minus = 0.0d0

      call samc_query_group_dim(isym_1, ispin_0, nconf_1, ncdet_1, lcindx_1, wrk, lfree)
      allocate(indx_1(lcindx_1))
      call samc_activate_group(isym_1, ispin_0, .false., nconf_1, ncdet_1, &
                               lcindx_1, indx_1, wrk, lfree)

      if (nconf_1 <= 300) then
        nbatch = min(32, nconf_1)
        allocate(hmat(nconf_1, nconf_1), unit_b(nconf_1, nbatch), &
                 sig_b(nconf_1, nbatch), ev_1(nconf_1), work_ev(8 * nconf_1))
        hmat = 0.0d0
        do ib = 1, nconf_1, nbatch
          nb = min(nbatch, nconf_1 - ib + 1)
          unit_b = 0.0d0
          do j = 1, nb
            unit_b(ib + j - 1, j) = 1.0d0
          end do
          sig_b = 0.0d0
          call samc_cisigc(nb, unit_b, sig_b, nconf_1, sa_fcac, sa_h2ac, &
                           indx_1, wrk, lfree)
          hmat(1:nconf_1, ib:ib+nb-1) = sig_b(1:nconf_1, 1:nb)
        end do
        do j = 1, nconf_1
          do i = j + 1, nconf_1
            coeff = 0.5d0 * (hmat(i, j) + hmat(j, i))
            hmat(i, j) = coeff
            hmat(j, i) = coeff
          end do
        end do
        lwork_ev = 8 * nconf_1
        call dsyev('V', 'U', nconf_1, hmat, nconf_1, ev_1, work_ev, lwork_ev, info)
        if (info /= 0) then
          ! without the spectrum the CI response term would be silently missing
          call quit('add_samc_ci_lr_response: DSYEV failed')
        end if
        if (info == 0) then
          do m = 1, nconf_1
            if (isym_1 == isym_0 .and. abs(ev_1(m) - sa_state_eact(ist)) < 1.0d-8) cycle
            coeff = ddot(nconf_1, hmat(1, m), 1, vc_1, 1)
            de_p = ev_1(m) - sa_state_eact(ist) - omega
            de_m = ev_1(m) - sa_state_eact(ist) + omega
            if (abs(de_p) > 1.0d-7) then
              if (is_imag_anti) then
                c_plus = c_plus + (coeff / de_p) * hmat(1:nconf_1, m)
              else
                c_plus = c_plus - (coeff / de_p) * hmat(1:nconf_1, m)
              end if
            end if
            if (abs(de_m) > 1.0d-7) then
              if (is_imag_anti) then
                c_minus = c_minus - (coeff / de_m) * hmat(1:nconf_1, m)
              else
                c_minus = c_minus - (coeff / de_m) * hmat(1:nconf_1, m)
              end if
            end if
          end do
        end if
        deallocate(hmat, unit_b, sig_b, ev_1, work_ev)
      else
        ! Iterative PCG resolvent for large NCONF_1
        allocate(r(nconf_1), z(nconf_1), p(nconf_1), ap(nconf_1), cdiag(nconf_1))
        call samc_cidiag(isym_1, sa_fcac, sa_h2ac, indx_1, cdiag, wrk, lfree)
        do ib = 1, 2
          if (ib == 1) then
            de_p = -omega
            if (is_imag_anti) then
              r = vc_1(1:nconf_1)
            else
              r = -vc_1(1:nconf_1)
            end if
          else
            de_p = +omega
            r = -vc_1(1:nconf_1)
          end if
          do m = 1, nconf_1
            coeff = cdiag(m) - sa_state_eact(ist) + de_p
            if (abs(coeff) < 1.0d-3) coeff = sign(1.0d-3, coeff + 1.0d-16)
            z(m) = r(m) / coeff
          end do
          p = z
          rz_old = ddot(nconf_1, r, 1, z, 1)
          rhs_nrm = dnrm2(nconf_1, r, 1)
          do it = 1, min(150, nconf_1)
            if (dnrm2(nconf_1, r, 1) < 1.0d-10) exit
            call samc_cisigc(1, p, ap, nconf_1, sa_fcac, sa_h2ac, indx_1, wrk, lfree)
            ap = ap - (sa_state_eact(ist) - de_p) * p
            if (isym_1 == isym_0) then
              coeff = ddot(nconf_0, sa_csf_vec(1, ist), 1, ap, 1)
              ap = ap - coeff * sa_csf_vec(1:nconf_0, ist)
            end if
            pap = ddot(nconf_1, p, 1, ap, 1)
            if (abs(pap) < 1.0d-18) exit
            alpha_cg = rz_old / pap
            if (ib == 1) then
              c_plus = c_plus + alpha_cg * p
            else
              c_minus = c_minus + alpha_cg * p
            end if
            r = r - alpha_cg * ap
            do m = 1, nconf_1
              coeff = cdiag(m) - sa_state_eact(ist) + de_p
              if (abs(coeff) < 1.0d-3) coeff = sign(1.0d-3, coeff + 1.0d-16)
              z(m) = r(m) / coeff
            end do
            rz_new = ddot(nconf_1, r, 1, z, 1)
            if (abs(rz_old) < 1.0d-24) exit
            beta_cg = rz_new / rz_old
            p = z + beta_cg * p
            rz_old = rz_new
          end do
          if (dnrm2(nconf_1, r, 1) > 1.0d-6 * max(1.0d0, rhs_nrm)) then
            rsp_ci_lr_unconv = rsp_ci_lr_unconv + 1
          end if
        end do
        deallocate(r, z, p, ap, cdiag)
      end if

      ! Contract <C_0 | E_{pq} | c_plus> + <c_minus | E_{pq} | C_0> into d1_mo_inout
      allocate(det_0(sa_state_ndet(ist)), det_1(ncdet_1))
      det_0 = sa_det_vec(1:sa_state_ndet(ist), ist)

      det_1 = 0.0d0
      call samc_csf_to_det(isym_1, ispin_0, nconf_1, ncdet_1, c_plus, det_1, &
                           indx_1, wrk, lfree)
      rho_tmp = 0.0d0
      call samc_det_tdm(isym_0, isym_1, sa_state_ndet(ist), ncdet_1, &
                        det_0, det_1, 0, 0, rho_tmp, wrk, lfree)
      do isym = 1, nsym
        j = muld2h(isym, iop_sym)
        do p_i = 1, nash(isym)
          do q_j = 1, nash(j)
            d1_mo_inout(iorb(isym) + nish(isym) + p_i, iorb(j) + nish(j) + q_j) = &
              d1_mo_inout(iorb(isym) + nish(isym) + p_i, iorb(j) + nish(j) + q_j) + &
              w_ist * rho_tmp(iash(isym) + p_i, iash(j) + q_j)
          end do
        end do
      end do

      det_1 = 0.0d0
      call samc_csf_to_det(isym_1, ispin_0, nconf_1, ncdet_1, c_minus, det_1, &
                           indx_1, wrk, lfree)
      rho_tmp = 0.0d0
      call samc_det_tdm(isym_1, isym_0, ncdet_1, sa_state_ndet(ist), &
                        det_1, det_0, 0, 0, rho_tmp, wrk, lfree)
      do isym = 1, nsym
        j = muld2h(isym, iop_sym)
        do p_i = 1, nash(isym)
          do q_j = 1, nash(j)
            d1_mo_inout(iorb(isym) + nish(isym) + p_i, iorb(j) + nish(j) + q_j) = &
              d1_mo_inout(iorb(isym) + nish(isym) + p_i, iorb(j) + nish(j) + q_j) + &
              w_ist * rho_tmp(iash(isym) + p_i, iash(j) + q_j)
          end do
        end do
      end do

      deallocate(vc_1, c_plus, c_minus, indx_1, det_0, det_1)
    end do

    deallocate(v_act, rho_tmp)
  end subroutine add_samc_ci_lr_response

  !---------------------------------------------------------------------------
  ! Standalone RHF/MCSCF Frequency-Dependent Linear Response helper for **AIM
  !---------------------------------------------------------------------------
  subroutine samcrsp_compute_rhf_lr(do_mag, wrk, lfree)
    integer, intent(in)    :: lfree
    logical, intent(in)    :: do_mag
    real(8), intent(inout) :: wrk(lfree)

    integer :: nsym, norbt, nbast, ncmot, nisht, nasht, nocct, nssht, nactel, mctype
    integer :: nwopt, nwoph, nnorbt, nnorbx, n2orbx, nnashx, n2ashx, nnbasx, n2basx
    integer :: maxmac, imccno, lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: potnuc, thrmc, emy, eactiv, emcscf, antsym
    integer :: istate_s, ispin_s, nactel_s, lsym_s, ksymp
    logical :: found_ifc, found_prp
    integer :: ifreq, ic, jc, isym, i, j, p_i, q_j
    real(8) :: omega, ddot
    character(len=8) :: dip_lbl(3), ang_lbl(3), el_pert(3), mg_pert(3)
    real(8), allocatable :: cmo(:), dv(:), fock_pk(:), d0_mo(:,:), f0_mo(:,:)
    real(8), allocatable :: dip_mo(:,:,:), ang_mo(:,:,:), d1_mo(:,:)
    real(8), allocatable :: fc_pk(:), fv_pk(:)
    integer :: dip_sym(3), ang_sym(3)

    if (rsp_lr_ready .and. rsp_nlr > 0 .and. (.not. do_mag .or. lsamc_mag_lr)) return

    dip_lbl = (/ 'XDIPLEN ', 'YDIPLEN ', 'ZDIPLEN ' /)
    ang_lbl = (/ 'XANGMOM ', 'YANGMOM ', 'ZANGMOM ' /)
    el_pert = (/ 'EX      ', 'EY      ', 'EZ      ' /)
    mg_pert = (/ 'BX      ', 'BY      ', 'BZ      ' /)

    allocate(cmo(262144), dv(4096), fock_pk(262144))
    cmo = 0.0d0; dv = 0.0d0; fock_pk = 0.0d0
    call samc_read_std_sirifc(found_ifc, potnuc, emy, eactiv, emcscf, &
                              istate_s, ispin_s, nactel_s, lsym_s, &
                              cmo, dv, fock_pk, wrk, lfree)
    if (.not. found_ifc) then
      ! no reference wave function: there is nothing to respond
      call quit('SA/RHF linear response: no wave function on SIRIFC')
    end if

    call samc_get_orb_dims(nsym, norbt, nbast, ncmot, &
                           nisht, nasht, nocct, nssht, &
                           nactel, mctype, nwopt, nwoph, &
                           nnorbt, nnorbx, n2orbx, nnashx, n2ashx, &
                           nnbasx, n2basx, potnuc, thrmc, maxmac, &
                           imccno, lupri, luw4, lusifc, &
                           nish, nash, nocc, nssh, norb, nbas, &
                           iorb, ibas, icmo, iiorb, iash, &
                           isx, isw, ismo, jwop, muld2h, rep)

    call samc_ensure_prop_ints(.false., .false., .false., wrk, lfree)

    ! Build D0_MO and F0_MO
    allocate(d0_mo(norbt, norbt), f0_mo(norbt, norbt), &
             dip_mo(norbt, norbt, 3), ang_mo(norbt, norbt, 3), d1_mo(norbt, norbt))
    d0_mo = 0.0d0
    f0_mo = 0.0d0
    do isym = 1, nsym
      do i = 1, nish(isym)
        p_i = iorb(isym) + i
        d0_mo(p_i, p_i) = 2.0d0
      end do
      if (nasht > 0 .and. nash(isym) > 0) then
        do j = 1, nash(isym)
          do i = 1, nash(isym)
            p_i = iash(isym) + i
            q_j = iash(isym) + j
            if (p_i >= q_j) then
              d0_mo(iorb(isym)+nish(isym)+i, iorb(isym)+nish(isym)+j) = &
                dv((p_i*(p_i-1))/2 + q_j)
            else
              d0_mo(iorb(isym)+nish(isym)+i, iorb(isym)+nish(isym)+j) = &
                dv((q_j*(q_j-1))/2 + p_i)
            end if
          end do
        end do
      end if
    end do

    ! F0 = FC + FV, the Fock matrix with the orbital energies on its diagonal.
    ! (The generalized Fock matrix FOCK on SIRIFC, used here before, has zero
    ! secondary columns: the RPA denominators were -eps_i instead of
    ! eps_a - eps_i, e.g. alpha_zz = 10.42 instead of 6.53 au for H2.)
    allocate(fc_pk(max(4, nnorbt)), fv_pk(max(4, nnorbt)))
    call samc_read_std_fcfv(found_ifc, fc_pk, fv_pk)
    if (.not. found_ifc) then
      call quit('SA/RHF linear response: FC and FV not found on SIRIFC')
    end if
    if (nasht == 0) fv_pk = 0.0d0
    do isym = 1, nsym
      do i = 1, norb(isym)
        do j = 1, i
          p_i = iiorb(isym) + (i * (i - 1)) / 2 + j
          f0_mo(iorb(isym) + i, iorb(isym) + j) = fc_pk(p_i) + fv_pk(p_i)
          f0_mo(iorb(isym) + j, iorb(isym) + i) = fc_pk(p_i) + fv_pk(p_i)
        end do
      end do
    end do
    deallocate(fc_pk, fv_pk)

    do ic = 1, 3
      call samc_get_prpmo(dip_lbl(ic), cmo, dip_mo(1, 1, ic), dip_sym(ic), &
                          antsym, found_prp, wrk, lfree)
      if (.not. found_prp) call samc_missing_prpint(dip_lbl(ic))
    end do
    if (do_mag) then
      ! ANGMOM about the current gauge origin (also used for the diamagnetic
      ! current in **AIM), as the perturbation M = -1/2 ANGMOM of the orbital
      ! Zeeman operator 1/2 B.L = -i M.B (see samc_zeeman_pert)
      call samc_get_angmom_mo(cmo, ang_mo, ang_sym, rsp_lr_gauge, wrk, lfree)
      ang_mo = samc_zeeman_pert(ang_mo)
    end if

    call samc_select_lr_freqs()
    write(lupri, '(/A,I3,A/A)') &
      '@  Internal linear response at', rsp_nfreq_used, ' frequencies: orbital-only', &
      '@  coupled-Fock RPA with the Hartree-Fock kernel (no XC kernel, no CI response).'

    if (.not. allocated(rsp_lr_pert)) then
      allocate(rsp_lr_pert(MAX_LRBLK), rsp_lr_part(MAX_LRBLK), &
               rsp_lr_omega(MAX_LRBLK), rsp_lr_gamma(MAX_LRBLK), &
               rsp_lr_dmo(norbt, norbt, MAX_LRBLK))
      rsp_nlr = 0
    end if

    rsp_alpha_ten = 0.0d0
    write(lupri, '(A/A)') &
      '@  Internal RPA dipole polarizability alpha(omega) (au):', &
      '@    omega (au)      alpha_xx        alpha_yy        alpha_zz       alpha_iso'
    do ifreq = 1, rsp_nfreq_used
      omega = rsp_freq_used(ifreq)
      do ic = 1, 3
        d1_mo = 0.0d0
        if (dip_sym(ic) >= 1 .and. dip_sym(ic) <= nsym) then
          call solve_general_fock_rpa(norbt, nbast, nsym, nish, nash, nssh, &
                                      iorb, ibas, icmo, norb, nbas, muld2h, &
                                      cmo, d0_mo, f0_mo, dip_mo(1, 1, ic), &
                                      dip_sym(ic), .false., omega, d1_mo, wrk, lfree)
        end if
        do jc = 1, 3
          rsp_alpha_ten(jc, ic, ifreq) = &
            -ddot(norbt * norbt, dip_mo(1, 1, jc), 1, d1_mo, 1)
        end do
        if (lr_slot_ok()) then
          rsp_nlr = rsp_nlr + 1
          rsp_lr_pert(rsp_nlr)  = el_pert(ic)
          rsp_lr_part(rsp_nlr)  = 'REAL    '
          rsp_lr_omega(rsp_nlr) = omega
          rsp_lr_gamma(rsp_nlr) = damp_sa
          rsp_lr_dmo(:, :, rsp_nlr) = d1_mo
        end if
      end do
      ! For RHF this is the TDHF (RPA) polarizability of *LINEAR .DIPLEN
      write(lupri, '(A,F13.6,4F16.8)') '@', omega, rsp_alpha_ten(1, 1, ifreq), &
        rsp_alpha_ten(2, 2, ifreq), rsp_alpha_ten(3, 3, ifreq), &
        (rsp_alpha_ten(1, 1, ifreq) + rsp_alpha_ten(2, 2, ifreq) + &
         rsp_alpha_ten(3, 3, ifreq)) / 3.0d0

      if (do_mag) then
        do ic = 1, 3
          d1_mo = 0.0d0
          if (ang_sym(ic) >= 1 .and. ang_sym(ic) <= nsym) then
            call solve_general_fock_rpa(norbt, nbast, nsym, nish, nash, nssh, &
                                        iorb, ibas, icmo, norb, nbas, muld2h, &
                                        cmo, d0_mo, f0_mo, ang_mo(1, 1, ic), &
                                        ang_sym(ic), .true., omega, d1_mo, wrk, lfree)
          end if
          if (lr_slot_ok()) then
            rsp_nlr = rsp_nlr + 1
            rsp_lr_pert(rsp_nlr)  = mg_pert(ic)
            rsp_lr_part(rsp_nlr)  = 'IMAG    '
            rsp_lr_omega(rsp_nlr) = omega
            rsp_lr_gamma(rsp_nlr) = damp_sa
            rsp_lr_dmo(:, :, rsp_nlr) = d1_mo
          end if
        end do
        lsamc_mag_lr = .true.
      end if
    end do

    rsp_lr_ready = .true.
    deallocate(cmo, dv, fock_pk, d0_mo, f0_mo, dip_mo, ang_mo, d1_mo)
  end subroutine samcrsp_compute_rhf_lr

  !---------------------------------------------------------------------------
  ! Main Multi-Spin SA-MCSCF Response & State-Interaction Driver
  !---------------------------------------------------------------------------
  subroutine samcrsp_drv(wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(inout) :: wrk(lfree)

    integer :: nsym, norbt, nbast, ncmot, nisht, nasht, nocct, nssht, nactel, mctype
    integer :: nwopt, nwoph, nnorbt, nnorbx, n2orbx, nnashx, n2ashx, nnbasx, n2basx
    integer :: maxmac, imccno, lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: potnuc, thrmc, alphac, so_fac_we, so_fac_tt, antsym
    logical :: found_samc, found_prp

    integer :: nfld, n_ind_atm, n_sd_ops
    real(8) :: efld(32), dipnuc(3), b_ext(3)
    character(len=8) :: lfld(32)
    integer :: ind_to_dep(128), sd_ind_atm(512), sd_c1(512), sd_c2(512)
    character(len=8) :: fc_labels(128), sd_labels(512)

    integer :: ist, jst, m_st, igrp, isym, i, j, p_i, q_j, ic, jc, n_it, n_zvec_bad
    logical :: have_soe
    integer :: nconf_g, ncdet_g, lcindx_g, ksymp, ifreq
    real(8) :: r_zvec, tr_rel, max_w_err, ddot, dnrm2, de_ij, f_len, f_vel
    real(8) :: vx, vy, vz, v_eff_x, v_eff_y, v_eff_z, fc_val, sd_norm, omega
    real(8) :: alpha_iso
    character(len=8) :: dip_lbl(3), vel_lbl(3), ang_lbl(3)
    character(len=8) :: so1_lbl(3), soe_lbl(3), el_pert(3), mg_pert(3)
    character(len=24) :: op_buf

    real(8), allocatable :: d_sa(:,:), f0_mo(:,:), u_lam(:,:), lam_o(:)
    real(8), allocatable :: kco(:), zc(:), zdet(:), rho_act(:,:), d_sum(:,:)
    real(8), allocatable :: dip_mo(:,:,:), vel_mo(:,:,:), ang_mo(:,:,:)
    real(8), allocatable :: so1_mo(:,:,:), soe_mo(:,:,:), fc_mo(:,:,:), sd_mo(:,:,:)
    real(8), allocatable :: tdm_tmp(:,:), sd_ten(:,:), d1_mo(:,:), zee_mo(:,:,:)
    integer :: dip_sym(3), ang_sym(3)

    ! Spin-orbit multiplet diagonalization arrays
    integer :: nmult, ibase(MAX_SASTAT), ms2_i, ms2_j, idx_i, idx_j, lwork_z, info_z
    real(8) :: s_val_i, ms_val, so_x(MAX_SASTAT, MAX_SASTAT)
    real(8) :: so_y(MAX_SASTAT, MAX_SASTAT), so_z(MAX_SASTAT, MAX_SASTAT)
    complex(8), allocatable :: h_si(:,:), zwork(:)
    real(8), allocatable :: rwork(:)

    call samc_get_orb_dims(nsym, norbt, nbast, ncmot, &
                           nisht, nasht, nocct, nssht, &
                           nactel, mctype, nwopt, nwoph, &
                           nnorbt, nnorbx, n2orbx, nnashx, n2ashx, &
                           nnbasx, n2basx, potnuc, thrmc, maxmac, &
                           imccno, lupri, luw4, lusifc, &
                           nish, nash, nocc, nssh, norb, nbas, &
                           iorb, ibas, icmo, iiorb, iash, &
                           isx, isw, ismo, jwop, muld2h, rep)

    call samcscf_read_sirifc(lusifc, found_samc)
    if (.not. found_samc .or. sa_nstates <= 0) then
      write(lupri, '(/A)') &
        '@  INFO: .SAMCRSP requested on non-SA reference; running general RPA LR.'
      call samcrsp_compute_rhf_lr(.true., wrk, lfree)
      return
    end if

    call samcrsp_free_arrays()
    if (saroot_target > sa_nstates) then
      write(lupri, '(/A,I6,A,I4,A)') ' .SAROOT ERROR: target state', saroot_target, &
        ' is outside the', sa_nstates, ' states of the SA-MCSCF ensemble.'
      call quit('.SAROOT: target state out of range')
    end if
    rsp_ci_lr_unconv       = 0
    sa_ci_resolvent_unconv = 0
    call samc_get_codata_alpha(alphac)
    so_fac_we = (alphac * alphac) / (2.0d0 * sqrt(2.0d0))
    so_fac_tt = (alphac * alphac) / 4.0d0

    call samc_get_efield_info(nfld, efld, lfld, dipnuc)
    b_ext = 0.0d0
    do i = 1, nfld
      if (lfld(i) == 'XANGMOM ') b_ext(1) = b_ext(1) + 2.0d0 * efld(i)
      if (lfld(i) == 'YANGMOM ') b_ext(2) = b_ext(2) + 2.0d0 * efld(i)
      if (lfld(i) == 'ZANGMOM ') b_ext(3) = b_ext(3) + 2.0d0 * efld(i)
    end do

    ! Ensure MO two-electron integrals are transformed for sa_cmo
    call samc_transform_ints(3, sa_cmo, wrk, lfree)
    call samc_ensure_prop_ints(.true., .true., .true., wrk, lfree)
    call samc_get_hfc_labels(128, n_ind_atm, ind_to_dep, fc_labels, &
                             512, n_sd_ops, sd_labels, sd_ind_atm, sd_c1, sd_c2)

    dip_lbl = (/ 'XDIPLEN ', 'YDIPLEN ', 'ZDIPLEN ' /)
    vel_lbl = (/ 'XDIPVEL ', 'YDIPVEL ', 'ZDIPVEL ' /)
    ang_lbl = (/ 'XANGMOM ', 'YANGMOM ', 'ZANGMOM ' /)
    so1_lbl = (/ 'X1SPNORB', 'Y1SPNORB', 'Z1SPNORB' /)
    soe_lbl = (/ 'X1SPNSCA', 'Y1SPNSCA', 'Z1SPNSCA' /)
    el_pert = (/ 'EX      ', 'EY      ', 'EZ      ' /)
    mg_pert = (/ 'BX      ', 'BY      ', 'BZ      ' /)

    allocate(dip_mo(norbt, norbt, 3), vel_mo(norbt, norbt, 3), &
             ang_mo(norbt, norbt, 3), so1_mo(norbt, norbt, 3), &
             soe_mo(norbt, norbt, 3), &
             fc_mo(norbt, norbt, max(1, n_ind_atm)), &
             sd_mo(norbt, norbt, max(1, n_sd_ops)))

    have_soe = .true.
    do ic = 1, 3
      call samc_get_prpmo(dip_lbl(ic), sa_cmo, dip_mo(1, 1, ic), dip_sym(ic), &
                          antsym, found_prp, wrk, lfree)
      if (.not. found_prp) call samc_missing_prpint(dip_lbl(ic))
      call samc_get_prpmo(vel_lbl(ic), sa_cmo, vel_mo(1, 1, ic), ksymp, &
                          antsym, found_prp, wrk, lfree)
      if (.not. found_prp) call samc_missing_prpint(vel_lbl(ic))
      call samc_get_prpmo(so1_lbl(ic), sa_cmo, so1_mo(1, 1, ic), ksymp, &
                          antsym, found_prp, wrk, lfree)
      if (.not. found_prp) call samc_missing_prpint(so1_lbl(ic))
      call samc_get_prpmo(soe_lbl(ic), sa_cmo, soe_mo(1, 1, ic), ksymp, &
                          antsym, found_prp, wrk, lfree)
      if (.not. found_prp) have_soe = .false.
    end do
    ! ANGMOM about the current gauge origin, recorded for the diamagnetic
    ! current density of **AIM (AOPROPER may hold ANGMOM about another origin)
    call samc_get_angmom_mo(sa_cmo, ang_mo, ang_sym, rsp_lr_gauge, wrk, lfree)
    if (.not. have_soe) then
      ! do not report the one-electron values under the SPNORB_EFF label
      write(lupri, '(/A)') &
        ' NOTE: X/Y/Z1SPNSCA not on AOPROPER; no SPNORB_EFF matrix elements are reported.'
    end if
    do i = 1, n_ind_atm
      call samc_get_prpmo(fc_labels(i), sa_cmo, fc_mo(1, 1, i), ksymp, &
                          antsym, found_prp, wrk, lfree)
    end do
    do i = 1, n_sd_ops
      call samc_get_prpmo(sd_labels(i), sa_cmo, sd_mo(1, 1, i), ksymp, &
                          antsym, found_prp, wrk, lfree)
    end do

    ! Build State-Averaged MO 1-RDM D_SA and effective Fock matrix F0_MO
    allocate(d_sa(norbt, norbt), f0_mo(norbt, norbt))
    d_sa  = 0.0d0
    f0_mo = 0.0d0
    do ist = 1, sa_nstates
      d_sa = d_sa + sa_state_w(ist) * sa_dmo_unrel(:, :, ist)
    end do
    do isym = 1, nsym
      do i = 1, norb(isym)
        do j = 1, i
          p_i = iiorb(isym) + (i * (i - 1)) / 2 + j
          if (sa_nasht > 0) then
            vx = sa_fc(p_i) + sa_fv(p_i)
          else
            vx = sa_fc(p_i)
          end if
          f0_mo(iorb(isym) + i, iorb(isym) + j) = vx
          f0_mo(iorb(isym) + j, iorb(isym) + i) = vx
        end do
      end do
    end do

    write(lupri, '(//A/A/A)') &
      ' ====================================================================', &
      '   RESPONSE Multi-Spin SA-MCSCF Z-Vector, State-Interaction & LR', &
      ' ===================================================================='
    ! The Z-vector equations assume a stationary (converged) wave function
    if (sa_grdnrm > thrmc) then
      write(lupri, '(/A,1P,D10.3,A,D10.3,A/A)') &
        '@  WARNING: the SA-MCSCF wave function is not converged (||g_orb^SA|| =', &
        sa_grdnrm, ' >', thrmc, ');', &
        '@           the Z-vector relaxed densities below are not reliable.'
    end if

    !-------------------------------------------------------------------------
    ! 1. Coupled-Perturbed SA-MCSCF Z-Vector Relaxed 1-RDMs for all states K
    !-------------------------------------------------------------------------
    allocate(rsp_dmo_rel(norbt, norbt, sa_nstates), &
             rsp_dmo_spin(norbt, norbt, sa_nstates), &
             rsp_has_spin(sa_nstates), &
             rsp_dip_unrel(3, sa_nstates), &
             rsp_dip_rel(3, sa_nstates))
    rsp_dmo_rel  = 0.0d0
    rsp_dmo_spin = 0.0d0
    rsp_has_spin = .false.

    allocate(u_lam(norbt, norbt), lam_o(max(1, sa_nwopt)), &
             kco(max(1, sa_max_nconf)), zc(max(1, sa_max_nconf)), &
             zdet(max(1, sa_max_ndet)), rho_act(max(1, sa_nasht), max(1, sa_nasht)), &
             d_sum(norbt, norbt))

    write(lupri, '(/A)') &
      '@  Coupled SA-MCSCF Z-Vector Relaxation & Permanent Dipole Moments (au):'
    write(lupri, '(A)') &
      '@  State  2S+1  ||g_orb^(K)||   ||Z_res||    mu_z(unrel)      mu_z(Z-vec)      Tr(D_rel)'

    d_sum = 0.0d0
    n_zvec_bad = 0
    do ist = 1, sa_nstates
      rsp_dmo_rel(:, :, ist) = sa_dmo_unrel(:, :, ist)

      if (sa_nwopt > 0) then
        lam_o = 0.0d0
        call solve_sa_zvec_orb(sa_cmo, -sa_gorb_state(1:sa_nwopt, ist), &
                               lam_o, r_zvec, n_it, wrk, lfree)
        if (r_zvec > 1.0d-6 * max(1.0d0, dnrm2(sa_nwopt, sa_gorb_state(1, ist), 1))) then
          n_zvec_bad = n_zvec_bad + 1
        end if

        ! Orbital multiplier contribution: D_SA * U(lam_o) - U(lam_o) * D_SA
        call samc_activate_group(isasym(1), isaspin(1), .false., &
                                 nconf_g, ncdet_g, lcindx_g, &
                                 sa_grp_indxci(1, 1), wrk, lfree)
        call samc_upkwop(sa_nwopt, lam_o, u_lam)
        rsp_dmo_rel(:, :, ist) = rsp_dmo_rel(:, :, ist) + &
                                 matmul(d_sa, u_lam) - matmul(u_lam, d_sa)

        ! CI multiplier contribution across all weighted SA states m_st
        do m_st = 1, sa_nstates
          if (sa_state_w(m_st) <= 1.0d-14) cycle
          igrp = sa_state_grp(m_st)
          nconf_g = sa_grp_nconf(igrp)
          ncdet_g = sa_grp_ndet(igrp)
          if (nconf_g <= 1) cycle

          call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                                   nconf_g, ncdet_g, lcindx_g, &
                                   sa_grp_indxci(1, igrp), wrk, lfree)
          kco = 0.0d0
          call samc_kco_vec(lam_o, kco, nconf_g, sa_cmo, sa_csf_vec(1, m_st), &
                            sa_state_eact(m_st), sa_gorb_state(1, m_st), &
                            sa_dv_state(1, m_st), sa_pv_state(1, 1, m_st), &
                            sa_fc, sa_fv, sa_fcac, sa_h2ac, &
                            sa_grp_indxci(1, igrp), wrk, lfree)
          zc = 0.0d0
          call samcscf_solve_ci_resolvent(igrp, sa_state_eact(m_st), &
                                          sa_csf_vec(1, m_st), sa_fcac, sa_h2ac, &
                                          kco, zc, -0.5d0 * sa_state_w(m_st), &
                                          wrk, lfree)
          if (dnrm2(nconf_g, zc, 1) > 1.0d-14) then
            zdet = 0.0d0
            call samc_csf_to_det(isasym(igrp), isaspin(igrp), nconf_g, ncdet_g, &
                                 zc, zdet, sa_grp_indxci(1, igrp), wrk, lfree)
            vx = ddot(ncdet_g, sa_det_vec(1, m_st), 1, zdet, 1)
            zdet(1:ncdet_g) = zdet(1:ncdet_g) - vx * sa_det_vec(1:ncdet_g, m_st)
            rho_act = 0.0d0
            call samc_det_tdm(isasym(igrp), isasym(igrp), ncdet_g, ncdet_g, &
                              zdet, sa_det_vec(1, m_st), 0, 0, rho_act, wrk, lfree)
            do isym = 1, nsym
              do j = 1, nash(isym)
                q_j = iorb(isym) + nish(isym) + j
                do i = 1, nash(isym)
                  p_i = iorb(isym) + nish(isym) + i
                  rsp_dmo_rel(p_i, q_j, ist) = rsp_dmo_rel(p_i, q_j, ist) + &
                    rho_act(iash(isym) + i, iash(isym) + j) + &
                    rho_act(iash(isym) + j, iash(isym) + i)
                end do
              end do
            end do
          end if
        end do
      else
        r_zvec = 0.0d0
      end if

      ! Symmetrize numerically and check trace
      rsp_dmo_rel(:, :, ist) = 0.5d0 * (rsp_dmo_rel(:, :, ist) + &
                                        transpose(rsp_dmo_rel(:, :, ist)))
      tr_rel = 0.0d0
      do i = 1, norbt
        tr_rel = tr_rel + rsp_dmo_rel(i, i, ist)
      end do
      d_sum = d_sum + sa_state_w(ist) * rsp_dmo_rel(:, :, ist)

      do ic = 1, 3
        rsp_dip_unrel(ic, ist) = dipnuc(ic) - &
          ddot(norbt * norbt, sa_dmo_unrel(1, 1, ist), 1, dip_mo(1, 1, ic), 1)
        rsp_dip_rel(ic, ist)   = dipnuc(ic) - &
          ddot(norbt * norbt, rsp_dmo_rel(1, 1, ist), 1, dip_mo(1, 1, ic), 1)
      end do

      if (sa_nwopt > 0) then
        vx = dnrm2(sa_nwopt, sa_gorb_state(1, ist), 1)
      else
        vx = 0.0d0
      end if
      write(lupri, '(A,I5,I6,2(1P,D14.4),0P,2F17.10,F14.8)') &
        '@', ist, sa_state_spin(ist), vx, r_zvec, &
        rsp_dip_unrel(3, ist), rsp_dip_rel(3, ist), tr_rel

      ! Compute high-M_S spin density for non-singlet states (2S+1 > 1)
      if (sa_state_spin(ist) > 1 .and. sa_nasht > 0) then
        rho_act = 0.0d0
        call samc_spin_tdm_highms(sa_state_sym(ist), sa_state_sym(ist), &
                                  sa_state_spin(ist), sa_state_nconf(ist), &
                                  sa_state_nconf(ist), sa_csf_vec(1, ist), &
                                  sa_csf_vec(1, ist), rho_act, wrk, lfree)
        do isym = 1, nsym
          do j = 1, nash(isym)
            q_j = iorb(isym) + nish(isym) + j
            do i = 1, nash(isym)
              p_i = iorb(isym) + nish(isym) + i
              rsp_dmo_spin(p_i, q_j, ist) = &
                rho_act(iash(isym) + i, iash(isym) + j)
            end do
          end do
        end do
        rsp_has_spin(ist) = .true.
      end if
    end do

    if (n_zvec_bad > 0) then
      write(lupri, '(A,I4,A/A)') '@  WARNING: for', n_zvec_bad, &
        ' state(s) the Z-vector CG ended with ||Z_res|| above 1.0D-06 relative to ||g_orb^(K)||;', &
        '@           the relaxed densities of these states are not converged (see the table above).'
    end if
    if (sa_ci_resolvent_unconv > 0) then
      write(lupri, '(A,I8,A/A)') '@  WARNING:', sa_ci_resolvent_unconv, &
        ' iterative CI resolvent solves ended with a relative residual above 1.0D-06;', &
        '@           the CI multipliers of the Z-vector are not fully converged.'
    end if
    max_w_err = maxval(abs(d_sum - d_sa))
    write(lupri, '(A,1P,D14.5)') &
      '@  Z-Vector ensemble consistency max|sum_K w_K D_rel^(K) - D_SA| =', max_w_err
    if (saroot_target >= 1 .and. saroot_target <= sa_nstates) then
      write(lupri, '(A,I3,A,3F16.10)') &
        '@  Target .SAROOT =', saroot_target, ' Z-vec relaxed dipole (x,y,z) =', &
        rsp_dip_rel(1, saroot_target), rsp_dip_rel(2, saroot_target), &
        rsp_dip_rel(3, saroot_target)
    end if

    deallocate(u_lam, lam_o, kco, zc, zdet, d_sum)

    !-------------------------------------------------------------------------
    ! 2. State-Interaction 1-RDMs, WE-1-RDMs & Property Matrix Elements
    !-------------------------------------------------------------------------
    allocate(rsp_tdm_bra(sa_nstates * sa_nstates), &
             rsp_tdm_ket(sa_nstates * sa_nstates), &
             rsp_tdm_mult(sa_nstates * sa_nstates), &
             rsp_tdm_dmo(norbt, norbt, max(1, sa_nstates * sa_nstates)), &
             rsp_wetdm_bra(sa_nstates * sa_nstates), &
             rsp_wetdm_ket(sa_nstates * sa_nstates), &
             rsp_wetdm_bmult(sa_nstates * sa_nstates), &
             rsp_wetdm_kmult(sa_nstates * sa_nstates), &
             rsp_wetdm_dmo(norbt, norbt, max(1, sa_nstates * sa_nstates)), &
             rsp_sime_bra(MAX_SIME), rsp_sime_ket(MAX_SIME), &
             rsp_sime_op(MAX_SIME), rsp_sime_val(4, MAX_SIME), &
             tdm_tmp(norbt, norbt), sd_ten(3, 3))

    so_x = 0.0d0; so_y = 0.0d0; so_z = 0.0d0

    ! Diagonal state expectation values (DIPLEN Z-vec relaxed, SPIN_S, HFC)
    do ist = 1, sa_nstates
      call push_sime(ist, ist, 'DIPLEN', rsp_dip_rel(1, ist), &
                     rsp_dip_rel(2, ist), rsp_dip_rel(3, ist))
      s_val_i = 0.5d0 * dble(sa_state_spin(ist) - 1)
      call push_sime(ist, ist, 'SPIN_S', 0.0d0, 0.0d0, s_val_i)
      if (rsp_has_spin(ist)) then
        do i = 1, n_ind_atm
          fc_val = ddot(norbt * norbt, rsp_dmo_spin(1, 1, ist), 1, &
                        fc_mo(1, 1, i), 1)
          write(op_buf, '(A,I0)') 'FERMICON_', ind_to_dep(i)
          call push_sime(ist, ist, op_buf, 0.0d0, 0.0d0, fc_val, abs(fc_val))
        end do
        do i = 1, n_ind_atm
          sd_ten = 0.0d0
          do j = 1, n_sd_ops
            if (sd_ind_atm(j) == i) then
              sd_ten(sd_c1(j), sd_c2(j)) = &
                ddot(norbt * norbt, rsp_dmo_spin(1, 1, ist), 1, sd_mo(1, 1, j), 1)
            end if
          end do
          sd_norm = sqrt(sum(sd_ten * sd_ten))
          write(op_buf, '(A,I0)') 'SPINDIPO_', ind_to_dep(i)
          call push_sime(ist, ist, op_buf, sd_ten(1, 1), sd_ten(2, 2), &
                         sd_ten(3, 3), sd_norm)
        end do
      end if
    end do

    write(lupri, '(/A)') &
      '@  Same-Spin State-Interaction Transition Moments (au) & Oscillator Strengths:'
    write(lupri, '(A)') &
      '@   Bra  Ket  2S+1     dE (au)        |mu_IJ|        f_len          f_vel'

    do ist = 1, sa_nstates
      do jst = ist + 1, sa_nstates
        if (sa_state_spin(ist) == sa_state_spin(jst)) then
          ! Spin-conserving transition 1-RDM <I | E_{pq} | J>
          rho_act = 0.0d0
          if (sa_nasht > 0) then
            call samc_det_tdm(sa_state_sym(ist), sa_state_sym(jst), &
                              sa_state_ndet(ist), sa_state_ndet(jst), &
                              sa_det_vec(1, ist), sa_det_vec(1, jst), &
                              0, 0, rho_act, wrk, lfree)
          end if
          tdm_tmp = 0.0d0
          do isym = 1, nsym
            ic = muld2h(sa_state_sym(ist), sa_state_sym(jst))
            jc = muld2h(isym, ic)
            if (nash(isym) > 0 .and. nash(jc) > 0) then
              do i = 1, nash(isym)
                do j = 1, nash(jc)
                  tdm_tmp(iorb(isym)+nish(isym)+i, iorb(jc)+nish(jc)+j) = &
                    rho_act(iash(isym) + i, iash(jc) + j)
                end do
              end do
            end if
          end do

          rsp_ntdm = rsp_ntdm + 1
          rsp_tdm_bra(rsp_ntdm)  = ist
          rsp_tdm_ket(rsp_ntdm)  = jst
          rsp_tdm_mult(rsp_ntdm) = sa_state_spin(ist)
          rsp_tdm_dmo(:, :, rsp_ntdm) = tdm_tmp

          ! Transition dipole -<I | r | J>
          vx = -ddot(norbt * norbt, tdm_tmp, 1, dip_mo(1, 1, 1), 1)
          vy = -ddot(norbt * norbt, tdm_tmp, 1, dip_mo(1, 1, 2), 1)
          vz = -ddot(norbt * norbt, tdm_tmp, 1, dip_mo(1, 1, 3), 1)
          call push_sime(ist, jst, 'DIPLEN', vx, vy, vz)
          de_ij = sa_state_etot(jst) - sa_state_etot(ist)
          f_len = (2.0d0 / 3.0d0) * de_ij * (vx*vx + vy*vy + vz*vz)

          ! Transition velocity <I | nabla | J>
          v_eff_x = ddot(norbt * norbt, tdm_tmp, 1, vel_mo(1, 1, 1), 1)
          v_eff_y = ddot(norbt * norbt, tdm_tmp, 1, vel_mo(1, 1, 2), 1)
          v_eff_z = ddot(norbt * norbt, tdm_tmp, 1, vel_mo(1, 1, 3), 1)
          call push_sime(ist, jst, 'DIPVEL', v_eff_x, v_eff_y, v_eff_z)
          if (abs(de_ij) > 1.0d-8) then
            f_vel = (2.0d0 / (3.0d0 * de_ij)) * &
                    (v_eff_x*v_eff_x + v_eff_y*v_eff_y + v_eff_z*v_eff_z)
          else
            f_vel = 0.0d0
          end if

          write(lupri, '(A,2I5,I6,F14.8,3F15.8)') &
            '@', ist, jst, sa_state_spin(ist), de_ij, &
            sqrt(vx*vx + vy*vy + vz*vz), f_len, f_vel

          ! Transition angular momentum <I | r x nabla | J>
          vx = ddot(norbt * norbt, tdm_tmp, 1, ang_mo(1, 1, 1), 1)
          vy = ddot(norbt * norbt, tdm_tmp, 1, ang_mo(1, 1, 2), 1)
          vz = ddot(norbt * norbt, tdm_tmp, 1, ang_mo(1, 1, 3), 1)
          call push_sime(ist, jst, 'ANGMOM', vx, vy, vz)

          ! Triplet-triplet (or 2S >= 2) spin-orbit coupling via high-M_S TDM
          if (sa_state_spin(ist) >= 2 .and. sa_nasht > 0) then
            rho_act = 0.0d0
            call samc_spin_tdm_highms(sa_state_sym(ist), sa_state_sym(jst), &
                                      sa_state_spin(ist), sa_state_nconf(ist), &
                                      sa_state_nconf(jst), sa_csf_vec(1, ist), &
                                      sa_csf_vec(1, jst), rho_act, wrk, lfree)
            tdm_tmp = 0.0d0
            do isym = 1, nsym
              ic = muld2h(sa_state_sym(ist), sa_state_sym(jst))
              jc = muld2h(isym, ic)
              if (nash(isym) > 0 .and. nash(jc) > 0) then
                do i = 1, nash(isym)
                  do j = 1, nash(jc)
                    tdm_tmp(iorb(isym)+nish(isym)+i, iorb(jc)+nish(jc)+j) = &
                      rho_act(iash(isym) + i, iash(jc) + j)
                  end do
                end do
              end if
            end do
            vx = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 1), 1)
            vy = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 2), 1)
            vz = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 3), 1)
            call push_sime(ist, jst, 'SPNORB_1E', vx, vy, vz)
            if (have_soe) then
              v_eff_x = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 1), 1)
              v_eff_y = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 2), 1)
              v_eff_z = so_fac_tt * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 3), 1)
              call push_sime(ist, jst, 'SPNORB_EFF', v_eff_x, v_eff_y, v_eff_z)
            end if
            so_x(ist, jst) = vx; so_y(ist, jst) = vy; so_z(ist, jst) = vz
            so_x(jst, ist) = -vx; so_y(jst, ist) = -vy; so_z(jst, ist) = -vz
          end if

        else if (abs(sa_state_spin(ist) - sa_state_spin(jst)) == 2) then
          ! Spin-changing |Delta S| = 1 Wigner-Eckart WE-1-RDM (M_S = 0):
          ! gamma_{pq}^{IJ,(1,0)} = <I, M_S=0 | (E^a_{pq} - E^b_{pq})/sqrt(2) | J, M_S=0>
          rho_act = 0.0d0
          if (sa_nasht > 0) then
            call samc_det_tdm(sa_state_sym(ist), sa_state_sym(jst), &
                              sa_state_ndet(ist), sa_state_ndet(jst), &
                              sa_det_vec(1, ist), sa_det_vec(1, jst), &
                              1, 0, rho_act, wrk, lfree)
            rho_act = rho_act / sqrt(2.0d0)
          end if
          tdm_tmp = 0.0d0
          do isym = 1, nsym
            ic = muld2h(sa_state_sym(ist), sa_state_sym(jst))
            jc = muld2h(isym, ic)
            if (nash(isym) > 0 .and. nash(jc) > 0) then
              do i = 1, nash(isym)
                do j = 1, nash(jc)
                  tdm_tmp(iorb(isym)+nish(isym)+i, iorb(jc)+nish(jc)+j) = &
                    rho_act(iash(isym) + i, iash(jc) + j)
                end do
              end do
            end if
          end do

          rsp_nwetdm = rsp_nwetdm + 1
          rsp_wetdm_bra(rsp_nwetdm)   = ist
          rsp_wetdm_ket(rsp_nwetdm)   = jst
          rsp_wetdm_bmult(rsp_nwetdm) = sa_state_spin(ist)
          rsp_wetdm_kmult(rsp_nwetdm) = sa_state_spin(jst)
          rsp_wetdm_dmo(:, :, rsp_nwetdm) = tdm_tmp

          vx = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 1), 1)
          vy = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 2), 1)
          vz = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, so1_mo(1, 1, 3), 1)
          call push_sime(ist, jst, 'SPNORB_1E', vx, vy, vz)

          if (have_soe) then
            v_eff_x = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 1), 1)
            v_eff_y = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 2), 1)
            v_eff_z = so_fac_we * ddot(norbt * norbt, tdm_tmp, 1, soe_mo(1, 1, 3), 1)
            call push_sime(ist, jst, 'SPNORB_EFF', v_eff_x, v_eff_y, v_eff_z)
          end if

          so_x(ist, jst) = vx; so_y(ist, jst) = vy; so_z(ist, jst) = vz
          so_x(jst, ist) = vx; so_y(jst, ist) = vy; so_z(jst, ist) = vz

          ! Wigner-Eckart SPIN_S orthogonality check & hyperfine couplings
          fc_val = 0.0d0
          do i = 1, norbt
            fc_val = fc_val + tdm_tmp(i, i) / sqrt(2.0d0)
          end do
          call push_sime(ist, jst, 'SPIN_S', 0.0d0, 0.0d0, fc_val, abs(fc_val))

          do i = 1, n_ind_atm
            fc_val = ddot(norbt * norbt, tdm_tmp, 1, fc_mo(1, 1, i), 1) / sqrt(2.0d0)
            write(op_buf, '(A,I0)') 'FERMICON_', ind_to_dep(i)
            call push_sime(ist, jst, op_buf, 0.0d0, 0.0d0, fc_val, abs(fc_val))
          end do
          do i = 1, n_ind_atm
            sd_ten = 0.0d0
            do j = 1, n_sd_ops
              if (sd_ind_atm(j) == i) then
                sd_ten(sd_c1(j), sd_c2(j)) = &
                  ddot(norbt * norbt, tdm_tmp, 1, sd_mo(1, 1, j), 1) / sqrt(2.0d0)
              end if
            end do
            sd_norm = sqrt(sum(sd_ten * sd_ten))
            write(op_buf, '(A,I0)') 'SPINDIPO_', ind_to_dep(i)
            call push_sime(ist, jst, op_buf, sd_ten(1, 1), sd_ten(2, 2), &
                           sd_ten(3, 3), sd_norm)
          end do
        end if
      end do
    end do

    ! Print Spin-Orbit Coupling Table
    if (rsp_nwetdm > 0) then
      write(lupri, '(/A)') &
        '@  Wigner-Eckart Spin-Orbit Coupling Matrix Elements <I | H_SO(1e) | J>:'
      write(lupri, '(A)') &
        '@   Bra(2S+1)  Ket(2S+1)    V_x (au)        V_y (au)        V_z (au)       SOCC (cm^-1)'
      do i = 1, rsp_nsime
        if (trim(rsp_sime_op(i)) == 'SPNORB_1E') then
          ist = rsp_sime_bra(i)
          jst = rsp_sime_ket(i)
          write(lupri, '(A,I6,A,I1,A,I6,A,I1,A,3(1P,D16.7),0P,F15.4)') &
            '@', ist, '(', sa_state_spin(ist), ')', &
            jst, '(', sa_state_spin(jst), ')', &
            rsp_sime_val(1, i), rsp_sime_val(2, i), rsp_sime_val(3, i), &
            rsp_sime_val(4, i) * 219474.6313705d0
        end if
      end do
    end if

    !-------------------------------------------------------------------------
    ! 3. Build & Diagonalize (sum_k (2S_k + 1)) Spin-Orbit + Zeeman Hamiltonian
    !-------------------------------------------------------------------------
    nmult = 0
    do ist = 1, sa_nstates
      ibase(ist) = nmult
      nmult = nmult + sa_state_spin(ist)
    end do
    rsp_nmult_so = nmult
    allocate(h_si(nmult, nmult), rsp_evals_so(nmult), &
             zwork(max(1, 4 * nmult)), rwork(max(1, 3 * nmult)))
    h_si = dcmplx(0.0d0, 0.0d0)

    do ist = 1, sa_nstates
      do ms2_i = sa_state_spin(ist) - 1, -(sa_state_spin(ist) - 1), -2
        idx_i = ibase(ist) + (sa_state_spin(ist) - 1 - ms2_i) / 2 + 1
        ms_val = 0.5d0 * dble(ms2_i)
        ! Note Stark interaction is already variational inside sa_state_etot(ist);
        ! add spin Zeeman g_e/2 B_z M_S = B_z M_S if external magnetic field present
        h_si(idx_i, idx_i) = dcmplx(sa_state_etot(ist) + b_ext(3) * ms_val, 0.0d0)
      end do
    end do

    do ist = 1, sa_nstates
      do jst = ist + 1, sa_nstates
        if (sa_state_spin(ist) == 1 .and. sa_state_spin(jst) == 3) then
          idx_i = ibase(ist) + 1
          ! Ket triplet sublevels: idx_j = ibase(jst) + 1 (+1), +2 (0), +3 (-1)
          h_si(idx_i, ibase(jst) + 1) = dcmplx(so_y(ist, jst), -so_x(ist, jst)) / sqrt(2.0d0)
          h_si(idx_i, ibase(jst) + 2) = dcmplx(0.0d0, -so_z(ist, jst))
          h_si(idx_i, ibase(jst) + 3) = dcmplx(so_y(ist, jst), +so_x(ist, jst)) / sqrt(2.0d0)
          h_si(ibase(jst) + 1, idx_i) = conjg(h_si(idx_i, ibase(jst) + 1))
          h_si(ibase(jst) + 2, idx_i) = conjg(h_si(idx_i, ibase(jst) + 2))
          h_si(ibase(jst) + 3, idx_i) = conjg(h_si(idx_i, ibase(jst) + 3))
        else if (sa_state_spin(ist) == 3 .and. sa_state_spin(jst) == 1) then
          idx_j = ibase(jst) + 1
          h_si(idx_j, ibase(ist) + 1) = dcmplx(so_y(ist, jst), -so_x(ist, jst)) / sqrt(2.0d0)
          h_si(idx_j, ibase(ist) + 2) = dcmplx(0.0d0, -so_z(ist, jst))
          h_si(idx_j, ibase(ist) + 3) = dcmplx(so_y(ist, jst), +so_x(ist, jst)) / sqrt(2.0d0)
          h_si(ibase(ist) + 1, idx_j) = conjg(h_si(idx_j, ibase(ist) + 1))
          h_si(ibase(ist) + 2, idx_j) = conjg(h_si(idx_j, ibase(ist) + 2))
          h_si(ibase(ist) + 3, idx_j) = conjg(h_si(idx_j, ibase(ist) + 3))
        else if (sa_state_spin(ist) == 3 .and. sa_state_spin(jst) == 3) then
          ! Triplet-triplet spin-1 matrix block: -i (vx S_x + vy S_y + vz S_z)
          vx = so_x(ist, jst); vy = so_y(ist, jst); vz = so_z(ist, jst)
          h_si(ibase(ist)+1, ibase(jst)+1) = dcmplx(0.0d0, -vz)
          h_si(ibase(ist)+3, ibase(jst)+3) = dcmplx(0.0d0, +vz)
          h_si(ibase(ist)+1, ibase(jst)+2) = dcmplx(-vy, -vx) / sqrt(2.0d0)
          h_si(ibase(ist)+2, ibase(jst)+1) = dcmplx(+vy, -vx) / sqrt(2.0d0)
          h_si(ibase(ist)+2, ibase(jst)+3) = dcmplx(-vy, -vx) / sqrt(2.0d0)
          h_si(ibase(ist)+3, ibase(jst)+2) = dcmplx(+vy, -vx) / sqrt(2.0d0)
          do i = 1, 3
            do j = 1, 3
              h_si(ibase(jst)+j, ibase(ist)+i) = conjg(h_si(ibase(ist)+i, ibase(jst)+j))
            end do
          end do
        end if
      end do
    end do

    ! Only singlet-triplet and triplet-triplet spin-orbit couplings enter this
    ! matrix; say so if the ensemble has other multiplicities
    if (any(sa_state_spin(1:sa_nstates) /= 1 .and. sa_state_spin(1:sa_nstates) /= 3)) then
      write(lupri, '(/A/A)') &
        '@  NOTE: the spin-orbit + Zeeman matrix below includes only singlet-triplet and', &
        '@        triplet-triplet couplings; states with other 2S+1 enter uncoupled.'
    end if
    lwork_z = 4 * nmult
    call zheev('V', 'U', nmult, h_si, nmult, rsp_evals_so, zwork, lwork_z, rwork, info_z)
    if (info_z /= 0) then
      write(lupri, '(/A,I6)') ' SA-MCSCF spin-orbit levels: ZHEEV failed, info =', info_z
      call quit('samcrsp_drv: ZHEEV of the spin-orbit + Zeeman matrix failed')
    end if
    if (info_z == 0) then
      write(lupri, '(/A,I4,A)') &
        '@  Spin-Orbit State-Interaction Multiplet Levels (dim =', nmult, '):'
      write(lupri, '(A)') &
        '@   Level       Energy (Hartree)          dE (eV)          dE (cm^-1)'
      do i = 1, nmult
        write(lupri, '(A,I6,F24.12,F16.6,F18.4)') &
          '@', i, rsp_evals_so(i), &
          (rsp_evals_so(i) - rsp_evals_so(1)) * 27.211386245988d0, &
          (rsp_evals_so(i) - rsp_evals_so(1)) * 219474.6313705d0
      end do
    end if
    deallocate(h_si, zwork, rwork)

    !-------------------------------------------------------------------------
    ! 4. Generalized SA Frequency-Dependent Linear Response
    !-------------------------------------------------------------------------
    call samc_select_lr_freqs()

    allocate(rsp_lr_pert(MAX_LRBLK), rsp_lr_part(MAX_LRBLK), &
             rsp_lr_omega(MAX_LRBLK), rsp_lr_gamma(MAX_LRBLK), &
             rsp_lr_dmo(norbt, norbt, MAX_LRBLK), d1_mo(norbt, norbt))
    rsp_nlr = 0
    rsp_alpha_ten = 0.0d0

    write(lupri, '(/A)') &
      '@  Generalized State-Averaged Dynamic Polarizability alpha_SA(omega) (au):'
    write(lupri, '(A)') &
      '@    omega (au)      alpha_xx        alpha_yy        alpha_zz       alpha_iso'

    do ifreq = 1, rsp_nfreq_used
      omega = rsp_freq_used(ifreq)
      do ic = 1, 3
        d1_mo = 0.0d0
        if (dip_sym(ic) >= 1 .and. dip_sym(ic) <= nsym) then
          call solve_general_fock_rpa(norbt, nbast, nsym, nish, nash, nssh, &
                                      iorb, ibas, icmo, norb, nbas, muld2h, &
                                      sa_cmo, d_sa, f0_mo, dip_mo(1, 1, ic), &
                                      dip_sym(ic), .false., omega, d1_mo, wrk, lfree)
          call add_samc_ci_lr_response(norbt, nsym, nish, nash, iorb, iash, &
                                       muld2h, dip_mo(1, 1, ic), dip_sym(ic), &
                                       .false., omega, d1_mo, wrk, lfree)
        end if
        do jc = 1, 3
          rsp_alpha_ten(jc, ic, ifreq) = &
            -ddot(norbt * norbt, dip_mo(1, 1, jc), 1, d1_mo, 1)
        end do
        if (lr_slot_ok()) then
          rsp_nlr = rsp_nlr + 1
          rsp_lr_pert(rsp_nlr)  = el_pert(ic)
          rsp_lr_part(rsp_nlr)  = 'REAL    '
          rsp_lr_omega(rsp_nlr) = omega
          rsp_lr_gamma(rsp_nlr) = damp_sa
          rsp_lr_dmo(:, :, rsp_nlr) = d1_mo
        end if
      end do

      alpha_iso = (rsp_alpha_ten(1, 1, ifreq) + rsp_alpha_ten(2, 2, ifreq) + &
                   rsp_alpha_ten(3, 3, ifreq)) / 3.0d0
      write(lupri, '(A,F13.6,4F16.8)') &
        '@', omega, rsp_alpha_ten(1, 1, ifreq), rsp_alpha_ten(2, 2, ifreq), &
        rsp_alpha_ten(3, 3, ifreq), alpha_iso

      ! Also store static magnetic LR 1-RDMs (BX, BY, BZ -> IMAG) at omega = 0,
      ! the response to the orbital Zeeman operator (see samc_zeeman_pert)
      if (abs(omega) < 1.0d-12) then
        if (.not. allocated(zee_mo)) then
          allocate(zee_mo(norbt, norbt, 3))
          zee_mo = samc_zeeman_pert(ang_mo)
        end if
        do ic = 1, 3
          d1_mo = 0.0d0
          if (ang_sym(ic) >= 1 .and. ang_sym(ic) <= nsym) then
            call solve_general_fock_rpa(norbt, nbast, nsym, nish, nash, nssh, &
                                        iorb, ibas, icmo, norb, nbas, muld2h, &
                                        sa_cmo, d_sa, f0_mo, zee_mo(1, 1, ic), &
                                        ang_sym(ic), .true., 0.0d0, d1_mo, wrk, lfree)
            call add_samc_ci_lr_response(norbt, nsym, nish, nash, iorb, iash, &
                                         muld2h, zee_mo(1, 1, ic), ang_sym(ic), &
                                         .true., 0.0d0, d1_mo, wrk, lfree)
          end if
          if (lr_slot_ok()) then
            rsp_nlr = rsp_nlr + 1
            rsp_lr_pert(rsp_nlr)  = mg_pert(ic)
            rsp_lr_part(rsp_nlr)  = 'IMAG    '
            rsp_lr_omega(rsp_nlr) = 0.0d0
            rsp_lr_gamma(rsp_nlr) = damp_sa
            rsp_lr_dmo(:, :, rsp_nlr) = d1_mo
          end if
        end do
        lsamc_mag_lr = .true.
      end if
    end do

    if (rsp_ci_lr_unconv > 0) then
      write(lupri, '(A,I8,A/A)') '@  WARNING:', rsp_ci_lr_unconv, &
        ' iterative CI response solves ended with a relative residual above 1.0D-06;', &
        '@           the CI part of the polarizabilities and response 1-RDMs is not converged.'
    end if

    ! Restore group 1 CI state cleanly before returning to standard RESPONSE
    call samc_activate_group(isasym(1), isaspin(1), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, 1), wrk, lfree)

    rsp_samc_ready = .true.
    rsp_lr_ready   = .true.

    if (allocated(zee_mo)) deallocate(zee_mo)
    deallocate(dip_mo, vel_mo, ang_mo, so1_mo, soe_mo, fc_mo, sd_mo, &
               d_sa, f0_mo, rho_act, tdm_tmp, sd_ten, d1_mo)
  end subroutine samcrsp_drv

end module rsp_samcscf
