!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  Multi-Symmetry & Multi-Spin State-Averaged CASSCF/RASSCF module (SIRIUS).
!  Supports both .MCAVER (single group) and .SAMCSCF (arbitrary symmetry/spin
!  groups in a single common orthonormal MO basis), saving full ensemble data
!  in memory and on LUSIFC ("SAMCSCF " record).
!
module sir_samcscf
  implicit none
  private

  integer, parameter, public :: MAX_SAGRP  = 16
  integer, parameter, public :: MAX_SAROOT = 64
  integer, parameter, public :: MAX_SASTAT = 128

  ! Input / activation flags
  logical, public :: lsamcscf        = .false.
  logical, public :: lmcaver_pending = .false.
  logical, public :: samc_active     = .false.

  ! Group definitions
  integer, public :: nsagrp = 0
  integer, public :: isasym(MAX_SAGRP)  = 0
  integer, public :: isaspin(MAX_SAGRP) = 0
  integer, public :: nsaroot(MAX_SAGRP) = 0
  integer, public :: sa_iroots(MAX_SAROOT, MAX_SAGRP) = 0
  real(8), public :: sa_weight(MAX_SAROOT, MAX_SAGRP) = 0.0d0

  ! Pending .MCAVER staging (resolved once LSYM and ISPIN are finalized)
  integer :: mcaver_n = 0
  integer :: mcaver_iroots(MAX_SAROOT) = 0
  real(8) :: mcaver_weights(MAX_SAROOT) = 0.0d0

  ! Converged ensemble metadata & orbital dimensions
  integer, public :: sa_nsym   = 0
  integer, public :: sa_norbt  = 0
  integer, public :: sa_nbast  = 0
  integer, public :: sa_ncmot  = 0
  integer, public :: sa_nisht  = 0
  integer, public :: sa_nasht  = 0
  integer, public :: sa_nocct  = 0
  integer, public :: sa_nactel = 0
  integer, public :: sa_mctype = 0
  integer, public :: sa_nwopt  = 0
  integer, public :: sa_nwoph  = 0
  integer, public :: sa_nnorbt = 0
  integer, public :: sa_nnashx = 0

  integer, public :: sa_nstates = 0
  integer, public :: sa_state_grp(MAX_SASTAT)   = 0
  integer, public :: sa_state_root(MAX_SASTAT)  = 0
  integer, public :: sa_state_sym(MAX_SASTAT)   = 0
  integer, public :: sa_state_spin(MAX_SASTAT)  = 0
  integer, public :: sa_state_nconf(MAX_SASTAT) = 0
  integer, public :: sa_state_ndet(MAX_SASTAT)  = 0
  real(8), public :: sa_state_w(MAX_SASTAT)     = 0.0d0
  real(8), public :: sa_state_etot(MAX_SASTAT)  = 0.0d0
  real(8), public :: sa_state_eact(MAX_SASTAT)  = 0.0d0

  integer, public :: sa_grp_nconf(MAX_SAGRP)  = 0
  integer, public :: sa_grp_ndet(MAX_SAGRP)   = 0
  integer, public :: sa_grp_lcindx(MAX_SAGRP) = 0
  integer, public :: sa_max_nconf  = 0
  integer, public :: sa_max_ndet   = 0
  integer, public :: sa_max_lcindx = 0

  real(8), public :: sa_potnuc = 0.0d0
  real(8), public :: sa_emy    = 0.0d0
  real(8), public :: sa_e_avg  = 0.0d0
  real(8), public :: sa_grdnrm = 0.0d0

  ! Iterative CI resolvent solves that ended above the residual tolerance
  integer, public :: sa_ci_resolvent_unconv = 0

  ! Converged wave function & density arrays
  real(8), allocatable, public :: sa_cmo(:)
  real(8), allocatable, public :: sa_natocc(:)
  real(8), allocatable, public :: sa_dv_avg(:)
  real(8), allocatable, public :: sa_pv_avg(:,:)
  real(8), allocatable, public :: sa_fc(:)
  real(8), allocatable, public :: sa_fv(:)
  real(8), allocatable, public :: sa_fq(:,:)
  real(8), allocatable, public :: sa_fcac(:)
  real(8), allocatable, public :: sa_h2ac(:,:)
  real(8), allocatable, public :: sa_ordiag(:)
  real(8), allocatable, public :: sa_gorb_avg(:)
  real(8), allocatable, public :: sa_grp_indxci(:,:)
  real(8), allocatable, public :: sa_csf_vec(:,:)
  real(8), allocatable, public :: sa_det_vec(:,:)
  real(8), allocatable, public :: sa_dv_state(:,:)
  real(8), allocatable, public :: sa_pv_state(:,:,:)
  real(8), allocatable, public :: sa_udv_state(:,:,:)
  real(8), allocatable, public :: sa_dmo_unrel(:,:,:)
  real(8), allocatable, public :: sa_p2_chem(:,:,:,:,:)
  real(8), allocatable, public :: sa_gorb_state(:,:)

  ! Optional spectral cache for exact small-NCONF CI resolvents (NCONF <= 300)
  integer, parameter :: MAX_EXACT_CI = 300
  logical, allocatable, public :: sa_grp_has_full_ci(:)
  real(8), allocatable, public :: sa_grp_ci_evals(:,:)
  real(8), allocatable, public :: sa_grp_ci_evecs(:,:,:)

  public :: samcscf_reset_job
  public :: samcscf_read_input
  public :: samcscf_stage_mcaver
  public :: samcscf_finalize_input
  public :: samcscf_print_input
  public :: siropt_samcscf
  public :: samcscf_hessvec_orb
  public :: samcscf_solve_ci_resolvent
  public :: samcscf_write_sirifc
  public :: samcscf_read_sirifc

contains

  subroutine samcscf_free_arrays()
    if (allocated(sa_cmo))           deallocate(sa_cmo)
    if (allocated(sa_natocc))        deallocate(sa_natocc)
    if (allocated(sa_dv_avg))        deallocate(sa_dv_avg)
    if (allocated(sa_pv_avg))        deallocate(sa_pv_avg)
    if (allocated(sa_fc))            deallocate(sa_fc)
    if (allocated(sa_fv))            deallocate(sa_fv)
    if (allocated(sa_fq))            deallocate(sa_fq)
    if (allocated(sa_fcac))          deallocate(sa_fcac)
    if (allocated(sa_h2ac))          deallocate(sa_h2ac)
    if (allocated(sa_ordiag))        deallocate(sa_ordiag)
    if (allocated(sa_gorb_avg))      deallocate(sa_gorb_avg)
    if (allocated(sa_grp_indxci))    deallocate(sa_grp_indxci)
    if (allocated(sa_csf_vec))       deallocate(sa_csf_vec)
    if (allocated(sa_det_vec))       deallocate(sa_det_vec)
    if (allocated(sa_dv_state))      deallocate(sa_dv_state)
    if (allocated(sa_pv_state))      deallocate(sa_pv_state)
    if (allocated(sa_udv_state))     deallocate(sa_udv_state)
    if (allocated(sa_dmo_unrel))     deallocate(sa_dmo_unrel)
    if (allocated(sa_p2_chem))       deallocate(sa_p2_chem)
    if (allocated(sa_gorb_state))    deallocate(sa_gorb_state)
    if (allocated(sa_grp_has_full_ci)) deallocate(sa_grp_has_full_ci)
    if (allocated(sa_grp_ci_evals))  deallocate(sa_grp_ci_evals)
    if (allocated(sa_grp_ci_evecs))  deallocate(sa_grp_ci_evecs)
  end subroutine samcscf_free_arrays

  subroutine samcscf_reset_job()
    lsamcscf        = .false.
    lmcaver_pending = .false.
    samc_active     = .false.
    nsagrp          = 0
    isasym          = 0
    isaspin         = 0
    nsaroot         = 0
    sa_iroots       = 0
    sa_weight       = 0.0d0
    mcaver_n        = 0
    mcaver_iroots   = 0
    mcaver_weights  = 0.0d0
    sa_nstates      = 0
    call samcscf_free_arrays()
  end subroutine samcscf_reset_job

  subroutine samcscf_read_input(lucmd, lupri)
    integer, intent(in) :: lucmd, lupri
    integer :: igrp, ir, ntot
    real(8) :: wsum

    lsamcscf = .true.
    lmcaver_pending = .false.
    isasym    = 0
    isaspin   = 0
    nsaroot   = 0
    sa_iroots = 0
    sa_weight = 0.0d0

    read(lucmd, *) nsagrp
    if (nsagrp < 1 .or. nsagrp > MAX_SAGRP) then
      write(lupri, '(/A,I6,A,I6)') &
        ' .SAMCSCF ERROR: NSAGRP =', nsagrp, ' outside [1,', MAX_SAGRP
      call quit('.SAMCSCF ERROR: invalid NSAGRP')
    end if

    wsum = 0.0d0
    ntot = 0
    do igrp = 1, nsagrp
      read(lucmd, *) isasym(igrp), isaspin(igrp), nsaroot(igrp)
      if (nsaroot(igrp) < 1 .or. nsaroot(igrp) > MAX_SAROOT) then
        write(lupri, '(/A,I6,A,I6)') &
          ' .SAMCSCF ERROR: NSAROOT =', nsaroot(igrp), ' in group', igrp
        call quit('.SAMCSCF ERROR: invalid NSAROOT')
      end if
      read(lucmd, *) (sa_weight(ir, igrp), ir = 1, nsaroot(igrp))
      do ir = 1, nsaroot(igrp)
        if (sa_weight(ir, igrp) < 0.0d0) then
          call quit('.SAMCSCF ERROR: negative state weight')
        end if
        sa_iroots(ir, igrp) = ir
        wsum = wsum + sa_weight(ir, igrp)
        ntot = ntot + 1
      end do
    end do

    if (ntot > MAX_SASTAT) then
      call quit('.SAMCSCF ERROR: total number of roots exceeds MAX_SASTAT')
    end if
    if (wsum <= 0.0d0) then
      call quit('.SAMCSCF ERROR: sum of state weights must be positive')
    end if

    sa_weight(:, 1:nsagrp) = sa_weight(:, 1:nsagrp) / wsum
  end subroutine samcscf_read_input

  subroutine samcscf_stage_mcaver(nmc, iroot_in, w_inout)
    integer, intent(in)    :: nmc
    integer, intent(in)    :: iroot_in(*)
    real(8), intent(inout) :: w_inout(*)
    integer :: i
    real(8) :: wsum

    if (nmc <= 0) return
    wsum = 0.0d0
    do i = 1, nmc
      wsum = wsum + w_inout(i)
    end do
    if (wsum > 0.0d0) then
      do i = 1, nmc
        w_inout(i) = w_inout(i) / wsum
      end do
    end if
    if (nmc > 1 .and. .not. lsamcscf) then
      if (nmc > MAX_SAROOT) then
        call quit('.MCAVER ERROR: more than 64 roots for the state-averaged optimizer')
      end if
      lmcaver_pending = .true.
      mcaver_n = nmc
      do i = 1, mcaver_n
        mcaver_iroots(i)  = iroot_in(i)
        mcaver_weights(i) = w_inout(i)
      end do
    end if
  end subroutine samcscf_stage_mcaver

  subroutine samcscf_finalize_input(nsym, nactel, lsym, mults, ispin, spin, &
                                    istate, nroots, lroots, nmcaver, iroot_in, &
                                    weight_mcaver, inperr, lupri)
    integer, intent(in)    :: nsym, nactel, lupri, nmcaver
    integer, intent(inout) :: lsym, mults, ispin, istate, nroots, lroots
    integer, intent(inout) :: iroot_in(*)
    real(8), intent(inout) :: spin, weight_mcaver(*)
    integer, intent(inout) :: inperr

    integer :: igrp, i, rmax
    real(8) :: wsum

    if (lsamcscf) then
      do igrp = 1, nsagrp
        if (isasym(igrp) < 1 .or. isasym(igrp) > nsym) then
          write(lupri, '(/A,I4,A,I4,A,I4)') &
            ' .SAMCSCF ERROR: group', igrp, ' symmetry', isasym(igrp), &
            ' exceeds NSYM =', nsym
          inperr = inperr + 1
        end if
        if (isaspin(igrp) < 1 .or. &
            mod(nactel + 1, 2) /= mod(isaspin(igrp), 2) .or. &
            (nactel + 1) < isaspin(igrp)) then
          write(lupri, '(/A,I4,A,I4,A,I4)') &
            ' .SAMCSCF ERROR: group', igrp, ' spin 2S+1 =', isaspin(igrp), &
            ' incompatible with NACTEL =', nactel
          inperr = inperr + 1
        end if
      end do
      ! The CI space of *CONFIGURATION INPUT is used for all groups; its
      ! symmetry and spin are taken from group 1 (say so when they differ)
      if (lsym /= isasym(1) .or. (mults > 0 .and. mults /= isaspin(1))) then
        write(lupri, '(/A,2I4,A/A,2I4,A)') &
          ' NOTE: .SAMCSCF: symmetry and 2S+1 of *CONFIGURATION INPUT (', lsym, mults, ')', &
          ' are replaced by those of .SAMCSCF group 1 (', isasym(1), isaspin(1), ').'
      end if
      lsym   = isasym(1)
      mults  = isaspin(1)
      ispin  = isaspin(1)
      spin   = 0.5d0 * dble(ispin - 1)
      istate = 1
      nroots = 1
      lroots = 1
      iroot_in(1) = 1
    else if (nmcaver > 1 .or. lmcaver_pending) then
      wsum = 0.0d0
      rmax = 0
      if (nmcaver > 1) then
        do i = 1, nmcaver
          wsum = wsum + weight_mcaver(i)
          rmax = max(rmax, iroot_in(i))
        end do
        if (rmax > MAX_SAROOT) then
          write(lupri, '(/A,I5,A,I3,A)') ' .MCAVER ERROR: root', rmax, &
            ' exceeds the', MAX_SAROOT, ' roots of the state-averaged optimizer'
          call quit('.MCAVER ERROR: root number above 64')
        end if
        if (wsum > 0.0d0) then
          do i = 1, nmcaver
            weight_mcaver(i) = weight_mcaver(i) / wsum
          end do
        end if
        nsagrp     = 1
        isasym(1)  = max(1, lsym)
        isaspin(1) = max(1, ispin)
        if (mults > 0) isaspin(1) = mults
        nsaroot(1) = rmax
        sa_weight(:, 1) = 0.0d0
        do i = 1, rmax
          sa_iroots(i, 1) = i
        end do
        do i = 1, nmcaver
          sa_weight(iroot_in(i), 1) = weight_mcaver(i)
        end do
      else if (lmcaver_pending .and. mcaver_n > 1) then
        rmax = 0
        do i = 1, mcaver_n
          rmax = max(rmax, mcaver_iroots(i))
        end do
        if (rmax > MAX_SAROOT) then
          write(lupri, '(/A,I5,A,I3,A)') ' .MCAVER ERROR: root', rmax, &
            ' exceeds the', MAX_SAROOT, ' roots of the state-averaged optimizer'
          call quit('.MCAVER ERROR: root number above 64')
        end if
        nsagrp     = 1
        isasym(1)  = max(1, lsym)
        isaspin(1) = max(1, ispin)
        if (mults > 0) isaspin(1) = mults
        nsaroot(1) = rmax
        sa_weight(:, 1) = 0.0d0
        do i = 1, rmax
          sa_iroots(i, 1) = i
        end do
        do i = 1, mcaver_n
          sa_weight(mcaver_iroots(i), 1) = mcaver_weights(i)
        end do
      end if
      lmcaver_pending = .false.
    end if
  end subroutine samcscf_finalize_input

  subroutine samcscf_print_input(iwunit)
    integer, intent(in) :: iwunit
    integer :: igrp, ir

    if (.not. lsamcscf) return
    write(iwunit, '(/A,I3,A)') &
      '@    Multi-Symmetry / Multi-Spin State-Averaged MCSCF (.SAMCSCF) over ', &
      nsagrp, ' group(s):'
    write(iwunit, '(A)') &
      '@      Group   Symmetry   2S+1   Roots   Normalized Weights'
    do igrp = 1, nsagrp
      write(iwunit, '(A,I6,I10,I8,I7,3X,8F9.5)') &
        '@', igrp, isasym(igrp), isaspin(igrp), nsaroot(igrp), &
        (sa_weight(ir, igrp), ir = 1, min(8, nsaroot(igrp)))
      if (nsaroot(igrp) > 8) then
        write(iwunit, '(A,34X,8F9.5)') &
          '@', (sa_weight(ir, igrp), ir = 9, nsaroot(igrp))
      end if
    end do
  end subroutine samcscf_print_input

  !---------------------------------------------------------------------------
  ! Exact / Block-Davidson Multi-Root CI Solver for group igrp
  !---------------------------------------------------------------------------
  subroutine samc_solve_group_ci(igrp, fcac, h2ac, evals_out, evecs_out, &
                                 ld_evec, wrk, lfree, lupri)
    integer, intent(in)    :: igrp, ld_evec, lfree, lupri
    real(8), intent(in)    :: fcac(*), h2ac(*)
    real(8), intent(out)   :: evals_out(*)
    real(8), intent(inout) :: evecs_out(ld_evec, *)
    real(8), intent(inout) :: wrk(lfree)

    integer :: nconf_g, ncdet_g, lcindx_g, nroot_g
    integer :: i, j, k, nbatch, ib, nb, lwork_ev, info
    integer :: nsub, max_sub, iter_dav, nadd, idx_min
    real(8) :: ddot, dnrm2, ovlp, denom, rmax, r_norm, emin
    logical :: used(MAX_EXACT_CI)
    integer, allocatable :: idx_sort(:)
    real(8), allocatable :: hmat(:,:), unit_b(:,:), sig_b(:,:), ev_all(:)
    real(8), allocatable :: work_ev(:), cdiag(:)
    real(8), allocatable :: bsub(:,:), ssub(:,:), hred(:,:), vred(:,:), ered(:)
    real(8), allocatable :: rvec(:)

    nroot_g = nsaroot(igrp)
    call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, igrp), wrk, lfree)

    if (nconf_g < nroot_g) then
      write(lupri, '(/A,I4,A,I6,A,I6)') &
        ' .SAMCSCF ERROR: group', igrp, ' requested NSAROOT =', nroot_g, &
        ' > NCONF =', nconf_g
      call quit('.SAMCSCF ERROR: NSAROOT > NCONF in group')
    end if

    if (nconf_g == 1) then
      evecs_out(1, 1) = 1.0d0
      if (sa_nasht == 0) then
        evals_out(1) = 0.0d0
      else if (sa_nasht == 1 .and. sa_nactel < 2) then
        evals_out(1) = dble(sa_nactel) * fcac(1)
      else
        allocate(unit_b(1,1), sig_b(1,1))
        unit_b(1,1) = 1.0d0
        sig_b(1,1)  = 0.0d0
        call samc_cisigc(1, unit_b, sig_b, 1, fcac, h2ac, &
                         sa_grp_indxci(1, igrp), wrk, lfree)
        evals_out(1) = sig_b(1,1)
        deallocate(unit_b, sig_b)
      end if
      sa_grp_has_full_ci(igrp) = .true.
      sa_grp_ci_evals(1, igrp) = evals_out(1)
      sa_grp_ci_evecs(1, 1, igrp) = 1.0d0
      return
    end if

    if (nconf_g <= MAX_EXACT_CI) then
      nbatch = min(32, nconf_g)
      allocate(hmat(nconf_g, nconf_g), unit_b(nconf_g, nbatch), &
               sig_b(nconf_g, nbatch), ev_all(nconf_g))
      hmat = 0.0d0
      do ib = 1, nconf_g, nbatch
        nb = min(nbatch, nconf_g - ib + 1)
        unit_b = 0.0d0
        do j = 1, nb
          unit_b(ib + j - 1, j) = 1.0d0
        end do
        sig_b = 0.0d0
        call samc_cisigc(nb, unit_b, sig_b, nconf_g, fcac, h2ac, &
                         sa_grp_indxci(1, igrp), wrk, lfree)
        hmat(1:nconf_g, ib:ib+nb-1) = sig_b(1:nconf_g, 1:nb)
      end do
      do j = 1, nconf_g
        do i = j + 1, nconf_g
          ovlp = 0.5d0 * (hmat(i, j) + hmat(j, i))
          hmat(i, j) = ovlp
          hmat(j, i) = ovlp
        end do
      end do
      lwork_ev = max(1, 3 * nconf_g + nconf_g * 32)
      allocate(work_ev(lwork_ev))
      call dsyev('V', 'U', nconf_g, hmat, nconf_g, ev_all, work_ev, lwork_ev, info)
      if (info /= 0) then
        call quit('samc_solve_group_ci: DSYEV failed')
      end if
      ! Stabilize signs against previous vectors (or largest component > 0)
      do j = 1, nconf_g
        if (j <= nroot_g) then
          ovlp = ddot(nconf_g, evecs_out(1, j), 1, hmat(1, j), 1)
          if (abs(ovlp) > 1.0d-2) then
            if (ovlp < 0.0d0) hmat(1:nconf_g, j) = -hmat(1:nconf_g, j)
          else
            k = 1
            do i = 2, nconf_g
              if (abs(hmat(i, j)) > abs(hmat(k, j))) k = i
            end do
            if (hmat(k, j) < 0.0d0) hmat(1:nconf_g, j) = -hmat(1:nconf_g, j)
          end if
          evals_out(j) = ev_all(j)
          evecs_out(1:nconf_g, j) = hmat(1:nconf_g, j)
        end if
      end do
      sa_grp_has_full_ci(igrp) = .true.
      sa_grp_ci_evals(1:nconf_g, igrp) = ev_all(1:nconf_g)
      sa_grp_ci_evecs(1:nconf_g, 1:nconf_g, igrp) = hmat(1:nconf_g, 1:nconf_g)
      deallocate(hmat, unit_b, sig_b, ev_all, work_ev)
      return
    end if

    ! General Block-Davidson solver for NCONF_g > MAX_EXACT_CI
    sa_grp_has_full_ci(igrp) = .false.
    max_sub = min(nconf_g, max(8 * nroot_g + 32, 96))
    nsub    = min(nconf_g, max(2 * nroot_g + 8, 24))
    allocate(cdiag(nconf_g), idx_sort(nsub), bsub(nconf_g, max_sub), &
             ssub(nconf_g, max_sub), hred(max_sub, max_sub), &
             vred(max_sub, max_sub), ered(max_sub), rvec(nconf_g))
    lwork_ev = max(1, 8 * max_sub)
    allocate(work_ev(lwork_ev))

    call samc_cidiag(isasym(igrp), fcac, h2ac, sa_grp_indxci(1, igrp), &
                     cdiag, wrk, lfree)

    ! Seed subspace with previous eigenvectors (if nonzero) + lowest diagonal unit vectors
    bsub = 0.0d0
    k = 0
    do j = 1, nroot_g
      r_norm = dnrm2(nconf_g, evecs_out(1, j), 1)
      if (r_norm > 0.5d0) then
        rvec = evecs_out(1:nconf_g, j) / r_norm
        do i = 1, k
          ovlp = ddot(nconf_g, bsub(1, i), 1, rvec, 1)
          rvec = rvec - ovlp * bsub(1:nconf_g, i)
        end do
        r_norm = dnrm2(nconf_g, rvec, 1)
        if (r_norm > 1.0d-6) then
          k = k + 1
          bsub(1:nconf_g, k) = rvec / r_norm
        end if
      end if
    end do

    idx_sort = 0
    do j = 1, nsub
      emin = 1.0d99
      idx_min = 1
      do i = 1, nconf_g
        if (any(idx_sort(1:j-1) == i)) cycle
        if (cdiag(i) < emin) then
          emin = cdiag(i)
          idx_min = i
        end if
      end do
      idx_sort(j) = idx_min
      if (k < nsub) then
        rvec = 0.0d0
        rvec(idx_min) = 1.0d0
        do i = 1, k
          ovlp = ddot(nconf_g, bsub(1, i), 1, rvec, 1)
          rvec = rvec - ovlp * bsub(1:nconf_g, i)
        end do
        r_norm = dnrm2(nconf_g, rvec, 1)
        if (r_norm > 1.0d-6) then
          k = k + 1
          bsub(1:nconf_g, k) = rvec / r_norm
        end if
      end if
    end do
    nsub = k

    call samc_cisigc(nsub, bsub, ssub, nconf_g, fcac, h2ac, &
                     sa_grp_indxci(1, igrp), wrk, lfree)

    do iter_dav = 1, 120
      hred = 0.0d0
      do j = 1, nsub
        do i = 1, j
          ovlp = 0.5d0 * (ddot(nconf_g, bsub(1, i), 1, ssub(1, j), 1) + &
                          ddot(nconf_g, bsub(1, j), 1, ssub(1, i), 1))
          hred(i, j) = ovlp
          hred(j, i) = ovlp
        end do
      end do
      vred(1:nsub, 1:nsub) = hred(1:nsub, 1:nsub)
      call dsyev('V', 'U', nsub, vred, max_sub, ered, work_ev, lwork_ev, info)
      if (info /= 0) call quit('samc_solve_group_ci: Davidson DSYEV failed')

      rmax = 0.0d0
      nadd = 0
      do j = 1, nroot_g
        call dgemv('N', nconf_g, nsub, 1.0d0, ssub, nconf_g, vred(1, j), 1, &
                   0.0d0, rvec, 1)
        call dgemv('N', nconf_g, nsub, -ered(j), bsub, nconf_g, vred(1, j), 1, &
                   1.0d0, rvec, 1)
        r_norm = dnrm2(nconf_g, rvec, 1)
        rmax = max(rmax, r_norm)
        if (r_norm > 1.0d-10 .and. nsub + nadd < max_sub) then
          do i = 1, nconf_g
            denom = cdiag(i) - ered(j)
            if (abs(denom) < 1.0d-3) denom = sign(1.0d-3, denom + 1.0d-16)
            rvec(i) = -rvec(i) / denom
          end do
          do ib = 1, 2
            do i = 1, nsub + nadd
              ovlp = ddot(nconf_g, bsub(1, i), 1, rvec, 1)
              rvec = rvec - ovlp * bsub(1:nconf_g, i)
            end do
          end do
          r_norm = dnrm2(nconf_g, rvec, 1)
          if (r_norm > 1.0d-7) then
            nadd = nadd + 1
            bsub(1:nconf_g, nsub + nadd) = rvec / r_norm
          end if
        end if
      end do

      if (rmax <= 1.0d-10) exit

      if (nadd == 0 .or. nsub + nadd >= max_sub) then
        ! Collapse subspace to 2*nroot_g Ritz vectors
        k = min(nsub, 2 * nroot_g)
        allocate(unit_b(nconf_g, k), sig_b(nconf_g, k))
        call dgemm('N', 'N', nconf_g, k, nsub, 1.0d0, bsub, nconf_g, &
                   vred, max_sub, 0.0d0, unit_b, nconf_g)
        call dgemm('N', 'N', nconf_g, k, nsub, 1.0d0, ssub, nconf_g, &
                   vred, max_sub, 0.0d0, sig_b, nconf_g)
        bsub(1:nconf_g, 1:k) = unit_b(1:nconf_g, 1:k)
        ssub(1:nconf_g, 1:k) = sig_b(1:nconf_g, 1:k)
        deallocate(unit_b, sig_b)
        nsub = k
      else
        call samc_cisigc(nadd, bsub(1, nsub + 1), ssub(1, nsub + 1), nconf_g, &
                         fcac, h2ac, sa_grp_indxci(1, igrp), wrk, lfree)
        nsub = nsub + nadd
      end if
    end do
    if (rmax > 1.0d-10) then
      write(lupri, '(A,I3,A,1P,D10.2,0P,A)') &
        '@  WARNING: SA-MCSCF CI block-Davidson for group', igrp, &
        ' not converged in 120 iterations: max residual', rmax, &
        ' (the energies of this group are not converged)'
    end if

    do j = 1, nroot_g
      evals_out(j) = ered(j)
      call dgemv('N', nconf_g, nsub, 1.0d0, bsub, nconf_g, vred(1, j), 1, &
                 0.0d0, rvec, 1)
      ovlp = ddot(nconf_g, evecs_out(1, j), 1, rvec, 1)
      if (abs(ovlp) > 1.0d-2 .and. ovlp < 0.0d0) rvec = -rvec
      evecs_out(1:nconf_g, j) = rvec
    end do

    deallocate(cdiag, idx_sort, bsub, ssub, hred, vred, ered, rvec, work_ev)
  end subroutine samc_solve_group_ci

  !---------------------------------------------------------------------------
  ! Solve Q_{g,r} (H_CI^{(g)} - E_act^{(g,r)} I) z_c = rhs_c on orthogonal
  ! complement of state (igrp, iroot) and any degenerate partner in group igrp.
  !---------------------------------------------------------------------------
  subroutine samcscf_solve_ci_resolvent(igrp, eact_ref, c_ref, fcac, h2ac, &
                                        rhs_in, z_out, scale_fac, wrk, lfree)
    integer, intent(in)    :: igrp, lfree
    real(8), intent(in)    :: eact_ref, scale_fac
    real(8), intent(in)    :: c_ref(*), fcac(*), h2ac(*), rhs_in(*)
    real(8), intent(out)   :: z_out(*)
    real(8), intent(inout) :: wrk(lfree)

    integer :: nconf_g, ncdet_g, lcindx_g, m, it, ir, ist
    real(8) :: ddot, dnrm2, de, coeff, alpha_cg, beta_cg, rz_old, rz_new, pap, rhs_nrm
    real(8), allocatable :: r(:), z(:), p(:), ap(:), cdiag(:)

    nconf_g = sa_grp_nconf(igrp)
    z_out(1:nconf_g) = 0.0d0
    if (nconf_g <= 1) return

    if (sa_grp_has_full_ci(igrp) .and. nconf_g <= MAX_EXACT_CI) then
      do m = 1, nconf_g
        de = sa_grp_ci_evals(m, igrp) - eact_ref
        if (abs(de) > 1.0d-8) then
          coeff = scale_fac * ddot(nconf_g, sa_grp_ci_evecs(1, m, igrp), 1, &
                                   rhs_in, 1) / de
          z_out(1:nconf_g) = z_out(1:nconf_g) + &
                             coeff * sa_grp_ci_evecs(1:nconf_g, m, igrp)
        end if
      end do
      ! Project strictly orthogonal to c_ref
      coeff = ddot(nconf_g, c_ref, 1, z_out, 1)
      z_out(1:nconf_g) = z_out(1:nconf_g) - coeff * c_ref(1:nconf_g)
      return
    end if

    call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, igrp), wrk, lfree)
    allocate(r(nconf_g), z(nconf_g), p(nconf_g), ap(nconf_g), cdiag(nconf_g))
    call samc_cidiag(isasym(igrp), fcac, h2ac, sa_grp_indxci(1, igrp), &
                     cdiag, wrk, lfree)

    r(1:nconf_g) = scale_fac * rhs_in(1:nconf_g)
    ! Project out degenerate SA roots in igrp and c_ref
    coeff = ddot(nconf_g, c_ref, 1, r, 1)
    r = r - coeff * c_ref(1:nconf_g)
    do ist = 1, sa_nstates
      if (sa_state_grp(ist) == igrp) then
        if (abs(sa_state_eact(ist) - eact_ref) < 1.0d-8) then
          coeff = ddot(nconf_g, sa_csf_vec(1, ist), 1, r, 1)
          r = r - coeff * sa_csf_vec(1:nconf_g, ist)
        end if
      end if
    end do

    do m = 1, nconf_g
      de = cdiag(m) - eact_ref
      if (abs(de) < 1.0d-3) de = sign(1.0d-3, de + 1.0d-16)
      z(m) = r(m) / de
    end do
    coeff = ddot(nconf_g, c_ref, 1, z, 1)
    z = z - coeff * c_ref(1:nconf_g)
    p = z
    rz_old = ddot(nconf_g, r, 1, z, 1)
    rhs_nrm = dnrm2(nconf_g, r, 1)

    do it = 1, min(200, nconf_g)
      if (dnrm2(nconf_g, r, 1) < 1.0d-11) exit
      call samc_cisigc(1, p, ap, nconf_g, fcac, h2ac, &
                       sa_grp_indxci(1, igrp), wrk, lfree)
      ap = ap - eact_ref * p
      coeff = ddot(nconf_g, c_ref, 1, ap, 1)
      ap = ap - coeff * c_ref(1:nconf_g)
      do ist = 1, sa_nstates
        if (sa_state_grp(ist) == igrp .and. &
            abs(sa_state_eact(ist) - eact_ref) < 1.0d-8) then
          coeff = ddot(nconf_g, sa_csf_vec(1, ist), 1, ap, 1)
          ap = ap - coeff * sa_csf_vec(1:nconf_g, ist)
        end if
      end do
      pap = ddot(nconf_g, p, 1, ap, 1)
      if (abs(pap) < 1.0d-18) exit
      alpha_cg = rz_old / pap
      z_out(1:nconf_g) = z_out(1:nconf_g) + alpha_cg * p
      r = r - alpha_cg * ap
      do m = 1, nconf_g
        de = cdiag(m) - eact_ref
        if (abs(de) < 1.0d-3) de = sign(1.0d-3, de + 1.0d-16)
        z(m) = r(m) / de
      end do
      coeff = ddot(nconf_g, c_ref, 1, z, 1)
      z = z - coeff * c_ref(1:nconf_g)
      rz_new = ddot(nconf_g, r, 1, z, 1)
      if (abs(rz_old) < 1.0d-24) exit
      beta_cg = rz_new / rz_old
      p = z + beta_cg * p
      rz_old = rz_new
    end do
    if (dnrm2(nconf_g, r, 1) > 1.0d-6 * max(1.0d0, rhs_nrm)) then
      sa_ci_resolvent_unconv = sa_ci_resolvent_unconv + 1
    end if

    coeff = ddot(nconf_g, c_ref, 1, z_out, 1)
    z_out(1:nconf_g) = z_out(1:nconf_g) - coeff * c_ref(1:nconf_g)
    deallocate(r, z, p, ap, cdiag)
  end subroutine samcscf_solve_ci_resolvent

  !---------------------------------------------------------------------------
  ! Exact Coupled SA-MCSCF Orbital Hessian-Vector Product:
  !   s_orb = K_oo(DV_SA, PV_SA, GORB_SA) b_orb
  !         + sum_{k: w_k > 0} w_k K_oc^{(k)} delta_c^{(k)}(b_orb)
  ! where delta_c^{(k)}(b_orb) = -1/2 Q_k (H_CI - E_k)^(-1) Q_k (K_co^{(k)} b_orb)
  !---------------------------------------------------------------------------
  subroutine samcscf_hessvec_orb(cmo, b_orb, s_orb, wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(in)    :: cmo(*), b_orb(*)
    real(8), intent(out)   :: s_orb(*)
    real(8), intent(inout) :: wrk(lfree)

    integer :: ist, igrp, nconf_g, ncdet_g, lcindx_g
    real(8) :: dnrm2
    real(8), allocatable :: kco(:), dc(:), koc(:)

    s_orb(1:sa_nwopt) = 0.0d0
    if (sa_nwopt <= 0) return

    ! Activate group 1 first so LINTRN dimensions are valid for ORBLIN
    call samc_activate_group(isasym(1), isaspin(1), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, 1), wrk, lfree)
    call samc_orblin(1, b_orb, s_orb, cmo, sa_gorb_avg, sa_dv_avg, &
                     sa_pv_avg, sa_fc, sa_fv, wrk, lfree)

    allocate(kco(max(1, sa_max_nconf)), dc(max(1, sa_max_nconf)), koc(sa_nwopt))

    do ist = 1, sa_nstates
      if (sa_state_w(ist) <= 1.0d-14) cycle
      igrp = sa_state_grp(ist)
      nconf_g = sa_grp_nconf(igrp)
      if (nconf_g <= 1) cycle

      call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                               nconf_g, ncdet_g, lcindx_g, &
                               sa_grp_indxci(1, igrp), wrk, lfree)
      kco = 0.0d0
      call samc_kco_vec(b_orb, kco, nconf_g, cmo, sa_csf_vec(1, ist), &
                        sa_state_eact(ist), sa_gorb_state(1, ist), &
                        sa_dv_state(1, ist), sa_pv_state(1, 1, ist), &
                        sa_fc, sa_fv, sa_fcac, sa_h2ac, &
                        sa_grp_indxci(1, igrp), wrk, lfree)

      dc = 0.0d0
      call samcscf_solve_ci_resolvent(igrp, sa_state_eact(ist), &
                                      sa_csf_vec(1, ist), sa_fcac, sa_h2ac, &
                                      kco, dc, -0.5d0, wrk, lfree)
      if (dnrm2(nconf_g, dc, 1) > 1.0d-14) then
        call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                                 nconf_g, ncdet_g, lcindx_g, &
                                 sa_grp_indxci(1, igrp), wrk, lfree)
        koc = 0.0d0
        call samc_koc_vec(dc, koc, nconf_g, sa_nwopt, cmo, sa_csf_vec(1, ist), &
                          sa_state_eact(ist), sa_gorb_state(1, ist), &
                          sa_dv_state(1, ist), sa_pv_state(1, 1, ist), &
                          sa_fc, sa_fv, sa_fcac, sa_h2ac, &
                          sa_grp_indxci(1, igrp), wrk, lfree)
        s_orb(1:sa_nwopt) = s_orb(1:sa_nwopt) + sa_state_w(ist) * koc(1:sa_nwopt)
      end if
    end do

    deallocate(kco, dc, koc)
  end subroutine samcscf_hessvec_orb

  !---------------------------------------------------------------------------
  ! Evaluate all SA groups' CI eigenstates, RDMs, Fock matrices, energies,
  ! and SA orbital gradient at a given CMO (assumes TRACTL already called).
  !---------------------------------------------------------------------------
  subroutine samc_evaluate_all_at_cmo(cmo, compute_state_grads, wrk, lfree, lupri)
    integer, intent(in)    :: lfree, lupri
    real(8), intent(in)    :: cmo(*)
    logical, intent(in)    :: compute_state_grads
    real(8), intent(inout) :: wrk(lfree)

    integer :: igrp, ir, ist, nconf_g, ncdet_g, lcindx_g
    integer :: isym, i, j, p_idx, q_idx, nishi, nashi, iorbi, iashi
    real(8) :: emy_tmp, eact_tmp, dnrm2
    real(8), allocatable :: evals_grp(:), fc_tmp(:), fv_tmp(:), fq_tmp(:,:)
    real(8), allocatable :: fcac_tmp(:), h2ac_tmp(:,:), ord_tmp(:)

    ! Step 1: get core Fock FC, EMY, FCAC, and active 2e integrals H2AC
    sa_dv_avg = 0.0d0
    sa_pv_avg = 0.0d0
    sa_ordiag = 0.0d0
    sa_gorb_avg = 0.0d0
    call samc_eval_fock_h2_grad(cmo, sa_dv_avg, sa_pv_avg, sa_emy, eact_tmp, &
                                sa_fc, sa_fv, sa_fq, sa_fcac, sa_h2ac, &
                                sa_ordiag, sa_gorb_avg, wrk, lfree)

    ! Step 2: solve CI eigenproblem and build 1-RDM & 2-RDM for every SA group
    allocate(evals_grp(MAX_SAROOT))
    ist = 0
    sa_dv_avg = 0.0d0
    sa_pv_avg = 0.0d0
    sa_e_avg  = 0.0d0

    do igrp = 1, nsagrp
      evals_grp = 0.0d0
      call samc_solve_group_ci(igrp, sa_fcac, sa_h2ac, evals_grp, &
                               sa_csf_vec(1, ist + 1), max(1, sa_max_nconf), &
                               wrk, lfree, lupri)
      call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                               nconf_g, ncdet_g, lcindx_g, &
                               sa_grp_indxci(1, igrp), wrk, lfree)
      do ir = 1, nsaroot(igrp)
        ist = ist + 1
        sa_state_eact(ist) = evals_grp(ir)
        sa_state_etot(ist) = sa_potnuc + sa_emy + evals_grp(ir)
        sa_e_avg = sa_e_avg + sa_state_w(ist) * sa_state_etot(ist)

        sa_det_vec(:, ist)  = 0.0d0
        sa_dv_state(:, ist) = 0.0d0
        sa_pv_state(:, :, ist) = 0.0d0
        sa_udv_state(:, :, ist) = 0.0d0
        sa_p2_chem(:, :, :, :, ist) = 0.0d0
        call samc_make_state_rdms(isasym(igrp), nconf_g, ncdet_g, &
                                  sa_csf_vec(1, ist), sa_det_vec(1, ist), &
                                  sa_dv_state(1, ist), sa_pv_state(1, 1, ist), &
                                  sa_udv_state(1, 1, ist), &
                                  sa_p2_chem(1, 1, 1, 1, ist), &
                                  sa_grp_indxci(1, igrp), wrk, lfree)

        if (sa_nnashx > 0 .and. sa_state_w(ist) > 0.0d0) then
          ! sa_dv_avg holds at least 4 elements and a column of sa_dv_state only sa_nnashx of them
          sa_dv_avg(1:sa_nnashx) = sa_dv_avg(1:sa_nnashx) + sa_state_w(ist) * sa_dv_state(1:sa_nnashx, ist)
          sa_pv_avg = sa_pv_avg + sa_state_w(ist) * sa_pv_state(:, :, ist)
        end if
      end do
    end do
    deallocate(evals_grp)

    ! Step 3: evaluate state-averaged FV, FQ, ORDIAG, and GORB_SA
    call samc_activate_group(isasym(1), isaspin(1), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, 1), wrk, lfree)
    sa_ordiag = 0.0d0
    sa_gorb_avg = 0.0d0
    call samc_eval_fock_h2_grad(cmo, sa_dv_avg, sa_pv_avg, sa_emy, eact_tmp, &
                                sa_fc, sa_fv, sa_fq, sa_fcac, sa_h2ac, &
                                sa_ordiag, sa_gorb_avg, wrk, lfree)
    if (sa_nwopt > 0) then
      sa_grdnrm = dnrm2(sa_nwopt, sa_gorb_avg, 1)
    else
      sa_grdnrm = 0.0d0
    end if

    ! Step 4: compute per-state orbital gradients & full MO unrelaxed 1-RDMs
    if (compute_state_grads) then
      allocate(fc_tmp(max(1, sa_nnorbt)), fv_tmp(max(1, sa_nnorbt)), &
               fq_tmp(max(1, sa_norbt), max(1, sa_nasht)), &
               fcac_tmp(max(1, sa_nnashx)), &
               h2ac_tmp(max(1, sa_nnashx), max(1, sa_nnashx)), &
               ord_tmp(max(1, sa_nwopt)))
      do ist = 1, sa_nstates
        sa_gorb_state(:, ist) = 0.0d0
        if (sa_nwopt > 0) then
          ord_tmp = 0.0d0
          call samc_eval_fock_h2_grad(cmo, sa_dv_state(1, ist), &
                                      sa_pv_state(1, 1, ist), emy_tmp, eact_tmp, &
                                      fc_tmp, fv_tmp, fq_tmp, fcac_tmp, h2ac_tmp, &
                                      ord_tmp, sa_gorb_state(1, ist), wrk, lfree)
        end if
      end do
      deallocate(fc_tmp, fv_tmp, fq_tmp, fcac_tmp, h2ac_tmp, ord_tmp)
    end if
  end subroutine samc_evaluate_all_at_cmo

  !---------------------------------------------------------------------------
  ! Steihaug-Toint / Preconditioned CG Coupled Second-Order Step Solver:
  !   (H_SA^coupled + damping * I) xkap = -g_orb^SA,  ||xkap|| <= trust_rad
  !---------------------------------------------------------------------------
  subroutine samc_solve_orbital_step(cmo, damping, trust_rad, xkap, depred, &
                                     n_lin, wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(in)    :: cmo(*), damping, trust_rad
    real(8), intent(out)   :: xkap(*), depred
    integer, intent(out)   :: n_lin
    real(8), intent(inout) :: wrk(lfree)

    integer :: nw, i, it, max_cg
    real(8) :: ddot, dnrm2, r_norm, g_norm, alpha_cg, beta_cg, rz_old, rz_new
    real(8) :: php, p_norm2, x_norm2, xp, tau, disc, diag_i
    real(8), allocatable :: r(:), z(:), p(:), hp(:), precond(:)

    nw = sa_nwopt
    xkap(1:nw) = 0.0d0
    depred = 0.0d0
    n_lin  = 0
    if (nw <= 0) return

    allocate(r(nw), z(nw), p(nw), hp(nw), precond(nw))
    do i = 1, nw
      diag_i = sa_ordiag(i) + damping
      if (diag_i < 0.25d0) diag_i = max(abs(sa_ordiag(i)) + damping, 0.25d0)
      precond(i) = diag_i
    end do

    r = -sa_gorb_avg(1:nw)
    g_norm = dnrm2(nw, r, 1)
    if (g_norm <= 1.0d-15) then
      deallocate(r, z, p, hp, precond)
      return
    end if

    z = r / precond
    p = z
    rz_old = ddot(nw, r, 1, z, 1)
    max_cg = min(nw, 40)

    do it = 1, max_cg
      call samcscf_hessvec_orb(cmo, p, hp, wrk, lfree)
      n_lin = n_lin + 1
      if (damping > 0.0d0) hp = hp + damping * p

      php = ddot(nw, p, 1, hp, 1)
      if (php <= 1.0d-12 * ddot(nw, p, 1, p, 1)) then
        ! Negative or zero curvature encountered: step to trust-region boundary
        x_norm2 = ddot(nw, xkap, 1, xkap, 1)
        p_norm2 = ddot(nw, p, 1, p, 1)
        xp      = ddot(nw, xkap, 1, p, 1)
        disc    = max(0.0d0, xp * xp + p_norm2 * (trust_rad * trust_rad - x_norm2))
        tau     = (-xp + sqrt(disc)) / max(p_norm2, 1.0d-30)
        if (it == 1) then
          ! First direction is steepest preconditioned descent: take cautious step
          tau = min(tau, 0.35d0 * trust_rad / max(sqrt(p_norm2), 1.0d-30))
        end if
        xkap(1:nw) = xkap(1:nw) + tau * p
        exit
      end if

      alpha_cg = rz_old / php
      if (dnrm2(nw, xkap(1:nw) + alpha_cg * p, 1) >= trust_rad) then
        ! Crossed trust-region boundary: step to boundary along p
        x_norm2 = ddot(nw, xkap, 1, xkap, 1)
        p_norm2 = ddot(nw, p, 1, p, 1)
        xp      = ddot(nw, xkap, 1, p, 1)
        disc    = max(0.0d0, xp * xp + p_norm2 * (trust_rad * trust_rad - x_norm2))
        tau     = (-xp + sqrt(disc)) / max(p_norm2, 1.0d-30)
        xkap(1:nw) = xkap(1:nw) + tau * p
        exit
      end if

      xkap(1:nw) = xkap(1:nw) + alpha_cg * p
      r = r - alpha_cg * hp
      r_norm = dnrm2(nw, r, 1)
      if (r_norm <= min(1.0d-2, 0.1d0 * g_norm) * g_norm .and. &
          r_norm <= 1.0d-11) exit
      if (r_norm <= 1.0d-3 * g_norm .and. it >= 4) exit

      z = r / precond
      rz_new = ddot(nw, r, 1, z, 1)
      if (abs(rz_old) < 1.0d-30) exit
      beta_cg = rz_new / rz_old
      p = z + beta_cg * p
      rz_old = rz_new
    end do

    ! Quadratic model energy change: g^T x + 1/2 x^T H x
    call samcscf_hessvec_orb(cmo, xkap, hp, wrk, lfree)
    n_lin = n_lin + 1
    depred = ddot(nw, sa_gorb_avg, 1, xkap, 1) + &
             0.5d0 * ddot(nw, xkap, 1, hp, 1)

    deallocate(r, z, p, hp, precond)
  end subroutine samc_solve_orbital_step

  !---------------------------------------------------------------------------
  ! Canonicalize inactive/secondary blocks and transform CAS active orbitals
  ! to State-Averaged Natural Orbitals within each symmetry irrep (det = +1).
  !---------------------------------------------------------------------------
  subroutine samc_canonicalize_mos(cmo, nish, nash, nssh, norb, nbas, icmo, &
                                   iiorb, iash, natocc_out, wrk, lfree)
    real(8), intent(inout) :: cmo(*)
    integer, intent(in)    :: nish(8), nash(8), nssh(8), norb(8), nbas(8)
    integer, intent(in)    :: icmo(8), iiorb(8), iash(8), lfree
    real(8), intent(out)   :: natocc_out(*)
    real(8), intent(inout) :: wrk(lfree)

    integer :: isym, nbasi, norbi, nishi, nashi, nsshi, ioff_cmo, ioff_f
    integer :: i, j, ij, lwork_ev, info, p_idx
    real(8) :: udv_avg(sa_nasht, sa_nasht)
    real(8), allocatable :: f_tot(:), blk(:,:), ev(:), work_ev(:), cmo_new(:,:)

    natocc_out(1:sa_norbt) = 0.0d0
    if (sa_nasht > 0) then
      call dsptsi(sa_nasht, sa_dv_avg, udv_avg)
    end if

    allocate(f_tot(max(1, sa_nnorbt)))
    if (sa_nasht > 0) then
      f_tot(1:sa_nnorbt) = 2.0d0 * (sa_fc(1:sa_nnorbt) + sa_fv(1:sa_nnorbt))
    else
      f_tot(1:sa_nnorbt) = 2.0d0 * sa_fc(1:sa_nnorbt)
    end if

    p_idx = 0
    do isym = 1, sa_nsym
      nbasi = nbas(isym)
      norbi = norb(isym)
      nishi = nish(isym)
      nashi = nash(isym)
      nsshi = nssh(isym)
      if (norbi <= 0 .or. nbasi <= 0) cycle
      ioff_cmo = icmo(isym)
      ioff_f   = iiorb(isym)

      ! 1. Inactive-inactive canonicalization
      if (nishi > 0) then
        do i = 1, nishi
          natocc_out(p_idx + i) = 2.0d0
        end do
        if (nishi > 1) then
          allocate(blk(nishi, nishi), ev(nishi), work_ev(max(1, 8*nishi)), &
                   cmo_new(nbasi, nishi))
          do i = 1, nishi
            do j = 1, i
              ij = ioff_f + (i * (i - 1)) / 2 + j
              blk(i, j) = f_tot(ij)
              blk(j, i) = f_tot(ij)
            end do
          end do
          call dsyev('V', 'U', nishi, blk, nishi, ev, work_ev, 8*nishi, info)
          if (info == 0) then
            call dgemm('N', 'N', nbasi, nishi, nishi, 1.0d0, &
                       cmo(ioff_cmo + 1), nbasi, blk, nishi, 0.0d0, &
                       cmo_new, nbasi)
            call dcopy(nbasi * nishi, cmo_new, 1, cmo(ioff_cmo + 1), 1)
          end if
          deallocate(blk, ev, work_ev, cmo_new)
        end if
      end if

      ! 2. Active-active SA Natural Orbitals (only for complete CAS MCTYPE == 1)
      if (nashi > 0) then
        if (sa_mctype == 1 .and. nashi > 1) then
          allocate(blk(nashi, nashi), ev(nashi), work_ev(max(1, 8*nashi)), &
                   cmo_new(nbasi, nashi))
          ! Negate UDV_SA so DSYEV ascending order gives descending occupations!
          do j = 1, nashi
            do i = 1, nashi
              blk(i, j) = -udv_avg(iash(isym) + i, iash(isym) + j)
            end do
          end do
          call dsyev('V', 'U', nashi, blk, nashi, ev, work_ev, 8*nashi, info)
          if (info == 0) then
            do i = 1, nashi
              natocc_out(p_idx + nishi + i) = max(0.0d0, -ev(i))
            end do
            call dgemm('N', 'N', nbasi, nashi, nashi, 1.0d0, &
                       cmo(ioff_cmo + nbasi*nishi + 1), nbasi, blk, nashi, &
                       0.0d0, cmo_new, nbasi)
            call dcopy(nbasi * nashi, cmo_new, 1, &
                       cmo(ioff_cmo + nbasi*nishi + 1), 1)
          end if
          deallocate(blk, ev, work_ev, cmo_new)
        else
          do i = 1, nashi
            natocc_out(p_idx + nishi + i) = &
              udv_avg(iash(isym) + i, iash(isym) + i)
          end do
        end if
      end if

      ! 3. Secondary-secondary canonicalization
      if (nsshi > 1) then
        allocate(blk(nsshi, nsshi), ev(nsshi), work_ev(max(1, 8*nsshi)), &
                 cmo_new(nbasi, nsshi))
        do i = 1, nsshi
          do j = 1, i
            ij = ioff_f + ((nishi + nashi + i) * (nishi + nashi + i - 1)) / 2 &
                 + (nishi + nashi + j)
            blk(i, j) = f_tot(ij)
            blk(j, i) = f_tot(ij)
          end do
        end do
        call dsyev('V', 'U', nsshi, blk, nsshi, ev, work_ev, 8*nsshi, info)
        if (info == 0) then
          call dgemm('N', 'N', nbasi, nsshi, nsshi, 1.0d0, &
                     cmo(ioff_cmo + nbasi*(nishi + nashi) + 1), nbasi, &
                     blk, nsshi, 0.0d0, cmo_new, nbasi)
          call dcopy(nbasi * nsshi, cmo_new, 1, &
                     cmo(ioff_cmo + nbasi*(nishi + nashi) + 1), 1)
        end if
        deallocate(blk, ev, work_ev, cmo_new)
      end if

      p_idx = p_idx + norbi
    end do

    deallocate(f_tot)
    call samc_reorth_mos(cmo, wrk, lfree)
  end subroutine samc_canonicalize_mos

  !---------------------------------------------------------------------------
  ! Build full NORBT x NORBT unrelaxed 1-RDMs in MO basis for all SA states
  !---------------------------------------------------------------------------
  subroutine samc_build_full_dmo_unrel(nish, nash, norb, iorb, iash)
    integer, intent(in) :: nish(8), nash(8), norb(8), iorb(8), iash(8)
    integer :: ist, isym, i, j, p_i, q_j

    sa_dmo_unrel = 0.0d0
    do ist = 1, sa_nstates
      do isym = 1, sa_nsym
        do i = 1, nish(isym)
          p_i = iorb(isym) + i
          sa_dmo_unrel(p_i, p_i, ist) = 2.0d0
        end do
        do j = 1, nash(isym)
          q_j = iorb(isym) + nish(isym) + j
          do i = 1, nash(isym)
            p_i = iorb(isym) + nish(isym) + i
            sa_dmo_unrel(p_i, q_j, ist) = &
              sa_udv_state(iash(isym) + i, iash(isym) + j, ist)
          end do
        end do
      end do
    end do
  end subroutine samc_build_full_dmo_unrel

  !---------------------------------------------------------------------------
  ! Main SIRIUS Multi-Symmetry / Multi-Spin SA-MCSCF Optimizer Driver
  !---------------------------------------------------------------------------
  subroutine siropt_samcscf(wrk, lfree, iconv)
    integer, intent(in)    :: lfree
    real(8), intent(inout) :: wrk(lfree)
    integer, intent(out)   :: iconv

    integer :: n2orbx, nnbasx, n2basx, n2ashx, nssht, maxmac, imccno
    integer :: lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: thrmc, e_prev, depred, de_act, ratio, trust_rad, damping, stplen
    real(8) :: dnrm2
    integer :: igrp, ir, ist, itmac, itback, n_lin, n_lin_tot
    integer :: nconf_g, ncdet_g, lcindx_g
    real(8), allocatable :: cmo_trial(:), xkap(:), cidiag_ref(:)

    call samc_get_orb_dims(sa_nsym, sa_norbt, sa_nbast, sa_ncmot, &
                           sa_nisht, sa_nasht, sa_nocct, nssht, &
                           sa_nactel, sa_mctype, sa_nwopt, sa_nwoph, &
                           sa_nnorbt, nnbasx, n2orbx, sa_nnashx, n2ashx, &
                           nnbasx, n2basx, sa_potnuc, thrmc, maxmac, &
                           imccno, lupri, luw4, lusifc, &
                           nish, nash, nocc, nssh, norb, nbas, &
                           iorb, ibas, icmo, iiorb, iash, &
                           isx, isw, ismo, jwop, muld2h, rep)

    call samcscf_free_arrays()
    samc_active = .true.
    iconv = 0

    ! Query CI dimensions for each SA group
    sa_max_nconf  = 1
    sa_max_ndet   = 1
    sa_max_lcindx = 1
    sa_nstates    = 0
    do igrp = 1, nsagrp
      call samc_query_group_dim(isasym(igrp), isaspin(igrp), &
                                nconf_g, ncdet_g, lcindx_g, wrk, lfree)
      sa_grp_nconf(igrp)  = nconf_g
      sa_grp_ndet(igrp)   = ncdet_g
      sa_grp_lcindx(igrp) = lcindx_g
      sa_max_nconf  = max(sa_max_nconf, nconf_g)
      sa_max_ndet   = max(sa_max_ndet, ncdet_g)
      sa_max_lcindx = max(sa_max_lcindx, lcindx_g)
      do ir = 1, nsaroot(igrp)
        sa_nstates = sa_nstates + 1
        sa_state_grp(sa_nstates)   = igrp
        sa_state_root(sa_nstates)  = ir
        sa_state_sym(sa_nstates)   = isasym(igrp)
        sa_state_spin(sa_nstates)  = isaspin(igrp)
        sa_state_nconf(sa_nstates) = nconf_g
        sa_state_ndet(sa_nstates)  = ncdet_g
        sa_state_w(sa_nstates)     = sa_weight(ir, igrp)
      end do
    end do

    ! Allocate SA state arrays
    allocate(sa_cmo(max(4, sa_ncmot)))
    allocate(sa_natocc(max(4, sa_norbt)))
    allocate(sa_dv_avg(max(4, sa_nnashx)))
    allocate(sa_pv_avg(max(1, sa_nnashx), max(1, sa_nnashx)))
    allocate(sa_fc(max(4, sa_nnorbt)))
    allocate(sa_fv(max(4, sa_nnorbt)))
    allocate(sa_fq(max(1, sa_norbt), max(1, sa_nasht)))
    allocate(sa_fcac(max(4, sa_nnashx)))
    allocate(sa_h2ac(max(1, sa_nnashx), max(1, sa_nnashx)))
    allocate(sa_ordiag(max(4, sa_nwopt)))
    allocate(sa_gorb_avg(max(4, sa_nwoph)))
    allocate(sa_grp_indxci(sa_max_lcindx, nsagrp))
    allocate(sa_csf_vec(sa_max_nconf, sa_nstates))
    allocate(sa_det_vec(sa_max_ndet, sa_nstates))
    allocate(sa_dv_state(max(1, sa_nnashx), sa_nstates))
    allocate(sa_pv_state(max(1, sa_nnashx), max(1, sa_nnashx), sa_nstates))
    allocate(sa_udv_state(max(1, sa_nasht), max(1, sa_nasht), sa_nstates))
    allocate(sa_dmo_unrel(max(1, sa_norbt), max(1, sa_norbt), sa_nstates))
    allocate(sa_p2_chem(max(1, sa_nasht), max(1, sa_nasht), &
                        max(1, sa_nasht), max(1, sa_nasht), sa_nstates))
    allocate(sa_gorb_state(max(4, sa_nwoph), sa_nstates))
    allocate(sa_grp_has_full_ci(nsagrp))
    allocate(sa_grp_ci_evals(min(MAX_EXACT_CI, sa_max_nconf), nsagrp))
    allocate(sa_grp_ci_evecs(min(MAX_EXACT_CI, sa_max_nconf), &
                             min(MAX_EXACT_CI, sa_max_nconf), nsagrp))

    sa_cmo = 0.0d0
    sa_natocc = 0.0d0
    sa_csf_vec = 0.0d0
    sa_det_vec = 0.0d0
    sa_grp_indxci = 0.0d0
    sa_grp_has_full_ci = .false.

    ! Populate INDXCI for every group
    do igrp = 1, nsagrp
      call samc_activate_group(isasym(igrp), isaspin(igrp), .false., &
                               nconf_g, ncdet_g, lcindx_g, &
                               sa_grp_indxci(1, igrp), wrk, lfree)
    end do

    ! Read starting orbitals
    call samc_read_init_cmo(sa_cmo)

    write(lupri, '(//A/A)') &
      ' ====================================================================', &
      '   SIRIUS Multi-Symmetry / Multi-Spin SA-MCSCF Optimization Driver'
    write(lupri, '(A,I4,A,I4,A,I6,A,1P,D10.2/A)') &
      '   Groups:', nsagrp, '   Total roots:', sa_nstates, &
      '   Orbital rotations:', sa_nwopt, '   Threshold:', thrmc, &
      ' ===================================================================='

    allocate(cmo_trial(max(4, sa_ncmot)), xkap(max(4, sa_nwopt)))
    trust_rad = 0.50d0
    damping   = 0.0d0
    n_lin_tot = 0
    sa_ci_resolvent_unconv = 0

    ! Initial evaluation at macro-iteration 1
    call samc_transform_ints(3, sa_cmo, wrk, lfree)
    call samc_evaluate_all_at_cmo(sa_cmo, .true., wrk, lfree, lupri)

    do itmac = 1, max(1, maxmac)
      write(lupri, '(/A,I4,A,F22.12,A,1P,D13.5)') &
        ' --- SA-MCSCF Macro', itmac, ' :  E_SA =', sa_e_avg, &
        '   ||g_orb^SA|| =', sa_grdnrm
      do ist = 1, sa_nstates
        write(lupri, '(A,I3,A,I2,A,A3,A,I2,A,F9.5,A,F20.12)') &
          '     State', ist, ' (sym=', sa_state_sym(ist), ' ', &
          rep(sa_state_sym(ist) - 1), ', 2S+1=', sa_state_spin(ist), &
          ', w=', sa_state_w(ist), ') :  E =', sa_state_etot(ist)
      end do

      if (sa_grdnrm <= thrmc) then
        iconv = 1
        exit
      end if
      if (itmac >= maxmac .or. sa_nwopt == 0) exit

      e_prev = sa_e_avg
      damping = 0.0d0
      if (sa_grdnrm > 5.0d-2) damping = 0.05d0

      do itback = 0, 8
        call samc_solve_orbital_step(sa_cmo, damping, trust_rad, xkap, &
                                     depred, n_lin, wrk, lfree)
        n_lin_tot = n_lin_tot + n_lin
        stplen = dnrm2(sa_nwopt, xkap, 1)

        cmo_trial(1:sa_ncmot) = sa_cmo(1:sa_ncmot)
        call samc_activate_group(isasym(1), isaspin(1), .false., &
                                 nconf_g, ncdet_g, lcindx_g, &
                                 sa_grp_indxci(1, 1), wrk, lfree)
        call samc_rotate_mos(xkap, cmo_trial, wrk, lfree)
        call samc_transform_ints(3, cmo_trial, wrk, lfree)
        call samc_evaluate_all_at_cmo(cmo_trial, .true., wrk, lfree, lupri)

        de_act = sa_e_avg - e_prev
        if (abs(depred) > 1.0d-16) then
          ratio = de_act / depred
        else
          ratio = 1.0d0
        end if

        if (de_act <= 1.0d-11 .or. sa_grdnrm <= thrmc) then
          ! Accept orbital step
          sa_cmo(1:sa_ncmot) = cmo_trial(1:sa_ncmot)
          if (ratio > 0.75d0 .and. abs(stplen - trust_rad) < 1.0d-3) then
            trust_rad = min(0.70d0, 1.5d0 * trust_rad)
          else if (ratio < 0.25d0) then
            trust_rad = max(0.02d0, 0.5d0 * trust_rad)
          end if
          exit
        else
          ! Step increased E_SA: shrink trust radius, increase damping, restore state
          trust_rad = max(1.0d-4, 0.5d0 * min(trust_rad, stplen))
          damping   = max(0.10d0, 3.0d0 * damping + 0.10d0)
          if (itback == 8) then
            ! Restore previous CMO cleanly
            call samc_transform_ints(3, sa_cmo, wrk, lfree)
            call samc_evaluate_all_at_cmo(sa_cmo, .true., wrk, lfree, lupri)
          end if
        end if
      end do
    end do

    ! Transform converged orbitals to canonical / SA Natural Orbitals if requested
    if (iconv == 1 .and. imccno >= 0) then
      call samc_canonicalize_mos(sa_cmo, nish, nash, nssh, norb, nbas, icmo, &
                                 iiorb, iash, sa_natocc, wrk, lfree)
      sa_csf_vec = 0.0d0
      call samc_transform_ints(3, sa_cmo, wrk, lfree)
      call samc_evaluate_all_at_cmo(sa_cmo, .true., wrk, lfree, lupri)
    else
      ! Still populate sa_natocc from diagonal of UDV_SA
      call samc_fill_diag_occ(nish, nash, norb, iash, sa_natocc)
    end if

    call samc_build_full_dmo_unrel(nish, nash, norb, iorb, iash)

    ! Print final SA-MCSCF summary table
    write(lupri, '(/A)') &
      ' ===================================================================='
    if (iconv == 1) then
      write(lupri, '(A,I4,A,I5,A)') &
        '@  SA-MCSCF converged in', itmac, ' macro iterations (', &
        n_lin_tot, ' Hessian-vector products).'
    else
      write(lupri, '(A,I4,A)') &
        '@  WARNING: SA-MCSCF did NOT converge in', maxmac, ' macro iterations!'
    end if
    if (sa_ci_resolvent_unconv > 0) then
      write(lupri, '(A,I8,A/A)') '@  WARNING:', sa_ci_resolvent_unconv, &
        ' iterative CI resolvent solves ended with a relative residual above 1.0D-06;', &
        '@           the CI-relaxed orbital Hessian-vector products are not fully converged.'
    end if
    write(lupri, '(A,F22.12)') '@  Final State-Averaged MCSCF energy :', sa_e_avg
    write(lupri, '(A,1P,D18.8)') '@  Final SA orbital gradient norm    :', sa_grdnrm
    write(lupri, '(/A)') &
      '@  State   Group   Sym   Irrep   2S+1     Weight        Total Energy (au)      Excitation (eV)'
    do ist = 1, sa_nstates
      write(lupri, '(A,I5,I8,I6,5X,A3,I7,F11.6,F24.12,F16.6)') &
        '@', ist, sa_state_grp(ist), sa_state_sym(ist), &
        rep(sa_state_sym(ist) - 1), sa_state_spin(ist), sa_state_w(ist), &
        sa_state_etot(ist), (sa_state_etot(ist) - sa_state_etot(1)) * 27.211386245988d0
    end do
    write(lupri, '(A/)') &
      ' ===================================================================='

    ! Save standard Dalton files (SIRIUS.RST, LUIT2, SIRIFC) using Group 1 reference
    call samc_activate_group(isasym(1), isaspin(1), .false., &
                             nconf_g, ncdet_g, lcindx_g, &
                             sa_grp_indxci(1, 1), wrk, lfree)
    allocate(cidiag_ref(max(4, nconf_g)))
    cidiag_ref = 0.0d0
    if (nconf_g > 1) then
      call samc_cidiag(isasym(1), sa_fcac, sa_h2ac, sa_grp_indxci(1, 1), &
                       cidiag_ref, wrk, lfree)
    else
      cidiag_ref(1) = sa_state_eact(1)
    end if

    block
      integer :: myrank_mpi, nprocs_mpi
      call samc_get_mpi_info(myrank_mpi, nprocs_mpi)
      if (myrank_mpi == 0) then
        call samc_save_final_files(isasym(1), isaspin(1), 1, &
                                   sa_e_avg, sa_emy, sa_e_avg - sa_potnuc - sa_emy, &
                                   sa_grdnrm, itmac, sa_cmo, sa_csf_vec(1, 1), &
                                   nconf_g, cidiag_ref, sa_ordiag, sa_natocc, &
                                   sa_dv_avg, sa_pv_avg, sa_fc, sa_fv, sa_fq, &
                                   sa_fcac, sa_h2ac, sa_gorb_avg, &
                                   sa_grp_indxci(1, 1), wrk, lfree)
      end if
    end block

    deallocate(cmo_trial, xkap, cidiag_ref)
  end subroutine siropt_samcscf

  subroutine samc_fill_diag_occ(nish, nash, norb, iash, natocc_out)
    integer, intent(in)  :: nish(8), nash(8), norb(8), iash(8)
    real(8), intent(out) :: natocc_out(*)
    integer :: isym, i, p_idx
    real(8) :: udv_avg(max(1, sa_nasht), max(1, sa_nasht))

    natocc_out(1:sa_norbt) = 0.0d0
    if (sa_nasht > 0) call dsptsi(sa_nasht, sa_dv_avg, udv_avg)
    p_idx = 0
    do isym = 1, sa_nsym
      do i = 1, nish(isym)
        natocc_out(p_idx + i) = 2.0d0
      end do
      do i = 1, nash(isym)
        natocc_out(p_idx + nish(isym) + i) = udv_avg(iash(isym) + i, iash(isym) + i)
      end do
      p_idx = p_idx + norb(isym)
    end do
  end subroutine samc_fill_diag_occ

  !---------------------------------------------------------------------------
  ! Write / Read labeled "SAMCSCF " record on LUSIFC (SIRIFC)
  !---------------------------------------------------------------------------
  subroutine samcscf_write_sirifc(lusifc, lab123)
    integer, intent(in)          :: lusifc
    character(len=8), intent(in) :: lab123(3)
    integer :: ist, igrp, nconf_g, ncdet_g

    if (.not. samc_active .or. sa_nstates <= 0) return

    write(lusifc) lab123(1), lab123(2), lab123(3), 'SAMCSCF '
    write(lusifc) nsagrp, sa_nstates, sa_nsym, sa_norbt, sa_nbast, sa_ncmot, &
                  sa_nisht, sa_nasht, sa_nocct, sa_nactel, sa_mctype, &
                  sa_nwopt, sa_nwoph, sa_nnorbt, sa_nnashx, &
                  sa_max_nconf, sa_max_ndet, sa_max_lcindx
    write(lusifc) sa_potnuc, sa_emy, sa_e_avg, sa_grdnrm
    write(lusifc) isasym(1:nsagrp), isaspin(1:nsagrp), nsaroot(1:nsagrp), &
                  sa_grp_nconf(1:nsagrp), sa_grp_ndet(1:nsagrp), &
                  sa_grp_lcindx(1:nsagrp)
    write(lusifc) sa_state_grp(1:sa_nstates), sa_state_root(1:sa_nstates), &
                  sa_state_sym(1:sa_nstates), sa_state_spin(1:sa_nstates), &
                  sa_state_nconf(1:sa_nstates), sa_state_ndet(1:sa_nstates), &
                  sa_state_w(1:sa_nstates), sa_state_etot(1:sa_nstates), &
                  sa_state_eact(1:sa_nstates)
    write(lusifc) sa_cmo(1:max(4, sa_ncmot)), sa_natocc(1:max(4, sa_norbt))
    write(lusifc) sa_dv_avg(1:max(4, sa_nnashx)), sa_pv_avg, &
                  sa_fc(1:max(4, sa_nnorbt)), sa_fv(1:max(4, sa_nnorbt)), &
                  sa_fq, sa_fcac(1:max(4, sa_nnashx)), sa_h2ac, &
                  sa_ordiag(1:max(4, sa_nwopt)), sa_gorb_avg(1:max(4, sa_nwoph))
    do igrp = 1, nsagrp
      write(lusifc) sa_grp_indxci(1:sa_grp_lcindx(igrp), igrp)
    end do
    do ist = 1, sa_nstates
      nconf_g = sa_state_nconf(ist)
      ncdet_g = sa_state_ndet(ist)
      write(lusifc) sa_csf_vec(1:nconf_g, ist), sa_det_vec(1:ncdet_g, ist), &
                    sa_dv_state(:, ist), sa_pv_state(:, :, ist), &
                    sa_udv_state(:, :, ist), sa_dmo_unrel(:, :, ist), &
                    sa_p2_chem(:, :, :, :, ist), &
                    sa_gorb_state(1:max(4, sa_nwoph), ist)
    end do
  end subroutine samcscf_write_sirifc

  subroutine samcscf_read_sirifc(lusifc, found)
    integer, intent(in)  :: lusifc
    logical, intent(out) :: found
    logical, external    :: fndlab
    integer :: ist, igrp, nconf_g, ncdet_g

    found = .false.
    if (samc_active .and. sa_nstates > 0) then
      found = .true.
      return
    end if
    if (lusifc <= 0) return

    rewind(lusifc)
    if (.not. fndlab('SAMCSCF ', lusifc)) return

    call samcscf_free_arrays()
    read(lusifc) nsagrp, sa_nstates, sa_nsym, sa_norbt, sa_nbast, sa_ncmot, &
                 sa_nisht, sa_nasht, sa_nocct, sa_nactel, sa_mctype, &
                 sa_nwopt, sa_nwoph, sa_nnorbt, sa_nnashx, &
                 sa_max_nconf, sa_max_ndet, sa_max_lcindx
    read(lusifc) sa_potnuc, sa_emy, sa_e_avg, sa_grdnrm
    read(lusifc) isasym(1:nsagrp), isaspin(1:nsagrp), nsaroot(1:nsagrp), &
                 sa_grp_nconf(1:nsagrp), sa_grp_ndet(1:nsagrp), &
                 sa_grp_lcindx(1:nsagrp)
    read(lusifc) sa_state_grp(1:sa_nstates), sa_state_root(1:sa_nstates), &
                 sa_state_sym(1:sa_nstates), sa_state_spin(1:sa_nstates), &
                 sa_state_nconf(1:sa_nstates), sa_state_ndet(1:sa_nstates), &
                 sa_state_w(1:sa_nstates), sa_state_etot(1:sa_nstates), &
                 sa_state_eact(1:sa_nstates)

    allocate(sa_cmo(max(4, sa_ncmot)))
    allocate(sa_natocc(max(4, sa_norbt)))
    allocate(sa_dv_avg(max(4, sa_nnashx)))
    allocate(sa_pv_avg(max(1, sa_nnashx), max(1, sa_nnashx)))
    allocate(sa_fc(max(4, sa_nnorbt)))
    allocate(sa_fv(max(4, sa_nnorbt)))
    allocate(sa_fq(max(1, sa_norbt), max(1, sa_nasht)))
    allocate(sa_fcac(max(4, sa_nnashx)))
    allocate(sa_h2ac(max(1, sa_nnashx), max(1, sa_nnashx)))
    allocate(sa_ordiag(max(4, sa_nwopt)))
    allocate(sa_gorb_avg(max(4, sa_nwoph)))
    allocate(sa_grp_indxci(sa_max_lcindx, nsagrp))
    allocate(sa_csf_vec(sa_max_nconf, sa_nstates))
    allocate(sa_det_vec(sa_max_ndet, sa_nstates))
    allocate(sa_dv_state(max(1, sa_nnashx), sa_nstates))
    allocate(sa_pv_state(max(1, sa_nnashx), max(1, sa_nnashx), sa_nstates))
    allocate(sa_udv_state(max(1, sa_nasht), max(1, sa_nasht), sa_nstates))
    allocate(sa_dmo_unrel(max(1, sa_norbt), max(1, sa_norbt), sa_nstates))
    allocate(sa_p2_chem(max(1, sa_nasht), max(1, sa_nasht), &
                        max(1, sa_nasht), max(1, sa_nasht), sa_nstates))
    allocate(sa_gorb_state(max(4, sa_nwoph), sa_nstates))
    allocate(sa_grp_has_full_ci(nsagrp))
    sa_grp_has_full_ci = .false.

    read(lusifc) sa_cmo(1:max(4, sa_ncmot)), sa_natocc(1:max(4, sa_norbt))
    read(lusifc) sa_dv_avg(1:max(4, sa_nnashx)), sa_pv_avg, &
                 sa_fc(1:max(4, sa_nnorbt)), sa_fv(1:max(4, sa_nnorbt)), &
                 sa_fq, sa_fcac(1:max(4, sa_nnashx)), sa_h2ac, &
                 sa_ordiag(1:max(4, sa_nwopt)), sa_gorb_avg(1:max(4, sa_nwoph))
    do igrp = 1, nsagrp
      read(lusifc) sa_grp_indxci(1:sa_grp_lcindx(igrp), igrp)
    end do
    do ist = 1, sa_nstates
      nconf_g = sa_state_nconf(ist)
      ncdet_g = sa_state_ndet(ist)
      read(lusifc) sa_csf_vec(1:nconf_g, ist), sa_det_vec(1:ncdet_g, ist), &
                   sa_dv_state(:, ist), sa_pv_state(:, :, ist), &
                   sa_udv_state(:, :, ist), sa_dmo_unrel(:, :, ist), &
                   sa_p2_chem(:, :, :, :, ist), &
                   sa_gorb_state(1:max(4, sa_nwoph), ist)
    end do

    samc_active = .true.
    found = .true.
  end subroutine samcscf_read_sirifc

end module sir_samcscf
