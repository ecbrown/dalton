!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  RESPONSE Coupled-Perturbed Quaternion (KR/KU) Z-Vector Relaxed 1-RDMs &
!  Relativistic Spinor State-Interaction Properties for KR-SA-GASSCF (.KRRSP).
!
module rsp_krgasscf
  use sir_krgasscf
  implicit none
  private

  integer, parameter :: MAX_KR_SIME = 8192

  logical, public :: lkrrsp       = .false.
  integer, public :: krroot_targ  = 1
  logical, public :: krrsp_ready  = .false.

  ! Relaxed spinor 1-RDMs D^{(I,rel)} (kr_nspinor x kr_nspinor x kr_nroots)
  complex(8), allocatable, public :: krrsp_dspinor_rel(:,:,:)
  real(8),    allocatable, public :: krrsp_dip_unrel(:,:)     ! (3, kr_nroots)
  real(8),    allocatable, public :: krrsp_dip_rel(:,:)       ! (3, kr_nroots)
  real(8),    allocatable, public :: krrsp_zeem_diag(:,:)     ! (3, kr_nroots) <L + g_e S>

  ! Spinor state-to-state transition 1-RDMs Gamma^{IJ}_{pq} = <Psi_I | a^+_p a_q | Psi_J>
  integer, public :: krrsp_ntdm = 0
  integer,    allocatable, public :: krrsp_tdm_bra(:)
  integer,    allocatable, public :: krrsp_tdm_ket(:)
  complex(8), allocatable, public :: krrsp_tdm_spinor(:,:,:)

  ! State-interaction matrix elements (real Re/abs magnitudes & norms for WFX SIME)
  integer, public :: krrsp_nsime = 0
  integer,           allocatable, public :: krrsp_sime_bra(:)
  integer,           allocatable, public :: krrsp_sime_ket(:)
  character(len=20), allocatable, public :: krrsp_sime_op(:)
  real(8),           allocatable, public :: krrsp_sime_val(:,:) ! (4, krrsp_nsime)

  public :: krrsp_reset_job
  public :: krrsp_set_root
  public :: krrsp_drv

contains

  subroutine krrsp_reset_job()
    lkrrsp      = .false.
    krroot_targ = 1
    call krrsp_free_arrays()
  end subroutine krrsp_reset_job

  subroutine krrsp_free_arrays()
    krrsp_ready = .false.
    krrsp_ntdm  = 0
    krrsp_nsime = 0
    if (allocated(krrsp_dspinor_rel)) deallocate(krrsp_dspinor_rel)
    if (allocated(krrsp_dip_unrel))   deallocate(krrsp_dip_unrel)
    if (allocated(krrsp_dip_rel))     deallocate(krrsp_dip_rel)
    if (allocated(krrsp_zeem_diag))   deallocate(krrsp_zeem_diag)
    if (allocated(krrsp_tdm_bra))     deallocate(krrsp_tdm_bra)
    if (allocated(krrsp_tdm_ket))     deallocate(krrsp_tdm_ket)
    if (allocated(krrsp_tdm_spinor))  deallocate(krrsp_tdm_spinor)
    if (allocated(krrsp_sime_bra))    deallocate(krrsp_sime_bra)
    if (allocated(krrsp_sime_ket))    deallocate(krrsp_sime_ket)
    if (allocated(krrsp_sime_op))     deallocate(krrsp_sime_op)
    if (allocated(krrsp_sime_val))    deallocate(krrsp_sime_val)
  end subroutine krrsp_free_arrays

  subroutine krrsp_set_root(lucmd)
    integer, intent(in) :: lucmd
    read(lucmd, *) krroot_targ
  end subroutine krrsp_set_root

  subroutine push_kr_sime(ibra, iket, op_lbl, c_x, c_y, c_z)
    integer,          intent(in) :: ibra, iket
    character(len=*), intent(in) :: op_lbl
    complex(8),       intent(in) :: c_x, c_y, c_z
    real(8) :: fn
    integer :: ncap
    integer,           allocatable :: ibuf(:)
    character(len=20), allocatable :: cbuf(:)
    real(8),           allocatable :: rbuf(:,:)

    ! Grow the storage instead of dropping matrix elements (the .wfx file and
    ! **AIM get all of them)
    if (krrsp_nsime >= size(krrsp_sime_bra)) then
      ncap = 2 * size(krrsp_sime_bra)
      allocate(ibuf(ncap)); ibuf(1:krrsp_nsime) = krrsp_sime_bra(1:krrsp_nsime)
      call move_alloc(ibuf, krrsp_sime_bra)
      allocate(ibuf(ncap)); ibuf(1:krrsp_nsime) = krrsp_sime_ket(1:krrsp_nsime)
      call move_alloc(ibuf, krrsp_sime_ket)
      allocate(cbuf(ncap)); cbuf(1:krrsp_nsime) = krrsp_sime_op(1:krrsp_nsime)
      call move_alloc(cbuf, krrsp_sime_op)
      allocate(rbuf(4, ncap)); rbuf(:, 1:krrsp_nsime) = krrsp_sime_val(:, 1:krrsp_nsime)
      call move_alloc(rbuf, krrsp_sime_val)
    end if
    fn = sqrt(abs(c_x)**2 + abs(c_y)**2 + abs(c_z)**2)
    krrsp_nsime = krrsp_nsime + 1
    krrsp_sime_bra(krrsp_nsime)   = ibra
    krrsp_sime_ket(krrsp_nsime)   = iket
    krrsp_sime_op(krrsp_nsime)    = trim(op_lbl)
    ! Store signed real parts (or signed magnitudes if purely imaginary off-diagonal)
    ! and exact Hermitian Frobenius norm sqrt(|Vx|^2 + |Vy|^2 + |Vz|^2) in slot 4!
    krrsp_sime_val(1, krrsp_nsime) = dble(c_x)
    krrsp_sime_val(2, krrsp_nsime) = dble(c_y)
    krrsp_sime_val(3, krrsp_nsime) = dble(c_z)
    krrsp_sime_val(4, krrsp_nsime) = fn
  end subroutine push_kr_sime

  !---------------------------------------------------------------------------
  ! Main Coupled-Perturbed Quaternion Z-Vector & State-Interaction Driver
  !---------------------------------------------------------------------------
  subroutine krrsp_drv(wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(inout) :: wrk(lfree)

    integer :: nsym, norbt, nbast, ncmot, nisht, nasht, nocct, nssht, nactel_d, mctype_d
    integer :: nwopt_d, nwoph_d, nnorbt, nnorbx, n2orbx, nnashx, n2ashx
    integer :: nnbasx, n2basx, maxmac, imccno, lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: potnuc_d, thrmc, efld(32), dipnuc(3)
    character(len=8) :: lfld(32)
    integer :: nfld
    logical :: found_kr

    integer :: nw, nin_sp, off_a, n_occ_sp, rank_svd, lwork_svd, info, n_zvec_bad
    integer :: ir, jr, m_st, a, b, i, p, q, r, s, ic
    real(8) :: dnrm2, dznrm2, r_zvec, tr_rel, max_w_err, de_ij, f_osc
    complex(8) :: cx, cy, cz, lx, ly, lz, sx, sy, sz

    real(8),    allocatable :: h_sa(:,:), h_copy(:,:), rhs_all(:,:), s_vals(:)
    real(8),    allocatable :: work_svd(:), res_vec(:)
    integer,    allocatable :: iwork_svd(:)
    complex(8), allocatable :: d_sa(:,:), d_sum(:,:), k_lam(:,:), comm_kd(:,:)
    complex(8), allocatable :: h1_k(:,:), g2_k(:,:,:,:), fc1_act(:,:), g2_1_act(:,:,:,:)
    complex(8), allocatable :: sig1(:), zc(:), rdm_tmp(:,:), tdm_full(:,:)
    complex(8), allocatable :: dip_sp(:,:,:), ang_sp(:,:,:), spin_sp(:,:,:), zeem_sp(:,:,:)

    call samc_get_orb_dims(nsym, norbt, nbast, ncmot, &
                           nisht, nasht, nocct, nssht, &
                           nactel_d, mctype_d, nwopt_d, nwoph_d, &
                           nnorbt, nnorbx, n2orbx, nnashx, n2ashx, &
                           nnbasx, n2basx, potnuc_d, thrmc, maxmac, &
                           imccno, lupri, luw4, lusifc, &
                           nish, nash, nocc, nssh, norb, nbas, &
                           iorb, ibas, icmo, iiorb, iash, &
                           isx, isw, ismo, jwop, muld2h, rep)

    call krgasscf_read_sirifc(lusifc, found_kr)
    if (.not. found_kr .or. .not. kr_active) then
      write(lupri, '(/A)') ' .KRRSP ERROR: no KRGASSCF wave function found on SIRIFC!'
      call quit('.KRRSP ERROR: missing KRGASSCF record on SIRIFC')
    end if

    call krrsp_free_arrays()
    call samc_get_efield_info(nfld, efld, lfld, dipnuc)

    ! Target root of .KRTARG (or the deprecated .KRROOT) in **RESPONSE
    if (krroot_targ < 1 .or. krroot_targ > kr_nroots) then
      write(lupri, '(/A,I6,A,I4,A)') ' .KRTARG ERROR: target root', krroot_targ, &
        ' is outside the', kr_nroots, ' roots of the KR-SA-GASSCF state average.'
      call quit('.KRTARG: target root out of range')
    end if

    write(lupri, '(//A/A/A)') &
      ' ====================================================================', &
      '   RESPONSE 2c Kramers Quaternion Z-Vector & State-Interaction (.KRRSP)', &
      ' ===================================================================='
    ! The Z-vector equations assume a stationary (converged) wave function
    if (kr_grdnrm > thrmc) then
      write(lupri, '(/A,1P,D10.3,A,D10.3,A/A)') &
        '@  WARNING: the KR-SA-GASSCF wave function is not converged (||g_orb^SA|| =', &
        kr_grdnrm, ' >', thrmc, ');', &
        '@           the Z-vector relaxed densities below are not reliable.'
    end if
    kr_ci_resolvent_unconv = 0

    nw       = kr_norb_param
    nin_sp   = 2 * kr_ninact
    off_a    = nin_sp
    n_occ_sp = nin_sp + kr_nact_sp

    ! Build spinor property matrices in the converged spinor basis U_spinor:
    !   dip_sp  = +r_el (so total dipole = dipnuc - Tr(D^T dip_sp) = dipnuc - sum_{pq} dip_sp(p,q) D(p,q))
    !   ang_sp  = +i * ANGMOM = L
    !   spin_sp = 1/2 * sigma = S
    !   zeem_sp = L + g_e * S
    allocate(dip_sp(kr_nspinor, kr_nspinor, 3), &
             ang_sp(kr_nspinor, kr_nspinor, 3), &
             spin_sp(kr_nspinor, kr_nspinor, 3), &
             zeem_sp(kr_nspinor, kr_nspinor, 3))
    dip_sp  = dcmplx(0.0d0, 0.0d0)
    ang_sp  = dcmplx(0.0d0, 0.0d0)
    spin_sp = dcmplx(0.0d0, 0.0d0)

    do ic = 1, 3
      do b = 1, kr_norbt
        do a = 1, kr_norbt
          dip_sp(2*a-1, 2*b-1, ic) = dcmplx(kr_dip_0(a, b, ic), 0.0d0)
          dip_sp(2*a,   2*b,   ic) = dcmplx(kr_dip_0(a, b, ic), 0.0d0)
          ang_sp(2*a-1, 2*b-1, ic) = dcmplx(0.0d0, kr_ang_0(a, b, ic))
          ang_sp(2*a,   2*b,   ic) = dcmplx(0.0d0, kr_ang_0(a, b, ic))
        end do
      end do
      dip_sp(:, :, ic) = matmul(conjg(transpose(kr_u_spinor)), &
                                matmul(dip_sp(:, :, ic), kr_u_spinor))
      ang_sp(:, :, ic) = matmul(conjg(transpose(kr_u_spinor)), &
                                matmul(ang_sp(:, :, ic), kr_u_spinor))
    end do

    do a = 1, kr_norbt
      ! S_x = 1/2 sigma_x
      spin_sp(2*a-1, 2*a,   1) = dcmplx(0.5d0, 0.0d0)
      spin_sp(2*a,   2*a-1, 1) = dcmplx(0.5d0, 0.0d0)
      ! S_y = 1/2 sigma_y
      spin_sp(2*a-1, 2*a,   2) = dcmplx(0.0d0, -0.5d0)
      spin_sp(2*a,   2*a-1, 2) = dcmplx(0.0d0, +0.5d0)
      ! S_z = 1/2 sigma_z
      spin_sp(2*a-1, 2*a-1, 3) = dcmplx(+0.5d0, 0.0d0)
      spin_sp(2*a,   2*a,   3) = dcmplx(-0.5d0, 0.0d0)
    end do
    do ic = 1, 3
      spin_sp(:, :, ic) = matmul(conjg(transpose(kr_u_spinor)), &
                                 matmul(spin_sp(:, :, ic), kr_u_spinor))
      zeem_sp(:, :, ic) = ang_sp(:, :, ic) + kr_g_elec * spin_sp(:, :, ic)
    end do

    !-------------------------------------------------------------------------
    ! 1. Coupled-Perturbed Quaternion Z-Vector Solver (SVD DGELSD pseudoinverse)
    !-------------------------------------------------------------------------
    allocate(krrsp_dspinor_rel(kr_nspinor, kr_nspinor, kr_nroots), &
             krrsp_dip_unrel(3, kr_nroots), &
             krrsp_dip_rel(3, kr_nroots), &
             krrsp_zeem_diag(3, kr_nroots), &
             d_sa(kr_nspinor, kr_nspinor), &
             d_sum(kr_nspinor, kr_nspinor))

    krrsp_dspinor_rel = kr_dspinor_unrel
    d_sa = dcmplx(0.0d0, 0.0d0)
    do ir = 1, kr_nroots
      d_sa = d_sa + kr_weights(ir) * kr_dspinor_unrel(:, :, ir)
    end do

    if (nw > 0) then
      block
        real(8) :: wk_opt(1)
        integer :: iwk_opt(1)
        real(8), allocatable :: d_sc(:)
        allocate(h_sa(nw, nw), h_copy(nw, nw), d_sc(nw), rhs_all(nw, kr_nroots), &
                 s_vals(nw), res_vec(nw))
        call kr_build_full_coupled_hessian(h_sa)
        do i = 1, nw
          d_sc(i) = sqrt(max(abs(h_sa(i, i)), 1.0d-6))
        end do
        do q = 1, nw
          do p = 1, nw
            h_copy(p, q) = h_sa(p, q) / (d_sc(p) * d_sc(q))
          end do
        end do
        do ir = 1, kr_nroots
          rhs_all(:, ir) = -kr_gorb_state(1:nw, ir) / d_sc(:)
        end do
        call dgelsd(nw, nw, kr_nroots, h_copy, nw, rhs_all, nw, s_vals, 1.0d-10, &
                    rank_svd, wk_opt, -1, iwk_opt, info)
        lwork_svd = max(8192, int(wk_opt(1)) + 512)
        allocate(work_svd(lwork_svd), iwork_svd(max(2048, iwk_opt(1) + 256)))
        do q = 1, nw
          do p = 1, nw
            h_copy(p, q) = h_sa(p, q) / (d_sc(p) * d_sc(q))
          end do
        end do
        do ir = 1, kr_nroots
          rhs_all(:, ir) = -kr_gorb_state(1:nw, ir) / d_sc(:)
        end do
        call dgelsd(nw, nw, kr_nroots, h_copy, nw, rhs_all, nw, s_vals, 1.0d-10, &
                    rank_svd, work_svd, lwork_svd, iwork_svd, info)
        if (info /= 0) call quit('krrsp_drv: DGELSD Z-vector solve failed')
        do ir = 1, kr_nroots
          rhs_all(:, ir) = rhs_all(:, ir) / d_sc(:)
        end do
        deallocate(d_sc)
        write(lupri, '(A,I5,A,I5)') &
          '@  Quaternion Z-Vector SVD rank:', rank_svd, ' /', nw
      end block
    end if

    write(lupri, '(/A)') &
      '@  Coupled Quaternion Z-Vector Relaxed Permanent Dipoles & Zeeman Moments (au):'
    write(lupri, '(A)') &
      '@  Root   ||g_orb^(I)||   ||Z_res||    mu_z(unrel)      mu_z(Z-vec)     <Lz+ge*Sz>     Tr(D_rel)'

    allocate(k_lam(kr_nspinor, kr_nspinor), &
             comm_kd(kr_nspinor, kr_nspinor), &
             h1_k(kr_nspinor, kr_nspinor), &
             g2_k(kr_nspinor, kr_nspinor, kr_nspinor, kr_nspinor), &
             fc1_act(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             g2_1_act(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                      max(1, kr_nact_sp), max(1, kr_nact_sp)), &
             sig1(max(1, kr_ndet)), zc(max(1, kr_ndet)), &
             rdm_tmp(max(1, kr_nact_sp), max(1, kr_nact_sp)))

    d_sum = dcmplx(0.0d0, 0.0d0)

    n_zvec_bad = 0
    do ir = 1, kr_nroots
      if (nw > 0) then
        res_vec = matmul(h_sa, rhs_all(:, ir)) + kr_gorb_state(1:nw, ir)
        r_zvec  = dnrm2(nw, res_vec, 1)
        if (r_zvec > 1.0d-6 * max(1.0d0, dnrm2(nw, kr_gorb_state(1, ir), 1))) then
          n_zvec_bad = n_zvec_bad + 1
        end if

        ! (a) Orbital multiplier commutator:
        !     d/dt|_{t=0} sum_{p,q} O(U exp(t K))_{p,q} D_SA(p,q)
        !       = sum_{p,q} O_{p,q} (D_SA * K^T - K^T * D_SA)_{p,q}
        !       = sum_{p,q} O_{p,q} (conjg(K) * D_SA - D_SA * conjg(K))_{p,q}   (since K^+ = -K)
        call kr_build_skew_k(rhs_all(1, ir), k_lam)
        comm_kd = matmul(conjg(k_lam), d_sa) - matmul(d_sa, conjg(k_lam))
        krrsp_dspinor_rel(:, :, ir) = krrsp_dspinor_rel(:, :, ir) + comm_kd

        ! (b) CI multiplier contribution across all weighted roots m_st
        if (kr_nact_sp > 0 .and. kr_ndet > 1) then
          h1_k = dcmplx(0.0d0, 0.0d0)
          g2_k = dcmplx(0.0d0, 0.0d0)
          block
            integer :: ia, ib
            complex(8) :: kv
            do ib = 1, kr_nspinor
              do ia = 1, kr_nspinor
                kv = k_lam(ia, ib)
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

          do m_st = 1, kr_nroots
            if (kr_weights(m_st) <= 1.0d-14) cycle
            call kr_ci_sigma_1body_2body(fc1_act, g2_1_act, kr_ci_vecs(1, m_st), sig1)
            call kr_solve_ci_resolvent(kr_state_eact(m_st), kr_ci_vecs(1, m_st), &
                                       sig1, -kr_weights(m_st), zc)
            if (dznrm2(kr_ndet, zc, 1) > 1.0d-15) then
              call kr_make_trans_rdm1_act(zc, kr_ci_vecs(1, m_st), rdm_tmp)
              do q = 1, kr_nact_sp
                do p = 1, kr_nact_sp
                  krrsp_dspinor_rel(off_a + p, off_a + q, ir) = &
                    krrsp_dspinor_rel(off_a + p, off_a + q, ir) + &
                    rdm_tmp(p, q) + conjg(rdm_tmp(q, p))
                end do
              end do
            end if
          end do
        end if
      else
        r_zvec = 0.0d0
      end if

      ! Enforce exact Hermiticity of D^{(I,rel)}_{p,q} = <a^+_p a_q>
      krrsp_dspinor_rel(:, :, ir) = 0.5d0 * (krrsp_dspinor_rel(:, :, ir) + &
                                             conjg(transpose(krrsp_dspinor_rel(:, :, ir))))
      tr_rel = 0.0d0
      do p = 1, kr_nspinor
        tr_rel = tr_rel + dble(krrsp_dspinor_rel(p, p, ir))
      end do
      d_sum = d_sum + kr_weights(ir) * krrsp_dspinor_rel(:, :, ir)

      do ic = 1, 3
        krrsp_dip_unrel(ic, ir) = dipnuc(ic) - &
          dble(sum(dip_sp(:, :, ic) * kr_dspinor_unrel(:, :, ir)))
        krrsp_dip_rel(ic, ir)   = dipnuc(ic) - &
          dble(sum(dip_sp(:, :, ic) * krrsp_dspinor_rel(:, :, ir)))
        krrsp_zeem_diag(ic, ir) = &
          dble(sum(zeem_sp(:, :, ic) * kr_dspinor_unrel(:, :, ir)))
      end do

      write(lupri, '(A,I5,2(1P,D14.4),0P,2F17.10,F15.8,F14.8)') &
        '@', ir, dnrm2(max(1, nw), kr_gorb_state(1, ir), 1), r_zvec, &
        krrsp_dip_unrel(3, ir), krrsp_dip_rel(3, ir), &
        krrsp_zeem_diag(3, ir), tr_rel
    end do

    if (n_zvec_bad > 0) then
      write(lupri, '(A,I4,A/A)') '@  WARNING: for', n_zvec_bad, &
        ' root(s) the Z-vector residual ||Z_res|| exceeds 1.0D-06 relative to ||g_orb^(I)||;', &
        '@           the Z-vector equations are not solved there (see the table above).'
    end if
    max_w_err = maxval(abs(d_sum - d_sa))
    write(lupri, '(A,1P,D14.5)') &
      '@  Quaternion Z-Vector ensemble check max|sum_I w_I D_rel^(I) - D_SA| =', max_w_err
    write(lupri, '(A,I3,A,3F16.10)') &
      '@  Target root (.KRTARG) =', krroot_targ, ' Z-vec relaxed dipole (x,y,z) =', &
      krrsp_dip_rel(1, krroot_targ), krrsp_dip_rel(2, krroot_targ), &
      krrsp_dip_rel(3, krroot_targ)
    if (kr_ci_resolvent_unconv > 0) then
      write(lupri, '(A,I8,A/A)') '@  WARNING:', kr_ci_resolvent_unconv, &
        ' iterative CI resolvent solves ended with a relative residual above 1.0D-06;', &
        '@           the CI multipliers of the Z-vector are not fully converged.'
    end if

    if (nw > 0) deallocate(h_sa, h_copy, rhs_all, s_vals, work_svd, iwork_svd, res_vec)
    deallocate(k_lam, comm_kd, h1_k, g2_k, fc1_act, g2_1_act, sig1, zc)

    !-------------------------------------------------------------------------
    ! 2. Relativistic State-to-State Transition Spinor 1-RDMs & Matrix Elements
    !-------------------------------------------------------------------------
    allocate(krrsp_tdm_bra(max(1, kr_nroots * kr_nroots)), &
             krrsp_tdm_ket(max(1, kr_nroots * kr_nroots)), &
             krrsp_tdm_spinor(kr_nspinor, kr_nspinor, max(1, kr_nroots * kr_nroots)), &
             krrsp_sime_bra(MAX_KR_SIME), krrsp_sime_ket(MAX_KR_SIME), &
             krrsp_sime_op(MAX_KR_SIME), krrsp_sime_val(4, MAX_KR_SIME), &
             tdm_full(kr_nspinor, kr_nspinor))

    ! Diagonal expectation values
    do ir = 1, kr_nroots
      call push_kr_sime(ir, ir, 'DIPLEN', &
                        dcmplx(krrsp_dip_rel(1, ir), 0.0d0), &
                        dcmplx(krrsp_dip_rel(2, ir), 0.0d0), &
                        dcmplx(krrsp_dip_rel(3, ir), 0.0d0))
      lx = sum(ang_sp(:, :, 1)  * kr_dspinor_unrel(:, :, ir))
      ly = sum(ang_sp(:, :, 2)  * kr_dspinor_unrel(:, :, ir))
      lz = sum(ang_sp(:, :, 3)  * kr_dspinor_unrel(:, :, ir))
      call push_kr_sime(ir, ir, 'ANGMOM', lx, ly, lz)

      sx = sum(spin_sp(:, :, 1) * kr_dspinor_unrel(:, :, ir))
      sy = sum(spin_sp(:, :, 2) * kr_dspinor_unrel(:, :, ir))
      sz = sum(spin_sp(:, :, 3) * kr_dspinor_unrel(:, :, ir))
      call push_kr_sime(ir, ir, 'SPIN_S', sx, sy, sz)

      call push_kr_sime(ir, ir, 'MAGZEEM', lx + kr_g_elec*sx, &
                        ly + kr_g_elec*sy, lz + kr_g_elec*sz)
    end do

    write(lupri, '(/A)') &
      '@  Spinor State-to-State Electric Dipole & Magnetic Zeeman Transitions (au):'
    write(lupri, '(A)') &
      '@   Bra  Ket     dE (au)        |mu_IJ|         f_osc        |<I|L+ge*S|J>|'

    do ir = 1, kr_nroots
      do jr = ir + 1, kr_nroots
        tdm_full = dcmplx(0.0d0, 0.0d0)
        if (kr_nact_sp > 0) then
          call kr_make_trans_rdm1_act(kr_ci_vecs(1, ir), kr_ci_vecs(1, jr), rdm_tmp)
          tdm_full(off_a + 1 : off_a + kr_nact_sp, off_a + 1 : off_a + kr_nact_sp) = rdm_tmp
        end if

        if (maxval(abs(tdm_full)) > 1.0d-13 .or. kr_nroots <= 14) then
          krrsp_ntdm = krrsp_ntdm + 1
          krrsp_tdm_bra(krrsp_ntdm) = ir
          krrsp_tdm_ket(krrsp_ntdm) = jr
          krrsp_tdm_spinor(:, :, krrsp_ntdm) = tdm_full
        end if

        cx = -sum(dip_sp(:, :, 1)  * tdm_full)
        cy = -sum(dip_sp(:, :, 2)  * tdm_full)
        cz = -sum(dip_sp(:, :, 3)  * tdm_full)
        call push_kr_sime(ir, jr, 'DIPLEN', cx, cy, cz)

        lx = sum(ang_sp(:, :, 1)   * tdm_full)
        ly = sum(ang_sp(:, :, 2)   * tdm_full)
        lz = sum(ang_sp(:, :, 3)   * tdm_full)
        call push_kr_sime(ir, jr, 'ANGMOM', lx, ly, lz)

        sx = sum(spin_sp(:, :, 1)  * tdm_full)
        sy = sum(spin_sp(:, :, 2)  * tdm_full)
        sz = sum(spin_sp(:, :, 3)  * tdm_full)
        call push_kr_sime(ir, jr, 'SPIN_S', sx, sy, sz)

        call push_kr_sime(ir, jr, 'MAGZEEM', lx + kr_g_elec*sx, &
                          ly + kr_g_elec*sy, lz + kr_g_elec*sz)

        de_ij = kr_state_etot(jr) - kr_state_etot(ir)
        f_osc = (2.0d0 / 3.0d0) * de_ij * (abs(cx)**2 + abs(cy)**2 + abs(cz)**2)
        if (sqrt(abs(cx)**2 + abs(cy)**2 + abs(cz)**2) > 1.0d-7 .or. &
            sqrt(abs(lx + kr_g_elec*sx)**2 + abs(ly + kr_g_elec*sy)**2 + &
                 abs(lz + kr_g_elec*sz)**2) > 1.0d-4) then
          write(lupri, '(A,2I5,F14.8,3(1P,D15.6))') &
            '@', ir, jr, de_ij, sqrt(abs(cx)**2 + abs(cy)**2 + abs(cz)**2), &
            f_osc, sqrt(abs(lx + kr_g_elec*sx)**2 + abs(ly + kr_g_elec*sy)**2 + &
                        abs(lz + kr_g_elec*sz)**2)
        end if
      end do
    end do

    write(lupri, '(A/)') &
      ' ===================================================================='

    krrsp_ready = .true.
    deallocate(d_sa, d_sum, rdm_tmp, tdm_full, dip_sp, ang_sp, spin_sp, zeem_sp)
  end subroutine krrsp_drv

end module rsp_krgasscf
