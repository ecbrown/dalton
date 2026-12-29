!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  Native Fortran External-Field AIM Topology / Basin Integrator &
!  AIM-WFX-3.0 / PGA-WFX-2.0 Expanded .wfx Writer (**AIM).
!
module dalton_aim_wfx
  use, intrinsic :: iso_c_binding
#ifdef VAR_AIM_DIRECT
  use aim_dalton_bridge
#endif
  use sir_samcscf
  use rsp_samcscf
  use sir_krgasscf
  use rsp_krgasscf
  use dalton_aim_terms
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  integer, parameter :: MAX_NUC_AIM  = 256
  integer, parameter :: MAX_PRIM_AIM = 8192
  integer, parameter :: MAX_BCP_AIM  = 256
  ! maxima at no nucleus named in a refusal
  integer, parameter :: MAX_EXTRA_AIM = 16
  ! status of a refused atomic table (outside the status codes of libaim)
  integer, parameter :: AIM_STATUS_REFUSED = -101
  integer, parameter :: AIM_STATUS_NO_SHELL = -102, AIM_STATUS_NOT_ZERO_FLUX = -103

  logical, public :: laim_run      = .false.
  logical, public :: laim_explicit = .false.
  logical, public :: laim_env_auto = .false.
  logical, public :: laim_wfx      = .true.
  logical, public :: laim_bcp      = .true.
  logical, public :: laim_basins   = .true.
  logical, public :: laim_extfield = .true.
  logical, public :: laim_ctocd    = .false.
  logical, public :: laim_direct   = .false.
  logical, public :: laim_bie3d    = .true.
  logical, public :: laim_saens    = .false.
  logical         :: laim_basins_explicit = .false.
  integer, public :: aim_saroot    = 0
  integer, public :: aim_nrad      = 65
  integer, public :: aim_nleb      = 242   ! the grid used for any request > 60
  integer, public :: aim_ntheta    = 36
  integer, public :: aim_nphi      = 36
  integer, public :: aim_direct_nrad = 72
  integer, public :: aim_nthreads  = 6
  character(len=512), public :: aim_wfx_file = 'DALTON.wfx'

  ! Set by trace_aim_attractor when the gradient path was not captured by a
  ! nucleus and the point was assigned to the nearest nucleus instead
  logical :: aim_trace_fallback = .false.

  ! Extracted primitive basis & nuclear data
  integer :: n_nuc  = 0
  integer :: n_prim = 0
  integer :: nuc_z(MAX_NUC_AIM) = 0
  real(8) :: nuc_chg(MAX_NUC_AIM) = 0.0d0
  real(8) :: nuc_xyz(3, MAX_NUC_AIM) = 0.0d0
  character(len=6) :: nuc_nam(MAX_NUC_AIM)
  ! A nucleus is a centre with a positive charge and basis functions: ghost
  ! centres and point charges are none, and have no basin
  logical :: nuc_is_nucleus(MAX_NUC_AIM) = .false.
  ! Core electrons that an ECP replaced on the nucleus; the valence density
  ! then needs no maximum there
  integer :: nuc_ncore(MAX_NUC_AIM) = 0
  integer :: prim_cent(MAX_PRIM_AIM) = 0
  integer :: prim_lmn(3, MAX_PRIM_AIM) = 0
  integer :: prim_type(MAX_PRIM_AIM) = 0
  real(8) :: prim_exp(MAX_PRIM_AIM) = 0.0d0

  public :: aim_reset_job
  public :: aim_scan_input
  public :: aim_check_env_export
  public :: aim_drv

contains

  subroutine aim_reset_job()
    laim_run      = .false.
    laim_explicit = .false.
    laim_env_auto = .false.
    laim_wfx      = .true.
    laim_bcp      = .true.
    laim_basins   = .true.
    laim_extfield = .true.
    laim_ctocd    = .false.
    laim_direct   = .false.
    laim_bie3d    = .true.
    laim_saens    = .false.
    laim_basins_explicit = .false.
    aim_saroot    = 0
    aim_nrad      = 65
    aim_nleb      = 242
    aim_ntheta    = 36
    aim_nphi      = 36
    aim_direct_nrad = 72
    aim_nthreads  = 6
    aim_wfx_file  = 'DALTON.wfx'
    nuc_is_nucleus = .false.
    nuc_ncore = 0
    call samc_reset_corr_energy()
  end subroutine aim_reset_job

  subroutine aim_check_env_export()
    character(len=32) :: env_val
    integer :: env_len, env_stat
    logical :: do_export

    do_export = .false.
    call get_environment_variable('DALTON_EXPORT_WFX', env_val, env_len, env_stat)
    if (env_stat == 0 .and. env_len > 0) then
      env_val = adjustl(env_val(1:min(len(env_val), env_len)))
      call upcase(env_val)
      if (trim(env_val) == '1' .or. trim(env_val) == 'ON' .or. &
          trim(env_val) == 'TRUE' .or. trim(env_val) == 'YES') then
        do_export = .true.
      end if
    end if
    if (.not. do_export) return

    laim_run = .true.
    laim_wfx = .true.
    if (.not. laim_explicit) then
      laim_env_auto = .true.
      laim_bcp      = .false.
      laim_basins   = .false.
      laim_extfield = .false.
      laim_ctocd    = .false.
      laim_direct   = .false.
    end if
  end subroutine aim_check_env_export

  !---------------------------------------------------------------------------
  ! Scan DALTON.INP for **AIM section and parse directives
  !---------------------------------------------------------------------------
  subroutine aim_scan_input(lucmd, lupri)
    integer, intent(in) :: lucmd, lupri
    character(len=80)   :: line
    character(len=7)    :: word
    integer             :: ios

    rewind(lucmd, iostat=ios)
    do
      read(lucmd, '(A80)', iostat=ios) line
      if (ios /= 0) exit
      word = line(1:7)
      call upcase(word)
      if (word == '**AIM  ') then
        laim_run = .true.
        laim_explicit = .true.
        do
          read(lucmd, '(A80)', iostat=ios) line
          if (ios /= 0) exit
          if (len_trim(line) == 0) cycle
          word = adjustl(line)
          if (word(1:1) == '!' .or. word(1:1) == '#') cycle
          call upcase(word)
          if (word(1:1) == '*') exit
          select case (word)
          case ('.WFX   ')
            laim_wfx = .true.
          case ('.NOWFX ')
            laim_wfx = .false.
          case ('.WFXFIL')
            read(lucmd, '(A)', iostat=ios) aim_wfx_file
            aim_wfx_file = adjustl(aim_wfx_file)
            laim_wfx = .true.
          case ('.DIRECT')
#ifndef VAR_AIM_DIRECT
            write(lupri, '(/A)') ' **AIM ERROR: .DIRECT requires ENABLE_AIM_DIRECT=ON.'
            call quit('**AIM .DIRECT requires ENABLE_AIM_DIRECT=ON')
#endif
            laim_direct = .true.
            laim_bie3d  = .true.
          case ('.NODIRE')
            laim_direct = .false.
          case ('.IQA3D ', '.BIE3D ')
#ifndef VAR_AIM_DIRECT
            write(lupri, '(/A)') ' **AIM ERROR: .IQA3D (.BIE3D) requires ENABLE_AIM_DIRECT=ON.'
            call quit('**AIM .IQA3D/.BIE3D requires ENABLE_AIM_DIRECT=ON')
#endif
            laim_direct = .true.
            laim_bie3d  = .true.
          case ('.NOIQA3', '.NOBIE3')
            laim_bie3d = .false.
          case ('.SAENS ', '.ENSEMB')
            laim_saens = .true.
          case ('.QGRID ')
            read(lucmd, *) aim_ntheta, aim_nphi, aim_direct_nrad
            if (aim_ntheta < 2 .or. aim_nphi < 4 .or. aim_direct_nrad < 4) then
              write(lupri, '(/A,3I8)') ' **AIM .QGRID ERROR: invalid (ntheta,nphi,nrad) =', &
                aim_ntheta, aim_nphi, aim_direct_nrad
              call quit('**AIM .QGRID: invalid grid')
            end if
            write(lupri, '(/A)') ' **AIM .QGRID: accepted for input compatibility; the library''s' // &
              ' adaptive quadrature does not use a fixed grid.'
          case ('.QTHREA')
            read(lucmd, *) aim_nthreads
            if (aim_nthreads < 1) then
              write(lupri, '(/A,I8)') ' **AIM .QTHREA ERROR: nthreads must be >= 1, got', &
                aim_nthreads
              call quit('**AIM .QTHREA: invalid thread count')
            end if
          case ('.BCP   ')
            laim_bcp = .true.
          case ('.NOBCP ')
            laim_bcp = .false.
          case ('.BASINS')
            laim_basins = .true.
            laim_basins_explicit = .true.
          case ('.NOBASI')
            laim_basins = .false.
            laim_basins_explicit = .false.
          case ('.EXTFIE')
            laim_extfield = .true.
          case ('.CTOCD ')
            ! Despite its name this keyword does not perform CTOCD: the
            ! current density uses one fixed (common) gauge origin
            laim_ctocd = .true.
            write(lupri, '(/A/A/A)') &
              '@ WARNING: **AIM .CTOCD: CTOCD (continuous transformation of the origin of', &
              '@          the current density) is NOT implemented; the induced current density', &
              '@          is computed with one fixed gauge origin (that of the ANGMOM integrals).'
          case ('.SAROOT')
            read(lucmd, *) aim_saroot
            if (aim_saroot < 1) then
              write(lupri, '(/A,I8)') ' **AIM .SAROOT ERROR: target state must be >= 1, got', &
                aim_saroot
              call quit('**AIM .SAROOT: invalid target state')
            end if
          case ('.GRID  ')
            read(lucmd, *) aim_nrad, aim_nleb
            if (aim_nrad < 1 .or. aim_nleb < 1) then
              write(lupri, '(/A,2I8)') ' **AIM .GRID ERROR: N_rad and N_ang must be >= 1, got', &
                aim_nrad, aim_nleb
              call quit('**AIM .GRID: invalid grid')
            end if
          case default
            ! like any other input section: a misspelled keyword must not
            ! leave the run to continue with defaults
            write(lupri, '(/3A/A/A/A)') ' **AIM ERROR: keyword "', trim(adjustl(line)), &
              '" is not recognized.', &
              ' Valid keywords: .WFX .NOWFX .WFXFILE .DIRECT .NODIRECT .IQA3D .NOIQA3D .BIE3D .NOBIE3D', &
              '                 .SAENS .QGRID .QTHREADS .BCP .NOBCP .BASINS .NOBASINS', &
              '                 .EXTFIELD .CTOCD .SAROOT .GRID'
            call quit('**AIM: keyword not recognized')
          end select
        end do
        exit
      end if
    end do
  end subroutine aim_scan_input

  !---------------------------------------------------------------------------
  ! Map Cartesian (lx, my, nz) to canonical Keith <Primitive Types> (1..84, s..i)
  ! with high-shell reverse-lexicographic switch at l >= 5 (AIM-WFX-3.0)
  !---------------------------------------------------------------------------
  pure integer function lmn_to_wfx_type(lx, my, nz) result(icode)
    integer, intent(in) :: lx, my, nz
    integer :: ltot

    icode = 0
    if (lx < 0 .or. my < 0 .or. nz < 0) return
    ltot = lx + my + nz
    select case (ltot)
    case (0)
      icode = 1
    case (1)
      if (lx == 1) then
        icode = 2
      else if (my == 1) then
        icode = 3
      else
        icode = 4
      end if
    case (2)
      if (lx == 2) then
        icode = 5
      else if (my == 2) then
        icode = 6
      else if (nz == 2) then
        icode = 7
      else if (lx == 1 .and. my == 1) then
        icode = 8
      else if (lx == 1 .and. nz == 1) then
        icode = 9
      else
        icode = 10
      end if
    case (3)
      if (lx == 3) then
        icode = 11
      else if (my == 3) then
        icode = 12
      else if (nz == 3) then
        icode = 13
      else if (lx == 2 .and. my == 1) then
        icode = 14
      else if (lx == 2 .and. nz == 1) then
        icode = 15
      else if (my == 2 .and. nz == 1) then
        icode = 16
      else if (lx == 1 .and. my == 2) then
        icode = 17
      else if (lx == 1 .and. nz == 2) then
        icode = 18
      else if (my == 1 .and. nz == 2) then
        icode = 19
      else
        icode = 20
      end if
    case (4)
      if (lx == 4) then
        icode = 21
      else if (my == 4) then
        icode = 22
      else if (nz == 4) then
        icode = 23
      else if (lx == 3 .and. my == 1) then
        icode = 24
      else if (lx == 3 .and. nz == 1) then
        icode = 25
      else if (lx == 1 .and. my == 3) then
        icode = 26
      else if (my == 3 .and. nz == 1) then
        icode = 27
      else if (lx == 1 .and. nz == 3) then
        icode = 28
      else if (my == 1 .and. nz == 3) then
        icode = 29
      else if (lx == 2 .and. my == 2) then
        icode = 30
      else if (lx == 2 .and. nz == 2) then
        icode = 31
      else if (my == 2 .and. nz == 2) then
        icode = 32
      else if (lx == 2 .and. my == 1 .and. nz == 1) then
        icode = 33
      else if (lx == 1 .and. my == 2 .and. nz == 1) then
        icode = 34
      else
        icode = 35
      end if
    case (5)
      ! Keith reverse-lexicographic switch for h-shells (36..56): (0,0,5) .. (5,0,0)
      icode = 36 + (lx * (13 - lx)) / 2 + my
    case (6)
      ! Reverse-lexicographic continuation for i-shells (57..84): (0,0,6) .. (6,0,0)
      icode = 57 + (lx * (15 - lx)) / 2 + my
    case default
      if (ltot >= 7) then
        icode = 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + &
                (lx * (2 * ltot + 3 - lx)) / 2 + my
      end if
    end select
  end function lmn_to_wfx_type

  pure real(8) function binom_coef(n, k) result(c)
    integer, intent(in) :: n, k
    integer :: i
    if (k < 0 .or. k > n) then
      c = 0.0d0
      return
    end if
    c = 1.0d0
    do i = 1, k
      c = c * dble(n - i + 1) / dble(i)
    end do
  end function binom_coef

  pure real(8) function double_fact_odd(m) result(df)
    integer, intent(in) :: m
    integer :: k
    df = 1.0d0
    do k = 3, m, 2
      df = df * dble(k)
    end do
  end function double_fact_odd

  pure real(8) function ovlp_1d_raw(la, lb, ax, bx, alpha, beta) result(val)
    integer, intent(in) :: la, lb
    real(8), intent(in) :: ax, bx, alpha, beta
    real(8), parameter  :: pi_val = 3.14159265358979323846d0
    real(8) :: p, px, pax, pbx, pa_pow, pb_pow, term
    integer :: i, j, m

    p  = alpha + beta
    px = (alpha * ax + beta * bx) / p
    pax = px - ax
    pbx = px - bx
    val = 0.0d0
    do i = 0, la
      if (la - i == 0) then
        pa_pow = 1.0d0
      else
        pa_pow = pax ** (la - i)
      end if
      do j = 0, lb
        m = i + j
        if (mod(m, 2) /= 0) cycle
        if (lb - j == 0) then
          pb_pow = 1.0d0
        else
          pb_pow = pbx ** (lb - j)
        end if
        term = binom_coef(la, i) * binom_coef(lb, j) * pa_pow * pb_pow * &
               double_fact_odd(m - 1) / ((2.0d0 * p) ** (m / 2))
        val = val + term
      end do
    end do
    val = val * sqrt(pi_val / p)
  end function ovlp_1d_raw

  subroutine build_raw_prim_overlap(s_raw)
    real(8), intent(out) :: s_raw(n_prim, n_prim)
    integer :: a, b, ca, cb
    real(8) :: al, be, rab2, pre, ix, iy, iz

    s_raw = 0.0d0
    do b = 1, n_prim
      cb = prim_cent(b)
      be = prim_exp(b)
      do a = 1, b
        ca = prim_cent(a)
        al = prim_exp(a)
        rab2 = sum((nuc_xyz(:, ca) - nuc_xyz(:, cb))**2)
        pre  = exp(-(al * be / (al + be)) * rab2)
        if (pre < 1.0d-22) cycle
        ix = ovlp_1d_raw(prim_lmn(1, a), prim_lmn(1, b), &
                         nuc_xyz(1, ca), nuc_xyz(1, cb), al, be)
        iy = ovlp_1d_raw(prim_lmn(2, a), prim_lmn(2, b), &
                         nuc_xyz(2, ca), nuc_xyz(2, cb), al, be)
        iz = ovlp_1d_raw(prim_lmn(3, a), prim_lmn(3, b), &
                         nuc_xyz(3, ca), nuc_xyz(3, cb), al, be)
        s_raw(a, b) = pre * ix * iy * iz
        s_raw(b, a) = s_raw(a, b)
      end do
    end do
  end subroutine build_raw_prim_overlap

  !---------------------------------------------------------------------------
  ! Evaluate 1D monomial x^l * exp(-alpha * x^2) and its 1st & 2nd derivatives
  !---------------------------------------------------------------------------
  pure subroutine poly_gauss_1d(l, x, alpha, f0, f1, f2)
    integer, intent(in)  :: l
    real(8), intent(in)  :: x, alpha
    real(8), intent(out) :: f0, f1, f2
    real(8) :: ex, xl, xlm1, xlm2

    ex = exp(-alpha * x * x)
    if (l == 0) then
      f0 = ex
      f1 = -2.0d0 * alpha * x * ex
      f2 = (4.0d0 * alpha * alpha * x * x - 2.0d0 * alpha) * ex
    else if (l == 1) then
      f0 = x * ex
      f1 = (1.0d0 - 2.0d0 * alpha * x * x) * ex
      f2 = (-6.0d0 * alpha * x + 4.0d0 * alpha * alpha * x * x * x) * ex
    else
      xl   = x ** l
      xlm1 = x ** (l - 1)
      xlm2 = x ** (l - 2)
      f0 = xl * ex
      f1 = (dble(l) * xlm1 - 2.0d0 * alpha * x * xl) * ex
      f2 = (dble(l * (l - 1)) * xlm2 - &
            2.0d0 * alpha * dble(2 * l + 1) * xl + &
            4.0d0 * alpha * alpha * x * x * xl) * ex
    end if
  end subroutine poly_gauss_1d

  !---------------------------------------------------------------------------
  ! Evaluate real-space MO jet & density jet (rho, grad_rho, Hess_rho, G, K)
  !---------------------------------------------------------------------------
  subroutine eval_rho_jet(r_pt, norbt, c_prim, d_sym, need_hess, &
                          rho, grho, hrho, lap_rho, g_kin, k_kin)
    real(8), intent(in)  :: r_pt(3), c_prim(n_prim, norbt), d_sym(norbt, norbt)
    integer, intent(in)  :: norbt
    logical, intent(in)  :: need_hess
    real(8), intent(out) :: rho, grho(3), hrho(3, 3), lap_rho, g_kin, k_kin

    integer :: kp, ic, p, q
    real(8) :: dx, dy, dz, al, fx0, fx1, fx2, fy0, fy1, fy2, fz0, fz1, fz2
    real(8) :: chi0(n_prim), chix(n_prim), chiy(n_prim), chiz(n_prim)
    real(8) :: chixx(n_prim), chiyy(n_prim), chizz(n_prim)
    real(8) :: chixy(n_prim), chixz(n_prim), chiyz(n_prim)
    real(8) :: phi0(norbt), phig(norbt, 3), phih(norbt, 6)
    real(8) :: dphi0(norbt), dphig(norbt, 3)

    do kp = 1, n_prim
      ic = prim_cent(kp)
      al = prim_exp(kp)
      dx = r_pt(1) - nuc_xyz(1, ic)
      dy = r_pt(2) - nuc_xyz(2, ic)
      dz = r_pt(3) - nuc_xyz(3, ic)
      if (al * (dx*dx + dy*dy + dz*dz) > 42.0d0) then
        chi0(kp) = 0.0d0
        chix(kp) = 0.0d0; chiy(kp) = 0.0d0; chiz(kp) = 0.0d0
        if (need_hess) then
          chixx(kp) = 0.0d0; chiyy(kp) = 0.0d0; chizz(kp) = 0.0d0
          chixy(kp) = 0.0d0; chixz(kp) = 0.0d0; chiyz(kp) = 0.0d0
        end if
        cycle
      end if
      call poly_gauss_1d(prim_lmn(1, kp), dx, al, fx0, fx1, fx2)
      call poly_gauss_1d(prim_lmn(2, kp), dy, al, fy0, fy1, fy2)
      call poly_gauss_1d(prim_lmn(3, kp), dz, al, fz0, fz1, fz2)
      chi0(kp) = fx0 * fy0 * fz0
      chix(kp) = fx1 * fy0 * fz0
      chiy(kp) = fx0 * fy1 * fz0
      chiz(kp) = fx0 * fy0 * fz1
      if (need_hess) then
        chixx(kp) = fx2 * fy0 * fz0
        chiyy(kp) = fx0 * fy2 * fz0
        chizz(kp) = fx0 * fy0 * fz2
        chixy(kp) = fx1 * fy1 * fz0
        chixz(kp) = fx1 * fy0 * fz1
        chiyz(kp) = fx0 * fy1 * fz1
      end if
    end do

    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chi0, 1, 0.0d0, phi0, 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chix, 1, 0.0d0, phig(1, 1), 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiy, 1, 0.0d0, phig(1, 2), 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiz, 1, 0.0d0, phig(1, 3), 1)

    call dgemv('N', norbt, norbt, 1.0d0, d_sym, norbt, phi0, 1, 0.0d0, dphi0, 1)
    rho = dot_product(phi0, dphi0)
    do ic = 1, 3
      grho(ic) = 2.0d0 * dot_product(phig(:, ic), dphi0)
      call dgemv('N', norbt, norbt, 1.0d0, d_sym, norbt, phig(1, ic), 1, &
                 0.0d0, dphig(1, ic), 1)
    end do

    g_kin = 0.5d0 * (dot_product(phig(:, 1), dphig(:, 1)) + &
                     dot_product(phig(:, 2), dphig(:, 2)) + &
                     dot_product(phig(:, 3), dphig(:, 3)))

    hrho    = 0.0d0
    lap_rho = 0.0d0
    k_kin   = g_kin
    if (need_hess) then
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chixx, 1, 0.0d0, phih(1, 1), 1)
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiyy, 1, 0.0d0, phih(1, 2), 1)
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chizz, 1, 0.0d0, phih(1, 3), 1)
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chixy, 1, 0.0d0, phih(1, 4), 1)
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chixz, 1, 0.0d0, phih(1, 5), 1)
      call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiyz, 1, 0.0d0, phih(1, 6), 1)

      hrho(1, 1) = 2.0d0 * (dot_product(phig(:, 1), dphig(:, 1)) + dot_product(phih(:, 1), dphi0))
      hrho(2, 2) = 2.0d0 * (dot_product(phig(:, 2), dphig(:, 2)) + dot_product(phih(:, 2), dphi0))
      hrho(3, 3) = 2.0d0 * (dot_product(phig(:, 3), dphig(:, 3)) + dot_product(phih(:, 3), dphi0))
      hrho(1, 2) = 2.0d0 * (dot_product(phig(:, 1), dphig(:, 2)) + dot_product(phih(:, 4), dphi0))
      hrho(1, 3) = 2.0d0 * (dot_product(phig(:, 1), dphig(:, 3)) + dot_product(phih(:, 5), dphi0))
      hrho(2, 3) = 2.0d0 * (dot_product(phig(:, 2), dphig(:, 3)) + dot_product(phih(:, 6), dphi0))
      hrho(2, 1) = hrho(1, 2)
      hrho(3, 1) = hrho(1, 3)
      hrho(3, 2) = hrho(2, 3)
      lap_rho = hrho(1, 1) + hrho(2, 2) + hrho(3, 3)
      k_kin   = g_kin - 0.25d0 * lap_rho
    end if
  end subroutine eval_rho_jet

  !---------------------------------------------------------------------------
  ! Induced current density J^(B_dir)(r) with ONE FIXED (common) gauge origin
  ! R_G (this is not CTOCD; no continuous transformation of the origin):
  !   J_para(r) = 1/2 sum_{pq} D_imag^(B_dir)_{pq} (phi_p grad phi_q - phi_q grad phi_p),
  !               D(B) = D0 + i B D_imag^(B_dir): the response 1-RDM to the
  !               orbital Zeeman operator 1/2 B.L about R_G (samc_zeeman_pert)
  !   J_dia(r)  = -1/2 rho_0(r) (B_hat x (r - R_G))
  ! R_G must be the origin of the ANGMOM integrals of the response
  ! (rsp_lr_gauge); the result depends on it. Translating molecule and R_G
  ! together leaves J unchanged; for H2/aug-cc-pVDZ with B along the bond and
  ! R_G 1 bohr off the axis, J at the BCP is 0.010 au (exact: 0).
  !---------------------------------------------------------------------------
  subroutine eval_magnetic_current(r_pt, norbt, c_prim, d0_sym, d1_imag_b, &
                                   b_dir, r_gauge, j_vec)
    real(8), intent(in)  :: r_pt(3), c_prim(n_prim, norbt)
    real(8), intent(in)  :: d0_sym(norbt, norbt), d1_imag_b(norbt, norbt)
    integer, intent(in)  :: norbt, b_dir
    real(8), intent(in)  :: r_gauge(3)
    real(8), intent(out) :: j_vec(3)

    integer :: kp, ic
    real(8) :: dx, dy, dz, al, fx0, fx1, fx2, fy0, fy1, fy2, fz0, fz1, fz2
    real(8) :: chi0(n_prim), chix(n_prim), chiy(n_prim), chiz(n_prim)
    real(8) :: phi0(norbt), phig(norbt, 3), d0phi(norbt), d1phi(norbt)
    real(8) :: rho0, b_unit(3), b_cross_r(3), r_rel(3)

    do kp = 1, n_prim
      ic = prim_cent(kp)
      al = prim_exp(kp)
      dx = r_pt(1) - nuc_xyz(1, ic)
      dy = r_pt(2) - nuc_xyz(2, ic)
      dz = r_pt(3) - nuc_xyz(3, ic)
      call poly_gauss_1d(prim_lmn(1, kp), dx, al, fx0, fx1, fx2)
      call poly_gauss_1d(prim_lmn(2, kp), dy, al, fy0, fy1, fy2)
      call poly_gauss_1d(prim_lmn(3, kp), dz, al, fz0, fz1, fz2)
      chi0(kp) = fx0 * fy0 * fz0
      chix(kp) = fx1 * fy0 * fz0
      chiy(kp) = fx0 * fy1 * fz0
      chiz(kp) = fx0 * fy0 * fz1
    end do
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chi0, 1, 0.0d0, phi0, 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chix, 1, 0.0d0, phig(1, 1), 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiy, 1, 0.0d0, phig(1, 2), 1)
    call dgemv('T', n_prim, norbt, 1.0d0, c_prim, n_prim, chiz, 1, 0.0d0, phig(1, 3), 1)

    call dgemv('N', norbt, norbt, 1.0d0, d0_sym, norbt, phi0, 1, 0.0d0, d0phi, 1)
    rho0 = dot_product(phi0, d0phi)
    ! Since d1_imag_b is antisymmetric, sum_{pq} d1_{pq} phi_p grad phi_q = -dot(grad phi, d1 * phi)
    call dgemv('N', norbt, norbt, 1.0d0, d1_imag_b, norbt, phi0, 1, 0.0d0, d1phi, 1)
    do ic = 1, 3
      j_vec(ic) = -dot_product(phig(:, ic), d1phi)
    end do

    b_unit = 0.0d0
    b_unit(b_dir) = 1.0d0
    r_rel = r_pt - r_gauge
    b_cross_r(1) = b_unit(2)*r_rel(3) - b_unit(3)*r_rel(2)
    b_cross_r(2) = b_unit(3)*r_rel(1) - b_unit(1)*r_rel(3)
    b_cross_r(3) = b_unit(1)*r_rel(2) - b_unit(2)*r_rel(1)
    j_vec = j_vec - 0.5d0 * rho0 * b_cross_r
  end subroutine eval_magnetic_current

  !---------------------------------------------------------------------------
  ! Locate all (3,-1) Bond Critical Points via Damped Newton-Raphson
  !---------------------------------------------------------------------------
  subroutine find_all_bcps(norbt, c_prim, d_sym, n_bcp, bcp_pair, bcp_xyz, &
                           bcp_rho, bcp_lap, bcp_evals, bcp_nvec, bcp_v1, &
                           bcp_v2, bcp_g, bcp_k, lupri)
    integer, intent(in)  :: norbt, lupri
    real(8), intent(in)  :: c_prim(n_prim, norbt), d_sym(norbt, norbt)
    integer, intent(out) :: n_bcp, bcp_pair(2, MAX_BCP_AIM)
    real(8), intent(out) :: bcp_xyz(3, MAX_BCP_AIM), bcp_rho(MAX_BCP_AIM)
    real(8), intent(out) :: bcp_lap(MAX_BCP_AIM), bcp_evals(3, MAX_BCP_AIM)
    real(8), intent(out) :: bcp_nvec(3, MAX_BCP_AIM), bcp_v1(3, MAX_BCP_AIM)
    real(8), intent(out) :: bcp_v2(3, MAX_BCP_AIM), bcp_g(MAX_BCP_AIM), bcp_k(MAX_BCP_AIM)

    integer :: ia, ib, isamp, it, k, info, n_bcp_dropped
    real(8) :: rab_vec(3), rab, t, best_t, best_score, r_cur(3), step_vec(3)
    real(8) :: rho, grho(3), hrho(3, 3), lap, gk, kk, gnorm, step_nrm
    real(8) :: h_evec(3, 3), h_eval(3), work_ev(24), proj_g, ellip, ra, rb
    logical :: duplicate

    n_bcp = 0
    n_bcp_dropped = 0
    if (n_nuc < 2) return

    do ia = 1, n_nuc
      do ib = ia + 1, n_nuc
        rab_vec = nuc_xyz(:, ib) - nuc_xyz(:, ia)
        rab = sqrt(sum(rab_vec * rab_vec))
        if (rab < 0.2d0 .or. rab > 6.5d0) cycle

        ! Line scan along internuclear axis for minimum of |grad_rho| with rho > 1e-4
        best_t = 0.5d0
        best_score = 1.0d99
        do isamp = 3, 27
          t = dble(isamp) / 30.0d0
          r_cur = nuc_xyz(:, ia) + t * rab_vec
          call eval_rho_jet(r_cur, norbt, c_prim, d_sym, .true., &
                            rho, grho, hrho, lap, gk, kk)
          if (rho < 1.0d-4) cycle
          h_evec = hrho
          call dsyev('V', 'U', 3, h_evec, 3, h_eval, work_ev, 24, info)
          if (info == 0 .and. h_eval(1) < 0.0d0 .and. h_eval(2) < 0.0d0 .and. &
              h_eval(3) > 0.0d0) then
            gnorm = sqrt(sum(grho * grho))
            if (gnorm < best_score) then
              best_score = gnorm
              best_t = t
            end if
          end if
        end do

        if (best_score > 10.0d0) cycle
        r_cur = nuc_xyz(:, ia) + best_t * rab_vec

        ! Damped Newton-Raphson refinement to (3,-1) saddle point
        do it = 1, 60
          call eval_rho_jet(r_cur, norbt, c_prim, d_sym, .true., &
                            rho, grho, hrho, lap, gk, kk)
          gnorm = sqrt(sum(grho * grho))
          h_evec = hrho
          call dsyev('V', 'U', 3, h_evec, 3, h_eval, work_ev, 24, info)
          if (info /= 0) exit
          if (gnorm < 1.0d-12) exit

          step_vec = 0.0d0
          do k = 1, 3
            proj_g = dot_product(h_evec(:, k), grho)
            if (k <= 2) then
              ! Transverse modes should have negative curvature at a (3,-1) BCP
              step_vec = step_vec - (proj_g / min(h_eval(k), -1.0d-3)) * h_evec(:, k)
            else
              ! Bond-path mode should have positive curvature at a (3,-1) BCP
              step_vec = step_vec - (proj_g / max(h_eval(k), +1.0d-3)) * h_evec(:, k)
            end if
          end do
          step_nrm = sqrt(sum(step_vec * step_vec))
          if (step_nrm > 0.15d0) step_vec = step_vec * (0.15d0 / step_nrm)
          r_cur = r_cur + step_vec
        end do

        call eval_rho_jet(r_cur, norbt, c_prim, d_sym, .true., &
                          rho, grho, hrho, lap, gk, kk)
        gnorm = sqrt(sum(grho * grho))
        h_evec = hrho
        call dsyev('V', 'U', 3, h_evec, 3, h_eval, work_ev, 24, info)

        if (info == 0 .and. gnorm < 1.0d-8 .and. rho > 1.0d-4 .and. &
            h_eval(1) < -1.0d-6 .and. h_eval(2) < -1.0d-6 .and. &
            h_eval(3) > +1.0d-6) then
          ! Check not near a nucleus and not already recorded
          duplicate = .false.
          do k = 1, n_nuc
            if (sqrt(sum((r_cur - nuc_xyz(:, k))**2)) < 0.10d0) duplicate = .true.
          end do
          do k = 1, n_bcp
            if (sqrt(sum((r_cur - bcp_xyz(:, k))**2)) < 1.0d-3) duplicate = .true.
          end do
          if (.not. duplicate .and. n_bcp >= MAX_BCP_AIM) then
            n_bcp_dropped = n_bcp_dropped + 1
          end if
          if (.not. duplicate .and. n_bcp < MAX_BCP_AIM) then
            n_bcp = n_bcp + 1
            bcp_pair(1, n_bcp) = ia
            bcp_pair(2, n_bcp) = ib
            bcp_xyz(:, n_bcp)  = r_cur
            bcp_rho(n_bcp)     = rho
            bcp_lap(n_bcp)     = lap
            bcp_evals(:, n_bcp) = h_eval
            bcp_v1(:, n_bcp)   = h_evec(:, 1)
            bcp_v2(:, n_bcp)   = h_evec(:, 2)
            if (dot_product(h_evec(:, 3), rab_vec) >= 0.0d0) then
              bcp_nvec(:, n_bcp) = h_evec(:, 3)
            else
              bcp_nvec(:, n_bcp) = -h_evec(:, 3)
            end if
            bcp_g(n_bcp) = gk
            bcp_k(n_bcp) = kk
          end if
        end if
      end do
    end do

    if (n_bcp_dropped > 0) then
      write(lupri, '(/A,I6,A,I4,A)') '@  WARNING:', n_bcp_dropped, &
        ' further (3,-1) critical points were found but not stored (limit', MAX_BCP_AIM, ').'
    end if
    write(lupri, '(/A,I3,A)') &
      '@  AIM (3,-1) Bond Critical Points Found:', n_bcp, ':'
    if (n_bcp > 0) then
      write(lupri, '(A)') &
        '@  BCP  Pair       r_b (x, y, z) [Bohr]             r_A      r_B       rho(r_b)     lap_rho(r_b)   ellip'
      do k = 1, n_bcp
        ia = bcp_pair(1, k)
        ib = bcp_pair(2, k)
        ra = sqrt(sum((bcp_xyz(:, k) - nuc_xyz(:, ia))**2))
        rb = sqrt(sum((bcp_xyz(:, k) - nuc_xyz(:, ib))**2))
        ellip = (bcp_evals(1, k) / bcp_evals(2, k)) - 1.0d0
        write(lupri, '(A,I4,2X,I2,A,I2,3F11.6,2F9.5,2F14.8,F9.4)') &
          '@', k, ia, '-', ib, bcp_xyz(1, k), bcp_xyz(2, k), bcp_xyz(3, k), &
          ra, rb, bcp_rho(k), bcp_lap(k), ellip
      end do
    end if
  end subroutine find_all_bcps

  !---------------------------------------------------------------------------
  ! Build exact 50-point O_h Lebedev or 144-point Spherical Gauss-Legendre grid
  !---------------------------------------------------------------------------
  subroutine build_lebedev_grid(nleb_req, nleb_out, xyz_leb, w_leb)
    integer, intent(in)  :: nleb_req
    integer, intent(out) :: nleb_out
    real(8), intent(out) :: xyz_leb(3, 256), w_leb(256)

    integer :: idx, ith, iph, nth, nph, it
    real(8), parameter :: pi_val = 3.14159265358979323846d0
    real(8) :: x, p0, p1, p2, dp, w_th, sin_th, phi, w_ph

    idx = 0
    xyz_leb = 0.0d0
    w_leb   = 0.0d0

    if (nleb_req <= 60) then
      ! Exact 50-point O_h Lebedev rule (order 11, exact to 16 digits)
      call leb_oh1(0.0126984126984127d0, idx, xyz_leb, w_leb)
      call leb_oh2(0.0225749559082892d0, idx, xyz_leb, w_leb)
      call leb_oh3(0.0210937500000000d0, idx, xyz_leb, w_leb)
      call leb_oh4(0.3015113445777636d0, 0.0201733355379189d0, idx, xyz_leb, w_leb)
      nleb_out = idx
      w_leb(1:nleb_out) = w_leb(1:nleb_out) * (4.0d0 * pi_val) / sum(w_leb(1:nleb_out))
    else
      ! Exact Spherical Gauss-Legendre x Fourier quadrature (11 x 22 = 242 points, L=21)
      nth = 11
      nph = 22
      w_ph = 2.0d0 * pi_val / dble(nph)
      do ith = 1, nth
        x = cos(pi_val * (dble(ith) - 0.25d0) / (dble(nth) + 0.5d0))
        do it = 1, 12
          p0 = 1.0d0
          p1 = x
          do iph = 2, nth
            p2 = (dble(2*iph - 1) * x * p1 - dble(iph - 1) * p0) / dble(iph)
            p0 = p1
            p1 = p2
          end do
          dp = dble(nth) * (x * p1 - p0) / (x * x - 1.0d0)
          x  = x - p1 / dp
        end do
        w_th   = 2.0d0 / ((1.0d0 - x * x) * dp * dp)
        sin_th = sqrt(max(0.0d0, 1.0d0 - x * x))
        do iph = 1, nph
          phi = (dble(iph) - 0.5d0) * w_ph
          idx = idx + 1
          xyz_leb(1, idx) = sin_th * cos(phi)
          xyz_leb(2, idx) = sin_th * sin(phi)
          xyz_leb(3, idx) = x
          w_leb(idx)      = w_th * w_ph
        end do
      end do
      nleb_out = idx
    end if
  end subroutine build_lebedev_grid

  subroutine leb_oh1(w, idx, xyz, wt)
    real(8), intent(in)    :: w
    integer, intent(inout) :: idx
    real(8), intent(inout) :: xyz(3, *), wt(*)
    integer :: s
    do s = -1, 1, 2
      idx = idx + 1; xyz(:, idx) = (/ dble(s), 0.0d0, 0.0d0 /); wt(idx) = w
      idx = idx + 1; xyz(:, idx) = (/ 0.0d0, dble(s), 0.0d0 /); wt(idx) = w
      idx = idx + 1; xyz(:, idx) = (/ 0.0d0, 0.0d0, dble(s) /); wt(idx) = w
    end do
  end subroutine leb_oh1

  subroutine leb_oh2(w, idx, xyz, wt)
    real(8), intent(in)    :: w
    integer, intent(inout) :: idx
    real(8), intent(inout) :: xyz(3, *), wt(*)
    real(8) :: c
    integer :: s1, s2
    c = 1.0d0 / sqrt(2.0d0)
    do s1 = -1, 1, 2
      do s2 = -1, 1, 2
        idx = idx + 1; xyz(:, idx) = (/ dble(s1)*c, dble(s2)*c, 0.0d0 /); wt(idx) = w
        idx = idx + 1; xyz(:, idx) = (/ dble(s1)*c, 0.0d0, dble(s2)*c /); wt(idx) = w
        idx = idx + 1; xyz(:, idx) = (/ 0.0d0, dble(s1)*c, dble(s2)*c /); wt(idx) = w
      end do
    end do
  end subroutine leb_oh2

  subroutine leb_oh3(w, idx, xyz, wt)
    real(8), intent(in)    :: w
    integer, intent(inout) :: idx
    real(8), intent(inout) :: xyz(3, *), wt(*)
    real(8) :: c
    integer :: s1, s2, s3
    c = 1.0d0 / sqrt(3.0d0)
    do s1 = -1, 1, 2
      do s2 = -1, 1, 2
        do s3 = -1, 1, 2
          idx = idx + 1
          xyz(:, idx) = (/ dble(s1)*c, dble(s2)*c, dble(s3)*c /)
          wt(idx) = w
        end do
      end do
    end do
  end subroutine leb_oh3

  subroutine leb_oh4(a, w, idx, xyz, wt)
    real(8), intent(in)    :: a, w
    integer, intent(inout) :: idx
    real(8), intent(inout) :: xyz(3, *), wt(*)
    real(8) :: b
    integer :: s1, s2, s3
    b = sqrt(max(0.0d0, 1.0d0 - 2.0d0 * a * a))
    do s1 = -1, 1, 2
      do s2 = -1, 1, 2
        do s3 = -1, 1, 2
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*a, dble(s2)*a, dble(s3)*b /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*a, dble(s2)*b, dble(s3)*a /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*b, dble(s2)*a, dble(s3)*a /); wt(idx) = w
        end do
      end do
    end do
  end subroutine leb_oh4

  subroutine leb_oh5(a, b, w, idx, xyz, wt)
    real(8), intent(in)    :: a, b, w
    integer, intent(inout) :: idx
    real(8), intent(inout) :: xyz(3, *), wt(*)
    real(8) :: c
    integer :: s1, s2
    c = sqrt(max(0.0d0, 1.0d0 - a*a - b*b))
    ! 24-point class with one coordinate zero? Use (a, b, 0) 24-pt O_h orbit!
    b_unused: block
      real(8) :: u, v
      u = a
      v = sqrt(max(0.0d0, 1.0d0 - u*u))
      do s1 = -1, 1, 2
        do s2 = -1, 1, 2
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*u, dble(s2)*v, 0.0d0 /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*v, dble(s2)*u, 0.0d0 /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*u, 0.0d0, dble(s2)*v /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ dble(s1)*v, 0.0d0, dble(s2)*u /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ 0.0d0, dble(s1)*u, dble(s2)*v /); wt(idx) = w
          idx = idx + 1; xyz(:, idx) = (/ 0.0d0, dble(s1)*v, dble(s2)*u /); wt(idx) = w
        end do
      end do
    end block b_unused
  end subroutine leb_oh5

  !---------------------------------------------------------------------------
  ! The rule of the atomic tables: every nucleus needs a density maximum of its
  ! own within 0.3 bohr (AIM CONVENTIONS.md, K3), and no maximum may belong to
  ! no nucleus. Both routes give one basin per nucleus, so neither can hold the
  ! electrons of such a maximum. gap(1,i) is -1 for a centre that needs nothing,
  ! else the distance to the nearest maximum (-2 when none is known), followed
  ! by its position; extra(:,j) is position and density of a maximum at no
  ! nucleus
  !---------------------------------------------------------------------------
  subroutine aim_print_refusal(lupri, n_missing, gap, n_extra, extra)
    integer, intent(in) :: lupri, n_missing, n_extra
    real(8), intent(in) :: gap(4, n_nuc), extra(4, MAX_EXTRA_AIM)
    integer :: i, j
    character(len=40) :: pointer_text

    write(lupri, '(/A,I0,A)') '@  AIM REFUSED (status ', AIM_STATUS_REFUSED, &
      '): no atomic basins for this wavefunction.'
    do i = 1, n_nuc
      if (gap(1, i) < -1.5d0) then
        write(lupri, '(A,A,A,I0,A,3F12.6,A)') '@  AIM Atom ', trim(nuc_nam(i)), ' (centre ', i, ') at (', &
          nuc_xyz(:, i), ') bohr has no density maximum of its own.'
      else if (gap(1, i) >= 0.0d0) then
        write(lupri, '(A,A,A,I0,A,3F12.6,A)') '@  AIM Atom ', trim(nuc_nam(i)), ' (centre ', i, ') at (', &
          nuc_xyz(:, i), ') bohr has no density maximum of its own in this wavefunction.'
        write(lupri, '(A,3F12.6,A,F12.6,A)') '@  AIM The nearest maximum is at (', gap(2:4, i), ') bohr, ', &
          gap(1, i), ' bohr away; an atom needs one of its own within 0.3 bohr.'
      end if
    end do
    do j = 1, min(n_extra, MAX_EXTRA_AIM)
      write(lupri, '(A,3F12.6,A,ES13.5,A)') '@  AIM A density maximum at (', extra(1:3, j), &
        ') bohr, rho =', extra(4, j), ', belongs to no nucleus.'
      do i = 1, n_nuc
        if (.not. nuc_is_nucleus(i) .and. norm2(extra(1:3, j) - nuc_xyz(:, i)) <= 0.3d0) then
          write(lupri, '(A,A,A,I0,A)') '@  AIM It lies at the centre ', trim(nuc_nam(i)), ' (', i, &
            '), which is no nucleus.'
        end if
      end do
    end do
    if (n_extra > MAX_EXTRA_AIM) write(lupri, '(A,I0,A)') '@  AIM ... and ', n_extra - MAX_EXTRA_AIM, &
      ' more maxima at no nucleus.'
    pointer_text = 'on the exported WFX file'
    if (.not. laim_wfx) pointer_text = 'on a WFX export (without .NOWFX)'
    write(lupri, '(A)') '@  AIM No atomic table is given.'
    if (n_missing > 0) write(lupri, '(A,A,A)') '@  AIM `aim run` ', trim(pointer_text), &
      ' reports the multinuclear basin.'
    if (n_extra > 0) write(lupri, '(A,A,A)') '@  AIM `aim run` ', trim(pointer_text), &
      ' gives such a maximum a basin of its own.'
  end subroutine aim_print_refusal

  ! dr = -H^(-1) g where H is negative definite (Sylvester's criterion on -H)
  subroutine aim_newton_step(g, h, dr, negdef)
    real(8), intent(in)  :: g(3), h(3, 3)
    real(8), intent(out) :: dr(3)
    logical, intent(out) :: negdef
    real(8) :: a(3, 3), c11, c12, c13, c22, c23, c33, det

    a = -h
    c11 = a(2,2)*a(3,3) - a(2,3)*a(2,3)
    c12 = a(1,3)*a(2,3) - a(1,2)*a(3,3)
    c13 = a(1,2)*a(2,3) - a(1,3)*a(2,2)
    c22 = a(1,1)*a(3,3) - a(1,3)*a(1,3)
    c23 = a(1,2)*a(1,3) - a(1,1)*a(2,3)
    c33 = a(1,1)*a(2,2) - a(1,2)*a(1,2)
    det = a(1,1)*c11 + a(1,2)*c12 + a(1,3)*c13
    negdef = a(1,1) > 0.0d0 .and. c33 > 0.0d0 .and. det > 0.0d0
    dr = 0.0d0
    if (negdef) dr = [c11*g(1) + c12*g(2) + c13*g(3), &
                      c12*g(1) + c22*g(2) + c23*g(3), &
                      c13*g(1) + c23*g(2) + c33*g(3)] / det
  end subroutine aim_newton_step

  !---------------------------------------------------------------------------
  ! Where steepest ascent of the density leads from r_start. is_max: a maximum
  ! (Hessian negative definite, Newton step below 1d-4 bohr) of at least 1d-10,
  ! the density floor of the critical-point search of libaim
  !---------------------------------------------------------------------------
  subroutine aim_ascend(r_start, norbt, c_prim, d_sym, r_top, rho_top, is_max)
    real(8), intent(in)  :: r_start(3), c_prim(n_prim, norbt), d_sym(norbt, norbt)
    integer, intent(in)  :: norbt
    real(8), intent(out) :: r_top(3), rho_top
    logical, intent(out) :: is_max

    integer :: it, ib
    real(8) :: r(3), r_new(3), rho, rho_new, g(3), h(3, 3), g_new(3), h_new(3, 3)
    real(8) :: lap, gk, kk, dr(3), trust
    logical :: negdef

    r = r_start
    call eval_rho_jet(r, norbt, c_prim, d_sym, .true., rho, g, h, lap, gk, kk)
    trust = 0.1d0
    do it = 1, 2000
      call aim_newton_step(g, h, dr, negdef)
      if (negdef) then
        if (norm2(dr) < 1.0d-8) exit
      else
        if (norm2(g) <= 0.0d0) exit
        dr = trust * g / norm2(g)
      end if
      if (norm2(dr) > trust) dr = dr * (trust / norm2(dr))
      ! shorten the step until it goes uphill
      do ib = 1, 50
        r_new = r + dr
        call eval_rho_jet(r_new, norbt, c_prim, d_sym, .true., rho_new, g_new, h_new, lap, gk, kk)
        if (rho_new > rho) exit
        dr = 0.5d0 * dr
      end do
      if (.not. rho_new > rho) exit
      trust = min(0.2d0, 2.0d0 * norm2(dr))
      r = r_new
      rho = rho_new
      g = g_new
      h = h_new
    end do
    r_top = r
    rho_top = rho
    call aim_newton_step(g, h, dr, negdef)
    is_max = negdef .and. norm2(dr) < 1.0d-4 .and. rho >= 1.0d-10
  end subroutine aim_ascend

  !---------------------------------------------------------------------------
  ! The rule without the critical-point search: ascent from every nucleus and
  ! from every ghost centre finds their maxima. A maximum at no nucleus that no
  ! such ascent reaches is not seen
  !---------------------------------------------------------------------------
  subroutine aim_ascent_maxima(norbt, c_prim, d_sym, n_missing, gap, n_extra, extra)
    real(8), intent(in)  :: c_prim(n_prim, norbt), d_sym(norbt, norbt)
    integer, intent(in)  :: norbt
    integer, intent(out) :: n_missing, n_extra
    real(8), intent(out) :: gap(4, n_nuc), extra(4, MAX_EXTRA_AIM)

    real(8) :: top(4, n_nuc), r(3), rho, d, best
    logical :: is_max, owns(n_nuc), owned(n_nuc)
    integer :: i, j, n_top, best_a, best_j

    n_top = 0
    do i = 1, n_nuc
      if (.not. nuc_is_nucleus(i) .and. nuc_chg(i) /= 0.0d0) cycle
      call aim_ascend(nuc_xyz(:, i), norbt, c_prim, d_sym, r, rho, is_max)
      if (.not. is_max) cycle
      do j = 1, n_top
        if (norm2(top(1:3, j) - r) < 1.0d-3) exit
      end do
      if (j <= n_top) cycle
      n_top = n_top + 1
      top(1:3, n_top) = r
      top(4, n_top) = rho
    end do

    ! nuclei and maxima one to one, nearest pair first
    owns = .false.
    owned = .false.
    do
      best = 0.3d0
      best_a = 0
      best_j = 0
      do i = 1, n_nuc
        if (owns(i) .or. .not. nuc_is_nucleus(i) .or. nuc_ncore(i) > 0) cycle
        do j = 1, n_top
          if (owned(j)) cycle
          d = norm2(top(1:3, j) - nuc_xyz(:, i))
          if (d <= best) then
            best = d
            best_a = i
            best_j = j
          end if
        end do
      end do
      if (best_a == 0) exit
      owns(best_a) = .true.
      owned(best_j) = .true.
    end do

    n_missing = 0
    do i = 1, n_nuc
      gap(:, i) = [-1.0d0, 0.0d0, 0.0d0, 0.0d0]
      if (owns(i) .or. .not. nuc_is_nucleus(i) .or. nuc_ncore(i) > 0) cycle
      n_missing = n_missing + 1
      gap(1, i) = -2.0d0
      do j = 1, n_top
        d = norm2(top(1:3, j) - nuc_xyz(:, i))
        if (gap(1, i) < 0.0d0 .or. d < gap(1, i)) gap(:, i) = [d, top(1:3, j)]
      end do
    end do
    n_extra = 0
    do j = 1, n_top
      if (owned(j) .or. in_replaced_core_shell(top(1:3, j))) cycle
      n_extra = n_extra + 1
      if (n_extra <= MAX_EXTRA_AIM) extra(:, n_extra) = top(:, j)
    end do
  end subroutine aim_ascent_maxima

  ! Whether r lies within min(2.2, 0.48 d) bohr of a nucleus whose core was
  ! replaced, d the distance to the nearest other nucleus
  logical function in_replaced_core_shell(r) result(inside)
    real(8), intent(in) :: r(3)
    real(8) :: radius
    integer :: a, b

    inside = .false.
    do a = 1, n_nuc
      if (nuc_ncore(a) <= 0 .or. .not. nuc_is_nucleus(a)) cycle
      radius = 2.2d0
      do b = 1, n_nuc
        if (b /= a .and. nuc_is_nucleus(b)) radius = min(radius, 0.48d0 * norm2(nuc_xyz(:, a) - nuc_xyz(:, b)))
      end do
      if (norm2(r - nuc_xyz(:, a)) <= radius) inside = .true.
    end do
  end function in_replaced_core_shell

#ifdef VAR_AIM_DIRECT
  ! The primitive basis, density and nuclear frame as a libaim wavefunction
  subroutine aim_build_raw_wfn(norbt, c_prim, d_target, wfn, oerr_c, st_c)
    integer, intent(in) :: norbt
    real(8), intent(in) :: c_prim(n_prim, norbt), d_target(norbt, norbt)
    type(c_ptr), intent(out) :: wfn
    real(c_double), intent(out) :: oerr_c
    integer(c_int32_t), intent(out) :: st_c

    integer(c_int32_t) :: rep_c
    real(c_double), allocatable :: z_c(:), xyz_c(:), exp_c(:), occ_ext_c(:)
    integer(c_int32_t), allocatable :: pcent0_c(:)
    integer(c_int32_t), allocatable, target :: ptype_c(:), plmn_c(:)
    real(c_double), allocatable, target :: c_prim_c(:), rdm1_mo_c(:)
    integer :: i, j

    allocate(z_c(n_nuc), xyz_c(3 * n_nuc), pcent0_c(n_prim), ptype_c(n_prim), &
             plmn_c(3 * n_prim), exp_c(n_prim), occ_ext_c(norbt), &
             c_prim_c(norbt * n_prim), rdm1_mo_c(norbt * norbt))
    do i = 1, n_nuc
      z_c(i) = nuc_chg(i)
      xyz_c(3*(i - 1) + 1) = nuc_xyz(1, i)
      xyz_c(3*(i - 1) + 2) = nuc_xyz(2, i)
      xyz_c(3*(i - 1) + 3) = nuc_xyz(3, i)
    end do
    do i = 1, n_prim
      pcent0_c(i) = int(prim_cent(i) - 1, c_int32_t)
      ptype_c(i)  = int(prim_type(i), c_int32_t)
      plmn_c(3*(i - 1) + 1) = int(prim_lmn(1, i), c_int32_t)
      plmn_c(3*(i - 1) + 2) = int(prim_lmn(2, i), c_int32_t)
      plmn_c(3*(i - 1) + 3) = int(prim_lmn(3, i), c_int32_t)
      exp_c(i) = prim_exp(i)
    end do
    do i = 1, norbt
      occ_ext_c(i) = d_target(i, i)
      do j = 1, n_prim
        c_prim_c((i - 1) * n_prim + j) = c_prim(j, i)
      end do
      do j = 1, norbt
        rdm1_mo_c((i - 1) * norbt + j) = d_target(i, j)
      end do
    end do
    wfn = aim_wfn_create_raw_prims( &
            int(n_nuc, c_int32_t), z_c, xyz_c, &
            int(n_prim, c_int32_t), pcent0_c, &
            c_loc(ptype_c(1)), c_loc(plmn_c(1)), exp_c, &
            int(norbt, c_int32_t), occ_ext_c, c_prim_c, &
            c_loc(rdm1_mo_c(1)), 1_c_int32_t, &
            oerr_c, rep_c, st_c)
    deallocate(z_c, xyz_c, pcent0_c, ptype_c, plmn_c, exp_c, occ_ext_c, c_prim_c, rdm1_mo_c)
  end subroutine aim_build_raw_wfn

  ! The rule applied to the maxima that the critical-point search lists
  subroutine aim_search_maxima(n_cps, cps, n_missing, gap, n_extra, extra)
    integer(c_int32_t), intent(in) :: n_cps
    type(aim_cp_t), intent(in) :: cps(*)
    integer, intent(out) :: n_missing, n_extra
    real(8), intent(out) :: gap(4, n_nuc), extra(4, MAX_EXTRA_AIM)

    integer(c_int32_t) :: anum_c(n_nuc), core_c(n_nuc), rc_c, n_extra_c
    real(c_double) :: z_c(n_nuc), xyz_c(3 * n_nuc), gap_c(4, n_nuc), extra_c(4, MAX_EXTRA_AIM)
    integer :: i

    do i = 1, n_nuc
      anum_c(i) = 0_c_int32_t
      if (nuc_is_nucleus(i)) anum_c(i) = int(max(1, nuc_z(i)), c_int32_t)
      core_c(i) = int(nuc_ncore(i), c_int32_t)
      z_c(i) = nuc_chg(i)
      xyz_c(3*i - 2:3*i) = nuc_xyz(1:3, i)
    end do
    rc_c = aim_host_check_maxima(int(n_nuc, c_int32_t), anum_c, z_c, core_c, xyz_c, n_cps, cps, gap_c, &
                                 int(MAX_EXTRA_AIM, c_int32_t), extra_c, n_extra_c)
    if (rc_c < 0) then
      call quit('**AIM: the check of the density maxima failed')
    end if
    n_missing = int(rc_c)
    n_extra = int(n_extra_c)
    gap(:, 1:n_nuc) = gap_c(:, 1:n_nuc)
    extra = extra_c
  end subroutine aim_search_maxima
#endif

  ! Whether the program replaced a core on some nucleus
  logical function aim_cores_replaced()
    aim_cores_replaced = any(nuc_ncore(1:n_nuc) > 0 .and. nuc_is_nucleus(1:n_nuc))
  end function aim_cores_replaced

#ifdef VAR_AIM_DIRECT
  ! The shell test of the replaced cores (aim_host_basins.c), before anything
  ! is integrated: true when a shell is missing, with the refusal written; else
  ! the shallowest shell of each replaced core is printed
  logical function aim_shell_refused(ctx, wfn, lupri) result(refused)
    type(c_ptr), intent(in) :: ctx, wfn
    integer, intent(in) :: lupri

    integer(c_int32_t) :: anum_c(n_nuc), core_c(n_nuc), n_fail
    real(c_double) :: z_c(n_nuc), xyz_c(3 * n_nuc), shell_c(4, n_nuc)
    integer :: i, j

    do i = 1, n_nuc
      anum_c(i) = 0_c_int32_t
      if (nuc_is_nucleus(i)) anum_c(i) = int(max(1, nuc_z(i)), c_int32_t)
      core_c(i) = int(nuc_ncore(i), c_int32_t)
      z_c(i) = nuc_chg(i)
      xyz_c(3*i - 2:3*i) = nuc_xyz(1:3, i)
    end do
    n_fail = aim_host_check_shells(ctx, wfn, int(n_nuc, c_int32_t), anum_c, z_c, core_c, xyz_c, shell_c)
    if (n_fail < 0) call quit('**AIM: the shell test of the replaced cores failed')
    refused = n_fail > 0
    if (refused) write(lupri, '(/A,I0,A/A)') '@  AIM REFUSED (status ', AIM_STATUS_NO_SHELL, &
      '): no atomic basins for this wavefunction.', '@  AIM No atomic table: the valence density alone does not&
      & have the molecule''s basins; use an all-electron calculation.'
    do i = 1, n_nuc
      j = nint(shell_c(1, i))
      if (refused .and. j > 0) then
        write(lupri, '(3A,I0,3A,I0,A,F5.3,A)') '@  AIM ', trim(nuc_nam(i)), ' (centre ', i, &
          '): no density maximum on the line to ', trim(nuc_nam(j)), ' (centre ', j, ') within ', shell_c(2, i), &
          ' bohr.'
      end if
      j = nint(shell_c(3, i))
      if (.not. refused .and. j > 0) then
        write(lupri, '(3A,I0,A,F0.2,3A,I0,A)') '@  AIM ', trim(nuc_nam(i)), ' (centre ', i, &
          '): shallowest shell depth ', shell_c(4, i), ', toward ', trim(nuc_nam(j)), ' (centre ', j, &
          ') (maximum over the minimum behind it).'
      end if
    end do
  end function aim_shell_refused

  ! After the integration of a molecule with a replaced core: a basin whose
  ! surfaces are not zero-flux surfaces of the valence density, |L(Omega)|
  ! above 1e-4 hartree, refuses the table; true then, with the refusal written
  logical function aim_flux_refused(atoms, lupri) result(refused)
    type(aim_atom_result_t), intent(in) :: atoms(n_nuc)
    integer, intent(in) :: lupri

    logical :: bad(n_nuc)
    integer :: i

    do i = 1, n_nuc
      bad(i) = atoms(i)%host_basin <= 0 .and. .not. (abs(atoms(i)%L) <= 1.0d-4)
      if (.not. nuc_is_nucleus(i) .and. .not. ieee_is_finite(atoms(i)%L)) bad(i) = .false.
    end do
    refused = any(bad)
    if (.not. refused) return
    write(lupri, '(/A,I0,A/A)') '@  AIM REFUSED (status ', AIM_STATUS_NOT_ZERO_FLUX, &
      '): no atomic basins for this wavefunction.', '@  AIM No atomic table: the basin surfaces are not zero-flux&
      & surfaces of the density: |L(Omega)| exceeds 1e-4 hartree.'
    do i = 1, n_nuc
      if (bad(i)) write(lupri, '(3A,I0,A,ES10.3,A)') '@  AIM ', trim(nuc_nam(i)), ' (centre ', i, &
        '): L(Omega) = ', atoms(i)%L, ' hartree.'
    end do
    write(lupri, '(A)') '@  AIM A core is replaced by a pseudopotential, and the surfaces around it cannot be&
      & placed reliably.'
    write(lupri, '(A)') '@  AIM Use an all-electron calculation (AIM-III).'
  end function aim_flux_refused

  ! The same for the grid route, whose table has no L: the library's basins of
  ! this density tell, and a sentence when they did not converge
  logical function aim_library_flux_refused(ctx, wfn, lupri) result(refused)
    type(c_ptr), intent(in) :: ctx, wfn
    integer, intent(in) :: lupri

    type(aim_atom_result_t), allocatable :: atoms(:)
    real(c_double), allocatable :: report_c(:, :)
    real(c_double) :: z_c(n_nuc), xyz_c(3 * n_nuc), summary_c(4)
    integer(c_int32_t) :: rc_c, n_unique_c, n_unconv_c
    integer :: i

    do i = 1, n_nuc
      z_c(i) = nuc_chg(i)
      xyz_c(3*i - 2:3*i) = nuc_xyz(1:3, i)
    end do
    allocate(atoms(n_nuc), report_c(9, n_nuc))
    rc_c = aim_host_integrate_basins(ctx, wfn, z_c, xyz_c, 0_c_int32_t, AIM_SYM_MAXIMAL, 1_c_int32_t, atoms, &
                                     n_unique_c, c_null_ptr, summary_c, report_c, n_unconv_c)
    if (rc_c /= AIM_OK) call quit('**AIM: the basin integration for the zero-flux test failed')
    refused = aim_flux_refused(atoms, lupri)
    if (.not. refused .and. n_unconv_c > 0) call aim_print_unverified(lupri)
    deallocate(atoms, report_c)
  end function aim_library_flux_refused
#endif

  subroutine aim_print_unverified(lupri)
    integer, intent(in) :: lupri
    write(lupri, '(/A)') '@  AIM The library could not verify the region around a replaced core; compare the sum&
      & of N with the number of electrons.'
  end subroutine aim_print_unverified

  !---------------------------------------------------------------------------
  ! The rule for a run of the grid route alone (the .DIRECT route applies it
  ! itself): by the critical-point search where libaim is linked, else by
  ! ascent. Silent when the table can be given
  !---------------------------------------------------------------------------
  subroutine aim_grid_verdict(norbt, c_prim, d_sym, lupri, refused)
    integer, intent(in)  :: norbt, lupri
    real(8), intent(in)  :: c_prim(n_prim, norbt), d_sym(norbt, norbt)
    logical, intent(out) :: refused

    integer :: n_missing, n_extra
    real(8) :: gap(4, n_nuc), extra(4, MAX_EXTRA_AIM)
    logical :: searched
#ifdef VAR_AIM_DIRECT
    type(c_ptr) :: ctx, wfn
    real(c_double) :: oerr_c
    integer(c_int32_t) :: st_c, n_cps_c, nbrc_c(4), euler_c
    type(aim_cp_t), allocatable :: cps(:)
#endif

    searched = .false.
    refused = .false.
#ifdef VAR_AIM_DIRECT
    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, int(aim_nthreads, c_int32_t))
    if (c_associated(ctx)) then
      call aim_build_raw_wfn(norbt, c_prim, d_sym, wfn, oerr_c, st_c)
      if (c_associated(wfn) .and. st_c == AIM_OK) then
        if (aim_cores_replaced()) refused = aim_shell_refused(ctx, wfn, lupri)
        if (.not. refused) then
          allocate(cps(max(256, 32 * n_nuc + 64)))
          n_cps_c = aim_find_critical_points(ctx, wfn, int(size(cps), c_int32_t), cps, nbrc_c, euler_c)
          if (n_cps_c >= 0) then
            call aim_search_maxima(n_cps_c, cps, n_missing, gap, n_extra, extra)
            searched = .true.
            refused = n_missing > 0 .or. n_extra > 0
            if (refused) call aim_print_refusal(lupri, n_missing, gap, n_extra, extra)
            if (.not. refused .and. aim_cores_replaced()) refused = aim_library_flux_refused(ctx, wfn, lupri)
          end if
          deallocate(cps)
        end if
      end if
      if (c_associated(wfn)) call aim_wfn_destroy(wfn)
      call aim_ctx_destroy(ctx)
    end if
#endif
    if (searched .or. refused) return
    if (aim_cores_replaced()) then
      ! without the library neither the shells nor the surfaces can be tested
      refused = .true.
      write(lupri, '(/A,I0,A)') '@  AIM REFUSED (status ', AIM_STATUS_REFUSED, &
        '): no atomic basins for this wavefunction.'
#ifdef VAR_AIM_DIRECT
      write(lupri, '(A)') '@  AIM No atomic table: a core is replaced by a pseudopotential, and libaim could not&
        & check the valence density for the molecule''s basins.'
#else
      write(lupri, '(A)') '@  AIM No atomic table: a core is replaced by a pseudopotential, and without libaim&
        & (ENABLE_AIM_DIRECT) the valence density cannot be checked for the molecule''s basins.'
      write(lupri, '(A)') '@  AIM Use an all-electron calculation (AIM-III).'
#endif
      return
    end if
    call aim_ascent_maxima(norbt, c_prim, d_sym, n_missing, gap, n_extra, extra)
    refused = n_missing > 0 .or. n_extra > 0
    if (refused) call aim_print_refusal(lupri, n_missing, gap, n_extra, extra)
  end subroutine aim_grid_verdict

  !---------------------------------------------------------------------------
  ! Assign 3D point r_in to its AIM nuclear attractor via RK2 steepest ascent
  !---------------------------------------------------------------------------
  integer function trace_aim_attractor(r_in, norbt, c_prim, d_sym) result(iattr)
    real(8), intent(in) :: r_in(3), c_prim(n_prim, norbt), d_sym(norbt, norbt)
    integer, intent(in) :: norbt

    integer :: ia, step, nearest_a
    real(8) :: r_cur(3), r_mid(3), rho, grho(3), h_dum(3, 3), lap, gk, kk
    real(8) :: gnorm, dt, d_cur, d_min

    aim_trace_fallback = .false.
    ! Fast check if already inside inner nuclear trust sphere (0.35 Bohr)
    d_min = 1.0d99
    nearest_a = 1
    do ia = 1, n_nuc
      if (.not. nuc_is_nucleus(ia)) cycle
      d_cur = sqrt(sum((r_in - nuc_xyz(:, ia))**2))
      if (d_cur < d_min) then
        d_min = d_cur
        nearest_a = ia
      end if
    end do
    if (d_min <= 0.35d0 .or. count(nuc_is_nucleus(1:n_nuc)) == 1) then
      iattr = nearest_a
      return
    end if

    r_cur = r_in
    dt    = 0.12d0
    do step = 1, 90
      do ia = 1, n_nuc
        if (.not. nuc_is_nucleus(ia)) cycle
        if (sum((r_cur - nuc_xyz(:, ia))**2) <= 0.1225d0) then
          iattr = ia
          return
        end if
      end do
      call eval_rho_jet(r_cur, norbt, c_prim, d_sym, .false., &
                        rho, grho, h_dum, lap, gk, kk)
      gnorm = sqrt(sum(grho * grho))
      if (abs(rho) < 1.0d-12 .or. gnorm < 1.0d-12) exit

      r_mid = r_cur + 0.5d0 * dt * (grho / gnorm)
      call eval_rho_jet(r_mid, norbt, c_prim, d_sym, .false., &
                        rho, grho, h_dum, lap, gk, kk)
      gnorm = sqrt(sum(grho * grho))
      if (gnorm < 1.0d-12) exit
      r_cur = r_cur + dt * (grho / gnorm)
    end do

    ! Not captured (90 steps used, or rho or grad rho vanished): assign to the
    ! closest nucleus at termination and flag it, so the caller can report it
    aim_trace_fallback = .true.
    d_min = 1.0d99
    iattr = nearest_a
    do ia = 1, n_nuc
      if (.not. nuc_is_nucleus(ia)) cycle
      d_cur = sum((r_cur - nuc_xyz(:, ia))**2)
      if (d_cur < d_min) then
        d_min = d_cur
        iattr = ia
      end if
    end do
  end function trace_aim_attractor

  !---------------------------------------------------------------------------
  ! Becke multicenter partition weight w_ic(r_pt)
  !---------------------------------------------------------------------------
  pure real(8) function becke_weight(ic, r_pt) result(w_ic)
    integer, intent(in) :: ic
    real(8), intent(in) :: r_pt(3)
    integer :: ia, ib
    real(8) :: p_atom(MAX_NUC_AIM), ra, rb, rab, mu, s_val

    if (n_nuc == 1) then
      w_ic = 1.0d0
      return
    end if

    p_atom(1:n_nuc) = 1.0d0
    do ia = 1, n_nuc
      ra = sqrt(sum((r_pt - nuc_xyz(:, ia))**2))
      do ib = ia + 1, n_nuc
        rb  = sqrt(sum((r_pt - nuc_xyz(:, ib))**2))
        rab = sqrt(sum((nuc_xyz(:, ia) - nuc_xyz(:, ib))**2))
        if (rab < 1.0d-10) cycle
        mu = (ra - rb) / rab
        ! 3-iter Becke polynomial f(x) = 1.5 x - 0.5 x^3
        mu = 1.5d0 * mu - 0.5d0 * mu*mu*mu
        mu = 1.5d0 * mu - 0.5d0 * mu*mu*mu
        mu = 1.5d0 * mu - 0.5d0 * mu*mu*mu
        s_val = 0.5d0 * (1.0d0 - mu)
        p_atom(ia) = p_atom(ia) * s_val
        p_atom(ib) = p_atom(ib) * (1.0d0 - s_val)
      end do
    end do
    w_ic = p_atom(ic) / max(sum(p_atom(1:n_nuc)), 1.0d-30)
  end function becke_weight

  !---------------------------------------------------------------------------
  ! Integrate AIM Zero-Flux Atomic Basins Omega_A (A = 1..n_nuc)
  !---------------------------------------------------------------------------
  subroutine integrate_aim_basins(norbt, c_prim, d_sym, n_pop, q_net, &
                                    dip_basin, g_basin, k_basin, gk_diff, lupri)
    integer, intent(in)  :: norbt, lupri
    real(8), intent(in)  :: c_prim(n_prim, norbt), d_sym(norbt, norbt)
    real(8), intent(out) :: n_pop(n_nuc), q_net(n_nuc), dip_basin(3, n_nuc)
    real(8), intent(out) :: g_basin(n_nuc), k_basin(n_nuc), gk_diff(n_nuc)

    integer :: nleb, ic, irad, ileb, iattr, n_pts, n_fb
    real(8), parameter :: pi_val = 3.14159265358979323846d0
    real(8) :: xyz_leb(3, 256), w_leb(256), pop_fb
    real(8) :: rm, x_cheb, r_val, dr_dx, dx_w, w_rad, w_b, w_tot
    real(8) :: r_pt(3), rho, grho(3), hrho(3, 3), lap, gk, kk

    n_pop     = 0.0d0
    q_net     = 0.0d0
    dip_basin = 0.0d0
    g_basin   = 0.0d0
    k_basin   = 0.0d0
    gk_diff   = 0.0d0
    n_pts     = 0
    n_fb      = 0
    pop_fb    = 0.0d0

    call build_lebedev_grid(aim_nleb, nleb, xyz_leb, w_leb)
    if (nleb /= aim_nleb) then
      ! only two angular grids exist; the requested size is not used
      write(lupri, '(/A,I6,A,I4,A/A)') '@  NOTE: .GRID angular size', aim_nleb, &
        ' replaced by the', nleb, '-point angular grid', &
        '@        (only the 50-point Lebedev grid (N_ang <= 60) and the 242-point product grid exist).'
    end if

    do ic = 1, n_nuc
      if (nuc_z(ic) <= 1) then
        rm = 0.85d0
      else
        rm = 0.90d0 / sqrt(dble(nuc_z(ic)))
      end if

      do irad = 1, aim_nrad
        ! Gauss-Chebyshev 2nd-kind radial grid on (-1, 1) -> (0, inf)
        x_cheb = cos(dble(irad) * pi_val / dble(aim_nrad + 1))
        dx_w   = (pi_val / dble(aim_nrad + 1)) * sin(dble(irad) * pi_val / dble(aim_nrad + 1))
        r_val  = rm * (1.0d0 + x_cheb) / max(1.0d0 - x_cheb, 1.0d-14)
        if (r_val > 18.0d0) cycle
        dr_dx  = 2.0d0 * rm / max((1.0d0 - x_cheb)**2, 1.0d-28)
        w_rad  = r_val * r_val * dr_dx * dx_w

        do ileb = 1, nleb
          r_pt = nuc_xyz(:, ic) + r_val * xyz_leb(:, ileb)
          w_b  = becke_weight(ic, r_pt)
          if (w_b < 1.0d-10) cycle
          w_tot = w_rad * w_leb(ileb) * w_b

          call eval_rho_jet(r_pt, norbt, c_prim, d_sym, .true., &
                            rho, grho, hrho, lap, gk, kk)
          if (abs(rho) * w_tot < 1.0d-13) cycle

          iattr = trace_aim_attractor(r_pt, norbt, c_prim, d_sym)
          n_pts = n_pts + 1
          if (aim_trace_fallback) then
            n_fb   = n_fb + 1
            pop_fb = pop_fb + w_tot * rho
          end if
          n_pop(iattr)        = n_pop(iattr) + w_tot * rho
          dip_basin(:, iattr) = dip_basin(:, iattr) - w_tot * rho * (r_pt - nuc_xyz(:, iattr))
          g_basin(iattr)      = g_basin(iattr) + w_tot * gk
          k_basin(iattr)      = k_basin(iattr) + w_tot * kk
          gk_diff(iattr)      = gk_diff(iattr) + 0.25d0 * w_tot * lap
        end do
      end do
    end do

    do ic = 1, n_nuc
      q_net(ic) = 0.0d0
      if (nuc_is_nucleus(ic)) q_net(ic) = nuc_chg(ic) - n_pop(ic)
    end do

    write(lupri, '(/A,I3,A,I3,A)') &
      '@  AIM Zero-Flux Atomic Basin Properties (N_rad=', aim_nrad, &
      ', N_leb=', nleb, '):'
    write(lupri, '(A)') &
      '@  Atom    N(Omega_A)      Q(Omega_A)      M_1z(Omega_A)    G(Omega_A)     G(A)-K(A)'
    do ic = 1, n_nuc
      if (nuc_is_nucleus(ic)) then
        write(lupri, '(A,I3,1X,A4,5F15.8)') &
          '@', ic, nuc_nam(ic)(1:4), n_pop(ic), q_net(ic), &
          dip_basin(3, ic), g_basin(ic), gk_diff(ic)
      else if (nuc_chg(ic) == 0.0d0) then
        write(lupri, '(A,I3,1X,A4,A)') '@', ic, nuc_nam(ic)(1:4), '    ghost, no basin'
      else
        write(lupri, '(A,I3,1X,A4,A)') '@', ic, nuc_nam(ic)(1:4), '    point charge, no basin'
      end if
    end do
    write(lupri, '(A,F16.8,A,F16.8)') &
      '@  Sum_A N(Omega_A) =', sum(n_pop), '   Sum_A Q(Omega_A) =', sum(q_net)
    if (n_fb > 0) then
      write(lupri, '(A,I8,A,I8,A/A,F14.8,A)') '@  NOTE:', n_fb, ' of', n_pts, &
        ' grid points were not captured by a nucleus along the gradient path', &
        '@        and were assigned to the nearest nucleus (they carry', pop_fb, ' electrons).'
    end if
  end subroutine integrate_aim_basins

  !---------------------------------------------------------------------------
  ! Helper to write formatted arrays in 5-per-line WFX scientific notation
  !---------------------------------------------------------------------------
  subroutine write_wfx_reals(iu, n, arr)
    integer, intent(in) :: iu, n
    real(8), intent(in) :: arr(n)
    integer :: i
    write(iu, '(5(1X,ES24.16E3))') (arr(i), i = 1, n)
  end subroutine write_wfx_reals

  subroutine write_wfx_ints(iu, n, arr)
    integer, intent(in) :: iu, n
    integer, intent(in) :: arr(n)
    integer :: i
    write(iu, '(5(1X,I10))') (arr(i), i = 1, n)
  end subroutine write_wfx_ints

  !---------------------------------------------------------------------------
  ! Trace-sum 2-component complex spinor 1-RDM into real symmetric spatial MO
  ! 1-RDM in the unsorted reference CMO_0 basis:
  !   D_scal(perm(a), perm(b)) = Re[(conjg(U) * D_sp * U^T)_{2a-1,2b-1}
  !                               + (conjg(U) * D_sp * U^T)_{2a,  2b  }]
  !---------------------------------------------------------------------------
  subroutine kr_spinor_rdm_to_scalar(norbt, d_sp, d_scal)
    integer,    intent(in)  :: norbt
    complex(8), intent(in)  :: d_sp(kr_nspinor, kr_nspinor)
    real(8),    intent(out) :: d_scal(norbt, norbt)

    complex(8), allocatable :: u_conj(:,:), tmp(:,:), m_2c(:,:)
    integer :: a, b, pa, pb
    real(8) :: v_ab

    d_scal = 0.0d0
    allocate(u_conj(kr_nspinor, kr_nspinor), &
             tmp(kr_nspinor, kr_nspinor), &
             m_2c(kr_nspinor, kr_nspinor))
    u_conj = conjg(kr_u_spinor)
    call zgemm('N', 'T', kr_nspinor, kr_nspinor, kr_nspinor, dcmplx(1.0d0, 0.0d0), &
               d_sp, kr_nspinor, kr_u_spinor, kr_nspinor, dcmplx(0.0d0, 0.0d0), &
               tmp, kr_nspinor)
    call zgemm('N', 'N', kr_nspinor, kr_nspinor, kr_nspinor, dcmplx(1.0d0, 0.0d0), &
               u_conj, kr_nspinor, tmp, kr_nspinor, dcmplx(0.0d0, 0.0d0), &
               m_2c, kr_nspinor)
    do b = 1, kr_norbt
      pb = kr_orb_perm(b)
      do a = 1, kr_norbt
        pa = kr_orb_perm(a)
        v_ab = dble(m_2c(2*a - 1, 2*b - 1) + m_2c(2*a, 2*b))
        d_scal(pa, pb) = d_scal(pa, pb) + 0.5d0 * v_ab
        d_scal(pb, pa) = d_scal(pb, pa) + 0.5d0 * v_ab
      end do
    end do
    deallocate(u_conj, tmp, m_2c)
  end subroutine kr_spinor_rdm_to_scalar

  !---------------------------------------------------------------------------
  ! Project 2-component Kramers occupied (inactive + active) spinor 2-RDM
  ! onto the real spatial reference MO basis c_prim(:, 1:norbt) for exact
  ! correlated 2-RDM cumulant 3D punctured-Maxwell basin interaction energies (BIE) & AIM-WFX-3.0 export.
  !---------------------------------------------------------------------------
  subroutine kr_spinor_rdm2_to_scalar(norbt, d_scal_ref, rdm1_sp_act, rdm2_sp_act, &
                                      n_act_out, act_idx_out, p2_act_out)
    integer,    intent(in)  :: norbt
    real(8),    intent(in)  :: d_scal_ref(norbt, norbt)
    complex(8), intent(in)  :: rdm1_sp_act(max(1, kr_nact_sp), max(1, kr_nact_sp))
    complex(8), intent(in)  :: rdm2_sp_act(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                                           max(1, kr_nact_sp), max(1, kr_nact_sp))
    integer,    intent(out) :: n_act_out
    integer,    intent(out) :: act_idx_out(norbt)
    real(8), allocatable, intent(out) :: p2_act_out(:,:,:,:)

    integer :: nin_sp, n_occ_sp, m_sub, m2, occ2
    integer :: a, b, pa, i, j, t, u, v, w, p, q, uv, vu, xy, yx, pq
    integer :: inv_perm(norbt)
    real(8) :: orb_w(norbt)
    complex(8), allocatable :: g2_occ(:,:,:,:), m_pair(:,:), t_mid(:,:), p_flat(:,:)

    nin_sp   = 2 * kr_ninact
    n_occ_sp = nin_sp + kr_nact_sp
    n_act_out   = 0
    act_idx_out = 0
    if (n_occ_sp <= 0 .or. kr_nelec_tot < 1) then
      allocate(p2_act_out(1, 1, 1, 1))
      p2_act_out = 0.0d0
      return
    end if

    inv_perm = 1
    orb_w    = 0.0d0
    do a = 1, kr_norbt
      pa = kr_orb_perm(a)
      inv_perm(pa) = a
      do p = 1, n_occ_sp
        orb_w(pa) = orb_w(pa) + abs(kr_u_spinor(2*a - 1, p))**2 + &
                                abs(kr_u_spinor(2*a,     p))**2
      end do
      orb_w(pa) = orb_w(pa) + sum(abs(d_scal_ref(:, pa)))
    end do

    do pa = 1, norbt
      if (orb_w(pa) > 1.0d-14) then
        n_act_out = n_act_out + 1
        act_idx_out(n_act_out) = pa
      end if
    end do

    if (n_act_out <= 0) then
      allocate(p2_act_out(1, 1, 1, 1))
      p2_act_out = 0.0d0
      return
    end if

    allocate(g2_occ(n_occ_sp, n_occ_sp, n_occ_sp, n_occ_sp))
    g2_occ = dcmplx(0.0d0, 0.0d0)

    ! 1. Inactive-inactive spinor Coulomb & exchange
    do j = 1, nin_sp
      do i = 1, nin_sp
        if (i == j) cycle
        g2_occ(i, i, j, j) = g2_occ(i, i, j, j) + dcmplx(1.0d0, 0.0d0)
        g2_occ(i, j, j, i) = g2_occ(i, j, j, i) - dcmplx(1.0d0, 0.0d0)
      end do
    end do

    ! 2. Inactive-active spinor Coulomb & exchange
    if (nin_sp > 0 .and. kr_nact_sp > 0) then
      do u = 1, kr_nact_sp
        do t = 1, kr_nact_sp
          if (abs(dble(rdm1_sp_act(t, u))) + abs(aimag(rdm1_sp_act(t, u))) <= 1.0d-18) cycle
          do i = 1, nin_sp
            g2_occ(i, i, nin_sp + t, nin_sp + u) = &
              g2_occ(i, i, nin_sp + t, nin_sp + u) + rdm1_sp_act(t, u)
            g2_occ(nin_sp + t, nin_sp + u, i, i) = &
              g2_occ(nin_sp + t, nin_sp + u, i, i) + rdm1_sp_act(t, u)
            g2_occ(i, nin_sp + u, nin_sp + t, i) = &
              g2_occ(i, nin_sp + u, nin_sp + t, i) - rdm1_sp_act(t, u)
            g2_occ(nin_sp + t, i, i, nin_sp + u) = &
              g2_occ(nin_sp + t, i, i, nin_sp + u) - rdm1_sp_act(t, u)
          end do
        end do
      end do
    end if

    ! 3. Correlated active-active spinor 2-RDM
    if (kr_nact_sp > 0) then
      do w = 1, kr_nact_sp
        do v = 1, kr_nact_sp
          do u = 1, kr_nact_sp
            do t = 1, kr_nact_sp
              g2_occ(nin_sp + t, nin_sp + u, nin_sp + v, nin_sp + w) = &
                rdm2_sp_act(t, u, v, w)
            end do
          end do
        end do
      end do
    end if

    m_sub = n_act_out
    m2    = m_sub * m_sub
    occ2  = n_occ_sp * n_occ_sp
    allocate(m_pair(m2, occ2), t_mid(m2, occ2), p_flat(m2, m2), &
             p2_act_out(m_sub, m_sub, m_sub, m_sub))

    do q = 1, n_occ_sp
      do p = 1, n_occ_sp
        pq = (q - 1) * n_occ_sp + p
        do v = 1, m_sub
          b = inv_perm(act_idx_out(v))
          do u = 1, m_sub
            a  = inv_perm(act_idx_out(u))
            uv = (v - 1) * m_sub + u
            m_pair(uv, pq) = conjg(kr_u_spinor(2*a - 1, p)) * kr_u_spinor(2*b - 1, q) + &
                             conjg(kr_u_spinor(2*a,     p)) * kr_u_spinor(2*b,     q)
          end do
        end do
      end do
    end do

    call zgemm('N', 'N', m2, occ2, occ2, dcmplx(1.0d0, 0.0d0), m_pair, m2, &
               g2_occ, occ2, dcmplx(0.0d0, 0.0d0), t_mid, m2)
    call zgemm('N', 'T', m2, m2, occ2, dcmplx(1.0d0, 0.0d0), t_mid, m2, &
               m_pair, m2, dcmplx(0.0d0, 0.0d0), p_flat, m2)

    do v = 1, m_sub
      do u = 1, m_sub
        xy = (v - 1) * m_sub + u
        yx = (u - 1) * m_sub + v
        do j = 1, m_sub
          do i = 1, m_sub
            uv = (j - 1) * m_sub + i
            vu = (i - 1) * m_sub + j
            p2_act_out(i, j, u, v) = 0.25d0 * dble( &
              p_flat(uv, xy) + p_flat(vu, xy) + p_flat(uv, yx) + p_flat(vu, yx))
          end do
        end do
      end do
    end do

    deallocate(g2_occ, m_pair, t_mid, p_flat)
  end subroutine kr_spinor_rdm2_to_scalar

#ifdef VAR_AIM_DIRECT
  !---------------------------------------------------------------------------
  ! Execute ISO C17 AIM topology + zero-flux basin + 3D punctured-Maxwell basin interaction energies (BIE)
  ! directly in memory via aim_wfn_create_raw_prims + aim_wfn_set_active_2rdm
  ! (even when .NOWFX is active; optionally cross-checks DALTON.wfx roundtrip).
  !---------------------------------------------------------------------------
  subroutine run_inmemory_aim_bie(norbt, c_prim, d_target, n_elec, e_tot_ref, &
                                  has_2rdm, n_inact_q, inact_idx_1b, &
                                  n_act_q, act_idx_1b, p2_chem_4d, lupri, refused)
    integer, intent(in) :: norbt, n_elec, n_inact_q, n_act_q, lupri
    logical, intent(out) :: refused
    real(8), intent(in) :: c_prim(n_prim, norbt), d_target(norbt, norbt), e_tot_ref
    logical, intent(in) :: has_2rdm
    integer, intent(in) :: inact_idx_1b(max(1, n_inact_q)), act_idx_1b(max(1, n_act_q))
    real(8), intent(in) :: p2_chem_4d(max(1, n_act_q), max(1, n_act_q), &
                                      max(1, n_act_q), max(1, n_act_q))

    type(c_ptr) :: ctx, wfn_mem, wfn_wfx, inact_ptr
    integer(c_int32_t) :: st_c, rc_c, do_bie_c, n_cps_c, nbrc_c(4), euler_c
    integer :: n_missing, n_extra
    real(8) :: gap(4, n_nuc), extra(4, MAX_EXTRA_AIM)
    integer(c_int32_t) :: fmt_wfx_c, rep_wfx_c, st_wfx_c
    real(c_double)     :: oerr_c, oerr_wfx_c, summary_c(4), summary_wfx_c(4)
    real(c_double),     allocatable         :: report_c(:,:), report_wfx_c(:,:)
    integer(c_int32_t) :: n_unique_c, n_unconv_c, n_unconv_wfx_c, rc_basin_c
    logical :: with_bie

    real(c_double),     allocatable         :: z_c(:), xyz_c(:)
    integer(c_int32_t), allocatable, target :: inact0_c(:), act0_c(:)
    real(c_double),     allocatable, target :: c_prim_c(:)
    real(c_double),     allocatable, target :: d1_act_c(:), p2_act_c(:)
    type(aim_atom_result_t), allocatable    :: atoms_mem(:), atoms_wfx(:)
    type(aim_cp_t),          allocatable    :: cps_mem(:)

    integer :: i, j, k, l, idx
    real(8) :: sum_n, sum_q, sum_g, sum_v_bie, sum_e_bie, ellip_cp
    real(8) :: max_dn_wfx, max_debie_wfx, tr_p2
    character(len=20) :: fmt_label

    refused = .false.
    allocate(z_c(n_nuc), xyz_c(3 * n_nuc), c_prim_c(norbt * n_prim), &
             atoms_mem(n_nuc), cps_mem(max(256, 32 * n_nuc + 64)))

    do i = 1, n_nuc
      z_c(i) = nuc_chg(i)
      xyz_c(3*(i - 1) + 1) = nuc_xyz(1, i)
      xyz_c(3*(i - 1) + 2) = nuc_xyz(2, i)
      xyz_c(3*(i - 1) + 3) = nuc_xyz(3, i)
    end do

    ! the active 2-RDM is given with the orbitals in this order
    do i = 1, norbt
      do j = 1, n_prim
        c_prim_c((i - 1) * n_prim + j) = c_prim(j, i)
      end do
    end do

    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, int(aim_nthreads, c_int32_t))
    if (.not. c_associated(ctx)) then
      call quit('**AIM .DIRECT: aim_ctx_create failed')
    end if

    call aim_build_raw_wfn(norbt, c_prim, d_target, wfn_mem, oerr_c, st_c)
    if (.not. c_associated(wfn_mem) .or. st_c /= AIM_OK) then
      call aim_ctx_destroy(ctx)
      write(lupri, '(/A,I6,A,1P,D14.5)') &
        ' **AIM .DIRECT ERROR: aim_wfn_create_raw_prims failed, status =', &
        st_c, ' ortho_err =', oerr_c
      call quit('**AIM .DIRECT: aim_wfn_create_raw_prims failed')
    end if

    tr_p2 = 0.0d0
    if (has_2rdm .and. n_act_q > 0) then
      allocate(inact0_c(max(1, n_inact_q)), act0_c(n_act_q), &
               d1_act_c(n_act_q * n_act_q), p2_act_c(n_act_q**4))
      do i = 1, n_inact_q
        inact0_c(i) = int(inact_idx_1b(i) - 1, c_int32_t)
      end do
      do i = 1, n_act_q
        act0_c(i) = int(act_idx_1b(i) - 1, c_int32_t)
      end do
      do i = 1, n_act_q
        do j = 1, n_act_q
          d1_act_c((i - 1) * n_act_q + j) = d_target(act_idx_1b(i), act_idx_1b(j))
        end do
      end do
      idx = 0
      do i = 1, n_act_q
        do j = 1, n_act_q
          do k = 1, n_act_q
            do l = 1, n_act_q
              idx = idx + 1
              p2_act_c(idx) = p2_chem_4d(i, j, k, l)
              if (i == j .and. k == l) tr_p2 = tr_p2 + p2_chem_4d(i, j, k, l)
            end do
          end do
        end do
      end do

      inact_ptr = c_null_ptr
      if (n_inact_q > 0) inact_ptr = c_loc(inact0_c(1))
      rc_c = aim_wfn_set_active_2rdm( &
               wfn_mem, int(n_inact_q, c_int32_t), inact_ptr, &
               int(n_act_q, c_int32_t), c_loc(act0_c(1)), &
               c_loc(c_prim_c(1)), c_loc(d1_act_c(1)), c_loc(p2_act_c(1)))
      deallocate(inact0_c, act0_c, d1_act_c, p2_act_c)
      if (rc_c /= AIM_OK) then
        call aim_wfn_destroy(wfn_mem)
        call aim_ctx_destroy(ctx)
        write(lupri, '(/A,I6)') &
          ' **AIM .DIRECT ERROR: aim_wfn_set_active_2rdm failed, status =', rc_c
        call quit('**AIM .DIRECT: aim_wfn_set_active_2rdm failed')
      end if
    end if

    write(lupri, '(/A)') &
      ' --------------------------------------------------------------------'
    write(lupri, '(A,I2,A,I2,A)') &
      '@  AIM In-Memory C17 Engine (linalg_tier=', aim_linalg_tier(), &
      ', adaptive quadrature, threads=', aim_nthreads, ')'
    write(lupri, '(A,1P,D14.5,A,L1)') &
      '@  AIM Raw-Prim Orthonorm. max|C S C^T - I| =', oerr_c, &
      '   Disk-Free(.NOWFX) =', (.not. laim_wfx)
    if (has_2rdm .and. n_act_q > 0) then
      write(lupri, '(A,I4,A,I4,A,F16.10)') &
        '@  AIM Active 2-RDM Cumulant: N_inact =', n_inact_q, &
        '   N_act =', n_act_q, '   Tr(P2_act) =', tr_p2
    end if

    n_cps_c = aim_find_critical_points(ctx, wfn_mem, int(size(cps_mem), c_int32_t), cps_mem, nbrc_c, euler_c)
    if (n_cps_c < 0) then
      write(lupri, '(A,I6)') '@  AIM WARNING: critical-point search failed, status =', n_cps_c
    else if (euler_c /= 1) then
      write(lupri, '(A)') '@  AIM WARNING: Poincare-Hopf sum is not 1: critical points are missing'
    end if
    if (n_cps_c > 0) then
      write(lupri, '(A,4I4,A,I3)') &
        '@  AIM Topology (n, b, r, c) =', &
        nbrc_c(1), nbrc_c(2), nbrc_c(3), nbrc_c(4), &
        '   Euler (n-b+r-c) =', euler_c
      do i = 1, n_cps_c
        if (cps_mem(i)%cp_type == AIM_CP_BOND) then
          if (abs(cps_mem(i)%hess_eig(2)) > 1.0d-14) then
            ellip_cp = abs(cps_mem(i)%hess_eig(1) / cps_mem(i)%hess_eig(2) - 1.0d0)
          else
            ellip_cp = 0.0d0
          end if
          write(lupri, '(A,3F11.6,A,F13.8,A,F13.8,A,1P,D11.3,A,D10.2)') &
            '@  AIM (3,-1) BCP r_b =', &
            cps_mem(i)%xyz(1), cps_mem(i)%xyz(2), cps_mem(i)%xyz(3), &
            '  rho =', cps_mem(i)%rho, '  lap =', cps_mem(i)%laplacian, &
            '  ellip =', ellip_cp, '  r_K =', cps_mem(i)%krawczyk_radius
        end if
      end do
    end if

    ! the verdict, before any integration: the shells of replaced cores first
    if (aim_cores_replaced()) refused = aim_shell_refused(ctx, wfn_mem, lupri)
    if (.not. refused .and. n_cps_c < 0) then
      write(lupri, '(/A,I0,A)') '@  AIM REFUSED (status ', AIM_STATUS_REFUSED, &
        '): no atomic basins: the maxima cannot be verified without the critical-point search.'
      refused = .true.
    else if (.not. refused) then
      call aim_search_maxima(n_cps_c, cps_mem, n_missing, gap, n_extra, extra)
      refused = n_missing > 0 .or. n_extra > 0
      if (refused) call aim_print_refusal(lupri, n_missing, gap, n_extra, extra)
    end if
    if (refused) then
      write(lupri, '(A)') &
        ' --------------------------------------------------------------------'
      call aim_wfn_destroy(wfn_mem)
      call aim_ctx_destroy(ctx)
      deallocate(z_c, xyz_c, c_prim_c, atoms_mem, cps_mem)
      return
    end if

    ! with a replaced core no interaction energies: the pseudopotential's one-electron operator is not in the
    ! partition, and they would miss it (HF with an ECP on F: their sum is 1.4 hartree below the total energy)
    with_bie = laim_bie3d .and. .not. aim_cores_replaced()
    do_bie_c = merge(1_c_int32_t, 0_c_int32_t, with_bie)
    ! every atom is integrated by itself (no symmetry reuse), to tol_E = 3e-4 hartree,
    ! keeping each basin's convergence report
    allocate(report_c(9, n_nuc))
    rc_c = aim_host_integrate_basins( &
             ctx, wfn_mem, z_c, xyz_c, &
             do_bie_c, AIM_SYM_MAXIMAL, 1_c_int32_t, atoms_mem, n_unique_c, &
             c_null_ptr, summary_c, report_c, n_unconv_c)
    rc_basin_c = rc_c
    if (rc_c == AIM_ERR_UNSUPPORTED) then
      write(lupri, '(/A)') '@  AIM WARNING: BIE not available (status -8): the data do not determine the'
      write(lupri, '(A)')  '@  pair density (e.g. fractional occupations without an active 2-RDM); V_BIE, E_BIE are NaN'
    else if (rc_c /= AIM_OK) then
      call aim_wfn_destroy(wfn_mem)
      call aim_ctx_destroy(ctx)
      write(lupri, '(/A,I6)') &
        ' **AIM .DIRECT ERROR: basin integration failed, status =', rc_c
      call quit('**AIM .DIRECT: basin integration failed')
    end if

    if (aim_cores_replaced()) then
      if (aim_flux_refused(atoms_mem, lupri)) then
        refused = .true.
        write(lupri, '(A)') &
          ' --------------------------------------------------------------------'
        call aim_wfn_destroy(wfn_mem)
        call aim_ctx_destroy(ctx)
        deallocate(z_c, xyz_c, c_prim_c, atoms_mem, cps_mem, report_c)
        return
      end if
    end if

    if (with_bie) then
      write(lupri, '(/A)') &
        '@  AIM Atomic Basins & 3D Punctured-Maxwell Basin Interaction Energies (au):'
      write(lupri, '(A)') &
        '@  Atom       N(Omega_A)        Q(Omega_A)       M_1z(Omega_A)      G(Omega_A)' // &
        '        L(Omega_A)       V_BIE(Omega_A)     E_BIE(Omega_A)'
      do i = 1, n_nuc
        write(lupri, '(A,I3,1X,A4,7F18.10)') &
          '@', i, nuc_nam(i)(1:4), atoms_mem(i)%N, atoms_mem(i)%q, &
          atoms_mem(i)%dipole(3), atoms_mem(i)%G, atoms_mem(i)%L, &
          atoms_mem(i)%V_BIE, atoms_mem(i)%E_BIE
      end do
    else
      write(lupri, '(/A)') &
        '@  AIM Atomic Basin Properties (au):'
      write(lupri, '(A)') &
        '@  Atom       N(Omega_A)        Q(Omega_A)       M_1z(Omega_A)      G(Omega_A)' // &
        '        K(Omega_A)        L(Omega_A)'
      do i = 1, n_nuc
        write(lupri, '(A,I3,1X,A4,6F18.10)') &
          '@', i, nuc_nam(i)(1:4), atoms_mem(i)%N, atoms_mem(i)%q, &
          atoms_mem(i)%dipole(3), atoms_mem(i)%G, atoms_mem(i)%K, atoms_mem(i)%L
      end do
    end if
    ! a nucleus without an attractor of its own has a row, but no basin (aim_atom_result.host_basin)
    do i = 1, n_nuc
      if (atoms_mem(i)%host_basin > 0) then
        write(lupri, '(A,I3,1X,A4,A,I3)') '@  AIM NOTE: atom', i, nuc_nam(i)(1:4), &
          ' has no basin of its own: its nucleus lies in the basin of atom', atoms_mem(i)%host_basin
      else if (atoms_mem(i)%host_basin < 0) then
        write(lupri, '(A,I3,1X,A4,A)') '@  AIM NOTE: atom', i, nuc_nam(i)(1:4), &
          ' could not be assigned to a basin; its row keeps its nuclear terms'
      end if
    end do

    sum_n     = sum(atoms_mem(1:n_nuc)%N)
    sum_q     = sum(atoms_mem(1:n_nuc)%q)
    sum_g     = sum(atoms_mem(1:n_nuc)%G)
    sum_v_bie = sum(atoms_mem(1:n_nuc)%V_BIE)
    sum_e_bie = sum(atoms_mem(1:n_nuc)%E_BIE)

    write(lupri, '(A,F18.12,A,I5,A,1P,D14.5)') &
      '@  AIM Sum_A N(Omega_A)  =', sum_n, '   N_elec =', n_elec, &
      '   dN =', sum_n - dble(n_elec)
    write(lupri, '(A,F18.12,A,1P,D14.5,A,D14.5)') &
      '@  AIM Sum_A Q(Omega_A)  =', sum_q, &
      '   Sum_A L =', summary_c(2), '   max|L| =', summary_c(4)
    if (with_bie) then
      write(lupri, '(A,F18.12,A,F18.12)') &
        '@  AIM Sum_A G(Omega_A)  =', sum_g, &
        '   Sum_A V_BIE(Omega_A) =', sum_v_bie
      write(lupri, '(A,F18.12,A,F18.12,A,1P,D14.5)') &
        '@  AIM Sum_A E_BIE(A)    =', sum_e_bie, &
        '   E_ref(Dalton) =', e_tot_ref, '   dE_BIE =', sum_e_bie - e_tot_ref
    end if

    if (aim_cores_replaced()) then
      write(lupri, '(A)') '@  AIM No basin interaction energies: at least one atom has a pseudopotential, whose&
        & one-electron operator is not partitioned.'
      write(lupri, '(A)') '@  AIM Kinetic integrals and L(Omega) are those of the valence density.'
      write(lupri, '(A)') '@  AIM Basin Convergence (tol_N = 5.0D-05 e, max. 400000 rays/atom):'
    else
      write(lupri, '(A)') &
        '@  AIM Basin Convergence (tol_N = 5.0D-05 e, tol_E = 3.0D-04 Ha, max. 400000 rays/atom):'
    end if
    write(lupri, '(A)') &
      '@  Atom  Conv   AngErr N    AngErr E    RadErr N    RadErr L    RadErr E   BadPanels      Rays'
    do i = 1, n_nuc
      if (aim_cores_replaced()) then
        write(lupri, '(A,I4,1X,L2,1P,D12.2,A12,2D12.2,A12,I12,I10)') &
          '@', i, report_c(9, i) > 0.5d0, report_c(4, i), '           -', &
          report_c(1, i), report_c(2, i), '           -', &
          nint(report_c(8, i)), nint(report_c(6, i))
      else
        write(lupri, '(A,I4,1X,L2,1P,5D12.2,I12,I10)') &
          '@', i, report_c(9, i) > 0.5d0, report_c(4, i), report_c(5, i), &
          report_c(1, i), report_c(2, i), report_c(3, i), &
          nint(report_c(8, i)), nint(report_c(6, i))
      end if
    end do
    if (sum(report_c(8, 1:n_nuc)) > 0.5d0) then
      write(lupri, '(A,I0,A)') '@  AIM NOTE: ', nint(sum(report_c(8, 1:n_nuc))), &
        ' radial panels (or rays with over 16 segments) were accepted unconverged'
    end if
    if (n_unconv_c > 0) then
      write(lupri, '(A,I0,A)') '@  AIM WARNING: ', n_unconv_c, &
        ' atomic basins did NOT converge; their values and the sums are outside tolerance'
      if (aim_cores_replaced()) call aim_print_unverified(lupri)
    else
      write(lupri, '(A)') '@  AIM: all atomic basins met the angular tolerances'
    end if

    ! If .WFX also wrote aim_wfx_file, verify exact in-memory vs disk AIM-WFX-3.0 parity
    if (laim_wfx) then
      allocate(atoms_wfx(n_nuc))
      wfn_wfx = aim_load_file_f(trim(aim_wfx_file), fmt_wfx_c, oerr_wfx_c, &
                                rep_wfx_c, st_wfx_c)
      if (c_associated(wfn_wfx) .and. st_wfx_c == AIM_OK) then
        allocate(report_wfx_c(9, n_nuc))
        rc_c = aim_host_integrate_basins( &
                 ctx, wfn_wfx, z_c, xyz_c, &
                 do_bie_c, AIM_SYM_MAXIMAL, 1_c_int32_t, atoms_wfx, n_unique_c, &
                 c_null_ptr, summary_wfx_c, report_wfx_c, n_unconv_wfx_c)
        if (rc_c /= AIM_OK .and. rc_c /= AIM_ERR_UNSUPPORTED) then
          write(lupri, '(A,I6)') '@  AIM WARNING: basin integration of the WFX re-read failed, status =', rc_c
        else if (n_unconv_wfx_c > 0) then
          write(lupri, '(A,I0,A)') '@  AIM WARNING: ', n_unconv_wfx_c, &
            ' atomic basins of the WFX re-read did NOT converge'
        end if
        deallocate(report_wfx_c)
        if (rc_c == AIM_OK .or. rc_c == AIM_ERR_UNSUPPORTED) then
          if (fmt_wfx_c == AIM_FMT_AIM_WFX_3) then
            fmt_label = 'AIM-WFX-3.0'
          else if (fmt_wfx_c == AIM_FMT_PGA_WFX_2_0) then
            fmt_label = 'PGA-WFX-2.0'
          else
            fmt_label = 'WFX-1.0'
          end if
          max_dn_wfx    = maxval(abs(atoms_mem(1:n_nuc)%N     - atoms_wfx(1:n_nuc)%N))
          max_debie_wfx = maxval(abs(atoms_mem(1:n_nuc)%E_BIE - atoms_wfx(1:n_nuc)%E_BIE))
          if (aim_cores_replaced()) then
            write(lupri, '(A,A,A,1P,D14.5)') &
              '@  AIM In-Memory vs WFX  : fmt = ', trim(fmt_label), '   max|dN| =', max_dn_wfx
          else if (rc_c == AIM_OK .and. rc_basin_c == AIM_OK) then
            write(lupri, '(A,A,A,1P,D14.5,A,D14.5)') &
              '@  AIM In-Memory vs WFX  : fmt = ', trim(fmt_label), &
              '   max|dN| =', max_dn_wfx, '   max|dE_BIE| =', max_debie_wfx
          else
            write(lupri, '(A,A,A,1P,D14.5,A,I4,A,I4)') &
              '@  AIM In-Memory vs WFX  : fmt = ', trim(fmt_label), '   max|dN| =', max_dn_wfx, &
              '   dE_BIE not available; status in memory =', rc_basin_c, ', file =', rc_c
          end if
        end if
        call aim_wfn_destroy(wfn_wfx)
      else
        write(lupri, '(A,I6)') '@  AIM WARNING: the WFX file could not be re-read by libaim, status =', st_wfx_c
        if (c_associated(wfn_wfx)) call aim_wfn_destroy(wfn_wfx)
      end if
      deallocate(atoms_wfx)
    end if
    write(lupri, '(A)') &
      ' --------------------------------------------------------------------'

    call aim_wfn_destroy(wfn_mem)
    call aim_ctx_destroy(ctx)
    deallocate(z_c, xyz_c, c_prim_c, atoms_mem, cps_mem, report_c)
  end subroutine run_inmemory_aim_bie
#endif

  !---------------------------------------------------------------------------
  ! Main **AIM Execution Driver (called from EXEAIM in dalgnr.F)
  !---------------------------------------------------------------------------
  subroutine aim_drv(wrk, lfree)
    integer, intent(in)    :: lfree
    real(8), intent(inout) :: wrk(lfree)

    integer :: nsym, norbt, nbast, ncmot, nisht, nasht, nocct, nssht, nactel, mctype
    integer :: nwopt, nwoph, nnorbt, nnorbx, n2orbx, nnashx, n2ashx, nnbasx, n2basx
    integer :: maxmac, imccno, lupri, luw4, lusifc
    integer :: nish(8), nash(8), nocc(8), nssh(8), norb(8), nbas(8)
    integer :: iorb(8), ibas(8), icmo(8), iiorb(8), iash(8)
    integer :: isx(2048), isw(2048), ismo(2048), jwop(2, 65536), muld2h(8, 8)
    character(len=3) :: rep(0:7)
    real(8) :: potnuc, thrmc, emy_std, eact_std, emcscf_std, antsym
    integer :: istate_std, ispin_std, nactel_std, lsym_std, ksymp
    logical :: found_samc, found_kr, found_std, found_kin, is_sa_mode, is_kr_mode

    integer :: nfld, i, j, k, isym, p_i, q_j, iu_wfx, ios, info
    integer :: k_target, n_elec, n_alpha, n_beta, mult_ref, n_pert, n_no_occ
    integer :: n_act_orb, n2_sp, n_inact_q, n_act_q, n_ens_deg, n_atoms_chk, target_ord
    integer :: n_basis_shells, n_basis_primitives, n_k2rdm
    logical :: use_ens_avg, has_aim_2rdm, has_kr_state_2rdm, has_kr_pair_data
    logical :: has_sirifc, has_ao1e, emit_pair_unavail
    logical :: is_dft_wf, is_srdft_wf, is_mp2_wf, is_cc_wf, is_ci_wf, is_mc_wf
    real(8) :: efld(32), dipnuc(3), e_ext(3), b_ext(3), efg_ext(6), w_sum
    character(len=8) :: lfld(32)
    character(len=16) :: st_label
    character(len=32) :: wfx_model
    real(8) :: max_so_err, max_mo_err, max_sp_err, net_chg, e_tot_ref, t_kin_ref, virial_ref
    real(8) :: ddot
    type(aim_native_terms_t) :: nterms
    type(aim_operator_t)     :: nop
    real(8) :: gexp_nuc(MAX_NUC_AIM), r_gauge_wfx(3), e_scf_ref
    integer :: iecp_nuc(MAX_NUC_AIM), ncore_nuc(MAX_NUC_AIM), igauss_nuc, n_nuc_model
    character(len=32) :: terms_state
    integer,   allocatable :: sa_mult_arr(:), sa_root_arr(:)
    character(len=3),  allocatable :: sa_irrep_arr(:)
    character(len=16), allocatable :: sa_lab_arr(:)
    real(8),   allocatable :: sa_en_arr(:)
    logical,   allocatable :: sa_spin_arr(:)

    real(8), allocatable :: cmo_use(:), dv_std(:), fock_std(:)
    integer, allocatable :: basis_shell_center(:), basis_shell_l(:), basis_shell_cart(:)
    integer, allocatable :: basis_shell_group(:), basis_shell_norm(:), basis_shell_offsets(:)
    real(8), allocatable :: basis_shell_exponents(:), basis_shell_coefficients(:)
    real(8), allocatable :: t_prim_so(:,:), s_so(:,:), c_so(:,:), c_prim(:,:)
    real(8), allocatable :: s_raw(:,:), s_chk(:,:), s_mo(:,:), d_kr_tmp(:,:)
    real(8), allocatable :: d_target(:,:), d_unrel_k(:,:), f_mo(:,:), kin_mo(:,:)
    real(8), allocatable :: u_no(:,:), occ_no(:), eps_no(:), c_no(:,:), work_ev(:)
    real(8), allocatable :: row_buf(:), sp_qbuf(:), sp_rdm_buf(:)
    real(8), allocatable :: k2rdm_re(:), k2rdm_im(:)
    real(8), allocatable :: ens_w(:), p2_aim(:,:,:,:)
    complex(8), allocatable :: c_sp_alpha(:,:), c_sp_beta(:,:), s_sp_chk(:,:), s_raw_z(:,:), tmp_sp(:,:)
    complex(8), allocatable :: kr_rdm1_use(:,:), kr_rdm2_use(:,:,:,:)
    integer, allocatable :: idx_no(:), act_idx(:), inact_idx_q(:), act_idx_q(:)
    integer :: myrank_mpi, nprocs_mpi

    ! AIM BCP, IAS wall-breathing & Basin arrays
    integer :: n_bcp, bcp_pair(2, MAX_BCP_AIM), ilr, ibcp
    real(8) :: bcp_xyz(3, MAX_BCP_AIM), bcp_rho(MAX_BCP_AIM), bcp_lap(MAX_BCP_AIM)
    real(8) :: bcp_evals(3, MAX_BCP_AIM), bcp_nvec(3, MAX_BCP_AIM)
    real(8) :: bcp_v1(3, MAX_BCP_AIM), bcp_v2(3, MAX_BCP_AIM)
    real(8) :: bcp_g(MAX_BCP_AIM), bcp_k(MAX_BCP_AIM)
    real(8) :: r_ias(3), rho0_ias, g0_ias(3), h0_ias(3, 3), lap0_ias, gk0, kk0
    real(8) :: rho1_bcp, g1_bcp(3), rho1_ias, g1_ias(3), n_ias(3)
    real(8) :: un_bcp, un_ias, j_ctocd(3), r_gauge(3), r_now(3)
    logical :: found_bz
    logical :: tables_checked, tables_refused
    real(8), allocatable :: d1_sym(:,:), d_rho0(:,:)
    real(8), allocatable :: n_pop(:), q_net(:), dip_basin(:,:), g_basin(:), k_basin(:), gk_diff(:)

    call samc_get_mpi_info(myrank_mpi, nprocs_mpi)
    if (myrank_mpi /= 0) return

    inquire(file='SIRIFC', exist=has_sirifc)
    call samc_get_wf_flags(is_dft_wf, is_srdft_wf, is_mp2_wf, is_cc_wf, &
                           is_ci_wf, is_mc_wf, n_atoms_chk, has_ao1e)
    if (laim_env_auto .and. .not. laim_explicit) then
      if (.not. has_sirifc .or. .not. has_ao1e .or. &
          n_atoms_chk <= 0 .or. n_atoms_chk > MAX_NUC_AIM) then
        return
      end if
    end if

    allocate(cmo_use(262144), dv_std(4096), fock_std(262144))
    cmo_use = 0.0d0; dv_std = 0.0d0; fock_std = 0.0d0

    ! Ensure SIRIUS dimensions are initialized even if restarting
    call samc_read_std_sirifc(found_std, potnuc, emy_std, eact_std, emcscf_std, &
                              istate_std, ispin_std, nactel_std, lsym_std, &
                              cmo_use, dv_std, fock_std, wrk, lfree)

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
    call krgasscf_read_sirifc(lusifc, found_kr)
    is_kr_mode = (found_kr .and. kr_active .and. kr_nroots > 0)
    is_sa_mode = (.not. is_kr_mode .and. found_samc .and. sa_nstates > 0)

    if (laim_env_auto .and. .not. laim_explicit) then
      if ((.not. found_std .and. .not. is_sa_mode .and. .not. is_kr_mode) .or. &
          nsym <= 0 .or. norbt <= 0 .or. nbast <= 0 .or. &
          ncmot > 262144 .or. n2orbx > 262144 .or. nnashx > 4096) then
        deallocate(cmo_use, dv_std, fock_std)
        return
      end if
    end if

    if (laim_explicit) then
      write(lupri, '(//A/A/A)') &
        ' ====================================================================', &
        '   DALTON Native External-Field AIM & AIM-WFX-3.0 Exporter (**AIM)', &
        ' ===================================================================='
    end if

    ! Say so if the reference wave function is not converged
    if (is_kr_mode .and. kr_grdnrm > thrmc) then
      write(lupri, '(/A,1P,D10.3,A,D10.3,A)') &
        '@  WARNING: the KR-SA-GASSCF wave function analysed here is not converged (||g|| =', &
        kr_grdnrm, ' >', thrmc, ')'
    else if (is_sa_mode .and. sa_grdnrm > thrmc) then
      write(lupri, '(/A,1P,D10.3,A,D10.3,A)') &
        '@  WARNING: the SA-MCSCF wave function analysed here is not converged (||g|| =', &
        sa_grdnrm, ' >', thrmc, ')'
    end if

    ! Automatically run coupled-perturbed Z-vector / state-interaction when needed
    if (is_kr_mode .and. .not. krrsp_ready) then
      call krrsp_drv(wrk, lfree)
    else if (is_sa_mode .and. .not. rsp_samc_ready) then
      call samcrsp_drv(wrk, lfree)
    else if (.not. is_kr_mode .and. .not. is_sa_mode .and. &
             (laim_extfield .or. laim_ctocd) .and. .not. rsp_lr_ready) then
      call samcrsp_compute_rhf_lr(laim_ctocd, wrk, lfree)
    else if (.not. is_kr_mode .and. .not. is_sa_mode .and. &
             laim_ctocd .and. .not. lsamc_mag_lr) then
      ! (not for an SA-MCSCF ensemble: its magnetic response must come from
      ! .SAMCRSP, not from the single-determinant helper)
      call samcrsp_compute_rhf_lr(.true., wrk, lfree)
    end if

    if (is_kr_mode) then
      cmo_use(1:ncmot) = kr_cmo_0(1:ncmot)
    else if (is_sa_mode) then
      cmo_use(1:ncmot) = sa_cmo(1:ncmot)
    end if

    call samc_ensure_prop_ints(.false., .false., .true., wrk, lfree)

    !-------------------------------------------------------------------------
    ! 1. Unfold contracted spherical/symmetry AOs to unnormalized Cartesian GTOs
    !-------------------------------------------------------------------------
    allocate(t_prim_so(MAX_PRIM_AIM, nbast), s_so(nbast, nbast), &
             c_so(nbast, norbt))
    t_prim_so = 0.0d0
    s_so      = 0.0d0
    call samc_extract_primitives(MAX_NUC_AIM, MAX_PRIM_AIM, &
                                 n_nuc, nuc_z, nuc_chg, nuc_xyz, nuc_nam, &
                                 n_prim, prim_cent, prim_lmn, prim_exp, &
                                 nbast, t_prim_so, s_so)
    do i = 1, n_nuc
      nuc_is_nucleus(i) = nuc_chg(i) > 0.0d0 .and. any(prim_cent(1:n_prim) == i)
    end do
    call samc_get_nuc_model(MAX_NUC_AIM, n_nuc_model, igauss_nuc, gexp_nuc, iecp_nuc, ncore_nuc)
    do i = 1, n_nuc
      nuc_ncore(i) = 0
      if (iecp_nuc(i) == 1) nuc_ncore(i) = max(0, ncore_nuc(i))
    end do

    ! Retain the native contracted Gaussian shell scheme beside, and without
    ! changing, the canonical primitive unfolding written to ordinary WFX tags.
    n_basis_shells = 0
    n_basis_primitives = 0
    if (laim_wfx) then
      call samc_basis_archive_counts(n_basis_shells, n_basis_primitives)
      if (n_basis_shells > 0 .and. n_basis_primitives > 0) then
        allocate(basis_shell_center(n_basis_shells), basis_shell_l(n_basis_shells), &
                 basis_shell_cart(n_basis_shells), basis_shell_group(n_basis_shells), &
                 basis_shell_norm(n_basis_shells), basis_shell_offsets(n_basis_shells + 1), &
                 basis_shell_exponents(n_basis_primitives), &
                 basis_shell_coefficients(n_basis_primitives))
        call samc_extract_basis_archive(n_basis_shells, n_basis_primitives, &
                                        basis_shell_center, basis_shell_l, basis_shell_cart, &
                                        basis_shell_group, basis_shell_norm, basis_shell_offsets, &
                                        basis_shell_exponents, basis_shell_coefficients)
        n_basis_primitives = basis_shell_offsets(n_basis_shells + 1)
      end if
    end if

    do k = 1, n_prim
      prim_type(k) = lmn_to_wfx_type(prim_lmn(1, k), prim_lmn(2, k), prim_lmn(3, k))
      if (prim_type(k) <= 0) then
        if (laim_env_auto .and. .not. laim_explicit) then
          deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so)
          return
        end if
        call quit('AIM WFX: invalid negative angular momentum in primitive unfolding')
      end if
    end do

    c_so = 0.0d0
    do isym = 1, nsym
      if (nbas(isym) > 0 .and. norb(isym) > 0) then
        do j = 1, norb(isym)
          do i = 1, nbas(isym)
            c_so(ibas(isym) + i, iorb(isym) + j) = &
              cmo_use(icmo(isym) + (j - 1) * nbas(isym) + i)
          end do
        end do
      end if
    end do

    allocate(c_prim(n_prim, norbt), s_raw(n_prim, n_prim), &
             s_chk(nbast, nbast), s_mo(norbt, norbt))
    call dgemm('N', 'N', n_prim, norbt, nbast, 1.0d0, t_prim_so, MAX_PRIM_AIM, &
               c_so, nbast, 0.0d0, c_prim, n_prim)

    call build_raw_prim_overlap(s_raw)

    ! Verify T_prim_so^T * S_raw * T_prim_so == S_SO and C_prim^T * S_raw * C_prim == I
    s_chk = matmul(transpose(t_prim_so(1:n_prim, 1:nbast)), &
                   matmul(s_raw, t_prim_so(1:n_prim, 1:nbast)))
    max_so_err = maxval(abs(s_chk - s_so))

    s_mo = matmul(transpose(c_prim), matmul(s_raw, c_prim))
    max_mo_err = 0.0d0
    do j = 1, norbt
      do i = 1, norbt
        if (i == j) then
          max_mo_err = max(max_mo_err, abs(s_mo(i, j) - 1.0d0))
        else
          max_mo_err = max(max_mo_err, abs(s_mo(i, j)))
        end if
      end do
    end do

    if (laim_explicit) then
      write(lupri, '(/A,I4,A,I5,A,I4)') &
        '@  AIM Primitive Unfolding: N_nuc =', n_nuc, &
        '   N_prim(Cartesian) =', n_prim, '   N_MO =', norbt
      write(lupri, '(A,1P,D14.5)') &
        '@  AIM SO overlap check    max|T^T S_raw T - S_HERMIT| =', max_so_err
      write(lupri, '(A,1P,D14.5)') &
        '@  AIM WFX orthonormality  max|<phi_p|phi_q> - delta_pq| =', max_mo_err
    end if
    if (max_mo_err > 1.0d-11) then
      if (laim_env_auto .and. .not. laim_explicit) then
        deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                   c_prim, s_raw, s_chk, s_mo)
        return
      end if
      write(lupri, '(/A,1P,D14.5)') &
        ' FATAL AIM ERROR: primitive MO orthonormality error exceeds 1e-11:', max_mo_err
      call quit('AIM WFX: primitive MO orthonormality check > 1e-11')
    end if

    ! Unfold 2-component Kramers spinors onto unnormalized Cartesian primitives & check orthonormality
    if (is_kr_mode) then
      allocate(c_sp_alpha(n_prim, kr_nspinor), c_sp_beta(n_prim, kr_nspinor), &
               s_raw_z(n_prim, n_prim), tmp_sp(n_prim, kr_nspinor), &
               s_sp_chk(kr_nspinor, kr_nspinor))
      c_sp_alpha = dcmplx(0.0d0, 0.0d0)
      c_sp_beta  = dcmplx(0.0d0, 0.0d0)
      do j = 1, kr_nspinor
        do i = 1, kr_norbt
          p_i = kr_orb_perm(i)
          c_sp_alpha(:, j) = c_sp_alpha(:, j) + dcmplx(c_prim(:, p_i), 0.0d0) * kr_u_spinor(2*i - 1, j)
          c_sp_beta(:, j)  = c_sp_beta(:, j)  + dcmplx(c_prim(:, p_i), 0.0d0) * kr_u_spinor(2*i,     j)
        end do
      end do
      s_raw_z = dcmplx(s_raw, 0.0d0)
      call zgemm('N', 'N', n_prim, kr_nspinor, n_prim, dcmplx(1.0d0, 0.0d0), &
                 s_raw_z, n_prim, c_sp_alpha, n_prim, dcmplx(0.0d0, 0.0d0), tmp_sp, n_prim)
      call zgemm('C', 'N', kr_nspinor, kr_nspinor, n_prim, dcmplx(1.0d0, 0.0d0), &
                 c_sp_alpha, n_prim, tmp_sp, n_prim, dcmplx(0.0d0, 0.0d0), s_sp_chk, kr_nspinor)
      call zgemm('N', 'N', n_prim, kr_nspinor, n_prim, dcmplx(1.0d0, 0.0d0), &
                 s_raw_z, n_prim, c_sp_beta, n_prim, dcmplx(0.0d0, 0.0d0), tmp_sp, n_prim)
      call zgemm('C', 'N', kr_nspinor, kr_nspinor, n_prim, dcmplx(1.0d0, 0.0d0), &
                 c_sp_beta, n_prim, tmp_sp, n_prim, dcmplx(1.0d0, 0.0d0), s_sp_chk, kr_nspinor)
      max_sp_err = 0.0d0
      do j = 1, kr_nspinor
        do i = 1, kr_nspinor
          if (i == j) then
            max_sp_err = max(max_sp_err, abs(s_sp_chk(i, j) - dcmplx(1.0d0, 0.0d0)))
          else
            max_sp_err = max(max_sp_err, abs(s_sp_chk(i, j)))
          end if
        end do
      end do
      if (laim_explicit) then
        write(lupri, '(A,1P,D14.5)') &
          '@  AIM Spinor orthonorm.   max|<psi_p|psi_q> - delta_pq| =', max_sp_err
      end if
      if (max_sp_err > 1.0d-11) then
        if (laim_env_auto .and. .not. laim_explicit) then
          deallocate(c_sp_alpha, c_sp_beta, s_raw_z, tmp_sp, s_sp_chk)
          deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                     c_prim, s_raw, s_chk, s_mo)
          return
        end if
        call quit('AIM WFX: 2c primitive spinor orthonormality check > 1e-11')
      end if
      deallocate(s_raw_z, tmp_sp, s_sp_chk)
    end if

    !-------------------------------------------------------------------------
    ! 2. External Electromagnetic Field Metadata & Target State Selection
    !-------------------------------------------------------------------------
    call samc_get_efield_info(nfld, efld, lfld, dipnuc)
    e_ext   = 0.0d0
    b_ext   = 0.0d0
    efg_ext = 0.0d0
    do i = 1, nfld
      select case (lfld(i))
      case ('XDIPLEN ')
        e_ext(1) = e_ext(1) + efld(i)
      case ('YDIPLEN ')
        e_ext(2) = e_ext(2) + efld(i)
      case ('ZDIPLEN ')
        e_ext(3) = e_ext(3) + efld(i)
      case ('XANGMOM ')
        b_ext(1) = b_ext(1) + 2.0d0 * efld(i)
      case ('YANGMOM ')
        b_ext(2) = b_ext(2) + 2.0d0 * efld(i)
      case ('ZANGMOM ')
        b_ext(3) = b_ext(3) + 2.0d0 * efld(i)
      case ('XXTHETA ')
        efg_ext(1) = efg_ext(1) + efld(i)
      case ('XYTHETA ')
        efg_ext(2) = efg_ext(2) + efld(i)
      case ('XZTHETA ')
        efg_ext(3) = efg_ext(3) + efld(i)
      case ('YYTHETA ')
        efg_ext(4) = efg_ext(4) + efld(i)
      case ('YZTHETA ')
        efg_ext(5) = efg_ext(5) + efld(i)
      case ('ZZTHETA ')
        efg_ext(6) = efg_ext(6) + efld(i)
      end select
    end do

    if (is_kr_mode) then
      b_ext = b_ext + kr_bfield
    end if

    n_pert = 0
    if (sum(abs(e_ext)) + sum(abs(b_ext)) + sum(abs(efg_ext)) > 1.0d-14) n_pert = 3

    allocate(d_target(norbt, norbt), d_unrel_k(norbt, norbt), &
             f_mo(norbt, norbt), kin_mo(norbt, norbt))
    d_target  = 0.0d0
    d_unrel_k = 0.0d0
    f_mo      = 0.0d0

    use_ens_avg    = .false.
    has_aim_2rdm   = .false.
    has_kr_state_2rdm = .false.
    has_kr_pair_data = .false.
    n_inact_q      = 0
    n_act_q        = 0

    if (is_kr_mode) then
      ! target: **AIM .SAROOT, else .KRTARG of **RESPONSE (default 1, checked
      ! against the number of roots in KRRSP_DRV), or degenerate multiplet / .SAENS
      if (aim_saroot > kr_nroots) then
        write(lupri, '(/A,I6,A,I4,A)') ' **AIM .SAROOT ERROR: target state', aim_saroot, &
          ' is outside the', kr_nroots, ' KR-SA-GASSCF roots.'
        call quit('**AIM .SAROOT: target state out of range')
      end if
      allocate(ens_w(kr_nroots), d_kr_tmp(norbt, norbt), &
               kr_rdm1_use(max(1, kr_nact_sp), max(1, kr_nact_sp)), &
               kr_rdm2_use(max(1, kr_nact_sp), max(1, kr_nact_sp), &
                           max(1, kr_nact_sp), max(1, kr_nact_sp)))
      ens_w = 0.0d0
      if (laim_saens) then
        k_target = 1
        w_sum = sum(kr_weights(1:kr_nroots))
        if (w_sum > 1.0d-14) then
          ens_w(1:kr_nroots) = kr_weights(1:kr_nroots) / w_sum
        else
          ens_w(1:kr_nroots) = 1.0d0 / dble(kr_nroots)
        end if
        use_ens_avg = (count(ens_w > 1.0d-12) > 1)
      else if (aim_saroot >= 1) then
        k_target = aim_saroot
        ens_w(k_target) = 1.0d0
      else if (krroot_targ > 1) then
        k_target = krroot_targ
        ens_w(k_target) = 1.0d0
      else
        k_target = 1
        n_ens_deg = 0
        w_sum = 0.0d0
        do i = 1, kr_nroots
          if (kr_weights(i) > 1.0d-12 .and. &
              abs(kr_state_etot(i) - kr_state_etot(1)) < 1.0d-8) then
            ens_w(i) = kr_weights(i)
            w_sum    = w_sum + kr_weights(i)
            n_ens_deg = n_ens_deg + 1
          end if
        end do
        if (n_ens_deg > 1 .and. w_sum > 1.0d-14) then
          ens_w = ens_w / w_sum
          use_ens_avg = .true.
        else
          ens_w = 0.0d0
          ens_w(1) = 1.0d0
        end if
      end if

      d_unrel_k   = 0.0d0
      d_target    = 0.0d0
      e_tot_ref   = 0.0d0
      kr_rdm1_use = dcmplx(0.0d0, 0.0d0)
      kr_rdm2_use = dcmplx(0.0d0, 0.0d0)
      do i = 1, kr_nroots
        if (ens_w(i) <= 1.0d-15) cycle
        call kr_spinor_rdm_to_scalar(norbt, kr_dspinor_unrel(1, 1, i), d_kr_tmp)
        d_unrel_k = d_unrel_k + ens_w(i) * d_kr_tmp
        if (krrsp_ready .and. allocated(krrsp_dspinor_rel)) then
          call kr_spinor_rdm_to_scalar(norbt, krrsp_dspinor_rel(1, 1, i), d_kr_tmp)
          d_target = d_target + ens_w(i) * d_kr_tmp
        else
          d_target = d_target + ens_w(i) * d_kr_tmp
        end if
        e_tot_ref = e_tot_ref + ens_w(i) * (kr_state_etot(i) - dot_product(dipnuc, e_ext))
        if (kr_nact_sp > 0) then
          kr_rdm1_use = kr_rdm1_use + ens_w(i) * kr_rdm1_act(:, :, i)
          kr_rdm2_use = kr_rdm2_use + ens_w(i) * kr_rdm2_act(:, :, :, :, i)
        end if
      end do
      if (use_ens_avg) then
        write(lupri, '(A,I3,A)') &
          '@  AIM Target State    : gauge-invariant ensemble average over', &
          count(ens_w > 1.0d-12), ' KR-SA-GASSCF roots'
      end if
      deallocate(d_kr_tmp)

      mult_ref  = mod(kr_nelec_tot, 2) + 1
      n_elec    = kr_nelec_tot
      if (kr_is_ku) then
        wfx_model = 'KU-SA-GASSCF'
      else
        wfx_model = 'KR-SA-GASSCF'
      end if
      do i = 1, kr_norbt
        p_i = kr_orb_perm(i)
        f_mo(p_i, p_i) = 0.5d0 * (kr_eps_spinor(2*i - 1) + kr_eps_spinor(2*i))
      end do

      allocate(inact_idx_q(1), act_idx_q(norbt))
      inact_idx_q = 1
      n_inact_q   = 0
      call kr_spinor_rdm2_to_scalar(norbt, d_target, kr_rdm1_use, kr_rdm2_use, &
                                    n_act_q, act_idx_q, p2_aim)
      has_aim_2rdm = (n_act_q > 0)
      if (kr_nroots > 0 .and. kr_nact_sp > 0 .and. kr_nspinor > 0 .and. &
          kr_ninact >= 0 .and. kr_mact >= 0 .and. &
          kr_nact_sp == 2 * kr_mact .and. &
          kr_ninact + kr_mact <= kr_norbt .and. &
          2 * kr_ninact + kr_nact_sp <= kr_nspinor .and. &
          kr_nspinor == 2 * kr_norbt) then
        if (allocated(kr_dspinor_unrel) .and. allocated(kr_rdm1_act) .and. &
            allocated(kr_rdm2_act)) then
          has_kr_state_2rdm = size(kr_dspinor_unrel, 1) == kr_nspinor .and. &
            size(kr_dspinor_unrel, 2) == kr_nspinor .and. &
            size(kr_dspinor_unrel, 3) == kr_nroots .and. &
            size(kr_rdm1_act, 1) == kr_nact_sp .and. &
            size(kr_rdm1_act, 2) == kr_nact_sp .and. &
            size(kr_rdm1_act, 3) == kr_nroots .and. &
            size(kr_rdm2_act, 1) == kr_nact_sp .and. &
            size(kr_rdm2_act, 2) == kr_nact_sp .and. &
            size(kr_rdm2_act, 3) == kr_nact_sp .and. &
            size(kr_rdm2_act, 4) == kr_nact_sp .and. &
            size(kr_rdm2_act, 5) == kr_nroots
        end if
      end if
      if (has_kr_state_2rdm) then
        has_kr_pair_data = .true.
      else if (kr_nroots > 0 .and. kr_nact_sp == 0 .and. kr_nactel == 0 .and. &
               kr_ninact >= 0 .and. 2 * kr_ninact == kr_nelec_tot .and. &
               kr_nspinor == 2 * kr_norbt .and. kr_nspinor > 0) then
        if (allocated(kr_dspinor_unrel)) then
          has_kr_pair_data = size(kr_dspinor_unrel, 1) == kr_nspinor .and. &
            size(kr_dspinor_unrel, 2) == kr_nspinor .and. &
            size(kr_dspinor_unrel, 3) == kr_nroots
        end if
      end if
    else if (is_sa_mode) then
      ! target: **AIM .SAROOT, else .SAROOT of **RESPONSE (checked against the
      ! ensemble in SAMCRSP_DRV), else degenerate multiplet / state 1
      if (aim_saroot > sa_nstates) then
        write(lupri, '(/A,I6,A,I4,A)') ' **AIM .SAROOT ERROR: target state', aim_saroot, &
          ' is outside the', sa_nstates, ' states of the SA-MCSCF ensemble.'
        call quit('**AIM .SAROOT: target state out of range')
      end if
      allocate(ens_w(sa_nstates))
      ens_w = 0.0d0
      k_target = 1
      if (laim_saens) then
        w_sum = sum(sa_state_w(1:sa_nstates))
        if (w_sum > 1.0d-14) then
          ens_w(1:sa_nstates) = sa_state_w(1:sa_nstates) / w_sum
        else
          ens_w(1:sa_nstates) = 1.0d0 / dble(sa_nstates)
        end if
        use_ens_avg = (count(ens_w > 1.0d-12) > 1)
      else if (aim_saroot >= 1) then
        k_target = aim_saroot
        ens_w(k_target) = 1.0d0
      else if (saroot_target >= 1 .and. saroot_target <= sa_nstates) then
        k_target = saroot_target
        ens_w(k_target) = 1.0d0
      else
        n_ens_deg = 0
        w_sum = 0.0d0
        do i = 1, sa_nstates
          if (sa_state_w(i) > 1.0d-12 .and. &
              abs(sa_state_etot(i) - sa_state_etot(1)) < 1.0d-8) then
            ens_w(i) = sa_state_w(i)
            w_sum    = w_sum + sa_state_w(i)
            n_ens_deg = n_ens_deg + 1
          end if
        end do
        if (n_ens_deg > 1 .and. w_sum > 1.0d-14) then
          ens_w = ens_w / w_sum
          use_ens_avg = .true.
        else
          ens_w = 0.0d0
          ens_w(1) = 1.0d0
        end if
      end if

      d_unrel_k = 0.0d0
      d_target  = 0.0d0
      e_tot_ref = 0.0d0
      do i = 1, sa_nstates
        if (ens_w(i) <= 1.0d-15) cycle
        d_unrel_k = d_unrel_k + ens_w(i) * sa_dmo_unrel(:, :, i)
        if (rsp_samc_ready .and. allocated(rsp_dmo_rel)) then
          d_target = d_target + ens_w(i) * rsp_dmo_rel(:, :, i)
        else
          d_target = d_target + ens_w(i) * sa_dmo_unrel(:, :, i)
        end if
        e_tot_ref = e_tot_ref + ens_w(i) * (sa_state_etot(i) - dot_product(dipnuc, e_ext))
      end do
      ! The ensemble over all roots with the weights of the state average is stationary for the SA energy, so by the
      ! Hellmann-Feynman theorem its Z-vector relaxed density is the unrelaxed one. Use the unrelaxed numbers: they are
      ! also what the exported 1-RDM block and the catalog tensor hold, so the in-memory and the file analyses read the
      ! same density bit for bit (the response solver leaves ~1e-14 that adaptive quadrature turns into ~1e-11).
      if (use_ens_avg .and. sum(sa_state_w(1:sa_nstates)) > 1.0d-14) then
        if (all(abs(ens_w(1:sa_nstates) - sa_state_w(1:sa_nstates) / sum(sa_state_w(1:sa_nstates))) <= 1.0d-12)) &
          d_target = d_unrel_k
      end if
      if (use_ens_avg) then
        write(lupri, '(A,I3,A)') &
          '@  AIM Target State    : gauge-invariant ensemble average over', &
          count(ens_w > 1.0d-12), ' SA-MCSCF states'
      end if

      mult_ref  = sa_state_spin(k_target)
      n_elec    = 2 * sa_nisht + sa_nactel
      wfx_model = 'SA-CASSCF'
      do isym = 1, nsym
        do i = 1, norb(isym)
          do j = 1, i
            k = iiorb(isym) + (i * (i - 1)) / 2 + j
            f_mo(iorb(isym)+i, iorb(isym)+j) = sa_fc(k) + sa_fv(k)
            f_mo(iorb(isym)+j, iorb(isym)+i) = f_mo(iorb(isym)+i, iorb(isym)+j)
          end do
        end do
      end do

      if (sa_nasht > 0) then
        n_inact_q = sa_nisht
        n_act_q   = sa_nasht
        allocate(inact_idx_q(max(1, n_inact_q)), act_idx_q(n_act_q), &
                 p2_aim(n_act_q, n_act_q, n_act_q, n_act_q))
        inact_idx_q = 1
        k = 0
        do isym = 1, nsym
          do i = 1, nish(isym)
            k = k + 1
            inact_idx_q(k) = iorb(isym) + i
          end do
        end do
        k = 0
        do isym = 1, nsym
          do i = 1, nash(isym)
            k = k + 1
            act_idx_q(k) = iorb(isym) + nish(isym) + i
          end do
        end do
        p2_aim = 0.0d0
        do i = 1, sa_nstates
          if (ens_w(i) <= 1.0d-15) cycle
          p2_aim = p2_aim + ens_w(i) * sa_p2_chem(:, :, :, :, i)
        end do
        has_aim_2rdm = .true.
      end if
      deallocate(ens_w)
    else
      ! an ordinary HF/MCSCF wave function has only the one state
      if (aim_saroot > 1) then
        write(lupri, '(/A,I6,A)') ' **AIM .SAROOT ERROR: target state', aim_saroot, &
          ' requested, but this HF/MCSCF wave function has only one state.'
        call quit('**AIM .SAROOT: only state 1 exists for this wave function')
      end if
      k_target = 1
      do isym = 1, nsym
        do i = 1, nish(isym)
          p_i = iorb(isym) + i
          d_unrel_k(p_i, p_i) = 2.0d0
        end do
        if (nasht > 0 .and. nash(isym) > 0) then
          do j = 1, nash(isym)
            do i = 1, nash(isym)
              p_i = iash(isym) + i
              q_j = iash(isym) + j
              if (p_i >= q_j) then
                d_unrel_k(iorb(isym)+nish(isym)+i, iorb(isym)+nish(isym)+j) = &
                  dv_std((p_i*(p_i-1))/2 + q_j)
              else
                d_unrel_k(iorb(isym)+nish(isym)+i, iorb(isym)+nish(isym)+j) = &
                  dv_std((q_j*(q_j-1))/2 + p_i)
              end if
            end do
          end do
        end if
      end do
      d_target  = d_unrel_k
      mult_ref  = max(1, ispin_std)
      n_elec    = 2 * nisht + nactel_std
      e_tot_ref = emcscf_std - dot_product(dipnuc, e_ext)
      if (is_srdft_wf) then
        if (is_mc_wf .or. nasht > 0) then
          wfx_model = 'MC-srDFT'
        else
          wfx_model = 'HF-srDFT'
        end if
      else if (is_dft_wf) then
        wfx_model = 'DFT'
      else if (is_ci_wf) then
        wfx_model = 'CI'
      else if (is_mc_wf) then
        wfx_model = 'MCSCF'
      else if (nasht > 0) then
        wfx_model = 'ROHF'
      else
        wfx_model = 'RHF'
      end if
      k = 0
      do isym = 1, nsym
        do j = 1, norb(isym)
          do i = 1, norb(isym)
            k = k + 1
            f_mo(iorb(isym) + i, iorb(isym) + j) = 0.5d0 * fock_std(k)
          end do
        end do
      end do
    end if

    n_alpha = (n_elec + (mult_ref - 1)) / 2
    n_beta  = n_elec - n_alpha
    net_chg = sum(nuc_chg(1:n_nuc)) - dble(n_elec)

    ! Virial ratio -V/T = -(E - T)/T from the kinetic energy integrals; stop
    ! rather than write an invented value if they are not available.
    ! T is that of d_target, the density whose natural orbitals the .wfx file
    ! holds (Z-vector relaxed when the SA/KR response was run), so that -V/T
    ! can be recomputed from the file itself; it used the unrelaxed density,
    ! which differs from the file's (LiH/cc-pVDZ SA: 1.984 instead of 2.002).
    call samc_get_prpmo('KINENERG', cmo_use, kin_mo, ksymp, antsym, found_kin, wrk, lfree)
    if (.not. found_kin) then
      if (laim_env_auto .and. .not. laim_explicit) then
        if (allocated(inact_idx_q)) deallocate(inact_idx_q)
        if (allocated(act_idx_q))   deallocate(act_idx_q)
        if (allocated(p2_aim))      deallocate(p2_aim)
        if (allocated(c_sp_alpha))  deallocate(c_sp_alpha)
        if (allocated(c_sp_beta))   deallocate(c_sp_beta)
        deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                   c_prim, s_raw, s_chk, s_mo, d_target, d_unrel_k, f_mo, kin_mo)
        return
      end if
      call samc_missing_prpint('KINENERG')
    end if
    t_kin_ref = ddot(norbt * norbt, d_target, 1, kin_mo, 1)
    if (abs(t_kin_ref) <= 1.0d-12) then
      if (laim_env_auto .and. .not. laim_explicit) then
        if (allocated(inact_idx_q)) deallocate(inact_idx_q)
        if (allocated(act_idx_q))   deallocate(act_idx_q)
        if (allocated(p2_aim))      deallocate(p2_aim)
        if (allocated(c_sp_alpha))  deallocate(c_sp_alpha)
        if (allocated(c_sp_beta))   deallocate(c_sp_beta)
        deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                   c_prim, s_raw, s_chk, s_mo, d_target, d_unrel_k, f_mo, kin_mo)
        return
      end if
      write(lupri, '(/A,1P,D12.4)') ' AIM WFX ERROR: kinetic energy of the target state is', &
        t_kin_ref
      call quit('AIM WFX: zero kinetic energy, no virial ratio')
    end if
    virial_ref = -(e_tot_ref - t_kin_ref) / t_kin_ref

    ! Energy-term manifest of the exported state, from its unrelaxed expectation density
    e_scf_ref = e_tot_ref
    nterms%valid = .false.
    nop%valid = .false.
    if (laim_wfx) then
      if (is_kr_mode) then
        if (use_ens_avg) then
          terms_state = 'KR-SA-GASSCF-ENSEMBLE'
        else
          write(terms_state, '(A,I0)') 'KR-SA-GASSCF-ROOT-', k_target
        end if
        nterms%state = terms_state
        nterms%identity = 'total = nuclear_repulsion + kr_electronic_2c (2c spin-orbit Hamiltonian ' // &
                          trim(kr_hamiltonian_label()) // ')'
        nterms%n = 3
        nterms%name(1) = 'total'
        nterms%val(1)  = e_tot_ref
        nterms%name(2) = 'nuclear_repulsion'
        nterms%val(2)  = potnuc
        nterms%name(3) = 'kr_electronic_2c'
        nterms%val(3)  = e_tot_ref - potnuc
        nterms%valid = .true.
      else
        if (is_sa_mode) then
          if (use_ens_avg) then
            terms_state = 'SA-MCSCF-ENSEMBLE'
          else
            write(terms_state, '(A,I0)') 'SA-MCSCF-ROOT-', k_target
          end if
        else if (is_ci_wf) then
          terms_state = 'CI'
        else if (is_mc_wf .and. nasht > 0) then
          terms_state = 'MCSCF'
        else
          terms_state = 'SCF'
        end if
        call aim_build_native_terms(norbt, nbast, cmo_use, d_unrel_k, e_tot_ref, dipnuc, e_ext, nfld, &
                                    wrk, lfree, terms_state, nterms, nop)
      end if
    end if

    !-------------------------------------------------------------------------
    ! 3. Build Natural Orbitals for Core AIMAll <Molecular Orbital ...> Block
    !-------------------------------------------------------------------------
    allocate(u_no(norbt, norbt), occ_no(norbt), eps_no(norbt), &
             c_no(n_prim, norbt), idx_no(norbt), work_ev(max(1, 8 * norbt)))

    if (.not. is_kr_mode .and. .not. is_sa_mode .and. nasht == 0) then
      ! Closed-shell RHF: preserve canonical occupied MOs directly
      n_no_occ = 0
      do p_i = 1, norbt
        if (d_target(p_i, p_i) > 1.0d-12) then
          n_no_occ = n_no_occ + 1
          idx_no(n_no_occ)  = p_i
          occ_no(n_no_occ)  = d_target(p_i, p_i)
          eps_no(n_no_occ)  = f_mo(p_i, p_i)
          c_no(:, n_no_occ) = c_prim(:, p_i)
        end if
      end do
    else
      ! Diagonalize -d_target so eigenvalues come out in descending occupation order
      u_no = -0.5d0 * (d_target + transpose(d_target))
      call dsyev('V', 'U', norbt, u_no, norbt, occ_no, work_ev, 8 * norbt, info)
      occ_no = -occ_no
      n_no_occ = 0
      do p_i = 1, norbt
        if (abs(occ_no(p_i)) > 1.0d-12) then
          n_no_occ = n_no_occ + 1
          idx_no(n_no_occ) = p_i
          occ_no(n_no_occ) = occ_no(p_i)
          c_no(:, n_no_occ) = matmul(c_prim, u_no(:, p_i))
          eps_no(n_no_occ) = dot_product(u_no(:, p_i), matmul(f_mo, u_no(:, p_i)))
        end if
      end do
    end if

    !-------------------------------------------------------------------------
    ! 4. Write Complete PGA-WFX-2.0 Expanded .wfx File
    !-------------------------------------------------------------------------
    if (laim_wfx) then
      if (laim_env_auto .and. .not. laim_explicit .and. (n_elec <= 0 .or. n_no_occ <= 0)) then
        if (allocated(inact_idx_q)) deallocate(inact_idx_q)
        if (allocated(act_idx_q))   deallocate(act_idx_q)
        if (allocated(p2_aim))      deallocate(p2_aim)
        if (allocated(c_sp_alpha))  deallocate(c_sp_alpha)
        if (allocated(c_sp_beta))   deallocate(c_sp_beta)
        deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                   c_prim, s_raw, s_chk, s_mo, d_target, d_unrel_k, &
                   f_mo, kin_mo, u_no, occ_no, eps_no, c_no, idx_no, work_ev)
        return
      end if

      iu_wfx = 79
      open(unit=iu_wfx, file=trim(aim_wfx_file), status='REPLACE', &
           action='WRITE', form='FORMATTED', iostat=ios)
      if (ios /= 0) then
        if (laim_env_auto .and. .not. laim_explicit) then
          if (allocated(inact_idx_q)) deallocate(inact_idx_q)
          if (allocated(act_idx_q))   deallocate(act_idx_q)
          if (allocated(p2_aim))      deallocate(p2_aim)
          if (allocated(c_sp_alpha))  deallocate(c_sp_alpha)
          if (allocated(c_sp_beta))   deallocate(c_sp_beta)
          deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
                     c_prim, s_raw, s_chk, s_mo, d_target, d_unrel_k, &
                     f_mo, kin_mo, u_no, occ_no, eps_no, c_no, idx_no, work_ev)
          return
        end if
        call quit('AIM WFX: unable to open output .wfx file')
      end if

      write(iu_wfx, '(A)') '<Title>'
      write(iu_wfx, '(A,I0,A)') ' DALTON AIM-WFX-3.0 Wavefunction (Target State ', k_target, ')'
      write(iu_wfx, '(A)') '</Title>'

      write(iu_wfx, '(A)') '<Keywords>'
      write(iu_wfx, '(A)') ' GTO'
      write(iu_wfx, '(A)') '</Keywords>'

      write(iu_wfx, '(A)') '<Format Version>'
      write(iu_wfx, '(A)') ' AIM-WFX-3.0'
      write(iu_wfx, '(A)') '</Format Version>'

      write(iu_wfx, '(A)') '<Number of Nuclei>'
      write(iu_wfx, '(1X,I10)') n_nuc
      write(iu_wfx, '(A)') '</Number of Nuclei>'

      write(iu_wfx, '(A)') '<Number of Occupied Molecular Orbitals>'
      write(iu_wfx, '(1X,I10)') n_no_occ
      write(iu_wfx, '(A)') '</Number of Occupied Molecular Orbitals>'

      write(iu_wfx, '(A)') '<Number of Perturbations>'
      write(iu_wfx, '(1X,I10)') n_pert
      write(iu_wfx, '(A)') '</Number of Perturbations>'

      write(iu_wfx, '(A)') '<Net Charge>'
      write(iu_wfx, '(1X,ES24.16E3)') net_chg
      write(iu_wfx, '(A)') '</Net Charge>'

      write(iu_wfx, '(A)') '<Number of Electrons>'
      write(iu_wfx, '(1X,I10)') n_elec
      write(iu_wfx, '(A)') '</Number of Electrons>'

      write(iu_wfx, '(A)') '<Number of Alpha Electrons>'
      write(iu_wfx, '(1X,I10)') n_alpha
      write(iu_wfx, '(A)') '</Number of Alpha Electrons>'

      write(iu_wfx, '(A)') '<Number of Beta Electrons>'
      write(iu_wfx, '(1X,I10)') n_beta
      write(iu_wfx, '(A)') '</Number of Beta Electrons>'

      write(iu_wfx, '(A)') '<Electronic Spin Multiplicity>'
      write(iu_wfx, '(1X,I10)') mult_ref
      write(iu_wfx, '(A)') '</Electronic Spin Multiplicity>'

      ! aim recognises a scalar DKH or ECP operator by these words of <Model>
      if (nop%valid) then
        if (nop%ecp) wfx_model = 'ECP-' // wfx_model
        if (nop%dkh) wfx_model = 'DKH2-' // wfx_model
      end if
      write(iu_wfx, '(A)') '<Model>'
      write(iu_wfx, '(1X,A)') trim(wfx_model)
      write(iu_wfx, '(A)') '</Model>'

      write(iu_wfx, '(A)') '<Nuclear Names>'
      do i = 1, n_nuc
        if (len_trim(nuc_nam(i)) > 0) then
          write(iu_wfx, '(1X,A)') trim(adjustl(nuc_nam(i)))
        else
          write(iu_wfx, '(1X,A,I0)') 'Atom', i
        end if
      end do
      write(iu_wfx, '(A)') '</Nuclear Names>'

      write(iu_wfx, '(A)') '<Atomic Numbers>'
      do i = 1, n_nuc
        write(iu_wfx, '(1X,I10)') nuc_z(i)
      end do
      write(iu_wfx, '(A)') '</Atomic Numbers>'

      write(iu_wfx, '(A)') '<Nuclear Charges>'
      call write_wfx_reals(iu_wfx, n_nuc, nuc_chg(1:n_nuc))
      write(iu_wfx, '(A)') '</Nuclear Charges>'

      write(iu_wfx, '(A)') '<Nuclear Cartesian Coordinates>'
      do i = 1, n_nuc
        write(iu_wfx, '(3(1X,ES24.16E3))') nuc_xyz(1, i), nuc_xyz(2, i), nuc_xyz(3, i)
      end do
      write(iu_wfx, '(A)') '</Nuclear Cartesian Coordinates>'

      write(iu_wfx, '(A)') '<Number of Primitives>'
      write(iu_wfx, '(1X,I10)') n_prim
      write(iu_wfx, '(A)') '</Number of Primitives>'

      write(iu_wfx, '(A)') '<Primitive Centers>'
      call write_wfx_ints(iu_wfx, n_prim, prim_cent(1:n_prim))
      write(iu_wfx, '(A)') '</Primitive Centers>'

      write(iu_wfx, '(A)') '<Primitive Types>'
      call write_wfx_ints(iu_wfx, n_prim, prim_type(1:n_prim))
      write(iu_wfx, '(A)') '</Primitive Types>'

      write(iu_wfx, '(A)') '<Primitive Exponents>'
      call write_wfx_reals(iu_wfx, n_prim, prim_exp(1:n_prim))
      write(iu_wfx, '(A)') '</Primitive Exponents>'

      write(iu_wfx, '(A)') '<Primitive Exponents Lx Ly Lz>'
      do i = 1, n_prim
        write(iu_wfx, '(3(1X,I6))') prim_lmn(1, i), prim_lmn(2, i), prim_lmn(3, i)
      end do
      write(iu_wfx, '(A)') '</Primitive Exponents Lx Ly Lz>'

      write(iu_wfx, '(A)') '<Molecular Orbital Occupation Numbers>'
      call write_wfx_reals(iu_wfx, n_no_occ, occ_no(1:n_no_occ))
      write(iu_wfx, '(A)') '</Molecular Orbital Occupation Numbers>'

      write(iu_wfx, '(A)') '<Molecular Orbital Energies>'
      call write_wfx_reals(iu_wfx, n_no_occ, eps_no(1:n_no_occ))
      write(iu_wfx, '(A)') '</Molecular Orbital Energies>'

      write(iu_wfx, '(A)') '<Molecular Orbital Spin Types>'
      do i = 1, n_no_occ
        write(iu_wfx, '(A)') ' Alpha and Beta'
      end do
      write(iu_wfx, '(A)') '</Molecular Orbital Spin Types>'

      write(iu_wfx, '(A)') '<Molecular Orbital Primitive Coefficients>'
      do i = 1, n_no_occ
        write(iu_wfx, '(A)') '<MO Number>'
        write(iu_wfx, '(1X,I10)') i
        write(iu_wfx, '(A)') '</MO Number>'
        call write_wfx_reals(iu_wfx, n_prim, c_no(1:n_prim, i))
      end do
      write(iu_wfx, '(A)') '</Molecular Orbital Primitive Coefficients>'

      write(iu_wfx, '(A)') '<Energy = T + Vne + Vee + Vnn>'
      write(iu_wfx, '(1X,ES24.16E3)') e_tot_ref
      write(iu_wfx, '(A)') '</Energy = T + Vne + Vee + Vnn>'

      write(iu_wfx, '(A)') '<Virial Ratio (-V/T)>'
      write(iu_wfx, '(1X,ES24.16E3)') virial_ref
      write(iu_wfx, '(A)') '</Virial Ratio (-V/T)>'

      !-----------------------------------------------------------------------
      ! AIM-WFX-3.0 & PGA-WFX-2.0 Standardized <Extended ...> Tags
      !-----------------------------------------------------------------------
      write(iu_wfx, '(A)') '<AIM Extended WFX Version>'
      write(iu_wfx, '(A)') ' AIM-WFX-3.0 DALTON'
      write(iu_wfx, '(A)') '</AIM Extended WFX Version>'

      write(iu_wfx, '(A)') '<PGA Extended WFX Version>'
      write(iu_wfx, '(A)') ' PGA-WFX-2.0 DALTON'
      write(iu_wfx, '(A)') '</PGA Extended WFX Version>'

      if (n_basis_shells > 0 .and. n_basis_primitives > 0) then
        write(iu_wfx, '(A)') '<AIM Basis Shell Record Count>'
        write(iu_wfx, '(1X,I10)') n_basis_shells
        write(iu_wfx, '(A)') '</AIM Basis Shell Record Count>'

        write(iu_wfx, '(A)') '<AIM Basis Shell Records>'
        do i = 1, n_basis_shells
          write(iu_wfx, '(6(1X,I10))') basis_shell_center(i), basis_shell_l(i), &
            basis_shell_cart(i), basis_shell_group(i), basis_shell_norm(i), &
            basis_shell_offsets(i + 1) - basis_shell_offsets(i)
        end do
        write(iu_wfx, '(A)') '</AIM Basis Shell Records>'

        write(iu_wfx, '(A)') '<AIM Basis Shell Primitive Offsets>'
        call write_wfx_ints(iu_wfx, n_basis_shells + 1, basis_shell_offsets)
        write(iu_wfx, '(A)') '</AIM Basis Shell Primitive Offsets>'

        write(iu_wfx, '(A)') '<AIM Basis Shell Primitive Exponents>'
        call write_wfx_reals(iu_wfx, n_basis_primitives, basis_shell_exponents)
        write(iu_wfx, '(A)') '</AIM Basis Shell Primitive Exponents>'

        write(iu_wfx, '(A)') '<AIM Basis Shell Contraction Coefficients>'
        call write_wfx_reals(iu_wfx, n_basis_primitives, basis_shell_coefficients)
        write(iu_wfx, '(A)') '</AIM Basis Shell Contraction Coefficients>'
      end if

      write(iu_wfx, '(A)') '<Extended MO Count>'
      write(iu_wfx, '(1X,I10)') norbt
      write(iu_wfx, '(A)') '</Extended MO Count>'

      write(iu_wfx, '(A)') '<Extended MO Primitive Coefficients>'
      do i = 1, norbt
        write(iu_wfx, '(A)') '<MO Number>'
        write(iu_wfx, '(1X,I10)') i
        write(iu_wfx, '(A)') '</MO Number>'
        call write_wfx_reals(iu_wfx, n_prim, c_prim(1:n_prim, i))
      end do
      write(iu_wfx, '(A)') '</Extended MO Primitive Coefficients>'

      ! AIM-WFX-3.0 block: static E then B, numbers only. The gauge origin of the magnetic
      ! field, the field-gradient components and the sign convention have their own tags.
      write(iu_wfx, '(A)') '<External Electromagnetic Fields>'
      write(iu_wfx, '(3(1X,ES24.16E3))') e_ext(1), e_ext(2), e_ext(3)
      write(iu_wfx, '(3(1X,ES24.16E3))') b_ext(1), b_ext(2), b_ext(3)
      write(iu_wfx, '(A)') '</External Electromagnetic Fields>'
      if (maxval(abs(b_ext)) > 0.0d0) then
        call samc_get_gagorg(r_gauge_wfx)
        write(iu_wfx, '(A)') '<Field Gauge Origin>'
        write(iu_wfx, '(3(1X,ES24.16E3))') r_gauge_wfx(1), r_gauge_wfx(2), r_gauge_wfx(3)
        write(iu_wfx, '(A)') '</Field Gauge Origin>'
      end if
      if (maxval(abs(efg_ext)) > 0.0d0) then
        write(iu_wfx, '(A)') '<AIM External Field Gradient>'
        write(iu_wfx, '(6(1X,ES24.16E3))') efg_ext(1), efg_ext(2), efg_ext(3), &
                                           efg_ext(4), efg_ext(5), efg_ext(6)
        write(iu_wfx, '(A)') '</AIM External Field Gradient>'
      end if
      write(iu_wfx, '(A)') '<AIM External Field Sign Convention>'
      write(iu_wfx, '(A)') ' H_int = +r.E - Z*R.E'
      write(iu_wfx, '(A)') '</AIM External Field Sign Convention>'

      ! Native energy decomposition, operator record and correlated-method metadata
      call aim_write_native_terms(iu_wfx, nterms)
      call samc_get_nuc_model(MAX_NUC_AIM, n_nuc_model, igauss_nuc, gexp_nuc, iecp_nuc, ncore_nuc)
      if (nop%valid) call aim_write_operator_record(iu_wfx, nop, n_nuc, gexp_nuc, iecp_nuc, ncore_nuc, nuc_chg)
      if (.not. is_kr_mode .and. .not. is_sa_mode) &
        call aim_write_corr_metadata(iu_wfx, is_mp2_wf, is_cc_wf, e_scf_ref)
      if (is_sa_mode .and. n_elec > 0) then
        allocate(sa_mult_arr(sa_nstates), sa_root_arr(sa_nstates), sa_irrep_arr(sa_nstates), &
                 sa_lab_arr(sa_nstates), sa_en_arr(sa_nstates), sa_spin_arr(sa_nstates))
        do i = 1, sa_nstates
          sa_mult_arr(i)  = sa_state_spin(i)
          sa_root_arr(i)  = sa_state_root(i)
          sa_irrep_arr(i) = rep(sa_state_sym(i) - 1)
          if (sa_state_spin(i) == 1) then
            write(sa_lab_arr(i), '(A,I0,2A)') 'S', sa_state_root(i), '_', trim(adjustl(sa_irrep_arr(i)))
          else if (sa_state_spin(i) == 3) then
            write(sa_lab_arr(i), '(A,I0,2A)') 'T', sa_state_root(i), '_', trim(adjustl(sa_irrep_arr(i)))
          else
            write(sa_lab_arr(i), '(A,I0,A,I0,2A)') 'M', sa_state_spin(i), '_', sa_state_root(i), '_', &
              trim(adjustl(sa_irrep_arr(i)))
          end if
          sa_en_arr(i) = sa_state_etot(i) - dot_product(dipnuc, e_ext)
          sa_spin_arr(i) = .false.
          if (rsp_samc_ready .and. allocated(rsp_has_spin)) sa_spin_arr(i) = rsp_has_spin(i)
        end do
        call aim_write_sa_catalog(iu_wfx, n_prim, norbt, c_prim, sa_nstates, sa_mult_arr, sa_irrep_arr, &
               sa_root_arr, sa_state_w(1:sa_nstates), sa_en_arr, sa_lab_arr, &
               sa_dmo_unrel(:, :, 1:sa_nstates), d_unrel_k, e_tot_ref, n_elec, use_ens_avg, k_target, &
               sa_grdnrm <= thrmc, (rsp_samc_ready .and. allocated(rsp_dmo_rel)), sa_spin_arr, &
               has_aim_2rdm, sa_nstates + 1)
        deallocate(sa_mult_arr, sa_root_arr, sa_irrep_arr, sa_lab_arr, sa_en_arr, sa_spin_arr)
      end if

      allocate(row_buf(norbt * norbt))

      write(iu_wfx, '(A)') '<State Ensemble Metadata>'
      if (is_kr_mode) then
        write(iu_wfx, '(1X,I10)') kr_nroots
        do i = 1, kr_nroots
          if (kr_is_ku) then
            write(st_label, '(A,I0)') 'KU', i
          else
            write(st_label, '(A,I0)') 'KR', i
          end if
          write(iu_wfx, '(1X,I6,1X,I6,1X,I6,1X,ES24.16E3,1X,ES24.16E3,2X,A)') &
            i, mult_ref, 1, kr_weights(i), &
            kr_state_etot(i) - dot_product(dipnuc, e_ext), trim(st_label)
        end do
      else if (is_sa_mode) then
        write(iu_wfx, '(1X,I10)') sa_nstates
        do i = 1, sa_nstates
          if (sa_state_spin(i) == 1) then
            write(st_label, '(A,I0)') 'S', sa_state_root(i)
          else if (sa_state_spin(i) == 3) then
            write(st_label, '(A,I0)') 'T', sa_state_root(i)
          else
            write(st_label, '(A,I0,A,I0)') 'M', sa_state_spin(i), '_', sa_state_root(i)
          end if
          write(iu_wfx, '(1X,I6,1X,I6,1X,I6,1X,ES24.16E3,1X,ES24.16E3,2X,A)') &
            i, sa_state_spin(i), sa_state_sym(i), sa_state_w(i), &
            sa_state_etot(i) - dot_product(dipnuc, e_ext), trim(st_label)
        end do
      else
        write(iu_wfx, '(1X,I10)') 1
        write(iu_wfx, '(1X,I6,1X,I6,1X,I6,1X,ES24.16E3,1X,ES24.16E3,2X,A)') &
          1, mult_ref, max(1, lsym_std), 1.0d0, e_tot_ref, 'S1'
      end if
      write(iu_wfx, '(A)') '</State Ensemble Metadata>'

      write(iu_wfx, '(A)') '<State Specific 1-RDMs>'
      if (is_kr_mode) then
        target_ord = merge(kr_nroots + 1, k_target, use_ens_avg)
      else if (is_sa_mode) then
        target_ord = merge(sa_nstates + 1, k_target, use_ens_avg)
      else
        target_ord = 1
      end if
      if ((is_kr_mode .or. is_sa_mode) .and. use_ens_avg) then
        write(iu_wfx, '(A)') '<RDM Block>'
        write(iu_wfx, '(1X,I6,2X,A)') target_ord, 'CI_UNRELAXED'
        k = 0
        do p_i = 1, norbt
          do q_j = 1, norbt
            k = k + 1
            row_buf(k) = d_unrel_k(p_i, q_j)
          end do
        end do
        call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
        write(iu_wfx, '(A)') '</RDM Block>'

        if ((is_kr_mode .and. krrsp_ready .and. allocated(krrsp_dspinor_rel)) .or. &
            (is_sa_mode .and. rsp_samc_ready .and. allocated(rsp_dmo_rel))) then
          write(iu_wfx, '(A)') '<RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A)') target_ord, 'ZVEC_RELAXED'
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = d_target(p_i, q_j)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</RDM Block>'
        end if
      end if
      if (is_kr_mode) then
        allocate(d_kr_tmp(norbt, norbt))
        if (.not. use_ens_avg .and. k_target > 1) then
          call kr_spinor_rdm_to_scalar(norbt, kr_dspinor_unrel(1, 1, k_target), d_kr_tmp)
          write(iu_wfx, '(A)') '<RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A)') k_target, 'CI_UNRELAXED'
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = d_kr_tmp(p_i, q_j)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</RDM Block>'

          if (krrsp_ready .and. allocated(krrsp_dspinor_rel)) then
            call kr_spinor_rdm_to_scalar(norbt, krrsp_dspinor_rel(1, 1, k_target), d_kr_tmp)
            write(iu_wfx, '(A)') '<RDM Block>'
            write(iu_wfx, '(1X,I6,2X,A)') k_target, 'ZVEC_RELAXED'
            k = 0
            do p_i = 1, norbt
              do q_j = 1, norbt
                k = k + 1
                row_buf(k) = d_kr_tmp(p_i, q_j)
              end do
            end do
            call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
            write(iu_wfx, '(A)') '</RDM Block>'
          end if
        end if
        do i = 1, kr_nroots
          if (.not. use_ens_avg .and. k_target > 1 .and. i == k_target) cycle
          call kr_spinor_rdm_to_scalar(norbt, kr_dspinor_unrel(1, 1, i), d_kr_tmp)
          write(iu_wfx, '(A)') '<RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A)') i, 'CI_UNRELAXED'
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = d_kr_tmp(p_i, q_j)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</RDM Block>'

          if (krrsp_ready .and. allocated(krrsp_dspinor_rel)) then
            call kr_spinor_rdm_to_scalar(norbt, krrsp_dspinor_rel(1, 1, i), d_kr_tmp)
            write(iu_wfx, '(A)') '<RDM Block>'
            write(iu_wfx, '(1X,I6,2X,A)') i, 'ZVEC_RELAXED'
            k = 0
            do p_i = 1, norbt
              do q_j = 1, norbt
                k = k + 1
                row_buf(k) = d_kr_tmp(p_i, q_j)
              end do
            end do
            call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
            write(iu_wfx, '(A)') '</RDM Block>'
          end if
        end do
        deallocate(d_kr_tmp)
      else if (is_sa_mode) then
        if (.not. use_ens_avg .and. k_target > 1) then
          write(iu_wfx, '(A)') '<RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A)') k_target, 'CI_UNRELAXED'
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = sa_dmo_unrel(p_i, q_j, k_target)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</RDM Block>'

          if (rsp_samc_ready .and. allocated(rsp_dmo_rel)) then
            write(iu_wfx, '(A)') '<RDM Block>'
            write(iu_wfx, '(1X,I6,2X,A)') k_target, 'ZVEC_RELAXED'
            k = 0
            do p_i = 1, norbt
              do q_j = 1, norbt
                k = k + 1
                row_buf(k) = rsp_dmo_rel(p_i, q_j, k_target)
              end do
            end do
            call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
            write(iu_wfx, '(A)') '</RDM Block>'
          end if
        end if
        do i = 1, sa_nstates
          if (.not. use_ens_avg .and. k_target > 1 .and. i == k_target) cycle
          ! Unrelaxed 1-RDM (row-major)
          write(iu_wfx, '(A)') '<RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A)') i, 'CI_UNRELAXED'
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = sa_dmo_unrel(p_i, q_j, i)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</RDM Block>'

          ! Z-vector relaxed 1-RDM
          if (rsp_samc_ready .and. allocated(rsp_dmo_rel)) then
            write(iu_wfx, '(A)') '<RDM Block>'
            write(iu_wfx, '(1X,I6,2X,A)') i, 'ZVEC_RELAXED'
            k = 0
            do p_i = 1, norbt
              do q_j = 1, norbt
                k = k + 1
                row_buf(k) = rsp_dmo_rel(p_i, q_j, i)
              end do
            end do
            call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
            write(iu_wfx, '(A)') '</RDM Block>'
          end if
        end do
      else
        write(iu_wfx, '(A)') '<RDM Block>'
        write(iu_wfx, '(1X,I6,2X,A)') 1, 'CI_UNRELAXED'
        k = 0
        do p_i = 1, norbt
          do q_j = 1, norbt
            k = k + 1
            row_buf(k) = d_unrel_k(p_i, q_j)
          end do
        end do
        call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
        write(iu_wfx, '(A)') '</RDM Block>'
      end if
      write(iu_wfx, '(A)') '</State Specific 1-RDMs>'

      ! Spin densities of non-singlet SA roots.  They are a Dalton extension: AIM's explicit state selection
      ! accepts only CI_UNRELAXED and ZVEC_RELAXED kinds inside <State Specific 1-RDMs>, so the spin densities
      ! live in their own section (same <RDM Block> layout, state ordinal as in the catalog).
      if (is_sa_mode .and. rsp_samc_ready .and. allocated(rsp_has_spin)) then
        if (any(rsp_has_spin(1:sa_nstates))) then
          write(iu_wfx, '(A)') '<Dalton State Specific Spin Densities>'
          do i = 1, sa_nstates
            if (.not. rsp_has_spin(i)) cycle
            write(iu_wfx, '(A)') '<RDM Block>'
            write(iu_wfx, '(1X,I6,2X,A)') i, 'SPIN_DENSITY'
            k = 0
            do p_i = 1, norbt
              do q_j = 1, norbt
                k = k + 1
                row_buf(k) = rsp_dmo_spin(p_i, q_j, i)
              end do
            end do
            call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
            write(iu_wfx, '(A)') '</RDM Block>'
          end do
          write(iu_wfx, '(A)') '</Dalton State Specific Spin Densities>'
        end if
      end if

      write(iu_wfx, '(A)') '<Transition 1-RDMs>'
      if (rsp_samc_ready .and. rsp_ntdm > 0) then
        do i = 1, rsp_ntdm
          write(iu_wfx, '(A)') '<TDM Block>'
          write(iu_wfx, '(1X,I6,1X,I6,1X,I6)') &
            rsp_tdm_bra(i), rsp_tdm_ket(i), rsp_tdm_mult(i)
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = rsp_tdm_dmo(p_i, q_j, i)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</TDM Block>'
        end do
      end if
      write(iu_wfx, '(A)') '</Transition 1-RDMs>'

      write(iu_wfx, '(A)') '<Spin Transition WE-1-RDMs>'
      if (rsp_samc_ready .and. rsp_nwetdm > 0) then
        do i = 1, rsp_nwetdm
          write(iu_wfx, '(A)') '<WETDM Block>'
          write(iu_wfx, '(1X,I6,1X,I6,1X,I6,1X,I6)') &
            rsp_wetdm_bra(i), rsp_wetdm_ket(i), &
            rsp_wetdm_bmult(i), rsp_wetdm_kmult(i)
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = rsp_wetdm_dmo(p_i, q_j, i)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</WETDM Block>'
        end do
      end if
      write(iu_wfx, '(A)') '</Spin Transition WE-1-RDMs>'

      write(iu_wfx, '(A)') '<State Interaction Matrix Elements>'
      if (is_kr_mode .and. krrsp_ready .and. krrsp_nsime > 0) then
        do i = 1, krrsp_nsime
          write(iu_wfx, '(1X,I6,1X,I6,2X,A20,4(1X,ES24.16E3))') &
            krrsp_sime_bra(i), krrsp_sime_ket(i), krrsp_sime_op(i), &
            krrsp_sime_val(1, i), krrsp_sime_val(2, i), &
            krrsp_sime_val(3, i), krrsp_sime_val(4, i)
        end do
      else if (rsp_samc_ready .and. rsp_nsime > 0) then
        do i = 1, rsp_nsime
          write(iu_wfx, '(1X,I6,1X,I6,2X,A20,4(1X,ES24.16E3))') &
            rsp_sime_bra(i), rsp_sime_ket(i), rsp_sime_op(i), &
            rsp_sime_val(1, i), rsp_sime_val(2, i), &
            rsp_sime_val(3, i), rsp_sime_val(4, i)
        end do
      end if
      write(iu_wfx, '(A)') '</State Interaction Matrix Elements>'

      write(iu_wfx, '(A)') '<Active 2-RDMs>'
      if (is_sa_mode .and. sa_nasht > 0) then
        allocate(act_idx(sa_nasht))
        n_act_orb = 0
        do isym = 1, nsym
          do i = 1, nash(isym)
            n_act_orb = n_act_orb + 1
            act_idx(n_act_orb) = iorb(isym) + nish(isym) + i
          end do
        end do
        write(iu_wfx, '(1X,I10)') sa_nasht
        call write_wfx_ints(iu_wfx, sa_nasht, act_idx)
        deallocate(act_idx)
        deallocate(row_buf)
        allocate(row_buf(sa_nasht**4))
        if (use_ens_avg .and. has_aim_2rdm) then
          write(iu_wfx, '(A)') '<2RDM Block>'
          write(iu_wfx, '(1X,I6)') target_ord
          k = 0
          do p_i = 1, sa_nasht
            do q_j = 1, sa_nasht
              do isym = 1, sa_nasht
                do j = 1, sa_nasht
                  k = k + 1
                  row_buf(k) = p2_aim(p_i, q_j, isym, j)
                end do
              end do
            end do
          end do
          call write_wfx_reals(iu_wfx, sa_nasht**4, row_buf)
          write(iu_wfx, '(A)') '</2RDM Block>'
        else if (.not. use_ens_avg .and. k_target > 1 .and. has_aim_2rdm) then
          write(iu_wfx, '(A)') '<2RDM Block>'
          write(iu_wfx, '(1X,I6)') k_target
          k = 0
          do p_i = 1, sa_nasht
            do q_j = 1, sa_nasht
              do isym = 1, sa_nasht
                do j = 1, sa_nasht
                  k = k + 1
                  row_buf(k) = sa_p2_chem(p_i, q_j, isym, j, k_target)
                end do
              end do
            end do
          end do
          call write_wfx_reals(iu_wfx, sa_nasht**4, row_buf)
          write(iu_wfx, '(A)') '</2RDM Block>'
        end if
        do i = 1, sa_nstates
          if (.not. use_ens_avg .and. k_target > 1 .and. i == k_target) cycle
          write(iu_wfx, '(A)') '<2RDM Block>'
          write(iu_wfx, '(1X,I6)') i
          k = 0
          do p_i = 1, sa_nasht
            do q_j = 1, sa_nasht
              do isym = 1, sa_nasht
                do j = 1, sa_nasht
                  k = k + 1
                  row_buf(k) = sa_p2_chem(p_i, q_j, isym, j, i)
                end do
              end do
            end do
          end do
          call write_wfx_reals(iu_wfx, sa_nasht**4, row_buf)
          write(iu_wfx, '(A)') '</2RDM Block>'
        end do
      else if (is_kr_mode) then
        ! The scalar-projected tensor is not the relativistic pair density.
        write(iu_wfx, '(1X,I10)') 0
      else
        write(iu_wfx, '(1X,I10)') 0
      end if
      write(iu_wfx, '(A)') '</Active 2-RDMs>'

      if (is_kr_mode .and. has_kr_state_2rdm) then
        n_k2rdm = kr_nact_sp**4
        allocate(k2rdm_re(n_k2rdm), k2rdm_im(n_k2rdm))
        write(iu_wfx, '(A)') '<Kramers State Specific Active 2-RDMs>'
        write(iu_wfx, '(1X,I10,1X,I10,1X,I10)') &
          kr_nroots, kr_nact_sp, kr_nspinor
        write(iu_wfx, '(A)') '<Active Spinor Map>'
        ! One-based full-spinor indices; active spinors follow the inactive core.
        write(iu_wfx, '(5(1X,I10))') &
          (2 * kr_ninact + j, j = 1, kr_nact_sp)
        write(iu_wfx, '(A)') '</Active Spinor Map>'
        ! i matches the KR/KU state catalog and CI_UNRELAXED spinor 1-RDM.
        do i = 1, kr_nroots
          write(iu_wfx, '(A)') '<K2RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A,2X,I6)') i, 'CI_UNRELAXED', kr_nact_sp
          ! Preserve WFX p,q,r,s order for chemists' gamma(t,u,v,w),
          ! with w fastest, and use the matching root ordinal.
          k = 0
          do p_i = 1, kr_nact_sp
            do q_j = 1, kr_nact_sp
              do isym = 1, kr_nact_sp
                do j = 1, kr_nact_sp
                  k = k + 1
                  k2rdm_re(k) = dble(kr_rdm2_act(p_i, q_j, isym, j, i))
                  k2rdm_im(k) = aimag(kr_rdm2_act(p_i, q_j, isym, j, i))
                end do
              end do
            end do
          end do
          write(iu_wfx, '(A)') '<Real Part>'
          call write_wfx_reals(iu_wfx, n_k2rdm, k2rdm_re)
          write(iu_wfx, '(A)') '</Real Part>'
          write(iu_wfx, '(A)') '<Imag Part>'
          call write_wfx_reals(iu_wfx, n_k2rdm, k2rdm_im)
          write(iu_wfx, '(A)') '</Imag Part>'
          write(iu_wfx, '(A)') '</K2RDM Block>'
        end do
        if (use_ens_avg) then
          ! Synthetic ensemble ordinal matches the ensemble 1-RDM block.
          write(iu_wfx, '(A)') '<K2RDM Block>'
          write(iu_wfx, '(1X,I6,2X,A,2X,I6)') &
            target_ord, 'CI_UNRELAXED', kr_nact_sp
          k = 0
          do p_i = 1, kr_nact_sp
            do q_j = 1, kr_nact_sp
              do isym = 1, kr_nact_sp
                do j = 1, kr_nact_sp
                  k = k + 1
                  k2rdm_re(k) = dble(kr_rdm2_use(p_i, q_j, isym, j))
                  k2rdm_im(k) = aimag(kr_rdm2_use(p_i, q_j, isym, j))
                end do
              end do
            end do
          end do
          write(iu_wfx, '(A)') '<Real Part>'
          call write_wfx_reals(iu_wfx, n_k2rdm, k2rdm_re)
          write(iu_wfx, '(A)') '</Real Part>'
          write(iu_wfx, '(A)') '<Imag Part>'
          call write_wfx_reals(iu_wfx, n_k2rdm, k2rdm_im)
          write(iu_wfx, '(A)') '</Imag Part>'
          write(iu_wfx, '(A)') '</K2RDM Block>'
        end if
        write(iu_wfx, '(A)') '</Kramers State Specific Active 2-RDMs>'
        deallocate(k2rdm_re, k2rdm_im)
      end if

      deallocate(row_buf)
      allocate(row_buf(norbt * norbt))

      write(iu_wfx, '(A)') '<Linear Response 1-RDMs>'
      if (rsp_lr_ready .and. rsp_nlr > 0) then
        do i = 1, rsp_nlr
          write(iu_wfx, '(A)') '<LR Block>'
          write(iu_wfx, '(1X,A8,2(1X,ES24.16E3),2X,A8)') &
            rsp_lr_pert(i), rsp_lr_omega(i), rsp_lr_gamma(i), rsp_lr_part(i)
          k = 0
          do p_i = 1, norbt
            do q_j = 1, norbt
              k = k + 1
              row_buf(k) = rsp_lr_dmo(p_i, q_j, i)
            end do
          end do
          call write_wfx_reals(iu_wfx, norbt * norbt, row_buf)
          write(iu_wfx, '(A)') '</LR Block>'
        end do
      end if
      write(iu_wfx, '(A)') '</Linear Response 1-RDMs>'

      !-----------------------------------------------------------------------
      ! Lossless Relativistic 2c Kramers Spinor & GAS Blocks (PGA-WFX-2.0)
      !-----------------------------------------------------------------------
      if (is_kr_mode) then
        ! label of the Hamiltonian actually used: 2C-[DKH-]BP1E, 2C-[DKH-]MNFSO,
        ! or 2C-[DKH-]SF for .SOSCAL 0 (DKH- only with .DOUGLAS-KROLL)
        write(iu_wfx, '(A)') '<Relativistic Hamiltonian>'
        write(iu_wfx, '(1X,A,2X,ES24.16E3)') trim(kr_hamiltonian_label()), kr_c_au
        write(iu_wfx, '(A)') '</Relativistic Hamiltonian>'

        write(iu_wfx, '(A)') '<Kramers Symmetry Mode>'
        if (kr_is_ku) then
          write(iu_wfx, '(A)') ' KU'
        else
          write(iu_wfx, '(A)') ' KR'
        end if
        write(iu_wfx, '(A)') '</Kramers Symmetry Mode>'

        write(iu_wfx, '(A)') '<GAS Subspace Specification>'
        write(iu_wfx, '(1X,I6,2X,I6)') kr_ngas, kr_ninact
        do i = 1, kr_ngas
          write(iu_wfx, '(1X,I6,2X,I6,2X,I6,2X,I6,2X,A,I0)') &
            i, kr_gas_mpair(i), kr_gas_min_cum(i), kr_gas_max_cum(i), 'GAS', i
        end do
        write(iu_wfx, '(A)') '</GAS Subspace Specification>'

        write(iu_wfx, '(A)') '<Kramers Spinor Count>'
        write(iu_wfx, '(1X,I10)') kr_nspinor
        write(iu_wfx, '(A)') '</Kramers Spinor Count>'

        allocate(sp_qbuf(4 * n_prim))
        write(iu_wfx, '(A)') '<Quaternion Kramers Spinor Basis>'
        do i = 1, kr_nspinor
          write(iu_wfx, '(A)') '<Spinor Number>'
          write(iu_wfx, '(1X,I10)') i
          write(iu_wfx, '(A)') '</Spinor Number>'
          sp_qbuf(1 : n_prim)            = dble(c_sp_alpha(1:n_prim, i))
          sp_qbuf(n_prim+1 : 2*n_prim)   = aimag(c_sp_alpha(1:n_prim, i))
          sp_qbuf(2*n_prim+1 : 3*n_prim) = dble(c_sp_beta(1:n_prim, i))
          sp_qbuf(3*n_prim+1 : 4*n_prim) = aimag(c_sp_beta(1:n_prim, i))
          call write_wfx_reals(iu_wfx, 4 * n_prim, sp_qbuf)
        end do
        write(iu_wfx, '(A)') '</Quaternion Kramers Spinor Basis>'
        deallocate(sp_qbuf)

        n2_sp = kr_nspinor * kr_nspinor
        allocate(sp_rdm_buf(2 * n2_sp))
        write(iu_wfx, '(A)') '<Kramers State Specific Spinor 1-RDMs>'
        do i = 1, kr_nroots
          write(iu_wfx, '(A)') '<KRDM Block>'
          write(iu_wfx, '(1X,I6,2X,A,2X,I6)') i, 'CI_UNRELAXED', kr_nspinor
          k = 0
          do p_i = 1, kr_nspinor
            do q_j = 1, kr_nspinor
              k = k + 1
              sp_rdm_buf(k)         = dble(kr_dspinor_unrel(p_i, q_j, i))
              sp_rdm_buf(n2_sp + k) = aimag(kr_dspinor_unrel(p_i, q_j, i))
            end do
          end do
          write(iu_wfx, '(A)') '<Real Part>'
          call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(1:n2_sp))
          write(iu_wfx, '(A)') '</Real Part>'
          write(iu_wfx, '(A)') '<Imag Part>'
          call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(n2_sp+1:2*n2_sp))
          write(iu_wfx, '(A)') '</Imag Part>'
          write(iu_wfx, '(A)') '</KRDM Block>'
        end do
        if (use_ens_avg) then
          sp_rdm_buf = 0.0d0
          do i = 1, kr_nroots
            if (ens_w(i) <= 1.0d-15) cycle
            k = 0
            do p_i = 1, kr_nspinor
              do q_j = 1, kr_nspinor
                k = k + 1
                sp_rdm_buf(k) = sp_rdm_buf(k) + &
                  ens_w(i) * dble(kr_dspinor_unrel(p_i, q_j, i))
                sp_rdm_buf(n2_sp + k) = sp_rdm_buf(n2_sp + k) + &
                  ens_w(i) * aimag(kr_dspinor_unrel(p_i, q_j, i))
              end do
            end do
          end do
          write(iu_wfx, '(A)') '<KRDM Block>'
          write(iu_wfx, '(1X,I6,2X,A,2X,I6)') &
            target_ord, 'CI_UNRELAXED', kr_nspinor
          write(iu_wfx, '(A)') '<Real Part>'
          call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(1:n2_sp))
          write(iu_wfx, '(A)') '</Real Part>'
          write(iu_wfx, '(A)') '<Imag Part>'
          call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(n2_sp+1:2*n2_sp))
          write(iu_wfx, '(A)') '</Imag Part>'
          write(iu_wfx, '(A)') '</KRDM Block>'
        end if
        if (krrsp_ready .and. allocated(krrsp_dspinor_rel)) then
          do i = 1, kr_nroots
            write(iu_wfx, '(A)') '<KRDM Block>'
            write(iu_wfx, '(1X,I6,2X,A,2X,I6)') i, 'ZVEC_RELAXED', kr_nspinor
            k = 0
            do p_i = 1, kr_nspinor
              do q_j = 1, kr_nspinor
                k = k + 1
                sp_rdm_buf(k)         = dble(krrsp_dspinor_rel(p_i, q_j, i))
                sp_rdm_buf(n2_sp + k) = aimag(krrsp_dspinor_rel(p_i, q_j, i))
              end do
            end do
            write(iu_wfx, '(A)') '<Real Part>'
            call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(1:n2_sp))
            write(iu_wfx, '(A)') '</Real Part>'
            write(iu_wfx, '(A)') '<Imag Part>'
            call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(n2_sp+1:2*n2_sp))
            write(iu_wfx, '(A)') '</Imag Part>'
            write(iu_wfx, '(A)') '</KRDM Block>'
          end do
          if (use_ens_avg) then
            sp_rdm_buf = 0.0d0
            do i = 1, kr_nroots
              if (ens_w(i) <= 1.0d-15) cycle
              k = 0
              do p_i = 1, kr_nspinor
                do q_j = 1, kr_nspinor
                  k = k + 1
                  sp_rdm_buf(k) = sp_rdm_buf(k) + &
                    ens_w(i) * dble(krrsp_dspinor_rel(p_i, q_j, i))
                  sp_rdm_buf(n2_sp + k) = sp_rdm_buf(n2_sp + k) + &
                    ens_w(i) * aimag(krrsp_dspinor_rel(p_i, q_j, i))
                end do
              end do
            end do
            write(iu_wfx, '(A)') '<KRDM Block>'
            write(iu_wfx, '(1X,I6,2X,A,2X,I6)') &
              target_ord, 'ZVEC_RELAXED', kr_nspinor
            write(iu_wfx, '(A)') '<Real Part>'
            call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(1:n2_sp))
            write(iu_wfx, '(A)') '</Real Part>'
            write(iu_wfx, '(A)') '<Imag Part>'
            call write_wfx_reals(iu_wfx, n2_sp, sp_rdm_buf(n2_sp+1:2*n2_sp))
            write(iu_wfx, '(A)') '</Imag Part>'
            write(iu_wfx, '(A)') '</KRDM Block>'
          end if
        end if
        write(iu_wfx, '(A)') '</Kramers State Specific Spinor 1-RDMs>'

        if (krrsp_ready .and. krrsp_ntdm > 0) then
          write(iu_wfx, '(A)') '<Kramers Transition Spinor 1-RDMs>'
          do i = 1, krrsp_ntdm
            write(iu_wfx, '(A)') '<Spinor TDM Block>'
            write(iu_wfx, '(1X,I6,2X,I6)') krrsp_tdm_bra(i), krrsp_tdm_ket(i)
            k = 0
            do p_i = 1, kr_nspinor
              do q_j = 1, kr_nspinor
                k = k + 1
                sp_rdm_buf(k)         = dble(krrsp_tdm_spinor(p_i, q_j, i))
                sp_rdm_buf(n2_sp + k) = aimag(krrsp_tdm_spinor(p_i, q_j, i))
              end do
            end do
            call write_wfx_reals(iu_wfx, 2 * n2_sp, sp_rdm_buf)
            write(iu_wfx, '(A)') '</Spinor TDM Block>'
          end do
          write(iu_wfx, '(A)') '</Kramers Transition Spinor 1-RDMs>'
        end if
        deallocate(sp_rdm_buf)
      end if

      emit_pair_unavail = (n_elec > 1) .and. ( &
        (is_kr_mode .and. .not. has_kr_pair_data) .or. &
        (is_sa_mode .and. sa_nasht > 0 .and. .not. has_aim_2rdm) .or. &
        (.not. is_kr_mode .and. .not. is_sa_mode .and. &
         (is_dft_wf .or. is_srdft_wf .or. is_ci_wf .or. (is_mc_wf .and. nasht > 0))))
      if (emit_pair_unavail) then
        write(iu_wfx, '(A)') '<AIM Pair Density Unavailable>'
        write(iu_wfx, '(A)') ' 1'
        write(iu_wfx, '(A)') '</AIM Pair Density Unavailable>'
      end if

      write(iu_wfx, '(A)') '<End of WFX File>'
      close(iu_wfx)
      if (laim_explicit) then
        write(lupri, '(/A,A)') '@  AIM-WFX-3.0 / PGA-WFX-2.0 file written to: ', trim(aim_wfx_file)
        if (is_kr_mode) then
          write(lupri, '(A,A)') '@  <Relativistic Hamiltonian> label   : ', &
            trim(kr_hamiltonian_label())
        end if
      end if
      deallocate(row_buf)
    end if

    if (allocated(basis_shell_center)) then
      deallocate(basis_shell_center, basis_shell_l, basis_shell_cart, basis_shell_group, &
                 basis_shell_norm, basis_shell_offsets, basis_shell_exponents, &
                 basis_shell_coefficients)
    end if
    if (allocated(ens_w)) deallocate(ens_w)
    if (allocated(kr_rdm1_use)) deallocate(kr_rdm1_use)
    if (allocated(kr_rdm2_use)) deallocate(kr_rdm2_use)

    !-------------------------------------------------------------------------
    ! 5. Real-Space AIM (3,-1) BCPs, IAS Wall-Breathing & CTOCD / Basins
    !-------------------------------------------------------------------------
    if (laim_bcp) then
      call find_all_bcps(norbt, c_prim, d_target, n_bcp, bcp_pair, bcp_xyz, &
                         bcp_rho, bcp_lap, bcp_evals, bcp_nvec, bcp_v1, &
                         bcp_v2, bcp_g, bcp_k, lupri)

      ! Analytical Dynamic IAS Wall-Breathing u_n^(1)(omega)
      if (laim_extfield .and. rsp_lr_ready .and. rsp_nlr > 0 .and. n_bcp > 0) then
        allocate(d1_sym(norbt, norbt))
        write(lupri, '(/A)') &
          '@  Dynamic IAS Wall-Breathing u_n^(1)(omega) = -(grad_rho^(1).n)/|grad_rho^(0)|:'
        write(lupri, '(A)') &
          '@  BCP  Pert   omega (au)     u_n,BCP^(1) = -d_n rho^(1)/lam_3     u_n,IAS-ring^(1)'
        do ibcp = 1, n_bcp
          ! Off-axis IAS point at s = 0.25 Bohr along v1 in tangent plane
          r_ias = bcp_xyz(:, ibcp) + 0.25d0 * bcp_v1(:, ibcp)
          call eval_rho_jet(r_ias, norbt, c_prim, d_target, .false., &
                            rho0_ias, g0_ias, h0_ias, lap0_ias, gk0, kk0)
          if (sqrt(sum(g0_ias * g0_ias)) > 1.0d-10) then
            n_ias = g0_ias / sqrt(sum(g0_ias * g0_ias))
          else
            n_ias = bcp_nvec(:, ibcp)
          end if

          do ilr = 1, rsp_nlr
            if (trim(rsp_lr_part(ilr)) /= 'REAL') cycle
            d1_sym = 0.5d0 * (rsp_lr_dmo(:, :, ilr) + transpose(rsp_lr_dmo(:, :, ilr)))
            call eval_rho_jet(bcp_xyz(:, ibcp), norbt, c_prim, d1_sym, .false., &
                              rho1_bcp, g1_bcp, h0_ias, lap0_ias, gk0, kk0)
            un_bcp = -dot_product(g1_bcp, bcp_nvec(:, ibcp)) / bcp_evals(3, ibcp)

            call eval_rho_jet(r_ias, norbt, c_prim, d1_sym, .false., &
                              rho1_ias, g1_ias, h0_ias, lap0_ias, gk0, kk0)
            if (sqrt(sum(g0_ias * g0_ias)) > 1.0d-10) then
              un_ias = -dot_product(g1_ias, n_ias) / sqrt(sum(g0_ias * g0_ias))
            else
              un_ias = un_bcp
            end if
            write(lupri, '(A,I4,2X,A4,F12.6,2F28.10)') &
              '@', ibcp, rsp_lr_pert(ilr)(1:4), rsp_lr_omega(ilr), un_bcp, un_ias
          end do
        end do
        deallocate(d1_sym)
      end if

      if (laim_extfield .and. n_bcp > 0 .and. .not. (rsp_lr_ready .and. rsp_nlr > 0)) then
        write(lupri, '(/A/A)') &
          '@  NOTE: .EXTFIELD: no linear-response 1-RDMs are available (none are computed for', &
          '@        a Kramers wave function); the interatomic-surface displacement is not printed.'
      end if

      ! Induced current density at the BCPs with ONE FIXED gauge origin (.CTOCD;
      ! no CTOCD is performed). R_G is the origin of the ANGMOM integrals of
      ! the magnetic response, recorded when the response was computed;
      ! GAGORG may have been moved since (by **PROPERTIES, for example), and
      ! then both parts of J still use R_G.
      if (laim_ctocd) then
        r_gauge = rsp_lr_gauge
        call samc_get_gagorg(r_now)
        if (rsp_lr_ready .and. maxval(abs(r_now - r_gauge)) > 1.0d-10) then
          write(lupri, '(/A/A,3F12.6/A)') &
            '@  NOTE: .CTOCD: the magnetic response was computed with the gauge origin R_G below;', &
            '@        the gauge origin is now', r_now, &
            '@        (moved afterwards, e.g. by **PROPERTIES). Both parts of J use R_G.'
        end if
        found_bz = .false.
        if (rsp_lr_ready .and. rsp_nlr > 0) then
          ! the SA response 1-RDMs belong to the state-averaged ensemble, so its
          ! diamagnetic part must use the ensemble density as well
          allocate(d_rho0(norbt, norbt))
          if (is_sa_mode) then
            d_rho0 = 0.0d0
            do i = 1, sa_nstates
              d_rho0 = d_rho0 + sa_state_w(i) * sa_dmo_unrel(:, :, i)
            end do
          else
            d_rho0 = d_target
          end if
          do ilr = 1, rsp_nlr
            if (trim(rsp_lr_pert(ilr)) == 'BZ' .and. trim(rsp_lr_part(ilr)) == 'IMAG' .and. &
                abs(rsp_lr_omega(ilr)) < 1.0d-12) then
              found_bz = .true.
              write(lupri, '(/A)') &
                '@  Induced current density J^(B_z)(r) at the BCPs, fixed gauge origin, not CTOCD (au):'
              if (is_sa_mode) then
                write(lupri, '(A,3F12.6,A)') '@  gauge origin R_G =', r_gauge, &
                  '  (state-averaged ensemble density and response)'
              else
                write(lupri, '(A,3F12.6)') '@  gauge origin R_G =', r_gauge
              end if
              do ibcp = 1, n_bcp
                call eval_magnetic_current(bcp_xyz(:, ibcp), norbt, c_prim, d_rho0, &
                                           rsp_lr_dmo(1, 1, ilr), 3, r_gauge, j_ctocd)
                write(lupri, '(A,I3,A,3F15.8,A,F15.8)') &
                  '@  BCP', ibcp, ' J^(Bz)(x,y,z) =', j_ctocd(1), j_ctocd(2), j_ctocd(3), &
                  '   |J| =', sqrt(sum(j_ctocd * j_ctocd))
              end do
              exit
            end if
          end do
          deallocate(d_rho0)
        end if
        if (.not. found_bz) then
          write(lupri, '(/A/A/A)') &
            '@  NOTE: .CTOCD: no static (omega = 0) B_z response 1-RDM is available (none for a', &
            '@        Kramers wave function; for SA-MCSCF omega = 0 must be among the frequencies);', &
            '@        the current density is not printed.'
        end if
      end if
    end if

    if (laim_direct .or. laim_basins) then
      do i = 1, n_nuc
        if (nuc_ncore(i) <= 0 .or. .not. nuc_is_nucleus(i)) cycle
        write(lupri, '(/3A,I0,A,I0,A)') '@  AIM Atom ', trim(nuc_nam(i)), ' (centre ', i, '): ', nuc_ncore(i), &
          ' core electrons are replaced by a pseudopotential; the valence density needs no maximum at this nucleus.'
      end do
    end if

    tables_checked = .false.
    tables_refused = .false.
#ifdef VAR_AIM_DIRECT
    if (laim_direct) then
      if (.not. allocated(inact_idx_q)) then
        allocate(inact_idx_q(1)); inact_idx_q = 1
      end if
      if (.not. allocated(act_idx_q)) then
        allocate(act_idx_q(1)); act_idx_q = 1
      end if
      if (.not. allocated(p2_aim)) then
        allocate(p2_aim(1, 1, 1, 1)); p2_aim = 0.0d0
      end if
      call run_inmemory_aim_bie(norbt, c_prim, d_target, n_elec, e_tot_ref, &
                                has_aim_2rdm, n_inact_q, inact_idx_q, &
                                n_act_q, act_idx_q, p2_aim, lupri, tables_refused)
      tables_checked = .true.
    end if
#endif

    if (laim_basins .and. (.not. laim_direct .or. laim_basins_explicit)) then
      if (.not. tables_checked) then
        call aim_grid_verdict(norbt, c_prim, d_target, lupri, tables_refused)
      else if (tables_refused) then
        write(lupri, '(/A)') '@  AIM No grid basin table either (see the refusal above).'
      end if
      if (.not. tables_refused) then
        allocate(n_pop(n_nuc), q_net(n_nuc), dip_basin(3, n_nuc), &
                 g_basin(n_nuc), k_basin(n_nuc), gk_diff(n_nuc))
        call integrate_aim_basins(norbt, c_prim, d_target, n_pop, q_net, &
                                  dip_basin, g_basin, k_basin, gk_diff, lupri)
        deallocate(n_pop, q_net, dip_basin, g_basin, k_basin, gk_diff)
      end if
    end if

    if (laim_explicit) then
      write(lupri, '(A/)') &
        ' ===================================================================='
    end if

    if (allocated(inact_idx_q)) deallocate(inact_idx_q)
    if (allocated(act_idx_q))   deallocate(act_idx_q)
    if (allocated(p2_aim))      deallocate(p2_aim)
    if (allocated(c_sp_alpha))  deallocate(c_sp_alpha)
    if (allocated(c_sp_beta))   deallocate(c_sp_beta)
    deallocate(cmo_use, dv_std, fock_std, t_prim_so, s_so, c_so, &
               c_prim, s_raw, s_chk, s_mo, d_target, d_unrel_k, &
               f_mo, kin_mo, u_no, occ_no, eps_no, c_no, idx_no, work_ev)
  end subroutine aim_drv

end module dalton_aim_wfx
