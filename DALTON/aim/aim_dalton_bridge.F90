!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  ISO_C_BINDING Fortran interface to the amalgamated ISO C17 AIM library
!  (DALTON/aim/aim.h + DALTON/aim/aim.c, libaim 1.2.0 hosted bundle, AIM-WFX-3.0 standard).
!
module aim_dalton_bridge
  use, intrinsic :: iso_c_binding
  implicit none
  private

  ! Execution backends (aim.h enum aim_exec_backend)
  integer(c_int32_t), parameter, public :: AIM_EXEC_SERIAL   = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_OPENMP   = 1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_OSTHREAD = 2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_CUSTOM   = 3_c_int32_t

  ! Symmetry projection modes (aim.h enum aim_sym_mode)
  integer(c_int32_t), parameter, public :: AIM_SYM_C1        = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_SYM_MAXIMAL   = 1_c_int32_t

  ! Wavefunction file formats (aim.h enum aim_wfn_format)
  integer(c_int32_t), parameter, public :: AIM_FMT_UNKNOWN     = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_WFN_CLASSIC = 1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_WIDE_WFN    = 2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_WFX_1_0     = 3_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_PGA_WFX_2_0 = 4_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_AIM_WFX_3   = 5_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_WFX_3_0     = 5_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_FMT_H5          = 6_c_int32_t

  ! Status codes (aim.h enum aim_status)
  integer(c_int32_t), parameter, public :: AIM_OK              =  0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_ARG         = -1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_NOMEM       = -2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_RANGE       = -3_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_IO          = -4_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_PARSE       = -5_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_CONVERGE    = -6_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_UNSUPPORTED = -8_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_PRECISION   = -9_c_int32_t

  ! aim.h enum aim_density_basins_flag: the rays gave the basins of a flow integration that did not converge
  integer(c_int32_t), parameter, public :: AIM_DBAS_FLOW_FALLBACK = 32_c_int32_t

  ! Critical-point types (aim.h enum aim_cp_type)
  integer(c_int32_t), parameter, public :: AIM_CP_DEGENERATE = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_ATTRACTOR  = 1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_BOND       = 2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_RING       = 3_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_CAGE       = 4_c_int32_t

  ! Critical-point record (mirrors struct aim_cp in aim.h)
  type, bind(C), public :: aim_cp_t
    real(c_double)     :: xyz(3)
    real(c_double)     :: rho
    real(c_double)     :: grad_norm
    real(c_double)     :: hess_eig(3)
    real(c_double)     :: laplacian
    real(c_double)     :: krawczyk_radius
    integer(c_int32_t) :: rank
    integer(c_int32_t) :: signature
    integer(c_int32_t) :: cp_type
    integer(c_int32_t) :: local_test_passed
  end type aim_cp_t

  ! Per-atom basin & 3D punctured-Maxwell BIE result (mirrors struct aim_atom_result in aim.h)
  type, bind(C), public :: aim_atom_result_t
    integer(c_int32_t) :: atom_index
    real(c_double)     :: nuclear_charge
    real(c_double)     :: center(3)
    real(c_double)     :: N
    real(c_double)     :: q
    real(c_double)     :: dipole(3)
    real(c_double)     :: volume
    real(c_double)     :: G
    real(c_double)     :: K
    real(c_double)     :: L
    real(c_double)     :: reserved_energy
    real(c_double)     :: V_BIE
    real(c_double)     :: E_BIE
    real(c_double)     :: dV_surf
    real(c_double)     :: lambda_loc
    integer(c_int32_t) :: host_basin   ! 0: a basin; h > 0: a nucleus inside the basin of atom h
  end type aim_atom_result_t

  interface
    function aim_linalg_tier() bind(C, name='aim_linalg_tier') result(tier)
      import :: c_int32_t
      integer(c_int32_t) :: tier
    end function aim_linalg_tier

    function aim_lxyz_to_keith_type(lx, ly, lz) &
        bind(C, name='aim_lxyz_to_keith_type') result(ktype)
      import :: c_int32_t
      integer(c_int32_t), value :: lx, ly, lz
      integer(c_int32_t) :: ktype
    end function aim_lxyz_to_keith_type

    function aim_keith_type_to_lxyz(ptype, lxyz_out3) &
        bind(C, name='aim_keith_type_to_lxyz') result(rc)
      import :: c_int32_t
      integer(c_int32_t), value :: ptype
      integer(c_int32_t), intent(out) :: lxyz_out3(3)
      integer(c_int32_t) :: rc
    end function aim_keith_type_to_lxyz

    function aim_ctx_create(backend, n_threads) &
        bind(C, name='aim_ctx_create') result(ctx)
      import :: c_ptr, c_int32_t
      integer(c_int32_t), value :: backend, n_threads
      type(c_ptr) :: ctx
    end function aim_ctx_create

    subroutine aim_ctx_destroy(ctx) bind(C, name='aim_ctx_destroy')
      import :: c_ptr
      type(c_ptr), value :: ctx
    end subroutine aim_ctx_destroy

    function aim_wfn_create_raw_prims(n_atoms, atomic_Z, atom_xyz, &
        n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit, &
        prim_exponents, n_mo, mo_occ, mo_prim_coeffs, rdm1_mo_optional, &
        check_unit_mos, ortho_err_out, perm_repaired_out, status_out) &
        bind(C, name='aim_wfn_create_raw_prims') result(wfn)
      import :: c_ptr, c_int32_t, c_double
      integer(c_int32_t), value       :: n_atoms, n_prims, n_mo, check_unit_mos
      real(c_double),     intent(in)  :: atomic_Z(*)
      real(c_double),     intent(in)  :: atom_xyz(*)
      integer(c_int32_t), intent(in)  :: prim_center_0based(*)
      type(c_ptr),        value       :: prim_keith_type
      type(c_ptr),        value       :: prim_lxyz_explicit
      real(c_double),     intent(in)  :: prim_exponents(*)
      real(c_double),     intent(in)  :: mo_occ(*)
      real(c_double),     intent(in)  :: mo_prim_coeffs(*)
      type(c_ptr),        value       :: rdm1_mo_optional
      real(c_double),     intent(out) :: ortho_err_out
      integer(c_int32_t), intent(out) :: perm_repaired_out
      integer(c_int32_t), intent(out) :: status_out
      type(c_ptr) :: wfn
    end function aim_wfn_create_raw_prims

    function aim_wfn_set_active_2rdm(wfn, n_inact, inact_mo_idx, &
        n_act, act_mo_idx, ref_mo_C, rdm1_act, rdm2_act_chem) &
        bind(C, name='aim_wfn_set_active_2rdm') result(rc)
      import :: c_ptr, c_int32_t
      type(c_ptr),        value :: wfn
      integer(c_int32_t), value :: n_inact, n_act
      type(c_ptr),        value :: inact_mo_idx
      type(c_ptr),        value :: act_mo_idx
      type(c_ptr),        value :: ref_mo_C
      type(c_ptr),        value :: rdm1_act
      type(c_ptr),        value :: rdm2_act_chem
      integer(c_int32_t) :: rc
    end function aim_wfn_set_active_2rdm

    function aim_wfn_set_edf_primitives(wfn, n_edf, edf_atom, edf_type, &
        edf_exp, edf_coeff) bind(C, name='aim_wfn_set_edf_primitives') result(rc)
      import :: c_ptr, c_int32_t, c_double
      type(c_ptr),        value      :: wfn
      integer(c_int32_t), value      :: n_edf
      integer(c_int32_t), intent(in) :: edf_atom(*)
      integer(c_int32_t), intent(in) :: edf_type(*)
      real(c_double),     intent(in) :: edf_exp(*)
      real(c_double),     intent(in) :: edf_coeff(*)
      integer(c_int32_t) :: rc
    end function aim_wfn_set_edf_primitives

    function aim_wfn_load_file(path, format_out, ortho_err_out, &
        perm_repaired_out, status_out) bind(C, name='aim_wfn_load_file') result(wfn)
      import :: c_ptr, c_char, c_int32_t, c_double
      character(kind=c_char), intent(in)  :: path(*)
      integer(c_int32_t),     intent(out) :: format_out
      real(c_double),         intent(out) :: ortho_err_out
      integer(c_int32_t),     intent(out) :: perm_repaired_out
      integer(c_int32_t),     intent(out) :: status_out
      type(c_ptr) :: wfn
    end function aim_wfn_load_file

    subroutine aim_wfn_destroy(wfn) bind(C, name='aim_wfn_destroy')
      import :: c_ptr
      type(c_ptr), value :: wfn
    end subroutine aim_wfn_destroy

    function aim_find_critical_points(ctx, wfn, max_cps, cps_out, &
        counts_nbrc_out, euler_out) bind(C, name='aim_find_critical_points') result(n_found)
      import :: c_ptr, c_int32_t, aim_cp_t
      type(c_ptr),        value       :: ctx, wfn
      integer(c_int32_t), value       :: max_cps
      type(aim_cp_t),     intent(out) :: cps_out(*)
      integer(c_int32_t), intent(out) :: counts_nbrc_out(4)
      integer(c_int32_t), intent(out) :: euler_out
      integer(c_int32_t) :: n_found
    end function aim_find_critical_points

    function aim_integrate_basins(ctx, wfn, &
        compute_bie, atoms_out, delta_pair_out, summary_out) &
        bind(C, name='aim_integrate_basins') result(rc)
      import :: c_ptr, c_int32_t, c_double, aim_atom_result_t
      type(c_ptr),             value       :: ctx, wfn
      integer(c_int32_t),      value       :: compute_bie
      type(aim_atom_result_t), intent(out) :: atoms_out(*)
      type(c_ptr),             value       :: delta_pair_out
      real(c_double),          intent(out) :: summary_out(4)
      integer(c_int32_t) :: rc
    end function aim_integrate_basins

    ! one basin for every density maximum, matched to the nuclei (aim_host_basins.c)
    function aim_host_density_basins( &
         ctx, wfn, natom, atomic_number, atom_xyz, compute_bie, max_rows, rows_out, row_atom_out, &
         report_out9, n_rows_out, summary_out3, status_flags_out, n_unconverged_out) &
         bind(C, name='aim_host_density_basins') result(rc)
      import :: c_ptr, c_int32_t, c_double, aim_atom_result_t
      type(c_ptr), value :: ctx, wfn
      integer(c_int32_t), value :: natom, compute_bie, max_rows
      integer(c_int32_t), intent(in) :: atomic_number(*)
      real(c_double), intent(in) :: atom_xyz(*)
      type(aim_atom_result_t), intent(out) :: rows_out(*)
      integer(c_int32_t), intent(out) :: row_atom_out(*), n_rows_out, status_flags_out, n_unconverged_out
      real(c_double), intent(out) :: report_out9(9, *), summary_out3(3)
      integer(c_int32_t) :: rc
    end function aim_host_density_basins

    ! one basin per nucleus, for a molecule with a replaced core (aim_host_basins.c)
    function aim_host_integrate_basins( &
         ctx, wfn, atomic_Z, atom_xyz, compute_bie, sym_mode, unfold_full_orbit, &
         atoms_out, n_unique_computed_out, delta_pair_out, summary_out, report_out9, n_unconverged_atoms_out) &
         bind(C, name='aim_host_integrate_basins') result(rc)
      import :: c_ptr, c_int32_t, c_double, aim_atom_result_t
      type(c_ptr), value :: ctx, wfn
      real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
      integer(c_int32_t), value :: compute_bie, sym_mode, unfold_full_orbit
      type(aim_atom_result_t), intent(out) :: atoms_out(*)
      integer(c_int32_t), intent(out) :: n_unique_computed_out
      type(c_ptr), value :: delta_pair_out
      real(c_double), intent(out) :: summary_out(4), report_out9(9, *)
      integer(c_int32_t), intent(out) :: n_unconverged_atoms_out
      integer(c_int32_t) :: rc
    end function aim_host_integrate_basins

    ! replaced cores whose shell is missing toward another nucleus (aim_host_basins.c)
    function aim_host_check_shells( &
         ctx, wfn, natom, atomic_number, atomic_Z, core_replaced, atom_xyz, shell_out) &
         bind(C, name='aim_host_check_shells') result(n_failing)
      import :: c_ptr, c_int32_t, c_double
      type(c_ptr), value :: ctx, wfn
      integer(c_int32_t), value :: natom
      integer(c_int32_t), intent(in) :: atomic_number(*), core_replaced(*)
      real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
      real(c_double), intent(out) :: shell_out(4, *)
      integer(c_int32_t) :: n_failing
    end function aim_host_check_shells

    ! nuclei without a density maximum of their own, and maxima at no nucleus (aim_host_basins.c)
    function aim_host_check_maxima( &
         natom, atomic_number, atomic_Z, core_replaced, atom_xyz, n_cps, cps, nucleus_gap_out, &
         max_extra, extra_out, n_extra_out) bind(C, name='aim_host_check_maxima') result(n_missing)
      import :: c_int32_t, c_double, aim_cp_t
      integer(c_int32_t), value :: natom, n_cps, max_extra
      integer(c_int32_t), intent(in) :: atomic_number(*), core_replaced(*)
      real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
      type(aim_cp_t), intent(in) :: cps(*)
      real(c_double), intent(out) :: nucleus_gap_out(4, *), extra_out(4, *)
      integer(c_int32_t), intent(out) :: n_extra_out
      integer(c_int32_t) :: n_missing
    end function aim_host_check_maxima
  end interface

  public :: aim_linalg_tier
  public :: aim_lxyz_to_keith_type
  public :: aim_keith_type_to_lxyz
  public :: aim_ctx_create
  public :: aim_ctx_destroy
  public :: aim_wfn_create_raw_prims
  public :: aim_wfn_set_active_2rdm
  public :: aim_wfn_set_edf_primitives
  public :: aim_wfn_load_file
  public :: aim_load_file_f
  public :: aim_wfn_destroy
  public :: aim_find_critical_points
  public :: aim_integrate_basins
  public :: aim_host_density_basins
  public :: aim_host_integrate_basins
  public :: aim_host_check_maxima
  public :: aim_host_check_shells

contains

  !---------------------------------------------------------------------------
  ! Fortran string wrapper for aim_wfn_load_file (appends c_null_char)
  !---------------------------------------------------------------------------
  function aim_load_file_f(path_f, format_out, ortho_err_out, &
                           perm_repaired_out, status_out) result(wfn)
    character(len=*),   intent(in)  :: path_f
    integer(c_int32_t), intent(out) :: format_out
    real(c_double),     intent(out) :: ortho_err_out
    integer(c_int32_t), intent(out) :: perm_repaired_out
    integer(c_int32_t), intent(out) :: status_out
    type(c_ptr) :: wfn

    character(kind=c_char), allocatable :: c_path(:)
    integer :: i, nlen

    nlen = len_trim(path_f)
    allocate(c_path(nlen + 1))
    do i = 1, nlen
      c_path(i) = path_f(i:i)
    end do
    c_path(nlen + 1) = c_null_char

    wfn = aim_wfn_load_file(c_path, format_out, ortho_err_out, &
                            perm_repaired_out, status_out)
    deallocate(c_path)
  end function aim_load_file_f

end module aim_dalton_bridge
