!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  ISO_C_BINDING Fortran interface to the amalgamated ISO C17 QTAIM library
!  (DALTON/aim/QTAIM.h + DALTON/aim/QTAIM.c, QTAIM-WFX-3.0 standard).
!
module qtaim_dalton_bridge
  use, intrinsic :: iso_c_binding
  implicit none
  private

  ! Execution backends (QTAIM.h enum qtaim_exec_backend)
  integer(c_int32_t), parameter, public :: QTAIM_EXEC_SERIAL   = 0_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_EXEC_OPENMP   = 1_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_EXEC_OSTHREAD = 2_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_EXEC_CUSTOM   = 3_c_int32_t

  ! Symmetry projection modes (QTAIM.h enum qtaim_sym_mode)
  integer(c_int32_t), parameter, public :: QTAIM_SYM_C1        = 0_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_SYM_MAXIMAL   = 1_c_int32_t

  ! Wavefunction file formats (QTAIM.h enum qtaim_wfn_format)
  integer(c_int32_t), parameter, public :: QTAIM_FMT_UNKNOWN     = 0_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_FMT_WFN_CLASSIC = 1_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_FMT_WIDE_WFN    = 2_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_FMT_WFX_1_0     = 3_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_FMT_PGA_WFX_2_0 = 4_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_FMT_QTAIM_WFX_3 = 5_c_int32_t

  ! Status codes (QTAIM.h enum qtaim_status)
  integer(c_int32_t), parameter, public :: QTAIM_OK           =  0_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_UNSUPPORTED = -8_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_ARG      = -1_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_NOMEM    = -2_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_RANGE    = -3_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_IO       = -4_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_PARSE    = -5_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_ERR_CONVERGE = -6_c_int32_t

  ! Critical-point types (QTAIM.h enum qtaim_cp_type)
  integer(c_int32_t), parameter, public :: QTAIM_CP_DEGENERATE = 0_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_CP_ATTRACTOR  = 1_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_CP_BOND       = 2_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_CP_RING       = 3_c_int32_t
  integer(c_int32_t), parameter, public :: QTAIM_CP_CAGE       = 4_c_int32_t

  ! Certified critical-point record (mirrors struct qtaim_cp in QTAIM.h)
  type, bind(C), public :: qtaim_cp_t
    real(c_double)     :: xyz(3)
    real(c_double)     :: rho
    real(c_double)     :: grad_norm
    real(c_double)     :: hess_eig(3)
    real(c_double)     :: laplacian
    real(c_double)     :: krawczyk_radius
    integer(c_int32_t) :: rank
    integer(c_int32_t) :: signature
    integer(c_int32_t) :: cp_type
    integer(c_int32_t) :: certified
  end type qtaim_cp_t

  ! Per-atom basin & 3D punctured-Maxwell IQA result (mirrors struct qtaim_atom_result in QTAIM.h)
  type, bind(C), public :: qtaim_atom_result_t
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
    real(c_double)     :: E_virial
    real(c_double)     :: V_IQA
    real(c_double)     :: E_IQA
    real(c_double)     :: dV_surf
    real(c_double)     :: lambda_loc
  end type qtaim_atom_result_t

  interface
    function qtaim_linalg_tier() bind(C, name='qtaim_linalg_tier') result(tier)
      import :: c_int32_t
      integer(c_int32_t) :: tier
    end function qtaim_linalg_tier

    function qtaim_lxyz_to_keith_type(lx, ly, lz) &
        bind(C, name='qtaim_lxyz_to_keith_type') result(ktype)
      import :: c_int32_t
      integer(c_int32_t), value :: lx, ly, lz
      integer(c_int32_t) :: ktype
    end function qtaim_lxyz_to_keith_type

    function qtaim_keith_type_to_lxyz(ptype, lxyz_out3) &
        bind(C, name='qtaim_keith_type_to_lxyz') result(rc)
      import :: c_int32_t
      integer(c_int32_t), value :: ptype
      integer(c_int32_t), intent(out) :: lxyz_out3(3)
      integer(c_int32_t) :: rc
    end function qtaim_keith_type_to_lxyz

    function qtaim_ctx_create(backend, n_threads) &
        bind(C, name='qtaim_ctx_create') result(ctx)
      import :: c_ptr, c_int32_t
      integer(c_int32_t), value :: backend, n_threads
      type(c_ptr) :: ctx
    end function qtaim_ctx_create

    subroutine qtaim_ctx_destroy(ctx) bind(C, name='qtaim_ctx_destroy')
      import :: c_ptr
      type(c_ptr), value :: ctx
    end subroutine qtaim_ctx_destroy

    function qtaim_wfn_create_raw_prims(n_atoms, atomic_Z, atom_xyz, &
        n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit, &
        prim_exponents, n_mo, mo_occ, mo_prim_coeffs, rdm1_mo_optional, &
        check_unit_mos, ortho_err_out, perm_repaired_out, status_out) &
        bind(C, name='qtaim_wfn_create_raw_prims') result(wfn)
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
    end function qtaim_wfn_create_raw_prims

    function qtaim_wfn_set_active_2rdm(wfn, n_inact, inact_mo_idx, &
        n_act, act_mo_idx, ref_mo_C, rdm1_act, rdm2_act_chem) &
        bind(C, name='qtaim_wfn_set_active_2rdm') result(rc)
      import :: c_ptr, c_int32_t
      type(c_ptr),        value :: wfn
      integer(c_int32_t), value :: n_inact, n_act
      type(c_ptr),        value :: inact_mo_idx
      type(c_ptr),        value :: act_mo_idx
      type(c_ptr),        value :: ref_mo_C
      type(c_ptr),        value :: rdm1_act
      type(c_ptr),        value :: rdm2_act_chem
      integer(c_int32_t) :: rc
    end function qtaim_wfn_set_active_2rdm

    function qtaim_wfn_set_edf_primitives(wfn, n_edf, edf_atom, edf_type, &
        edf_exp, edf_coeff) bind(C, name='qtaim_wfn_set_edf_primitives') result(rc)
      import :: c_ptr, c_int32_t, c_double
      type(c_ptr),        value      :: wfn
      integer(c_int32_t), value      :: n_edf
      integer(c_int32_t), intent(in) :: edf_atom(*)
      integer(c_int32_t), intent(in) :: edf_type(*)
      real(c_double),     intent(in) :: edf_exp(*)
      real(c_double),     intent(in) :: edf_coeff(*)
      integer(c_int32_t) :: rc
    end function qtaim_wfn_set_edf_primitives

    function qtaim_wfn_load_file(path, format_out, ortho_err_out, &
        perm_repaired_out, status_out) bind(C, name='qtaim_wfn_load_file') result(wfn)
      import :: c_ptr, c_char, c_int32_t, c_double
      character(kind=c_char), intent(in)  :: path(*)
      integer(c_int32_t),     intent(out) :: format_out
      real(c_double),         intent(out) :: ortho_err_out
      integer(c_int32_t),     intent(out) :: perm_repaired_out
      integer(c_int32_t),     intent(out) :: status_out
      type(c_ptr) :: wfn
    end function qtaim_wfn_load_file

    subroutine qtaim_wfn_destroy(wfn) bind(C, name='qtaim_wfn_destroy')
      import :: c_ptr
      type(c_ptr), value :: wfn
    end subroutine qtaim_wfn_destroy

    function qtaim_find_critical_points(ctx, wfn, max_cps, cps_out, &
        counts_nbrc_out, euler_out) bind(C, name='qtaim_find_critical_points') result(n_found)
      import :: c_ptr, c_int32_t, qtaim_cp_t
      type(c_ptr),        value       :: ctx, wfn
      integer(c_int32_t), value       :: max_cps
      type(qtaim_cp_t),   intent(out) :: cps_out(*)
      integer(c_int32_t), intent(out) :: counts_nbrc_out(4)
      integer(c_int32_t), intent(out) :: euler_out
      integer(c_int32_t) :: n_found
    end function qtaim_find_critical_points

    function qtaim_refine_and_certify_cp(wfn, seed_xyz, krawczyk_box_halfwidth, &
        cp_out) bind(C, name='qtaim_refine_and_certify_cp') result(rc)
      import :: c_ptr, c_int32_t, c_double, qtaim_cp_t
      type(c_ptr),      value       :: wfn
      real(c_double),   intent(in)  :: seed_xyz(3)
      real(c_double),   value       :: krawczyk_box_halfwidth
      type(qtaim_cp_t), intent(out) :: cp_out
      integer(c_int32_t) :: rc
    end function qtaim_refine_and_certify_cp

    function qtaim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, &
        compute_iqa, atoms_out, delta_pair_out, summary_out) &
        bind(C, name='qtaim_integrate_basins') result(rc)
      import :: c_ptr, c_int32_t, c_double, qtaim_atom_result_t
      type(c_ptr),              value       :: ctx, wfn
      integer(c_int32_t),       value       :: n_theta, n_phi, n_rad, compute_iqa
      type(qtaim_atom_result_t), intent(out) :: atoms_out(*)
      type(c_ptr),              value       :: delta_pair_out
      real(c_double),           intent(out) :: summary_out(4)
      integer(c_int32_t) :: rc
    end function qtaim_integrate_basins

    function qtaim_integrate_basins_sym(ctx, wfn, n_theta, n_phi, n_rad, &
        compute_iqa, sym_mode, unfold_full_orbit, atoms_out, &
        n_unique_computed_out, delta_pair_out, summary_out) &
        bind(C, name='qtaim_integrate_basins_sym') result(rc)
      import :: c_ptr, c_int32_t, c_double, qtaim_atom_result_t
      type(c_ptr),              value       :: ctx, wfn
      integer(c_int32_t),       value       :: n_theta, n_phi, n_rad, compute_iqa
      integer(c_int32_t),       value       :: sym_mode, unfold_full_orbit
      type(qtaim_atom_result_t), intent(out) :: atoms_out(*)
      integer(c_int32_t),       intent(out) :: n_unique_computed_out
      type(c_ptr),              value       :: delta_pair_out
      real(c_double),           intent(out) :: summary_out(4)
      integer(c_int32_t) :: rc
    end function qtaim_integrate_basins_sym

    function qtaim_host_integrate_basins( &
         ctx, wfn, atomic_Z, atom_xyz, n_theta, n_phi, n_rad, compute_iqa, sym_mode, unfold_full_orbit, &
         atoms_out, n_unique_computed_out, delta_pair_out, summary_out, report_out9, n_unconverged_atoms_out) &
         bind(C, name='qtaim_host_integrate_basins') result(rc)
      import :: c_ptr, c_int32_t, c_double, qtaim_atom_result_t
      type(c_ptr), value :: ctx, wfn
      real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
      integer(c_int32_t), value :: n_theta, n_phi, n_rad, compute_iqa, sym_mode, unfold_full_orbit
      type(qtaim_atom_result_t), intent(out) :: atoms_out(*)
      integer(c_int32_t), intent(out) :: n_unique_computed_out
      type(c_ptr), value :: delta_pair_out
      real(c_double), intent(out) :: summary_out(4), report_out9(9, *)
      integer(c_int32_t), intent(out) :: n_unconverged_atoms_out
      integer(c_int32_t) :: rc
    end function qtaim_host_integrate_basins
  end interface

  public :: qtaim_linalg_tier
  public :: qtaim_lxyz_to_keith_type
  public :: qtaim_keith_type_to_lxyz
  public :: qtaim_ctx_create
  public :: qtaim_ctx_destroy
  public :: qtaim_wfn_create_raw_prims
  public :: qtaim_wfn_set_active_2rdm
  public :: qtaim_wfn_set_edf_primitives
  public :: qtaim_wfn_load_file
  public :: qtaim_load_file_f
  public :: qtaim_wfn_destroy
  public :: qtaim_find_critical_points
  public :: qtaim_refine_and_certify_cp
  public :: qtaim_integrate_basins
  public :: qtaim_integrate_basins_sym
  public :: qtaim_host_integrate_basins

contains

  !---------------------------------------------------------------------------
  ! Fortran string wrapper for qtaim_wfn_load_file (appends c_null_char)
  !---------------------------------------------------------------------------
  function qtaim_load_file_f(path_f, format_out, ortho_err_out, &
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

    wfn = qtaim_wfn_load_file(c_path, format_out, ortho_err_out, &
                              perm_repaired_out, status_out)
    deallocate(c_path)
  end function qtaim_load_file_f

end module qtaim_dalton_bridge
