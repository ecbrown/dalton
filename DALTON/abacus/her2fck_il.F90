!
!  Dalton, a molecular electronic structure program
!  Copyright (C) The Dalton Authors (see AUTHORS file for details).
!
!  This program is free software; you can redistribute it and/or
!  modify it under the terms of the GNU Lesser General Public
!  License version 2.1 as published by the Free Software Foundation.
!
!  This program is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
!  Lesser General Public License for more details.
!
!  If a copy of the GNU LGPL v2.1 was not distributed with this
!  code, you can obtain one at https://www.gnu.org/licenses/old-licenses/lgpl-2.1.en.html.
!
!
! Dec 2026: Fock matrix contraction for several density matrices at once.
!
! When a direct Fock build has NDMAT >= 2 density matrices (e.g. the trial
! vectors in a response calculation), FCKCON used to be called once per
! density for each integral batch, i.e. NDMAT sweeps over the packed
! integral list with scattered updates.  Here density-interleaved copies
!     DIL(k,a,b) = DMAT(a,b,k),   FIL(k,a,b) (accumulated Fock matrices)
! are set up once per TWOINT call (fckil_setup), all densities are contracted
! in one sweep over the integral list with the density index innermost
! (fckil_contract, called from INTFC1), and the result is added back to FMAT
! (fckil_finish) before the worker sends FMAT (PARLOP) or TWOLOP returns.
!
module fckil

   implicit none
   private

   public :: fckil_setup, fckil_finish, fckil_contract, fckil_is_active

   ! Use the interleaved path only for 2 <= NDMAT <= MAX_NDMAT.
   integer, parameter :: MAX_NDMAT = 64
   ! Densities are processed in chunks of VL (compile-time constant, so
   ! the inner loops become single SIMD operations); LDK is a multiple of VL.
   integer, parameter :: VL = 8

   logical, save :: active = .false.
   integer, save :: nd   = 0      ! number of density matrices
   integer, save :: nch  = 0      ! number of chunks of VL densities
   integer, save :: nb   = 0      ! number of basis functions
   ! DIL(kk,ab,ich) = DMAT(a,b,(ich-1)*VL+kk), ab = a + (b-1)*nb
   real(8), allocatable, save :: dil(:,:,:), fil(:,:,:)

contains

   logical function fckil_is_active()
      fckil_is_active = active
   end function fckil_is_active

   subroutine fckil_setup(dmat, ndmat, nbasis)
      integer, intent(in) :: ndmat, nbasis
      real(8), intent(in) :: dmat(nbasis*nbasis, ndmat)
      integer :: ab, k, ich, kk

      if (active) call fckil_release()
      if (ndmat < 2 .or. ndmat > MAX_NDMAT) return
      nd  = ndmat
      nch = (ndmat + VL - 1)/VL
      nb  = nbasis
      allocate(dil(VL, nb*nb, nch), fil(VL, nb*nb, nch))
      do ich = 1, nch
         do ab = 1, nb*nb
            do kk = 1, VL
               k = (ich - 1)*VL + kk
               if (k <= nd) then
                  dil(kk, ab, ich) = dmat(ab, k)
               else
                  dil(kk, ab, ich) = 0.0d0
               end if
            end do
         end do
      end do
      fil = 0.0d0
      active = .true.
   end subroutine fckil_setup

   subroutine fckil_finish(fmat, ndmat, nbasis)
      ! FMAT(a,b,k) += FIL(k,a,b); release the interleaved copies.
      integer, intent(in)    :: ndmat, nbasis
      real(8), intent(inout) :: fmat(nbasis*nbasis, ndmat)
      integer :: ab, k, ich, kk

      if (.not. active) return
      if (ndmat /= nd .or. nbasis /= nb) &
         call quit('fckil_finish: dimensions differ from fckil_setup')
      do k = 1, nd
         ich = (k - 1)/VL + 1
         kk  = k - (ich - 1)*VL
         do ab = 1, nb*nb
            fmat(ab, k) = fmat(ab, k) + fil(kk, ab, ich)
         end do
      end do
      call fckil_release()
   end subroutine fckil_finish

   subroutine fckil_release()
      if (allocated(dil)) deallocate(dil)
      if (allocated(fil)) deallocate(fil)
      active = .false.
      nd = 0
      nch = 0
      nb = 0
   end subroutine fckil_release

   subroutine fckil_contract(aoint, ind, nind, nbuf, ndmat, ix, iy, fac, hfxfac, hfxmu)
      ! Contract the NBUF packed integrals AOINT(j), with indices IND(j,1:4),
      ! with all density matrices.  IX(k), IY(k) are the symmetry and
      ! contribution types of density k as computed in INTFC1 (IY(k) = 0:
      ! skip density k), FAC(k) the integral factor.  The per-density
      ! logic is that of FCKCON (herfckcon.F), which this replaces.
      integer, intent(in) :: nind, nbuf, ndmat
      integer, intent(in) :: ind(nind, 4), ix(ndmat), iy(ndmat)
      real(8), intent(in) :: aoint(nbuf), fac(ndmat), hfxfac, hfxmu

      real(8), parameter :: d0 = 0.0d0, dp25 = 0.25d0, dp5 = 0.5d0
      real(8) :: wcs(MAX_NDMAT+VL), wes(MAX_NDMAT+VL)
      real(8) :: wcg(MAX_NDMAT+VL), weg(MAX_NDMAT+VL)
      integer :: k, k0, ich, jy
      logical :: anys, anyg

      if (.not. active) call quit('fckil_contract: not active')
      if (ndmat /= nd) call quit('fckil_contract: NDMAT differs from fckil_setup')

      ! Coulomb (wc) and exchange (we) weights per density, for the
      ! symmetric/antisymmetric (s) and the general (g) kernels.
      wcs = d0; wes = d0; wcg = d0; weg = d0
      anys = .false.; anyg = .false.
      do k = 1, nd
         if (iy(k) == 0) cycle
         if (ix(k) /= 2) then
            jy = iy(k)
         else
            jy = iy(k) - mod(iy(k), 2)   ! no Coulomb for antisymmetric density
         end if
         if (hfxfac == d0 .and. hfxmu == d0) jy = mod(jy, 2)
         if (hfxmu /= d0) jy = 2          ! only exchange
         if (jy == 0) cycle
         select case (ix(k))
         case (1, 2)
            if (jy == 1 .or. jy == 3) wcs(k) = fac(k)
            if (jy == 2 .or. jy == 3) wes(k) = -dp25*hfxfac*fac(k)
            anys = .true.
         case (0)
            if (jy == 1 .or. jy == 3) wcg(k) = fac(k)
            if (jy == 2 .or. jy == 3) weg(k) = -dp5*hfxfac*fac(k)
            anyg = .true.
         case default
            call quit('fckil_contract: specified IFCTYP not implemented.')
         end select
      end do

      do ich = 1, nch
         k0 = (ich - 1)*VL
         if (anys) then
            if (any(wcs(k0+1:k0+VL) /= d0) .or. any(wes(k0+1:k0+VL) /= d0)) &
               call contract_sym(fil(1,1,ich), dil(1,1,ich), nb, wcs(k0+1), wes(k0+1), &
                                 aoint, ind, nind, nbuf)
         end if
         if (anyg) then
            if (any(wcg(k0+1:k0+VL) /= d0) .or. any(weg(k0+1:k0+VL) /= d0)) &
               call contract_gen(fil(1,1,ich), dil(1,1,ich), nb, wcg(k0+1), weg(k0+1), &
                                 aoint, ind, nind, nbuf)
         end if
      end do

   end subroutine fckil_contract

   subroutine contract_sym(f, d, nb, wc, we, aoint, ind, nind, nbuf)
      ! Symmetric or antisymmetric density matrices (FCKCON, IX = 1,2),
      ! one chunk of VL densities; f(:,ab), d(:,ab) with ab = a + (b-1)*nb.
      integer, intent(in)    :: nb, nind, nbuf, ind(nind, 4)
      real(8), intent(inout) :: f(VL, nb*nb)
      real(8), intent(in)    :: d(VL, nb*nb), wc(VL), we(VL), aoint(nbuf)
      real(8) :: gc(VL), ge(VL), g
      integer :: j, a, b, c, dd, iab, icd, ica, ida, icb, idb
      do j = 1, nbuf
         a  = ind(j, 1) - 1
         b  = ind(j, 2) - 1
         c  = ind(j, 3) - 1
         dd = ind(j, 4) - 1
         iab = 1 + a + b*nb
         icd = 1 + c + dd*nb
         ica = 1 + c + a*nb
         ida = 1 + dd + a*nb
         icb = 1 + c + b*nb
         idb = 1 + dd + b*nb
         g  = aoint(j)
         gc = g*wc
         ge = g*we
         f(:, iab) = f(:, iab) + gc*d(:, icd)
         f(:, icd) = f(:, icd) + gc*d(:, iab)
         f(:, ica) = f(:, ica) + ge*d(:, idb)
         f(:, ida) = f(:, ida) + ge*d(:, icb)
         f(:, icb) = f(:, icb) + ge*d(:, ida)
         f(:, idb) = f(:, idb) + ge*d(:, ica)
      end do
   end subroutine contract_sym

   subroutine contract_gen(f, d, nb, wc, we, aoint, ind, nind, nbuf)
      ! General density matrices, no permutational symmetry (FCKCON, IX = 0),
      ! one chunk of VL densities; f(:,ab), d(:,ab) with ab = a + (b-1)*nb.
      integer, intent(in)    :: nb, nind, nbuf, ind(nind, 4)
      real(8), intent(inout) :: f(VL, nb*nb)
      real(8), intent(in)    :: d(VL, nb*nb), wc(VL), we(VL), aoint(nbuf)
      real(8) :: gc(VL), ge(VL), gcd(VL), gab(VL), g
      integer :: j, a, b, c, dd
      integer :: iab, iba, icd, idc, ica, iac, ida, iad, icb, ibc, idb, ibd
      do j = 1, nbuf
         a  = ind(j, 1) - 1
         b  = ind(j, 2) - 1
         c  = ind(j, 3) - 1
         dd = ind(j, 4) - 1
         iab = 1 + a + b*nb
         iba = 1 + b + a*nb
         icd = 1 + c + dd*nb
         idc = 1 + dd + c*nb
         ica = 1 + c + a*nb
         iac = 1 + a + c*nb
         ida = 1 + dd + a*nb
         iad = 1 + a + dd*nb
         icb = 1 + c + b*nb
         ibc = 1 + b + c*nb
         idb = 1 + dd + b*nb
         ibd = 1 + b + dd*nb
         g  = aoint(j)
         gc = g*wc
         ge = g*we
         gcd = gc*(d(:, icd) + d(:, idc))
         gab = gc*(d(:, iab) + d(:, iba))
         f(:, iab) = f(:, iab) + gcd
         f(:, iba) = f(:, iba) + gcd
         f(:, icd) = f(:, icd) + gab
         f(:, idc) = f(:, idc) + gab
         f(:, ica) = f(:, ica) + ge*d(:, idb)
         f(:, ida) = f(:, ida) + ge*d(:, icb)
         f(:, icb) = f(:, icb) + ge*d(:, ida)
         f(:, idb) = f(:, idb) + ge*d(:, ica)
         f(:, iac) = f(:, iac) + ge*d(:, ibd)
         f(:, iad) = f(:, iad) + ge*d(:, ibc)
         f(:, ibc) = f(:, ibc) + ge*d(:, iad)
         f(:, ibd) = f(:, ibd) + ge*d(:, iac)
      end do
   end subroutine contract_gen

end module fckil
