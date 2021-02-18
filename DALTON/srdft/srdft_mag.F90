#define SRDFT_MAG_DEBUG -1
!*****************************************************************************
      SUBROUTINE SRDFTBRHS(FD, WORK,LWORK,IPRINT)
!*****************************************************************************
!  nasht = number of active shells (sorted by symmetry)
!  nbast = number of atomic basis functions (sorted by symmetry)
!  dft_isgga() = some function in functional.h/c which ask whether or not GGA functional is used??
!  kdmat = start of memory allocation for density matrix construction.
!  kfmat = start of memory allocation for Fock matrix contruction
!  ndao = number of density matrices in AO basis.
!  dftdns = returns AO density matrix.
!  memget2 = allocates the specified vector of memory as well as data type.
!  fckden = contructs the one-electron Fock density.
!*****************************************************************************
      implicit none

! priunit.h : LUPRI
! inftap.h : LUSIFC
! inforb.h : NCMOT, N2BASX, NASHT, ...
! dftcom.h : srdft_spindns, IPRDFT
#include "priunit.h"
#include "inftap.h"
#include "inforb.h"
#include "dftcom.h"
#include "dummy.h"
#include "srdft_info.h"

      integer, intent(in) :: iprint
      integer :: LWORK, ipnt, ipnt_st, ipnt_end, iatom
      real*8  :: WORK(LWORK), EDFT(3), FD(n2basx,*)
      integer :: NDAO, KFREE, LFREE, KDAO, KDCAO, KDVAO, &
                 KCMO, KDV, KLAO, KQTAO, QTAO, NUCDEP

      CALL QENTER('SRDFTBRHS')
      KFREE = 1
      LFREE = LWORK
      IF (NASHT .GT. 0) THEN
         IF (SRDFT_SPINDNS) THEN
            NDAO = 2 ! DT=DC+DV and DS
         ELSE 
            NDAO = 1 ! DT=DC+DV
         END IF
      ELSE 
         NDAO = 1 ! DT=DC
      END IF
      CALL MEMGET2('REAL','DAO',KDAO,NDAO*N2BASX,WORK,KFREE,LFREE)

!     write(lupri,*) 'DAO-C1'
!     call output(work(kdao),1, nbast,1, nbast, nbast, &
!                                            nbast, -1, lupri)
!     write(lupri,*) 'DAO-S1'
!     call output(work(kdao+n2basx),1, nbast,1, nbast, nbast, &
!                                            nbast, -1, lupri)

      ! allocation for MO reortho contribution QTAO (see comment below)
      ! and 3 FD matrices (x,y,z).
      CALL MEMGET2('REAL','QTAO',KQTAO,6*N2BASX, &
         WORK,KFREE,LFREE)

!     get mo coefficients in CMO, and DV, DS if needed
      CALL MEMGET2('REAL','CMO',KCMO,NCMOT,WORK,KFREE,LFREE)
      IF (LUSIFC .LE. 0) THEN !Remember to open LUSIFC
         CALL QUIT('SIRIFC not open in SRDFTBRHS')
      END IF
      REWIND LUSIFC
      CALL MOLLAB(LBSIFC,LUSIFC,LUPRI)
      READ (LUSIFC)
      READ (LUSIFC)
      CALL READT (LUSIFC,NCMOT,WORK(KCMO))

!     read DV (and DS, if SRDFT_SPINDNS)
      IF (NASHT .GT. 0) THEN
         CALL MEMGET2('REAL','DV',KDV,NDAO*NNASHX,WORK,KFREE,LFREE)
         READ (LUSIFC)
         CALL READT (LUSIFC,NDAO*NNASHX,WORK(KDV))
      ELSE
         CALL MEMGET2('REAL','DV',KDV, 0,WORK,KFREE,LFREE)
      END IF

      IF (NASHT .EQ. 0) THEN
         KDCAO = KDAO
         KDVAO = KDAO
      ELSE
         KDVAO = KDAO
         CALL MEMGET2('REAL','DCAO',KDCAO,N2BASX,WORK,KFREE,LFREE)
      END IF
      call DZERO(WORK(KDCAO), N2BASX) 
      call DZERO(WORK(KQTAO), 6*N2BASX)

      CALL FCKDEN((NISHT.GT.0),(NASHT.GT.0), &
                  WORK(KDCAO),WORK(KDVAO),WORK(KCMO),WORK(KDV), &
                  WORK(KFREE),LFREE)
      IF (NISHT .GT. 0 .AND. NASHT .GT. 0) THEN
         CALL DAXPY(N2BASX,1.0D0,WORK(KDCAO),1,WORK(KDVAO),1)
      END IF 

!*********************************************************************
!     Calculate QTAO_a = SAO^(-1) * SAO_a
      CALL SRDFT_GET_QTAO(0, WORK(KCMO), WORK(KQTAO), &
                          WORK, KFREE, LFREE, IPRDFT)
!     SUBROUTINE SRDFT_GET_QTAO(IATOM,CMO,QTAO,
!                               WORK,KFREE,LFREE,IPRINT)

#ifdef SRDFT_MAG_DEBUG > 5
      write(lupri,*) 'KQTAO after SRDFT_GET_QTAO before SRDFT'
      call output(work(kqtao+3*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
      write(lupri,*) 'KQTAO2 after SRDFT_GET_QTAO before SRDFT'
      call output(work(kqtao+4*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
      write(lupri,*) 'KQTAO3 after SRDFT_GET_QTAO before SRDFT'
      call output(work(kqtao+5*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
#endif

      CALL MEMREL('after SRDFT_GET_QTAO',WORK,1,KCMO,KFREE,LFREE)
!*********************************************************************
!     write(lupri,*) 'NDAO b', NDAO

!     write(lupri,*) 'DAO-C'
!     write(lupri,*) 'WORK(KDAO)', WORK(KDAO)
      call SRDFT(NDAO,WORK(KQTAO),WORK(KDAO),EDFT,vdummy,.FALSE., &
                 .FALSE.,.FALSE.,.TRUE.,.FALSE.,.FALSE.,WORK(KFREE), &
                 LFREE, IPRDFT)
!     CALL SRDFT(ND_SIM,VXCMAT,DMAT,EDFT,HESDFT,DOERG,
!    &           DO_MOLGRAD,DO_MOLHES,DOLND,DOATR,TRIPLET,WORK,LWORK,IPRINT_in)

#ifdef SRDFT_MAG_DEBUG > 5
      write(lupri,*) 'KQTAO1 after SRDFT'
      call output(work(kqtao+3*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
      write(lupri,*) 'KQTAO2 after SRDFT'
      call output(work(kqtao+4*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
      write(lupri,*) 'KQTAO3 after SRDFT'
      call output(work(kqtao+5*n2basx),1, nbast,1, nbast, nbast, &
                                             nbast, -1, lupri)
#endif

      ! Contributions from SRDFT into 3 FD matrices.
      CALL DAXPY(3*N2BASX,1.0D0,WORK(KQTAO+3*N2BASX),1,FD,1)

      call MEMREL('SRDFTBRHS',WORK,1,1,KFREE,LFREE)
      call QEXIT('SRDFTBRHS')
      return
      end subroutine !srdftbrhs


!*****************************************************************************
      subroutine SRDFT_LOND(d1E, coorx, coory, coorz, gao, gao1, gab1, &
                            gab2, vxcmat, do_gga, do_metagga, rho_grad)
!*****************************************************************************
! Calculations of magnetic properties within srDFT by implementation of
! London Atomic Orbitals(LAOs).

! r:                 Position of basis function (R).
! rho_grad(i,j):     2*gao(:)*gao1(:,i)  (i = x, y, z | j = charge, spin)
! gab1(:,i):         gao(:)*R(i)  (i = x, y, z)
! gab2(:,i,j):       gao1(:,i)*r(j)  (i,j = x, y, z)

!*****************************************************************************

         implicit none

#include "priunit.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
!#include "energy.h"
#include "symmet.h"
#include "inforb.h"
#include "nuclei.h"
#include "dftcom.h"
#include "orgcom.h"

         integer :: i,j,k,q, p, k1, k2, jsym, ksym, isym, jstr, jend,&
                    istr, iend, iprint
         real*8 :: rox, roy, roz, coorx, coory, coorz, r1, r2, lda_c_lnd, &
                   lda_s_lnd, cc_comp1_1, cc_comp1_2, cc_comp2_1, &
                   cc_comp2_2, cc_comp3_1, cc_comp3_2, ss_comp1_1, &
                   ss_comp1_2, ss_comp2_1, ss_comp2_2, ss_comp3_1, &
                   ss_comp3_2, cc_cross_dot, ss_cross_dot, cc_grad_dot, &
                   ss_grad_dot, cc_cross, cc_dot, ss_cross, ss_dot, &
                   tau_c_cross1, tau_c_cross2, tau_c_dot, tau_s_cross1, & 
                   tau_s_cross2, tau_s_dot, tau
         real*8, intent(in) :: gao(nbast), gao1(nbast, 3), gab1(nbast, 3), &
                               gab2(nbast, 3, 3), d1E(9), rho_grad(3,2)
         logical, intent(in) :: do_gga, do_metagga
         real*8, intent(inout) :: vxcmat(nbast, nbast, *)

         rox = coorx - origin(1) !r-O(x)
         roy = coory - origin(2) !r-O(y)
         roz = coorz - origin(3) !r-O(z)
         do i = 1, 3
            if (i .eq. 1) then
               r1 = roz
               r2 = roy
               k1 = 2
               k2 = 3
            else if (i .eq. 2) then
               r1 = rox
               r2 = roz
               k1 = 3
               k2 = 1
            else
               r1 = roy
               r2 = rox
               k1 = 1
               k2 = 2
            end if
            lda_c_lnd = 0.0d0
            lda_s_lnd = 0.0d0
            !Sorts basis functions by symmetry.
!           do jsym = 1, nsym
!              isym = muld2h(jsym, ksym)
!              jstr = ibas(jsym) + 1
!              jend = ibas(jsym) + nbas(jsym)
!              istr = ibas(isym) + 1
!              iend = ibas(isym) + nbas(isym)
!              do q = jstr, jend
               do q = 1, nbast
!                 do p = istr, iend
                  do p = 1, nbast
                     lda_c_lnd = (gab1(q, k1)*r1 - gab1(q, k2)*r2)*gao(p)
                     if (srdft_spindns) then
                        lda_s_lnd = (gab1(q, k1)*r1 - gab1(q, k2)*r2)*gao(p)
                     end if
                     vxcmat(p, q, i+3) = vxcmat(p, q, i+3) + d1E(1)*lda_c_lnd &
                                                           + d1E(2)*lda_s_lnd
                  end do
               end do
!           end do
            if (do_gga .or. do_metagga) then
               cc_cross_dot = 0.0d0
               ss_cross_dot = 0.0d0
               cc_grad_dot = 0.0d0
               ss_grad_dot = 0.0d0
               cc_cross = 0.0d0
               ss_cross = 0.0d0
               cc_dot = 0.0d0
               ss_dot = 0.0d0
               !Construction of correct components for cross-prod.
               cc_comp1_1 = r1*rho_grad(1, 1)
               cc_comp1_2 = r2*rho_grad(1, 1)
               cc_comp2_1 = r1*rho_grad(2, 1)
               cc_comp2_2 = r2*rho_grad(2, 1)
               cc_comp3_1 = r1*rho_grad(3, 1)
               cc_comp3_2 = r2*rho_grad(3, 1)
               ss_comp1_1 = r1*rho_grad(1, 2)
               ss_comp1_2 = r2*rho_grad(1, 2)
               ss_comp2_1 = r1*rho_grad(2, 2)
               ss_comp2_2 = r1*rho_grad(2, 2)
               ss_comp3_1 = r2*rho_grad(3, 2)
               ss_comp3_2 = r2*rho_grad(3, 2)
               !Sorts basis functions by symmetry.
!              do jsym = 1, nsym
!                 isym = muld2h(jsym, ksym)
!                 jstr = ibas(jsym) + 1
!                 jend = ibas(jsym) + nbas(jsym)
!                 istr = ibas(isym) + 1
!                 iend = ibas(isym) + nbas(isym)
!                 do q = jstr, jend
                     do q = 1, nbast
                        !Matrix vector multiplication of the "(B x r)" matrix with nabla_rho.
                        cc_cross_dot = rho_grad(k2, 1)*gab1(q, k1) &
                                     - rho_grad(k1, 1)*gab1(q, k2) &
                                     + cc_comp1_1*gab2(q, 1, k1) &
                                     - cc_comp1_2*gab2(q, 1, k2) &
                                     + cc_comp2_1*gab2(q, 2, k1) & 
                                     - cc_comp2_2*gab2(q, 2, k2) &
                                     + cc_comp3_1*gab2(q, 3, k1) &
                                     - cc_comp3_2*gab2(q, 3, k2)
                        ss_cross_dot = rho_grad(k2, 2)*gab1(q, k1) & 
                                     - rho_grad(k1, 2)*gab1(q, k2) &
                                     + ss_comp1_1*gab2(q, 1, k1) &
                                     - ss_comp1_2*gab2(q, 1, k2) &
                                     + ss_comp2_1*gab2(q, 2, k1) &
                                     - ss_comp2_2*gab2(q, 2, k2) &
                                     + ss_comp3_1*gab2(q, 3, k1) &
                                     - ss_comp3_2*gab2(q, 3, k2)
                        !Dot product in the (Omega . nabla_rho) term.
                        cc_grad_dot = gao1(q,1)*rho_grad(1,1) &
                                    + gao1(q,2)*rho_grad(2,1) &
                                    + gao1(q,3)*rho_grad(3,1)
                        ss_grad_dot = gao1(q,1)*rho_grad(1,2) &
                                    + gao1(q,2)*rho_grad(2,2) &
                                    + gao1(q,3)*rho_grad(3,2)
!                    do p = istr, iend
                        do p = 1, nbast
                           cc_cross = cc_cross_dot*gao(p)
                           cc_dot = r1*cc_grad_dot*gab1(p,k1) &
                                  - r2*cc_grad_dot*gab1(p,k2)
                           if (srdft_spindns) then
                              ss_cross = ss_cross_dot*gao(p)
                              ss_dot = r1*ss_grad_dot*gab1(p,k1) &
                                     - r2*ss_grad_dot*gab1(p,k2)
                           end if
                           vxcmat(p, q, i+3) = vxcmat(p, q, i+3) &
                                             + 2.0d0*d1E(3)*(cc_cross - cc_dot) &   
                                             + 2.0d0*d1E(4)*(ss_cross - ss_dot) &
                                             + d1E(5)*(cc_dot + ss_dot &
                                             + cc_cross)
                        end do
                     end do
!                 end do
!              end do
            end if
            if (do_metagga) then
                  tau = 0.0d0
                  tau_c_dot = 0.0d0
                  tau_s_dot = 0.0d0
                  tau_c_cross1 = 0.0d0
                  tau_s_cross1 = 0.0d0
                  tau_c_cross2 = 0.0d0
                  tau_s_cross2 = 0.0d0
                  do q = 1, nbast
                     do p = 1, nbast
                        tau = gao1(q,1)*gao1(p,1) &
                            + gao1(q,2)*gao1(p,2) &
                            + gao1(q,3)*gao1(p,3)
                        tau_c_cross1 = gab1(q, k1)*gao1(p, k1) & 
                                     - gab1(q, k2)*gao1(p, k2)
                        tau_c_cross2 = gab1(p, k1)*gao1(q, k1) & 
                                     - gab1(p, k2)*gao1(q, k2)
                        tau_c_dot = r1*gab2(q, 1, k1)*gao1(p, 1) &
                                  - r2*gab2(q, 1, k2)*gao1(p, 1) &
                                  + r1*gab2(q, 2, k1)*gao1(p, 2) &
                                  - r2*gab2(q, 2, k2)*gao1(p, 2) &
                                  + r1*gab2(q, 3, k1)*gao1(p, 3) &
                                  - r2*gab2(q, 3, k2)*gao1(p, 3)

                        if (srdft_spindns) then
                           tau_s_cross1 = gab1(q, k1)*gao1(p, k1) & 
                                        - gab1(q, k2)*gao1(p, k2)
                           tau_s_cross2 = gab1(p, k1)*gao1(q, k1) & 
                                        - gab1(p, k2)*gao1(q, k2)
                           tau_s_dot = r1*gab2(q, 1, k1)*gao1(p, 1) &
                                     - r2*gab2(q, 1, k2)*gao1(p, 1) &
                                     + r1*gab2(q, 2, k1)*gao1(p, 2) &
                                     - r2*gab2(q, 2, k2)*gao1(p, 2) &
                                     + r1*gab2(q, 3, k1)*gao1(p, 3) &
                                     - r2*gab2(q, 3, k2)*gao1(p, 3)
                        end if
                        vxcmat(p, q, i+3) = vxcmat(p, q, i+3) &
                                          + d1E(6)*(tau + tau_c_dot &
                                          + tau_c_cross1 - tau_c_cross2) &  
                                          + d1E(7)*(tau + tau_s_dot &
                                          + tau_s_cross1 - tau_s_cross2) 
                     end do
                  end do
!              end do
            end if
         end do
         return
      end subroutine SRDFT_LOND


      subroutine SRDFT_SUSCEP(d1E, coorx, coory, coorz, gao, gao1, gab1, &
                              gab2, vxcmat, do_gga, do_metagga, rho_grad)

         implicit none

#include "priunit.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "mxcent.h"
!#include "energy.h"
#include "symmet.h"
#include "inforb.h"
#include "nuclei.h"
#include "dftcom.h"
#include "orgcom.h"

         integer :: i,j,k,q, p, k1, k2, jsym, ksym, isym, jstr, jend,&
                    istr, iend, iprint
         real*8 :: rox, roy, roz, coorx, coory, coorz, r1, r2, lda_c_lnd, &
                   lda_s_lnd, cc_comp1_1, cc_comp1_2, cc_comp2_1, &
                   cc_comp2_2, cc_comp3_1, cc_comp3_2, ss_comp1_1, &
                   ss_comp1_2, ss_comp2_1, ss_comp2_2, ss_comp3_1, &
                   ss_comp3_2, cc_cross_dot, ss_cross_dot, cc_grad_dot, &
                   ss_grad_dot, cc_cross, cc_dot, ss_cross, ss_dot, &
                   tau_c_cross1, tau_c_cross2, tau_c_dot, tau_s_cross1, &
                   tau_s_cross2, tau_s_dot, rho1_cc, rho1_ss, rho2_cc, &
                   rho2_ss
         real*8, intent(in) :: gao(nbast), gao1(nbast, 3), gab1(nbast, 3), &
                               gab2(nbast, 3, 3), d1E(9), rho_grad(3,2)
         logical, intent(in) :: do_gga, do_metagga
         real*8, intent(inout) :: vxcmat(nbast, nbast, *)

         rox = coorx - origin(1) !r-O(x)
         roy = coory - origin(2) !r-O(y)
         roz = coorz - origin(3) !r-O(z)
         do i = 1, 3
            if (i .eq. 1) then
               r1 = roz
               r2 = roy
               k1 = 2
               k2 = 3
               rho1_cc = rho_grad(2,1)
               rho2_cc = rho_grad(3,1)
               rho1_ss = rho_grad(2,2)
               rho2_ss = rho_grad(3,2)
            else if (i .eq. 2) then
               r1 = rox
               r2 = roz
               k1 = 3
               k2 = 1
               rho1_cc = rho_grad(1,1)
               rho2_cc = rho_grad(3,1)
               rho1_ss = rho_grad(1,2)
               rho2_ss = rho_grad(3,2)
            else
               r1 = roy
               r2 = rox
               k1 = 1
               k2 = 2
               rho1_cc = rho_grad(1,1)
               rho2_cc = rho_grad(2,1)
               rho1_ss = rho_grad(1,2)
               rho2_ss = rho_grad(2,2)
            end if
            lda_c_lnd = 0.0d0
            lda_s_lnd = 0.0d0
            !Sorts basis functions by symmetry.
!           do jsym = 1, nsym
!              isym = muld2h(jsym, ksym)
!              jstr = ibas(jsym) + 1
!              jend = ibas(jsym) + nbas(jsym)
!              istr = ibas(isym) + 1
!              iend = ibas(isym) + nbas(isym)
!              do q = jstr, jend
               do q = 1, nbast
!                 do p = istr, iend
                  do p = 1, nbast
                     lda_c_lnd = (gab1(q, k1)*r1 - gab1(q, k2)*r2)*gao(p)
                     if (srdft_spindns) then
                        lda_s_lnd = (gab1(q, k1)*r1 - gab1(q, k2)*r2)*gao(p)
                     end if
                     vxcmat(p, q, i+3) = vxcmat(p, q, i+3)
                  end do
               end do
         end do   
      end subroutine SRDFT_SUSCEP
