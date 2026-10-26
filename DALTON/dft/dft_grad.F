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
      SUBROUTINE DFTMOLGRAD(WORK,LWORK,IPRINT)
C
C     T. Helgaker and P. Salek, October 2003
C
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "inforb.h"
#include "priunit.h"
#include "dftmolgrad.h"
#include "dftcom.h"
      DIMENSION WORK(LWORK)
#include "energy.h"
      EXTERNAL DFTMOLGRD
      EXTERNAL DFTMOLGRDAB
      EXTERNAL DFTMOLGRDMG,DFTMOLGRDMGAB
      LOGICAL DFT_NEED_META, DFT_ISGGA, FUN_IS_LIBXC, DOINVAR
      EXTERNAL FUN_IS_LIBXC
      EXTERNAL DFT_ISGGA
C
C     All libxc families need the complete basis, moving-grid and Becke
C     weight derivatives. Cartesian invariant coefficients also avoid
C     division by vanishing spin gradients in the legacy callback.
      DOINVAR=DFT_NEED_META().OR.FUN_IS_LIBXC()
C
      IF (.NOT.DFT_NEED_META()) CALL DFT_REQUIRE_LEGACY()
      DOGGA = DFT_ISGGA()
C
      CALL DZERO(GRADFT,MXCOOR)
C
      IF (NASHT .GT. 0) THEN
         NDMAT = 2
      ELSE
         NDMAT = 1
      END IF
      KDMAT = 1
      KLAST = KDMAT + NDMAT*NBAST*NBAST
      LWRK  = LWORK - KLAST +1
      IF(KLAST.GT.LWORK) CALL QUIT('NOMEM IN DFTGRAD')
      IF (NASHT .GT. 0) THEN
         CALL DFTDNSAB(WORK(KDMAT),WORK(KDMAT+NBAST*NBAST),
     &                 WORK(KLAST),LWRK,0)
      ELSE
         CALL DFTDNS(WORK(KDMAT),WORK(KLAST),LWRK,0)
      END IF
C     A restart/native saved grid may lack owner metadata. Rebuild for
C     nuclear gradients and broadcast the same decision to every rank.
      IF (DOINVAR) THEN
         CALL DFTGRID_REQUIRE_GRADIENT()
         DFTGRID_DONE=.FALSE.
      END IF
      CALL KICK_SLAVES_GRAD(NBAST,NDMAT,WORK(KDMAT),IPRINT)
      IF (DOINVAR) THEN
         IF (NDMAT.EQ.2) THEN
            CALL DFTINTMGGRAD(WORK(KDMAT),NDMAT,WORK(KLAST),LWRK,
     &                       DFTMOLGRDMGAB,ELE)
         ELSE
            CALL DFTINTMGGRAD(WORK(KDMAT),NDMAT,WORK(KLAST),LWRK,
     &                       DFTMOLGRDMG,ELE)
         END IF
      ELSE IF (NASHT .GT. 0) THEN
         CALL DFTINT(WORK(KDMAT),NDMAT,1,.FALSE.,WORK(KLAST),LWRK,
     &               DFTMOLGRDAB,WORK(KDMAT),ELE)
      ELSE
         CALL DFTINT(WORK(KDMAT),NDMAT,1,.FALSE.,WORK(KLAST),LWRK,
     &               DFTMOLGRD,WORK(KDMAT),ELE)
      END IF
      CALL GRADSLAVE_COLLECT(GRADFT,WORK(KLAST),LWRK)
CAMT  Add Grimme empirical dispersion correction
      IF (DODFTD) THEN
         NDERIV=1
         CALL DFT_D_DAL_IFC(EDISP,NDERIV,WORK(KLAST),LWRK)
      ENDIF

      RETURN
      END
C
      SUBROUTINE DFTMOLGRD(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,RHOA,GRADA,
     &                     DST,VFA,XCPOT,COORD,WGHT,DMAT)
C
C     T. Helgaker oct 2003
C
#include "implicit.h"
#include "mxcent.h"
#include "nuclei.h"
#include "maxorb.h"
#include "maxaqn.h"
      PARAMETER (D0 = 0.0D0, D2 = 2.0D0)
#include "dftmolgrad.h"
#include "inforb.h"

#include "priunit.h"
C
      DIMENSION BGRAD(NBLEN), BVX(2,NBLEN)
      DIMENSION GAO(NBLEN,NBAST,*), COORD(3,NBLEN),WGHT(NBLEN),
     &          RHOA(NBLEN), GRADA(3,NBLEN),
     &          NBLCNT(8),NBLOCKS(2,LDAIB,8),
     &          DMAT(NBAST,NBAST), DST(NATOMS), VFA(NBLEN),
     &          XCPOT(NBLEN)
C
#include "dftinf.h"
#include "energy.h"
#include "symmet.h"
#include "shells.h"
c
      LOGICAL ACTIVE(0:NBAST)
      DIMENSION VXC(NBLEN), VXB(NBLEN), VX(5)
      DIMENSION TMP(NBLEN), KVALS(3,3)
      DATA ((KVALS(I,J), I = 1,3), J = 1,3) /1, 2, 3, 2, 4, 5, 3, 5, 6/
C

C
      DO I = 0, NBAST
         ACTIVE(I) = .FALSE.
      END DO
      DO ISYM = 1, NSYM
         DO IBLA = 1, NBLCNT(ISYM)
         DO I = NBLOCKS(1,IBLA,ISYM), NBLOCKS(2,IBLA,ISYM)
            ACTIVE(I) = .TRUE.
         END DO
         END DO
      END DO
C
C     Exchange-correlation contribution to molecular gradient
C
      DO I = 1, NBLEN
         BGRAD(I) = 0D0
         IF (DOGGA) BGRAD(I) = SQRT(GRADA(1,I)**2
     &                     + GRADA(2,I)**2 + GRADA(3,I)**2)
      END DO
      CALL DFTPTF0_BLOCK(NBLEN,RHOA,BGRAD,WGHT,BVX)
      IF (DOGGA) THEN
         DO I = 1, NBLEN
            GRDNRM = SQRT(GRADA(1,I)**2 + GRADA(2,I)**2 + GRADA(3,I)**2)
            CALL DCOPY(2,BVX(1,I),1,VX,1)
            VXC(I) = D2*VX(1)
            VXB(I) = D2*VX(2)/GRDNRM
         END DO
      ELSE
         DO I = 1, NBLEN
            CALL DCOPY(2,BVX(1,I),1,VX,1)
            VXC(I) = D2*VX(1)
         END DO
      END IF
C
      DO IX = 1, 3
         DO ISYM = 1, NSYM
            IORBA = 0
            DO ISHELA = 1, KMAX
               ISCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + IX,0,1)
               DO ICOMPA = 1, KHKT(ISHELA)
                  IORBA = IORBA + 1
                  IA = IPTSYM(IORBA,ISYM-1)
                  KA = IPTSYM(IORBA,IEOR(ISYM-1,ISYMAX(IX,1)))
                  IF (ACTIVE(IA) .AND. KA.GT.0) THEN
                     IF (.NOT.DOGGA) THEN
                        DO I = 1, NBLEN
                           TMP(I) = D0
                        END DO
                        DO IBLB = 1, NBLCNT(ISYM)
                        DO IB=NBLOCKS(1,IBLB,ISYM),NBLOCKS(2,IBLB,ISYM)
                           DO I = 1, NBLEN
                              TMP(I) = TMP(I) + GAO(I,IB,1)*DMAT(IB,IA)
                           END DO
                        END DO
                        END DO
                        FRC = D0
                        DO I = 1, NBLEN
                           FRC = FRC + VXC(I)*TMP(I)*GAO(I,KA,IX+1)
                        END DO
                     ELSE
                        FRC = D0
                        K1 = KVALS(1,IX) + 4
                        K2 = KVALS(2,IX) + 4
                        K3 = KVALS(3,IX) + 4
                        DO I = 1, NBLEN
                           GA  = GAO(I,KA,IX+1)
                           GAX = GRADA(1,I)*GA
                           GAY = GRADA(2,I)*GA
                           GAZ = GRADA(3,I)*GA
                           GA2 = GRADA(1,I)*GAO(I,KA,K1)
     &                         + GRADA(2,I)*GAO(I,KA,K2)
     &                         + GRADA(3,I)*GAO(I,KA,K3)
                           GD = D0
                           GF = D0
                           DO IBLB = 1, NBLCNT(ISYM)
                              ISTRB = NBLOCKS(1,IBLB,ISYM)
                              IENDB = NBLOCKS(2,IBLB,ISYM)
                              DO IB = ISTRB, IENDB
                                 GD = GD + DMAT(IB,IA)*GAO(I,IB,1)
                                 GF = GF + DMAT(IB,IA)*(GAO(I,IB,1)*GA2
     &                                                + GAO(I,IB,2)*GAX
     &                                                + GAO(I,IB,3)*GAY
     &                                                + GAO(I,IB,4)*GAZ)
                              END DO
                           END DO
                           FRC = FRC + VXC(I)*GD*GA + VXB(I)*GF
                        END DO
                     END IF
                     GRADFT(ISCOOR) = GRADFT(ISCOOR) - FRC
                   END IF
               END DO
            END DO
         END DO
      END DO
      RETURN
      END
C
      SUBROUTINE DFTMOLGRDAB(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,RHOA,RHOB,
     &                       GRADA,GRADB,COORD,WGHT,DMAT)
C
C     Open-shell adaptation of DFTMOLGRD
C
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
      PARAMETER (D0 = 0.0D0, D2 = 2.0D0)
#include "dftmolgrad.h"
#include "inforb.h"
C
      DIMENSION GAO(NBLEN,NBAST,*), COORD(3,NBLEN),WGHT(NBLEN),
     &          RHOA(NBLEN), GRADA(3,NBLEN),
     &          RHOB(NBLEN), GRADB(3,NBLEN),
     &          NBLCNT(8),NBLOCKS(2,LDAIB,8),
     &          DMAT(NBAST,NBAST,2)
C
#include "dftinf.h"
#include "energy.h"
#include "symmet.h"
#include "shells.h"
c
      LOGICAL ACTIVE(0:NBAST)
      DIMENSION BDENS(5,NBLEN), BVX(5,NBLEN)
      DIMENSION VXA(NBLEN), VXB(NBLEN), VXGA(NBLEN), VXGB(NBLEN),
     &          VXZ(NBLEN),VX(5)
      DIMENSION TMPA(NBLEN), TMPB(NBLEN), KVALS(3,3)
      DATA ((KVALS(I,J), I = 1,3), J = 1,3) /1, 2, 3, 2, 4, 5, 3, 5, 6/
C

C
       DO I = 0, NBAST
         ACTIVE(I) = .FALSE.
       END DO
       DO ISYM = 1, NSYM
         DO IBLA = 1, NBLCNT(ISYM)
         DO I = NBLOCKS(1,IBLA,ISYM), NBLOCKS(2,IBLA,ISYM)
            ACTIVE(I) = .TRUE.
         END DO
         END DO
      END DO
C
C     Exchange-correlation contribution to molecular gradient
C
      CALL DZERO(BDENS,5*NBLEN)
      DO I = 1, NBLEN
         BDENS(1,I) = RHOA(I)
         BDENS(2,I) = RHOB(I)
         IF (DOGGA) THEN
            BDENS(3,I) = SQRT(GRADA(1,I)**2
     &                     +GRADA(2,I)**2+GRADA(3,I)**2)
            BDENS(4,I) = SQRT(GRADB(1,I)**2
     &                     +GRADB(2,I)**2+GRADB(3,I)**2)
            BDENS(5,I) = GRADA(1,I)*GRADB(1,I)
     &                 +GRADA(2,I)*GRADB(2,I)+GRADA(3,I)*GRADB(3,I)
         END IF
      END DO
      CALL VXCFAB_BLOCK(NBLEN,BDENS,WGHT,BVX)
      IF (DOGGA) THEN
         DO I = 1, NBLEN
            GRDA  = SQRT(GRADA(1,I)**2+GRADA(2,I)**2+GRADA(3,I)**2)
            GRDB  = SQRT(GRADB(1,I)**2+GRADB(2,I)**2+GRADB(3,I)**2)
            GRDAB   = GRADA(1,I)*GRADB(1,I)+GRADA(2,I)*GRADB(2,I)
     &              + GRADA(3,I)*GRADB(3,I)
            CALL DCOPY(5,BVX(1,I),1,VX,1)
            VXA(I)  = D2*VX(1)
            VXB(I)  = D2*VX(2)
            VXGA(I) = D2*VX(3)/GRDA
            VXGB(I) = D2*VX(4)/GRDB
            VXZ(I)  = D2*VX(5)
         END DO
      ELSE
         DO I = 1, NBLEN
            CALL DCOPY(5,BVX(1,I),1,VX,1)
             VXA(I) = D2*VX(1)
             VXB(I) = D2*VX(2)
         END DO
      END IF
C
      DO IX = 1, 3
         DO ISYM = 1, NSYM
            IORBA = 0
            DO ISHELA = 1, KMAX
               ISCOOR = IPTCNT(3*(NCENT(ISHELA) - 1) + IX,0,1)
               DO ICOMPA = 1, KHKT(ISHELA)
                  IORBA = IORBA + 1
                  IA = IPTSYM(IORBA,ISYM-1)
                  KA = IPTSYM(IORBA,IEOR(ISYM-1,ISYMAX(IX,1)))
                  IF (ACTIVE(IA) .AND. KA.GT.0) THEN
                     IF (.NOT.DOGGA) THEN
                        DO I = 1, NBLEN
                           TMPA(I) = D0
                           TMPB(I) = D0
                        END DO
                        DO IBLB = 1, NBLCNT(ISYM)
                        DO IB=NBLOCKS(1,IBLB,ISYM),NBLOCKS(2,IBLB,ISYM)
                           DO I = 1, NBLEN
                              TMPA(I)=TMPA(I)+GAO(I,IB,1)*DMAT(IB,IA,1)
                              TMPB(I)=TMPB(I)+GAO(I,IB,1)*DMAT(IB,IA,2)
                           END DO
                        END DO
                        END DO
                        FRC = D0
                        DO I = 1, NBLEN
                           FRC = FRC + VXA(I)*TMPA(I)*GAO(I,KA,IX+1)
     &                         + VXB(I)*TMPB(I)*GAO(I,KA,IX+1)
                        END DO
                     ELSE
                        FRC = D0
                        K1 = KVALS(1,IX) + 4
                        K2 = KVALS(2,IX) + 4
                        K3 = KVALS(3,IX) + 4
                        DO I = 1, NBLEN
                           GA  = GAO(I,KA,IX+1)
                           GAX = GRADA(1,I)*GA
                           GAY = GRADA(2,I)*GA
                           GAZ = GRADA(3,I)*GA
                           GA2 = GRADA(1,I)*GAO(I,KA,K1)
     &                         + GRADA(2,I)*GAO(I,KA,K2)
     &                         + GRADA(3,I)*GAO(I,KA,K3)
                           GBX = GRADB(1,I)*GA
                           GBY = GRADB(2,I)*GA
                           GBZ = GRADB(3,I)*GA
                           GB2 = GRADB(1,I)*GAO(I,KA,K1)
     &                         + GRADB(2,I)*GAO(I,KA,K2)
     &                         + GRADB(3,I)*GAO(I,KA,K3)
                           GDA = D0
                           GDB = D0
                           GFA = D0
                           GFB = D0
                           GGA = D0
                           GGB = D0
                           DO IBLB = 1, NBLCNT(ISYM)
                              ISTRB = NBLOCKS(1,IBLB,ISYM)
                              IENDB = NBLOCKS(2,IBLB,ISYM)
                              DO IB = ISTRB, IENDB
                                 GDA = GDA + DMAT(IB,IA,1)*GAO(I,IB,1)
                                 GDB = GDB + DMAT(IB,IA,2)*GAO(I,IB,1)
                                 GFA = GFA + DMAT(IB,IA,1)*(GAO(I,IB,1)
     &                               * GA2 + GAO(I,IB,2)*GAX
     &                               + GAO(I,IB,3)*GAY
     &                               + GAO(I,IB,4)*GAZ)
                                 GFB = GFB + DMAT(IB,IA,2)*(GAO(I,IB,1)
     &                               * GB2 + GAO(I,IB,2)*GBX
     &                               + GAO(I,IB,3)*GBY
     &                               + GAO(I,IB,4)*GBZ)
                                 GGA = GGA + DMAT(IB,IA,1)*(GAO(I,IB,1)
     &                               * GB2 + GAO(I,IB,2)*GBX
     &                               + GAO(I,IB,3)*GBY
     &                               + GAO(I,IB,4)*GBZ)
                                 GGB = GGB + DMAT(IB,IA,2)*(GAO(I,IB,1)
     &                               * GA2 + GAO(I,IB,2)*GAX
     &                               + GAO(I,IB,3)*GAY
     &                               + GAO(I,IB,4)*GAZ)
                              END DO
                           END DO
                           FRC = FRC + GA*(VXA(I)*GDA + VXB(I)*GDB)
     &                         + VXGA(I)*GFA + VXGB(I)*GFB
     &                         + VXZ(I)*(GGA+GGB)
                        END DO
                     END IF
                     GRADFT(ISCOOR) = GRADFT(ISCOOR) - FRC
                   END IF
               END DO
            END DO
         END DO
      END DO
      RETURN
      END
C
      SUBROUTINE KICK_SLAVES_GRAD(NBAST,NDMAT,DMAT,IPRINT)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
#include "maxorb.h"
#include "priunit.h"
#include "infpar.h"
C defined parallel calculation types
#include "iprtyp.h"
C
      DIMENSION DMAT(NBAST,NBAST,NDMAT)
      IF (MYNUM .EQ. MASTER) THEN
         IPRTYP = DFT_GRAD_WORK
         CALL MPI_BCAST(IPRTYP,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(IPRINT,1,my_MPI_INTEGER,MASTER,
     &                  MPI_COMM_WORLD,IERR)
         CALL DFTINTBCAST
         CALL MPI_BCAST(NDMAT,1,my_MPI_INTEGER,0,MPI_COMM_WORLD,IERR)
         CALL MPI_BCAST(DMAT,NDMAT*NBAST*NBAST,MPI_DOUBLE_PRECISION,0,
     &                  MPI_COMM_WORLD,IERR)
      END IF
      RETURN
#endif
      END
#if defined (VAR_MPI)
      SUBROUTINE DFT_GRAD_SLAVE(WORK,LWORK,IPRINT)
      use dalton_mpi_interface
#include "implicit.h"
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "infpar.h"
#include "inforb.h"
#include "dftmolgrad.h"
#include "energy.h"
      DIMENSION WORK(LWORK)
      EXTERNAL DFTMOLGRD
      EXTERNAL DFTMOLGRDAB
      EXTERNAL DFTMOLGRDMG,DFTMOLGRDMGAB
      LOGICAL DFT_ISGGA, DFT_NEED_META, FUN_IS_LIBXC, DOINVAR
      EXTERNAL DFT_ISGGA
C
      KDMAT  = 1
      KFREE  = KDMAT + 2*N2BASX
      IF (KFREE .GT. LWORK)CALL STOPIT('DFT_GRAD_SLAVE',' ',KFREE,LWORK)
      LFREE = LWORK - KFREE + 1
      CALL DFTINTBCAST
      CALL MPI_BCAST(NDMAT,1,my_MPI_INTEGER,0,MPI_COMM_WORLD,IERR)
      CALL MPI_BCAST(WORK(KDMAT),NDMAT*NBAST*NBAST,MPI_DOUBLE_PRECISION,
     &               0,MPI_COMM_WORLD,IERR)
C     Match the master's complete libxc nuclear-gradient dispatch.
      DOINVAR=DFT_NEED_META().OR.FUN_IS_LIBXC()
      IF (DOINVAR) CALL DFTGRID_REQUIRE_GRADIENT()
      IF (.NOT.DFT_NEED_META()) CALL DFT_REQUIRE_LEGACY()
      DOGGA = DFT_ISGGA()
      CALL DZERO(GRADFT,MXCOOR)
      IF (DOINVAR) THEN
         IF (NDMAT.EQ.2) THEN
            CALL DFTINTMGGRAD(WORK(KDMAT),NDMAT,WORK(KFREE),LFREE,
     &                       DFTMOLGRDMGAB,ELE)
         ELSE
            CALL DFTINTMGGRAD(WORK(KDMAT),NDMAT,WORK(KFREE),LFREE,
     &                       DFTMOLGRDMG,ELE)
         END IF
      ELSE IF (NDMAT .EQ. 2 ) THEN
         CALL DFTINT(WORK(KDMAT),NDMAT,1,.FALSE.,WORK(KFREE),LFREE,
     &               DFTMOLGRDAB,WORK(KDMAT),ELE)
      ELSE
        CALL DFTINT(WORK(KDMAT),NDMAT,1,.FALSE.,WORK(KFREE),LFREE,
     &               DFTMOLGRD,WORK(KDMAT),ELE)
      END IF
      CALL GRADSLAVE_COLLECT(GRADFT,WORK(KFREE),LFREE)
      RETURN
      END
#endif
      SUBROUTINE GRADSLAVE_COLLECT(GRADMOL,WORK,LWORK)
      use dalton_mpi_interface
#if defined (VAR_MPI)
#include "implicit.h"
#include "mxcent.h"
      DIMENSION GRADMOL(MXCOOR), WORK(LWORK)
      CALL DCOPY(MXCOOR,GRADMOL,1,WORK(1),1)
      CALL MPI_Reduce(WORK,GRADMOL,MXCOOR,MPI_DOUBLE_PRECISION,
     &                MPI_SUM,0,MPI_COMM_WORLD,IERR)
      RETURN
#endif
      END



C     Spin-resolved complete libxc basis derivative for all families.
C     The separate grid term contracts the spatial energy derivative and
C     analytic partition derivative with each quadrature point's owner.
      SUBROUTINE DFTMOLGRDMGAB(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,
     &                RHOA,RHOB,GRADA,GRADB,TAUA,TAUB,LAPLA,LAPLB,
     &                COORD,WGHT,DMAT)
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "inforb.h"
#include "symmet.h"
#include "shells.h"
#include "dftmolgrad.h"
#include "dftcom.h"
#include "energy.h"
      REAL*8 LAPLA,LAPLB
      DIMENSION GAO(NBLEN,NBAST,*),RHOA(NBLEN),RHOB(NBLEN),
     & GRADA(3,NBLEN),GRADB(3,NBLEN),TAUA(NBLEN),TAUB(NBLEN),
     & LAPLA(NBLEN),LAPLB(NBLEN),COORD(3,NBLEN),WGHT(NBLEN),
     & DMAT(NBAST,NBAST,2),NBLCNT(8),NBLOCKS(2,LDAIB,8)
      DIMENSION V(6,NBLEN,2)
      COMMON /DFTMGGRID/ EG(MXBLLEN),SG(3,MXBLLEN),WG(MXBLLEN)
#ifdef ENABLE_LIBXC
      CALL DFTLIBXCMGGAGRADAB(NBLEN,RHOA,RHOB,GRADA,GRADB,
     &                       TAUA,TAUB,LAPLA,LAPLB,WGHT,V,EG)
#else
      CALL QUIT('Meta-GGA gradients require LIBXC')
#endif
      CALL DZERO(SG,3*MXBLLEN)
      CALL DCOPY(NBLEN,WGHT,1,WG,1)
      DO ISPIN=1,2
         CALL DFTMGCONTRACT(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,
     &                      DMAT(1,1,ISPIN),V(1,1,ISPIN))
      END DO
      END

C     Common complete basis/spatial contraction for one density matrix.
      SUBROUTINE DFTMGCONTRACT(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,
     &                         DMAT,V)
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "inforb.h"
#include "symmet.h"
#include "shells.h"
#include "dftmolgrad.h"
#include "dftcom.h"
#include "energy.h"
      DIMENSION GAO(NBLEN,NBAST,*),DMAT(NBAST,NBAST),
     &          NBLCNT(8),NBLOCKS(2,LDAIB,8),V(6,NBLEN),
     &          K2(3,3),K3(3),TMP(5,NBLEN)
      LOGICAL ACTIVE(0:NBAST),DFT_NEED_LAPLACIAN,DOLAPL
      COMMON /DFTMGGRID/ EG(MXBLLEN),SG(3,MXBLLEN),WG(MXBLLEN)
      DATA K2 /5,6,7,6,8,9,7,9,10/
      DOLAPL=DFT_NEED_LAPLACIAN()
      DO IA=0,NBAST
         ACTIVE(IA)=.FALSE.
      END DO
      DO ISYM=1,NSYM
         DO IBL=1,NBLCNT(ISYM)
            DO IA=NBLOCKS(1,IBL,ISYM),NBLOCKS(2,IBL,ISYM)
               ACTIVE(IA)=.TRUE.
            END DO
         END DO
      END DO
      DO IX=1,3
         IF (IX.EQ.1) THEN
            K3(1)=11
            K3(2)=14
            K3(3)=16
         ELSE IF (IX.EQ.2) THEN
            K3(1)=12
            K3(2)=17
            K3(3)=19
         ELSE
            K3(1)=13
            K3(2)=18
            K3(3)=20
         END IF
         DO ISYM=1,NSYM
            IORBA=0
            DO ISHELL=1,KMAX
               ISCOOR=IPTCNT(3*(NCENT(ISHELL)-1)+IX,0,1)
               DO ICOMP=1,KHKT(ISHELL)
                  IORBA=IORBA+1
                  IA=IPTSYM(IORBA,ISYM-1)
                  KA=IPTSYM(IORBA,IEOR(ISYM-1,ISYMAX(IX,1)))
                  IF (.NOT.ACTIVE(IA)) CYCLE
C                 P times AO values, three gradients and Laplacian.
                  CALL DZERO(TMP,5*NBLEN)
                  DO IBL=1,NBLCNT(ISYM)
                     DO IB=NBLOCKS(1,IBL,ISYM),
     &                     NBLOCKS(2,IBL,ISYM)
                        DO I=1,NBLEN
                           TMP(1,I)=TMP(1,I)
     &                            +DMAT(IB,IA)*GAO(I,IB,1)
                           DO J=1,3
                              TMP(J+1,I)=TMP(J+1,I)
     &                            +DMAT(IB,IA)*GAO(I,IB,J+1)
                           END DO
                           IF (DOLAPL) TMP(5,I)=TMP(5,I)
     &                         +DMAT(IB,IA)
     &                         *(GAO(I,IB,5)+GAO(I,IB,8)+GAO(I,IB,10))
                        END DO
                     END DO
                  END DO
                  DO I=1,NBLEN
C                    Spatial derivative: every AO moves with the point.
                     CALL DFTMGFORCEAB(I,IA,IX,NBLEN,GAO,TMP,V,
     &                                 K2,K3,DOLAPL,FSPACE)
                     SG(IX,I)=SG(IX,I)+FSPACE
                     IF (KA.LE.0.OR.ISCOOR.LE.0) CYCLE
                     CALL DFTMGFORCEAB(I,KA,IX,NBLEN,GAO,TMP,V,
     &                                 K2,K3,DOLAPL,FRC)
                     GRADFT(ISCOOR)=GRADFT(ISCOOR)-FRC
                  END DO
               END DO
            END DO
         END DO
      END DO
      END

C     V contains weighted rho, Cartesian gradient, tau/2 and Laplacian
C     derivatives for one spin. The full gradient chain rule includes the
C     cross-spin sigma term and remains defined at zero gradient/density.
      SUBROUTINE DFTMGFORCEAB(I,KA,IX,N,GAO,TMP,V,
     &                       K2,K3,DOLAPL,FRC)
#include "implicit.h"
#include "inforb.h"
      DIMENSION GAO(N,NBAST,*),TMP(5,N),V(6,N),K2(3,3),K3(3)
      LOGICAL DOLAPL
      GA=GAO(I,KA,IX+1)
      FRC=2D0*V(1,I)*TMP(1,I)*GA
      DO J=1,3
         H=GAO(I,KA,K2(J,IX))
         FRC=FRC+2D0*V(J+1,I)
     &           *(TMP(1,I)*H+TMP(J+1,I)*GA)
     &          +2D0*V(5,I)*TMP(J+1,I)*H
      END DO
      IF (DOLAPL) THEN
         DL=GAO(I,KA,K3(1))+GAO(I,KA,K3(2))+GAO(I,KA,K3(3))
         FRC=FRC+2D0*V(6,I)*(TMP(1,I)*DL+TMP(5,I)*GA)
         DO J=1,3
            FRC=FRC+4D0*V(6,I)*TMP(J+1,I)*GAO(I,KA,K2(J,IX))
         END DO
      END IF
      END

      SUBROUTINE DFTMOLGRDMG(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,
     &                RHO,GRAD,TAU,LAPL,COORD,WGHT,DMAT)
#include "implicit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "inforb.h"
#include "symmet.h"
#include "shells.h"
#include "dftmolgrad.h"
#include "dftcom.h"
#include "energy.h"
      REAL*8 LAPL
      DIMENSION GAO(NBLEN,NBAST,*),RHO(NBLEN),GRAD(3,NBLEN),
     & TAU(NBLEN),LAPL(NBLEN),COORD(3,NBLEN),WGHT(NBLEN),
     & DMAT(NBAST,NBAST),NBLCNT(8),NBLOCKS(2,LDAIB,8)
      DIMENSION V(4,NBLEN),VC(6,NBLEN)
      COMMON /DFTMGGRID/ EG(MXBLLEN),SG(3,MXBLLEN),WG(MXBLLEN)
#ifdef ENABLE_LIBXC
      CALL DFTLIBXCMGGAGRAD(NBLEN,RHO,GRAD,TAU,LAPL,WGHT,V,EG)
#else
      CALL QUIT('Meta-GGA gradients require LIBXC')
#endif
      CALL DZERO(SG,3*MXBLLEN)
      CALL DCOPY(NBLEN,WGHT,1,WG,1)
C     Map the restricted total-density convention to the same Cartesian
C     contraction used for each independent spin density above.
      DO I=1,NBLEN
         VC(1,I)=V(1,I)
         DO J=1,3
            VC(J+1,I)=0.5D0*V(2,I)*GRAD(J,I)
         END DO
         VC(5,I)=V(3,I)
         VC(6,I)=V(4,I)
      END DO
      CALL DFTMGCONTRACT(NBLEN,NBLCNT,NBLOCKS,LDAIB,GAO,DMAT,VC)
      END

      SUBROUTINE DFTMGGRIDTERM(ISTART,N)
#include "implicit.h"
#include "mxcent.h"
#include "dftcom.h"
#include "energy.h"
#include "dftmolgrad.h"
      COMMON /DFTMGGRID/ EG(MXBLLEN),SG(3,MXBLLEN),WG(MXBLLEN)
      CALL DFTGRID_GRADIENT(ISTART,N,EG,SG,WG,GRADFT)
      END

C     Match expanded atoms to the totally symmetric nuclear coordinates.
      SUBROUTINE DFTGRID_ATOM_MAP(ICENT,IATOM,MAP,SIGN)
#include "implicit.h"
#include "mxcent.h"
#include "nuclei.h"
#include "maxaqn.h"
#include "maxorb.h"
#include "symmet.h"
      INTEGER MAP(3)
      DIMENSION SIGN(3)
      NAT=0
      DO ISYMOP=0,MAXOPR
         IF (IAND(ISYMOP,ISTBNU(ICENT)).NE.0) CYCLE
         NAT=NAT+1
         IF (NAT.NE.IATOM) CYCLE
         DO IX=1,3
            MAP(IX)=IPTCNT(3*(ICENT-1)+IX,0,1)
            SIGN(IX)=PT(IAND(ISYMAX(IX,1),ISYMOP))
         END DO
         RETURN
      END DO
      CALL QUIT('Invalid expanded atom in DFT grid gradient')
      END
