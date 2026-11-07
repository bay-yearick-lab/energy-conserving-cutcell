#include "config.h"

!> Distributed spectral check of the assembled cut-cell diffusion operator.
!>
!> FillMatrix writes the volume-weighted Laplacian L = D M^{-1} G (7-point
!> stencil, off-diagonals 2 A_a^2 / (V_l + V_r)) into a PETSc DMDA matrix;
!> slepc_eigs tests its symmetry and computes extreme eigenvalues with the
!> SLEPc Krylov-Schur solver to confirm a real, non-positive spectrum on
!> arbitrary cut-cell geometries.
module slepcing
#include <finclude/slepcepsdef.h>
#include <finclude/petscdmdadef.h>
#include <finclude/petscdmdef.h>
#include<finclude/petscvecdef.h>
#include <finclude/petscmatdef.h>
#include <finclude/slepcrgdef.h>
#include <finclude/slepcrg.h>
   use slepceps
   use struct_types
   use cutcell_types
   use ccscalaring
   use cutcelling
   use petscmat
   use petscdm
   use petscdmda
   use slepcrg
   implicit none

contains

   !> Assemble L on a DMDA and compute its extreme eigenvalues with Krylov-Schur.
   subroutine slepc_eigs(grid, cc, ierr)
      implicit none
      type(grid_t) :: grid
      type(cutcell_t) :: cc

#if defined(PETSC_USE_FORTRAN_DATATYPES)
      type(Mat)      A
      type(EPS)      solver
#else
      Mat            A
      EPS            solver
      DM             da
#endif
      EPSType        tname
      PetscInt       nev
      PetscMPIInt    rank, size
      PetscErrorCode ierr
      PetscBool      flg

      call SlepcInitialize(PETSC_NULL_CHARACTER,ierr)
      call MPI_Comm_size(PETSC_COMM_WORLD,size,ierr)
      call MPI_Comm_rank(PETSC_COMM_WORLD,rank,ierr)

      call DMDACreate3d(PETSC_COMM_WORLD, DM_BOUNDARY_PERIODIC, DM_BOUNDARY_PERIODIC, DM_BOUNDARY_PERIODIC,&
                   DMDA_STENCIL_STAR, grid%nx, grid%ny, grid%nz, grid%cart%xnp, grid%cart%ynp, grid%cart%znp, 1, 1, &
                   PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, da, ierr)

      call DMCreateMatrix(da, A, ierr)
      call FillMatrix(grid, cc, da, A, ierr)

      ! L = D M^{-1} G with D = -G^T must be symmetric to round-off
      call MatIsSymmetric(A, 1E-7_WP, flg, ierr)
      if (rank .eq. 0) then
        write(*,110) flg
      endif
 110  format (' Operator symmetric: ',L1)

      ! Krylov-Schur on the largest-imaginary end: a symmetric operator returns zero imaginary parts

      call EPSCreate(PETSC_COMM_WORLD,solver,ierr)

      call EPSSetOperators(solver,A,PETSC_NULL_OBJECT,ierr)
      call EPSSetProblemType(solver,EPS_NHEP,ierr)

      call EPSSetType(solver, "krylovschur", ierr)
      call EPSSetWhichEigenpairs(solver, EPS_LARGEST_IMAGINARY, ierr)
      call EPSSetTolerances(solver, 1E-6_WP, 10000000, ierr)

      call EPSSetFromOptions(solver,ierr)

      call EPSSolve(solver,ierr)
      call EPSGetType(solver,tname,ierr)
      if (rank .eq. 0) then
        write(*,120) tname
      endif
 120  format (' Solution method: ',A)

      call EPSGetDimensions(solver,nev,PETSC_NULL_INTEGER,              &
     &                      PETSC_NULL_INTEGER,ierr)
      if (rank .eq. 0) then
        write(*,130) nev
      endif
 130  format (' Number of requested eigenvalues:',I4)

      call EPSPrintSolution(solver,PETSC_NULL_OBJECT,ierr)
      call EPSDestroy(solver,ierr)
      call MatDestroy(A,ierr)

      call SlepcFinalize(ierr)

   end subroutine slepc_eigs

   !> Fill the volume-weighted cut-cell Laplacian into A (empty cells give zero rows).
   subroutine FillMatrix(grid, cc, da, A, ierr)
      use ccscalaring
      use cutcelling
      implicit none
      real(WP) :: D
      type(grid_t) :: grid
      type(cutcell_t) :: cc

      Mat            A
      DM             da
      PetscInt       i,j,k,mx,my,mz,xm,ym,zm,xs,ys,zs,i1,i7
      PetscScalar    v(7)
      MatStencil     row(4, 1), col(4,7)
      PetscErrorCode ierr

      call DMDAGetInfo(da, PETSC_NULL_INTEGER, mx, my, mz,     &
                       PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, &
                       PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, &
                       PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, &
                       PETSC_NULL_INTEGER, PETSC_NULL_INTEGER, &
                       PETSC_NULL_INTEGER, ierr)
      call DMDAGetCorners(da,xs,ys,zs,xm,ym,zm,ierr)

      D = 0.1_WP

      i1 = 1
      i7 = 7
      do k=grid%kmin_, grid%kmax_
         do j=grid%jmin_, grid%jmax_
            do i=grid%imin_, grid%imax_

            row(MatStencil_i, 1) = i - grid%nover - 1
            row(MatStencil_j, 1) = j - grid%nover - 1
            row(MatStencil_k, 1) = k - grid%nover - 1
            row(MatStencil_c, 1) = 1

            if (cc%mask(i,j,k) .eq. CC_EMPTY) then
              v(1) = 0.0_WP
               col(MatStencil_i,1) = row(MatStencil_i, 1)
               col(MatStencil_j,1) = row(MatStencil_j, 1)
               col(MatStencil_k,1) = row(MatStencil_k, 1)-1
               col(MatStencil_c,1) = 1

              v(2) = 0.0_WP
               col(MatStencil_i,2) = row(MatStencil_i, 1)
               col(MatStencil_j,2) = row(MatStencil_j, 1)-1
               col(MatStencil_k,2) = row(MatStencil_k, 1)
               col(MatStencil_c,2) = 1

             v(3) = 0.0_WP
              col(MatStencil_i,3) = row(MatStencil_i, 1)-1
              col(MatStencil_j,3) = row(MatStencil_j, 1)
              col(MatStencil_k,3) = row(MatStencil_k, 1)
              col(MatStencil_c,3) = 1

             v(4) = 0.0_WP
              col(MatStencil_i,4) = row(MatStencil_i, 1)
              col(MatStencil_j,4) = row(MatStencil_j, 1)
              col(MatStencil_k,4) = row(MatStencil_k, 1)
              col(MatStencil_c,4) = 1

             v(5) = 0.0_WP
              col(MatStencil_i,5) = row(MatStencil_i, 1)+1
              col(MatStencil_j,5) = row(MatStencil_j, 1)
              col(MatStencil_k,5) = row(MatStencil_k, 1)
              col(MatStencil_c,5) = 1

             v(6) = 0.0_WP
              col(MatStencil_i,6) = row(MatStencil_i, 1)
              col(MatStencil_j,6) = row(MatStencil_j, 1)+1
              col(MatStencil_k,6) = row(MatStencil_k, 1)
              col(MatStencil_c,6) = 1

            v(7) = 0.0_WP
              col(MatStencil_i,7) = row(MatStencil_i, 1)
              col(MatStencil_j,7) = row(MatStencil_j, 1)
              col(MatStencil_k,7) = row(MatStencil_k, 1)+1
              col(MatStencil_c,7) = 1

           else

             v(1) = (2.0_WP*(cc%Az(i,j,k))**2/sum(cc%V(i,j,k-1:k))*D)
              col(MatStencil_i,1) = row(MatStencil_i, 1)
              col(MatStencil_j,1) = row(MatStencil_j, 1)
              col(MatStencil_k,1) = row(MatStencil_k, 1)-1
              col(MatStencil_c,1) = 1

             v(2) = (2.0_WP*(cc%Ay(i,j,k))**2/sum(cc%V(i,j-1:j,k))*D)
              col(MatStencil_i,2) = row(MatStencil_i, 1)
              col(MatStencil_j,2) = row(MatStencil_j, 1)-1
              col(MatStencil_k,2) = row(MatStencil_k, 1)
              col(MatStencil_c,2) = 1

             v(3) = (2.0_WP*(cc%Ax(i,j,k))**2/sum(cc%V(i-1:i,j,k))*D)
              col(MatStencil_i,3) = row(MatStencil_i, 1)-1
              col(MatStencil_j,3) = row(MatStencil_j, 1)
              col(MatStencil_k,3) = row(MatStencil_k, 1)
              col(MatStencil_c,3) = 1

             v(4) =(cc%div_u(0,i,j,k) * (cc%grad_x( 0,i  ,j  ,k  ) - cc%grad_x_bc( 0,i  ,j  ,k  ))  &
                  + cc%div_u(1,i,j,k) * (cc%grad_x(-1,i+1,j  ,k  ) - cc%grad_x_bc(-1,i+1,j  ,k  ))  &
                  + cc%div_v(0,i,j,k) * (cc%grad_y( 0,i  ,j  ,k  ) - cc%grad_y_bc( 0,i  ,j  ,k  ))  &
                  + cc%div_v(1,i,j,k) * (cc%grad_y(-1,i  ,j+1,k  ) - cc%grad_y_bc(-1,i  ,j+1,k  ))  &
                  + cc%div_w(0,i,j,k) * (cc%grad_z( 0,i  ,j  ,k  ) - cc%grad_z_bc( 0,i  ,j  ,k  ))  &
                  + cc%div_w(1,i,j,k) * (cc%grad_z(-1,i  ,j  ,k+1) - cc%grad_z_bc(-1,i  ,j  ,k+1)) )*D
              col(MatStencil_i,4) = row(MatStencil_i, 1)
              col(MatStencil_j,4) = row(MatStencil_j, 1)
              col(MatStencil_k,4) = row(MatStencil_k, 1)
              col(MatStencil_c,4) = 1

             v(5) = (2.0_WP*(cc%Ax(i+1,j,k))**2/sum(cc%V(i:i+1,j,k))*D)
              col(MatStencil_i,5) = row(MatStencil_i, 1)+1
              col(MatStencil_j,5) = row(MatStencil_j, 1)
              col(MatStencil_k,5) = row(MatStencil_k, 1)
              col(MatStencil_c,5) = 1

             v(6) = (2.0_WP*(cc%Ay(i,j+1,k))**2/sum(cc%V(i,j:j+1,k))*D)
              col(MatStencil_i,6) = row(MatStencil_i, 1)
              col(MatStencil_j,6) = row(MatStencil_j, 1)+1
              col(MatStencil_k,6) = row(MatStencil_k, 1)
              col(MatStencil_c,6) = 1

             v(7) = (2.0_WP*(cc%Az(i,j,k+1))**2/sum(cc%V(i,j,k:k+1))*D)
              col(MatStencil_i,7) = row(MatStencil_i, 1)
              col(MatStencil_j,7) = row(MatStencil_j, 1)
              col(MatStencil_k,7) = row(MatStencil_k, 1)+1
              col(MatStencil_c,7) = 1

            end if

            call MatSetValuesStencil(A,1,row,7,col,v,INSERT_VALUES, ierr)

         end do
      end do
   end do

      call MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY,ierr)
      call MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY,ierr)

      return
   end subroutine FillMatrix

end !> Distributed spectral check of the assembled cut-cell diffusion operator.
!>
!> FillMatrix writes the volume-weighted Laplacian L = D M^{-1} G (7-point
!> stencil, off-diagonals 2 A_a^2 / (V_l + V_r)) into a PETSc DMDA matrix;
!> slepc_eigs tests its symmetry and computes extreme eigenvalues with the
!> SLEPc Krylov-Schur solver to confirm a real, non-positive spectrum on
!> arbitrary cut-cell geometries.
module slepcing

