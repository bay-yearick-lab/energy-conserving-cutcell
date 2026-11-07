!> Row-wise assembly of the cut-cell diffusion and advection operators.
!>
!> diff_op stores the seven stencil coefficients of the volume-weighted
!> Laplacian L = D M^{-1} G, built from the divergence weights (div_*) and the
!> gradient weights minus their cut-surface boundary parts (grad_* - grad_*_bc),
!> so that L inherits the symmetry of D = -G^T. adv_op stores the upwind
!> advection operator with the cut-surface flux term div_bc. Both are used for
!> spectral (stability) analysis of the discrete operators.
module matrixing
   use ccscalaring
   use cutcell_types
   implicit none

contains

   !> Seven-point coefficients of the volume-weighted cut-cell Laplacian.
   subroutine diff_op(grid, cc, ierr)
      use parallel
      use cutcelling
      implicit none

      type(grid_t) :: grid
      type(cutcell_t) :: cc

      integer :: cnt
      integer :: i, j, k, ierr
      real(WP) :: D

      allocate(cc%diag   ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%iplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%jplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%kplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%iminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%jminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%kminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))


      D = 0.01_WP
      cnt = 1

      do k = grid%kmin_, grid%kmax_
         do j = grid%jmin_, grid%jmax_
            do i = grid%imin_, grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) then

                  cc%diag   (cnt) = 0.0_WP
                  cc%iplus1 (cnt) = 0.0_WP
                  cc%jplus1 (cnt) = 0.0_WP
                  cc%kplus1 (cnt) = 0.0_WP
                  cc%iminus1(cnt) = 0.0_WP
                  cc%jminus1(cnt) = 0.0_WP
                  cc%kminus1(cnt) = 0.0_WP

               else

                  cc%diag(cnt) = cc%div_u(0,i,j,k) * (cc%grad_x( 0,i  ,j  ,k  ) - cc%grad_x_bc( 0,i  ,j  ,k  ))  &
                               + cc%div_u(1,i,j,k) * (cc%grad_x(-1,i+1,j  ,k  ) - cc%grad_x_bc(-1,i+1,j  ,k  ))  &
                               + cc%div_v(0,i,j,k) * (cc%grad_y( 0,i  ,j  ,k  ) - cc%grad_y_bc( 0,i  ,j  ,k  ))  &
                               + cc%div_v(1,i,j,k) * (cc%grad_y(-1,i  ,j+1,k  ) - cc%grad_y_bc(-1,i  ,j+1,k  ))  &
                               + cc%div_w(0,i,j,k) * (cc%grad_z( 0,i  ,j  ,k  ) - cc%grad_z_bc( 0,i  ,j  ,k  ))  &
                               + cc%div_w(1,i,j,k) * (cc%grad_z(-1,i  ,j  ,k+1) - cc%grad_z_bc(-1,i  ,j  ,k+1))

                  cc%iminus1(cnt) = cc%div_u(0,i,j,k) * (cc%grad_x(-1,i,j,k) - cc%grad_x_bc(-1,i,j,k))
                  cc%jminus1(cnt) = cc%div_v(0,i,j,k) * (cc%grad_y(-1,i,j,k) - cc%grad_y_bc(-1,i,j,k))
                  cc%kminus1(cnt) = cc%div_w(0,i,j,k) * (cc%grad_z(-1,i,j,k) - cc%grad_z_bc(-1,i,j,k))

                  cc%iplus1 (cnt) = cc%div_u(1,i,j,k) * (cc%grad_x(0,i+1,j  ,k  ) - cc%grad_x_bc(0,i+1,j  ,k  ))
                  cc%jplus1 (cnt) = cc%div_v(1,i,j,k) * (cc%grad_y(0,i  ,j+1,k  ) - cc%grad_y_bc(0,i  ,j+1,k  ))
                  cc%kplus1 (cnt) = cc%div_w(1,i,j,k) * (cc%grad_z(0,i  ,j  ,k+1) - cc%grad_z_bc(0,i  ,j  ,k+1))


                  cc%diag   (cnt) = cc%diag   (cnt)*D
                  cc%iplus1 (cnt) = cc%iplus1 (cnt)*D
                  cc%jplus1 (cnt) = cc%jplus1 (cnt)*D
                  cc%kplus1 (cnt) = cc%kplus1 (cnt)*D
                  cc%iminus1(cnt) = cc%iminus1(cnt)*D
                  cc%jminus1(cnt) = cc%jminus1(cnt)*D
                  cc%kminus1(cnt) = cc%kminus1(cnt)*D

               end if


               cnt = cnt + 1

            end do
         end do
      end do
      ierr = 0
      return
   end subroutine diff_op


   !> Seven-point coefficients of the upwind cut-cell advection operator.
   subroutine adv_op(grid, cc, uvw, ierr)
      use parallel
      use velocity
      use cutcelling
      implicit none

      type(uvw_t) :: uvw
      type(grid_t) :: grid
      type(cutcell_t) :: cc

      integer :: cnt
      integer :: i, j, k, ierr

      allocate(cc%diag   ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%iplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%jplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%kplus1 ( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%iminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%jminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))
      allocate(cc%kminus1( (grid%imax_-grid%imin_+1)*(grid%jmax_-grid%jmin_+1)*(grid%kmax_-grid%kmin_+1) ))

      cnt = 1

      do k = grid%kmin_, grid%kmax_
         do j = grid%jmin_, grid%jmax_
            do i = grid%imin_, grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) then

                  cc%diag   (cnt) = 0.0_WP
                  cc%iplus1 (cnt) = 0.0_WP
                  cc%jplus1 (cnt) = 0.0_WP
                  cc%kplus1 (cnt) = 0.0_WP
                  cc%iminus1(cnt) = 0.0_WP
                  cc%jminus1(cnt) = 0.0_WP
                  cc%kminus1(cnt) = 0.0_WP

               else

                  ! x-faces
                  if (uvw%U(i,j,k) .gt. 0.0_WP) then
                     cc%iminus1(cnt) = -cc%div_u(0,i,j,k) * uvw%U(i,j,k)
                     cc%diag   (cnt) = 0.0_WP
                  else
                     cc%iminus1(cnt) = 0.0_WP
                     cc%diag   (cnt) = -cc%div_u(0,i,j,k) * uvw%U(i,j,k)
                  end if

                  if (uvw%U(i+1,j,k) .gt. 0.0_WP) then
                     cc%diag  (cnt) = cc%diag(cnt) - cc%div_u(1,i,j,k) * uvw%U(i+1,j,k)
                     cc%iplus1(cnt) = 0.0_WP
                  else
                     cc%iplus1(cnt) = -cc%div_u(1,i,j,k) * uvw%U(i+1,j,k)
                  end if

                  ! y-faces
                  if (uvw%V(i,j,k) .gt. 0.0_WP) then
                     cc%jminus1(cnt) = -cc%div_v(0,i,j,k) * uvw%V(i,j,k)
                  else
                     cc%jminus1(cnt) = 0.0_WP
                     cc%diag   (cnt) = cc%diag(cnt) - cc%div_v(0,i,j,k) * uvw%V(i,j,k)
                  end if

                  if (uvw%V(i,j+1,k) .gt. 0.0_WP) then
                     cc%diag  (cnt) = cc%diag(cnt) - cc%div_v(1,i,j,k) * uvw%V(i,j+1,k)
                     cc%jplus1(cnt) = 0.0_WP
                  else
                     cc%jplus1(cnt) = -cc%div_v(1,i,j,k) * uvw%V(i,j+1,k)
                  end if

                  ! z-faces
                  if (uvw%W(i,j,k) .gt. 0.0_WP) then
                     cc%kminus1(cnt) = -cc%div_w(0,i,j,k) * uvw%W(i,j,k)
                  else
                     cc%kminus1(cnt) = 0.0_WP
                     cc%diag   (cnt) = cc%diag(cnt) - cc%div_w(0,i,j,k) * uvw%W(i,j,k)
                  end if

                  if (uvw%W(i,j,k+1) .gt. 0.0_WP) then
                     cc%diag  (cnt) = cc%diag(cnt) - cc%div_w(1,i,j,k) * uvw%W(i,j,k+1)
                     cc%kplus1(cnt) = 0.0_WP
                  else
                     cc%kplus1(cnt) = -cc%div_w(1,i,j,k) * uvw%W(i,j,k+1)
                  end if

                  cc%diag(cnt) = cc%diag(cnt) - cc%div_bc(i,j,k)

                  cc%diag   (cnt) = cc%diag   (cnt)/cc%V(i,j,k)
                  cc%iplus1 (cnt) = cc%iplus1 (cnt)/cc%V(i,j,k)
                  cc%jplus1 (cnt) = cc%jplus1 (cnt)/cc%V(i,j,k)
                  cc%kplus1 (cnt) = cc%kplus1 (cnt)/cc%V(i,j,k)
                  cc%iminus1(cnt) = cc%iminus1(cnt)/cc%V(i,j,k)
                  cc%jminus1(cnt) = cc%jminus1(cnt)/cc%V(i,j,k)
                  cc%kminus1(cnt) = cc%kminus1(cnt)/cc%V(i,j,k)

               end if

               cnt = cnt + 1

            end do
         end do
      end do

      ierr = 0
      return
   end subroutine adv_op

end !> Row-wise assembly of the cut-cell diffusion and advection operators.
!>
!> diff_op stores the seven stencil coefficients of the volume-weighted
!> Laplacian L = D M^{-1} G, built from the divergence weights (div_*) and the
!> gradient weights minus their cut-surface boundary parts (grad_* - grad_*_bc),
!> so that L inherits the symmetry of D = -G^T. adv_op stores the upwind
!> advection operator with the cut-surface flux term div_bc. Both are used for
!> spectral (stability) analysis of the discrete operators.
module matrixing

! vim: set ts=3 sw=3 sts=3:

