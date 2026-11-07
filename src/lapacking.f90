!> Dense eigenvalue check of the cut-cell diffusion operator (LAPACK DGEEV).
!>
!> The seven-point coefficients from matrixing are placed in a dense matrix
!> and the full spectrum is written to eig.txt; used on small grids to confirm
!> that the discrete Laplacian has a real, non-positive spectrum.
module lapacking
   implicit none

contains

   !> Full spectrum of the assembled operator, written to eig.txt.
   subroutine lap_eig(grid, cc, uvw, ierr)
      use fileio
      use velocity
      use matrixing
      implicit none

      type(uvw_t) :: uvw
      type(grid_t) :: grid
      type(cutcell_t) :: cc

      integer, intent(out) :: ierr

      integer  :: i, j, k, r, c, shift
      real(WP), dimension(1,1) :: dummy
      integer :: INFO, LWORK,  N, LDA
      real(WP), dimension (3*(grid%imax_-grid%imin_+1)**3) :: WORK
      real(WP), dimension( (grid%imax_-grid%imin_+1)**3) :: WR, WI

      integer  :: iunit
      real(WP) :: re, im
      character(len=20), dimension(4) :: buf

      N = (grid%imax_-grid%imin_+1)**3
      LWORK = 3*N
      LDA = N

      ! assemble the dense operator (periodic wrap in i, j, k)
      call diff_op(grid, cc,ierr)

      cc%matrix = 0.0_WP
      r = 1
      c = 1
      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) then
                  cycle
               end if

               if (r .eq.  (grid%imax_-grid%imin_+1)**3+1 ) go to 1

               if (c-1 .le. 0) then
                  cc%matrix( r, c-1+N) = cc%iminus1(r)
               else if (c-1 .ge. 1) then
                  cc%matrix(r,c-1) = cc%iminus1(r)
               end if

               cc%matrix(r,c) =  cc%diag(r)

               if (c+1 .le. N ) then
                  cc%matrix(r,c+1) = cc%iplus1(r)
               else if (c+1 .gt. N) then
                  cc%matrix(r,c+1-N) = cc%iplus1(r)
               end if

               r = r + 1
               c = c + 1
            end do
         end do
1     end do

      r = 1
      c = 1
      shift = (grid%imax_ - grid%imin_+1)

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) then
                  cycle
               end if

               if (r .eq.  (grid%imax_-grid%imin_+1)**3+1 ) go to 2

               if (c-1-shift .le. 0 ) then
                  cc%matrix( r, c-1-shift+N) = cc%jminus1(r)
               else if (c-1-shift .ge. 1) then
                  cc%matrix(r,c-1-shift) = cc%jminus1(r)
               end if

               if (c+1+shift .le. N) then
                  cc%matrix(r,c+1+shift) = cc%jplus1(r)
               else if  (c+1+shift .gt. N) then
                  cc%matrix(r,c+1+shift-N) = cc%jplus1(r)
               end if

               r = r + 1
               c = c + 1
            end do
         end do
2     end do

      r = 1
      c = 1
      shift = (grid%imax_ - grid%imin_+1)**2

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) then
                  cycle
               end if

               if (r .eq.  (grid%imax_-grid%imin_+1)**3+1 ) go to 3

               if (c-1-shift .le. 0 ) then
                  cc%matrix( r, c-1-shift+N) = cc%kminus1(r)
               else if (c-1-shift .ge. 1) then
                  cc%matrix(r,c-1-shift) = cc%kminus1(r)
               end if


               if (c+1+shift .le. N) then
                  cc%matrix(r,c+1+shift) =cc%kplus1(r)
               else if (c+1+shift .gt. N) then
                  cc%matrix(r,c+1+shift-N) =cc%kplus1(r)
               end if

               r = r + 1
               c = c + 1
            end do
         end do
3     end do

      CALL DGEEV('N','N', N, cc%matrix, LDA, WR, WI, dummy, 1, dummy, 1, WORK, LWORK, INFO)

      print*, 'Re(lambda) in [', MINVAL(WR), ',', MAXVAL(WR), ']'
      print*, 'Im(lambda) in [', MINVAL(WI), ',', MAXVAL(WI), ']'


      iunit = iopen()
      open(iunit, file='eig.txt', form='formatted', iostat=ierr, position='APPEND',status='REPLACE')
      write(iunit, '(5a20)') 'Index               ', &
                             'Mesh size           ', &
                             'EigenValue(Real)    ', &
                             'EigenValue(Im)      '

      do i= 1, size(WR)
         re = WR(i)
         im = WI(i)

         write(buf(1), '(i20)')    i       ; buf(1) = trim(adjustl(buf(1)))
         write(buf(2), '(i20)')    grid%nx ; buf(2) = trim(adjustl(buf(2)))
         write(buf(3), '(es20.5)') re      ; buf(3) = trim(adjustl(buf(3)))
         write(buf(4), '(es20.5)') im      ; buf(4) = trim(adjustl(buf(4)))

         write(iunit, '(5a20)') buf(1), buf(2), buf(3), buf(4)
      end do

      close(iclose(iunit))

      ierr = 0
      return

   end subroutine lap_eig


end !> Dense eigenvalue check of the cut-cell diffusion operator (LAPACK DGEEV).
!>
!> The seven-point coefficients from matrixing are placed in a dense matrix
!> and the full spectrum is written to eig.txt; used on small grids to confirm
!> that the discrete Laplacian has a real, non-positive spectrum.
module lapacking

! vim: set ts=3 sw=3 sts=3:

