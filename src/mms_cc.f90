#include "config.h"

!> Exact-solution verification for cut-cell scalar transport in a tilted channel.
!>
!> periodic() returns the exact plane-wave solution (error-function profile,
!> diffusivity D) for pure advection or pure diffusion along a channel at an
!> arbitrary angle to the grid; test_cc_transport measures L_inf, L_1 and L_2
!> errors over the full cells and appends them to results.txt for
!> convergence-rate studies.
module mms_cc
   use struct_types
   use timing
   use parsing
   implicit none

   real(WP)  :: angle, streamwise, r0
   real(WP), dimension(3) :: x0
   integer, parameter :: ADVECTION = 0
   integer, parameter :: DIFFUSION = 1


   abstract interface
      function scalar_i(grid, pos, cc, flag) result(val)
         use math
         use ccscalaring
         use struct_types
         implicit none

         type(grid_t) :: grid
         type(cutcell_t) :: cc
         real(WP), dimension(3), intent(in) :: pos
         integer, intent(in) :: flag

         real(WP) :: val
      end function scalar_i
   end interface

contains

   !> Exact tilted-channel plane-wave solution at position pos and the current time.
   function periodic(grid, pos, cc, flag) result(val)
      use math
      use ccscalaring
      implicit none

      type(grid_t) :: grid
      type(cutcell_t) :: cc
      real(WP), dimension(3), intent(in) :: pos
      integer, intent(in) :: flag

      real(WP) :: val, xi, r0

      select case (flag)
      case (ADVECTION)
         xi  = (pos(1) - x0(1))*cos(angle) + (pos(2) - x0(2))*sin(angle) - streamwise*time
         val = 0.5_WP * ( erf((0.75_WP-xi)/sqrt(4.0_WP*cc%D)) + erf((0.75_WP+xi)/sqrt(4.0_WP*cc%D)) )

         FV_ASSERT(val.gt.1.0_WP, 'periodic','analytic solution is wrong')
      case (DIFFUSION)
         xi  = (pos(1) - x0(1))*cos(angle) + (pos(2) - x0(2))*sin(angle)
         val = 0.5_WP * ( erf((0.75_WP- xi)/sqrt(4.0_WP*cc%D*(1.0_WP + time))) &
                        + erf((0.75_WP+ xi)/sqrt(4.0_WP*cc%D*(1.0_WP + time))) )
      case default
         FV_ABORT('periodic', 'unknown flag')
      end select

      return
   end function periodic


#ifndef VOF_TO_MOF
   subroutine test_cc_transport(grid, cc, ierr)
      use cutcelling
      implicit none

      type(grid_t) :: grid
      type(cutcell_t) :: cc
      integer, intent(out) :: ierr

      FV_ABORT('test_cc_transport', 'cannot be used without MoF')

      ierr = 1

      return
   end subroutine test_cc_transport
#else
   subroutine test_cc_transport(grid, cc, ierr)
      use cutcelling
      use fileio
      use parallel
      implicit none

      type(grid_t) :: grid
      type(cutcell_t) :: cc
      integer, intent(out) :: ierr

      integer :: i, j, k
      real(WP), dimension(3) :: pos

      real(WP) :: C, vol

      integer  :: cnt, ibuf
      real(WP) :: num, ref, wbuf
      real(WP) :: Linf, L1, L2

      procedure(scalar_i), pointer :: scalar

      integer :: iunit
      character(len=20), dimension(4) :: buf

      nullify(scalar)

      scalar => periodic

      Linf = 0.0_WP
      L1   = 0.0_WP
      L2   = 0.0_WP
      cnt  = 0

      call parser_read('Channel angle', angle )
      call parser_read('Channel center', x0 )
      call parser_read('Streamwise', streamwise )

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i,j,k) .ne. CC_FULL)  then
                  cycle
               end if

               pos = (/ grid%xm (i) + cc%X(i,j,k), &
                        grid%ym (j) + cc%Y(i,j,k), &
                        grid%zm (k) + cc%Z(i,j,k)  /)

               num = cc%sc(i,j,k)

               ref = scalar(grid, pos, cc, DIFFUSION)

               Linf = max(Linf, abs(ref-num))
               L1   =     L1  + abs(ref-num)
               L2   =     L2  +    (ref-num)**2
               cnt  =     cnt + 1

            end do
         end do
      end do

      ibuf = cnt
      call parallel_sum(ibuf, cnt)

      ! L infinity norm
      wbuf = Linf
      call parallel_max(wbuf, Linf)

      ! L1 norm
      wbuf = L1
      call parallel_sum(wbuf, L1)
      L1 = L1 / real(cnt, WP)

      ! L2 norm
      wbuf = L2
      call parallel_sum(wbuf, L2)
      L2 = sqrt(L2 / real(cnt, WP))

      if (FV_RANK.eq.FV_ROOT) then

         iunit = iopen()
         open(iunit, file='results.txt', form='formatted', iostat=ierr, access='APPEND')

         write(iunit, '(5a20)') 'Test                ', &
                                'Mesh size           ', &
                                'L infinity          ', &
                                'L1                  ', &
                                'L2                  '

         write(buf(1), '(i20)')    grid%nx ; buf(1) = trim(adjustl(buf(1)))
         write(buf(2), '(es20.5)') Linf    ; buf(2) = trim(adjustl(buf(2)))
         write(buf(3), '(es20.5)') L1      ; buf(3) = trim(adjustl(buf(3)))
         write(buf(4), '(es20.5)') L2      ; buf(4) = trim(adjustl(buf(4)))

         write(iunit, '(5a20)') 'Advection Error         ',      &
                                buf(1), buf(2), buf(3), buf(4)


         close(iclose(iunit))

      end if

      ierr = 0

      return
   end subroutine test_cc_transport
#endif

end !> Exact-solution verification for cut-cell scalar transport in a tilted channel.
!>
!> periodic() returns the exact plane-wave solution (error-function profile,
!> diffusivity D) for pure advection or pure diffusion along a channel at an
!> arbitrary angle to the grid; test_cc_transport measures L_inf, L_1 and L_2
!> errors over the full cells and appends them to results.txt for
!> convergence-rate studies.
module mms_cc

! vim: set ts=3 sw=3 sts=3:

