!> Matrix-free eigenvalue check with ARPACK (implicitly restarted Arnoldi).
!>
!> eigs drives dnaupd/dneupd through reverse communication, so only the
!> operator action w = A v is required; it returns the eigenvalues with
!> smallest real part, the end of the spectrum that controls stability.
module arpacking

    use cutcelling
    implicit none

contains

    !> Operator action w = A v.
    subroutine matrix_times_vector(grid, cc, n, v, w)
        implicit none

        type(grid_t) :: grid
        type(cutcell_t):: cc
        integer, intent(in) :: n
        double precision, dimension(n), intent(in) :: v
        double precision, dimension(n), intent(out) :: w
        integer :: i, j

         w= 0.0_WP

         do i=1, n
            do j=1, n

               w(i) = w(i) + cc%matrix(i,j) * v(j)

            end do
         end do

    end subroutine matrix_times_vector

    !> nev eigenvalues of smallest real part by implicitly restarted Arnoldi.
    subroutine eigs(grid, cc, n, nev, dr, di, tolerance)
        implicit none

        type(grid_t) :: grid
        type(cutcell_t) :: cc
        integer, intent(in) :: n
        integer, intent(in) :: nev
        double precision, intent(in) :: tolerance

        ! dnaupd parameters
        integer :: ido
        integer :: ncv
        integer :: lworkl
        integer :: info
        integer, dimension(11) :: iparam
        integer, dimension(14) :: ipntr
        double precision, dimension(:), allocatable :: residual
        double precision, dimension(:, :), allocatable :: v
        double precision, dimension(:), allocatable :: workd
        double precision, dimension(:), allocatable :: workl

        ! dneupd parameters
        logical :: rvec
        double precision :: sigmar
        double precision :: sigmai
        logical, dimension(:), allocatable :: select
        real(WP), dimension(nev + 1), intent(out) :: dr
        real(WP), dimension(nev + 1), intent(out) :: di
        double precision, dimension(:), allocatable :: workev

        integer :: i
        logical :: done

        ! array sizes
        ncv = 2*nev + 5
        lworkl = 3 * ncv ** 2 + 6 * ncv

        ! allocate temporary arrays
        allocate(residual(n))
        allocate(v(n, ncv))
        allocate(workd(3 * n))
        allocate(workl(lworkl))
        allocate(workev(3 * ncv))

        ! initialize parameters
        iparam(1) = 1       ! implicit shifts
        iparam(2) = 0       ! not used
        iparam(3) = 300     ! maximum number of iterations
        iparam(4) = 1       ! block size used in the recurrence
        iparam(5) = 10      ! number of converged Ritz values
        iparam(6) = 0       ! not used
        iparam(7) = 1       ! mode: compute A * x = lambda * x
        iparam(8) = 0       ! not used for implicit shifts
        iparam(9) = 0       ! output
        iparam(10) = 0      ! output
        iparam(11) = 0      ! output

        ! sneupd parameters
        rvec = .false.      ! do not compute eigenvectors

        ! ido must be initialized to 0
        ido = 0
        info = 0

        done = .false.
        do while (.not.done)
            call dnaupd(ido, 'I', n, 'SR', nev, tolerance, residual,        &
                        ncv, v, n, iparam, ipntr, workd, workl, lworkl, info)

            ! just compute matrix vector product
            if (ido.eq.-1 .or. ido.eq.1) then
                call matrix_times_vector(grid, cc ,  n,                           &
                                         workd(ipntr(1)),      &
                                         workd(ipntr(2)))
            else
                done = .true.
            end if
        end do


        ! exit if we got an error in dnaupd
        if (info.lt.0) then
            print*, 'error in dnaupd with info: ', info
            return
        end if

        ! post-processing: get eigenvalues from dneupd
        call dneupd(rvec, 'A', select, dr, di, v, n, sigmar, sigmai, workev, &
                    'I', n, 'SR', nev, tolerance, residual, ncv, v, n,       &
                    iparam, ipntr, workd, workl, lworkl, info)

        ! exit if we got an error from dneupd
        if (info.ne.0) then
            print*, 'error in dneupd with info: ', info
            return
        end if

        return
    end subroutine eigs

!> Driver: five eigenvalues of smallest real part to tolerance 1e-3.
subroutine ar_eig(grid, cc, n, dr, di, ierr)

    type(grid_t) :: grid
    type(cutcell_t) :: cc
    integer, intent(in) :: n
    integer :: nev
    integer :: ierr
    double precision :: tolerance
    real(WP), dimension(:), allocatable :: dr, di

    ! setup parameters
    nev = 5           ! number of eigenvalues to compute (largest)
    tolerance = 1.0e-3

    ! allocate an array of eigenvalues
    allocate(dr(nev))
    allocate(di(nev))

    ! find the eigenvalues
    call eigs(grid, cc, n, nev, dr, di, tolerance)

    ierr = 0

    return
    end subroutine ar_eig
end !> Matrix-free eigenvalue check with ARPACK (implicitly restarted Arnoldi).
!>
!> eigs drives dnaupd/dneupd through reverse communication, so only the
!> operator action w = A v is required; it returns the eigenvalues with
!> smallest real part, the end of the spectrum that controls stability.
module arpacking
! vim: set ts=3 sw=3 sts=3:

