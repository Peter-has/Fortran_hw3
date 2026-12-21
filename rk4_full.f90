! =============================================================
!  rk4_full.f90
!  Runge-Kutta 4th order (RK4) for 2nd, 3rd, 4th order ODEs,
!  with verification against exact solutions.
!  Student ID 414210566  Seat 40  Chen Min-Tse (陳旻澤)
!  Compile: gfortran rk4_full.f90 -o rk4_full
! =============================================================
module ode_mod
  implicit none
  integer, parameter :: dp = kind(1.0d0)
contains

  ! right-hand side u' = f(t,u) after reducing to a 1st-order system
  subroutine deriv(p, t, u, du)
    integer,  intent(in)  :: p
    real(dp), intent(in)  :: t, u(:)
    real(dp), intent(out) :: du(:)
    select case (p)
    case (1)   ! y'' + 2y' + 5y = 0
      du(1) = u(2)
      du(2) = -5.0_dp*u(1) - 2.0_dp*u(2)
    case (2)   ! y''' + 6y'' + 11y' + 6y = 0
      du(1) = u(2)
      du(2) = u(3)
      du(3) = -6.0_dp*u(1) - 11.0_dp*u(2) - 6.0_dp*u(3)
    case (3)   ! y'''' + 5y'' + 4y = 0
      du(1) = u(2)
      du(2) = u(3)
      du(3) = u(4)
      du(4) = -4.0_dp*u(1) - 5.0_dp*u(3)
    end select
    if (t < -1.0_dp) du = 0.0_dp      ! (t is not used explicitly)
  end subroutine deriv

  real(dp) function exact(p, t)
    integer,  intent(in) :: p
    real(dp), intent(in) :: t
    select case (p)
    case (1); exact = exp(-t)*(cos(2*t) + 0.5_dp*sin(2*t))
    case (2); exact = exp(-t) - 2*exp(-2*t) + exp(-3*t)
    case (3); exact = cos(t) + cos(2*t)
    case default; exact = 0.0_dp
    end select
  end function exact

  ! one RK4 step; if show = .true. print k1..k4
  subroutine rk4_step(p, t, u, h, show)
    integer,  intent(in)    :: p
    real(dp), intent(in)    :: t, h
    real(dp), intent(inout) :: u(:)
    logical,  intent(in)    :: show
    real(dp), dimension(size(u)) :: k1, k2, k3, k4
    call deriv(p, t,       u,          k1)
    call deriv(p, t+h/2,   u + h/2*k1, k2)
    call deriv(p, t+h/2,   u + h/2*k2, k3)
    call deriv(p, t+h,     u + h*k3,   k4)
    if (show) then
      write(*,'(a)') '  First step (t = 0 -> 0.1):'
      write(*,'(a,4f12.6)') '    k1 =', k1
      write(*,'(a,4f12.6)') '    k2 =', k2
      write(*,'(a,4f12.6)') '    k3 =', k3
      write(*,'(a,4f12.6)') '    k4 =', k4
    end if
    u = u + h/6.0_dp*(k1 + 2*k2 + 2*k3 + k4)
    if (show) write(*,'(a,4f12.6)') '    u1 =', u
  end subroutine rk4_step

  ! integrate from 0 to 2 with step h, return y(2)
  real(dp) function solve_to_2(p, u0, h)
    integer,  intent(in) :: p
    real(dp), intent(in) :: u0(:), h
    real(dp) :: u(size(u0))
    integer :: i, n
    u = u0
    n = nint(2.0_dp/h)
    do i = 0, n-1
      call rk4_step(p, i*h, u, h, .false.)
    end do
    solve_to_2 = u(1)
  end function solve_to_2
end module ode_mod

program main
  use ode_mod
  implicit none
  real(dp), parameter :: h = 0.1_dp
  integer,  parameter :: nstep = 20
  character(len=100) :: title(3), sol(3)
  real(dp) :: u0(4), u(4), t, y, ye, emax, err(4), hh(4)
  integer :: p, m, i

  title(1) = "Problem 1 (2nd order): y'' + 2y' + 5y = 0, y(0)=1, y'(0)=0"
  title(2) = "Problem 2 (3rd order): y''' + 6y'' + 11y' + 6y = 0, y(0)=0, y'(0)=0, y''(0)=2"
  title(3) = "Problem 3 (4th order): y'''' + 5y'' + 4y = 0, y(0)=2, y'(0)=0, y''(0)=-5, y'''(0)=0"
  sol(1) = "exact: y = exp(-t)(cos 2t + 0.5 sin 2t)"
  sol(2) = "exact: y = exp(-t) - 2exp(-2t) + exp(-3t)"
  sol(3) = "exact: y = cos t + cos 2t"
  hh = [0.2_dp, 0.1_dp, 0.05_dp, 0.025_dp]

  do p = 1, 3
    select case (p)
    case (1); m = 2; u0(1:2) = [1.0_dp, 0.0_dp]
    case (2); m = 3; u0(1:3) = [0.0_dp, 0.0_dp, 2.0_dp]
    case (3); m = 4; u0(1:4) = [2.0_dp, 0.0_dp, -5.0_dp, 0.0_dp]
    end select

    write(*,'(a)') repeat('=', 70)
    write(*,'(a)') trim(title(p))
    write(*,'(2x,a)') trim(sol(p))
    write(*,'(a)') '  h = 0.1, t from 0 to 2'

    u(1:m) = u0(1:m)
    call rk4_step(p, 0.0_dp, u(1:m), h, .true.)
    u(1:m) = u0(1:m)

    write(*,'(a)') '      t             RK4           exact      |error|'
    emax = 0.0_dp
    write(*,'(2x,f5.1,2f16.8,es13.3)') 0.0_dp, u(1), exact(p,0.0_dp), 0.0_dp
    do i = 0, nstep-1
      t = i*h
      call rk4_step(p, t, u(1:m), h, .false.)
      y  = u(1)
      ye = exact(p, t+h)
      emax = max(emax, abs(y-ye))
      write(*,'(2x,f5.1,2f16.8,es13.3)') t+h, y, ye, abs(y-ye)
    end do
    write(*,'(a,es10.3)') '  max error = ', emax

    write(*,'(a)') '  Convergence check at t = 2 (ratio should be about 16):'
    do i = 1, 4
      err(i) = abs(solve_to_2(p, u0(1:m), hh(i)) - exact(p, 2.0_dp))
      if (i == 1) then
        write(*,'(4x,a,f6.3,a,es10.3)') 'h = ', hh(i), '   error = ', err(i)
      else
        write(*,'(4x,a,f6.3,a,es10.3,a,f7.2,a,f5.2)') 'h = ', hh(i), &
             '   error = ', err(i), '   ratio = ', err(i-1)/err(i), &
             '   order p = ', log(err(i-1)/err(i))/log(2.0_dp)
      end if
    end do
  end do
end program main
