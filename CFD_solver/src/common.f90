module mod_common
!    
  use mod_param, only : Nx, Ny, Nz
  use mod_param, only : dx, dy, dz
  use mod_param, only : rp 
  !
  implicit none 
  !
  real(rp), allocatable :: u(:,:,:), v(:,:,:), w(:,:,:)
  real(rp), allocatable :: p(:,:,:)
  !
  real(rp), allocatable :: u_new(:,:,:), v_new(:,:,:), w_new(:,:,:)
  real(rp), allocatable :: p_new(:,:,:)
  !
  real(rp), allocatable :: rhs_u(:,:,:), rhs_v(:,:,:), rhs_w(:,:,:), RHSS_u(:,:,:), RHSS_v(:,:,:), RHSS_w(:,:,:)
  !
  integer :: it, it_min, it_max, it_out, it_rk3
  integer :: rey
  real(rp) :: time, dt, dt_rk3
  !
  private !This sets all the variables private, in this way I can specify later the only public variables, without making all of
  !them public
  !
  public :: u, v, w, p
  public :: u_new, v_new, w_new, p_new
  public :: rhs_u, rhs_v, rhs_w
  public :: RHSS_u, RHSS_v, RHSS_w
  public :: it, it_min, it_max, it_out, it_rk3
  public :: time, dt, dt_rk3
  public :: InitFields
  public :: rey
!
contains
!
  subroutine InitFields()
  ! 
  !
   allocate(u(0:Nx+1, 0:Ny+1, 0:Nz+1))
   allocate(v(0:Nx+1, 0:Ny, 0:Nz+1))
   allocate(w(0:Nx+1, 0:Ny+1, 0:Nz+1))
   allocate(p(0:Nx-1, 0:Ny-1, 0:Nz-1))
   !
   allocate(u_new(0:Nx+1, 0:Ny+1, 0:Nz+1))
   allocate(v_new(0:Nx+1, 0:Ny, 0:Nz+1))
   allocate(w_new(0:Nx+1, 0:Ny+1, 0:Nz+1))
   allocate(p_new(0:Nx+1, 0:Ny+1, 0:Nz+1))
   !
   allocate(rhs_u(0:Nx-1, 0:Ny-1, 0:Nz-1))
   allocate(rhs_w(0:Nx-1, 0:Ny-1, 0:Nz-1))
   allocate(rhs_v(0:Nx-1, 0:Ny-2, 0:Nz-1))
   allocate(RHSS_u(0:Nx-1, 0:Ny-1, 0:Nz-1))
   allocate(RHSS_w(0:Nx-1, 0:Ny-1, 0:Nz-1))
   allocate(RHSS_v(0:Nx-1, 0:Ny-2, 0:Nz-1))
   !
   u = 0.0_rp
   v = 0.0_rp
   w = 0.0_rp
   p = 0.0_rp
   !
   u_new = 0.0_rp
   v_new = 0.0_rp
   w_new = 0.0_rp
   p_new = 0.0_rp
   !
   rhs_u = 0.0_rp
   rhs_w = 0.0_rp
   rhs_v = 0.0_rp
   !
   RHSS_u = 0.0_rp
   RHSS_w = 0.0_rp
   RHSS_v = 0.0_rp
   ! 
   return
!
  end subroutine InitFields
!
!
end module mod_common
