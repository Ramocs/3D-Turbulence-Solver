module mod_rk
  !
  use mod_param,  only : Nx, Ny, Nz, rp
  use mod_common, only : u, v, w
  use mod_common, only : u_new, v_new, w_new
  use mod_common, only : p, p_new
  use mod_common, only : rhs_u, rhs_v, rhs_w
  use mod_common, only : RHSS_u, RHSS_v, RHSS_w
  use mod_common, only : dt, dt_rk3
  !
  use mod_bcs,     only : SetBCs
  use mod_rhs,     only : ComputeRHSDiff
  use mod_rhs,     only : ComputeRHSPressure
  use mod_poisson, only : Project 
  !
  implicit none 
  !
  private
  Public :: AdvanceRK3
  !
  contains
  !
  subroutine AdvanceRK3
  !
    implicit none 
    integer :: it
    real(rp) :: fct_1, fct_2, fct_3
    real(rp), dimension(3) :: gamma_k, zed_k
    real(rp), dimension(1:Nx, 1:Ny, 1:Nz) :: u_stage, w_stage
    real(rp), dimension(1:Nx,1:Ny-1,1:Nz) :: v_stage
    !
    gamma_k = [32.0_rp/60.0_rp, 25.0_rp/60.0_rp, 45.0_rp/60.0_rp]
    zed_k   = [    0.0_rp     ,-17.0_rp/60.0_rp,-25.0_rp/60.0_rp]
    !
    u_stage = u(1:Nx, 1:Ny, 1:Nz)
    v_stage = v(1:Nx,1:Ny-1,1:Nz)
    w_stage = w(1:Nx, 1:Ny, 1:Nz)
    !
    do it=1,3
      !
      fct_1 = gamma_k(it) * dt
      fct_2 = zed_k(it) * dt
      fct_3 = fct_1 + fct_2
      !
      dt_rk3 = fct_3
      !
      u(1:Nx, 1:Ny, 1:Nz) = u_stage
      v(1:Nx,1:Ny-1,1:Nz) = v_stage
      w(1:Nx, 1:Ny, 1:Nz) = w_stage
      !
      call ComputeRHSPressure(RHS_u, RHS_v, RHS_w)
      !
      if (it == 1) then
         RHSS_u = 0.0_rp
         RHSS_v = 0.0_rp
         RHSS_w = 0.0_rp
      endif
      !
      u_new(1:Nx,1:Ny,1:Nz) = u_stage + fct_3*RHS_u
      v_new(1:Nx,1:Ny-1,1:Nz) = v_stage + fct_3*RHS_v
      w_new(1:Nx,1:Ny,1:Nz) = w_stage + fct_3*RHS_w
      !
      call ComputeRHSDiff(RHS_u, RHS_v, RHS_w)
      !
      u_new(1:Nx,1:Ny,1:Nz) = u_new(1:Nx,1:Ny,1:Nz) + &
                              fct_1*RHS_u + fct_2*RHSS_u
      v_new(1:Nx,1:Ny-1,1:Nz) = v_new(1:Nx,1:Ny-1,1:Nz) + &
                                fct_1*RHS_v + fct_2*RHSS_v
      w_new(1:Nx,1:Ny,1:Nz) = w_new(1:Nx,1:Ny,1:Nz) + &
                              fct_1*RHS_w + fct_2*RHSS_w
      !
      RHSS_u = RHS_u
      RHSS_v = RHS_v
      RHSS_w = RHS_w
      !
      call SetBCs(u_new,v_new,w_new)
      call Project
      call SetBCs(u,v,w)
      !
      u_stage = u(1:Nx, 1:Ny, 1:Nz)
      v_stage = v(1:Nx,1:Ny-1,1:Nz) 
      w_stage = w(1:Nx, 1:Ny, 1:Nz) 
      !
      p = p + p_new(1:Nx,1:Ny,1:Nz)
    end do
   return
  !
  end subroutine AdvanceRK3
  !
end module mod_rk
