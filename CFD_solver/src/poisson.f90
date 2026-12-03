module mod_poisson
  use mod_param,  only : dx, dy, dz, rp
  use mod_param,  only : Nx, Ny, Nz
  use mod_common, only : dt_rk3
  use mod_common, only : u, v, w, p
  use mod_common, only : u_new, v_new, w_new, p_new
  use mod_bcs,    only : SetBCs_p
  use mod_param,  only : BCK_p_e,BCK_p_w,BCK_p_s,BCK_p_n,BCK_p_b,BCK_p_f
  use mod_param,  only : BCV_p_e,BCV_p_w,BCV_p_s,BCV_p_n,BCV_p_b,BCV_p_f 
  !complete later
  implicit none 
  !
  real(rp), dimension(1:Nx, 1:Ny, 1:Nz) :: div
  !
  private
  public :: Project
  public :: SolvePoisson
  !
  contains
  !
  subroutine SolvePoisson(b)
   implicit none 
   real(rp), dimension(1:Nx,1:Ny,1:Nz), intent(in) :: b
   !
   integer :: i,j,k
   !
   real(rp) :: eps, tol, p_dis, nrm
   !
   integer :: it_J, it_J_max, it_J_out
   !
   real(rp) :: alpha_x, alpha_y, alpha_z, beta
   real(rp), parameter :: omega = 1.5_rp !relaxation factor
   !
   tol = 1.0e-8_rp         !threshold
   it_J_max = 100*Nx*Ny*Nz
   it_J_out = 10*Nx*Ny*Nz  !screen output interval 
   !
   p_new = 0.0_rp
   it_J = 0
   eps = 1.0_rp + tol
   !
   alpha_x = 1.0_rp/(dx**2)
   alpha_y = 1.0_rp/(dy**2)
   alpha_z = 1.0_rp/(dz**2)
   beta = 2.0_rp * (alpha_x + alpha_y + alpha_z)
   !
   nrm = 1.0_rp/real(Nx*Ny*Nz,rp)
   !
   do while ((eps>tol).and.(it_j<it_J_max))
    !
    eps = 0.0_rp
    !
    do k=1,Nz
     do j=1,Ny
      do i=1,Nx
       !
       p_dis = (alpha_x*(p_new(i+1,j,k)+p_new(i-1,j,k)) + &
                alpha_y*(p_new(i,j+1,k)+p_new(i,j-1,k)) + &
                alpha_z*(p_new(i,j,k+1)+p_new(i,j,k-1)) - &
                b(i,j,k))/(beta) 
       !
       p_dis = omega*p_dis + (1.0_rp-omega)*p_new(i,j,k)
       !
       eps = eps + (p_dis - p_new(i,j,k))**2
       !
       p_new(i,j,k) = p_dis     
       !
      enddo
     enddo
    enddo
    !
    eps = sqrt(eps*nrm)
    !
    call SetBCs_p(p_new,BCK_p_e,BCK_p_w,BCK_p_s,BCK_p_n,BCK_p_f,BCK_p_b,BCV_p_e,BCV_p_w,BCV_p_s,BCV_p_n,BCV_p_f,BCV_p_b)
    !
    it_J = it_J + 1
    !
   enddo
   !
   print*, "Final eps = ", eps
   print*, "Max abs(p_new) = ", maxval(abs(p_new))
   !
   if(eps<=tol) then
     !
     print*, "Poisson's equation solved. Residual = ", eps," Iterations needed = ",it_J
     !
   else
     !
     print*, "ERROR: Poisson's equation not solved!"
     print*, "ABORTED!"
     stop
   endif
   !
   return
  end subroutine SolvePoisson
  !
  subroutine Project
   implicit none 
   real(rp), dimension(1:Nx, 1:Ny, 1:Nz) :: b
   !
   integer :: i, j, k
   !
   do k=1,Nz
    do j=1,Ny
     do i=1,Nx
        !
        div(i,j,k) = (u_new(i+1,j,k) - u_new(i,j,k))/dx + &
                     (v_new(i,j,k) - v_new(i,j-1,k))/dy + &
                     (w_new(i,j,k+1) - w_new(i,j,k))/dz
        b(i,j,k) = div(i,j,k)/dt_rk3  !Poisson's equation: Laplacian of P = b 
     enddo
    enddo
   enddo 
   !
   print*, "dt_rk3 = ", dt_rk3
   print*, "Max abs(b) = ", maxval(abs(b))
   !
   call SolvePoisson(b)
   !
   do k=1,Nz
    do j=1,Ny
     do i=1,Nx
        !
        u(i,j,k) = u_new(i,j,k) - & 
                   dt_rk3*(p_new(i,j,k)-p_new(i-1,j,k))/dx
        !
     enddo
    enddo
   enddo
   !
   do k=1,Nz
    do j=1,Ny-1
     do i=1,Nx
        !
        v(i,j,k) = v_new(i,j,k) - &
                   dt_rk3*(p_new(i,j+1,k)-p_new(i,j,k))/dy
        !
     enddo
    enddo
   enddo
   !
   do k=1,Nz
    do j=1,Ny
     do i=1,Nx
        !
        w(i,j,k) = w_new(i,j,k) - &
                   dt_rk3*(p_new(i,j,k)-p_new(i,j,k-1))/dz
        !
     enddo
    enddo
   enddo
   !
   return
  end subroutine Project
end module mod_poisson
