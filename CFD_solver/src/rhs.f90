module mod_rhs
  !
  use mod_common, only : rey
  use mod_common, only : u, v, w, p
  use mod_param, only  : Nx, Ny, Nz
  use mod_param, only  : dx, dy, dz, rp
  use mod_param, only  : Fx
  use mod_param, only  : BCK_p_e,BCK_p_w,BCK_p_s,BCK_p_n,BCK_p_b,BCK_p_f
  use mod_param, only  : BCV_p_e,BCV_p_w,BCV_p_s,BCV_p_n,BCV_p_b,BCV_p_f
  use mod_bcs,   only  : SetBCs_p
  !
  public :: ComputeRHSDiff
  public :: ComputeRHSPressure
  !
  contains
  !
  subroutine ComputeRHSDiff(RHS_u, RHS_v, RHS_w)
    implicit none 
    real(rp), dimension(1:Nx, 1:Ny, 1:Nz), intent(out) :: RHS_u
    real(rp), dimension(1:Nx, 1:Ny-1, 1:Nz), intent(out) :: RHS_v
    real(rp), dimension(1:Nx, 1:Ny, 1:Nz), intent(out) :: RHS_w
    integer :: i, j, k
    real(rp) :: duudx, duvdy, duwdz
    real(rp) :: d2udx2, d2udy2, d2udz2
    real(rp) :: dvudx, dvvdy, dvwdz
    real(rp) :: d2vdx2, d2vdy2, d2vdz2
    real(rp) :: dwudx, dwvdy, dwwdz
    real(rp) :: d2wdx2, d2wdy2, d2wdz2
    real(rp) :: conv_u, conv_v, conv_w
    real(rp) :: diff_u, diff_v, diff_w
    real(rp), dimension(1:Nx+1, 1:Ny-1, 1:Nz) :: f1_v
    real(rp), dimension(1:Nx, 1:Ny-1, 1:Nz+1) :: f2_v
    real(rp), dimension(1:Nx, 1:Ny+1, 1:Nz) :: f1_u
    real(rp), dimension(1:Nx, 1:Ny, 1:Nz+1) :: f2_u
    real(rp), dimension(1:Nx+1, 1:Ny, 1:Nz):: f1_w
    real(rp), dimension(1:Nx, 1:Ny+1, 1:Nz) :: f2_w
    !fn variables contain the mixed terms of the advection term
    !
    !do cycles separated cause v has different dimensions due to the staggered grid
    !
    f1_v = 0.5_rp*(u(1:Nx+1, 1:Ny-1, 1:Nz)+u(1:Nx+1,2:Ny,1:Nz)) * &
           0.5_rp*(v(0:Nx, 1:Ny-1, 1:Nz)+v(1:Nx+1, 1:Ny-1, 1:Nz))
    !
    f2_v = 0.5_rp*(w(1:Nx, 1:Ny-1, 1:Nz+1)+w(1:Nx, 2:Ny, 1:Nz+1)) * &
           0.5_rp*(v(1:Nx, 1:Ny-1, 0:Nz)+v(1:Nx, 1:Ny-1, 1:Nz+1))
    !
    do k=1,Nz
      do j=1,Ny-1
         do i=1,Nx            
           
            dvudx = (f1_v(i+1,j,k)-f1_v(i,j,k))/dx 
            !
            dvwdz = (f2_v(i,j,k+1)-f2_v(i,j,k))/dz
            !
            dvvdy = ( (0.5_rp*(v(i,j,k)+v(i,j+1,k)))**2 - &
                    (0.5_rp*(v(i,j-1,k)+v(i,j,k)))**2 ) / dy
            !
            conv_v = dvudx + dvvdy + dvwdz
            !
            !diff_v = d2vdx2 + d2vdy2 + d2vdz2 (arrays declared, they can be used for a more clean version instead of the single
            !term diff_*
            diff_v = (v(i+1,j,k) - 2.0_rp*v(i,j,k) + v(i-1,j,k))/dx**2 + &
                     (v(i,j+1,k) - 2.0_rp*v(i,j,k) + v(i,j-1,k))/dy**2 + &
                     (v(i,j,k+1) - 2.0_rp*v(i,j,k) + v(i,j,k-1))/dz**2
            !
            RHS_v(i,j,k) = -conv_v + (1.0_rp/rey)*diff_v
         enddo
      enddo
    enddo
    !
    f1_u = 0.5_rp*(u(1:Nx, 0:Ny, 1:Nz)+u(1:Nx, 1:Ny+1, 1:Nz)) * &
           0.5_rp*(v(0:Nx-1, 0:Ny, 1:Nz)+v(1:Nx, 0:Ny, 1:Nz))
    !
    f2_u = 0.5_rp*(u(1:Nx, 1:Ny, 0:Nz)+u(1:Nx,1:Ny,1:Nz+1)) * &
           0.5_rp*(w(0:Nx-1, 1:Ny, 1:Nz+1)+w(1:Nx,1:Ny,1:Nz+1))
    !
    f1_w = 0.5_rp*(u(1:Nx+1, 1:Ny, 0:Nz-1)+u(1:Nx+1,1:Ny,1:Nz)) * &
           0.5_rp*(w(0:Nx, 1:Ny, 1:Nz)+w(1:Nx+1, 1:Ny, 1:Nz))
    !
    f2_w = 0.5_rp*(v(1:Nx, 0:Ny,0:Nz-1)+v(1:Nx, 0:Ny, 1:Nz)) * &
           0.5_rp*(w(1:Nx, 0:Ny, 1:Nz)+w(1:Nx,1:Ny+1,1:Nz))
    ! 
    do k=1,Nz
      do j=1,Ny
        do i=1,Nx
          
           duvdy = (f1_u(i,j+1,k) - f1_u(i,j,k))/dy
           !
           duwdz = (f2_u(i,j,k+1) - f2_u(i,j,k))/dz
           !
           duudx = ((0.5_rp*(u(i,j,k)+u(i+1,j,k)))**2 - &
                    (0.5_rp*(u(i-1,j,k)+u(i,j,k)))**2 ) / dx
           !
           conv_u = duvdy + duwdz + duudx
           !
           !diff_u = d2udx2 + d2udy2 + d2udz2
           diff_u = (u(i+1,j,k) - 2.0_rp*u(i,j,k) + u(i-1,j,k))/dx**2 + &
                     (u(i,j+1,k) - 2.0_rp*u(i,j,k) + u(i,j-1,k))/dy**2 + &
                     (u(i,j,k+1) - 2.0_rp*u(i,j,k) + u(i,j,k-1))/dz**2
           !
           RHS_u(i,j,k) = -conv_u + (1.0_rp/rey)*diff_u + Fx
           !
           dwudx = (f1_w(i+1,j,k) - f1_w(i,j,k))/dx
           !
           dwvdy = (f2_w(i,j+1,k) - f2_w(i,j,k))/dy
           !
           dwwdz = ((0.5_rp*(w(i,j,k)+w(i,j,k+1)))**2 - &
                    (0.5_rp*(w(i,j,k-1)+w(i,j,k)))**2)/dz
           !
           conv_w = dwudx + dwvdy + dwwdz
           !
           !diff_w = d2wdx2 + d2wdy2 + d2wdz2
           diff_w = (w(i+1,j,k) - 2.0_rp*w(i,j,k) + w(i-1,j,k))/dx**2 + &
                     (w(i,j+1,k) - 2.0_rp*w(i,j,k) + w(i,j-1,k))/dy**2 + &
                     (w(i,j,k+1) - 2.0_rp*w(i,j,k) + w(i,j,k-1))/dz**2
           !
           RHS_w(i,j,k) = -conv_w + (1.0_rp/rey)*diff_w
        enddo
      enddo
    enddo
   return
  end subroutine ComputeRHSDiff
  !
  subroutine ComputeRHSPressure(RHS_u, RHS_v, RHS_w)
   implicit none 
   real(rp), dimension(1:Nx, 1:Ny, 1:Nz), intent(out) :: RHS_u
   real(rp), dimension(1:Nx, 1:Ny-1, 1:Nz), intent(out) :: RHS_v
   real(rp), dimension(1:Nx, 1:Ny, 1:Nz), intent(out) :: RHS_w
   !
   integer :: i, j ,k
   !p is stored on 0:Nx-1,... (cell (i,j,k) <-> p(i-1,j-1,k-1)) and has no ghost cells: 
   !it is copied in a padded array with the same layout of p_new, so that the gradient 
   !is the exact adjoint of the divergence used in Project:
   !u(i) -> between cells i-1 and i,  v(j) -> between cells j and j+1,  w(k) -> between cells k-1 and k
   real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1) :: pg
   !
   pg = 0.0_rp
   pg(1:Nx,1:Ny,1:Nz) = p(0:Nx-1,0:Ny-1,0:Nz-1)
   !
   call SetBCs_p(pg,BCK_p_e,BCK_p_w,BCK_p_s,BCK_p_n,BCK_p_f,BCK_p_b,BCV_p_e,BCV_p_w,BCV_p_s,BCV_p_n,BCV_p_f,BCV_p_b)
   !
   do k=1,Nz
     do j=1,Ny-1
       do i=1, Nx
          
           RHS_v(i,j,k) = -(pg(i,j+1,k)-pg(i,j,k))/dy
       
       enddo
     enddo
    enddo
    !
    do k=1,Nz
      do j=1,Ny
         do i=1,Nx
            
           RHS_u(i,j,k) = -(pg(i,j,k)-pg(i-1,j,k))/dx
           RHS_w(i,j,k) = -(pg(i,j,k)-pg(i,j,k-1))/dz
         
         enddo
       enddo
     enddo
    return
  end subroutine ComputeRHSPressure   
!
end module mod_rhs
