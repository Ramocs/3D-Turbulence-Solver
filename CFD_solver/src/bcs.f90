module mod_bcs
!     
   use mod_param, only: rp     
   use mod_param, only: Nx, Ny, Nz, flow_mode 
   use mod_param, only: dx, dy, dz
   use mod_param, only: BCK_u_e,BCK_u_w,BCK_u_n,BCK_u_s, BCK_u_f, BCK_u_b
   use mod_param, only: BCK_v_e,BCK_v_w,BCK_v_n,BCK_v_s, BCK_v_f, BCK_v_b
   use mod_param, only: BCK_w_e,BCK_w_w,BCK_w_n,BCK_w_s, BCK_w_f, BCK_w_b
   use mod_param, only: BCV_u_e,BCV_u_w,BCV_u_n,BCV_u_s, BCV_u_f, BCV_u_b
   use mod_param, only: BCV_v_e,BCV_v_w,BCV_v_n,BCV_v_s, BCV_v_f, BCV_v_b
   use mod_param, only: BCV_w_e,BCV_w_w,BCV_w_n,BCV_w_s, BCV_w_f, BCV_w_b
   use mod_param, only: BCK_p_e,BCK_p_w,BCK_p_n,BCK_p_s, BCK_p_f, BCK_p_b      
   use mod_param, only: BCV_p_e,BCV_p_w,BCV_p_n,BCV_p_s, BCV_p_f, BCV_p_b 
   !
   !
   !
   implicit none
   !
   private
   !
   public :: SetBCs
   public :: SetInflow
   public :: SetBcs_p
!
contains
!
    subroutine SetInflow(u_inflow)
        implicit none 
        real(rp), dimension(0:Ny+1), intent(out) :: u_inflow
        integer :: j
        real(rp) :: y
        !
        u_inflow = 0
        !
        if (flow_mode == 1) then
           do j = 0, Ny+1
            y = (real(j,rp)-0.5_rp) * dy
            !uncomment if you want to use this option 
            !u_inflow = (add equation)
            end do
        else if (flow_mode ==2) then 
             return
        else 
            print*, "Error: Wrong flow mode"
        end if
!
        return
    end subroutine SetInflow
!
    subroutine SetBCs(u, v, w)
        real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(inout) :: u
        real(rp), dimension(0:Nx+1, 0:Ny, 0:Nz+1), intent(inout) :: v
        real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(inout) :: w
        integer :: k 
        call SetBCs_x(u, BCK_u_e, BCK_u_w, BCK_u_n, BCK_u_s, BCK_u_f, BCK_u_b, BCV_u_e, BCV_u_w, BCV_u_n, BCV_u_s, BCV_u_f, BCV_u_b)
        call SetBCs_y(v, BCK_v_e, BCK_v_w, BCK_v_n, BCK_v_s, BCK_v_f, BCK_v_b, BCV_v_e, BCV_v_w, BCV_v_n, BCV_v_s, BCV_v_f, BCV_v_b)
        call SetBCs_z(w, BCK_w_e, BCK_w_w, BCK_w_n, BCK_w_s, BCK_w_f, BCK_w_b, BCV_w_e, BCV_w_w, BCV_w_n, BCV_w_s, BCV_w_f, BCV_w_b)
        !
        !uncomment this if x==0 is an inflow
        !do k = 0, Nz+1
        !  u(0,:,k) = u_inflow(:)
        !end do
        !
        return
    end subroutine SetBcs
!####################################################################################
    subroutine SetBCs_x(u, bke, bkw, bkn, bks, bkf, bkb, bve, bvw, bvn, bvs,bvf, bvb)
         implicit none 
         !
         real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(inout) :: u
         character(len=1), intent(in) :: bke, bkw, bkn, bks, bkf, bkb
         real(rp), intent(in) :: bve, bvw, bvn, bvs, bvf, bvb
         !intent(in) cause we only need to read the flags! intent(inout) to u cause we have to read and modify it. 
         if (bkw == 'P') then
            u(0,:,:) = u(Nx,:,:)
         else if (bkw == 'N') then 
             u(0,:,:) = u(1,:,:) - bvw*dx
         else if (bkw == 'D') then
             u(1,:,:) = bvw
             u(0,:,:) = u(2,:,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bke == 'P') then
            u(Nx+1,:,:) = u(1,:,:)
         else if (bke == 'N') then
            u(Nx+1,:,:) = u(Nx,:,:) + dx*bve
         else if (bke == 'D') then
            u(Nx+1,:,:) = bve
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkn == 'P') then 
             u(:,Ny+1,:) = u(:,1,:)
         else if (bkn == 'N') then
             u(:,Ny+1,:) = u(:,Ny,:) + dy*bvn
         else if (bkn == 'D') then 
             u(:,Ny+1,:) = 2.0_rp*bvn - u(:,Ny,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bks == 'P') then 
             u(:,0,:) = u(:,Ny,:)
         else if (bks == 'N') then 
             u(:,0,:) = u(:,1,:) - dy*bvs
         else if (bks == 'D') then
             u(:,0,:) = 2.0_rp*bvs - u(:,1,:)
         else 
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkf == 'P') then
            u(:,:,0) = u(:,:,Nz)
         else if (bkf == 'N') then 
            u(:,:,0) = u(:,:,1) - dz*bvf
         else if (bkf == 'D') then 
            u(:,:,0) = 2.0_rp*bvf - u(:,:,1)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkb == 'P') then 
            u(:,:,Nz+1) = u(:,:,1)
         else if (bkb == 'N') then
            u(:,:,Nz+1) = u(:,:,Nz) + dz*bvb
         else if (bkb == 'D') then 
            u(:,:,Nz+1) = 2.0_rp*bvb - u(:,:,Nz)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         return 
     end subroutine SetBCs_x
!####################################################################################
   subroutine SetBCs_y(v,  bke, bkw, bkn, bks, bkf, bkb, bve, bvw, bvn, bvs,bvf, bvb)
         implicit none 
         !
         real(rp), dimension(0:Nx+1, 0:Ny, 0:Nz+1), intent(inout) :: v
         character(len=1), intent(in) :: bke, bkw, bkn, bks, bkf, bkb
         real(rp), intent(in) :: bve, bvw, bvn, bvs, bvf, bvb
         !
          if (bkw == 'P') then
            v(0,:,:) = v(Nx,:,:)
         else if (bkw == 'N') then
             v(0,:,:) = v(1,:,:) - bvw*dx
         else if (bkw == 'D') then
             v(0,:,:) = 2.0_rp*bvw - v(1,:,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bke == 'P') then
            v(Nx+1,:,:) = v(1,:,:)
         else if (bke == 'N') then
            v(Nx+1,:,:) = v(Nx,:,:) + dx*bve
         else if (bke == 'D') then
            v(Nx+1,:,:) = 2.0_rp*bve - v(Nx,:,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkn == 'P') then
             v(:,Ny,:) = v(:,0,:)
         else if (bkn == 'N') then
             v(:,Ny,:) = v(:,Ny-1,:) + dy*bvn
         else if (bkn == 'D') then
             v(:,Ny,:) = bvn 
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bks == 'P') then
             v(:,0,:) = v(:,Ny,:)
         else if (bks == 'N') then
             v(:,0,:) = v(:,1,:) - dy*bvs
         else if (bks == 'D') then
             v(:,0,:) = bvs
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkf == 'P') then
            v(:,:,0) = v(:,:,Nz)
         else if (bkf == 'N') then
            v(:,:,0) = v(:,:,1) - dz*bvf
         else if (bkf == 'D') then
            v(:,:,0) = 2.0_rp*bvf - v(:,:,1)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkb == 'P') then
            v(:,:,Nz+1) = v(:,:,1)
         else if (bkb == 'N') then
            v(:,:,Nz+1) = v(:,:,Nz) + dz*bvb
         else if (bkb == 'D') then
            v(:,:,Nz+1) = 2.0_rp*bvb - v(:,:,Nz)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         return
    !     
    end subroutine SetBCs_y
!####################################################################################
    subroutine SetBCs_z(w,  bke, bkw, bkn, bks, bkf, bkb, bve, bvw, bvn, bvs,bvf, bvb)
          implicit none 
          !
         real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(inout) :: w
         character(len=1), intent(in) :: bke, bkw, bkn, bks, bkf, bkb
         real(rp), intent(in) :: bve, bvw, bvn, bvs, bvf, bvb
         !
          if (bkw == 'P') then
            w(0,:,:) = w(Nx,:,:)
         else if (bkw == 'N') then
             w(0,:,:) = w(1,:,:) - bvw*dx
         else if (bkw == 'D') then
             w(0,:,:) = 2.0_rp*bvw - w(1,:,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bke == 'P') then
            w(Nx+1,:,:) = w(1,:,:)
         else if (bke == 'N') then
            w(Nx+1,:,:) = w(Nx,:,:) + dx*bve
         else if (bke == 'D') then
            w(Nx+1,:,:) = 2.0_rp*bve - w(Nx,:,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkn == 'P') then
             w(:,Ny+1,:) = w(:,1,:)
         else if (bkn == 'N') then
             w(:,Ny+1,:) = w(:,Ny,:) + dy*bvn
         else if (bkn == 'D') then
             w(:,Ny+1,:) = 2.0_rp*bvn - w(:,Ny,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bks == 'P') then
             w(:,0,:) = w(:,Ny,:)
         else if (bks == 'N') then
             w(:,0,:) = w(:,1,:) - dy*bvs
         else if (bks == 'D') then
             w(:,0,:) = 2.0_rp*bvs - w(:,1,:)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkf == 'P') then
            w(:,:,0) = w(:,:,Nz)
         else if (bkf == 'N') then
            w(:,:,0) = w(:,:,1) - dz*bvf
         else if (bkf == 'D') then
            w(:,:,1) = bvf
            w(:,:,0) = w(:,:,2)
         else
             print *,"Error: Wrong BCs! Check the used character"
         end if
         !
         if (bkb == 'P') then
            w(:,:,Nz+1) = w(:,:,1)
         else if (bkb == 'N') then
            w(:,:,Nz+1) = w(:,:,Nz) + dz*bvb
         else if (bkb == 'D') then
            w(:,:,Nz+1) = bvb
         else
             print *,"Error: Wrong BCs! Check the used character"                    
         end if
         !
         return
         !
   end subroutine SetBCs_z
   !
   subroutine SetBCs_p(vec,bke,bkw,bks,bkn,bkf,bkb,bve,bvw,bvs,bvn,bvf,bvb)
   !
    implicit none
    !
    real(rp), dimension(0:Nx+1,0:Ny+1,0:Nz+1), intent(inout) :: vec
    character(len=1), intent(in) :: bke,bkw,bks,bkn,bkf,bkb
    real(rp), intent(in) :: bve,bvw,bvs,bvn,bvf,bvb
    !
    if (bkw == 'P') then
       !
       vec(0,:,:) = vec(Nx,:,:)
       !
    else if (bkw == 'D') then 
       !
       vec(0,:,:) = 2.0_rp*bvw - vec(1,:,:)
       !
    else if (bkw == 'N') then 
       !
       vec(0,:,:) = vec(1,:,:) - bvw*dx
       !
    endif
    !
    if (bke == 'P') then
       !
       vec(Nx+1,:,:) = vec(1,:,:)
       !
    else if (bke == 'D') then
       !
       vec(Nx+1,:,:) = 2.0_rp*bve - vec(Nx,:,:)
       !
    else if (bke == 'N') then
       !
       vec(Nx+1,:,:) = vec(Nx,:,:) + bve*dx
       !
    endif
    !
    if (bks == 'P') then
       !
       vec(:,0,:) = vec(:,Ny,:)
       !
    else if (bks == 'D') then
       !
       vec(:,0,:) = 2.0_rp*bvs - vec(:,1,:)
       !
    else if (bks == 'N') then
       !
       vec(:,0,:) = vec(:,1,:) - bvs*dy
       !
    endif
    !
    if (bkn == 'P') then
       !
       vec(:,Ny+1,:) = vec(:,1,:)
       !
    else if (bkn == 'D') then
       !
       vec(:,Ny+1,:) = 2.0_rp*bvn - vec(:,Ny,:)
       !
    else if (bkn == 'N') then
       !
       vec(:,Ny+1,:) = vec(:,Ny,:) + bvn*dy
       !
    endif
    !
    if (bkf == 'P') then
       !
       vec(:,:,0) = vec(:,:,Nz)
       !
    else if (bkf == 'D') then
       !
       vec(:,:,0) = 2.0_rp*bvf - vec(:,:,1)
       !
    else if (bkf == 'N') then
       !
       vec(:,:,0) = vec(:,:,1) - bvf*dz
       !
    endif
    !
    if (bkb == 'P') then
       !
       vec(:,:,Nz+1) = vec(:,:,1)
       !
    else if (bkb == 'D') then
       !
       vec(:,:,Nz+1) = 2.0_rp*bvb - vec(:,:,Nz)
       !
    else if (bkb == 'N') then
       !
       vec(:,:,Nz+1) = vec(:,:,Nz) + bvb*dz
       !
    endif
    !
   end subroutine SetBCs_p
   ! 
end module mod_bcs 
