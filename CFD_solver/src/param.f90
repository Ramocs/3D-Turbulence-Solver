module mod_param 
    !
    implicit none 
    !
    integer, parameter :: FLOW_INLET_OUTLET = 1
    integer, parameter :: FLOW_PERIODIC = 2
    !
    integer, parameter :: flow_mode = FLOW_PERIODIC
    !
    integer, parameter :: rp=8 !(4 or 8)
    integer, parameter :: Nx = 16, Ny = 16, Nz= 8
    real(rp), parameter :: Lx = 4.0_rp, Ly = 2.0_rp, Lz = 1.5_rp
    real(rp), parameter :: dx=Lx/real(Nx,rp), dy=Ly/real(Ny,rp), dz=Lz/real(Nz,rp), h=Ly/2.0_rp 
    real(rp), parameter :: nu=1.0e-3_rp, rho = 1.0_rp 
    real(rp), parameter :: pi=acos(-1.0_rp)
    real(rp), parameter :: Fx = 0.05_rp !Body Force
    !
    !boundary conditions:
    !N -> Neumann condition dPhi/dx = 0
    !D -> Dirichlet Phi = 0
    !P -> Periodic Phi(0) = Phi(N)
    !
    character(len=1),parameter :: BCK_u_w="P" ! BC kind west velocity u
    character(len=1),parameter :: BCK_u_e="P" ! BC kind est velocity u
    character(len=1),parameter :: BCK_u_n="D" ! BC kind north velocity u
    character(len=1),parameter :: BCK_u_s="D" ! BC kind south velocity u
    character(len=1),parameter :: BCK_u_f="P" ! BC kind front velocity u
    character(len=1),parameter :: BCK_u_b="P" ! BC kind back velocity u
    !
    character(len=1),parameter :: BCK_v_w="P" ! BC kind west velocity v
    character(len=1),parameter :: BCK_v_e="P" ! BC kind est velocity v
    character(len=1),parameter :: BCK_v_n="D" ! BC kind north velocity v
    character(len=1),parameter :: BCK_v_s="D" ! BC kind south velocity v
    character(len=1),parameter :: BCK_v_f="P" ! BC kind front velocity v
    character(len=1),parameter :: BCK_v_b="P" ! BC kind back velocity v
    !
    character(len=1),parameter :: BCK_w_w="P"
    character(len=1),parameter :: BCK_w_e="P"
    character(len=1),parameter :: BCK_w_n="D"
    character(len=1),parameter :: BCK_w_s="D"
    character(len=1),parameter :: BCK_w_f="P" ! BC kind front velocity w
    character(len=1),parameter :: BCK_w_b="P" ! BC kind back velocity w
    !
    character(len=1),parameter :: BCK_p_w="P" ! BC kind west pressure
    character(len=1),parameter :: BCK_p_e="P" ! BC kind est pressure
    character(len=1),parameter :: BCK_p_n="N" ! BC kind north pressure
    character(len=1),parameter :: BCK_p_s="N" ! BC kind south pressure
    character(len=1),parameter :: BCK_p_f="P" ! BC kind front pressure
    character(len=1),parameter :: BCK_p_b="P" ! BC kind back pressure
    !
    ! boundary condition values
    !
    real(rp),parameter :: BCV_u_w=0.0_rp ! BC value west velocity u
    real(rp),parameter :: BCV_u_e=0.0_rp ! BC value est velocity u
    real(rp),parameter :: BCV_u_n=0.0_rp ! BC value north velocity u
    real(rp),parameter :: BCV_u_s=0.0_rp ! BC value south velocity u
    real(rp),parameter :: BCV_u_f=0.0_rp
    real(rp),parameter :: BCV_u_b=0.0_rp
    !
    real(rp),parameter :: BCV_w_w=0.0_rp
    real(rp),parameter :: BCV_w_e=0.0_rp
    real(rp),parameter :: BCV_w_n=0.0_rp
    real(rp),parameter :: BCV_w_s=0.0_rp
    real(rp),parameter :: BCV_w_f=0.0_rp
    real(rp),parameter :: BCV_w_b=0.0_rp
    !
    real(rp),parameter :: BCV_v_w=0.0_rp ! BC value west velocity v
    real(rp),parameter :: BCV_v_e=0.0_rp ! BC value est velocity v
    real(rp),parameter :: BCV_v_n=0.0_rp ! BC value north velocity v
    real(rp),parameter :: BCV_v_s=0.0_rp ! BC value south velocity v
    real(rp),parameter :: BCV_v_f=0.0_rp
    real(rp),parameter :: BCV_v_b=0.0_rp
    !
    real(rp),parameter :: BCV_p_w=0.0_rp ! BC value west pressure
    real(rp),parameter :: BCV_p_e=0.0_rp ! BC value est pressure
    real(rp),parameter :: BCV_p_n=0.0_rp ! BC value north pressure
    real(rp),parameter :: BCV_p_s=0.0_rp ! BC value south pressure
    real(rp),parameter :: BCV_p_f=0.0_rp
    real(rp),parameter :: BCV_p_b=0.0_rp
    !
    public
    !
end module mod_param














