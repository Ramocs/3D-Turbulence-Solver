program SmallSolver
  !   ______     ____                  __________
  !  /_____ \   | __  \               /_________/
  !       / /   ||  \  \    ________      | |
  !       \ \   ||   | |   /_______/      | |
  !  _____/ /   ||__/  |                  | |
  ! /______/    |_____/                   |_|
  !                                        
  !
  use mod_bcs, only : SetInflow
  use mod_bcs, only : SetBCs
  !
  use mod_common, only : it, it_min, it_out, it_rk3, it_max
  use mod_common, only : u, v, w, p
  use mod_common, only : u_new, v_new, w_new, p_new
 !use mod_common, only :: u_inflow !uncomment if an inflow condition must be applied
  use mod_common, only : time, dt, dt_rk3
  use mod_common, only : InitFields
  !
  use mod_io, only : LoadOpts
  use mod_io, only : SaveVTK
  use mod_io, only : SaveFields
  use mod_io, only : LoadFields
  !
  use mod_rk, only : AdvanceRK3
  !
  use mod_param, only : rp
  use mod_param, only : Nx, Ny, Nz
  use mod_param, only : dx, dy, dz
  !
  use mod_poisson, only : Project
  !
  !
  implicit none 
  !
  character(len=128), parameter :: sep = "--------------------------------------------------------"
  logical :: OUTchk
  integer :: i, j, k
  real(rp) :: div, div_tot, div_max
  !
  !
  call LoadOpts
  !
  call InitFields
  !
  !call SetInflow(u_inflow)
  !
  call SetBCs(u,v,w)
  !
  it = it_min
  !
  time = 0.0_rp
  !
  if (it == 0) then
     !
     call SaveFields
     call SaveVTK
     !
   else
     !      
     call LoadFields
     !
   end if
   !
   print"(A)"
   print*, "--- Time Loop Started ---"
   print"(A)"
   print"(A)",trim(sep)//trim(sep)
   !
   do while (it < it_max)
      !
      it = it + 1
      !
      time = time + dt
      !
      OUTchk = mod(it, it_out)==0
      !
      print*, "It = ", it, "Time = ", time
      !
      call AdvanceRK3
      !
      div = 0.0_rp
      !
      div_tot = 0.0_rp
      div_max = 0.0_rp
      !
      do k = 1, Nz
        do j = 1, Ny
          do i = 1, Nx
            !
            div = (u(i+1,j,k)-u(i,j,k))/dx &
                + (v(i,j,k)-v(i,j-1,k))/dy &
                + (w(i,j,k+1)-w(i,j,k))/dz
            !
            div_max = max(abs(div), div_max)
            div_tot = div_tot + abs(div)
            !
          enddo
        enddo
      enddo
      !
      print*, "Total Residual divergence = ", div_tot
      print*, "Maximum Residual diveregence = ", div_max
      !
      if(OUTchk) print*
      if(OUTchk) call SaveVTK
      if(OUTchk) call SaveFields
      if(OUTchk) print*
      !
      print"(A)",trim(sep)//trim(sep)
      !
      enddo
      !
      print"(A)"
      print"(A)","END OF TIME LOOP."
      print"(A)"
      !
      stop
      !
end program SmallSolver
