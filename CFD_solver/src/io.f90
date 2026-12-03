module mod_io
  !
  use mod_common, only : it, it_min, it_max, it_out, it_rk3
  use mod_common, only : time, dt, dt_rk3
  use mod_common, only : rey
  use mod_common, only : u, v, w, p
  use mod_param, only : Nx, Ny, Nz, dx, dy, dz, rp
  !
  implicit none
  !
  integer :: file_id
  logical :: io_check
  character(512) :: io_path
  character(512) :: io_file
  character(32) :: fileres
  character(32),parameter :: fileres_1="fld_u_1234567.bin"
  character(32),parameter :: fileres_2="fld_v_1234567.bin"
  character(32),parameter :: fileres_3="fld_w_1234567.bin"
  character(32),parameter :: fileres_4="fld_p_1234567.bin"
  character(32),parameter :: fileres_5="fld_t_1234567.bin"
  character(32),parameter :: fileres_6="pview_1234567.vtk"
  !
  private
  !
  public :: LoadOpts
  public :: SaveFields
  public :: SaveVTK
  public :: LoadFields
  !
  contains
  !
  subroutine LoadOpts
    !
     implicit none 
     !
     open(unit=1, file="opt.dat")
     !
     read(1,*)  io_path
     read(1,*)  it_min
     read(1,*)  it_max
     read(1,*)  it_out
     read(1,*)  dt
     read(1,*)  rey
     !
     close(unit=1)
     !
     return
   !
  end subroutine LoadOpts
  !
  subroutine SaveFields
    !
     implicit none
    !
     fileres = fileres_1
    !
     call PrintStep(it)
     call PrintPath
    !
     print*, 'Writing' //trim(io_file)
    !
     open(newunit=file_id, file=io_file, form="unformatted", &
     status="replace", access="stream")
     write(file_id) u(0:Nx+1,0:Ny+1, 0:Nz+1)
     close(file_id)
    !
     print*, 'Writing Complete'
    !
     fileres = fileres_2
     call PrintStep(it)
     call PrintPath
    !
     print*, 'Writing' //trim(io_file)
    !
     open(newunit=file_id, file=io_file, form="unformatted", & 
          status= "replace", access= "stream")
     write(file_id) v(0:Nx+1, 0:Ny, 0:Nz+1)
     close(file_id)
    !
     print*, 'Writing Complete'
    !
     fileres = fileres_3
    !
     call PrintStep(it)
     call PrintPath
    !
     print*, 'Writing' //trim(io_file)
    !
     open(newunit=file_id, file=io_file, form="unformatted", &
          status="replace", access="stream")
     write(file_id) w(0:Nx+1, 0:Ny+1, 0:Nz+1)
     close(file_id)
    !
     print*, 'Writing Complete'
    !
     fileres = fileres_4
    !
     call PrintStep(it)
     call PrintPath
    !
     print*, 'Writing' //trim(io_file)
    !
     open(newunit=file_id, file=io_file, form="unformatted", &
             status="replace", access="stream")
     write(file_id) p(0:Nx-1, 0:Ny-1, 0:Nz-1)
     close(file_id)
    !
     print*, 'Writing Complete'
    !
     fileres = fileres_5
    !
     call PrintStep(it)
     call PrintPath
    !
     print*, 'Writing' //trim(io_file)
    !
     open(newunit=file_id, file=io_file, form="unformatted", &
           status="replace", access="stream")
     write(file_id) time
     close(file_id)
    !
     print*, 'Writing Complete' 
   !
  end subroutine SaveFields
  !
  subroutine PrintStep(it)
     implicit none 
     integer, intent(in) :: it
     write(fileres(7:13),1) it !sostituisce con l'iterazione corrente i caratteri che vanno dalla posizione 7 alla 13
     1 format(1I7.7)     !I = formato intero, 7  larghezza di sette caratteri, .7 = almeno sette cifre, riempiendo con zeri a
     !sinistra
     return
  end subroutine PrintStep
!
  subroutine PrintPath
     implicit none   
     io_file = trim(io_path)//trim(fileres)  !trim deletes the final spaces
     ! // concatenates the two strings: it merges them together
     return
  end subroutine PrintPath
!
! 
  subroutine LoadFields
    implicit none
    !
    ! Load u
    fileres = fileres_1
    call PrintStep(it)
    call PrintPath
    !
    print "(A)", "Reading "//trim(io_file)
    !
    inquire(file=io_file, exist=io_check)
    !
    if (io_check) then
       open(newunit=file_id, file=io_file, form="unformatted", &
            action="read", access="stream")
       read(file_id) u(0:Nx+1, 0:Ny+1, 0:Nz+1)
       close(file_id)
       print "(A)", "Reading completed."
    else
       print "(A)", "ERROR: File "//trim(io_file)//" not found."
       print "(A)", "ABORTED!"
       stop
    endif
    !
    ! Load v
    fileres = fileres_2
    call PrintStep(it)
    call PrintPath
    !
    print "(A)", "Reading "//trim(io_file)
    !
    inquire(file=io_file, exist=io_check)
    !
    if (io_check) then
        open(newunit=file_id, file=io_file, form="unformatted", &
             action="read", access="stream")
        read(file_id) v(0:Nx+1, 0:Ny, 0:Nz+1)
        close(file_id)
        print "(A)", "Reading completed."
    else
        print "(A)", "ERROR: File "//trim(io_file)//" not found."
        print "(A)", "ABORTED!"
        stop
    endif
    !
    ! Load w
    fileres = fileres_3
    call PrintStep(it)
    call PrintPath
    !
    print "(A)", "Reading "//trim(io_file)
    !
    inquire(file=io_file, exist=io_check)
    !
    if (io_check) then
        open(newunit=file_id, file=io_file, form="unformatted", &
             action="read", access="stream")
        read(file_id) w(0:Nx+1, 0:Ny+1, 0:Nz+1)
        close(file_id)
        print "(A)", "Reading completed."
    else
        print "(A)", "ERROR: File "//trim(io_file)//" not found."
        print "(A)", "ABORTED!"
        stop
    endif
    !
    !Load p
    fileres = fileres_4
    call PrintStep(it)
    call PrintPath
    !
    print "(A)", "Reading "//trim(io_file)
    !
    inquire(file=io_file, exist=io_check)
    !
    if (io_check) then
         open(newunit=file_id, file=io_file, form="unformatted", &
              action="read", access="stream")
         read(file_id) p(0:Nx-1, 0:Ny-1, 0:Nz-1)
         close(file_id)
         print "(A)", "Reading completed."
    else
         print "(A)", "ERROR: File "//trim(io_file)//" not found."
         print "(A)", "ABORTED!"
         stop
    endif
    !
    ! Load time
    fileres = fileres_5
    call PrintStep(it)
    call PrintPath
    !
    print "(A)", "Reading "//trim(io_file)
    !
    inquire(file=io_file, exist=io_check)
    !
    if (io_check) then
        open(newunit=file_id, file=io_file, form="unformatted", &
             action="read", access="stream")
        read(file_id) time
        close(file_id)
        print "(A)", "Reading completed."
    else
        print "(A)", "ERROR: File "//trim(io_file)//" not found."
        print "(A)", "ABORTED!"
        stop
    endif
    !
    return
  end subroutine LoadFields
!
!
  subroutine SaveVTK()
     implicit none
     integer :: itot, jtot, ktot
     character(len=1), parameter :: newline = char(10)
     integer :: io_status
     character(len=100) :: s_buffer
     !
     itot = Nx+1
     jtot = Ny+1
     ktot = Nz+1
     !
     file_id = 10
     !
     fileres = fileres_6
     !
     call PrintStep(it)
     call PrintPath
     !
     print "(A)", "Writing"//trim(io_file)
     !
     open(   unit = file_id      ,&
           & file = io_file      ,& !path and name of the file that we will open
           & form = "unformatted",&
           & access = "stream"   ,&
           & action = "write"    ,&
           & iostat = io_status  ,& !returns a code that indicates if the file opening has been successful
           & convert = "big_endian")
     !
     if (io_status /= 0) then
        print "(A, 1I8)", "ERROR, Writing process exiting with:", io_status
        stop
     endif 
     !
     write(unit=file_id, iostat=io_status) "# vtk Datafile Version 3.0" // newline
     write(unit=file_id, iostat=io_status) "3D CFD Simulation" // newline
     write(unit=file_id, iostat=io_status) "BINARY" // newline
     write(unit=file_id, iostat=io_status) "DATASET STRUCTURED_POINTS" // newline 
     !
     write(s_buffer, FMT = "(A, 3I12)", iostat=io_status) "DIMENSIONS", itot,jtot,ktot
     write(unit=file_id, iostat=io_status) trim(s_buffer) // newline
     write(s_buffer, FMT = "(A, 3E14.6E2)", iostat=io_status) "ORIGIN", 0.0_rp, 0.0_rp, 0.0_rp
     write(unit=file_id, iostat=io_status) trim(s_buffer) // newline
     write(s_buffer, FMT = "(A, 3E14.6E2)", iostat= io_status) "SPACING", dx,dy ,dz
     write(unit=file_id, iostat=io_status) trim(s_buffer) // newline
    !
     write(unit=file_id, iostat=io_status) newline 
     write(s_buffer, FMT = "(A,I12)", iostat=io_status) "CELL_DATA", Nx*Ny*Nz
     write(unit=file_id, iostat=io_status) trim(s_buffer) // newline
    !
     call vectorVTK(file_id, "Velocity", u,v,w)
     call scalarVTK(file_id, "Pressure", p)
    !
     close(file_id)
    !
     print *, "Writing Completed."
    !
     return
  end subroutine SaveVTK
!
!
  subroutine scalarVTK(file_id,var_name,var)  !this subroutine writes the pressure (scalar) field
    implicit none
    real(rp),dimension(0:Nx-1,0:Ny-1, 0:Nz-1),intent(in) :: var
    integer,intent(in) :: file_id
    character(len=*),intent(in) :: var_name
    !
    character(len=1),parameter :: newline=char(10)
    character(len=100) :: s_buffer
    integer :: io_status
    integer :: i,j,k
    !
    write(s_buffer,FMT="(A,I12)",iostat=io_status) "SCALARS "//trim(var_name)//" double", 1
    write(unit=file_id,iostat=io_status) trim(s_buffer)//newline
    write(unit=file_id,iostat=io_status) "LOOKUP_TABLE default"//newline
    !
    do k=0,Nz-1
      do j=0,Ny-1
        do i=0,Nx-1
        !
         write(unit = file_id, iostat = io_status) var(i,j,k)
        !
        enddo
      enddo
    enddo
    !
    write(unit=file_id, iostat=io_status) newline
    !
    return
  end subroutine scalarVTK
!
  subroutine vectorVTK(file_id,vec_name, vec_x, vec_y, vec_z) !subroutine that writes the velocity field components 
    implicit none 
    real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(in) :: vec_x
    real(rp), dimension(0:Nx+1, 0:Ny,   0:Nz+1), intent(in) :: vec_y
    real(rp), dimension(0:Nx+1, 0:Ny+1, 0:Nz+1), intent(in) :: vec_z
    real(rp) :: uc, vc, wc
    integer, intent(in) :: file_id
    character(len=*), intent(in) :: vec_name 
    !
    character(len=1), parameter :: newline=char(10)
    character(len=100) :: s_buffer
    integer :: io_status
    integer :: i,j,k
    !
    write(s_buffer, FMT="(A,I12)",iostat=io_status) "VECTORS " //trim(vec_name)//" double"
    write(unit=file_id, iostat=io_status) trim(s_buffer)//newline
    !
    do k=0, Nz-1
      do j=0, Ny-1
        do i=0, Nx-1
           !
           !VTK cell (i,j,k) (0-based) is the solver cell (i+1,j+1,k+1) (1-based, same as p(i,j,k)):
           !u(i) is its west face, v(j) its north face, w(k) its front face
           uc = (vec_x(i+1,j+1,k+1)+vec_x(i+2,j+1,k+1))/2.0_rp
           vc = (vec_y(i+1,j  ,k+1)+vec_y(i+1,j+1,k+1))/2.0_rp
           wc = (vec_z(i+1,j+1,k+1)+vec_z(i+1,j+1,k+2))/2.0_rp
           write(unit = file_id, iostat = io_status) uc, vc, wc
           !
        enddo
      enddo
    enddo
    !
    write(unit=file_id, iostat=io_status) newline
    !
  end subroutine vectorVTK
  !
end module mod_io
