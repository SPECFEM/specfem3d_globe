!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                        Princeton University, USA
!                and CNRS / University of Marseille, France
!                 (there are currently many more authors!)
! (c) Princeton University and CNRS / University of Marseille, April 2014
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
!=====================================================================


!-------------------------------------------------------------------------------------------------
!
! smooth ETOPO5 topography module
!
! used for SEMUCB Berkeley model
!
!-------------------------------------------------------------------------------------------------

module smooth_etopo5_par

  use constants, only: PATHNAME_TOPO_FILE_BERKELEY, &
    NX_BATHY_BERKELEY,NY_BATHY_BERKELEY, &
    RESOLUTION_TOPO_FILE_BERKELEY

  implicit none

  public :: read_etopo5_filtre
  public :: get_etopo5_filtre

  private

  ! unused
  !integer, parameter ::  NBT_TOPO5 = 2160, NBP_TOPO5 = 4320, INITR_TOPO5 = 12
  !integer, dimension(:,:), allocatable :: topo_start

  ! values taken from constants.h
  integer, parameter :: NBT = NY_BATHY_BERKELEY - 1  ! 181 - 1 == 180 to match gauss_filtre
  integer, parameter :: NBP = NX_BATHY_BERKELEY      ! 360

  ! resolution
  ! given in minutes -> 1/60 to get resolution in degrees
  ! default:
  !   RESOLUTION_TOPO_FILE_BERKELEY == 60 -> INITR = int( 1.0 / ( 60 / 60.0) ) == 1
  ! or finer example: (would need NX/NY_BATHY adapted also)
  !   RESOLUTION_TOPO_FILE_BERKELEY == 30 -> INITR = int( 1.0 / ( 30 / 60.0) ) == 2
  integer, parameter :: INITR = int(1.0 / (RESOLUTION_TOPO_FILE_BERKELEY / 60.0)) ! resolution

contains

  subroutine read_etopo5_filtre(ibathy_topo)

  implicit none

  integer, dimension(NX_BATHY_BERKELEY,NY_BATHY_BERKELEY),intent(inout) :: ibathy_topo
  ! local parameters
  real :: dr
  integer :: i,j,ier
  integer :: num_phi,num_theta,ires

  open(52,file=trim(PATHNAME_TOPO_FILE_BERKELEY),status='old',action='read',iostat=ier)
  if (ier /= 0) then
    print *,'Error opening topography file: ',trim(PATHNAME_TOPO_FILE_BERKELEY)
    stop 'Error opening topography file for Berkeley smooth etopo5 data'
  endif

  ! format: #NBP (number of longitudes Phi) #NBT (number of colatitudes Theta) #dr (resolution)
  read(52,*) num_phi,num_theta,dr

  ! safety checks
  if (dr > 1.) STOP 'read_topo_filtre: dr must be <= 1'

  ires = int(1./dr)

  if (num_phi /= NBP) then
    print *,'Error: mismatch in topo file: ',trim(PATHNAME_TOPO_FILE_BERKELEY)
    print *,'       num_phi = ',num_phi,' should be NX_BATHY ',NBP,'(see constants.h)'
    stop 'Mismatch NX_BATHY_BERKELEY for Berkeley topo file'
  endif

  if (num_theta /= NBT + 1) then
    print *,'Error: mismatch in topo file: ',trim(PATHNAME_TOPO_FILE_BERKELEY)
    print *,'       num_theta = ',num_theta,' should be NY_BATHY ',NBT + 1,'(see constants.h)'
    stop 'Mismatch NY_BATHY_BERKELEY for Berkeley topo file'
  endif

  if (INITR /= ires) then
    print *,'Error: mismatch in topo file: ',trim(PATHNAME_TOPO_FILE_BERKELEY)
    print *,'       dr = ',dr,' with ires = ',ires,' should be 1/(RESOLUTION_TOPO_FILE/60) ',INITR,'(see constants.h)'
    stop 'Mismatch RESOLUTION_TOPO_FILE_BERKELEY for Berkeley topo file'
  endif

  ! will use ibathy_topo array
  !allocate(topo_start(NBP,NBT))

  !NBT parameter has already -1 taken into account
  !NBT = NBT-1 !pour etre coherent avec gauss_filtre & load_etopo5_dos (181-1=180)

  do i = 1,NBT + 1  ! latitudes
    do j = 1,NBP    ! longitudes
      read(52,'(i5)') ibathy_topo(j,i) !topo_start(j,i)
    enddo
  enddo

  close(52)

  end subroutine read_etopo5_filtre

  !-----------------------------------------------------------------

  double precision function get_etopo5_filtre(xlat,xlon,ibathy_topo)

  implicit none
  double precision,intent(in):: xlat,xlon  ! location latitude/longitude (in degree)
  integer, dimension(NX_BATHY_BERKELEY,NY_BATHY_BERKELEY),intent(in) :: ibathy_topo

  ! local parameters
  double precision :: value
  double precision :: colat,lon

  ! colatitude/longitude
  colat = 90.d0 - xlat         ! range [0,180]
  lon = xlon

  ! puts lon in range [-180,180]
  if (lon < -180.d0) lon = lon + 360.d0
  if (lon > 180.d0) lon = lon - 360.d0

  ! filtered topo value
  value = gauss_filtre(ibathy_topo,colat,lon)

  ! return value
  get_etopo5_filtre = value

  end function get_etopo5_filtre

  !-----------------------------------------------------------------

  double precision function gauss_filtre(tin,colat,lon)

  use constants, only: USE_OLD_VERSION_FORMAT

  implicit none
  integer, dimension(NX_BATHY_BERKELEY,NY_BATHY_BERKELEY),intent(in)  :: tin
  double precision, intent(in) :: colat,lon

  ! local parameters
  real :: t,p,thetar,phir
  real :: tmp,tmpnorm,int_val
  integer :: i,ii,j,jj

  real, parameter :: pi = 3.141592653589793, deg2rad = pi / 180.0
  integer, parameter :: LARG = 2

  real, parameter :: drfiltre = 2.e0

  ! converts to real values
  t = sngl(colat)
  p = sngl(lon)

  tmp = 0.0
  tmpnorm = 0.0

  do i = 1,int(LARG * drfiltre * INITR + 1)
    do j = 1,int(LARG * drfiltre * INITR + 1)
      call get_indexloc(p,t,i,j,drfiltre,LARG,ii,jj,phir,thetar)

      int_val = cos_cylindre(t,p,drfiltre,thetar,phir) * (1./real(INITR))**2 * sin(thetar * deg2rad)

      tmp = tmp + tin(ii,jj) * int_val
      tmpnorm = tmpnorm + int_val
    enddo
  enddo

  gauss_filtre = dble(tmp / tmpnorm)

  ! old version uses integer for elevation values from gauss_filtre() routine
  if (USE_OLD_VERSION_FORMAT) then
    ! convert elevation to integer value before returning as a real/double number
    gauss_filtre = dble(int(gauss_filtre))
  endif

  end function gauss_filtre

  !----------------------------------------------------------------------

  real function cos_cylindre(t0_,p0_,d0_,theta_,phi_)

  implicit none
  real, intent(in) :: t0_,p0_,d0_,theta_,phi_
  ! local parameters
  real :: t0,p0,d0,theta,phi,d_ang
  real :: d_arg_clean
  real, parameter :: pi = 3.141592653589793e0, deg2rad = pi / 180.e0

  t0 = t0_ * deg2rad
  p0 = p0_ * deg2rad
  theta = theta_ * deg2rad
  phi = phi_ * deg2rad
  d0 = d0_ * deg2rad

  !distance angulaire au centre du cylindre:
  !d_ang=acos(cos(theta)*cos(t0)+sin(theta)*sin(t0)*cos(phi-p0))
  d_arg_clean = min( 1.e0, max( 0.e0, real( cos(theta) * cos(t0) + sin(theta) * sin(t0) * cos(phi-p0) ) ) )
  d_ang       = acos( d_arg_clean )

  if (d_ang > d0) then
     cos_cylindre = 0.e0
  else
     cos_cylindre = 0.5e0 * (1.e0 + cos(pi * d_ang/d0))
  endif

  end function cos_cylindre

  !-----------------------------------------------------------------

  subroutine get_indexloc(phi,theta,i,j,dr,LARG,ii,jj,phir,thetar)

  implicit none
  real, intent(in) :: theta,phi,dr
  integer, intent(in) :: i,j,LARG
  real, intent(out) :: thetar,phir
  integer, intent(out) :: ii,jj
  ! local parameters
  real :: t,p
  real, parameter :: eps = 1.e-8

  ! longitude (p) / colatitude (t)
  ! offset of window point (i,j) from the window centre, converted from grid points to degrees (INITR = grid points per degree)
  p = phi + (i - 1 - (LARG * dr * INITR)/2) / real(INITR)
  t = theta + (j - 1 - (LARG * dr * INITR)/2) / real(INITR)

  ! longitude in range [0,360]
  if (p < 0.e0 - eps) p = p + 360.e0
  if (p >= 360.e0 - eps) p = p - 360.e0

  ! colatitude in range [0,180]
  ! original:
  ! this flips to the opposite pole if the window moves over a pole
  !if (t > 180.e0 - eps) then
  !   t = t - 180.e0
  !   p = 360.e0 - p
  !else if (t < 0.e0 - eps) then
  !   t = 180.e0 + t
  !   p = 360.e0 - p
  !endif
  !
  ! new:
  ! in case window runs past a pole, this reflects colatitude back into [0,180] and moves to the opposite meridian (+180 deg)
  if (t > 180.e0) then
     t = 360.e0 - t
     p = p + 180.e0
  else if (t < 0.e0) then
     t = -t
     p = p + 180.e0
  endif

  ! makes sure longitude stays in range [0,360)
  if (p < 0.e0 - eps) p = p + 360.e0
  if (p >= 360.e0 - eps) p = p - 360.e0

  ! gets nearest grid point
  ! column index
  ! original:
  ! clamps to [1,NBP]
  !ii = nint(p * INITR) + 1
  !if (ii < 1) ii = 1
  !if (ii > NBP) ii = NBP
  ! new:
  ! column index NBP+1 (p close to 360 deg) wraps around to column 1 instead of being clamped to NBP, so the
  ! longitude seam is periodic
  ii = mod(nint(p * INITR), NBP) + 1

  ! row index
  jj = nint(t * INITR) + 1

  if (jj < 1) jj = 1
  if (jj > NBT+1) jj = NBT+1

  thetar = t
  phir = p

  end subroutine get_indexloc

  !-----------------------------------------------------------------

! not used ...
!
!  integer function etopo_filtre(theta,phi)
!
!  !theta phi en radians
!  !dr en degre
!  !reponse en metre
!
!  implicit none
!  double precision :: theta,phi
!  real::t,p
!
!  t = theta / deg2rad
!  p = phi   / deg2rad
!
!  etopo_filtre = gauss_filtre(topo_start,t,p,drfiltre)
!
!  end function etopo_filtre
!

  !-----------------------------------------------------------------

! not used so far...

!  subroutine load_etopo5_dos()
!
!  !pour lire etopo5.dos.
!  !attention doit etre complier en little_endian et
!  !le recl unit doit etre le byte (et pas 4 bytes)
!
!  implicit none
!  integer(kind=2) :: val  ! 2-bytes / 16-bits
!  integer :: unit,i,j,k
!
!  unit = 11
!  k = 0
!  NBT = NBT_TOPO5
!  NBP = NBP_TOPO5
!  INITR = INITR_TOPO5
!  allocate(topo_start(NBP_TOPO5,NBT_TOPO5+1))
!
!  open(unit,file='ETOPO5.DOS',status='old',form='unformatted',access='direct',recl=2,iostat=ier)
!  if (ier /= 0) then
!    print *,'Error opening topography file: ','ETOPO5.DOS'
!    stop 'Error opening topography file ETOPO5.DOS'
!  endif
!
!  do i = 1,NBT ! 180*12
!    if (mod(i,100) == 0) print *,'Reading ETOPO5.DOS for i=',i ,' ...'
!
!    do j = 1,NBP ! 360*12
!      k = k+1
!      read(unit,rec=k,err=100) val
!      if (i == 1 .and. j == 1 .and. val /= -4290 ) STOP 'ETOPO5.DOS reading problem: use little_endian!'
!      topo_start(j,i) = val
!    enddo
!  enddo
!  topo_start(:,NBT+1) = 2810
!  close(unit)
!
!  return
!
!100 continue
!  print *,'premature end of file for ETOPO5.DOS'
!
!  end subroutine load_etopo5_dos

  !-----------------------------------------------------------------

! not used so far...

!  subroutine filtre_topo(tout,dr,NBTF,NBPF)
!
!  !dr: rayon du filtrage
!  !NBTF: nombre d'echantillons sur un meridien (de 0 a 180 + 1 echantillon)
!  !NBPF: nombre d'echantillons sur un parallele (de 0 a 360)
!
!  implicit none
!  integer , intent(in) :: NBTF,NBPF
!  real, intent(in) :: dr
!  integer, dimension(:,:), intent(out) :: tout
!  integer :: i,j
!  real :: theta,phi
!
!  do j = 1,NBTF
!    print *,'filtering ',j,' ...'
!
!    theta = real(j-1)*180/real(NBTF-1)
!    do i = 1,NBPF
!      phi = real(i-1)*360/real(NBPF)
!      tout(i,j) = gauss_filtre(topo_start,theta,phi,dr)
!    enddo
!  enddo
!
!  end subroutine filtre_topo

  !-----------------------------------------------------------------

! not used so far...
!
!  subroutine write_topo_filtre(unit,tin,dr,NBTF,NBPF)
!
!  implicit none
!  integer , intent(in) :: NBTF,NBPF,unit
!  real, intent(in) :: dr
!  integer, dimension(:,:), intent(in) :: tin
!  integer :: i,j
!
!  write(unit,*) NBPF,NBTF,dr
!  do i = 1,NBTF
!    do j = 1,NBPF
!      write(unit,'(i5)') tin(j,i)
!    enddo
!  enddo
!
!  end subroutine write_topo_filtre

end module smooth_etopo5_par


!--------------------------------------------------------------------------------------------------
! ETOPO
!
! Global Gridded Elevation Data
!
! by default (constants.h), it uses a smoothed ETOPO 4 dataset
!--------------------------------------------------------------------------------------------------

  subroutine model_topo_bathy_broadcast(ibathy_topo,LOCAL_PATH)

! standard routine to setup model

  use constants, only: myrank,MAX_STRING_LEN,IMAIN,GRAVITY_INTEGRALS, &
                       PLOT_PNM_IMAGE_TOPO_BATHY, &
                       PATHNAME_TOPO_FILE_BERKELEY

  use shared_parameters, only: NX_BATHY,NY_BATHY,PATHNAME_TOPO_FILE,RESOLUTION_TOPO_FILE

  ! for Berkeley topo
  use smooth_etopo5_par, only: read_etopo5_filtre

  implicit none

  ! bathymetry and topography: use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY) :: ibathy_topo
  character(len=MAX_STRING_LEN) :: LOCAL_PATH

  ! local parameters
  character(len=4) :: ending

  ! timer MPI
  double precision :: time1,tCPU
  double precision, external :: wtime

  ! gets topo file ending ('.bin' or '.dat')
  ending = ''
  if (len_trim(PATHNAME_TOPO_FILE) > 4) ending = PATHNAME_TOPO_FILE(len_trim(PATHNAME_TOPO_FILE)-3:len_trim(PATHNAME_TOPO_FILE))

  if (myrank == 0) then
    ! user output
    write(IMAIN,*)
    write(IMAIN,*) 'incorporating topography'
    write(IMAIN,*) '  topo file            : ',trim(PATHNAME_TOPO_FILE)
    write(IMAIN,*) '  resolution in minutes: ',sngl(RESOLUTION_TOPO_FILE)
    write(IMAIN,*)
    call flush_IMAIN()

    ! get MPI starting time
    time1 = wtime()

    ! read/save topo file on main proc
    if (PATHNAME_TOPO_FILE == PATHNAME_TOPO_FILE_BERKELEY) then
      ! Berkeley smooth topography
      call read_etopo5_filtre(ibathy_topo)
    else
      ! read/save *.dat/*.bin topo file on main proc
      if (ending == '.dat') then
        call read_topo_bathy_file_dat_text(ibathy_topo)
      else
        call read_topo_bathy_file(ibathy_topo)
      endif
    endif

    ! elapsed time
    tCPU = wtime() - time1

    ! user output
    write(IMAIN,*) '  topography/bathymetry: min/max = ',minval(ibathy_topo),maxval(ibathy_topo)
    write(IMAIN,*)
    write(IMAIN,*) '  Elapsed time for reading in seconds = ',sngl(tCPU)
    write(IMAIN,*)
    call flush_IMAIN()

    if (.not. GRAVITY_INTEGRALS) call save_topo_bathy_database(ibathy_topo,LOCAL_PATH)

    ! plots image
    if (PLOT_PNM_IMAGE_TOPO_BATHY) call plot_topo_bathy_pnm(ibathy_topo)
  endif

  ! broadcast the information read on the main node to all the nodes
  call bcast_all_i(ibathy_topo,NX_BATHY*NY_BATHY)

  end subroutine model_topo_bathy_broadcast

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_topo_bathy_file(ibathy_topo)

! reads topography and bathymetry file (given in binary format, name ending in *.bin)
!
! from Elliot, 2014:
!    This expects a file containing signed 16-bit integers, as generated
!    using the ascii2bin.py script in DATA/topo_bathy/. Byte swapping should
!    be handled automatically if necessary.

  use constants
  use shared_parameters, only: NX_BATHY,NY_BATHY,TOPO_MINIMUM,TOPO_MAXIMUM,PATHNAME_TOPO_FILE

  implicit none

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY) :: ibathy_topo

  ! local parameters
  integer(kind=8) :: filesize   ! 8-bytes / 64-bits
  integer(kind=2) :: ival       ! 2-bytes / 16-bits
  integer(kind=2),dimension(NX_BATHY) :: ival_array
  integer :: indx,itopo_x,itopo_y,itmp
  logical :: byteswap

  integer(kind=2) :: HEADER_IS_BYTE_SWAPPED
  data HEADER_IS_BYTE_SWAPPED/z'3412'/

  ! reads in topography values from file
  filesize = NX_BATHY * NY_BATHY * 2 + 2
  call open_file_abs_r(10, trim(PATHNAME_TOPO_FILE), len_trim(PATHNAME_TOPO_FILE), filesize)

  ! checks byte ordering
  !
  ! first entry in file is a byte marker
  ! (see file convert_etopo_files_from_specfem_ASCII_to_binary_.**.py in DATA/topo_bathy/ directory)
  indx = 1
  call read_abs(10, ival, 2, indx)
  byteswap = (ival == HEADER_IS_BYTE_SWAPPED)

  !debug
  !print *,'topo bathy: byteswap ',byteswap,ival

  ! reads in topography array
  if (byteswap) then
    ! swapping byte from little- to big-endian or vice verse
    do itopo_y = 1,NY_BATHY
      do itopo_x = 1,NX_BATHY
        indx = indx + 1
        call read_abs(10, ival, 2, indx)

        ! note: ibm's xlf compiler warns about ishftc() with integer(2) input. ival should have type integer.
        !       other compilers would use iishift for integer(2) types.
        !ival = ishftc(ival, 8, 16)
        ! work-around
        itmp = ival
        ival = int(ishftc(itmp, 8, 16),kind=2)

        ! stores in array
        ibathy_topo(itopo_x,itopo_y) = ival

        ! checks values
        if (ival < TOPO_MINIMUM .or. ival > TOPO_MAXIMUM) then
          print *,'Error read topo_bathy: ival = ',ival,'at ix/iy = ',itopo_x,itopo_y,'exceeds min/max topography bounds'
          print *,'topo_bathy dimension: nx,ny = ',NX_BATHY,NY_BATHY
          call exit_mpi(0,'Error reading topo_bathy file value exceeds min/max bounds')
        endif
      enddo
    enddo
  else
    ! keeps same byte order
    do itopo_y = 1,NY_BATHY
      ! fast way: reads all values in one direction (shifted by 2 bytes due to first marker entry)
      call read_abs_shifted(10,ival_array,2 * NX_BATHY,itopo_y,2)

      ! stores one-by-one
      do itopo_x = 1,NX_BATHY
        ! slow way: reads 1 entry at a time
        !indx = indx + 1
        !call read_abs(10, ival, 2, indx)
        !
        ! fast way: gets topo value from array
        ival = ival_array(itopo_x)

        ! stores in array
        ibathy_topo(itopo_x,itopo_y) = ival

        ! checks values
        if (ival < TOPO_MINIMUM .or. ival > TOPO_MAXIMUM) then
          print *,'Error read topo_bathy: ival = ',ival,'at ix/iy = ',itopo_x,itopo_y,'exceeds min/max topography bounds'
          print *,'topo_bathy dimension: nx,ny = ',NX_BATHY,NY_BATHY
          call exit_mpi(0,'Error reading topo_bathy file value exceeds min/max bounds')
        endif
      enddo
    enddo
  endif ! byteswap

  ! closes file
  call close_file_abs(10)

  ! debug
  !print *,'ibathy_topo min/max = ',minval(ibathy_topo),maxval(ibathy_topo)
  !print *,'ibathy_topo ',ibathy_topo(1:10,5)

  end subroutine read_topo_bathy_file

!
!-------------------------------------------------------------------------------------------------
!


  subroutine read_topo_bathy_file_dat_text(ibathy_topo)

! reads topography and bathymetry file (given in ASCII format, name ending in *.dat)
! (older formats used for version 6.0)

  use constants
  use shared_parameters, only: NX_BATHY,NY_BATHY,TOPO_MINIMUM,TOPO_MAXIMUM,PATHNAME_TOPO_FILE

  implicit none

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY) :: ibathy_topo

  ! local parameters
  real :: val
  integer :: ival
  integer :: itopo_x,itopo_y,ier

  ! reads in topography values from file
  open(unit=IIN,file=trim(PATHNAME_TOPO_FILE),status='old',action='read',iostat=ier)
  if ( ier /= 0 ) then
    print *,'Error opening:',trim(PATHNAME_TOPO_FILE)
    call exit_mpi(0,'Error opening topography data file')
  endif

  ! reads in topography array
  do itopo_y = 1,NY_BATHY
    do itopo_x = 1,NX_BATHY
      read(IIN,*,iostat=ier) val

      ! checks
      if ( ier /= 0 ) then
        print *,'error read topo_bathy: ix,iy = ',itopo_x,itopo_y,val
        print *,'topo_bathy dimension: nx,ny = ',NX_BATHY,NY_BATHY
        call exit_mpi(0,'error reading topo_bathy file')
      endif

      ! converts to integer
      ival = nint(val)

      ! checks values
      if ( ival < TOPO_MINIMUM .or. ival > TOPO_MAXIMUM ) then
        print *,'Error read topo_bathy: ival = ',ival,val,'ix,iy = ',itopo_x,itopo_y
        print *,' topo_bathy dimension: nx,ny = ',NX_BATHY,NY_BATHY
        call exit_mpi(0,'Error reading topo_bathy file')
      endif

      ! stores in array
      ibathy_topo(itopo_x,itopo_y) = ival

    enddo
  enddo
  close(IIN)

  end subroutine read_topo_bathy_file_dat_text


!
!-------------------------------------------------------------------------------------------------
!

  subroutine save_topo_bathy_database(ibathy_topo,LOCAL_PATH)

  use constants
  use shared_parameters, only: NX_BATHY,NY_BATHY

  implicit none

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY),intent(in) :: ibathy_topo
  character(len=MAX_STRING_LEN),intent(in) :: LOCAL_PATH

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename
  integer :: ier

  filename = trim(LOCAL_PATH) // '/' // 'mesh_topo_bathy.bin'

  ! saves topography and bathymetry file for solver
  open(unit=IOUT,file=trim(filename), &
        status='unknown',form='unformatted',action='write',iostat=ier)

  if (ier /= 0) then
    ! inform about missing database topo file
    print *,'TOPOGRAPHY problem:'
    print *,'Error opening file: ',trim(filename)
    print *,'please check if path exists and rerun mesher'
    call exit_mpi(0,'Error opening file for database topo')
  endif

  write(IOUT) ibathy_topo
  close(IOUT)

  end subroutine save_topo_bathy_database

!
!-------------------------------------------------------------------------------------------------
!

  subroutine read_topo_bathy_database(ibathy_topo,LOCAL_PATH)

  use constants
  use shared_parameters, only: NX_BATHY,NY_BATHY

  implicit none

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY),intent(inout) :: ibathy_topo
  character(len=MAX_STRING_LEN),intent(in) :: LOCAL_PATH

  ! local parameters
  character(len=MAX_STRING_LEN) :: filename
  integer :: ier

  filename = trim(LOCAL_PATH) // '/' // 'mesh_topo_bathy.bin'

  ! reads topography and bathymetry file from saved database file
  open(unit=IIN,file=trim(filename), &
        status='unknown',form='unformatted',action='read',iostat=ier)

  if (ier /= 0) then
    ! inform user
    print *,'TOPOGRAPHY problem:'
    print *,'Error opening file: ',trim(filename)
    !print *,'please check if file exists and rerun solver'
    !call exit_mpi(0,'Error opening file for database topo')

    ! read by original file
    print *,'trying original topography file...'
    call read_topo_bathy_file(ibathy_topo)

    ! saves database topo file for next time
    if (.not. GRAVITY_INTEGRALS) call save_topo_bathy_database(ibathy_topo,LOCAL_PATH)

  else
    ! database topo file exists
    read(IIN) ibathy_topo
    close(IIN)

    ! user output
    write(IMAIN,*) "  topography/bathymetry: min/max = ",minval(ibathy_topo),maxval(ibathy_topo)
    call flush_IMAIN()

  endif

  ! plots image
  if (PLOT_PNM_IMAGE_TOPO_BATHY) call plot_topo_bathy_pnm(ibathy_topo)

  end subroutine read_topo_bathy_database

!
!-------------------------------------------------------------------------------------------------
!

  subroutine get_topo_bathy(xlat,xlon,elevation,ibathy_topo)

!
!---- get elevation or ocean depth in meters at a given latitude and longitude
!

  use constants, only: ZERO,PATHNAME_TOPO_FILE_BERKELEY
  use shared_parameters, only: NX_BATHY,NY_BATHY,RESOLUTION_TOPO_FILE,PATHNAME_TOPO_FILE

  ! for Berkeley topo
  use smooth_etopo5_par, only: get_etopo5_filtre

  implicit none

  ! location latitude/longitude (in degree)
  double precision,intent(in):: xlat,xlon

  ! returns elevation (in meters)
  double precision,intent(out):: elevation

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY),intent(in) :: ibathy_topo

  ! local parameters
  double precision :: samples_per_degree_topo
  double precision :: xlo
  double precision :: value
  ! cell-centered interpolation
  integer :: i0,i1,j0,j1
  double precision :: rx,ry,fx,fy,wx,wy

  ! initializes elevation
  value = ZERO

  ! check if Berkeley smooth topo
  if (PATHNAME_TOPO_FILE == PATHNAME_TOPO_FILE_BERKELEY) then
    value = get_etopo5_filtre(xlat,xlon,ibathy_topo)
    ! all done
    elevation = value
    return
  endif

  ! longitude within range [0,360) degrees
  xlo = xlon
  if (xlo < 0.d0) xlo = xlo + 360.d0
  if (xlo >= 360.d0) xlo = xlo - 360.d0

  ! compute number of samples per degree
  samples_per_degree_topo = dble(RESOLUTION_TOPO_FILE) / 60.d0

  ! cell-centered grid
  !
  ! longitudes:
  !   NX = 360 * 60 / RESOLUTION_TOPO_FILE = 180 / sample_per_degree_topo
  !   e.g. resolution 4' -> NX = 360 * 15 = 5400
  !
  ! latitudes:
  !   NY = 180 * 60 / RESOLUTION_TOPO_FILE = 180 / sample_per_degree_topo
  !   e.g. resolution 4' -> NY = 180 * 15 = 2700
  !
  ! example for 1-degree resolution:
  !   RESOLUTION_TOPO_FILE == 60 (min)
  !
  !   cell-centered grid range:
  !     NX = 360                  and  grid range lon [ 0.5, 359.5]
  !     NY = 180                                  lat [89.5, -89.5]
  !
  ! The grid files are cell-centered (or pixel-registered), and not grid-centered (or node-registered),
  ! based on the grid point counts.
  ! For cell-centered topography files, this requires a half-cell shift of the interpolation corners.
  !
  ! Grid cell-centered (pixel-registered):
  !   the sample of column i sits at longitude = (i - 0.5)*spd
  !   the sample of row j    sits at latitude  = 90 - (j - 0.5)*spd
  !

  ! continuous indices (fractional index)
  ry = (90.d0 - xlat)/samples_per_degree_topo + 0.5d0     ! latitude  continuous index j = (90 - lat)/spd + 0.5
  rx = xlo/samples_per_degree_topo + 0.5d0                ! longitude continuous index i = lon/spd + 0.5

  ! cell corner indices
  ! cell containing the point: rows j0 (north) and j0+1 (south), columns i0 (west) and i0+1 (east)
  fy = floor(ry) ; j0 = int(fy)   ! latitude
  fx = floor(rx) ; i0 = int(fx)   ! longitude

  ! interpolation weights
  wy = ry - fy    ! latitude  fractional distance in [0,1) between column j0 and column j1
  wx = rx - fx    ! longitude fractional distance in [0,1) between column i0 and column i1

  ! clamps at the poles (there is no sample beyond the first/last row)
  if (j0 < 1) then
    j0 = 1 ; wy = 0.d0
  else if (j0 > NY_BATHY-1) then
    j0 = NY_BATHY-1 ; wy = 1.d0
  endif
  j1 = j0 + 1

  ! longitude wraps around (column NX_BATHY+1 is column 1)
  if (i0 < 1) i0 = NX_BATHY
  if (i0 > NX_BATHY) i0 = NX_BATHY
  i1 = i0 + 1
  if (i1 > NX_BATHY) i1 = 1

  ! bilinear interpolation
  value = dble(ibathy_topo(i0,j0)) * (1.d0 - wx) * (1.d0 - wy) &
        + dble(ibathy_topo(i1,j0)) * wx          * (1.d0 - wy) &
        + dble(ibathy_topo(i1,j1)) * wx          * wy          &
        + dble(ibathy_topo(i0,j1)) * (1.d0 - wx) * wy

  ! return elevation
  elevation = value

  end subroutine get_topo_bathy

!
!-------------------------------------------------------------------------------------------------
!

  subroutine plot_topo_bathy_pnm(ibathy_topo)

! stores topo_bathy image in PNM format with grey levels

  use constants, only: IOUT,IMAIN,PLOT_PNM_IMAGE_TOPO_BATHY
  use shared_parameters, only: OUTPUT_FILES,NX_BATHY,NY_BATHY

  implicit none

  ! use integer array to store values
  integer, dimension(NX_BATHY,NY_BATHY),intent(in) :: ibathy_topo

  ! local parameters
  integer :: ix,iy,ival,ier
  integer :: minvalue,maxvalue

  ! checks if anything to do
  if (.not. PLOT_PNM_IMAGE_TOPO_BATHY) return

  ! gets min and max
  minvalue = minval(ibathy_topo)
  maxvalue = maxval(ibathy_topo)

  ! creates the PNM image
  write(IMAIN,*) '  plotting PNM image ',trim(OUTPUT_FILES)//'/'//'image_topo_bathy.pnm'
  write(IMAIN,*)
  call flush_IMAIN()

  ! creating the header
  open(unit=IOUT,file=trim(OUTPUT_FILES)//'/'//'image_topo_bathy.pnm',status='unknown',iostat=ier)
  if (ier /= 0) stop 'Error opening file image_topo_bathy.pnm'

  write(IOUT,'(a)') 'P3'
  write(IOUT,'(i6,1x,i6)') NX_BATHY,NY_BATHY
  write(IOUT,'(i3)') 255

  ! creates image with grey levels
  do iy = 1,NY_BATHY
    do ix = 1,NX_BATHY
      if (minvalue == maxvalue) then
        ival = 128
      else
        ival = 255 * (ibathy_topo(ix,iy) - minvalue) / (maxvalue - minvalue)
      endif

      if (ival < 0) ival = 0
      if (ival > 255) ival = 255

      ! write data value (red = green = blue to produce grey levels)
      write(IOUT,'(i3,1x,i3,1x,i3)') ival,ival,ival
    enddo
  enddo

  close(IOUT)

  end subroutine plot_topo_bathy_pnm

