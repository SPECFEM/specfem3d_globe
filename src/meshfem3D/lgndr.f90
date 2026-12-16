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

  subroutine lgndr(l,c,s,x,dx)

! computes Legendre function x(l,m,theta)
!
! theta=colatitude,c=cos(theta),s=sin(theta),l=angular order,
!
! sin(theta) restricted so that sin(theta) > 1.e-7
! x(1) contains m = 0, x(2) contains m = 1, x(k+1) contains m=k
!
! m=azimuthal (longitudinal) order 0 <= m <= l
! dx=dx/dtheta
!
! subroutine originally came from Physics Dept. Princeton through
! Peter Davis, modified by Jeffrey Park

  implicit none

  ! argument variables
  integer, intent(in) :: l
  double precision, intent(in) :: c,s
  double precision, intent(inout) :: x(2*l+1),dx(2*l+1)

  ! local variables
  integer :: i,lp1,lpsafe,l_loc
  integer :: m,maxsin,mmm,mp1

  double precision :: c1,c2,cot
  double precision :: ct,d,f1,f2
  double precision :: f3,fac,g1,g2
  double precision :: g3,s_loc
  double precision :: ss,stom,t
  double precision :: v,y

  double precision, parameter :: tol = 1.d-05
  double precision, parameter :: rfpi = 0.282094791773880d0
  double precision, parameter :: sqroot3 = 1.73205080756890d0
  double precision, parameter :: sqroot2over2 = 0.707106781186550d0

  ! local values
  s_loc = s
  l_loc = l

  ! checks bounds
  if (s_loc >= 1.0d0-tol) s_loc = 1.0d0-tol
  if (l_loc < 0) l_loc = -1-l_loc

  if (l_loc > 0) goto 1

  x(1) = rfpi
  dx(1)= 0.0d0
  return

1 if (l_loc /= 1) goto 2

  ! degree l == 1 case
  c1 = sqroot3*rfpi
  c2 = sqroot2over2*c1
  x(1) = c1*c
  x(2) = -c2*s_loc
  dx(1)= -c1*s_loc
  dx(2)= -c2*c
  return

  ! degree l > 1 case
2 if (s_loc < tol) s_loc = tol
  cot = c/s_loc
  ct = 2.0d0*c
  ss = s_loc*s_loc
  lp1 = l_loc+1
  g3 = 0.0d0
  g2 = 1.0d0
  f3 = 0.0d0

! evaluate m=l value, sans (sin(theta))**l
  do i = 1,l_loc
    g2 = g2*(1.0d0-1.0d0/(2.0d0*i))
  enddo
  g2 = rfpi*dsqrt((2*l_loc+1)*g2)
  f2 = l_loc*cot*g2
  x(lp1) = g2
  dx(lp1)= f2

  v = 1.0d0
  y = 2.0d0*l_loc
  d = dsqrt(v*y)
  t = 0.0d0
  mp1 = l_loc
  m = l_loc-1

! these recursions are similar to ordinary m-recursions, but since we
! have taken the s**m factor out of the xlm's, the recursion has the powers
! of sin(theta) instead
3 g1 = -(ct*mp1*g2+ss*t*g3)/d
  f1 = (mp1*(2.0d0*s_loc*g2-ct*f2)-t*ss*(f3+cot*g3))/d-cot*g1
  x(mp1) = g1
  dx(mp1)= f1

  if (m == 0) goto 4

  mp1 = m
  m = m-1
  v = v+1.0d0
  y = y-1.0d0
  t = d
  d = dsqrt(v*y)
  g3 = g2
  g2 = g1
  f3 = f2
  f2 = f1
  goto 3

! explicit conversion to integer added
4 maxsin = int(-72.0d0/log10(s_loc))

! maxsin is the max exponent of sin(theta) without underflow
  lpsafe = min0(lp1,maxsin)
  stom = 1.0d0
  fac = sign(1.0d0,dble((l_loc/2)*2-l_loc) + 0.50d0)

! multiply xlm by sin**m
  do m = 1,lpsafe
    x(m) = fac*x(m)*stom
    dx(m)= fac*dx(m)*stom
    stom = stom*s_loc
  enddo

! set any remaining xlm to zero
  if (maxsin <= l_loc) then
    mmm = maxsin+1
    do m = mmm,lp1
      x(m) = 0.0d0
      dx(m)= 0.0d0
    enddo
  endif

  end subroutine lgndr

