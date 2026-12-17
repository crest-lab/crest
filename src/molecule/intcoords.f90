!================================================================================!
! This file is part of crest.
!
! crest is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! crest is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with crest.  If not, see <https://www.gnu.org/licenses/>.
!================================================================================!

!> Redundant primitive internal coordinates of a molecule: bonds, angles,
!> linear bends and dihedrals of the covalent graph, their values and
!> their Wilson B matrix (used e.g. by the intopt optimizer).
!> Bond, angle and dihedral derivatives come from modelhessian_core,
!> the covalent graph from the CN bond matrix.
module molecule_intcoords
  use crest_parameters,only:wp,pi
  use crest_cn_module,only:calculate_CN
  use adjacency,only:wbo2adjacency
  use geo,only:crosp,angleshift
  use modelhessian_core,only:strtch2,bend2,trsn2
  implicit none
  private

  public :: intcoord_set
  public :: covalent_adjacency
  public :: ic_bond,ic_angle,ic_dihedral,ic_linbend

!>--- coordinate kinds
  integer,parameter :: ic_bond = 1      !> one per covalent bond
  integer,parameter :: ic_angle = 2     !> one per non-linear neighbour pair
  integer,parameter :: ic_dihedral = 3  !> one per outer-bond pair of a bond
  integer,parameter :: ic_linbend = 4   !> two per linear neighbour pair

!>--- a centre counts as linear within 5 degrees of pi; dihedrals need both
!>    interior angles at least that far from 0 and pi
  real(wp),parameter :: lin_tol = 5.0_wp*pi/180.0_wp

  type :: intcoord_set
    integer :: nat = 0
    integer :: ncoords = 0
    integer :: nbond = 0
    integer :: nangle = 0      !> angular rows, a linear pair counts twice
    integer :: ndihedral = 0
    !> kind(ncoords), one of the ic_* kinds
    integer,allocatable :: kind(:)
    !> atoms(4,ncoords): [i,j] bond, [i,j,k] angle/linear bend with
    !> centre j, [i,j,k,l] dihedral; unused entries are 0
    integer,allocatable :: atoms(:,:)
    !> frame(3,ncoords): fixed unit direction of a linear bend
    real(wp),allocatable :: frame(:,:)
  contains
    procedure :: setup => intcoord_setup
    procedure :: values => intcoord_values
    procedure :: bmatrix => intcoord_bmatrix
    procedure :: wrap => intcoord_wrap
    procedure :: deallocate => intcoord_deallocate
  end type intcoord_set

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  subroutine covalent_adjacency(at,xyz,adj)
    !*******************************************************************
    !* Covalent adjacency matrix: two atoms are bonded if their distance
    !* is below the sum of the (D3-scaled) covalent radii, i.e. the
    !* exponential CN damping of the pair exceeds 0.5.
    !* Input:  at(nat), xyz(3,nat) in Bohr
    !* Output: adj(nat,nat), 1 for bonded pairs, 0 otherwise
    !*******************************************************************
    implicit none
    integer,intent(in) :: at(:)
    real(wp),intent(in) :: xyz(:,:)
    integer,allocatable,intent(out) :: adj(:,:)
    real(wp),allocatable :: cn(:),bond(:,:)
    integer :: nat
    nat = size(at)
    !$omp critical
    allocate (cn(nat))
    !$omp end critical
    call calculate_CN(nat,at,xyz,cn,cntype='exp',bond=bond)
    call wbo2adjacency(nat,bond,adj,0.5_wp)
    !$omp critical
    deallocate (cn,bond)
    !$omp end critical
  end subroutine covalent_adjacency

!========================================================================================!

  subroutine intcoord_setup(self,adj,xyz)
    !*******************************************************************
    !* Build the redundant primitives of a covalent graph.
    !* Input:  adj(nat,nat) covalent adjacency matrix
    !*         xyz(3,nat)   reference geometry (Bohr); decides which
    !*                      angles are linear and which dihedrals exist
    !* Output: self         bonds first, then angular rows, then dihedrals
    !*******************************************************************
    implicit none
    class(intcoord_set),intent(inout) :: self
    integer,intent(in) :: adj(:,:)
    real(wp),intent(in) :: xyz(:,:)
    integer,allocatable :: nb(:),inb(:,:)
    integer :: nat,i,j,n
    logical :: fill

    call self%deallocate()
    nat = size(adj,1)
    self%nat = nat

!>-- neighbour lists in atom order
    !$omp critical
    allocate (nb(nat),source=0)
    allocate (inb(max(1,maxval(sum(adj,1))),nat),source=0)
    !$omp end critical
    do i = 1,nat
      do j = 1,nat
        if (j == i.or.adj(j,i) == 0) cycle
        nb(i) = nb(i)+1
        inb(nb(i),i) = j
      end do
    end do

!>-- the same walk over the graph first counts, then fills
    fill = .false.
    call walk()
    self%ncoords = self%nbond+self%nangle+self%ndihedral
    !$omp critical
    allocate (self%kind(self%ncoords),self%atoms(4,self%ncoords),source=0)
    allocate (self%frame(3,self%ncoords),source=0.0_wp)
    !$omp end critical
    fill = .true.
    call walk()

    !$omp critical
    deallocate (nb,inb)
    !$omp end critical

  contains

    subroutine walk()
      integer :: i,j,a,b,ia,ib,l
      real(wp) :: u(3),e(3,2)
      n = 0
!>-- bonds
      do i = 1,nat
        do a = 1,nb(i)
          j = inb(a,i)
          if (j < i) cycle
          call add(ic_bond,[i,j,0,0])
        end do
      end do
      self%nbond = n
!>-- angles, or two linear bends for a linear neighbour pair
      do i = 1,nat
        do a = 1,nb(i)-1
          ia = inb(a,i)
          do b = a+1,nb(i)
            ib = inb(b,i)
            if (angle3(xyz,ia,i,ib) > pi-lin_tol) then
              if (fill) then
                u = xyz(:,ia)-xyz(:,i)
                call linbend_frame(u/norm2(u),e(:,1),e(:,2))
              end if
              call add(ic_linbend,[ia,i,ib,0],e(:,1))
              call add(ic_linbend,[ia,i,ib,0],e(:,2))
            else
              call add(ic_angle,[ia,i,ib,0])
            end if
          end do
        end do
      end do
      self%nangle = n-self%nbond
!>-- dihedrals ia-i-j-l around each bond i-j (i < j)
      do i = 1,nat
        do a = 1,nb(i)
          j = inb(a,i)
          if (j < i) cycle
          do b = 1,nb(i)
            ia = inb(b,i)
            if (ia == j) cycle
            do l = 1,nb(j)
              if (inb(l,j) == i.or.inb(l,j) == ia) cycle
              if (.not.dihedral_ok(xyz,ia,i,j,inb(l,j))) cycle
              call add(ic_dihedral,[ia,i,j,inb(l,j)])
            end do
          end do
        end do
      end do
      self%ndihedral = n-self%nbond-self%nangle
    end subroutine walk

    subroutine add(k,atm,dir)
      integer,intent(in) :: k,atm(4)
      real(wp),intent(in),optional :: dir(3)
      n = n+1
      if (.not.fill) return
      self%kind(n) = k
      self%atoms(:,n) = atm
      if (present(dir)) self%frame(:,n) = dir
    end subroutine add

  end subroutine intcoord_setup

!========================================================================================!

  pure subroutine intcoord_values(self,xyz,q)
    !*******************************************************************
    !* Values of the coordinates at xyz (Bohr): bonds in Bohr, angles
    !* and dihedrals in rad, linear bends as dimensionless projections.
    !* Dihedrals follow the sign convention of trsn2.
    !*******************************************************************
    implicit none
    class(intcoord_set),intent(in) :: self
    real(wp),intent(in) :: xyz(:,:)
    real(wp),intent(out) :: q(:)
    integer :: ic
    real(wp) :: b1(3),b2(3),b3(3),n1(3),n2(3),m(3),u1(3),u2(3)

    do ic = 1,self%ncoords
      associate (at => self%atoms(:,ic))
        select case (self%kind(ic))
        case (ic_bond)
          q(ic) = norm2(xyz(:,at(1))-xyz(:,at(2)))
        case (ic_angle)
          q(ic) = angle3(xyz,at(1),at(2),at(3))
        case (ic_linbend)
          u1 = xyz(:,at(1))-xyz(:,at(2))
          u2 = xyz(:,at(3))-xyz(:,at(2))
          q(ic) = dot_product(self%frame(:,ic),u1/norm2(u1)+u2/norm2(u2))
        case (ic_dihedral)
          b1 = xyz(:,at(2))-xyz(:,at(1))
          b2 = xyz(:,at(3))-xyz(:,at(2))
          b3 = xyz(:,at(4))-xyz(:,at(3))
          call crosp(b1,b2,n1)
          call crosp(b2,b3,n2)
          call crosp(n1,b2/norm2(b2),m)
          q(ic) = atan2(dot_product(m,n2),dot_product(n1,n2))
        case default
          q(ic) = 0.0_wp
        end select
      end associate
    end do
  end subroutine intcoord_values

!========================================================================================!

  pure subroutine intcoord_bmatrix(self,xyz,bmat)
    !*******************************************************************
    !* Wilson B matrix dq/dx.
    !* Input:  xyz(3,nat)  Cartesian coordinates (Bohr)
    !* Output: bmat(ncoords,3*nat), columns ordered x1,y1,z1,x2,...
    !*******************************************************************
    implicit none
    class(intcoord_set),intent(in) :: self
    real(wp),intent(in) :: xyz(:,:)
    real(wp),intent(out) :: bmat(:,:)
    integer :: ic,a,na
    real(wp) :: xt(3,4),bt(3,4),val

    bmat = 0.0_wp
    do ic = 1,self%ncoords
      associate (at => self%atoms(:,ic))
        select case (self%kind(ic))
        case (ic_bond)
          na = 2
          xt(:,1:2) = xyz(:,at(1:2))
          call strtch2(xt(:,1:2),val,bt(:,1:2))
        case (ic_angle)
          na = 3
          xt(:,1:3) = xyz(:,at(1:3))
          call bend2(xt(:,1:3),val,bt(:,1:3))
!>-- bend2 leaves the row undefined at exactly pi (no defined derivative)
          if (val == pi) bt(:,1:3) = 0.0_wp
        case (ic_linbend)
          na = 3
          call linbend_row(xyz(:,at(1))-xyz(:,at(2)),xyz(:,at(3))-xyz(:,at(2)), &
          &                self%frame(:,ic),bt(:,1:3))
        case (ic_dihedral)
          na = 4
          xt(:,1:4) = xyz(:,at(1:4))
          call trsn2(xt,val,bt)
        case default
          cycle
        end select
        do a = 1,na
          bmat(ic,3*at(a)-2:3*at(a)) = bt(:,a)
        end do
      end associate
    end do
  end subroutine intcoord_bmatrix

!========================================================================================!

  pure subroutine intcoord_wrap(self,dq)
    !*********************************************
    !* Map dihedral differences in dq onto [-pi,pi).
    !*********************************************
    implicit none
    class(intcoord_set),intent(in) :: self
    real(wp),intent(inout) :: dq(:)
    integer :: ic
    do ic = 1,self%ncoords
      if (self%kind(ic) == ic_dihedral) dq(ic) = angleshift(dq(ic))
    end do
  end subroutine intcoord_wrap

!========================================================================================!

  subroutine intcoord_deallocate(self)
    implicit none
    class(intcoord_set),intent(inout) :: self
    !$omp critical
    if (allocated(self%kind)) deallocate (self%kind)
    if (allocated(self%atoms)) deallocate (self%atoms)
    if (allocated(self%frame)) deallocate (self%frame)
    !$omp end critical
    self%nat = 0
    self%ncoords = 0
    self%nbond = 0
    self%nangle = 0
    self%ndihedral = 0
  end subroutine intcoord_deallocate

!========================================================================================!
!> Helpers
!========================================================================================!

  pure function angle3(xyz,i,j,k) result(phi)
    !*****************************************
    !* Angle i-j-k in rad, centre j.
    !*****************************************
    implicit none
    real(wp),intent(in) :: xyz(:,:)
    integer,intent(in) :: i,j,k
    real(wp) :: phi,u(3),v(3)
    u = xyz(:,i)-xyz(:,j)
    v = xyz(:,k)-xyz(:,j)
    phi = acos(max(-1.0_wp,min(1.0_wp,dot_product(u,v)/(norm2(u)*norm2(v)))))
  end function angle3

  pure logical function dihedral_ok(xyz,i,j,k,l)
    !*******************************************************
    !* Both interior angles of i-j-k-l are at least lin_tol
    !* away from 0 and pi, so the dihedral is well defined.
    !*******************************************************
    implicit none
    real(wp),intent(in) :: xyz(:,:)
    integer,intent(in) :: i,j,k,l
    real(wp) :: a1,a2
    a1 = angle3(xyz,i,j,k)
    a2 = angle3(xyz,j,k,l)
    dihedral_ok = min(a1,pi-a1) >= lin_tol.and.min(a2,pi-a2) >= lin_tol
  end function dihedral_ok

  pure subroutine linbend_frame(u,e1,e2)
    !*************************************************************
    !* Orthonormal pair e1, e2 perpendicular to the unit axis u,
    !* the fixed frame of the two linear bends of a linear centre.
    !*************************************************************
    implicit none
    real(wp),intent(in) :: u(3)
    real(wp),intent(out) :: e1(3),e2(3)
    real(wp) :: ref(3)
    if (abs(u(1)) < 0.9_wp) then
      ref = [1.0_wp,0.0_wp,0.0_wp]
    else
      ref = [0.0_wp,0.0_wp,1.0_wp]
    end if
    e1 = ref-dot_product(ref,u)*u
    e1 = e1/norm2(e1)
    call crosp(u,e1,e2)
  end subroutine linbend_frame

  pure subroutine linbend_row(v1,v2,e,bt)
    !*************************************************************
    !* Derivative of the linear bend e.(n1+n2), n = v/|v|, with
    !* v1, v2 pointing from the centre to the outer atoms.
    !* Output: bt(3,3) for [outer1, centre, outer2]
    !*************************************************************
    implicit none
    real(wp),intent(in) :: v1(3),v2(3),e(3)
    real(wp),intent(out) :: bt(3,3)
    real(wp) :: l1,l2,n1(3),n2(3)
    l1 = norm2(v1)
    l2 = norm2(v2)
    n1 = v1/l1
    n2 = v2/l2
    bt(:,1) = (e-dot_product(e,n1)*n1)/l1
    bt(:,3) = (e-dot_product(e,n2)*n2)/l2
    bt(:,2) = -bt(:,1)-bt(:,3)
  end subroutine linbend_row

!========================================================================================!
!========================================================================================!
end module molecule_intcoords
