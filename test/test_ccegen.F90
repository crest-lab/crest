!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2026 Philipp Pracht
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

!> Unit tests for the PCA descriptors of the ensemble clustering

module test_ccegen
  use testdrive,only:new_unittest,unittest_type,error_type,check
  use crest_parameters
  use ccegen_utils,only:sincos_descriptors
  implicit none
  private

  public :: collect_ccegen

!========================================================================================!
!========================================================================================!
contains  !> Unit tests for the clustering
!========================================================================================!
!========================================================================================!

  subroutine collect_ccegen(testsuite)
    type(unittest_type),allocatable,intent(out) :: testsuite(:)
!&<
    testsuite = [ &
    new_unittest("descriptors, odd number capped  ",test_odd_cap), &
    new_unittest("descriptors, even number capped ",test_even_cap), &
    new_unittest("descriptors, all angles used    ",test_no_cap) &
    ]
!&>
  end subroutine collect_ccegen

  subroutine check_descriptors(error,nangles,nstruc,nexpected)
!*****************************************************************
!* Every descriptor must belong to a complete sin/cos pair of the
!* right angle. This fails for rows that were allocated but never
!* set, as for an odd number of structures in earlier versions.
!*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    integer,intent(in) :: nangles,nstruc,nexpected
    real(wp),allocatable :: angles(:,:),measure(:,:)
    integer :: i,j

    allocate (angles(nangles,nstruc))
    do i = 1,nstruc
      do j = 1,nangles
        angles(j,i) = 0.3_wp*real(j,wp)-0.17_wp*real(i,wp)
      end do
    end do
    call sincos_descriptors(angles,measure)

    call check(error,size(measure,1),nexpected)
    if (allocated(error)) return
    call check(error,size(measure,2),nstruc)
    if (allocated(error)) return
    do i = 1,nstruc
      do j = 1,nexpected/2
        call check(error,atan2(measure(2*j-1,i),measure(2*j,i)), &
        &          angles(j,i),thr=1.0e-12_wp)
        if (allocated(error)) return
      end do
    end do
  end subroutine check_descriptors

  subroutine test_odd_cap(error)
    type(error_type),allocatable,intent(out) :: error
    call check_descriptors(error,nangles=9,nstruc=7,nexpected=6)
  end subroutine test_odd_cap

  subroutine test_even_cap(error)
    type(error_type),allocatable,intent(out) :: error
    call check_descriptors(error,nangles=9,nstruc=8,nexpected=8)
  end subroutine test_even_cap

  subroutine test_no_cap(error)
    type(error_type),allocatable,intent(out) :: error
    call check_descriptors(error,nangles=3,nstruc=11,nexpected=6)
  end subroutine test_no_cap

!========================================================================================!
!========================================================================================!
end module test_ccegen
