!> Driver for unit testing
program tester
  use, intrinsic :: iso_fortran_env, only : error_unit
  use testdrive, only : run_testsuite, new_testsuite, testsuite_type, &
    & select_suite, run_selected, get_argument
  use test_tblite, only : collect_tblite
  use test_gfnff, only : collect_gfnff
  use test_gfn0, only: collect_gfn0
  use test_gfn0occ, only: collect_gfn0occ
  use test_cn, only: collect_cn 
  use test_optimization, only: collect_optimization
  use test_intopt, only: collect_intopt
  use test_molecular_dynamics, only: collect_mol_dynamics
  use test_metadynamics, only: collect_metadynamics
  use test_pbc_cregen, only: collect_pbc_cregen
  use test_ccegen, only: collect_ccegen
  use test_getsym, only: collect_getsym
  use test_irmsd, only: collect_irmsd
  use test_graphs, only: collect_graphs
  use test_ddx, only: collect_ddx
  use test_external, only: collect_external
  use test_oniom, only: collect_oniom
  use test_aiss, only: collect_aiss
  implicit none
  integer :: stat, is
  character(len=:), allocatable :: suite_name, test_name
  type(testsuite_type), allocatable :: testsuites(:)
  character(len=*), parameter :: fmt = '("#", *(1x, a))'
  external ompmklset,openblasset

  !> only run on one thread
  call ompmklset(1)
  call openblasset(1)

  stat = 0

!&<
!> note: these must have the same name as in CMakeLists.txt
  testsuites = [ &
    new_testsuite("tblite", collect_tblite),   &
    new_testsuite("gfnff", collect_gfnff),     &
    new_testsuite("gfn0", collect_gfn0),       &
    new_testsuite("gfn0occ", collect_gfn0occ), &
    new_testsuite("CN",collect_CN),            &
    new_testsuite("getsym", collect_getsym),   & 
    new_testsuite("optimization", collect_optimization), &
    new_testsuite("intopt", collect_intopt), &
    new_testsuite("molecular_dynamics", collect_mol_dynamics), &
    new_testsuite("metadynamics", collect_metadynamics), &
    new_testsuite("pbc_cregen", collect_pbc_cregen), &
    new_testsuite("ccegen", collect_ccegen), &
    new_testsuite("irmsd", collect_irmsd), &
    new_testsuite("graphs", collect_graphs), &
    new_testsuite("ddx", collect_ddx), &
    new_testsuite("external", collect_external), &
    new_testsuite("oniom", collect_oniom), &
    new_testsuite("aiss", collect_aiss) &
  ]
!&>

  call get_argument(1, suite_name)
  call get_argument(2, test_name)

  if (allocated(suite_name)) then
    is = select_suite(testsuites, suite_name)
    if (is > 0 .and. is <= size(testsuites)) then
      if (allocated(test_name)) then
        write(error_unit, fmt) "Suite:", testsuites(is)%name
        call run_selected(testsuites(is)%collect, test_name, error_unit, stat)
        if (stat < 0) then
          error stop 1
        end if
      else
        write(error_unit, fmt) "Testing:", testsuites(is)%name
        call run_testsuite(testsuites(is)%collect, error_unit, stat)
      end if
    else
      write(error_unit, fmt) "Available testsuites"
      do is = 1, size(testsuites)
        write(error_unit, fmt) "-", testsuites(is)%name
      end do
      error stop 1
    end if
  else
    do is = 1, size(testsuites)
      write(error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
    end do
  end if

  if (stat > 0) then
    write(error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
    error stop 1
  end if

end program tester
