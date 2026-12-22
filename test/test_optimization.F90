module test_optimization
  use testdrive,only:new_unittest,unittest_type,error_type,check,test_failed
  use crest_parameters
  use crest_calculator
  use strucrd
  use crest_testmol
  use optimize_module
  implicit none
  private

  public :: collect_optimization

  real(wp),parameter :: thr = 5e+6_wp*epsilon(1.0_wp)
  real(wp),parameter :: thr2 = 10*sqrt(epsilon(1.0_wp))

!========================================================================================!
!========================================================================================!
contains  !> Unit tests for using geometry optimization routines in CREST
!========================================================================================!
!========================================================================================!

!> Collect all exported unit tests
  subroutine collect_optimization(testsuite)
    !> Collection of tests
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

!&<
    testsuite = [ &
#ifdef WITH_GFNFF
    new_unittest("Compiled gfnff subproject     ",test_compiled_gfnff), &
    new_unittest("optimization (ANCOPT)         ",test_ancopt), &
    new_unittest("optimization (ANCOPT,sspevx)  ",test_ancoptsmall), &
    new_unittest("optimization (ANCOPT,trust)   ",test_ancopt_trust), &
    new_unittest("optimization (auto engine)    ",test_optauto), &
    new_unittest("optimization (grad. descent)  ",test_gradientdescent), &
    new_unittest("optimization (RFO)            ",test_rfo), &
    new_unittest("energy matches opt. geometry  ",test_consistent), &
    new_unittest("optimization step limit       ",test_steplimit) &
#else
    new_unittest("Compiled gfnff subproject",test_compiled_gfnff,should_fail=.true.) &
#endif
    ]
!&>
  end subroutine collect_optimization

  subroutine test_compiled_gfnff(error)
    type(error_type),allocatable,intent(out) :: error
#ifndef WITH_GFNFF
    write(*,'("       ...")') 'gfnff not compiled, expecting fail.'
    allocate (error)
#endif
  end subroutine test_compiled_gfnff

!========================================================================================!

  subroutine test_ancopt(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    logical :: wr,pr
!&<
    real(wp),parameter :: e_ref = -4.677639684_wp
!&>

    !> setup
    call sett%create('gfnff')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    wr = .false.
    pr = .false.
    call optimize_geometry(mol,molnew,calc,energy,grad,pr,wr,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-6_wp)
    if (allocated(error)) return

    deallocate (grad)
  end subroutine test_ancopt

!========================================================================================!

  subroutine test_ancoptsmall(error)
!*****************************************************
!* Test ANCOPT with a small molecule to trigger exact
!* Hessian eigenvalue calculation via LAPACK's sspevx
!*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    logical :: wr,pr
!&<
    real(wp),parameter :: e_ref = -0.630873310757319_wp
!&>

    !> setup
    call sett%create('gfnff')
    call calc%add(sett)
    call get_testmol('methane',mol)
    molnew = mol
    allocate (grad(3,mol%nat))

    !> calculation
    wr = .false.
    pr = .false.
    call optimize_geometry(mol,molnew,calc,energy,grad,pr,wr,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-6_wp)
    if (allocated(error)) return

    deallocate (grad)
  end subroutine test_ancoptsmall


!========================================================================================!
  subroutine test_gradientdescent(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    logical :: wr,pr
!&<
    real(wp),parameter :: e_ref = -4.677549037_wp
!&>

    !> setup
    call sett%create('gfnff')
    call calc%add(sett)
    calc%opt_engine = -1
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    wr = .false.
    pr = .false.
    call optimize_geometry(mol,molnew,calc,energy,grad,pr,wr,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-6_wp)
    if (allocated(error)) return

    deallocate (grad)
  end subroutine test_gradientdescent

!========================================================================================!
  subroutine test_rfo(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    logical :: wr,pr
!&<
    real(wp),parameter :: e_ref = -4.677639563840340_wp
!&>

    !> setup
    call sett%create('gfnff')
    call calc%add(sett)
    calc%opt_engine = 2
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    wr = .false.
    pr = .false.
    call optimize_geometry(mol,molnew,calc,energy,grad,pr,wr,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-6_wp)
    if (allocated(error)) return

    deallocate (grad)
  end subroutine test_rfo

!========================================================================================!
  subroutine test_consistent(error)
!*****************************************************
!* The energy and gradient returned by an optimization
!* must belong to the returned geometry, also if the
!* optimization stops at the cycle limit
!*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy,e_sp
    real(wp),allocatable :: grad(:,:),g_sp(:,:)
    integer :: io,i,j
    !> ANCOPT, ANCOPT (trust radius), RFO, Newton-Raphson, gradient descent, L-BFGS, intopt
    integer,parameter :: engines(7) = [0,0,2,3,-1,1,4]
    integer,parameter :: limits(5) = [0,1,2,5,8] !> 0 = automatic

    call sett%create('gfnff')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat),g_sp(3,mol%nat))

    do j = 1,size(limits)
    do i = 1,size(engines)
      calc%maxcycle = limits(j)
      calc%opt_engine = engines(i)
      calc%anc%trust_set = .true.
      calc%anc%trust = (i == 2)
      call optimize_geometry(mol,molnew,calc,energy,grad,.false.,.false.,io)
      if (limits(j) == 0) then
        call check(error,io,0)
      else
        call check(error,io >= 0)
      end if
      if (allocated(error)) return

      call engrad(molnew,calc,e_sp,g_sp,io)
      call check(error,io,0)
      if (allocated(error)) return
      call check(error,energy,e_sp,thr=1e-9_wp)
      if (allocated(error)) return
      call check(error,maxval(abs(grad-g_sp)),0.0_wp,thr=1e-8_wp)
      if (allocated(error)) return
    end do
    end do
  end subroutine test_consistent

!========================================================================================!
!========================================================================================!

  subroutine test_ancopt_trust(error)
    !*****************************************************
    !* Trust-radius ANCopt variant: caffeine with GFN-FF
    !* must converge to the same minimum as classic ANCopt
    !*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol,molnew
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    real(wp),parameter :: e_ref = -4.677639684_wp

    call sett%create('gfnff')
    call calc%add(sett)
    calc%anc%trust = .true.
    calc%anc%trust_set = .true.
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))
    call optimize_geometry(mol,molnew,calc,energy,grad,.false.,.false.,io)
    call check(error,io,0)
    if (allocated(error)) return
    call check(error,energy,e_ref,thr=1e-5_wp)
  end subroutine test_ancopt_trust

!========================================================================================!

  subroutine test_optauto(error)
    !*****************************************************
    !* Automatic engine choice: intopt for caffeine/GFN-FF,
    !* ANCopt for the Co complex, with frozen atoms, and
    !* above the GFN-FF size limit
    !*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    integer :: engine
    character(len=:),allocatable :: reason

    call sett%create('gfnff')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    call select_opt_engine(mol,calc,engine,reason)
    call check(error,engine,optengine_intopt)
    if (allocated(error)) return

    calc%iopt%maxat_ff = mol%nat-1
    call select_opt_engine(mol,calc,engine,reason)
    call check(error,engine,optengine_ancopt)
    if (allocated(error)) return
    calc%iopt%maxat_ff = 50

    calc%nfreeze = 1
    call select_opt_engine(mol,calc,engine,reason)
    call check(error,engine,optengine_ancopt)
    if (allocated(error)) return
    calc%nfreeze = 0

    call get_testmol('co_cnx6',mol)
    call select_opt_engine(mol,calc,engine,reason)
    call check(error,engine,optengine_ancopt)
  end subroutine test_optauto

!========================================================================================!
  subroutine test_steplimit(error)
!*****************************************************
!* print_opt_data leaves the step limit in calc as is
!*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    integer :: ich

    call sett%create('gfnff')
    call calc%add(sett)
    open (newunit=ich,status='scratch')
    call print_opt_data(calc,ich,natoms=100)
    close (ich)
    call check(error,calc%maxcycle,0)
  end subroutine test_steplimit

!========================================================================================!
end module test_optimization
