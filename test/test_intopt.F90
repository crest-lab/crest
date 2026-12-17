module test_intopt
  use testdrive,only:new_unittest,unittest_type,error_type,check,test_failed
  use crest_parameters
  use crest_calculator
  use strucrd
  use crest_testmol
  use adjacency,only:setup_fragments
  use molecule_intcoords
  use intopt_module
  implicit none
  private

  public :: collect_intopt

!&<
  !> water dimer (Angstrom)
  integer,parameter :: wdim_nat = 6
  integer,parameter :: wdim_at(wdim_nat) = [8,1,1,8,1,1]
  real(wp),parameter :: wdim_xyz(3,wdim_nat) = reshape([ &
    & -1.551007_wp, -0.114520_wp,  0.000000_wp, &
    & -1.934259_wp,  0.762503_wp,  0.000000_wp, &
    & -0.599677_wp,  0.040712_wp,  0.000000_wp, &
    &  1.350625_wp,  0.111469_wp,  0.000000_wp, &
    &  1.680398_wp, -0.373741_wp, -0.758561_wp, &
    &  1.680398_wp, -0.373741_wp,  0.758561_wp], shape(wdim_xyz))
  !> carbon dioxide, linear (Angstrom)
  integer,parameter :: co2_nat = 3
  integer,parameter :: co2_at(co2_nat) = [6,8,8]
  real(wp),parameter :: co2_xyz(3,co2_nat) = reshape([ &
    &  0.000000_wp,  0.000000_wp,  0.000000_wp, &
    &  1.160000_wp,  0.000000_wp,  0.000000_wp, &
    & -1.160000_wp,  0.000000_wp,  0.000000_wp], shape(co2_xyz))
!&>

!========================================================================================!
!========================================================================================!
contains  !> Unit tests for the internal-coordinate optimizer (intopt)
!========================================================================================!
!========================================================================================!

  subroutine collect_intopt(testsuite)
    !**********************************
    !* Collect all intopt unit tests.
    !**********************************
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

!&<
    testsuite = [ &
    new_unittest("primitives (methane)          ",test_prim_methane), &
    new_unittest("primitives (linear CO2)       ",test_prim_linear), &
    new_unittest("B-matrix vs. FD (caffeine)    ",test_bmat_fd), &
    new_unittest("fragments (water dimer)       ",test_fragments), &
#ifdef WITH_GFNFF
    new_unittest("intopt GFN-FF (caffeine)      ",test_intopt_caffeine), &
    new_unittest("intopt GFN-FF (methane)       ",test_intopt_methane), &
    new_unittest("intopt GFN-FF (water dimer)   ",test_intopt_wdimer), &
    new_unittest("intopt GFN-FF (4 threads)     ",test_intopt_parallel), &
#endif
    new_unittest("organic element rule          ",test_organic) &
    ]
!&>
  end subroutine collect_intopt

!========================================================================================!

  subroutine get_prims(mol,prim)
    !***********************************************
    !* Covalent graph and redundant primitives of mol.
    !***********************************************
    type(coord),intent(in) :: mol
    type(intcoord_set),intent(inout) :: prim
    integer,allocatable :: adj(:,:)
    call covalent_adjacency(mol%at,mol%xyz,adj)
    call prim%setup(adj,mol%xyz)
  end subroutine get_prims

  subroutine set_mol(nat,at,xyz_aa,mol)
    !*****************************************
    !* Fill mol from Angstrom coordinates.
    !*****************************************
    integer,intent(in) :: nat,at(nat)
    real(wp),intent(in) :: xyz_aa(3,nat)
    type(coord),intent(out) :: mol
    mol%nat = nat
    allocate (mol%at(nat),source=at)
    allocate (mol%xyz(3,nat))
    mol%xyz = xyz_aa*aatoau
    mol%chrg = 0
    mol%uhf = 0
  end subroutine set_mol

!========================================================================================!

  subroutine test_prim_methane(error)
    !*******************************************
    !* Methane: 4 bonds, 6 angles, 0 dihedrals.
    !*******************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    type(intcoord_set) :: prim

    call get_testmol('methane',mol)
    call get_prims(mol,prim)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_bond),4)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_angle),6)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_dihedral),0)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_linbend),0)
    if (allocated(error)) return
    call check(error,prim%ncoords,10)
  end subroutine test_prim_methane

!========================================================================================!

  subroutine test_prim_linear(error)
    !*******************************************************
    !* CO2: 2 bonds, the linear angle gives 2 linear bends.
    !*******************************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    type(intcoord_set) :: prim

    call set_mol(co2_nat,co2_at,co2_xyz,mol)
    call get_prims(mol,prim)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_bond),2)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_linbend),2)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_angle),0)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_dihedral),0)
  end subroutine test_prim_linear

!========================================================================================!

  subroutine test_bmat_fd(error)
    !***************************************************************
    !* Wilson B matrix of caffeine against central finite
    !* differences of the coordinate values (max. dev. < 1e-6).
    !***************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    type(intcoord_set) :: prim
    real(wp),allocatable :: bmat(:,:),xp(:,:),qp(:),qm(:)
    real(wp),parameter :: step = 1.0e-5_wp
    real(wp) :: maxdev
    integer :: n3,k,ia,ix,nq

    call get_testmol('caffeine',mol)
    call get_prims(mol,prim)
    if (allocated(error)) return
    call check(error,count(prim%kind == ic_dihedral) > 0,'no dihedrals for caffeine')
    if (allocated(error)) return
    n3 = 3*mol%nat
    nq = prim%ncoords
    allocate (bmat(nq,n3),qp(nq),qm(nq))
    allocate (xp(3,mol%nat))
    call prim%bmatrix(mol%xyz,bmat)
    maxdev = 0.0_wp
    do k = 1,n3
      ia = (k-1)/3+1
      ix = k-3*(ia-1)
      xp = mol%xyz
      xp(ix,ia) = xp(ix,ia)+step
      call prim%values(xp,qp)
      xp(ix,ia) = xp(ix,ia)-2.0_wp*step
      call prim%values(xp,qm)
      qp = qp-qm
      call prim%wrap(qp)
      qp = qp/(2.0_wp*step)
      maxdev = max(maxdev,maxval(abs(qp-bmat(:,k))))
    end do
    call check(error,maxdev < 1.0e-6_wp,'B matrix deviates from finite differences')
    if (allocated(error)) write (*,*) 'max. deviation',maxdev
  end subroutine test_bmat_fd

!========================================================================================!

  subroutine test_fragments(error)
    !***********************************************
    !* Water dimer: two covalent fragments.
    !***********************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    integer,allocatable :: adj(:,:),frag(:)
    integer :: ncomp

    call set_mol(wdim_nat,wdim_at,wdim_xyz,mol)
    call covalent_adjacency(mol%at,mol%xyz,adj)
    call setup_fragments(mol%nat,adj,frag)
    ncomp = maxval(frag)
    call check(error,ncomp,2)
    if (allocated(error)) return
    call check(error,all(frag(1:3) == 1).and.all(frag(4:6) == 2),'wrong fragment labels')
    if (allocated(error)) return
    call check(error,intopt_max_covalent_neighbours(mol),2)
  end subroutine test_fragments

!========================================================================================!

  subroutine test_organic(error)
    !*************************************************
    !* Element rule of the automatic engine choice.
    !*************************************************
    type(error_type),allocatable,intent(out) :: error
    call check(error,all(intopt_organic([1,5,6,7,8,9,14,15,16,17,32,33,34,35,50,51,52,53])), &
    &          'organic element rejected')
    if (allocated(error)) return
    call check(error,.not.any(intopt_organic([2,3,4,10,11,12,13,18,26,27,29,30,31,36,49,54,80])), &
    &          'non-organic element accepted')
  end subroutine test_organic

!========================================================================================!

  subroutine run_intopt(mol,error,e_ref)
    !*****************************************************
    !* GFN-FF single point plus intopt; checks io == 0
    !* and the final energy against e_ref (1e-5 Eh), or
    !* only an energy lowering if e_ref is absent.
    !*****************************************************
    type(coord),intent(inout) :: mol
    type(error_type),allocatable,intent(out) :: error
    real(wp),intent(in),optional :: e_ref
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    real(wp) :: energy,e0
    real(wp),allocatable :: grad(:,:)
    integer :: io

    call sett%create('gfnff')
    call calc%add(sett)
    allocate (grad(3,mol%nat))
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return
    e0 = energy
    call intopt(mol,calc,energy,grad,.false.,.false.,io,'intopt_test.log.xyz')
    call check(error,io,0)
    if (allocated(error)) return
    if (present(e_ref)) then
      call check(error,energy,e_ref,thr=1.0e-5_wp)
    else
      call check(error,energy < e0,'energy did not decrease')
    end if
  end subroutine run_intopt

  subroutine test_intopt_caffeine(error)
    !*************************************************
    !* intopt on caffeine (reference: ANCopt energy).
    !*************************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    call get_testmol('caffeine',mol)
    call run_intopt(mol,error,-4.677639684_wp)
  end subroutine test_intopt_caffeine

  subroutine test_intopt_methane(error)
    !*************************************************
    !* intopt on methane (reference: ANCopt energy).
    !*************************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    call get_testmol('methane',mol)
    call run_intopt(mol,error,-0.630873310757319_wp)
  end subroutine test_intopt_methane

  subroutine test_intopt_wdimer(error)
    !*****************************************************
    !* intopt on the water dimer (fragment T/R rows);
    !* only convergence and an energy lowering are checked.
    !*****************************************************
    type(error_type),allocatable,intent(out) :: error
    type(coord) :: mol
    call set_mol(wdim_nat,wdim_at,wdim_xyz,mol)
    call run_intopt(mol,error)
  end subroutine test_intopt_wdimer

  subroutine test_intopt_parallel(error)
    !*****************************************************
    !* Four concurrent intopt runs on differently
    !* distorted caffeine copies (own mol/calc each);
    !* all must reach the ANCopt reference energy.
    !*****************************************************
    type(error_type),allocatable,intent(out) :: error
    integer,parameter :: njob = 4
    real(wp),parameter :: e_ref = -4.677639684_wp
    type(calcdata) :: calc
    type(calcdata),allocatable :: calcs(:)
    type(calculation_settings) :: sett
    type(coord),allocatable :: mols(:)
    real(wp),allocatable :: grads(:,:,:)
    real(wp) :: energies(njob)
    integer :: ios(njob),i,j,io

    call sett%create('gfnff')
    call calc%add(sett)
    allocate (calcs(njob),mols(njob))
    do i = 1,njob
      call calcs(i)%copy(calc)
      call get_testmol('caffeine',mols(i))
      do j = 1,mols(i)%nat
        mols(i)%xyz(:,j) = mols(i)%xyz(:,j)+0.02_wp*real(i,wp)*sin(real(3*j+i,wp))
      end do
    end do
    allocate (grads(3,mols(1)%nat,njob),source=0.0_wp)
    !$omp parallel do num_threads(njob) default(shared) private(i,io) schedule(static,1)
    do i = 1,njob
      call engrad(mols(i),calcs(i),energies(i),grads(:,:,i),io)
      call intopt(mols(i),calcs(i),energies(i),grads(:,:,i),.false.,.false.,ios(i), &
      &           'intopt_test.log.xyz')
      if (io /= 0) ios(i) = -99
    end do
    !$omp end parallel do
    do i = 1,njob
      call check(error,ios(i),0)
      if (allocated(error)) return
      call check(error,energies(i),e_ref,thr=1.0e-5_wp)
      if (allocated(error)) return
    end do
  end subroutine test_intopt_parallel

!========================================================================================!
!========================================================================================!
end module test_intopt
