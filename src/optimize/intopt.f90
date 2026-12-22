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
!
! Ported from the xtb code (github.com/grimme-lab/xtb, src/optimizer_internal.f90,
! intopt engine by S. Grimme, 2026) under the LGPL-3.0 licence. intopt is a
! re-implementation of the minimum search of Sella 2.6.0 (E. D. Hermes,
! K. Sargsyan, H. N. Najm, J. Zador, J. Chem. Theory Comput. 18, 6974 (2022);
! https://github.com/zadorlab/sella, LGPL-3.0).
!================================================================================!

!> Quasi-Newton minimisation in redundant internal coordinates (intopt).
!>
!> * redundant primitives (bonds, angles, linear bends, dihedrals) of the
!>   covalent graph,
!> * translation and linearised rotation coordinates of every covalent
!>   fragment (TRIC-like, re-referenced every cycle),
!> * diagonal Fischer-Almloef guess Hessian projected onto the range of B,
!> * TS-BFGS update of the full redundant Hessian, never reset,
!> * quasi-Newton step with |eigenvalues| in the non-redundant subspace and a
!>   level shift that limits the largest internal-coordinate change,
!> * Sella's trust-radius rules for minimisations (no step rejection),
!> * iterative back-transformation with a cap on the largest atom
!>   displacement.
!>
!> Fixed atoms and periodic systems are not supported; intopt then returns
!> iostatus = -2 without moving the atoms and the caller falls back to ANCopt.
module intopt_module
  use,intrinsic :: ieee_arithmetic,only:ieee_is_nan
  use crest_parameters,only:wp,stdout,aatoau,autokcal,pi,int64
  use crest_calculator,only:calcdata,engrad
  use strucrd,only:coord
  use optimize_utils,only:get_optthr,print_optsummary,print_optiter,print_convd
  use modelhessian_core,only:covrad_2009
  use adjacency,only:setup_fragments
  use geo,only:crosp
  use molecule_intcoords
  implicit none
  private

  public :: intopt
  public :: intopt_organic
  public :: intopt_max_covalent_neighbours

!>-- Sella defaults for minima (rs = 'mis', method = 'qn')
  real(wp),parameter :: delta0 = 0.1_wp       !> initial trust radius (Angstrom / rad)
  real(wp),parameter :: delta_min = 1.0e-4_wp
  real(wp),parameter :: sigma_inc = 1.15_wp,sigma_dec = 0.90_wp
  real(wp),parameter :: rho_inc = 1.035_wp,rho_dec = 100.0_wp

!>-- per-call work space, allocated once at the largest size
  type :: iopt_work
    integer :: nat = 0
    integer :: n3 = 0
    integer :: np = 0    !> primitives
    integer :: nfr = 0   !> fragment translation/rotation rows
    integer :: nq = 0    !> np + nfr
    integer :: nf = 0    !> current non-redundant dimension (<= n3)
    integer :: lwork = 0
    integer :: liwork = 0
    real(wp),allocatable :: bq(:,:)     !> (nq,n3) B matrix
    real(wp),allocatable :: basis(:,:)  !> (nq,n3) columns 1:nf span range(B)
    real(wp),allocatable :: binvt(:,:)  !> (nq,n3) (B^+)^T
    real(wp),allocatable :: u(:,:)      !> (nq,n3) scratch
    real(wp),allocatable :: h(:,:)      !> (nq,nq) redundant Hessian
    real(wp),allocatable :: hf(:,:)     !> (n3,n3) block 1:nf = basis^T h basis
    real(wp),allocatable :: wm(:,:)     !> (n3,n3) eigenvector scratch
    real(wp),allocatable :: ev(:)       !> (n3) eigenvalues
    real(wp),allocatable :: vf1(:),vf2(:),vf3(:)          !> (n3) scratch
    real(wp),allocatable :: vq1(:),vq2(:),vq3(:),vq4(:)   !> (nq) scratch
    real(wp),allocatable :: xw(:,:),x1(:,:),dx(:,:)       !> (3,nat) scratch
    real(wp),allocatable :: bl(:,:),blold(:,:)            !> (nfr,n3) fragment rows
    real(wp),allocatable :: work(:)
    integer,allocatable :: iwork(:)
  end type iopt_work

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  subroutine intopt(mol,calc,etot,grd,pr,wr,iostatus,logfile)
    !*************************************************************************
    !* Geometry optimization in redundant internal coordinates (intopt).
    !*
    !* Input/Output:
    !*      mol  - molecule, Cartesian coordinates in Bohr; overwritten with
    !*             the optimized (or, if not converged, the last evaluated)
    !*             geometry
    !*     calc  - calculation settings; get_optthr may set calc%maxcycle,
    !*             calc%iopt%dxmax and calc%iopt%htr are read
    !*     etot  - on input the energy of the input geometry,
    !*             on output the final energy
    !*      grd  - Cartesian gradient of the final geometry
    !*       pr  - printout
    !*       wr  - write the trajectory to logfile
    !*  iostatus - 0 converged, >0 not converged (number of cycles),
    !*             -1 error during the optimization,
    !*             -2 system not handled by intopt (nothing was moved;
    !*                the caller should use another engine)
    !*   logfile - name of the trajectory file
    !*************************************************************************
    implicit none
    type(coord),intent(inout) :: mol
    type(calcdata) :: calc
    real(wp),intent(inout) :: etot
    real(wp),intent(inout) :: grd(3,mol%nat)
    logical,intent(in) :: pr
    logical,intent(in) :: wr
    integer,intent(out) :: iostatus
    character(len=*),intent(in) :: logfile

    type(intcoord_set) :: prim
    type(iopt_work) :: wk
    integer,allocatable :: frag(:)
    real(wp),allocatable :: q(:),qold(:),gq(:),gqold(:),h0(:),w(:)
    real(wp),allocatable :: s(:),sact(:),yv(:),xold(:,:)
    integer :: nat,n3,np,nq,nfr,ncomp,maxcn,nf0,tight,maxopt
    integer :: iter,niter,i,f,nfa,info,io,ilog
    real(wp) :: ethr,gthr,energy,eold,echng,gnorm,delta,rho,dfpred,smax,dmax,pdev
    real(wp) :: dxcap,htr,estart
    logical :: have_step,conv,ok,wrext,econv,gconv
    integer(int64) :: c0,c1,crate
    real(wp) :: tm(6)
    external :: dgemv
    real(wp),external :: ddot

    iostatus = 0
    if (mol%nat == 1) return
!>-- fixed atoms and periodicity are handled by the dispatcher (safety net)
    if (calc%nfreeze > 0.or.allocated(mol%lat).or.mol%nat < 1) then
      iostatus = -2
      return
    end if

    nat = mol%nat
    n3 = 3*nat
    tight = calc%optlev
    call get_optthr(nat,tight,calc,ethr,gthr)
    maxopt = calc%maxcycle
    dxcap = calc%iopt%dxmax
    htr = calc%iopt%htr

!>-- primitives of the covalent graph and the covalent fragments
    !$omp critical
    allocate (frag(nat),source=0)
    !$omp end critical
    call build_primitives(mol%at,mol%xyz,prim,ncomp,frag,maxcn)
    np = prim%ncoords
    nfr = 0
    if (ncomp > 1) then
      do f = 1,ncomp
        nfa = count(frag == f)
        if (nfa > 1) then
          nfr = nfr+6
        else
          nfr = nfr+3
        end if
      end do
    end if
    nq = np+nfr
    if (nq < 1) then
      iostatus = -2
      call cleanup()
      return
    end if

    call work_allocate(wk,nat,np,nfr)
    !$omp critical
    allocate (q(nq),qold(nq),gq(nq),gqold(nq),h0(nq),w(nq),s(nq),sact(nq),yv(nq), &
    &         source=0.0_wp)
    allocate (xold(3,nat),source=0.0_wp)
    !$omp end critical

!>-- weights of the max-internal-step criterion: lengths in Angstrom, angles in rad
    w(:) = 1.0_wp/aatoau
    do i = 1,np
      if (prim%kind(i) /= ic_bond) w(i) = 1.0_wp
    end do

!>-- initial Hessian P diag(h0) P on the range of B
    if (nfr > 0) call fragment_rows(nat,mol%xyz,frag,ncomp,nfr,wk%bl)
    call bmat_all(prim,wk,mol%xyz)
    call nonredundant_basis(wk,info)
    if (info /= 0.or.wk%nf < 1) then
      iostatus = -2
      call cleanup()
      return
    end if
    nf0 = wk%nf
    if (np > 0) call fa_guess(prim,mol%at,mol%xyz,h0(1:np))
    h0(np+1:nq) = htr
    call init_hessian(wk,h0)

    if (pr) then
      call print_optsummary(calc,tight,nf0,maxopt,0,ethr,gthr,.false.,wr, &
      &                     iopt=[ncomp,nfr,np,maxcn],trust0=delta0)
    end if

    ilog = -1
    wrext = mol%wrextxyz
    if (wr) then
      mol%wrextxyz = calc%logextxyz
      open (newunit=ilog,file=logfile)
    end if

    delta = delta0
    xold(:,:) = mol%xyz(:,:)
    if (nfr > 0) wk%blold(:,:) = wk%bl(:,:)
    s(:) = 0.0_wp
    have_step = .false.
    eold = etot
    estart = etot
    energy = etot
    echng = 0.0_wp
    dfpred = 0.0_wp
    conv = .false.
    niter = 0
    tm(:) = 0.0_wp
    call system_clock(c0,crate)

!>======================================================================
    main_loop: do iter = 1,maxopt
!>======================================================================
      niter = iter
!>-- energy and gradient
      call engrad(mol,calc,energy,grd,io)
      if (io /= 0) then
        iostatus = -1
        exit main_loop
      end if
      if (wr) call mol%appendlog(ilog,energy)
      call lap(1)

!>-- internal coordinates, gradient and basis at this geometry; the
!>   fragment rotations are re-referenced to the current geometry
!>   (the first cycle reuses the setup, the geometry is the same)
      if (iter > 1) then
        if (nfr > 0) call fragment_rows(nat,mol%xyz,frag,ncomp,nfr,wk%bl)
        call bmat_all(prim,wk,mol%xyz)
        call nonredundant_basis(wk,info)
        if (info /= 0.or.wk%nf < 1) then
          iostatus = -1
          exit main_loop
        end if
      end if
      call eval_all(prim,nfr,nat,wk%bl,mol%xyz,q)
      call dgemv('N',nq,n3,1.0_wp,wk%binvt,nq,grd,1,0.0_wp,gq,1)
      gnorm = norm2(grd)
      echng = energy-eold
!>-- Hessian projected onto the current non-redundant basis
      call project_hessian(wk)
      call lap(2)

      if (have_step) then
!>-- secant pair of the step actually taken; fragment rows in the
!>   reference of the previous geometry, where they are exactly linear
        sact(1:np) = q(1:np)-qold(1:np)
        call prim%wrap(sact)
        if (nfr > 0) then
          wk%dx(:,:) = mol%xyz(:,:)-xold(:,:)
          call dgemv('N',nfr,n3,1.0_wp,wk%blold,nfr,wk%dx,1,0.0_wp,sact(np+1),1)
        end if
        yv(:) = gq(:)-gqold(:)
        call ts_bfgs_update(wk,sact,yv)
!>-- trust radius (Sella rules for minima)
        if (abs(dfpred) > 1.0e-14_wp*max(abs(eold),1.0_wp)) then
          rho = echng/dfpred
          smax = wmaxabs(nq,w,s)
          if (rho < 1.0_wp/rho_dec.or.rho > rho_dec) then
            delta = max(sigma_dec*smax,delta_min)
          else if (rho > 1.0_wp/rho_inc.and.rho < rho_inc) then
            delta = max(sigma_inc*smax,delta)
          end if
        end if
      end if
      call lap(3)

!>-- cycle printout in the layout of the other engines; the predicted
!>   change is the quadratic model of the step that led here
      if (pr) then
        call print_optiter(iter)
        write (stdout,'(" * total energy  :",f14.7,1x,"Eh")',advance='no') energy
        write (stdout,'(5x,"change ΔE",e18.7,1x,"Eh")') echng
        write (stdout,'(3x,"gradient norm :",f14.7,1x,"Eh/α")',advance='no') gnorm
        write (stdout,'(3x,"predicted",e18.7)',advance='no') dfpred
        if (have_step.and.abs(echng) > 0.0_wp) then
          pdev = (dfpred-echng)/echng*100.0_wp
          if (abs(pdev) < 1000.0_wp) then
            write (stdout,'(1x,"(",f7.2,"%)")') pdev
          else
            write (stdout,'(1x,"(*******%)")')
          end if
        else
          write (stdout,'(a)') ''
        end if
      end if

!>-- convergence (energy and gradient thresholds; the energy must not have risen)
      econv = abs(echng) < ethr
      gconv = gnorm < gthr
      if (have_step.and.econv.and.gconv.and.echng < 1.0e-10_wp) then
        if (pr) call print_convd(econv,gconv)
        conv = .true.
        exit main_loop
      end if

!>-- quasi-Newton step restricted by the largest internal-coordinate change
      call lap(6)
      call qn_step(wk,gq,w,delta,s,info)
      if (info /= 0) then
        iostatus = -1
        exit main_loop
      end if
      call lap(4)

!>-- realise the step in Cartesian coordinates
      xold(:,:) = mol%xyz(:,:)
      qold(:) = q(:)
      gqold(:) = gq(:)
      eold = energy
      if (nfr > 0) wk%blold(:,:) = wk%bl(:,:)
      call back_transform(prim,wk,mol%xyz,q,s,ok)
!>-- limit the largest Cartesian atom displacement
      do i = 1,3
        dmax = max_displacement(nat,mol%xyz,xold)
        if (dmax <= 1.05_wp*dxcap) exit
        s(:) = s(:)*(dxcap/dmax)
        mol%xyz(:,:) = xold(:,:)
        call back_transform(prim,wk,mol%xyz,q,s,ok)
      end do
      call dgemv('N',nq,nq,1.0_wp,wk%h,nq,s,1,0.0_wp,wk%vq1,1)
      dfpred = ddot(nq,gq,1,s,1)+0.5_wp*ddot(nq,s,1,wk%vq1,1)
      have_step = .true.
      call lap(5)
!>-- step just taken: largest weighted internal change, trust radius,
!>   largest atom displacement, closest approach of an angle to linear
      if (pr) then
        write (stdout,'(3x,"max. int. step:",f14.7,1x,"Å/rad")',advance='no') wmaxabs(nq,w,s)
        write (stdout,'(2x,"trust rad",f18.7)') delta
        write (stdout,'(3x,"maximum displ.:",f14.7,1x,"α")',advance='no') &
        & max_displacement(nat,mol%xyz,xold)
        write (stdout,'(6x,"lin.margin",f17.2,1x,"deg")') lin_margin(prim,mol%xyz)*180.0_wp/pi
        call print_convd(econv,gconv)
        flush (stdout)
      end if
!>======================================================================
    end do main_loop
!>======================================================================

    if (wr) close (ilog)
    mol%wrextxyz = wrext

    if (iostatus == 0) then
      etot = energy
      if (conv) then
        iostatus = 0
      else
!>-- return the last evaluated geometry (its energy and gradient are etot, grd)
        if (have_step) mol%xyz(:,:) = xold(:,:)
        iostatus = max(min(niter,maxopt),1)
      end if
    else
      etot = energy
    end if

    if (pr) then
      if (iostatus == 0) then
        write (stdout,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "GEOMETRY OPTIMIZATION CONVERGED AFTER",niter,"ITERATIONS"
      else if (iostatus > 0) then
        write (stdout,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN",iostatus,"ITERATIONS"
      else
        write (stdout,'(/,3x,"***",1x,a,1x,"***",/)') &
          "GEOMETRY RELAXATION FAILED"
      end if
      write (stdout,'(72("-"))')
      write (stdout,'(1x,"total energy gain   :",F18.7,1x,"Eh",F14.4,1x,"kcal/mol")') &
        etot-estart,(etot-estart)*autokcal
      write (stdout,'(1x,"wall time (s)       :",3x,"energy+gradient",f10.2,3x,"optimizer",f10.2)') &
        tm(1),sum(tm(2:6))
      write (stdout,'(1x,"optimizer split (s) :",1x,"coords",f8.2,1x,"update",f8.2,1x, &
      &  "step",f8.2,1x,"backtr",f8.2,1x,"misc",f8.2)') tm(2),tm(3),tm(4),tm(5),tm(6)
      write (stdout,'(72("-"))')
    end if

    call cleanup()

  contains

    subroutine lap(k)
      !*********************************************
      !* Add the wall time since the last lap to tm(k).
      !*********************************************
      integer,intent(in) :: k
      call system_clock(c1)
      if (crate > 0) tm(k) = tm(k)+real(c1-c0,wp)/real(crate,wp)
      c0 = c1
    end subroutine lap

    subroutine cleanup()
      !*********************************************
      !* Release all arrays of this intopt call.
      !*********************************************
      call prim%deallocate()
      call work_deallocate(wk)
      !$omp critical
      if (allocated(frag)) deallocate (frag)
      if (allocated(q)) deallocate (q)
      if (allocated(qold)) deallocate (qold)
      if (allocated(gq)) deallocate (gq)
      if (allocated(gqold)) deallocate (gqold)
      if (allocated(h0)) deallocate (h0)
      if (allocated(w)) deallocate (w)
      if (allocated(s)) deallocate (s)
      if (allocated(sact)) deallocate (sact)
      if (allocated(yv)) deallocate (yv)
      if (allocated(xold)) deallocate (xold)
      !$omp end critical
    end subroutine cleanup

  end subroutine intopt

!========================================================================================!

  elemental logical function intopt_organic(z)
    !*********************************************************************
    !* Main-group 'organic' elements for the automatic engine choice:
    !* H, B-F, Si-Cl, Ge-Br, Se, Sn-I (As, Sb, Te are included as part
    !* of the Ge-Br and Sn-I ranges).
    !*********************************************************************
    implicit none
    integer,intent(in) :: z
    intopt_organic = z == 1.or.(z >= 5.and.z <= 9).or.(z >= 14.and.z <= 17) &
       &         .or.(z >= 32.and.z <= 35).or.(z >= 50.and.z <= 53)
  end function intopt_organic

!========================================================================================!

  function intopt_max_covalent_neighbours(mol) result(nmax)
    !*********************************************************************
    !* Largest number of covalent neighbours of any atom in the covalent
    !* graph used by intopt (D3 covalent radii); 0 for an empty molecule.
    !*********************************************************************
    implicit none
    type(coord),intent(in) :: mol
    integer :: nmax
    integer,allocatable :: adj(:,:)
    nmax = 0
    if (mol%nat < 1) return
    call covalent_adjacency(mol%at(1:mol%nat),mol%xyz(:,1:mol%nat),adj)
    nmax = maxval(sum(adj,1))
    !$omp critical
    deallocate (adj)
    !$omp end critical
  end function intopt_max_covalent_neighbours

!========================================================================================!

  subroutine build_primitives(at,xyz,prim,ncomp,frag,maxcn)
    !*********************************************************************
    !* Redundant primitives of the covalent graph and the covalent
    !* fragments (each fragment later gets its own T/R coordinates).
    !* Output: prim       primitive definitions
    !*         ncomp      number of covalent fragments
    !*         frag(nat)  fragment index of every atom
    !*         maxcn      largest number of covalent neighbours
    !*********************************************************************
    implicit none
    integer,intent(in) :: at(:)
    real(wp),intent(in) :: xyz(:,:)
    type(intcoord_set),intent(inout) :: prim
    integer,intent(out) :: ncomp
    integer,intent(out) :: frag(:)
    integer,intent(out) :: maxcn
    integer,allocatable :: adj(:,:),fr(:)

    call covalent_adjacency(at,xyz,adj)
    maxcn = maxval(sum(adj,1))
    call setup_fragments(size(at),adj,fr)
    frag(:) = fr(:)
    ncomp = maxval(fr)
    call prim%setup(adj,xyz)
    !$omp critical
    deallocate (adj,fr)
    !$omp end critical
  end subroutine build_primitives

!========================================================================================!

  subroutine work_allocate(wk,nat,np,nfr)
    !***************************************************************
    !* Allocate the work space for nat atoms, np primitives and nfr
    !* fragment rows, including the dsyevd work arrays for n = 3*nat.
    !***************************************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    integer,intent(in) :: nat,np,nfr
    integer :: n3,nq,info,iwq(1)
    real(wp) :: wq(1)
    external :: dsyevd

    n3 = 3*nat
    nq = np+nfr
    wk%nat = nat
    wk%n3 = n3
    wk%np = np
    wk%nfr = nfr
    wk%nq = nq
    wk%nf = 0
    !$omp critical
    allocate (wk%bq(nq,n3),wk%basis(nq,n3),wk%binvt(nq,n3),wk%u(nq,n3),source=0.0_wp)
    allocate (wk%h(nq,nq),source=0.0_wp)
    allocate (wk%hf(n3,n3),wk%wm(n3,n3),source=0.0_wp)
    allocate (wk%ev(n3),wk%vf1(n3),wk%vf2(n3),wk%vf3(n3),source=0.0_wp)
    allocate (wk%vq1(nq),wk%vq2(nq),wk%vq3(nq),wk%vq4(nq),source=0.0_wp)
    allocate (wk%xw(3,nat),wk%x1(3,nat),wk%dx(3,nat),source=0.0_wp)
    allocate (wk%bl(nfr,n3),wk%blold(nfr,n3),source=0.0_wp)
    !$omp end critical

!>-- workspace query for the largest eigenproblem (3N x 3N)
    call dsyevd('V','U',n3,wk%wm,n3,wk%ev,wq,-1,iwq,-1,info)
    wk%lwork = max(int(wq(1)),1+6*n3+2*n3*n3)
    wk%liwork = max(iwq(1),3+5*n3)
    !$omp critical
    allocate (wk%work(wk%lwork),source=0.0_wp)
    allocate (wk%iwork(wk%liwork),source=0)
    !$omp end critical
  end subroutine work_allocate

!========================================================================================!

  subroutine work_deallocate(wk)
    !**************************************
    !* Release the intopt work space.
    !**************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    !$omp critical
    if (allocated(wk%bq)) deallocate (wk%bq)
    if (allocated(wk%basis)) deallocate (wk%basis)
    if (allocated(wk%binvt)) deallocate (wk%binvt)
    if (allocated(wk%u)) deallocate (wk%u)
    if (allocated(wk%h)) deallocate (wk%h)
    if (allocated(wk%hf)) deallocate (wk%hf)
    if (allocated(wk%wm)) deallocate (wk%wm)
    if (allocated(wk%ev)) deallocate (wk%ev)
    if (allocated(wk%vf1)) deallocate (wk%vf1)
    if (allocated(wk%vf2)) deallocate (wk%vf2)
    if (allocated(wk%vf3)) deallocate (wk%vf3)
    if (allocated(wk%vq1)) deallocate (wk%vq1)
    if (allocated(wk%vq2)) deallocate (wk%vq2)
    if (allocated(wk%vq3)) deallocate (wk%vq3)
    if (allocated(wk%vq4)) deallocate (wk%vq4)
    if (allocated(wk%xw)) deallocate (wk%xw)
    if (allocated(wk%x1)) deallocate (wk%x1)
    if (allocated(wk%dx)) deallocate (wk%dx)
    if (allocated(wk%bl)) deallocate (wk%bl)
    if (allocated(wk%blold)) deallocate (wk%blold)
    if (allocated(wk%work)) deallocate (wk%work)
    if (allocated(wk%iwork)) deallocate (wk%iwork)
    !$omp end critical
  end subroutine work_deallocate

!========================================================================================!

  subroutine nonredundant_basis(wk,info)
    !*********************************************************************
    !* Orthonormal basis of the range of B and the generalised inverse.
    !* The non-zero spectrum of B B^T equals that of B^T B (3N x 3N):
    !*   B^T B = V L V^T,  basis = B V L^-1/2,  binvt = basis L^-1/2 V^T
    !* Eigenvalues above 1e-8 times the largest are kept.
    !* Input:  wk%bq
    !* Output: wk%basis(:,1:nf), wk%binvt, wk%nf; info from dsyevd
    !*********************************************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    integer,intent(out) :: info
    integer :: n3,nq,nf,i,k
    real(wp) :: thr,sq
    external :: dgemm,dsyevd

    n3 = wk%n3
    nq = wk%nq
    wk%nf = 0
    call dgemm('T','N',n3,n3,nq,1.0_wp,wk%bq,nq,wk%bq,nq,0.0_wp,wk%wm,n3)
    call dsyevd('V','U',n3,wk%wm,n3,wk%ev,wk%work,wk%lwork,wk%iwork,wk%liwork,info)
    if (info /= 0) return
    thr = 1.0e-8_wp*maxval(wk%ev(1:n3))
!>-- keep the selected eigenvectors, scaled by L^-1/2, in the first nf columns
    nf = 0
    do i = 1,n3
      if (wk%ev(i) > thr) then
        nf = nf+1
        sq = 1.0_wp/sqrt(wk%ev(i))
        do k = 1,n3
          wk%wm(k,nf) = wk%wm(k,i)*sq
        end do
      end if
    end do
    wk%nf = nf
    if (nf < 1) return
    call dgemm('N','N',nq,nf,n3,1.0_wp,wk%bq,nq,wk%wm,n3,0.0_wp,wk%basis,nq)
    call dgemm('N','T',nq,n3,nf,1.0_wp,wk%basis,nq,wk%wm,n3,0.0_wp,wk%binvt,nq)
  end subroutine nonredundant_basis

!========================================================================================!

  subroutine init_hessian(wk,h0)
    !*****************************************************
    !* Initial redundant Hessian h = U (U^T diag(h0) U) U^T
    !* with U = wk%basis(:,1:nf).
    !*****************************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    real(wp),intent(in) :: h0(:)
    integer :: nq,nf,n3,k
    external :: dgemm

    nq = wk%nq
    nf = wk%nf
    n3 = wk%n3
    do k = 1,nf
      wk%u(1:nq,k) = h0(1:nq)*wk%basis(1:nq,k)
    end do
    call dgemm('T','N',nf,nf,nq,1.0_wp,wk%basis,nq,wk%u,nq,0.0_wp,wk%hf,n3)
    call dgemm('N','N',nq,nf,nf,1.0_wp,wk%basis,nq,wk%hf,n3,0.0_wp,wk%u,nq)
    call dgemm('N','T',nq,nq,nf,1.0_wp,wk%u,nq,wk%basis,nq,0.0_wp,wk%h,nq)
  end subroutine init_hessian

!========================================================================================!

  subroutine project_hessian(wk)
    !*********************************************
    !* Projected Hessian hf = basis^T h basis.
    !*********************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    integer :: nq,nf,n3
    external :: dgemm
    nq = wk%nq
    nf = wk%nf
    n3 = wk%n3
    call dgemm('N','N',nq,nf,nq,1.0_wp,wk%h,nq,wk%basis,nq,0.0_wp,wk%u,nq)
    call dgemm('T','N',nf,nf,nq,1.0_wp,wk%basis,nq,wk%u,nq,0.0_wp,wk%hf,n3)
  end subroutine project_hessian

!========================================================================================!

  subroutine qn_step(wk,gq,w,delta,s,info)
    !*********************************************************************
    !* Quasi-Newton step s(nq) with |eigenvalues| of the projected
    !* Hessian and a level shift alpha >= 0 (bisection) such that the
    !* largest weighted internal-coordinate change max|w*s| <= delta.
    !* Input:  wk%hf, wk%basis, gq(nq), w(nq), delta
    !* Output: s(nq); info from dsyevd
    !*********************************************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    real(wp),intent(in),contiguous :: gq(:)
    real(wp),intent(in) :: w(:),delta
    real(wp),intent(out),contiguous :: s(:)
    integer,intent(out) :: info
    real(wp) :: alo,ahi,a
    integer :: nq,nf,n3,it,k
    external :: dgemm,dgemv,dsyevd

    nq = wk%nq
    nf = wk%nf
    n3 = wk%n3
    do k = 1,nf
      wk%wm(1:nf,k) = wk%hf(1:nf,k)
    end do
    call dsyevd('V','U',nf,wk%wm,n3,wk%ev,wk%work,wk%lwork,wk%iwork,wk%liwork,info)
    if (info /= 0) return
    do k = 1,nf
      wk%ev(k) = max(abs(wk%ev(k)),1.0e-10_wp)
    end do
!>-- vg = V^T (basis^T gq) in vf2, u = basis V
    call dgemv('T',nq,nf,1.0_wp,wk%basis,nq,gq,1,0.0_wp,wk%vf1,1)
    call dgemv('T',nf,nf,1.0_wp,wk%wm,n3,wk%vf1,1,0.0_wp,wk%vf2,1)
    call dgemm('N','N',nq,nf,nf,1.0_wp,wk%basis,nq,wk%wm,n3,0.0_wp,wk%u,nq)

    call step_of(0.0_wp)
    if (wmaxabs(nq,w,s) > delta) then
!>-- bisection on alpha: the constraint value decreases with alpha
      alo = 0.0_wp
      ahi = max(1.0e-6_wp,maxval(wk%ev(1:nf)))
      call step_of(ahi)
      it = 0
      do while (wmaxabs(nq,w,s) > delta.and.it < 1000)
        alo = ahi
        ahi = 4.0_wp*ahi
        call step_of(ahi)
        it = it+1
      end do
      do it = 1,100
        a = 0.5_wp*(alo+ahi)
        call step_of(a)
        if (wmaxabs(nq,w,s) > delta) then
          alo = a
        else
          ahi = a
        end if
        if (ahi-alo < 1.0e-10_wp*max(1.0_wp,ahi)) exit
      end do
      call step_of(ahi)
    end if

  contains

    subroutine step_of(alpha)
      !*******************************************
      !* s = -u (vg / (lambda + alpha))
      !*******************************************
      real(wp),intent(in) :: alpha
      integer :: j
      do j = 1,nf
        wk%vf1(j) = wk%vf2(j)/(wk%ev(j)+alpha)
      end do
      call dgemv('N',nq,nf,-1.0_wp,wk%u,nq,wk%vf1,1,0.0_wp,s,1)
    end subroutine step_of

  end subroutine qn_step

!========================================================================================!

  subroutine ts_bfgs_update(wk,s,y)
    !*********************************************************************
    !* TS-BFGS rank-two update (Sella, Bofill type) of the redundant
    !* Hessian wk%h for one secant pair (s,y); the projected Hessian
    !* wk%hf is updated consistently. |H| is evaluated in the
    !* non-redundant subspace, where s lies.
    !*********************************************************************
    implicit none
    type(iopt_work),intent(inout) :: wk
    real(wp),intent(in),contiguous :: s(:),y(:)
    real(wp) :: xs,jts,sy,sb
    integer :: nq,nf,n3,k,info
    external :: dgemv,dsyevd
    real(wp),external :: ddot

    nq = wk%nq
    nf = wk%nf
    n3 = wk%n3
    if (norm2(s(1:nq)) < 1.0e-8_wp) return
    do k = 1,nf
      wk%wm(1:nf,k) = wk%hf(1:nf,k)
    end do
    call dsyevd('V','U',nf,wk%wm,n3,wk%ev,wk%work,wk%lwork,wk%iwork,wk%liwork,info)
    if (info /= 0) return
!>-- j = y - h s (vq1)
    call dgemv('N',nq,nq,1.0_wp,wk%h,nq,s,1,0.0_wp,wk%vq1,1)
    wk%vq1(1:nq) = y(1:nq)-wk%vq1(1:nq)
!>-- |H| s = basis V |L| V^T basis^T s (vq2)
    call dgemv('T',nq,nf,1.0_wp,wk%basis,nq,s,1,0.0_wp,wk%vf1,1)
    call dgemv('T',nf,nf,1.0_wp,wk%wm,n3,wk%vf1,1,0.0_wp,wk%vf2,1)
    wk%vf2(1:nf) = abs(wk%ev(1:nf))*wk%vf2(1:nf)
    call dgemv('N',nf,nf,1.0_wp,wk%wm,n3,wk%vf2,1,0.0_wp,wk%vf1,1)
    call dgemv('N',nq,nf,1.0_wp,wk%basis,nq,wk%vf1,1,0.0_wp,wk%vq2,1)
!>-- x = (s.y) y + (s.|H|s) |H|s (vq3), u = x/(x.s) (vq4)
    sy = ddot(nq,s,1,y,1)
    sb = ddot(nq,s,1,wk%vq2,1)
    wk%vq3(1:nq) = sy*y(1:nq)+sb*wk%vq2(1:nq)
    xs = ddot(nq,wk%vq3,1,s,1)
    if (abs(xs) < tiny(1.0_wp)) then
!>-- PSB fallback
      wk%vq4(1:nq) = s(1:nq)/ddot(nq,s,1,s,1)
    else
      wk%vq4(1:nq) = wk%vq3(1:nq)/xs
    end if
    jts = ddot(nq,wk%vq1,1,s,1)
    do k = 1,nq
      wk%h(1:nq,k) = wk%h(1:nq,k)+wk%vq4(1:nq)*wk%vq1(k)+wk%vq1(1:nq)*wk%vq4(k) &
      &            -jts*wk%vq4(1:nq)*wk%vq4(k)
    end do
!>-- same update of the projected Hessian: pu = basis^T u, pj = basis^T j
    call dgemv('T',nq,nf,1.0_wp,wk%basis,nq,wk%vq4,1,0.0_wp,wk%vf1,1)
    call dgemv('T',nq,nf,1.0_wp,wk%basis,nq,wk%vq1,1,0.0_wp,wk%vf2,1)
    do k = 1,nf
      wk%hf(1:nf,k) = wk%hf(1:nf,k)+wk%vf1(1:nf)*wk%vf2(k)+wk%vf2(1:nf)*wk%vf1(k) &
      &             -jts*wk%vf1(1:nf)*wk%vf1(k)
    end do
  end subroutine ts_bfgs_update

!========================================================================================!

  subroutine back_transform(prim,wk,xyz,q0,s,ok)
    !*********************************************************************
    !* Iterative back-transformation: find x with q(x) = q0 + s (chord
    !* iterations with the generalised inverse of the start geometry,
    !* at most 50, tolerance 1e-7 on the Cartesian change).
    !* If the iterations stop without convergence the last iterate is
    !* kept if it is finite, otherwise the first-order step.
    !* Input:  xyz(3,nat) start geometry, q0(nq), s(nq)
    !* Output: xyz(3,nat) new geometry, ok
    !*********************************************************************
    implicit none
    type(intcoord_set),intent(in) :: prim
    type(iopt_work),intent(inout) :: wk
    real(wp),intent(inout) :: xyz(:,:)
    real(wp),intent(in) :: q0(:)
    real(wp),intent(in),contiguous :: s(:)
    logical,intent(out) :: ok
    real(wp) :: rnorm,rold
    integer :: it,n3,nq,nat
    external :: dgemv

    nat = wk%nat
    n3 = wk%n3
    nq = wk%nq
    wk%xw(:,:) = xyz(:,:)
    wk%vq1(1:nq) = q0(1:nq)+s(1:nq)
    call dgemv('T',nq,n3,1.0_wp,wk%binvt,nq,s,1,0.0_wp,wk%dx,1)
    wk%xw(:,:) = wk%xw(:,:)+wk%dx(:,:)
    wk%x1(:,:) = wk%xw(:,:)
    ok = .false.
    rold = huge(1.0_wp)
    do it = 1,50
      call eval_all(prim,wk%nfr,nat,wk%bl,wk%xw,wk%vq2)
      wk%vq3(1:nq) = wk%vq1(1:nq)-wk%vq2(1:nq)
      call prim%wrap(wk%vq3)
      rnorm = norm2(wk%vq3(1:nq))
      if (rnorm > rold.or.ieee_is_nan(rnorm)) exit
      rold = rnorm
      call dgemv('T',nq,n3,1.0_wp,wk%binvt,nq,wk%vq3,1,0.0_wp,wk%dx,1)
      wk%xw(:,:) = wk%xw(:,:)+wk%dx(:,:)
      if (maxval(abs(wk%dx)) < 1.0e-7_wp) then
        ok = .true.
        exit
      end if
    end do
    if (.not.ok) then
      if (rold < huge(1.0_wp).and..not.any(ieee_is_nan(wk%xw))) then
        ok = .true.
      else
        wk%xw(:,:) = wk%x1(:,:)
      end if
    end if
    xyz(:,:) = wk%xw(:,:)
  end subroutine back_transform

!========================================================================================!

  subroutine fa_guess(prim,at,xyz,h0)
    !*********************************************************************
    !* Fischer-Almloef diagonal guess Hessian of the primitives (as in
    !* Sella), atomic units. Covalent radii are the unscaled Pyykko radii
    !* (3/4 of the D3 radii), in Bohr.
    !* Output: h0(ncoords)
    !*********************************************************************
    implicit none
    type(intcoord_set),intent(in) :: prim
    integer,intent(in) :: at(:)
    real(wp),intent(in) :: xyz(:,:)
    real(wp),intent(out) :: h0(:)
    integer,allocatable :: nb(:)
    integer :: ic,i,j,k,l
    real(wp) :: rab,rbc,rcab,rcbc

    !$omp critical
    allocate (nb(size(at)),source=0)
    !$omp end critical
    do ic = 1,prim%ncoords
      if (prim%kind(ic) /= ic_bond) cycle
      nb(prim%atoms(1,ic)) = nb(prim%atoms(1,ic))+1
      nb(prim%atoms(2,ic)) = nb(prim%atoms(2,ic))+1
    end do
    do ic = 1,prim%ncoords
      i = prim%atoms(1,ic)
      j = prim%atoms(2,ic)
      select case (prim%kind(ic))
      case (ic_bond)
        rab = norm2(xyz(:,i)-xyz(:,j))
        h0(ic) = 0.3601_wp*exp(-1.944_wp*(rab-covrad_2009(at(i))-covrad_2009(at(j))))
      case (ic_angle,ic_linbend)
        k = prim%atoms(3,ic)
        rab = norm2(xyz(:,i)-xyz(:,j))
        rbc = norm2(xyz(:,k)-xyz(:,j))
        rcab = covrad_2009(at(i))+covrad_2009(at(j))
        rcbc = covrad_2009(at(k))+covrad_2009(at(j))
        h0(ic) = 0.089_wp+0.11_wp*exp(-0.44_wp*(rab+rbc-rcab-rcbc)) &
           &   /(rcab*rcbc)**(-0.42_wp)
      case (ic_dihedral)
        k = prim%atoms(3,ic)
        rbc = norm2(xyz(:,j)-xyz(:,k))
        rcbc = covrad_2009(at(j))+covrad_2009(at(k))
        l = nb(j)+nb(k)-2
        h0(ic) = 0.0015_wp+14.0_wp*real(max(l,0),wp)**0.57_wp &
           &   *exp(-2.85_wp*(rbc-rcbc))/(rbc*rcbc)**4.0_wp
      case default
        h0(ic) = 0.05_wp
      end select
    end do
    !$omp critical
    deallocate (nb)
    !$omp end critical
  end subroutine fa_guess

!========================================================================================!

  subroutine fragment_rows(nat,xyz,frag,nfrag,nrow,bl)
    !*********************************************************************
    !* Translation and linearised rotation coordinates of every fragment,
    !* referenced to the geometry xyz (TRIC-like, Wang & Song, JCP 144,
    !* 214108 (2016)), as constant B-matrix rows q = bl x:
    !*   T_f = (1/n_f) sum_i x_i
    !*   R_f = r_g I^+ sum_i d_i x x_i,  d_i = x_i^0 - c_f^0,
    !*   I = sum_i (|d_i|^2 1 - d_i d_i^T),  r_g = sqrt(sum_i |d_i|^2 / n_f)
    !* One-atom fragments only get translations; linear fragments get a
    !* rank-two rotation block (pseudo-inverse of I).
    !* Output: bl(nrow,3*nat)
    !*********************************************************************
    implicit none
    integer,intent(in) :: nat,nfrag,nrow
    real(wp),intent(in) :: xyz(3,nat)
    integer,intent(in) :: frag(nat)
    real(wp),intent(out) :: bl(nrow,3*nat)
    integer :: f,i,a,b,k,nf,info,row
    real(wp) :: c(3),d(3),im(3,3),ev(3),ip(3,3),rg,e(3),cr(3),dd,evmax
    real(wp) :: work3(64)
    integer :: iwork3(32)
    external :: dsyevd

    bl(:,:) = 0.0_wp
    row = 0
    do f = 1,nfrag
      nf = 0
      c(:) = 0.0_wp
      do i = 1,nat
        if (frag(i) == f) then
          nf = nf+1
          c(:) = c(:)+xyz(:,i)
        end if
      end do
      if (nf < 1) cycle
      c(:) = c(:)/real(nf,wp)
      do a = 1,3
        do i = 1,nat
          if (frag(i) == f) bl(row+a,3*(i-1)+a) = 1.0_wp/real(nf,wp)
        end do
      end do
      row = row+3
      if (nf == 1) cycle
      im(:,:) = 0.0_wp
      rg = 0.0_wp
      do i = 1,nat
        if (frag(i) /= f) cycle
        d(:) = xyz(:,i)-c(:)
        dd = dot_product(d,d)
        rg = rg+dd
        do a = 1,3
          im(a,a) = im(a,a)+dd
        end do
        do b = 1,3
          do a = 1,3
            im(a,b) = im(a,b)-d(a)*d(b)
          end do
        end do
      end do
      rg = sqrt(rg/real(nf,wp))
!>-- pseudo-inverse of the inertia-like tensor
      call dsyevd('V','U',3,im,3,ev,work3,size(work3),iwork3,size(iwork3),info)
      ip(:,:) = 0.0_wp
      evmax = maxval(ev)
      do k = 1,3
        if (ev(k) > 1.0e-8_wp*evmax) then
          do b = 1,3
            do a = 1,3
              ip(a,b) = ip(a,b)+im(a,k)*im(b,k)/ev(k)
            end do
          end do
        end if
      end do
!>-- d/dx_i,k of (d_i x x_i) = d_i x e_k
      do i = 1,nat
        if (frag(i) /= f) cycle
        d(:) = xyz(:,i)-c(:)
        do k = 1,3
          e(:) = 0.0_wp
          e(k) = 1.0_wp
          call crosp(d,e,cr)
          do a = 1,3
            bl(row+a,3*(i-1)+k) = rg*(ip(a,1)*cr(1)+ip(a,2)*cr(2)+ip(a,3)*cr(3))
          end do
        end do
      end do
      row = row+3
    end do
  end subroutine fragment_rows

!========================================================================================!

  subroutine bmat_all(prim,wk,xyz)
    !*****************************************************
    !* Full B matrix wk%bq: primitive rows, then the
    !* (constant) fragment rows wk%bl.
    !*****************************************************
    implicit none
    type(intcoord_set),intent(in) :: prim
    type(iopt_work),intent(inout) :: wk
    real(wp),intent(in) :: xyz(:,:)
    integer :: np,nq
    np = wk%np
    nq = wk%nq
    if (np > 0) call prim%bmatrix(xyz,wk%bq(1:np,:))
    if (wk%nfr > 0) wk%bq(np+1:nq,:) = wk%bl(:,:)
  end subroutine bmat_all

!========================================================================================!

  subroutine eval_all(prim,nfr,nat,bl,xyz,q)
    !*****************************************************
    !* Values of all coordinates: primitives followed by
    !* the linear fragment rows q = bl x.
    !*****************************************************
    implicit none
    type(intcoord_set),intent(in) :: prim
    integer,intent(in) :: nfr,nat
    real(wp),intent(in) :: bl(nfr,3*nat),xyz(3,nat)
    real(wp),intent(out) :: q(prim%ncoords+nfr)
    integer :: np
    external :: dgemv
    np = prim%ncoords
    if (np > 0) call prim%values(xyz,q(1:np))
    if (nfr > 0) call dgemv('N',nfr,3*nat,1.0_wp,bl,nfr,xyz,1,0.0_wp,q(np+1),1)
  end subroutine eval_all

!========================================================================================!

  pure function wmaxabs(n,w,s) result(m)
    !*******************************
    !* max_i |w_i s_i|
    !*******************************
    implicit none
    integer,intent(in) :: n
    real(wp),intent(in) :: w(:),s(:)
    real(wp) :: m
    integer :: i
    m = 0.0_wp
    do i = 1,n
      m = max(m,abs(w(i)*s(i)))
    end do
  end function wmaxabs

!========================================================================================!

  pure function max_displacement(nat,x,xold) result(m)
    !*******************************************
    !* Largest atom displacement |x_i - xold_i|.
    !*******************************************
    implicit none
    integer,intent(in) :: nat
    real(wp),intent(in) :: x(3,nat),xold(3,nat)
    real(wp) :: m
    integer :: i
    m = 0.0_wp
    do i = 1,nat
      m = max(m,sqrt((x(1,i)-xold(1,i))**2+(x(2,i)-xold(2,i))**2+(x(3,i)-xold(3,i))**2))
    end do
  end function max_displacement

!========================================================================================!

  pure function lin_margin(prim,xyz) result(m)
    !*********************************************************************
    !* Smallest distance (rad) of any bending angle, or any interior angle
    !* of a dihedral, from 0 or pi; angles and dihedrals become singular
    !* there.
    !*********************************************************************
    implicit none
    type(intcoord_set),intent(in) :: prim
    real(wp),intent(in) :: xyz(:,:)
    real(wp) :: m
    integer :: ic
    m = pi
    do ic = 1,prim%ncoords
      select case (prim%kind(ic))
      case (ic_angle)
        m = min(m,margin(prim%atoms(1,ic),prim%atoms(2,ic),prim%atoms(3,ic)))
      case (ic_dihedral)
        m = min(m,margin(prim%atoms(1,ic),prim%atoms(2,ic),prim%atoms(3,ic)), &
           &      margin(prim%atoms(2,ic),prim%atoms(3,ic),prim%atoms(4,ic)))
      end select
    end do
  contains
    pure real(wp) function margin(i,j,k)
      !*********************************************
      !* min(angle, pi - angle) of the angle i-j-k.
      !*********************************************
      integer,intent(in) :: i,j,k
      real(wp) :: v1(3),v2(3),a
      v1 = xyz(:,i)-xyz(:,j)
      v2 = xyz(:,k)-xyz(:,j)
      a = acos(max(-1.0_wp,min(1.0_wp,dot_product(v1,v2)/(norm2(v1)*norm2(v2)))))
      margin = min(a,pi-a)
    end function margin
  end function lin_margin

!========================================================================================!
!========================================================================================!
end module intopt_module
