!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2021 - 2026 Philipp Pracht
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
! Routines were adapted from the xtb code (github.com/grimme-lab/xtb)
! under the Open-source software LGPL-3.0 Licencse.
!================================================================================!

!> This module implements the ANCOPT algorithm

module ancopt_module
  use iso_fortran_env,only:wp => real64,sp => real32
  !use crest_parameters
  use crest_calculator
  use axis_module
  use strucrd
  use irmsd_module,only:rmsd,rmsd_core_cache

  use optimize_type
  use optimize_maths
  use modelhessian_module
  use hessupdate_module
  use optimize_utils
  use hessian_reconstruct
  implicit none
  private

  public :: ancopt

!>--- trust-radius ANCopt variant (S. Grimme, 2026; calc%anc_trust())
!>    trust radius of the RF step in ANC space (bohr): start, bounds
  real(wp),parameter :: trust_init = 0.5_wp
  real(wp),parameter :: trust_min = 0.01_wp
  real(wp),parameter :: trust_max = 1.0_wp
!>    energy rise (Eh) above which a step is rejected
  real(wp),parameter :: step_reject_thr = 1.0e-6_wp
!>    lower bound of the BFGS-updated Hessian diagonal relative to hlow
  real(wp),parameter :: bfgs_floor_scale = 0.02_wp

!========================================================================================!
!========================================================================================!
contains  !> MODULE PROCEDURES START HERE
!========================================================================================!
!========================================================================================!

  subroutine ancopt(mol,calc,etot,grd,pr,wr,iostatus,logfile)
!*************************************************************************
!> subroutine ancopt
!> Implementation of the Aproximate Normal Coordinate (ANC) optimizer
!>
!> Input/Output:
!>      mol  - object containing the molecule,
!>             Cartesian coordinates in Bohrs.
!>             will be overwritten on output
!>     calc  - object containing calculation settings
!>             and optimization thresholds (look for calc% )
!>     etot  - on input initial energy (do a singlepoint before ancopt)
!>             on output final energy
!>      grd  - Cartesian gradient
!>       pr  - printout bool
!>       wr  - logfile bool (name given by logfile, default crestopt.log.xyz)
!>  iostatus - return status of the routine
!>             (success=0, error<0, not converged>0)
!>   logfile - name of the trajectory logfile to write when wr is set
!!***********************************************************************
    implicit none
    !> INPUT/OUTPUT
    type(coord),intent(inout) :: mol
    type(calcdata),intent(in) :: calc
    real(wp),intent(inout) :: etot
    real(wp),intent(inout) :: grd(3,mol%nat)
    logical,intent(in) :: pr
    logical,intent(in) :: wr
    integer,intent(out) :: iostatus
    character(len=*),intent(in) :: logfile
    !> LOCAL
    integer  :: tight
    real(wp) :: eel
    real(wp) :: et
    real(wp) :: egap
    logical :: fail
    !> Local objects
    type(coord)   :: molopt
    type(coord)   :: molref   !> pre-relax reference geometry for the RMSD probe
    type(optimizer)  :: OPT
    type(mhparam) :: mhset
    type(rmsd_core_cache) :: rcache

    real(wp) :: step,amu2au,au2cm,dumi,dumj,damp,hlow,edum,s6,thr
    real(wp) :: maxdispl,gthr,ethr,hmax,energy,rij(3),t1,t0,w1,w0
    real(wp) :: rot(3),gnorm
    integer :: n3,i,j,k,l,jjj,ic,jc,ia,ja,ii,jj,info,nat3,info2
    integer :: nvar,iter,nread,maxcycle,maxmicro,itry,maxopt,iupdat,iii
    integer :: id,ihess,error
    integer :: ilog
    real(wp),allocatable :: h(:,:)
    real(wp),allocatable :: b(:,:)
    real(wp),allocatable :: fc(:)
    real(wp),allocatable :: eig(:)
    real(wp),allocatable :: aux(:)
    real(wp),allocatable :: hess(:)
    integer,allocatable :: iwork(:)
    integer,allocatable :: totsym(:)
    real(wp),allocatable :: pmode(:,:)
    type(convergence_log),allocatable :: avconv
    real(wp) :: rmsdval
    integer :: modef
    logical :: ex,converged,linear
    real(wp) :: estart,esave
    !> trust-radius variant (all per call, thread-safe)
    logical :: newanc,have_dfc
    integer :: micro0,lwk
    real(wp) :: trad
    real(wp),allocatable :: hinit(:),dfc(:),dhs(:,:),dhw(:),vcart(:),work(:)
    !> LAPACK & BLAS
    external :: dsyev,dgemv,dspr

    iostatus = 0
    fail = .false.
    converged = .false.
    if (mol%nat .eq. 1) return
!>  defaults
    tight = calc%optlev
    modef = 0
    call get_optthr(mol%nat,tight,calc,ethr,gthr)
    iupdat = calc%iupdat
!>--- trust-radius variant only for BFGS minimizations (get_optthr sets
!>    iupdat=1 for TS searches); everything else stays classic
    newanc = calc%anc_trust().and.iupdat == 0.and..not.calc%tsopt
    if (newanc) then
      hlow = calc%anc%hlow
      micro0 = calc%anc%micro
    else
      hlow = calc%hlow_opt !> 0.01 in ancopt, 0.002 too small
      micro0 = calc%micro_opt
    end if
    hmax = calc%hmax_opt
    maxdispl = calc%maxdispl_opt
    s6 = mhset%s6 !> slightly better than 30 for various proteins
    mhset%model = calc%mh_type

!> initial number of steps in relax() routine before
!> new ANC are made by model Hessian
!> increased during opt.
    maxmicro = micro0
    maxcycle = calc%maxcycle
    if (maxcycle .lt. maxmicro) maxmicro = maxcycle

    !> check if the molecule is linear
    call axis(mol%nat,mol%at,mol%xyz,rot,dumi)
    linear = (rot(3) .lt. 1.d-10).or.(mol%nat == 2)

    !> set degrees of freedom
    nat3 = 3*mol%nat
    nvar = nat3-6
    if (linear) then
      nvar = nat3-5
    end if
    if (calc%nfreeze .gt. 0) then ! exact fixing
      nvar = nat3-3*calc%nfreeze-3
      if (nvar .le. 0) nvar = 1
    end if

    !$omp critical
    allocate (pmode(nat3,1)) ! dummy allocated
    !$omp end critical

!>--- print a summary of settings, if desired
    if (pr) then
      call print_optsummary(calc,tight,nvar,maxcycle,maxmicro, &
      &                       ethr,gthr,linear,wr,hlow_eff=hlow,trust=newanc)
    end if

!>--- initialize OPT object
    !$omp critical
    allocate (h(nat3,nat3),hess(nat3*(nat3+1)/2),eig(nat3))
    call OPT%allocate(mol%nat,nvar,hlow,hmax)
    allocate (molopt%at(mol%nat),molopt%xyz(3,mol%nat))
    if (newanc.and.calc%anc%carry) then
      allocate (hinit(nvar*(nvar+1)/2),dfc(nat3*(nat3+1)/2),dhs(nvar,nvar), &
      &         dhw(nvar),vcart(nat3),source=0.0_wp)
    end if
    !$omp end critical
    trad = trust_init
    have_dfc = .false.

!>--- backup coordinates, and starting energy
    molopt%nat = mol%nat
    molopt%at = mol%at
    molopt%xyz = mol%xyz
    molopt%wrextxyz = calc%logextxyz
    !> lightweight reference coord + RMSD scratch cache reused for the
    !> per-iteration RMSD probe (local -> thread-safe under parallel opt)
    molref%nat = mol%nat
    molref%at = mol%at
    allocate (molref%xyz(3,mol%nat),source=mol%xyz)
    call rcache%allocate(mol%nat)
    estart = etot

!>--- initialize .log file, if desired
    ilog = 942
    if (wr) then
      open (newunit=ilog,file=logfile)
    end if

!>--- The ANCOPT iteration loop. "iter" is updated in relax() subroutine
    iter = 0
!>--- start with a printout of the preceeding single point
    if (pr) call print_optiter(iter)
    gnorm = norm2(grd)
    if (pr) then
      write (*,'(" * total energy  :",f14.7,1x,"Eh")',advance='no') etot
      write (*,'(5x,"change ΔE",e18.7,1x,"Eh")') 0.0_wp
      write (*,'(3x,"gradient norm :",f14.7,1x,"Eh/a0")',advance='no') gnorm
      write (*,'(2x,"predicted",e18.7)',advance='no') 0.0_wp
      write (*,'(1x,"(",f7.2,"%)")')-0.0_wp
    end if

!>======================================================================
    ANC_microiter: do while (iter < maxcycle.and..not.converged)
!>======================================================================
!>--- generate model Hessian
      if (pr) write (*,'(/,''generating ANC from model Hessian ...'')')
      call modhes(calc,mhset,molopt%nat,molopt%xyz,molopt%at,hess,pr)
!>--- add the curvature that the previous ANC set learned to be stiffer
      if (have_dfc) hess = hess+dfc

!>--- project trans. and rot. from Hessian
      if (.not.linear) then
        if (calc%nfreeze == 0) then
          call trproj(molopt%nat,nat3,molopt%xyz,hess,.false.,0,pmode,1)  !> normal
        else
          call trproj(molopt%nat,nat3,molopt%xyz,hess,.false.,calc%freezelist) !> fozen atoms
        end if
      end if

!>--- ANC generation (requires blowup)
      k = 0
      do i = 1,nat3
        do j = 1,i
          k = k+1
          h(i,j) = hess(k)
          h(j,i) = hess(k)
        end do
      end do
      call OPT%new(molopt%xyz,h,pr,linear,fail)
      if (fail) then
        iostatus = -1
        exit ANC_microiter
      end if
      if (allocated(hinit)) hinit = OPT%hess

      esave = etot !> save energy before relaxation
!>--- call the actual relaxation routine
!>    this routine will perform [maxmicro] relaxation steps
      if (iter+maxmicro >= maxcycle) maxmicro = maxcycle-iter
!>    [maxmicro] need to be adapted to not overshoot maxcycle
      call relax(molopt,calc,OPT,iter,maxmicro,etot,grd,  &
            &      ethr,gthr,converged,                  &
            &      pr,wr,ilog,iostatus,trad,newanc,avconv)
      if (iostatus .ne. 0) then
        if (pr) write (*,*) 'Structure relaxation failed'
        exit ANC_microiter
      end if

      if (newanc.and..not.converged.and.iter < maxcycle) then
!>--- carry-over: dH = H(updated)-H(initial) in the old ANC basis, keep only
!>    the positive part (stiffer than the model) so that the new model
!>    Hessian stays positive definite; transform to Cartesian, packed
        if (allocated(hinit)) then
          k = 0
          do j = 1,nvar
            do i = 1,j
              k = k+1
              dhs(i,j) = OPT%hess(k)-hinit(k)
              dhs(j,i) = dhs(i,j)
            end do
          end do
          lwk = -1
          !$omp critical
          allocate (work(1))
          !$omp end critical
          call dsyev('V','U',nvar,dhs,nvar,dhw,work,lwk,info)
          lwk = max(1,int(work(1)))
          !$omp critical
          deallocate (work)
          allocate (work(lwk))
          !$omp end critical
          call dsyev('V','U',nvar,dhs,nvar,dhw,work,lwk,info)
          !$omp critical
          deallocate (work)
          !$omp end critical
          if (info == 0) then
            dfc = 0.0_wp
            do j = 1,nvar
              if (dhw(j) <= 0.0_wp) cycle
              call dgemv('n',nat3,nvar,1.0_wp,OPT%B,nat3,dhs(:,j),1,0.0_wp,vcart,1)
              call dspr('U',nat3,dhw(j),vcart,1,dfc)
            end do
            have_dfc = .true.
          end if
        end if
!>--- reset the trust radius with each new ANC set
        if (calc%anc%treset) trad = min(trad,trust_init)
      end if

!>--- update max. iterations for next relax() call
      maxmicro = min(int(float(maxmicro)*1.1_wp),2*micro0)

!>--- check structural change by RMSD (pre-relax OPT%xyz vs. relaxed molopt)
      molref%xyz = OPT%xyz
      rmsdval = rmsd(molref,molopt,ccache=rcache)
      if (.not.converged.and.pr) then
        write (*,'(" * RMSD in coord.:",f14.7,1x,"α")',advance='no') rmsdval
        write (*,'(6x,"energy gain",e16.7,1x,"Eh")') etot-esave
      end if
!>======================================================================
    end do ANC_microiter
!>======================================================================

!>--- close .log file
    if (wr) then
      close (ilog)
    end if

    if (converged) then
!>--- if the relaxation converged properly do this
      iostatus = 0
      if (pr) then
        rmsdval = rmsd(mol,molopt,ccache=rcache)
        write (*,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "GEOMETRY OPTIMIZATION CONVERGED AFTER",iter,"ITERATIONS"
        write (*,'(72("-"))')
        write (*,'(1x,"total energy gain   :",F18.7,1x,"Eh",F14.4,1x,"kcal/mol")') &
          etot-estart, (etot-estart)*autokcal
        write (*,'(1x,"total RMSD          :",F18.7,1x,"a0",F14.4,1x,"Å")') &
          rmsdval,rmsdval*autoaa
        write (*,'(72("-"))')
      end if
    else if (iostatus .ne. 0) then
!>--- if iostatus =/= 0, something went wrong in the relaxation
      if (pr) then
        write (*,'(/,3x,"***",1x,a,1x,"***",/)') &
          "GEOMETRY RELAXATION FAILED"
      end if
    else
!>--- not converging in the given cycles is considered a FAILURE
      !> some iostatus>0 is selected to signal this
      iostatus = iter
      if (pr) then
        write (*,'(/,3x,"***",1x,a,1x,i0,1x,a,1x,"***",/)') &
          "FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN",iter,"ITERATIONS"
      end if
    end if

!>--- overwrite input structure with optimized one
    mol%nat = molopt%nat
    mol%at = molopt%at
    mol%xyz = molopt%xyz

!> deallocate data
    !$omp critical
    if (allocated(pmode)) deallocate (pmode)
    if (allocated(h)) deallocate (h)
    if (allocated(hess)) deallocate (hess)
    if (allocated(molopt%at)) deallocate (molopt%at)
    if (allocated(molopt%xyz)) deallocate (molopt%xyz)
    if (allocated(hinit)) deallocate (hinit)
    if (allocated(dfc)) deallocate (dfc)
    if (allocated(dhs)) deallocate (dhs)
    if (allocated(dhw)) deallocate (dhw)
    if (allocated(vcart)) deallocate (vcart)
    call OPT%deallocate
    !$omp end critical

    return
  end subroutine ancopt

!========================================================================================!

  subroutine relax(mol,calc,OPT,iter,maxmicro,etot,grd,  &
            &      ethr,gthr,converged,                  &
            &      pr,wr,ilog,iostatus,trad,newanc,avconv)
!*********************************************************
!* subroutine relax
!*
!* Implements the microiteration relaxation cycles, i.e.,
!* the update steps and diagonalizations between the
!* new ANC generation.
!* With newanc=.true. (trust-radius variant) the step is
!* controlled by the trust radius trad (inout, bohr in
!* ANC space), uphill steps are rejected, and single-atom
!* displacements are capped at calc%anc%amax.
!*********************************************************
    implicit none

    type(coord) :: mol
    type(calcdata) :: calc
    type(optimizer) :: OPT
    integer,intent(inout) :: iter
    integer,intent(in)    :: maxmicro
    real(wp),intent(inout) :: etot
    real(wp),intent(inout) :: grd(3,mol%nat)
    real(wp),intent(in) :: ethr
    real(wp),intent(in) :: gthr
    logical,intent(in) :: pr
    logical,intent(in) :: wr
    integer,intent(in) :: ilog
    logical,intent(out) :: converged
    integer,intent(out) :: iostatus
    real(wp),intent(inout) :: trad
    logical,intent(in) :: newanc
    type(convergence_log),intent(inout),optional :: avconv

    logical :: rejected
    real(wp) :: rho,dsold,amx,bfloor
    real(wp),allocatable :: dxc(:),grdold(:,:)
    integer :: maxiter
    integer :: iupdat

    real(wp) :: et
    real(wp) :: egap
    real(wp) :: acc_in

    logical :: exact
    integer :: nvar1,npvar,npvar1
    logical :: fail
    logical :: econverged
    logical :: gconverged
    logical :: lowered
    integer :: i,j,ii,jj,jjj,iii,k,lwork,info,m,idum,imax(3)
    real(wp) :: energy,dsnrm,maxdispl,t0,w0,t1,w1
    real(wp) :: lambda,gnorm,dnorm,eold,xdum,estart,acc,e_in
    real(wp) :: depred,echng,dummy,maxd,alp,alpold,gchng,gnold
    real(wp),allocatable :: gold(:)
    real(wp),allocatable :: displ(:),gint(:),dxold(:)
    real(wp),allocatable :: eaug(:)
    real(wp),allocatable :: Uaug(:,:)
    real(wp),allocatable :: Aaug(:)
    real(wp),parameter :: r4dum = 1.e-8
    !> LAPACK & BLAS
    external :: dgemv
    real(wp),external :: ddot

    iostatus = 0

    !$omp critical
    allocate (gold(OPT%nvar),displ(OPT%nvar),gint(OPT%nvar),dxold(OPT%nvar),source=0.0_wp)

    gnorm = 0.0_wp
    depred = 0.0_wp
    echng = 0.0_wp
    maxdispl = calc%maxdispl_opt
    acc_in = calc%acc_opt
    energy = etot
    e_in = etot
    alp = 1.0_wp
    alpold = 1.0_wp
    converged = .false.
    exact = calc%exact_rf
    iupdat = calc%iupdat

    nvar1 = OPT%nvar+1             !> dimension of RF calculation
    npvar = OPT%nvar*(nvar1)/2   !> packed size of Hessian (note the abuse of nvar1!)
    npvar1 = nvar1*(nvar1+1)/2 !> packed size of augmented Hessian
    allocate (Uaug(nvar1,1),eaug(nvar1),Aaug(npvar1),source=0.0_wp)
    if (newanc) allocate (dxc(OPT%n3),grdold(3,mol%nat),source=0.0_wp)
    !$omp end critical
!>--- floor for the BFGS diagonal (soft curvatures allowed in trust mode)
    if (newanc) then
      bfloor = bfgs_floor_scale*OPT%hlow
    else
      bfloor = 1.0e-2_wp
    end if

!! ========================================================================
    main_loop: do ii = 1,maxmicro
!! ========================================================================
      iter = iter+1
      if (pr) call print_optiter(iter)
      gold = gint
      gnold = gnorm
      eold = energy
!>--- calc predicted energy change based on E = E0 + delta * G + delta^2 * H
      alpold = alp
      dxold = displ*alpold

      if (ii > 1) then
        call prdechng(OPT%nvar,gold,dxold,OPT%hess,depred)
      end if

!>------------------------------------------------------------------------
!>--- SINGLEPOINT CALCULATION
!>------------------------------------------------------------------------
      !> get Cartestian coordinates and gradient
      call OPT%get_cartesian(mol%xyz)

      if (newanc) grdold = grd
      grd = 0.0_wp
      call engrad(mol,calc,energy,grd,iostatus)
      if (iostatus .ne. 0) then
        fail = .true.
        exit main_loop
      end if
!>------------------------------------------------------------------------

!>--- dump to .log file
      if (wr) then
        call mol%appendlog(ilog,energy)
      end if
!>--- transform Cartesian xyz to internal gradient
      call dgemv('t',OPT%n3,OPT%nvar,1.0_wp,OPT%B,OPT%n3,grd,1,0.0_wp,gint,1)
      gnorm = norm2(gint)

      if (gnorm .gt. 500.0_wp) then
        if (pr) write (*,*) '|grad| > 500, something is totally wrong!'
        fail = .true.
        iostatus = -1
        exit main_loop
      end if

!>--- check for convergence
      gchng = gnorm-gnold
      echng = energy-eold
      econverged = abs(echng) .lt. ethr
      gconverged = gnorm .lt. gthr
      lowered = echng .lt. 0.0_wp

!>--- optimization step printout
      if (pr) then
        write (*,'(" * total energy  :",f14.7,1x,"Eh")',advance='no') energy
        write (*,'(5x,"change ΔE",e18.7,1x,"Eh")') echng
        write (*,'(3x,"gradient norm :",f14.7,1x,"Eh/α")',advance='no') gnorm
        write (*,'(3x,"predicted",e18.7)',advance='no') depred
        if (ii > 1) then
          dummy = (depred-echng)/echng*100.0_wp
          if (abs(dummy) < 1000.0_wp) then
            write (*,'(1x,"("f7.2,"%)")') dummy
          else
            write (*,'(1x,"(*******%)")')
          end if
        else
          write (*,'(1x,"(",f7.2,"%)")')-100.0_wp
        end if
      end if

      alp = 1.0d0
      !if (gnorm .lt. 0.002) then ! 0.002
      !  alp = 1.5d0 ! 1.5
      !end if
      !if (gnorm .lt. 0.0006) then
      !  alp = 2.0d0 ! 2
      !end if
      !if (gnorm .lt. 0.0003) then
      !  alp = 3.0d0 ! 3
      !end if

      !alp = alp_generate(gnorm)
      !write(stdout,*) alp

!>--- trust-radius variant: update the trust radius from the ratio of
!>    actual to predicted change and reject clearly uphill steps
      rejected = .false.
      if (newanc.and.ii > 1) then
        dsold = norm2(dxold)
        rho = 1.0_wp
        if (abs(depred) > 1.0e-12_wp) rho = echng/depred
        if (echng > 0.0_wp.or.rho < 0.25_wp) then
          trad = max(trust_min,0.5_wp*min(trad,dsold))
        else if (rho > 0.75_wp.and.dsold > 0.8_wp*trad) then
          trad = min(trust_max,2.0_wp*trad)
        end if
        if (echng > step_reject_thr) then
!>--- go back to the previous point, keep the curvature of the rejected step
          rejected = .true.
          call bfgs(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess,hdiag_min=bfloor)
          OPT%coord = OPT%coord-dxold
          grd = grdold
          gint = gold
          gnorm = gnold
          energy = eold
          if (pr) write (*,'(3x,"step rejected, new trust radius",f12.6)') trad
        end if
      end if

!>------------------------------------------------------------------------
!> Update the Hessian
!>------------------------------------------------------------------------
      if (ii .gt. 1.and..not.rejected) then
!>--- Hessian update, but only after first iteration (ii > 1)
        select case (iupdat)
        case (0)
          call bfgs(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess,hdiag_min=bfloor)
        case (1)
          call powell(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess)
        case (2)
          call sr1(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess)
        case (3)
          call bofill(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess)
        case (4)
          call schlegel(OPT%nvar,gnorm,gint,gold,dxold,OPT%hess)
        case default
          write (*,*) 'invalid hessian update selection'
          stop
        end select
      end if

!>------------------------------------------------------------------------
!>  rational function (RF) method
!>------------------------------------------------------------------------
!>  To get initial guess for the displacement solve this:
!>  (Note: SINGLE PRECISION accuracy, there are some typecasts!)
!>
!>   ⎛ H  g ⎞ ⎛ dx ⎞     ⎛ dx ⎞
!>   ⎝ g  0 ⎠ ⎝  1 ⎠ = λ ⎝  1 ⎠
!>     Aaug    Uaug       Uaug

!>--- first, augment Hessian by gradient, everything packed, no blowup
      Aaug(1:npvar) = OPT%hess(1:npvar)
      Aaug(npvar+1:npvar1-1) = gint(1:OPT%nvar)
      Aaug(npvar1) = 0.0_wp

!>--- choose solver for the RF eigenvalue problem
      if (exact.or.nvar1 .lt. 50) then
        call solver_dspevx(nvar1,r4dum,Aaug,Uaug,eaug,fail)
      else
        !>--- steepest decent guess for displacement
        if (ii .eq. 1) then
          Uaug(:,1) = [-gint(1:OPT%nvar),1.0_wp]
          dsnrm = sqrt(ddot(nvar1,Uaug,1,Uaug,1))
          Uaug = Uaug/dsnrm
        end if
        call solver_ddavidson(nvar1,r4dum,Aaug,Uaug,eaug,fail,.false.)
        !>--- if that failed, retry with better solver
        if (fail) then
          call solver_dspevx(nvar1,r4dum,Aaug,Uaug,eaug,fail)
        end if
      end if

!>--- last resort: dense solve (dspevx overwrites Aaug, so rebuild it)
      if (fail.or.abs(Uaug(nvar1,1)) .lt. 1.e-10) then
        Aaug(1:npvar) = OPT%hess(1:npvar)
        Aaug(npvar+1:npvar1-1) = gint(1:OPT%nvar)
        Aaug(npvar1) = 0.0_wp
        call solver_rf_dense(nvar1,Aaug,Uaug,eaug,fail)
      end if

!>--- divide by last element(=λ) to get the displacement vector dx
      if (fail.or.abs(Uaug(nvar1,1)) .lt. 1.e-10) then
        if (pr) write (*,*) "internal rational function error"
        iostatus = -1
        exit main_loop
      end if
      displ(1:OPT%nvar) = Uaug(1:OPT%nvar,1)/Uaug(nvar1,1)

!>--- rescale displacement if necessary
      maxd = alp*sqrt(ddot(OPT%nvar,displ,1,displ,1))
      if (maxd > maxdispl) then
        if (pr) write (*,'(" * rescaling step by",f14.7)') maxdispl/maxd
        displ = maxdispl*displ/maxd
      end if

      if (newanc) then
!>--- restrict the step to the trust radius
        dsnrm = norm2(displ)
        if (dsnrm > trad) displ = displ*(trad/dsnrm)
!>--- limit the displacement of any single atom
        if (calc%anc%amax > 0.0_wp) then
          call dgemv('n',OPT%n3,OPT%nvar,1.0_wp,OPT%B,OPT%n3,displ,1,0.0_wp,dxc,1)
          amx = 0.0_wp
          do j = 1,mol%nat
            amx = max(amx,norm2(dxc(3*j-2:3*j)))
          end do
          if (amx > calc%anc%amax) displ = displ*(calc%anc%amax/amx)
        end if
      end if

!>--- now some output
      dsnrm = sqrt(ddot(OPT%nvar,displ,1,displ,1))
      if (pr) then
        !> this array is currently not used and will be overwritten in next step
        gold = abs(displ)
        imax(1) = maxloc(gold,1); gold(imax(1)) = 0.0_wp
        imax(2) = maxloc(gold,1); gold(imax(2)) = 0.0_wp
        imax(3) = maxloc(gold,1)
        write (*,'(3x,"displ. norm   :",f14.7,1x,"α")',advance='no') &
          dsnrm*alp
        write (*,'(6x,"lambda   ",e18.7)') eaug(1)
        write (*,'(3x,"maximum displ.:",f14.7,1x,"α")',advance='no') &
          abs(displ(imax(1)))*alp
        write (*,'(6x,"in ANC''s ",3("#",i0,", "),"...")') imax
        !call prdispl(OPT%nvar,displ)
      end if
!>---------------------------------------------------------------------------

!>--- 2nd: exit and redo hessian (internal restart)
      if (ii .gt. 2.and.dsnrm .gt. 2.0) then
        if (pr) write (*,*) 'exit because of too large step'
        exit main_loop
      end if

!>--- converged ?
      econverged = abs(echng) .lt. ethr
      gconverged = gnorm .lt. gthr
      lowered = echng .lt. 0.0_wp
      converged = econverged.and.gconverged.and.lowered
      if (pr) then
        call print_convd(econverged,gconverged)
      end if
      if (converged) then
        !if (econverged .and. gconverged .and. lowered) then
        converged = .true.
        etot = energy
        !return
        exit main_loop
      end if

!>--- new coordinates, unless they would not be evaluated anymore
      if (iter < calc%maxcycle) OPT%coord = OPT%coord+displ*alp
!>========================================================================
    end do main_loop
!>========================================================================
    !$omp critical
    if (allocated(Uaug)) deallocate (Uaug)
    if (allocated(eaug)) deallocate (eaug)
    if (allocated(Aaug)) deallocate (Aaug)
    if (allocated(dxc)) deallocate (dxc)
    if (allocated(grdold)) deallocate (grdold)
    !$omp end critical

    etot = energy
    call OPT%get_cartesian(mol%xyz)

    return
  end subroutine relax

!========================================================================================!

  subroutine trfp2xyz(nvar,nat3,p,xyz0,h,dspl)
    implicit none
    integer,intent(in) :: nat3
    integer,intent(in) :: nvar
    integer :: nat,icount,i,j,k
    real(wp),intent(in) :: xyz0(3,nat3/3)
    real(wp),intent(out) :: dspl(3,nat3/3)
    real(wp),intent(in) :: h(nat3,nat3)
    real(wp),intent(in) :: p(nvar)
    real(wp) :: dum

    dspl = 0.0d0
    nat = nat3/3

! generate cartesian displacement vector
    do i = 1,nvar
      icount = 0
      do j = 1,nat
        do k = 1,3
          icount = icount+1
          dum = h(icount,i)*p(i)
          dspl(k,j) = dspl(k,j)+dum
        end do
      end do
    end do

    dspl = dspl+xyz0

    return
  end subroutine trfp2xyz

!========================================================================================!

  function alp_generate(gnorm) result(alp)
!****************************************************
!* Computes stepsize scaling factor
!****************************************************
    real(wp),intent(in) :: gnorm
    real(wp) :: alp,shift,l,k

    l = 2.0_wp
    k = 2000.0
    shift = 0.0005

    alp = L/(1+euler**(k*(gnorm-shift)))+1

  end function alp_generate

!========================================================================================!
end module ancopt_module
