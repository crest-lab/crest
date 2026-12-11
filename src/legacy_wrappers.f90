!================================================================================!
! This file is part of crest.
!
! Copyright (C) 2023 Philipp Pracht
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

!================================================================================!
subroutine env2calc(env,calc,molin)
!******************************************
!* This piece of code generates a calcdata
!* object from the global settings in env
!******************************************
  use crest_parameters
  use crest_data
  use crest_calculator
  use strucrd
  use iomod
  use parse_hybrid,only:setup_hybrid_calc,level_add_cli_solvation
  implicit none
  !> INPUT
  type(systemdata),intent(inout) :: env
  type(coord),intent(in),optional :: molin
  !> OUTPUT
  type(calcdata) :: calc
  !> LOCAL
  type(calculation_settings) :: cal,cal2,cal_rerank,cal_reopt
  type(coord) :: mol
  logical :: ok

!>--- Composite CLI method (A//B, A/sp/B, A/opt/B, A@B): two levels instead of one.
!>    Only for the main setup (env%calc still empty); helper calls that derive
!>    a single side-job level from env (WBOs, LMO centres, ...) keep one level.
  if (len_trim(env%hybrid_mode) > 0.and.env%calc%ncalculations == 0) then
    if (trim(env%gfnver2) .ne. '') then
      write (stdout,'(/,a)') '**ERROR** --refine cannot be combined with a composite method flag,'
      write (stdout,'(a)') '          which already defines the second level.'
      call creststop(status_config)
    end if
    call setup_hybrid_calc(env,calc,trim(env%hybrid_work),trim(env%hybrid_qual), &
    &                      trim(env%hybrid_mode))
    cal = calc%calcs(1)  !> workhorse, template for --rerank/--reopt below
  else
    call env2calc_single(cal)
    call calc%add(cal)
  end if

!>--- Refinement level
  if (trim(env%gfnver2) .ne. '') then
    env%gfnver2 = lowercase(env%gfnver2)
    call cal2%create(trim(env%gfnver2))

    cal2%chrg = cal%chrg
    cal2%uhf = cal%uhf
    cal2%spin_polarized = cal%spin_polarized
    call level_add_cli_solvation(env,cal2,ok)
    if (.not.ok) call no_solvation_stop(trim(env%gfnver2))

    call cal2%autocomplete(2)

    cal2%refine_lvl = refine%singlepoint
    call calc%add(cal2)
    if (allocated(env%refine_queue)) deallocate (env%refine_queue)
    call env%addrefine(refine%singlepoint)
  end if

!>--- Post-search SP reranking level (--rerank)
  if (trim(env%rerank_lvl) .ne. '') then
    call cal_rerank%create(trim(env%rerank_lvl))
    cal_rerank%chrg = cal%chrg
    cal_rerank%uhf  = cal%uhf
    cal_rerank%spin_polarized = cal%spin_polarized
    call level_add_cli_solvation(env,cal_rerank,ok)
    if (.not.ok) call no_solvation_stop(trim(env%rerank_lvl))
    call cal_rerank%autocomplete(2)
    cal_rerank%refine_lvl = refine%post_sp
    call calc%add(cal_rerank)
  end if

!>--- Post-search geometry re-optimization level (--reopt)
  if (trim(env%reopt_lvl) .ne. '') then
    call cal_reopt%create(trim(env%reopt_lvl))
    cal_reopt%chrg = cal%chrg
    cal_reopt%uhf  = cal%uhf
    cal_reopt%spin_polarized = cal%spin_polarized
    call level_add_cli_solvation(env,cal_reopt,ok)
    if (.not.ok) call no_solvation_stop(trim(env%reopt_lvl))
    call cal_reopt%autocomplete(2)
    cal_reopt%refine_lvl = refine%post_reopt
    call calc%add(cal_reopt)
  end if

  if (.not.allocated(env%calc%temperatures)) then
    if (.not.allocated(env%thermo%temps)) then
      call env%thermo%get_temps()
    end if
    env%calc%nt = env%thermo%ntemps
    allocate (env%calc%temperatures(env%calc%nt),source=0.0_wp)

    env%calc%temperatures = env%thermo%temps
    env%calc%ithr = env%thermo%ithr
    env%calc%sthr = env%thermo%sthr
    env%calc%fscal = env%thermo%fscal
  end if

  return
contains

  subroutine env2calc_single(cal)
!>--- single calculation level from the CLI method (defaults to GFN2)
    type(calculation_settings),intent(out) :: cal
    call cal%create(trim(env%gfnver))
    if (present(molin)) then
      mol = molin
    end if

    cal%uhf = env%uhf
    call cal%sync_multiplicity()   !> keep the multiplicity store aligned with uhf
    cal%chrg = env%chrg
    cal%spin_polarized = env%spin_polarized
!>-- obtain WBOs OFF by default
    cal%rdwbo = .false.
    cal%rddip = .false.
    !> except for SP runtype (from command line!)
    if (env%crestver == crest_sp) then
      cal%rdgrad = env%gradsp
      !> ORCA/Turbomole drivers and fmlip-relay MLIPs do not provide
      !> WBOs/dipoles/charges to read back
      if (cal%id .ne. jobtype%turbomole .and. cal%id .ne. jobtype%orca &
      &   .and. cal%id .ne. jobtype%mlip) then
        cal%rdwbo = .true.
        cal%rddip = .true.
        cal%rdqat = .true.
      else if (cal%id == jobtype%turbomole .or. cal%id == jobtype%orca) then
        if (.not.env%gradsp) then
          cal%other = ''
        end if
      end if
    end if

    !> do not reset parameters between calculations (opt for speed)
    cal%apiclean = .false.

    ! ── ORCA driver set up from CLI (--orca <template> <exe>) ───────────
    if (trim(env%gfnver) == '--orca') then
      cal%id = jobtype%orca
      if (allocated(env%orca_cmd)) then
        cal%ORCA%cmd = trim(env%orca_cmd)
        cal%binary = trim(env%orca_cmd)
      end if
      if (allocated(env%orca_template)) call cal%ORCA%read(trim(env%orca_template))
    end if

    !> implicit solvation; stop rather than silently running in the gas phase
    call level_add_cli_solvation(env,cal,ok)
    if (.not.ok) call no_solvation_stop(trim(env%gfnver))

    call cal%autocomplete(1)
  end subroutine env2calc_single

  subroutine no_solvation_stop(method)
    character(len=*),intent(in) :: method
    write (stdout,'(/,a,a,a,a)') '**ERROR** implicit solvation (',trim(env%solv), &
      & ') is not available for ',method
    call creststop(status_config)
  end subroutine no_solvation_stop

end subroutine env2calc

subroutine env2calc_setup(env)
!***********************************
!* Setup the calc object within env
!* (wrapper to get the mol object)
!***********************************
  use crest_data
  use crest_calculator
  use strucrd
  implicit none
  !> INOUT
  type(systemdata),intent(inout) :: env
  !> LOCAL
  type(calcdata) :: calc
  type(coord) :: mol
  interface
    subroutine env2calc(env,calc,molin)
      use crest_parameters
      use crest_data
      use crest_calculator
      use strucrd
      implicit none
      type(systemdata),intent(inout) :: env
      type(coord),intent(in),optional :: molin
      type(calcdata) :: calc
    end subroutine env2calc

  end interface

  call env%ref%to(mol)

  call env2calc(env,env%calc,mol)

  ! env%calc = calc
end subroutine env2calc_setup

subroutine env2calc_modify(env)
!******************************************
!* Modify the calc object within env with
!* additional settings
!******************************************
  use crest_parameters
  use crest_data
  use crest_calculator
  use strucrd
  use lwoniom_module
  implicit none
  !> INOUT
  type(systemdata),intent(inout) :: env
  !> LOCAL
  integer :: i,j

!>--- pass on opt-level to new calculator
  env%calc%optlev = nint(env%optlev)

!>--- pass electric field to tblite
  if (allocated(env%ref%efield)) then
    do i = 1,env%calc%ncalculations
      if (env%calc%calcs(i)%id == jobtype%tblite) then
        if (.not.allocated(env%calc%calcs(i)%efield)) allocate (env%calc%calcs(i)%efield(3),source=0.0_wp)
        env%calc%calcs(i)%efield(1:3) = env%ref%efield(1:3)
      end if
    end do
  end if

  !>--- pass on the CLI SCF accuracy (--acc) to all tblite levels
  if (env%scf_acc > 0.0_wp) then
    do i = 1,env%calc%ncalculations
      if (env%calc%calcs(i)%id == jobtype%tblite) env%calc%calcs(i)%accuracy = env%scf_acc
    end do
  end if

  !>--- pass on CLI optimizer choice (--optengine, --anctrust, ...)
  if (env%cli_opt_engine /= -99) env%calc%opt_engine = env%cli_opt_engine
  if (env%cli_anc_trust >= 0) then
    env%calc%anc%trust = (env%cli_anc_trust == 1)
    env%calc%anc%trust_set = .true.
  end if

  !>--- pass on CEH guess flag
  if (env%ceh_guess) then
    do i = 1,env%calc%ncalculations
      env%calc%calcs(i)%ceh_guess = env%ceh_guess
    end do
  end if

  !>--- pass on spin-polarized flag
  if (env%spin_polarized) then
    do i = 1,env%calc%ncalculations
      env%calc%calcs(i)%spin_polarized = env%spin_polarized
    end do
  end if

!>--- ONIOM setup from toml file
  if (allocated(env%ONIOM_toml)) then
    if (.not.allocated(env%calc%ONIOM)) allocate (env%calc%ONIOM)
    call ONIOM_read_toml(env%ONIOM_toml,env%nat,env%ref%at,env%ref%xyz,env%calc%ONIOM)
    call env%calc%ONIOMexpand()
  end if

!>--- pass on thermo data to the calculator
  if (.not.allocated(env%calc%temperatures)) then
    if (.not.allocated(env%thermo%temps)) then
      call env%thermo%get_temps()
    end if
    env%calc%nt = env%thermo%ntemps
    allocate (env%calc%temperatures(env%calc%nt),source=0.0_wp)

    env%calc%temperatures = env%thermo%temps
    env%calc%ithr = env%thermo%ithr
    env%calc%sthr = env%thermo%sthr
    env%calc%fscal = env%thermo%fscal
    env%calc%emodel = env%thermo%emodel
  end if

! ── apply GFN-FF special cases for CLI-only setups ───────────────
!   Also a safety net for refine_queue; duplicate-level guard is idempotent.
  call env_calcdat_specialcases(env)

end subroutine env2calc_modify

!================================================================================!
subroutine confscript2i(env,tim)
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call confscript2i_legacy(env,tim)
  else
!>--- the sMTD-iMTD driver serves both -entropy (env%entropic) and
!>   -v4 (crest_imtd2, sets only env%entropymd)
    if (env%entropic.or.env%entropymd) then
      call crest_search_entropy(env,tim)
    else
      call crest_search_imtdgc(env,tim)
    end if
  end if
end subroutine confscript2i

!================================================================================!
subroutine mdopt(env,tim)
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call mdopt_legacy(env,tim)
  else
    call crest_ensemble_optimization(env,tim)
  end if
end subroutine mdopt

!================================================================================!
subroutine screen(env,tim)
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call screen_legacy(env,tim)
  else
    call crest_ensemble_screening(env,tim)
  end if
end subroutine screen

!=================================================================================!

subroutine xtbsp(env,xtblevel)
  use iso_fortran_env,only:wp => real64
  use crest_data
  use strucrd,only:coord
  implicit none
  type(systemdata) :: env
  integer,intent(in),optional :: xtblevel
  interface
    subroutine crest_xtbsp(env,xtblevel,molin)
      import :: systemdata,coord
      type(systemdata) :: env
      integer,intent(in),optional :: xtblevel
      type(coord),intent(in),optional :: molin
    end subroutine crest_xtbsp
  end interface
  if (env%legacy) then
    call xtbsp_legacy(env,xtblevel)
  else
    call crest_xtbsp(env,xtblevel)
  end if
end subroutine xtbsp
subroutine xtbsp2(fname,env)
  use iso_fortran_env,only:wp => real64
  use crest_data
  use strucrd
  implicit none
  type(systemdata) :: env
  character(len=*),intent(in) :: fname
  type(coord) :: mol
  interface
    subroutine crest_xtbsp(env,xtblevel,molin)
      import :: systemdata,coord
      type(systemdata) :: env
      integer,intent(in),optional :: xtblevel
      type(coord),intent(in),optional :: molin
    end subroutine crest_xtbsp
  end interface
  if (env%legacy) then
    call xtbsp2_legacy(fname,env)
  else
    call mol%open(trim(fname))
    call crest_xtbsp(env,xtblevel=-1,molin=mol)
  end if
end subroutine xtbsp2

!=================================================================================!

subroutine confscript1(env,tim)
  use crest_parameters
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  write (stdout,*)
  write (stdout,*) 'This runtype has been entirely deprecated.'
  write (stdout,*) 'You may try an older version of the program if you want to use it.'
  stop
end subroutine confscript1

!=================================================================================!

subroutine nciflexi(env,flexval)
  use crest_parameters
  use crest_data
  use strucrd
  implicit none
  type(systemdata) :: env
  type(coord) ::mol
  real(wp) :: flexval
  if (env%legacy) then
    call nciflexi_legacy(env,flexval)
  else
    call env%ref%to(mol)
    call nciflexi_gfnff(mol,flexval)
  end if
end subroutine nciflexi

!================================================================================!

subroutine thermo_wrap(env,pr,nat,at,xyz,dirname, &
        &  nt,temps,et,ht,gt,stot,bhess)
!******************************************
!* Wrapper for a Hessian calculation
!* to get thermodynamics of the molecule
!*****************************************
  use crest_parameters,only:wp
  use crest_data
  implicit none
  interface
    !> explicit, because thermo_wrap_new has optional arguments
    subroutine thermo_wrap_new(env,pr,nat,at,xyz,dirname, &
            &  nt,temps,et,ht,gt,stot,bhess,spart,symnum,ohess,rmsdout)
      use crest_parameters,only:wp
      use crest_data
      implicit none
      type(systemdata) :: env
      logical,intent(in) :: pr
      integer,intent(in) :: nat
      integer,intent(inout) :: at(nat)
      real(wp),intent(inout) :: xyz(3,nat)
      character(len=*) :: dirname
      integer,intent(in)  :: nt
      real(wp),intent(in)  :: temps(nt)
      logical,intent(in) :: bhess
      real(wp),intent(out) :: et(nt),ht(nt),gt(nt),stot(nt)
      real(wp),intent(out),optional :: spart(3,nt)
      real(wp),intent(out),optional :: symnum
      logical,intent(in),optional :: ohess
      real(wp),intent(out),optional :: rmsdout
    end subroutine thermo_wrap_new
  end interface
  !> INPUT
  type(systemdata) :: env
  logical,intent(in) :: pr
  integer,intent(in) :: nat
  integer,intent(inout) :: at(nat)
  real(wp),intent(inout) :: xyz(3,nat)  !> in Angstroem!
  character(len=*) :: dirname
  integer,intent(in)  :: nt
  real(wp),intent(in)  :: temps(nt)
  logical,intent(in) :: bhess       !> calculate bhess instead?
  !> OUTPUT
  real(wp),intent(out) :: et(nt)    !> enthalpy in Eh
  real(wp),intent(out) :: ht(nt)    !> enthalpy in Eh
  real(wp),intent(out) :: gt(nt)    !> free energy in Eh
  real(wp),intent(out) :: stot(nt)  !> entropy in cal/molK

  if (env%legacy) then
    call thermo_wrap_legacy(env,pr,nat,at,xyz,dirname, &
    &                    nt,temps,et,ht,gt,stot,bhess)
  else
    call thermo_wrap_new(env,pr,nat,at,xyz,dirname, &
    &                    nt,temps,et,ht,gt,stot,bhess)
  end if
end subroutine thermo_wrap

!================================================================================!

subroutine trialMD(env)
!***********************************************
!* subroutine trialMD
!* Takes the global metadynamics settings
!* And performs a short 1 ps simulation to
!* check if the molecular dynamis/metadynamics
!* will run, or if the timestep is too large
!***********************************************
  use crest_parameters,only:wp
  use crest_data
  implicit none
  !> INPUT
  type(systemdata) :: env

  if (env%legacy) then
    !> old xtb subprocess version
    call trialMD_legacy(env)
  else
    !> new calculator implementation
    call trialMD_calculator(env)
  end if

end subroutine trialMD

!================================================================================!

subroutine trialOPT(env)
!**********************************************************
!* subroutine trialOPT
!* Performs a geometry optimization of the structure
!* saved to env%ref and checks for changes in the topology
!**********************************************************
  use crest_data
  use crest_parameters,only:stdout
  implicit none
  !> INPUT
  type(systemdata) :: env

  if (env%legacy) then
    call xtbopt_legacy(env)
  else
    call trialOPT_calculator(env)
  end if

  if (env%crestver == crest_trialopt) then
!>-- if we reach this point in the standalone trialopt the geometry is ok!
    write (stdout,*)
    write (stdout,*) 'Geometry ok!'
    write (stdout,*)
    call creststop(status_normal)
  end if
end subroutine trialOPT

!================================================================================!

subroutine protonate(env,tim)
!*****************************************************
!* subroutine protonate
!* driver for the automated protonation site search
!* originally published in JCC
!*****************************************************
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call protonate_legacy(env,tim)
  else
    call crest_new_protonate(env,tim)
  end if
end subroutine protonate

!================================================================================!

subroutine deprotonate(env,tim)
!*****************************************************
!* subroutine deprotonate
!* driver for the automated deprotonation site search
!*****************************************************
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call deprotonate_legacy(env,tim)
  else
    call crest_new_deprotonate(env,tim)
  end if
end subroutine deprotonate

!================================================================================!

subroutine tautomerize(env,tim)
!*****************************************************
!* subroutine tautomerize
!* driver for the automated tautomer search
!*****************************************************
  use iso_fortran_env,only:wp => real64
  use crest_data
  implicit none
  type(systemdata) :: env
  type(timer)   :: tim
  if (env%legacy) then
    call tautomerize_legacy(env,tim)
  else
    call crest_new_tautomerize(env,tim)
  end if
end subroutine tautomerize

!========================================================================================!

subroutine catchdiatomic(env)
!****************************************
!* subroutine catchdiatomic
!* if we only have one or two atoms just
!* write the "optimized" structure
!****************************************
  use crest_data
  use crest_parameters
  use strucrd
  use iomod,only:copy
  use cregen_interface
  implicit none
  type(systemdata) :: env
  integer :: ich
  type(coord) :: mol
  if (env%legacy) then
    call catchdiatomic_legacy(env)
  else
    call env%ref%to(mol)
    open (file=conformerfile,newunit=ich)
    mol%xyz = mol%xyz*bohr !to ang
    call wrxyz(ich,mol%nat,mol%at,mol%xyz,env%ref%etot)
    close (ich)
    call copy('xtbopt.xyz',conformerfile)
    call copy(conformerfile,'crest_rotamers.xyz')
    call copy(conformerfile,'crest_best.xyz')
  end if
  call newcregen(env,6,'crest_rotamers.xyz')
end subroutine catchdiatomic
