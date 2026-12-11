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

subroutine crest_xhrotors(env,nnew)
  !***********************************************************************
  !* Sample additional orientations of terminal X-H groups (-OH, -SH,
  !* -NH2, ...) for the current conformer ensemble. Replaces the legacy
  !* "OH flip" (XHorient) in the iMTD-GC workflow.
  !*
  !* The rotors are identified once from the topology of the reference
  !* structure. New rotor states are generated for the conformers in
  !* crest_conformers.xyz (see xhrotor_mod), optimized, and appended to
  !* the latest crest_rotamers_*.xyz file. The caller has to run CREGEN
  !* on that file afterwards.
  !*
  !* Input:
  !*    env  - CREST's systemdata; env%maxflip limits the number of
  !*           generated structures
  !* Output:
  !*    nnew - number of structures that were generated and optimized
  !*           (0 if there is nothing to sort)
  !***********************************************************************
  use crest_parameters,only:wp,stdout
  use crest_data
  use strucrd
  use iomod
  use utilities
  use molbuilder_classify_type,only:coord_classify,setup_classify
  use xhrotor_mod
  implicit none
  type(systemdata),intent(inout) :: env
  integer,intent(out) :: nnew

  type(coord) :: mol
  type(coord_classify) :: molc
  type(xhrotor_set) :: rset
  type(coord),allocatable :: structures(:)
  integer :: nall,ich,T,Tn
  logical :: ex,multilevel(6)
  character(len=*),parameter :: xhfile = 'crest_xhrotors.xyz'

  nnew = 0

!>--- rotors from the topology of the reference structure
  call env%ref%to(mol)
  call setup_classify(mol,molc)
  call xhrotors_identify(molc,rset)
  if (rset%nrot < 1) return

  inquire (file=conformerfile,exist=ex)
  if (.not.ex) return
  call rdensemble(conformerfile,nall,structures)
  if (nall < 1) return
  if (structures(1)%nat /= mol%nat) return

  call xhrotors_print(molc,rset,stdout)
  write (stdout,'(1x,a,i0)') 'Max. number of new structures  : ',env%maxflip

!>--- the lowest conformer goes first into the file, so that the sorting
!>   after the optimization never ends up with an empty ensemble
  call remove(xhfile)
  open (newunit=ich,file=xhfile)
  call structures(1)%append(ich)
  close (ich)

  call new_ompautoset(env,'max',0,T,Tn)
  call xhrotors_generate(molc,rset,nall,structures,env%rthr,env%maxflip,xhfile,nnew)
  deallocate (structures)
  if (nnew < 1) then
    call remove(xhfile)
    return
  end if

  multilevel = .false.
  multilevel(4) = .true.
  call crest_optimize_append(env,xhfile,multilevel)
  if (env%iostatus_meta .ne. 0) return
  call remove(xhfile)
end subroutine crest_xhrotors

!================================================================================!

subroutine crest_xhrot_standalone(env,tim)
  !***********************************************************************
  !* Standalone runtype (-xhrot) for testing the X-H rotor sampling: the
  !* rotor states are generated for the input structure, or for all
  !* structures of an ensemble file (env%ensemblename, taken as parents
  !* in file order), optimized together with the parents, and sorted by
  !* CREGEN.
  !*
  !* With env%xhiter the sampling is repeated with the unique conformers
  !* found so far as parents. It stops when no untried rotor state is
  !* left, when a complete pass neither adds a conformer nor lowers the
  !* lowest energy, or after env%xhmaxiter passes. A pass cut short by
  !* env%maxflip is not complete and is always followed by another one.
  !* Rotor states tried in an earlier pass count as known and are not
  !* tried again.
  !*
  !* The structures before optimization (parents first) are kept in
  !* crest_xhrotors.xyz.
  !*
  !* Input:
  !*    env  - CREST's systemdata; env%maxflip limits the number of
  !*           generated structures
  !*    tim  - CREST's timer object
  !***********************************************************************
  use crest_parameters,only:wp,stdout
  use crest_data
  use strucrd
  use iomod
  use molbuilder_classify_type,only:coord_classify,setup_classify
  use xhrotor_mod
  implicit none
  type(systemdata),intent(inout) :: env
  type(timer),intent(inout) :: tim

  type(coord) :: mol
  type(coord_classify) :: molc
  type(xhrotor_set) :: rset
  type(coord),allocatable :: structures(:),tried(:)
  integer :: nnew,ich,T,Tn,nall,i,iter,nold,ncur,ntried
  logical :: multilevel(6),ex
  real(wp) :: eold,ecur
  real(wp),parameter :: ethr = 1.0e-4_wp  !> Eh, lowest energy counts as lowered beyond this
  character(len=*),parameter :: xhfile = 'crest_xhrotors.xyz'
  character(len=*),parameter :: tmpfile = 'crest_xhrotors.tmp.xyz'

  call tim%start(7,'X-H rotor sampling')

  call env%ref%to(mol)
  write (stdout,*) 'Input structure:'
  call mol%append(stdout)
  write (stdout,*)

!>--- parents: the ensemble file if one was given, else the input structure
  ex = .false.
  if (len_trim(env%ensemblename) > 0) inquire (file=trim(env%ensemblename),exist=ex)
  if (ex) then
    call rdensemble(trim(env%ensemblename),nall,structures)
    if (nall < 1) then
      write (stdout,'(1x,a)') '**ERROR** empty ensemble file '//trim(env%ensemblename)
      env%iostatus_meta = status_failed
      return
    end if
    do i = 1,nall
      if (structures(i)%nat /= mol%nat) then
        write (stdout,'(1x,a)') '**ERROR** all structures of the ensemble must have '// &
        &  'the same atoms as the first one'
        env%iostatus_meta = status_failed
        return
      end if
    end do
    write (stdout,'(1x,a,i0,a)') 'Parent structures              : ',nall, &
    &  ' (from '//trim(env%ensemblename)//')'
!>--- crest_xhrotors.xyz collects the structures of all passes, keep it
!>   in plain xyz format whatever the format of the files read
    structures(:)%wrextxyz = .false.
  else
    nall = 1
    allocate (structures(1))
    structures(1) = mol
  end if

  call setup_classify(mol,molc)
  call xhrotors_identify(molc,rset)
  call xhrotors_print(molc,rset,stdout)
  if (rset%nrot < 1) then
    write (stdout,'(1x,a)') 'Nothing to do.'
    call tim%stop(7)
    return
  end if
  write (stdout,'(1x,a,i0)') 'Max. number of new structures  : ',env%maxflip

  call remove(xhfile)
  open (newunit=ich,file=xhfile)
  do i = 1,nall
    call structures(i)%append(ich)
  end do
  close (ich)

  call new_ompautoset(env,'max',0,T,Tn)
  call xhrotors_generate(molc,rset,nall,structures,env%rthr,env%maxflip,xhfile,nnew)
  if (nnew < 1) then
    write (stdout,'(1x,a)') 'No new rotor states generated.'
    call tim%stop(7)
    return
  end if

  write (stdout,*)
  call smallhead('Optimization and sorting')
  multilevel = .false.
  multilevel(4) = .true.
  call crest_multilevel_oloop(env,xhfile,multilevel,0)
  if (env%iostatus_meta .ne. 0) then
    call tim%stop(7)
    return
  end if

!>--- (optional) further passes on the unique conformers found so far
  if (env%xhiter) then
    do iter = 2,env%xhmaxiter
      call rdensemble(conformerfile,nall,structures)
      call rdensemble(xhfile,ntried,tried)
      structures(:)%wrextxyz = .false.
      nold = nall
      eold = structures(1)%energy
      write (stdout,*)
      write (stdout,'(1x,a,i0)') 'X-H rotor sampling, pass ',iter
      call remove(tmpfile)
      open (newunit=ich,file=tmpfile)
      call structures(1)%append(ich)
      close (ich)
      call new_ompautoset(env,'max',0,T,Tn)
      call xhrotors_generate(molc,rset,nall,structures,env%rthr,env%maxflip, &
      &                      tmpfile,nnew,extra=tried)
      if (nnew < 1) then
        write (stdout,'(1x,a)') 'No new rotor states left, sampling converged.'
        exit
      end if
      call appendto(tmpfile,xhfile)
      call crest_optimize_append(env,tmpfile,multilevel)
      if (env%iostatus_meta .ne. 0) exit
      call confg_chk3(env)
      call rdensemble(conformerfile,ncur,tried)
      ecur = tried(1)%energy
      write (stdout,'(1x,a,i0,a,i0)') 'Unique conformers in window : ',nold,' -> ',ncur
      write (stdout,'(1x,a,f16.8,a,f16.8)') 'Lowest energy / Eh          : ',eold,' -> ',ecur
      if (ncur <= nold.and.ecur > eold-ethr.and.nnew < env%maxflip) then
        write (stdout,'(1x,a)') 'No new conformers in this pass, sampling converged.'
        exit
      end if
      if (iter == env%xhmaxiter) then
        write (stdout,'(1x,a,i0,a)') 'Stopped after ',env%xhmaxiter, &
        &  ' passes without convergence (see -xhiter <n>).'
      end if
    end do
    call remove(tmpfile)
  end if
  call tim%stop(7)
  if (env%iostatus_meta .ne. 0) return

  call V2terminating()
  write (stdout,'(/,1x,a,1x,a)') 'Final ensemble on file','<'//conformerfile//'>'
end subroutine crest_xhrot_standalone
