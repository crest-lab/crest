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

module xhrotor_mod
  !***********************************************************************
  !* Terminal X-H rotor sampling (successor of the legacy "OH flip").
  !*
  !* A terminal X-H rotor is a heteroatom X (N,O,P,S,Se) with exactly one
  !* heavy neighbour A and one or two hydrogens, e.g. -OH, -SH, -NH2.
  !* Rotation about the A-X bond moves only these hydrogens, so the
  !* rotamers are cheap to build but can sit behind H-bond networks that
  !* the metadynamics does not reorganise reliably.
  !*
  !* For every conformer the routines here
  !*   1. step each rotor through the minima of its torsion potential
  !*      (periodicity taken from the local geometry of A),
  !*   2. combine the steps of rotors that are close in space, since
  !*      H-bonded donors only rearrange in a concerted fashion,
  !*   3. discard rotor states that are already present in the ensemble
  !*      for the same heavy-atom skeleton, and
  !*   4. discard structures with close contacts.
  !***********************************************************************
  use crest_parameters,only:wp,stdout,pi,bohr
  use strucrd,only:coord,i2e
  use molbuilder_classify_type,only:coord_classify
  use ls_rmsd,only:rmsd
  use geo,only:distance,unitv,dihedral,angleshift,rodrot
  use adjacency,only:setup_fragments
  implicit none
  private

  type :: xhrotor
    integer :: center = 0  !> X, the heteroatom carrying the hydrogens
    integer :: anchor = 0  !> A, heavy neighbour of X; A-X is the rotation axis
    integer :: ref = 0     !> R, neighbour of A that fixes the torsion zero
    integer :: nh = 0      !> number of hydrogens at X (1 or 2)
    integer :: hat(2) = 0  !> the hydrogens
    integer :: nfold = 0   !> periodicity of the torsion potential
  end type xhrotor

  type :: xhrotor_set
    integer :: nrot = 0
    type(xhrotor),allocatable :: rot(:)
    logical,allocatable :: skel(:)  !> atoms that no rotor moves
  end type xhrotor_set

  !> donor-donor distance below which two rotors are stepped together
  real(wp),parameter :: rcouple = 3.5_wp/bohr
  !> shortest contact allowed for a rotated hydrogen
  real(wp),parameter :: rclash = 1.0_wp/bohr
  !> clusters with at most this many joint states are enumerated in full
  integer,parameter :: maxprod = 243
  !> two rotor states are the same within this fraction of the torsion period
  real(wp),parameter :: ftol = 0.3_wp

  public :: xhrotor,xhrotor_set
  public :: xhrotors_identify,xhrotors_print,xhrotors_generate

!================================================================================!
contains  !> MODULE PROCEDURES START HERE
!================================================================================!

  subroutine xhrotors_identify(molc,rset)
    !***********************************************************************
    !* Find the terminal X-H rotors from the molecular graph in molc and
    !* assign each a torsion periodicity.
    !*
    !* The periodicity follows the anchor atom A:
    !*   4 neighbours (sp3)                      -> 3-fold
    !*   3 neighbours, planar (sp2)              -> 2-fold
    !*   3 neighbours, pyramidal (lone pair)     -> 3-fold
    !*   2 neighbours, bent                      -> 2-fold
    !*   6 neighbours (octahedral)               -> 4-fold
    !* Not treated as rotors: XH3 groups (rotation is a permutation),
    !* XH2 at a planar anchor (same reason), and linear anchors (the
    !* torsion is undefined).
    !*
    !* Input:
    !*    molc - classified reference structure (needs bond, hyb, nhn)
    !* Output:
    !*    rset - the rotors and the mask of atoms they leave in place
    !***********************************************************************
    implicit none
    type(coord_classify),intent(in) :: molc
    type(xhrotor_set),intent(out) :: rset
    type(xhrotor) :: r
    type(xhrotor),allocatable :: tmp(:)
    integer :: nat,ix,ia,j,k,nother
    real(wp) :: asum,amax
    real(wp),parameter :: planar = 350.0_wp*pi/180.0_wp
    real(wp),parameter :: linear = 170.0_wp*pi/180.0_wp

    nat = molc%nat
    rset%nrot = 0
    allocate (rset%rot(nat))
    allocate (rset%skel(nat),source=.true.)

    do ix = 1,nat
      select case (molc%at(ix))
      case (7,8,15,16,34)
      case default
        cycle
      end select
      if (molc%nhn(ix) /= 1) cycle
      r = xhrotor()
      r%center = ix
      r%nh = molc%hyb(ix)-1
      if (r%nh < 1.or.r%nh > 2) cycle

      k = 0
      do j = 1,nat
        if (molc%bond(j,ix) == 0) cycle
        if (molc%at(j) == 1) then
          k = k+1
          if (k <= 2) r%hat(k) = j
        else
          r%anchor = j
        end if
      end do
      if (k /= r%nh.or.r%anchor == 0) cycle
      ia = r%anchor

      !>-- a bond with a rotor at both ends is one torsion, keep the first
      if (any(rset%rot(1:rset%nrot)%center == ia.and. &
      &       rset%rot(1:rset%nrot)%anchor == ix)) cycle

      !>-- torsion reference: a neighbour of A, heavy atoms preferred
      nother = 0
      do j = 1,nat
        if (j == ix.or.molc%bond(j,ia) == 0) cycle
        nother = nother+1
        if (r%ref == 0) then
          r%ref = j
        else if (molc%at(r%ref) == 1.and.molc%at(j) /= 1) then
          r%ref = j
        end if
      end do
      if (nother < 1) cycle

      select case (nother)
      case (1)
        if (molc%angle(r%ref,ia,ix) > linear) cycle
        r%nfold = 2
      case (2)
        call angles_at(molc,ia,asum,amax)
        if (amax > linear) cycle
        if (asum > planar) then
          if (r%nh == 2) cycle
          r%nfold = 2
        else
          r%nfold = 3
        end if
      case (5)
        r%nfold = 4
      case default
        r%nfold = 3
      end select

      rset%nrot = rset%nrot+1
      rset%rot(rset%nrot) = r
      rset%skel(r%hat(1:r%nh)) = .false.
    end do

    allocate (tmp(rset%nrot))
    tmp(:) = rset%rot(1:rset%nrot)
    call move_alloc(tmp,rset%rot)
  end subroutine xhrotors_identify

!================================================================================!

  subroutine xhrotors_print(molc,rset,prch)
    !***********************************************
    !* Print the header of the X-H rotor sampling
    !* and the table of rotors found in molc.
    !***********************************************
    implicit none
    type(coord_classify),intent(in) :: molc
    type(xhrotor_set),intent(in) :: rset
    integer,intent(in) :: prch
    integer :: i
    character(len=12) :: grp,anc

    write (prch,*)
    write (prch,'(5x,''========================================'')')
    write (prch,'(5x,''|        X-H Rotor Sampling            |'')')
    write (prch,'(5x,''========================================'')')
    write (prch,'(1x,a,i0)') 'Terminal X-H rotors found: ',rset%nrot
    if (rset%nrot < 1) return
    write (prch,'(1x,a6,2x,a12,2x,a12,2x,a8)') 'rotor','group','anchor','n-fold'
    do i = 1,rset%nrot
      associate (r => rset%rot(i))
        if (r%nh == 1) then
          write (grp,'(a,a,i0,a)') trim(i2e(molc%at(r%center),'nc')),'H(',r%center,')'
        else
          write (grp,'(a,a,i0,a)') trim(i2e(molc%at(r%center),'nc')),'H2(',r%center,')'
        end if
        write (anc,'(a,a,i0,a)') trim(i2e(molc%at(r%anchor),'nc')),'(',r%anchor,')'
        write (prch,'(1x,i6,2x,a12,2x,a12,2x,i8)') i,adjustr(grp),adjustr(anc),r%nfold
      end associate
    end do
  end subroutine xhrotors_print

!================================================================================!

  subroutine xhrotors_generate(molc,rset,nall,structures,rthr,maxgen,fname,ngen,extra)
    !***********************************************************************
    !* Build new X-H rotor states for an ensemble and append them to a file.
    !*
    !* The conformers are taken as parents in the order given (lowest
    !* energy first) until maxgen structures have been written. Conformers
    !* that share a heavy-atom skeleton (RMSD without the rotor hydrogens
    !* below rthr) form a family; a rotor state that any family member or
    !* any earlier candidate of the family already has is not generated
    !* again.
    !*
    !* Input:
    !*    molc       - classified reference structure (topology)
    !*    rset       - rotors from xhrotors_identify
    !*    nall       - number of conformers
    !*    structures - the conformers, energy sorted, coordinates in Bohr
    !*    rthr       - skeleton RMSD threshold in Angstroem
    !*    maxgen     - maximum number of new structures
    !*    fname      - xyz file the new structures are appended to
    !*    extra      - (optional) further structures in Bohr whose rotor
    !*                 states count as known, e.g. the unoptimized
    !*                 candidates of an earlier pass. Never used as parents.
    !* Output:
    !*    ngen       - number of structures written
    !***********************************************************************
    implicit none
    type(coord_classify),intent(in) :: molc
    type(xhrotor_set),intent(in) :: rset
    integer,intent(in) :: nall
    type(coord),intent(in) :: structures(nall)
    real(wp),intent(in) :: rthr
    integer,intent(in) :: maxgen
    character(len=*),intent(in) :: fname
    integer,intent(out) :: ngen
    type(coord),intent(in),optional :: extra(:)

    type(coord) :: new
    real(wp),allocatable :: phi(:,:),gphi(:,:),cphi(:),xs(:,:,:),tol(:)
    integer,allocatable :: fam(:),gfam(:),kl(:,:)
    integer :: nrot,nat,ns,p,q,c,i,j,ich,ntot
    integer :: nfam,ncombo,ntry,nknown,nclash,nparent
    real(wp) :: rms,U(3,3),xc(3),yc(3),gdum(3,3)
    logical :: known

    ngen = 0
    nrot = rset%nrot
    nat = molc%nat
    if (nrot < 1.or.nall < 1.or.maxgen < 1) return

    !>-- rotor angles and skeleton coordinates of all conformers
    ns = count(rset%skel)
    ntot = nall
    if (present(extra)) ntot = nall+size(extra)
    allocate (phi(nrot,ntot),xs(3,ns,ntot),fam(ntot))
    allocate (gphi(nrot,maxgen),gfam(maxgen),cphi(nrot),tol(nrot))
    fam(:) = 0
    do i = 1,nrot
      tol(i) = ftol*2.0_wp*pi/real(rset%rot(i)%nfold,wp)
    end do
    do q = 1,nall
      call fill(q,structures(q)%xyz)
    end do
    do q = nall+1,ntot
      call fill(q,extra(q-nall)%xyz)
    end do

    nfam = 0
    ntry = 0
    nknown = 0
    nclash = 0
    nparent = 0
    open (newunit=ich,file=fname,position='append')
    PARENTS: do p = 1,nall
      if (ngen >= maxgen) exit PARENTS
      nparent = nparent+1

      !>-- open a new family and collect the conformers with this skeleton
      if (fam(p) == 0) then
        nfam = nfam+1
        fam(p) = nfam
        !$omp parallel do default(shared) private(q,rms,U,xc,yc,gdum) schedule(static)
        do q = p+1,ntot
          if (fam(q) /= 0) cycle
          call rmsd(ns,xs(:,:,q),xs(:,:,p),0,U,xc,yc,rms,.false.,gdum)
          if (rms*bohr < rthr) fam(q) = nfam
        end do
        !$omp end parallel do
      end if

      call rotor_combos(rset,structures(p)%xyz,kl,ncombo)
      do c = 1,ncombo
        if (ngen >= maxgen) exit PARENTS
        ntry = ntry+1
        new = structures(p)
        call rotor_apply(rset,kl(:,c),new%xyz)
        do i = 1,nrot
          cphi(i) = rotor_angle(rset%rot(i),new%xyz)
        end do

        known = .false.
        do q = 1,ntot
          if (fam(q) /= fam(p)) cycle
          if (same_state(cphi,phi(:,q))) then
            known = .true.
            exit
          end if
        end do
        if (.not.known) then
          do q = 1,ngen
            if (gfam(q) /= fam(p)) cycle
            if (same_state(cphi,gphi(:,q))) then
              known = .true.
              exit
            end if
          end do
        end if
        if (known) then
          nknown = nknown+1
          cycle
        end if

        if (rotor_clash(molc,rset,kl(:,c),new%xyz)) then
          nclash = nclash+1
          cycle
        end if

        ngen = ngen+1
        gphi(:,ngen) = cphi(:)
        gfam(ngen) = fam(p)
        new%comment = '!XH'
        call new%append(ich)
      end do
    end do PARENTS
    close (ich)

    write (stdout,'(1x,a,i0,a,i0)') 'Parent conformers processed    : ',nparent,' of ',nall
    write (stdout,'(1x,a,i0)') 'Heavy-atom skeleton families   : ',nfam
    write (stdout,'(1x,a,i0)') 'Rotor states tried             : ',ntry
    write (stdout,'(1x,a,i0)') '  already in the ensemble      : ',nknown
    write (stdout,'(1x,a,i0)') '  discarded (close contacts)   : ',nclash
    write (stdout,'(1x,a,i0)') 'New structures generated       : ',ngen
    if (ngen >= maxgen.and.nparent < nall) then
      write (stdout,'(1x,a,i0,a)') 'Limit of ',maxgen, &
      &  ' new structures reached, remaining conformers skipped.'
    end if

  contains

    subroutine fill(iq,xyz)
      !**************************************************************
      !* Store rotor angles and skeleton coordinates of structure iq.
      !**************************************************************
      integer,intent(in) :: iq
      real(wp),intent(in) :: xyz(:,:)
      integer :: ii,jj
      do ii = 1,nrot
        phi(ii,iq) = rotor_angle(rset%rot(ii),xyz)
      end do
      jj = 0
      do ii = 1,nat
        if (.not.rset%skel(ii)) cycle
        jj = jj+1
        xs(:,jj,iq) = xyz(:,ii)
      end do
    end subroutine fill

    logical function same_state(a,b)
      !**************************************************************
      !* True if two rotor angle vectors agree within tol for every
      !* rotor (angle differences taken modulo 2 pi).
      !**************************************************************
      real(wp),intent(in) :: a(nrot),b(nrot)
      integer :: ii
      same_state = .true.
      do ii = 1,nrot
        if (abs(angleshift(a(ii)-b(ii))) > tol(ii)) then
          same_state = .false.
          return
        end if
      end do
    end function same_state

  end subroutine xhrotors_generate

!================================================================================!

  subroutine rotor_combos(rset,xyz,kl,ncombo)
    !***********************************************************************
    !* List the rotor steps to try for one conformer.
    !*
    !* Each column of kl holds one step per rotor (0 = leave in place,
    !* s = rotate by s periods of the torsion potential). The list starts
    !* with all single-rotor steps. Rotors whose heteroatoms are within
    !* rcouple of each other are then grouped into clusters, and for each
    !* cluster the joint steps are added: every combination if the cluster
    !* has at most maxprod states, otherwise all steps of coupled pairs and
    !* of connected triples (a-b-c with b coupled to both), plus the
    !* uniform step of the whole cluster.
    !***********************************************************************
    implicit none
    type(xhrotor_set),intent(in) :: rset
    real(wp),intent(in) :: xyz(:,:)
    integer,allocatable,intent(out) :: kl(:,:)
    integer,intent(out) :: ncombo
    integer,allocatable :: cpl(:,:)  !> adjacency matrix of the coupled rotors
    integer,allocatable :: clus(:),mem(:),k(:)
    integer :: nrot,i,j,l,s,t,w,m,nclus,ic,nprod,a,b,c

    nrot = rset%nrot
    ncombo = 0
    allocate (kl(nrot,max(8,4*nrot)),source=0)
    allocate (cpl(nrot,nrot),source=0)
    allocate (mem(nrot),k(nrot),source=0)

    !>-- single steps
    do i = 1,nrot
      do s = 1,rset%rot(i)%nfold-1
        k(:) = 0
        k(i) = s
        call push(k)
      end do
    end do
    if (nrot < 2) return

    !>-- clusters of spatially coupled rotors
    do i = 1,nrot
      do j = 1,i-1
        if (distance(xyz(:,rset%rot(i)%center),xyz(:,rset%rot(j)%center)) < rcouple) then
          cpl(j,i) = 1
          cpl(i,j) = 1
        end if
      end do
    end do
    call setup_fragments(nrot,cpl,clus)
    nclus = maxval(clus)

    !>-- joint steps within each cluster
    do ic = 1,nclus
      m = 0
      do i = 1,nrot
        if (clus(i) == ic) then
          m = m+1
          mem(m) = i
        end if
      end do
      if (m < 2) cycle
      nprod = 1
      do i = 1,m
        nprod = nprod*rset%rot(mem(i))%nfold
        if (nprod > maxprod) exit
      end do

      if (nprod <= maxprod) then
        !>-- odometer over all states of the cluster
        k(:) = 0
        do
          i = 1
          do while (i <= m)
            a = mem(i)
            k(a) = k(a)+1
            if (k(a) < rset%rot(a)%nfold) exit
            k(a) = 0
            i = i+1
          end do
          if (i > m) exit
          if (count(k /= 0) >= 2) call push(k)
        end do
      else
        do i = 1,m
          do j = i+1,m
            a = mem(i); b = mem(j)
            if (cpl(a,b) == 0) cycle
            do s = 1,rset%rot(a)%nfold-1
              do t = 1,rset%rot(b)%nfold-1
                k(:) = 0
                k(a) = s
                k(b) = t
                call push(k)
              end do
            end do
          end do
        end do
        !>-- connected triples a-b-c, b in the middle. A triangle would
        !>   come up once per middle atom, so it is taken for the lowest b only
        do j = 1,m
          b = mem(j)
          do i = 1,m
            a = mem(i)
            if (a == b.or.cpl(a,b) == 0) cycle
            do l = i+1,m
              c = mem(l)
              if (c == b.or.cpl(c,b) == 0) cycle
              if (cpl(a,c) /= 0.and.b > a) cycle
              do s = 1,rset%rot(a)%nfold-1
                do t = 1,rset%rot(b)%nfold-1
                  do w = 1,rset%rot(c)%nfold-1
                    k(:) = 0
                    k(a) = s
                    k(b) = t
                    k(c) = w
                    call push(k)
                  end do
                end do
              end do
            end do
          end do
        end do
        do s = 1,maxval(rset%rot(mem(1:m))%nfold)-1
          k(:) = 0
          do i = 1,m
            k(mem(i)) = mod(s,rset%rot(mem(i))%nfold)
          end do
          if (count(k /= 0) >= 4) call push(k)
        end do
      end if
    end do

  contains

    subroutine push(knew)
      !***********************************************
      !* Append one step vector to kl, growing it if
      !* necessary.
      !***********************************************
      integer,intent(in) :: knew(:)
      integer,allocatable :: tmp(:,:)
      if (ncombo == size(kl,2)) then
        allocate (tmp(nrot,2*ncombo),source=0)
        tmp(:,1:ncombo) = kl(:,1:ncombo)
        call move_alloc(tmp,kl)
      end if
      ncombo = ncombo+1
      kl(:,ncombo) = knew(:)
    end subroutine push

  end subroutine rotor_combos

!================================================================================!

  subroutine rotor_apply(rset,k,xyz)
    !***************************************************************
    !* Rotate the hydrogens of every rotor i by k(i) periods about
    !* its anchor-center axis, in place.
    !***************************************************************
    implicit none
    type(xhrotor_set),intent(in) :: rset
    integer,intent(in) :: k(:)
    real(wp),intent(inout) :: xyz(:,:)
    real(wp) :: ax(3),v(3),theta
    integer :: i,h,ih

    do i = 1,rset%nrot
      if (k(i) == 0) cycle
      associate (r => rset%rot(i))
        theta = 2.0_wp*pi*real(k(i),wp)/real(r%nfold,wp)
        ax = xyz(:,r%center)-xyz(:,r%anchor)
        do h = 1,r%nh
          ih = r%hat(h)
          v = xyz(:,ih)-xyz(:,r%center)
          call rodrot(v,ax,theta)
          xyz(:,ih) = xyz(:,r%center)+v
        end do
      end associate
    end do
  end subroutine rotor_apply

!================================================================================!

  logical function rotor_clash(molc,rset,k,xyz)
    !***************************************************************
    !* True if a rotated hydrogen comes closer than rclash to any
    !* atom other than its own heteroatom.
    !***************************************************************
    implicit none
    type(coord_classify),intent(in) :: molc
    type(xhrotor_set),intent(in) :: rset
    integer,intent(in) :: k(:)
    real(wp),intent(in) :: xyz(:,:)
    integer :: i,h,ih,j

    rotor_clash = .false.
    do i = 1,rset%nrot
      if (k(i) == 0) cycle
      do h = 1,rset%rot(i)%nh
        ih = rset%rot(i)%hat(h)
        do j = 1,molc%nat
          if (j == ih.or.j == rset%rot(i)%center) cycle
          if (distance(xyz(:,j),xyz(:,ih)) < rclash) then
            rotor_clash = .true.
            return
          end if
        end do
      end do
    end do
  end function rotor_clash

!================================================================================!

  function rotor_angle(r,xyz) result(phi)
    !***************************************************************
    !* Torsion angle of a rotor in radians between -pi and pi: the
    !* dihedral R-A-X-(X+u), with u the sum of the X-H unit vectors.
    !* Using the sum makes the angle independent of the order of the
    !* two hydrogens of an XH2 group.
    !***************************************************************
    implicit none
    type(xhrotor),intent(in) :: r
    real(wp),intent(in) :: xyz(:,:)
    real(wp) :: phi
    real(wp) :: u(3),v(3)
    integer :: h

    u = 0.0_wp
    do h = 1,r%nh
      v = xyz(:,r%hat(h))-xyz(:,r%center)
      call unitv(v)
      u = u+v
    end do
    phi = dihedral(xyz(:,r%anchor)-xyz(:,r%ref),xyz(:,r%center)-xyz(:,r%anchor),u)
  end function rotor_angle

!================================================================================!

  subroutine angles_at(molc,ia,asum,amax)
    !***************************************************************
    !* Sum and maximum of the bond angles at atom ia (radians).
    !***************************************************************
    implicit none
    type(coord_classify),intent(in) :: molc
    integer,intent(in) :: ia
    real(wp),intent(out) :: asum,amax
    integer :: i,j
    real(wp) :: a

    asum = 0.0_wp
    amax = 0.0_wp
    do i = 1,molc%nat
      if (molc%bond(i,ia) == 0) cycle
      do j = 1,i-1
        if (molc%bond(j,ia) == 0) cycle
        a = molc%angle(i,ia,j)
        asum = asum+a
        amax = max(amax,a)
      end do
    end do
  end subroutine angles_at

!================================================================================!
end module xhrotor_mod
