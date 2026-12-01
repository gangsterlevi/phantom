!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module testneigh
!
! This module performs unit tests of the neighbour finding routines
!
! :References: None
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: boundary, deriv, dim, io, kdtree, kernel, mpidomain,
!   mpiutils, neighcompact, neighkdtree, part, random, testutils, timing,
!   unifdis
!
 implicit none
 public :: test_neigh

 private

contains
!-----------------------------------------------------------------------
!+
!   Unit tests of neighbour finding routines
!+
!-----------------------------------------------------------------------
subroutine test_neigh(ntests,npass)
 use dim,         only:maxp,periodic,ind_timesteps
 use io,          only:id,master,nprocs!,iverbose
 use mpiutils,    only:reduceall_mpi
 use part,        only:npart,npartoftype,massoftype,xyzh,vxyzu,hfact,igas,kill_particle
 use kernel,      only:radkern2,radkern
 use unifdis,     only:set_unifdis
 use timing,      only:getused
 use random,      only:ran2
 use mpidomain,   only:i_belong
 use part,        only:maxphase,iphase,isetphase,igas,iactive,isdead_or_accreted
 use testutils,   only:checkval,checkvalbuf_start,checkvalbuf,checkvalbuf_end,update_test_scores
 use neighkdtree, only:build_tree,get_neighbour_list,ncells,leaf_is_active
 use kdtree,      only:inodeparts,inoderange,tree_accuracy
 use mpidomain,   only:i_belong
 use boundary,    only:xmin,xmax,ymin,ymax,zmin,zmax,dybound,dzbound
 use neighkdtree, only:dcellx,dcelly,dcellz
 use boundary, only:dxbound
 use deriv,       only:get_density_global
 integer, intent(inout) :: ntests,npass
 real                   :: psep,hzero,totmass,dxboundp,dyboundp,dzboundp
 real                   :: xminp,xmaxp,yminp,ymaxp,zminp,zmaxp
 real                   :: rhozero,hi21,dx,dy,dz,xi,yi,zi,q2,hmin,hmax,hi
 integer                :: i,j,icell,ixyzcachesize,ncellstest,nfailedprev,maxpen
 integer                :: nneigh,nneighexact,nneightry,max1,max2,ncheck1,ncheck2,nwarn
 integer                :: ip,nactiveneigh
 integer                :: nparttot
 integer(kind=8)        :: nptot
 integer                :: npartincell,ierrmax
 logical                :: hasactive
 integer                :: maxneighi,minneigh,iseed,nneightest,itest,ndead
 integer(kind=8)        :: meanneigh,i8
 integer :: nfailed(8)
 logical                :: iactivei,iactivej,activecell,check_particle
 real, allocatable :: xyzcache(:,:)
 integer, allocatable :: listneigh(:)
 character(len=1), dimension(3), parameter :: xlabel = (/'x','y','z'/)

 if (id==master) write(*,"(a,/)") '--> TESTING NEIGHBOUR FINDING'
!
!--allocate memory for neighbour list
!
 allocate(listneigh(maxp))
!
!--set up a random particle distribution
!
 npart = 0
 nptot = 0
 if (periodic) then
    xminp = xmin
    xmaxp = xmax
    yminp = ymin
    ymaxp = ymax
    zminp = zmin
    zmaxp = zmax
 else
    xminp = -1.
    xmaxp = 1.
    yminp = -2.
    ymaxp = 0.
    zminp = 1.
    zmaxp = 3.
 endif

 dxboundp = xmaxp-xminp
 dyboundp = ymaxp-yminp
 dzboundp = zmaxp-zminp
 psep = (xmaxp-xminp)/32.

 call set_unifdis('random',id,master,xminp,xmaxp,yminp,ymaxp,zminp,zmaxp,psep,&
                  hfact,npart,xyzh,periodic,nptot=nptot,mask=i_belong)
 npartoftype(:) = 0
 npartoftype(igas) = npart
 !print*,'thread ',id,' npart = ',npart
 !iverbose = 3

 tree_accuracy = 0.5
 rhozero = 7.5
 hfact = 1.2
 totmass = rhozero/(dxboundp*dyboundp*dzboundp)
 massoftype(igas) = totmass/reduceall_mpi('+',npart)
 hzero = hfact*(massoftype(1)/rhozero)**(1./3.)

 hmin = 0.01*hzero
 hmax = 0.2/dxboundp !0.25/dxboundp

 if (ind_timesteps) then
    nneightest = 4
 else
    nneightest = 2
 endif

 over_tests: do itest=1,nneightest

    iseed = -24358
    ip = 0
    do i8=1_8,nptot
       hi = hmin + ran2(iseed)*(hmax - hmin)
       if (i_belong(i8)) then
          ip = ip + 1
          !--give random smoothing lengths
          xyzh(4,ip) = hi
       endif
    enddo
    npart = ip

    if (ind_timesteps) then
!----------------------------------------------------
! TEST 1: WITH ALL PARTICLES ACTIVE
! TEST 2: SOME PARTICLES DEAD OR ACCRETED
! TEST 3: WITH ONLY A FRACTION OF PARTICLES ACTIVE
! TEST 4: AS TEST 3, AFTER A DENSITY PASS, WITH THE FORCE'S
!         SEARCH FOR NEIGHBOURS WITHIN EITHER SMOOTHING LENGTH
!----------------------------------------------------
       do i=1,npart
          if (itest==3 .or. itest==4) then
             !--partially active
             if (xyzh(4,i) < (hmin + 0.2*(hmax-hmin))) then
                iphase(i) = isetphase(igas,iactive=.true.)
             else
                iphase(i) = isetphase(igas,iactive=.false.)
             endif
          elseif (itest==2) then
             !--mark a number of particles as dead or accreted
             if (xyzh(4,i) > (hmin + 0.2*(hmax-hmin))) xyzh(4,i) = -abs(xyzh(4,i))
             if (mod(i,1000)==0) call kill_particle(i)
             iphase(i) = isetphase(igas,iactive=.true.)
          else
             !--all active
             iphase(i) = isetphase(igas,iactive=.true.)
          endif
       enddo
    else
       if (maxphase==maxp) iphase(1:npart) = isetphase(igas,iactive=.true.)
    endif
!
!--setup the tree
!
    if (id==master) write(*,"(/,1x,2(a,i1),a,/)") 'Test ',itest,' of ',nneightest,': building tree...'
    call build_tree(npart,npart,xyzh,vxyzu)
!
!--count dead particles
!
    ndead = 0
    do i=1,npart
       if (isdead_or_accreted(xyzh(4,i))) ndead = ndead + 1
    enddo
!
!--check that the number of cells is non-zero
!
    call checkval((ncells>0),.true.,nfailed(1),'ncells > 0')
    call update_test_scores(ntests,nfailed(1:1),npass)
!
!--check the assignment of positive or negative
!  to the head of the cell that specifies whether
!  or not the cell contains active particles
!
    if (ind_timesteps) then
       if (itest /= 2) then
          ncheck1 = 0
          ncheck2 = 0
          nfailed = 0
          call checkvalbuf_start('active/inactive cells')
          !!$omp parallel do default(none) &
          !!$omp shared(ncells,leaf_is_active,iphase,ll) &
          !!$omp private(i,activecell,hasactive,iactivei,npartincell) &
          !!$omp reduction(+:nfail,ncheck1,ncheck2)
          do icell=1,int(ncells)
             if (leaf_is_active(icell) < 0) then
                activecell = .false.
             else
                activecell = .true.
             endif
             npartincell = 0
             hasactive   = .false.
             not_empty: if (leaf_is_active(icell) /= 0) then
                do ip = inoderange(1,icell), inoderange(2,icell)
                   npartincell = npartincell + 1
                   i = inodeparts(ip)
                   if (ind_timesteps) then
                      i = abs(i)
                   endif
                   iactivei = iactive(iphase(i))
                   if (iactivei) hasactive = .true.
                   if (.not.activecell) then
                      call checkvalbuf(iactivei,.false.,'inactive cell contains active particle',nfailed(1),ncheck1)
                   endif
                enddo
                if (activecell .and. npartincell > 0) then
                   call checkvalbuf(hasactive,.true.,'active cell has at least one active particle',nfailed(2),ncheck2)
                endif
             endif not_empty
          enddo
          !!$omp end parallel do
          ierrmax = 0
          if (ncheck1 > 0) then
             call checkvalbuf_end('inactive cells have no active particles',ncheck1,nfailed(1),ierrmax,0,npart)
          endif
          call checkvalbuf_end('active cells have at least one active particle',ncheck2,nfailed(2),ierrmax,0,npart)

          call update_test_scores(ntests,nfailed(1:2),npass)
       endif
    endif

    !
    !--individual timesteps: density, then the force's neighbour search
    !
    if (itest==4 .and. nprocs==1) then
       nactiveneigh = 0
       do i=1,npart
          if (iactive(iphase(i))) nactiveneigh = nactiveneigh + 1
       enddo
       call get_density_global(1,nactive=nactiveneigh,make_tree=.true.)
       call check_neighbours_after_density(listneigh,ntests,npass)
    endif

    dochecks: if (itest == 1 .or. itest == 3) then

       ixyzcachesize = 60000*int((radkern/2.0)**3)
       if (.not.allocated(xyzcache)) allocate(xyzcache(3,ixyzcachesize))
!
!--now pick a sample of particles, find their neighbours via "get_neighbour_list" and
!  check it via a direct evaluation
!
       ncellstest = 10
       nfailed(:) = 0
       max1 = 0
       max2 = 0
       ncheck1 = 0
       ncheck2 = 0
       maxneighi = 0
       minneigh  = huge(minneigh)
       meanneigh = 0
       call checkvalbuf_start('neighbour number')
       nwarn = 0
       listneigh(:) = 0

       over_cells: do icell=1,int(ncells)
          i = leaf_is_active(icell)
          if (i==0) cycle over_cells

          if (i < 0) then
             activecell = .false.
             i = -i
          else
             activecell = .true.
          endif

          call get_neighbour_list(icell,listneigh,nneightry,xyzh,xyzcache,ixyzcachesize)

          over_parts: do ip = inoderange(1,icell),inoderange(2,icell)
             i = inodeparts(ip)
             iactivei = .true.
             if (ind_timesteps) then
                i = abs(i)
                iactivei = iactive(iphase(i))
             endif
             xi = xyzh(1,i)
             yi = xyzh(2,i)
             zi = xyzh(3,i)
             hi = xyzh(4,i)
             hi21 = 1./(hi*hi)
             !
             !--first work out the correct answer:
             !  i.e., the actual number of neighbours
             !  by a direct summation over all particles
             !
             nneighexact = 0
             iactivej    = .true.

             do j=1,npart
                if (ind_timesteps) iactivej = iactive(iphase(j))               !
                !--an active cell should return a list of both active
                !  and inactive neighbours. An inactive cell should
                !  get contributions from active neighbours ONLY
                !
                if (activecell .or. iactivej) then
                   dx = xi - xyzh(1,j)
                   dy = yi - xyzh(2,j)
                   dz = zi - xyzh(3,j)
                   if (periodic) then
                      if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
                      if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
                      if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
                   endif
                   q2 = (dx*dx + dy*dy + dz*dz)*hi21
                   if (q2 < radkern2) then
                      nneighexact = nneighexact + 1
                   endif
                endif
             enddo
             maxneighi = max(nneighexact,maxneighi)
             minneigh  = min(nneighexact,minneigh)
             meanneigh = meanneigh + nneighexact

             !
             !--get the number of actual neighbours from
             !  the trial list using the neighbour cache
             !  (with spillover, exactly as in the code)
             !
             nneigh = 0
             do j=1,nneightry
                if (ind_timesteps) iactivej = iactive(iphase(listneigh(j)))
                if (activecell .or. iactivej) then
                   if (j <= ixyzcachesize) then
                      dx = xi - xyzcache(1,j)
                      dy = yi - xyzcache(2,j)
                      dz = zi - xyzcache(3,j)
                   else
                      dx = xi - xyzh(1,listneigh(j))
                      dy = yi - xyzh(2,listneigh(j))
                      dz = zi - xyzh(3,listneigh(j))
                   endif
                   if (periodic) then
                      if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
                      if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
                      if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
                   endif
                   q2 = (dx*dx + dy*dy + dz*dz)*hi21
                   if (q2 < radkern2) then
                      nneigh = nneigh + 1
                   endif
                endif
             enddo
             call checkvalbuf(nneigh,nneighexact,0,'nneigh (cached)',nfailed(1),ncheck1,max1)
             !
             !--get the number of actual neighbours using the
             !  un-cached values of xyz
             !
             nneigh = 0
             check_particle = .true.
             if (periodic) check_particle = (radkern*hi < min(0.5*dxbound-2.*dcellx,0.5*dybound-2.*dcelly,0.5*dzbound-2.*dcellz))
             check: if (check_particle) then
                do j=1,nneightry
                   if (ind_timesteps) iactivej = iactive(iphase(listneigh(j)))
                   if (activecell .or. iactivej) then
                      dx = xi - xyzh(1,listneigh(j))
                      dy = yi - xyzh(2,listneigh(j))
                      dz = zi - xyzh(3,listneigh(j))
                      if (periodic) then
                         if (abs(dx) > 0.5*dxbound) dx = dx - dxbound*SIGN(1.0,dx)
                         if (abs(dy) > 0.5*dybound) dy = dy - dybound*SIGN(1.0,dy)
                         if (abs(dz) > 0.5*dzbound) dz = dz - dzbound*SIGN(1.0,dz)
                      endif
                      q2 = (dx*dx + dy*dy + dz*dz)*hi21
                      if (q2 < radkern2) then
                         nneigh = nneigh + 1
                      endif
                   endif
                enddo
                nfailedprev = nfailed(2)
                call checkvalbuf(nneigh,nneighexact,0,'nneigh (no cache)',nfailed(2),ncheck2,max2)

                if (nfailed(2) > nfailedprev) then
                   !
                   !--check for double counting in neighbour list
                   !
                   do j=1,nneightry
                      if (nwarn < 20) then
                         if (any(listneigh(1:j-1)==listneigh(j))) then
                            nwarn = nwarn + 1
                            print*,' ERROR: double counting in neighbour list ',listneigh(j) !,listneigh(1:j-1)
                         endif
                      endif
                   enddo
                endif
             endif check

          enddo over_parts
       enddo over_cells

       call checkvalbuf_end('nneigh (cached)',  ncheck1,nfailed(1),max1,0)
       call checkvalbuf_end('nneigh (no cache)',ncheck2,nfailed(2),max2,0,npart)
       write(*,"(1x,2(a,i6),a,f9.2)") 'max nneigh = ',maxneighi,&
    ' min nneigh = ',minneigh,' mean = ',meanneigh/real(ncheck2)

       call update_test_scores(ntests,nfailed(1:2),npass)

    endif dochecks

 enddo over_tests

!
!--check neighbour finding with some pathological configurations
!
 nneightest = nneightest + 1
 if (id==master) write(*,"(/,1x,a,i2,a,/)") 'Test ',nneightest,': building tree...'
 do maxpen=1,3
    if (id==master) write(*,"(a)") ' particles in a line in '//xlabel(maxpen)//' direction '

    !--particles in a line
    nparttot = 20 * nprocs
    psep  = dxbound/nparttot
    massoftype(1)   = 2.
    npart = 0
    do i=1,nparttot
       if (mod(i,nprocs) == id) then
          npart = npart + 1
          xyzh(:,npart) = 0.
          xyzh(maxpen,npart)  = (i-1)*psep
          xyzh(4,npart)       = hfact*psep
          if (maxphase==maxp) iphase(npart) = isetphase(igas,iactive=.true.)
       endif
    enddo
    npartoftype(:) = 0
    npartoftype(igas) = npart

    call build_tree(npart,npart,xyzh,vxyzu)
    !
    !--check that the number of cells is non-zero
    !
    call checkval((ncells>0),.true.,nfailed(1),'ncells > 0')
    call update_test_scores(ntests,nfailed(1:1),npass)

 enddo

 if (allocated(xyzcache)) deallocate(xyzcache)
 deallocate(listneigh)

 call test_compacted_neighbours(ntests,npass)

 if (id==master) write(*,"(/,a,/)") '<-- NEIGHBOUR TEST COMPLETE'

end subroutine test_neigh

!-----------------------------------------------------------------------
!+
!  Check CSR rows against all pairs, including unequal smoothing lengths,
!  inactive and boundary particles, periodic images and remote candidates.
!  An undersized output must still report the complete storage requirement.
!+
!-----------------------------------------------------------------------
subroutine test_compacted_neighbours(ntests,npass)
!$ use omp_lib, only:omp_get_max_threads,omp_set_num_threads
 use testutils,   only:checkval,checkvalbuf,checkvalbuf_end,update_test_scores
 use dim,         only:periodic,maxphase,maxp
 use part,        only:init_part,npart,npartoftype,massoftype,xyzh,vxyzu,iphase,isetphase,igas,iboundary
 use boundary,    only:xmin,xmax,ymin,ymax,zmin,zmax,mod_boundary
 use neighkdtree, only:build_tree,ncells
 use neighcompact, only:get_compacted_neighbour_list
 use kernel,     only:radkern2
 integer, intent(inout) :: ntests,npass
 integer, parameter :: np = 240,nextra = 3
 integer :: i,j,k,n,icell,ncompact,nlocal,nedges,needed,itest,nerr(5),ncheck(2),maxerr(2)
 integer :: ivar(3,np),visits(np),seen(np+nextra)
 integer, allocatable :: ijvar(:),icand(:),icand_start(:)
 real :: extra(4,nextra),dr(3),rij2,hj,extent(3)
 logical :: solve(np),within
 logical, allocatable :: expected(:,:)
!$ integer :: nthreads

 call init_part()
 npart = np
 npartoftype = 0
 npartoftype(igas) = np
 massoftype(igas) = 1./np
 vxyzu(:,1:np) = 0.
 extent = [xmax-xmin,ymax-ymin,zmax-zmin]
 solve = .true.
 do i = 1,np
    xyzh(1,i) = xmin + (mod(i-1,6)+0.5)*extent(1)/6.
    xyzh(2,i) = ymin + (mod((i-1)/6,5)+0.5)*extent(2)/5.
    xyzh(3,i) = zmin + ((i-1)/30+0.5)*extent(3)/8.
    xyzh(4,i) = minval(extent)*(0.04+0.01*mod(i,5))
    if (maxphase==maxp) iphase(i) = isetphase(igas,iactive=.true.)
 enddo
 xyzh(4,1) = 0.24*minval(extent)  ! neighbours outside their own support
 xyzh(1,2) = xmin + 0.01*extent(1)
 xyzh(1,3) = xmax - 0.01*extent(1)
 xyzh(2:3,3) = xyzh(2:3,2)
 xyzh(4,np) = -xyzh(4,np)
 solve(np) = .false.
 if (maxphase==maxp) then
    iphase(4) = isetphase(igas,iactive=.false.)
    solve(4) = .false.
    iphase(5) = isetphase(iboundary,iactive=.false.)
    npartoftype(igas) = np - 1
    npartoftype(iboundary) = 1
 endif
 extra = xyzh(:,1:nextra)
 extra(1,:) = extra(1,:) + 0.015*extent(1)
 call build_tree(npart,npart,xyzh,vxyzu)
 allocate(icand_start(int(ncells)+1),icand(nextra*int(ncells)))
 do icell = 1,int(ncells)
    icand_start(icell) = (icell-1)*nextra + 1
    icand(icand_start(icell):icand_start(icell)+nextra-1) = [(j,j=1,nextra)]
 enddo
 icand_start(int(ncells)+1) = size(icand)+1

 allocate(expected(np+nextra,np))
 expected = .false.
 do i = 1,np
    if (.not.solve(i)) cycle
    do j = 1,np+nextra
       if (j==i) cycle
       if (j <= np) then
          if (xyzh(4,j) <= 0.) cycle
          dr = xyzh(1:3,i) - xyzh(1:3,j)
          hj = xyzh(4,j)
       else
          dr = xyzh(1:3,i) - extra(1:3,j-np)
          hj = extra(4,j-np)
       endif
       if (periodic) call mod_boundary(dr(1),dr(2),dr(3))
       rij2 = dot_product(dr,dr)
       within = rij2 < radkern2*max(xyzh(4,i),hj)**2
       expected(j,i) = within
    enddo
 enddo
 needed = count(expected)
 allocate(ijvar(1))
 !$ nthreads = omp_get_max_threads()
 do itest = 1,2
    ! Start with one worker, then grow the team: each new worker must
    ! initialise its own thread-private scratch arrays.
    !$ if (itest==1) call omp_set_num_threads(1)
    !$ if (itest==2) call omp_set_num_threads(nthreads)
    call get_compacted_neighbour_list(xyzh,ivar,ijvar,ncompact,nlocal,nedges,&
                                      icand_start,icand,extra,np)
    nerr = 0
    ncheck = 0
    maxerr = 0
    call checkval(ncompact,count(solve),0,nerr(1),'CSR contains every solver particle')
    call checkval(nedges,needed,0,nerr(2),'CSR storage requirement includes every pair')
    visits = 0
    do n = 1,ncompact
       i = ivar(3,n)
       visits(i) = visits(i) + 1
       call checkvalbuf(ivar(1,n),count(expected(:,i)),0,'CSR row count matches direct search',&
                        nerr(3),ncheck(1),maxerr(1))
       if (itest==1) cycle
       seen = 0
       do k = 1,ivar(1,n)
          j = ijvar(ivar(2,n)+k)
          seen(j) = seen(j) + 1
       enddo
       call checkvalbuf(count(seen /= merge(1,0,expected(:,i))),0,0,'CSR neighbours match direct search',&
                        nerr(4),ncheck(2),maxerr(2))
    enddo
    call checkvalbuf_end('CSR row count matches direct search',ncheck(1),nerr(3),maxerr(1),0)
    if (itest==2) call checkvalbuf_end('CSR neighbours match direct search',ncheck(2),nerr(4),maxerr(2),0)
    call checkval(count(visits /= merge(1,0,solve)),0,0,nerr(5),'CSR rows are unique and complete')
    call update_test_scores(ntests,nerr,npass)
    deallocate(ijvar)
    allocate(ijvar(needed))
 enddo
 deallocate(ijvar,icand_start,icand,expected)

end subroutine test_compacted_neighbours

!-----------------------------------------------------------------------
!+
!  After a density pass with individual timesteps, the force's symmetric
!  neighbour search (getj) must find, for every active particle i, every
!  particle j within the kernel radius of either particle (r < radkern*h_i
!  or r < radkern*h_j).  Checked against a direct count over all particles.
!+
!-----------------------------------------------------------------------
subroutine check_neighbours_after_density(listneigh,ntests,npass)
 use boundary,    only:dxbound,dybound,dzbound
 use dim,         only:periodic
 use kdtree,      only:inodeparts,inoderange
 use neighkdtree, only:get_neighbour_list,ncells,leaf_is_active,node
 use part,        only:npart,xyzh,iphase,iactive
 use io,          only:id,master
 use testutils,   only:checkvalbuf_start,checkvalbuf,checkvalbuf_end,update_test_scores
 integer, intent(inout) :: listneigh(:)
 integer, intent(inout) :: ntests,npass
 integer, parameter :: maxprint = 5
 integer :: icell,ip,i,j,k,nneightry,nneigh,nneighexact,nfailed(1),ncheck,maxerr,nprint,nmissed
 integer, allocatable :: leafof(:)
 real    :: xyzcache(3,1),rlim
 real    :: hi,hj,rij2

 rlim = huge(rlim)
 if (periodic) rlim = 0.5*min(dxbound,dybound,dzbound)  ! one periodic image only
 nfailed(:) = 0
 ncheck = 0
 maxerr = 0
 nprint = 0
 ! the leaf of every particle, to report the hmax of a missed neighbour's leaf
 allocate(leafof(npart))
 leafof(:) = 0
 do icell=1,int(ncells)
    if (leaf_is_active(icell) == 0) cycle
    do ip = inoderange(1,icell),inoderange(2,icell)
       leafof(abs(inodeparts(ip))) = icell
    enddo
 enddo
 call checkvalbuf_start('nneigh within h_i or h_j after density (getj)')
 over_cells: do icell=1,int(ncells)
    if (leaf_is_active(icell) <= 0) cycle over_cells
    call get_neighbour_list(icell,listneigh,nneightry,xyzh,xyzcache,0,getj=.true.)
    over_parts: do ip = inoderange(1,icell),inoderange(2,icell)
       i = abs(inodeparts(ip))
       if (.not.iactive(iphase(i))) cycle over_parts
       hi = xyzh(4,i)
       nneighexact = 0
       do j=1,npart
          if (pair_within(i,j,hi,rlim,hj,rij2)) nneighexact = nneighexact + 1
       enddo
       nneigh = 0
       do k=1,nneightry
          if (pair_within(i,listneigh(k),hi,rlim,hj,rij2)) nneigh = nneigh + 1
       enddo
       call checkvalbuf(nneigh,nneighexact,0,'nneigh within h_i or h_j after density (getj)',&
                        nfailed(1),ncheck,maxerr)
       if (nneigh /= nneighexact .and. nprint < maxprint .and. id==master) then
          nprint = nprint + 1
          print "(a,i8,a,es10.3,2(a,i6),a,es10.3)",' particle ',i,' h = ',hi,': force search finds ',nneigh,&
                ' neighbours, direct count ',nneighexact,'; its leaf hmax = ',node(leafof(i))%hmax
          nmissed = 0
          do j=1,npart
             if (.not.pair_within(i,j,hi,rlim,hj,rij2)) cycle
             if (any(listneigh(1:nneightry)==j)) cycle
             nmissed = nmissed + 1
             if (nmissed > maxprint) cycle
             print "(a,i8,a,l1,a,es10.3,2(a,f6.3),a,es10.3)",'    missed j = ',j,' active = ',iactive(iphase(j)),&
                   ' h_j = ',hj,' r/h_i = ',sqrt(rij2)/hi,' r/h_j = ',sqrt(rij2)/hj,&
                   ' hmax of its leaf = ',node(leafof(j))%hmax
          enddo
          if (nmissed > maxprint) print "(a,i8,a)",'    ... and ',nmissed-maxprint,' more'
       endif
    enddo over_parts
 enddo over_cells
 call checkvalbuf_end('nneigh within h_i or h_j after density (getj)',ncheck,nfailed(1),maxerr,0)
 call update_test_scores(ntests,nfailed,npass)
 deallocate(leafof)

end subroutine check_neighbours_after_density

!-----------------------------------------------------------------------
!+
!  whether particles i and j are within the kernel radius of either one
!  (nearest periodic image, up to a separation rlim), also returning
!  h_j and the squared separation
!+
!-----------------------------------------------------------------------
logical function pair_within(i,j,hi,rlim,hj,rij2)
 use boundary, only:mod_boundary
 use dim,      only:periodic
 use kernel,   only:radkern,radkern2
 use part,     only:xyzh
 integer, intent(in)  :: i,j
 real,    intent(in)  :: hi,rlim
 real,    intent(out) :: hj,rij2
 real :: dx,dy,dz

 hj = xyzh(4,j)
 rij2 = 0.
 pair_within = .false.
 if (hj <= 0. .or. radkern*max(hi,hj) >= rlim) return
 dx = xyzh(1,i) - xyzh(1,j)
 dy = xyzh(2,i) - xyzh(2,j)
 dz = xyzh(3,i) - xyzh(3,j)
 if (periodic) call mod_boundary(dx,dy,dz)
 rij2 = dx*dx + dy*dy + dz*dz
 pair_within = (rij2 < radkern2*hi*hi .or. rij2 < radkern2*hj*hj)

end function pair_within

end module testneigh
