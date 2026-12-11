!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
program test_particle_escape_mpi
!
! Native MPI retirement, export accounting, and restart regression worker.
!
! :References: None
!
! :Owner:
!
! :Usage: test_particle_escape_mpi mode input nranks output
!
! :Dependencies: boundary, eos, initial, io, kdtree, memory, mpiutils,
!   part, particle_escape, particle_escape_mpi_test_utils, physcon,
!   radiation_utils, readwrite_dumps, units
!
 use io, only:id,nprocs,master,iprint,idisk1,set_io_unit_numbers,iverbose
 use mpiutils, only:init_mpi,finalise_mpi,barrier_mpi
 use initial, only:initialise,finalise
 use memory, only:allocate_memory
 use part, only:init_part,npart,xyzh,vxyzu,fxyzu,iorig,norig,npartoftype,nptmass,kill_particle,shuffle_part
 use eos, only:ieos,gamma,gmw,polyk,iopacity_type,use_var_comp
 use units, only:set_units
 use physcon, only:solarm,solarr
 use boundary, only:set_boundary
 use kdtree, only:tree_accuracy
 use radiation_utils, only:set_defaults_radiation,implicit_radiation,cv_type,kappa_cgs
 use particle_escape
 use particle_escape_mpi_test_utils
 use readwrite_dumps, only:write_fulldump,read_dump,write_smalldump,read_smalldump
 implicit none
 integer :: ierr,expected_ranks,i,j,previous
 integer(kind=8), parameter :: huge_id=9007199254740993_8,huge_reason=1152921504606846976_8
 integer(kind=8) :: old_id
 real :: t,h
 real, allocatable :: frozen(:,:)
 integer(kind=8), allocatable :: ids(:),reasons(:)
 character(len=256) :: mode,input,rank_text,output

 call get_command_argument(1,mode)
 call get_command_argument(2,input)
 call get_command_argument(3,rank_text)
 call get_command_argument(4,output)
 read(rank_text,*) expected_ranks
 call init_mpi(id,nprocs)
 if (nprocs/=expected_ranks) error stop 'FAIL: MPI ranks are not in one communicator'
 call set_io_unit_numbers()
 call initialise()
 call allocate_memory(512_8)
 call init_part()
 fxyzu = 0.
 call set_units(mass=solarm,dist=solarr,G=1.d0)
 call set_boundary(-40.,40.,-40.,40.,-40.,40.)
 tree_accuracy = 0.
 ieos = 2
 gamma = 5./3.
 gmw = 0.6
 polyk = 0.
 use_var_comp = .true.
 call set_defaults_radiation()
 iopacity_type = 2
 cv_type = 0
 implicit_radiation = .true.
 kappa_cgs = 0.4
 call set_defaults_escape()
 iverbose = -1
 select case(trim(mode))
 case('make','empty','huge')
    call make_escape_fixture(trim(mode)=='empty')
 case default
    call read_dump(trim(input),t,h,idisk1,iprint,id,nprocs,ierr)
    if (ierr/=0) error stop 'FAIL: MPI full-dump read'
    call update_fixture_eos()
 end select
 select case(trim(mode))
 case('make')
    if (n_escaped/=0) error stop 'FAIL: legacy fixture has an archive'
 case('retire','empty')
    call retire_and_check(2)
    call check_frozen_fixture(2)
 case('extend')
    call check_frozen_fixture(2)
    allocate(frozen(n_escape_fields,n_escaped),ids(n_escaped))
    frozen = escape_data(:,1:n_escaped)
    ids = escape_iorig(1:n_escaped)
    do i=1,npart
       if (iorig(i)/=64_8) cycle
       xyzh(1:3,i) = [24.,0.,0.]
       vxyzu(1:3,i) = boost+[3.,0.5,0.]
    enddo
    call retire_and_check(1)
    if (any(escape_data(:,1:2)/=frozen)) error stop 'FAIL: earlier records changed during incremental retirement'
    if (any(escape_iorig(1:2)/=ids)) error stop 'FAIL: earlier IDs changed during incremental retirement'
    call check_frozen_fixture(3)
 case('roundtrip')
    previous = n_escaped
    if (previous/=2 .and. previous/=3) error stop 'FAIL: missing restart archive'
    call check_frozen_fixture(previous)
    allocate(frozen(n_escape_fields,previous),ids(previous),reasons(previous))
    frozen = escape_data(:,1:previous)
    ids = escape_iorig(1:previous)
    reasons = escape_reason(1:previous)
    call write_smalldump(0.,trim(output)//'.small')
    call barrier_mpi()
    call read_smalldump(trim(output)//'.small',t,h,idisk1,iprint,id,nprocs,ierr)
    if (ierr/=0 .or. n_escaped/=previous) error stop 'FAIL: MPI small-dump archive count'
    if (any(escape_data(:,1:previous)/=frozen)) error stop 'FAIL: MPI small-dump changed archive'
    if (any(escape_iorig(1:previous)/=ids)) error stop 'FAIL: MPI small-dump changed IDs'
    if (any(escape_reason(1:previous)/=reasons)) error stop 'FAIL: MPI small-dump changed reasons'
    ! Small dumps omit live velocities and IDs: restore them from the full
    ! dump before producing the full restart used by the next test.
    call read_dump(trim(input),t,h,idisk1,iprint,id,nprocs,ierr)
    if (ierr/=0) error stop 'FAIL: MPI full restart after small-dump test'
 case('duplicate')
    if (id==master) then
       old_id = iorig(1)
       iorig(1) = escape_iorig(1)
    endif
    call validate_escape_archive(ierr)
    if (ierr==0) error stop 'FAIL: a remote duplicate ID was accepted'
    if (id==master) iorig(1) = old_id
 case('huge')
    ! Also exercise reading the master archive when this rank owns no live
    ! particles in that block and there are no replicated sinks to read.
    nptmass = 0
    do i=1,npart
       if (iorig(i)<=retained_count) cycle
       j = int(iorig(i))-65
       iorig(i) = huge_id+2*j
       call capture_escape_particle(i,0.,20.,2.,-0.1,0.,0.,1.,boost,2,0)
       escape_reason(n_escaped) = huge_reason+j
       call kill_particle(i,npartoftype)
    enddo
    call sync_escape_archive(0)
    call shuffle_part(npart)
 case('hugecheck')
    if (norig<huge_id+2) error stop 'FAIL: restart may reuse archived IDs'
 case default
    error stop 'FAIL: unknown MPI escape test mode'
 end select
 if (trim(mode)=='huge' .or. trim(mode)=='hugecheck') then
    if (n_escaped/=2) error stop 'FAIL: huge-ID archive count'
    if (any(escape_iorig(1:2)/=[huge_id,huge_id+2])) error stop 'FAIL: 64-bit archive ID communication'
    if (any(escape_reason(1:2)/=[huge_reason,huge_reason+1])) error stop 'FAIL: 64-bit reason communication'
 endif
 if (trim(mode)/='duplicate') then
    call write_fulldump(1.e-5,trim(output))
    call write_archive_csv(trim(output)//'.csv')
 endif
 if (id==master) print '(a,a,a,i0)', 'PASS: MPI escape ',trim(mode),' ranks=',nprocs
 call finalise()
 call finalise_mpi()
end program test_particle_escape_mpi
