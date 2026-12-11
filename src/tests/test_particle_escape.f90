!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
program test_particle_escape
!
! Regression for configurable escape cuts, EOS defaults and native dump
! round trips. With an input-file argument, exercise retirement on a real
! restart in an isolated working directory instead of writing toy fixtures.
!
! :References: None
!
! :Owner: Levi van den Berg
!
! :Usage: test_particle_escape [inputfile]
!
! :Dependencies: energies, eos, escape_dynamics, infile_utils, initial, io,
!   memory, mpiutils, part, particle_escape, physcon, radiation_utils,
!   readwrite_dumps, timestep, units
!
 use initial, only:initialise,startrun,finalise
 use io, only:id,nprocs,iprint,idisk1,set_io_unit_numbers
 use mpiutils, only:init_mpi,finalise_mpi,reduceall_mpi,barrier_mpi
 use memory, only:allocate_memory
 use part, only:init_part,npart,npartoftype,igas,massoftype,xyzh,vxyzu,rho,poten,iorig,norig,&
                eos_vars,iX,iZ,itemp,rad,radprop,divcurlv,alphaind,nptmass,xyzmh_ptmass,vxyz_ptmass,do_radiation,gravity
 use physcon, only:solarm,solarr
 use units, only:set_units,unit_density
 use particle_escape
 use escape_dynamics, only:retire_escaping_particles,target_softened_potential
 use readwrite_dumps, only:write_fulldump,read_dump,write_smalldump,read_smalldump
 use radiation_utils, only:set_defaults_radiation,write_options_radiation,read_options_radiation,&
                          cv_type,implicit_radiation,exchange_radiation_energy,limit_radiation_flux
 use eos, only:ieos,iopacity_type,gamma,polyk
 use infile_utils, only:inopts,open_db_from_file,close_db
 use timestep, only:time
 use energies, only:compute_energies,etot_accounted,mtot_accounted
 implicit none
 type(inopts), allocatable :: db(:)
 real, allocatable :: expected(:,:)
 integer(kind=8), allocatable :: ids(:)
 integer :: i,pass,iu,ierr,nerr,nremoved,previous,initial_count
 real :: tf,hf,dt_limit,e_before,m_before,mass,momentum(3),angular(3),energy(6),e_after
 character(len=256) :: infile,logfile,evfile,dumpfile

 call init_mpi(id,nprocs)
 call set_io_unit_numbers()
 call initialise()
 if (command_argument_count() > 0) then
    call get_command_argument(1,infile)
    call startrun(infile,logfile,evfile,dumpfile)
    call compute_energies(time)
    e_before = etot_accounted
    m_before = mtot_accounted
    initial_count = int(reduceall_mpi('+',npart))+n_escaped
    escape_enabled = .true.
    escape_last_check = -1.
    call retire_escaping_particles(time,dt_limit,nremoved)
    if (nremoved <= 0) error stop 'FAIL: real restart selected no escaped particles'
    if (reduceall_mpi('+',npart)+n_escaped /= initial_count) error stop 'FAIL: lost particle records'
    call compute_energies(time)
    e_after = etot_accounted
    if (abs(mtot_accounted-m_before) > 100*epsilon(1.)*m_before) error stop 'FAIL: escaped mass not conserved'
    call get_escape_totals(mass,momentum,angular,energy)
    print *, 'ESCAPE_REAL',nremoved,npart,n_escaped,e_before,e_after,energy(6)
    call write_fulldump(time,'escaped_00000')
    call barrier_mpi()
    allocate(expected(n_escape_fields,n_escaped),ids(n_escaped))
    expected = escape_data(:,1:n_escaped)
    ids = escape_iorig(1:n_escaped)
    previous = n_escaped
    call read_dump('escaped_00000',tf,hf,idisk1,iprint,id,nprocs,ierr)
    if (ierr /= 0 .or. n_escaped /= previous) error stop 'FAIL: real restart archive count'
    if (any(escape_data(:,1:n_escaped) /= expected)) error stop 'FAIL: real restart archive values'
    if (any(escape_iorig(1:n_escaped) /= ids)) error stop 'FAIL: real restart archive IDs'
    call finalise()
    call finalise_mpi()
    stop
 endif

 call allocate_memory(8_8)
 call init_part()
 call set_units(mass=solarm,dist=solarr,G=1.d0)
 call set_defaults_escape()
 if (escape_enabled) error stop 'FAIL: escape must be opt in'
 if (.not.escape_selected(40000.,1.e-16/unit_density,20000.,2.,-1.,1.)) error stop 'FAIL: valid escape rejected'
 if (escape_selected(20000.,1.e-16/unit_density,20000.,2.,-1.,1.)) error stop 'FAIL: radius cut'
 if (escape_selected(40000.,1.e-14/unit_density,20000.,2.,-1.,1.)) error stop 'FAIL: density cut'
 if (escape_selected(40000.,1.e-16/unit_density,100.,2.,-1.,1.)) error stop 'FAIL: h/r cut'
 if (escape_selected(40000.,1.e-16/unit_density,20000.,1.,-1.,1.)) error stop 'FAIL: boundness cut'
 if (escape_selected(40000.,1.e-16/unit_density,20000.,2.,-1.,-1.)) error stop 'FAIL: outward cut'
 escape_require_unbound = .false.
 escape_require_outward = .false.
 escape_rmin = 0.
 escape_rho_max = 0.
 escape_h_over_r_min = 0.
 if (.not.escape_selected(1.,1.,1.,0.,-1.,-1.)) error stop 'FAIL: disabling cuts'
 if (abs(target_softened_potential(4.,1.)+0.25) > epsilon(1.)) error stop 'FAIL: Newtonian potential'
 if (abs(target_softened_potential(0.,1.)+1.4) > 10*epsilon(1.)) error stop 'FAIL: softened potential'
 call set_defaults_escape()
 escape_enabled = .true.
 escape_rmin = 12345.
 escape_rho_max = 2.e-15
 escape_h_over_r_min = 0.3
 escape_unbound_margin = 0.2
 escape_center = 2
 escape_check_dt = 12.
 escape_start_time = 30.
 escape_stop_time = 100.
 open(newunit=iu,file='escape-options.in',status='replace')
 call write_options_escape(iu)
 close(iu)
 call set_defaults_escape()
 call open_db_from_file(db,'escape-options.in',23,ierr)
 nerr = 0
 call read_options_escape(db,nerr)
 call close_db(db)
 if (nerr /= 0 .or. .not.escape_enabled) error stop 'FAIL: reading escape options'
 if (escape_rmin /= 12345. .or. escape_center /= 2) error stop 'FAIL: reading escape radius/centre'
 if (abs(escape_h_over_r_min-0.3) > 1.e-6) error stop 'FAIL: reading escape h/r'
 if (escape_check_dt /= 12. .or. escape_stop_time /= 100.) error stop 'FAIL: reading escape times'
 call set_defaults_escape()

 ! EOS defaults, sparse existing .in files and explicit overrides.
 if (do_radiation) then
    ieos = 20
    call set_defaults_radiation()
    open(newunit=iu,file='eos20-defaults.in',status='replace')
    call write_options_radiation(iu)
    close(iu)
    if (cv_type /= 20 .or. .not.implicit_radiation .or. iopacity_type /= 1) error stop 'FAIL: EOS 20 defaults'
    if (.not.exchange_radiation_energy .or. .not.limit_radiation_flux) error stop 'FAIL: EOS 20 exchange and FLD'
    open(newunit=iu,file='override.in',status='replace')
    write(iu,'(a)') 'implicit_radiation=T','cv_type=0','gas-rad_exchange=F','flux_limiter=F','iopacity_type=0'
    close(iu)
    call open_db_from_file(db,'override.in',23,ierr)
    nerr = 0
    call read_options_radiation(db,nerr)
    call close_db(db)
    if (nerr /= 0 .or. cv_type /= 0 .or. exchange_radiation_energy .or. limit_radiation_flux) &
       error stop 'FAIL: explicit radiation overrides'
    open(newunit=iu,file='override-written.in',status='replace')
    call write_options_radiation(iu)
    close(iu)
    if (cv_type /= 0 .or. exchange_radiation_energy) error stop 'FAIL: writer replaced explicit overrides'
    open(newunit=iu,file='sparse.in',status='replace')
    write(iu,'(a)') 'ieos=20'
    close(iu)
    call set_defaults_radiation()
    call open_db_from_file(db,'sparse.in',23,ierr)
    nerr = 0
    call read_options_radiation(db,nerr)
    call close_db(db)
    if (nerr /= 0 .or. cv_type /= 20 .or. .not.implicit_radiation) error stop 'FAIL: sparse EOS 20 file'
 endif
 ieos = 2
 gamma = 5./3.
 polyk = 0.
 npart = 3
 npartoftype = 0
 npartoftype(igas) = npart
 massoftype(igas) = 0.1
 nptmass = 2
 xyzmh_ptmass = 0.
 vxyz_ptmass = 0.
 xyzmh_ptmass(4,1:2) = [1.,2.]
 xyzmh_ptmass(1,1:2) = [-1.,1.]
 xyzh = 1.
 vxyzu = 2.
 rho = 0.1
 eos_vars = 3.
 eos_vars(iX,:) = 0.7
 eos_vars(iZ,:) = 0.02
 eos_vars(itemp,:) = 10000.
 alphaind = 0.
 divcurlv = 4.
 if (gravity) poten = -0.2_4
 if (do_radiation) then
    rad = 5.
    radprop = 6.
 endif
 iorig(1:3) = [1_8,2_8,3_8]
 norig = 3
 call write_fulldump(0.,'legacy_00000')
 do i=1,2
    iorig(1) = 100+i
    call capture_escape_particle(1,real(i),40000.,1.,-0.01,-0.02,0.,1.,[0.,0.,0.],20,0)
 enddo
 iorig(1) = 1
 escape_last_check = 7.25
 allocate(expected(n_escape_fields,n_escaped),ids(n_escaped))
 expected = escape_data(:,1:n_escaped)
 ids = escape_iorig(1:n_escaped)
 call get_escape_totals(mass,momentum,angular,energy)
 if (abs(mass-0.2) > epsilon(1.)) error stop 'FAIL: exported mass'
 if (abs(energy(1)-1.2) > 10*epsilon(1.)) error stop 'FAIL: exported kinetic energy'
 if (abs(energy(2)-0.4) > 10*epsilon(1.)) error stop 'FAIL: exported internal energy'
 if (do_radiation .and. abs(energy(3)-1.) > 10*epsilon(1.)) error stop 'FAIL: exported radiation energy'
 call write_fulldump(1.,'archive_00000')
 call write_smalldump(2.,'archive_00001')
 do pass=1,2
    call reset_escape_archive()
    if (pass==1) then
       call read_dump('archive_00000',tf,hf,idisk1,iprint,id,nprocs,ierr)
    else
       call read_smalldump('archive_00001',tf,hf,idisk1,iprint,id,nprocs,ierr)
    endif
    if (ierr /= 0 .or. n_escaped /= 2) error stop 'FAIL: archive round trip count'
    if (any(escape_data(:,1:n_escaped) /= expected)) error stop 'FAIL: archive round trip fields'
    if (any(escape_iorig(1:n_escaped) /= ids)) error stop 'FAIL: archive round trip IDs'
    if (escape_last_check /= 7.25) error stop 'FAIL: restart cadence'
    if (norig < 102) error stop 'FAIL: archived particle IDs could be reused'
 enddo
 call read_dump('legacy_00000',tf,hf,idisk1,iprint,id,nprocs,ierr)
 if (ierr /= 0 .or. n_escaped /= 0) error stop 'FAIL: legacy dump must reset archive'
 print *, 'PASS: escape criteria, EOS defaults/overrides, full/small dump archive and legacy restarts'
 call finalise()
 call finalise_mpi()
end program test_particle_escape
