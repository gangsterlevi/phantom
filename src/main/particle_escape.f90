!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module particle_escape
!
! Frozen records of escaped gas, runtime selection and restart-safe export
! accounting. These records never participate in the live particle arrays.
!
! :References: Lau et al. (2025), A&A 699, A274
!
! :Owner: Levi van den Berg
!
! :Runtime parameters:
!   - escape_center    : *centre (0=origin,1=sink COM,2=live system COM)*
!   - escape_outward   : *require outward velocity relative to escape centre*
!   - escape_particles : *archive escaped gas particles*
!   - escape_unbound   : *require positive kinetic+potential energy*
!
! :Dependencies: dim, dump_utils, infile_utils, io, mpiutils, part,
!   physcon, sortutils, units
!
 use part, only:maxeosvars,maxirad,maxradprop,iradwork,ndivcurlv,eos_vars_label,rad_label,radprop_label,divcurlv_label
 implicit none
 private
 public :: escape_enabled,escape_center,escape_check_dt,escape_start_time,escape_stop_time
 public :: escape_rmin,escape_rho_max,escape_h_over_r_min,escape_require_unbound,escape_require_outward
 public :: escape_unbound_margin,escape_last_check,n_escaped,escape_data,escape_iorig,escape_reason
 public :: reset_escape_archive,reserve_escape_archive,escape_selected,escape_geometric_selected,get_escape_totals
 public :: write_options_escape,read_options_escape,set_defaults_escape
 public :: write_escape_header,read_escape_header,write_escape_arrays,read_escape_array,validate_escape_archive
 public :: capture_escape_particle,n_escape_fields,escape_labels
 public :: sync_escape_archive,check_escape_block
 public :: ex_x,ex_h,ex_v,ex_u,ex_rho,ex_mass,ex_time,ex_poten,ex_ekin,ex_eint,ex_erad,ex_egas,ex_esink,ex_eround
 public :: ex_phi,ex_r,ex_vrad,ex_hr,ex_eos,ex_rad,ex_radprop,ex_divv,ex_mech,ex_vref,ex_ieos,ex_irecomb

 integer, parameter :: ex_x=1,ex_h=4,ex_v=5,ex_u=8,ex_rho=9,ex_mass=10,ex_time=11,ex_alpha=12,&
                       ex_poten=13,ex_phi=14,ex_ekin=15,ex_eint=16,ex_erad=17,ex_egas=18,&
                       ex_esink=19,ex_eround=20,ex_r=21,ex_vrad=22,ex_hr=23,ex_mech=24,ex_vref=25,&
                       ex_ieos=28,ex_irecomb=29,ex_eos=31,&
                       ex_rad=ex_eos+maxeosvars,ex_radprop=ex_rad+maxirad,&
                       ex_divv=ex_radprop+maxradprop,n_escape_fields=ex_divv+size(divcurlv_label)-1
 character(len=16), parameter :: escape_labels(n_escape_fields) = &
    [character(len=16) :: 'x','y','z','h','vx','vy','vz','u','rho','mass','escape_time','alpha',&
     'poten','phi_sinks','e_esc_kin','e_esc_int','e_esc_rad','e_esc_gasgrav','e_esc_sinkgrav','e_esc_adjust',&
     'escape_radius','escape_vrad','escape_h_on_r','escape_e_mech','escape_vrefx','escape_vrefy',&
     'escape_vrefz','escape_ieos','escape_irecomb','escape_radmode',eos_vars_label,rad_label,radprop_label,divcurlv_label]
 logical :: escape_enabled=.false.,escape_require_unbound=.true.,escape_require_outward=.true.
 real :: escape_rmin=30000.,escape_rho_max=1.e-15,escape_h_over_r_min=0.45
 real :: escape_unbound_margin=0.05,escape_check_dt=0.,escape_start_time=0.,escape_stop_time=-1.
 real :: escape_last_check=-1.
 integer :: escape_center=1 ! 0=origin, 1=sink COM, 2=live system COM
 integer :: n_escaped=0
 real, allocatable :: escape_data(:,:)
 integer(kind=8), allocatable :: escape_iorig(:),escape_reason(:)
 logical, allocatable :: got_escape_fields(:)
 logical :: got_escape_ids=.false.,got_escape_reason=.false.

contains

subroutine set_defaults_escape()
 escape_enabled = .false.
 escape_rmin = 30000.
 escape_rho_max = 1.e-15
 escape_h_over_r_min = 0.45
 escape_require_unbound = .true.
 escape_unbound_margin = 0.05
 escape_require_outward = .true.
 escape_center = 1
 escape_check_dt = 0.
 escape_start_time = 0.
 escape_stop_time = -1.
end subroutine set_defaults_escape

subroutine reset_escape_archive()
 if (allocated(escape_data)) deallocate(escape_data,escape_iorig,escape_reason)
 if (allocated(got_escape_fields)) deallocate(got_escape_fields)
 n_escaped = 0
 escape_last_check = -1.
 got_escape_ids = .false.
 got_escape_reason = .false.
end subroutine reset_escape_archive

subroutine reserve_escape_archive(required)
 integer, intent(in) :: required
 integer :: capacity,old
 real, allocatable :: tmp(:,:)
 integer(kind=8), allocatable :: ids(:),reason(:)

 old = 0
 if (allocated(escape_data)) old = size(escape_data,2)
 if (required <= old) return
 capacity = max(required,max(16,2*old))
 allocate(tmp(n_escape_fields,capacity),ids(capacity),reason(capacity))
 tmp = 0.
 ids = 0
 reason = 0
 if (n_escaped > 0) then
    tmp(:,1:n_escaped) = escape_data(:,1:n_escaped)
    ids(1:n_escaped) = escape_iorig(1:n_escaped)
    reason(1:n_escaped) = escape_reason(1:n_escaped)
 endif
 call move_alloc(tmp,escape_data)
 call move_alloc(ids,escape_iorig)
 call move_alloc(reason,escape_reason)
end subroutine reserve_escape_archive

pure logical function escape_geometric_selected(radius,rhoi,hi) result(selected)
 use units,   only:udist,unit_density
 use physcon, only:solarr
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 real, intent(in) :: radius,rhoi,hi

 selected = .false.
 if (.not.all(ieee_is_finite([radius,rhoi,hi]))) return
 if (hi <= 0. .or. radius <= 0. .or. rhoi <= 0.) return
 if (escape_rmin > 0. .and. radius*udist < escape_rmin*solarr) return
 if (escape_rho_max > 0. .and. rhoi*unit_density > escape_rho_max) return
 if (escape_h_over_r_min > 0. .and. hi/radius < escape_h_over_r_min) return
 selected = .true.
end function escape_geometric_selected

pure logical function escape_selected(radius,rhoi,hi,ekin,phi,vrad) result(selected)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 real, intent(in) :: radius,rhoi,hi,ekin,phi,vrad

 selected = .false.
 if (.not.all(ieee_is_finite([ekin,phi,vrad]))) return
 if (.not.escape_geometric_selected(radius,rhoi,hi)) return
 if (escape_require_outward .and. vrad <= 0.) return
 if (escape_require_unbound .and. ekin+phi <= escape_unbound_margin*abs(phi)) return
 selected = .true.
end function escape_selected

subroutine capture_escape_particle(i,time,radius,vrad,phi_sink,egas,eround,emech,vref,ieos,irecomb)
 use part, only:xyzh,vxyzu,rho,eos_vars,rad,radprop,alphaind,divcurlv,poten,iorig,massoftype,igas,&
               maxvxyzu,maxalpha,maxp,do_radiation,gravity
 integer, intent(in) :: i,ieos,irecomb
 real, intent(in) :: time,radius,vrad,phi_sink,egas,eround,emech,vref(3)
 integer :: j
 real :: pmass

 call reserve_escape_archive(n_escaped+1)
 n_escaped = n_escaped+1
 j = n_escaped
 pmass = massoftype(igas)
 escape_iorig(j) = iorig(i)
 ! The record is escaped gas; bits indicate enabled selection requirements.
 escape_reason(j) = 0
 if (escape_rmin > 0.) escape_reason(j) = ibset(escape_reason(j),0)
 if (escape_rho_max > 0.) escape_reason(j) = ibset(escape_reason(j),1)
 if (escape_h_over_r_min > 0.) escape_reason(j) = ibset(escape_reason(j),2)
 if (escape_require_unbound) escape_reason(j) = ibset(escape_reason(j),3)
 if (escape_require_outward) escape_reason(j) = ibset(escape_reason(j),4)
 escape_data(:,j) = 0.
 escape_data(ex_x:ex_h,j) = xyzh(:,i)
 escape_data(ex_v:ex_v+2,j) = vxyzu(1:3,i)
 if (maxvxyzu >= 4) escape_data(ex_u,j) = vxyzu(4,i)
 escape_data(ex_rho,j) = rho(i)
 escape_data(ex_mass,j) = pmass
 escape_data(ex_time,j) = time
 if (maxalpha==maxp) escape_data(ex_alpha,j) = real(alphaind(1,i))
 if (gravity) escape_data(ex_poten,j) = real(poten(i))
 escape_data(ex_phi,j) = phi_sink
 escape_data(ex_ekin,j) = 0.5*pmass*dot_product(vxyzu(1:3,i),vxyzu(1:3,i))
 escape_data(ex_eint,j) = pmass*escape_data(ex_u,j)
 escape_data(ex_egas,j) = egas
 escape_data(ex_esink,j) = pmass*phi_sink
 escape_data(ex_eround,j) = eround
 escape_data(ex_r,j) = radius
 escape_data(ex_vrad,j) = vrad
 escape_data(ex_hr,j) = xyzh(4,i)/radius
 escape_data(ex_mech,j) = emech
 escape_data(ex_vref:ex_vref+2,j) = vref
 escape_data(ex_ieos,j) = real(ieos)
 escape_data(ex_irecomb,j) = real(irecomb)
 escape_data(30,j) = merge(1.,0.,do_radiation)
 escape_data(ex_eos:ex_eos+maxeosvars-1,j) = eos_vars(:,i)
 if (do_radiation) then
    escape_data(ex_rad:ex_rad+maxirad-1,j) = rad(:,i)
    escape_data(ex_radprop:ex_radprop+maxradprop-1,j) = radprop(:,i)
    escape_data(ex_erad,j) = pmass*rad(1,i)
 endif
 escape_data(ex_divv:ex_divv+ndivcurlv-1,j) = real(divcurlv(:,i))
end subroutine capture_escape_particle

! Keep one identical catalogue on every task. Only newly retired records
! are exchanged; integer IDs and reason bits never pass through real values.
subroutine sync_escape_archive(previous)
 use io,       only:nprocs
 use mpiutils, only:allgather_mpi,allgatherv_mpi,get_displs_mpi
 use sortutils,only:indexx
 integer, intent(in) :: previous
 integer, parameter :: idwords = storage_size(0_8)/storage_size(0)
 integer :: counts(nprocs),displs(nprocs),local,new,i,j,offset
 integer, allocatable :: send_ids(:),recv_ids(:),order(:)
 real, allocatable :: send_data(:),recv_data(:)

 local = n_escaped-previous
 call allgather_mpi(local,counts)
 new = sum(counts)
 if (new==0) return
 if (nprocs>1) then
    displs = get_displs_mpi(counts)
    allocate(send_data(n_escape_fields*local),recv_data(n_escape_fields*new))
    if (local>0) send_data = reshape(escape_data(:,previous+1:n_escaped),[n_escape_fields*local])
    call allgatherv_mpi(send_data,recv_data,counts*n_escape_fields,displs*n_escape_fields)
    allocate(send_ids(2*idwords*local),recv_ids(2*idwords*new))
    do i=1,local
       j = previous+i
       offset = 2*idwords*(i-1)
       send_ids(offset+1:offset+idwords) = transfer(escape_iorig(j),[0],idwords)
       send_ids(offset+idwords+1:offset+2*idwords) = transfer(escape_reason(j),[0],idwords)
    enddo
    call allgatherv_mpi(send_ids,recv_ids,counts*2*idwords,displs*2*idwords)
    call reserve_escape_archive(previous+new)
    n_escaped = previous+new
    escape_data(:,previous+1:n_escaped) = reshape(recv_data,[n_escape_fields,new])
    do i=1,new
       j = previous+i
       offset = 2*idwords*(i-1)
       escape_iorig(j) = transfer(recv_ids(offset+1:offset+idwords),0_8)
       escape_reason(j) = transfer(recv_ids(offset+idwords+1:offset+2*idwords),0_8)
    enddo
 endif
 ! A retirement batch has the same order independently of domain ownership.
 if (new>1) then
    allocate(order(new))
    call indexx(new,escape_iorig(previous+1:n_escaped),order)
    escape_data(:,previous+1:n_escaped) = escape_data(:,previous+order)
    escape_iorig(previous+1:n_escaped) = escape_iorig(previous+order)
    escape_reason(previous+1:n_escaped) = escape_reason(previous+order)
 endif
end subroutine sync_escape_archive

! The catalogue is replicated under MPI: these are already global exports.
subroutine get_escape_totals(mass,momentum,angular,energy)
 real, intent(out) :: mass,momentum(3),angular(3),energy(6)
 integer :: i
 real :: pos(3),vel(3),pmass

 mass = 0.
 momentum = 0.
 angular = 0.
 energy = 0.
 do i=1,n_escaped
    pmass = escape_data(ex_mass,i)
    pos = escape_data(ex_x:ex_x+2,i)
    vel = escape_data(ex_v:ex_v+2,i)
    mass = mass+pmass
    momentum = momentum+pmass*vel
    angular(1) = angular(1)+pmass*(pos(2)*vel(3)-pos(3)*vel(2))
    angular(2) = angular(2)+pmass*(pos(3)*vel(1)-pos(1)*vel(3))
    angular(3) = angular(3)+pmass*(pos(1)*vel(2)-pos(2)*vel(1))
    energy = energy+escape_data(ex_ekin:ex_eround,i)
 enddo
end subroutine get_escape_totals

subroutine write_options_escape(iunit)
 use infile_utils, only:write_inopt
 integer, intent(in) :: iunit

 write(iunit,"(/,a)") '# escaped gas archive (frozen state; excluded from SPH, radiation and gravity)'
 call write_inopt(escape_enabled,'escape_particles','archive escaped gas particles',iunit)
 call write_escape_real(escape_rmin,'escape_rmin','minimum distance [Rsun] (0=disable distance cut)',iunit)
 call write_escape_real(escape_rho_max,'escape_rho_max','maximum density [g/cm^3] (0=disable density cut)',iunit)
 call write_escape_real(escape_h_over_r_min,'escape_h_over_r','minimum h/r (0=disable kernel-size cut)',iunit)
 call write_inopt(escape_require_unbound,'escape_unbound','require positive kinetic+potential energy',iunit)
 call write_escape_real(escape_unbound_margin,'escape_e_margin',&
                        'require e_kin+phi > margin*abs(phi) in live system COM frame',iunit)
 call write_inopt(escape_require_outward,'escape_outward','require outward velocity relative to escape centre',iunit)
 call write_inopt(escape_center,'escape_center','centre (0=origin,1=sink COM,2=live system COM)',iunit)
 call write_escape_real(escape_check_dt,'escape_check_dt','time between checks [code units] (0=every full step)',iunit)
 call write_escape_real(escape_start_time,'escape_tstart','start checking at this time [code units]',iunit)
 call write_escape_real(escape_stop_time,'escape_tstop','stop checking at this time [code units] (<0=no limit)',iunit)
end subroutine write_options_escape

! Preserve the chosen thresholds when the runtime file is rewritten. The
! generic real formatter rounds large radii and small densities to four digits.
subroutine write_escape_real(value,name,description,iunit)
 use infile_utils, only:write_inopt
 real, intent(in) :: value
 character(len=*), intent(in) :: name,description
 integer, intent(in) :: iunit
 character(len=32) :: string

 write(string,'(es24.16e3)') value
 call write_inopt(trim(adjustl(string)),name,description,iunit)
end subroutine write_escape_real

subroutine read_options_escape(db,nerr)
 use infile_utils, only:inopts,read_inopt
 use dim,          only:gr,mhd,use_apr,use_dust,ind_timesteps,isothermal,use_sinktree,periodic
 use io,           only:error
 type(inopts), intent(inout) :: db(:)
 integer, intent(inout) :: nerr

 call read_inopt(escape_enabled,'escape_particles',db,errcount=nerr,default=escape_enabled)
 call read_inopt(escape_rmin,'escape_rmin',db,errcount=nerr,min=0.,default=escape_rmin)
 call read_inopt(escape_rho_max,'escape_rho_max',db,errcount=nerr,min=0.,default=escape_rho_max)
 call read_inopt(escape_h_over_r_min,'escape_h_over_r',db,errcount=nerr,min=0.,default=escape_h_over_r_min)
 call read_inopt(escape_require_unbound,'escape_unbound',db,errcount=nerr,default=escape_require_unbound)
 call read_inopt(escape_unbound_margin,'escape_e_margin',db,errcount=nerr,min=0.,default=escape_unbound_margin)
 call read_inopt(escape_require_outward,'escape_outward',db,errcount=nerr,default=escape_require_outward)
 call read_inopt(escape_center,'escape_center',db,errcount=nerr,min=0,max=2,default=escape_center)
 call read_inopt(escape_check_dt,'escape_check_dt',db,errcount=nerr,min=0.,default=escape_check_dt)
 call read_inopt(escape_start_time,'escape_tstart',db,errcount=nerr,min=0.,default=escape_start_time)
 call read_inopt(escape_stop_time,'escape_tstop',db,errcount=nerr,default=escape_stop_time)
 if (escape_enabled .and. (gr .or. mhd .or. use_apr .or. use_dust .or. ind_timesteps .or. isothermal &
                          .or. use_sinktree .or. periodic)) then
    call error('escape','escape archive requires nonperiodic, Newtonian, global-step gas without APR/MHD/dust')
    nerr = nerr+1
 endif
 if (escape_stop_time >= 0. .and. escape_stop_time < escape_start_time) then
    call error('escape','escape_tstop must be >= escape_tstart or negative')
    nerr = nerr+1
 endif
end subroutine read_options_escape

subroutine write_escape_header(hdr,ierr)
 use dump_utils, only:dump_h,add_to_rheader,add_to_iheader
 type(dump_h), intent(inout) :: hdr
 integer, intent(out) :: ierr
 integer :: ierr1

 ierr = 0
 ierr1 = 0
 call add_to_iheader(n_escaped,'nescaped',hdr,ierr)
 call add_to_iheader(1,'escape_version',hdr,ierr1)
 ierr = max(ierr,ierr1)
 call add_to_rheader(escape_last_check,'escape_lastcheck',hdr,ierr1)
 ierr = max(ierr,ierr1)
end subroutine write_escape_header

subroutine read_escape_header(hdr,ierr)
 use dump_utils, only:dump_h,extract
 use io,         only:error
 type(dump_h), intent(in) :: hdr
 integer, intent(out) :: ierr
 integer :: number,version,ierr1
 real :: last

 call extract('nescaped',number,hdr,ierr1,default=0)
 call extract('escape_version',version,hdr,ierr1,default=1)
 call extract('escape_lastcheck',last,hdr,ierr1,default=-1.)
 call reset_escape_archive()
 ierr = 0
 if (number < 0 .or. version /= 1) then
    call error('escape','unsupported or invalid escaped-particle archive in dump')
    ierr = 1
    return
 endif
 call reserve_escape_archive(number)
 n_escaped = number
 escape_last_check = last
 if (number > 0) then
    allocate(got_escape_fields(n_escape_fields))
    got_escape_fields = .false.
 endif
end subroutine read_escape_header

! MPI dumps have a hydro block per writer, but exactly one global archive.
subroutine check_escape_block(number,blocks_seen,ierr)
 use io, only:error
 integer(kind=8), intent(in) :: number
 integer, intent(inout) :: blocks_seen
 integer, intent(out) :: ierr

 ierr = 0
 if (n_escaped<=0 .or. number==0) return
 blocks_seen = blocks_seen+1
 if (number/=int(n_escaped,kind=8) .or. blocks_seen>1) then
    call error('escape','escaped archive count differs from header or is repeated')
    ierr = 1
 endif
end subroutine check_escape_block

subroutine write_escape_arrays(k,ipass,iunit,nums,ierr)
 use dump_utils, only:write_array
 integer, intent(in) :: k,ipass,iunit
 integer, intent(inout) :: nums(:,:)
 integer, intent(out) :: ierr
 integer :: ierr1

 ierr = 0
 ierr1 = 0
 if (n_escaped <= 0) return
 call write_array(3,escape_iorig,'iorig',n_escaped,k,ipass,iunit,nums,ierr)
 call write_array(3,escape_reason,'escape_reason',n_escaped,k,ipass,iunit,nums,ierr1)
 ierr = max(ierr,ierr1)
 call write_array(3,escape_data,escape_labels,n_escape_fields,n_escaped,k,ipass,iunit,nums,ierr1,use_kind=8)
 ierr = max(ierr,ierr1)
end subroutine write_escape_arrays

subroutine read_escape_array(k,iunit,tag,match,ierr)
 use dump_utils, only:read_array,lentag
 integer, intent(in) :: k,iunit
 character(len=lentag), intent(in) :: tag
 logical, intent(inout) :: match
 integer, intent(out) :: ierr

 ierr = 0
 if (n_escaped <= 0) return
 call read_array(escape_iorig,'iorig',got_escape_ids,k,1,n_escaped,0,iunit,tag,match,ierr)
 call read_array(escape_reason,'escape_reason',got_escape_reason,k,1,n_escaped,0,iunit,tag,match,ierr)
 call read_array(escape_data,escape_labels,got_escape_fields,k,1,n_escaped,0,iunit,tag,match,ierr)
end subroutine read_escape_array

subroutine validate_escape_archive(ierr,check_live)
 use mpiutils, only:reduceall_mpi
 integer, intent(out) :: ierr
 logical, intent(in), optional :: check_live

 call validate_escape_archive_local(ierr,check_live)
 ! A duplicate live ID may occur on only one task. Every reader must reject
 ! the restart before any task proceeds to later MPI collectives.
 ierr = int(reduceall_mpi('max',ierr))
end subroutine validate_escape_archive

subroutine validate_escape_archive_local(ierr,check_live)
 use part, only:norig,iorig,npart
 use io,   only:error
 use sortutils, only:indexx
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 integer, intent(out) :: ierr
 logical, intent(in), optional :: check_live
 integer :: i,number
 integer, allocatable :: order(:)
 integer(kind=8), allocatable :: ids(:)
 logical :: live

 live = .true.
 if (present(check_live)) live = check_live
 ierr = 0
 if (n_escaped <= 0) return
 ! The force-derived work rate is a disposable derivative, absent from older
 ! archives. It carries no frozen energy and is never evolved after escape.
 if (.not.got_escape_fields(ex_radprop+iradwork-1)) then
    escape_data(ex_radprop+iradwork-1,1:n_escaped) = 0.
    got_escape_fields(ex_radprop+iradwork-1) = .true.
 endif
 if (.not.got_escape_ids .or. .not.got_escape_reason .or. .not.all(got_escape_fields)) then
    call error('escape','incomplete escaped-particle archive; refusing to lose restart data')
    ierr = 1
    return
 endif
 if (.not.all(ieee_is_finite(escape_data(:,1:n_escaped))) .or. &
     any(escape_data(ex_mass,1:n_escaped) <= 0.) .or. any(escape_data(ex_rho,1:n_escaped) <= 0.) .or. &
     any(escape_data(ex_h,1:n_escaped) <= 0.) .or. any(escape_iorig(1:n_escaped) <= 0)) then
    call error('escape','invalid frozen particle state in archive')
    ierr = 1
    return
 endif
 number = n_escaped
 if (live) number = number+npart
 allocate(ids(number),order(number))
 ids(1:n_escaped) = escape_iorig(1:n_escaped)
 if (live) ids(n_escaped+1:number) = iorig(1:npart)
 call indexx(number,ids,order)
 do i=2,number
    if (ids(order(i))==ids(order(i-1))) then
       call error('escape','duplicate particle ID in escaped archive or live gas')
       ierr = 1
       return
    endif
 enddo
 norig = max(norig,maxval(escape_iorig(1:n_escaped)))
end subroutine validate_escape_archive_local

end module particle_escape
