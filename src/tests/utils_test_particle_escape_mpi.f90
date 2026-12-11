!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module particle_escape_mpi_test_utils
!
! Distributed fixtures and independent conservation checks for gas retirement.
!
! :References: None
!
! :Owner:
!
! :Runtime parameters: None
!
! :Dependencies: energies, eos, escape_dynamics, io, kernel, mpiutils,
!   part, particle_escape, radiation_implicit, radiation_utils, units
!
 implicit none
 integer, parameter :: retained_count=64,fixture_count=66
 real, parameter :: particle_mass=0.01,boost(3)=[3.,-2.,1.]

contains

pure function fixture_position(number) result(pos)
 integer, intent(in) :: number
 real :: pos(3)
 integer :: j

 if (number<=retained_count) then
    j = number-1
    pos = 0.5*[real(mod(j,4)),real(mod(j/4,4)),real(j/16)]-0.75
 else
    pos = [merge(20.,-20.,number==65),0.,0.]
 endif
end function fixture_position

subroutine make_escape_fixture(empty_tasks)
 use io, only:id,nprocs
 use part, only:init_part,npart,npartoftype,massoftype,igas,iphase,isetphase,xyzh,vxyzu,rho,&
               eos_vars,iX,iZ,imu,ics,igasP,itemp,rad,radprop,iradxi,ikappa,ilambda,iedd,icv,itlastrad,&
               alphaind,divcurlv,poten,iorig,norig,nptmass,xyzmh_ptmass,vxyz_ptmass,ihsoft,hfact,gravity,do_radiation
 use eos, only:get_cv,gamma,gmw
 use radiation_utils, only:kappa_cgs
 use units, only:unit_opacity
 use escape_dynamics, only:target_softened_potential
 use kernel, only:kernel_softening
 logical, intent(in) :: empty_tasks
 integer :: number,owner,i,j
 real :: pos(3),vel(3),h,distance,phi,cv,self,force

 call init_part()
 massoftype(igas) = particle_mass
 nptmass = 2
 xyzmh_ptmass = 0.
 xyzmh_ptmass(1,1:2) = [-1.,1.]
 xyzmh_ptmass(4,1:2) = [1.,2.]
 xyzmh_ptmass(ihsoft,1:2) = 0.5
 vxyz_ptmass(:,1) = boost+[0.,0.05,0.]
 vxyz_ptmass(:,2) = boost+[0.,-0.025,0.]
 xyzh = 0.
 vxyzu = 0.
 eos_vars = 0.
 alphaind = 0.
 divcurlv = 0.
 if (do_radiation) then
    rad = 0.
    radprop = 0.
 endif
 cv = get_cv(0)
 do number=1,fixture_count
    owner = mod(number-1,nprocs)
    if (empty_tasks) then
       owner = 0
       if (number>retained_count .and. nprocs>1) owner = 1
    endif
    if (owner/=id) cycle
    npart = npart+1
    i = npart
    pos = fixture_position(number)
    h = 0.8
    vel = boost+[-0.01*pos(2),0.01*pos(1),0.]
    if (number>retained_count) then
       h = 8.
       vel = boost+merge(1.,-1.,number==65)*[2.,0.3,0.1]
    endif
    xyzh(1:3,i) = pos
    xyzh(4,i) = h
    vxyzu(1:3,i) = vel
    vxyzu(4,i) = 0.01
    rho(i) = particle_mass*(hfact/h)**3
    iphase(i) = isetphase(igas,iactive=.true.)
    iorig(i) = number
    eos_vars(iX,i) = 0.74
    eos_vars(iZ,i) = 0.02
    eos_vars(imu,i) = gmw
    eos_vars(itemp,i) = vxyzu(4,i)/cv
    eos_vars(igasP,i) = (gamma-1.)*rho(i)*vxyzu(4,i)
    eos_vars(ics,i) = sqrt(gamma*(gamma-1.)*vxyzu(4,i))
    if (gravity) then
       call kernel_softening(0.,0.,self,force)
       phi = 0.5*particle_mass**2*self/h
       do j=1,fixture_count
          if (j==number) cycle
          distance = norm2(pos-fixture_position(j))
          phi = phi+0.5*particle_mass**2*target_softened_potential(distance,h)
       enddo
       poten(i) = real(phi,kind=kind(poten))
    endif
    if (do_radiation) then
       rad(iradxi,i) = 0.001
       radprop(ikappa,i) = kappa_cgs/unit_opacity
       radprop(ilambda,i) = 1./3.
       radprop(iedd,i) = 1./3.
       radprop(icv,i) = cv
       radprop(itlastrad,i) = 0.
    endif
 enddo
 npartoftype = 0
 npartoftype(igas) = npart
 norig = fixture_count
end subroutine make_escape_fixture

! Native full dumps omit derived ideal-gas EOS fields. A normal restart
! obtains them in the first density/force call; our fixture needs them for
! its independent energy measurement before invoking the retirement rebuild.
subroutine update_fixture_eos()
 use part, only:npart,rho,xyzh,hfact,vxyzu,eos_vars,igasP,ics,itemp
 use eos, only:gamma,get_cv
 integer :: i
 real :: cv

 cv = get_cv(0)
 do i=1,npart
    rho(i) = particle_mass*(hfact/xyzh(4,i))**3
    eos_vars(igasP,i) = (gamma-1.)*rho(i)*vxyzu(4,i)
    eos_vars(ics,i) = sqrt(gamma*(gamma-1.)*vxyzu(4,i))
    eos_vars(itemp,i) = vxyzu(4,i)/cv
 enddo
end subroutine update_fixture_eos

subroutine check_frozen_fixture(number)
 use particle_escape
 integer, intent(in) :: number
 integer :: i,j
 real :: expected,distance,pos(3),com

 if (n_escaped/=number) error stop 'FAIL: global archive count'
 if (any(escape_iorig(1:2)/=[65_8,66_8])) error stop 'FAIL: archive IDs/order'
 if (number==3) then
    if (escape_iorig(3)/=64_8) error stop 'FAIL: incremental archive ID'
 endif
 com = 1./(3.+fixture_count*particle_mass)
 do i=1,2
    pos = fixture_position(64+i)
    if (maxval(abs(escape_data(ex_x:ex_x+2,i)-pos))>1.e-12) error stop 'FAIL: frozen position'
    if (maxval(abs(escape_data(ex_vref:ex_vref+2,i)-boost))>1.e-12) error stop 'FAIL: global COM velocity'
    if (abs(escape_data(ex_r,i)-abs(pos(1)-com))>1.e-12) error stop 'FAIL: global COM centre'
    if (abs(escape_data(ex_mass,i)-particle_mass)>1.e-14) error stop 'FAIL: frozen mass'
    ! Retained particles are outside their softened support from either
    ! escapee. The missing half must include retained gas on every rank.
    expected = escape_data(ex_poten,i)
    do j=1,retained_count
       distance = norm2(pos-fixture_position(j))
       expected = expected-0.5*particle_mass**2/distance
    enddo
    if (abs(escape_data(ex_egas,i)-expected)>1.e-12) error stop 'FAIL: remote retained gravity export'
 enddo
end subroutine check_frozen_fixture

subroutine check_live_gravity()
 use part, only:npart,iorig,xyzh,poten,gravity
 use escape_dynamics, only:target_softened_potential
 use kernel, only:kernel_softening
 integer :: i,j
 real :: expected,distance,self,force

 if (.not.gravity) return
 do i=1,npart
    if (iorig(i)>retained_count) error stop 'FAIL: retired particle still live'
    call kernel_softening(0.,0.,self,force)
    expected = 0.5*particle_mass**2*self/xyzh(4,i)
    do j=1,retained_count
       if (j==iorig(i)) cycle
       distance = norm2(xyzh(1:3,i)-fixture_position(j))
       expected = expected+0.5*particle_mass**2*target_softened_potential(distance,xyzh(4,i))
    enddo
    if (abs(real(poten(i))-expected)>20.*epsilon(0._4)*max(abs(expected),1.e-10)) &
       error stop 'FAIL: rebuilt gravity includes retired gas'
 enddo
end subroutine check_live_gravity

subroutine retire_and_check(number)
 use part, only:npart,xyzh,vxyzu,rad,radprop,drad,do_radiation
 use particle_escape
 use escape_dynamics, only:retire_escaping_particles
 use energies, only:compute_energies,etot_accounted,mtot_accounted,ltot_accounted,ptot_accounted
 use radiation_implicit, only:do_radiation_implicit
 use mpiutils, only:reduceall_mpi
 integer, intent(in) :: number
 integer :: nremoved,ierr
 real :: before(4),dt_limit,m,p(3),l(3),e(6),adjustment
 real, allocatable :: frozen(:,:)
 integer(kind=8), allocatable :: ids(:)

 escape_enabled = .true.
 escape_rmin = 6.
 escape_rho_max = 0.
 escape_h_over_r_min = 0.
 escape_center = 2
 escape_last_check = -1.
 call compute_energies(0.)
 before = [etot_accounted,mtot_accounted,ptot_accounted,ltot_accounted]
 call get_escape_totals(m,p,l,e)
 adjustment = e(6)
 call retire_escaping_particles(0.,dt_limit,nremoved)
 if (nremoved/=number) error stop 'FAIL: removal count differs across ranks'
 if (reduceall_mpi('+',npart)+n_escaped/=fixture_count) error stop 'FAIL: global particle accounting'
 call compute_energies(0.)
 call get_escape_totals(m,p,l,e)
 if (abs(etot_accounted-before(1)+(e(6)-adjustment))>1.e-10*max(1.,abs(before(1)))) &
    error stop 'FAIL: rebuild adjustment applied incorrectly'
 if (abs(mtot_accounted-before(2))>1.e-12) error stop 'FAIL: global mass exports counted more than once'
 if (abs(ptot_accounted-before(3))>1.e-12) error stop 'FAIL: global momentum exports'
 if (abs(ltot_accounted-before(4))>1.e-12) error stop 'FAIL: global angular momentum exports'
 if (n_escaped==2) call check_live_gravity()
 allocate(frozen(n_escape_fields,n_escaped),ids(n_escaped))
 frozen = escape_data(:,1:n_escaped)
 ids = escape_iorig(1:n_escaped)
 ! No second retirement within the check interval, on any task.
 escape_check_dt = 1.
 call retire_escaping_particles(0.5,dt_limit,nremoved)
 if (nremoved/=0) error stop 'FAIL: retirement cadence'
 if (do_radiation) then
    call do_radiation_implicit(1.e-5,1.e-5,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
    if (ierr/=0) error stop 'FAIL: radiation solve after MPI retirement'
 endif
 if (any(escape_data(:,1:n_escaped)/=frozen)) error stop 'FAIL: archive changed during live evolution'
 if (any(escape_iorig(1:n_escaped)/=ids)) error stop 'FAIL: archive IDs changed during live evolution'
end subroutine retire_and_check

subroutine write_archive_csv(filename)
 use io, only:id,master
 use particle_escape, only:n_escaped,n_escape_fields,escape_data,escape_labels,escape_iorig,escape_reason
 character(len=*), intent(in) :: filename
 integer :: iu,i,j

 if (id/=master) return
 open(newunit=iu,file=filename,status='replace')
 write(iu,'(a)',advance='no') 'iorig,escape_reason'
 do j=1,n_escape_fields
    write(iu,'(a)',advance='no') ','//trim(escape_labels(j))
 enddo
 write(iu,*)
 do i=1,n_escaped
    write(iu,'(i0,a,i0,*(a,es26.17e3))') escape_iorig(i),',',escape_reason(i),( ',',escape_data(j,i),j=1,n_escape_fields)
 enddo
 close(iu)
end subroutine write_archive_csv

end module particle_escape_mpi_test_utils
