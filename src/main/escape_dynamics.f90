!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module escape_dynamics
!
! Retire selected gas after a full step, preserving its state and the signed
! energy carried out of the live calculation. Rebuild changes are recorded
! separately, never added silently to the physical conservation budget.
!
! :References: Lau et al. (2025), A&A 699, A274; Price & Monaghan (2007)
!
! :Owner: Levi van den Berg
!
! :Runtime parameters: None
!
! :Dependencies: deriv, energies, eos, eos_gasradrec, injection, io,
!   kernel, mpiutils, options, part, particle_escape, ptmass, substepping,
!   timestep, units
!
 implicit none
 private
 public :: retire_escaping_particles,target_softened_potential

contains

real function target_softened_potential(distance,hi) result(phi)
 use kernel, only:kernel_softening,radkern
 real, intent(in) :: distance,hi
 real :: q,force

 if (hi > 0. .and. distance < radkern*hi) then
    q = distance/hi
    call kernel_softening(q*q,q,phi,force)
    phi = phi/hi
 else
    phi = -1./distance
 endif
end function target_softened_potential

subroutine retire_escaping_particles(time,dt_limit,nremoved)
 use particle_escape
 use part,     only:npart,npartoftype,xyzh,vxyzu,rho,poten,massoftype,igas,nptmass,&
                    xyzmh_ptmass,vxyz_ptmass,isdead_or_accreted,kill_particle,shuffle_part,gravity,&
                    fext,fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,bin_info,group_info,nmatrix
 use ptmass,   only:get_accel_sink_gas
 use options,  only:iexternalforce
 use injection,only:rkill
 use energies, only:compute_energies,etot
 use eos,      only:ieos
 use eos_gasradrec,only:irecomb
 use deriv,    only:get_derivs_global
 use substepping,only:get_force
 use timestep,only:dtextforce
 use io,       only:fatal,iprint,id,master
 use mpiutils, only:reduceall_mpi
 use units,    only:unit_energ
 real, intent(in) :: time
 real, intent(out) :: dt_limit
 integer, intent(out) :: nremoved
 integer :: i,j,s,first,old_count,force_count,nselected
 real :: center(3),vcenter(3),xcom(3),vcom(3),smass,gmass,mtotal,pmass,rvec(3),r,vrad,ekin,phi,psink
 real :: fx,fy,fz,egas,dx(3),distance,before,after,exports,oldexports,momentum(3),angular(3),e(6),mass
 real :: gas_com(7)
 real, allocatable :: radii(:),vrads(:),phis(:),mechanical(:),retained_gravity(:)
 integer, allocatable :: selected_ids(:)
 logical, allocatable :: selected(:)

 nremoved = 0
 dt_limit = huge(dt_limit)
 if (.not.escape_enabled) return
 if (time < escape_start_time) return
 if (escape_stop_time >= 0. .and. time > escape_stop_time) return
 if (escape_last_check >= 0. .and. escape_check_dt > 0. &
     .and. time-escape_last_check < escape_check_dt*(1.-10*epsilon(time))) return
 escape_last_check = time
 if (iexternalforce /= 0 .or. rkill > 0.) &
    call fatal('escape','escape archive requires iexternalforce=0 and rkill<=0; radius deletion bypasses the archive')
 if (reduceall_mpi('max',merge(1,0,any(npartoftype(2:)>0)))>0) &
    call fatal('escape','escape archive currently supports a single gas type')

 pmass = massoftype(igas)
 center = 0.
 vcenter = 0.
 smass = 0.
 xcom = 0.
 vcom = 0.
 gmass = 0.
 do j=1,nptmass
    if (xyzmh_ptmass(4,j) <= 0.) cycle
    smass = smass+xyzmh_ptmass(4,j)
    center = center+xyzmh_ptmass(4,j)*xyzmh_ptmass(1:3,j)
    vcenter = vcenter+xyzmh_ptmass(4,j)*vxyz_ptmass(1:3,j)
 enddo
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    gmass = gmass+pmass
    xcom = xcom+pmass*xyzh(1:3,i)
    vcom = vcom+pmass*vxyzu(1:3,i)
 enddo
 ! Sink state is replicated; reduce only the gas contributions.
 gas_com = reduceall_mpi('+',[gmass,xcom,vcom])
 gmass = gas_com(1)
 xcom = gas_com(2:4)
 vcom = gas_com(5:7)
 mtotal = smass+gmass
 if (mtotal <= 0.) return
 xcom = (xcom+center)/mtotal
 vcom = (vcom+vcenter)/mtotal
 select case(escape_center)
 case(0)
    center = 0.
    vcenter = 0.
 case(1)
    if (smass <= 0.) call fatal('escape','escape_center=1 requires a live sink; choose 0 or 2')
    center = center/smass
    vcenter = vcenter/smass
 case(2)
    center = xcom
    vcenter = vcom
 end select

 allocate(selected(npart),selected_ids(npart),radii(npart),vrads(npart),phis(npart),mechanical(npart))
 selected = .false.
 nselected = 0
 do i=1,npart
    if (isdead_or_accreted(xyzh(4,i))) cycle
    rvec = xyzh(1:3,i)-center
    r = sqrt(dot_product(rvec,rvec))
    if (.not.escape_geometric_selected(r,rho(i),xyzh(4,i))) cycle
    vrad = dot_product(vxyzu(1:3,i)-vcenter,rvec)/r
    ekin = 0.5*dot_product(vxyzu(1:3,i)-vcom,vxyzu(1:3,i)-vcom)
    psink = 0.
    fx = 0.; fy = 0.; fz = 0.
    if (nptmass > 0) call get_accel_sink_gas(nptmass,xyzh(1,i),xyzh(2,i),xyzh(3,i),xyzh(4,i),&
                                           xyzmh_ptmass,fx,fy,fz,psink)
    phi = psink
    if (gravity) phi = phi+2*real(poten(i))/pmass
    if (.not.escape_selected(r,rho(i),xyzh(4,i),ekin,phi,vrad)) cycle
    nselected = nselected+1
    selected_ids(nselected) = i
    selected(i) = .true.
    radii(nselected) = r
    vrads(nselected) = vrad
    phis(nselected) = psink
    mechanical(nselected) = ekin+phi
 enddo
 nremoved = int(reduceall_mpi('+',nselected))
 if (nremoved == 0) return
 if (nremoved >= reduceall_mpi('+',count(xyzh(4,1:npart)>0.))) &
    call fatal('escape','criteria select every live gas particle; tighten the escape cuts')

 call compute_energies(time)
 before = etot
 call get_escape_totals(mass,momentum,angular,e)
 oldexports = sum(e(1:5))
 old_count = n_escaped
 call reserve_escape_archive(n_escaped+nselected)
 do s=1,nselected
    i = selected_ids(s)
    egas = 0.
    if (gravity) egas = real(poten(i))
    call capture_escape_particle(i,time,radii(s),vrads(s),phis(s),egas,0.,mechanical(s),vcom,ieos,irecomb)
 enddo
 call sync_escape_archive(old_count)
 if (gravity) then
    ! poten(i) contains half the potential softened with h_i (PM07).
    ! Complete the retained half using every task's retained gas. The new
    ! catalogue provides the removed positions without gathering live gas.
    ! Removed-removed interactions are already counted once by stored poten.
    allocate(retained_gravity(nremoved))
    retained_gravity = 0.
    do s=1,nremoved
       do j=1,npart
          if (selected(j) .or. isdead_or_accreted(xyzh(4,j))) cycle
          dx = escape_data(ex_x:ex_x+2,old_count+s)-xyzh(1:3,j)
          distance = sqrt(dot_product(dx,dx))
          retained_gravity(s) = retained_gravity(s) &
                              +0.5*pmass*escape_data(ex_mass,old_count+s)*target_softened_potential(distance,xyzh(4,j))
       enddo
    enddo
    retained_gravity = reduceall_mpi('+',retained_gravity)
    escape_data(ex_egas,old_count+1:n_escaped) = escape_data(ex_egas,old_count+1:n_escaped)+retained_gravity
 endif
 do s=1,nselected
    call kill_particle(selected_ids(s),npartoftype)
 enddo
 call shuffle_part(npart)
 ! Refresh density, gravity, forces and all neighbour structures before the
 ! next kick. dt=0 prevents an additional implicit radiation integration.
 call get_derivs_global(dt=0.,dt_new=dt_limit,time_in=time)
 ! The next substep starts with a kick. Refresh sink/gas accelerations too,
 ! otherwise that kick would still include the retired particles' forces.
 force_count = 0
 call get_force(nptmass,npart,0,1,time,dtextforce,xyzh,vxyzu,fext,xyzmh_ptmass,vxyz_ptmass,&
                fxyz_ptmass,fxyz_ptmass_tree,dsdt_ptmass,0.,0.,force_count,.false.,bin_info,&
                group_info,nmatrix,recompute_gr_force=.true.)
 call compute_energies(time)
 after = etot
 call get_escape_totals(mass,momentum,angular,e)
 exports = sum(e(1:5))-oldexports
 ! This is a measured h/tree rebuilding change, NOT exported physical energy.
 ! Persist it separately so a numerically induced jump is never hidden.
 first = old_count+1
 escape_data(ex_eround,first) = before-after-exports
 if (id==master) then
    write(iprint,'(a,i0,a,i0,a,es12.4)') ' Escaped archive: retired ',nremoved,' gas particles; total ',&
                                     n_escaped,'; exported energy [erg] = ',exports*unit_energ
    write(iprint,'(a,es12.4)') ' Escape h/tree rebuild adjustment [erg] = ',(before-after-exports)*unit_energ
 endif
end subroutine retire_escaping_particles

end module escape_dynamics
