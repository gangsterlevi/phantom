!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module recombination_radiation_test_utils
!
! Independent reference and transport checks for EOS-coupled radiation.
!
! :References: None
!
! :Owner: Not Committed Yet
!
! :Runtime parameters: None
!
! :Dependencies: apr, boundary, deriv, dim, eos, eos_gasradrec, io, kernel,
!   mpidomain, mpiutils, neighkdtree, options, part, physcon,
!   radiation_implicit, radiation_utils, unifdis, units, vectorutils,
!   viscosity
!
 implicit none

contains
real function gas_energy(rhocgs,temp,mode) result(ucgs)
 use eos_gasradrec, only:calc_uP_from_rhoT_gasradrec
 use eos, only:gamma,gmw
 use physcon, only:Rg
 real, intent(in) :: rhocgs,temp
 integer, intent(in) :: mode
 real :: press,imu,X,Y
 if (mode==0) then
    ucgs = Rg*temp/((gamma-1.)*gmw)
 else
    X = 0.74
    Y = 0.24
    if (mode==3) then
       X = 0.42
       Y = 0.54
    endif
    call calc_uP_from_rhoT_gasradrec(rhocgs,temp,X,Y,ucgs,press,imu,do_radiation=.true.)
 endif
end function gas_energy

real function reference_temperature(rhocgs,u0,xi0,tg0,tr0,dt,kappa,mode) result(temp)
 use physcon, only:c,radconst
 real, intent(in) :: rhocgs,u0,xi0,tg0,tr0,dt,kappa
 integer, intent(in) :: mode
 real :: lo,hi,u,residual
 integer :: i
 lo = min(tg0,tr0)
 hi = max(tg0,tr0)
 do i=1,90
    temp = 0.5*(lo+hi)
    u = gas_energy(rhocgs,temp,mode)
    residual = (u-u0)-dt*c*kappa*(rhocgs*(u0+xi0-u)-radconst*temp**4)
    if (residual>0.) then
       hi = temp
    else
       lo = temp
    endif
 enddo
end function reference_temperature

! A closed pair has real spatial transport. Independently assemble its
! diffusion coefficient from the kernel, and check both BE equations and
! the energy balance with prescribed gas and tensor-radiation work.
subroutine test_transport_and_work()
 use part, only:init_part,npart,npartoftype,massoftype,igas,iphase,isetphase,xyzh,vxyzu,rho,&
                rad,radprop,drad,gradh,iradxi,iradwork,dvdx,luminosity,eos_vars,itemp
 use units, only:set_units,unit_density,unit_ergg,unit_opacity,utime,get_c_code,get_radconst_code
 use physcon, only:au,solarm,c,radconst
 use dim, only:igradomega
 use apr, only:sync_aprmassoftype
 use eos, only:ieos,use_var_comp,iopacity_type,get_cv
 use eos_gasradrec, only:irecomb,init_eos_gasradrec
 use radiation_utils, only:cv_type,kappa_cgs,implicit_radiation,exchange_radiation_energy,&
                          limit_radiation_flux,tol_rad,itsmax_rad,radiation_work_from_force
 use radiation_implicit, only:do_radiation_implicit,its_global
 use neighkdtree, only:build_tree
 use boundary, only:set_boundary
 use kernel, only:grkern,cnormk
 real, parameter :: betas(3) = [0.3,3.,30.]
 real :: u0(2),xi0(2),t0(2),tr0(2),uf(2),xf(2),tg(2),gaswork(2),ru(2),re(2)
 real :: rhocgs,dt,dtcode,coeff,kappa,ck,a,w,total,energy_error,gas_error,rad_error,cv
 integer :: i,j,iw,ierr,iu

 call init_part()
 call set_units(dist=au,mass=solarm,G=1.d0)
 call set_boundary(-4.,4.,-4.,4.,-4.,4.)
 npart = 2
 npartoftype = 0
 npartoftype(igas) = npart
 xyzh(:,1:2) = 0.
 xyzh(1,2) = 1.
 xyzh(4,1:2) = 1.
 iphase(1:2) = isetphase(igas,iactive=.true.)
 rhocgs = 1.e-12
 rho(1:2) = rhocgs/unit_density
 massoftype(igas) = rho(1)
 call sync_aprmassoftype
 gradh = 0.
 gradh(igradomega,:) = 1.
 ieos = 2
 irecomb = 0
 cv_type = 0
 use_var_comp = .false.
 call init_eos_gasradrec(ierr)
 implicit_radiation = .true.
 exchange_radiation_energy = .true.
 limit_radiation_flux = .false.
 iopacity_type = 2
 kappa_cgs = 0.4
 tol_rad = 1.e-10
 itsmax_rad = 250
 t0 = [8000.,15000.]
 tr0 = [20000.,6000.]
 do i=1,2
    u0(i) = gas_energy(rhocgs,t0(i),0)/unit_ergg
    xi0(i) = radconst*tr0(i)**4/rhocgs/unit_ergg
 enddo
 total = sum(u0+xi0)
 a = get_radconst_code()
 kappa = kappa_cgs/unit_opacity
 ck = get_c_code()*kappa
 coeff = -2.*get_c_code()*massoftype(igas)*grkern(1.,1.)*cnormk/(3.*kappa*rho(1)**2)
 call build_tree(npart,npart,xyzh,vxyzu)
 open(newunit=iu,file='transport_probe.csv',status='replace')
 write(iu,'(a)') 'work,beta,status,iterations,energy_defect,gas_residual,radiation_residual'
 do iw=0,2
    exchange_radiation_energy = iw<2
    if (iw==2) then
       xi0 = 0.
       total = sum(u0+xi0)
       ck = 0.
    endif
    do j=1,size(betas)
       dt = betas(j)/(c*kappa_cgs*rhocgs)
       dtcode = dt/utime
       vxyzu(:,1:2) = 0.
       vxyzu(4,1:2) = u0
       rad = 0.
       radprop = 0.
       drad = 0.
       rad(iradxi,1:2) = xi0
       eos_vars(itemp,1:2) = t0
       dvdx = 0.
       luminosity = 0.
       if (iw==1) then
          dvdx(1,1:2) = real(0.06/dtcode,kind=4)
          luminosity(1:2) = real(massoftype(igas)*0.03*u0/dtcode,kind=4)
       endif
       gaswork = real(luminosity(1:2))/massoftype(igas)
       w = real(dvdx(1,1))/3.
    radiation_work_from_force = .false.
       call do_radiation_implicit(dtcode,dtcode,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
       uf = vxyzu(4,1:2)
       xf = rad(iradxi,1:2)
       do i=1,2
          cv = get_cv(cv_type,rho(i),uf(i),temperature_guess=t0(i))
          tg(i) = uf(i)/cv
          ru(i) = uf(i)-u0(i)-dtcode*(gaswork(i)+ck*(rho(i)*xf(i)-a*tg(i)**4))
          re(i) = xf(i)-xi0(i)-dtcode*(coeff*(xf(3-i)-xf(i))-w*xf(i) &
                                    -ck*(rho(i)*xf(i)-a*tg(i)**4))
       enddo
       energy_error = (sum(uf+xf)-total-dtcode*sum(gaswork-w*xf))/total
       gas_error = maxval(abs(ru))/total
       rad_error = maxval(abs(re))/total
       write(iu,'(i0,a,es22.14,a,i0,a,i0,3(a,es22.14))') iw,',',betas(j),',',ierr,',',its_global, &
                  ',',energy_error,',',gas_error,',',rad_error
       flush(iu)
    enddo
 enddo
 close(iu)

 radiation_work_from_force = .true.

end subroutine test_transport_and_work

! Prescribed work must enter xi once, and never become material heating.
! A nonzero tensor contraction must be ignored in the matched mode.
subroutine test_work_source()
 use part, only:init_part,npart,npartoftype,massoftype,igas,iphase,isetphase,xyzh,vxyzu,rho,&
                rad,radprop,drad,gradh,iradxi,iradwork,dvdx,luminosity
 use radiation_utils, only:cv_type,implicit_radiation,exchange_radiation_energy,limit_radiation_flux,&
                          itsmax_rad,tol_rad,radiation_work_from_force,radiation_diagnostics,kappa_cgs
 use radiation_implicit, only:do_radiation_implicit,rad_energy_budget
 use eos, only:ieos,iopacity_type
 use dim, only:igradomega
 use apr, only:sync_aprmassoftype
 use neighkdtree, only:build_tree
 real :: rate,xi0,dt,expected,errmax
 integer :: iw,iz,ierr

 call init_part()
 npart = 1
 npartoftype = 0
 npartoftype(igas) = 1
 massoftype(igas) = 1.
 call sync_aprmassoftype
 xyzh(:,1) = [0.,0.,0.,1.]
 vxyzu(:,1) = [0.,0.,0.,2.]
 iphase(1) = isetphase(igas,iactive=.true.)
 rho(1) = 1.
 gradh = 0.
 gradh(igradomega,:) = 1.
 dvdx = 0.
 dvdx(1,1) = 2.
 dvdx(5,1) = 3.
 dvdx(9,1) = 4.
 luminosity = 0.
 ieos = 2
 cv_type = 0
 iopacity_type = 2
 kappa_cgs = 1.e30
 implicit_radiation = .true.
 exchange_radiation_energy = .false.
 radiation_work_from_force = .true.
 radiation_diagnostics = .true.
 limit_radiation_flux = .true.
 tol_rad = 1.e-12
 itsmax_rad = 250
 dt = 0.01
 errmax = 0.
 call build_tree(npart,npart,xyzh,vxyzu)
 do iz=0,1
    xi0 = real(iz)
    do iw=-1,1
       if (iz==0 .and. iw<0) cycle
       rate = 0.2*iw
       rad = 0.
       rad(iradxi,1) = xi0
       radprop = 0.
       radprop(iradwork,1) = rate
       vxyzu(4,1) = 2.
       call do_radiation_implicit(dt,dt,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
       if (ierr/=0) error stop 'FAIL: prescribed radiation work did not converge'
       expected = xi0+dt*rate
       errmax = max(errmax,abs(rad(iradxi,1)-expected),abs(vxyzu(4,1)-2.))
       if (maxval(abs(rad_energy_budget(1:4)-[dt*rate,0.,0.,dt*rate]))>1.e-12) &
          error stop 'FAIL: pressure work budget or energy partition'
    enddo
 enddo
 if (errmax>1.e-12) error stop 'FAIL: radiation work was lost or double counted'
 print '(a,es22.14)', 'PASS: radiation-only work source, max error = ',errmax
end subroutine test_work_source

! Isolate radiation pressure by subtracting otherwise identical force calls.
! Global sums allow native particle sorting and MPI migration in both calls.
subroutine test_force_work_pairing()
 use part, only:init_part,npart,npartoftype,massoftype,igas,iphase,isetphase,xyzh,vxyzu,&
                rad,radprop,drad,iradxi,iradwork,fxyzu,hfact,tolh,alphaind,nptmass,luminosity,ikappa
 use radiation_utils, only:implicit_radiation,radiation_work_from_force,exchange_radiation_energy, &
                          cv_type,tol_rad,itsmax_rad,kappa_cgs
 use radiation_implicit, only:do_radiation_implicit
 use eos, only:ieos,iopacity_type,gamma,init_eos
 use options, only:alpha,alphau,beta,alphaB
 use viscosity, only:irealvisc,bulkvisc,shearparam
 use unifdis, only:set_unifdis
 use boundary, only:set_boundary
 use dim, only:periodic
 use mpidomain, only:i_belong
 use mpiutils, only:reduceall_mpi
 use io, only:id,master
 use deriv, only:get_derivs_global
 use apr, only:sync_aprmassoftype
 use units, only:unit_opacity
 use vectorutils, only:cross_product3D
 real :: values(8,2),one(8),m,torque(3),rate,scale,defect,e0,e1,work,dt
 integer :: isign,icall,i,ierr
 integer(kind=8) :: ntotal

 do isign=-1,1,2
    call init_part()
    call set_boundary(-1.,1.,-1.,1.,-1.,1.)
    npart = 0
    call set_unifdis('cubic',id,master,-1.,1.,-1.,1.,-1.,1.,0.25,hfact,npart,xyzh,periodic,mask=i_belong)
    npartoftype = 0
    npartoftype(igas) = npart
    ntotal = reduceall_mpi('+',npart)
    massoftype(igas) = 8./ntotal
    call sync_aprmassoftype
    m = massoftype(igas)
    nptmass = 0
    iphase(1:npart) = isetphase(igas,iactive=.true.)
    vxyzu(1,1:npart) = isign*0.2*xyzh(1,1:npart)-0.3*xyzh(2,1:npart)
    vxyzu(2,1:npart) = isign*0.1*xyzh(2,1:npart)+0.3*xyzh(1,1:npart)
    vxyzu(3,1:npart) = isign*0.15*xyzh(3,1:npart)
    vxyzu(4,1:npart) = 0.5
    rad(iradxi,1:npart) = 4.+0.5*xyzh(1,1:npart)+0.2*sin(xyzh(2,1:npart))
    implicit_radiation = .true.
    radiation_work_from_force = .true.
    exchange_radiation_energy = .false.
    ieos = 2
    gamma = 5./3.
    iopacity_type = 2
    kappa_cgs = 1.e30
    radprop(ikappa,1:npart) = kappa_cgs/unit_opacity
    cv_type = 0
    tol_rad = 1.e-12
    itsmax_rad = 250
    dt = 1.e-3
    alpha = 0.
    alphau = 0.
    beta = 0.
    alphaB = 0.
    alphaind = 0.
    irealvisc = 0
    bulkvisc = 0.
    shearparam = 0.
    call init_eos(ieos,ierr)
    if (ierr/=0) error stop 'FAIL: force fixture EOS initialization'
    tolh = 1.e-12
    call get_derivs_global()
    do icall=1,2
       call get_derivs_global()
       one = 0.
       do i=1,npart
          call cross_product3D(xyzh(1:3,i),fxyzu(1:3,i),torque)
          one = one+m*[dot_product(vxyzu(1:3,i),fxyzu(1:3,i)),radprop(iradwork,i), &
                       fxyzu(1:3,i),torque]
       enddo
       values(:,icall) = reduceall_mpi('+',one)
       if (icall==1) then
          e0 = reduceall_mpi('+',m*sum(vxyzu(4,1:npart)+rad(iradxi,1:npart)))
          work = values(2,1)+reduceall_mpi('+',sum(real(luminosity(1:npart),kind=kind(work))))
          call do_radiation_implicit(dt,dt,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
          if (ierr/=0) error stop 'FAIL: distributed pressure work solve'
          e1 = reduceall_mpi('+',m*sum(vxyzu(4,1:npart)+rad(iradxi,1:npart)))
          if (abs(e1-e0-dt*work)>1.e-12*e0) error stop 'FAIL: distributed pressure work energy budget'
          vxyzu(4,1:npart) = 0.5
       endif
       rad(iradxi,1:npart) = 0.
    enddo
    rate = values(1,1)-values(1,2)
    scale = max(abs(rate),abs(values(2,1)),tiny(1.))
    defect = abs(rate+values(2,1))/scale
    if (id==master) print '(a,5es22.14)', 'force fixture: ',rate,values(2,1),defect,values(1,1),values(1,2)
    if (defect>1.e-10) error stop 'FAIL: radiation force/work identity'
    if (maxval(abs(values(3:8,1)-values(3:8,2)))>1.e-10*scale) &
       error stop 'FAIL: radiation pressure adds net force or torque'
    if (id==master) print '(a,i0,a,es22.14)', &
       'PASS: scalar radiation force/work, expansion sign ',isign,', relative defect = ',defect
 enddo
end subroutine test_force_work_pairing
end module recombination_radiation_test_utils
