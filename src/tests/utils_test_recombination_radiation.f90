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
! :Owner:
!
! :Runtime parameters: None
!
! :Dependencies: apr, boundary, dim, eos, eos_gasradrec, kernel,
!   neighkdtree, part, physcon, radiation_implicit, radiation_utils, units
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
                rad,radprop,drad,gradh,iradxi,dvdx,luminosity,eos_vars,itemp
 use units, only:set_units,unit_density,unit_ergg,unit_opacity,utime,get_c_code,get_radconst_code
 use physcon, only:au,solarm,c,radconst
 use dim, only:igradomega
 use apr, only:sync_aprmassoftype
 use eos, only:ieos,use_var_comp,iopacity_type,get_cv
 use eos_gasradrec, only:irecomb,init_eos_gasradrec
 use radiation_utils, only:cv_type,kappa_cgs,implicit_radiation,exchange_radiation_energy,&
                          limit_radiation_flux,tol_rad,itsmax_rad
 use radiation_implicit, only:do_radiation_implicit,its_global,ierr_thermal_not_converged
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
 ieos = 20
 irecomb = 0
 cv_type = 20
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
    u0(i) = gas_energy(rhocgs,t0(i),1)/unit_ergg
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

 ! Cooling more energy than is available has no positive thermal solution.
 ! A rejected call must leave both physical energy reservoirs untouched.
 vxyzu(4,1:2) = u0
 rad(iradxi,1:2) = 0.
 radprop = 0.
 dvdx = 0.
 luminosity(1:2) = real(-2.*massoftype(igas)*u0/dtcode,kind=4)
 call do_radiation_implicit(dtcode,dtcode,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
 if (ierr/=ierr_thermal_not_converged) error stop 'FAIL: impossible cooling budget accepted'
 if (any(vxyzu(4,1:2)/=u0)) error stop 'FAIL: rejected cooling changed gas energy'
 if (any(rad(iradxi,1:2)/=0.)) error stop 'FAIL: rejected cooling changed radiation energy'
 print '(a)', 'PASS: impossible cooling budget rejected without energy changes'

end subroutine test_transport_and_work
end module recombination_radiation_test_utils
