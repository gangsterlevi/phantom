!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
program test_recombination_radiation
!
! Native regression for recombination, radiation exchange and transport.
!
! :References: None
!
! :Owner:
!
! :Usage: test_recombination_radiation [fail]
!
! :Dependencies: apr, boundary, dim, eos, eos_gasradrec, initial, io,
!   memory, mpiutils, neighkdtree, part, physcon, radiation_implicit,
!   radiation_utils, recombination_radiation_test_utils, units
!
 use recombination_radiation_test_utils, only:gas_energy,reference_temperature,test_transport_and_work
 use mpiutils, only:init_mpi,finalise_mpi
 use io, only:id,nprocs,set_io_unit_numbers,iverbose
 use initial, only:initialise
 use memory, only:allocate_memory
 use units, only:set_units,unit_density,unit_ergg,utime
 use physcon, only:solarr,solarm,c,radconst
 use part, only:init_part,npart,npartoftype,massoftype,igas,iphase,isetphase,xyzh,vxyzu,rho, &
                rad,radprop,drad,gradh,iradxi,dvdx,luminosity,eos_vars,itemp,iX,iZ
 use dim, only:igradomega
 use apr, only:sync_aprmassoftype
 use eos, only:ieos,gmw,gamma,X_in,Z_in,use_var_comp,iopacity_type,get_cv
 use eos_gasradrec, only:irecomb,init_eos_gasradrec
 use radiation_utils, only:set_defaults_radiation,cv_type,implicit_radiation,exchange_radiation_energy, &
                           kappa_cgs,itsmax_rad,tol_rad,limit_radiation_flux
 use radiation_implicit, only:do_radiation_implicit,its_global,rad_errorE,rad_errorU,ierr_thermal_not_converged
 use neighkdtree, only:build_tree
 use boundary, only:set_boundary
 implicit none
 real, parameter :: densities(2) = [1.e-12,1.e-9],temperatures(3) = [3000.,10000.,30000.]
 real, parameter :: factors(2) = [0.5,2.],betas(3) = [0.1,1.,100.]
 integer :: mode,ir,it,jb,jf,ierr,iu,isub,nfailed,firstmode
 character(len=16) :: argument
 real :: rhocgs,tg,tr,u0,xi0,dt,dtcode,ug,xig,temp,cv,total,error_u,error_sum,tref,t_error,Xlocal,Zlocal
 call init_mpi(id,nprocs)
 call set_io_unit_numbers
 call initialise()
 call allocate_memory(64_8)
 call init_part()
 call set_units(dist=solarr,mass=solarm,G=1.d0)
 call set_defaults_radiation()
 call set_boundary(-0.5,0.5,-0.5,0.5,-0.5,0.5)
 npart = 1
 npartoftype = 0
 npartoftype(igas) = npart
 vxyzu = 0.
 xyzh = 0.
 xyzh(4,1) = 1.2
 iphase(1) = isetphase(igas,iactive=.true.)
 gradh = 0.
 gradh(igradomega,:) = 1.
 dvdx = 0.
 luminosity = 0.
 implicit_radiation = .true.
 exchange_radiation_energy = .true.
 limit_radiation_flux = .true.
 iopacity_type = 2
 kappa_cgs = 0.4
 itsmax_rad = 250
 tol_rad = 1.e-6
 use_var_comp = .false.
 X_in = 0.74
 Z_in = 0.02
 gamma = 5./3.
 gmw = 0.61821
 iverbose = -1
 open(newunit=iu,file='exchange_probe.csv',status='replace')
 write(iu,'(a)') 'mode,rho_cgs,Tgas0,Trad0,beta,dt_s,status,iterations,reported_E,reported_U,'// &
                 'energy_drift_relative,gas_residual_relative,Tgas_final,T_reference,T_relative_error'
 firstmode = 0
 call get_command_argument(1,argument)
 if (trim(argument)=='fail') then
    firstmode = 1
    itsmax_rad = 1
 endif
 do mode=firstmode,3
    ieos = 2
    cv_type = 0
    if (mode>0) then
       ieos = 20
       cv_type = 20
    endif
    use_var_comp = mode==3
    Xlocal = X_in
    Zlocal = Z_in
    if (mode==3) then
       Xlocal = 0.42
       Zlocal = 0.04
    endif
    eos_vars(iX,1:npart) = Xlocal
    eos_vars(iZ,1:npart) = Zlocal
    irecomb = 0
    if (mode==2) irecomb = 3
    call init_eos_gasradrec(ierr)
    do ir=1,size(densities)
       rhocgs = densities(ir)
       rho(1:npart) = rhocgs/unit_density
       massoftype(igas) = rhocgs/unit_density/npart
       call sync_aprmassoftype
       call build_tree(npart,npart,xyzh,vxyzu)
       do it=1,size(temperatures)
          tg = temperatures(it)
          u0 = gas_energy(rhocgs,tg,mode)
          do jf=1,size(factors)
             tr = tg*factors(jf)
             xi0 = radconst*tr**4/rhocgs
             total = u0+xi0
             do jb=1,size(betas)
                dt = betas(jb)/(c*kappa_cgs*rhocgs)
                dtcode = dt/utime
                vxyzu(4,1:npart) = u0/unit_ergg
                rad = 0.
                radprop = 0.
                drad = 0.
                rad(iradxi,1:npart) = xi0/unit_ergg
                eos_vars(itemp,1:npart) = tg
                call do_radiation_implicit(dtcode,dtcode,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
                if (trim(argument)=='fail') then
                   if (ierr/=ierr_thermal_not_converged) error stop 'FAIL: unfinished EOS step not rejected'
                   if (vxyzu(4,1)/=u0/unit_ergg) error stop 'FAIL: rejected gas energy changed'
                   if (rad(iradxi,1)/=xi0/unit_ergg) error stop 'FAIL: rejected radiation energy changed'
                   print '(a)', 'PASS: rejected EOS step preserves both energies'
                   call finalise_mpi()
                   stop
                endif
                ug = vxyzu(4,1)*unit_ergg
                xig = rad(iradxi,1)*unit_ergg
                cv = get_cv(cv_type,rho(1),vxyzu(4,1),temperature_guess=tg,X_local=Xlocal,Z_local=Zlocal)
                temp = vxyzu(4,1)/cv
                error_sum = (ug+xig-total)/total
                error_u = ((ug-u0)-dt*c*kappa_cgs*(rhocgs*xig-radconst*temp**4))/total
                tref = reference_temperature(rhocgs,u0,xi0,tg,tr,dt,kappa_cgs,mode)
                t_error = (temp-tref)/tref
                write(iu,'(i0,5(a,es22.14),2(a,i0),7(a,es22.14))') mode,',',rhocgs,',',tg,',',tr, &
                    ',',betas(jb),',',dt,',',ierr,',',its_global,',',rad_errorE,',',rad_errorU, &
                    ',',error_sum,',',error_u,',',temp,',',tref,',',t_error
                flush(iu)
             enddo
          enddo
       enddo
    enddo
 enddo
 close(iu)

 ! Repeat the difficult recombination case as ten smaller native steps.
 mode = 1
 use_var_comp = .false.
 ieos = 20
 cv_type = 20
 irecomb = 0
 call init_eos_gasradrec(ierr)
 rhocgs = 1.e-12
 tg = 1.e4
 tr = 2.e4
 rho(1) = rhocgs/unit_density
 massoftype(igas) = rho(1)
 call sync_aprmassoftype
 call build_tree(npart,npart,xyzh,vxyzu)
 u0 = gas_energy(rhocgs,tg,mode)
 xi0 = radconst*tr**4/rhocgs
 total = u0+xi0
 dt = 1./(c*kappa_cgs*rhocgs)/10.
 dtcode = dt/utime
 vxyzu(4,1) = u0/unit_ergg
 rad = 0.
 radprop = 0.
 drad = 0.
 rad(iradxi,1) = xi0/unit_ergg
 eos_vars(itemp,1) = tg
 nfailed = 0
 do isub=1,10
    call do_radiation_implicit(dtcode,isub*dtcode,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
    if (ierr/=0) nfailed = nfailed+1
 enddo
 ug = vxyzu(4,1)*unit_ergg
 xig = rad(iradxi,1)*unit_ergg
 cv = get_cv(cv_type,rho(1),vxyzu(4,1),temperature_guess=tg)
 temp = vxyzu(4,1)/cv
 error_sum = (ug+xig-total)/total
 print '(a,i0,a,es22.14,a,es22.14)', 'SUBSTEPS failures=',nfailed, &
                  ' relative_energy_change=',error_sum,' final_Tgas=',temp
 call test_transport_and_work()
 call finalise_mpi()
end program test_recombination_radiation
