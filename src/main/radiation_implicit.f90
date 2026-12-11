!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module radiation_implicit
!
! Implicit scheme for radiative transfer in flux limited diffusion
! approximation
!
! :References:
!   Whitehouse, Bate & Monaghan (2005), MNRAS 364, 1367-1377
!   Whitehouse & Bate (2004), MNRAS 353, 1078-1094
!   Bate & Keto (2015), MNRAS 449, 2643-2667
!
! :Owner: Mike Lau
!
! :Runtime parameters: None
!
! :Dependencies: boundary, derivutils, dim, eos, implicit, io,
!   ionization_mod, kernel, mpiradiation, mpiutils, neighcompact, part,
!   physcon, quartic, radiation_utils, timing, units
!
 use part,            only:ikappa,ilambda,iedd,idkappa,iradxi,icv,ifluxx,ifluxy,ifluxz,igas,&
                           rho,get_pmass,imu,itlastrad
 use eos,             only:iopacity_type,get_cv,eos_outputs_mu,use_var_comp
 use part,            only:iX,iZ,itemp,particle_eos_vars=>eos_vars
 use radiation_utils, only:get_kappa,tol_rad,itsmax_rad,cv_type
 use neighcompact,    only:get_compacted_neighbour_list
 implicit none
 integer, parameter :: ierr_failed_to_converge = 1,&
                       ierr_negative_opacity = 2, &
                       ierr_neighbourlist_empty = 3,&
                       ierr_thermal_not_converged = 4
 integer, parameter :: gas_dust_collisional_term_type = 0
 ! particles handed to a thread at a time in the solver loops: one at a time spends most
 ! of the loop contending for iterations, while much larger chunks leave threads idle at
 ! the end. A constant, as some compilers (nvfortran) mishandle a chunk size held in a variable
 integer, parameter :: nchunk = 64
 real, parameter :: max_contraction = 0.94

 ! options for Bate & Keto ISM radiative transfer (not working yet)
 logical, parameter :: dustRT = .false.
 logical, parameter :: H2formation_heating = .false.
 logical, parameter :: use_cosmic_ray_heating = .false.
 logical, parameter :: use_photoelectric_heating = .false.
 real, parameter    :: Tdust_threshold = 100.

 ! Energy diagnostics can be requested before the first radiation solve.
 real, public :: rad_errorE = 0.,rad_errorU = 0.
 integer, public :: its_global = 0

 character(len=*), parameter :: label = 'radiation_implicit'

 private
 public :: do_radiation_implicit,ierr_failed_to_converge,ierr_thermal_not_converged
 public :: tol_rad ! so that use radiation_implicit, only:tol_rad works

contains

! Use the same composition as the particle EoS when converting energy to
! temperature. The implicit solver needs u/T, not the derivative du/dT.
real function get_cv_particle(i,rhoi,ui,temperature_guess) result(cv)
 integer, intent(in) :: i
 real, intent(in) :: rhoi,ui
 real, intent(in), optional :: temperature_guess
 real :: guess

 ! A guess is local to this call: never cache an EOS result for a changed
 ! energy, density or composition. Other cv_type values keep their old path.
 if (cv_type==20) then
    guess = -1.
    if (allocated(particle_eos_vars)) then
       if (size(particle_eos_vars,1)>=itemp .and. i>=1 .and. i<=size(particle_eos_vars,2)) &
          guess = particle_eos_vars(itemp,i)
    endif
    if (present(temperature_guess)) guess = temperature_guess
    if (use_var_comp) then
       cv = get_cv(cv_type,rhoi,ui,X_local=particle_eos_vars(iX,i),Z_local=particle_eos_vars(iZ,i),&
                   temperature_guess=guess)
    else
       cv = get_cv(cv_type,rhoi,ui,temperature_guess=guess)
    endif
    return
 endif

 cv = get_cv(cv_type,rhoi,ui)

end function get_cv_particle

!---------------------------------------------------------
!+
!  Schur complement of the gas and radiation energy equations,
!  evaluated with the forward gas+recombination EOS at each trial T.
!  All energies are specific energies in code units; T is in K.
!+
!---------------------------------------------------------
subroutine thermal_temperature_function(temp,rhocgs,X,Y,gasdenom,source,emission,func,derivative,ugas)
 use ionization_mod, only:get_erec_cveff
 use physcon, only:Rg
 use units, only:unit_ergg
 real, intent(in) :: temp,rhocgs,X,Y,gasdenom,source,emission
 real, intent(out) :: func,derivative,ugas
 real :: erec,cveff,derecdT,dcveffdlnT,dudT

 ! Reuse the same ionization routine and gas-energy relation as the
 ! forward EOS. Its derivative estimate proposes Newton steps only;
 ! acceptance uses the actual function and the bracket.
 call get_erec_cveff(log10(rhocgs),temp,X,Y,erec,cveff,derecdT,dcveffdlnT)
 ugas = (Rg*cveff*temp+erec)/unit_ergg
 dudT = Rg*(cveff+dcveffdlnT)+derecdT
 func = gasdenom*ugas + emission*temp**4 - source
 derivative = gasdenom*dudT/unit_ergg + 4.*emission*temp**3

end subroutine thermal_temperature_function

!---------------------------------------------------------
!+
!  Solve the local implicit energy equations at fixed transport
!  coefficients and opacity. A and B retain radiation and gas work:
!    B*u - Usource = beta*xi - emit*T**4
!    (A+beta)*xi = Esource + emit*T**4.
!  Their Schur complement is monotone for positive A, B and opacity.
!  Newton steps are safeguarded by a temperature bracket.
!+
!---------------------------------------------------------
subroutine solve_thermal_temperature(i,rhoi,tempguess,A,B,Usource,Esource,beta,emit,ugas,xi,temp,ierr)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
 use eos, only:X_in,Z_in
 use units, only:unit_density
 integer, intent(in) :: i
 real, intent(in) :: rhoi,tempguess,A,B,Usource,Esource,beta,emit
 real, intent(out) :: ugas,xi,temp
 integer, intent(out) :: ierr
 real :: X,Y,rhocgs,source,emission,f,df,flo,fhi,tlo,thi,tnew,urad,root_tol
 integer :: n

 ierr = ierr_failed_to_converge
 ugas = 0.
 xi = 0.
 temp = tempguess
 if (.not.all(ieee_is_finite([rhoi,tempguess,A,B,Usource,Esource,beta,emit]))) return
 if (rhoi<=0. .or. tempguess<=0. .or. A<=0. .or. B<=0. .or. beta<0. .or. emit<0.) return
 if (Esource<0.) return
 X = X_in
 Y = 1.-X_in-Z_in
 if (use_var_comp) then
    X = particle_eos_vars(iX,i)
    Y = 1.-X-particle_eos_vars(iZ,i)
 endif
 rhocgs = rhoi*unit_density
 source = Usource + (beta/(A+beta))*Esource
 emission = (A/(A+beta))*emit
 if (.not.ieee_is_finite(source) .or. source<=0.) return
 root_tol = max(8.*epsilon(1.),min(1.e-13,0.01*tol_rad))
 call thermal_temperature_function(temp,rhocgs,X,Y,B,source,emission,f,df,ugas)
 if (.not.all(ieee_is_finite([f,df,ugas]))) return
 if (df<=0. .or. ugas<=0.) return
 ! Reuse the first EOS evaluation when the current temperature already
 ! satisfies the local equation; transport verification still runs.
 if (abs(f)>root_tol*source) then
    tlo = temp
    thi = temp
    flo = f
    fhi = f
    do n=1,64
       if (flo<=0. .and. fhi>=0.) exit
       if (flo>0.) then
          tlo = 0.5*tlo
          call thermal_temperature_function(tlo,rhocgs,X,Y,B,source,emission,flo,df,ugas)
       else
          thi = 2.*thi
          call thermal_temperature_function(thi,rhocgs,X,Y,B,source,emission,fhi,df,ugas)
       endif
       if (.not.all(ieee_is_finite([flo,fhi,df,ugas]))) return
    enddo
    if (flo>0. .or. fhi<0.) return

    do n=1,100
       call thermal_temperature_function(temp,rhocgs,X,Y,B,source,emission,f,df,ugas)
       if (.not.all(ieee_is_finite([f,df,ugas]))) return
       if (df<=0. .or. ugas<=0.) return
       if (abs(f)<=root_tol*source) exit
       if (f>0.) then
          thi = temp
       else
          tlo = temp
       endif
       tnew = temp-f/df
       if (tnew<=tlo+0.1*(thi-tlo) .or. tnew>=thi-0.1*(thi-tlo)) tnew = 0.5*(tlo+thi)
       if (tnew==temp) return
       temp = tnew
    enddo
    if (n>100) return
 endif

 ! Recover the larger reservoir from the summed equations, avoiding
 ! cancellation in a small gas or radiation energy. This is the local
 ! discrete energy balance, including diffusion and both work terms.
 urad = (Esource + emit*temp**4)/(A+beta)
 if (B*ugas<=A*urad) then
    xi = (Esource-(B*ugas-Usource))/A
 else
    xi = urad
    ugas = (Usource+(Esource-A*xi))/B
 endif
 if (.not.all(ieee_is_finite([ugas,xi]))) return
 if (ugas<=0. .or. xi<0.) return
 ierr = 0

end subroutine solve_thermal_temperature

!---------------------------------------------------------
!+
!  main subroutine
!+
!---------------------------------------------------------
subroutine do_radiation_implicit(dt,time,npart,rad,xyzh,vxyzu,radprop,drad,ierr)
 use io,         only:warning
 use timing,     only:get_timings
 use derivutils, only:do_timing
 use dim,        only:ind_timesteps,mpi
 use mpiradiation, only:setup_remote_neighbours,nremote
 integer, intent(in)    :: npart
 real,    intent(in)    :: dt,time,xyzh(:,:)
 real,    intent(inout) :: radprop(:,:),rad(:,:),vxyzu(:,:),drad(:,:)
 integer, intent(out)   :: ierr
 integer              :: nsubsteps,i,nit
 logical              :: failed,moresweep
 real                 :: dtsub
 real(kind=4)         :: tlast,tcpulast
 real, allocatable    :: origEU(:,:),EU0(:,:)

 ierr = 0

 !--with individual timesteps, nothing to do if every active particle has
 !  already been updated to this time (e.g. in the corrector call to derivs)
 if (ind_timesteps) then
    if (.not.any_active_to_update(npart,time,xyzh,radprop)) return
 endif

 !--under MPI, find the neighbours on other tasks (remote particles,
 !  stored in EU0 after the local particles)
 if (mpi) call setup_remote_neighbours(npart,xyzh)

 allocate(origEU(2,npart),EU0(6,npart+nremote))
 if (mpi) call init_remote_values(npart,rad,vxyzu,radprop,EU0)

 call get_timings(tlast,tcpulast)
 call save_radiation_energies(npart,rad,xyzh,vxyzu,radprop,drad,origEU,.false.)
 call do_timing('radsave',tlast,tcpulast,start=.true.)

 nsubsteps = 1
 moresweep = .true.
 do while (moresweep)
    moresweep = .false.
    dtsub = dt/nsubsteps
    over_substeps: do i = 1,nsubsteps
       call do_radiation_onestep(dtsub,time,npart,rad,xyzh,vxyzu,radprop,origEU,EU0,failed,nit,&
                                 rad_errorE,rad_errorU,moresweep,ierr)
       if (failed .or. moresweep) then
          ierr = ierr_failed_to_converge
          if (cv_type==20 .and. .not.dustRT) then
             ierr = ierr_thermal_not_converged
             call warning(label,'EOS-coupled solve failed; unfinished energies were not accepted')
             moresweep = .false.
             exit over_substeps
          endif
          call warning('radiation_implicit','integration failed - using U and E values anyway')
          moresweep = .false.
          !exit over_substeps
       endif
       if (i /= nsubsteps) then
          call get_timings(tlast,tcpulast)
          call save_radiation_energies(npart,rad,xyzh,vxyzu,radprop,drad,origEU,.true.)
          call do_timing('radsave',tlast,tcpulast)
       endif
    enddo over_substeps

    !if (moresweep) then
    !    call restore_radiation_energies(npart,rad,xyzh,vxyzu,radprop,origEU,.true.)
    !    nsubsteps = nsubsteps*2
    !endif
 enddo

 deallocate(origEU,EU0)

end subroutine do_radiation_implicit

!---------------------------------------------------------
!+
!  whether any active particle has not yet been updated
!  to the current time (individual timesteps only)
!+
!---------------------------------------------------------
logical function any_active_to_update(npart,time,xyzh,radprop)
 use part,     only:iphase,iactive,isdead_or_accreted
 use dim,      only:mpi
 use mpiutils, only:reduceall_mpi
 integer, intent(in) :: npart
 real,    intent(in) :: time,xyzh(:,:),radprop(:,:)
 integer :: i
 logical :: found

 found = .false.
 !$omp parallel do default(none) shared(npart,time,xyzh,radprop,iphase) private(i) reduction(.or.:found)
 do i=1,npart
    if (.not.isdead_or_accreted(xyzh(4,i)) .and. iactive(iphase(i))) then
       if (time > radprop(itlastrad,i)) found = .true.
    endif
 enddo
 !$omp end parallel do
 !--every MPI task takes part in the solve if any task has particles to update
 if (mpi) found = (reduceall_mpi('max',merge(1,0,found)) > 0)
 any_active_to_update = found

end function any_active_to_update

!---------------------------------------------------------
!+
!  load the starting values of the particles sent to other
!  MPI tasks, then receive those of the remote particles
!+
!---------------------------------------------------------
subroutine init_remote_values(npart,rad,vxyzu,radprop,EU0)
 use mpiradiation, only:nsendlist,isendlist,nremote,exchange_remote_values
 integer, intent(in)  :: npart
 real,    intent(in)    :: rad(:,:),vxyzu(:,:),radprop(:,:)
 real,    intent(inout) :: EU0(:,:)
 integer :: k

 do k=1,nsendlist
    call load_EU0(isendlist(k),rad,vxyzu,radprop,EU0)
 enddo
 !--gas energy, specific heat and Eddington factor of remote particles are not used
 do k=npart+1,npart+nremote
    EU0(:,k) = 0.
 enddo
 call exchange_remote_values(EU0,npart)

end subroutine init_remote_values

!---------------------------------------------------------
!+
!  load the starting E, U, cv, opacity, flux limiter and
!  Eddington factor of particle i
!+
!---------------------------------------------------------
subroutine load_EU0(i,rad,vxyzu,radprop,EU0)
 integer, intent(in)    :: i
 real,    intent(in)    :: rad(:,:),vxyzu(:,:),radprop(:,:)
 real,    intent(inout) :: EU0(:,:)

 EU0(1,i) = rad(iradxi,i)
 EU0(2,i) = vxyzu(4,i)
 EU0(3,i) = get_cv_particle(i,rho(i),vxyzu(4,i))
 EU0(4,i) = get_kappa(iopacity_type,vxyzu(4,i),EU0(3,i),rho(i))
 EU0(5,i) = radprop(ilambda,i)
 EU0(6,i) = radprop(iedd,i)

end subroutine load_EU0

!---------------------------------------------------------
!+
!  save values of E, U
!+
!---------------------------------------------------------
subroutine save_radiation_energies(npart,rad,xyzh,vxyzu,radprop,drad,origEU,save_cv)
 integer, intent(in)    :: npart
 real,    intent(in)    :: rad(:,:),xyzh(:,:),vxyzu(:,:)
 logical, intent(in)    :: save_cv
 real,    intent(inout) :: radprop(:,:)
 real,    intent(out)   :: origEU(:,:),drad(:,:)
 integer             :: i
 real                :: rhoi

 !$omp parallel do schedule(static) default(none) &
 !$omp shared(rad,origeu,vxyzu,xyzh,npart,radprop,save_cv,iopacity_type,drad,cv_type,rho) &
 !$omp private(i,rhoi)
 do i = 1,npart
    origEU(1,i) = rad(iradxi,i)
    origEU(2,i) = vxyzu(4,i)
    if (save_cv) then
       rhoi = rho(i)
       radprop(icv,i) = get_cv_particle(i,rhoi,vxyzu(4,i))
       radprop(ikappa,i) = get_kappa(iopacity_type,vxyzu(4,i),radprop(icv,i),rhoi)
    endif
    drad(:,i) = 0.  ! Set dxi/dt = 0 for implicit scheme
 enddo
 !$omp end parallel do

end subroutine save_radiation_energies

!---------------------------------------------------------
!+
!  perform single iteration
!+
!---------------------------------------------------------
subroutine do_radiation_onestep(dt,time,npart,rad,xyzh,vxyzu,radprop,origEU,EU0,failed,nit,maxerrE2,maxerrU2,moresweep,ierr)
 use io,      only:fatal,error,iverbose,warning
 use part,    only:hfact
 use part,    only:pdvvisc=>luminosity,dvdx,nucleation,dust_temp,eos_vars,drad,iradxi,fxyzu
 use kernel,  only:radkern
 use timing,  only:get_timings
 use derivutils, only:do_timing
 use implicit,   only:allocate_memory_implicit,icompactmax,ivar,ijvar,ncompact,ncompactlocal,&
                      varij,varij2,varinew,vari,mask,grow_neighbour_storage_implicit
 use radiation_utils, only:implicit_radiation_store_drad,exchange_radiation_energy
 use dim,             only:mpi
 use io,              only:id,master
 use mpiutils,        only:reduceall_mpi
 use mpiradiation,    only:icand_start,icand,xyzh_remote,exchange_remote_values
 real,    intent(in)    :: dt,time,xyzh(:,:),origEU(:,:)
 integer, intent(in)    :: npart
 real,    intent(inout) :: radprop(:,:),rad(:,:),vxyzu(:,:)
 logical, intent(out)   :: failed,moresweep
 integer, intent(out)   :: nit,ierr
 real,    intent(out)   :: maxerrE2,maxerrU2
 real,    intent(inout) :: EU0(:,:)
 integer              :: its,nedges,nslow(npart)
 real                 :: errmax(4)
 real                 :: maxerrE2last,maxerrU2last,maxerrE2last2,maxerrU2last2,omega,maxerrE2prev2,maxerrU2prev2
 real                 :: dUlast(npart)
 real(kind=4)         :: tlast,tcpulast,t1,tcpu1
 character(len=100)   :: warningstr
 logical              :: converged,stop_iterations,damp_oscillations,verify_solution
 real, parameter      :: limitcycletol = 1.e-3
 real, parameter      :: bignumber = 1.e29

 call get_timings(tlast,tcpulast)

 failed = .false.
 moresweep = .false.
 maxerrE2 = 0.
 maxerrU2 = 0.
 omega = 1.  ! default relaxation parameter (1 is equivalent to the Gauss-Seidel method)
 verify_solution = .false.
 ierr = 0

 call allocate_memory_implicit(npart,radkern,hfact,ierr)

 !dtimax = dt/imaxstep
 !--build the list, enlarging the storage and trying again if it overflows, which can
 !  happen when a task with few particles has many neighbours on other tasks
 do
    if (mpi) then
       !--include the neighbours on other tasks, numbered after the local particles
       call get_compacted_neighbour_list(xyzh,ivar,ijvar,ncompact,ncompactlocal,nedges,&
                                         icand_start=icand_start,icand=icand,xyzh_extra=xyzh_remote,joffset=npart)
    else
       call get_compacted_neighbour_list(xyzh,ivar,ijvar,ncompact,ncompactlocal,nedges)
    endif
    if (nedges <= icompactmax) exit
    call grow_neighbour_storage_implicit(nedges,ierr)
 enddo

 ! check for errors (under MPI, a task may have no particles to update)
 if ((ncompact <= 0 .or. ncompactlocal <= 0) .and. .not.mpi) then
    call error('radiation_implicit','empty neighbour list - need to call build_tree first?')
    ierr = ierr_neighbourlist_empty
    return
 endif

 call do_timing('radneighlist',tlast,tcpulast,start=.true.)

 !$omp parallel default(none) &
 !$omp shared(tlast,tcpulast,t1,tcpu1,ncompact,ncompactlocal,npart,icompactmax,dt,time,its_global) &
 !$omp shared(xyzh,vxyzu,ivar,ijvar,varinew,radprop,rad,vari,varij,varij2,origEU,EU0,mask,rho) &
 !$omp shared(pdvvisc,dvdx,nucleation,dust_temp,eos_vars,drad,fxyzu,implicit_radiation_store_drad) &
 !$omp shared(exchange_radiation_energy,cv_type) &
 !$omp shared(converged,stop_iterations,maxerrE2,maxerrU2,maxerrE2last,maxerrU2last,itsmax_rad) &
 !$omp shared(moresweep,tol_rad,iverbose,ierr,errmax,verify_solution) &
 !$omp shared(maxerrE2last2,maxerrU2last2,maxerrE2prev2,maxerrU2prev2,omega,its,dUlast,nslow,damp_oscillations)
 call fill_arrays(ncompact,ncompactlocal,npart,icompactmax,dt,time,&
                  xyzh,vxyzu,ivar,ijvar,rad,radprop,vari,varij,varij2,EU0)

 !$omp single
 call do_timing('radarrays',tlast,tcpulast)
 !$omp end single

 !$omp single
 maxerrE2last = bignumber
 maxerrU2last = bignumber
 maxerrE2last2 = bignumber
 maxerrU2last2 = bignumber
 dUlast = 0.
 nslow = 0
 mask = .true.
 converged = .false.
 stop_iterations = .false.
 its = 0
 !$omp end single
 call mask_updated_particles(ncompactlocal,ivar,vari,mask)

 iterations: do while (.not.stop_iterations)

    ! EOS-coupled particles must be revisited when neighbours or opacities
    ! change. A particle's small previous correction is not a global residual.
    if (cv_type==20 .and. .not.dustRT) then
       !$omp single
       mask = .true.
       !$omp end single
       call mask_updated_particles(ncompactlocal,ivar,vari,mask)
    endif

    !$omp single
    call get_timings(t1,tcpu1)
    !$omp end single
    call compute_flux(ivar,ijvar,ncompact,npart,icompactmax,varij2,vari,EU0,varinew,radprop,mask=mask)
    !$omp single
    !--E and opacity change in the update and the flux limiter in compute_flux,
    !  so the remote particles get all three from their owners here
    if (mpi) call exchange_remote_values(EU0,npart)
    call do_timing('radflux',t1,tcpu1)
    !$omp end single
    call calc_diffusion_term(ivar,ijvar,varij,ncompact,npart,icompactmax,vari,EU0,varinew,mask,ierr)
    !$omp single
    call do_timing('raddiff',t1,tcpu1)
    !$omp end single

    call update_gas_radiation_energy(ivar,vari,npart,ncompactlocal,&
                                     radprop,rad,origEU,varinew,EU0,&
                                     pdvvisc,dvdx,nucleation,dust_temp,eos_vars,drad,fxyzu,&
                                     mask,implicit_radiation_store_drad,moresweep,maxerrE2,maxerrU2,omega,&
                                     dUlast,nslow,damp_oscillations,verify_solution)

    !$omp single
    call do_timing('radupdate',t1,tcpu1)
    !$omp end single

    !$omp single
    ! Count sweeps and synchronize errors before any thread decides to stop.
    its = its + 1
    if (mpi) then
       errmax = reduceall_mpi('max',[maxerrE2,maxerrU2,merge(1.,0.,damp_oscillations),merge(1.,0.,moresweep)])
       maxerrE2 = errmax(1)
       maxerrU2 = errmax(2)
       damp_oscillations = errmax(3) > 0.
       moresweep = errmax(4) > 0.
    endif
    ! A component already below tolerance must not trigger cycle damping.
    maxerrE2prev2 = bignumber
    maxerrU2prev2 = bignumber
    if (maxerrE2 > tol_rad) maxerrE2prev2 = abs(maxerrE2-maxerrE2last2)/maxerrE2
    if (maxerrU2 > tol_rad) maxerrU2prev2 = abs(maxerrU2-maxerrU2last2)/maxerrU2
    if (iverbose >= 2) then
       print*,'iteration: ',its,' error = ',maxerrE2,maxerrU2,count(mask),'omega = ',omega
    endif
    converged = (maxerrE2 <= tol_rad .and. maxerrU2 <= tol_rad)
    if (cv_type==20 .and. .not.dustRT) then
       converged = converged .and. .not.moresweep
       ! Verify the accepted candidate with freshly recomputed neighbour,
       ! opacity and tensor coefficients, without changing its energies.
       if (verify_solution) then
          verify_solution = .false.
       elseif (converged) then
          verify_solution = .true.
          converged = .false.
       endif
    endif
    maxerrU2last2 = maxerrU2last
    maxerrE2last2 = maxerrE2last
    maxerrU2last = maxerrU2
    maxerrE2last = maxerrE2

    ! Damp persistent slow oscillations as well as settled limit cycles.
    if (damp_oscillations .or. maxerrE2prev2 < limitcycletol .or. maxerrU2prev2 < limitcycletol) then
       omega = 0.5*omega
       dUlast = 0.
       nslow = 0
    endif
    ! All threads must decide to stop in the same synchronized region.
    ! Reading its after this barrier races with the next iteration's increment.
    stop_iterations = converged .or. its >= itsmax_rad
    if (cv_type==20 .and. .not.dustRT) stop_iterations = stop_iterations .or. moresweep
    !$omp end single

 enddo iterations

 !$omp single
 its_global = its    ! save the iteration count, should be same on all threads
 !$omp end single

 !$omp end parallel

 if (converged) then
    if (iverbose >= 0 .and. id==master) print "(1x,a,i4,a,es10.3,a,es10.3)", &
          trim(label)//': succeeded with ',its_global,' iterations: xi err:',maxerrE2,' u err:',maxerrU2
 else
    write(warningstr,'(a,es10.3,a,es10.3)') 'maximum iterations reached: xi err:',maxerrE2,' uerr:',maxerrU2
    if (its<itsmax_rad) warningstr = 'local EOS temperature solve failed before the iteration limit'
    call warning(trim(label),warningstr)
    moresweep = .true.
 endif

 nit = its
 call do_timing('radits',tlast,tcpulast)
 if (.not.converged .and. cv_type==20 .and. .not.dustRT) then
    failed = .true.
    ierr = ierr_thermal_not_converged
    return
 endif
 call store_radiation_results(ncompactlocal,npart,ivar,EU0,rad,radprop,vxyzu,time)
 call do_timing('radstore',tlast,tcpulast)

end subroutine do_radiation_onestep

!---------------------------------------------------------
!+
!  exclude from the solve the particles with nothing to
!  integrate (already updated to the current time)
!+
!---------------------------------------------------------
subroutine mask_updated_particles(ncompactlocal,ivar,vari,mask)
 integer, intent(in)    :: ncompactlocal,ivar(:,:)
 real,    intent(in)    :: vari(:,:)
 logical, intent(inout) :: mask(:)
 integer :: n

 !$omp do
 do n = 1,ncompactlocal
    if (vari(1,n) <= 0.) mask(ivar(3,n)) = .false.
 enddo
 !$omp enddo

end subroutine mask_updated_particles

!---------------------------------------------------------
!+
!  fill arrays
!+
!---------------------------------------------------------
subroutine fill_arrays(ncompact,ncompactlocal,npart,icompactmax,dt,time,xyzh,vxyzu,ivar,ijvar,rad,radprop,&
                       vari,varij,varij2,EU0)
 use dim,             only:periodic,ind_timesteps,igradomega,igradzeta
 use boundary,        only:mod_boundary
 use part,            only:dust_temp,nucleation,gradh,rho
 use units,           only:get_c_code
 use derivutils,      only:get_grkern_corrected
 use mpiradiation,    only:xyzh_remote,pmass_remote,rho_remote,zetaomega_remote
 integer, intent(in)  :: ncompact,ncompactlocal,icompactmax,npart
 integer, intent(in)  :: ivar(:,:),ijvar(:)
 real,    intent(in)  :: dt,time,xyzh(:,:),vxyzu(:,:),rad(:,:),radprop(:,:)
 real,    intent(inout) :: EU0(:,:)
 real,    intent(out) :: vari(:,:),varij(2,icompactmax),varij2(4,icompactmax)
 integer             :: n,i,j,k,icompact,jh
 real :: pmi,hi,hi21,hi41,rhoi,dx,dy,dz,rij2,rij,rij1,dr,dti,&
         pmj,rhoj,hj,hj21,hj41,v2i,vi,v2j,vj,dWi,dWj,&
         c_code,dWidrlightrhorhom,dWjdrlightrhorhom,&
         xi,yi,zi,zetaomegai,zetaomegaj,grkern_tilde,pmjdWrijrhoi,pmjdWrunix,pmjdWruniy,pmjdWruniz,&
         dust_kappai,dust_cooling,heatingISRi,dust_gas

 c_code = get_c_code()
 !$omp do &
 !$omp private(n,i,j,k,jh,rhoi,icompact,pmi,dti) &
 !$omp private(dx,dy,dz,rij2,rij,rij1,dr,pmj,rhoj,hi,hj,hi21,hj21,hi41,hj41) &
 !$omp private(v2i,vi,v2j,vj,dWi,dWj,zetaomegai,zetaomegaj,grkern_tilde) &
 !$omp private(xi,yi,zi,dWidrlightrhorhom,pmjdWrijrhoi,dWjdrlightrhorhom) &
 !$omp private(pmjdWrunix,pmjdWruniy,pmjdWruniz,dust_kappai,dust_cooling,heatingISRi,dust_gas)

 do n = 1,ncompact
    i = ivar(3,n)
    !--with individual timesteps, each particle is integrated over the time
    !  since its own last update (zero if already updated to this time)
    if (ind_timesteps) then
       dti = time - radprop(itlastrad,i)
    else
       dti = dt
    endif

    if (.true.) then
       pmi = get_pmass(i,.true.)
       xi = xyzh(1,i)
       yi = xyzh(2,i)
       zi = xyzh(3,i)
       hi = xyzh(4,i)
       hi21 = 1./(hi*hi)
       hi41 = hi21*hi21
       rhoi = rho(i)
       zetaomegai = real(gradh(igradzeta,i))*real(gradh(igradomega,i))

       ! Preserve the flux limiter and Eddington factor for masked particles.
       call load_EU0(i,rad,vxyzu,radprop,EU0)
       !
       !--Diffuse ISM: Set dust temperature and opacity
       !
       if (dustRT .and. n<=ncompactlocal) then
          dust_temp(i) = dust_temperature(rad(iradxi,i),vxyzu(4,i),rhoi,dust_kappai,dust_cooling,heatingISRi,dust_gas)
          nucleation(idkappa,i) = dust_kappai
       endif

       do k = 1,ivar(1,n) ! Looping from 1 to nneigh
          icompact = ivar(2,n) + k
          j = ijvar(icompact)
          !dti = dt
          !
          !--Calculate other quantities
          !
          if (j > npart) then
             !--neighbour on another MPI task (its E, U values are in EU0 already)
             jh = j - npart
             dx = xi - xyzh_remote(1,jh)
             dy = yi - xyzh_remote(2,jh)
             dz = zi - xyzh_remote(3,jh)
             hj = xyzh_remote(4,jh)
             pmj = pmass_remote(jh)
             rhoj = rho_remote(jh)
             zetaomegaj = zetaomega_remote(jh)
          else
             dx = xi - xyzh(1,j)
             dy = yi - xyzh(2,j)
             dz = zi - xyzh(3,j)
             hj = xyzh(4,j)
             pmj = get_pmass(j,.true.)
             rhoj = rho(j)
             zetaomegaj = real(gradh(igradzeta,j))*real(gradh(igradomega,j))
             !
             !--Need to make sure that E and U values are loaded for non-active neighbours
             !
             if (ind_timesteps) call load_EU0(j,rad,vxyzu,radprop,EU0)
          endif

          if (periodic) call mod_boundary(dx,dy,dz)
          rij2 = dx*dx + dy*dy + dz*dz + tiny(0.)
          rij = sqrt(rij2)
          rij1 = 1./rij
          dr = rij

          hj21 = 1./(hj*hj)
          hj41 = hj21*hj21

          v2i = rij2*hi21
          vi = rij/hi

          v2j = rij2*hj21
          vj = rij/hj

          ! kernel gradients with the correction for h set from number density
          call get_grkern_corrected(v2i,vi,hi41,zetaomegai,pmj,dWi,grkern_tilde)
          call get_grkern_corrected(v2j,vj,hj41,zetaomegaj,pmi,dWj,grkern_tilde)

          ! Coefficients for p(div(v))/rho term in gas energy equation (e.g. eq 26, Whitehouse & Bate 2004)
          dWidrlightrhorhom = c_code*dWi/dr*pmj/(rhoi*rhoj)
          dWjdrlightrhorhom = c_code*dWj/dr*pmj/(rhoi*rhoj)

          pmjdWrijrhoi = pmj*dWi*rij1/rhoi
          pmjdWrunix = pmjdWrijrhoi*dx
          pmjdWruniy = pmjdWrijrhoi*dy
          pmjdWruniz = pmjdWrijrhoi*dz

          varij(1,icompact) = rhoj
          varij(2,icompact) = 0.5*(dWidrlightrhorhom+dWjdrlightrhorhom)

          varij2(1,icompact) = pmjdWrunix
          varij2(2,icompact) = pmjdWruniy
          varij2(3,icompact) = pmjdWruniz
          varij2(4,icompact) = rhoj
       enddo

       vari(1,n) = dti
       vari(2,n) = rhoi
    endif
 enddo
 !$omp enddo

end subroutine fill_arrays

!---------------------------------------------------------
!+
!  compute radiative flux
!+
!---------------------------------------------------------
subroutine compute_flux(ivar,ijvar,ncompact,npart,icompactmax,varij2,vari,EU0,varinew,radprop,mask)
 use io,              only:error
 use part,            only:dust_temp,nucleation
 use radiation_utils, only:get_rad_R,limit_radiation_flux
 integer, intent(in)    :: ivar(:,:),ijvar(:),ncompact,npart,icompactmax
 real,    intent(in)    :: varij2(4,icompactmax),vari(2,npart)
 logical, intent(in)    :: mask(npart)
 real,    intent(inout) :: radprop(:,:),EU0(:,:)
 real,    intent(out)   :: varinew(3,npart)  ! we use this parallel loop to set varinew to zero
 integer             :: i,j,k,n,icompact
 real                :: rhoi,rhoj,pmjdWrunix,pmjdWruniy,pmjdWruniz,dedx(3),dradenij,rhoiEU0
 real                :: opacity,radRi,EU01i

 !$omp do schedule(dynamic,nchunk)&
 !$omp private(i,j,k,n,dedx,rhoi,rhoj,icompact)&
 !$omp private(pmjdWrunix,pmjdWruniy,pmjdWruniz,dradenij)&
 !$omp private(opacity,radRi,EU01i)

 do n = 1,ncompact
    i = ivar(3,n)
    varinew(1,i) = 0.
    varinew(2,i) = 0.
    if (mask(i)) then
       dedx(1) = 0.
       dedx(2) = 0.
       dedx(3) = 0.

       rhoi = vari(2,n)
       EU01i = EU0(1,i)
       rhoiEU0 = rhoi*EU01i

       do k = 1,ivar(1,n)
          icompact = ivar(2,n) + k
          j = ijvar(icompact)
          pmjdWrunix = varij2(1,icompact)
          pmjdWruniy = varij2(2,icompact)
          pmjdWruniz = varij2(3,icompact)
          rhoj = varij2(4,icompact)

          ! Calculates the gradient of E (where E=rho*e, and e is xi)
          dradenij = rhoj*EU0(1,j) - rhoiEU0
          dedx(1) = dedx(1) + dradenij*pmjdWrunix
          dedx(2) = dedx(2) + dradenij*pmjdWruniy
          dedx(3) = dedx(3) + dradenij*pmjdWruniz
       enddo

       radprop(ifluxx,i) = dedx(1)
       radprop(ifluxy,i) = dedx(2)
       radprop(ifluxz,i) = dedx(3)

       ! Calculate lambda and eddington
       opacity = EU0(4,i)
       if (dustRT) then
          if (dust_temp(i) < Tdust_threshold) opacity = nucleation(idkappa,i)
       endif
       !  if (opacity < 0.) then
       !     ierr = max(ierr,ierr_negative_opacity)
       !     call error(label,'Negative opacity',val=opacity)
       !  endif

       if (limit_radiation_flux) then
          radRi = get_rad_R(rhoi,EU01i,dedx,opacity)
       else
          radRi = 0.
       endif
       EU0(5,i) = (2. + radRi ) / (6. + 3.*radRi + radRi**2)  ! Levermore & Pomraning's flux limiter (e.g. eq 12, Whitehouse & Bate 2004)
       EU0(6,i) = EU0(5,i) + EU0(5,i)**2 * radRi**2  ! e.g., eq 11, Whitehouse & Bate (2004)
    endif
 enddo
 !$omp enddo

end subroutine compute_flux

!---------------------------------------------------------
!+
!  calculate diffusion coefficients
!+
!---------------------------------------------------------
subroutine calc_diffusion_term(ivar,ijvar,varij,ncompact,npart,icompactmax, &
                               vari,EU0,varinew,mask,ierr)
 use io,       only:error
 use part,     only:dust_temp,nucleation
 integer, intent(in)    :: ivar(:,:),ijvar(:),ncompact,npart,icompactmax
 real,    intent(in)    :: vari(:,:),varij(2,icompactmax),EU0(:,:)
 logical, intent(in)    :: mask(npart)
 integer, intent(out)   :: ierr
 real,    intent(inout) :: varinew(3,npart)
 integer              :: n,i,j,k,icompact
 real                 :: rhoi,rhoj,opacityi,opacityj,Ej,bi,bj,b1,dWdrlightrhorhom
 real                 :: diffusion_numerator,diffusion_denominator

 ierr = 0
 !$omp do schedule(dynamic,nchunk)&
 !$omp private(i,j,k,n,rhoi,rhoj,opacityi,opacityj,Ej,bi,bj,b1,diffusion_numerator,diffusion_denominator)&
 !$omp private(dWdrlightrhorhom,icompact)&
 !$omp reduction(max:ierr)
 do n = 1,ncompact
    i = ivar(3,n)
    if (mask(i)) then
       rhoi = vari(2,n)
       opacityi = EU0(4,i)
       bi = EU0(5,i)/(opacityi*rhoi)
       !
       !--NOTE: Needs to do this loop even for boundaryparticles because active
       !     boundary particles will need to contribute to the varinew()
       !     quantities (i.e. diffusion terms) of particle j due to the way that
       !     particle j only finds neighbours inside h_j or non-active particles
       !     inside h_i.  The varinew() quantities of a boundaryparticle are
       !     not used, but its contributions to j are.
       !
       !--Initialising counters to zero for this particle
       !
       diffusion_numerator = 0.
       diffusion_denominator = 0.
       !
       !--All the neighbours loop
       !
       do k = 1,ivar(1,n)
          icompact = ivar(2,n) + k
          j = ijvar(icompact)
          rhoj = varij(1,icompact)
          dWdrlightrhorhom = varij(2,icompact)
          !
          !--Set c*lambda/kappa*rho term (radiative diffusion coefficient) for current quantities
          !
          Ej = EU0(1,j)
          opacityj = EU0(4,j)
          if (dustRT) then
             if (dust_temp(i) < Tdust_threshold) opacityi = nucleation(idkappa,i)
             if (dust_temp(j) < Tdust_threshold) opacityj = nucleation(idkappa,j)
          endif
          !  if ((opacityi <= 0.) .or. (opacityj <= 0.)) then
          !     ierr = max(ierr,ierr_negative_opacity)
          !     call error(label,'Negative or zero opacity',val=min(opacityi,opacityj))
          !  endif
          bj = EU0(5,j)/(opacityj*rhoj)
          !
          !--Choose the 'average' diffusion value.  The (bi+bj) quantity biased in
          !     favour of the particle with the lowest opacity.  The other average
          !     is that original recommended in Cleary & Monaghan for heat diffusion.
          b1 = bi + bj
          !
          !--Diffusion numerator and denominator
          !
          diffusion_numerator = diffusion_numerator - dWdrlightrhorhom*b1*Ej*rhoj
          diffusion_denominator = diffusion_denominator + dWdrlightrhorhom*b1*rhoi
       enddo
       varinew(1,i) = varinew(1,i) + diffusion_numerator
       varinew(2,i) = varinew(2,i) + diffusion_denominator
    endif
 enddo
 !$omp enddo

end subroutine calc_diffusion_term

!---------------------------------------------------------
!+
!  update gas and radiation energy
!+
!---------------------------------------------------------
subroutine update_gas_radiation_energy(ivar,vari,npart,ncompactlocal,&
                                       radprop,rad,origEU,varinew,EU0,&
                                       pdvvisc,dvdx,nucleation,dust_temp,eos_vars,drad,fxyzu, &
                                       mask,store_drad,moresweep,maxerrE2,maxerrU2,omega,dUlast,nslow,damp_oscillations,verify_only)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 use io,      only:fatal,error
 use units,   only:get_radconst_code,get_c_code,unit_density
 use physcon, only:mass_proton_cgs
 use eos,     only:metallicity=>Z_in
 use part,    only:iphase,iamtype,iboundary
 use radiation_utils, only:exchange_radiation_energy
 integer,      intent(in)    :: ivar(:,:),npart,ncompactlocal
 real,         intent(in)    :: vari(:,:),varinew(3,npart),rad(:,:),origEU(:,:)
 real(kind=4), intent(in)    :: pdvvisc(:),dvdx(:,:)
 real,         intent(in)    :: eos_vars(:,:)
 real,         intent(inout) :: drad(:,:),fxyzu(:,:),nucleation(:,:),dust_temp(:)
 real,         intent(inout) :: radprop(:,:),EU0(:,:),omega
 real,         intent(inout) :: dUlast(npart)
 integer,      intent(inout) :: nslow(npart)
 real,         intent(out)   :: maxerrE2,maxerrU2
 logical,      intent(in)    :: store_drad,verify_only
 logical,      intent(out)   :: moresweep,damp_oscillations
 logical,      intent(inout) :: mask(npart)
 integer             :: i,n,ieqtype,ierr,thermal_ierr
 logical             :: moresweep2,skip_quartic,use_temperature_solve
 real                :: dti,rhoi,diffusion_numerator,diffusion_denominator,gradEi2,gradvPi,rpdiag,rpall
 real                :: radpresdenom,stellarradiation,gas_temp,xnH2,betaval,gammaval,tfour,betaval_d,chival
 real                :: gas_dust_val,dust_tempi,dust_kappai,a_code,c_code,dustgammaval,gas_dust_cooling
 real                :: cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term,e_planetesimali
 real                :: u4term,u1term,u0term,pcoleni,dust_cooling,heatingISRi,dust_gas
 real                :: pres_numerator,pres_denominator,mui,U1i,E1i,Tgas,dUcomb,dEcomb
 real                :: residualE,residualU,maxerrU2old,Tgas4,Trad4,ck,ack
 real                :: Ei,Ui,cvi,opacityi,eddi
 real                :: maxerrE2i,maxerrU2i,dUi
 real                :: A,B,Usource,Esource,thermal_error,energy_error,Tnew

 a_code = get_radconst_code()
 c_code = get_c_code()
 use_temperature_solve = cv_type==20 .and. .not.dustRT
 !--reset by one thread, so that a late thread cannot clear a failure flagged by another
 !$omp single
 moresweep = .false.
 maxerrE2 = 0.
 maxerrU2 = 0.
 damp_oscillations = .false.
 !$omp end single

 !$omp do schedule(dynamic,nchunk)&
 !$omp private(i,n,rhoi,dti,diffusion_numerator,diffusion_denominator,U1i,skip_quartic,Tgas,E1i,dUcomb,dEcomb) &
 !$omp private(gradEi2,gradvPi,rpdiag,rpall,radpresdenom,stellarradiation,dust_tempi,dust_kappai,xnH2) &
 !$omp private(dust_cooling,heatingISRi,dust_gas,gas_dust_val,dustgammaval,gas_dust_cooling,cosmic_ray) &
 !$omp private(cooling_line,photoelectric,h2form,dust_heating,dust_term,betaval,chival,gammaval,betaval_d,tfour) &
 !$omp private(e_planetesimali,u4term,u1term,u0term,pcoleni,pres_numerator,pres_denominator,moresweep2,mui,ierr) &
 !$omp private(residualE,residualU,maxerrU2old,gas_temp,ieqtype,unit_density,Tgas4,Trad4,ck,ack) &
 !$omp private(maxerrE2i,maxerrU2i,dUi) &
 !$omp private(A,B,Usource,Esource,thermal_error,energy_error,Tnew,thermal_ierr) &
 !$omp reduction(max:maxerrE2,maxerrU2) reduction(.or.:damp_oscillations)
 main_loop: do n = 1,ncompactlocal
    i = ivar(3,n)

    if (use_temperature_solve .and. iamtype(iphase(i))==iboundary) then
       mask(i) = .false.
       cycle main_loop
    endif
    if (mask(i)) then
       dti = vari(1,n)
       rhoi = vari(2,n)
       diffusion_numerator = varinew(1,i)
       diffusion_denominator = varinew(2,i)
       pres_numerator = pdvvisc(i)/get_pmass(i,.true.) ! in phantom pdvvisc->luminosity which is m*du/dt not du/dt
       pres_denominator = 0.
       Ei = EU0(1,i)
       Ui = EU0(2,i)
       cvi = EU0(3,i)
       opacityi = EU0(4,i)
       eddi = EU0(6,i)
       !
       !--Radiation pressure...
       !
       gradEi2 = dot_product(radprop(ifluxx:ifluxz,i),radprop(ifluxx:ifluxz,i))

       if (gradEi2 < tiny(0.)) then
          gradvPi = 0.
       else
          rpdiag = 0.5*(1.-eddi)  ! Diagonal component of Eddington tensor (eq 10, Whitehouse & Bate 2004)
          rpall = 0.5*(3.*eddi-1.)/gradEi2  ! n,n-component of Eddington tensor, where n is the direction of grad(E) (or -ve flux)
          gradvPi = (((rpdiag+rpall*radprop(ifluxx,i)**2)*dvdx(1,i))+ &
                    ((rpall*radprop(ifluxx,i)*radprop(ifluxy,i))*dvdx(2,i))+ &
                    ((rpall*radprop(ifluxx,i)*radprop(ifluxz,i))*dvdx(3,i))+ &
                    ((rpall*radprop(ifluxy,i)*radprop(ifluxx,i))*dvdx(4,i))+ &
                    ((rpdiag+rpall*radprop(ifluxy,i)**2)*dvdx(5,i))+ &
                    ((rpall*radprop(ifluxy,i)*radprop(ifluxz,i))*dvdx(6,i))+ &
                    ((rpall*radprop(ifluxz,i)*radprop(ifluxx,i))*dvdx(7,i))+ &
                    ((rpall*radprop(ifluxz,i)*radprop(ifluxy,i))*dvdx(8,i))+ &
                    ((rpdiag+rpall*radprop(ifluxz,i)**2)*dvdx(9,i)))  ! e.g. eq 23, Whitehouse & Bate (2004)
       endif

       radpresdenom = gradvPi * Ei

       stellarradiation = 0. ! set to zero
       e_planetesimali = 0.
       pcoleni = 0. ! specific collision energy from planetesimals
       !
       !--For idustRT>0, replace the gas-dust coupling term in the u equation
       !     by the dust-radiation term, but keep the T_d rather than T_g
       !
       if (dustRT) then
          radprop(ikappa,i) = get_kappa(iopacity_type,Ui,cvi,rhoi)
          dust_tempi = dust_temperature(rad(iradxi,i),Ui,rhoi,dust_kappai,dust_cooling,heatingISRi,dust_gas)
          gas_temp = Ui/cvi
          mui = eos_vars(imu,i)
          xnH2 = rhoi*unit_density/(mui*mass_proton_cgs)  ! Mike: Check units
       endif

       skip_quartic = .false.
       if (dustRT .and. &
           ( abs(dust_tempi-(rhoi*EU0(1,i)/a_code)**0.25) > 1. .and. xnH2 < 1.e11/metallicity) ) then
          !--For low densities and temperatures, use the form of the equations that
          !     includes the gas-dust coupling term.  Also explicitly set the gas
          !     opacity to zero (i.e. betaval=gammaval=tfour=0).  This works well
          !     until the gas-dust coupling term gets very large, where upon the
          !     convergence fails because even a small difference (<1 K) in the
          !     gas and dust temperatures results in a large term.  The gas-dust
          !     coupling term potentially becomes large for high densities, but
          !     a density criterion alone is not sufficient.  What we really want
          !     to see is that the matter is well coupled with the radiation field
          !     already.  So if we have high densities AND the difference between
          !     the temperatures of the dust and local radiation field is small
          !     (<1 K), then we abandon the gas-dust coupling term.
          !
          call set_heating_cooling_low_rhoT(i,EU0(1,i),EU0(2,i),origEU(1,i),origEU(2,i),&
                                            EU0(3,i),dti,diffusion_denominator,pres_numerator,radpresdenom,&
                                            rhoi,xnH2,heatingISRi,e_planetesimali,metallicity,gas_temp,ieqtype,&
                                            betaval,betaval_d,gammaval,chival,tfour,dust_tempi,gas_dust_val,&
                                            dustgammaval,gas_dust_cooling,cosmic_ray,cooling_line,photoelectric,&
                                            h2form,dust_heating,dust_term,skip_quartic,U1i,ierr)
          if (ierr > 0) then
             !$omp critical (moresweepset)
             moresweep = .true.
             !$omp end critical (moresweepset)
             cycle main_loop
          endif

       elseif (dustRT) then
          !--Replaces the gas-dust coupling term in the u equation by the dust-radiation
          !     term and assumes that T_g=T_d so that the dust-radiation term is
          !     actually the gas-radiation term (i.e. uses kappa from opacity tables
          !     which is based on the gas temperature, and uses (u/cv) rather than T_d.)
          call set_heating_cooling(i,EU0(2,i),radprop(icv,i),rhoi,mui,heatingISRi,metallicity,ieqtype,dust_tempi,&
                                   gas_dust_val,dustgammaval,gas_dust_cooling,&
                                   cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term)

       else
          !--Else, this is the original version of radiative transfer
          !     (Whitehouse & Bate 2006), which does not include the
          !     diffuse ISM model of Bate (2015).
          call turn_heating_cooling_off(ieqtype,dust_tempi,gas_dust_val,dustgammaval,gas_dust_cooling,&
                                        cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term)
       endif
       !
       !--Now solve those equations... (these are eqns 22 in Whitehouse, Bate & Monaghan 2005)
       !
       Tgas = Ui/cvi
       Tgas4 = Tgas**4
       Trad4 = rhoi*Ei/a_code
       ck  = c_code*opacityi
       ! Disable matter-radiation exchange without changing the diffusion opacity.
       if (.not.exchange_radiation_energy) ck = 0.
       ack = a_code*ck

       if (use_temperature_solve) then
          betaval = ck*rhoi*dti
          tfour = ack*(Trad4-Tgas4)
          A = 1.-dti*(diffusion_denominator-gradvPi)
          B = 1.-dti*pres_denominator
          Usource = origEU(2,i)+dti*pres_numerator
          Esource = origEU(1,i)+dti*diffusion_numerator+stellarradiation
          call solve_thermal_temperature(i,rhoi,Tgas,A,B,Usource,Esource,betaval,dti*ack,U1i,E1i,Tnew,thermal_ierr)
          if (thermal_ierr/=0) then
             maxerrE2 = huge(1.)
             maxerrU2 = huge(1.)
             !$omp critical (moresweepset)
             if (.not.moresweep) then
                call error(label,'EOS temperature solve failed for particle',i)
                print *, 'rho,T,dt,A,B,Usource,Esource,kappa:',rhoi,Tgas,dti,A,B,Usource,Esource,opacityi
             endif
             moresweep = .true.
             !$omp end critical (moresweepset)
             cycle main_loop
          endif
          ! Independent residuals of the current iterate, before relaxation:
          ! the Schur equation and the summed energy balance. Scaling the
          ! Schur equation avoids subtracting large stiff exchange rates.
          thermal_error = abs(B*Ui-Usource-(betaval/(A+betaval))*Esource &
                              +(A/(A+betaval))*dti*ack*Tgas4) &
                          /max(abs(B*Ui),abs(Usource),abs((betaval/(A+betaval))*Esource),tiny(1.))
          energy_error = abs((B*Ui-Usource)+(A*Ei-Esource)) &
                         /max(abs(Ui)+abs(Ei),abs(origEU(2,i))+abs(origEU(1,i)), &
                              abs(dti*pres_numerator),tiny(1.))
       else
          betaval  = ck*rhoi*dti
          chival   = dti*(diffusion_denominator-radpresdenom/Ei)-betaval
          gammaval = ack/cvi**4
          tfour    = ack*(Trad4 - Tgas4)
          u4term   = gammaval*dti*(dti*(diffusion_denominator-radpresdenom/Ei) - 1.)
          u1term   = (chival-1.)*(1.-dti*pres_denominator + dti*gas_dust_val/cvi) &
                      - betaval*dti*gas_dust_val/cvi
          u0term   = betaval*(origEU(1,i) - dti*gas_dust_val*dust_tempi + dti*dust_heating) + &
                     (chival-1.)*(-origEU(2,i) - dti*pres_numerator - dti*e_planetesimali &
                     - dti*gas_dust_val*dust_tempi - dti*cosmic_ray + dti*cooling_line - dti*photoelectric &
                     - dti*h2form + dti*dust_term) + dti*diffusion_numerator*betaval &
                     + stellarradiation*betaval - (chival-1.)*pcoleni

          if ((u1term > 0. .and. u0term > 0. .or. u1term < 0. .and. u0term < 0.) .or. ieee_is_nan(u0term)) then
             !$omp critical(quart)
             print *,"ngs ",u4term,u1term,u0term,betaval,chival,gammaval
             print *,"    ",EU0(4,i),rhoi,dti
             print *,"    ",diffusion_denominator,diffusion_numerator
             print *,"    ",pres_denominator,pres_numerator !,uradconst
             print *,"    ",radpresdenom,Ei,Ui
             print *,"    ",c_code,origEU(1,i),origEU(2,i)
             !$omp end critical(quart)
             !$omp critical (moresweepset)
             moresweep = .true.
             !$omp end critical (moresweepset)
             cycle main_loop
          endif

          if (.not.skip_quartic .and. u4term==0.) then
             ! Without exchange the gas equation is linear; normalising the
             ! quartic by u4term would divide by zero.
             U1i = -u0term/u1term
             U1i = (1.-omega)*EU0(2,i) + omega*U1i
             skip_quartic = .true.
          endif
          if (.not. skip_quartic) then
             u1term = u1term/u4term
             u0term = u0term/u4term
             moresweep2 = .false.
             call solve_quartic(u1term,u0term,Ui,U1i,moresweep2,ierr)  ! U1i is the quartic solution
             U1i = (1.-omega)*EU0(2,i) + omega*U1i  ! successive over-relaxation
             if (ierr /= 0) then
                print*,'Error in solve_quartic'
                print*,'i=',i,'u1term=',u1term,'u0term=',u0term,'EU0(2,i)=',Ui,'U1i=',U1i,'moresweep=',moresweep
                print*,"info: ",Tgas
                print*,"info2: ",u0term,u1term,u4term,gammaval,opacityi,cvi
                print*,"info3: ",chival,betaval,dti,rhoi
                print*,"info4: ",pres_denominator,origEU(1,i),pres_numerator
                print*,"info5: ",diffusion_numerator,stellarradiation,diffusion_denominator
                print*,"info6: ",radpresdenom,Ei
                print*,"Tgas: ",Tgas," Trad:",Trad4**0.25,' ack*(Tgas^4 - Trad^4): ',tfour

                call fatal('solve_quartic','Fail to solve')
             endif

             if (moresweep2) then
                !$omp critical (moresweepset)
                moresweep = .true.
                print*,"info: ",Tgas
                print*,"info2: ",u0term,u1term,u4term,gammaval,opacityi,cvi
                print*,"info3: ",chival,betaval,dti
                print*,"info4: ",pres_denominator,origeu(1,i),pres_numerator
                print*,"info5: ",diffusion_numerator,stellarradiation,diffusion_denominator
                print*,"info6: ",radpresdenom,Ei
                print*,"info7: ",cosmic_ray,heatingisri
                print*,"info8: ",cooling_line,photoelectric,h2form
                !$omp end critical (moresweepset)
                cycle main_loop
             endif
          endif

          E1i = (origEU(1,i) + dti*diffusion_numerator &
                             + gammaval*dti*U1i**4 &
                             + dustgammaval*dti &
                             + dti*gas_dust_val*(U1i/cvi - dust_tempi) &
                             + dti*dust_heating &
                             + stellarradiation)/(1.-chival)
       endif
       dUcomb = pres_numerator + pres_denominator*Ui + tfour &
              - gas_dust_cooling + cosmic_ray - cooling_line &
              + photoelectric + h2form + e_planetesimali + pcoleni
       dEcomb = diffusion_numerator + diffusion_denominator * Ei &
                - tfour - radpresdenom + stellarradiation + dust_heating + gas_dust_cooling
       !
       !--Tests for negativity
       !
       if (U1i <= 0.) then
          !$omp critical (moresweepset)
          print*, "radiation_implicit: u has gone negative ",i,u1term,u0term,u4term,Ui,U1i,moresweep,ierr
          moresweep=.true.
          print*, "radiation_implicit: u has gone negative ",i,U1i
          print*,'Error in solve_quartic'
          print*,'i=',i,'u1term=',u1term,'u0term=',u0term,'EU0(2,i)=',Ui,'U1i=',U1i,'moresweep=',moresweep
          print*,"info: ",Tgas
          print*,"info2: ",u0term,u1term,u4term,gammaval,opacityi,cvi
          print*,"info3: ",chival,betaval,dti
          print*,"info4: ",pres_denominator,origEU(1,i),pres_numerator
          print*,"info5: ",diffusion_numerator,stellarradiation,diffusion_denominator
          print*,"info6: ",radpresdenom,Ei
          !$omp end critical (moresweepset)
       endif
       if (E1i<0. .or. (E1i==0. .and. .not.use_temperature_solve)) then
          !$omp critical (moresweepset)
          moresweep=.true.
          call error(label,'e has gone negative',i)
          !$omp end critical (moresweepset)
       endif
       !
       ! And the error is...
       !
       if (use_temperature_solve) then
          maxerrE2i = abs(Ei-E1i)/max(abs(E1i),tiny(1.))
          residualE = 0.
       elseif (Tgas >= 0.) then
          maxerrE2i = abs((Ei - E1i)/E1i)
          residualE = 0.
       else
          maxerrE2i = abs((origEU(1,i) + (dEcomb)*dti - E1i)/E1i)
          residualE = origEU(1,i) + (dEcomb)*dti - E1i
       endif
       if (use_temperature_solve) maxerrE2i = max(maxerrE2i,energy_error)
       maxerrE2 = max(maxerrE2, maxerrE2i)

       if (Tgas >= 2000.) then
          maxerrU2i = abs((Ui - U1i)/U1i)
          residualU = 0.
       else
          maxerrU2old = maxerrU2
          maxerrU2i = abs((origEU(2,i)+(dUcomb)* dti - U1i)/U1i)
          residualU = origEU(2,i)+(dUcomb)*dti - U1i
       endif
       if (use_temperature_solve) maxerrU2i = max(abs((Ui-U1i)/U1i),thermal_error)
       maxerrU2 = max(maxerrU2, maxerrU2i)
       if (verify_only) cycle main_loop
       ! Require three slow sign reversals of an unconverged gas update.
       dUi = (U1i-Ui)/U1i
       if (abs(dUi) > tol_rad .and. dUi*dUlast(i) < 0. .and. abs(dUi) >= max_contraction*abs(dUlast(i))) then
          nslow(i) = nslow(i) + 1
       else
          nslow(i) = 0
       endif
       damp_oscillations = damp_oscillations .or. nslow(i) >= 3
       dUlast(i) = dUi
       !
       ! Record convergence of individual particles
       !
       if ((maxerrE2i < tol_rad .and. maxerrU2i < tol_rad) .or. (iamtype(iphase(i))==iboundary)) then
          mask(i) = .false.
       else
          mask(i) = .true.
       endif
       !
       !--Use half radiation corrections from the first sweep. Errors above use the full proposal.
       if (mask(i)) then
          if (use_temperature_solve) then
             U1i = Ui+omega*(U1i-Ui)
          endif
          E1i = 0.5*(Ei + E1i)
       endif
       !
       !--Copy values
       !
       if (.not. iamtype(iphase(i))==iboundary) then
          EU0(1,i) = E1i
          EU0(2,i) = U1i
          if (use_temperature_solve .and. (omega==1. .or. .not.mask(i))) then
             EU0(3,i) = U1i/Tnew
          elseif (cv_type==20) then
             EU0(3,i) = get_cv_particle(i,rhoi,U1i,temperature_guess=Ui/cvi)
          else
             EU0(3,i) = get_cv_particle(i,rhoi,U1i)
          endif
          EU0(4,i) = get_kappa(iopacity_type,U1i,EU0(3,i),rhoi)
       endif

       if (store_drad) then  ! use this for testing
          drad(iradxi,i) = (E1i - origEU(1,i))/dti  ! dxi/dt
          fxyzu(4,i) = (U1i - origEU(2,i))/dti      ! du/dt
       endif

       if (dustRT) then
          dust_temp(i) = dust_temperature(rad(iradxi,i),U1i,rhoi,dust_kappai,&
                                          dust_cooling,heatingISRi,dust_gas)
          nucleation(idkappa,i) = dust_kappai
       endif
    endif
 enddo main_loop
!$omp enddo

end subroutine update_gas_radiation_energy

!---------------------------------------------------------
!+
!  set heating and cooling for low-density,
!  low-temperature regime
!+
!---------------------------------------------------------
subroutine set_heating_cooling_low_rhoT(i,eradi,ugasi,orig_eradi,orig_ugasi,cvi,dti,&
           diffusion_denominator,pres_numerator,radpresdenom,rhoi,xnH2,heatingISRi,&
           e_planetesimali,metallicity,gas_temp,ieqtype,betaval,betaval_d,gammaval,&
           chival,tfour,dust_tempi,gas_dust_val,dustgammaval,gas_dust_cooling,&
           cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term,skip_quartic,U1i,ierr)
 use units,   only:unit_pressure,unit_ergg,utime
 use physcon, only:eV
 use eos,     only:get_u_from_rhoT,ieos
 integer, intent(in)    :: i
 real,    intent(in)    :: eradi,ugasi,orig_eradi,orig_ugasi,xnH2,metallicity,gas_temp,rhoi
 real,    intent(in)    :: heatingISRi,dti,diffusion_denominator,radpresdenom,pres_numerator,e_planetesimali
 real,    intent(inout) :: cvi
 logical, intent(out)   :: skip_quartic
 integer, intent(out)   :: ieqtype,ierr
 real,    intent(inout) :: dust_tempi
 real,    intent(out)   :: betaval,betaval_d,gammaval,tfour,gas_dust_val,dustgammaval,chival,&
                         gas_dust_cooling,cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term,U1i
 integer              :: itry,iterationloop
 real                 :: u_found,t_found,t_orig,u_last,t_last,t_plus,u_plus
 real                 :: tdiff,cooling_line1,cooling_line2,dline_du,h2form1,h2form2,dh2form_dt
 real                 :: photoelectric1,photoelectric2,dphoto_du,func,derivative,func_old,gas_dust_dustT,cv1,h2fraci

 skip_quartic = .false.
 ierr = 0
 U1i = 0.
 ieqtype = 3
 gammaval = 0.
 tfour = 0.
 betaval = 0.
 betaval_d = 0.
 chival = dti*(diffusion_denominator - radpresdenom/eradi) -betaval - betaval_d  ! eradi = EU0(1,i)
 gas_dust_val = 0.
 gas_dust_val = gas_dust_collisional_term(xnH2,metallicity,gas_temp) / rhoi / unit_pressure*utime
 !
 !--Implement crude effect of dust sublimation on gas-dust thermal coupling
 !
 if (gas_temp > 1000.) gas_dust_val = max(gas_dust_val*(1500.-gas_temp)/500., 0.)
 gas_dust_cooling = gas_dust_val*(gas_temp - dust_tempi)
 gas_dust_dustT = gas_dust_val*dust_tempi
 cosmic_ray = cosmic_ray_heating(xnH2) / rhoi / unit_pressure*utime
 !
 !--This adds the dust heating term into the equations.
 !
 dust_heating = heatingISRi/unit_ergg*utime
 cooling_line = cooling_line_rate(i,gas_temp,xnH2,metallicity) / rhoi / unit_pressure*utime
 !
 !--H_2 formation heating
 !
 if (H2formation_heating) then
    h2form = h2_formation(h2fraci,gas_temp,dust_tempi,xnH2,metallicity)*4.48*eV / rhoi / unit_pressure*utime
    !
    !--Potentially add heating from UV destruction and pumping of H_2
    !     (see Bate 2015) for effect of this.
    !
    !     &                 + h2_destruction(i,xnH2,.FALSE.) *
    !     &            (0.4 + 2.0/(1.0+criticaln(i,gas_temp)/(2.0*xnH2)))*
    !     &                 eleccharge/rhoi/uergcc*utime
 else
    h2form = 0.
 endif
 dustgammaval = 0.
 dust_term = 0.
 photoelectric = photoelectric_heating(i,gas_temp,xnH2,metallicity) / rhoi / unit_pressure*utime

 !--In the low-density regime, the line cooling term (and sometimes
 !     other terms) can be very large, so need to solve for U1i using
 !     Newton-Raphson so that it doesn't go negative
 if (.true.) then
    try_loop: do itry = 1,2
       u_found = ugasi  ! ugasi = EU0(2,i)
       t_found = ugasi/get_cv_particle(i,rhoi,u_found,temperature_guess=gas_temp)
       t_orig = t_found
       do iterationloop = 1,100
          u_last = u_found
          t_last = t_found

          u_found = get_u_from_rhoT(rhoi,t_found,ieos)
          cv1 = get_cv_particle(i,rhoi,u_found,temperature_guess=t_last)
          t_found = u_found/cv1
          !
          !--For calculating numerical derivative with gas temperature,
          !     set t_plus to be 1 K higher, or 1% higher if temperature is small
          !
          if (t_found > 10.) then
             t_plus = t_found + 1.
          else
             t_plus = t_found * 1.01
          endif
          tdiff = t_plus - t_found
          u_plus = get_u_from_rhoT(rhoi,t_plus,ieos)
          !--Molecular line cooling.  NOTE that because cooling_line_rate() sets the
          !     abundances of carbon (in the chemistry() array) it it important that
          !     the t_found call is done after the t_plus call otherwise the carbon
          !     abundance that is stored in the chemistry() array is produced using
          !     the wrong temperature!
          cooling_line2 = cooling_line_rate(i,t_plus,xnH2,metallicity)/rhoi/unit_pressure*utime
          cooling_line1 = cooling_line_rate(i,t_found,xnH2,metallicity)/rhoi/unit_pressure*utime

          dline_du = (cooling_line2-cooling_line1)/tdiff
          !
          !--H_2 formation heating
          !
          if (H2formation_heating) then
             h2form1 = h2_formation(h2fraci,t_found,dust_tempi,xnH2,metallicity) * 4.48*eV/rhoi/unit_pressure*utime
             !
             !--Potentially add heating from UV destruction and pumping of H_2
             !     (see Bate 2015) for effect of this.
             !
             !     &                          + h2_destruction(i,xnH2,.FALSE.) *
             !     &               (0.4 + 2.0/(1.0+criticaln(i,t_found)/(2.0*xnH2)))*
             !     &                          eleccharge/rhoi/uergcc*utime
             h2form2 = h2_formation(h2fraci,t_plus,dust_tempi,xnH2,metallicity) * 4.48*eV/rhoi/unit_pressure*utime
             !
             !--Potentially add heating from UV destruction and pumping of H_2
             !     (see Bate 2015) for effect of this.
             !
             !     &                          + h2_destruction(i,xnH2,.FALSE.) *
             !     &               (0.4 + 2.0/(1.0+criticaln(i,t_plus)/(2.0*xnH2)))*
             !     &                          eleccharge/rhoi/uergcc*utime
             dh2form_dt = (h2form2-h2form1)/tdiff
          else
             h2form1 = 0.
             h2form2 = 0.
             dh2form_dt = 0.
          endif
          !
          !--Photoelectric heating
          !
          photoelectric1 = photoelectric_heating(i,t_found,xnH2,metallicity)/rhoi/unit_pressure*utime
          photoelectric2 = photoelectric_heating(i,t_plus,xnH2,metallicity)/rhoi/unit_pressure*utime
          dphoto_du = (photoelectric2-photoelectric1)/tdiff
          !
          !--Now perform Newton-Raphson iteration
          !
          func = u_found + dti*gas_dust_val*(u_found/cv1 - dust_tempi) - orig_ugasi - dti*pres_numerator &  ! orig_ugasi = origEU(2,i)
                           - dti*e_planetesimali - dti*cosmic_ray + dti*cooling_line1 - dti*photoelectric1 &
                           + dti*dust_term - dti*h2form1

          derivative = (u_plus - u_found)/tdiff + dti*gas_dust_val + dti*dline_du - dti*dphoto_du - dti*dh2form_dt
          !
          !--If failed, do it again, but this time print out diagnostics
          !
          if (itry == 2) then
!$omp critical(nrprint)
             print*,'N-R',iterationloop,i,t_orig,rhoi
             print*,'t_f,t_p',t_found,t_plus
             print*,'u_f,u_l,u_p',u_found,u_last,u_plus,cv1
             print*,dti*gas_dust_val*(u_found/cv1 - dust_tempi),orig_ugasi,-dti*cosmic_ray, & ! orig_ugasi = origEU(2,i)
                    dti*cooling_line1,-dti*photoelectric1,dust_tempi,-dti*pres_numerator,dust_term,func,derivative
             print*,u_plus,u_found,tdiff,(u_plus - u_found)/tdiff,dti*gas_dust_val,dti*dline_du, &
                    -dti*dphoto_du,photoelectric2,photoelectric1
!$omp end critical(nrprint)
          endif
          !
          !--Limit the change to be no larger than a certain fraction each iteration
          !
          func_old = func
          if (func/derivative / t_found > 0.3) then
             func = 0.3*derivative * t_found
          elseif (func/derivative / t_found < -0.3) then
             func = -0.3*derivative * t_found
          endif
          t_found = t_found - func/derivative

          if (t_found < 1.) t_found = 1.

          u_found = get_u_from_rhoT(rhoi,t_found,ieos)
          !
          !--Test for success
          !
          if (abs((t_found - t_last)/t_orig) < 1.e-3) then
             U1i = get_u_from_rhoT(rhoi,t_found,ieos)
             cvi = cv1
             photoelectric = photoelectric1
             cooling_line = cooling_line1
             h2form = h2form1
             skip_quartic = .true.
             return
          endif
       enddo
!$omp critical(quart)
       print *,"N-R failed for ieqtype=3, try again"
       !  print *,"ngs ",u4term,u1term,u0term,betaval,chival,gammaval
       !  print *,"    ",rhoi,dti
       !  print *,"    ",diffusion_denominator,diffusion_numerator
       !  print *,"    ",pres_denominator,pres_numerator,uradconst
       !  print *,"    ",radpresdenom,eradi,egasi,cvi
       print *,"    ",orig_eradi,orig_ugasi
       !  print *,"    ",dti*gas_dust_val*dust_tempi
       !  print *,"    ",dti*dust_heating,dti*gas_dust_val*dust_tempi
       !  print *,"    ",dti*cosmic_ray,dti*cooling_line
       !  print *,"    ",dti*photoelectric,dti*dust_term
       !  print *,"    ",ieqtype,u_found,u_last,u_plus,cv1
       !  print *,"    ",cooling_line1,cooling_line2,dline_du,func
       !  print *,"    ",derivative,h2form1,h2form2,dh2form_dt
!$omp end critical(quart)
       if (itry == 2) ierr = 1  ! if itry=1, try again, otherwise quit
    enddo try_loop
 endif  !-turn on/off n-r solve

end subroutine set_heating_cooling_low_rhoT

!---------------------------------------------------------
!+
!  set heating and cooling for high-density,
!  high-temperature regime
!+
!---------------------------------------------------------
subroutine set_heating_cooling(i,ugasi,cvi,rhoi,mui,heatingISRi,metallicity,ieqtype, &
           dust_tempi,gas_dust_val,dustgammaval,gas_dust_cooling, &
           cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term)
 use units, only:unit_ergg,utime,unit_pressure,unit_density
 use physcon, only:eV,mass_proton_cgs
 integer, intent(in)    :: i
 real,    intent(in)    :: ugasi,rhoi,cvi,heatingISRi,metallicity,mui
 integer, intent(out)   :: ieqtype
 real,    intent(inout) :: dust_tempi
 real,    intent(out)   :: gas_dust_val,dustgammaval,gas_dust_cooling,cosmic_ray,cooling_line,&
                         photoelectric,h2form,dust_heating,dust_term
 real                 :: gas_temp,xnH2,h2fraci

 ieqtype = 2
 gas_temp = ugasi/cvi
 xnH2 = rhoi*unit_density/(mui*mass_proton_cgs)
 !--Use existing values of betaval, gammaval, chival, tfour
 !     because the values from getkappa include both
 !     the gas and dust opacities already.
 gas_dust_val = 0.
 dustgammaval = 0.
 gas_dust_cooling = 0.
 dust_heating = 0.
 dust_term = 0.

 cosmic_ray = cosmic_ray_heating(xnH2) / rhoi / unit_pressure*utime

 !--This adds the dust heating term into the equations.  However, because the
 !     above assumption is that T_g=T_d, this makes the low-density gas
 !     as hot as the dust whereas in fact it should be a lot cooler.
 cosmic_ray = cosmic_ray + heatingISRi/unit_ergg*utime
 cooling_line = cooling_line_rate(i,gas_temp,xnH2,metallicity) / rhoi / unit_pressure*utime
 !
 !--H_2 formation heating
 !
 if (H2formation_heating) then
    h2form = h2_formation(h2fraci,gas_temp,dust_tempi,xnH2,metallicity)*4.48*eV / rhoi / unit_pressure*utime
    !
    !--Potentially add heating from UV destruction and pumping of H_2
    !     (see Bate 2015) for effect of this.
    !c
    !c     &                 + h2_destruction(i,xnH2,.FALSE.) *
    !c     &              (0.4 + 2.0/(1.0+criticaln(i,gas_temp)/(2.0*xnH2)))*
    !c     &                 eleccharge/rhoi/uergcc*utime
 else
    h2form = 0.
 endif

 photoelectric = photoelectric_heating(i,gas_temp,xnH2,metallicity) / rhoi / unit_pressure*utime

end subroutine set_heating_cooling

!---------------------------------------------------------
!+
!  turn off heating and cooling
!+
!---------------------------------------------------------
subroutine turn_heating_cooling_off(ieqtype,dust_tempi,gas_dust_val,dustgammaval,gas_dust_cooling,&
                                    cosmic_ray,cooling_line,photoelectric,h2form,dust_heating,dust_term)
 integer, intent(out) :: ieqtype
 real,    intent(out) :: dust_tempi,gas_dust_val,dustgammaval,gas_dust_cooling,cosmic_ray,cooling_line,&
                         photoelectric,h2form,dust_heating,dust_term

 ieqtype = 0

 dust_tempi = 0.
 gas_dust_val = 0.
 dustgammaval = 0.
 gas_dust_cooling = 0.

 cosmic_ray = 0.
 cooling_line = 0.
 photoelectric = 0.
 h2form = 0.

 dust_heating = 0.
 dust_term = 0.

end subroutine turn_heating_cooling_off

!---------------------------------------------------------
!+
!  store results of radiation implicit solve into arrays
!+
!---------------------------------------------------------
subroutine store_radiation_results(ncompactlocal,npart,ivar,EU0,rad,radprop,vxyzu,time)
 integer, intent(in)  :: ncompactlocal,npart,ivar(:,:)
 real,    intent(in)  :: EU0(:,:),time
 real,    intent(out) :: rad(:,:),radprop(:,:),vxyzu(:,:)
 integer :: i,n

 !$omp parallel do default(none) &
 !$omp shared(ncompactlocal,ivar,vxyzu,EU0,rad,radprop,time) &
 !$omp private(n,i)
 do n = 1,ncompactlocal
    i = ivar(3,n)
    rad(iradxi,i) = EU0(1,i)
    vxyzu(4,i) = EU0(2,i)
    radprop(icv,i) = EU0(3,i)
    radprop(ikappa,i) = EU0(4,i)
    radprop(ilambda,i) = EU0(5,i)
    radprop(iedd,i) = EU0(6,i)
    radprop(itlastrad,i) = time
 enddo
!$omp end parallel do

end subroutine store_radiation_results

!---------------------------------------------------------
!+
!  dummy function for dust temperature
!+
!---------------------------------------------------------
real function dust_temperature(xi,u,rho,dust_kappa,dust_cooling,heatingISR,dust_gas)
 real, intent(in)  :: xi,u,rho
 real, intent(out) :: dust_kappa,dust_cooling,heatingISR,dust_gas

 dust_temperature = 0.
 dust_cooling = 0.
 heatingISR = 0.
 dust_gas = 0.
 dust_kappa = 0.

end function dust_temperature

!---------------------------------------------------------
!+
!  Following Goldsmith et al. (2001), we set the cosmic ray heating rate to be
!  Gamma_cr = 1.0E-27 * n_H2  in erg/cm^3/s.
!+
!---------------------------------------------------------
real function cosmic_ray_heating(xnH2)
 real, intent(in) :: xnH2
 if (use_cosmic_ray_heating) then
    cosmic_ray_heating = 1.e-27*xnH2
 else
    cosmic_ray_heating = 0.
 endif
end function cosmic_ray_heating

real function cooling_line_rate(ipart,gas_temp,xnH2,metallicity)
 integer, intent(in) :: ipart
 real,    intent(in) :: gas_temp,xnH2,metallicity

 cooling_line_rate = 0.

end function cooling_line_rate

!---------------------------------------------------------
!+
!  Based on Glover et al. 2010 (rate 165 in appendix)
!+
!---------------------------------------------------------
real function h2_formation(h2fraci,gas_temp,dust_temp,xnH2,metallicity)
 real, intent(in) :: h2fraci,gas_temp,dust_temp,xnH2,metallicity
 real             :: grain_formation_rate,G0,fA,fB,xnH

 !--nH is twice nH2, where nH is actually the number density of protons from
 !     hydrogen (i.e. it does not depend on the fractions of H and H_2 )
 xnH = 2.*xnH2
 G0 = 1.
 !
 !--Partial rate from Glover et al. 2010 (rate 165 in appendix)
 !
 if (dust_temp > 20.) then
    fA = 1./(1. + 1.e4*exp(-600./dust_temp))
 else
    fA = 1.
 endif
 fB = 1/(1 + 0.04*sqrt(gas_temp + dust_temp) + 0.002*gas_temp + 8e-6*gas_temp**2)
 grain_formation_rate = 3.E-18*sqrt(gas_temp) * fA * fB * ((1. - 2.*h2fraci)*xnH)**2 * metallicity
 h2_formation = grain_formation_rate
 !-Energy released is 4.48eV times the formation rate (eV in erg),
 ! with H_2 formation *heating* the gas

end function h2_formation

!---------------------------------------------------------
!+
!  Following Young et al. (2004) we set the photoelectric heating rate
!  of the gas by electrons liberated from grains as
!
!     Gamma_pe = 1E-24 * 0.05 * G(r) * n_H
!
!  and we take n_H = 2*n_H2 + 4*n_He = 2.66 nH2
!
!  The units are erg/cm^3/s and the function G(r) is the attenuation
!  factor for high energy photons (=1 for no extinction).
!+
!---------------------------------------------------------
real function photoelectric_heating(ipart,gas_temp,xnH2,metallicity)
 integer, intent(in) :: ipart
 real,    intent(in) :: xnH2,gas_temp,metallicity
!  real                :: xne,phiPAH,xnH,G0,ep,electron_fraction

 photoelectric_heating = 0. ! Mike: Set to zero for now
!  xnH = 2.heatingISR(2,ipart)  ! Mike: Where does heatingISR come from?
! ! G0 = 1.

!  ep = 0.049/(1.+0.004*(G0*sqrt(gas_temp)/xne/phiPAH)**0.73) +&
!      0.037*(gas_temp/1.e+4)**0.7/&
!      (1. + 2.e-4*(G0*sqrt(gas_temp)/xne/phiPAH))
! ! ep = 0.05

!  if (use_photoelectric_heating) then
!     photoelectric_heating = 1.3e-24*ep*g0*xnh*metallicity
!  else
!     photoelectric_heating = 0.
!  endif*xnH2
!  xne = electron_fraction(xnH,phiPAH)
!  G0 = hea

end function photoelectric_heating

!---------------------------------------------------------
!+
!  Need to approximate electron density (approximation from Fig 10 of
!  Wolfire et al. 2003).  Note that this needs n(H) rather than
!  n(H2).
!+
!---------------------------------------------------------
real function electron_fraction(xnH,phiPAH_opt)
 real, intent(in) :: xnH
 real, intent(in), optional :: phiPAH_opt
 real                       :: xne_over_nH,phiPAH

 if (present(phiPAH_opt)) then
    phiPAH = phiPAH_opt
 else
    !--Need to set phiPAH (Wolfire et al. use 0.5, but I use 0.55 to get
    !     closer to 10^4 K at very low ISM densities (<1 cm^-3)
    phiPAH = 0.55
 endif

 xne_over_nH = 0.008/xnH
 if (xne_over_nH < 1.e-4) xne_over_nH = 1.e-4
 if (xne_over_nH > 1.) xne_over_nH = 1.
 electron_fraction = xne_over_nH*xnH

end function electron_fraction

!---------------------------------------------------------
!+
!  Returns the first bit of the gas-dust collisional heating/cooling
!  term used by Keto & Field (2005), which is
!  Lambda_gd = 1.0E-33 * n_H2**2 * sqrt(T_gas) * (T_gas - T_dust)
!  or the coupling term used by Glover & Clark (2012), which is
!  Lambda_gd = 1.5E-32 * n_H2**2 * sqrt(T_gas) * (T_gas - T_dust) *
!              (1.0 + 0.8*exp(-75.0/T_gas)
!  in erg/cm^3/s.  This function also includes a metallicity term
!  which essentially assumes that the dust number density depends
!  linearly on the metallicity.
!
!  The value is calculated in cgs units and excludes the
!  (T_gas-T_dust) term because of the need for derivatives w.r.t.
!  T_gas in solving the system of equations.
!+
!---------------------------------------------------------
real function gas_dust_collisional_term(xnH2,metallicity,gas_temp)
 real, intent(in) :: xnH2,metallicity,gas_temp
 real             :: expfac

 if (gas_dust_collisional_term_type == 1) then
    gas_dust_collisional_term = 1.e-33*(xnH2**2)*sqrt(gas_temp)*metallicity
 elseif (gas_dust_collisional_term_type == 2) then
    if (gas_temp > 4.) then
       expfac = 1.-0.8*exp(-75./gas_temp)
    else
       expfac = 1.
    endif
    gas_dust_collisional_term = 1.5e-32*(xnH2**2)*sqrt(gas_temp)*expfac*metallicity
 else
    gas_dust_collisional_term = 0.
 endif

end function gas_dust_collisional_term

!---------------------------------------------------------
!+
!  solve quartic (eq 22, Whitehouse et al. 2005)
!+
!---------------------------------------------------------
subroutine solve_quartic(u1term,u0term,uold,soln,moresweep,ierr)
 use quartic, only:quarticsolve
 real,    intent(in)    :: u1term,u0term,uold
 integer, intent(out)   :: ierr
 logical, intent(inout) :: moresweep
 real,    intent(out)   :: soln
 real :: a(0:3)

 ! Between eq 22 & 23
 ! a4 = 1. but this is already assumed in the solver
 a(3) = 0.
 a(2) = 0.
 a(1) = u1term
 a(0) = u0term

 call quarticsolve(a,uold,soln,moresweep,ierr)

end subroutine solve_quartic

end module radiation_implicit
