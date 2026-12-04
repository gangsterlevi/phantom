!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
program profile_hydro
!
! Evaluate density and force on a fixed saved state for profile_hydro.py.
!
! :References: None
!
! :Owner:
!
! :Usage: profile_hydro inputfile repeats outputfile
!
! :Dependencies: bench_cell_profile, densityforce, deriv, dim, initial, io,
!   mpiutils, part, timing
!
 use bench_cell_profile, only:profile_init,profile_print
 use initial, only:initialise,startrun,finalise
 use io, only:set_io_unit_numbers,id,nprocs,iverbose
 use mpiutils, only:init_mpi,finalise_mpi
 use dim, only:mpi,gr,mhd,use_dust,use_apr
 use part, only:npart,xyzh,vxyzu,fxyzu,rho,eos_vars,radprop,alphaind,iorig
 use deriv, only:get_derivs_global
 use densityforce, only:get_neighbour_stats
 use timing, only:timers,reset_timers,itimer_tree,itimer_dens,itimer_cons2prim,itimer_force
 implicit none
 integer :: rep,nrepeat,maxtrial,maxactual,minactual,phase,i
 integer(kind=8) :: nrhocalc,nactualtot
 real :: trialmean,actualmean
 real, allocatable :: positions(:,:),velocity(:,:),accel(:,:),density(:),eosstate(:,:),radstate(:,:)
 real(kind=kind(alphaind)), allocatable :: alphastate(:,:)
 character(len=256) :: infile,logfile,evfile,dumpfile,arg,output
 integer, parameter :: phases(4) = [itimer_tree,itimer_dens,itimer_cons2prim,itimer_force]

 if (command_argument_count() /= 3) stop 'Usage: profile_hydro inputfile repeats outputfile'
 if (mpi .or. gr .or. mhd .or. use_dust .or. use_apr) stop 'Profiler requires a non-MPI Newtonian gas build'
 call init_mpi(id,nprocs)
 call set_io_unit_numbers()
 call initialise()
 call get_command_argument(1,infile)
 call get_command_argument(2,arg)
 read(arg,*) nrepeat
 call get_command_argument(3,output)
 call startrun(infile,logfile,evfile,dumpfile)
 positions = xyzh(:,1:npart)
 velocity = vxyzu(:,1:npart)
 accel = fxyzu(:,1:npart)
 density = rho(1:npart)
 eosstate = eos_vars(:,1:npart)
 radstate = radprop(:,1:npart)
 alphastate = alphaind(:,1:npart)
 iverbose = -1
 call profile_init()
 do rep = 0,nrepeat
    xyzh(:,1:npart) = positions
    vxyzu(:,1:npart) = velocity
    fxyzu(:,1:npart) = accel
    rho(1:npart) = density
    eos_vars(:,1:npart) = eosstate
    radprop(:,1:npart) = radstate
    alphaind(:,1:npart) = alphastate
    call reset_timers()
    ! Zero dt evaluates density and force on a fixed state, without a radiation step.
    call get_derivs_global(dt=0.)
    call get_neighbour_stats(trialmean,actualmean,maxtrial,maxactual,minactual,nrhocalc,nactualtot)
    do i = 1,size(phases)
       phase = phases(i)
       print *, 'HYDRO_PROFILE',rep,phase,timers(phase)%wall,timers(phase)%cpu
    enddo
    print *, 'NEIGH_PROFILE',rep,npart,trialmean,actualmean,maxtrial,maxactual,minactual,nrhocalc,nactualtot
    call profile_print(rep)
 enddo
 open(12,file=trim(output),access='stream',form='unformatted',status='replace')
 write(12) int(npart,kind=8),int(size(fxyzu,1),kind=8),int(iorig(1:npart),kind=8),&
           real(xyzh(4,1:npart),kind=8),real(rho(1:npart),kind=8),real(fxyzu(:,1:npart),kind=8)
 close(12)
 call finalise()
 call finalise_mpi()
end program profile_hydro
