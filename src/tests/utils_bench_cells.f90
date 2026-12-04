!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module bench_cell_profile
!
! Per-thread cell timings for the standalone hydro profiler. This module
! is linked only into the temporary executable built by profile_hydro.py.
!
! :References: None
!
! :Owner:
!
! :Runtime parameters: None
!
! :Dependencies: omp_lib
!
 use omp_lib, only:omp_get_wtime,omp_get_thread_num,omp_get_max_threads
 implicit none
 private
 public :: profile_init,profile_phase_start,profile_cell_start,profile_cell_end,profile_phase_end,profile_print

 type cell_stats
    integer :: cells = 0,worst_cell = 0,worst_candidates = 0,worst_iterations = 0,worst_particles = 0
    integer :: max_candidates = 0,max_iterations = 0
    real(kind=8) :: busy = 0.,finish = 0.,longest = 0.,started = 0.
 end type cell_stats
 type(cell_stats), allocatable, save :: stats(:,:)
 real(kind=8), save :: cell_started
 !$omp threadprivate(cell_started)

contains

subroutine profile_init()
 if (allocated(stats)) deallocate(stats)
 allocate(stats(2,omp_get_max_threads()))
end subroutine profile_init

subroutine profile_phase_start(phase)
 integer, intent(in) :: phase
 integer :: t
 if (.not.allocated(stats)) return
 t = omp_get_thread_num()+1
 stats(phase,t) = cell_stats()
 stats(phase,t)%started = omp_get_wtime()
end subroutine profile_phase_start

subroutine profile_cell_start()
 if (allocated(stats)) cell_started = omp_get_wtime()
end subroutine profile_cell_start

subroutine profile_cell_end(phase,icell,nparticles,ncandidates,niterations)
 integer, intent(in) :: phase,icell,nparticles,ncandidates,niterations
 integer :: t
 real(kind=8) :: elapsed
 if (.not.allocated(stats)) return
 t = omp_get_thread_num()+1
 elapsed = omp_get_wtime()-cell_started
 associate(s => stats(phase,t))
    s%cells = s%cells+1
    s%busy = s%busy+elapsed
    s%max_candidates = max(s%max_candidates,ncandidates)
    s%max_iterations = max(s%max_iterations,niterations)
    if (elapsed > s%longest) then
       s%longest = elapsed
       s%worst_cell = icell
       s%worst_candidates = ncandidates
       s%worst_iterations = niterations
       s%worst_particles = nparticles
    endif
 end associate
end subroutine profile_cell_end

subroutine profile_phase_end(phase)
 integer, intent(in) :: phase
 integer :: t
 if (.not.allocated(stats)) return
 t = omp_get_thread_num()+1
 stats(phase,t)%finish = omp_get_wtime()-stats(phase,t)%started
end subroutine profile_phase_end

subroutine profile_print(rep)
 integer, intent(in) :: rep
 integer :: phase,t
 do phase = 1,2
    do t = 1,size(stats,2)
       associate(s => stats(phase,t))
          print *, 'CELL_PROFILE',rep,phase,t,s%cells,s%busy,s%finish,s%longest,&
                   s%worst_cell,s%worst_candidates,s%worst_iterations,s%worst_particles,&
                   s%max_candidates,s%max_iterations
       end associate
    enddo
 enddo
end subroutine profile_print

end module bench_cell_profile

