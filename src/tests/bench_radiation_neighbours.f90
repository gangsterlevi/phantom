!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
program bench_radiation_neighbours
!
! Benchmark the unchanged neighbour graph on a saved full dump. Called by
! scripts/bench_radiation_neighbours.py; outputs sorted CSR rows for comparison.
!
! :References: None
!
! :Owner:
!
! :Usage: bench_radiation_neighbours dumpfile outputfile repeats
!
! :Dependencies: initial, io, mpiutils, neighcompact, neighkdtree, omp_lib,
!   part, readwrite_dumps, sortutils
!
 use io, only:set_io_unit_numbers,id,nprocs,iprint,iverbose
 use mpiutils, only:init_mpi,finalise_mpi
 use initial, only:initialise,finalise
 use readwrite_dumps, only:read_dump
 use part, only:npart,xyzh,vxyzu,hfact
 use neighkdtree, only:build_tree
 use neighcompact, only:get_compacted_neighbour_list
 use omp_lib, only:omp_get_wtime,omp_get_max_threads
 use sortutils, only:indexx
 implicit none
 integer, allocatable :: ivar(:,:),ijvar(:),rows(:,:),canonical(:),order(:)
 integer(kind=8), allocatable :: neighbours(:)
 integer :: ierr,ncompact,nlocal,nedges,k,i,rep,first,last,offset,nrepeat
 real :: time
 real(kind=8) :: start,elapsed
 character(len=256) :: dumpfile,output,arg

 if (command_argument_count() /= 3) stop 'Usage: bench_radiation_neighbours dumpfile outputfile repeats'
 call init_mpi(id,nprocs)
 call set_io_unit_numbers
 call initialise()
 call get_command_argument(1,dumpfile)
 call get_command_argument(2,output)
 call get_command_argument(3,arg)
 read(arg,*) nrepeat
 call read_dump(trim(dumpfile),time,hfact,11,iprint,id,nprocs,ierr)
 if (ierr /= 0) stop 1
 iverbose = -1
 call build_tree(npart,npart,xyzh,vxyzu)
 allocate(ivar(3,npart),ijvar(160*npart),rows(2,npart))
 do rep=1,nrepeat+1
    start = omp_get_wtime()
    call get_compacted_neighbour_list(xyzh,ivar,ijvar,ncompact,nlocal,nedges)
    elapsed = omp_get_wtime() - start
    print *, 'BENCH',omp_get_max_threads(),rep,elapsed,npart,ncompact,nedges
    if (nedges > size(ijvar)) then
       deallocate(ijvar)
       allocate(ijvar(nedges+nedges/5))
    endif
 enddo
 rows = 0
 do k=1,ncompact
    i = ivar(3,k)
    rows(1,i) = ivar(1,k)
    rows(2,i) = ivar(2,k)
 enddo
 allocate(canonical(nedges),order(maxval(rows(1,:))),neighbours(maxval(rows(1,:))))
 offset = 0
 do i=1,npart
    first = rows(2,i) + 1
    last = rows(2,i) + rows(1,i)
    ! Sort only for comparison, after all timings. Tree construction can
    ! change the neighbour order between runs with different thread counts.
    nlocal = rows(1,i)
    neighbours(1:nlocal) = int(ijvar(first:last),kind=8)
    call indexx(nlocal,neighbours(1:nlocal),order(1:nlocal))
    canonical(offset+1:offset+nlocal) = ijvar(first+order(1:nlocal)-1)
    offset = offset + rows(1,i)
 enddo
 open(12,file=trim(output),access='stream',form='unformatted',status='replace')
 write(12) rows(1,:),canonical
 close(12)
 call finalise()
 call finalise_mpi()
end program bench_radiation_neighbours
