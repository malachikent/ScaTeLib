program test_mpi
   use,intrinsic :: iso_c_binding

#ifdef VAR_MPI

!define mpi interface
#if defined(USE_MPI_MOD_F08)
   use mpi_f08
   implicit none
#elif defined(USE_MPI_MOD_F90)
   use mpi
   implicit none
#else
   implicit none
   include 'mpif.h'
#endif

!use correct mpi default integer
#ifdef VAR_INT64
#ifdef VAR_MPI_32BIT_INT
   integer, parameter :: kind_mpi = 4
#else
   integer, parameter :: kind_mpi = 8
#endif
#else 
#ifdef VAR_MPI_64BIT_INT
   integer, parameter :: kind_mpi = 8
#else
   integer, parameter :: kind_mpi = 4
#endif
#endif

   integer(kind=kind_mpi) :: origin_count, target_rank, target_count, ierr, rank, msze
#ifdef USE_MPI_MOD_F08
   type(MPI_Comm)         :: comm
   type(MPI_Win)          :: win
   type(MPI_Request)      :: request
#else
   integer(kind=kind_mpi) :: comm
   integer(kind=kind_mpi) :: win
   integer(kind=kind_mpi) :: request
#endif
   integer(kind=mpi_address_kind) :: target_disp
   type(c_ptr)            :: origin_addr

   call mpi_init(ierr)

   call mpi_comm_size(comm,msze,ierr)
   call mpi_comm_rank(comm,rank,ierr)

   target_rank  = 0
   origin_count = 0
   target_disp  = 0

   !This is only for compile time argument checking and does not carry out a
   !useful or even valid operation
   call mpi_raccumulate(origin_addr,origin_count,mpi_double_precision,target_rank,target_disp,&
      & target_count, mpi_double_precision, mpi_sum, win, request, ierr)

   call mpi_finalize(ierr)

#else

   this is not supposed to be compilable without VAR_MPI defined

#endif

end program test_mpi
