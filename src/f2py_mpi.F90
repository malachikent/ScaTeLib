!
! This module provides C-compatible wrappers for initializing and finalizing MPI.
! It is designed to be called from a Python script using ctypes.
!
module mpi_fortran_bindings_py
  use, intrinsic :: iso_c_binding
  use mpi
  implicit none

  ! The MPI definitions are included based on the compiler flags.
  ! This ensures compatibility with different MPI implementations.

  private
  public :: c_mpi_initialize
  public :: c_mpi_finalize
  public :: c_mpi_barrier

contains

  !>
  ! \brief Initializes the MPI environment and returns the communicator, rank, and size.
  ! \param[out] c_comm The MPI_COMM_WORLD communicator handle, as a C integer.
  ! \param[out] c_rank The rank of the calling process, as a C integer.
  ! \param[out] c_size The total number of processes, as a C integer.
  !>
  subroutine c_mpi_initialize(c_rank, c_size) bind(C, name="c_mpi_initialize")
    integer(c_int), intent(out) :: c_rank, c_size
    integer :: ierr, f_rank, f_size

    call mpi_init(ierr)
    call mpi_comm_rank(MPI_COMM_WORLD, f_rank, ierr)
    call mpi_comm_size(MPI_COMM_WORLD, f_size, ierr)

    c_rank = f_rank
    c_size = f_size
  end subroutine c_mpi_initialize

  !>
  ! \brief Finalizes the MPI environment.
  !>
  subroutine c_mpi_finalize() bind(C, name="c_mpi_finalize")
    integer :: ierr

    ! Finalize the MPI environment
    call mpi_finalize(ierr)

  end subroutine c_mpi_finalize

  subroutine c_mpi_barrier() bind(C, name="c_mpi_barrier")
    integer :: ierr
    call mpi_barrier(MPI_COMM_WORLD, ierr)
  end subroutine c_mpi_barrier

end module mpi_fortran_bindings_py