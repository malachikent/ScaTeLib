!
! This module provides C-compatible wrappers for initializing and finalizing MPI.
! It is designed to be called from a Python script using ctypes.
!
module mpi_fortran_bindings_py
  use, intrinsic :: iso_c_binding
  use mpi
  use tensor_interface_module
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
  subroutine c_mpi_initialize(c_comm, c_rank, c_size) bind(C, name="c_mpi_initialize")
    integer(c_int), intent(out) :: c_comm, c_rank, c_size
    integer(tensor_mpi_kind) :: ierr, f_rank, f_size

    call mpi_init(ierr)
    call mpi_comm_rank(MPI_COMM_WORLD, f_rank, ierr)
    call mpi_comm_size(MPI_COMM_WORLD, f_size, ierr)

    c_rank = f_rank
    c_size = f_size
    c_comm = MPI_COMM_WORLD
    print *, "I am c_comm", c_comm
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

  subroutine c_test_communicator(comm_handle) bind(C, name="c_test_communicator")
    integer(c_int), value, intent(in) :: comm_handle
    integer(tensor_mpi_kind) :: ierr, rank

    ! Use the communicator handle passed directly from Python
    call mpi_comm_rank(comm_handle, rank, ierr)

    ! Check the result and print a debug message
    if (ierr == MPI_SUCCESS) then
       print *, "FORT_DEBUG: Test function PASSED. Rank is ", rank, " on communicator ", comm_handle
    else
       print *, "FORT_DEBUG: Test function FAILED on communicator ", comm_handle
    end if

  end subroutine c_test_communicator

  ! This new initializer passes the special signal needed for the Master/Slave model
  subroutine c_initialize_master_slave(rank, size,signal) bind(C,name="c_initialize_master_slave")
      use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_long, c_f_pointer
      implicit none
      integer(kind=8)             :: bytes_used = 0
      integer                     :: ierr
      integer(c_int), intent(out) :: rank, size
      integer(c_int), intent(in)  :: signal
         
      call mpi_init(ierr)
      call mpi_comm_rank(mpi_comm_world,rank,ierr)
      call mpi_comm_size(mpi_comm_world,size,ierr)

      print *,"DEBUG: on rank",rank,"of",size,"Before initialization, bytes_used:   ",bytes_used
      print *,"DEBUG: I am mpi_comm_world: ", mpi_comm_world

      !Initialize the tensor intrerface
      call tensor_initialize_interface(mpi_comm_world, mem_ctr = bytes_used, pdm_slaves_signal=signal )
  end subroutine c_initialize_master_slave

  ! Finalizes ScaTeLib
  subroutine c_tensor_finalize() bind(C, name='c_tensor_finalize')
    use mpi
    use, intrinsic :: iso_c_binding
    implicit none
    integer :: ierr
    call tensor_finalize_interface()
    call mpi_finalize(ierr)
  end subroutine c_tensor_finalize

  ! Wrapper for the MASTER/SLAVE init
  subroutine c_tensor_minit(handle, dims, num_dims, ttype, tdims, num_tdims,&
      label, label_len) bind(C, name="c_tensor_minit")
      use, intrinsic :: iso_c_binding, only:c_int, c_f_pointer, c_ptr, c_char
      implicit none
      type(c_ptr), value, intent(in)      :: handle
      integer(c_int), intent(in)          :: dims(*)
      integer(c_int), value, intent(in)   :: num_dims
      integer(c_int), intent(in), value   :: ttype
      integer(c_int), intent(in)          :: tdims(*)
      integer(c_int), value, intent(in)   :: num_tdims
      character(kind=c_char), intent(in)  :: label(*)
      integer(c_int), value, intent(in)   :: label_len
      integer(tensor_int)                 :: Tensortype
      
      type(tensor), pointer               :: p
      character(len=label_len)            :: f_label
      integer                             :: ierr, rank

      ! =================== DEBUGGING CODE TO ADD ===================
      ! Get our rank so only the master prints
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)

      if (rank == 0) then
          print *, "============================================================"
          print *, "DEBUG: Inside c_tensor_minit wrapper on Rank 0"
          print *, "------------------------------------------------------------"
          print *, "num_dims: ", num_dims, " | dims: ", dims(1:num_dims)
          print *, "ttype:    ", ttype
          print *, "num_tdims:", num_tdims, " | tdims:", tdims(1:num_tdims)
          print *, "label_len:", label_len
          
          ! Convert the C character array to a Fortran string to print it
          if (label_len > 0) then
              f_label = transfer(source=label(1:label_len), mold=f_label)
              print *, "label: '", trim(f_label), "'"
          else
              print *, "label: (empty)"
          end if
          print *, "============================================================"
          ! Flush the output buffer to make sure we see this before a crash
          call flush(6) 
      end if
      ! ==========================================================
      Tensortype = ttype
      call c_f_pointer(handle, p)
      if (associated(p)) then
        print *, "ScaTeLib found tensor handle from python"
      else
        print *, "Error: Tensor not associated!!!!!!"
      end if
      if (label_len > 0) then
          f_label = transfer(source=label(1:label_len), mold=f_label)
      end if
      print *, "tensor minit:"
      if (num_tdims > 0) then
          print *, "Tiled Tensor"
          call tensor_minit(p, dims=dims(1:num_dims), Ttype=Tensortype,&
            tdim=tdims(1:num_tdims))
      else
          print *, "Dense Tensor"
          call tensor_minit(p, dims=dims(1:num_dims), Ttype=Tensortype)
      end if
      print *, "Tensor has been initialized successfully!"
  end subroutine c_tensor_minit

  ! Wrapper for the SLAVE-ONLY listening function
  subroutine c_pdm_tensor_slave() bind(C, name="c_pdm_tensor_slave")
      use, intrinsic :: iso_c_binding
      implicit none
      call pdm_tensor_slave()
  end subroutine c_pdm_tensor_slave

  !Frees tensor from memory (needed for MPI)
  subroutine c_tensor_free(handle) bind(C, name="c_tensor_free")
    use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
    implicit none
    
    type(c_ptr), intent(in), value :: handle
    type(tensor), pointer          :: p

    call c_f_pointer(handle, p)
    call tensor_free(p)
  end subroutine c_tensor_free
  !>
  ! \brief This is the new main loop for slave processes.
  !> It waits for job codes from the master and prints them.
  !>
  subroutine c_slave_listener_loop() bind(C, name="c_slave_listener_loop")
      use, intrinsic :: iso_c_binding
      implicit none

      integer :: job
      integer :: ierr, rank
      logical :: stay

      ! Define the job codes to match the example program
      integer, parameter :: JOB_TENSOR_SYNC = 3
      integer, parameter :: JOB_EXIT = 4
      integer, parameter :: MASTER_RANK = 0

      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)

      stay = .true.
      do while(stay)
          ! 1. Wait for the master to broadcast a job code.
          call MPI_Bcast(job, 1, MPI_INTEGER, MASTER_RANK, MPI_COMM_WORLD, ierr)

          ! 2. DEBUG STEP: Print the job code we just received.
          print *, "SLAVE_DEBUG: Rank ", rank, " received job code: ", job
          call flush(6) ! Ensure the output appears immediately

          ! 3. Act on the job code.
          select case(job)
              case(JOB_TENSOR_SYNC)
                  ! The master is starting a ScaTeLib operation.
                  ! Now we call the original black-box function.
                  call pdm_tensor_slave()

              case(JOB_EXIT)
                  ! The master is done. Set the flag to exit the loop.
                  stay = .false.

              case default
                  ! Received an unknown or garbage job code
                  print *, "SLAVE_DEBUG: Rank ", rank, " received UNKNOWN job code: ", job
                  stay = .false. ! Exit on error
          end select
      end do
      print *, "SLAVE_DEBUG: Rank ", rank, " exiting listener loop."
  end subroutine c_slave_listener_loop

  !>
  ! \brief A simple function for the master to tell slaves to exit.
  !>
  subroutine c_master_send_exit_signal() bind(C, name="c_master_send_exit_signal")
      use, intrinsic :: iso_c_binding
      implicit none
      integer :: ierr
      integer, parameter :: JOB_EXIT = 4
      integer, parameter :: MASTER_RANK = 0
      integer :: job_to_send = JOB_EXIT

      call MPI_Bcast(job_to_send, 1, MPI_INTEGER, MASTER_RANK, MPI_COMM_WORLD, ierr)
  end subroutine c_master_send_exit_signal

end module mpi_fortran_bindings_py