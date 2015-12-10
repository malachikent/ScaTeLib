
module tensor_mpi_binding_module
#ifdef VAR_MPI

#ifdef USE_MPI_MOD_F08
  use mpi_f08
#elif defined(USE_MPI_MOD_F90)
  use mpi
#else
  include 'mpif.h'
#endif

!public :: mpi_character
!public :: mpi_double_precision
!public :: mpi_integer4
!public :: mpi_integer8
!public :: mpi_logical
!public :: mpi_real
!public :: mpi_real4
!public :: mpi_real8
!public :: mpi_address_kind
!public :: mpi_reduce
!public :: mpi_accumulate
!public :: mpi_put
!public :: mpi_get
!public :: mpi_bcast
!public :: mpi_send
!public :: mpi_recv
!public :: mpi_win_fence
!public :: mpi_wtime
!public :: mpi_status_size
!public :: mpi_in_place
!public :: mpi_sum
!public :: mpi_lock_shared
!public :: mpi_lock_exclusive
!public :: mpi_any_source
!public :: mpi_any_tag
!public :: mpi_mode_nocheck
!public :: mpi_mode_noprecede
!public :: mpi_mode_nosucceed
!public :: mpi_status_ignore
!public :: mpi_info_null
!public :: mpi_comm_world
!
!#ifdef VAR_HAVE_MPI3
!public :: mpi_raccumulate
!public :: mpi_rput
!public :: mpi_rget
!#endif

!ENDIF VAR_MPI
#endif

!private
public

  contains

  subroutine tensor_void_mpi()
     implicit none
  end subroutine tensor_void_mpi

end module tensor_mpi_binding_module
