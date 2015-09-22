
module tensor_type_def_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_null_ptr

  use tensor_error_handler
  use tensor_mpi_binding_module
  use tensor_parameters_module

  !tile structure
  ! -> always compare with the sizeof function
  integer, parameter :: tensor_bytes_per_tile = 1344
  type tile
    type(c_ptr)                         :: c    =  c_null_ptr
#ifdef VAR_PTR_RESHAPE
    real(tensor_dp),pointer, contiguous :: t(:) => null()         !data in tiles
#else
    real(tensor_dp),pointer             :: t(:) => null()         !data in tiles
#endif
    integer(kind=tensor_int), pointer   :: d(:) => null()  !actual dimension of the tiles
    integer(kind=tensor_long_int)       :: e               !number of elements in current tile
    integer(kind=tensor_standard_int)   :: gt              !global ti nr.
  end type tile

  ! -> always compare with the sizeof function
  integer, parameter :: tensor_bytes_per_tensor = 120

  type :: tensor
     !mode=number of modes of the array or order of the corresponding tensor,
     !nelms=number of elements in the array
     !atype= format or distribution in which the array is stored --> dense, distributed --> see parameters in tensor_operations.f90
     integer(kind=tensor_standard_int)  :: mode
     integer(kind=tensor_long_int)      :: nelms
     integer(kind=tensor_standard_int)  :: itype                                              !integer type specification
     character(tensor_char_4)           :: atype                                              !more precise character type specification

     !> Dimensions
     integer(kind=tensor_int), pointer :: dims(:)                   => null ()

     !> Data, only allocate the first for the elements and use the others just
     !to reference the data in the first pointer
     integer(kind=tensor_mpi_kind) :: w1                         ! windows for local chunk of memory
     type(c_ptr)                   :: e1c        =  c_null_ptr   ! cpointer for local chunk, maily as fail-check
     real(tensor_dp), pointer      :: elm1(:)    => null()       ! local chunk of memory

     ! the following should just point to elm1
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm2(:,:)             => null()
     real(tensor_dp), contiguous, pointer :: elm3(:,:,:)           => null()
     real(tensor_dp), contiguous, pointer :: elm4(:,:,:,:)         => null()
     real(tensor_dp), contiguous, pointer :: elm5(:,:,:,:,:)       => null()
     real(tensor_dp), contiguous, pointer :: elm6(:,:,:,:,:,:)     => null()
     real(tensor_dp), contiguous, pointer :: elm7(:,:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer :: elm2(:)               => null()
     real(tensor_dp), pointer :: elm2(:,:)             => null()
     real(tensor_dp), pointer :: elm3(:,:,:)           => null()
     real(tensor_dp), pointer :: elm4(:,:,:,:)         => null()
     real(tensor_dp), pointer :: elm5(:,:,:,:,:)       => null()
     real(tensor_dp), pointer :: elm6(:,:,:,:,:,:)     => null()
     real(tensor_dp), pointer :: elm7(:,:,:,:,:,:,:)   => null()
#endif

     !in order to have only one array type the tile information is always there
     integer(kind=tensor_mpi_kind) :: dummyw
     type(c_ptr)                   :: dummyc   =  c_null_ptr
     real(tensor_dp),pointer     :: dummy(:) => null()       !for the creation of mpi windows a dummy is required
     type(tile),pointer    :: ti(:)   => null()       !tiles, if matrix should be distributed
     integer(kind=tensor_mpi_kind),pointer  :: wi(:)     => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int)               :: nwins                = 0             !number of windows allocated
     integer(kind=tensor_standard_int),pointer       :: ntpm(:)              => null()       !dimensions in the modes, number of tiles per mode, 
     integer(kind=tensor_standard_int),pointer       :: tdim(:)              => null()       !dimension of the tiles per mode(per def symmetric, but needed)
     integer(kind=tensor_standard_int),pointer       :: addr_p_arr(:)        => null()       !address of array in persistent array "p_arr" on each compute node
     logical(kind=tensor_standard_log),pointer       :: lock_set(:)          => null()
     integer(kind=tensor_standard_int)               :: local_addr           = -1            !local address in p_arr
     !global tile information
     integer(kind=tensor_standard_int) :: ntiles,tsize                         !batching of tiles in one mode, number of tiles, tilesize (ts^mode), amount of modes of the array
     integer(kind=tensor_standard_int) :: nlti                                 !number of local tiles
     integer(kind=tensor_standard_int) :: offset                               !use offset in nodes for the distribution of arrays
     integer(kind=tensor_mpi_kind) :: nnod,comm                            !number of nodes and communicator
     integer(kind=tensor_standard_int),pointer :: access_type              !type of access to the array
     logical(kind=tensor_standard_log) :: zeros=.false.                    !use zeros in tiles --> it is at the moment not recommended to use .true. here
     logical(kind=tensor_standard_log)         :: initialized   = .false.  !check variable if array is initialized
     logical :: bg_alloc                                                   ! logical for background allocation

  end type tensor

  type :: BasicTensor
     private
     !This just defines a local chunk of memory and an associated MPI window
     integer(kind=tensor_mpi_kind)             :: w                           ! windows for local chunk of memory
     type(c_ptr)                               :: c             =  c_null_ptr ! cpointer for local chunk, maily as fail-check
     real(tensor_dp), pointer                  :: p(:)          => null()     ! local chunk of memory
     logical(kind=tensor_standard_log)         :: initialized   = .false.     !check variable if array is initialized
     logical                                   :: bg_alloc                    ! logical for background allocation
     integer(kind=tensor_standard_int)         :: local_addr    = -1          !local address in p_arr
     integer(kind=tensor_standard_int),pointer :: addr_p_arr(:) => null()     !address of array in persistent array "p_arr" on each compute node
     !contains
     !procedure :: free => tensor_free_tf
  end type BasicTensor


  type, extends(BasicTensor) :: SweetTensor
     integer(kind=tensor_standard_int) :: mode               ! tensor mode (in other words the number of dimensions)
     integer(kind=tensor_long_int)     :: nelms              ! number of elements in the tensor
     integer(kind=tensor_int), pointer :: dims(:) => null () ! Dimensions, this will be allocated as dims(mode)
  end type SweetTensor

  type, extends(BasicTensor) :: MultiTensor
     integer(kind=tensor_long_int) :: ntensors
     class(BasicTensor), pointer   :: T(:)
  end type MultiTensor

  type, extends(SweetTensor) :: DenseTensor
     ! the following should just point to the local memory space
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm1(:)               => null()
     real(tensor_dp), contiguous, pointer :: elm2(:,:)             => null()
     real(tensor_dp), contiguous, pointer :: elm3(:,:,:)           => null()
     real(tensor_dp), contiguous, pointer :: elm4(:,:,:,:)         => null()
     real(tensor_dp), contiguous, pointer :: elm5(:,:,:,:,:)       => null()
     real(tensor_dp), contiguous, pointer :: elm6(:,:,:,:,:,:)     => null()
     real(tensor_dp), contiguous, pointer :: elm7(:,:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer :: elm1(:)               => null()
     real(tensor_dp), pointer :: elm2(:,:)             => null()
     real(tensor_dp), pointer :: elm3(:,:,:)           => null()
     real(tensor_dp), pointer :: elm4(:,:,:,:)         => null()
     real(tensor_dp), pointer :: elm5(:,:,:,:,:)       => null()
     real(tensor_dp), pointer :: elm6(:,:,:,:,:,:)     => null()
     real(tensor_dp), pointer :: elm7(:,:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor

  type, extends(DenseTensor) :: ReplicatedDenseTensor
     include "tensor_struct_mpi_info.inc"
  end type ReplicatedDenseTensor

  type, extends(SweetTensor) :: TiledTensor
     type(tile),pointer                     :: ti(:) => null()       !tiles, associated to the respective slot of local memory

     integer(kind=tensor_standard_int),pointer       :: ntpm(:)     => null()       !dimensions in the modes, number of tiles per mode, 
     integer(kind=tensor_standard_int),pointer       :: tdim(:)     => null()       !dimension of the tiles per mode(per def symmetric, but needed)

     integer(kind=tensor_standard_int) :: ntiles,tsize  !batching of tiles in one mode, number of tiles, tilesize (ts^mode), amount of modes of the array
     integer(kind=tensor_standard_int) :: nlti          !number of local tiles
     logical(kind=tensor_standard_log) :: zeros=.false. !use zeros in tiles --> it is at the moment not recommended to use .true. here

  end type TiledTensor

  type, extends(TiledTensor) :: TiledReplicatedTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_mpi_kind),pointer  :: wi(:) => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int)               :: nwins = 0             !number of windows allocated

     logical(kind=tensor_standard_log),pointer  :: lock_set(:) => null()
  end type TiledReplicatedTensor

  type, extends(TiledTensor) :: TiledDistributedTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_mpi_kind),pointer  :: Wi(:) => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int)               :: nWins = 0             !number of windows allocated

     logical(kind=tensor_standard_log),pointer       :: lock_set(:) => null()
  end type TiledDistributedTensor

  type, extends(BasicTensor) :: ParallelMultiTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_long_int) :: nLocalTensors
  end type ParallelMultiTensor

  contains

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for dense tensors
  subroutine  tensor_init_dense(T,dims,mode,bg)
    implicit none
    !> output  tensor
    class(BasicTensor), pointer :: T
    type(DenseTensor) :: Temp
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 

    if(associated(T))then
       call tensor_status_quit("ERROR(tensor_init_dense): tensor is already initialized",83)
    endif

    allocate(T, source = Temp)

    !call tensor_init_simple(dims,mode,bg=bg)

    !Default tensor and access types


  end subroutine tensor_init_dense

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled tensors
  subroutine tensor_init_tiled_type(T,dims,mode,bg)
    implicit none
    !> output  tensor
    class(BasicTensor), pointer :: T
    type(TiledTensor) :: Temp
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 

    if(associated(T))then
       call tensor_status_quit("ERROR(tensor_init_tiled_type): tensor is already initialized",83)
    endif

    allocate(T, source = Temp)

  end subroutine tensor_init_tiled_type

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief freeing routine for the hierarchical tensor type rather than the monolithic type
  subroutine  tensor_free_tf(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T

    if(.not.associated(T))then
       call tensor_status_quit("ERROR(tensor_init_tf): tensor is not initialized",84)
    endif

    select type(T)
    type is (DenseTensor)
       print *,"Freeing Dense"
    type is (TiledTensor)
       print *,"Freeing Tiled"
    class default
       call tensor_status_quit("ERROR(tensor_init_tf): Tensor type not implemented",84)
    end select


    deallocate(T)
    T => null()

  end subroutine tensor_free_tf

end module tensor_type_def_module
