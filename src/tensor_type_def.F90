
module tensor_type_def_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_null_ptr

  use get_idx_mod
  use tensor_error_handler
  use tensor_allocator
  use tensor_tile_type_module
  use tensor_mpi_binding_module
  use tensor_parameters_module

  ! -> always compare with the sizeof function, note that this may change at runtime
  integer :: tensor_bytes_per_tensor = 120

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
     integer(kind=tensor_mpi_kind), pointer    :: w             => null()     ! windows for local chunk of memory
     type(c_ptr)                               :: c             =  c_null_ptr ! cpointer for local chunk, maily as fail-check
     real(tensor_dp), pointer                  :: p(:)          => null()     ! local chunk of memory
     logical, pointer                          :: bg_alloc      => null()     ! logical for background allocation
     contains
     procedure :: init => BasicTensor_init_all
     procedure :: free => BasicTensor_free_all
  end type BasicTensor


  type, extends(BasicTensor) :: SweetTensor
     integer(kind=tensor_standard_int), pointer :: mode => null()     ! tensor mode (in other words the number of dimensions)
     integer(kind=tensor_long_int), pointer     :: nelms => null()    ! number of elements in the tensor
     integer(kind=tensor_int), pointer          :: dims(:) => null () ! Dimensions, this will be allocated as dims(mode)
     contains
     !This is going to be a function to get a specific element
     procedure :: get_elm  => SweetTensor_get_element
     procedure :: set_elm  => SweetTensor_set_element
     !procedure :: init_all => SweetTensor_init_all
     procedure :: free => SweetTensor_free_all
  end type SweetTensor

  type, extends(BasicTensor) :: MultiTensor
     integer(kind=tensor_long_int), pointer :: ntensors => null()
     class(BasicTensor), pointer            :: T(:)     => null()
  end type MultiTensor

  ! Dummy class for all dense tensors
  type, extends(SweetTensor) :: DenseTensor
     contains
     !procedure :: init_all => DenseTensor_init_all
     procedure :: get_elm  => DenseTensor_get_element
     procedure :: set_elm  => DenseTensor_set_element
     procedure :: free => DenseTensor_free_all
  end type DenseTensor

  type, extends(DenseTensor) :: DenseTensor1D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:)   => null()
#endif
  end type DenseTensor1D
  type, extends(DenseTensor) :: DenseTensor2D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:)   => null()
#endif
  end type DenseTensor2D
  type, extends(DenseTensor) :: DenseTensor3D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:)   => null()
#endif
  end type DenseTensor3D
  type, extends(DenseTensor) :: DenseTensor4D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:)   => null()
#endif
  end type DenseTensor4D
  type, extends(DenseTensor) :: DenseTensor5D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:)   => null()
#endif
  end type DenseTensor5D
  type, extends(DenseTensor) :: DenseTensor6D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor6D
  type, extends(DenseTensor) :: DenseTensor7D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor7D
  type, extends(DenseTensor) :: DenseTensorND
     private
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:)   => null()
#endif
  end type DenseTensorND


  type, extends(DenseTensor) :: ReplicatedDenseTensor
     include "tensor_struct_mpi_info.inc"
  end type ReplicatedDenseTensor

  type, extends(SweetTensor) :: TiledTensor
     type(tile),pointer                     :: ti(:) => null()       !tiles, associated to the respective slot of local memory

     integer(kind=tensor_standard_int),pointer       :: ntpm(:)     => null()       !dimensions in the modes, number of tiles per mode, 
     integer(kind=tensor_standard_int),pointer       :: tdim(:)     => null()       !dimension of the tiles per mode(per def symmetric, but needed)

     integer(kind=tensor_standard_int), pointer :: tsize => null()  ! tilesize (ts^mode), amount of modes of the array
     integer(kind=tensor_standard_int), pointer :: ntiles => null() ! number of tiles, 
     integer(kind=tensor_standard_int), pointer :: nlti => null()   ! number of local tiles

     contains

     procedure :: free => TiledTensor_free_all

  end type TiledTensor

  type, extends(TiledTensor) :: TiledReplicatedTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_mpi_kind),pointer  :: Wi(:) => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int), pointer      :: nWins => null()             !number of windows allocated

     logical(kind=tensor_standard_log),pointer  :: lock_set(:) => null()
  end type TiledReplicatedTensor

  type, extends(TiledTensor) :: TiledDistributedTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_mpi_kind),pointer     :: Wi(:) => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int), pointer         :: nWins => null ()      !number of windows allocated

     logical(kind=tensor_standard_log),pointer :: lock_set(:) => null()
  end type TiledDistributedTensor

  type, extends(MultiTensor) :: ParallelMultiTensor
     include "tensor_struct_mpi_info.inc"
     integer(kind=tensor_long_int), pointer :: nLocalTensors => null()
  end type ParallelMultiTensor

  contains

  subroutine tensor_type_def_dummy_routine()
     implicit none
  end subroutine tensor_type_def_dummy_routine

  function SweetTensor_get_element(self,idx) result(elm)
     implicit none
     class(SweetTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp)     :: elm


     select type(self)
     class is (DenseTensor)
        elm = DenseTensor_get_element(self,idx)
     class is (TiledTensor)
        !elm = tensor_get_element_from_tiled(self,idx)
        elm = 0
     class default
        call tensor_status_quit("ERROR(SweetTensor_get_element): unkown Tensor class",838)
     end select
  end function SweetTensor_get_element

  function DenseTensor_get_element(self,idx) result(elm)
     implicit none
     class(DenseTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp)     :: elm
     integer :: cidx

     select type(self)
     type is(DenseTensor1D)
        elm = self%elm(idx(1))
     type is(DenseTensor2D)
        elm = self%elm(idx(1),idx(2))
     type is(DenseTensor3D)
        elm = self%elm(idx(1),idx(2),idx(3))
     type is(DenseTensor4D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4))
     type is(DenseTensor5D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5))
     type is(DenseTensor6D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6))
     type is(DenseTensor7D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7))
     type is(DenseTensorND)
        cidx = get_cidx(idx,self%dims,self%mode)
        elm  = self%elm(cidx)
     class default
        call tensor_status_quit("ERROR(DenseTensor_get_element): unkown DenseTensor ",838)
     end select

  end function DenseTensor_get_element

  subroutine SweetTensor_set_element(self,idx,elm)
     implicit none
     class(SweetTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp),intent(in) :: elm


     select type(self)
     class is (DenseTensor)
        call DenseTensor_set_element(self,idx, elm)
     class is (TiledTensor)
        call TiledTensor_set_element(self,idx, elm)
     class default
        call tensor_status_quit("ERROR(SweetTensor_set_element): unkown Tensor class",838)
     end select
  end subroutine SweetTensor_set_element

  subroutine DenseTensor_set_element(self,idx,elm)
     implicit none
     class(DenseTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp), intent(in) :: elm
     integer :: cidx

     select type(self)
     type is(DenseTensor1D)
        self%elm(idx(1)) = elm
     type is(DenseTensor2D)
        self%elm(idx(1),idx(2)) = elm
     type is(DenseTensor3D)
        self%elm(idx(1),idx(2),idx(3)) = elm
     type is(DenseTensor4D)
        self%elm(idx(1),idx(2),idx(3),idx(4)) = elm
     type is(DenseTensor5D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5)) = elm
     type is(DenseTensor6D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6)) = elm
     type is(DenseTensor7D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7)) = elm
     type is(DenseTensorND)
        cidx = get_cidx(idx,self%dims,self%mode)
        self%elm(cidx) = elm
     class default
        call tensor_status_quit("ERROR(DenseTensor_set_element): unkown DenseTensor ",838)
     end select

  end subroutine DenseTensor_set_element
  subroutine TiledTensor_set_element(self,idx,elm)
     implicit none
     class(DenseTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp), intent(in) :: elm
     integer :: cidx

     select type(self)
     type is(TiledTensor)
        !call get_tile_of_idx(idx,self%tdim,til)
        !ti = get
        self%elm(idx(1)) = elm
     !type is(TiledDistributedTensor)
     class default
        call tensor_status_quit("ERROR(TiledTensor_set_element): unkown DenseTensor ",838)
     end select

  end subroutine TiledTensor_set_element

  ! BasicTensor specific routines
  subroutine BasicTensor_init_all(self,n,bg)
     implicit none
     integer(kind=tensor_long_int), intent(in) :: n
     logical, optional, intent(in) :: bg
     class(BasicTensor) :: self

     allocate(self%w)
     allocate(self%bg_alloc)

     ! set if another buffer space is used for the allocation
     self%bg_alloc =.false.
     if(present(bg))self%bg_alloc = bg

     !allocate memory space
#ifdef VAR_MPI
     call tensor_alloc_mem(self%p,self%c,n,bg=bg)
#else
     call tensor_alloc_mem(self%p,n,bg=bg)
#endif

  end subroutine BasicTensor_init_all
  subroutine BasicTensor_free_all(self)
     implicit none
     class(BasicTensor) :: self

     deallocate(self%w)
     deallocate(self%bg_alloc)

     self%w          => null()
     self%bg_alloc   => null()

#ifdef VAR_MPI
     call tensor_free_mem(self%p,self%c)
#else
     call tensor_free_mem(self%p)
#endif
  end subroutine BasicTensor_free_all

  ! SweetTensor specific routines
  subroutine SweetTensor_init_all(self,dims,mode,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     class(SweetTensor) :: self
     integer :: i

     print *,"in sweet init assoc ptrs"

     allocate(self%mode)
     allocate(self%nelms)

     call tensor_alloc_mem(self%dims,mode)

     self%mode  = mode
     self%dims  = dims
     self%nelms = 1
     do i = 1, mode
        self%nelms = self%nelms * dims(i)
     enddo

     print *,"in sweet call basic init",self%nelms
     call BasicTensor_init_all(self,self%nelms,bg=bg)

  end subroutine SweetTensor_init_all
  subroutine SweetTensor_free_all(self)
     implicit none
     class(SweetTensor) :: self

     deallocate(self%mode)
     deallocate(self%nelms)

     self%mode => null()
     self%nelms => null()

     call tensor_free_mem(self%dims)

     call BasicTensor_free_all(self)

  end subroutine SweetTensor_free_all

  ! DenseTensor specific routines
  subroutine DenseTensor_init_all(self,dims,mode,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     class(DenseTensor) :: self

     print *, "in init all call sweet init"
     call SweetTensor_init_all(self,dims,mode,bg=bg)

     print *, "in init all assoc pointers"
     select type(self)
     class is (DenseTensor1D)

        self%elm(1:dims(1)) => self%p

     class is (DenseTensor2D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor3D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor4D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor5D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor6D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5),1:dims(6)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor7D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5),1:dims(6),1:dims(7)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensorND)

        self%elm(1:self%nelms) => self%p

     class default
        call tensor_status_quit("ERROR(DenseTensor_init_all): wrong tensor type", 43884)
     end select
  end subroutine DenseTensor_init_all
  subroutine DenseTensor_free_all(self)
     implicit none
     class(DenseTensor) :: self

     select type(self)
     class is (DenseTensor1D)
          self%elm  => null()
     class is (DenseTensor2D)
          self%elm  => null()
     class is (DenseTensor3D)
          self%elm  => null()
     class is (DenseTensor4D)
          self%elm  => null()
     class is (DenseTensor5D)
          self%elm  => null()
     class is (DenseTensor6D)
          self%elm  => null()
     class is (DenseTensor7D)
          self%elm  => null()
     class is (DenseTensorND)
          self%elm  => null()
     class default
        call tensor_status_quit("ERROR(DenseTensor_init_all): wrong tensor type", 43884)
     end select

     call SweetTensor_free_all(self)

  end subroutine DenseTensor_free_all

  ! DenseTensor specific routines
  subroutine TiledTensor_init_all(self,dims,mode,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     class(TiledTensor) :: self

     call SweetTensor_init_all(self,dims,mode,bg=bg)

  end subroutine TiledTensor_init_all
  subroutine TiledTensor_free_all(self)
     implicit none
     class(TiledTensor) :: self

     call SweetTensor_free_all(self)

  end subroutine TiledTensor_free_all
end module tensor_type_def_module
