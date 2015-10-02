
module tensor_type_def_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_loc,c_null_ptr

  use get_idx_mod
  use tensor_error_handler
  use tensor_allocator
  use tensor_tile_type_module
  use tensor_mpi_binding_module
  use tensor_parameters_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module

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




  ! Here the declaration of the hierarchy of types begins, this should replace
  ! the upper monolithic tensor type, please note, that all elements of the types
  ! are declared as pointers in order to be able to associate a front-end (user)
  ! struct with a backend struct and if the user changes a value in the front
  ! end, the backend should change accordingly



  ! The BasicTensor type:
  ! ---------------------
  ! Basic Tensor type, this is just the definition of some chunk of memory
  ! necessary for saving the tensor data. all other tensors will have more
  ! structure
  type :: BasicTensor
     private
     integer(kind=tensor_mpi_kind), pointer    :: w             => null()     ! windows for local chunk of memory
     type(c_ptr)                               :: c             =  c_null_ptr ! cpointer for local chunk, maily as fail-check
     real(tensor_dp), pointer                  :: p(:)          => null()     ! local chunk of memory
     logical, pointer                          :: bg_alloc      => null()     ! logical for background allocation
     contains
     procedure :: init => BasicTensor_init_all
     procedure :: free => BasicTensor_free_all
  end type BasicTensor


  ! The SweetTensor type:
  ! ---------------------
  ! Child to BasicTensor
  ! The SweetTensor is the basic type for all tensors that may be identified by
  ! a mode, a set of dimensions and a total number of elements corresponding to
  ! the multiplied dimension for each mode
  ! Procedures defined:
  !  - get_elm is a function which should return a specified element
  !  - set_elm is a subroutine which should set a specified element in the tensor
  !  - free frees all of the structures in the SweetTensor and parent class(es)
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

  ! The MultiTensor type:
  ! ---------------------
  ! Child to BasicTensor
  ! The MultiTensor is an experimental type, which is an abstract type for a
  ! collection of tensors of the same class.
  type, extends(BasicTensor) :: MultiTensor
     integer(kind=tensor_long_int), pointer :: ntensors => null()
     class(BasicTensor), pointer            :: T(:)     => null()
  end type MultiTensor

  ! The DenseTensor type:
  ! ---------------------
  ! Child to SweetTensor
  ! The DenseTensor class is the parent class of all tensors that are stored
  ! completely in local memory and have easily accessible elements
  ! Procedures defined:
  !  - get_elm is a function which should return a specified element
  !  - set_elm is a subroutine which should set a specified element in the tensor
  !  - free frees all of the structures in the SweetTensor and parent class(es)
  type, extends(SweetTensor) :: DenseTensor
     contains
     !procedure :: init_all => DenseTensor_init_all
     procedure :: get_elm  => DenseTensor_get_element
     procedure :: set_elm  => DenseTensor_set_element
     procedure :: free => DenseTensor_free_all
  end type DenseTensor

  ! The DenseTensor1D type:
  ! ---------------------
  ! Child to DenseTensor
  ! The DenseTensor1D type is a vector type tensor
  type, extends(DenseTensor) :: DenseTensor1D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:)   => null()
#endif
  end type DenseTensor1D

  ! The DenseTensor2D type:
  ! ---------------------
  ! Child to DenseTensor
  ! The DenseTensor2D type is a matrix type tensor
  type, extends(DenseTensor) :: DenseTensor2D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:)   => null()
#endif
  end type DenseTensor2D

  ! The DenseTensor3D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor3D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:)   => null()
#endif
  end type DenseTensor3D

  ! The DenseTensor4D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor4D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:)   => null()
#endif
  end type DenseTensor4D

  ! The DenseTensor5D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor5D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:)   => null()
#endif
  end type DenseTensor5D

  ! The DenseTensor6D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor6D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor6D

  ! The DenseTensor7D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor7D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:,:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:,:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor7D

  ! The DenseTensorND type:
  ! ---------------------
  ! Child to DenseTensor
  ! As fotrtran only supports 7 mode arrays the general tensor type is used for
  ! every tensor that has a mode >7
  type, extends(DenseTensor) :: DenseTensorND
     private
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: elm(:)   => null()
#else
     real(tensor_dp), pointer             :: elm(:)   => null()
#endif
  end type DenseTensorND

  ! The tensor_mpi_info type should contain all the information that is
  ! necessary to use a tensor in an MPI parallel environment
  type :: tensor_mpi_info
     integer(kind=tensor_mpi_kind), pointer     :: nnod => null()    ! number of nodes at alloc time
     integer(kind=tensor_mpi_kind), pointer     :: comm => null()    ! communicator, that was used for the allocation
     integer(kind=tensor_mpi_kind), pointer     :: w    => null()    ! a window pointing to %p from BasicTensor 
     integer(kind=tensor_standard_int), pointer :: offset => null()  ! use offset in nodes for the distribution of arrays
     integer(kind=tensor_standard_int), pointer :: access_type       ! type of access to the array
     integer(kind=tensor_standard_int), pointer :: addr(:) => null() ! address of array in persistent array "p_arr" on each compute node
  end type tensor_mpi_info

  ! The ReplicatedDenseTensor type:
  ! -------------------------------
  ! Child to DenseTensor
  ! Is a tensor that is allocated on all of the nodes and should always be in
  ! sync, such that the nodes can use a local portion
  type, extends(DenseTensor) :: DenseReplicatedTensor
     type(tensor_mpi_info) :: mpi
  end type DenseReplicatedTensor

  ! The TiledTensor type:
  ! ---------------------
  ! Child to SweetTensor
  ! The TiledTensor is a type where all the information is stored in tiles of
  ! the dense array, i.e. all the information is local, but the sorted in a way
  ! that makes it possible to operate on tiles rather than the full tensor
  type, extends(SweetTensor) :: TiledTensor

     type(tile),pointer                         :: ti(:) => null()       ! tiles, associated to the respective slot of local memory

     integer(kind=tensor_standard_int), pointer :: ntpm(:) => null() ! dimensions in the modes, number of tiles per mode, 
     integer(kind=tensor_standard_int), pointer :: tdim(:) => null() ! dimension of the tiles per mode(per def symmetric, but needed)

     integer(kind=tensor_standard_int), pointer :: tsize => null()  ! tilesize (ts^mode), amount of modes of the array
     integer(kind=tensor_standard_int), pointer :: ntiles => null() ! number of tiles, 

     contains

     procedure :: free => TiledTensor_free_all

  end type TiledTensor


  ! The TiledReplicatedTensor type:
  ! -------------------------------
  ! Child to TiledTensor
  ! All of the information is stored as in the TiledTensor type, however the
  ! object is allocated and synchronized among all the nodes of the communicator
  type, extends(TiledTensor) :: TiledReplicatedTensor
     type(tensor_mpi_info) :: mpi
     integer(kind=tensor_mpi_kind),pointer  :: Wi(:) => null() ! windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int), pointer      :: nWins => null() ! number of windows allocated

     logical(kind=tensor_standard_log),pointer  :: lock_set(:) => null()
  end type TiledReplicatedTensor

  ! The TiledDistributedTensor type:
  ! --------------------------------
  ! Child to TiledTensor
  ! The tile of the tiled tensor are distributed among all nodes of the
  ! communicator
  type, extends(TiledTensor) :: TiledDistributedTensor
     type(tensor_mpi_info) :: mpi
     integer(kind=tensor_standard_int), pointer :: nlti  => null()  ! number of local tiles
     integer(kind=tensor_mpi_kind),pointer      :: Wi(:) => null()  ! windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(kind=tensor_int), pointer          :: nWins => null () ! number of windows allocated

     logical(kind=tensor_standard_log),pointer :: lock_set(:) => null()
  end type TiledDistributedTensor

  ! The DistributedMultiTensor type:
  ! --------------------------------
  ! Child to MultiTensor
  ! All of the tensors of a MultiTensor are distributed among all nodes of the
  ! communicator
  type, extends(MultiTensor) :: DistributedMultiTensor
     type(tensor_mpi_info) :: mpi
     integer(kind=tensor_long_int), pointer :: nLocalTensors => null()
  end type DistributedMultiTensor


  contains


  ! This routine is a dummy routine
  subroutine tensor_type_def_dummy_routine()
     implicit none
  end subroutine tensor_type_def_dummy_routine

  ! Get an element from a SweetTensor class tensor
  function SweetTensor_get_element(self,idx) result(elm)
     implicit none
     class(SweetTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp)     :: elm


     select type(self)
     class is (DenseTensor)
        elm = DenseTensor_get_element(self,idx)
     class is (TiledTensor)
        elm = TiledTensor_get_element(self,idx)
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

  function TiledTensor_get_element(self,idx) result(elm)
     implicit none
     class(TiledTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp) :: elm
     integer :: tile_comb, post_comb
     integer :: tile_mode(self%mode)
     integer :: post_mode(self%mode)
     integer :: tile_dims(self%mode)
     integer :: m
     !identify tile and position in tile and the tile dimensions
     do m = 1, self%mode
        tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
        post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1
        if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
           tile_dims(m) = self%tdim(m)
        else
           tile_dims(m) = mod( self%dims(m), self%tdim(m))
        endif
     enddo
     tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
     post_comb = get_cidx(post_mode,tile_dims,self%mode)

     select type(self)
     type is(TiledTensor)
        elm = self%ti(tile_comb)%t(post_comb)
     class default
        call tensor_status_quit("ERROR(TiledTensor_get_element): unkown DenseTensor ",838)
     end select

  end function TiledTensor_get_element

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
     class(TiledTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp), intent(in) :: elm
     integer :: tile_comb, post_comb
     integer :: tile_mode(self%mode)
     integer :: post_mode(self%mode)
     integer :: tile_dims(self%mode)
     integer :: m

     !identify tile and position in tile and the tile dimensions
     do m = 1, self%mode

        tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
        post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1

        if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
           tile_dims(m) = self%tdim(m)
        else
           tile_dims(m) = mod( self%dims(m), self%tdim(m))
        endif

     enddo

     tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
     post_comb = get_cidx(post_mode,tile_dims,self%mode)

     select type(self)
     type is(TiledTensor)
        self%ti(tile_comb)%t(post_comb) = elm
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
     call tensor_alloc_mem( self%p,self%c,n,bg=bg)


     select type(self)
     type is (DenseReplicatedTensor)
        allocate(self%mpi%w)
        call tensor_mpi_win_create(self%p,self%mpi%w,n,tensor_work_comm) 
     type is (TiledReplicatedTensor)
        allocate(self%mpi%w)
        call tensor_mpi_win_create(self%p,self%mpi%w,n,tensor_work_comm) 
     type is (TiledDistributedTensor)
        allocate(self%mpi%w)
        call tensor_mpi_win_create(self%p,self%mpi%w,n,tensor_work_comm) 
     end select
#else
     call tensor_alloc_mem(self%p,n,bg=bg)
     self%c = c_loc(self%p)
#endif

  end subroutine BasicTensor_init_all

  subroutine BasicTensor_free_all(self)
     implicit none
     class(BasicTensor) :: self

     deallocate(self%bg_alloc)

     self%bg_alloc   => null()

#ifdef VAR_MPI

     select type(self)
     type is (DenseReplicatedTensor)
        call tensor_mpi_win_free(self%mpi%w)
        deallocate(self%mpi%w)
        self%mpi%w => null()
     type is (TiledReplicatedTensor)
        call tensor_mpi_win_free(self%mpi%w)
        deallocate(self%mpi%w)
        self%mpi%w => null()
     type is (TiledDistributedTensor)
        call tensor_mpi_win_free(self%mpi%w)
        deallocate(self%mpi%w)
        self%mpi%w => null()
     end select

     call tensor_free_mem(self%p,self%c)

#else

     call tensor_free_mem(self%p)
     self%c = c_null_ptr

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
     integer(kind=tensor_long_int) :: n

     print *,"in sweet init assoc ptrs"

     allocate(self%mode)
     allocate(self%nelms)

     call tensor_alloc_mem(self%dims,mode)

     self%mode  = mode
     self%dims  = dims
     self%nelms = product(dims)


     !determine the size of the chunk of memory to be allocated
     select type(self)
     class is (DenseTensor)
        n = self%nelms
     type is (TiledTensor)
        n = self%tsize*self%ntiles
     type is (TiledReplicatedTensor)
        n = self%tsize*self%ntiles
     type is (TiledDistributedTensor)
        print *,"not yet implemented"
        stop 2
        n = self%tsize*self%nlti
     end select

     print *,"in sweet call basic init",n
     call BasicTensor_init_all(self,n,bg=bg)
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
  subroutine TiledTensor_init_all(self,dims,mode,tdim,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     integer, optional, intent(in) :: tdim(mode)
     class(TiledTensor) :: self
     integer :: n


     call tensor_alloc_mem(self%tdim,mode)
     if(present(tdim))then
        self%tdim = tdim
     else
        self%tdim = DEFAULT_TDIM
     endif
     allocate(self%tsize)
     self%tsize = product(self%tdim)

     call tensor_alloc_mem(self%ntpm,mode)
     allocate(self%ntiles)
     call get_ntpm(dims,self%tdim,mode,self%ntpm,self%ntiles)

     call SweetTensor_init_all(self,dims,mode,bg=bg)

     call TiledTensor_init_tiles(self)
     
  end subroutine TiledTensor_init_all

  subroutine TiledTensor_free_all(self)
     implicit none
     class(TiledTensor) :: self

     call TiledTensor_free_tiles(self)

     call tensor_free_mem(self%tdim)
     call tensor_free_mem(self%ntpm)

     deallocate( self%tsize  )
     deallocate( self%ntiles )
     self%tsize  => null()
     self%ntiles => null()

     call SweetTensor_free_all(self)

  end subroutine TiledTensor_free_all

  subroutine TiledTensor_init_tiles(self)
     implicit none
     class(TiledTensor) :: self
     integer(kind=tensor_mpi_kind) :: nnod, me
     logical :: master
     integer(kind=tensor_long_int) :: i, res, pos, from, tooo, widx
     integer :: nlti, os, tidx, loc_idx, counter
     integer :: dims(self%mode), tdim(self%mode), mode
     logical :: doit
     integer, pointer :: idx(:)

     mode = self%mode
     dims = self%dims
     tdim = self%tdim
     
     call tensor_get_size( nnod       )
     call tensor_get_rank( me, master )

     call tensor_alloc_mem(idx,self%mode)

     select type(self)
     type is(TiledDistributedTensor)
        nlti = self%nlti
        os   = self%mpi%offset
     class default
        nlti = self%ntiles
        os   = 0
     end select

     call tensor_alloc_mem(self%ti,nlti)

     counter = 1 

     ! Initialize all tiles of the local tensor strcuture
     do i=1,self%ntiles

        tidx = i

        !Check if the current tile resides on the current node
        call get_residence_of_tile_basic(int(nnod,kind=tensor_long_int),int(os,kind=tensor_long_int),&
              &int(self%tsize,kind=tensor_long_int),i,res,pos,from,widx)

        select type(self)
        type is(TiledDistributedTensor)
           doit    = (res==me)
           loc_idx = ((i-1)/nnod) + 1
        class default
           doit    = .true.
           loc_idx = i 
        end select


        if(doit)then
           !only do these things if tile belongs to node; save global tile number
           self%ti(loc_idx)%gt = i

           call tensor_alloc_mem(self%ti(loc_idx)%d,self%mode)

           !get the actual tile size of current tile, here the index is per mode
           self%ti(loc_idx)%d = get_Tsize_m(tidx, dims, tdim, mode)
           self%ti(loc_idx)%e = product(self%ti(loc_idx)%d)
           tooo               = from + self%ti(loc_idx)%e - 1

           self%ti(loc_idx)%t => self%p(from:tooo)

           counter            = counter +1

           !if( tensor_debug_mode )then
           !   self%ti(loc_idx)%t=0.0E0_tensor_dp
           !endif

#ifdef VAR_MPI
           if(.not. alloc_in_dummy )then
              select type(self)
              type is(TiledDistributedTensor)
                 call tensor_mpi_win_create(self%ti(loc_idx)%t,self%wi(i),self%ti(loc_idx)%e,tensor_work_comm) 
              end select
           endif
        else
           if( .not. alloc_in_dummy  )then
              select type(self)
              type is(TiledDistributedTensor)
                 call tensor_mpi_win_create(self%p,self%wi(i),0,tensor_work_comm)
              end select
           endif
#endif
        endif

#ifdef VAR_MPI
        ! fence the window in preparation for comm
        if( .not. alloc_in_dummy )then
           select type(self)
           type is(TiledDistributedTensor)
              call tensor_mpi_win_fence(self%wi(i),.true.)
           end select
        endif
#endif

     enddo

     call tensor_free_mem( idx )

     if( counter-1 /= nlti )then
        print*," counted wrong of node",me,nnod,counter-1,nlti,self%ntiles,os
        call tensor_status_quit("something went wrong with the numbering of tiles on the nodes",lspdm_errout)
     endif

  end subroutine TiledTensor_init_tiles

  subroutine TiledTensor_free_tiles(self)
     implicit none
     class(TiledTensor) :: self
     integer :: i,nlti

     select type(self)
     type is(TiledDistributedTensor)
        nlti = self%nlti
     class default
        nlti = self%ntiles
     end select


#ifdef VAR_MPI
     if(.not. alloc_in_dummy )then
        select type(self)
        type is(TiledDistributedTensor)
           do i=1,nlti
              call tensor_mpi_win_fence(self%wi(i),.false.)
              call tensor_mpi_win_free(self%wi(i)) 
           enddo
        end select
     endif
#endif

     ! Initialize all tiles of the local tensor strcuture
     do i=1,nlti

        call tensor_free_mem(self%ti(i)%d)
        self%ti(i)%e = 0
        self%ti(i)%t => null()

     enddo

     call tensor_free_mem(self%ti)

  end subroutine TiledTensor_free_tiles



end module tensor_type_def_module
