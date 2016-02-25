
module tensor_type_def_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_loc,c_null_ptr

  use get_idx_mod
  use tensor_error_handler
  use tensor_allocator_module
  use tensor_tile_type_module
  use tensor_mpi_binding_module
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module

  ! -> always compare with the sizeof function, note that this may change at runtime
  integer :: tensor_bytes_per_tensor = 120

!  type :: tensor
!     !mode=number of modes of the array or order of the corresponding tensor,
!     !nelms=number of elements in the array
!     !atype= format or distribution in which the array is stored --> dense, distributed --> see parameters in tensor_operations.f90
!     integer(tensor_standard_int)  :: mode
!     integer(tensor_long_int)      :: nelms
!     integer(tensor_standard_int)  :: itype                                              !integer type specification
!     character(tensor_char_4)           :: atype                                              !more precise character type specification
!     character(tensor_name_length), pointer  :: label                                         ! label
!
!     !> Dimensions
!     integer(tensor_int), pointer :: dims(:)                   => null ()
!
!     !> Data, only allocate the first for the elements and use the others just
!     !to reference the data in the first pointer
!     integer(tensor_mpi_kind) :: w1                         ! windows for local chunk of memory
!     type(c_ptr)                   :: e1c        =  c_null_ptr   ! cpointer for local chunk, maily as fail-check
!     real(tensor_dp), pointer      :: elm1(:)    => null()       ! local chunk of memory
!
!#ifdef VAR_PTR_RESHAPE
!     real(tensor_dp), contiguous, pointer :: elm2(:,:)             => null() ! all point to elm 1
!     real(tensor_dp), contiguous, pointer :: elm3(:,:,:)           => null()
!     real(tensor_dp), contiguous, pointer :: elm4(:,:,:,:)         => null()
!     real(tensor_dp), contiguous, pointer :: elm5(:,:,:,:,:)       => null()
!     real(tensor_dp), contiguous, pointer :: elm6(:,:,:,:,:,:)     => null()
!     real(tensor_dp), contiguous, pointer :: elm7(:,:,:,:,:,:,:)   => null()
!#else
!     real(tensor_dp), pointer :: elm2(:,:)             => null()
!     real(tensor_dp), pointer :: elm3(:,:,:)           => null()
!     real(tensor_dp), pointer :: elm4(:,:,:,:)         => null()
!     real(tensor_dp), pointer :: elm5(:,:,:,:,:)       => null()
!     real(tensor_dp), pointer :: elm6(:,:,:,:,:,:)     => null()
!     real(tensor_dp), pointer :: elm7(:,:,:,:,:,:,:)   => null()
!#endif
!
!     !in order to have only one array type the tile information is always there
!     integer(tensor_mpi_kind) :: dummyw
!     type(c_ptr)                   :: dummyc   =  c_null_ptr
!     real(tensor_dp),pointer     :: dummy(:) => null()       !for the creation of mpi windows a dummy is required
!     type(tile),pointer    :: ti(:)   => null()       !tiles, if matrix should be distributed
!     integer(tensor_mpi_kind),pointer  :: wi(:)     => null()       !windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
!     integer(tensor_int)               :: nwins                = 0             !number of windows allocated
!     integer(tensor_standard_int),pointer       :: ntpm(:)              => null()       !dimensions in the modes, number of tiles per mode, 
!     integer(tensor_standard_int),pointer       :: tdim(:)              => null()       !dimension of the tiles per mode(per def symmetric, but needed)
!     integer(tensor_standard_int),pointer       :: addr_p_arr(:)        => null()       !address of array in persistent array "p_arr" on each compute node
!     logical(kind=tensor_standard_log),pointer       :: lock_set(:)          => null()
!     integer(tensor_standard_int)               :: local_addr           = -1            !local address in p_arr
!     !global tile information
!     integer(tensor_standard_int) :: ntiles,tsize                         !batching of tiles in one mode, number of tiles, tilesize (ts^mode), amount of modes of the array
!     integer(tensor_standard_int) :: nlti                                 !number of local tiles
!     integer(tensor_standard_int) :: offset                               !use offset in nodes for the distribution of arrays
!     integer(tensor_mpi_kind) :: nnod,comm                            !number of nodes and communicator
!     integer(tensor_standard_int),pointer :: access_type              !type of access to the array
!     logical(kind=tensor_standard_log) :: zeros=.false.                    !use zeros in tiles --> it is at the moment not recommended to use .true. here
!     logical(kind=tensor_standard_log)         :: initialized   = .false.  !check variable if array is initialized
!     logical :: bg_alloc                                                   ! logical for background allocation
!
!  end type tensor


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! the class functions are commented out for now because of stupid compilers
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

     !contains

     !procedure :: get_nelms               => tensor_get_nelms
     !procedure :: get_mode                => tensor_get_mode
     !procedure :: get_nlti                => tensor_get_nlti
     !procedure :: get_dims                => tensor_get_dims
     !procedure :: get_tdim                => tensor_get_tdim
     !procedure :: get_ntpm                => tensor_get_ntpm
     !procedure :: get_dims_idx            => tensor_get_dims_idx
     !procedure :: get_tdim_idx            => tensor_get_tdim_idx
     !procedure :: get_ntpm_idx            => tensor_get_ntpm_idx
!     procedure :: get_elm                 => tensor_get_element
!     procedure :: set_elm                 => tensor_set_element
!     !procedure :: set_data                => tensor_set_data
!     procedure :: init_dense              => tensor_init_dense_type
!     procedure :: init_tiled              => tensor_init_tiled_type
!     procedure :: print_tiles             => tensor_print_tiles
!     procedure :: norm                    => tensor_norm
!     procedure :: zero                    => tensor_zero
!     procedure :: random                  => tensor_random
     !procedure :: assoc                   => tensor_assoc
     !procedure :: deassoc                 => tensor_deassoc
     !procedure :: get_addr                => tensor_get_addresses
     !procedure :: is_TiledDistributed     => tensor_is_TiledDistributed
     !procedure :: is_TiledReplicated      => tensor_is_TiledReplicated
     !procedure :: is_Dense                => tensor_is_Dense
     !procedure :: is_DenseReplicated      => tensor_is_DenseReplicated
!     procedure :: data_ptr                => tensor_get_data_ptr
!     procedure :: tile_acc                => tensor_acctile_combidx_c
!     procedure :: tile_put                => tensor_puttile_combidx_c
!     procedure :: tile_get                => tensor_gettile_combidx_c
!     procedure :: sync_replicated         => tensor_sync_replicated
#ifdef VAR_MPI
!     procedure :: ainit_tiled_replicated  => tensor_ainit_tiled_replicated_type
!     procedure :: minit_tiled_replicated  => tensor_minit_tiled_replicated_type
!     procedure :: ainit_tiled_distributed => tensor_ainit_tiled_distributed_type
!     procedure :: minit_tiled_distributed => tensor_minit_tiled_distributed_type
!     procedure :: switch_access           => tensor_switch_access_type
!     procedure :: identify                => tensor_identify
!     procedure :: set_access_type         => tensor_set_access_type
!     procedure :: get_access_type         => tensor_get_access_type
!     procedure :: get_access_type_str     => tensor_get_access_type_str
!     procedure :: scatter                 => tensor_scatter
!     procedure :: gather                  => tensor_gather
!     procedure :: flush_win               => tensor_flush_win
!     procedure :: lock_wins               => tensor_lock_wins
!     procedure :: unlock_wins             => tensor_unlock_wins
!     procedure :: tile_loc                => tensor_get_residence_of_tile
     !procedure :: local_tile_gt           => tensor_local_tile_gt
     !procedure :: local_tile_dims         => tensor_local_tile_dims
     !procedure :: local_tile_dims_idx     => tensor_local_tile_dims_idx
!     procedure :: local_tile_ptr          => tensor_local_tile_ptr
!     procedure :: tile_lock_win           => tensor_tile_lock_win
!     procedure :: tile_unlock_win         => tensor_tile_unlock_win
!     procedure :: set_label               => tensor_set_label
     !procedure :: get_label               => tensor_get_label
#endif
!     procedure :: free => tensor_free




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
     type(c_ptr)                                    :: c        =  c_null_ptr ! cpointer for local chunk, maily as fail-check
     real(tensor_dp),               pointer, public :: p(:)     => null()     ! local chunk of memory
     logical,                       pointer, public :: bg_alloc => null()     ! logical for background allocation
     character(tensor_name_length), pointer, public :: label    => null()     ! label
     !contains
     !procedure :: BasicTensorInit => BasicTensor_init_all
     !procedure :: free => BasicTensor_free_all
  end type BasicTensor


  ! The BasicWorkingTypeTensor:
  ! ---------------------------
  ! This tensor class will constitute the base class for the user interface tensors
  type :: BasicWorkingTypeTensor
     class(BasicTensor), pointer :: p => null()
  end type BasicWorkingTypeTensor


#ifdef VAR_TENSOR_CLASS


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
  type, abstract, extends(BasicTensor) :: SweetTensor
     integer(tensor_standard_int), pointer, public :: mode    => null()  ! tensor mode (in other words the number of dimensions)
     integer(tensor_long_int),     pointer, public :: nelms   => null()  ! number of elements in the tensor
     integer(tensor_int),          pointer, public :: dims(:) => null () ! Dimensions, this will be allocated as dims(mode)
     !contains
     !This is going to be a function to get a specific element
     !procedure(SweetTensor_get_element), deferred :: get_elm 
     !procedure(SweetTensor_set_element), deferred :: set_elm  
     !procedure(SweetTensor_set_data_i),  deferred :: set_data  
     !procedure(SweetTensor_get_data_i),  deferred :: get_data  
     !procedure :: SweetTensorInit => SweetTensor_init_all
     !procedure :: free            => SweetTensor_free_all
  end type SweetTensor

  abstract interface
     function SweetTensor_get_element(self,idx) result(elm)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        integer, intent(in) :: idx(self%mode)
        real(tensor_dp)     :: elm
     end function SweetTensor_get_element
     subroutine SweetTensor_set_element(self,idx,elm)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        integer, intent(in) :: idx(self%mode)
        real(tensor_dp),intent(in) :: elm
     end subroutine SweetTensor_set_element
     subroutine SweetTensor_set_data_i(self,dat,order)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        real(tensor_dp),intent(in)    :: dat(self%nelms)
        integer, optional, intent(in) :: order(self%mode)
     end subroutine SweetTensor_set_data_i
     subroutine SweetTensor_get_data_i(self,dat,order)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        real(tensor_dp),intent(inout) :: dat(self%nelms)
        integer, optional, intent(in) :: order(self%mode)
     end subroutine SweetTensor_get_data_i
  end interface

  ! The MultiTensor type:
  ! ---------------------
  ! Child to BasicTensor
  ! The MultiTensor is an experimental type, which is an abstract type for a
  ! collection of tensors of the same class.
  type, extends(BasicTensor) :: MultiTensor
     integer(tensor_long_int), pointer :: ntensors => null()
     class(BasicTensor), pointer            :: T(:)     => null()
  end type MultiTensor



  ! The tensor_mpi_info type should contain all the information that is
  ! necessary to use a tensor in an MPI parallel environment
#ifdef VAR_MPI
  type :: tensor_mpi_info
     integer(tensor_mpi_kind), pointer     :: nnod => null()    ! number of nodes at alloc time
     integer(tensor_mpi_kind), pointer     :: comm => null()    ! communicator, that was used for the allocation
     integer(tensor_mpi_kind), pointer     :: w    => null()    ! a window pointing to %p from BasicTensor 
     integer(tensor_standard_int), pointer :: offset => null()  ! use offset in nodes for the distribution of arrays
     integer(tensor_standard_int), pointer :: access_type       ! type of access to the array
     integer(tensor_standard_int), pointer :: addr(:) => null() ! address of array in persistent array "p_arr" on each compute node
     contains
        procedure :: init_basic  => tensor_mpi_info_init_basic
        procedure :: free        => tensor_mpi_info_free
        procedure :: open_win    => tensor_mpi_info_open_window
        procedure :: close_win   => tensor_mpi_info_close_window
  end type tensor_mpi_info



  ! The DistributedMultiTensor type:
  ! --------------------------------
  ! Child to MultiTensor
  ! All of the tensors of a MultiTensor are distributed among all nodes of the
  ! communicator
  type, extends(MultiTensor) :: DistributedMultiTensor
     type(tensor_mpi_info) :: mpi
     integer(tensor_long_int), pointer :: nLocalTensors => null()
  end type DistributedMultiTensor

#endif
#endif

  !Persistent array type definition
  !--------------------------------
  !> \brief the persistent array is a collection of n=500 arrays on each node
  !with some additional information. Here the storage fort tiled distributed and
  !replicated arrays is allocated, if 500  is not enough, please change here
  !> amount of arrays which are storable in the persistent array
  integer, parameter :: n_arrays = 500
  !> persistent array type-def
  type persistent_array
     !> collection of arrays
     !type(tensor),pointer :: a(:)
     type(BasicWorkingTypeTensor),pointer :: a(:)
     !> current address on node
     integer :: curr_addr_on_node  = 1
     !> counter for how many arrays were allocated in the persisten array
     integer :: arrays_allocated   = 0
     !> counter for how many arrays were deallocated
     integer :: arrays_deallocated = 0
     !> conter for the arrays currently in use
     integer :: arrays_in_use      = 0
     !> offset for the first tile allocation to get a better load distribution
     integer :: new_offset         = 0
     !> list of n logicals as indicator wheter an adress is free to allocate a
     !new array
     logical,pointer :: free_addr_on_node(:) => null()
  end type persistent_array

  public :: tensor_bytes_per_tensor
  !public :: tensor
  public :: BasicTensor
  public :: BasicWorkingTypeTensor
  public :: sweettensor
  public :: tensor_mpi_info
  public :: n_arrays
  public :: persistent_array
  public :: p_arr
  public :: tensor_set_dims
  public :: SweetTensor_init_all
  public :: SweetTensor_assoc
  public :: SweetTensor_free_all
  public :: SweetTensor_deassoc
  public :: BasicTensor_get_bg_stat
  public :: BasicTensor_set_label
  !public :: tensor_get_nelms
  !public :: tensor_get_mode
  !public :: tensor_get_nlti
  !public :: tensor_get_dims
  !public :: tensor_get_tdim
  !public :: tensor_get_ntpm
  !public :: tensor_get_dims_idx
  !public :: tensor_get_tdim_idx
  !public :: tensor_get_ntpm_idx
  !public :: tensor_assoc
  !public :: tensor_deassoc
  !public :: tensor_get_addresses
  !public :: tensor_is_TiledDistributed
  !public :: tensor_is_TiledReplicated
  !public :: tensor_is_Dense
  !public :: tensor_is_DenseReplicated
  !public :: tensor_switch_access
  !public :: tensor_local_tile_gt
  !public :: tensor_local_tile_dims
  !public :: tensor_local_tile_dims_idx
  !public :: tensor_free_aux
  !public :: assoc_ptr_arr
  !public :: deassoc_ptr_arr
  !public :: tensor_get_label
  !public :: tensor_get_filename
  public :: label_get_filename
  private

  !> definition of the persistent array 
  type(persistent_array), save :: p_arr

!  interface tensor_set_dims
!     module procedure tensor_set_dims88,tensor_set_dims44
!  end interface tensor_set_dims


  contains


  ! This routine is a dummy routine
  subroutine tensor_type_def_dummy_routine()
     implicit none
  end subroutine tensor_type_def_dummy_routine

  ! BasicTensor specific routines
  subroutine BasicTensor_init_all(self,n,bg)
     implicit none
     integer(tensor_long_int), intent(in) :: n
     logical, optional, intent(in) :: bg
     class(BasicTensor) :: self

     allocate( self%bg_alloc )
     allocate( self%label    )

     ! set if another buffer space is used for the allocation
     self%bg_alloc =.false.
     if(present(bg))self%bg_alloc = bg

     ! Set initial label empty
     write(self%label, *) ""

#ifdef VAR_MPI

     call tensor_alloc_mem( self%p,self%c,n,bg=bg)

#else
     call tensor_alloc_mem(self%p,n,bg=bg)
     self%c = c_loc(self%p(1))
#endif

  end subroutine BasicTensor_init_all


#ifdef VAR_TENSOR_CLASS

  subroutine BasicTensor_free_all(self)
     implicit none
     class(BasicTensor) :: self

     deallocate( self%bg_alloc )
     deallocate( self%label    )

     self%bg_alloc   => null()

#ifdef VAR_MPI

     call tensor_free_mem(self%p,self%c)

#else

     call tensor_free_mem(self%p)
     self%c = c_null_ptr

#endif

  end subroutine BasicTensor_free_all

  ! SweetTensor specific routines
  subroutine SweetTensor_init_all(self,dims,mode,n,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer(tensor_long_int), intent(in) :: n
     logical, optional, intent(in) :: bg
     class(SweetTensor) :: self

     call SweetTensor_assoc(self,dims,mode)

     call BasicTensor_init_all(self,n,bg=bg)

  end subroutine SweetTensor_init_all

  subroutine SweetTensor_assoc(self,dims,mode)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     class(SweetTensor) :: self

     allocate(self%mode)
     allocate(self%nelms)

     call tensor_alloc_mem(self%dims,mode)

     self%mode  = mode
     self%dims  = dims
     self%nelms = product(dims)

  end subroutine SweetTensor_assoc

  subroutine SweetTensor_free_all(self)
     implicit none
     class(SweetTensor) :: self

     call SweetTensor_deassoc(self)

     call BasicTensor_free_all(self)

  end subroutine SweetTensor_free_all
  subroutine SweetTensor_deassoc(self)
     implicit none
     class(SweetTensor) :: self

     deallocate(self%mode)
     deallocate(self%nelms)

     self%mode  => null()
     self%nelms => null()

     call tensor_free_mem(self%dims)

  end subroutine SweetTensor_deassoc


#ifdef VAR_MPI
  subroutine tensor_mpi_info_init_basic(self,access_type,address)
     implicit none
     class(tensor_mpi_info) :: self
     integer, intent(in)    :: access_type
     integer, intent(in)    :: address
     integer(tensor_mpi_kind) :: me
     logical :: master

     allocate(self%nnod)       
     allocate(self%comm)       
     allocate(self%w)          
     allocate(self%offset)     
     allocate(self%access_type)
     
     self%access_type = access_type
     self%offset      = 0

     call tensor_get_size( self%nnod  )
     call tensor_get_rank( me, master )

     self%comm = tensor_work_comm
     call tensor_alloc_mem( self%addr,self%nnod )

     self%addr = 0
     self%addr(me+1) = address

     call tensor_mpi_allreduce(self%addr,self%nnod,self%comm)

  end subroutine tensor_mpi_info_init_basic

  subroutine tensor_mpi_info_open_window(self,p,n)
     implicit none
     class(tensor_mpi_info) :: self
     real(tensor_dp), pointer, intent(inout) :: p(:)
     integer(tensor_long_int), intent(in)    :: n

     call tensor_mpi_win_create(p,self%w,n,tensor_work_comm) 

  end subroutine tensor_mpi_info_open_window

  subroutine tensor_mpi_info_close_window(self)
     implicit none
     class(tensor_mpi_info) :: self

     call tensor_mpi_win_free(self%w)

  end subroutine tensor_mpi_info_close_window

  subroutine tensor_mpi_info_free(self)
     implicit none
     class(tensor_mpi_info) :: self
     if(associated(self%nnod))       deallocate(self%nnod)
     if(associated(self%comm))       deallocate(self%comm)
     if(associated(self%w))          deallocate(self%w)
     if(associated(self%offset))     deallocate(self%offset)
     if(associated(self%access_type))deallocate(self%access_type)

     self%nnod        => null()
     self%comm        => null()
     self%w           => null()
     self%offset      => null()
     self%access_type => null()

     call tensor_free_mem(self%addr)
  end subroutine tensor_mpi_info_free

#endif
#endif


!  pure function  tensor_get_nelms(self) result(nelms)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer(tensor_long_int) :: nelms
!     nelms = self%nelms
!  end function tensor_get_nelms
!  pure function  tensor_get_mode(self) result(mode)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer :: mode
!     mode = self%mode
!  end function tensor_get_mode
!  pure function  tensor_get_nlti(self) result(nlti)
!     implicit none
!     class(tensor), intent(in) :: self
!     integer                   :: nlti
!     select case(self%itype)
!     case(TT_TiledTensor,TT_TiledDistributedTensor)
!        nlti = self%nlti
!     case default
!        nlti = 1
!     end select
!  end function tensor_get_nlti
!  pure function  tensor_get_dims(self) result(dims)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer                   :: dims(tensor_get_mode(self))
!     dims = self%dims
!  end function tensor_get_dims
!  pure function  tensor_get_tdim(self) result(tdim)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer                   :: tdim(tensor_get_mode(self))
!     select case(self%itype)
!     case(TT_TiledTensor,TT_TiledDistributedTensor)
!        tdim = self%tdim
!     case default
!        tdim = -1
!     end select
!  end function tensor_get_tdim
!  pure function  tensor_get_ntpm(self) result(ntpm)
!     implicit none
!     class(tensor), intent(in) :: self
!     integer                   :: ntpm(tensor_get_mode(self))
!     select case(self%itype)
!     case(TT_TiledTensor,TT_TiledDistributedTensor)
!        ntpm = self%ntpm
!     case default
!        ntpm = -1
!     end select
!  end function tensor_get_ntpm
!  pure function  tensor_get_dims_idx(self,idx) result(dims)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer, intent(in)       :: idx
!     integer                   :: dims
!     dims = self%dims(idx)
!  end function tensor_get_dims_idx
!  pure function  tensor_get_tdim_idx(self,idx) result(tdim)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer, intent(in)       :: idx
!     integer                   :: tdim
!     select case(self%itype)
!     case(TT_TiledTensor,TT_TiledDistributedTensor)
!        tdim = self%tdim(idx)
!     case default
!        tdim = -1
!     end select
!  end function tensor_get_tdim_idx
!  pure function  tensor_get_ntpm_idx(self,idx) result(ntpm)
!     implicit none
!     class(tensor), intent(in) :: self
!     integer, intent(in)       :: idx
!     integer                   :: ntpm
!     select case(self%itype)
!     case(TT_TiledTensor,TT_TiledDistributedTensor)
!        ntpm = self%ntpm(idx)
!     case default
!        ntpm = -1
!     end select
!  end function tensor_get_ntpm_idx
!
!  subroutine tensor_assoc(self,fort,dims)
!    implicit none
!    !> output  tensor
!    class(tensor)           :: self
!    integer, intent(in)     :: dims(:)
!    real(tensor_dp), target :: fort(product(dims))
!
!    self%mode  = size(dims); self%nelms = product(dims)
!    call tensor_set_dims(self,dims,product(dims))
!    self%elm1(1:self%nelms) => fort
!    call assoc_ptr_arr(self)
!
!  end subroutine tensor_assoc
!  !> \author Patrick Ettenhuber
!  !> \date October 2015
!  !> \brief deassociate a fortan dense type from tensor
!  subroutine tensor_deassoc(self)
!    implicit none
!    !> output  tensor
!    class(tensor) :: self
!
!    self%mode  = -1; self%nelms = 0
!    call deassoc_ptr_arr(self)
!    self%elm1 => null()
!    call tensor_free_aux(self)
!
!  end subroutine tensor_deassoc
!  pure subroutine tensor_get_addresses(self,addr)
!     implicit none
!     class(tensor), intent(in)  :: self
!     integer, intent(out)       :: addr(:)
!     if(associated(self%addr_p_arr))then
!        addr = self%addr_p_arr
!     else
!        addr = -1
!     endif
!  end subroutine tensor_get_addresses
!  !> \author Patrick Ettenhuber
!  !> \date October 2015
!  !> \brief check if tensor is tiled distributed
!  pure function tensor_is_TiledDistributed(self) result(is_type)
!    implicit none
!    class(tensor),intent(in) :: self
!    logical :: is_type
!    is_type = (self%itype==TT_TiledDistributedTensor)
!  end function tensor_is_TiledDistributed
!  !> \author Patrick Ettenhuber
!  !> \date October 2015
!  !> \brief check if tensor is tiled replicated
!  pure function tensor_is_TiledReplicated(self) result(is_type)
!    implicit none
!    class(tensor),intent(in) :: self
!    logical :: is_type
!    is_type = (self%itype==TT_TiledReplicatedTensor)
!  end function tensor_is_TiledReplicated
!  !> \author Patrick Ettenhuber
!  !> \date October 2015
!  !> \brief check if tensor is of class Dense
!  pure function tensor_is_Dense(self) result(is_type)
!    implicit none
!    !> output  tensor
!    class(tensor),intent(in) :: self
!    logical :: is_type
!    is_type = (self%itype==TT_DenseTensor.or.self%itype==TT_DenseReplicatedTensor)
!  end function tensor_is_Dense
!  !> \author Patrick Ettenhuber
!  !> \date October 2015
!  !> \brief check if tensor is dense replicated
!  pure function tensor_is_DenseReplicated(self) result(is_type)
!    implicit none
!    !> output  tensor
!    class(tensor),intent(in) :: self
!    logical :: is_type
!    is_type = (self%itype==TT_DenseReplicatedTensor)
!  end function tensor_is_DenseReplicated

!  subroutine tensor_switch_access(self)
!    implicit none
!    !> output  tensor
!    type(tensor) :: self
!    integer(tensor_mpi_kind), parameter :: root = 0
!    integer(tensor_mpi_kind) :: me,nnod
!    logical :: master
!    integer(tensor_standard_int), pointer :: addr(:)
!
!#ifdef VAR_MPI
!    call tensor_get_rank(me,master)
!    call tensor_get_size(nnod)
!
!    call tensor_alloc_mem(addr,nnod)
!
!    if(master)then
!
!       if(associated(self%access_type).and.associated(self%addr_p_arr))then
!          !On master switch from master to all access
!          if(self%access_type == AT_Master)then
!
!             if( tensor_buffer_is_init() ) then
!                call tensor_buffer( self%addr_p_arr, nnod )
!             else
!                call tensor_mpi_bcast( self%addr_p_arr, nnod, root, tensor_work_comm)
!             endif
!
!             self%access_type = AT_All
!
!          !On master switch from all access to master access
!          else if(self%access_type == AT_All)then
!
!             self%access_type = AT_Master
!
!          else
!             call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong access type",373)
!          endif
!
!       end if
!
!    else
!
!       if(.not.self%initialized)then
!
!          !On slave switch from master to all access
!          if( tensor_buffer_is_init() ) then
!             call tensor_buffer( addr, nnod )
!          else
!             call tensor_mpi_bcast( addr, nnod, root, tensor_work_comm)
!          endif
!
!          self = p_arr%a(addr(me+1))
!
!          if(.not. associated(self%access_type))then
!             call tensor_status_quit("ERROR(tensor_switch_access): access type not associtated on slave",3939)
!          endif
!
!          self%access_type = AT_All
!
!       else
!
!          !On slave switch from all access to master access
!          self%access_type = AT_All
!
!       endif
!
!    endif
!
!    call tensor_free_mem(addr)
!#endif
!
!  end subroutine tensor_switch_access


!  pure function  tensor_local_tile_gt(self,lt_idx) result(gt)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer,intent(in) :: lt_idx
!     integer :: gt
!     if(tensor_is_TiledDistributed(self))then
!        gt = self%ti(lt_idx)%gt
!     else
!        gt = 0
!     endif
!  end function tensor_local_tile_gt
!
!  pure function  tensor_local_tile_dims(self,lt_idx) result(dims)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer,intent(in) :: lt_idx
!     integer :: dims(tensor_get_mode(self))
!     if(tensor_is_TiledDistributed(self))then
!        dims = self%ti(lt_idx)%d
!     else
!        dims =1
!     endif
!  end function tensor_local_tile_dims
!  pure function  tensor_local_tile_dims_idx(self,lt_idx,idx) result(dims)
!     implicit none
!     !> the tensor to free
!     class(tensor), intent(in) :: self
!     integer,intent(in) :: lt_idx,idx
!     integer :: dims
!     if(tensor_is_TiledDistributed(self))then
!        dims = self%ti(lt_idx)%d(idx)
!     else
!        dims =1
!     endif
!  end function tensor_local_tile_dims_idx
!  subroutine tensor_free_aux(arr)
!     implicit none
!     type(tensor),intent(inout) :: arr
!     integer(tensor_long_int) :: vector_size
!     if (associated(arr%dims))then
!        !$OMP CRITICAL
!        vector_size = int(size(arr%dims)*tensor_int,kind=tensor_long_int)
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!        call tensor_free_mem(arr%dims)
!     endif
!     if (associated(arr%tdim))then
!        !$OMP CRITICAL
!        vector_size = int(size(arr%tdim)*tensor_standard_int,kind=tensor_long_int)
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!        call tensor_free_mem(arr%tdim)
!     endif
!     if (associated(arr%ntpm))then
!        !$OMP CRITICAL
!        vector_size = int(size(arr%ntpm)*tensor_standard_int,kind=tensor_long_int)
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!        call tensor_free_mem(arr%ntpm)
!     endif
!     if (associated(arr%addr_p_arr))then
!        !$OMP CRITICAL
!        vector_size = int(size(arr%addr_p_arr)*tensor_standard_int,kind=tensor_long_int)
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!        call tensor_free_mem(arr%addr_p_arr)
!     endif
!     if (associated(arr%lock_set))then
!        !$OMP CRITICAL
!        vector_size = int(size(arr%lock_set)*tensor_standard_log,kind=tensor_long_int)
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!        call tensor_free_mem(arr%lock_set)
!     endif
!     if(tensor_counter_aux_f_mem > tensor_counter_aux_a_mem) &
!        &print *,"WARNING(tensor_free_aux)more memory deallocated than allocated"
!     call tensor_pdm_free_special_aux(arr)
!  end subroutine tensor_free_aux
    !> \brief the following collection of routines is a workaround the internal
    !fortran routines to be able to associate a one dimensional array with a
    !multidimensional pointer
    !> \author Patrick Ettenhuber
    !> \date September 2012
!    subroutine assoc_ptr_arr(arr)
!       implicit none
!       type(tensor)::arr
!       select case(arr%mode)
!       case(2)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm2(1:arr%dims(1),1:arr%dims(2)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm2,arr%dims)
!#endif
!       case(3)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm3(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm3,arr%dims)
!#endif
!       case(4)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm4(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm4,arr%dims)
!#endif
!       case(5)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm5(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4),1:arr%dims(5)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm5,arr%dims)
!#endif
!       case(6)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm6(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4),1:arr%dims(5),1:arr%dims(6)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm6,arr%dims)
!#endif
!       case(7)
!#ifdef VAR_PTR_RESHAPE
!          arr%elm7(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4),1:arr%dims(5),1:arr%dims(6),1:arr%dims(7)) => arr%elm1
!#else
!          call c_f_pointer(c_loc(arr%elm1(1)),arr%elm7,arr%dims)
!#endif
!       case default
!          return
!       end select
!    end subroutine assoc_ptr_arr
    
    !\brief deassociate all pointers again
    !\author Patrick Ettenhuber
    !\date September 2012
!    subroutine deassoc_ptr_arr(arr)
!      implicit none
!      type(tensor)::arr
!      arr%elm2 => null()
!      arr%elm3 => null()
!      arr%elm4 => null()
!      arr%elm5 => null()
!      arr%elm6 => null()
!      arr%elm7 => null()
!    end subroutine deassoc_ptr_arr
!    !> \brief to accurately account for mem on each node
!    ! count mem allocated in each of the arrays many pointers
!    !> \author Patrick Ettenhuber
!    subroutine tensor_set_dims88(arr,dims,mode)
!      implicit none
!      type(tensor),intent(inout) :: arr
!      integer(tensor_long_int),intent(in) :: dims(*)
!      integer(tensor_long_int), optional :: mode
!      include "tensor_set_dims.inc"
!    end subroutine tensor_set_dims88
!    !subroutine tensor_set_dims84(arr,dims,mode)
!    !  implicit none
!    !  type(tensor),intent(inout) :: arr
!    !  integer(tensor_long_int),intent(in) :: dims(*)
!    !  integer(tensor_standard_int), optional :: mode
!    !  include "tensor_set_dims.inc"
!    !end subroutine tensor_set_dims84
!    subroutine tensor_set_dims44(arr,dims,mode)
!      implicit none
!      type(tensor),intent(inout) :: arr
!      integer(tensor_standard_int),intent(in) :: dims(*)
!      integer(tensor_standard_int), optional :: mode
!      include "tensor_set_dims.inc"
!    end subroutine tensor_set_dims44
!  subroutine tensor_pdm_free_special_aux(arr)
!     implicit none
!     type(tensor), intent(inout) :: arr
!#ifdef VAR_MPI
!     call memory_deallocate_window(arr)
!#endif
!     call memory_deallocate_dummy(arr)
!  end subroutine tensor_pdm_free_special_aux
!  subroutine memory_deallocate_window(arr)
!     implicit none
!     type(tensor),intent(inout) :: arr
!     integer(tensor_long_int) :: vector_size
!     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
!     integer :: i,ierr
!
!     !call memory_deallocate_array(arr)
!     if(associated(arr%wi)) then
!
!#ifdef VAR_MPI
!        if(arr%access_type/=AT_None)then
!           do i=1,arr%nwins
!              call tensor_mpi_win_free(arr%wi(i))
!           enddo
!        endif
!#else
!        print *,"THIS MESSAGE SHOULD NEVER APPEAR,WHY ARE MPI_WINs ALLOCD?"
!#endif
!
!        vector_size = int(arr%nwins*tensor_mpi_kind,kind=tensor_long_int)
!        call tensor_free_mem(arr%wi)
!        !$OMP CRITICAL
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!
!        arr%nwins = 0
!
!     endif
!
!
!  end subroutine memory_deallocate_window
!  subroutine memory_deallocate_dummy(arr)
!     implicit none
!     type(tensor) :: arr
!     integer(tensor_long_int) :: vector_size,dim1
!     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
!     logical :: bg
!
!     if(associated(arr%dummy)) then
!
!        vector_size = int(size(arr%dummy)*tensor_dp,kind=tensor_long_int)
!
!        bg = arr%bg_alloc
!#ifdef VAR_MPI
!        call tensor_free_mem(arr%dummy,arr%dummyc,bg=bg)
!#else
!        call tensor_free_mem(arr%dummy,bg=bg)
!#endif
!
!        !$OMP CRITICAL
!        tensor_counter_aux_f_mem     = tensor_counter_aux_f_mem     + vector_size
!        tensor_counter_memory_in_use = tensor_counter_memory_in_use - vector_size
!        !$OMP END CRITICAL
!     end if
!
!
!
!  end subroutine memory_deallocate_dummy

!  function tensor_get_label(T) result(label)
!     class(tensor), intent(in)  :: T
!     character(tensor_name_length) :: label
!
!     label = adjustl(trim(T%label))
!
!  end function tensor_get_label
!
!
!   ! This function returns the filename for a given tensor
!  function tensor_get_filename(T) result(fname)
!     implicit none
!     class(tensor), intent(in) :: T
!     character(tensor_name_length) :: fname
!
!     fname=label_get_filename(tensor_get_label(T))
!
!  end function tensor_get_filename

   ! This function returns the filename for a given label
  function label_get_filename(label) result(fname)
     implicit none
     character*(*), intent(in)     :: label
     character(tensor_name_length) :: fname

     integer :: i, j, l

     character,pointer :: sh(:)

     ! count allowed elements, exclude the others
     l = 0
     do i=1,len(label); if( any(allowed_fname_chars == label(i:i)) ) l=l+1; enddo

     if(l==0)then
        call tensor_status_quit("ERROR(label_get_filename): No valid tensor label set",4949)
     endif

     if(tensor_name_length-l<len(tns_ext).or.len(label)>tensor_name_length)then
        call tensor_status_quit("ERROR(label_get_filename): Tensor label too long",4949)
     endif

     call tensor_alloc_mem(sh,l)

     l = 0
     do i=1,len(label)
        if( any(allowed_fname_chars == label(i:i)) ) then
           l=l+1
           sh(l:l)=label(i:i)
        endif
     enddo

     write(fname,*) sh

     call tensor_free_mem(sh)

     fname = adjustl(trim(fname) // tns_ext)

  end function label_get_filename

  pure function BasicTensor_get_bg_stat(T) result(bg)
     implicit none
     logical                        :: bg
     class(BasicTensor), intent(in) :: T
     bg = T%bg_alloc
  end function BasicTensor_get_bg_stat

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the label of a tensor
  !Input:
  !       - label: the tensor label
  !Output:
  !       - self:  The BasicTensor
  pure subroutine BasicTensor_set_label(self,label)
     implicit none
     class(BasicTensor), intent(inout) :: self
     character*(*),intent(in)          :: label
     write(self%label,*) trim(label)
     self%label = adjustl(self%label)
  end subroutine BasicTensor_set_label

end module tensor_type_def_module
