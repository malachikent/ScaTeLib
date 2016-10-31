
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
     ! 
     function SweetTensor_get_element(self,idx) result(elm)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        integer, intent(in) :: idx(self%mode)
        real(tensor_dp)     :: elm
     end function SweetTensor_get_element
     ! 
     subroutine SweetTensor_set_element(self,idx,elm)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        integer, intent(in) :: idx(self%mode)
        real(tensor_dp),intent(in) :: elm
     end subroutine SweetTensor_set_element
     ! 
     subroutine SweetTensor_set_data_i(self,dat,order)
        import SweetTensor, tensor_dp
        implicit none
        class(SweetTensor)  :: self
        real(tensor_dp),intent(in)    :: dat(self%nelms)
        integer, optional, intent(in) :: order(self%mode)
     end subroutine SweetTensor_set_data_i
     ! 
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
     type(BasicWorkingTypeTensor),pointer :: a(:)
     !> offset for the first tile allocation to get a better load distribution
     integer :: new_offset = 0
     !> list of n logicals as indicator wheter an adress is free to allocate a new array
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
  public :: label_get_filename
  public :: get_free_address
  public :: BasicTensor_init_label
  public :: BasicTensor_free_label

  private

  !> definition of the persistent array 
  type(persistent_array), save :: p_arr
  !define this paramere here - otherwise uninitiated - Fix me please
  integer(8) ::  tensor_bytes_per_tensor = 8 !Warning Needs modification!

  contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2016
  !Intent: Initialize the label of a basic tensor
  !Output:
  !       -self: the BasicTensor for which the label 
  !              is initialized
  subroutine BasicTensor_init_label(self)
     implicit none
     class(BasicTensor) :: self
     allocate( self%label    )
     ! Set initial label empty
     write(self%label, *) ""
  end subroutine BasicTensor_init_label

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2016
  !Intent: Free the label of a basic tensor
  !Output:
  !       -self: the BasicTensor for which the label 
  !              is freed
  subroutine BasicTensor_free_label(self)
     implicit none
     class(BasicTensor) :: self
     deallocate( self%label    )
     self%label => null()
  end subroutine BasicTensor_free_label

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: Initialize all structures of a BasicTensor
  !Input:
  !       -n:  number of elements (on the local node)
  !       -bg: allocate it on the backgound buffer
  !Output:
  !       -self: the BasicTensor to be initialized
  subroutine BasicTensor_init_all(self,n,bg)
     implicit none
     integer(tensor_long_int), intent(in) :: n
     logical, optional, intent(in) :: bg
     class(BasicTensor) :: self
     call tensor_stack_push("BasicTensor_init_all")

     allocate( self%bg_alloc )

     ! set if another buffer space is used for the allocation
     self%bg_alloc =.false.
     if(present(bg))self%bg_alloc = bg

     call BasicTensor_init_label(self)

#ifdef VAR_MPI

     call tensor_alloc_mem( self%p,self%c,n,bg=bg)

#else
     call tensor_alloc_mem(self%p,n,bg=bg)
     self%c = c_loc(self%p(1))
#endif

     call tensor_stack_pop()
  end subroutine BasicTensor_init_all


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: Free all structures of a BasicTensor
  !Output:
  !       -self: the BasicTensor to be freed
  subroutine BasicTensor_free_all(self)
     implicit none
     class(BasicTensor) :: self
     call tensor_stack_push("BasicTensor_free_all")

#ifdef VAR_MPI

     call tensor_free_mem(self%p,self%c,bg=self%bg_alloc)

#else

     call tensor_free_mem(self%p,bg=self%bg_alloc)
     self%c = c_null_ptr

#endif

     deallocate( self%bg_alloc )
     self%bg_alloc   => null()

     call BasicTensor_free_label(self)


     call tensor_stack_pop()
  end subroutine BasicTensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: Initialize all structures of a SweetTensor
  !Input:
  !       -dims: dimensions in the modes
  !       -mode: mode of the SweetTensor
  !       -n:  number of elements (on the local node)
  !       -bg: allocate it on the backgound buffer
  !Output:
  !       -self: the SweetTensor to be initialized
  subroutine SweetTensor_init_all(self,dims,mode,n,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer(tensor_long_int), intent(in) :: n
     logical, optional, intent(in) :: bg
     class(SweetTensor) :: self
     call tensor_stack_push("SweetTensor_init_all")

     call SweetTensor_assoc(self,dims,mode)

     call BasicTensor_init_all(self,n,bg=bg)

     call tensor_stack_pop()
  end subroutine SweetTensor_init_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   December, 2015
  !Intent: Associate a SweetTensor to a Fortran array
  !Input:
  !       -dims: dimensions in the modes
  !       -mode: mode of the SweetTensor
  !Output:
  !       -self: the SweetTensor to be initialized
  subroutine SweetTensor_assoc(self,dims,mode)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     class(SweetTensor) :: self
     call tensor_stack_push("SweetTensor_assoc")

     allocate(self%mode)
     allocate(self%nelms)

     call tensor_alloc_mem(self%dims,mode)

     self%mode  = mode
     self%dims  = dims
     self%nelms = product(dims)

     call tensor_stack_pop()
  end subroutine SweetTensor_assoc

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: Free all structures of a SweetTensor
  !Output:
  !       -self: the SweetTensor to be freed
  subroutine SweetTensor_free_all(self)
     implicit none
     class(SweetTensor) :: self
     call tensor_stack_push("SweetTensor_free_all")

     call SweetTensor_deassoc(self)

     call BasicTensor_free_all(self)

     call tensor_stack_pop()
  end subroutine SweetTensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   December, 2015
  !Intent: Deassociate a SweetTensor from a Fortran array
  !Output:
  !       -self: the SweetTensor to be deassociated
  subroutine SweetTensor_deassoc(self)
     implicit none
     class(SweetTensor) :: self
     call tensor_stack_push("SweetTensor_deassoc")

     deallocate(self%mode)
     deallocate(self%nelms)

     self%mode  => null()
     self%nelms => null()

     call tensor_free_mem(self%dims)

     call tensor_stack_pop()
  end subroutine SweetTensor_deassoc


#ifdef VAR_MPI

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: intialize the mpi information for tensors
  !Input:
  !       -access_type: are we in a Master or all access phase
  !       -address: the local address in the p_arr
  !Output:
  !       -self: the mpi information type
  subroutine tensor_mpi_info_init_basic(self,access_type,address)
     implicit none
     class(tensor_mpi_info) :: self
     integer, intent(in)    :: access_type
     integer, intent(in)    :: address
     integer(tensor_mpi_kind) :: me
     logical :: master
     call tensor_stack_push("tensor_mpi_info_init_basic")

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

     call tensor_stack_pop()
  end subroutine tensor_mpi_info_init_basic

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: Open a window on a chunk of memory p
  !Input:
  !       -n:    the number of elements in the window
  !Output:
  !       -self: the mpi information type
  !       -p:    local chunk of memory (usually BasicTensor%p)
  subroutine tensor_mpi_info_open_window(self,p,n)
     implicit none
     class(tensor_mpi_info), intent(inout)   :: self
     real(tensor_dp), pointer, intent(inout) :: p(:)
     integer(tensor_long_int), intent(in)    :: n
     call tensor_stack_push("tensor_mpi_info_open_window")

     call tensor_mpi_win_create(p,self%w,n,tensor_work_comm) 

     call tensor_stack_pop()
  end subroutine tensor_mpi_info_open_window

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: close a window on a chunk of memory p
  !Output:
  !       -self: the mpi information type
  subroutine tensor_mpi_info_close_window(self)
     implicit none
     class(tensor_mpi_info), intent(inout) :: self
     call tensor_stack_push("tensor_mpi_info_close_window")

     call tensor_mpi_win_free(self%w)

     call tensor_stack_pop()
  end subroutine tensor_mpi_info_close_window

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August, 2015
  !Intent: free the mpi information for tensors
  !Output:
  !       -self: the mpi information type
  subroutine tensor_mpi_info_free(self)
     implicit none
     class(tensor_mpi_info) :: self
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("tensor_mpi_info_free")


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

     call tensor_get_rank(me)
     call set_free_address(self%addr(me+1))
     call tensor_free_mem(self%addr)

     call tensor_stack_pop()
  end subroutine tensor_mpi_info_free
#endif

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: get the file name of a tensor from the label. Disallowed
  !        characters are simply ignored. Allowed characters are 
  !        a-z, A-Z and 0-9 (see allowed_fname_chars)
  !Input:
  !       -label: the tensor label
  !Output:
  !       -fname: the resulting file name
  function label_get_filename(label) result(fname)
     implicit none
     character*(*), intent(in)     :: label
     character(tensor_name_length) :: fname

     integer :: i, j, l

     character,pointer :: sh(:)
     call tensor_stack_push("label_get_filename")

     ! count allowed elements, exclude the others
     l = 0
     do i=1,len(label); if( any(allowed_fname_chars == label(i:i)) ) l=l+1; enddo

     if(l==0)then
        call tensor_status_quit("No valid tensor label set",4949)
     endif

     if(tensor_name_length-l<len(tns_ext).or.len(label)>tensor_name_length)then
        call tensor_status_quit("Tensor label too long",4949)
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

     call tensor_stack_pop()
  end function label_get_filename

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: inquire wheter a tensor is allocated on the bg buffer
  !Input:
  !       -T:  the BasicTensor
  !Output:
  !       -bg: true if it is allocated on the bg, false otherwise
  pure function BasicTensor_get_bg_stat(T) result(bg)
     implicit none
     logical                        :: bg
     class(BasicTensor), intent(in) :: T
     bg = T%bg_alloc
  end function BasicTensor_get_bg_stat

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   back in 2013
  !Intent: routine to get a free address in the persistent array
  !Input:
  !       -occ_addr: mark the found free address as occupied
  !Output:
  !       -addr: true if it is allocated on the bg, false otherwise
  function get_free_address(occ_addr) result(addr)
     implicit none
     !> retrurn value with the address
     integer(tensor_standard_int) :: addr
     !> logical which tells the routine to set the value of the found address to occupied
     logical, intent(in) :: occ_addr
     call tensor_stack_push("get_free_address")

     if(count(p_arr%free_addr_on_node)==0)then
        call tensor_status_quit("max number of arrays in p_arr allocated, change&
           & the parameter n_arrays in lsutil/lspdm_tensor_operations.F90 and recompile",-1)
     endif

     FindAddr: do addr=1,n_arrays-count(p_arr%free_addr_on_node)+1

        if(p_arr%free_addr_on_node(addr))then

           if(occ_addr) p_arr%free_addr_on_node(addr) = .false.

           exit FindAddr

        endif

     enddo FindAddr

     call tensor_stack_pop()
  end function get_free_address

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: mark an address in the persistent array as free
  !Input:
  !       -addr: the address
  subroutine set_free_address(addr)
     implicit none
     integer(tensor_standard_int), intent(in) :: addr
     call tensor_stack_push("set_free_address")

     p_arr%free_addr_on_node(addr) = .true.

     call tensor_stack_pop()
  end subroutine set_free_address
end module tensor_type_def_module
