module tensor_mpi_operations_module

   use tensor_error_handler
   use tensor_parameters_module
   use tensor_counters_module
   use tensor_mpi_binding_module
   use tensor_mpi_interface_module
   use tensor_allocator_module, only: tensor_alloc_mem, tensor_free_mem

   public :: tensor_buffer_is_init
   public :: tensor_buffer
   public :: tensor_buffer_finalize
   public :: tensor_get_rank
   public :: tensor_get_size
   private

#ifdef VAR_MPI
   type tensor_mpi_buffer_type
      logical                       :: is_initialized = .false.
      integer(tensor_long_int) :: std_size       = 10000000
      integer(tensor_long_int) :: all_size       = 0
      integer(tensor_long_int) :: nmsg           = 0
      integer(tensor_mpi_kind) :: root           = -1
      integer(tensor_mpi_kind) :: comm           = -1
      integer(tensor_long_int) :: offset         = 0
      integer(tensor_long_int) :: nbytes         = 0
      character, pointer            :: buffer(:)      => null()
      character, pointer            :: tmp(:)         => null()
      contains
      procedure :: init_ => tensor_initialize_mpi_buffer
      procedure :: incr_ => tensor_mpi_buffer_increase_buffer
      procedure :: free_ => tensor_free_mpi_buffer
   end type tensor_mpi_buffer_type

   type(tensor_mpi_buffer_type), save :: tensor_mpi_buffer
#endif
   
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: add/read a double precision number to/from the buffer
  !Input:
  !       -n:         number of elements of the current data type 
  !                   (present not for single elements)
  !       -init_size: initialize the buffer with a certain size
  !       -root:      root for the buffer bcast
  !       -comm:      comm for the buffer bcast
  !       -finalize:  finalize the buffer operation
  !Output:
  !       -buffer: data to add/read
  interface tensor_buffer
#ifdef VAR_MPI
     module procedure tensor_buffer_dp_l, &
        & tensor_buffer_dp_s, &
        & tensor_buffer_dp, &
        & tensor_buffer_long_int_l, &
        & tensor_buffer_long_int_s, &
        & tensor_buffer_long_int, &
        & tensor_buffer_standard_int_l, &
        & tensor_buffer_standard_int_s, &
        & tensor_buffer_standard_int, &
        & tensor_buffer_log_l, &
        & tensor_buffer_log_s, &
        & tensor_buffer_log, &
        & tensor_buffer_char_l, &
        & tensor_buffer_char_s, &
        & tensor_buffer_char
#else
     module procedure tensor_buffer_dummy
#endif
  end interface tensor_buffer

  contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: get the rank of the current node
  !Output:
  !       -rank: rank of the current node
  !       -master: is it the master node (i.e. rank==0)
  subroutine tensor_get_rank(rank, master)
     implicit none
     integer(tensor_mpi_kind)  :: rank
     logical, optional, intent(out) :: master
     integer(tensor_mpi_kind), parameter :: root = 0
     call tensor_stack_push("tensor_get_rank")
#ifdef VAR_MPI
     if( tensor_work_comm /= tensor_comm_null)then
        call tensor_get_rank_for_comm(tensor_work_comm,rank)
     else
        rank=0
     endif
#else
     rank=0
#endif
     if(present(master)) master = ( rank == root )
     call tensor_stack_pop()
  end subroutine tensor_get_rank

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: get the size of the current communicator
  !Output:
  !       -size_: number of nodes on the current communicator
  subroutine tensor_get_size(size_)
     implicit none
     integer(tensor_mpi_kind) :: size_
     call tensor_stack_push("tensor_get_size")
#ifdef VAR_MPI
     if( tensor_work_comm /= tensor_comm_null)then
        call tensor_get_size_for_comm(tensor_work_comm,size_)
     else
        size_=1
     endif
#else
     size_=1
#endif
     call tensor_stack_pop()
  end subroutine tensor_get_size

  !Dummy routine to avoid warnings
  subroutine tensor_buffer_dummy()
     implicit none
  end subroutine tensor_buffer_dummy

#ifdef VAR_MPI
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: get the initialization status of the tensor_buffer
  !Output:
  !       -init: is there a buffer initialized
  function tensor_buffer_is_init() result(init)
     implicit none
     logical :: init
     call tensor_stack_push("tensor_buffer_is_init")
     init = tensor_mpi_buffer%is_initialized
     call tensor_stack_pop()
  end function tensor_buffer_is_init

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: initialize the mpi buffer
  !Input:
  !       -root: root for the buffer bcast
  !       -comm: communicator
  !Output:
  !       -this: the mpi_buffer
  !       -sze:  number of bytes allocated in the buffer
  subroutine tensor_initialize_mpi_buffer(this,sze,root,comm)
     implicit none
     class(tensor_mpi_buffer_type), intent(inout) :: this
     integer(tensor_long_int), intent(inout) :: sze
     integer(tensor_mpi_kind), intent(in)    :: root,comm
     integer(tensor_mpi_kind) :: rank
     call tensor_stack_push("tensor_initialize_mpi_buffer")

     call tensor_get_rank_for_comm(comm,rank)

     !RECIVER RECIEVE AT INITIALIZE
     if( rank /= root )then
        call tensor_mpi_bcast(sze,root,comm)
     endif

     call tensor_alloc_mem(this%buffer,sze)
     this%nbytes         = sze
     this%root           = root
     this%comm           = comm
     this%is_initialized = .true.
     this%offset         = 1

     if( rank /= root )then
        call tensor_mpi_bcast(tensor_mpi_buffer%buffer,sze,this%root,this%comm)
     endif

     call tensor_stack_pop()
  end subroutine tensor_initialize_mpi_buffer

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: free the mpi buffer
  !Input:
  !Output:
  !       -this: the mpi_buffer
  subroutine tensor_free_mpi_buffer(this)
     implicit none
     class(tensor_mpi_buffer_type), intent(inout) :: this
     integer(tensor_mpi_kind) :: rank
     integer(tensor_long_int) :: sze, as,nm
     call tensor_stack_push("tensor_free_mpi_buffer")

     call tensor_get_rank_for_comm(this%comm,rank)

     !SENDER SEND AT FINALIZE
     if( rank == this%root )then
        sze = tensor_mpi_buffer%offset - 1
        call tensor_mpi_bcast(sze,this%root,this%comm)
        call tensor_mpi_bcast(tensor_mpi_buffer%buffer,sze,this%root,this%comm)
     endif

     !calculate new standard message size
     this%nmsg     = this%nmsg + 1
     this%all_size = this%all_size + this%offset
     as = this%all_size; nm = this%nmsg
     this%std_size = ceiling(float(as)/float(nm))

     !fee and set standard values
     call tensor_free_mem(this%buffer)
     this%nbytes         = 0
     this%root           = -1
     this%comm           = -1
     this%is_initialized = .false.
     this%offset         = 0

     call tensor_stack_pop()
  end subroutine tensor_free_mpi_buffer

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: increase the buffer
  !Input:
  !       -inc:  missing size
  !Output:
  !       -this: the mpi_buffer
  subroutine tensor_mpi_buffer_increase_buffer(this,inc)
     implicit none
     class(tensor_mpi_buffer_type), intent(inout) :: this
     integer(tensor_long_int), intent(in)    :: inc
     integer(tensor_long_int) :: oldbytes
     call tensor_stack_push("tensor_mpi_buffer_increase_buffer")
#ifdef VAR_DEBUG
     call tensor_warning(,"increasing MPI buffer")
#endif

     oldbytes     = this%nbytes

     call tensor_alloc_mem(this%tmp,this%nbytes)

     this%tmp     = this%buffer
     this%nbytes  = this%nbytes + max(this%std_size,inc)

     call tensor_free_mem(this%buffer)
     call tensor_alloc_mem(this%buffer,this%nbytes)

     this%buffer(1:oldbytes) = this%tmp

     call tensor_free_mem(this%tmp)
     call tensor_stack_pop()
  end subroutine tensor_mpi_buffer_increase_buffer

  ! Wrapper
  subroutine tensor_buffer_dp(buffer,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), parameter :: datatype = tensor_dp
     real(tensor_dp) :: buffer
     real(tensor_dp) :: buf(1)
     integer, intent(in), optional :: init_size
     logical, optional :: finalize

#ifdef USE_MPI_MOD_F08
     type(MPI_Comm),intent(in),optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#else
     integer(tensor_mpi_kind),intent(in), optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#endif

     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: i, j, c
     call tensor_stack_push("tensor_buffer_dp")

     if(present(comm))then
        c = comm
        if( present(root))then
           j = root
        else
           call tensor_status_quit("comm and root need to be given at first call",22)
        endif
     else if(tensor_mpi_buffer%is_initialized)then
        c = tensor_mpi_buffer%comm
        j = tensor_mpi_buffer%root
     else
        call tensor_status_quit("buffer needs to be initialized or comm given at first call",22)
     endif

     call tensor_get_rank_for_comm(c,i)

     n=1
     buf(1) = buffer
     call tensor_buffer_dp_l(buf,n,init_size=init_size,root=root,comm=comm,finalize=finalize)

     if(i /= j) buffer = buf(1)
     call tensor_stack_pop()
  end subroutine tensor_buffer_dp
  ! Wrapper
  subroutine tensor_buffer_dp_l(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_dp
     character(18), parameter                 :: srname   = "tensor_buffer_dp_l"
     real(tensor_dp) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_dp_l
  ! Wrapper
  subroutine tensor_buffer_dp_s(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_standard_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_dp
     character(18), parameter                 :: srname   = "tensor_buffer_dp_s"
     real(tensor_dp) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_dp_s
  ! Wrapper
  subroutine tensor_buffer_long_int(buffer,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), parameter :: datatype = tensor_long_int
     integer(tensor_long_int) :: buffer
     integer(tensor_long_int) :: buf(1)
     integer, intent(in), optional :: init_size
     logical, optional :: finalize

#ifdef USE_MPI_MOD_F08
     type(MPI_Comm),intent(in),optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#else
     integer(tensor_mpi_kind),intent(in), optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#endif

     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: i, j, c
     call tensor_stack_push("tensor_buffer_long_int")

     if(present(comm))then
        c = comm
        if( present(root))then
           j = root
        else
           call tensor_status_quit("comm and root need to be given at first call",22)
        endif
     else if(tensor_mpi_buffer%is_initialized)then
        c = tensor_mpi_buffer%comm
        j = tensor_mpi_buffer%root
     else
        call tensor_status_quit("buffer needs to be initialized or comm given at first call",22)
     endif

     call tensor_get_rank_for_comm(c,i)

     n=1
     buf(1) = buffer
     call tensor_buffer_long_int_l(buf,n,init_size=init_size,root=root,comm=comm,finalize=finalize)
     if(i /= j) buffer = buf(1)
     call tensor_stack_pop()
  end subroutine tensor_buffer_long_int
  ! Wrapper
  subroutine tensor_buffer_long_int_l(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_long_int
     character(24), parameter                 :: srname   = "tensor_buffer_long_int_l"
     integer(tensor_long_int) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_long_int_l
  ! Wrapper
  subroutine tensor_buffer_long_int_s(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_standard_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_long_int
     character(24), parameter                 :: srname   = "tensor_buffer_long_int_s"
     integer(tensor_long_int) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_long_int_s
  ! Wrapper
  subroutine tensor_buffer_standard_int(buffer,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), parameter :: datatype = tensor_standard_int
     integer(tensor_standard_int) :: buffer
     integer(tensor_standard_int) :: buf(1)
     integer, intent(in), optional :: init_size
     logical, optional :: finalize

#ifdef USE_MPI_MOD_F08
     type(MPI_Comm),intent(in),optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#else
     integer(tensor_mpi_kind),intent(in), optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#endif

     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: i, j, c
     call tensor_stack_push("tensor_buffer_standard_int")

     if(present(comm))then
        c = comm
        if( present(root))then
           j = root
        else
           call tensor_status_quit("comm and root need to be given at first call",22)
        endif
     else if(tensor_mpi_buffer%is_initialized)then
        c = tensor_mpi_buffer%comm
        j = tensor_mpi_buffer%root
     else
        call tensor_status_quit("buffer needs to be initialized or comm given at first call",22)
     endif

     call tensor_get_rank_for_comm(c,i)

     n=1
     buf(1) = buffer
     call tensor_buffer_standard_int_l(buf,n,init_size=init_size,root=root,comm=comm,finalize=finalize)
     if(i /= j) buffer = buf(1)
     call tensor_stack_pop()
  end subroutine tensor_buffer_standard_int
  ! Wrapper
  subroutine tensor_buffer_standard_int_l(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_standard_int
     character(28), parameter                 :: srname   = "tensor_buffer_standard_int_l"
     integer(tensor_standard_int) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_standard_int_l
  ! Wrapper
  subroutine tensor_buffer_standard_int_s(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_standard_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_standard_int
     character(28), parameter                 :: srname   = "tensor_buffer_standard_int_s"
     integer(tensor_standard_int) :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_standard_int_s
  ! Wrapper
  subroutine tensor_buffer_log(buffer,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), parameter :: datatype = tensor_log
     logical :: buffer
     logical :: buf(1)
     integer, intent(in), optional :: init_size
     logical, optional :: finalize

#ifdef USE_MPI_MOD_F08
     type(MPI_Comm),intent(in),optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#else
     integer(tensor_mpi_kind),intent(in), optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#endif

     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: i, j, c
     call tensor_stack_push("tensor_buffer_log")

     if(present(comm))then
        c = comm
        if( present(root))then
           j = root
        else
           call tensor_status_quit("comm and root need to be given at first call",22)
        endif
     else if(tensor_mpi_buffer%is_initialized)then
        c = tensor_mpi_buffer%comm
        j = tensor_mpi_buffer%root
     else
        call tensor_status_quit("buffer needs to be initialized or comm given at first call",22)
     endif

     call tensor_get_rank_for_comm(c,i)

     n=1
     buf(1) = buffer
     call tensor_buffer_log_l(buf,n,init_size=init_size,root=root,comm=comm,finalize=finalize)
     if(i /= j) buffer = buf(1)
     call tensor_stack_pop()
  end subroutine tensor_buffer_log
  ! Wrapper
  subroutine tensor_buffer_log_l(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_log
     character(19), parameter                 :: srname = "tensor_buffer_log_l"
     logical :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_log_l
  ! Wrapper
  subroutine tensor_buffer_log_s(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_standard_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_log
     character(19), parameter                 :: srname = "tensor_buffer_log_s"
     logical :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_log_s
  ! Wrapper
  subroutine tensor_buffer_char(buffer,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), parameter :: datatype = tensor_char_size
     character*(*) :: buffer
     character :: buf(len(buffer))
     integer, intent(in), optional :: init_size
     logical, optional :: finalize

#ifdef USE_MPI_MOD_F08
     type(MPI_Comm),intent(in),optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#else
     integer(tensor_mpi_kind),intent(in), optional :: comm
     integer(tensor_mpi_kind),intent(in), optional :: root
#endif

     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: i, j, c
     call tensor_stack_push("tensor_buffer_char")

     if(present(comm))then
        c=comm
        if( present(root))then
           j = root
        else
           call tensor_status_quit("comm and root need to be given at first call",22)
        endif
     else if(tensor_mpi_buffer%is_initialized)then
        c = tensor_mpi_buffer%comm
        j = tensor_mpi_buffer%root
     else
        call tensor_status_quit("buffer needs to be initialized or comm given at first call",22)
     endif

     call tensor_get_rank_for_comm(c,i)

     n   = len(buffer,kind=tensor_long_int)
     buf = transfer(buffer,buf)
     call tensor_buffer_char_l(buf,n,init_size=init_size,root=root,comm=comm,finalize=finalize)
     if(i /= j) buffer = transfer(buf,buffer)

     call tensor_stack_pop()
  end subroutine tensor_buffer_char
  ! Wrapper
  subroutine tensor_buffer_char_l(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_long_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_char_size
     character(20), parameter                 :: srname = "tensor_buffer_char_l"
     character :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_char_l
  ! Wrapper
  subroutine tensor_buffer_char_s(buffer,n1,init_size,root,comm,finalize)
     implicit none
     integer(tensor_standard_int), intent(in) :: n1
     integer(tensor_long_int), parameter :: datatype = tensor_char_size
     character(20), parameter                 :: srname = "tensor_buffer_char_s"
     character :: buffer(n1)
     include "tensor_buffer_body.inc"
  end subroutine tensor_buffer_char_s

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: explicit finalization routine of the buffer
  subroutine tensor_buffer_finalize()
     implicit none
     !integer, intent(in), optional :: init_size
     !logical, optional, intent(in) :: finalize

     !#ifdef USE_MPI_MOD_F08
     !      type(MPI_Comm),intent(in),optional :: comm
     !      integer(tensor_mpi_kind),intent(in), optional :: root
     !#else
     !integer(tensor_mpi_kind),intent(in), optional :: comm
     !integer(tensor_mpi_kind),intent(in), optional :: root
     !#endif

     integer(tensor_long_int) :: isize, tsize
     integer(tensor_long_int) :: b,e,n
     integer(tensor_mpi_kind) :: r, c, rank
     logical :: fin
     call tensor_stack_push("tensor_buffer_finalize")

     !if(tensor_mpi_buffer%is_initialized)then
     !   r = tensor_mpi_buffer%root
     !   c = tensor_mpi_buffer%comm
     !   if(present(root).or.present(comm))then
     !      call tensor_status_quit("ERROR(tensor_buffer_add): void tensor buffer needs init OR free info",33)
     !   endif
     !else if(present(root).and.present(comm))then
     !   if(present(finalize))then
     !      call tensor_status_quit("ERROR(tensor_buffer_add): void tensor buffer needs init OR free info",33)
     !   endif
     !   r     = root
     !   c     = comm
     !   isize = tensor_mpi_buffer%std_size
     !else
     !   call tensor_status_quit("ERROR(tensor_buffer_add): root and comm need to/can be specified in the FIRST call, only",33)
     !endif

     !call tensor_get_rank_for_comm(c,rank)

     fin = .true.
     !if(present(finalize))then
     !   fin = finalize
     !else
     !   if(.not. tensor_mpi_buffer%is_initialized)then
     !      call tensor_status_quit("ERROR(tensor_buffer_add): void tensor buffer needs init OR free info",33)
     !   endif
     !endif
     !if(present(init_size)) isize = init_size


     !if(.not.tensor_mpi_buffer%is_initialized)then
     !   call tensor_mpi_buffer%init_(isize,r,c)
     !else if(present(init_size))then
     !   call tensor_status_quit("ERROR(tensor_buffer_add): buffer is already initialized, the buffer size is unnecessary",33)
     !endif

     if(fin) then
        call tensor_mpi_buffer%free_()
     endif
     call tensor_stack_pop()
  end subroutine tensor_buffer_finalize
  !ENDIF VAR_MPI
#endif

end module tensor_mpi_operations_module
