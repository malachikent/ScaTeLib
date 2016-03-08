!> @file
!> This is the file where all higher order pdm operations should go, especially,
!everything that has to do with arrays, allocating, feeing and so on, the one
!sided wrappers should go to lspdm_base_module
!> \author Patrick Ettenhuber
!> \date April 2013
module tensor_pdm_operations_simple_module
  use,intrinsic :: iso_c_binding,only:c_f_pointer,c_loc

  use get_idx_mod
  use tensor_type_def_module
  use tensor_error_handler
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_mpi_binding_module
  use tensor_bg_buf_module
  use tensor_buffer_handling_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_allocator_module
  use tensor_type_allocator_module
  use reorder_frontend_module

  use tensor_basic_module
  use tensor_pdm_basic_module
  use tensor_pdm_jobs_module

  use tensor_DenseTensor_type_module
  use tensor_TiledTensor_type_module

#ifdef VAR_MPI
  use TiledDistributedTensor_get_tile_module
  use TiledDistributedTensor_put_tile_module
  use TiledDistributedTensor_acc_tile_module
#endif

  !INTERFACES
  !**********
#ifdef VAR_MPI
  ! Interface to lock an MPI window
  interface BasicTensor_lock_win
     module procedure tensor_class_lock_win8, &
                    & tensor_class_lock_win4
  end interface BasicTensor_lock_win

  ! Interface to flush an MPI window
  interface BasicTensor_flush_win
     module procedure TiledDistributedTensor_flush_win
  end interface BasicTensor_flush_win

!!!  !interface tensor_scatter
!!!  !   module procedure tensor_scatter_old, TiledDistributedTensor_scatter
!!!  !end interface tensor_scatter
!!!
!!!  !interface tensor_gather
!!!  !   module procedure tensor_gather_old, TiledDistributedTensor_gather
!!!  !end interface tensor_gather
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
  ! abstract interfaces for adding and putting
  abstract interface
     ! General acc/put interface
     subroutine put_acc_tile_c(arr,globtilenr,fort,nelms,flush_it,req)
        import TiledDistributedTensor,tensor_long_int, tensor_dp, tensor_mpi_kind
        implicit none
        type(TiledDistributedTensor),intent(in) :: arr
        integer(tensor_long_int),intent(in) :: globtilenr
        integer(tensor_long_int),intent(in) :: nelms
        real(tensor_dp),intent(inout) :: fort(nelms)
        logical, optional, intent(in) :: flush_it
        integer(tensor_mpi_kind),intent(inout), optional :: req
     end subroutine put_acc_tile_c
  end interface
#endif
#endif


  type tensor_async_buffer
     integer :: n
     integer, pointer :: i(:) => null()
     logical, pointer :: l(:) => null()
     logical, pointer :: f(:) => null()
!     contains
!     procedure :: init       => tensor_async_buffer_initialize
!     procedure :: free       => tensor_async_buffer_free
!     procedure :: check_l    => tensor_async_buffer_check_no_l
!     procedure :: find       => tensor_async_buf_find_tile_pos_in_buf
!#if defined(VAR_TENSOR_CLASS) && defined(VAR_MPI)
!     procedure :: tile_here  => tensor_async_buf_make_sure_tile_is_here
!#endif
  end type tensor_async_buffer

  ! synchronize the slaves and the master for PDM jobs
  interface pdm_tensor_sync
     module procedure pdm_tensor_sync_new, &
                    & pdm_tensor_sync_wrapper0, &
                    & pdm_tensor_sync_wrapper1, &
                    & pdm_tensor_sync_wrapper2, &
                    & pdm_tensor_sync_wrapper3, &
                    & pdm_tensor_sync_wrapper4
  end interface pdm_tensor_sync

  contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   beginning 2012
  !Intent: small print norm routine
  !Input:
  !       -a: double precision array
  !       -n: number of elements in the array
  !Output:
  !       -norm: result
  subroutine pn(a,n,norm)
     implicit none
     integer,intent(in) :: n
     real(tensor_dp), intent(in) :: a(n)
     real(tensor_dp), intent(out), optional :: norm
     integer :: i
     real(tensor_dp) :: nrm
     call tensor_stack_push("pn")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     nrm = 0.0E0_tensor_dp
     do i=1,n
        nrm=nrm+a(i)*a(i)
     enddo
     nrm = sqrt(nrm)
     if(present(norm)) then
        norm = nrm
     else
        print *,"NORM:",nrm
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine pn

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: find the position of a tile in a buffer space
  !Input:
  !       -tilenr: the global tile number
  !       -buf:    integer array of tile numbers
  !       -nbuffs: number of positions in the buffer
  !Output:
  !       -pos:    position of tilenr in buf
  !       -found:  did we find the tile at all
  subroutine find_tile_pos_in_buf(tilenr,buf,nbuffs,pos,found)
     implicit none
     integer(tensor_standard_int), intent(in)  :: tilenr
     integer, intent(in)  :: nbuffs
     integer, intent(in)  :: buf(nbuffs)
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i
     call tensor_stack_push("find_tile_pos_in_buf")

     found = .false.
     do i=1,nbuffs
        if(buf(i)==tilenr)then
           pos   = i
           found = .true.
           exit
        endif
     enddo

     call tensor_stack_pop()
  end subroutine find_tile_pos_in_buf

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: find the position of a tile in a tensor_async_buf type
  !Input:
  !       -tilenr: the global tile number
  !       -buf:    tensor_async_buf type input
  !Output:
  !       -pos:    position of tilenr in buf
  !       -found:  did we find the tile at all
  subroutine tensor_async_buf_find_tile_pos_in_buf(buf,tilenr,pos,found)
     implicit none
     class(tensor_async_buffer) :: buf
     integer, intent(in)  :: tilenr
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i
     call tensor_stack_push("tensor_async_buf_find_tile_pos_in_buf")

     found = .false.
     do i=1,buf%n
        if(buf%i(i)==tilenr)then
           pos   = i
           found = .true.
           exit
        endif
     enddo

     call tensor_stack_pop()
  end subroutine tensor_async_buf_find_tile_pos_in_buf

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: find a free position in the buffer
  !Input:
  !       -buf:    integer array of tile numbers
  !       -nbuffs: number of positions in the buffer
  !Output:
  !       -pos:    free position
  !       -found:  did we find a free position at all
  subroutine find_free_pos_in_buf(buf,nbuffs,pos,found)
     implicit none
     integer, intent(in)  :: nbuffs
     logical, intent(in)  :: buf(nbuffs)
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i
     call tensor_stack_push("find_free_pos_in_buf")

     found = .false.
     do i=1,nbuffs
        if(.not.buf(i))then
           pos   = i
           found = .true.
           exit
        endif
     enddo

     call tensor_stack_pop()
  end subroutine find_free_pos_in_buf

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: check if a tile needs to be fetched remotely or 
  !        if the tile is still in the local buffer
  !Input:
  !       -tilenr: the global tile number
  !       -buf:    integer array of tile numbers
  !       -nbuffs: number of positions in the buffer
  !Output:
  !       -NewN:   new needed => fetch it again
  !       -pos:    position of tilenr in buf
  !       -set_needed: set the buffer space to occupied
  subroutine check_if_new_instance_needed(tilenr,buf,nbuffs,NewN,pos,set_needed)
     implicit none
     integer, intent(in)  :: tilenr
     integer, intent(in)  :: nbuffs
     integer, intent(in)  :: buf(nbuffs)
     logical, intent(out) :: NewN
     integer, intent(out), optional :: pos
     logical, intent(inout), optional :: set_needed(nbuffs)
     logical :: found
     integer :: pos_int
     integer(tensor_standard_int) :: tnr
     call tensor_stack_push("check_if_new_instance_needed")
     tnr = tilenr

     call find_tile_pos_in_buf(tnr,buf,nbuffs,pos_int,found) 

     NewN = ( .not. found )

     if(present(pos)) pos = pos_int

     if(present(set_needed))then
        if( found ) set_needed(pos_int) = .true.
     endif

     call tensor_stack_pop()
  end subroutine check_if_new_instance_needed

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: tensor mpi barrier, synchronize the nodes
  !Input:
  !       -call_slaves: call the slaves in a master access phase.
  !                     This argument is the answer to the question
  !                     "Are we in a master access phase?"
  subroutine tensor_barrier(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("tensor_barrier")
#ifdef VAR_MPI
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
     if(me==root.and.call_slaves) then
        call pdm_tensor_sync(JOB_BARRIER)
     endif

     call tensor_mpi_barrier(tensor_work_comm)
#endif
     call tensor_stack_pop()
  end subroutine tensor_barrier

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: initialize an async buffer type
  !Input:
  !       -n: number of buffer spaces
  !Output:
  !       -buf: tensor_async_buffer 
  subroutine tensor_async_buffer_initialize(buf,n)
     implicit none
     class(tensor_async_buffer) :: buf
     integer, intent(in)        :: n
     call tensor_stack_push("tensor_async_buffer_initialize")

     buf%n = n
     call tensor_alloc_mem(buf%i,n)
     call tensor_alloc_mem(buf%l,n)
     call tensor_alloc_mem(buf%f,n)

     buf%i = -1
     buf%l = .false.

     call tensor_stack_pop()
  end subroutine tensor_async_buffer_initialize

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: check that there is no occupied space anymore
  !Input:
  !       -buf: tensor_async_buffer 
  subroutine tensor_async_buffer_check_no_l(buf)
     implicit none
     class(tensor_async_buffer) :: buf
     call tensor_stack_push("tensor_async_buffer_check_no_l")

     if( any(buf%l) ) then
       print *,"Buffer needed",buf%l
       call tensor_status_quit(".true. found",-1)
     endif

     call tensor_stack_pop()
  end subroutine tensor_async_buffer_check_no_l

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: free the async buffer handle
  !Input:
  !       -buf: tensor_async_buffer 
  subroutine tensor_async_buffer_free(buf)
     implicit none
     class(tensor_async_buffer) :: buf
     call tensor_stack_push("tensor_async_buffer_free")

     buf%n = 0
     call tensor_free_mem(buf%i)
     call tensor_free_mem(buf%l)
     call tensor_free_mem(buf%f)

     call tensor_stack_pop()
  end subroutine tensor_async_buffer_free


  !> \brief calculate the default tile-dimensions for the tiled dirtributed
  !array. default tile dimensions are currently a compromize between data
  !distribution and communication cost, it is cheaper to communicate large
  !chunks than many of them
  !> \author Patrick Ettenhuber
  !> \date march 2013
  subroutine tensor_default_batches(dims,nmodes,tdim,div)
     implicit none
     !> mode of the array
     integer :: nmodes
     !> dimensions in the modes
     integer :: dims(nmodes)
     !> divisor the last dimension whic is slict
     integer,intent(inout) :: div
     !> tdim output 
     integer(tensor_standard_int) :: tdim(nmodes)
     integer :: i,j
     integer(tensor_mpi_kind) :: nlocalnodes
     integer :: cdims
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("tensor_default_batches")

     tdim = DEFAULT_TDIM

     call tensor_stack_pop()
  end subroutine tensor_default_batches

  !> \brief intitialize storage room for the tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date May 2013
  subroutine init_persistent_array()
     implicit none
     integer :: i
     call tensor_stack_push("init_persistent_array")

     !call tensor_allocate_tensor_1d(p_arr%a,int(n_arrays,kind=tensor_long_int))
     ! TODO: replace this by a proper call like the upper
     allocate(p_arr%a(n_arrays))
     call tensor_alloc_mem(p_arr%free_addr_on_node,n_arrays)


     do i = 1, n_arrays
        p_arr%free_addr_on_node(i) = .true.
        !call tensor_reset_value_defaults(p_arr%a(i)) 
        !call tensor_nullify_pointers(p_arr%a(i)) 
     end do

     !set defaults for comm buffer
     gm_buf%n    = 0
     gm_buf%init = .false.
     call tensor_stack_pop()
  end subroutine init_persistent_array
  !>  \brief free storage room for the tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date May 2013
  subroutine free_persistent_array()
     implicit none
     integer :: i
     call tensor_stack_push("free_persistent_array")
     if(associated(p_arr%a))then

        !do i = 1, n_arrays
        !   call tensor_reset_value_defaults(p_arr%a(i)) 
        !   call tensor_nullify_pointers(p_arr%a(i)) 
        !end do

        !call tensor_free_tensor_1d(p_arr%a)
        ! TODO: replace this like above
        deallocate(p_arr%a)

     endif

     if(associated(p_arr%free_addr_on_node))then
        call tensor_free_mem(p_arr%free_addr_on_node)
     endif

     call tensor_stack_pop()
  end subroutine free_persistent_array

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   some time 2013
  !Intent: reset the persisten array
  subroutine new_group_reset_persistent_array
     implicit none
     call tensor_stack_push("new_group_reset_persistent_array")
     p_arr%new_offset = 0
     call tensor_stack_pop()
  end subroutine new_group_reset_persistent_array


  ! initalizing the global buffer array
  subroutine lspdm_init_global_buffer(call_slaves_from_slaveroutine)
     implicit none
     logical, intent(in) :: call_slaves_from_slaveroutine
     integer(tensor_mpi_kind) :: me
     integer :: i, checked
     integer(tensor_long_int) :: nelms
     call tensor_stack_push("lspdm_init_global_buffer")

     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)

     if( me == 0 .and. call_slaves_from_slaveroutine )then
        call pdm_tensor_sync(JOB_LSPDM_INIT_GLOBAL_BUFFER)
     endif

#endif
     call tensor_status_quit("needs to be reimplemented",-1)

     if( gm_buf%init )then
        call tensor_status_quit("global buffer already initialized",-1)
     endif

     !Find the buffer size based on the allocated arrays
     checked  = 0
     nelms    = 0
     gm_buf%n = 0
     LoopAllAllocd: do i=1,n_arrays

        if(.not.p_arr%free_addr_on_node(i))then
           !if(p_arr%a(i)%itype==TT_TiledDistributedTensor.or.p_arr%a(i)%itype==TT_TiledReplicatedTensor)then

              !nelms = max(nelms,long1*2*p_arr%a(i)%tsize)

              !counter for fast exit
              checked = checked + 1
           !endif
        endif

        if(checked>=(n_arrays-count(p_arr%free_addr_on_node))) exit LoopAllAllocd

     enddo LoopAllAllocd

     call lspdm_reinit_global_buffer(nelms)

     gm_buf%init = .true.

     call tensor_stack_pop()
  end subroutine lspdm_init_global_buffer

  ! reinitialize the global buffer
  subroutine lspdm_reinit_global_buffer(nelms)
     implicit none
     integer(tensor_long_int), intent(in) :: nelms
     call tensor_stack_push("lspdm_reinit_global_buffer")

     if(nelms > gm_buf%n)then

        if((8.0E0_tensor_dp*nelms)/(1024.0**2) > 500.0E0_tensor_dp)then
           call tensor_warning("buffer more than 500MB. Smaller tiles or switching off the background buffer prevent&
              & this warning")
        endif

        if( associated(gm_buf%buf) ) call tensor_free_mem(gm_buf%buf)

        gm_buf%n = nelms

        call tensor_alloc_mem(gm_buf%buf,gm_buf%n)

     endif

     call tensor_stack_pop()
  end subroutine lspdm_reinit_global_buffer

  ! freeing the global buffer array
  subroutine lspdm_free_global_buffer(call_slaves_from_slaveroutine)
     implicit none
     logical, intent(in) :: call_slaves_from_slaveroutine
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("lspdm_free_global_buffer")

     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)

     if( me == 0 .and. call_slaves_from_slaveroutine )then
        call pdm_tensor_sync(JOB_LSPDM_FREE_GLOBAL_BUFFER)
     endif

#endif

     if( .not. gm_buf%init )then
        call tensor_status_quit("global buffer not initialized",-1)
     endif

     if(associated(gm_buf%buf))then
        call tensor_free_mem(gm_buf%buf)
     endif

     gm_buf%n    = 0
     gm_buf%init = .false.
     call tensor_stack_pop()
  end subroutine lspdm_free_global_buffer


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March, 2015
  !Intent: Set the job number used in the host program 
  !        to call pdm_tensor_slave
  !Input:
  !       -signal_idx: the broadcast signal
  subroutine set_signal_for_slaves(signal_idx)
     implicit none
     integer, intent(in) :: signal_idx
     call tensor_stack_push("set_signal_for_slaves")
     TENSOR_SLAVES_TO_SLAVE_ROUTINE = signal_idx
     call tensor_stack_pop()
  end subroutine set_signal_for_slaves


  subroutine print_mem_per_node(output,allaccs,infoonmaster,narr_allocd)
     implicit none
     integer, intent(in) :: output
     logical,intent(in)  :: allaccs
     integer(tensor_long_int), parameter :: nmeminfo = 9
     integer(tensor_long_int),optional  :: infoonmaster(:)
     integer(tensor_long_int),optional  :: narr_allocd(:)
     integer(tensor_long_int) :: get_mem(nmeminfo)
     integer(tensor_mpi_kind) :: i
     integer :: allallocd
     logical :: master
     real(tensor_dp) :: mb_acc,mb_put,mb_get,total(9),speed_acc,speed_get,speed_put
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("print_mem_per_node")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     master = (me==root)

     if(present(infoonmaster))then
        if(size(infoonmaster) < nmeminfo*nnod)then
           call tensor_status_quit("infoonmaster too small",83)
        endif
     endif
     if(present(narr_allocd))then
        if(size(narr_allocd) < nnod)then
           call tensor_status_quit("narr_allocd too small",83)
        endif
     endif
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     !NODE SPECIFIC ONE-SIDED INFO!!!!!!!
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     mb_acc = (bytes_transferred_acc*1.0E0_tensor_dp)/(1024.0**2)
     mb_put = (bytes_transferred_put*1.0E0_tensor_dp)/(1024.0**2) 
     mb_get = (bytes_transferred_get*1.0E0_tensor_dp)/(1024.0**2)
     speed_acc=0.0E0_tensor_dp
     speed_put=0.0E0_tensor_dp
     speed_get=0.0E0_tensor_dp
     if(time_pdm_acc/=0.0E0_tensor_dp)speed_acc=mb_acc/time_pdm_acc
     if(time_pdm_put/=0.0E0_tensor_dp)speed_put=mb_put/time_pdm_put
     if(time_pdm_get/=0.0E0_tensor_dp)speed_get=mb_get/time_pdm_get

     if(.not.present(infoonmaster))then
        if(master.and..not.allaccs)then
           call pdm_tensor_sync(JOB_PRINT_MEM_INFO1)
        endif
        do i=1,nnod
           if(me+1==i)then
              write(*,'("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")')
              write(*,'("Printing memory information for rank",I3)') me
              write(*,'("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")')
              call tensor_print_memory_currents(output)
              write(*,'("")')
              write(*,'(" Printing one-sided transfer information for rank",I3)') me
              write(*,'(" ***************************************************")')
              write(*,'(I6," acc: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.4," MB/s")') &
                 &nmsg_acc,mb_acc,time_pdm_acc,speed_acc
              write(*,'(I6," put: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.4," MB/s")') &
                 &nmsg_put,mb_put,time_pdm_put,speed_put
              write(*,'(I6," get: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.4," MB/s")') &
                 &nmsg_get,mb_get,time_pdm_get,speed_get
              write(*,'(" currently",I4," Tensors allocated")') n_arrays-count(p_arr%free_addr_on_node)
              write(*,'("")')
           endif
           call tensor_mpi_barrier(tensor_work_comm)
        enddo
     else
        if(master.and..not.allaccs)then
           call pdm_tensor_sync(JOB_PRINT_MEM_INFO2)
        endif

        call tensor_print_memory_currents(output,get_mem)

        infoonmaster(me*nmeminfo+1:me*nmeminfo+nmeminfo)=get_mem(1:nmeminfo)

        if(present(narr_allocd))then
           narr_allocd(me+1) = n_arrays-count(p_arr%free_addr_on_node)
           call tensor_mpi_allreduce(narr_allocd,nnod,tensor_work_comm)
        endif
        call tensor_mpi_allreduce(infoonmaster,nmeminfo*nnod,tensor_work_comm)

     endif


     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     !TOTAL ONE-SIDED INFO!!!!!!!!!!!!!!!
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

     total(1) = mb_acc
     total(2) = mb_put
     total(3) = mb_get
     total(4) = time_pdm_acc
     total(5) = time_pdm_put
     total(6) = time_pdm_get
     total(7) = nmsg_acc*1.0E0_tensor_dp
     total(8) = nmsg_put*1.0E0_tensor_dp
     total(9) = nmsg_get*1.0E0_tensor_dp
     call tensor_mpi_reduce(total,9,root,tensor_work_comm)
     if(master)then
        speed_acc=0.0E0_tensor_dp
        speed_put=0.0E0_tensor_dp
        speed_get=0.0E0_tensor_dp
        if(total(4)/=0.0E0_tensor_dp)speed_acc=total(1)/total(4)
        if(total(5)/=0.0E0_tensor_dp)speed_put=total(2)/total(5)
        if(total(6)/=0.0E0_tensor_dp)speed_get=total(3)/total(6)
        if(.not.present(infoonmaster))then
           write(*,'("")')
           write(*,'("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")')
           write(*,'("Printing one-sided transfer information summary")')
           write(*,'("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")')
           write(*,'(I9," Total acc: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.8," MB/s")') &
              &int(total(7)),total(1),total(4),speed_acc
           write(*,'(I9," Total put: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.8," MB/s")') &
              &int(total(8)),total(2),total(5),speed_put
           write(*,'(I9," Total get: ",f15.4," MB in ",f15.4," s, bandwidth ",f15.8," MB/s")') &
              &int(total(9)),total(3),total(6),speed_get
        endif
     endif
     call tensor_stack_pop()
#endif
  end subroutine print_mem_per_node


#ifdef VAR_TENSOR_CLASS
  function get_tensor_from_parr_new(addr) result(T)
     implicit none
     !> the address of the array to extract
     integer,intent(in) :: addr
     !> array extracted from persisten array 
     class(BasicTensor), pointer :: T
     call tensor_stack_push("get_tensor_from_parr_new")
     T => p_arr%a(addr)%p
     call tensor_stack_pop()
  end function get_tensor_from_parr_new

  subroutine pdm_tensor_sync_wrapper0(job)
     implicit none
     integer                                  :: job
     integer                                  :: i,n
     integer(tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_stack_push("pdm_tensor_sync_wrapper0")

     call tensor_get_rank(me,master)
     if(.not.master) call tensor_status_quit("need to be master",-1)

     n = 0

     call pdm_tensor_sync_new(job,W,n)

     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_wrapper0
  subroutine pdm_tensor_sync_wrapper1(job,T)
     implicit none
     integer                                 :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_stack_push("pdm_tensor_sync_wrapper1")
     call tensor_get_rank(me,master)
     if(.not.master) call tensor_status_quit("need to be master",-1)

     n = 1

     allocate(W(n))
     do i = 1, n
        W(i)%p => T
     enddo

     call pdm_tensor_sync_new(job,W,n)

     do i = 1, n
        W(i)%p => null()
     enddo

     deallocate(W)
     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_wrapper1
  subroutine pdm_tensor_sync_wrapper2(job,T,U)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_stack_push("pdm_tensor_sync_wrapper2")
#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("need to be master",-1)

     n = 2

     allocate(W(n))
     W(1)%p => T
     W(2)%p => U

     call pdm_tensor_sync_new(job,W,n)

     do i = 1, n
        W(i)%p => null()
     enddo

     deallocate(W)
#endif
     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_wrapper2
  subroutine pdm_tensor_sync_wrapper3(job,T,U,V)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U,V
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_stack_push("pdm_tensor_sync_wrapper3")
#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("need to be master",-1)

     n = 3

     allocate(W(n))
     W(1)%p => T
     W(2)%p => U
     W(3)%p => V

     call pdm_tensor_sync_new(job,W,n)

     do i = 1, n
        W(i)%p => null()
     enddo

     deallocate(W)
#endif

     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_wrapper3
  subroutine pdm_tensor_sync_wrapper4(job,T,U,V,X)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U,V,X
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_stack_push("pdm_tensor_sync_wrapper4")

#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("need to be master",-1)

     n = 4

     allocate(W(n))
     W(1)%p => T
     W(2)%p => U
     W(3)%p => V
     W(4)%p => X

     call pdm_tensor_sync_new(job,W,n)

     do i = 1, n
        W(i)%p => null()
     enddo

     deallocate(W)
#endif

     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_wrapper4

  !> \brief main subroutine for the communication of nodes on grid handling 
  !arr structures. this routine assumes, that always the process with rank 0 in
  !the given communicator is the "manager"
  !> \author Patrick Ettenhuber
  !> \date October 2015
  subroutine pdm_tensor_sync_new(job,T,n)
     implicit none
     !> job is input for master and output for slaves, the arguments have to be
     !in the job paramenters list in top of this file
     integer                                 :: job, n
     !> the communicator on which this routine should work
     !integer(tensor_mpi_kind),intent(in) :: comm
     !the array(s) to be passed to the slaves for which the operation is
     !performed
     type(BasicWorkingTypeTensor), pointer :: T(:)

     !> comm 
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i, o, counter
     integer(tensor_mpi_kind)            :: sendctr,me,nn, comm
     integer(tensor_mpi_kind), parameter :: root = 0
     logical                          :: master
     call tensor_stack_push("pdm_tensor_sync_new")

#ifdef VAR_MPI
     comm = tensor_work_comm

     call tensor_get_rank(me,master)
     call tensor_get_size(nn)

     if( master ) then
        !Wake up slaves
        call tensor_mpi_bcast( TENSOR_SLAVES_TO_SLAVE_ROUTINE, me, tensor_work_comm)
     end if

     call tensor_buffer(job,root=root,comm=tensor_work_comm)
     call tensor_buffer(n)
     if(.not.master.and.n>0) allocate(T(n))
     do i=1,n
        call BasicTensor_identify(T(i)%p)
     enddo
     call tensor_buffer_finalize()

        

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif

     call tensor_stack_pop()
  end subroutine pdm_tensor_sync_new


#ifdef VAR_MPI
  !> x = a * x + b diag(d)* y[order]
  !> \brief tensor dmul for pdm tensors
  !> \author Patrick Ettenhuber
  !> \date January 2013
  subroutine TiledDistributedTensor_dmul_par(a,x,b,d,y,order)
     implicit none
     !> array to collect the result in
     type(TiledDistributedTensor), intent(inout) :: x
     !> array to add to x
     type(TiledDistributedTensor), intent(in) :: y
     !> scale factor without intent, because it might be overwiritten for the slaves
     real(tensor_dp),intent(in) :: a,b,d(:)
     !> order y to adapt to dims of b
     integer, intent(in) :: order(x%mode)
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: prex, prey
     integer :: i,lt,nbuffs,ibuf,ibuf_idx,cmidy,buffer_lt, d_len,m,n,mt,nt,of
     integer :: xmidx(x%mode), ymidx(y%mode), ytdim(y%mode), ynels
     integer(tensor_mpi_kind),pointer :: req(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     call tensor_stack_push("TiledDistributedTensor_dmul_par")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

     !check if the access_types are the same
     if(x%mpi%access_type/=y%mpi%access_type)then
        call tensor_status_quit("different init types impossible",lspdm_stdout)
     endif
     if(x%mode/=2)then
        call tensor_status_quit("not implemented for mode>2",lspdm_stdout)
     endif
     if(x%mode/=y%mode)then
        call tensor_status_quit("not implemented for x%mode /= y%mode",lspdm_stdout)
     endif

     prex = a
     prey = b

     n = x%dims(1)
     m = x%dims(2)

     if (order(1) == 1 .and. order(2) == 2) then
        d_len = m
     else if (order(1) == 2 .and. order(2) == 1) then
        d_len = n
     endif


     !IF NOT AT_Master all processes should know b on call-time, else b is
     !broadcasted here
     if(x%mpi%access_type==AT_Master.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call pdm_tensor_sync(JOB_DMUL_PAR,x,y)

        call tensor_buffer(order,x%mode,root=root,comm=tensor_work_comm)
        call tensor_buffer(prex)
        call tensor_buffer(prey)
        call tensor_buffer(d_len)
        call tensor_buffer(d(1:d_len),d_len,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif

     do i=1,x%mode
        if(x%tdim(i) /= y%tdim(order(i))) then
           call tensor_status_quit("tdims of arrays not compatible (with the given order)",-1)
        endif
     enddo

     ! now set to two and that ought to be enough, but should work with any number >0
     if( gm_buf%init )then
        nbuffs = gm_buf%n / x%tsize
        !allocate buffer for the tiles
        buffer => gm_buf%buf
     else
        nbuffs = 2
        !allocate buffer for the tiles
        call tensor_alloc_mem(buffer,x%tsize*nbuffs)
     endif

     if( alloc_in_dummy )then
        call tensor_alloc_mem(req,nbuffs)
        call BasicTensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        ytdim = get_Tsize_m(int(ymidx),int(y%dims),int(y%tdim),int(y%mode))
        ynels = product(ytdim)

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("#elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then

           call TiledDistributedTensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

        else
           call BasicTensor_lock_win(y,cmidy,'s')
           call TiledDistributedTensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

     enddo


     !lsoop over local tiles of array x
     do lt=1,x%nlti

        !buffer last element
        buffer_lt = lt + nbuffs - 1
        if(buffer_lt <= x%nlti)then
           call get_midx(x%ti(buffer_lt)%gt,xmidx,x%ntpm,x%mode)

           do i=1,x%mode
              ymidx(order(i)) = xmidx(i)
           enddo

           ytdim = get_Tsize_m(int(ymidx),int(y%dims),int(y%tdim),int(y%mode))
           ynels = product(ytdim)

           if(ynels /= x%ti(buffer_lt)%e)call tensor_status_quit("#elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1

           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif

           if(alloc_in_dummy )then

              call TiledDistributedTensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

           else

              call BasicTensor_lock_win(y,cmidy,'s')
              call TiledDistributedTensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)

           endif

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        endif

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        ytdim = get_Tsize_m(int(ymidx),int(y%dims),int(y%tdim),int(y%mode))
        ynels = product(ytdim)

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("#elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then
           call tensor_mpi_wait(req(ibuf+1))
        else
           call BasicTensor_unlock_win(y,cmidy)
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        if(abs(prex)<1.0E-15)then
           x%ti(lt)%t = 0.0E0_tensor_dp
        else if(abs(prex-1.0E0_tensor_dp)>1.0E-15)then
           call dscal(x%ti(lt)%e,prex,x%ti(lt)%t,1)
        endif

        nt = x%ti(lt)%d(1)
        mt = x%ti(lt)%d(2)

        of = (xmidx(order(1))-1)*x%tdim(order(1)) 

        if (order(1) == 1 .and. order(2) == 2) then

           do i=1,nt
              call daxpy(mt,prey*d(of+i),buffer(ibuf_idx+i-1),nt,x%ti(lt)%t(i),nt)
           enddo

        else if (order(1)==2 .and. order(2)==1) then

           do i=1,mt
              call daxpy(nt,prey*d(of+i),buffer(ibuf_idx+nt*(i-1)),1,x%ti(lt)%t(i),mt)
           enddo 

        else                                                                                                                        
           call tensor_status_quit("wrong order",-1)                                                                        
        end if

     enddo

     if( alloc_in_dummy )then
        call tensor_free_mem(req)
        call BasicTensor_unlock_wins(y,all_nodes=.true.)
     endif

     if(.not.gm_buf%init)then
        call tensor_free_mem(buffer)
     endif

     !crucial barrier, because direct memory access is used
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_IDLE )
#endif
     call tensor_mpi_barrier(tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_dmul_par
#endif

  !> \brief zeroing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date late 2012
  subroutine PDMTiledTensor_zero(self)
     implicit none
     !> array to zero
     class(TiledTensor),intent(inout) :: self
     integer :: i
     call tensor_stack_push("PDMTiledTensor_zero")
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
     !get the slaves here
     if(call_slaves(self)) call pdm_tensor_sync(JOB_TENSOR_ZERO,self)

     !omp workshare
     do i = 1,size(self%p)
        self%p(i)=0.0E0_tensor_dp
     enddo
     !omp end workshare

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
     call tensor_stack_pop()
  end subroutine PDMTiledTensor_zero

  !> \brief randomizing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date late 2015
  subroutine PDMTiledTensor_random(self)
     implicit none
     !> array to zero
     class(TiledTensor),intent(inout) :: self
     integer :: i, ntiles
     real(tensor_dp), pointer :: t(:)
     call tensor_stack_push("PDMTiledTensor_random")
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
     !get the slaves here
     if(call_slaves(self)) call pdm_tensor_sync(JOB_TENSOR_RAND,self)

     select type(self)
     type is (TiledReplicatedTensor)
        ntiles = self%ntiles
     type is (TiledDistributedTensor)
        ntiles = self%nlti
     class default
     end select

     !$omp parallel do default(none) shared(self,t,ntiles) private(i)
     do i=1,ntiles
        t => self%ti(i)%t
        call random_number(t)
     enddo
     !$omp end parallel do

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
     call tensor_stack_pop()
  end subroutine PDMTiledTensor_random

#ifdef VAR_MPI
  !> \brief synchronize a replicated array from a source
  !> \author Patrick Ettenhuber
  !> \date October 2015
  subroutine DenseReplicatedTensor_sync(arr,fromnode)
     implicit none
     !> array to synchronize
     class(DenseReplicatedTensor), intent(inout) :: arr
     !> specify the node which holds the original data that should be
     !synchronized to all nodes
     integer,optional, intent(in) :: fromnode
     integer(tensor_mpi_kind) :: source
     integer(tensor_mpi_kind), parameter :: root = 0
     call tensor_stack_push("DenseReplicatedTensor_sync")

     !specify the source of the data, by default master
     source = root
     if(present(fromnode))source=fromnode

     ! get slaves
     if(call_slaves(arr))then

        call pdm_tensor_sync(JOB_SYNC_REPLICATED,arr)

        call tensor_buffer(int(source),root=root,comm=tensor_work_comm)
        call tensor_buffer_finalize()

     endif

     !do the synchronization
     call tensor_mpi_bcast(arr%p,arr%nelms,source,tensor_work_comm)

     call tensor_stack_pop()
  end subroutine DenseReplicatedTensor_sync

  subroutine lspdm_tensor_contract_class(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,mem,wrk,iwrk,force_sync)
     implicit none
     real(tensor_dp), intent(in)    :: pre1,pre2
     class(SweetTensor), intent(in)    :: A
     class(SweetTensor), intent(in)    :: B
     integer, intent(in)        :: nmodes2c
     integer, intent(in)        :: m2cA(nmodes2c),m2cB(nmodes2c)
     class(TiledDistributedTensor), intent(inout) :: C
     integer, intent(in)        :: o(C%mode)
     real(tensor_dp), intent(in),    optional :: mem !in GB
     real(tensor_dp), intent(inout), target, optional :: wrk(:)
     integer(tensor_long_int), intent(in),     optional :: iwrk
     logical, intent(in),        optional :: force_sync
     !internal variables
     integer :: order(C%mode)
     integer :: use_wrk_space
     logical :: test_all_master_access,test_all_all_access,master,contraction_mode,sync
     real(tensor_dp), pointer :: buffA(:,:),buffB(:,:),wA(:),wB(:),wC(:),tA(:),tB(:),tC(:)
     integer :: ibufA, ibufB, nbuffsA,nbuffsB, nbuffs, buffer_cm, ntens_to_get_from, tsizeB, tsizeA
     integer :: gc, gm(C%mode), ro(C%mode), locC
     integer :: mA(A%mode), mB(B%mode), tdimA(A%mode), tdimB(B%mode), ordA(A%mode), ordB(B%mode)
     integer :: cmidA, cmidB
     integer(tensor_standard_int) :: fBtdim(B%mode), ntpmB(B%mode)
     integer(tensor_standard_int) :: fAtdim(A%mode), ntpmA(A%mode)
     integer :: tdim_oB(B%mode), dims_oB(B%mode), ntpm_oB(B%mode), mB_ord(B%mode)
     integer :: tdim_oA(A%mode), dims_oA(A%mode), ntpm_oA(A%mode), mA_ord(A%mode)
     integer :: tdimC(C%mode),tdim_product(C%mode)
     integer :: nelmsTA, nelmsTB
     integer :: wake_up
     integer :: i,j,k,l, sq, cci, max_mode_ci(nmodes2c),cm,current_mode(nmodes2c)
     integer :: m_gemm, n_gemm, k_gemm
     logical :: A_dense,B_dense,locA,locB, found, Bpdmable, Apdmable
     integer(tensor_mpi_kind),pointer :: reqA(:),reqB(:)
     integer, pointer :: buf_posA(:), buf_posB(:)
     logical, pointer :: buf_logA(:), buf_logB(:), nfA(:), nfB(:)
     real(tensor_dp), pointer :: w(:), t(:)
     integer(tensor_long_int) :: itest
     integer, parameter :: USE_INPUT_WORK      = 334
     integer, parameter :: USE_GLOBAL_BUFFER   = 335
     integer, parameter :: USE_INTERNAL_ALLOC  = 336
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("lspdm_tensor_contract_class")

     call tensor_get_rank(me, master)
     call tensor_get_size(nnod)

     sync = .false.
     if(present(force_sync))sync = force_sync

     order = o

     test_all_master_access = (C%mpi%access_type == AT_Master)
     test_all_all_access    = (C%mpi%access_type == AT_All   )

     select type(A) 
     class is (DenseTensor)
        A_dense = .true.
     type is (TiledDistributedTensor)
        A_dense = .false.
     class default
        call tensor_status_quit("A needs to be DenseTensor or TiledDistributedTensor",-1)
     end select
     select type(A) 
     type is (DenseReplicatedTensor)
        Apdmable = .true.
        test_all_master_access = test_all_master_access.and.(A%mpi%access_type==AT_Master)
        test_all_all_access    = test_all_all_access   .and.(A%mpi%access_type==AT_All   )
     type is (TiledDistributedTensor)
        Apdmable = .true.
        test_all_master_access = test_all_master_access.and.(A%mpi%access_type==AT_Master)
        test_all_all_access    = test_all_all_access   .and.(A%mpi%access_type==AT_All   )
     class default
        Apdmable = .false.
     end select
     select type(B) 
     class is (DenseTensor)
        B_dense = .true.
     type is (TiledDistributedTensor)
        B_dense = .false.
     class default
        call tensor_status_quit("B needs to be DenseTensor or TiledDistributedTensor",-1)
     end select
     select type(B) 
     type is (DenseReplicatedTensor)
        Bpdmable = .true.
        test_all_master_access = test_all_master_access.and.(B%mpi%access_type==AT_Master)
        test_all_all_access    = test_all_all_access   .and.(B%mpi%access_type==AT_All   )
     type is (TiledDistributedTensor)
        Bpdmable = .true.
        test_all_master_access = test_all_master_access.and.(B%mpi%access_type==AT_Master)
        test_all_all_access    = test_all_all_access   .and.(B%mpi%access_type==AT_All   )
     class default
        Bpdmable = .false.
     end select

     ntens_to_get_from = 2
     if(B_dense)then
        ntens_to_get_from = ntens_to_get_from - 1
     endif
     if(A_dense)then
        ntens_to_get_from = ntens_to_get_from - 1
     endif


     if(  (.not.test_all_master_access.and..not.test_all_all_access) .or. &
        & (     test_all_master_access.and.     test_all_all_access)  )then
        call tensor_status_quit("Invalid access types",-1)
     endif

     if(test_all_master_access.and.(present(wrk).or.present(iwrk)))then
        call tensor_warning("In master access mode wrk and iwrk are ignored")
     endif

     !calculate reverse order
     do i = 1, C%mode
        ro(order(i)) = i
     enddo
     k=1
     do i = 1, A%mode
        if(.not.any(m2cA == i))then
           if(A%dims(i)/=C%dims(ro(k)))then
              call tensor_status_quit("Uncontracted modes in A and C do not match",-1)
           endif
           k = k + 1
        endif
     enddo
     do i = 1, B%mode
        if(.not.any(m2cB == i))then
           if(B%dims(i)/=C%dims(ro(k)))then
              call tensor_status_quit("Uncontracted modes in B and C do not match",-1)
           endif
           k = k + 1
        endif
     enddo


     select type(A)
     class is (DenseTensor)

        fAtdim = -400000

        !Set contraction modes
        select type(B)
        class is (DenseTensor)
           do i=1,nmodes2c
              fAtdim(m2cA(i)) = B%dims(m2cB(i))
           enddo
        class is (TiledDistributedTensor)
           do i=1,nmodes2c
              fAtdim(m2cA(i)) = B%tdim(m2cB(i))
           enddo
        end select

        !Set uncontracted modes
        k = 1
        do i = 1, A%mode
           contraction_mode= any(m2cA == i)

           if(.not.contraction_mode)then
              fAtdim(i) = min(C%tdim(ro(k)),C%dims(ro(k)))
              k = k + 1
           endif
        enddo

        ntpmA  = get_ntpm(int(A%dims),int(fAtdim),int(A%mode))
        tsizeA = product(fAtdim)

     type is (TiledDistributedTensor)

        ntpmA  = A%ntpm
        fAtdim = A%tdim
        tsizeA = A%tsize

     end select

     select type(B)
     class is (DenseTensor)

        !Set contraction modes
        select type(A)
        class is (DenseTensor)
           do i=1,nmodes2c
              fBtdim(m2cB(i)) = A%dims(m2cA(i))
           enddo
        class is (TiledDistributedTensor)
           do i=1,nmodes2c
              fBtdim(m2cB(i)) = A%tdim(m2cA(i))
           enddo
        end select

        !Set uncontracted modes
        k = A%mode - nmodes2c + 1
        do i = 1, B%mode
           contraction_mode= any(m2cB == i)

           if(.not.contraction_mode)then
              fBtdim(i) = min(C%tdim(ro(k)),C%dims(ro(k)))
              k = k + 1
           endif
        enddo

        ntpmB  = get_ntpm(int(B%dims),int(fBtdim),int(B%mode))
        tsizeB = product(fBtdim)

     type is (TiledDistributedTensor)

        ntpmB  = B%ntpm
        fBtdim = B%tdim
        tsizeB = B%tsize

     end select

     !calculate the combined contraction index by looping over the contraction
     !modes and the respective number of tiles in these
     cci = 1
     max_mode_ci = 0
     do cm=1,nmodes2c
        if(ntpmA(m2cA(cm))/=ntpmB(m2cB(cm)))then
           call tensor_status_quit("A and B do not have the same ntpm in the given contraction modes",-1)
        else
           cci = cci * ntpmA(m2cA(cm))
           max_mode_ci(cm) = ntpmA(m2cA(cm))
        endif
     enddo


     if(master.and.test_all_master_access)then
        wake_up = 0
        if( Apdmable .and. Bpdmable )then
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_SIMPLE,A,B,C)
           wake_up = 1
        else if( .not. Apdmable .and. .not. Bpdmable ) then
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_ABDENSE,C)
           wake_up = 2
        else if( .not. Apdmable .and. Bpdmable )then
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_ADENSE,B,C)
           wake_up = 3
        else if( Apdmable .and. .not. Bpdmable )then
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_BDENSE,A,C)
           wake_up = 4
        else
           call tensor_status_quit("waking up slaves not possible - no case found", 3838)
        endif
        call tensor_buffer(nmodes2c,root=root,comm=tensor_work_comm)
        call tensor_buffer(int(C%mode))

        call tensor_buffer(m2cA,nmodes2c)
        call tensor_buffer(m2cB,nmodes2c)
        call tensor_buffer(order,C%mode)
        call tensor_buffer(pre1)
        call tensor_buffer(pre2)
        call tensor_buffer(sync)
        if( wake_up == 2 .or. wake_up == 3)then
           call tensor_buffer(int(A%mode))
           call tensor_buffer(int(A%dims),A%mode)
           call tensor_buffer(A%p,A%nelms)
        endif
        if( wake_up == 2 .or. wake_up == 4)then
           call tensor_buffer(int(B%mode))
           call tensor_buffer(int(B%dims),B%mode)
           call tensor_buffer(B%p,B%nelms)
        endif
        call tensor_buffer_finalize()
     endif


     !TODO: Optimize number of buffers for A and B
     if( A_dense )then
        nbuffsA = 0
     else
        nbuffsA = 2
     endif
     if( B_dense )then
        nbuffsB = 0
     else
        nbuffsB = 2
     endif

     !Desired buffer size
     itest = tsizeA*nbuffsA + tsizeB*nbuffsB + tsizeA + tsizeB + C%tsize

     !Find possible buffer size
     if(test_all_all_access.and.present(mem))then
        !use provided memory information to allcate space
        itest = max(int(mem*1024.0E0**3)/8,itest)
        if( gm_buf%init )then
           use_wrk_space = USE_GLOBAL_BUFFER
        else
           use_wrk_space = USE_INTERNAL_ALLOC
        endif
     else if(test_all_all_access.and.present(wrk).and.present(iwrk))then
        if( gm_buf%init )then
           if( gm_buf%n > iwrk .or. itest > iwrk )then
              use_wrk_space = USE_GLOBAL_BUFFER
              itest = max(gm_buf%n,itest)
           else
              use_wrk_space = USE_INPUT_WORK
              itest = iwrk
           endif
        else
           use_wrk_space = USE_INPUT_WORK
           itest = iwrk
        endif
     else
        if( gm_buf%init )then
           use_wrk_space = USE_GLOBAL_BUFFER
           itest = max(gm_buf%n,itest)
        else
           use_wrk_space = USE_INTERNAL_ALLOC
        endif
     endif

     !calculate number of buffers from possible buffer size
     if(A_dense)then
        nbuffsA = 0
     else
        nbuffsA = ((itest-(tsizeA + tsizeB + C%tsize))/ntens_to_get_from)/tsizeA
     endif
     if(B_dense)then
        nbuffsB = 0
     else
        nbuffsB = ((itest-(tsizeA + tsizeB + C%tsize))/ntens_to_get_from)/tsizeB
     endif

     if((nbuffsA==0.or.(nbuffsB==0.and..not.B_dense)).and.use_wrk_space == USE_INPUT_WORK)then
        call tensor_warning("the specified work space is too small, switching to allocations")
        use_wrk_space = USE_INTERNAL_ALLOC
        if(.not.A_dense) nbuffsA = 1
        if(.not.B_dense) nbuffsB = 1
     endif

     if( A_dense .and. B_dense )then
        nbuffs  = 0
        nbuffsA = 0
        nbuffsB = 0
     else if( A_dense )then
        nbuffs  = max(2,nbuffsB)
        nbuffsA = 0
     else if( B_dense )then
        nbuffs  = max(2,nbuffsA)
        nbuffsB = 0
     else
        nbuffs  = max(2,min(nbuffsA, nbuffsB))
        nbuffsA = nbuffs
        nbuffsB = nbuffs
     endif

     select case(use_wrk_space)
     case( USE_INPUT_WORK )
        w => wrk
     case( USE_GLOBAL_BUFFER )
        call lspdm_reinit_global_buffer(itest)
        w => gm_buf%buf
     case( USE_INTERNAL_ALLOC )
        call tensor_alloc_mem(w,itest)
     case default 
        call tensor_status_quit("unknown buffering scheme",-1)
     end select


     if(A_dense)then
        buffA => null()
     else
#ifdef VAR_PTR_RESHAPE
        buffA(1:tsizeA,1:nbuffsA) => w
#else
        call tensor_status_quit("YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
     endif
     if(B_dense)then
        buffB => null()
     else
#ifdef VAR_PTR_RESHAPE
        buffB(1:tsizeB,1:nbuffsB) => w(nbuffsA*tsizeA+1:)
#else
        call tensor_status_quit("YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
     endif

     wA => w(nbuffsA*tsizeA+nbuffsB*tsizeB+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA)
     wB => w(nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB)
     wC => w(nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB+C%tsize)

     if( alloc_in_dummy )then

        select type (A)
        type is (TiledDistributedTensor)
           call tensor_alloc_mem(reqA,nbuffsA)
           locA = A%lock_set(1)
           if(.not.locA)call BasicTensor_lock_wins(A,'s',all_nodes=.true.)
        end select

        select type (B)
        type is (TiledDistributedTensor)
           call tensor_alloc_mem(reqB,nbuffsB)
           locB = B%lock_set(1)
           if(.not.locB)call BasicTensor_lock_wins(B,'s',all_nodes=.true.)
        end select

     endif

     !initialize buffer book keeping
     select type(A)
     type is (TiledDistributedTensor)
        call tensor_alloc_mem(buf_posA,nbuffsA)
        call tensor_alloc_mem(buf_logA,nbuffsA)
        call tensor_alloc_mem(nfA,     nbuffsA)
        buf_posA = -1
        buf_logA = .false.
        call fill_buffer_for_tensor_contract_class(0,nbuffsA,buf_logA,buf_posA,&
           &nfA,A,buffA,A,B,m2cA,m2cB,nmodes2c,C,order,.true.)
     end select

     select type(B)
     type is (TiledDistributedTensor)
        call tensor_alloc_mem(buf_posB,nbuffsB)
        call tensor_alloc_mem(buf_logB,nbuffsB)
        call tensor_alloc_mem(nfB,     nbuffsB)
        buf_posB = -1
        buf_logB = .false.
        call fill_buffer_for_tensor_contract_class(0,nbuffsB,buf_logB,buf_posB,&
           &nfB,B,buffB,A,B,m2cA,m2cB,nmodes2c,C,order,.true.)
     end select

     !set the order arguments
     k = 1
     do i = 1, A%mode
        if(.not.any( m2cA == i ))then
           ordA(k) = i
           k=k+1
        endif
     enddo
     do i = 1,nmodes2c
        ordA(k-1+i) = m2cA(i)
        ordB(i)     = m2cB(i)
     end do
     l = 1
     do i = 1, B%mode
        if(.not.any( m2cB == i ))then
           ordB(nmodes2c+l) = i
           l=l+1
        endif
     enddo

     if(A_dense)then
        dims_oA = A%dims

        do i = 1, A%mode
           tdim_oA(i) = fAtdim(ordA(i))
           ntpm_oA(i) = ntpmA(ordA(i))
        enddo
     endif
     if(B_dense)then
        dims_oB = B%dims

        do i = 1, B%mode
           tdim_oB(i) = fBtdim(ordB(i))
           ntpm_oB(i) = ntpmB(ordB(i))
        enddo
     endif


     !loop over local tiles of C and contract corresponding 
     LocalTiles: do locC = 1, C%nlti
        !get the global combined and global mode indices of the current C tile
        gc = C%ti(locC)%gt
        call get_midx(gc,gm,C%ntpm,C%mode)

        !determine gemm parameters m and n
        m_gemm = 1
        n_gemm = 1

        mA = -1
        mB = -1

        !get the uncontracted mode indices of the A and B arrays
        k = 1
        do i = 1, A%mode
           if(.not.any( m2cA == i ))then
              mA(i)   = gm(ro(k))
              m_gemm  = m_gemm * C%ti(locC)%d(ro(k))
              k=k+1
           endif
        enddo

        if(k-1/=A%mode-nmodes2c)then
           call tensor_status_quit("something wrong in ordering",-1)
        endif

        l = 1
        do i = 1, B%mode
           if(.not.any( m2cB == i ))then
              mB(i)            = gm(ro(k))
              n_gemm           = n_gemm * C%ti(locC)%d(ro(k))
              k=k+1
              l=l+1
           endif
        enddo

        !zero local wC and accumulate all contributions therein
        wC = 0.0E0_tensor_dp

        !loop over all tiles in the contraction modes via a combined contraction index
        do cm = 1, cci

           sq = cm + (locC - 1) * cci

           !build full mode index for A and B
           call get_midx(cm,current_mode,max_mode_ci,nmodes2c)
           do i=1,nmodes2c
              mA(m2cA(i)) = current_mode(i)
              mB(m2cB(i)) = current_mode(i)
           enddo

           !get number of elements in tiles for A and B
           tdimA   = get_Tsize_m(mA,int(A%dims),int(fAtdim),int(A%mode))
           nelmsTA = product(tdimA)
           if(A_dense)then
              do i = 1, A%mode; mA_ord(i) = mA(ordA(i)); enddo
              cmidA   = get_cidx(mA_ord,ntpm_oA,A%mode)
           else
              cmidA = get_cidx(mA,ntpmA,A%mode)
           endif

           tdimB   = get_Tsize_m(mB,int(B%dims),int(fBtdim),int(B%mode))
           nelmsTB = product(tdimB)
           if(B_dense)then
              do i = 1, B%mode; mB_ord(i) = mB(ordB(i)); enddo
              cmidB   = get_cidx(mB_ord,ntpm_oB, B%mode)
           else
              cmidB   = get_cidx(mB,ntpmB, B%mode)
           endif



           !get buffer positions for A and B bufs
           select type(A)
           class is (DenseTensor)

              call tile_from_fort(1.0E0_tensor_dp,A%p,dims_oA,&
                 &int(A%mode),0.0E0_tensor_dp,wA,cmidA,tdim_oA,ordA)

           type is (TiledDistributedTensor)

              call find_tile_pos_in_buf(int(cmidA,kind=tensor_standard_int),&
                 &buf_posA,nbuffsA,ibufA,found)
              if( .not. found) call tensor_status_quit("A tile must be present",-1)  

              call make_sure_tile_is_here_class(A,cmidA,nfA,buf_posA,ibufA,nbuffs)


              call array_reorder(1.0E0_tensor_dp,buffA(:,ibufA),tdimA,ordA,0.0E0_tensor_dp,wA)

              buf_logA(ibufA) = .false.
              call fill_buffer_for_tensor_contract_class(sq,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
                    &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

           end select

           ! sort for the contraction such that in gemm the arguments are always 'n' and 'n', 
           ! always sort such, that the contraction modes are in the order of m2CA, something smarter could be done here!!
           ! > determine the dgemm parameter k_gemm

           k_gemm = 1
           do i = 1,nmodes2c
              k_gemm = k_gemm * tdimA(m2cA(i))
           end do

           select type(B)
           class is (DenseTensor)

              call tile_from_fort(1.0E0_tensor_dp,B%p,dims_oB,&
                 &int(B%mode),0.0E0_tensor_dp,wB,cmidB,tdim_oB,ordB)

           type is (TiledDistributedTensor)

              call find_tile_pos_in_buf(int(cmidB,kind=tensor_standard_int),&
                 &buf_posB,nbuffsB,ibufB,found)
              if( .not. found) call tensor_status_quit("B tile must be present",-1)  

              call make_sure_tile_is_here_class(B,cmidB,nfB,buf_posB,ibufB,nbuffs)

              call array_reorder(1.0E0_tensor_dp,buffB(:,ibufB),tdimB,ordB,0.0E0_tensor_dp,wB)

              buf_logB(ibufB) = .false.
              call fill_buffer_for_tensor_contract_class(sq,nbuffsB,buf_logB,buf_posB,nfB,B,buffB,&
                    &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

           end select

           !carry out the contraction
           call dgemm('n','n',m_gemm,n_gemm,k_gemm,1.0E0_tensor_dp,wA,m_gemm,wB,k_gemm,1.0E0_tensor_dp,wC,m_gemm)


        end do

        tdimC = get_Tsize_m(gm,int(C%dims),int(C%tdim),int(C%mode))

        do i=1,C%mode
           tdim_product(i) = tdimC(ro(i))
        enddo
     
        t => C%ti(locC)%t

        !ADD THE FINALIZED TILE TO THE LOCAL TILE IN THE CORRECT ORDER
        call array_reorder(pre1,wC,tdim_product,order,pre2,t)

     enddo LocalTiles

     if(.not.A_dense)then
        if(count(buf_logA) > 0 ) call tensor_status_quit("there should be no tiles left A",-1)
        call tensor_free_mem(buf_posA)
        call tensor_free_mem(buf_logA)
        call tensor_free_mem(nfA     )
     endif

     if(.not.B_dense)then
        if(count(buf_logB) > 0 ) call tensor_status_quit("there should be no tiles left B",-1)
        call tensor_free_mem(buf_posB)
        call tensor_free_mem(buf_logB)
        call tensor_free_mem(nfB)
     endif

     if(use_wrk_space==USE_INTERNAL_ALLOC)then
        call tensor_free_mem(w)
     endif
     buffA => null()
     buffB => null()
     wA    => null()
     wB    => null()
     wC    => null()


     if( alloc_in_dummy )then

        select type(A)
        type is (TiledDistributedTensor)
           call tensor_free_mem(reqA)
           if(.not.locA)call BasicTensor_unlock_wins(A,all_nodes=.true.)
        end select

        select type(B)
        type is (TiledDistributedTensor)
           call tensor_free_mem(reqB)
           if(.not.locB)call BasicTensor_unlock_wins(B,all_nodes=.true.)
        end select

     endif

     !critical barrier if synchronization is not achieved by other measures
     if( sync .or. tensor_always_sync )then
        call tensor_mpi_barrier(tensor_work_comm)
     endif

     call tensor_stack_pop()
  end subroutine lspdm_tensor_contract_class

  subroutine make_sure_tile_is_here_class(T,cmidT,nfT,intT,ibufT,nbuffs)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     integer, intent(in)      :: cmidT,nbuffs,ibufT,intT(nbuffs)
     logical, intent(inout)   :: nfT(nbuffs)
     integer :: i, flushed_node, another_node, ne2, dpos, didx, dwidx
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     call tensor_stack_push("make_sure_tile_is_here_class")

     if( alloc_in_dummy )then

        !call tensor_mpi_wait(reqA(ibufA))
        if( nfT(ibufT) )then
           nnod8 = T%mpi%nnod
           offs8 = T%mpi%offset
           tsze8 = T%tsize
           gt8   = intT(ibufT)

#ifdef VAR_BRUTE_FLUSH
           call TiledDistributedTensor_flush_win(T, gtidx=cmidT)
#else
           call TiledDistributedTensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)
#endif

           call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
           flushed_node = node8
           dpos         = pos8
           didx         = idx8
           dwidx        = widx8

           do i = 1, nbuffs

              if( nfT(i) )then

                 gt8   = intT(i)
                 call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
                 another_node = node8
                 dpos         = pos8
                 didx         = idx8
                 dwidx        = widx8

                 if(another_node == flushed_node)then

                    ne2 = get_Tsize_c(intT(i),int(T%dims),int(T%tdim),int(T%mode))

                    nfT(i) = .false.

                 endif

              endif
           enddo

        endif

     else

        if(T%lock_set(cmidT))call BasicTensor_unlock_win(T,cmidT)

     endif

     call tensor_stack_pop()
  end subroutine make_sure_tile_is_here_class
  subroutine fill_buffer_for_tensor_contract_class(current,nbuffs,loglist,intlist,&
        &nf,T,buf,A,B,m2cA,m2cB,nm2c,C,order,load_it)
     implicit none
     class(TiledDistributedTensor), intent(in) :: T
     class(SweetTensor), intent(in) :: A
     class(SweetTensor), intent(in) :: B
     class(TiledDistributedTensor), intent(in) :: C
     integer, intent(in)         :: current,nbuffs,order(C%mode),nm2c
     real(tensor_dp), intent(inout)  :: buf(:,:)
     integer, intent(in)         :: m2cA(nm2c),m2cB(nm2c)
     logical, intent(inout)      :: loglist(nbuffs), nf(nbuffs)
     integer, intent(inout)      :: intlist(nbuffs)
     logical, intent(in)         :: load_it
     integer, parameter :: one = 1
     integer, parameter :: two = 2
     integer :: next, nn, cc, gc, cci, tt(two), mm(two), ro(C%mode), gm(C%mode)
     integer :: maxCI(nm2c), cm(nm2c)
     integer :: mA(A%mode), Antpm(A%mode)
     integer :: mB(B%mode), Bntpm(B%mode)
     integer :: mT(max(A%mode,B%mode))
     integer :: i,j,k, cmidA, cmidB, cmidT, ibufT, nelmsT
     logical :: contM, TisA, TisB, get_new, found, break_condition, BDense, ADense
     integer :: maxcntr
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("fill_buffer_for_tensor_contract_class")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     ! find the identity of T
     select type(A)
     class is (DenseTensor)
        TisA   = .false.
        ADense = .true.
        Antpm  = 0 
     type is (TiledDistributedTensor)
        TisA   = ( A%mpi%addr(me+1) == T%mpi%addr(me+1) )
        ADense = .false.
        Antpm  = A%ntpm
     class default
        call tensor_status_quit("Type for B not implemented",-1)
     end select
     select type(B)
     class is (DenseTensor)
        TisB   = .false.
        BDense = .true.
        Bntpm  = 0 
     type is (TiledDistributedTensor)
        TisB   = ( B%mpi%addr(me+1) == T%mpi%addr(me+1) )
        BDense = .false.
        Bntpm  = B%ntpm
     class default
        call tensor_status_quit("Type for B not implemented",-1)
     end select

     if( TisA .eqv. TisB )then
        call tensor_status_quit("both cannot be T, one has to be T",-1)
     endif

     if( TisA .and. ADense )then
        call tensor_status_quit("T must not be A if A is dense",-1)
     endif
     if( TisB .and. BDense )then
        call tensor_status_quit("T must not be B if B is dense",-1)
     endif


     do i = 1, C%mode
        ro(order(i)) = i
     enddo

     cci = 1
     if(.not.Adense)then
        do i=1,nm2c
           cci      = cci * Antpm(m2cA(i))
           maxCI(i) = Antpm(m2cA(i))
        enddo
     else if(.not.Bdense) then
        do i=1,nm2c
           cci      = cci * Bntpm(m2cB(i))
           maxCI(i) = Bntpm(m2cB(i))
        enddo
     endif

     maxcntr         = cci + (C%nlti-1)*cci
     break_condition = ( count(loglist) < nbuffs ) .and. (current < maxcntr)
     next            = current + 1
     mm              = [cci,int(C%nlti)]

     do while (break_condition)

        call get_midx(next,tt,mm,two)
        cc = tt(one)
        nn = tt(two)

        gc = C%ti(nn)%gt

        call get_midx(gc,gm,C%ntpm,C%mode)

        mA = -1
        mB = -1

        !get the uncontracted mode indices of the A and B arrays
        k = 1
        do i = 1, A%mode
           contM=.false.
           do j=1,nm2c
              contM = contM.or.(m2cA(j) == i)
           enddo
           if(.not.contM)then
              mA(i) = gm(ro(k))
              k=k+1
           endif
        enddo

        if(k-1/=A%mode-nm2c)then
           call tensor_status_quit("something wrong in ordering",-1)
        endif

        do i = 1, B%mode
           contM=.false.
           do j=1,nm2c
              contM = contM.or.(m2cB(j) == i)
           enddo
           if(.not.contM)then
              mB(i) = gm(ro(k))
              k=k+1
           endif
        enddo

        call get_midx(cc,cm,maxCI,nm2c)

        do i=1,nm2c
           mA(m2cA(i)) = cm(i)
           mB(m2cB(i)) = cm(i)
        enddo


        if(.not. ADense) then
           cmidA = get_cidx(mA,Antpm,A%mode)
        endif

        if(.not. BDense) then
           cmidB = get_cidx(mB,Bntpm,B%mode)
        endif


        if( TisA ) cmidT = cmidA
        if( TisB ) cmidT = cmidB


        call check_if_new_instance_needed(cmidT,intlist,nbuffs,get_new,pos=ibufT,set_needed=loglist)

        if( get_new .and. load_it )then

           call find_free_pos_in_buf(loglist,nbuffs,ibufT,found)

           if( found )then

              nelmsT = get_Tsize_c(cmidT,int(T%dims),int(T%tdim),int(T%mode))

#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif

              if( alloc_in_dummy )then

                 !call TiledDistributedTensor_get_tile(T,cmidT,buf(:,ibufT),nelmsTA,req=reqA(ibufA))
                 call TiledDistributedTensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)

              else
                 call BasicTensor_lock_win(T,cmidT,'s')
                 call TiledDistributedTensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)
              endif

#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_WORK )
#endif

              intlist(ibufT) = cmidT
              loglist(ibufT) = .true.
              nf(ibufT)      = .true.

           endif

        endif

        next = next + 1
        break_condition = ( (count(loglist) < nbuffs) .and. ( next <= maxcntr ) )

     enddo
     call tensor_stack_pop()

  end subroutine fill_buffer_for_tensor_contract_class
  ! arr = pre1 * fort + pre2 * arr
  subroutine TiledDistributedTensor_scatter(pre1,fort,pre2,T,nelms,order,buf)
     implicit none
     real(tensor_dp),intent(in)                 :: pre1,pre2
     type(TiledDistributedTensor),intent(in)    :: T
     integer(tensor_long_int), intent(in)  :: nelms
     real(tensor_dp),intent(in)                 :: fort(nelms)
     integer(tensor_mpi_kind)              :: nod
     integer, intent(in), optional              :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
     integer(tensor_mpi_kind) :: src
     integer :: mode, tdim(T%mode)
     integer               :: i,ltidx,o(T%mode)
     integer               :: fullfortdim(T%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer(tensor_long_int) :: tmps
     integer               :: elms_sent,last_flush_i,j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart,bidx
     integer(tensor_mpi_kind),pointer   :: req(:)
     integer(tensor_long_int) :: itest,iti, nelintile
     logical :: lock_was_not_set
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     type(buffer_spec) :: buf_
     procedure(put_acc_tile_c), pointer :: put_acc => null()
     call tensor_stack_push("TiledDistributedTensor_scatter")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     mode = T%mode
     tdim = T%tdim

     do i=1,T%mode
        o(i)=i
     enddo
     if(present(order))o=order

     if(T%mode==4)then
        if(o(1) == 2.and.o(2)==4.and.o(3)==1.and.o(4)==3)&
           &print *,"WARNING(tensor_scatter)this sort may be implemented,&
           & wrongly, plese check your results"
     endif

     if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
        put_acc => TiledDistributedTensor_putt88_c
     else
        put_acc => TiledDistributedTensor_acct88_c
     endif


     if(pre2/=0.0E0_tensor_dp.and.pre2/=1.0E0_tensor_dp)then
        call TiledDistributedTensor_scale(T,pre2)
     endif

     !CHECK WHICH BUFFERING METHOD TO USE
     if(present(buf))then
        buf_ = buf
     else
        call tensor_buffer_spec_init(buf_)
     endif

     call tensor_buffer_spec_set(buf_,[2_tensor_long_int*T%tsize], p1=tmp, outsize = tmps)

#ifdef VAR_DEBUG
     if(nelms/=T%nelms)call tensor_status_quit("array dimensions are not the same",7353)
#endif

     do i = 1, T%mode
        fullfortdim(i) = T%dims(o(i))
     enddo

     maxintmp = tmps / T%tsize

     !call tensor_alloc_mem(req,maxintmp)

     lock_was_not_set = .not.T%lock_set(1)
     if( alloc_in_dummy .and. lock_was_not_set)call BasicTensor_lock_wins(T,'s', all_nodes = .true. )
     elms_sent    = 0
     last_flush_i = 0

     do i=1,T%ntiles

        !set the buffer index
        bidx = mod(i-1,maxintmp)+1

        if( i>maxintmp )then
#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(bidx))
#else
           if(alloc_in_dummy)then
#if VAR_BRUTE_FLUSH
              call TiledDistributedTensor_flush_win(T,gtidx=i-maxintmp)
#else
              call TiledDistributedTensor_flush_win(T,gtidx=i-maxintmp,local=.true.,only_owner=.true.)
#endif
           else
              if(T%lock_set(i-maxintmp)) call BasicTensor_unlock_win(T,i-maxintmp)
           endif
#endif
        endif

        nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 +( bidx - 1 ) * T%tsize
        e = b + nelintile - 1

#ifdef USE_REQUEST_MPI3_ROUTINES
        ls = arr%lock_set(1)
#else
        if( alloc_in_dummy )then
           ls = T%lock_set(1)
        else
           ls = T%lock_set(i)
        endif
#endif

        call tile_from_fort(pre1,fort,fullfortdim,mode,0.0E0_tensor_dp,tmp(b:e),i,tdim,o)

        iti = i

#ifdef USE_REQUEST_MPI3_ROUTINES
        if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
           call TiledDistributedTensor_putt88_c(T,iti,tmp(b:e),nelintile,req=req(bidx))
        else
           call TiledDistributedTensor_acct88_c(T,iti,tmp(b:e),nelintile,req=req(bidx))
        endif
#else
        if( alloc_in_dummy )then
           ! Again a workaround for the PGI compiler
           !call put_acc(T,iti,tmp(b:e),nelintile,req=req(bidx))
           if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
              call TiledDistributedTensor_putt88_c(T,iti,tmp(b:e),nelintile)!,req=req(bidx))
           else
              call TiledDistributedTensor_acct88_c(T,iti,tmp(b:e),nelintile)!,req=req(bidx))
           endif
        else
           ! Again a workaround for the PGI compiler
           !call put_acc(T,iti,tmp(b:e),nelintile)
           if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
              call TiledDistributedTensor_putt88_c(T,iti,tmp(b:e),nelintile)
           else
              call TiledDistributedTensor_acct88_c(T,iti,tmp(b:e),nelintile)
           endif
        endif
#endif

     enddo

     if(T%ntiles - maxintmp >= 0)then
        minstart = T%ntiles - maxintmp + 1
     else
        minstart = 1
     endif

#ifdef USE_REQUEST_MPI3_ROUTINES
     do i=minstart, arr%ntiles
        !nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))
        bidx = mod(i-1,maxintmp)+1
        call tensor_mpi_wait(req(bidx))
     enddo
     if(arr%lock_set(1).and.lock_was_not_set)then
        call tensor_unlock_wins(arr, all_nodes = .true.)
     endif
#else

     if( alloc_in_dummy )then
        if(T%lock_set(1).and.lock_was_not_set) call BasicTensor_unlock_wins(T, all_nodes = .true.)
     else
        do i=minstart, T%ntiles
           if(T%lock_set(i))call BasicTensor_unlock_win(T,i)
        enddo
     endif
#endif
     if(internal_alloc)then
        if( .not.lock_was_not_set .and. alloc_in_dummy )call tensor_mpi_win_flush(T%wi(1), local = .false.)
     endif

     tmp  => null()
     call tensor_buffer_spec_unset(buf_)

     if(.not.present(buf))then
        call tensor_buffer_spec_free(buf_)
     endif

#ifdef USE_REQUEST_MPI3_ROUTINES
     call tensor_free_mem(req)
#endif


#else
     call tensor_status_quit("this routine is FORTRAN 2003 only",-1)
#endif
     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_scatter

  subroutine TiledDistributedTensor_gather(pre1,T,pre2,fort,nelms,order,buf)
     implicit none
     real(tensor_dp),intent(in)                :: pre1,pre2
     type(TiledDistributedTensor),intent(in)   :: T
     integer(tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout)             :: fort(nelms)
     integer(tensor_mpi_kind)             :: nod
     integer, intent(in), optional             :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
     integer :: tdim(T%mode), mode
     integer               :: i,ltidx,o(T%mode)
     integer               :: nelintile,fullfortdim(T%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer(tensor_long_int) :: tmps
     integer               :: elms_sent,last_flush_i,j,bidx, itest
     logical               :: lock_outside,so,consecutive,ff,ls,lock_was_not_set
     integer               :: maxintmp,b,e,minstart
     integer(tensor_mpi_kind),pointer :: req(:)
     real(tensor_dp)   :: nrm
     type(buffer_spec) :: buf_
     call tensor_stack_push("TiledDistributedTensor_gather")

     tdim = T%tdim
     mode = T%mode

     do i=1,T%mode
        o(i)=i
     enddo
     if(present(order))o=order

     so = .true.
     do i=1,T%mode
        if(o(i)/=i)so = .false.
     enddo

#ifdef VAR_DEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit('ERROR(tensor_gather):both or neither wrk and iwrk have to &
           &be given',-1)
     endif
#endif

     !CHECK WHICH BUFFERING METHOD TO USE
     if(present(buf))then
        buf_ = buf
     else
        call tensor_buffer_spec_init(buf_)
     endif
     call tensor_buffer_spec_set(buf_,[2_tensor_long_int*T%tsize], p1=tmp, outsize = tmps)

#ifdef VAR_DEBUG
     if(nelms/=T%nelms)call tensor_status_quit('array dimensions are not the same',7353)
#endif

     do i = 1, T%mode
        fullfortdim(i) = T%dims(o(i))
     enddo

     consecutive = .true.
     ff = .false.
     do i = 1, T%mode
        fullfortdim(i) = T%dims(o(i))
        if( T%dims(i) /= T%tdim(i) .and. .not. ff) ff = .true.
        if( T%dims(i) /= T%tdim(i) .and. T%tdim(i) /= 1 .and. ff) consecutive = .false.
     enddo

     elms_sent    = 0
     last_flush_i = 0

     lock_was_not_set = .not.T%lock_set(1)
     if( lock_was_not_set .or. .not. alloc_in_dummy )call BasicTensor_lock_wins(T,'s', all_nodes = alloc_in_dummy,check =.true. )


     if(so.and.pre1==1.0E0_tensor_dp.and.pre2==0.0E0_tensor_dp.and.consecutive)then

        b=1
        do i=1,T%ntiles

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))
           e = b + nelintile - 1

           if( alloc_in_dummy ) then
              ls = T%lock_set(1)
           else
              ls = T%lock_set(i)
           endif

           call TiledDistributedTensor_get_tile(T,i,fort(b:e),nelintile)
           b = e + 1
           elms_sent = elms_sent + nelintile

        enddo

     else

        maxintmp = tmps / T%tsize

        call tensor_alloc_mem(req,maxintmp)

        do i=1,T%ntiles

           !set the buffer index
           bidx = mod(i-1,maxintmp)+1

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

           !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
           b = 1 + (bidx - 1) * T%tsize
           !b = 1 + mod(i - 1, maxintmp) * T%tsize
           e = b + T%tsize - 1


           if(i>maxintmp)then

              nelintile = get_Tsize_c(i-maxintmp,int(T%dims),int(T%tdim),int(T%mode))

#ifdef USE_REQUEST_MPI3_ROUTINES
              call tensor_mpi_wait(req(bidx))
#else
              if( alloc_in_dummy ) then
#ifdef VAR_BRUTE_FLUSH
                 call TiledDistributedTensor_flush_win(T, gtidx=i-maxintmp)
#else
                 call TiledDistributedTensor_flush_win(T, gtidx=i-maxintmp, only_owner=.true., local = .true.)
#endif
              else
                 if(.not.T%lock_set(i-maxintmp)) call tensor_status_quit("lock has to be set here 1!",-1)
                 call BasicTensor_unlock_win(T,i-maxintmp)
              endif
#endif
              call tile_in_fort(pre1,tmp(b:e),i-maxintmp,tdim,pre2,fort,fullfortdim,mode,o)
           endif

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

           if( alloc_in_dummy) then
              call TiledDistributedTensor_get_tile(T,int(i,kind=tensor_standard_int),tmp(b:e),nelintile,req = req(bidx))
           else
              call TiledDistributedTensor_get_tile(T,int(i,kind=tensor_standard_int),tmp(b:e),nelintile)
           endif

           elms_sent = elms_sent + nelintile

        enddo

        minstart = max(T%ntiles - maxintmp + 1,1)

        do i=minstart, T%ntiles

           bidx = mod(i-1,maxintmp)+1

           b = 1 + (bidx - 1) * T%tsize
           e = b + T%tsize -1

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(bidx))
#else
           if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
              call TiledDistributedTensor_flush_win(T, gtidx=i)
#else
              call TiledDistributedTensor_flush_win(T, gtidx=i, only_owner=.true., local = .true.)
#endif
           else
              if(.not.T%lock_set(i)) call tensor_status_quit("lock has to be set here 2!",-1)
              call BasicTensor_unlock_win(T,i)
           endif
#endif

           !call pn(tmp(b:e),nelintile,norm=nrm)
           call tile_in_fort(pre1,tmp(b:e),i,tdim,pre2,fort,fullfortdim,mode,o)

        enddo

        tmp  => null()
        call tensor_free_mem(req)
     endif
     if( alloc_in_dummy .and. lock_was_not_set )call BasicTensor_unlock_wins(T, all_nodes = .true. )
     if( .not. alloc_in_dummy )then
        do i = 1, T%nwins
           if(T%lock_set(i))call tensor_status_quit("a window is not freed",-1)
        enddo
     endif
     call tensor_buffer_spec_unset(buf_)
     if(.not.present(buf))then
        call tensor_buffer_spec_free(buf_)
     endif

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_gather

  subroutine TiledDistributedTensor_scale(T,sc)
     implicit none
     type(TiledDistributedTensor) :: T
     real(tensor_dp) :: sc
     integer     :: n
     integer(tensor_mpi_kind), parameter :: root = 0
     call tensor_stack_push("TiledDistributedTensor_scale")

     if(call_slaves(T))then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_tensor_SCALE,T)
        call tensor_mpi_bcast(sc,root,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     n = size(T%p)
     call dscal(T%p,sc,T%p,1)

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_scale

  subroutine TiledDistributedTensor_flush_win(T,node,gtidx,local,only_owner)
     implicit none
     type(TiledDistributedTensor) :: T
     integer(tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     integer :: tidx,n
     logical :: all_tiles,oo
     integer :: widx, pos, idx
     integer(tensor_mpi_kind)     :: node2
     integer(tensor_standard_int) :: gt
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     call tensor_stack_push("TiledDistributedTensor_flush_win")


     all_tiles = .not.present(gtidx)
     if(present(gtidx)) gt = gtidx

     if(present(node)) n = node

     oo = .false.
     if(present(only_owner)) oo = only_owner

#ifdef VAR_HAVE_MPI3
     if( oo )then

        if( all_tiles )then

           do widx = 1, T%nwins

              call tensor_mpi_win_flush(T%wi(widx),rank=node,local=local)

           enddo

        else
           nnod8 = T%mpi%nnod
           offs8 = T%mpi%offset
           tsze8 = T%tsize
           gt8   = gt

           call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
           node2 = node8
           pos   = pos8
           idx   = idx8
           widx  = widx8

           call tensor_mpi_win_flush(T%wi(widx),rank=node2,local=local)

        endif
     else
        if( all_tiles )then

           do widx = 1, T%nwins
              call tensor_mpi_win_flush(T%wi(widx),rank=node,local=local)
           enddo

        else

           if( alloc_in_dummy ) then
              widx = 1
           else
              widx = gt
           endif

           call tensor_mpi_win_flush(T%wi(widx),rank=node,local=local)

        endif

     endif
#else

     call tensor_warning("it is not recommended to use this &
        &without mpi 3, if you have mpi 3 make sure you comile with VAR_HAVE_MPI3")

     if( all_tiles )then

        do widx = 1,T%nwins

           if(T%lock_set(widx))call BasicTensor_unlock_win(T,widx)
           call BasicTensor_lock_win(T,widx,'s')

        enddo

     else

        if( alloc_in_dummy ) then
           widx = 1
        else
           widx = gt
        endif

        if(T%lock_set(widx))call BasicTensor_unlock_win(T,widx)
        call BasicTensor_lock_win(T,widx,'s')

     endif

     !ENDIF VAR_HAVE_MPI3
#endif 

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_flush_win
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled replicated tensors
  subroutine BasicTensor_minit_DenseReplicated(T,dims,mode,bg)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, intent(in), optional :: bg 
     logical :: bg_int
     call tensor_stack_push("BasicTensor_minit_DenseReplicated")

     bg_int = .false.
     if(present(bg))bg_int = bg

     call pdm_tensor_sync(JOB_INIT_DenseReplicatedTensor)

     call tensor_buffer(mode,root=0_tensor_mpi_kind,comm=tensor_work_comm)
     call tensor_buffer(dims,mode)
     call tensor_buffer(bg_int,finalize=.true.)
     
     call BasicTensor_ainit_DenseReplicated(T,dims,mode,at=int(AT_Master),bg=bg_int)

     call tensor_stack_pop()
  end subroutine BasicTensor_minit_DenseReplicated
  subroutine BasicTensor_ainit_DenseReplicated(T,dims,mode,at,bg)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     type(DenseReplicatedTensor) :: Temp
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in), optional :: at
     logical, intent(in), optional :: bg 
     integer :: access_type
     integer :: addr
     integer(tensor_mpi_kind) :: me
     logical :: master
     call tensor_stack_push("BasicTensor_ainit_DenseReplicated")

     call tensor_get_rank(me, master)

     access_type=AT_All
     if(present(at)) access_type = at

     if(associated(T))then
        call tensor_status_quit("tensor is already initialized",83)
     endif

     !Find a free position in the persisitent array.
     addr = get_free_address(.true.)

     ! allocate and init the tensor
     allocate(p_arr%a(addr)%p, source = Temp)
     !This call is a workaround for an incomprehensible compiler bug, in principle there should not be a call!!
     call init_base(p_arr%a(addr)%p,dims,mode,access_type,addr,bg=bg)

     if(access_type == AT_All)                 T => p_arr%a(addr)%p
     if(access_type == AT_Master .and. master) T => p_arr%a(addr)%p

     call tensor_stack_pop()
     contains
        subroutine init_base(T,dims,mode,at,addr,bg)
           implicit none
           !> output  tensor
           class(BasicTensor), pointer :: T
           !> nmodes=order of the array, dims=dimensions in each mode
           integer, intent(in) :: mode
           integer, intent(in) :: dims(mode)
           integer, intent(in) :: at, addr
           logical, intent(in), optional :: bg 
           call tensor_stack_push("init_base")
           select type(T)
           class is(DenseReplicatedTensor)
              call DenseReplicatedTensor_init_all(T,dims,mode,at,addr,bg=bg)
           class default
              call tensor_status_quit("ERROR(BasicTensor_ainit_DenseReplicated): wrong class",83)
           end select
           call tensor_stack_pop()
        end subroutine init_base
  end subroutine BasicTensor_ainit_DenseReplicated
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled replicated tensors
  subroutine BasicTensor_minit_TiledReplicated(T,dims,mode,tdim,bg)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in), optional :: tdim(mode)
     logical, intent(in), optional :: bg 
     logical :: bg_int, tdim_present
     integer :: tdim_int(mode)
     call tensor_stack_push("BasicTensor_minit_TiledReplicated")
     bg_int = .false.
     if(present(bg))bg_int = bg
     tdim_present = present(tdim)

     call pdm_tensor_sync(JOB_INIT_TiledReplicatedTensor)

     call tensor_buffer(mode,root=0_tensor_mpi_kind,comm=tensor_work_comm)
     call tensor_buffer(dims,mode)
     call tensor_buffer(bg_int)
     call tensor_buffer(tdim_present, finalize=.not.tdim_present)
     if(tdim_present)then
        call tensor_buffer(tdim, mode, finalize=.true.)
     endif
     
     call BasicTensor_ainit_TiledReplicated(T,dims,mode,at=int(AT_Master),tdim=tdim,bg=bg_int)

     call tensor_stack_pop()
  end subroutine BasicTensor_minit_TiledReplicated
  subroutine BasicTensor_ainit_TiledReplicated(T,dims,mode,at,tdim,bg)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     type(TiledReplicatedTensor) :: Temp
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in), optional :: at
     integer, intent(in), optional :: tdim(mode)
     logical, intent(in), optional :: bg 
     integer :: access_type
     integer :: addr
     integer(tensor_mpi_kind) :: me
     logical :: master
     call tensor_stack_push("BasicTensor_ainit_TiledReplicated")

     call tensor_get_rank(me, master)

     access_type=AT_All
     if(present(at)) access_type = at

     if(associated(T))then
        call tensor_status_quit("tensor is already initialized",83)
     endif

     !Find a free position in the persisitent array.
     addr = get_free_address(.true.)

     ! allocate and init the tensor
     allocate(p_arr%a(addr)%p, source = Temp)
     !This call is a workaround for an incomprehensible compiler bug, in principle there should not be a call!!
     call init_base(p_arr%a(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg)

     if(access_type == AT_All)                 T => p_arr%a(addr)%p
     if(access_type == AT_Master .and. master) T => p_arr%a(addr)%p

     call tensor_stack_pop()
     contains
        subroutine init_base(T,dims,mode,at,addr,tdim,bg,fo)
           implicit none
           !> output  tensor
           class(BasicTensor), pointer :: T
           !> nmodes=order of the array, dims=dimensions in each mode
           integer, intent(in) :: mode
           integer, intent(in) :: dims(mode)
           integer, intent(in) :: at, addr
           integer, intent(in), optional :: tdim(mode)
           logical, intent(in), optional :: bg 
           integer, intent(in), optional :: fo
           call tensor_stack_push("init_base")
           select type(T)
           class is(TiledReplicatedTensor)
              call TiledReplicatedTensor_init_all(T,dims,mode,at,addr,tdim=tdim,bg=bg)
           class default
              call tensor_status_quit("ERROR(BasicTensor_ainit_TiledReplicated): wrong class",83)
           end select
           call tensor_stack_pop()
        end subroutine init_base
  end subroutine BasicTensor_ainit_TiledReplicated

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled distributed tensors
  subroutine BasicTensor_minit_TiledDistributed(T,dims,mode,tdim,bg,fo)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in), optional :: tdim(mode)
     logical, intent(in), optional :: bg 
     integer, intent(in), optional :: fo
     logical :: bg_int, tdim_present
     integer :: tdim_int(mode), fo_int
     call tensor_stack_push("BasicTensor_minit_TiledDistributed")
     bg_int = .false.
     fo_int = -1
     if(present(bg))bg_int = bg
     if(present(fo))fo_int = fo
     tdim_present = present(tdim)

     call pdm_tensor_sync(JOB_INIT_TENSOR_TILED)

     call tensor_buffer(mode,root=0_tensor_mpi_kind,comm=tensor_work_comm)
     call tensor_buffer(dims,mode)
     call tensor_buffer(bg_int)
     call tensor_buffer(fo_int)
     call tensor_buffer(tdim_present, finalize=.not.tdim_present)
     if(tdim_present)then
        call tensor_buffer(tdim, mode, finalize=.true.)
     endif
     
     call BasicTensor_ainit_TiledDistributed(T,dims,mode,at=int(AT_Master),tdim=tdim,bg=bg_int,fo=fo_int)

     call tensor_stack_pop()
  end subroutine BasicTensor_minit_TiledDistributed

  subroutine BasicTensor_ainit_TiledDistributed(T,dims,mode,at,tdim,bg,fo)
     implicit none
     !> output  tensor
     class(BasicTensor), pointer :: T
     type(TiledDistributedTensor) :: Temp
     !> nmodes=order of the array, dims=dimensions in each mode
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in), optional :: at
     integer, intent(in), optional :: tdim(mode)
     logical, intent(in), optional :: bg 
     integer, intent(in), optional :: fo
     integer :: access_type
     integer :: addr, fo_int
     integer(tensor_mpi_kind) :: me
     logical :: master
     call tensor_stack_push("BasicTensor_ainit_TiledDistributed")

     fo_int = -1
     if(present(fo))fo_int = fo

     call tensor_get_rank(me, master)

     access_type=AT_All
     if(present(at)) access_type = at

     if(associated(T))then
        call tensor_status_quit("tensor is already initialized",83)
     endif

     !Find a free position in the persisitent array.
     addr = get_free_address(.true.)

     ! allocate and init the tensor
     allocate(p_arr%a(addr)%p, source = Temp)
     !This call is a workaround for an incomprehensible compiler bug, in principle there should not be a call!!
     if(fo_int<0)then
        call init_base(p_arr%a(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg)
     else
        call init_base(p_arr%a(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg,fo=fo_int)
     endif

     if(access_type == AT_All)                 T => p_arr%a(addr)%p
     if(access_type == AT_Master .and. master) T => p_arr%a(addr)%p

     call tensor_stack_pop()
     contains
        subroutine init_base(T,dims,mode,at,addr,tdim,bg,fo)
           implicit none
           !> output  tensor
           class(BasicTensor), pointer :: T
           !> nmodes=order of the array, dims=dimensions in each mode
           integer, intent(in) :: mode
           integer, intent(in) :: dims(mode)
           integer, intent(in) :: at, addr
           integer, intent(in), optional :: tdim(mode)
           logical, intent(in), optional :: bg 
           integer, intent(in), optional :: fo
           call tensor_stack_push("init_base")
           select type(T)
           class is(TiledDistributedTensor)
              call TiledDistributedTensor_init_all(T,dims,mode,at,addr,tdim=tdim,bg=bg,fo=fo)
           class default
              call tensor_status_quit("wrong class",83)
           end select
           call tensor_stack_pop()
        end subroutine init_base
  end subroutine BasicTensor_ainit_TiledDistributed

  subroutine BasicTensor_switch_access(self)
    implicit none
    !> intput\output tensor
    class(BasicTensor), pointer :: self
    integer(tensor_mpi_kind), parameter :: root = 0
    integer(tensor_mpi_kind) :: me,nnod
    logical :: master
    integer(tensor_standard_int),  pointer :: addr(:)
    class(BasicWorkingTypeTensor), pointer :: tmp1 => null()
    call tensor_stack_push("BasicTensor_switch_access")

    call tensor_get_rank(me,master)
    call tensor_get_size(nnod)

    call tensor_alloc_mem(addr,nnod)

    if(master)then


       select type(self)
       class is (TiledDistributedTensor)

          !On master switch from master to all access
          if(self%mpi%access_type == AT_Master)then

             if( tensor_buffer_is_init() ) then
                call tensor_buffer( self%mpi%addr, nnod )
             else
                call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
             endif

             self%mpi%access_type = AT_All

          !On master switch from all access to master access
          else if(self%mpi%access_type == AT_All)then

             self%mpi%access_type = AT_Master

          else
             call tensor_status_quit("wrong access type for TiledDistributedTensor",373)
          endif

       class is (TiledReplicatedTensor)

          !On master switch from master to all access
          if(self%mpi%access_type == AT_Master)then

             if( tensor_buffer_is_init() ) then
                call tensor_buffer( self%mpi%addr, nnod )
             else
                call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
             endif

             self%mpi%access_type = AT_All

          !On master switch from all access to master access
          else if(self%mpi%access_type == AT_All)then

             self%mpi%access_type = AT_Master

          else
             call tensor_status_quit("wrong access type for TiledReplicatedTensor",374)
          endif

       class is (DenseReplicatedTensor)

          !On master switch from master to all access
          if(self%mpi%access_type == AT_Master)then

             if( tensor_buffer_is_init() ) then
                call tensor_buffer( self%mpi%addr, nnod )
             else
                call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
             endif

             self%mpi%access_type = AT_All

          !On master switch from all access to master access
          else if(self%mpi%access_type == AT_All)then

             self%mpi%access_type = AT_Master

          else
             call tensor_status_quit("wrong access type for DenseReplicatedTensor",374)
          endif


       class default
          call tensor_status_quit("Unknown tensor class for this operation, this will result in a dead-lock",7353)
       end select

    else

       if(.not.associated(self))then

          !On slave switch from master to all access
          if( tensor_buffer_is_init() ) then
             call tensor_buffer( addr, nnod )
          else
             call tensor_mpi_bcast( addr, nnod, root, tensor_work_comm)
          endif

          if(.not. associated(p_arr%a(addr(me+1))%p))then
             call tensor_status_quit("The address is not associated on the slave",7353)
          endif

          self => p_arr%a(addr(me+1))%p

          select type(self)
          class is (TiledDistributedTensor)
             self%mpi%access_type = AT_All
          class is (TiledReplicatedTensor)
             self%mpi%access_type = AT_All
          class is (DenseReplicatedTensor)
             self%mpi%access_type = AT_All
          end select

       else

          !On slave switch from all access to master access
          select type(self)
          class is (TiledDistributedTensor)
             self%mpi%access_type = AT_Master
          type is (TiledReplicatedTensor)
             self%mpi%access_type = AT_Master
          type is (DenseReplicatedTensor)
             self%mpi%access_type = AT_Master
          end select
          self => null()
       endif

    endif

    call tensor_free_mem(addr)

    call tensor_stack_pop()
  end subroutine BasicTensor_switch_access
  subroutine BasicTensor_bcast_data(self,Ttype,root)
     implicit none
     !> intput\output tensor
     class(BasicTensor), pointer   :: self
     integer                       :: Ttype
     integer(tensor_mpi_kind) :: root 
     integer(tensor_mpi_kind) :: me,nnod
     logical :: master
     integer(tensor_standard_int), pointer :: addr(:)
     class(BasicWorkingTypeTensor), pointer :: tmp1 => null()
     integer :: iTtype
     logical :: finalize_here
     call tensor_stack_push("BasicTensor_bcast")

     call tensor_get_rank(me,master)
     call tensor_get_size(nnod)

     if(root==me) iTtype = Ttype

     if( tensor_buffer_is_init() ) then
        call tensor_buffer( iTtype )
        finalize_here = .false.
     else
        call tensor_buffer( iTtype, root=root, comm = tensor_work_comm)
        finalize_here = .true.
     endif

     if(root/=me .and. iTtype /= Ttype)then
        call tensor_status_quit("expected a different Tensor Type",4884)
     endif

     call tensor_buffer(self%p,size(self%p),finalize=finalize_here)

     call tensor_stack_pop()
  end subroutine BasicTensor_bcast_data

  subroutine BasicTensor_identify(self)
    implicit none
    !> intput\output tensor
    class(BasicTensor), pointer :: self
    integer(tensor_mpi_kind), parameter :: root = 0
    integer(tensor_mpi_kind) :: me,nnod
    logical :: master
    integer(tensor_standard_int), pointer :: addr(:)
    class(BasicWorkingTypeTensor), pointer :: tmp1 => null()
    call tensor_stack_push("BasicTensor_identify")

    call tensor_get_rank(me,master)
    call tensor_get_size(nnod)


    if(master)then

       select type(self)
       class is (TiledDistributedTensor)

          if( tensor_buffer_is_init() ) then
             call tensor_buffer( self%mpi%addr, nnod )
          else
             call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
          endif
       class is (TiledReplicatedTensor)

          if( tensor_buffer_is_init() ) then
             call tensor_buffer( self%mpi%addr, nnod )
          else
             call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
          endif
       class is (DenseReplicatedTensor)

          if( tensor_buffer_is_init() ) then
             call tensor_buffer( self%mpi%addr, nnod )
          else
             call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
          endif

       class default
          call tensor_status_quit("wrong tensor class, no tensor will be identified",7353)
       end select

    else

       call tensor_alloc_mem(addr,nnod)

       if(.not.associated(self))then

          !On slave switch from master to all access
          if( tensor_buffer_is_init() ) then
             call tensor_buffer( addr, nnod )
          else
             call tensor_mpi_bcast( addr, nnod, root, tensor_work_comm)
          endif

          if(.not. associated(p_arr%a(addr(me+1))%p))then
             call tensor_status_quit("The address is not associated on the slave",7353)
          endif

          self => p_arr%a(addr(me+1))%p

       else

          call tensor_status_quit("tensor already associated on slaves",4886)

       endif

       call tensor_free_mem(addr)

    endif

     call tensor_stack_pop()
  end subroutine BasicTensor_identify
  function call_slaves(T,ignore) result(cs)
     implicit none
     logical :: cs
     class(BasicTensor) :: T
     logical, intent(in), optional :: ignore
     integer(tensor_mpi_kind) :: me, nn
     logical :: master, ign
     call tensor_stack_push("call_slaves")

     ign = .false.
     if(present(ignore)) ign=ignore

     call tensor_get_rank(me,master)
     call tensor_get_size(nn)

     if(master .and. nn>1)then
        select type(T)
        type is (TiledDistributedTensor)
           cs = (T%mpi%access_type==AT_Master)
        type is (TiledReplicatedTensor)
           cs = (T%mpi%access_type==AT_Master)
        type is (DenseReplicatedTensor)
           cs = (T%mpi%access_type==AT_Master)
        class default
           if(ign)then
              cs =.false.
           else
              call tensor_status_quit("tensor type not implemented. This error can be ignored",84)
           endif
        end select
     else
        cs =.false.
     endif

     call tensor_stack_pop()
  end function call_slaves


  subroutine tensor_class_lock_win8(T,ti_idx,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     integer(tensor_long_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) ::node
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     call tensor_stack_push("tensor_class_lock_win8")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     select type(T)
     type is(TiledDistributedTensor)

        nnod8 = T%mpi%nnod
        offs8 = T%mpi%offset
        tsze8 = T%tsize
        gt8   = ti_idx

        call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
        node = node8

        call tensor_mpi_win_lock(node,T%Wi(widx8),locktype,ass=assert)

        T%lock_set(widx8)=.true.
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine tensor_class_lock_win8
  subroutine tensor_class_lock_win4(T,ti_idx,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     integer(tensor_standard_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) ::node
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     call tensor_stack_push("tensor_class_lock_win4")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     select type(T)
     type is(TiledDistributedTensor)

        nnod8 = T%mpi%nnod
        offs8 = T%mpi%offset
        tsze8 = T%tsize
        gt8   = ti_idx

        call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
        node = node8

        call tensor_mpi_win_lock(node,T%Wi(widx8),locktype,ass=assert)

        T%lock_set(widx8)=.true.
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine tensor_class_lock_win4

  subroutine BasicTensor_unlock_win(T,ti_idx)
     implicit none
     class(BasicTensor) :: T
     integer,intent(in) :: ti_idx
     integer(tensor_mpi_kind) :: node
     integer(tensor_long_int) :: wi_idx,dpos,didx,dwidx, gt8, nnod8,offs8,tsze8, node8
     call tensor_stack_push("BasicTensor_unlock_win")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif


     select type(T)
     type is (TiledDistributedTensor)
        nnod8 = T%mpi%nnod
        offs8 = T%mpi%offset
        tsze8 = T%tsize
        gt8   = ti_idx

        call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,dpos,didx,wi_idx)

        node    = node8

        call tensor_mpi_win_unlock(node,T%wi(wi_idx))

        T%lock_set(wi_idx) = .false.

     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine BasicTensor_unlock_win
  subroutine BasicTensor_lock_wins(T,locktype,assert,all_nodes,check)
     implicit none
     class(BasicTensor) :: T
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     integer(tensor_mpi_kind) :: node
     integer :: i
     logical :: an,ch
     call tensor_stack_push("BasicTensor_lock_wins")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     !Per default this routine only locks the window on the specific nodes where
     !the tiles reside
     an = .false.
     if(present(all_nodes))an = all_nodes
     ch = .false.
     if(present(check)) ch = check

     select type(T)
     type is (TiledDistributedTensor)
        if(an)then

           if(locktype == 'e') call tensor_warning("you called a &
              & lock_win on all windows on all nodees with an exclusive lock, &
              &that should not be done")

           do i=1,T%nWins
              call tensor_mpi_win_lock_all(T%Wi(i),ass=assert)
           enddo

        else
           if(ch)then
              do i=1,T%nWins
                 if( .not.T%lock_set(i) )call BasicTensor_lock_win(T,i,locktype,assert=assert)
              enddo
           else
              do i=1,T%nWins
                 if( T%lock_set(i) ) call tensor_status_quit("no lock should be set here",-1)
                 call BasicTensor_lock_win(T,i,locktype,assert=assert)
              enddo
           endif

        endif

        T%lock_set = .true.
     end select

     call tensor_stack_pop()
  end subroutine BasicTensor_lock_wins

  !\> \brief unlock all windows of a tensor 
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine BasicTensor_unlock_wins(T,check,all_nodes)
     implicit none
     class(BasicTensor) :: T
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     integer(tensor_mpi_kind) :: node, nnod
     integer :: dpos,didx,dwidx
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, i, node8, pos8, idx8, widx8
     logical :: ch,an
     call tensor_stack_push("BasicTensor_unlock_wins")

     ch = .false.
     if(present(check))     ch = check
     an = .false.
     if(present(all_nodes)) an = all_nodes

     if(ch.and.an)call tensor_status_quit("input error, an all &
        &node unlock can only be requested without check, since an MPI_UNLOCK_ALL &
        &needs a preceding MPI_LOCK_ALL",-1)


     select type(T)
     type is(TiledDistributedTensor)

        nnod8 = T%mpi%nnod
        offs8 = T%mpi%offset
        tsze8 = T%tsize

        if(an)then
           !UNLOCK ALL WINDOWS ON ALL NODES
           do i=1,T%nWins
              call tensor_mpi_win_unlock_all(T%Wi(i))
           enddo

           T%lock_set =.false.

        else

           if(ch)then

              !UNLOCK ALL WINDOWS THAT ARE MARKED AS LOCKED
              do i=1,T%nWins
                 if(T%lock_set(i))then
                    call get_residence_of_tile_basic(nnod8,offs8,tsze8,i,node8,pos8,idx8,widx8)
                    node = node8
                    call tensor_mpi_win_unlock(node,T%Wi(i))
                    T%lock_set(i)=.false.
                 endif
              enddo

           else

              !UNLOCK ALL WINDOWS 
              do i=1,T%nWins
                 call get_residence_of_tile_basic(nnod8,offs8,tsze8,i,node8,pos8,idx8,widx8)
                 node = node8
                 call tensor_mpi_win_unlock(node,T%Wi(i))
                 T%lock_set(i)=.false.
              enddo

           endif
        endif

     end select
     call tensor_stack_pop()
  end subroutine BasicTensor_unlock_wins

  subroutine tensor_async_buf_make_sure_tile_is_here(buf,T,cmidT)
     implicit none
     class(tensor_async_buffer) :: buf
     type(TiledDistributedTensor), intent(in) :: T
     integer, intent(in)      :: cmidT
     integer :: i, flushed_node, another_node,  dpos, didx, dwidx, ibufB
     integer(tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     logical :: found
     integer :: ibufT
     call tensor_stack_push("tensor_async_buf_make_sure_tile_is_here")

     call tensor_async_buf_find_tile_pos_in_buf(buf,cmidT,ibufT,found)

     ! set to not needed anymore
     if( found ) buf%l(ibufT) =.false.

#ifdef USE_REQUEST_MPI3_ROUTINES
     !call tensor_mpi_wait(buf%r(ibufT))
#endif

     if( alloc_in_dummy )then

        if( buf%f(ibufT) )then
           nnod8 = T%mpi%nnod
           offs8 = T%mpi%offset
           tsze8 = T%tsize
           gt8   = buf%i(ibufT)

#ifdef VAR_BRUTE_FLUSH
           ! Flush a window irrespective of the nodes
           call TiledDistributedTensor_flush_win(T, gtidx=cmidT)

           call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)

           flushed_node = node8
           dpos         = pos8
           didx         = idx8
           dwidx        = widx8

           do i = 1, buf%n

              if( buf%f(i) )then

                 gt8   = buf%i(i)
                 call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)
                 another_node = node8
                 dpos         = pos8
                 didx         = idx8
                 dwidx        = widx8

                 if(another_node == flushed_node)then

                    buf%f(i) = .false.

                 endif

              endif
           enddo
#else
           ! Only flush the owner
           call TiledDistributedTensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)
           buf%f(ibufT) = .false.
#endif

        endif

     else

        if(T%lock_set(cmidT))call BasicTensor_unlock_win(T,cmidT)

     endif


     call tensor_stack_pop()
  end subroutine tensor_async_buf_make_sure_tile_is_here


  subroutine fill_buffer_for_blas1_like(buf,current,A,B,bbuf,order,load_it)
     implicit none
     class(tensor_async_buffer)     :: buf
     class(TiledDistributedTensor), intent(in) :: A,B
     integer, intent(in)            :: current,order(B%mode)
     real(tensor_dp), intent(inout) :: bbuf(:,:)
     logical, intent(in)            :: load_it
     integer :: next, gc
     integer :: mA(A%mode), tdimA(A%mode)
     integer :: mB(B%mode), ntpmB(B%mode)
     integer :: i,j,k, cmidA, cmidB, ibufB, nelmsTA
     logical :: contM, TisA, TisB, get_new, found, break_condition, BDense
     integer :: maxcntr
     real(tensor_dp), pointer :: t(:)
     call tensor_stack_push("fill_buffer_for_blas1_like")

     maxcntr         = A%nlti
     break_condition = ( count(buf%l) < buf%n ) .and. (current < maxcntr)
     next            = current + 1

     do while (break_condition)

        !get the global combined and global mode indices of the current C tile
        gc = A%ti(next)%gt

        call get_midx(gc,mA,A%ntpm,A%mode)

        do i=1,B%mode
           mB(i) = mA(order(i))
        enddo

        !get number of elements in tiles for A and B
        tdimA   =  A%ti(next)%d
        nelmsTA =  A%ti(next)%e

        cmidB   = get_cidx(mB,B%ntpm,B%mode)

        call check_if_new_instance_needed(cmidB,buf%i,buf%n,get_new,pos=ibufB,set_needed=buf%l)
       
        if( get_new .and. load_it )then

           call find_free_pos_in_buf(buf%l,buf%n,ibufB,found)

           if( found )then

#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif

              call TiledDistributedTensor_get_tile(B,cmidB,bbuf(:,ibufB),nelmsTA,flush_it=.false.)


#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_WORK )
#endif

              buf%i(ibufB) = cmidB
              buf%l(ibufB) = .true.
              buf%f(ibufB) = .true.

           endif

        endif

        next = next + 1
        break_condition = ( (count(buf%l) < buf%n) .and. ( next <= maxcntr ) )

     enddo
     call tensor_stack_pop()
  end subroutine fill_buffer_for_blas1_like
  function tensor_TiledDistributed_norm(T,x) result(nrm)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     real(tensor_dp), intent(in) :: x
     real(tensor_dp) :: nrm, send_x
     real(tensor_dp), pointer :: tile(:) 
     integer :: i,j,nl,nlti
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     call tensor_stack_push("tensor_TiledDistributed_norm")
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
     if(me==root.and.T%mpi%access_type==AT_Master) then
        call pdm_tensor_sync(JOB_GET_NRM2_TILED,T)
        send_x = x
        call tensor_buffer(send_x,root=root,comm=tensor_work_comm)
        call tensor_buffer_finalize()
     endif

     nrm=0.0E0_tensor_dp

     nlti = T%nlti

     !$omp parallel do default(NONE) reduction(+:nrm) private(i,j,nl,tile) shared(T,nlti,x)
     do i=1,nlti

        nl   = T%ti(i)%e
        tile => T%ti(i)%t

        do j=1, nl
           nrm = nrm + abs(tile(j))**x
        enddo

     enddo
     !$omp end parallel do

     if(T%mpi%access_type==AT_Master) call tensor_mpi_reduce(nrm,root,tensor_work_comm)
     if(T%mpi%access_type==AT_All   ) call tensor_mpi_allreduce(nrm,tensor_work_comm)

     nrm = nrm**(1.0_tensor_dp/x)

     call tensor_stack_pop()
  end function tensor_TiledDistributed_norm

  subroutine BasicTensor_lock_local_wins(T,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) :: node
     integer :: i,gt
     call tensor_stack_push("BasicTensor_lock_local_wins")
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(node)

     select type(T)
     type is (TiledDistributedTensor)
        if( alloc_in_dummy )then

           call tensor_mpi_win_lock(node,T%wi(1),locktype,ass=assert)
           T%lock_set(1) = .true.

        else

           do i=1,T%nlti
              gt = T%ti(i)%gt
              call BasicTensor_lock_win(T,gt,locktype,assert=assert)
           enddo

        endif
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine BasicTensor_lock_local_wins
  subroutine BasicTensor_unlock_local_wins(T)
     implicit none
     class(BasicTensor) :: T
     integer(tensor_mpi_kind) :: node
     integer :: i,gt
     call tensor_stack_push("BasicTensor_unlock_local_wins")
     call tensor_get_rank(node)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     select type(T)
     type is (TiledDistributedTensor)
        if( alloc_in_dummy )then

           call tensor_mpi_win_unlock(node,T%wi(1))
           T%lock_set(1) = .false.

        else

           do i=1,T%nlti
              gt = T%ti(i)%gt
              call BasicTensor_unlock_win(T,gt)
           enddo

        endif
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine BasicTensor_unlock_local_wins

!ENDIF VAR_MPI
#endif    


  subroutine TiledTensor_cp_data2fort(arr,fort,nelms,order)
     implicit none
     class(TiledTensor),intent(in) :: arr
     integer(tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     integer, intent(in), optional :: order(arr%mode)
     integer :: i,j,k,minimode(arr%mode),o(arr%mode), mode
     integer :: glbmodeidx(arr%mode),glbidx,nelintile,tdim(arr%mode),fullfortdim(arr%mode)
     real(tensor_dp), pointer :: tmp(:)
     call tensor_stack_push("TiledTensor_cp_data2fort")

     tdim = arr%tdim
     mode = arr%mode


     if(nelms/=arr%nelms)call tensor_status_quit("array dimensions are not the same",lspdm_stdout)

#ifdef VAR_MPI
     select type(arr)
     type is (TiledDistributedTensor)
        call tensor_alloc_mem(tmp,arr%tsize)
     end select
#endif

     do i=1,arr%mode
        o(i)=i
     enddo
     if(present(order))o=order

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     do i=1,arr%ntiles

        nelintile = get_Tsize_c(i,int(arr%dims),int(arr%tdim),int(arr%mode))

        select type(arr)
#ifdef VAR_MPI
        type is (TiledDistributedTensor)
           call TiledDistributedTensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp,nelintile)
#endif
        class is (TiledTensor)
           tmp => arr%ti(i)%t
        end select

        call tile_in_fort(1.0E0_tensor_dp,tmp,i,tdim,0.0E0_tensor_dp,fort,fullfortdim,mode,o)
     enddo

#ifdef VAR_MPI
     select type(arr)
     type is (TiledDistributedTensor)
        call tensor_free_mem(tmp)
     end select
#endif
     tmp => null()

    call tensor_stack_pop()
  end subroutine TiledTensor_cp_data2fort

  subroutine BasicTensor_scale(T,sc,force_sync)
     implicit none
     class(BasicTensor)          :: T
     real(tensor_dp), intent(in) :: sc
     logical, intent(in),optional :: force_sync
#ifdef VAR_MPI
     integer     :: i,ntiles
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me
#endif
     real(tensor_dp) :: sc_int
     logical :: fs 
     call tensor_stack_push("BasicTensor_scale")

     sc_int = sc

     fs = .false.
     if(present(force_sync))fs=force_sync

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

#ifdef VAR_MPI
     if(call_slaves(T,ignore=.true.))then
        call pdm_tensor_sync(JOB_TENSOR_SCALE,T)
        call tensor_mpi_bcast(sc_int,root,tensor_work_comm)
     endif
#endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     select type(T)
     class is (DenseTensor)
        call dscal(int(T%nelms),sc_int,T%p,1)
        fs = .false.

#ifdef VAR_MPI
     type is (TiledReplicatedTensor)
        do i=1,T%ntiles
           call dscal(int(T%ti(i)%e),sc_int,T%ti(i)%t,1)
        enddo

     type is (TiledDistributedTensor)
        do i=1,T%nlti
           call dscal(int(T%ti(i)%e),sc_int,T%ti(i)%t,1)
        enddo


#endif
     class default
        call tensor_status_quit("Type not yet implemented",lspdm_stdout)
     end select

#ifdef VAR_MPI
     if( tensor_always_sync .or. fs) call tensor_mpi_barrier(tensor_work_comm)
#endif

    call tensor_stack_pop()
  end subroutine BasicTensor_scale

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: zero a BasicTensor
  !Output:
  !       - self: the BasicTensor
  subroutine BasicTensor_zero(p)
     implicit none
     class(BasicTensor), pointer :: p
     integer :: i, ntiles
      
     select type(p)
     class is (DenseTensor)
        !omp workshare
        do i = 1,size(p%p)
           p%p(i)=0.0E0_tensor_dp
        enddo
        !omp end workshare
     type is (TiledTensor)
        !omp workshare
        do i = 1,size(p%p)
           p%p(i)=0.0E0_tensor_dp
        enddo
        !omp end workshare
#ifdef VAR_MPI 
     type is(TiledReplicatedTensor)
        call PDMTiledTensor_zero(p)
     type is(TiledDistributedTensor)
        call PDMTiledTensor_zero(p)
#endif
     class default
        call tensor_status_quit("ERROR(tensor_zero):not yet implemented",-1)
     end select

  end subroutine BasicTensor_zero

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief freeing routine for the hierarchical tensor type rather than the monolithic type
  subroutine tensor_free_p(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T
    call tensor_stack_push("tensor_free_p with:"//trim(T%label))

    if(.not.associated(T))then
       call tensor_status_quit("tensor is not initialized",84)
    endif
        
#ifdef VAR_MPI
    if(call_slaves(T,ignore=.true.)) call pdm_tensor_sync(JOB_FREE_TENSOR_PDM,T)
#endif

    ! This is a workaround for the pgi compiler, otherwise we would just call T%free()
    call tensor_free_all(T)

    deallocate(T)
    T => null()

    call tensor_stack_pop()
  end subroutine tensor_free_p


  subroutine tensor_free_all(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T
    call tensor_stack_push("tensor_free_all")

    ! each type should be implemented individually
    select type(T)
    type is(DenseTensor1D)
       call DenseTensor_free_all(T)
    type is(DenseTensor2D)
       call DenseTensor_free_all(T)
    type is(DenseTensor3D)
       call DenseTensor_free_all(T)
    type is(DenseTensor4D)
       call DenseTensor_free_all(T)
    type is(DenseTensor5D)
       call DenseTensor_free_all(T)
    type is(DenseTensor6D)
       call DenseTensor_free_all(T)
    type is(DenseTensor7D)
       call DenseTensor_free_all(T)
    type is(DenseTensorND)
       call DenseTensor_free_all(T)
    type is(TiledTensor)
       call TiledTensor_free_all(T)
#ifdef VAR_MPI
    type is(DenseReplicatedTensor)
       call DenseReplicatedTensor_free_all(T)
    type is(TiledReplicatedTensor)
       call TiledReplicatedTensor_free_all(T)
    type is(TiledDistributedTensor)
       call TiledDistributedTensor_free_all(T)
#endif
    class default
       call tensor_status_quit("type not implemented",84)
    end select

    call tensor_stack_pop()
  end subroutine tensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the label of a tensor
  !Input:
  !       - label: the tensor label
  !Output:
  !       - self:  The BasicTensor
  subroutine BasicTensor_set_label(self,label)
     implicit none
     class(BasicTensor), intent(inout) :: self
     character*(*),intent(in)          :: label
     character(tensor_name_length)     :: lab_int
     integer(tensor_mpi_kind), parameter :: root = 0

#ifdef VAR_MPI
     if(call_slaves(self,ignore=.true.))then
        call pdm_tensor_sync(JOB_TENSOR_SET_LABEL,self)
        write(lab_int,'(A)') trim(label)
        call tensor_buffer(lab_int,init_size=tensor_name_length,root=root,comm=tensor_work_comm)
        call tensor_buffer_finalize()
     endif
#endif

     write(self%label,*) trim(label)
     self%label = adjustl(self%label)

  end subroutine BasicTensor_set_label
#endif














!  subroutine tensor_set_element_tiled(self,idx,elm)
!     implicit none
!     type(tensor)  :: self
!     integer, intent(in) :: idx(self%mode)
!     real(tensor_dp), intent(in) :: elm
!     integer :: tile_comb, post_comb
!     integer :: tile_mode(self%mode)
!     integer :: post_mode(self%mode)
!     integer :: tile_dims(self%mode)
!     integer :: m
!     integer(tensor_long_int) :: rank, pos, tidx, widx
!
!     !identify tile and position in tile and the tile dimensions
!     do m = 1, self%mode
!
!        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
!           call tensor_status_quit("ERROR(tensor_set_element_tiled): set out of bounds",838)
!        endif
!
!        tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
!        post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1
!
!        if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
!           tile_dims(m) = self%tdim(m)
!        else
!           tile_dims(m) = mod( self%dims(m), self%tdim(m))
!        endif
!
!     enddo
!
!     tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
!     post_comb = get_cidx(post_mode,tile_dims,self%mode)
!
!     select case (self%itype)
!     case(TT_TiledTensor,TT_TiledReplicatedTensor)
!        self%ti(tile_comb)%t(post_comb) = elm
!
!#ifdef VAR_MPI
!     case(TT_TiledDistributedTensor)
!
!       call get_residence_of_tile_basic(&
!          &int(self%nnod,  kind=tensor_long_int),&
!          &int(self%offset,kind=tensor_long_int),&
!          &int(self%tsize,     kind=tensor_long_int),&
!          &int(tile_comb,      kind=tensor_long_int),&
!          & rank, pos, tidx, widx)
!
!       if(.not.self%lock_set(widx))then
!          call tensor_mpi_win_lock(int(rank,kind=tensor_mpi_kind),self%wi(widx),'e')
!       endif
!
!       call tensor_mpi_put(elm,tidx+post_comb-1,int(rank,kind=tensor_mpi_kind),self%wi(widx))
!
!       if(.not.self%lock_set(widx))then
!          call tensor_mpi_win_unlock(int(rank,kind=tensor_mpi_kind),self%wi(widx))
!       else
!          call tensor_mpi_win_flush(int(rank,kind=tensor_mpi_kind),self%wi(widx))
!       endif
!
!#endif
!    case default
!       call tensor_status_quit("ERROR(tensor_set_element_tiled): unkown TiledTensor or VAR_MPI not set",838)
!    end select
!
!end subroutine tensor_set_element_tiled

!function tensor_get_element_tiled(self,idx) result(elm)
!   implicit none
!   class(tensor)  :: self
!   integer, intent(in) :: idx(self%mode)
!   real(tensor_dp) :: elm
!   integer :: tile_comb, post_comb
!   integer :: tile_mode(self%mode)
!   integer :: post_mode(self%mode)
!   integer :: tile_dims(self%mode)
!   integer :: m
!   integer(tensor_long_int) :: rank, pos, tidx, widx
!
!   !identify tile and position in tile and the tile dimensions
!   do m = 1, self%mode
!
!      if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
!         call tensor_status_quit("ERROR(tensor_get_element_tiled): get out of bounds",838)
!      endif
!
!      tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
!      post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1
!      if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
!         tile_dims(m) = self%tdim(m)
!      else
!         tile_dims(m) = mod( self%dims(m), self%tdim(m))
!      endif
!   enddo
!   tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
!   post_comb = get_cidx(post_mode,tile_dims,self%mode)
!
!   select case(self%itype)
!   case(TT_TiledTensor, TT_TiledReplicatedTensor)
!      elm = self%ti(tile_comb)%t(post_comb)
!#ifdef VAR_MPI
!   case(TT_TiledDistributedTensor )
!
!      call get_residence_of_tile_basic(&
!         &int(self%nnod,  kind=tensor_long_int),&
!         &int(self%offset,kind=tensor_long_int),&
!         &int(self%tsize,     kind=tensor_long_int),&
!         &int(tile_comb,      kind=tensor_long_int),&
!         & rank, pos, tidx, widx)
!
!      if(.not.self%lock_set(widx))then
!         call tensor_mpi_win_lock(int(rank,kind=tensor_mpi_kind),self%wi(widx),'e')
!      endif
!
!      call tensor_mpi_get(elm,tidx+post_comb-1,int(rank,kind=tensor_mpi_kind),self%wi(widx))
!
!      if(.not.self%lock_set(widx))then
!         call tensor_mpi_win_unlock(int(rank,kind=tensor_mpi_kind),self%wi(widx))
!      else
!         call tensor_mpi_win_flush(int(rank,kind=tensor_mpi_kind),self%wi(widx))
!      endif
!
!#endif
!   case default
!      call tensor_status_quit("ERROR(tensor_get_element_tiled): unkown tensor or VAR_MPI not set",838)
!   end select
!
!end function tensor_get_element_tiled

  !> \brief main subroutine for the communication of nodes on grid handling 
  !arr structures. this routine assumes, that always the process with rank 0 in
  !the given communicator is the "manager"
  !> \author Patrick Ettenhuber
  !> \date May 2012
!  subroutine pdm_tensor_sync_old(job,a,b,c,d)
!     implicit none
!     !> job is input for master and output for slaves, the arguments have to be
!     !in the job paramenters list in top of this file
!     integer                          :: job
!     !> the communicator on which this routine should work
!     !integer(tensor_mpi_kind),intent(in) :: comm
!     !the array(s) to be passed to the slaves for which the operation is
!     !performed
!     type(tensor)                      :: a
!     type(tensor),optional             :: b,c,d
!
!     !> comm arrays
!     integer,pointer                  :: TMPI(:), dims(:)
!     !character :: TMPC(12)
!     integer :: i, j, context,modes(3),counter, stat,ierr,basic
!     integer(tensor_mpi_kind)            :: sendctr,me,nn, comm
!     integer(tensor_mpi_kind), parameter :: root = 0
!     logical                          :: loc
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!
!     modes=0
!#ifdef VAR_MPI
!     comm = tensor_work_comm
!
!     call tensor_get_rank(me)
!     call tensor_get_size(nn)
!
!     basic = 12
!
!     loc = .false.
!     if(loc) call tensor_status_quit("ERROR(pdm_tensor_sync): this feature has been deactivated",-1)
!
!     if( me == root) then
!        !**************************************************************************************
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!code for MASTER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        !**************************************************************************************
!        !Wake up slaves
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_COMM )
!#endif
!        call tensor_mpi_bcast( TENSOR_SLAVES_TO_SLAVE_ROUTINE, me, tensor_work_comm)
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_WORK )
!#endif
!        !1     = JOB
!        !2-5   = address in slot a-c
!        !5-8   = modes a-c
!        !9-13  = zero -> bool passed as integer for a-c
!        !rest specifies dimensions
!        counter = basic
!        !if (present(A)) then
!           counter     = counter+2*A%mode
!        !endif
!        if (present(B)) then
!           counter     = counter+2*B%mode
!        endif
!        if (present(C)) then
!           counter     = counter+2*C%mode
!        endif
!        if (present(D)) then
!           counter     = counter+2*D%mode
!        endif
!
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_COMM )
!#endif
!        call tensor_mpi_bcast(counter,root,comm)
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_WORK )
!#endif
!
!        call tensor_alloc_mem(TMPI,counter)
!
!        !change counter and basic for checking in the end
!        TMPI(1) = counter
!        counter = basic
!        basic   = TMPI(1) 
!
!        !get comm vector done
!        TMPI    = 0
!        TMPI(1) = job
!        !if (present(A)) then
!           TMPI(6)                        = A%mode
!           if(A%zeros) TMPI(10)           = 1
!           TMPI(counter+1:counter+A%mode) = A%dims
!           counter = counter + A%mode
!           TMPI(counter+1:counter+A%mode) = A%tdim
!           counter = counter + A%mode
!        !endif
!        if (present(B)) then
!           TMPI(7)                        = B%mode
!           if(B%zeros) TMPI(11)            = 1
!           TMPI(counter+1:counter+B%mode) = B%dims
!           counter = counter + B%mode
!           TMPI(counter+1:counter+B%mode) = B%tdim
!           counter = counter + B%mode
!        endif
!        if (present(C)) then
!           TMPI(8)                        = C%mode
!           if(C%zeros) TMPI(12)           = 1
!           TMPI(counter+1:counter+C%mode) = C%dims
!           counter = counter + C%mode
!           TMPI(counter+1:counter+C%mode) = C%tdim
!           counter = counter + C%mode
!        endif
!        if (present(D)) then
!           TMPI(10)                       = D%mode
!           if(D%zeros) TMPI(13)           = 1
!           TMPI(counter+1:counter+D%mode) = D%dims
!           counter = counter + D%mode
!           TMPI(counter+1:counter+D%mode) = D%tdim
!           counter = counter + D%mode
!        endif
!
!        if(counter/=basic)call tensor_status_quit("ERROR(pdm_tensor_sync):different number of&
!           & elements for MASTER",lspdm_stdout)
!        !if(loc)then
!        !if(nn>1.and.present(A).and..not.associated(A%addr_loc))&
!        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array A not associated",lspdm_stdout)
!        !if(nn>1.and.present(B).and..not.associated(B%addr_loc))&
!        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array B not associated",lspdm_stdout)
!        !if(nn>1.and.present(C).and..not.associated(C%addr_loc))&
!        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array C not associated",lspdm_stdout)
!        !if(nn>1.and.present(D).and..not.associated(D%addr_loc))&
!        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array D not associated",lspdm_stdout)
!        !else
!        if(nn>1)then
!           if(.not.associated(A%addr_p_arr))&
!              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array A not associated",lspdm_stdout)
!        endif
!        if(nn>1.and.present(B))then
!           if(.not.associated(B%addr_p_arr))&
!              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array B not associated",lspdm_stdout)
!        endif
!        if(nn>1.and.present(C))then
!           if(.not.associated(C%addr_p_arr))&
!              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array C not associated",lspdm_stdout)
!        endif
!        if(nn>1.and.present(D))then
!           if(.not.associated(D%addr_p_arr))&
!              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array D not associated",lspdm_stdout)
!        endif
!        !endif
!
!
!        do sendctr=1,nn-1
!           TMPI(2)  = A%addr_p_arr(sendctr+1)
!           if (present(B)) TMPI(3)  = B%addr_p_arr(sendctr+1)
!           if (present(C)) TMPI(4)  = C%addr_p_arr(sendctr+1)
!           if (present(D)) TMPI(5)  = D%addr_p_arr(sendctr+1)
!
!#ifdef TENSORS_IN_LSDALTON
!           call time_start_phase( PHASE_COMM )
!#endif
!           call tensor_mpi_sendrecv( TMPI, counter, comm, root, sendctr)
!#ifdef TENSORS_IN_LSDALTON
!           call time_start_phase( PHASE_WORK )
!#endif
!        enddo
!        call tensor_free_mem(TMPI)
!
!
!     else  
!
!        !**************************************************************************************
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!code for SLAVES!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        !**************************************************************************************
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_COMM )
!#endif
!        call tensor_mpi_bcast( counter, root, comm )
!        call tensor_alloc_mem( TMPI, counter )
!        call tensor_mpi_sendrecv( TMPI, counter, comm, root, me)
!#ifdef TENSORS_IN_LSDALTON
!        call time_start_phase( PHASE_WORK )
!#endif
!
!        !get data from info vector; THIS COUNTER CONSTRUCTION HAS TO BE REWRITTEN
!        !if NEEDED FOR NOW IT IS CONVENIENT, BECAUSE IT IS SIMPLE
!        counter = basic
!        job = TMPI(1) !slaves needs to know what to do
!        !1     = JOB
!        !2-5   = address in slot a-c
!        !6-9   = modes a-c
!        !10-13 = zero -> bool passed as integer for a-c
!        !rest specifies dimensions
!        if (TMPI(2).gt.0) then
!           A = p_arr%a(TMPI(2))
!        else
!           if(TMPI(6).gt.0)then
!              A%mode                = TMPI(6)
!              if(TMPI(10)==1) A%zeros= .true.
!              call tensor_set_dims(A,TMPI(counter+1:counter+A%mode),int(A%mode))
!              counter = counter + A%mode
!              call tensor_set_tdims(A,TMPI(counter+1:counter+A%mode),int(A%mode))
!              counter = counter + A%mode
!           endif
!        endif
!        if (TMPI(3).gt.0) then
!           B = p_arr%a(TMPI(3))
!        else
!           if(TMPI(7).gt.0)then
!              B%mode                = TMPI(7)
!              if(TMPI(11)==1)B%zeros= .true.
!              call tensor_set_dims(B,TMPI(counter+1:counter+B%mode),int(B%mode))
!              counter = counter + B%mode
!              call tensor_set_tdims(B,TMPI(counter+1:counter+B%mode),int(B%mode))
!              counter = counter + B%mode
!           endif
!        endif
!        if (TMPI(4).gt. 0) then
!           C = p_arr%a(TMPI(4))
!        else
!           if(TMPI(8).gt.0)then
!              C%mode                = TMPI(8)
!              if(TMPI(12)==1)C%zeros= .true.
!              call tensor_set_dims(C,TMPI(counter+1:counter+C%mode),int(C%mode))
!              counter = counter + C%mode
!              call tensor_set_tdims(C,TMPI(counter+1:counter+C%mode),int(C%mode))
!              counter = counter + C%mode
!           endif
!        endif
!        if (TMPI(5).gt. 0) then
!           !C = associate_to_p_arr(TMPI(4))
!           D = p_arr%a(TMPI(5))
!        else
!           if(TMPI(9).gt.0)then
!              D%mode                = TMPI(9)
!              if(TMPI(13)==1)D%zeros= .true.
!              call tensor_set_dims(D,TMPI(counter+1:counter+D%mode),int(D%mode))
!              counter = counter + D%mode
!              call tensor_set_tdims(D,TMPI(counter+1:counter+D%mode),int(D%mode))
!              counter = counter + D%mode
!           endif
!        endif
!        call tensor_free_mem(TMPI)
!     endif
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!#endif
!  end subroutine pdm_tensor_sync_old

  !> \author Patrick Ettenhuber
  !> \date December 2012
  !> \brief get an array from the persistent array by specifying its address
!  function get_tensor_from_parr(addr) result(arr)
!     implicit none
!     !> the address of the array to extract
!     integer,intent(in) :: addr
!     !> array extracted from persisten array 
!     type(tensor) :: arr
!     arr=p_arr%a(addr)
!  end function get_tensor_from_parr
end module tensor_pdm_operations_simple_module
