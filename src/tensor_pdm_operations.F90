!> @file
!> This is the file where all higher order pdm operations should go, especially,
!everything that has to do with arrays, allocating, feeing and so on, the one
!sided wrappers should go to lspdm_base_module
!> \author Patrick Ettenhuber
!> \date April 2013
module tensor_pdm_operations_module
  use,intrinsic :: iso_c_binding,only:c_f_pointer,c_loc

  use get_idx_mod
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_mpi_binding_module
  use tensor_bg_buf_module
  use tensor_buffer_handling_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_type_allocator_module

  use tensor_basic_module
  use tensor_pdm_basic_module
  use tensor_pdm_jobs_module

#ifdef VAR_TENSOR_CLASS
  use tensor_DenseTensor_type_module
  use tensor_TiledTensor_type_module
#endif

  use tensor_get_tile_module
  use tensor_put_tile_module
  use tensor_acc_tile_module

  !INTERFACES
  !**********
#ifdef VAR_MPI
  interface tensor_lock_win
     module procedure tensor_lock_win8, &
                    & tensor_lock_win4
#ifdef VAR_TENSOR_CLASS
     module procedure tensor_class_lock_win8, &
                    & tensor_class_lock_win4
#endif
  end interface tensor_lock_win

  interface tensor_lock_wins
     module procedure tensor_lock_wins_type
#ifdef VAR_TENSOR_CLASS
     module procedure tensor_lock_wins_class
#endif
  end interface tensor_lock_wins

  interface tensor_unlock_wins
     module procedure tensor_unlock_wins_type
#ifdef VAR_TENSOR_CLASS
     module procedure tensor_unlock_wins_class
#endif
  end interface tensor_unlock_wins

  interface tensor_flush_win
     module procedure tensor_flush_win_type
#ifdef VAR_TENSOR_CLASS
     module procedure TiledDistributedTensor_flush_win
#endif
  end interface tensor_flush_win

  interface tensor_unlock_win
     module procedure tensor_unlock_win_type
#ifdef VAR_TENSOR_CLASS
     module procedure tensor_unlock_win_class
#endif
  end interface tensor_unlock_win

  !interface tensor_scatter
  !   module procedure tensor_scatter_old, TiledDistributedTensor_scatter
  !end interface tensor_scatter

  !interface tensor_gather
  !   module procedure tensor_gather_old, TiledDistributedTensor_gather
  !end interface tensor_gather

  interface tensor_lock_local_wins
     module procedure tensor_lock_local_wins_type, tensor_lock_local_wins_class
  end interface tensor_lock_local_wins

  interface tensor_unlock_local_wins
     module procedure tensor_unlock_local_wins_type, tensor_unlock_local_wins_class
  end interface tensor_unlock_local_wins

#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
  abstract interface
     subroutine put_acc_tile_t(arr,globtilenr,fort,nelms,flush_it,req)
        import tensor,tensor_long_int, tensor_dp, tensor_mpi_kind
        implicit none
        type(tensor),intent(in) :: arr
        integer(kind=tensor_long_int),intent(in) :: globtilenr
        integer(kind=tensor_long_int),intent(in) :: nelms
        real(tensor_dp),intent(inout) :: fort(nelms)
        logical, optional, intent(in) :: flush_it
        integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     end subroutine put_acc_tile_t
#ifdef VAR_TENSOR_CLASS
     subroutine put_acc_tile_c(arr,globtilenr,fort,nelms,flush_it,req)
        import TiledDistributedTensor,tensor_long_int, tensor_dp, tensor_mpi_kind
        implicit none
        type(TiledDistributedTensor),intent(in) :: arr
        integer(kind=tensor_long_int),intent(in) :: globtilenr
        integer(kind=tensor_long_int),intent(in) :: nelms
        real(tensor_dp),intent(inout) :: fort(nelms)
        logical, optional, intent(in) :: flush_it
        integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     end subroutine put_acc_tile_c
#endif
  end interface
#endif


  type tensor_async_buffer
     integer :: n
     integer, pointer :: i(:) => null()
     logical, pointer :: l(:) => null()
     logical, pointer :: f(:) => null()
     contains
     procedure :: init       => tensor_async_buffer_initialize
     procedure :: free       => tensor_async_buffer_free
     procedure :: check_l    => tensor_async_buffer_check_no_l
     procedure :: find       => tensor_async_buf_find_tile_pos_in_buf
#ifdef VAR_TENSOR_CLASS
     procedure :: tile_here  => tensor_async_buf_make_sure_tile_is_here
#endif
  end type tensor_async_buffer

  interface pdm_tensor_sync
     module procedure pdm_tensor_sync_old,&
                    & pdm_tensor_sync_jobonly
#ifdef VAR_TENSOR_CLASS
     module procedure pdm_tensor_sync_new, &
                    & pdm_tensor_sync_wrapper1, &
                    & pdm_tensor_sync_wrapper2, &
                    & pdm_tensor_sync_wrapper3, &
                    & pdm_tensor_sync_wrapper4
#endif
  end interface pdm_tensor_sync
#endif

  contains

  !> \brief intitialize storage room for the tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date May 2013
  subroutine init_persistent_array()
     implicit none
     integer :: i

     call tensor_alloc_mem_type(p_arr%a,n_arrays)
#ifdef VAR_TENSOR_CLASS
     allocate(p_arr%b(n_arrays))
#endif
     call tensor_alloc_mem(p_arr%free_addr_on_node,n_arrays)


     do i = 1, n_arrays
        p_arr%free_addr_on_node(i) = .true.
        call tensor_reset_value_defaults(p_arr%a(i)) 
        call tensor_nullify_pointers(p_arr%a(i)) 
     end do

     !set defaults for comm buffer
     gm_buf%n    = 0
     gm_buf%init = .false.
  end subroutine init_persistent_array
  !>  \brief free storage room for the tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date May 2013
  subroutine free_persistent_array()
     implicit none
     integer :: i
     if(associated(p_arr%a))then

        do i = 1, n_arrays
           call tensor_reset_value_defaults(p_arr%a(i)) 
           call tensor_nullify_pointers(p_arr%a(i)) 
        end do

        call tensor_free_mem_type(p_arr%a)
#ifdef VAR_TENSOR_CLASS
        deallocate(p_arr%b)
#endif

     endif

     if(associated(p_arr%free_addr_on_node))then
        call tensor_free_mem(p_arr%free_addr_on_node)
     endif

  end subroutine free_persistent_array

  subroutine new_group_reset_persistent_array
     implicit none
     p_arr%new_offset = 0
  end subroutine new_group_reset_persistent_array


  ! initalizing the global buffer array
  subroutine lspdm_init_global_buffer(call_slaves_from_slaveroutine)
     implicit none
     logical, intent(in) :: call_slaves_from_slaveroutine
     integer(kind=tensor_mpi_kind) :: me
     integer :: i, checked
     integer(kind=tensor_long_int) :: nelms

     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)

     if( me == 0 .and. call_slaves_from_slaveroutine )then
        call pdm_tensor_sync(JOB_LSPDM_INIT_GLOBAL_BUFFER)
     endif

#endif

     if( gm_buf%init )then
        call tensor_status_quit("ERROR(lspdm_init_global_buffer): global buffer already initialized",-1)
     endif

     !Find the buffer size based on the allocated arrays
     checked  = 0
     nelms    = 0
     gm_buf%n = 0
     LoopAllAllocd: do i=1,n_arrays

        if(.not.p_arr%free_addr_on_node(i))then
           if(p_arr%a(i)%itype==TT_TILED_DIST.or.p_arr%a(i)%itype==TT_TILED_REPL)then

              nelms = max(nelms,long1*2*p_arr%a(i)%tsize)

              !counter for fast exit
              checked = checked + 1
           endif
        endif

        if(checked>=p_arr%arrays_in_use) exit LoopAllAllocd

     enddo LoopAllAllocd

     call lspdm_reinit_global_buffer(nelms)

     gm_buf%init = .true.

  end subroutine lspdm_init_global_buffer

  subroutine lspdm_reinit_global_buffer(nelms)
     implicit none
     integer(kind=tensor_long_int), intent(in) :: nelms

     if(nelms > gm_buf%n)then

        if((8.0E0_tensor_dp*nelms)/(1024.0**2) > 500.0E0_tensor_dp)then
           print *,"WARNING(lspdm_reinit_global_buffer): background buffer more than&
              & 500MB. Smaller tiles or switching off the background buffer prevent&
              & this warning"
        endif

        if( associated(gm_buf%buf) ) call tensor_free_mem(gm_buf%buf)

        gm_buf%n = nelms

        call tensor_alloc_mem(gm_buf%buf,gm_buf%n)

     endif

  end subroutine lspdm_reinit_global_buffer

  ! freeing the global buffer array
  subroutine lspdm_free_global_buffer(call_slaves_from_slaveroutine)
     implicit none
     logical, intent(in) :: call_slaves_from_slaveroutine
     integer(kind=tensor_mpi_kind) :: me

     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)

     if( me == 0 .and. call_slaves_from_slaveroutine )then
        call pdm_tensor_sync(JOB_LSPDM_FREE_GLOBAL_BUFFER)
     endif

#endif

     if( .not. gm_buf%init )then
        call tensor_status_quit("ERROR(lspdm_free_global_buffer): global buffer not initialized",-1)
     endif

     if(associated(gm_buf%buf))then
        call tensor_free_mem(gm_buf%buf)
     endif

     gm_buf%n    = 0
     gm_buf%init = .false.
  end subroutine lspdm_free_global_buffer


  subroutine set_signal_for_slaves(signal_idx,st,sv)
     implicit none
     integer, intent(in) :: signal_idx
     integer, intent(in), optional :: st, sv
     TENSOR_SLAVES_TO_SLAVE_ROUTINE = signal_idx
     if(present(st)) TENSOR_SLAVES_TO_SLAVE_ROUTINE_T = st
     if(present(sv)) TENSOR_SLAVES_TO_SLAVE_ROUTINE_V = sv
  end subroutine set_signal_for_slaves

#ifdef VAR_MPI

#ifdef VAR_TENSOR_CLASS
  subroutine pdm_tensor_sync_wrapper1(job,T)
     implicit none
     integer                                 :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(kind=tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
     call tensor_get_rank(me,master)
     if(.not.master) call tensor_status_quit("ERROR(pdm_tensor_sync_new_wrapper): need to be master",-1)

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

  end subroutine pdm_tensor_sync_wrapper1
  subroutine pdm_tensor_sync_wrapper2(job,T,U)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(kind=tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("ERROR(pdm_tensor_sync_new_wrapper): need to be master",-1)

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

  end subroutine pdm_tensor_sync_wrapper2
  subroutine pdm_tensor_sync_wrapper3(job,T,U,V)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U,V
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(kind=tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("ERROR(pdm_tensor_sync_new_wrapper): need to be master",-1)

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

  end subroutine pdm_tensor_sync_wrapper3
  subroutine pdm_tensor_sync_wrapper4(job,T,U,V,X)
     implicit none
     integer                                  :: job
     !> comm 
     class(BasicTensor), intent(in), target   :: T,U,V,X
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i,n
     integer(kind=tensor_mpi_kind)            :: me
     logical                                  :: master
     !performed
     type(BasicWorkingTypeTensor), pointer :: W(:)
#ifdef VAR_MPI
     call tensor_get_rank(me,master)

     if(.not.master) call tensor_status_quit("ERROR(pdm_tensor_sync_new_wrapper): need to be master",-1)

     n = 4

     allocate(W(n))
     W(1)%p => T
     W(2)%p => U
     W(3)%p => V
     W(3)%p => X

     call pdm_tensor_sync_new(job,W,n)

     do i = 1, n
        W(i)%p => null()
     enddo

     deallocate(W)
#endif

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
     !integer(kind=tensor_mpi_kind),intent(in) :: comm
     !the array(s) to be passed to the slaves for which the operation is
     !performed
     type(BasicWorkingTypeTensor), pointer :: T(:)

     !> comm 
     integer,pointer                          :: TMPI(:) => null()
     integer                                  :: i, o, counter
     integer(kind=tensor_mpi_kind)            :: sendctr,me,nn, comm
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     logical                          :: master
#ifdef VAR_MPI
     comm = tensor_work_comm

     call tensor_get_rank(me,master)
     call tensor_get_size(nn)

     if( master ) then
        !Wake up slaves
        call tensor_mpi_bcast( TENSOR_SLAVES_TO_SLAVE_ROUTINE_T, me, tensor_work_comm)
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
  end subroutine pdm_tensor_sync_new

#endif

  !> \brief send only job
  !> \author Patrick Ettenhuber
  !> \date October 2015
  subroutine pdm_tensor_sync_jobonly(job)
     implicit none
     integer                          :: job

     integer(kind=tensor_mpi_kind)            :: me,nn, comm
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     logical                          :: loc
#ifdef VAR_MPI

     call tensor_get_rank(me)
     call tensor_get_size(nn)

     if( me == root) then
        !Wake up slaves
        call tensor_mpi_bcast( TENSOR_SLAVES_TO_SLAVE_ROUTINE_V, me, tensor_work_comm)
     endif

     call tensor_mpi_bcast(job,root,tensor_work_comm)
#endif
  end subroutine pdm_tensor_sync_jobonly

  !> \brief main subroutine for the communication of nodes on grid handling 
  !arr structures. this routine assumes, that always the process with rank 0 in
  !the given communicator is the "manager"
  !> \author Patrick Ettenhuber
  !> \date May 2012
  subroutine pdm_tensor_sync_old(job,a,b,c,d)
     implicit none
     !> job is input for master and output for slaves, the arguments have to be
     !in the job paramenters list in top of this file
     integer                          :: job
     !> the communicator on which this routine should work
     !integer(kind=tensor_mpi_kind),intent(in) :: comm
     !the array(s) to be passed to the slaves for which the operation is
     !performed
     type(tensor)                      :: a
     type(tensor),optional             :: b,c,d

     !> comm arrays
     integer,pointer                  :: TMPI(:), dims(:)
     !character :: TMPC(12)
     integer :: i, j, context,modes(3),counter, stat,ierr,basic
     integer(kind=tensor_mpi_kind)            :: sendctr,me,nn, comm
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     logical                          :: loc
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     modes=0
#ifdef VAR_MPI
     comm = tensor_work_comm

     call tensor_get_rank(me)
     call tensor_get_size(nn)

     basic = 12

     loc = .false.
     if(loc) call tensor_status_quit("ERROR(pdm_tensor_sync): this feature has been deactivated",-1)

     if( me == root) then
        !**************************************************************************************
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!code for MASTER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !**************************************************************************************
        !Wake up slaves
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call tensor_mpi_bcast( TENSOR_SLAVES_TO_SLAVE_ROUTINE, me, tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
        !1     = JOB
        !2-5   = address in slot a-c
        !5-8   = modes a-c
        !9-13  = zero -> bool passed as integer for a-c
        !rest specifies dimensions
        counter = basic
        !if (present(A)) then
           counter     = counter+2*A%mode
        !endif
        if (present(B)) then
           counter     = counter+2*B%mode
        endif
        if (present(C)) then
           counter     = counter+2*C%mode
        endif
        if (present(D)) then
           counter     = counter+2*D%mode
        endif

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call tensor_mpi_bcast(counter,root,comm)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        call tensor_alloc_mem(TMPI,counter)

        !change counter and basic for checking in the end
        TMPI(1) = counter
        counter = basic
        basic   = TMPI(1) 

        !get comm vector done
        TMPI    = 0
        TMPI(1) = job
        !if (present(A)) then
           TMPI(6)                        = A%mode
           if(A%zeros) TMPI(10)           = 1
           TMPI(counter+1:counter+A%mode) = A%dims
           counter = counter + A%mode
           TMPI(counter+1:counter+A%mode) = A%tdim
           counter = counter + A%mode
        !endif
        if (present(B)) then
           TMPI(7)                        = B%mode
           if(B%zeros) TMPI(11)            = 1
           TMPI(counter+1:counter+B%mode) = B%dims
           counter = counter + B%mode
           TMPI(counter+1:counter+B%mode) = B%tdim
           counter = counter + B%mode
        endif
        if (present(C)) then
           TMPI(8)                        = C%mode
           if(C%zeros) TMPI(12)           = 1
           TMPI(counter+1:counter+C%mode) = C%dims
           counter = counter + C%mode
           TMPI(counter+1:counter+C%mode) = C%tdim
           counter = counter + C%mode
        endif
        if (present(D)) then
           TMPI(10)                       = D%mode
           if(D%zeros) TMPI(13)           = 1
           TMPI(counter+1:counter+D%mode) = D%dims
           counter = counter + D%mode
           TMPI(counter+1:counter+D%mode) = D%tdim
           counter = counter + D%mode
        endif

        if(counter/=basic)call tensor_status_quit("ERROR(pdm_tensor_sync):different number of&
           & elements for MASTER",lspdm_stdout)
        !if(loc)then
        !if(nn>1.and.present(A).and..not.associated(A%addr_loc))&
        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array A not associated",lspdm_stdout)
        !if(nn>1.and.present(B).and..not.associated(B%addr_loc))&
        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array B not associated",lspdm_stdout)
        !if(nn>1.and.present(C).and..not.associated(C%addr_loc))&
        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array C not associated",lspdm_stdout)
        !if(nn>1.and.present(D).and..not.associated(D%addr_loc))&
        !&call tensor_status_quit("ERROR(pdm_tensor_sync):addr_loc for array D not associated",lspdm_stdout)
        !else
        if(nn>1)then
           if(.not.associated(A%addr_p_arr))&
              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array A not associated",lspdm_stdout)
        endif
        if(nn>1.and.present(B))then
           if(.not.associated(B%addr_p_arr))&
              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array B not associated",lspdm_stdout)
        endif
        if(nn>1.and.present(C))then
           if(.not.associated(C%addr_p_arr))&
              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array C not associated",lspdm_stdout)
        endif
        if(nn>1.and.present(D))then
           if(.not.associated(D%addr_p_arr))&
              &call tensor_status_quit("ERROR(pdm_tensor_sync):addr_p_arr for array D not associated",lspdm_stdout)
        endif
        !endif


        do sendctr=1,nn-1
           TMPI(2)  = A%addr_p_arr(sendctr+1)
           if (present(B)) TMPI(3)  = B%addr_p_arr(sendctr+1)
           if (present(C)) TMPI(4)  = C%addr_p_arr(sendctr+1)
           if (present(D)) TMPI(5)  = D%addr_p_arr(sendctr+1)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           call tensor_mpi_sendrecv( TMPI, counter, comm, root, sendctr)
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        enddo
        call tensor_free_mem(TMPI)


     else  

        !**************************************************************************************
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!code for SLAVES!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !**************************************************************************************
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call tensor_mpi_bcast( counter, root, comm )
        call tensor_alloc_mem( TMPI, counter )
        call tensor_mpi_sendrecv( TMPI, counter, comm, root, me)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        !get data from info vector; THIS COUNTER CONSTRUCTION HAS TO BE REWRITTEN
        !if NEEDED FOR NOW IT IS CONVENIENT, BECAUSE IT IS SIMPLE
        counter = basic
        job = TMPI(1) !slaves needs to know what to do
        !1     = JOB
        !2-5   = address in slot a-c
        !6-9   = modes a-c
        !10-13 = zero -> bool passed as integer for a-c
        !rest specifies dimensions
        if (TMPI(2).gt.0) then
           A = p_arr%a(TMPI(2))
        else
           if(TMPI(6).gt.0)then
              A%mode                = TMPI(6)
              if(TMPI(10)==1) A%zeros= .true.
              call tensor_set_dims(A,TMPI(counter+1:counter+A%mode),int(A%mode))
              counter = counter + A%mode
              call tensor_set_tdims(A,TMPI(counter+1:counter+A%mode),int(A%mode))
              counter = counter + A%mode
           endif
        endif
        if (TMPI(3).gt.0) then
           B = p_arr%a(TMPI(3))
        else
           if(TMPI(7).gt.0)then
              B%mode                = TMPI(7)
              if(TMPI(11)==1)B%zeros= .true.
              call tensor_set_dims(B,TMPI(counter+1:counter+B%mode),int(B%mode))
              counter = counter + B%mode
              call tensor_set_tdims(B,TMPI(counter+1:counter+B%mode),int(B%mode))
              counter = counter + B%mode
           endif
        endif
        if (TMPI(4).gt. 0) then
           C = p_arr%a(TMPI(4))
        else
           if(TMPI(8).gt.0)then
              C%mode                = TMPI(8)
              if(TMPI(12)==1)C%zeros= .true.
              call tensor_set_dims(C,TMPI(counter+1:counter+C%mode),int(C%mode))
              counter = counter + C%mode
              call tensor_set_tdims(C,TMPI(counter+1:counter+C%mode),int(C%mode))
              counter = counter + C%mode
           endif
        endif
        if (TMPI(5).gt. 0) then
           !C = associate_to_p_arr(TMPI(4))
           D = p_arr%a(TMPI(5))
        else
           if(TMPI(9).gt.0)then
              D%mode                = TMPI(9)
              if(TMPI(13)==1)D%zeros= .true.
              call tensor_set_dims(D,TMPI(counter+1:counter+D%mode),int(D%mode))
              counter = counter + D%mode
              call tensor_set_tdims(D,TMPI(counter+1:counter+D%mode),int(D%mode))
              counter = counter + D%mode
           endif
        endif
        call tensor_free_mem(TMPI)
     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine pdm_tensor_sync_old

  !> \author Patrick Ettenhuber
  !> \date December 2012
  !> \brief get an array from the persistent array by specifying its address
  function get_tensor_from_parr(addr) result(arr)
     implicit none
     !> the address of the array to extract
     integer,intent(in) :: addr
     !> array extracted from persisten array 
     type(tensor) :: arr
     arr=p_arr%a(addr)
  end function get_tensor_from_parr

#ifdef VAR_TENSOR_CLASS
  function get_tensor_from_parr_new(addr) result(T)
     implicit none
     !> the address of the array to extract
     integer,intent(in) :: addr
     !> array extracted from persisten array 
     class(BasicTensor), pointer :: T
     T => p_arr%b(addr)%p
  end function get_tensor_from_parr_new
#endif


  !> \brief calculate the dot product of two parallel distributed arrays. the
  !arrays must have the same tiling parameters, otherwise it is not implemented
  !> \author Patrick Ettenhuber
  !> \date december 2012
  function tensor_ddot_par(arr1,arr2,dest) result(res)
     implicit none
     !> the two arrays to calculate the dot-product from
     type(tensor),intent(in) :: arr1, arr2
     !> rank of the node to collect the result, -1 means all
     integer, intent(in) :: dest
     !> result
     real(tensor_dp) :: res
     real(tensor_dp),pointer :: buffer(:)
     integer :: lt,rem_els,mode
     real(tensor_dp), external :: ddot
     integer(kind=tensor_mpi_kind) :: dest_mpi
     logical :: distribution_ok
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

#ifdef VAR_MPI
     !check if the init-types are the same
     if(arr1%access_type/=arr2%access_type)then
        call tensor_status_quit("ERROR(tensor_ddot_par):different init types of the&
           & arrays is not possible",lspdm_stdout)
     endif

     !check if the destination to collet the resut makes sense in connection with
     !the access_type
     if(arr1%access_type==AT_MASTER_ACCESS.and.dest/=0)then
        call tensor_status_quit("ERROR(tensor_ddot_par): the choice of destnation is&
           & useless",lspdm_stdout)
     endif

     !get the slaves to this routine
     if(arr1%access_type==AT_MASTER_ACCESS.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_DDOT_PAR,arr1,arr2)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     distribution_ok = (arr1%mode==arr2%mode)
     do mode=1,arr1%mode
        if( arr1%tdim(mode) /= arr2%tdim(mode) )then
           distribution_ok = .false.
        endif
     enddo


     !check for the same distribution of the arrays
     if( distribution_ok )then

        !zeroing the result
        res    = 0.0E0_tensor_dp

        !allocate buffer for the tiles
        !TODO: introduce prefetching make preftching dependent on wrk and iwrk on input
        call tensor_alloc_mem(buffer,arr1%tsize)
        buffer=0.0E0_tensor_dp

        !loop over local tiles of array2  and get the corresponding tiles of
        !array1
        do lt=1,arr2%nlti
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           call tensor_get_tile(arr1,arr2%ti(lt)%gt,buffer,arr2%ti(lt)%e)
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
           res = res + ddot(arr2%ti(lt)%e,arr2%ti(lt)%t,1,buffer,1)
        enddo

        call tensor_free_mem(buffer)

     else

        call tensor_status_quit("ERROR(tensor_ddot_par):NOT YET IMPLEMENTED, if the arrays have&
           & different distributions",lspdm_stdout)

     endif

     !get result on the specified node/s
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     if(dest==-1)then
        call tensor_mpi_allreduce(res,tensor_work_comm)
     else
        dest_mpi=dest
        call tensor_mpi_reduce(res,dest_mpi,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
     res = 0.0E0_tensor_dp
#endif
  end function tensor_ddot_par


  !> x = a * x + b * y
  !> \brief array addition routine for TT_TILED_DIST arrays
  !> \author Patrick Ettenhuber
  !> \date January 2013
  subroutine tensor_add_par(a,x,b,y,order)
     implicit none
     !> array to collect the result in
     type(tensor), intent(inout) :: x
     !> array to add to x
     type(tensor), intent(in) :: y
     !> scale factor without intent, because it might be overwiritten for the slaves
     real(tensor_dp),intent(in) :: a,b
     !> order y to adapt to dims of b
     integer, intent(in) :: order(x%mode)
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: prex, prey
     integer :: i,lt,nbuffs,ibuf,ibuf_idx,fbuf_idx,cmidy,buffer_lt
     integer :: xmidx(x%mode), ymidx(y%mode), ytdim(y%mode), ynels
     integer(kind=tensor_mpi_kind),pointer :: req(:)
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

     prex = a
     prey = b

     !check if the access_types are the same
     if(x%access_type/=y%access_type)then
        call tensor_status_quit("ERROR(tensor_add_par):different init types&
           & impossible",lspdm_stdout)
     endif

     !IF NOT AT_MASTER_ACCESS all processes should know b on call-time, else b is
     !broadcasted here
     if(x%access_type==AT_MASTER_ACCESS.and.me==root)then
        call pdm_tensor_sync(JOB_ADD_PAR,x,y)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif

        call tensor_buffer(order,x%mode,root=root,comm=tensor_work_comm)
        call tensor_buffer(prex)
        call tensor_buffer(prey,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif

     do i=1,x%mode
        if(x%tdim(i) /= y%tdim(order(i))) then
           call tensor_status_quit("ERROR(tensor_add_par): tdims of arrays not &
              &compatible (with the given order)",-1)
        endif
     enddo

     ! now set to two and that ought to be enough, but should work with any
     ! number >0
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
        call tensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = 1
        do i=1,y%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1
        fbuf_idx = ibuf_idx + ynels - 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then

           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,req=req(ibuf+1))

        else
           call tensor_lock_win(y,cmidy,'s')
           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels)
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

           call get_tile_dim(ytdim,y,ymidx)

           ynels = 1
           do i=1,y%mode
              ynels = ynels * ytdim(i)
           enddo

           if(ynels /= x%ti(buffer_lt)%e)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1
           fbuf_idx = ibuf_idx + ynels - 1 


           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif

           if(alloc_in_dummy )then

              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,req=req(ibuf+1))

           else

              call tensor_lock_win(y,cmidy,'s')
              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels)

           endif

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        endif

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = 1
        do i=1,y%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1
        fbuf_idx = ibuf_idx + ynels - 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then
           call tensor_mpi_wait(req(ibuf+1))
        else
           call tensor_unlock_win(y,cmidy)
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
        call array_reorder(prey,buffer(ibuf_idx:fbuf_idx),ytdim,order,prex,x%ti(lt)%t)

        !select case(x%mode)
        !case(1)
        !   if(prex==0.0E0_tensor_dp)then

        !      x%ti(lt)%t = 0.0E0_tensor_dp

        !   else if(prex /= 1.0E0_tensor_dp) then

        !      call dscal(x%ti(lt)%e,prex,x%ti(lt)%t,1)

        !   endif

        !   call daxpy(x%ti(lt)%e,prey,buffer(ibuf_idx:fbuf_idx),1,x%ti(lt)%t,1)

        !case(2)
        !   call array_reorder_2d(prey,buffer(ibuf_idx:fbuf_idx),ytdim(1),ytdim(2),order,prex,x%ti(lt)%t)
        !case(3)
        !   call array_reorder_3d(prey,buffer(ibuf_idx:fbuf_idx),ytdim(1),ytdim(2),ytdim(3),order,prex,x%ti(lt)%t)
        !case(4)
        !   call array_reorder_4d(prey,buffer(ibuf_idx:fbuf_idx),ytdim(1),ytdim(2),ytdim(3),ytdim(4),order,prex,x%ti(lt)%t)
        !case default
        !   call tensor_status_quit("ERROR(tensor_add_par): mode>4 not yet implemented",-1)
        !end select
     enddo

     if( alloc_in_dummy )then
        call tensor_free_mem(req)
        call tensor_unlock_wins(y,all_nodes=.true.)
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

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_add_par

  !> x = a * x + b diag(d)* y[order]
  !> \brief tensor dmul for pdm tensors
  !> \author patrick ettenhuber
  !> \date january 2013
  subroutine tensor_dmul_normal_par(a,x,b,d,y,order)
     implicit none
     !> array to collect the result in
     type(tensor), intent(inout) :: x
     !> array to add to x
     type(tensor), intent(in) :: y
     !> scale factor without intent, because it might be overwiritten for the slaves
     real(tensor_dp),intent(in) :: a,b,d(:)
     !> order y to adapt to dims of b
     integer, intent(in) :: order(x%mode)
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: prex, prey
     integer :: i,lt,nbuffs,ibuf,ibuf_idx,cmidy,buffer_lt, d_len,m,n,mt,nt,of
     integer :: xmidx(x%mode), ymidx(y%mode), ytdim(y%mode), ynels
     integer(kind=tensor_mpi_kind),pointer :: req(:)
#ifdef var_mpi
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef tensors_in_lsdalton
     call time_start_phase(phase_work)
#endif

     call tensor_get_rank(me)

     !check if the access_types are the same
     if(x%access_type/=y%access_type)then
        call tensor_status_quit("error(tensor_dmul_normal_par):different init types&
           & impossible",lspdm_stdout)
     endif
     if(x%mode/=2)then
        call tensor_status_quit("error(tensor_dmul_normal_par):not implemented for mode>2",lspdm_stdout)
     endif
     if(x%mode/=y%mode)then
        call tensor_status_quit("error(tensor_dmul_normal_par):not implemented for x%mode /= y%mode",lspdm_stdout)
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


     !if not at_master_access all processes should know b on call-time, else b is
     !broadcasted here
     if(x%access_type==at_master_access.and.me==root)then
#ifdef tensors_in_lsdalton
        call time_start_phase(phase_comm)
#endif
        call pdm_tensor_sync(job_dmul_par,x,y)

        call tensor_buffer(order,x%mode,root=root,comm=tensor_work_comm)
        call tensor_buffer(prex)
        call tensor_buffer(prey)
        call tensor_buffer(d_len)
        call tensor_buffer(d(1:d_len),d_len,finalize=.true.)
#ifdef tensors_in_lsdalton
        call time_start_phase(phase_work)
#endif
     endif

     do i=1,x%mode
        if(x%tdim(i) /= y%tdim(order(i))) then
           call tensor_status_quit("error(tensor_dmul_normal_par): tdims of arrays not &
              &compatible (with the given order)",-1)
        endif
     enddo

     ! now set to two and that ought to be enough, but should work with any
     ! number >0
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
        call tensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = 1
        do i=1,y%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef tensors_in_lsdalton
        call time_start_phase( phase_comm )
#endif
        if(alloc_in_dummy )then

           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

        else
           call tensor_lock_win(y,cmidy,'s')
           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)
        endif
#ifdef tensors_in_lsdalton
        call time_start_phase( phase_work )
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

           call get_tile_dim(ytdim,y,ymidx)

           ynels = 1
           do i=1,y%mode
              ynels = ynels * ytdim(i)
           enddo

           if(ynels /= x%ti(buffer_lt)%e)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1

           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef tensors_in_lsdalton
           call time_start_phase( phase_comm )
#endif

           if(alloc_in_dummy )then

              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

           else

              call tensor_lock_win(y,cmidy,'s')
              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)

           endif

#ifdef tensors_in_lsdalton
           call time_start_phase( phase_work )
#endif
        endif

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = 1
        do i=1,y%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef tensors_in_lsdalton
        call time_start_phase( phase_comm )
#endif
        if(alloc_in_dummy )then
           call tensor_mpi_wait(req(ibuf+1))
        else
           call tensor_unlock_win(y,cmidy)
        endif
#ifdef tensors_in_lsdalton
        call time_start_phase( phase_work )
#endif

        if(abs(prex)<1.0e-15)then
           x%ti(lt)%t = 0.0e0_tensor_dp
        else if(abs(prex-1.0e0_tensor_dp)>1.0e-15)then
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
           call tensor_status_quit("error(tensor_dmul_normal_par): wrong order",-1)                                                                        
        end if

     enddo

     if( alloc_in_dummy )then
        call tensor_free_mem(req)
        call tensor_unlock_wins(y,all_nodes=.true.)
     endif

     if(.not.gm_buf%init)then
        call tensor_free_mem(buffer)
     endif

     !crucial barrier, because direct memory access is used
#ifdef tensors_in_lsdalton
     call time_start_phase( phase_idle )
#endif
     call tensor_mpi_barrier(tensor_work_comm)
#ifdef tensors_in_lsdalton
     call time_start_phase( phase_work )
#endif
#endif
  end subroutine tensor_dmul_normal_par

#ifdef VAR_TENSOR_CLASS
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
     integer(kind=tensor_mpi_kind),pointer :: req(:)
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

     !check if the access_types are the same
     if(x%mpi%access_type/=y%mpi%access_type)then
        call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par):different init types&
           & impossible",lspdm_stdout)
     endif
     if(x%mode/=2)then
        call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par):not implemented for mode>2",lspdm_stdout)
     endif
     if(x%mode/=y%mode)then
        call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par):not implemented for x%mode /= y%mode",lspdm_stdout)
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


     !IF NOT AT_MASTER_ACCESS all processes should know b on call-time, else b is
     !broadcasted here
     if(x%mpi%access_type==AT_MASTER_ACCESS.and.me==root)then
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
           call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par): tdims of arrays not &
              &compatible (with the given order)",-1)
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
        call tensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        call get_midx(x%ti(lt)%gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        ytdim = get_Tsize_m(int(ymidx),int(y%dims),int(y%tdim),int(y%mode))
        ynels = product(ytdim)

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then

           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

        else
           call tensor_lock_win(y,cmidy,'s')
           call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)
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

           if(ynels /= x%ti(buffer_lt)%e)call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par): &
              &#elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1

           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif

           if(alloc_in_dummy )then

              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))

           else

              call tensor_lock_win(y,cmidy,'s')
              call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels)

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

        if(ynels /= x%ti(lt)%e)call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(alloc_in_dummy )then
           call tensor_mpi_wait(req(ibuf+1))
        else
           call tensor_unlock_win(y,cmidy)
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
           call tensor_status_quit("ERROR(TiledDistributedTensor_dmul_par): wrong order",-1)                                                                        
        end if

     enddo

     if( alloc_in_dummy )then
        call tensor_free_mem(req)
        call tensor_unlock_wins(y,all_nodes=.true.)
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
#endif
  end subroutine TiledDistributedTensor_dmul_par
#endif

  !> \brief Hadamard product Cij = alpha*Aij*Bij+beta*Cij for TT_TILED_DIST arrays
  !> \author Thomas Kjærgaard and Patrick Ettenhuber
  !> \date 2015
  subroutine tensor_hmul_par(alpha,A,B,beta,C)
     implicit none
     !> array input, this is the result array with overwritten data
     type(tensor),intent(inout) :: C
     type(tensor),intent(in) :: A,B
     !> scaling factor for array C
     real(tensor_dp),intent(in) :: beta
     !> scaling factor for array A and B
     real(tensor_dp),intent(in) :: alpha
     integer :: i,lt
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

     !check if the access_types are the same
     if(A%access_type/=C%access_type)then
        call tensor_status_quit("ERROR(tensor_hmul_par):different init types&
           & impossible",lspdm_stdout)
     endif
     if(B%access_type/=C%access_type)then
        call tensor_status_quit("ERROR(tensor_hmul_par):different init types&
           & impossible",lspdm_stdout)
     endif

     !IF AT_MASTER_ACCESS all processes should know b on call-time, else b is
     !broadcasted here
     if(C%access_type==AT_MASTER_ACCESS.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call pdm_tensor_sync(JOB_HMUL_PAR,A,B,C)

        call tensor_buffer(alpha,root=root,comm=tensor_work_comm)
        call tensor_buffer(beta, finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif

     IF(A%offset.NE.C%offset)THEN
        call tensor_status_quit('Offset not same in tensor_hmul_par',-1)
     ENDIF
     IF(B%offset.NE.C%offset)THEN
        call tensor_status_quit('Offset not same in tensor_hmul_par',-1)
     ENDIF

     !lsoop over local tiles of array C
     do lt=1,C%nlti
        call HMULSUB(C%ti(lt)%e,alpha,A%ti(lt)%t,B%ti(lt)%t,beta,C%ti(lt)%t)
     enddo

     !   if( tensor_always_sync )then
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_IDLE )
#endif
     call tensor_mpi_barrier(tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     !   endif
#endif
  end subroutine tensor_hmul_par

  subroutine HMULSUB(N,alpha,A,B,beta,C)
     implicit none
     integer(kind=tensor_long_int),intent(in) :: N 
     real(tensor_dp),intent(in) :: alpha,beta
     real(tensor_dp),intent(in) :: A(N),B(N)
     real(tensor_dp),intent(inout) :: C(N)
     integer(kind=tensor_long_int) :: i        
     !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i) SHARED(N,C,alpha,A,B,beta)
     do i = 1,N
        C(i) = alpha*A(i)*B(i) + beta*C(i)
     enddo
     !$OMP END PARALLEL DO
  end subroutine HMULSUB

  !> \brief array copying routine for TT_TILED_DIST arrays
  !> \author Patrick Ettenhuber
  !> \date January 2013
  subroutine tensor_cp_tiled(from,to_ar, order )
     implicit none
     !> source, array to copy
     type(tensor), intent(in) :: from
     !> drain, the copied array
     type(tensor), intent(inout) :: to_ar
     integer, intent(in) :: order(to_ar%mode)
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), pointer, contiguous :: buffer(:,:)
#else
     real(tensor_dp), pointer :: buffer(:,:)
#endif
     real(tensor_dp), parameter :: prex = 0.0E0_tensor_dp
     real(tensor_dp), parameter :: prey = 1.0E0_tensor_dp
     integer :: i,lt,nbuffs,ibuf,cmidy,buffer_lt
     integer :: xmidx(from%mode), ymidx(to_ar%mode), ytdim(to_ar%mode), ynels
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), pointer :: req(:)
     integer :: order_comm(to_ar%mode)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

     !if(present(order)) call tensor_status_quit("ERROR(tensor_cp_tiled): order not yet implemented",-1)

     !check for the same access_types
     if(from%access_type/=to_ar%access_type)then
        call tensor_status_quit("ERROR(tensor_cp_tiled):different init types&
           & impossible",lspdm_stdout)
     endif

     order_comm = order

     !get the slaves
     if(from%access_type==AT_MASTER_ACCESS.and.me==root)then
        call pdm_tensor_sync(JOB_CP_ARR,from,to_ar)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call tensor_mpi_bcast(order_comm,from%mode,root,tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif

     ! now set to two and that ought to be enough, but should work with any
     ! number >0
     nbuffs = 2

     !allocate buffer for the tiles
     call tensor_alloc_mem(buffer,to_ar%tsize,nbuffs)
     if( alloc_in_dummy )then
        call tensor_alloc_mem(req,nbuffs)
        call tensor_lock_wins(from,'s',all_nodes=.true.)
     endif

     !fill buffer
     do lt=1,min(nbuffs-1,to_ar%nlti)

        call get_midx(to_ar%ti(lt)%gt,xmidx,to_ar%ntpm,to_ar%mode)

        do i=1,to_ar%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,from,ymidx)

        ynels = 1
        do i=1,from%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= to_ar%ti(lt)%e)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)+1

        cmidy = get_cidx(ymidx,from%ntpm,from%mode)

        if( alloc_in_dummy )then

           call tensor_get_tile(from,ymidx,buffer(:,ibuf),ynels,req=req(ibuf))

        else
           call tensor_lock_win(from,cmidy,'s')
           call tensor_get_tile(from,ymidx,buffer(:,ibuf),ynels)
        endif
     enddo

     !lsoop over local tiles of array to_ar
     do lt=1,to_ar%nlti

        !buffer last element
        buffer_lt = lt + nbuffs - 1
        if(buffer_lt <= to_ar%nlti)then

           call get_midx(to_ar%ti(buffer_lt)%gt,xmidx,to_ar%ntpm,to_ar%mode)

           do i=1,to_ar%mode
              ymidx(order(i)) = xmidx(i)
           enddo

           call get_tile_dim(ytdim,from,ymidx)

           ynels = 1
           do i=1,from%mode
              ynels = ynels * ytdim(i)
           enddo

           if(ynels /= to_ar%ti(buffer_lt)%e)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)+1


           cmidy = get_cidx(ymidx,from%ntpm,from%mode)

           if( alloc_in_dummy )then

              call tensor_get_tile(from,ymidx,buffer(:,ibuf),ynels,req=req(ibuf))

           else
              call tensor_lock_win(from,cmidy,'s')
              call tensor_get_tile(from,ymidx,buffer(:,ibuf),ynels)
           endif
        endif

        call get_midx(to_ar%ti(lt)%gt,xmidx,to_ar%ntpm,to_ar%mode)

        do i=1,to_ar%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,from,ymidx)

        ynels = 1
        do i=1,from%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= to_ar%ti(lt)%e)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)+1

        cmidy = get_cidx(ymidx,from%ntpm,from%mode)

        if( alloc_in_dummy )then
           call tensor_mpi_wait(req(ibuf))
        else
           call tensor_unlock_win(from,cmidy)
        endif

        select case(to_ar%mode)
        case(1)
           call dcopy(to_ar%ti(lt)%e,buffer(:,ibuf),1,to_ar%ti(lt)%t,1)
        case(2)
           call array_reorder_2d(prey,buffer(:,ibuf),ytdim(1),ytdim(2),order,prex,to_ar%ti(lt)%t)
        case(3)
           call array_reorder_3d(prey,buffer(:,ibuf),ytdim(1),ytdim(2),ytdim(3),order,prex,to_ar%ti(lt)%t)
        case(4)
           call array_reorder_4d(prey,buffer(:,ibuf),ytdim(1),ytdim(2),ytdim(3),ytdim(4),order,prex,to_ar%ti(lt)%t)
        case default
           call tensor_status_quit("ERROR(tensor_cp_tiled): mode>4 not yet implemented",-1)
        end select
     enddo

     call tensor_free_mem(buffer)

     if( alloc_in_dummy )then
        call tensor_free_mem(req)
        call tensor_unlock_wins(from,all_nodes=.true.)
     endif

     !crucial barrier, because direct memory access is used
     call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_cp_tiled

#ifdef VAR_TENSOR_CLASS
  !> \brief zeroing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date late 2012
  subroutine PDMTiledTensor_zero(self)
     implicit none
     !> array to zero
     class(TiledTensor),intent(inout) :: self
     integer :: i, ntiles
     real(tensor_dp), pointer :: t(:)
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
     !get the slaves here
     if(call_slaves(self)) call pdm_tensor_sync(JOB_TENSOR_ZERO,self)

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
        t = 0.0E0_tensor_dp
     enddo
     !$omp end parallel do

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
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
  end subroutine PDMTiledTensor_random
#endif

  !> \brief zeroing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date late 2012
  subroutine tensor_zero_tiled_dist(a)
     implicit none
     !> array to zero
     type(tensor),intent(inout) :: a
     integer :: lt
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     !get the slaves here
     if(a%access_type==AT_MASTER_ACCESS.and.me==root)then
        call pdm_tensor_sync(JOB_tensor_ZERO,a)
     endif

     !loop over local tiles and zero them individually
     do lt=1,a%nlti
        a%ti(lt)%t=0.0E0_tensor_dp
     enddo

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_zero_tiled_dist
  !> \brief randomizing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date beginning 2015
  subroutine tensor_rand_tiled_dist(a)
     implicit none
     !> array to zero
     type(tensor),intent(inout) :: a
     integer :: lt
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     !get the slaves here
     if(a%access_type==AT_MASTER_ACCESS.and.me==root)then
        call pdm_tensor_sync(JOB_TENSOR_RAND,a)
     endif

     call random_seed()
     !loop over local tiles and zero them individually
     do lt=1,a%nlti
        call random_number(a%ti(lt)%t)
     enddo

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_rand_tiled_dist


  !> \author Patrick Ettenhuber
  !> \date January 2013
  !> \brief initialized a replicated matrix on each node
  subroutine tensor_init_replicated(arr,dims,nmodes,pdm,bg)
     implicit none
     !> array to be initialilzed
     type(tensor),intent(inout) :: arr
     !> number of modes and the dimensions of the array
     integer,intent(in) :: nmodes,dims(nmodes)
     !> integer specifying the access_type of the array
     integer(kind=tensor_standard_int),intent(in) :: pdm
     logical, intent(in) :: bg
     integer(kind=tensor_long_int) :: i,j
     integer :: addr
     integer(kind=tensor_standard_int) :: tdimdummy(nmodes)
     integer :: nelms
     integer, pointer :: lg_buf(:),pc_buf(:)
     logical :: master, bg_int
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     !set the initial values and overwrite them later
     master = (me == root)
     bg_int = bg

     !allocate all pdm in p_arr therefore get free address and associate it with
     !the array, and increment the array counter
     p_arr%curr_addr_on_node   = get_free_address(.true.)
     addr                      = p_arr%curr_addr_on_node
     p_arr%arrays_in_use       = p_arr%arrays_in_use + 1
     p_arr%a(addr)%local_addr  = addr
     p_arr%a(addr)%initialized = .true.
#ifdef VAR_MPI
     p_arr%a(addr)%nnod        = nnod
     p_arr%a(addr)%comm        = tensor_work_comm
#else
     !set to invalid, since not used here
     p_arr%a(addr)%nnod        = -1
     p_arr%a(addr)%comm        = -1
#endif

     allocate( p_arr%a(addr)%access_type )
     p_arr%a(addr)%access_type = pdm

     !SET MODE
     p_arr%a(addr)%mode = nmodes

     !SET DIMS
     call tensor_set_dims(p_arr%a(addr),dims,nmodes)

     !SET ARRAY TYPE
     p_arr%a(addr)%itype=TT_REPLICATED

     !SET NELMS
     nelms=1
     do i=1,nmodes
        nelms=nelms*dims(i)
     enddo
     p_arr%a(addr)%nelms=nelms

     !put 0 in tdim, since for the replicated array it is not important
     tdimdummy=0
     call tensor_set_tdims(p_arr%a(addr),tdimdummy,nmodes)
     !SET NELMS

     !In the initialization the addess has to be set, since pdm_tensor_sync
     !depends on the  adresses, but setting them correctly is done later
     call tensor_alloc_mem(lg_buf,nnod)
     lg_buf = 0

     !if master init only master has to init the addresses addresses before
     !pdm syncronization
     if(master .and. p_arr%a(addr)%access_type==AT_MASTER_ACCESS)then
        call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)
#ifdef VAR_MPI
        call pdm_tensor_sync(JOB_INIT_TENSOR_REPLICATED,p_arr%a(addr))
#endif
     endif

     !if AT_ALL_ACCESS all have to have the addresses allocated
     if(p_arr%a(addr)%access_type==AT_ALL_ACCESS)then
        call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)
        !if(lspdm_use_comm_proc)call tensor_set_addr(p_arr%a(addr),pc_buf,pc_nnodes,.true.)
     endif

#ifdef VAR_MPI
     !SET THE ADDRESSES ON ALL NODES     
     lg_buf(me+1)=addr 
     call tensor_mpi_allreduce(lg_buf,nnod,tensor_work_comm)

     if( p_arr%a(addr)%access_type==AT_MASTER_ACCESS)then
        call tensor_mpi_bcast(bg_int,root,tensor_work_comm)
     endif

     call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)
#endif

     !ALLOCATE STORAGE SPACE FOR THE ARRAY
     call memory_allocate_tensor_dense(p_arr%a(addr),bg_int)

     !RETURN THE CURRENLY ALLOCATE ARRAY
     arr=p_arr%a(addr)

     call tensor_free_mem(lg_buf)
     !if(lspdm_use_comm_proc)call tensor_free_mem(pc_buf)
  end subroutine tensor_init_replicated


  !> \brief print the norm of a replicated array from each node, just a
  !debugging routine
  !> \author Patrick Ettenhuber
  !> \date January 2012
  function tensor_print_norm_repl(arr) result(nrm)
     implicit none
     !> replicated array to print the norm from
     type(tensor), intent(in) :: arr
     !return-value is the norm
     real(tensor_dp) :: nrm
     integer :: i
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     !get the slaves
     if(me==root.and.arr%access_type==AT_MASTER_ACCESS)then
        call pdm_tensor_sync(JOB_GET_NORM_REPLICATED,arr)
     endif

     !zero the norm an calculate it
     nrm =0.0E0_tensor_dp
     do i=1,arr%nelms
        nrm=nrm+arr%elm1(i)*arr%elm1(i)
     enddo
     print *,"on nodes",me,sqrt(nrm)
#else
     nrm = 0.0E0_tensor_dp
#endif
  end function tensor_print_norm_repl

#ifdef VAR_TENSOR_CLASS
  !> \brief synchronize a replicated array from a source
  !> \author Patrick Ettenhuber
  !> \date October 2015
  subroutine DenseReplicatedTensor_sync(arr,fromnode)
     implicit none
     !> array to synchronize
     type(DenseReplicatedTensor), intent(inout) :: arr
     !> specify the node which holds the original data that should be
     !synchronized to all nodes
     integer,optional, intent(in) :: fromnode
     integer(kind=tensor_mpi_kind) :: source
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
     !give meaningful quit statement for useless input
     if(present(fromnode).and.arr%mpi%access_type==AT_MASTER_ACCESS)then
        call tensor_status_quit("ERROR(tensor_sync_replicated): This combintion of input&
           &elements does not give sense",lspdm_stdout)
        ! why would you want to collect the data on a node you cannot direcly
        ! access, or if you can access the data in the calling subroutine on the
        ! specified node, why is the init_tyep AT_MASTER_ACCESS?
     endif

     ! get slaves
     if(call_slaves(arr)) call pdm_tensor_sync(JOB_SYNC_REPLICATED,arr)

     !specify the source of the data, by default master
     source = root
     if(present(fromnode))source=fromnode

     !do the synchronization
     call tensor_mpi_bcast(arr%p,arr%nelms,source,tensor_work_comm)
#endif    
  end subroutine DenseReplicatedTensor_sync
#endif

  !> \brief synchronize a replicated array from a source
  !> \author Patrick Ettenhuber
  !> \date cannot remember, 2012
  subroutine tensor_sync_replicated(arr,fromnode)
     implicit none
     !> array to synchronize
     type(tensor), intent(inout) :: arr
     !> specify the node which holds the original data that should be
     !synchronized to all nodes
     integer,optional, intent(in) :: fromnode
     integer(kind=tensor_mpi_kind) :: source
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     !give meaningful quit statement for useless input
     if(present(fromnode).and.arr%access_type==AT_MASTER_ACCESS)then
        call tensor_status_quit("ERROR(tensor_sync_replicated): This combintion of input&
           &elements does not give sense",lspdm_stdout)
        ! why would you want to collect the data on a node you cannot direcly
        ! access, or if you can access the data in the calling subroutine on the
        ! specified node, why is the init_tyep AT_MASTER_ACCESS?
     endif

     ! get slaves
     if(me==root.and.arr%access_type==AT_MASTER_ACCESS)then
        call pdm_tensor_sync(JOB_SYNC_REPLICATED,arr)
     endif


     !specify the source of the data, by default master
     source = root
     if(present(fromnode))source=fromnode

     !do the synchronization
     call tensor_mpi_bcast(arr%elm1,arr%nelms,source,tensor_work_comm)
#endif    
  end subroutine tensor_sync_replicated




#ifdef VAR_TENSOR_CLASS
  subroutine lspdm_tensor_contract_class(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,mem,wrk,iwrk,force_sync)
     implicit none
     real(tensor_dp), intent(in)    :: pre1,pre2
     class(TiledDistributedTensor), intent(in)    :: A
     class(SweetTensor), intent(in)    :: B
     integer, intent(in)        :: nmodes2c
     integer, intent(in)        :: m2cA(nmodes2c),m2cB(nmodes2c)
     class(TiledDistributedTensor), intent(inout) :: C
     integer, intent(in)        :: o(C%mode)
     real(tensor_dp), intent(in),    optional :: mem !in GB
     real(tensor_dp), intent(inout), target, optional :: wrk(:)
     integer(kind=tensor_long_int), intent(in),     optional :: iwrk
     logical, intent(in),        optional :: force_sync
     !internal variables
     integer :: order(C%mode)
     integer :: use_wrk_space
     logical :: test_all_master_access,test_all_all_access,master,contraction_mode,sync
     real(tensor_dp), pointer :: buffA(:,:),buffB(:,:),wA(:),wB(:),wC(:),tA(:),tB(:),tC(:)
     integer :: ibufA, ibufB, nbuffsA,nbuffsB, nbuffs, buffer_cm, ntens_to_get_from, tsizeB
     integer :: gc, gm(C%mode), ro(C%mode), locC
     integer :: mA(A%mode), mB(B%mode), tdimA(A%mode), tdimB(B%mode), ordA(A%mode), ordB(B%mode)
     integer :: cmidA, cmidB
     integer(kind=tensor_standard_int) :: fBtdim(B%mode), ntpmB(B%mode)
     integer :: tdim_ord(B%mode), dims_ord(B%mode), ntpm_ord(B%mode), mB_ord(B%mode)
     integer :: tdimC(C%mode),tdim_product(C%mode)
     integer :: nelmsTA, nelmsTB
     integer :: i,j,k,l, sq, cci, max_mode_ci(nmodes2c),cm,current_mode(nmodes2c)
     integer :: m_gemm, n_gemm, k_gemm
     logical :: B_dense,locA,locB, found
     integer(kind=tensor_mpi_kind),pointer :: reqA(:),reqB(:)
     integer, pointer :: buf_posA(:), buf_posB(:)
     logical, pointer :: buf_logA(:), buf_logB(:), nfA(:), nfB(:)
     real(tensor_dp), pointer :: w(:), t(:)
     integer(kind=tensor_long_int) :: itest
     integer, parameter :: USE_INPUT_WORK      = 334
     integer, parameter :: USE_GLOBAL_BUFFER   = 335
     integer, parameter :: USE_INTERNAL_ALLOC  = 336
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me

     call tensor_get_rank(me, master)
     call tensor_get_size(nnod)

     sync = .false.
     if(present(force_sync))sync = force_sync

     order = o

     select type(B) 
     class is (DenseTensor)
        B_dense = .true.
     type is (TiledDistributedTensor)
        B_dense = .false.
     class default
        call tensor_status_quit("ERROR(lspdm_tensor_contract_class): B needs to be DenseTensor or TiledDistributedTensor",-1)
     end select

     if(B_dense)then
        ntens_to_get_from = 1
     else
        ntens_to_get_from = 2
     endif

#ifdef VAR_MPI
     test_all_master_access = (A%mpi%access_type == AT_MASTER_ACCESS).and.&
        &(C%mpi%access_type == AT_MASTER_ACCESS)
     test_all_all_access = (A%mpi%access_type == AT_ALL_ACCESS).and.&
        &(C%mpi%access_type == AT_ALL_ACCESS)

     if(  (.not.test_all_master_access.and..not.test_all_all_access) .or. &
        & (     test_all_master_access.and.     test_all_all_access)  )then
        call tensor_status_quit("ERROR(lspdm_tensor_contract_class):: Invalid access types",-1)
     endif

     if(test_all_master_access.and.(present(wrk).or.present(iwrk)))then
        print *,"WARNING(lspdm_tensor_contract_class): in master access ignoring, wrk and iwrk"
     endif

     !calculate reverse order
     do i = 1, C%mode
        ro(order(i)) = i
     enddo


     select type(B)
     class is (DenseTensor)

        fBtdim = -400000

        !Set contraction modes
        do i=1,nmodes2c
           fBtdim(m2cB(i)) = A%tdim(m2cA(i))
        enddo

        !Set uncontracted modes
        k = A%mode - nmodes2c + 1
        do i = 1, B%mode

           contraction_mode= any(m2cB == i)

           if(.not.contraction_mode)then
              fBtdim(i) = C%tdim(ro(k))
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
        if(A%ntpm(m2cA(cm))/=ntpmB(m2cB(cm)))then
           call tensor_status_quit("ERROR(lspdm_tensor_contract_class): A and B do not have the same &
                 &ntpm in the given contraction modes",-1)
        else
           cci = cci * A%ntpm(m2cA(cm))
           max_mode_ci(cm) = A%ntpm(m2cA(cm))
        endif
     enddo


     if(master.and.test_all_master_access)then
       call tensor_status_quit("ERROR(lspdm_tensor_contract_class): AT_MASTER_ACCESS not implemented ",-1)
        if(.not. B_dense)then
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_CLASS,A,B,C)

           call tensor_buffer(nmodes2c,root=root,comm=tensor_work_comm)
           call tensor_buffer(m2cA,nmodes2c)
           call tensor_buffer(m2cB,nmodes2c)
           call tensor_buffer(order,C%mode)
           call tensor_buffer(pre1)
           call tensor_buffer(pre2)
           call tensor_buffer(sync,finalize = .true.)

        else
           call pdm_tensor_sync(JOB_TENSOR_CONTRACT_CBDENSE,A,C)

           call tensor_buffer(nmodes2c,root=root,comm=tensor_work_comm)
           call tensor_buffer(m2cA,nmodes2c)
           call tensor_buffer(m2cB,nmodes2c)
           call tensor_buffer(order,C%mode)
           call tensor_buffer(pre1)
           call tensor_buffer(pre2)
           call tensor_buffer(sync)
           call tensor_buffer(B%mode)
           call tensor_buffer(B%dims,B%mode)
           call tensor_buffer(B%p,B%nelms, finalize=.true.)
        endif
     endif


     !TODO: Optimize number of buffers for A and B
     nbuffsA = 2
     if( B_dense )then
        nbuffsB = 0
     else
        nbuffsB = 2
     endif

     !Desired buffer size
     itest = A%tsize*nbuffsA + tsizeB*nbuffsB + A%tsize + tsizeB + C%tsize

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
     nbuffsA = ((itest-(A%tsize + tsizeB + C%tsize))/ntens_to_get_from)/A%tsize
     if(B_dense)then
        nbuffsB = 0
     else
        nbuffsB = ((itest-(A%tsize + tsizeB + C%tsize))/ntens_to_get_from)/tsizeB
     endif

     if((nbuffsA==0.or.(nbuffsB==0.and..not.B_dense)).and.use_wrk_space == USE_INPUT_WORK)then
        print *,"WARNING(tensor_contract_par): the specified work space is too small, switching to allocations"
        use_wrk_space = USE_INTERNAL_ALLOC
        nbuffsA = 1
        if(.not.B_dense) nbuffsB = 1
     endif

     if(B_dense)then
        nbuffs  = max(2,nbuffsA)
        nbuffsB = 0
     else
        nbuffs  = max(2,min(nbuffsA, nbuffsB))
        nbuffsB = nbuffs
     endif
     nbuffsA = nbuffs

     select case(use_wrk_space)
     case( USE_INPUT_WORK )
        w => wrk
     case( USE_GLOBAL_BUFFER )
        call lspdm_reinit_global_buffer(itest)
        w => gm_buf%buf
     case( USE_INTERNAL_ALLOC )
        call tensor_alloc_mem(w,itest)
     case default 
        call tensor_status_quit("ERROR(tensor_contract_par): unknown buffering scheme",-1)
     end select


#ifdef VAR_PTR_RESHAPE
     buffA(1:A%tsize,1:nbuffsA) => w
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
     if(B_dense)then
        buffB => null()
     else
#ifdef VAR_PTR_RESHAPE
        buffB(1:tsizeB,1:nbuffsB) => w(nbuffsA*A%tsize+1:)
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
     endif

     wA => w(nbuffsA*A%tsize+nbuffsB*tsizeB+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize)
     wB => w(nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB)
     wC => w(nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB+C%tsize)

     if( alloc_in_dummy )then

        call tensor_alloc_mem(reqA,nbuffsA)
        locA = A%lock_set(1)
        if(.not.locA)call tensor_lock_wins(A,'s',all_nodes=.true.)

        select type (B)
        type is (TiledDistributedTensor)
           call tensor_alloc_mem(reqB,nbuffsB)
           locB = B%lock_set(1)
           if(.not.locB)call tensor_lock_wins(B,'s',all_nodes=.true.)
        end select

     endif

     !initialize buffer book keeping
     call tensor_alloc_mem(buf_posA,nbuffsA)
     call tensor_alloc_mem(buf_logA,nbuffsA)
     call tensor_alloc_mem(nfA,     nbuffsA)

     if(.not.B_dense)then
        call tensor_alloc_mem(buf_posB,nbuffsB)
        call tensor_alloc_mem(buf_logB,nbuffsB)
        call tensor_alloc_mem(nfB,     nbuffsA)
     endif

     buf_posA = -1
     buf_logA = .false.
     call fill_buffer_for_tensor_contract_class(0,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
           &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

     select type(B)
     type is (TiledDistributedTensor)
        buf_posB = -1
        buf_logB = .false.
        call fill_buffer_for_tensor_contract_class(0,nbuffsB,buf_logB,buf_posB,nfB,B,buffB,&
              &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)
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

     if(B_dense)then
        dims_ord = B%dims

        do i = 1, B%mode
           tdim_ord(i) = fBtdim(ordB(i))
           ntpm_ord(i) = ntpmB(ordB(i))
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
           call tensor_status_quit("ERROR(lspdm_tensor_contract_class): something wrong in ordering",-1)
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
           tdimA   = get_Tsize_m(mA,int(A%dims),int(A%tdim),int(A%mode))
           nelmsTA = product(tdimA)
           cmidA = get_cidx(mA,A%ntpm,A%mode)

           select type(B)
           class is (DenseTensor)
              do i = 1, B%mode
                 mB_ord(i) = mB(ordB(i))
              enddo
              cmidB   = get_cidx(mB_ord,ntpm_ord, B%mode)
           type is (TiledDistributedTensor)
              tdimB   = get_Tsize_m(mB,int(B%dims),int(B%tdim),int(B%mode))
              nelmsTB = product(tdimB)
              cmidB   = get_cidx(mB,ntpmB, B%mode)
           end select



           !get buffer positions for A and B bufs
           call find_tile_pos_in_buf(int(cmidA,kind=tensor_standard_int),buf_posA,nbuffsA,ibufA,found)
           if( .not. found) call tensor_status_quit("ERROR(lspdm_tensor_contract_class): A tile must be present",-1)  

           call make_sure_tile_is_here_class(A,cmidA,nfA,buf_posA,ibufA,nbuffs)

           ! sort for the contraction such that in gemm the arguments are always 'n' and 'n', 
           ! always sort such, that the contraction modes are in the order of m2CA, something smarter could be done here!!
           ! > determine the dgemm parameter k_gemm

           k_gemm = 1
           do i = 1,nmodes2c
              k_gemm = k_gemm * tdimA(m2cA(i))
           end do

           call array_reorder(1.0E0_tensor_dp,buffA(:,ibufA),tdimA,ordA,0.0E0_tensor_dp,wA)

           buf_logA(ibufA) = .false.
           call fill_buffer_for_tensor_contract_class(sq,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
                 &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

           select type(B)
           class is (DenseTensor)

              call tile_from_fort(1.0E0_tensor_dp,B%p,dims_ord,int(B%mode),0.0E0_tensor_dp,wB,cmidB,tdim_ord,ordB)
              tdimB = tdim_ord

           type is (TiledDistributedTensor)

              call find_tile_pos_in_buf(int(cmidB,kind=tensor_standard_int),buf_posB,nbuffsB,ibufB,found)
              if( .not. found) call tensor_status_quit("ERROR(lspdm_tensor_contract_class): B tile must be present",-1)  

              call make_sure_tile_is_here_class(B,cmidB,nfB,buf_posB,ibufB,nbuffs)

              call array_reorder(1.0E0_tensor_dp,buffB(:,ibufB),tdimB,ordB,0.0E0_tensor_dp,wB)

              buf_logB(ibufB) = .false.
              call fill_buffer_for_tensor_contract_class(sq,nbuffsB,buf_logB,buf_posB,nfB,B,buffB,&
                    &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

           end select

           !carry out the contraction
           !print *,me,"HAS FOR CONTRACTION",locC,cm,",",norm2(wA),",",norm2(wB),",",cmidB,",",tdimB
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

     if(count(buf_logA) > 0 ) call tensor_status_quit("ERROR(lspdm_tensor_contract_class): there should be no tiles left A",-1)
     call tensor_free_mem(buf_posA)
     call tensor_free_mem(buf_logA)
     call tensor_free_mem(nfA     )

     if(.not.B_dense)then
        if(count(buf_logB) > 0 ) call tensor_status_quit("ERROR(lspdm_tensor_contract_class): there should be no tiles left B",-1)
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

        call tensor_free_mem(reqA)
        if(.not.locA)call tensor_unlock_wins(A,all_nodes=.true.)

        if(.not.B_dense)then
           call tensor_free_mem(reqB)
           if(.not.locB)call tensor_unlock_wins(B,all_nodes=.true.)
        endif

     endif

     !critical barrier if synchronization is not achieved by other measures
     if( sync .or. tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
     call tensor_status_quit("ERROR(lspdm_tensor_contract_class): cannot be called without MPI",-1)
#endif
  end subroutine lspdm_tensor_contract_class
#endif

  subroutine lspdm_tensor_contract_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,mem,wrk,iwrk,force_sync)
     implicit none
     real(tensor_dp), intent(in)    :: pre1,pre2
     type(tensor), intent(in)    :: A,B
     integer, intent(in)        :: nmodes2c
     integer, intent(in)        :: m2cA(nmodes2c),m2cB(nmodes2c)
     type(tensor), intent(inout) :: C
     integer, intent(inout)     :: order(C%mode)
     real(tensor_dp), intent(in),    optional :: mem !in GB
     real(tensor_dp), intent(inout), target, optional :: wrk(:)
     integer(kind=tensor_long_int), intent(in),     optional :: iwrk
     logical, intent(in),        optional :: force_sync
     !internal variables
     integer :: use_wrk_space
     logical :: test_all_master_access,test_all_all_access,master,contraction_mode,sync
     real(tensor_dp), pointer :: buffA(:,:),buffB(:,:),wA(:),wB(:),wC(:),tA(:),tB(:),tC(:)
     integer :: ibufA, ibufB, nbuffsA,nbuffsB, nbuffs, buffer_cm, ntens_to_get_from, tsizeB
     integer :: gc, gm(C%mode), ro(C%mode), locC
     integer :: mA(A%mode), mB(B%mode), tdimA(A%mode), tdimB(B%mode), ordA(A%mode), ordB(B%mode)
     integer :: cmidA, cmidB
     integer(kind=tensor_standard_int) :: fBtdim(B%mode), ntpmB(B%mode)
     integer :: tdim_ord(B%mode), dims_ord(B%mode), ntpm_ord(B%mode), mB_ord(B%mode)
     integer :: tdimC(C%mode),tdim_product(C%mode)
     integer :: nelmsTA, nelmsTB
     integer :: i,j,k,l, sq, cci, max_mode_ci(nmodes2c),cm,current_mode(nmodes2c)
     integer :: m_gemm, n_gemm, k_gemm
     logical :: B_dense,locA,locB, found
     integer(kind=tensor_mpi_kind),pointer :: reqA(:),reqB(:)
     integer, pointer :: buf_posA(:), buf_posB(:)
     logical, pointer :: buf_logA(:), buf_logB(:), nfA(:), nfB(:)
     real(tensor_dp), pointer :: w(:), t(:)
     integer(kind=tensor_long_int) :: itest
     integer, parameter :: USE_INPUT_WORK      = 334
     integer, parameter :: USE_GLOBAL_BUFFER   = 335
     integer, parameter :: USE_INTERNAL_ALLOC  = 336
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     sync = .false.
     if(present(force_sync))sync = force_sync

     B_dense = (B%itype == TT_DENSE) .or. (B%itype == TT_REPLICATED)

     if(B_dense)then
        ntens_to_get_from = 1
     else
        ntens_to_get_from = 2
     endif

#ifdef VAR_MPI
     master = (me == root)

     test_all_master_access = (A%access_type == AT_MASTER_ACCESS).and.&
        &((B%access_type == AT_MASTER_ACCESS) .or. (B%itype == TT_DENSE)).and.&
        &(C%access_type == AT_MASTER_ACCESS)
     test_all_all_access = (A%access_type == AT_ALL_ACCESS).and.&
        &((B%access_type == AT_ALL_ACCESS) .or. (B%itype == TT_DENSE)).and.&
        &(C%access_type == AT_ALL_ACCESS)

     if(  (.not.test_all_master_access.and..not.test_all_all_access) .or. &
        & (     test_all_master_access.and.     test_all_all_access)  )then
     call tensor_status_quit("ERROR(lspdm_tensor_contract_simple):: Invalid access types",-1)
  endif

  if(test_all_master_access.and.(present(wrk).or.present(iwrk)))then
     print *,"WARNING(lspdm_tensor_contract_simple): in master access ignoring, wrk and iwrk"
  endif

  !calculate reverse order
  do i = 1, C%mode
     ro(order(i)) = i
  enddo


  if(B_dense)then

     !Set contraction modes
     do i=1,nmodes2c
        fBtdim(m2cB(i)) = A%tdim(m2cA(i))
     enddo

     !Set uncontracted modes
     k = A%mode - nmodes2c + 1
     do i = 1, B%mode
        contraction_mode= any(m2cB == i)

        if(.not.contraction_mode)then
           fBtdim(i) = C%tdim(ro(k))
           k = k + 1
        endif
     enddo

     ntpmB  = get_ntpm(int(B%dims),int(fBtdim),int(B%mode))
     tsizeB = product(fBtdim)

  else

     ntpmB  = B%ntpm
     fBtdim = B%tdim
     tsizeB = B%tsize

  endif

  !calculate the combined contraction index by looping over the contraction
  !modes and the respective number of tiles in these
  cci = 1
  max_mode_ci = 0
  do cm=1,nmodes2c
     if(A%ntpm(m2cA(cm))/=ntpmB(m2cB(cm)))then
        call tensor_status_quit("ERROR(lspdm_tensor_contract_simple):: A and B do not have the same &
           &ntpm in the given contraction modes",-1)
     else
        cci = cci * A%ntpm(m2cA(cm))
        max_mode_ci(cm) = A%ntpm(m2cA(cm))
     endif
  enddo

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(master.and.test_all_master_access)then
     if(B%itype == TT_TILED_DIST .or. B%itype == TT_REPLICATED)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_SIMPLE,A,B,C)


        call tensor_buffer(nmodes2c,root=root,comm=tensor_work_comm)
        call tensor_buffer(m2cA,nmodes2c)
        call tensor_buffer(m2cB,nmodes2c)
        call tensor_buffer(order,C%mode)
        call tensor_buffer(pre1)
        call tensor_buffer(pre2)
        call tensor_buffer(sync,finalize = .true.)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     else
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_BDENSE,A,C)

        call tensor_buffer(nmodes2c,root=root,comm=tensor_work_comm)
        call tensor_buffer(m2cA,nmodes2c)
        call tensor_buffer(m2cB,nmodes2c)
        call tensor_buffer(order,C%mode)
        call tensor_buffer(pre1)
        call tensor_buffer(pre2)
        call tensor_buffer(sync)
        call tensor_buffer(int(B%mode))
        call tensor_buffer(int(B%dims),B%mode)
        call tensor_buffer(B%elm1,B%nelms, finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  !TODO: Optimize number of buffers for A and B
  nbuffsA = 2
  if( B_dense )then
     nbuffsB = 0
  else
     nbuffsB = 2
  endif
  !Desired buffer size
  itest = long1*A%tsize*nbuffsA+long1*tsizeB*nbuffsB+long1*A%tsize+long1*tsizeB+long1*C%tsize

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
  nbuffsA = ((itest-(A%tsize + tsizeB + C%tsize))/ntens_to_get_from)/A%tsize
  if(B_dense)then
     nbuffsB = 0
  else
     nbuffsB = ((itest-(A%tsize + tsizeB + C%tsize))/ntens_to_get_from)/tsizeB
  endif

  if((nbuffsA==0.or.(nbuffsB==0.and..not.B_dense)).and.use_wrk_space == USE_INPUT_WORK)then
     print *,"WARNING(tensor_contract_par): the specified work space is too small, switching to allocations"
     use_wrk_space = USE_INTERNAL_ALLOC
     nbuffsA = 1
     if(.not.B_dense) nbuffsB = 1
  endif

  if(B_dense)then
     nbuffs  = max(2,nbuffsA)
     nbuffsB = 0
  else
     nbuffs  = max(2,min(nbuffsA, nbuffsB))
     nbuffsB = nbuffs
  endif
  nbuffsA = nbuffs

  select case(use_wrk_space)
  case( USE_INPUT_WORK )
     w => wrk
  case( USE_GLOBAL_BUFFER )
     call lspdm_reinit_global_buffer(itest)
     w => gm_buf%buf
  case( USE_INTERNAL_ALLOC )
     call tensor_alloc_mem(w,itest)
  case default 
     call tensor_status_quit("ERROR(tensor_contract_par): unknown buffering scheme",-1)
  end select


#ifdef VAR_PTR_RESHAPE
  buffA(1:A%tsize,1:nbuffsA) => w
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
  call c_f_pointer(c_loc(w(1)),buffA,[A%tsize,int(nbuffsA,kind=tensor_standard_int)])
#else
  call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
  if(B_dense)then
     buffB => null()
  else
#ifdef VAR_PTR_RESHAPE
     buffB(1:tsizeB,1:nbuffsB) => w(nbuffsA*A%tsize+1:)
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(w(nbuffsA*A%tsize+1)),buffB,[tsizeB,nbuffsB])
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
  endif

  wA => w(nbuffsA*A%tsize+nbuffsB*tsizeB+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize)
  wB => w(nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB)
  wC => w(nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB+1:nbuffsA*A%tsize+nbuffsB*tsizeB+A%tsize+tsizeB+C%tsize)

  if( alloc_in_dummy )then

     call tensor_alloc_mem(reqA,nbuffsA)
     locA = A%lock_set(1)
     if(.not.locA)call tensor_lock_wins(A,'s',all_nodes=.true.)

     if(.not.B_dense)then
        call tensor_alloc_mem(reqB,nbuffsB)
        locB = B%lock_set(1)
        if(.not.locB)call tensor_lock_wins(B,'s',all_nodes=.true.)
     endif

  endif

  !initialize buffer book keeping
  call tensor_alloc_mem(buf_posA,nbuffsA)
  call tensor_alloc_mem(buf_logA,nbuffsA)
  call tensor_alloc_mem(nfA,     nbuffsA)

  if(.not.B_dense)then
     call tensor_alloc_mem(buf_posB,nbuffsB)
     call tensor_alloc_mem(buf_logB,nbuffsB)
     call tensor_alloc_mem(nfB,     nbuffsA)
  endif

  buf_posA = -1
  buf_logA = .false.
  call fill_buffer_for_tensor_contract_simple(0,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
     &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

  if(.not.B_dense)then
     buf_posB = -1
     buf_logB = .false.
     call fill_buffer_for_tensor_contract_simple(0,nbuffsB,buf_logB,buf_posB,nfB,B,buffB,&
        &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)
  endif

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

  if(B_dense)then
     dims_ord = B%dims

     do i = 1, B%mode
        tdim_ord(i) = fBtdim(ordB(i))
        ntpm_ord(i) = ntpmB(ordB(i))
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
        call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): something wrong in ordering",-1)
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
        tdimA   = get_Tsize_m(mA,int(A%dims),int(A%tdim),int(A%mode))
        nelmsTA = product(tdimA)
        cmidA = get_cidx(mA,A%ntpm,A%mode)

        if(B_dense)then
           do i = 1, B%mode
              mB_ord(i) = mB(ordB(i))
           enddo
           cmidB   = get_cidx(mB_ord,ntpm_ord, B%mode)
        else
           tdimB   = get_Tsize_m(mB,int(B%dims),int(B%tdim),int(B%mode))
           nelmsTB = product(tdimB)
           cmidB   = get_cidx(mB,ntpmB, B%mode)
        endif



        !get buffer positions for A and B bufs
        call find_tile_pos_in_buf(int(cmidA,kind=tensor_standard_int),buf_posA,nbuffsA,ibufA,found)
        if( .not. found) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): A tile must be present",-1)  

        call make_sure_tile_is_here(A,cmidA,nfA,buf_posA,ibufA,nbuffs)

        ! sort for the contraction such that in gemm the arguments are always 'n' and 'n', 
        ! always sort such, that the contraction modes are in the order of m2CA, something smarter could be done here!!
        ! > determine the dgemm parameter k_gemm

        k_gemm = 1
        do i = 1,nmodes2c
           k_gemm = k_gemm * tdimA(m2cA(i))
        end do

        call array_reorder(1.0E0_tensor_dp,buffA(:,ibufA),tdimA,ordA,0.0E0_tensor_dp,wA)

        buf_logA(ibufA) = .false.
        call fill_buffer_for_tensor_contract_simple(sq,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
           &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

        if(B_dense)then

              call tile_from_fort(1.0E0_tensor_dp,B%elm1,dims_ord,int(B%mode),0.0E0_tensor_dp,wB,cmidB,tdim_ord,ordB)
              tdimB = tdim_ord

        else

           call find_tile_pos_in_buf(int(cmidB,kind=tensor_standard_int),buf_posB,nbuffsB,ibufB,found)

           if( .not. found) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): B tile must be present",-1)  

           call make_sure_tile_is_here(B,cmidB,nfB,buf_posB,ibufB,nbuffs)

           call array_reorder(1.0E0_tensor_dp,buffB(:,ibufB),tdimB,ordB,0.0E0_tensor_dp,wB)

           buf_logB(ibufB) = .false.
           call fill_buffer_for_tensor_contract_simple(sq,nbuffsB,buf_logB,buf_posB,nfB,B,buffB,&
              &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

        endif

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

  if(count(buf_logA) > 0 ) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): there should be no tiles left A",-1)
  call tensor_free_mem(buf_posA)
  call tensor_free_mem(buf_logA)
  call tensor_free_mem(nfA     )

  if(.not.B_dense)then
     if(count(buf_logB) > 0 ) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): there should be no tiles left B",-1)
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

     call tensor_free_mem(reqA)
     if(.not.locA)call tensor_unlock_wins(A,all_nodes=.true.)

     if(.not.B_dense)then
        call tensor_free_mem(reqB)
        if(.not.locB)call tensor_unlock_wins(B,all_nodes=.true.)
     endif

  endif

  !critical barrier if synchronization is not achieved by other measures
  if( sync .or. tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

#else
  call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): cannot be called without MPI",-1)
#endif

  end subroutine lspdm_tensor_contract_simple

#ifdef VAR_TENSOR_CLASS
  subroutine make_sure_tile_is_here_class(T,cmidT,nfT,intT,ibufT,nbuffs)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     integer, intent(in)      :: cmidT,nbuffs,ibufT,intT(nbuffs)
     logical, intent(inout)   :: nfT(nbuffs)
     integer :: i, flushed_node, another_node, ne2, dpos, didx, dwidx
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8

#ifdef VAR_MPI
     if( alloc_in_dummy )then

        !call tensor_mpi_wait(reqA(ibufA))
        if( nfT(ibufT) )then
           nnod8 = T%mpi%nnod
           offs8 = T%mpi%offset
           tsze8 = T%tsize
           gt8   = intT(ibufT)

           call tensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)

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

        if(T%lock_set(cmidT))call tensor_unlock_win(T,cmidT)

     endif
#endif

  end subroutine make_sure_tile_is_here_class
#endif
  subroutine make_sure_tile_is_here(T,cmidT,nfT,intT,ibufT,nbuffs)
     implicit none
     type(tensor), intent(in) :: T
     integer, intent(in)      :: cmidT,nbuffs,ibufT,intT(nbuffs)
     logical, intent(inout)   :: nfT(nbuffs)
     integer :: i, flushed_node, another_node, ne2, dpos, didx, dwidx

#ifdef VAR_MPI
     if( alloc_in_dummy )then

        !call tensor_mpi_wait(reqA(ibufA))
        if( nfT(ibufT) )then

           call tensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)

           call get_residence_of_tile(T, intT(ibufT), flushed_node, dpos, didx, dwidx)

           do i = 1, nbuffs

              if( nfT(i) )then

                 call get_residence_of_tile(T, intT(i), another_node, dpos, didx, dwidx)

                 if(another_node == flushed_node)then

                    call get_tile_dim(ne2,T,intT(i))

                    nfT(i) = .false.

                 endif

              endif
           enddo

        endif

     else

        if(T%lock_set(cmidT))call tensor_unlock_win(T,cmidT)

     endif
#endif

  end subroutine make_sure_tile_is_here

#ifdef VAR_TENSOR_CLASS
  subroutine fill_buffer_for_tensor_contract_class(current,nbuffs,loglist,intlist,&
        &nf,T,buf,A,B,m2cA,m2cB,nm2c,C,order,load_it)
     implicit none
     class(TiledDistributedTensor), intent(in) :: T
     class(TiledDistributedTensor), intent(in) :: A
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
     integer :: mA(A%mode)
     integer :: mB(B%mode), Bntpm(B%mode)
     integer :: mT(max(A%mode,B%mode))
     integer :: i,j,k, cmidA, cmidB, cmidT, ibufT, nelmsT
     logical :: contM, TisA, TisB, get_new, found, break_condition, BDense
     integer :: maxcntr
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

#ifdef VAR_MPI
     ! find the identity of T
     TisA   = ( A%mpi%addr(me+1) == T%mpi%addr(me+1) )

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
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_class): Type for B not implemented",-1)
     end select

     if( TisA .eqv. TisB )then
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_class): both cannot be T, one has to be T",-1)
     endif


     do i = 1, C%mode
        ro(order(i)) = i
     enddo

     cci = 1
     do i=1,nm2c
        cci      = cci * A%ntpm(m2cA(i))
        maxCI(i) = A%ntpm(m2cA(i))
     enddo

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
           call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): something wrong in ordering",-1)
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


        cmidA = get_cidx(mA,A%ntpm,A%mode)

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

                 !call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsTA,req=reqA(ibufA))
                 call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)

              else
                 call tensor_lock_win(T,cmidT,'s')
                 call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)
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
#endif

  end subroutine fill_buffer_for_tensor_contract_class
#endif

  subroutine fill_buffer_for_tensor_contract_simple(current,nbuffs,loglist,intlist,&
        &nf,T,buf,A,B,m2cA,m2cB,nm2c,C,order,load_it)
     implicit none
     type(tensor), intent(in) :: T
     type(tensor), intent(in) :: A,B,C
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
     integer :: mA(A%mode)
     integer :: mB(B%mode), Bntpm(B%mode)
     integer :: mT(max(A%mode,B%mode))
     integer :: i,j,k, cmidA, cmidB, cmidT, ibufT, nelmsT
     logical :: contM, TisA, TisB, get_new, found, break_condition, BDense
     integer :: maxcntr
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

#ifdef VAR_MPI
     ! find the identity of T
     TisA   = ( A%addr_p_arr(me+1) == T%addr_p_arr(me+1) )
     BDense = (B%itype == TT_DENSE) .or. (B%itype == TT_REPLICATED)


     if( Bdense )then
        BDense = .true.
        Bntpm  = 0 
        TisB   = .false.
     else
        BDense = .false.
        Bntpm  = B%ntpm
        TisB   = ( B%addr_p_arr(me+1) == T%addr_p_arr(me+1) )
     endif

     if( TisA .eqv. TisB )then
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): both cannot be T, one has to be T",-1)
     endif

     if( TisB .and. BDense )then
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): T must not be B if B is dense",-1)
     endif

     do i = 1, C%mode
        ro(order(i)) = i
     enddo

     cci = 1
     do i=1,nm2c
        cci      = cci * A%ntpm(m2cA(i))
        maxCI(i) = A%ntpm(m2cA(i))
     enddo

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
           call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): something wrong in ordering",-1)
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


        cmidA = get_cidx(mA,A%ntpm,A%mode)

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

                 !call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsTA,req=reqA(ibufA))
                 call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)

              else
                 call tensor_lock_win(T,cmidT,'s')
                 call tensor_get_tile(T,cmidT,buf(:,ibufT),nelmsT)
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
#endif

  end subroutine fill_buffer_for_tensor_contract_simple

  !> \brief add tiled distributed data to a basic fortran type array
  !> \author Patrick Ettenhuber
  !> date march 2013
  subroutine add_tileddata2fort(arr,b,fort,nelms,pdm,order)
     implicit none
     !> array to add to the input
     type(tensor),intent(in) :: arr
     !> nuber of elements in the array
     integer(kind=tensor_long_int), intent(in) :: nelms
     !> basic fotran type array to which arr is added
     real(tensor_dp),intent(inout) :: fort(nelms)
     !> scaling factor for arr
     real(tensor_dp),intent(in) :: b
     !> logical specifying whether the tiles are in pdm
     logical, intent(in) :: pdm
     !> reorder if the array is reorder with respect to the fortran array
     integer, intent(in), optional :: order(arr%mode)
     integer :: i,j,k,tmdidx(arr%mode), o(arr%mode), mode
     integer :: l,nelintile,tdim(arr%mode),fullfortdim(arr%mode)
     real(tensor_dp), pointer :: tmp(:)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     tdim = arr%tdim
     mode = arr%mode

     !check nelms
     if(nelms/=arr%nelms)call tensor_status_quit("ERROR(cp_tileddate2fort):array&
        &dimensions are not the same",lspdm_stdout)

     !allocate space 
     if(pdm)then
        call tensor_alloc_mem(tmp,arr%tsize)
     endif

     do i=1,arr%mode
        o(i)=i
     enddo

     if(present(order))o=order

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     !TODO: use async buffering

     do i=1,arr%ntiles
        call get_midx(i,tmdidx,arr%ntpm,arr%mode)
        call get_tile_dim(nelintile,arr,i)
        if(pdm)then
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp,nelintile)
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
#endif
        else
           tmp => arr%ti(i)%t
        endif
        call tile_in_fort(b,tmp,i,tdim,1.0E0_tensor_dp,fort,fullfortdim,mode,o)
     enddo

     if(pdm)then
        call tensor_free_mem(tmp)
     else
        nullify(tmp)
     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine add_tileddata2fort




  ! arr = pre1 * fort + pre2 * arr
  subroutine tensor_scatter(pre1,fort,pre2,arr,nelms,oo,wrk,iwrk)
     implicit none
     real(tensor_dp),intent(in)          :: pre1,pre2
     type(tensor),intent(in)         :: arr
     integer(kind=tensor_long_int), intent(in)  :: nelms
     real(tensor_dp),intent(in)          :: fort(nelms)
     integer(kind=tensor_mpi_kind)           :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(kind=tensor_long_int),intent(in),optional,target:: iwrk
     integer(kind=tensor_mpi_kind) :: src
     integer :: mode, tdim(arr%mode)
     integer               :: i,ltidx,o(arr%mode)
     integer               :: fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, elms_sent,last_flush_i,j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart,bidx
     integer(kind=tensor_mpi_kind),pointer   :: req(:)
     integer(kind=tensor_long_int) :: itest,iti, nelintile
     logical :: lock_was_not_set
#ifdef VAR_MPI
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
     procedure(put_acc_tile_t), pointer :: put_acc => null()
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     mode = arr%mode
     tdim = arr%tdim

     do i=1,arr%mode
        o(i)=i
     enddo
     if(present(oo))o=oo

     if(arr%mode==4)then
        if(o(1) == 2.and.o(2)==4.and.o(3)==1.and.o(4)==3)&
           &print *,"WARNING(tensor_scatter)this sort may be implemented,&
           & wrongly, plese check your results"
     endif

     if(pre2==0.0E0_tensor_dp) put_acc => tensor_putt88_t
     if(pre2/=0.0E0_tensor_dp) put_acc => tensor_acct88_t

     if(pre2/=0.0E0_tensor_dp.and.pre2/=1.0E0_tensor_dp)then
        call tensor_scale_td(arr,pre2)
     endif

#ifdef VAR_LSDEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit("ERROR(tensor_scatter):both or neither wrk and iwrk have to &
           &be given",-1)
     endif
#endif

     !CHECK WHICH BUFFERING METHOD TO USE
     internal_alloc = .not. gm_buf%init
     itest          = 0
     if(present(wrk).and.present(iwrk))then
        if( iwrk > arr%tsize )then
           internal_alloc = .false.
        endif
        itest = iwrk
     endif

     if(internal_alloc)then
#ifdef VAR_LSDEBUG
        print *,'WARNING(tensor_scatter):Allocating internally'
#endif
        tmps = arr%tsize
        call tensor_alloc_mem(tmp,tmps)
     else
        if( itest > gm_buf%n )then
           tmps =  itest
           tmp  => wrk(1:tmps)
        else
           tmps =  gm_buf%n
           tmp  => gm_buf%buf(1:tmps)
        endif
     endif

#ifdef VAR_LSDEBUG
     if(nelms/=arr%nelms)call tensor_status_quit("ERROR(tensor_scatter):array&
        &dimensions are not the same",lspdm_stdout)
#endif

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     maxintmp = tmps / arr%tsize

     call tensor_alloc_mem(req,maxintmp)

     lock_was_not_set = .not.arr%lock_set(1)
     if( alloc_in_dummy .and. lock_was_not_set)call tensor_lock_wins(arr,'s', all_nodes = .true. )
     elms_sent    = 0
     last_flush_i = 0

     do i=1,arr%ntiles

        !set the buffer index
        bidx = mod(i-1,maxintmp)+1

        if( i>maxintmp )then
           if(alloc_in_dummy)then
              call get_tile_dim(nelintile,arr,i-maxintmp)

              call tensor_mpi_wait(req(bidx))

           else
              if(arr%lock_set(i-maxintmp)) call tensor_unlock_win(arr,i-maxintmp)
           endif
        endif

        call get_tile_dim(nelintile,arr,i)

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 +( bidx - 1 ) * arr%tsize
        e = b + nelintile - 1

        if( alloc_in_dummy )then
           ls = arr%lock_set(1)
        else
           ls = arr%lock_set(i)
        endif

        call tile_from_fort(pre1,fort,fullfortdim,mode,0.0E0_tensor_dp,tmp(b:e),i,tdim,o)

        iti = i

        if( alloc_in_dummy )then
           call put_acc(arr,iti,tmp(b:e),nelintile,req=req(bidx))
        else
           call put_acc(arr,iti,tmp(b:e),nelintile)
        endif

        elms_sent = elms_sent + nelintile

     enddo

     if(arr%ntiles - maxintmp >= 0)then
        minstart = arr%ntiles - maxintmp + 1
     else
        minstart = 1
     endif

     if( alloc_in_dummy )then
        do i=minstart, arr%ntiles
           call get_tile_dim(nelintile,arr,i)
           bidx = mod(i-1,maxintmp)+1
           call tensor_mpi_wait(req(bidx))
        enddo
        if(arr%lock_set(1).and.lock_was_not_set)call tensor_unlock_wins(arr, all_nodes = .true.)
     else
        do i=minstart, arr%ntiles
           if(arr%lock_set(i))call tensor_unlock_win(arr,i)
        enddo
     endif

     if(internal_alloc)then
        if(.not.lock_was_not_set.and.alloc_in_dummy)call tensor_mpi_win_flush(arr%wi(1), local = .true.)
        call tensor_free_mem(tmp)
     else
        tmp  => null()
     endif

     call tensor_free_mem(req)
#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is FORTRAN 2003 only",-1)
#endif
#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is MPI only",-1)
#endif
  end subroutine tensor_scatter

#ifdef VAR_TENSOR_CLASS
  ! arr = pre1 * fort + pre2 * arr
  subroutine TiledDistributedTensor_scatter(pre1,fort,pre2,T,nelms,order,buf)
     implicit none
     real(tensor_dp),intent(in)                 :: pre1,pre2
     type(TiledDistributedTensor),intent(in)    :: T
     integer(kind=tensor_long_int), intent(in)  :: nelms
     real(tensor_dp),intent(in)                 :: fort(nelms)
     integer(kind=tensor_mpi_kind)              :: nod
     integer, intent(in), optional              :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
     integer(kind=tensor_mpi_kind) :: src
     integer :: mode, tdim(T%mode)
     integer               :: i,ltidx,o(T%mode)
     integer               :: fullfortdim(T%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer(kind=tensor_long_int) :: tmps
     integer               :: elms_sent,last_flush_i,j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart,bidx
     integer(kind=tensor_mpi_kind),pointer   :: req(:)
     integer(kind=tensor_long_int) :: itest,iti, nelintile
     logical :: lock_was_not_set
#ifdef VAR_MPI
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
     type(buffer_spec) :: buf_
     procedure(put_acc_tile_c), pointer :: put_acc => null()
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
        put_acc => tensor_putt88_c
     else
        put_acc => tensor_acct88_c
     endif


     if(pre2/=0.0E0_tensor_dp.and.pre2/=1.0E0_tensor_dp)then
        call TiledDistributedTensor_scale(T,pre2)
     endif

     !CHECK WHICH BUFFERING METHOD TO USE
     if(present(buf))then
        buf_ = buf
     else
        call buf_%init()
     endif

     call buf_%set([2_tensor_long_int*T%tsize], p1=tmp, outsize = tmps)

#ifdef VAR_LSDEBUG
     if(nelms/=T%nelms)call tensor_status_quit("ERROR(tensor_scatter):array&
        &dimensions are not the same",lspdm_stdout)
#endif

     do i = 1, T%mode
        fullfortdim(i) = T%dims(o(i))
     enddo

     maxintmp = tmps / T%tsize

     call tensor_alloc_mem(req,maxintmp)

     lock_was_not_set = .not.T%lock_set(1)
     if( alloc_in_dummy .and. lock_was_not_set)call tensor_lock_wins(T,'s', all_nodes = .true. )
     elms_sent    = 0
     last_flush_i = 0

     do i=1,T%ntiles

        !set the buffer index
        bidx = mod(i-1,maxintmp)+1

        if( i>maxintmp )then
           if(alloc_in_dummy)then
              nelintile = get_Tsize_c(i-maxintmp,int(T%dims),int(T%tdim),int(T%mode))
              call tensor_mpi_wait(req(bidx))

           else
              if(T%lock_set(i-maxintmp)) call tensor_unlock_win(T,i-maxintmp)
           endif
        endif

        nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 +( bidx - 1 ) * T%tsize
        e = b + nelintile - 1

        if( alloc_in_dummy )then
           ls = T%lock_set(1)
        else
           ls = T%lock_set(i)
        endif

        call tile_from_fort(pre1,fort,fullfortdim,mode,0.0E0_tensor_dp,tmp(b:e),i,tdim,o)

        iti = i

        if( alloc_in_dummy )then
           ! Again a workaround for the PGI compiler
           !call put_acc(T,iti,tmp(b:e),nelintile,req=req(bidx))
           if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
              call tensor_putt88_c(T,iti,tmp(b:e),nelintile,req=req(bidx))
           else
              call tensor_acct88_c(T,iti,tmp(b:e),nelintile,req=req(bidx))
           endif
        else
           ! Again a workaround for the PGI compiler
           !call put_acc(T,iti,tmp(b:e),nelintile)
           if(abs(pre2-0.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
              call tensor_putt88_c(T,iti,tmp(b:e),nelintile)
           else
              call tensor_acct88_c(T,iti,tmp(b:e),nelintile)
           endif
        endif

        elms_sent = elms_sent + nelintile

     enddo

     if(T%ntiles - maxintmp >= 0)then
        minstart = T%ntiles - maxintmp + 1
     else
        minstart = 1
     endif


     if( alloc_in_dummy )then
        do i=minstart, T%ntiles
           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))
           bidx      = mod(i-1,maxintmp)+1
           call tensor_mpi_wait(req(bidx))
        enddo
        call tensor_mpi_win_flush(T%wi(1), local = .true.)
        if(T%lock_set(1).and.lock_was_not_set) call tensor_unlock_wins(T, all_nodes = .true.)
     else
        do i=minstart, T%ntiles
           if(T%lock_set(i))call tensor_unlock_win(T,i)
        enddo
     endif

     call tensor_free_mem(req)
     tmp  => null()
     call buf_%unset()

     if(.not.present(buf))then
        call buf_%free()
     endif

#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is FORTRAN 2003 only",-1)
#endif
#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is MPI only",-1)
#endif
  end subroutine TiledDistributedTensor_scatter

  subroutine TiledDistributedTensor_gather(pre1,T,pre2,fort,nelms,order,buf)
     implicit none
     real(tensor_dp),intent(in)                :: pre1,pre2
     type(TiledDistributedTensor),intent(in)   :: T
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout)             :: fort(nelms)
     integer(kind=tensor_mpi_kind)             :: nod
     integer, intent(in), optional             :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
     integer :: tdim(T%mode), mode
     integer               :: i,ltidx,o(T%mode)
     integer               :: nelintile,fullfortdim(T%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer(kind=tensor_long_int) :: tmps
     integer               :: elms_sent,last_flush_i,j,bidx, itest
     logical               :: internal_alloc,lock_outside,so,consecutive,ff,ls,lock_was_not_set
     integer               :: maxintmp,b,e,minstart
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind),pointer :: req(:)
     real(tensor_dp)   :: nrm
     type(buffer_spec) :: buf_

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

#ifdef VAR_LSDEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit('ERROR(tensor_gather):both or neither wrk and iwrk have to &
           &be given',-1)
     endif
#endif

     !CHECK WHICH BUFFERING METHOD TO USE
     if(present(buf))then
        buf_ = buf
     else
        call buf_%init()
     endif
     call buf_%set([2_tensor_long_int*T%tsize], p1=tmp, outsize = tmps)

#ifdef VAR_LSDEBUG
     if(nelms/=T%nelms)call tensor_status_quit('ERROR(tensor_gather):array&
        &dimensions are not the same',lspdm_stdout)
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
     if( lock_was_not_set .or. .not. alloc_in_dummy )call tensor_lock_wins(T,'s', all_nodes = alloc_in_dummy,check =.true. )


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

           call tensor_get_tile(T,i,fort(b:e),nelintile)
           b = e + 1
           elms_sent = elms_sent + nelintile

        enddo

     else

        if(internal_alloc)then
#ifdef VAR_LSDEBUG
           print *,'WARNING(tensor_gather):Allocating internally'
#endif
           tmps = T%tsize
           call tensor_alloc_mem(tmp,tmps)
        endif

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

              if( alloc_in_dummy ) then
                 call tensor_mpi_wait(req(bidx))
              else
                 if(.not.T%lock_set(i-maxintmp)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 1!",-1)
                 call tensor_unlock_win(T,i-maxintmp)
              endif
              !call pn(tmp(b:e),nelintile,norm=nrm)
              !write(*,'("have tile",I9," :",g9.3)')i-maxintmp,nrm
              call tile_in_fort(pre1,tmp(b:e),i-maxintmp,tdim,pre2,fort,fullfortdim,mode,o)
           endif

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

           if( alloc_in_dummy) then
              call tensor_get_tile(T,int(i,kind=tensor_standard_int),tmp(b:e),nelintile,req = req(bidx))
           else
              call tensor_get_tile(T,int(i,kind=tensor_standard_int),tmp(b:e),nelintile)
           endif

           elms_sent = elms_sent + nelintile

        enddo

        minstart = max(T%ntiles - maxintmp + 1,1)

        do i=minstart, T%ntiles

           bidx = mod(i-1,maxintmp)+1

           b = 1 + (bidx - 1) * T%tsize
           e = b + T%tsize -1

           nelintile = get_Tsize_c(i,int(T%dims),int(T%tdim),int(T%mode))

           if( alloc_in_dummy )then
              call tensor_mpi_wait(req(bidx))
           else
              if(.not.T%lock_set(i)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 2!",-1)
              call tensor_unlock_win(T,i)
           endif

           !call pn(tmp(b:e),nelintile,norm=nrm)
           call tile_in_fort(pre1,tmp(b:e),i,tdim,pre2,fort,fullfortdim,mode,o)

        enddo

        if(internal_alloc)then
           call tensor_free_mem(tmp)
        else
           tmp  => null()
        endif
        call tensor_free_mem(req)
     endif
     if( alloc_in_dummy .and. lock_was_not_set )call tensor_unlock_wins(T, all_nodes = .true. )
     if( .not. alloc_in_dummy )then
        do i = 1, T%nwins
           if(T%lock_set(i))call tensor_status_quit("ERROR(tensor_gather) a window is not freed",-1)
        enddo
     endif
     call buf_%unset()
#else
     call tensor_status_quit('ERROR(tensor_gather):this routine is MPI only',-1)
#endif
  end subroutine TiledDistributedTensor_gather
#endif

  ! fort = pre1 * arr + pre2 *fort
  subroutine tensor_gather(pre1,arr,pre2,fort,nelms,oo,wrk,iwrk)
     implicit none
     real(tensor_dp),intent(in)             :: pre1,pre2
     type(tensor),intent(in)            :: arr
     integer(kind=tensor_long_int), intent(in)     :: nelms
     real(tensor_dp),intent(inout)          :: fort(nelms)
     integer(kind=tensor_mpi_kind)              :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(kind=tensor_long_int),intent(in),optional,target:: iwrk
     integer :: tdim(arr%mode), mode
     integer               :: i,ltidx,o(arr%mode)
     integer               :: nelintile,fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, elms_sent,last_flush_i,j,bidx, itest
     logical               :: internal_alloc,lock_outside,so,consecutive,ff,ls,lock_was_not_set
     integer               :: maxintmp,b,e,minstart
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind),pointer :: req(:)
     real(tensor_dp)   :: nrm

     tdim = arr%tdim
     mode = arr%mode

     do i=1,arr%mode
        o(i)=i
     enddo
     if(present(oo))o=oo

     so = .true.
     do i=1,arr%mode
        if(o(i)/=i)so = .false.
     enddo

#ifdef VAR_LSDEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit('ERROR(tensor_gather):both or neither wrk and iwrk have to &
           &be given',-1)
     endif
#endif


     !CHECK WHICH BUFFERING METHOD TO USE
     internal_alloc = .not. gm_buf%init
     itest          = 0
     if(present(wrk).and.present(iwrk))then
        if( iwrk > arr%tsize )then
           internal_alloc = .false.
        endif
        itest = iwrk
     endif

     if(.not. internal_alloc)then
        if( itest > gm_buf%n )then
           tmps =  itest
           tmp  => wrk(1:tmps)
        else
           tmps =  gm_buf%n
           tmp  => gm_buf%buf(1:tmps)
        endif
     endif

#ifdef VAR_LSDEBUG
     if(nelms/=arr%nelms)call tensor_status_quit('ERROR(tensor_gather):array&
        &dimensions are not the same',lspdm_stdout)
#endif

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     consecutive = .true.
     ff = .false.
     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
        if( arr%dims(i) /= arr%tdim(i) .and. .not. ff) ff = .true.
        if( arr%dims(i) /= arr%tdim(i) .and. arr%tdim(i) /= 1 .and. ff) consecutive = .false.
     enddo

     elms_sent    = 0
     last_flush_i = 0

     lock_was_not_set = .not.arr%lock_set(1)
     if( lock_was_not_set .or. .not. alloc_in_dummy )call tensor_lock_wins(arr,'s', all_nodes = alloc_in_dummy,check =.true. )


     if(so.and.pre1==1.0E0_tensor_dp.and.pre2==0.0E0_tensor_dp.and.consecutive)then

        b=1
        do i=1,arr%ntiles

           call get_tile_dim(nelintile,arr,i)
           e = b + nelintile - 1

           if( alloc_in_dummy ) then
              ls = arr%lock_set(1)
           else
              ls = arr%lock_set(i)
           endif

           call tensor_get_tile(arr,i,fort(b:e),nelintile)
           b = e + 1
           elms_sent = elms_sent + nelintile

        enddo

     else

        if(internal_alloc)then
#ifdef VAR_LSDEBUG
           print *,'WARNING(tensor_gather):Allocating internally'
#endif
           tmps = arr%tsize
           call tensor_alloc_mem(tmp,tmps)
        endif

        maxintmp = tmps / arr%tsize

        call tensor_alloc_mem(req,maxintmp)

        do i=1,arr%ntiles

           !set the buffer index
           bidx = mod(i-1,maxintmp)+1

           call get_tile_dim(nelintile,arr,i)

           !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
           b = 1 + (bidx - 1) * arr%tsize
           !b = 1 + mod(i - 1, maxintmp) * arr%tsize
           e = b + arr%tsize - 1


           if(i>maxintmp)then

              call get_tile_dim(nelintile,arr,i-maxintmp)

              if( alloc_in_dummy ) then
                 call tensor_mpi_wait(req(bidx))
              else
                 if(.not.arr%lock_set(i-maxintmp)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 1!",-1)
                 call tensor_unlock_win(arr,i-maxintmp)
              endif
              !call pn(tmp(b:e),nelintile,norm=nrm)
              !write(*,'("have tile",I9," :",g9.3)')i-maxintmp,nrm
              call tile_in_fort(pre1,tmp(b:e),i-maxintmp,tdim,pre2,fort,fullfortdim,mode,o)
           endif

           call get_tile_dim(nelintile,arr,i)

           if( alloc_in_dummy) then
              call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp(b:e),nelintile,req = req(bidx))
           else
              call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp(b:e),nelintile)
           endif

           elms_sent = elms_sent + nelintile

        enddo

        minstart = max(arr%ntiles - maxintmp + 1,1)

        do i=minstart, arr%ntiles

           bidx = mod(i-1,maxintmp)+1

           b = 1 + (bidx - 1) * arr%tsize
           e = b + arr%tsize -1

           call get_tile_dim(nelintile,arr,i)

           if( alloc_in_dummy )then
              call tensor_mpi_wait(req(bidx))
           else
              if(.not.arr%lock_set(i)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 2!",-1)
              call tensor_unlock_win(arr,i)
           endif

           !call pn(tmp(b:e),nelintile,norm=nrm)
           call tile_in_fort(pre1,tmp(b:e),i,tdim,pre2,fort,fullfortdim,mode,o)

        enddo

        if(internal_alloc)then
           call tensor_free_mem(tmp)
        else
           tmp  => null()
        endif
        call tensor_free_mem(req)
     endif
     if( alloc_in_dummy .and. lock_was_not_set )call tensor_unlock_wins(arr, all_nodes = .true. )
     if( .not. alloc_in_dummy )then
        do i = 1, arr%nwins
           if(arr%lock_set(i))call tensor_status_quit("ERROR(tensor_gather) a window is not freed",-1)
        enddo
     endif
#else
     call tensor_status_quit('ERROR(tensor_gather):this routine is MPI only',-1)
#endif
  end subroutine tensor_gather

  !gather as 2 coulomb minus exchange
  subroutine tensor_gather_2cme(arr,fort,nelms,pos,oo,wrk,iwrk)
     implicit none
     type(tensor),intent(in)             :: arr
     integer(kind=tensor_long_int), intent(in)     :: nelms
     real(tensor_dp),intent(inout)          :: fort(nelms)
     integer,intent(in)                 :: pos(2)
     integer(kind=tensor_mpi_kind)              :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(kind=tensor_long_int),intent(in),optional,target:: iwrk
     integer(kind=tensor_mpi_kind) :: src
     integer :: tdim(arr%mode), mode
     integer               :: i,ltidx,o(arr%mode),excho(arr%mode)
     integer               :: nelintile,fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, elms_sent,last_flush_i,j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart
     real(tensor_dp)           :: pre1,pre2
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     tdim = arr%tdim
     mode = arr%mode

     do i=1,arr%mode
        o(i)=i
     enddo
     if(present(oo))o=oo
     excho = o
     excho(pos(2)) = o(pos(1))
     excho(pos(1)) = o(pos(2))

!#ifdef VAR_WORKAROUND_CRAY_MEM_ISSUE_LARGE_ASSIGN
!     call assign_in_subblocks(fort(1:nelms),'=',fort(1:nelms),nelms,scal2=0.0E0_tensor_dp)
!#else
     fort(1:nelms) = 0.0E0_tensor_dp
!#endif

#ifdef VAR_LSDEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit('ERROR(tensor_gather):both or neither wrk and iwrk have to &
           &be given',-1)
     endif
#endif


     !CHECK IF INTERNAL MEMORY ALLOCATION IS NEEDED
     internal_alloc = .true.
     if(present(wrk).and.present(iwrk))then
        if(iwrk>arr%tsize)then
           internal_alloc=.false.
#ifdef VAR_LSDEBUG
        else
           print *,'WARNING(tensor_gather):allocating internally, given buffer not large enough'
#endif
        endif
     endif

#ifdef VAR_LSDEBUG
     if(nelms/=arr%nelms)call tensor_status_quit('ERROR(tensor_gather):array&
        &dimensions are not the same',lspdm_stdout)
#endif

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo


     elms_sent    = 0
     last_flush_i = 0


     if(internal_alloc)then
#ifdef VAR_LSDEBUG
        print *,'WARNING(tensor_gather):Allocating internally'
#endif
        tmps = arr%tsize
        call tensor_alloc_mem(tmp,tmps)
     else
        tmps =  iwrk
        tmp  => wrk(1:tmps)
     endif

     maxintmp = tmps / arr%tsize

     do i=1,arr%ntiles

        if(i>maxintmp)then
           b = 1 + mod(i - maxintmp - 1, maxintmp) * arr%tsize
           e = b + arr%tsize -1
           if( alloc_in_dummy ) then
              call tensor_flush_win(arr, gtidx = i-maxintmp, local = .false., only_owner=.true.)
           else
              if(arr%lock_set(i-maxintmp))call tensor_unlock_win(arr,i-maxintmp)
           endif
           call tile_in_fort(2.0E0_tensor_dp,tmp(b:e),i-maxintmp,tdim,1.0E0_tensor_dp,fort,fullfortdim,mode,o)
           call tile_in_fort(-1.0E0_tensor_dp,tmp(b:e),i-maxintmp,tdim,1.0E0_tensor_dp,fort,fullfortdim,mode,excho)
        endif

        call get_tile_dim(nelintile,arr,i)

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 + mod(i - 1, maxintmp) * arr%tsize
        e = b + arr%tsize - 1

        if( alloc_in_dummy ) then
           ls = arr%lock_set(1)
        else
           ls = arr%lock_set(i)
        endif

        call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp(b:e),nelintile)

     enddo

     if(arr%ntiles - maxintmp >= 0)then
        minstart = arr%ntiles - maxintmp + 1
     else
        minstart = 1
     endif

     do i=minstart, arr%ntiles
        b = 1 + mod(i - 1, maxintmp) * arr%tsize
        e = b + arr%tsize -1
        if( alloc_in_dummy.and.arr%lock_set(1))call tensor_flush_win(arr, gtidx = i, local = .false., only_owner=.false.)
        if(.not.alloc_in_dummy.and.arr%lock_set(i))call tensor_unlock_win(arr,i)
        call tile_in_fort(2.0E0_tensor_dp,tmp(b:e),i,tdim,1.0E0_tensor_dp,fort,fullfortdim,mode,o)
        call tile_in_fort(-1.0E0_tensor_dp,tmp(b:e),i,tdim,1.0E0_tensor_dp,fort,fullfortdim,mode,excho)
     enddo

     if(internal_alloc)then
        call tensor_free_mem(tmp)
     else
        tmp  => null()
     endif

#else
     call tensor_status_quit('ERROR(tensor_gather):this routine is MPI only',-1)
#endif
  end subroutine tensor_gather_2cme



  subroutine print_mem_per_node(output,allaccs,infoonmaster,narr_allocd)
     implicit none
     integer, intent(in) :: output
     logical,intent(in)  :: allaccs
     integer(kind=tensor_long_int), parameter :: nmeminfo = 9
     integer(kind=tensor_long_int),optional  :: infoonmaster(:)
     integer(kind=tensor_long_int),optional  :: narr_allocd(:)
     integer(kind=tensor_long_int) :: get_mem(nmeminfo)
     integer(kind=tensor_mpi_kind) :: i
     integer :: allallocd
     logical :: master
     real(tensor_dp) :: mb_acc,mb_put,mb_get,total(9),speed_acc,speed_get,speed_put
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     master = (me==root)

     if(present(infoonmaster))then
        if(size(infoonmaster) < nmeminfo*nnod)then
           call tensor_status_quit("ERROR(print_mem_per_node): infoonmaster too small",83)
        endif
     endif
     if(present(narr_allocd))then
        if(size(narr_allocd) < nnod)then
           call tensor_status_quit("ERROR(print_mem_per_node): narr_allocd too small",83)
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
              write(*,'(" currently",I4," arrays allocated")')p_arr%arrays_in_use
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
           narr_allocd(me+1) = p_arr%arrays_in_use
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
#endif
  end subroutine print_mem_per_node





  !\> \brief lock all windows of a tensor from the current node with the
  !specified lock and assertion
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_lock_win8(arr,ti_idx,locktype,assert)
     implicit none
     type(tensor) :: arr
     integer(kind=tensor_long_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) ::node
     integer(kind=tensor_long_int) :: wi_idx,dpos,didx,dwidx
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     call get_residence_of_tile(arr,ti_idx,node,dpos,didx,wi_idx)
     call tensor_mpi_win_lock(node,arr%wi(wi_idx),locktype,ass=assert)
     arr%lock_set(wi_idx)=.true.

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_lock_win8
  subroutine tensor_lock_win4(arr,ti_idx,locktype,assert)
     implicit none
     type(tensor) :: arr
     integer(kind=tensor_standard_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) ::node
     integer(kind=tensor_long_int) :: wi_idx,dpos,didx,dwidx
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     call get_residence_of_tile(arr,ti_idx,node,dpos,didx,wi_idx)
     call tensor_mpi_win_lock(node,arr%wi(wi_idx),locktype,ass=assert)
     arr%lock_set(wi_idx)=.true.

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_lock_win4
#ifdef VAR_TENSOR_CLASS
  subroutine tensor_class_lock_win8(T,ti_idx,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     integer(kind=tensor_long_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) ::node
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
#ifdef VAR_MPI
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
#endif
  end subroutine tensor_class_lock_win8
  subroutine tensor_class_lock_win4(T,ti_idx,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     integer(kind=tensor_standard_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) ::node
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
#ifdef VAR_MPI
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
#endif
  end subroutine tensor_class_lock_win4
#endif

  subroutine tensor_lock_win_on_all_nodes(arr,ti_idx,locktype,assert)
     implicit none
     type(tensor) :: arr
     integer,intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) ::node
     integer(kind=tensor_long_int) :: wi_idx,dpos,didx,dwidx
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call get_residence_of_tile(arr,ti_idx,node,dpos,didx,wi_idx)
     call tensor_mpi_win_lock(node,arr%wi(wi_idx),locktype,ass=assert)
     arr%lock_set(wi_idx)=.true.

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_lock_win_on_all_nodes

#ifdef VAR_TENSOR_CLASS
  subroutine tensor_unlock_win_class(T,ti_idx)
     implicit none
     class(BasicTensor) :: T
     integer,intent(in) :: ti_idx
     integer(kind=tensor_mpi_kind) :: node
     integer(kind=tensor_long_int) :: wi_idx,dpos,didx,dwidx, gt8, nnod8,offs8,tsze8, node8
#ifdef VAR_MPI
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

     class default
        call tensor_status_quit("ERROR(lspdm_tensor_ulock_win_class): Type not implemented",-1)  
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_unlock_win_class
#endif

  subroutine tensor_unlock_win_type(arr,ti_idx)
     implicit none
     type(tensor) :: arr
     integer,intent(in) :: ti_idx
     integer(kind=tensor_mpi_kind) :: node
     integer(kind=tensor_long_int) :: wi_idx,dpos,didx,dwidx
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif


     call get_residence_of_tile(arr,ti_idx,node,dpos,didx,wi_idx)
     call tensor_mpi_win_unlock(node,arr%wi(wi_idx))
     arr%lock_set(wi_idx) = .false.

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_unlock_win_type

#ifdef VAR_TENSOR_CLASS
  subroutine tensor_lock_wins_class(T,locktype,assert,all_nodes,check)
     implicit none
     class(BasicTensor) :: T
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     integer(kind=tensor_mpi_kind) :: node
     integer :: i
     logical :: an,ch
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
#ifdef VAR_MPI
     !Per default this routine only locks the window on the specific nodes where
     !the tiles reside
     an = .false.
     if(present(all_nodes))an = all_nodes
     ch = .false.
     if(present(check)) ch = check

     select type(T)
     type is (TiledDistributedTensor)
        if(an)then

           if(locktype == 'e') print *,"WARNING(tensor_lock_wins): you called a &
              & lock_win on all windows on all nodees with an exclusive lock, &
              &that should not be done"

           do i=1,T%nWins
              call tensor_mpi_win_lock_all(T%Wi(i),ass=assert)
           enddo

        else
           if(ch)then
              do i=1,T%nWins
                 if( .not.T%lock_set(i) )call tensor_lock_win(T,i,locktype,assert=assert)
              enddo
           else
              do i=1,T%nWins
                 if( T%lock_set(i) ) call tensor_status_quit("ERROR(tensor_lock_wins): no lock should be set here",-1)
                 call tensor_lock_win(T,i,locktype,assert=assert)
              enddo
           endif

        endif

        T%lock_set = .true.
     end select

#endif
  end subroutine tensor_lock_wins_class
#endif

  subroutine tensor_lock_wins_type(arr,locktype,assert,all_nodes,check)
     implicit none
     type(tensor) :: arr
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     integer(kind=tensor_mpi_kind) :: node
     integer :: i
     logical :: an,ch
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
#ifdef VAR_MPI
     !Per default this routine only locks the window on the specific nodes where
     !the tiles reside
     an = .false.
     if(present(all_nodes))an = all_nodes
     ch = .false.
     if(present(check)) ch = check

     if(an)then

        if(locktype == 'e') print *,"WARNING(tensor_lock_wins): you called a &
           & lock_win on all windows on all nodees with an exclusive lock, &
           &that should not be done"

        do i=1,arr%nwins
           call tensor_mpi_win_lock_all(arr%wi(i),ass=assert)
        enddo

     else
        if(ch)then
           do i=1,arr%nwins
              if( .not.arr%lock_set(i) )call tensor_lock_win(arr,i,locktype,assert=assert)
           enddo
        else
           do i=1,arr%nwins
              if( arr%lock_set(i) ) call tensor_status_quit("ERROR(tensor_lock_wins): no lock should be set here",-1)
              call tensor_lock_win(arr,i,locktype,assert=assert)
           enddo
        endif

     endif

     arr%lock_set = .true.

#endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine tensor_lock_wins_type

  subroutine tensor_lock_local_wins_type(arr,locktype,assert)
     implicit none
     type(tensor) :: arr
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) :: node
     integer :: i,gt
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(node)

     if( alloc_in_dummy )then

        call tensor_mpi_win_lock(node,arr%wi(1),locktype,ass=assert)
        arr%lock_set(1) = .true.

     else

        do i=1,arr%nlti
           gt = arr%ti(i)%gt
           call tensor_lock_win(arr,gt,locktype,assert=assert)
        enddo

     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_lock_local_wins_type
  subroutine tensor_lock_local_wins_class(T,locktype,assert)
     implicit none
     class(BasicTensor) :: T
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     integer(kind=tensor_mpi_kind) :: node
     integer :: i,gt
#if defined(VAR_MPI) && defined(VAR_TENSOR_CLASS)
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
              call tensor_lock_win(T,gt,locktype,assert=assert)
           enddo

        endif
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_lock_local_wins_class
  subroutine tensor_unlock_local_wins_type(arr)
     implicit none
     type(tensor) :: arr
     integer(kind=tensor_mpi_kind) :: node
     integer :: i,gt
#ifdef VAR_MPI
     call tensor_get_rank(node)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     if( alloc_in_dummy )then

        call tensor_mpi_win_unlock(node,arr%wi(1))
        arr%lock_set(1) = .false.

     else

        do i=1,arr%nlti
           gt = arr%ti(i)%gt
           call tensor_unlock_win(arr,gt)
        enddo

     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_unlock_local_wins_type
  subroutine tensor_unlock_local_wins_class(T)
     implicit none
     class(BasicTensor) :: T
     integer(kind=tensor_mpi_kind) :: node
     integer :: i,gt
#if defined(VAR_MPI) && defined(VAR_TENSOR_CLASS)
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
              call tensor_unlock_win(T,gt)
           enddo

        endif
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_unlock_local_wins_class

#ifdef VAR_TENSOR_CLASS
  !\> \brief unlock all windows of a tensor 
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_unlock_wins_class(T,check,all_nodes)
     implicit none
     class(BasicTensor) :: T
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     integer(kind=tensor_mpi_kind) :: node, nnod
     integer :: dpos,didx,dwidx
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, i, node8, pos8, idx8, widx8
     logical :: ch,an

#ifdef VAR_MPI
     ch = .false.
     if(present(check))     ch = check
     an = .false.
     if(present(all_nodes)) an = all_nodes

     if(ch.and.an)call tensor_status_quit("ERROR(tensor_unlock_wins): input error, an all &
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
#endif
  end subroutine tensor_unlock_wins_class
#endif

  !\> \brief unlock all windows of a tensor 
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_unlock_wins_type(arr,check,all_nodes)
     implicit none
     type(tensor) :: arr
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     integer(kind=tensor_mpi_kind) :: node
     integer :: i,dpos,didx,dwidx
     logical :: ch,an

#ifdef VAR_MPI
     ch = .false.
     if(present(check))     ch = check
     an = .false.
     if(present(all_nodes)) an = all_nodes

     if(ch.and.an)call tensor_status_quit("ERROR(tensor_unlock_wins): input error, an all &
        &node unlock can only be requested without check, since an MPI_UNLOCK_ALL &
        &needs a preceding MPI_LOCK_ALL",-1)


     if(arr%itype/=TT_DENSE.or.arr%atype=="TDAR".or.arr%atype=="TDPD")then

        if(an)then
           !UNLOCK ALL WINDOWS ON ALL NODES
           do i=1,arr%nwins
              call tensor_mpi_win_unlock_all(arr%wi(i))
           enddo

           arr%lock_set =.false.

        else

           if(ch)then

              !UNLOCK ALL WINDOWS THAT ARE MARKED AS LOCKED
              do i=1,arr%nwins
                 if(arr%lock_set(i))then
                    call get_residence_of_tile(arr,i,node,dpos,didx,dwidx)
                    call tensor_mpi_win_unlock(node,arr%wi(i))
                    arr%lock_set(i)=.false.
                 endif
              enddo

           else

              !UNLOCK ALL WINDOWS 
              do i=1,arr%nwins
                 call get_residence_of_tile(arr,i,node,dpos,didx,dwidx)
                 call tensor_mpi_win_unlock(node,arr%wi(i))
                 arr%lock_set(i)=.false.
              enddo

           endif
        endif
     endif

#endif
  end subroutine tensor_unlock_wins_type


  subroutine pn(a,n,norm)
     implicit none
     integer,intent(in) :: n
     real(tensor_dp), intent(in) :: a(n)
     real(tensor_dp), intent(out), optional :: norm
     integer :: i
     real(tensor_dp) :: nrm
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
  end subroutine

  subroutine tensor_deallocate_dense(arr, change)
     implicit none
     type(tensor), intent(inout) :: arr
     logical, intent(in), optional :: change
     integer :: a
     logical :: change_int
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     call memory_deallocate_tensor_dense(arr)
     a = me + 1
     change_int = .true.
     if(present(change)) change_int = change

     if(associated(p_arr%a(arr%addr_p_arr(a))%elm1))then
        p_arr%a(arr%addr_p_arr(a))%elm1 => null()
     endif

     !this is a simple solution, but will not work if itype is changed to be a
     !pointer, which it should
     if(change_int)then
        arr%itype = p_arr%a(arr%addr_p_arr(a))%itype
     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine tensor_deallocate_dense


  subroutine tensor_free_pdm(arr)
     implicit none
     type(tensor) :: arr
     logical     :: parent
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     if( arr%access_type==AT_MASTER_ACCESS .and. me==root )then

     call pdm_tensor_sync(JOB_FREE_tensor_PDM,arr)

  endif

  p_arr%free_addr_on_node(arr%local_addr)=.true.
  p_arr%arrays_in_use = p_arr%arrays_in_use - 1 
  call tensor_free_basic(p_arr%a(arr%local_addr)) 
  call tensor_reset_value_defaults(p_arr%a(arr%local_addr)) 
  call tensor_nullify_pointers(arr)
#endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif
  end subroutine tensor_free_pdm


  !> \brief debugging routine to check the norms of individual tiles
  !> \author Patrick Ettenhuber
  subroutine tensor_tiled_pdm_print_ti_nrm(arr,globtinr,whichnode,nrm) 
     implicit none
     !> input array for which to check the tile
     type(tensor), intent(in) :: arr
     !> global index number of the tile
     integer, intent(in) :: globtinr
     !> optional input, return value for the destination of the tile
     integer, intent(inout), optional :: whichnode
     !> optional input, return value for the norm
     real(tensor_dp), intent(inout), optional :: nrm
     real(tensor_dp) :: norm
     integer :: i,j,loctinr
     integer(kind=tensor_standard_int) :: gtnr
     integer(kind=tensor_mpi_kind) :: dest,dpos,didx,dwidx
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

#ifdef VAR_MPI
     gtnr=globtinr
     if(arr%access_type==AT_MASTER_ACCESS.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_PRINT_TI_NRM,arr)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call tensor_mpi_bcast(gtnr,root,tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call get_residence_of_tile(arr,gtnr,dest,dpos,didx,dwidx)
     if(present(whichnode))whichnode=dest

     if(dest==me)then
        loctinr=(gtnr-1)/nnod + 1
        norm=0.0E0_tensor_dp
        do j=1,arr%ti(loctinr)%e
           norm = norm + arr%ti(loctinr)%t(j) * arr%ti(loctinr)%t(j)
        enddo

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call tensor_mpi_sendrecv(norm,tensor_work_comm,me,root)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     if(me==root.and.me/=dest)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call tensor_mpi_sendrecv(norm,tensor_work_comm,dest,root)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     !if nrm is present return the squared norm, else print the norm
     if(me==root.and.present(nrm))then
        nrm = norm
     else if(me==root)then
        write(lspdm_stdout,'("LOCAL TILE NORM ON",I3,f20.15)') dest,sqrt(norm)
     endif
#endif
  end subroutine tensor_tiled_pdm_print_ti_nrm

  function tensor_tiled_pdm_get_nrm2(arr) result(nrm)
     implicit none
     type(tensor), intent(in) :: arr
     real(tensor_dp) :: nrm
     integer :: i,j,should
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
#ifdef VAR_MPI
     if(me==root.and.arr%access_type==AT_MASTER_ACCESS) then
        call pdm_tensor_sync(JOB_GET_NRM2_TILED,arr)
     endif

     nrm=0.0E0_tensor_dp

     do i=1,arr%nlti
        do j=1,arr%ti(i)%e
           nrm = nrm + (arr%ti(i)%t(j) * arr%ti(i)%t(j))
        enddo
     enddo

     if(arr%access_type==AT_MASTER_ACCESS) call tensor_mpi_reduce(nrm,root,tensor_work_comm)
     if(arr%access_type==AT_ALL_ACCESS)    call tensor_mpi_allreduce(nrm,tensor_work_comm)

#else
     nrm = 0.0E0_tensor_dp
#endif
  end function tensor_tiled_pdm_get_nrm2

#ifdef VAR_TENSOR_CLASS
  function tensor_TiledDistributed_norm(T,x) result(nrm)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     real(tensor_dp), intent(in) :: x
     real(tensor_dp) :: nrm, send_x
     real(tensor_dp), pointer :: tile(:) 
     integer :: i,j,nl,nlti
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
#ifdef VAR_MPI
     if(me==root.and.T%mpi%access_type==AT_MASTER_ACCESS) then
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
           nrm = nrm + tile(j)**x
        enddo

     enddo
     !$omp end parallel do

     if(T%mpi%access_type==AT_MASTER_ACCESS) call tensor_mpi_reduce(nrm,root,tensor_work_comm)
     if(T%mpi%access_type==AT_ALL_ACCESS   ) call tensor_mpi_allreduce(nrm,tensor_work_comm)

     nrm = nrm**(1.0_tensor_dp/x)

#else
     nrm = 0.0E0_tensor_dp
#endif
  end function tensor_TiledDistributed_norm
#endif

  subroutine change_access_type_td(arr,totype)
     implicit none
     type(tensor),intent(inout) :: arr
     integer,intent(in) :: totype
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     if(totype/=TT_REPLICATED.and.totype/=TT_DENSE.and.totype/=TT_TILED_DIST.and.totype/=TT_TILED)then
        call tensor_status_quit("ERROR(change_access_type_td): wrong type given",-1)
     endif
     if(me==root.and.arr%access_type==AT_MASTER_ACCESS) then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_CHANGE_access_type,arr)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif
     arr%access_type=totype
#endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine change_access_type_td


#ifdef VAR_TENSOR_CLASS
  subroutine TiledDistributedTensor_scale(T,sc)
     implicit none
     type(TiledDistributedTensor) :: T
     real(tensor_dp) :: sc
#ifdef VAR_MPI
     integer     :: i
     integer(kind=tensor_mpi_kind), parameter :: root = 0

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

     do i=1,T%nlti
        call dscal(int(T%ti(i)%e),sc,T%ti(i)%t,1)
     enddo

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

#endif
  end subroutine TiledDistributedTensor_scale
#endif

  subroutine tensor_scale_td(arr,sc)
     implicit none
     type(tensor) :: arr
     real(tensor_dp) :: sc
#ifdef VAR_MPI
     integer     :: i
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me

     call tensor_get_rank(me)

     if(arr%access_type==AT_MASTER_ACCESS.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_tensor_SCALE,arr)
        call tensor_mpi_bcast(sc,root,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     do i=1,arr%nlti
        call dscal(int(arr%ti(i)%e),sc,arr%ti(i)%t,1)
     enddo

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

#endif
  end subroutine tensor_scale_td

#ifdef VAR_TENSOR_CLASS
  subroutine TiledDistributedTensor_flush_win(T,node,gtidx,local,only_owner)
     implicit none
     type(TiledDistributedTensor) :: T
     integer(kind=tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     integer :: tidx,n
     logical :: all_tiles,oo
     integer :: widx, pos, idx
     integer(kind=tensor_mpi_kind)     :: node2
     integer(kind=tensor_standard_int) :: gt
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8


     all_tiles = .not.present(gtidx)
     if(present(gtidx)) gt = gtidx

     if(present(node)) n = node

     oo = .false.
     if(present(only_owner)) oo = only_owner

#ifdef VAR_MPI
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

     print *,"WARNING(tensor_flush_win): it is not recommended to use this &
        &without mpi 3, if you have mpi 3 make sure you comile with VAR_HAVE_MPI3"

     if( all_tiles )then

        do widx = 1,T%nwins

           if(T%lock_set(widx))call tensor_unlock_win(T,widx)
           call tensor_lock_win(T,widx,'s')

        enddo

     else

        if( alloc_in_dummy ) then
           widx = 1
        else
           widx = gt
        endif

        if(T%lock_set(widx))call tensor_unlock_win(T,widx)
        call tensor_lock_win(T,widx,'s')

     endif

     !ENDIF VAR_HAVE_MPI3
#endif 

     !ENDIF VAR_MPI
#endif
  end subroutine TiledDistributedTensor_flush_win
#endif
  subroutine tensor_flush_win_type(T,node,gtidx,local,only_owner)
     implicit none
     type(tensor) :: T
     integer(kind=tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     integer :: tidx,n
     logical :: all_tiles,oo
     integer :: widx, pos, idx
     integer(kind=tensor_mpi_kind)     :: node2
     integer(kind=tensor_standard_int) :: gt


     all_tiles = .not.present(gtidx)
     if(present(gtidx)) gt = gtidx

     if(present(node)) n = node

     oo = .false.
     if(present(only_owner)) oo = only_owner

#ifdef VAR_MPI
#ifdef VAR_HAVE_MPI3
     if( oo )then

        if( all_tiles )then

           do widx = 1, T%nwins

              call tensor_mpi_win_flush(T%wi(widx),rank=node,local=local)

           enddo

        else

           call get_residence_of_tile(T,gt, node2, pos, idx, widx)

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

     print *,"WARNING(tensor_flush_win): it is not recommended to use this &
        &without mpi 3, if you have mpi 3 make sure you comile with VAR_HAVE_MPI3"

     if( all_tiles )then

        do widx = 1,T%nwins

           if(T%lock_set(widx))call tensor_unlock_win(T,widx)
           call tensor_lock_win(T,widx,'s')

        enddo

     else

        if( alloc_in_dummy ) then
           widx = 1
        else
           widx = gt
        endif

        if(T%lock_set(widx))call tensor_unlock_win(T,widx)
        call tensor_lock_win(T,widx,'s')

     endif

     !ENDIF VAR_HAVE_MPI3
#endif 

     !ENDIF VAR_MPI
#endif
  end subroutine tensor_flush_win_type
  subroutine assoc_ptr_to_buf(tilenr,arr,nbuffs,buf_pos,buf_log,ptr,bg_buf,pos,req)
     implicit none
     integer, intent(in):: tilenr,nbuffs
     type(tensor), intent(inout) :: arr
     integer, intent(inout):: buf_pos(nbuffs)
     logical, intent(inout):: buf_log(nbuffs)
     real(tensor_dp), intent(out),   pointer :: ptr(:)
     real(tensor_dp), intent(inout), pointer :: bg_buf(:,:)
     integer, intent(out) :: pos
     integer(kind=tensor_mpi_kind), intent(inout) :: req(nbuffs)
     integer :: i_search_buf
     integer(kind=tensor_long_int) :: ts
     logical :: found
     integer(kind=tensor_mpi_kind) :: mode
     integer(kind=tensor_standard_int) :: tnr
     pos = 0
     tnr = tilenr
#ifdef VAR_MPI
     mode = MPI_MODE_NOCHECK

     call find_tile_pos_in_buf(tnr,buf_pos,nbuffs,pos,found)

     if(found)then

        ptr => bg_buf(:,pos)

     else

        call find_free_pos_in_buf(buf_log,nbuffs,pos,found)

        if( .not. found)then

           call tensor_status_quit("ERROR(assoc_ptr_to_buf):tile not found in buf and no&
              & free position available to load",-1)

        endif

        if( .not. alloc_in_dummy ) call tensor_lock_win(arr,tnr,'s',assert=mode)

        call get_tile_dim(ts,arr,tnr)

        if( alloc_in_dummy )then
           call tensor_get_tile(arr,tnr,bg_buf(:,pos),ts,req=req(pos))
        else
           call tensor_get_tile(arr,tnr,bg_buf(:,pos),ts,flush_it=.true.)
        endif

        buf_pos(pos) = tnr
        buf_log(pos) = .true.
        ptr          => bg_buf(:,pos)

     endif
#endif
  end subroutine assoc_ptr_to_buf

  subroutine find_tile_pos_in_buf(tilenr,buf,nbuffs,pos,found)
     implicit none
     integer(kind=tensor_standard_int), intent(in)  :: tilenr
     integer, intent(in)  :: nbuffs
     integer, intent(in)  :: buf(nbuffs)
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i

     found = .false.
     do i=1,nbuffs
        if(buf(i)==tilenr)then
           pos   = i
           found = .true.
           exit
        endif
     enddo

  end subroutine find_tile_pos_in_buf

  subroutine tensor_async_buf_find_tile_pos_in_buf(buf,tilenr,pos,found)
     implicit none
     class(tensor_async_buffer) :: buf
     integer, intent(in)  :: tilenr
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i

     found = .false.
     do i=1,buf%n
        if(buf%i(i)==tilenr)then
           pos   = i
           found = .true.
           exit
        endif
     enddo

  end subroutine tensor_async_buf_find_tile_pos_in_buf

#ifdef VAR_TENSOR_CLASS

  subroutine tensor_async_buf_make_sure_tile_is_here(buf,T,cmidT)
     implicit none
     class(tensor_async_buffer) :: buf
     type(TiledDistributedTensor), intent(in) :: T
     integer, intent(in)      :: cmidT
     integer :: i, flushed_node, another_node,  dpos, didx, dwidx, ibufB
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
     logical :: found
     integer :: ibufT

#ifdef VAR_MPI
     call buf%find(cmidT,ibufT,found)

     if( alloc_in_dummy )then

        !call tensor_mpi_wait(reqA(ibufA))
        if( buf%f(ibufT) )then
           nnod8 = T%mpi%nnod
           offs8 = T%mpi%offset
           tsze8 = T%tsize
           gt8   = buf%i(ibufT)

           call tensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)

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

        endif

     else

        if(T%lock_set(cmidT))call tensor_unlock_win(T,cmidT)

     endif

#endif

  end subroutine tensor_async_buf_make_sure_tile_is_here
#endif

  subroutine find_free_pos_in_buf(buf,nbuffs,pos,found)
     implicit none
     integer, intent(in)  :: nbuffs
     logical, intent(in)  :: buf(nbuffs)
     logical, intent(out) :: found
     integer, intent(out) :: pos
     integer :: i

     found = .false.
     do i=1,nbuffs
        if(.not.buf(i))then
           pos   = i
           found = .true.
           exit
        endif
     enddo

  end subroutine find_free_pos_in_buf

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
     integer(kind=tensor_standard_int) :: tnr
     tnr = tilenr

     call find_tile_pos_in_buf(tnr,buf,nbuffs,pos_int,found) 

     NewN = ( .not. found )

     if(present(pos)) pos = pos_int

     if(present(set_needed))then
        if( found ) set_needed(pos_int) = .true.
     endif

  end subroutine check_if_new_instance_needed

  subroutine tensor_barrier(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef VAR_MPI
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
     if(me==root.and.call_slaves) then
        call pdm_tensor_sync(JOB_BARRIER)
     endif

     call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_barrier

#ifdef VAR_MPI

#ifdef VAR_TENSOR_CLASS
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled replicated tensors
  subroutine tensor_minit_tiled_replicated_type_p(T,dims,mode,tdim,bg)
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
     bg_int = .false.
     if(present(bg))bg_int = bg
     tdim_present = present(tdim)

     call pdm_tensor_sync_jobonly(JOB_INIT_TENSOR_TILED)

     call tensor_buffer(mode,root=0_tensor_mpi_kind,comm=tensor_work_comm)
     call tensor_buffer(dims,mode)
     call tensor_buffer(bg_int)
     call tensor_buffer(tdim_present, finalize=.not.tdim_present)
     if(tdim_present)then
        call tensor_buffer(tdim, mode, finalize=.true.)
     endif
     
     call tensor_ainit_tiled_replicated_type_p(T,dims,mode,at=int(AT_MASTER_ACCESS),tdim=tdim,bg=bg_int)

  end subroutine tensor_minit_tiled_replicated_type_p

  subroutine tensor_ainit_tiled_replicated_type_p(T,dims,mode,at,tdim,bg)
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
     integer(kind=tensor_mpi_kind) :: me
     logical :: master

     call tensor_get_rank(me, master)

     access_type=AT_ALL_ACCESS
     if(present(at)) access_type = at

     if(associated(T))then
        call tensor_status_quit("ERROR(tensor_ainit_tiled_replicated_type): tensor is already initialized",83,rank=int(me))
     endif

     !Find a free position in the persisitent array.
     p_arr%curr_addr_on_node   = get_free_address(.true.)
     addr                      = p_arr%curr_addr_on_node
     p_arr%arrays_in_use       = p_arr%arrays_in_use + 1

     ! allocate and init the tensor
     allocate(p_arr%b(addr)%p, source = Temp)
     !This call is a workaround for an incomprehensible compiler bug, in principle there should not be a call!!
     call tensor_ainit_tiled_replicated_type_pp(p_arr%b(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg)

     if(access_type == AT_ALL_ACCESS)                 T => p_arr%b(addr)%p
     if(access_type == AT_MASTER_ACCESS .and. master) T => p_arr%b(addr)%p

     contains
        subroutine tensor_ainit_tiled_replicated_type_pp(T,dims,mode,at,addr,tdim,bg,fo)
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
           select type(T)
           class is(TiledReplicatedTensor)
              call TiledReplicatedTensor_init_all(T,dims,mode,at,addr,tdim=tdim,bg=bg)
           class default
              call tensor_status_quit("ERROR(tensor_ainit_tiled_replicated_type): wrong class",83)
           end select
        end subroutine tensor_ainit_tiled_replicated_type_pp
  end subroutine tensor_ainit_tiled_replicated_type_p

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled distributed tensors
  subroutine tensor_minit_tiled_distributed_type_p(T,dims,mode,tdim,bg,fo)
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
     bg_int = .false.
     fo_int = -1
     if(present(bg))bg_int = bg
     if(present(fo))fo_int = fo
     tdim_present = present(tdim)

     call pdm_tensor_sync_jobonly(JOB_INIT_TENSOR_TILED)

     call tensor_buffer(mode,root=0_tensor_mpi_kind,comm=tensor_work_comm)
     call tensor_buffer(dims,mode)
     call tensor_buffer(bg_int)
     call tensor_buffer(fo_int)
     call tensor_buffer(tdim_present, finalize=.not.tdim_present)
     if(tdim_present)then
        call tensor_buffer(tdim, mode, finalize=.true.)
     endif
     
     call tensor_ainit_tiled_distributed_type_p(T,dims,mode,at=int(AT_MASTER_ACCESS),tdim=tdim,bg=bg_int,fo=fo_int)

  end subroutine tensor_minit_tiled_distributed_type_p

  subroutine tensor_ainit_tiled_distributed_type_p(T,dims,mode,at,tdim,bg,fo)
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
     integer(kind=tensor_mpi_kind) :: me
     logical :: master

     fo_int = -1
     if(present(fo))fo_int = fo

     call tensor_get_rank(me, master)

     access_type=AT_ALL_ACCESS
     if(present(at)) access_type = at

     if(associated(T))then
        call tensor_status_quit("ERROR(tensor_ainit_tiled_distributed_type): tensor is already initialized",83,rank=int(me))
     endif

     !Find a free position in the persisitent array.
     p_arr%curr_addr_on_node   = get_free_address(.true.)
     addr                      = p_arr%curr_addr_on_node
     p_arr%arrays_in_use       = p_arr%arrays_in_use + 1

     ! allocate and init the tensor
     allocate(p_arr%b(addr)%p, source = Temp)
     !This call is a workaround for an incomprehensible compiler bug, in principle there should not be a call!!
     if(fo_int<0)then
        call tensor_ainit_tiled_distributed_type_pp(p_arr%b(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg)
     else
        call tensor_ainit_tiled_distributed_type_pp(p_arr%b(addr)%p,dims,mode,at,addr,tdim=tdim,bg=bg,fo=fo_int)
     endif

     if(access_type == AT_ALL_ACCESS)                 T => p_arr%b(addr)%p
     if(access_type == AT_MASTER_ACCESS .and. master) T => p_arr%b(addr)%p

     contains
        subroutine tensor_ainit_tiled_distributed_type_pp(T,dims,mode,at,addr,tdim,bg,fo)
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
           select type(T)
           class is(TiledDistributedTensor)
              call TiledDistributedTensor_init_all(T,dims,mode,at,addr,tdim=tdim,bg=bg,fo=fo)
           class default
              call tensor_status_quit("ERROR(tensor_ainit_tiled_distributed_type): wrong class",83)
           end select
        end subroutine tensor_ainit_tiled_distributed_type_pp
  end subroutine tensor_ainit_tiled_distributed_type_p

  subroutine  BasicTensor_switch_access(self)
    implicit none
    !> intput\output tensor
    class(BasicTensor), pointer :: self
    integer(kind=tensor_mpi_kind), parameter :: root = 0
    integer(kind=tensor_mpi_kind) :: me,nnod
    logical :: master
    integer(kind=tensor_standard_int), pointer :: addr(:)
    class(BasicWorkingTypeTensor), pointer :: tmp1 => null()

    call tensor_get_rank(me,master)
    call tensor_get_size(nnod)

    call tensor_alloc_mem(addr,nnod)

    if(master)then

       select type(self)
       class is (TiledDistributedTensor)

          !On master switch from master to all access
          if(self%mpi%access_type == AT_MASTER_ACCESS)then

             if( tensor_buffer_is_init() ) then
                call tensor_buffer( self%mpi%addr, nnod )
             else
                call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
             endif

             self%mpi%access_type = AT_ALL_ACCESS

          !On master switch from all access to master access
          else if(self%mpi%access_type == AT_ALL_ACCESS)then

             self%mpi%access_type = AT_MASTER_ACCESS

          else
             call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong access type",373)
          endif

       class is (DenseReplicatedTensor)

          !On master switch from master to all access
          if(self%mpi%access_type == AT_MASTER_ACCESS)then

             if( tensor_buffer_is_init() ) then
                call tensor_buffer( self%mpi%addr, nnod )
             else
                call tensor_mpi_bcast( self%mpi%addr, nnod, root, tensor_work_comm)
             endif

             self%mpi%access_type = AT_ALL_ACCESS

          !On master switch from all access to master access
          else if(self%mpi%access_type == AT_ALL_ACCESS)then

             self%mpi%access_type = AT_MASTER_ACCESS

          else
             call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong access type",373)
          endif

       class default
          call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong tensor class",4884)
       end select

    else

       if(.not.associated(self))then

          !On slave switch from master to all access
          if( tensor_buffer_is_init() ) then
             call tensor_buffer( addr, nnod )
          else
             call tensor_mpi_bcast( addr, nnod, root, tensor_work_comm)
          endif

          self => p_arr%b(addr(me+1))%p

          select type(self)
          class is (TiledDistributedTensor)
             self%mpi%access_type = AT_ALL_ACCESS
          class default
             call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong tensor class",4885)
          end select

       else

          !On slave switch from all access to master access
          select type(self)
          class is (TiledDistributedTensor)
             self%mpi%access_type = AT_MASTER_ACCESS
          type is (DenseReplicatedTensor)
             self%mpi%access_type = AT_MASTER_ACCESS
          class default
             call tensor_status_quit("ERROR(BasicTensor_switch_access): wrong tensor class",4886)
          end select
          self => null()
       endif

    endif

    call tensor_free_mem(addr)

  end subroutine  BasicTensor_switch_access

  subroutine  BasicTensor_identify(self)
    implicit none
    !> intput\output tensor
    class(BasicTensor), pointer :: self
    integer(kind=tensor_mpi_kind), parameter :: root = 0
    integer(kind=tensor_mpi_kind) :: me,nnod
    logical :: master
    integer(kind=tensor_standard_int), pointer :: addr(:)
    class(BasicWorkingTypeTensor), pointer :: tmp1 => null()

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

       class default
          call tensor_status_quit("ERROR(BasicTensor_identify): wrong tensor class",4884)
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
          self => p_arr%b(addr(me+1))%p

       else

          call tensor_status_quit("ERROR(BasicTensor_identify): tensor already associated on slaves",4886)

       endif

       call tensor_free_mem(addr)

    endif


  end subroutine  BasicTensor_identify
  function call_slaves(T,ignore) result(cs)
     implicit none
     logical :: cs
     class(BasicTensor) :: T
     logical, intent(in), optional :: ignore
     integer(kind=tensor_mpi_kind) :: me, nn
     logical :: master, ign

     ign = .false.
     if(present(ignore)) ign=ignore

     call tensor_get_rank(me,master)
     call tensor_get_size(nn)

     if(master .and. nn>1)then
        select type(T)
        type is (TiledDistributedTensor)
           cs = (T%mpi%access_type==AT_MASTER_ACCESS)
        class default
           if(ign)then
              cs =.false.
           else
              call tensor_status_quit("ERROR(call slaves): tensor type not implemented. This error can be ignored",84)
           endif
        end select
     else
        cs =.false.
     endif

  end function call_slaves
#endif
#endif

  subroutine tensor_async_buffer_initialize(buf,n)
     implicit none
     class(tensor_async_buffer) :: buf
     integer, intent(in)        :: n

     buf%n = n
     call tensor_alloc_mem(buf%i,n)
     call tensor_alloc_mem(buf%l,n)
     call tensor_alloc_mem(buf%f,n)

     buf%i = -1
     buf%l = .false.

  end subroutine tensor_async_buffer_initialize

  subroutine tensor_async_buffer_check_no_l(buf)
     implicit none
     class(tensor_async_buffer) :: buf

     if( any(buf%l) ) call tensor_status_quit("ERROR(tensor_async_buffer_check_no_l): .true. found",-1)

  end subroutine tensor_async_buffer_check_no_l

  subroutine tensor_async_buffer_free(buf)
     implicit none
     class(tensor_async_buffer) :: buf

     buf%n = 0
     call tensor_free_mem(buf%i)
     call tensor_free_mem(buf%l)
     call tensor_free_mem(buf%f)

  end subroutine tensor_async_buffer_free

#ifdef VAR_TENSOR_CLASS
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

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

#ifdef VAR_MPI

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

              call tensor_get_tile(B,cmidB,bbuf(:,ibufB),nelmsTA)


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
#endif
  end subroutine fill_buffer_for_blas1_like
#endif

#endif
  subroutine cp_tileddata2fort(arr,fort,nelms,pdm,order)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, intent(in) :: pdm
     integer, intent(in), optional :: order(arr%mode)
     integer :: i,j,k,minimode(arr%mode),o(arr%mode), mode
     integer :: glbmodeidx(arr%mode),glbidx,nelintile,tdim(arr%mode),fullfortdim(arr%mode)
     real(tensor_dp), pointer :: tmp(:)

     tdim = arr%tdim
     mode = arr%mode


     if(nelms/=arr%nelms)call tensor_status_quit("ERROR(cp_tileddate2fort):array&
        &dimensions are not the same",lspdm_stdout)
     if(pdm)then
        call tensor_alloc_mem(tmp,arr%tsize)
     endif
     do i=1,arr%mode
        o(i)=i
     enddo
     if(present(order))o=order

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     do i=1,arr%ntiles
        !call get_midx(i,tmdidx,arr%ntpm,arr%mode)
        call get_tile_dim(nelintile,arr,i)
        if(pdm)then
#ifdef VAR_MPI
           call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp,nelintile)
#endif
        else
           tmp => arr%ti(i)%t
        endif
        call tile_in_fort(1.0E0_tensor_dp,tmp,i,tdim,0.0E0_tensor_dp,fort,fullfortdim,mode,o)
     enddo

     if(pdm)then
        call tensor_free_mem(tmp)
     else
        nullify(tmp)
     endif
  end subroutine cp_tileddata2fort

#ifdef VAR_TENSOR_CLASS
  subroutine TiledTensor_cp_data2fort(arr,fort,nelms,order)
     implicit none
     class(TiledTensor),intent(in) :: arr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     integer, intent(in), optional :: order(arr%mode)
     integer :: i,j,k,minimode(arr%mode),o(arr%mode), mode
     integer :: glbmodeidx(arr%mode),glbidx,nelintile,tdim(arr%mode),fullfortdim(arr%mode)
     real(tensor_dp), pointer :: tmp(:)

     tdim = arr%tdim
     mode = arr%mode


     if(nelms/=arr%nelms)call tensor_status_quit("ERROR(cp_tileddate2fort):array&
        &dimensions are not the same",lspdm_stdout)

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
           call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp,nelintile)
#endif
        class default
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

  end subroutine TiledTensor_cp_data2fort
#endif

  !> \brief routine to get a free address in the persisten array
  !> \autor Patrick Ettenhuber
  function get_free_address(occ_addr) result(addr)
     implicit none
     !> retrurn value with the address
     integer :: addr
     !> logical which tells the routine to set the value of the found address to occupied
     logical, intent(in) :: occ_addr
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     if(p_arr%arrays_in_use==n_arrays)then
        call tensor_status_quit("ERROR(get_free_address):max number of arrays in p_arr allocated, change&
           & the parameter n_arrays in lsutil/lspdm_tensor_operations.F90 and recompile",-1)
     endif

     do addr=1,p_arr%arrays_in_use+1
        if(p_arr%free_addr_on_node(addr))then
           if(occ_addr)p_arr%free_addr_on_node(addr) = .false.
           return
        endif
     enddo

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end function get_free_address

  !> \author Patrick Ettenhuber
  !> \date September 2012
  !> \brief initialized a distributed tiled array
  subroutine tensor_init_tiled(arr,dims,nmodes,at,it,pdm,bg,tdims,ps_d,force_offset)
     implicit none
     type(tensor),intent(inout) :: arr
     integer,intent(in) :: nmodes,dims(nmodes)
     character(4) :: at
     integer(kind=tensor_standard_int) :: it
     integer(kind=tensor_standard_int) :: pdm
     logical, intent(in) :: bg
     integer,optional :: tdims(nmodes)
     logical, optional :: ps_d
     integer,intent(in), optional :: force_offset
     integer(kind=tensor_long_int) :: i,j
     integer ::addr,pdmt,k,div
     integer(kind=tensor_standard_int) :: dflt(nmodes)
     integer :: cdims
     integer, pointer :: lg_buf(:)
     logical :: master,defdims, pseudo_dense
     integer :: infobuf(2),fo
     logical,parameter :: zeros_in_tiles=.false.
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me, master)
     call tensor_get_size(nnod)

     pseudo_dense = .false.
     if(present(ps_d))pseudo_dense=ps_d

     fo = -1
     if(present(force_offset))then
        fo = force_offset
     endif

     !allocate all tiled arrays in p_arr, get free
     p_arr%curr_addr_on_node   = get_free_address(.true.)
     addr                      = p_arr%curr_addr_on_node
     p_arr%arrays_in_use       = p_arr%arrays_in_use + 1
     p_arr%a(addr)%local_addr  = addr
     p_arr%a(addr)%initialized = .true.
     p_arr%a(addr)%bg_alloc    = bg
#ifdef VAR_MPI
     p_arr%a(addr)%nnod        = nnod
     p_arr%a(addr)%comm        = tensor_work_comm
#else
     !set to invalid, since not used here
     p_arr%a(addr)%nnod        = -1
     p_arr%a(addr)%comm        = -1
#endif

     allocate( p_arr%a(addr)%access_type )
     p_arr%a(addr)%access_type = pdm

     !INITIALIZE TILE STRUCTURE, if master from basics, if slave most is already
     !there
     defdims = .false.
     p_arr%a(addr)%zeros = zeros_in_tiles

     !SET MODE
     p_arr%a(addr)%mode = nmodes

     !SET DIMS
     call tensor_set_dims(p_arr%a(addr),dims,nmodes)

     if(present(tdims))then
        dflt=tdims
     else
        defdims=.true.
        !insert a routine for estimation of ts according to mem here
     endif

     !check if invalid numbers occur and fall back to default if so
     if(.not.defdims.and.present(tdims))then
        do i=1,nmodes
           if(dflt(i)<=0)then
              call tensor_status_quit("ERROR(tensor_init_tiled): invalid tile request, one of the dimensions is <= 0",33)
           endif
        enddo
     endif

     !if needed, get default batch sizes, which are chosen such, that the best
     !distribution in terms of transfer speed and even distribution occur 
     !-> lots of consecutive !elements, big tiles, enough tiles
     if(defdims)then
        call tensor_default_batches(dims,nmodes,dflt,div)
     endif
     call tensor_set_tdims(p_arr%a(addr),dflt,int(p_arr%a(addr)%mode))
     if (master) then 
        p_arr%a(addr)%itype=it
        p_arr%a(addr)%atype=at
     end if    

     !divide A into tiles, according to dimensions
     !begin with counting the number of tiles needed in each mode
     dflt=0
     p_arr%a(addr)%nelms=1
     dflt = get_ntpm(int(p_arr%a(addr)%dims),int(p_arr%a(addr)%tdim),int(p_arr%a(addr)%mode))
     do i=1,p_arr%a(addr)%mode
        p_arr%a(addr)%nelms = p_arr%a(addr)%nelms * p_arr%a(addr)%dims(i)
     enddo
     call tensor_set_ntpm(p_arr%a(addr),dflt,int(p_arr%a(addr)%mode))
     !count the total number of tiles for the array and allocate in structure
     !calculate tilesize

     p_arr%a(addr)%ntiles = 1
     p_arr%a(addr)%tsize  = 1
     do i=1,p_arr%a(addr)%mode
        p_arr%a(addr)%ntiles = p_arr%a(addr)%ntiles * p_arr%a(addr)%ntpm(i)
        p_arr%a(addr)%tsize  = p_arr%a(addr)%tsize  * min(p_arr%a(addr)%tdim(i),p_arr%a(addr)%dims(i))
     enddo

     !Adapt background buffer
     if( gm_buf%init) call lspdm_reinit_global_buffer(2*long1*p_arr%a(addr)%tsize)

     !In the initialization the addess has to be set, since pdm_tensor_sync
     !depends on the  adresses, but setting them correctly is done later
     call tensor_alloc_mem(lg_buf,2*nnod)
     lg_buf = 0

     !if master init only master has to get addresses
     if(master .and. p_arr%a(addr)%access_type==AT_MASTER_ACCESS)then
        call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)
#ifdef VAR_MPI
        call pdm_tensor_sync(JOB_INIT_TENSOR_TILED,p_arr%a(addr))
#endif
     endif

#ifdef VAR_MPI
     call tensor_buffer(p_arr%a(addr)%itype,&
        & init_size = tensor_int + tensor_standard_int + len(p_arr%a(addr)%atype)*tensor_char_size + tensor_log,&
        & root = root, comm = tensor_work_comm)
     call tensor_buffer( fo )
     call tensor_buffer( p_arr%a(addr)%atype )
     call tensor_buffer( p_arr%a(addr)%bg_alloc, finalize=.true. )
#endif

     !if AT_ALL_ACCESS only all have to know the addresses
     if(p_arr%a(addr)%access_type==AT_ALL_ACCESS)call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)

     if(fo==-1)then
        call get_distribution_info(p_arr%a(addr))
     else
        call get_distribution_info(p_arr%a(addr),force_offset = fo)
     endif

#ifdef VAR_MPI
     lg_buf(me+1)=addr 
     lg_buf(nnod+me+1)=p_arr%a(addr)%offset
     call tensor_mpi_allreduce(lg_buf,2*nnod,tensor_work_comm)

     call tensor_set_addr(p_arr%a(addr),lg_buf,nnod)

     do i=1,nnod
        if(lg_buf(nnod+i)/=p_arr%a(addr)%offset)then
           print * ,me,"found",lg_buf(nnod+i),p_arr%a(addr)%offset,i,fo
           call tensor_status_quit("ERROR(tensor_init_tiled):offset &
              &is not the same on all nodes",lspdm_stdout)
        endif
     enddo
#endif
     call tensor_free_mem(lg_buf)

     call tensor_init_lock_set(p_arr%a(addr))
     call memory_allocate_tiles(p_arr%a(addr),p_arr%a(addr)%bg_alloc)

     if(pseudo_dense .and. (master.or.p_arr%a(addr)%access_type==AT_ALL_ACCESS))then
        call memory_allocate_tensor_dense(p_arr%a(addr),p_arr%a(addr)%bg_alloc)
     endif

     arr = p_arr%a(addr)

     !if(lspdm_use_comm_proc)call tensor_free_mem(pc_buf)
  end subroutine tensor_init_tiled

  subroutine get_distribution_info(arr,force_offset)
     implicit none
     type(tensor),intent(inout) :: arr
     integer, intent(in), optional :: force_offset
     integer :: i,ntiles2dis
     logical :: parent
     integer(kind=tensor_mpi_kind) :: me,nnod,pc_me,pc_nnod,buf(2)
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter :: root = 0
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     if(arr%access_type==AT_NO_PDM_ACCESS)then

        arr%offset       = 0
        p_arr%new_offset = 0
        arr%nlti         = arr%ntiles

     else

        select case(arr%itype)
        case(TT_TILED, TT_TILED_REPL)

           arr%offset       = 0
           p_arr%new_offset = 0
           arr%nlti         = arr%ntiles

        case(TT_TILED_DIST)

           if(present(force_offset))then
              arr%offset       = force_offset
           else
              arr%offset       = p_arr%new_offset
              p_arr%new_offset = mod(p_arr%new_offset+arr%ntiles,nnod)
           endif

           arr%nlti         = arr%ntiles/nnod

           if(mod(arr%ntiles,nnod)>mod(me+nnod-arr%offset,nnod))then
              arr%nlti=arr%nlti+1
           endif

        case default
           call tensor_status_quit("ERROR(get_distribution_info): unknown array%itype",-1)
        end select

     end if
#endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine get_distribution_info

#ifdef VAR_TENSOR_CLASS
  subroutine BasicTensor_scale(T,sc)
     implicit none
     class(BasicTensor) :: T
     real(tensor_dp)    :: sc
#ifdef VAR_MPI
     integer     :: i,ntiles
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me
#endif


#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

#ifdef VAR_MPI
     if(call_slaves(T,ignore=.true.))then
        call pdm_tensor_sync(JOB_TENSOR_SCALE,T)
        call tensor_mpi_bcast(sc,root,tensor_work_comm)
     endif
#endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     select type(T)
     class is (DenseTensor)
        call dscal(int(T%nelms),sc,T%p,1)

#ifdef VAR_MPI
     type is (TiledReplicatedTensor)
        do i=1,T%ntiles
           call dscal(int(T%ti(i)%e),sc,T%ti(i)%t,1)
        enddo

     type is (TiledDistributedTensor)
        do i=1,T%nlti
           call dscal(int(T%ti(i)%e),sc,T%ti(i)%t,1)
        enddo

#endif
     class default
        call tensor_status_quit("ERROR(BasicTensor_scale): Type not yet implemented",lspdm_stdout)
     end select

#ifdef VAR_MPI
     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine BasicTensor_scale
#endif

  subroutine cp_data2tiled_lowmem(arr,A,dims,mode)
     implicit none
     type(tensor),intent(inout) :: arr
     real(tensor_dp),intent(in) :: A(*)
     integer,intent(in) :: mode, dims(mode)
     integer :: fib,lt,ce,j,step,mod_step,iter,nccblocks,st
     integer(kind=tensor_mpi_kind) :: dest, assert,ierr, act_step
     integer :: loc_ti,i,nelms,fe_in_block
     integer, pointer :: elm_in_tile(:),in_tile_mode(:),orig_addr(:),remote_td(:)
     integer(kind=tensor_long_int) :: widx, comp_ti, comp_el, dpos,didx,dwidx
     logical :: pdm
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: nnod
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     pdm=(arr%itype==TT_TILED_DIST)

     !TRY TO INCLUDE MPI_PUT FOR THAT OPERATION,SO MAYBE MASTER_SLAVE DEPENDENCE
     !IN THIS ROUTINE IS GONE

     !begin with sanity checks
     if(arr%mode/=mode)then
        print *,"ERROR(cp_data2tiled_lowmem):mode of array does not match mode of tiled_array"
        stop 1
     endif
     do i=1,mode
        if(arr%dims(i)/=dims(i))then
           print *,"ERROR(cp_data2tiled_lowmem):dims in input do not match dims of tiled_array"
           stop 1
        endif
     enddo
     ! corresponding elements
     call tensor_alloc_mem(elm_in_tile,arr%mode)
     call tensor_alloc_mem(in_tile_mode,arr%mode)
     call tensor_alloc_mem(orig_addr,arr%mode)
     call tensor_alloc_mem(remote_td,arr%mode)

     !find consecutive elements in both full and tiled matrix according to tile
     !dimensions --> determines largest memory blocks that can be transferred in
     !one go --> step
     step=arr%tdim(1)
     do i=1,arr%mode
        if(arr%tdim(i)==arr%dims(i).and.i<arr%mode)then
           step=step*arr%tdim(i+1)
        else
           exit
        endif
     enddo
     !determine the truncated block size --> mod_step is first the number of
     !elements in dimensions 1..i, this is used to determine the number of
     !iterations needed with the determined step size, and the mod gives the
     !remainder 
     mod_step=1
     do j=1,i
        mod_step = mod_step * arr%dims(j)
     enddo
     ! determine how many blocks, including truncated blocks fit into the
     ! (eventually comnbined) dimensions of the full matrix for if none
     ! of the following modes are considered
     iter = mod_step/step 
     mod_step = mod(mod_step,step)
     if(mod_step>0)iter=iter+1
     if(mod_step==0)mod_step=step
     ! determine how many consecutive blocks are in the full matrix, i.e.
     ! multiplying iter=number of blocks in the (combined) dimension by the
     ! number of elements in the non-consecutive modes of the array
     nccblocks = iter
     do j=i+1,arr%mode
        nccblocks = nccblocks * arr%dims(j)
     enddo
     !print *,step,mod_step,iter,nccblocks,arr%nelms

     fe_in_block=1
     do i=1,nccblocks
        if(mod(i,iter)>0) act_step=step
        if(mod(i,iter)==0)act_step=mod_step
        ! get the position for the tile of the first element in the block, the previous
        ! treatment ensures that all the following act_step elements are
        ! consecutive in the same tile
        call get_midx(fe_in_block,orig_addr,arr%dims,arr%mode)

        do j=1,arr%mode
           in_tile_mode(j)=(orig_addr(j)-1)/arr%tdim(j) + 1
        enddo
        comp_ti=get_cidx(in_tile_mode,arr%ntpm,arr%mode)

        !check where the current tile resides and jump the following steps if not
        !master where the full matrix resides or the destination slave
        !dest = mod(comp_ti-1+arr%offset,nnod) 
        if(pdm)call get_residence_of_tile(arr,comp_ti,dest,dpos,didx,dwidx) 

        !get the dimensions of the remote tile
        call get_tile_dim(remote_td,arr,comp_ti)

        !now get position of the first element of the batch in the current tile
        do j=1,arr%mode
           elm_in_tile(j) = mod(orig_addr(j)-1,arr%tdim(j)) + 1
        enddo

        !get the one index element number for the remote tile
        comp_el=get_cidx(elm_in_tile,remote_td,arr%mode)

        !copy data to the identified places
        if(pdm)then
           if( alloc_in_dummy ) then
              widx = 1
           else
              widx = comp_ti
           endif
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           call tensor_mpi_win_lock(dest,arr%wi(comp_ti),'e')
           call tensor_mpi_put(A(fe_in_block:fe_in_block+act_step-1),act_step,comp_el,dest,arr%wi(widx))
           call tensor_mpi_win_unlock(dest,arr%wi(comp_ti))
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
#endif
        else
           call dcopy(act_step,A(fe_in_block),1,arr%ti(comp_ti)%t(comp_el),1)
        endif
        fe_in_block=fe_in_block + act_step
     enddo
     call tensor_free_mem(remote_td)
     call tensor_free_mem(elm_in_tile)
     call tensor_free_mem(in_tile_mode)
     call tensor_free_mem(orig_addr)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine cp_data2tiled_lowmem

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
     integer(kind=tensor_standard_int) :: tdim(nmodes)
     integer :: i,j
     integer(kind=tensor_mpi_kind) :: nlocalnodes
     integer :: cdims
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nlocalnodes)

     tdim = DEFAULT_TDIM

  end subroutine tensor_default_batches

#ifdef VAR_TENSOR_CLASS
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief freeing routine for the hierarchical tensor type rather than the monolithic type
  subroutine  tensor_free_tf_p(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T

    if(.not.associated(T))then
       call tensor_status_quit("ERROR(tensor_free_tf): tensor is not initialized",84)
    endif
        
#ifdef VAR_MPI
    if(call_slaves(T,ignore=.true.)) call pdm_tensor_sync(JOB_FREE_TENSOR_PDM,T)
#endif

    ! This is a workaround for the pgi compiler, otherwise we would just call T%free()
    call tensor_free_all(T)

    deallocate(T)
    T => null()

  end subroutine tensor_free_tf_p

  subroutine tensor_free_all(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T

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
       call DenseTensor_free_all(T)
    type is(TiledReplicatedTensor)
       call TiledReplicatedTensor_free_all(T)
    type is(TiledDistributedTensor)
       call TiledDistributedTensor_free_all(T)
#endif
    class default
       call tensor_status_quit("ERROR(tensor_free_all): type not implemented",84)
    end select
  end subroutine tensor_free_all
#endif

  subroutine lspdm_get_combined_SingleDouble_amplitudes(t1,t2,u)
     implicit none
     !> Singles amplitudes t1(a,i)
     type(tensor),intent(in) :: t1
     !> Doubles amplitudes t2(a,i,b,j)
     type(tensor),intent(in) :: t2
     !> Combined single+double amplitudes
     type(tensor),intent(inout) :: u
     integer :: i,j,a,b,nocc,nvirt,da,db,di,dj,gtnr,lt,nelt
     integer :: o(4)
     real(tensor_dp), pointer :: tt(:,:,:,:), ut(:,:,:,:)
     real(tensor_dp), pointer :: ttile(:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod

     call tensor_get_rank(me)

#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     if( t2%access_type == AT_MASTER_ACCESS .and. me == root)then
        if(t1%itype == TT_REPLICATED.or.t1%itype==TT_TILED_DIST)then
           call pdm_tensor_sync(JOB_GET_COMBINEDT1T2_1,t1,t2,u)
        else if(t1%itype == TT_DENSE)then
           call pdm_tensor_sync(JOB_GET_COMBINEDT1T2_2,t2,u)
           call tensor_buffer(t1%dims,2,root=root,comm=tensor_work_comm)
           call tensor_buffer(t1%elm1,t1%nelms,finalize=.true.)
        else
           call tensor_status_quit("ERROR(lspdm_get_combined_SingleDouble_amplitudes):no valid t1%itype",-1)
        endif
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     select case(t1%itype)
     case(TT_DENSE,TT_REPLICATED)

        call tensor_alloc_mem(ttile,u%tsize)

        do lt = 1, u%nlti

           gtnr = u%ti(lt)%gt

           nelt = u%ti(lt)%e

           call get_midx(gtnr,o,u%ntpm,u%mode)

           !This is just a copy since we enforced u to have the same
           !distribution as t, but for the sake of generality we use the MPI_GET
           !to perform the copy. For now, prefetching is not necessary
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           call tensor_get_tile(t2,int(gtnr,kind=tensor_standard_int),ttile,nelt)
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif

           !Facilitate access
#ifdef VAR_PTR_RESHAPE
           ut(1:u%ti(lt)%d(1),1:u%ti(lt)%d(2),1:u%ti(lt)%d(3),1:u%ti(lt)%d(4)) => u%ti(lt)%t
           tt(1:u%ti(lt)%d(1),1:u%ti(lt)%d(2),1:u%ti(lt)%d(3),1:u%ti(lt)%d(4)) => ttile
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
           call c_f_pointer( c_loc(u%ti(lt)%t(1)), ut, u%ti(lt)%d )
           call c_f_pointer( c_loc(ttile(1)),      tt, u%ti(lt)%d )
#else
           call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

           !get offset for tile counting
           do j=1,u%mode
              o(j)=(o(j)-1)*u%tdim(j)
           enddo

           da = u%ti(lt)%d(1)
           di = u%ti(lt)%d(2)
           db = u%ti(lt)%d(3)
           dj = u%ti(lt)%d(4)

           do j=1,dj
              do b=1,db
                 do i=1,di
                    do a=1,da
                       ut(a,i,b,j) = tt(a,i,b,j) + t1%elm2(o(1)+a,o(2)+i) * t1%elm2(o(3)+b,o(4)+j)
                    end do
                 end do
              end do
           end do


           ut => null()
           tt => null()
        enddo

        call tensor_free_mem(ttile)

     case default
        call tensor_status_quit("ERROR(lspdm_get_combined_SingleDouble_amplitudes): not yet&
           & implemented for tiled t1, but it should be simple :)",-1)
     end select

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_IDLE )
#endif
     call tensor_mpi_barrier(tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif

  end subroutine lspdm_get_combined_SingleDouble_amplitudes
end module tensor_pdm_operations_module
