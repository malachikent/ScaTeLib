!> @file
!> This is the file where all higher order pdm operations should go, especially,
!everything that has to do with arrays, allocating, feeing and so on, the one
!sided wrappers should go to lspdm_base_module
!> \author Patrick Ettenhuber
!> \date April 2013
module tensor_pdm_operations_advanced_module
  use,intrinsic :: iso_c_binding,only:c_f_pointer,c_loc

  use get_idx_mod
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

  use tensor_get_tile_module
  use tensor_put_tile_module
  use tensor_acc_tile_module

  use tensor_pdm_operations_simple_module
#ifdef VAR_TENSOR_CLASS
  use tensor_TiledTensor_type_module
#endif
  use tensor_type_def_module
  use tensor_error_handler

  use tensor_WorkingType_module

  public :: tensor_lock_win
  public :: tensor_lock_wins
  public :: tensor_unlock_wins
  public :: tensor_flush_win
  public :: tensor_unlock_win
  public :: tensor_lock_local_wins
  public :: tensor_unlock_local_wins
  public :: put_acc_tile_t
  public :: tensor_ddot_par
  public :: tensor_add_par
  public :: tensor_dmul_normal_par
  public :: tensor_hmul_par
  public :: hmulsub
  public :: tensor_cp_tiled
  public :: tensor_zero_tiled_dist
  public :: tensor_rand_tiled_dist
  public :: tensor_init_replicated
  public :: tensor_print_norm_repl
  public :: tensor_sync_replicated
  public :: lspdm_tensor_contract_simple
  public :: make_sure_tile_is_here
  public :: fill_buffer_for_tensor_contract_simple
  public :: tensor_scatter
  public :: tensor_gather
  public :: tensor_deallocate_dense
  public :: tensor_free_pdm
  public :: tensor_tiled_pdm_print_ti_nrm
  public :: tensor_tiled_pdm_get_nrm2
  public :: change_access_type_td
  public :: tensor_scale_td
  public :: cp_tileddata2fort
  public :: tensor_init_tiled
  public :: get_distribution_info
  public :: cp_data2tiled_lowmem
  public :: assoc_ptr_to_buf
  public :: tensor_fetch_cols
  public :: tensor_set_label
  private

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
        integer(tensor_long_int),intent(in) :: globtilenr
        integer(tensor_long_int),intent(in) :: nelms
        real(tensor_dp),intent(inout) :: fort(nelms)
        logical, optional, intent(in) :: flush_it
        integer(tensor_mpi_kind),intent(inout), optional :: req
     end subroutine put_acc_tile_t
  end interface
#endif

#endif
  contains

#ifdef VAR_MPI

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
     integer(tensor_mpi_kind) :: dest_mpi
     logical :: distribution_ok
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     real(tensor_dp), pointer :: source1(:), source2(:)
     integer :: gt
     integer(tensor_long_int) :: nel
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
        if( arr1%offset /= arr2%offset)then
           call tensor_alloc_mem(buffer,arr1%tsize)
           buffer=0.0E0_tensor_dp
        endif

        !loop over local tiles of array2  and get the corresponding tiles of
        !array1
        do lt=1,arr2%nlti
           source2 => arr2%ti(lt)%t
           nel     =  arr2%ti(lt)%e
           gt      =  arr2%ti(lt)%gt
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( arr1%offset /= arr2%offset)then
              call tensor_get_tile(arr1,gt,buffer,nel)
              source1 => buffer
           else
              source1 => arr1%ti(lt)%t
           endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
           res = res + ddot(nel,source1,1,source2,1)
        enddo

        if( arr1%offset /= arr2%offset)then
           call tensor_free_mem(buffer)
        endif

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
     real(tensor_dp),pointer :: buffer(:), drain(:)
     real(tensor_dp) :: prex, prey
     integer :: i,lt,nbuffs,ibuf,ibuf_idx,fbuf_idx,cmidy,buffer_lt,gt
     integer :: xmidx(x%mode), ymidx(y%mode), ytdim(y%mode), ynels
     integer(tensor_mpi_kind),pointer :: req(:)
     integer(tensor_long_int) :: ne
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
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
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(req,nbuffs)
#endif
        call tensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        gt = x%ti(lt)%gt
        ne = x%ti(lt)%e
        call get_midx(gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = product(ytdim)

        if(ynels /= ne)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1
        fbuf_idx = ibuf_idx + ynels - 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,req=req(ibuf+1))
#else
        if(.not.alloc_in_dummy )then
           call tensor_lock_win(y,cmidy,'s')
        endif
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,flush_it=.false.)
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

     enddo


     !lsoop over local tiles of array x
     do lt=1,x%nlti


        !buffer last element
        buffer_lt = lt + nbuffs - 1
        if(buffer_lt <= x%nlti)then
           gt = x%ti(buffer_lt)%gt
           ne = x%ti(buffer_lt)%e
           call get_midx(gt,xmidx,x%ntpm,x%mode)

           do i=1,x%mode
              ymidx(order(i)) = xmidx(i)
           enddo

           call get_tile_dim(ytdim,y,ymidx)

           ynels = product(ytdim)

           if(ynels /= ne)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1
           fbuf_idx = ibuf_idx + ynels - 1 


           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif

#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,req=req(ibuf+1))
#else
        if(.not.alloc_in_dummy )then
           call tensor_lock_win(y,cmidy,'s')
        endif
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:fbuf_idx),ynels,flush_it=.false.)
#endif

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        endif

        gt = x%ti(lt)%gt
        ne = x%ti(lt)%e
        call get_midx(gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = product(ytdim)

        if(ynels /= ne)call tensor_status_quit("ERROR(tensor_add_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1
        fbuf_idx = ibuf_idx + ynels - 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_mpi_wait(req(ibuf+1))
#else
        if(alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
           call tensor_flush_win(y,gtidx=cmidy)
#else
           call tensor_flush_win(y,gtidx=cmidy,local=.true.,only_owner=.true.)
#endif
        else
           call tensor_unlock_win(y,cmidy)
        endif
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
        drain => x%ti(lt)%t
        call array_reorder(prey,buffer(ibuf_idx:fbuf_idx),ytdim,order,prex,drain)

     enddo

     if( alloc_in_dummy )then
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(req)
#endif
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
     real(tensor_dp),pointer :: buffer(:), drain(:)
     real(tensor_dp) :: prex, prey
     integer :: i,lt,nbuffs,ibuf,ibuf_idx,cmidy,buffer_lt, d_len,m,n,mt,nt,of,gt
     integer :: xmidx(x%mode), ymidx(y%mode), ytdim(y%mode), ynels
     integer(tensor_mpi_kind),pointer :: req(:)
     integer(tensor_long_int) :: ne
#ifdef var_mpi
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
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
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(req,nbuffs)
#endif
        call tensor_lock_wins(y,'s',all_nodes=.true.)
     endif


     !fill buffer
     do lt=1,min(nbuffs-1,x%nlti)

        gt = x%ti(lt)%gt
        ne = x%ti(lt)%e
        call get_midx(gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = 1
        do i=1,y%mode
           ynels = ynels * ytdim(i)
        enddo

        if(ynels /= ne)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef tensors_in_lsdalton
        call time_start_phase( phase_comm )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))
#else
        if(.not.alloc_in_dummy )then
           call tensor_lock_win(y,cmidy,'s')
        endif
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,flush_it=.false.)
#endif
#ifdef tensors_in_lsdalton
        call time_start_phase( phase_work )
#endif

     enddo


     !lsoop over local tiles of array x
     do lt=1,x%nlti

        !buffer last element
        buffer_lt = lt + nbuffs - 1
        if(buffer_lt <= x%nlti)then
           gt = x%ti(buffer_lt)%gt
           ne = x%ti(buffer_lt)%e
           call get_midx(gt,xmidx,x%ntpm,x%mode)

           do i=1,x%mode
              ymidx(order(i)) = xmidx(i)
           enddo

           call get_tile_dim(ytdim,y,ymidx)

           ynels = product(ytdim)

           if(ynels /= ne)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)
           ibuf_idx = ibuf*x%tsize + 1

           cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( phase_comm )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,req=req(ibuf+1))
#else
        if(.not.alloc_in_dummy )then
           call tensor_lock_win(y,cmidy,'s')
        endif
        call tensor_get_tile(y,ymidx,buffer(ibuf_idx:),ynels,flush_it=.false.)
#endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( phase_work )
#endif
        endif

        gt = x%ti(lt)%gt
        ne = x%ti(lt)%e
        call get_mdx(gt,xmidx,x%ntpm,x%mode)

        do i=1,x%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,y,ymidx)

        ynels = product(ytdim)

        if(ynels /= ne)call tensor_status_quit("error(tensor_dmul_normal_par): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)
        ibuf_idx = ibuf*x%tsize + 1

        cmidy = get_cidx(ymidx,y%ntpm,y%mode)

#ifdef tensors_in_lsdalton
        call time_start_phase( phase_comm )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_mpi_wait(req(ibuf+1))
#else
        if(alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
           call tensor_flush_win(y,gtidx=cmidy)
#else
           call tensor_flush_win(y,gtidx=cmidy,local=.true.,only_owner=.true.)
#endif
        else
           call tensor_unlock_win(y,cmidy)
        endif
#endif
#ifdef tensors_in_lsdalton
        call time_start_phase( phase_work )
#endif

        drain => x%ti(lt)%t

        if(abs(prex)<1.0e-15)then
           drain = 0.0e0_tensor_dp
        else if(abs(prex-1.0e0_tensor_dp)>1.0e-15)then
           call dscal(nee,prex,drain,1)
        endif

        nt = x%ti(lt)%d(1)
        mt = x%ti(lt)%d(2)

        of = (xmidx(order(1))-1)*x%tdim(order(1)) 

        if (order(1) == 1 .and. order(2) == 2) then

           do i=1,nt
              call daxpy(mt,prey*d(of+i),buffer(ibuf_idx+i-1),nt,drain(i),nt)
           enddo

        else if (order(1)==2 .and. order(2)==1) then

           do i=1,mt
              call daxpy(nt,prey*d(of+i),buffer(ibuf_idx+nt*(i-1)),1,drain(i),mt)
           enddo 

        else                                                                                                                        
           call tensor_status_quit("error(tensor_dmul_normal_par): wrong order",-1)                                                                        
        end if

     enddo

     if( alloc_in_dummy )then
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(req)
#endif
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

  !> \brief Hadamard product Aij = alpha*Aij*Bij for TT_TILED_DIST arrays
  !> \author Thomas Kjærgaard and Patrick Ettenhuber
  !> \date 2015
  subroutine tensor_hmul_par(A,B,pre1,order)
     implicit none
     !> array input, this is the result array with overwritten data
     type(tensor),intent(inout) :: A
     type(tensor),intent(in) :: B
     !> scaling factor for array A and B
     real(tensor_dp),intent(in), optional :: pre1
     integer,        intent(in), optional :: order(:)
     integer :: i,lt
     real(tensor_dp), pointer :: at(:),bt(:),ct(:)
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     real(tensor_dp) :: alpha
     integer :: o(A%mode), ro(A%mode), m
     logical :: simple_order

     if( present(pre1)) then
        alpha = pre1
     else
        alpha = 1.0E0_tensor_dp
     endif

     call tensor_get_rank(me)

     !check if the access_types are the same
     if(A%access_type/=B%access_type)then
        call tensor_status_quit("ERROR(tensor_hmul_par):different init types&
           & impossible",lspdm_stdout)
     endif

     simple_order = .true.
     do i=1,A%mode
        if(present(order))then
           o(i) = order(i)
           if( o(i) /= i ) simple_order = .false.
        else
           o(i) = i
        endif
        if(A%dims(o(i)) /= B%dims(i))call tensor_status_quit("ERROR(tensor_hmul_par): dims of arrays not &
           &compatible (with the given order)",-1)
     enddo
     do i = 1, A%mode
        ro(o(i)) = i
     enddo

     !IF AT_MASTER_ACCESS all processes should know b on call-time, else b is
     !broadcasted here
     if(A%access_type==AT_MASTER_ACCESS.and.me==root)then
        call pdm_tensor_sync(JOB_HMUL_PAR,A,B)

        call tensor_buffer(alpha,root=root,comm=tensor_work_comm)
        call tensor_buffer(int(A%mode),root=root,comm=tensor_work_comm)
        call tensor_buffer(o,int(A%mode), finalize=.true.)
     endif


     if(.not. simple_order)then
        call tensor_status_quit('Currently only simple ordering allowed',-1)
     endif

     if(A%offset/=B%offset)then
        call tensor_status_quit('Offset not same in tensor_hmul_par',-1)
     endif

     !lsoop over local tiles of array C
     do lt=1,A%nlti
        at=>A%ti(lt)%t
        bt=>B%ti(lt)%t
        call HMULSUB(at,bt,A%ti(lt)%e,alpha)
     enddo

     !   if( tensor_always_sync )then
     call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_hmul_par

  subroutine HMULSUB(A,B,N,alpha)
     implicit none
     integer(tensor_long_int),intent(in) :: N 
     real(tensor_dp),intent(in) :: alpha
     real(tensor_dp),intent(in) :: B(N)
     real(tensor_dp),intent(inout) :: A(N)
     integer(tensor_long_int) :: i        
     if( abs(alpha-1.0E0_tensor_dp) < 1.0E-13_tensor_dp)then
        !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i) SHARED(N,A,B)
        do i = 1,N
           A(i) = A(i)*B(i)
        enddo
        !$OMP END PARALLEL DO
     else
        !$OMP PARALLEL DO DEFAULT(none) PRIVATE(i) SHARED(N,alpha,A,B)
        do i = 1,N
           A(i) = alpha*A(i)*B(i)
        enddo
        !$OMP END PARALLEL DO
     endif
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
     real(tensor_dp), pointer, contiguous :: buffer(:,:), drain(:), source(:)
#else
     real(tensor_dp), pointer :: buffer(:,:), drain(:), source(:)
#endif
     real(tensor_dp), parameter :: prex = 0.0E0_tensor_dp
     real(tensor_dp), parameter :: prey = 1.0E0_tensor_dp
     integer :: i,lt,nbuffs,ibuf,cmidy,buffer_lt,gt
     integer :: xmidx(from%mode), ymidx(to_ar%mode), ytdim(to_ar%mode), ynels
#ifdef VAR_MPI
     integer(tensor_long_int) :: ne
     integer(tensor_mpi_kind), pointer :: req(:)
     integer :: order_comm(to_ar%mode)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     logical :: simple
     real(tensor_dp) :: nrm1,nrm2,nrm3
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     !do lt=1,from%nlti
     !   ne     = from%ti(lt)%e
     !   source => from%dummy(1+(lt-1)*from%tsize:ne+(lt-1)*from%tsize)
     !   call pn(source,int(ne),nrm1)
     !   print *,me,lt,"cp tiled: from:",nrm1,ne
     !enddo
     !do lt=1,to_ar%nlti
     !   ne     = to_ar%ti(lt)%e
     !   source => to_ar%dummy(1+(lt-1)*to_ar%tsize:ne+(lt-1)*to_ar%tsize)
     !   call pn(source,int(ne),nrm1)
     !   print *,me,lt,"cp tiled: to_ar:",nrm1,ne
     !enddo

     call tensor_get_rank(me)

     !if(present(order)) call tensor_status_quit("ERROR(tensor_cp_tiled): order not yet implemented",-1)

     !check for the same access_types
     if(from%access_type/=to_ar%access_type)then
        call tensor_status_quit("ERROR(tensor_cp_tiled):different init types&
           & impossible",lspdm_stdout)
     endif

     order_comm = order
     simple     = .true.
     do i =1,from%mode
        simple = simple .and. (order(i) == i)
     enddo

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
     call tensor_mpi_barrier(tensor_work_comm)

     ! now set to two and that ought to be enough, but should work with any
     ! number >0
     if( simple )then
        nbuffs = 1
     else
        nbuffs = 2
     endif


     !allocate buffer for the tiles
     call tensor_alloc_mem(buffer,to_ar%tsize,nbuffs)
     if( alloc_in_dummy )then
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(req,nbuffs)
#endif
        call tensor_lock_wins(from,'s',all_nodes=.true.)
     endif

     !fill buffer
     do lt=1,min(nbuffs-1,to_ar%nlti)

        gt = to_ar%ti(lt)%gt
        ne = to_ar%ti(lt)%e

        call get_midx(gt,xmidx,to_ar%ntpm,to_ar%mode)

        do i=1,to_ar%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,from,ymidx)

        ynels = product(ytdim)

        if(ynels /= ne)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)+1

        cmidy = get_cidx(ymidx,from%ntpm,from%mode)

   
        if( from%offset == to_ar%offset .and. simple )then
           source => from%ti(lt)%t
           drain  => to_ar%ti(lt)%t
           call dcopy(ne,source,1,drain,1)
        else
           if( simple )then
              source => to_ar%ti(lt)%t
           else
              source => buffer(:,ibuf)
           endif
#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_get_tile(from,ymidx,source,ynels,req=req(ibuf))
#else
           if( .not.alloc_in_dummy )then
              call tensor_lock_win(from,cmidy,'s')
           endif
           call tensor_get_tile(from,ymidx,source,ynels,flush_it=.false.)
#endif
        endif
     enddo

     !lsoop over local tiles of array to_ar
     do lt=1,to_ar%nlti

        !buffer last element
        buffer_lt = lt + nbuffs - 1
        if(buffer_lt <= to_ar%nlti)then

           gt = to_ar%ti(buffer_lt)%gt
           ne = to_ar%ti(buffer_lt)%e

           call get_midx(gt,xmidx,to_ar%ntpm,to_ar%mode)

           do i=1,to_ar%mode
              ymidx(order(i)) = xmidx(i)
           enddo

           call get_tile_dim(ytdim,from,ymidx)

           ynels = product(ytdim)

           if(ynels /= ne)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

           ibuf = mod(buffer_lt-1,nbuffs)+1

           cmidy = get_cidx(ymidx,from%ntpm,from%mode)

           if( from%offset == to_ar%offset .and. simple )then
              if( gt /= cmidy) call tensor_status_quit("ERROR(tensor_cp_tiled): gt mismatch",-1)
              source => from%ti(buffer_lt)%t
              drain  => to_ar%ti(buffer_lt)%t
              call dcopy(int(ne),source,1,drain,1)
           else
              if( simple )then
                 source => to_ar%ti(buffer_lt)%t
              else
                 source => buffer(:,ibuf)
              endif
#ifdef USE_REQUEST_MPI3_ROUTINES
              call tensor_get_tile(from,ymidx,source,ynels,req=req(ibuf))
#else
              if( .not.alloc_in_dummy )then
                 call tensor_lock_win(from,cmidy,'s')
              endif
              call tensor_get_tile(from,ymidx,source,ynels,flush_it=.false.)
#endif
           endif
        endif
        gt = to_ar%ti(lt)%gt
        ne = to_ar%ti(lt)%e

        call get_midx(gt,xmidx,to_ar%ntpm,to_ar%mode)

        do i=1,to_ar%mode
           ymidx(order(i)) = xmidx(i)
        enddo

        call get_tile_dim(ytdim,from,ymidx)

        ynels = product(ytdim)

        if(ynels /= ne)call tensor_status_quit("ERROR(tensor_cp_tiled): #elements in tiles mismatch",-1)

        ibuf = mod(lt-1,nbuffs)+1

        cmidy = get_cidx(ymidx,from%ntpm,from%mode)

        if( from%offset == to_ar%offset .and. simple )then
           !source => from%ti(lt)%t
           !drain  => to_ar%ti(lt)%t
           !call dcopy(int(ne),source,1,drain,1)
        else
#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(ibuf))
#else
           if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
              call tensor_flush_win(from,gtidx=cmidy)
#else
              call tensor_flush_win(from,gtidx=cmidy,local=.true.,only_owner=.true.)
#endif
           else
              call tensor_unlock_win(from,cmidy)
           endif
#endif
           if(simple)then
              ! Do nothing, nlocking/flushting/waiting will put it in the right place
              !source => to_ar%ti(lt)%t
              !drain  => to_ar%ti(lt)%t
           else
              source => buffer(:,ibuf)
              drain  => to_ar%ti(lt)%t
              call array_reorder(prey,source,ytdim,order,prex,drain)
           endif
        endif
     enddo

     call tensor_free_mem(buffer)

     if( alloc_in_dummy )then
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(req)
#endif
        call tensor_unlock_wins(from,all_nodes=.true.)
     endif

     !crucial barrier, because direct memory access is used
     call tensor_mpi_barrier(tensor_work_comm)
#endif
  end subroutine tensor_cp_tiled


  !> \brief zeroing routine for tiled distributed arrays
  !> \author Patrick Ettenhuber
  !> \date late 2012
  subroutine tensor_zero_tiled_dist(a)
     implicit none
     !> array to zero
     type(tensor),intent(inout) :: a
     integer :: lt
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     real(tensor_dp), pointer :: t(:)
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
        t => a%ti(lt)%t
        t =  0.0E0_tensor_dp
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
     real(tensor_dp), pointer :: t(:)
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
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
        t => a%ti(lt)%t
        call random_number(t)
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
     integer(tensor_standard_int),intent(in) :: pdm
     logical, intent(in) :: bg
     integer(tensor_long_int) :: i,j
     integer :: addr
     integer(tensor_standard_int) :: tdimdummy(nmodes)
     integer :: nelms
     integer, pointer :: lg_buf(:),pc_buf(:)
     logical :: master, bg_int
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     allocate( p_arr%a(addr)%label )
     write(p_arr%a(addr)%label, *) ""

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
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     integer(tensor_mpi_kind) :: source
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     integer(tensor_long_int), intent(in),     optional :: iwrk
     logical, intent(in),        optional :: force_sync
     !internal variables
     integer :: use_wrk_space
     logical :: test_all_master_access,test_all_all_access,master,contraction_mode,sync
     real(tensor_dp), pointer :: buffA(:,:),buffB(:,:),wA(:),wB(:),wC(:),tA(:),tB(:),tC(:)
     integer :: ibufA, ibufB, nbuffsA,nbuffsB, nbuffs, buffer_cm, ntens_to_get_from, tsizeB, tsizeA
     integer :: gc, gm(C%mode), ro(C%mode), locC
     integer :: mA(A%mode), mB(B%mode), tdimA(A%mode), tdimB(B%mode), ordA(A%mode), ordB(B%mode)
     integer :: cmidA, cmidB
     integer(tensor_standard_int) :: fBtdim(B%mode), ntpmB(B%mode), fAtdim(A%mode), ntpmA(A%mode)
     integer :: tdim_oB(B%mode), dims_oB(B%mode), ntpm_oB(B%mode), mB_ord(B%mode)
     integer :: tdim_oA(A%mode), dims_oA(A%mode), ntpm_oA(A%mode), mA_ord(A%mode)
     integer :: tdimC(C%mode),tdim_product(C%mode)
     integer :: nelmsTA, nelmsTB
     integer :: i,j,k,l, sq, cci, max_mode_ci(nmodes2c),cm,current_mode(nmodes2c), wake_up
     integer :: m_gemm, n_gemm, k_gemm
     logical :: B_dense,locA,locB, found, A_dense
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

     A_dense = (A%itype == TT_DENSE) .or. (A%itype == TT_REPLICATED)
     B_dense = (B%itype == TT_DENSE) .or. (B%itype == TT_REPLICATED)

     ntens_to_get_from = 2
     if(B_dense)then
        ntens_to_get_from = ntens_to_get_from - 1
     endif
     if(A_dense)then
        ntens_to_get_from = ntens_to_get_from - 1
     endif

#ifdef VAR_MPI
     master = (me == root)

     test_all_master_access = (A%access_type == AT_MASTER_ACCESS.or.(A%itype == TT_DENSE)).and.&
        &((B%access_type == AT_MASTER_ACCESS) .or. (B%itype == TT_DENSE)).and.&
        &(C%access_type == AT_MASTER_ACCESS)
     test_all_all_access = (A%access_type == AT_ALL_ACCESS.or.(A%itype == TT_DENSE)).and.&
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
  k=1
  do i = 1, A%mode
     if(.not.any(m2cA == i))then
        if(A%dims(i)/=C%dims(ro(k)))then
           call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): Uncontracted modes in A and C do not match",-1)
        endif
        k = k + 1
     endif
  enddo
  do i = 1, B%mode
     if(.not.any(m2cB == i))then
        if(B%dims(i)/=C%dims(ro(k)))then
           call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): Uncontracted modes in B and C do not match",-1)
        endif
        k = k + 1
     endif
  enddo

  if(A_dense)then

     !Set contraction modes
     if( B_dense ) then
        do i=1,nmodes2c
           fAtdim(m2cA(i)) = B%dims(m2cB(i))
        enddo
     else
        do i=1,nmodes2c
           fAtdim(m2cA(i)) = B%tdim(m2cB(i))
        enddo
     endif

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

  else

     ntpmA  = A%ntpm
     fAtdim = A%tdim
     tsizeA = A%tsize

  endif
  if(B_dense)then

     !Set contraction modes
     if( A_dense ) then
        do i=1,nmodes2c
           fBtdim(m2cB(i)) = A%dims(m2cA(i))
        enddo
     else
        do i=1,nmodes2c
           fBtdim(m2cB(i)) = A%tdim(m2cA(i))
        enddo
     endif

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
     if(ntpmA(m2cA(cm))/=ntpmB(m2cB(cm)))then
        call tensor_status_quit("ERROR(lspdm_tensor_contract_simple):: A and B do not have the same &
           &ntpm in the given contraction modes",-1)
     else
        cci = cci * ntpmA(m2cA(cm))
        max_mode_ci(cm) = ntpmA(m2cA(cm))
     endif
  enddo

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(master.and.test_all_master_access)then
     wake_up = 0

     if(      (B%itype == TT_TILED_DIST .or. B%itype == TT_REPLICATED)&
        &.and.(A%itype == TT_TILED_DIST .or. A%itype == TT_REPLICATED))then
        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_SIMPLE,A,B,C)
        wake_up = 1

     else if( (B%itype /= TT_TILED_DIST .and. B%itype /= TT_REPLICATED)&
        &.and.(A%itype /= TT_TILED_DIST .and. A%itype /= TT_REPLICATED))then

        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_ABDENSE,C)
        wake_up = 2

     else if( (B%itype == TT_TILED_DIST .or.  B%itype == TT_REPLICATED)&
        &.and.(A%itype /= TT_TILED_DIST .and. A%itype /= TT_REPLICATED))then
        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_ADENSE,B,C)
        wake_up = 3

     else if( (A%itype == TT_TILED_DIST .or.  A%itype == TT_REPLICATED)&
        &.and.(B%itype /= TT_TILED_DIST .and. B%itype /= TT_REPLICATED))then
        call pdm_tensor_sync(JOB_TENSOR_CONTRACT_BDENSE,A,C)
        wake_up = 4

     else
        call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): waking up&
         & slaves not possible - no case found", 3838)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_COMM)
#endif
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
        call tensor_buffer(A%elm1,A%nelms)
     endif
     if( wake_up == 2 .or. wake_up == 4)then
        call tensor_buffer(int(B%mode))
        call tensor_buffer(int(B%dims),B%mode)
        call tensor_buffer(B%elm1,B%nelms)
     endif
     call tensor_buffer_finalize()

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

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
  itest = long1*tsizeA*nbuffsA+long1*tsizeB*nbuffsB+long1*tsizeA+long1*tsizeB+long1*C%tsize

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

  if(((nbuffsA==0.and..not.A_dense).or.(nbuffsB==0.and..not.B_dense)).and.use_wrk_space == USE_INPUT_WORK)then
     print *,"WARNING(tensor_contract_par): the specified work space is too small, switching to allocations"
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
     call tensor_status_quit("ERROR(tensor_contract_par): unknown buffering scheme",-1)
  end select


  if(A_dense)then
     buffA => null()
  else
#ifdef VAR_PTR_RESHAPE
     buffA(1:tsizeA,1:nbuffsA) => w
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(w(1)),buffA,[tsizeA,int(nbuffsA,kind=tensor_standard_int)])
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
  endif
  if(B_dense)then
     buffB => null()
  else
#ifdef VAR_PTR_RESHAPE
     buffB(1:tsizeB,1:nbuffsB) => w(nbuffsA*tsizeA+1:)
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(w(nbuffsA*tsizeA+1)),buffB,[tsizeB,nbuffsB])
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif
  endif

  wA => w(nbuffsA*tsizeA+nbuffsB*tsizeB+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA)
  wB => w(nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB)
  wC => w(nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB+1:nbuffsA*tsizeA+nbuffsB*tsizeB+tsizeA+tsizeB+C%tsize)

  if( alloc_in_dummy )then

     if(.not.A_dense)then
        call tensor_alloc_mem(reqA,nbuffsA)
        locA = A%lock_set(1)
        if(.not.locA)call tensor_lock_wins(A,'s',all_nodes=.true.)
     endif

     if(.not.B_dense)then
        call tensor_alloc_mem(reqB,nbuffsB)
        locB = B%lock_set(1)
        if(.not.locB)call tensor_lock_wins(B,'s',all_nodes=.true.)
     endif

  endif

  !initialize buffer book keeping and fill buffers
  if( .not. A_dense)then
     call tensor_alloc_mem(buf_posA,nbuffsA)
     call tensor_alloc_mem(buf_logA,nbuffsA)
     call tensor_alloc_mem(nfA,     nbuffsA)
     buf_posA = -1
     buf_logA = .false.
     call fill_buffer_for_tensor_contract_simple(0,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
        &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)
  endif

  if(.not.B_dense)then
     call tensor_alloc_mem(buf_posB,nbuffsB)
     call tensor_alloc_mem(buf_logB,nbuffsB)
     call tensor_alloc_mem(nfB,     nbuffsA)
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
        if(A_dense)then

           call tile_from_fort(1.0E0_tensor_dp,A%elm1,dims_oA,int(A%mode),0.0E0_tensor_dp,wA,cmidA,tdim_oA,ordA)

        else

           call find_tile_pos_in_buf(int(cmidA,kind=tensor_standard_int),buf_posA,nbuffsA,ibufA,found)
           if( .not. found) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): A tile must be present",-1)  

           call make_sure_tile_is_here(A,cmidA,nfA,buf_posA,ibufA,nbuffs)

           call array_reorder(1.0E0_tensor_dp,buffA(:,ibufA),tdimA,ordA,0.0E0_tensor_dp,wA)

           buf_logA(ibufA) = .false.
           call fill_buffer_for_tensor_contract_simple(sq,nbuffsA,buf_logA,buf_posA,nfA,A,buffA,&
              &A,B,m2cA,m2cB,nmodes2c,C,order,.true.)

        endif

        ! sort for the contraction such that in gemm the arguments are always 'n' and 'n', 
        ! always sort such, that the contraction modes are in the order of m2CA, something smarter could be done here!!
        ! > determine the dgemm parameter k_gemm
        k_gemm = 1
        do i = 1,nmodes2c
           k_gemm = k_gemm * tdimA(m2cA(i))
        end do

        if(B_dense)then

              call tile_from_fort(1.0E0_tensor_dp,B%elm1,dims_oB,int(B%mode),0.0E0_tensor_dp,wB,cmidB,tdim_oB,ordB)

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

  if(.not.A_dense)then
     if(count(buf_logA) > 0 ) call tensor_status_quit("ERROR(lspdm_tensor_contract_simple): there should be no tiles left A",-1)
     call tensor_free_mem(buf_posA)
     call tensor_free_mem(buf_logA)
     call tensor_free_mem(nfA     )
  endif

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

     if(.not.A_dense)then
        call tensor_free_mem(reqA)
        if(.not.locA)call tensor_unlock_wins(A,all_nodes=.true.)
     endif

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

!#ifdef USE_REQUEST_MPI3_ROUTINES
!           !call tensor_mpi_wait(T, gtidx=cmidT)
!#else
#ifdef VAR_BRUTE_FLUSH
           call tensor_flush_win(T, gtidx=cmidT)
#else
           call tensor_flush_win(T, gtidx=cmidT, only_owner=.true., local = .true.)
#endif
!#endif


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
     integer :: mA(A%mode), Antpm(A%mode)
     integer :: mB(B%mode), Bntpm(B%mode)
     integer :: mT(max(A%mode,B%mode))
     integer :: i,j,k, cmidA, cmidB, cmidT, ibufT, nelmsT
     logical :: contM, TisA, TisB, get_new, found, break_condition, BDense,ADense
     integer :: maxcntr
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

#ifdef VAR_MPI
     ! find the identity of T
     ADense = (A%itype == TT_DENSE) .or. (A%itype == TT_REPLICATED)
     BDense = (B%itype == TT_DENSE) .or. (B%itype == TT_REPLICATED)


     if( Adense )then
        ADense = .true.
        Antpm  = 0 
        TisA   = .false.
     else
        ADense = .false.
        Antpm  = A%ntpm
        TisA   = ( A%addr_p_arr(me+1) == T%addr_p_arr(me+1) )
     endif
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

     if( TisA .and. ADense )then
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): T must not be A if A is dense",-1)
     endif
     if( TisB .and. BDense )then
        call tensor_status_quit("ERROR(fill_buffer_for_tensor_contract_simple): T must not be B if B is dense",-1)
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
     integer(tensor_long_int), intent(in) :: nelms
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
     integer(tensor_long_int), intent(in)  :: nelms
     real(tensor_dp),intent(in)          :: fort(nelms)
     integer(tensor_mpi_kind)           :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(tensor_long_int),intent(in),optional,target:: iwrk
     integer(tensor_mpi_kind) :: src
     integer :: mode, tdim(arr%mode)
     integer               :: i,ltidx,o(arr%mode)
     integer               :: fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart,bidx
     integer(tensor_mpi_kind),pointer   :: req(:)
     integer(tensor_long_int) :: itest,iti, nelintile
     logical :: lock_was_not_set
#ifdef VAR_MPI
#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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

#ifdef VAR_DEBUG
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
#ifdef VAR_DEBUG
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

#ifdef VAR_DEBUG
     if(nelms/=arr%nelms)call tensor_status_quit("ERROR(tensor_scatter):array&
        &dimensions are not the same",lspdm_stdout)
#endif

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo

     maxintmp = tmps / arr%tsize

#ifdef USE_REQUEST_MPI3_ROUTINES
     call tensor_alloc_mem(req,maxintmp)
#endif

     lock_was_not_set = .not.arr%lock_set(1)
     if( lock_was_not_set ) call tensor_lock_wins(arr,'s', all_nodes = .true. )

     do i=1,arr%ntiles

        !set the buffer index
        bidx = mod(i-1,maxintmp)+1

        if( i>maxintmp )then
           call get_tile_dim(nelintile,arr,i-maxintmp)
#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(bidx))
#else
           if(alloc_in_dummy)then
#ifdef VAR_BRUTE_FLUSH
              call tensor_flush_win(arr,gtidx=i-maxintmp)
#else
              call tensor_flush_win(arr,gtidx=i-maxintmp,local=.true.,only_owner=.true.)
#endif
           else
              if(arr%lock_set(i-maxintmp)) call tensor_unlock_win(arr,i-maxintmp)
           endif
#endif
        endif

        call get_tile_dim(nelintile,arr,i)

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 +( bidx - 1 ) * arr%tsize
        e = b + nelintile - 1

#ifdef USE_REQUEST_MPI3_ROUTINES
        ls = arr%lock_set(1)
#else
        if(alloc_in_dummy)then
           ls = arr%lock_set(1)
        else
           ls = arr%lock_set(i)
        endif
#endif

        call tile_from_fort(pre1,fort,fullfortdim,mode,0.0E0_tensor_dp,tmp(b:e),i,tdim,o)

        iti = i

#ifdef USE_REQUEST_MPI3_ROUTINES
        call put_acc(arr,iti,tmp(b:e),nelintile,req=req(bidx))
#else
        call put_acc(arr,iti,tmp(b:e),nelintile)
#endif

     enddo

     if(arr%ntiles - maxintmp >= 0)then
        minstart = arr%ntiles - maxintmp + 1
     else
        minstart = 1
     endif

#ifdef USE_REQUEST_MPI3_ROUTINES
     do i=minstart, arr%ntiles
        call get_tile_dim(nelintile,arr,i)
        bidx = mod(i-1,maxintmp)+1
        call tensor_mpi_wait(req(bidx))
     enddo
     if(arr%lock_set(1).and.lock_was_not_set)then
        call tensor_unlock_wins(arr, all_nodes = .true.)
     endif
#else
     if( alloc_in_dummy )then
        if(arr%lock_set(1).and.lock_was_not_set)then
           call tensor_unlock_wins(arr, all_nodes = .true.)
        endif
     else
        do i=minstart, arr%ntiles
           if(arr%lock_set(i))call tensor_unlock_win(arr,i)
        enddo
     endif
#endif

     if(internal_alloc)then
        if( .not.lock_was_not_set .and. alloc_in_dummy )call tensor_mpi_win_flush(arr%wi(1), local = .true.)
        call tensor_free_mem(tmp)
     else
        tmp  => null()
     endif

#ifdef USE_REQUEST_MPI3_ROUTINES
     call tensor_free_mem(req)
#endif

#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is FORTRAN 2003 only",-1)
#endif
#else
     call tensor_status_quit("ERROR(tensor_scatter):this routine is MPI only",-1)
#endif
  end subroutine tensor_scatter

  ! fort = pre1 * arr + pre2 *fort
  subroutine tensor_gather(pre1,arr,pre2,fort,nelms,oo,wrk,iwrk)
     implicit none
     real(tensor_dp),intent(in)             :: pre1,pre2
     type(tensor),intent(in)            :: arr
     integer(tensor_long_int), intent(in)     :: nelms
     real(tensor_dp),intent(inout)          :: fort(nelms)
     integer(tensor_mpi_kind)              :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(tensor_long_int),intent(in),optional,target:: iwrk
     integer :: tdim(arr%mode), mode
     integer               :: i,ltidx,o(arr%mode)
     integer               :: nelintile,fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, elms_sent,last_flush_i,j,bidx, itest
     logical               :: internal_alloc,lock_outside,so,consecutive,ff,ls,lock_was_not_set
     integer               :: maxintmp,b,e,minstart
#ifdef VAR_MPI
     integer(tensor_mpi_kind),pointer :: req(:)
     integer(tensor_mpi_kind) :: me
     real(tensor_dp)   :: nrm
 
     call tensor_get_rank(me)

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

#ifdef VAR_DEBUG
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

#ifdef VAR_DEBUG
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
#ifdef VAR_DEBUG
           print *,'WARNING(tensor_gather):Allocating internally'
#endif
           tmps = arr%tsize
           call tensor_alloc_mem(tmp,tmps)
        endif

        maxintmp = tmps / arr%tsize

#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(req,maxintmp)
#endif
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

#ifdef USE_REQUEST_MPI3_ROUTINES
              call tensor_mpi_wait(req(bidx))
#else
              if( alloc_in_dummy ) then
#ifdef VAR_BRUTE_FLUSH
                 call tensor_flush_win(arr,gtidx=i-maxintmp)
#else
                 call tensor_flush_win(arr,gtidx=i-maxintmp,local=.false.,only_owner=.true.)
#endif
              else
                 if(.not.arr%lock_set(i-maxintmp)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 1!",-1)
                 call tensor_unlock_win(arr,i-maxintmp)
              endif
#endif
              !call pn(tmp(b:e),nelintile,norm=nrm)
              !write(*,'("have tile",I9," :",g9.3)')i-maxintmp,nrm
              call tile_in_fort(pre1,tmp(b:e),i-maxintmp,tdim,pre2,fort,fullfortdim,mode,o)
           endif

           call get_tile_dim(nelintile,arr,i)

#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp(b:e),nelintile,req = req(bidx))
#else
           call tensor_get_tile(arr,int(i,kind=tensor_standard_int),tmp(b:e),nelintile)
#endif


        enddo

        minstart = max(arr%ntiles - maxintmp + 1,1)

        do i=minstart, arr%ntiles

           bidx = mod(i-1,maxintmp)+1

           b = 1 + (bidx - 1) * arr%tsize
           e = b + arr%tsize -1

           call get_tile_dim(nelintile,arr,i)

#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(bidx))
#else
           if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
              call tensor_flush_win(arr,gtidx=i)
#else
              call tensor_flush_win(arr,gtidx=i,local=.false.,only_owner=.true.)
#endif
           else
              if(.not.arr%lock_set(i)) call tensor_status_quit("ERROR(tensor_gather): lock has to be set here 2!",-1)
              call tensor_unlock_win(arr,i)
           endif
#endif
           !call pn(tmp(b:e),nelintile,norm=nrm)
           call tile_in_fort(pre1,tmp(b:e),i,tdim,pre2,fort,fullfortdim,mode,o)
        enddo
        if(internal_alloc)then
           call tensor_free_mem(tmp)
        else
           tmp  => null()
        endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(req)
#endif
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
     integer(tensor_long_int), intent(in)     :: nelms
     real(tensor_dp),intent(inout)          :: fort(nelms)
     integer,intent(in)                 :: pos(2)
     integer(tensor_mpi_kind)              :: nod
     integer, intent(in), optional             :: oo(arr%mode)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(tensor_long_int),intent(in),optional,target:: iwrk
     integer(tensor_mpi_kind) :: src
     integer :: tdim(arr%mode), mode
     integer               :: i,ltidx,o(arr%mode),excho(arr%mode)
     integer               :: nelintile,fullfortdim(arr%mode)
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps, elms_sent,last_flush_i,j
     logical               :: internal_alloc,lock_outside,ls
     integer               :: maxintmp,b,e,minstart
     real(tensor_dp)           :: pre1,pre2
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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

#ifdef VAR_DEBUG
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
#ifdef VAR_DEBUG
        else
           print *,'WARNING(tensor_gather):allocating internally, given buffer not large enough'
#endif
        endif
     endif

#ifdef VAR_DEBUG
     if(nelms/=arr%nelms)call tensor_status_quit('ERROR(tensor_gather):array&
        &dimensions are not the same',lspdm_stdout)
#endif

     do i = 1, arr%mode
        fullfortdim(i) = arr%dims(o(i))
     enddo


     elms_sent    = 0
     last_flush_i = 0


     if(internal_alloc)then
#ifdef VAR_DEBUG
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
#ifdef VAR_BRUTE_FLUSH
              call tensor_flush_win(arr, gtidx = i-maxintmp)
#else
              call tensor_flush_win(arr, gtidx = i-maxintmp, local = .false., only_owner=.true.)
#endif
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
#ifdef VAR_BRUTE_FLUSH
        if( alloc_in_dummy.and.arr%lock_set(1))call tensor_flush_win(arr, gtidx = i)
#else
        if( alloc_in_dummy.and.arr%lock_set(1))call tensor_flush_win(arr, gtidx = i, local = .false., only_owner=.false.)
#endif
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


  !\> \brief lock all windows of a tensor from the current node with the
  !specified lock and assertion
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_lock_win8(arr,ti_idx,locktype,assert)
     implicit none
     type(tensor) :: arr
     integer(tensor_long_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) ::node
     integer(tensor_long_int) :: wi_idx,dpos,didx,dwidx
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
     integer(tensor_standard_int),intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) ::node
     integer(tensor_long_int) :: wi_idx,dpos,didx,dwidx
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

  subroutine tensor_lock_win_on_all_nodes(arr,ti_idx,locktype,assert)
     implicit none
     type(tensor) :: arr
     integer,intent(in) :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) ::node
     integer(tensor_long_int) :: wi_idx,dpos,didx,dwidx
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

  subroutine tensor_unlock_win_type(arr,ti_idx)
     implicit none
     type(tensor) :: arr
     integer,intent(in) :: ti_idx
     integer(tensor_mpi_kind) :: node
     integer(tensor_long_int) :: wi_idx,dpos,didx,dwidx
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
  subroutine tensor_unlock_win_class(arr,ti_idx)
     implicit none
     type(tensor_new) :: arr
     integer,intent(in) :: ti_idx
#if defined(VAR_MPI) && defined(VAR_TENSOR_CLASS)
     call BasicTensor_unlock_win(arr%p,ti_idx)
#endif
  end subroutine tensor_unlock_win_class


  subroutine tensor_lock_wins_type(arr,locktype,assert,all_nodes,check)
     implicit none
     type(tensor) :: arr
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     integer(tensor_mpi_kind) :: node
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
  subroutine tensor_lock_wins_class(arr,locktype,assert,all_nodes,check)
     implicit none
     type(tensor_new) :: arr
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
#ifdef VAR_TENSOR_CLASS
     call BasicTensor_lock_wins(arr%p,locktype,assert=assert,all_nodes=all_nodes,check=check)
#endif
  end subroutine tensor_lock_wins_class

  subroutine tensor_lock_local_wins_type(arr,locktype,assert)
     implicit none
     type(tensor) :: arr
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) :: node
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
  subroutine tensor_lock_local_wins_class(arr,locktype,assert)
     implicit none
     type(tensor_new) :: arr
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     integer(tensor_mpi_kind) :: node
     integer :: i,gt
#ifdef VAR_TENSOR_CLASS
     call BasicTensor_lock_local_wins(arr%p,locktype,assert=assert)
#endif
  end subroutine tensor_lock_local_wins_class
  subroutine tensor_unlock_local_wins_type(arr)
     implicit none
     type(tensor) :: arr
     integer(tensor_mpi_kind) :: node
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
  subroutine tensor_unlock_local_wins_class(arr)
     implicit none
     type(tensor_new) :: arr
#ifdef VAR_TENSOR_CLASS
     call BasicTensor_unlock_local_wins(arr%p)
#endif
  end subroutine tensor_unlock_local_wins_class

  !\> \brief unlock all windows of a tensor 
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_unlock_wins_type(arr,check,all_nodes)
     implicit none
     type(tensor) :: arr
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     integer(tensor_mpi_kind) :: node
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
  !\> \brief unlock all windows of a tensor 
  !\> \author Patrick Ettenhuber
  !\> \date July 2013
  subroutine tensor_unlock_wins_class(arr,check,all_nodes)
     implicit none
     type(tensor_new) :: arr
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
#ifdef VAR_TENSOR_CLASS
     call BasicTensor_unlock_wins(arr%p,check=check,all_nodes=all_nodes)
#endif
  end subroutine tensor_unlock_wins_class

  subroutine tensor_deallocate_dense(arr, change)
     implicit none
     type(tensor), intent(inout) :: arr
     logical, intent(in), optional :: change
     integer :: a
     logical :: change_int
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     integer(tensor_standard_int) :: gtnr
     integer(tensor_mpi_kind) :: dest,dpos,didx,dwidx
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     real(tensor_dp), pointer :: t(:)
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
        t => arr%ti(loctinr)%t
        norm=0.0E0_tensor_dp
        do j=1,arr%ti(loctinr)%e
           norm = norm + t(j) * t(j)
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
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
     real(tensor_dp), pointer :: t(:)
     call tensor_get_rank(me)
     call tensor_get_size(nnod)
#ifdef VAR_MPI
     if(me==root.and.arr%access_type==AT_MASTER_ACCESS) then
        call pdm_tensor_sync(JOB_GET_NRM2_TILED,arr)
     endif

     nrm=0.0E0_tensor_dp

     do i=1,arr%nlti
        t => arr%ti(i)%t
        do j=1,arr%ti(i)%e
           nrm = nrm + (t(j) * t(j))
        enddo
     enddo

     if(arr%access_type==AT_MASTER_ACCESS) call tensor_mpi_reduce(nrm,root,tensor_work_comm)
     if(arr%access_type==AT_ALL_ACCESS)    call tensor_mpi_allreduce(nrm,tensor_work_comm)

#else
     nrm = 0.0E0_tensor_dp
#endif
  end function tensor_tiled_pdm_get_nrm2


  subroutine change_access_type_td(arr,totype)
     implicit none
     type(tensor),intent(inout) :: arr
     integer,intent(in) :: totype
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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


  subroutine tensor_scale_td(arr,sc)
     implicit none
     type(tensor) :: arr
     real(tensor_dp), intent(in) :: sc
#ifdef VAR_MPI
     integer     :: i
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me
     real(tensor_dp), pointer :: t(:)
     real(tensor_dp) :: sc_int

     sc_int = sc

     call tensor_get_rank(me)

     if(arr%access_type==AT_MASTER_ACCESS.and.me==root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_tensor_SCALE,arr)
        call tensor_mpi_bcast(sc_int,root,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     do i=1,arr%nlti
        t=>arr%ti(i)%t
        call dscal(int(arr%ti(i)%e),sc_int,t,1)
     enddo

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

#endif
  end subroutine tensor_scale_td

  subroutine tensor_flush_win_type(T,node,gtidx,local,only_owner)
     implicit none
     type(tensor) :: T
     integer(tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     integer :: tidx,n
     logical :: all_tiles,oo
     integer :: widx, pos, idx
     integer(tensor_mpi_kind)     :: node2
     integer(tensor_standard_int) :: gt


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
     integer(tensor_mpi_kind), intent(inout) :: req(nbuffs)
     integer :: i_search_buf
     integer(tensor_long_int) :: ts
     logical :: found
     integer(tensor_mpi_kind) :: mode
     integer(tensor_standard_int) :: tnr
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

#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(arr,tnr,bg_buf(:,pos),ts,req=req(pos))
#else
        call tensor_get_tile(arr,tnr,bg_buf(:,pos),ts,flush_it=(.not.alloc_in_dummy))
#endif

        buf_pos(pos) = tnr
        buf_log(pos) = .true.
        ptr          => bg_buf(:,pos)

     endif
#endif
  end subroutine assoc_ptr_to_buf

#endif

  subroutine cp_tileddata2fort(arr,fort,nelms,pdm,order)
     implicit none
     type(tensor),intent(in) :: arr
     integer(tensor_long_int), intent(in) :: nelms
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


  !> \author Patrick Ettenhuber
  !> \date September 2012
  !> \brief initialized a distributed tiled array
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2012
  !Intent: Initialize a tiled tensor which may be distributed 
  !Input:
  !       - dims:   the dimensions
  !       - nmodes: the tensor mode (number of dimensions)
  !       - at:     the character type "TDAR", "TRAR" or "TIAR"
  !       - it:     the integer type TT_<something> (see doc)
  !       - pdm:    the access type AT_MASTER_ACCESS or 
  !                 AT_ALL_ACCESS (see doc)
  !       - bg:     allocation on the background buffer
  !       - tdims:  enforce a specific tiling pattern (requiested tile 
  !                 dimensions)
  !       - ps_d:   allocate it as a pseudo dense array (whith a dense 
  !                 replica of the distributed part)
  !       - force_offset: specify the node which holds the first tile
  !Output:
  !       - arr:    the tensor to initialize
  subroutine tensor_init_tiled(arr,dims,nmodes,at,it,pdm,bg,tdims,&
        &ps_d,force_offset)
     implicit none
     type(tensor), intent(inout)                  :: arr
     integer,      intent(in)                     :: nmodes,dims(nmodes)
     character(4), intent(in)                     :: at
     integer(tensor_standard_int),intent(in) :: it,pdm
     logical,           intent(in)                :: bg
     integer, optional, intent(in)                :: tdims(nmodes)
     logical, optional, intent(in)                :: ps_d
     integer, optional, intent(in)                :: force_offset

     integer(tensor_long_int) :: i,j
     integer ::addr,pdmt,k,div
     integer(tensor_standard_int) :: dflt(nmodes)
     integer :: cdims
     integer, pointer :: lg_buf(:)
     logical :: master,defdims, pseudo_dense
     integer :: infobuf(2),fo
     logical,parameter :: zeros_in_tiles=.false.
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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
     allocate( p_arr%a(addr)%label )
     write(p_arr%a(addr)%label, *) ""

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
     if(p_arr%a(addr)%access_type/=AT_NO_PDM_ACCESS)then
        call tensor_buffer(p_arr%a(addr)%itype,&
           & init_size = tensor_int + tensor_standard_int + len(p_arr%a(addr)%atype)*tensor_char_size + tensor_log,&
           & root = root, comm = tensor_work_comm)
        call tensor_buffer( fo )
        call tensor_buffer( p_arr%a(addr)%atype )
        call tensor_buffer( p_arr%a(addr)%bg_alloc, finalize=.true. )
     endif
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

     if(p_arr%a(addr)%access_type/=AT_NO_PDM_ACCESS)then
        call tensor_mpi_allreduce(lg_buf,2*nnod,tensor_work_comm)
     endif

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
     integer(tensor_mpi_kind) :: me,nnod,pc_me,pc_nnod,buf(2)
     integer(tensor_mpi_kind), parameter :: root = 0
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
#ifdef VAR_MPI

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

#endif
     end if

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine get_distribution_info

  subroutine cp_data2tiled_lowmem(arr,A,dims,mode)
     implicit none
     type(tensor),intent(inout) :: arr
     real(tensor_dp),intent(in) :: A(*)
     integer,intent(in) :: mode, dims(mode)
     integer :: fib,lt,ce,j,step,mod_step,iter,nccblocks,st
     integer(tensor_mpi_kind) :: dest, assert,ierr, act_step
     integer :: loc_ti,i,nelms,fe_in_block
     integer, pointer :: elm_in_tile(:),in_tile_mode(:),orig_addr(:),remote_td(:)
     integer(tensor_long_int) :: widx, comp_ti, comp_el, dpos,didx,dwidx
     logical :: pdm
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: nnod
     integer(tensor_mpi_kind) :: me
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


  subroutine tensor_fetch_cols(arr,colsn,fort,n,rowsn,wrk,iwrk,symmetric)
     implicit none
     type(tensor),intent(in)                   :: arr
     integer(tensor_long_int)             :: n
     real(tensor_dp),intent(inout), target     :: fort(n)
     integer(tensor_mpi_kind)             :: nod
     integer, intent(in)                       :: colsn(:)
     integer, intent(in), optional             :: rowsn(:)
     real(tensor_dp),intent(inout),target,optional :: wrk(*)
     integer(tensor_long_int),intent(in),optional,target:: iwrk
     logical, intent(in), optional             :: symmetric
     integer :: tdim(arr%mode),tidx(arr%mode), mode
     integer               :: i,ltidx,o(arr%mode), itest
     integer               :: nelintile
     real(tensor_dp), pointer  :: tmp(:)
     integer               :: tmps,j,bidx
     logical               :: internal_alloc,lock_outside,ls,lock_was_not_set
     integer               :: maxintmp,b,e,minstart
#ifdef VAR_MPI
     integer(tensor_mpi_kind),pointer :: req(:)
     integer(tensor_mpi_kind) :: me
     real(tensor_dp) :: nrm
     integer, pointer :: row(:)
     logical :: fetch_tilen(arr%ntpm(1),arr%ntpm(2))
     integer :: ntiles_get, offs(arr%mode), i_tile, j_tile, one, two, i_elm, j_elm
     integer, pointer :: tilesn(:)
     real(tensor_dp), pointer :: address(:,:), fort_m(:,:)
     integer :: ncintile, cintile(size(colsn))
     integer :: nrintile
     integer, pointer :: rintile(:)
     logical :: symm
     symm = .false.
     if(present(symmetric)) symm = symmetric

     call tensor_get_rank(me)

     mode = arr%mode

     if (mode /= 2)then
        call tensor_status_quit('ERROR(tensor_fetch_cols): only implmented for matrices (mode=2)',-1)
     endif

     if( symm .and. .not.present(rowsn) )then
        call tensor_status_quit('ERROR(tensor_fetch_cols): symmetric works only with rowsn given',-1)
     endif
     if( symm .and. (arr%tdim(1)/=arr%tdim(2).or.arr%dims(1)/=arr%dims(2)) )then
        call tensor_status_quit('ERROR(tensor_fetch_cols): symmetric requires a symmetric matrix with symmetric segmenting',-1)
     endif

     do i=1,mode; o(i)=i; enddo

#ifdef VAR_DEBUG
     if((present(wrk).and..not.present(iwrk)).or.(.not.present(wrk).and.present(iwrk)))then
        call tensor_status_quit('ERROR(tensor_fetch_cols):both or neither wrk and iwrk have to &
           &be given',-1)
     endif
#endif

     ! Identify the tiles to load for the requested elements
     fetch_tilen = .false.

     if (present(rowsn)) then
        do j=1,size(colsn)
           j_tile = (colsn(j) - 1) / arr%tdim(2) + 1
           do i=1,size(rowsn)
              i_tile = (rowsn(i) - 1) / arr%tdim(1) + 1
              fetch_tilen(i_tile,j_tile) = .true.
              if( symm .and. i_tile > j_tile ) fetch_tilen(i_tile,j_tile) = .false.
           enddo
        enddo
        fort_m(1:size(rowsn),1:size(colsn)) => fort(1:size(rowsn)*size(colsn))
        call tensor_alloc_mem(rintile,size(rowsn))
     else
        !print *,"Have ntiles",arr%ntiles,arr%ntpm,arr%tdim
        do j=1,size(colsn)
           j_tile = (colsn(j) - 1) / arr%tdim(2) + 1
           !print *,"getting",j,colsn(j), arr%tdim(2),j_tile
           fetch_tilen(:,j_tile) = .true.
        enddo
        fort_m(1:arr%dims(1),1:size(colsn)) => fort(1:arr%dims(1)*size(colsn))
     endif

     ntiles_get = count(fetch_tilen)
     call tensor_alloc_mem(tilesn,ntiles_get)
     i=1
     do j_tile=1,arr%ntpm(2)
        do i_tile=1,arr%ntpm(1)
           if(fetch_tilen(i_tile,j_tile))then
              tilesn(i) = i_tile + (j_tile - 1) * arr%ntpm(1)
              i = i + 1
           endif
        enddo
     enddo

     if( count(fetch_tilen) == arr%ntiles )then
        print *,"WARNING(tensor_fetch_cols): need to fetch all tiles, reduce block size"
     endif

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

#ifdef VAR_DEBUG
     if(nelms/=arr%nelms)call tensor_status_quit('ERROR(tensor_fetch_cols):array&
        &dimensions are not the same',lspdm_stdout)
#endif

     lock_was_not_set = .not.arr%lock_set(1)
     if( lock_was_not_set .or. .not. alloc_in_dummy )call tensor_lock_wins(arr,'s', all_nodes = alloc_in_dummy,check =.true. )

     if(internal_alloc)then
#ifdef VAR_DEBUG
        print *,'WARNING(tensor_fetch_cols):Allocating internally'
#endif
        tmps = arr%tsize
        call tensor_alloc_mem(tmp,tmps)
     endif

     maxintmp = tmps / arr%tsize

#ifdef USE_REQUEST_MPI3_ROUTINES
     call tensor_alloc_mem(req,maxintmp)
#endif
     do i_tile=1,ntiles_get
        

        !set the buffer index
        bidx = mod(i_tile-1,maxintmp)+1

        !ADDRESSING IN TMP BUFFER ALWAYS WITH FULL TILE SIZES
        b = 1 + (bidx - 1) * arr%tsize
        e = b + arr%tsize - 1

        if(i_tile>maxintmp)then

           i = tilesn(i_tile-maxintmp)

           !print *,"receiving tile in",i

           call get_midx(i,tidx,arr%ntpm,mode)
           offs = tidx
           do j = 1, mode
              offs(j)=(tidx(j)-1)*arr%tdim(j)
           enddo

           tdim = get_Tsize_m(int(i),int(arr%dims),int(arr%tdim),int(mode))
           nelintile = product(tdim)

           ncintile = 0
           do two = 1,size(colsn)
              if( ((colsn(two) - 1) / arr%tdim(2)) + 1  == tidx(2) )then
                 ncintile = ncintile + 1
                 cintile(ncintile) = two
              endif
           enddo
           if (present(rowsn)) then
              nrintile = 0
              do one = 1, size(rowsn)
                 if( ((rowsn(one) - 1) / arr%tdim(1)) + 1  == tidx(1) )then
                    nrintile = nrintile + 1
                    rintile(nrintile) = one
                 endif
              enddo
           endif

#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(req(bidx))
#else
           if( alloc_in_dummy ) then
#ifdef VAR_BRUTE_FLUSH
              call tensor_flush_win(arr,gtidx=i)
#else
              call tensor_flush_win(arr,gtidx=i,local=.false.,only_owner=.true.)
#endif
           else
              if(.not.arr%lock_set(i)) then
                 call tensor_status_quit("ERROR(tensor_fetch_cols): lock has to be set here 1!",-1)
              endif
              call tensor_unlock_win(arr,i)
           endif
#endif
           address(1:tdim(1),1:tdim(2)) => tmp(b:b+nelintile-1)

           if (present(rowsn)) then
              if(symm)then
                 do two=1,ncintile
                    j_elm = mod((colsn(cintile(two)) - 1) , arr%tdim(2) ) + 1
                    do one=1,nrintile
                       i_elm = mod((rowsn(rintile(one)) - 1) , arr%tdim(1) ) + 1
                       !Write into destiation, both for a symmetric matrix
                       fort_m( rintile(one), cintile(two) ) = address(i_elm,j_elm)
                       fort_m( cintile(two), rintile(one) ) = address(i_elm,j_elm)
                    enddo
                 enddo
              else
                 do two=1,ncintile
                    j_elm = mod((colsn(cintile(two)) - 1) , arr%tdim(2) ) + 1
                    do one=1,nrintile
                       i_elm = mod((rowsn(rintile(one)) - 1) , arr%tdim(1) ) + 1
                       !Write into destiation
                       fort_m( rintile(one), cintile(two) ) = address(i_elm,j_elm)
                    enddo
                 enddo
              endif
           else
              do two=1,ncintile
                 j_elm = mod( (colsn(cintile(two)) - 1) , arr%tdim(2) ) + 1
                 call dcopy(tdim(1),address(1,j_elm),1,fort_m(1+offs(1),cintile(two)),1)
              enddo
           endif

        endif

        i         = tilesn(i_tile)
        !print *,"getting tile",i,"with",maxintmp
        nelintile = get_Tsize_c(int(i),int(arr%dims),int(arr%tdim),int(arr%mode))

#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_get_tile(arr,int(i),tmp(b:e),nelintile,req = req(bidx))
#else
        call tensor_get_tile(arr,int(i),tmp(b:e),nelintile)
#endif


     enddo

     minstart = max(ntiles_get - maxintmp + 1,1)

     do i_tile=minstart, ntiles_get

        bidx = mod(i_tile-1,maxintmp)+1

        b = 1 + (bidx - 1) * arr%tsize
        e = b + arr%tsize -1

        i = tilesn(i_tile)

        call get_midx(i,tidx,arr%ntpm,mode)
        offs = tidx
        do j = 1, mode
           offs(j)=(tidx(j)-1)*arr%tdim(j)
        enddo

        tdim = get_Tsize_m(int(i),int(arr%dims),int(arr%tdim),int(mode))
        nelintile = product(tdim)

        ncintile = 0
        do two = 1,size(colsn)
           if( ((colsn(two) - 1) / arr%tdim(2)) + 1  == tidx(2) )then
              ncintile = ncintile + 1
              cintile(ncintile) = two
           endif
        enddo
        if (present(rowsn)) then
           nrintile = 0
           do one = 1,size(rowsn)
              if( ((rowsn(one) - 1) / arr%tdim(1)) + 1  == tidx(1) )then
                 nrintile = nrintile + 1
                 rintile(nrintile) = one
              endif
           enddo
        endif

#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_mpi_wait(req(bidx))
#else
        if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
           call tensor_flush_win(arr,gtidx=i)
#else
           call tensor_flush_win(arr,gtidx=i,local=.false.,only_owner=.true.)
#endif
        else
           if(.not.arr%lock_set(i)) call tensor_status_quit("ERROR(tensor_fetch_cols): lock has to be set here 2!",-1)
           call tensor_unlock_win(arr,i)
        endif
#endif
        address(1:tdim(1),1:tdim(2)) => tmp(b:b+nelintile-1)

        if (present(rowsn)) then
           do two=1,ncintile
              j_elm = mod((colsn(cintile(two)) - 1) , arr%tdim(2) ) + 1
              do one=1,nrintile
                 i_elm = mod((rowsn(rintile(one)) - 1) , arr%tdim(1) ) + 1
                 fort_m( rintile(one), cintile(two) ) = address(i_elm,j_elm)
                 if(symm) fort_m( cintile(two), rintile(one) ) = address(i_elm,j_elm)
              enddo
           enddo
        else
           do two=1,ncintile
              j_elm = mod((colsn(cintile(two)) - 1) , arr%tdim(2) ) + 1
              !print *,"copyint column",j_elm,"to=",cintile(two),offs
              call dcopy(tdim(1),address(1,j_elm),1,fort_m(1+offs(1),cintile(two)),1)
           enddo
        endif

     enddo

     call tensor_free_mem(tilesn)
     if (present(rowsn)) call tensor_free_mem(rintile)

     if(internal_alloc)then; call tensor_free_mem(tmp); else; tmp  => null(); endif

#ifdef USE_REQUEST_MPI3_ROUTINES
     call tensor_free_mem(req)
#endif

     if( alloc_in_dummy .and. lock_was_not_set )call tensor_unlock_wins(arr, all_nodes = .true. )
     if( .not. alloc_in_dummy )then
        do i = 1, arr%nwins
           if(arr%lock_set(i))call tensor_status_quit("ERROR(tensor_fetch_cols) a window is not freed",-1)
        enddo
     endif
#else
     call tensor_status_quit('ERROR(tensor_fetch_cols):this routine is MPI only',-1)
#endif
  end subroutine tensor_fetch_cols

  subroutine tensor_set_label(T,label)
     class(tensor), intent(inout)  :: T
     character*(*), intent(in)     :: label

     character(tensor_name_length) :: lab

     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me

     write(lab,*) trim(label)

#ifdef VAR_MPI
     if(T%itype==TT_TILED_DIST.or.T%itype==TT_TILED_REPL.or.T%itype==TT_REPLICATED)then
        if(T%access_type==AT_MASTER_ACCESS.and.me==root)then
           call pdm_tensor_sync(JOB_TENSOR_SET_LABEL,T)
           call tensor_buffer(lab,init_size=tensor_name_length, root=root, comm=tensor_work_comm)
           call tensor_buffer_finalize()
        endif
     endif
#endif

     T%label = adjustl(trim(lab))

  end subroutine tensor_set_label
end module tensor_pdm_operations_advanced_module
