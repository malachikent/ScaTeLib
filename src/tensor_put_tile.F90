!@file: this file contains the interfaces necessary for putting the tiles
module tensor_get_tile_module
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
  use lspdm_basic_module
  use lspdm_slave_jobs_module

  use tensor_DenseTensor_type_module
  use tensor_TiledTensor_type_module

  interface tensor_put_tile
     module procedure tensor_putt44_t,&
                     &tensor_putt48_t,&
                     &tensor_putt84_t,&
                     &tensor_putt88_t,&
                     &tensor_puttile_modeidx_t
     module procedure tensor_putt44_c,&
                     &tensor_putt48_c,&
                     &tensor_putt84_c,&
                     &tensor_putt88_c,&
                     &tensor_puttile_modeidx_c, &
                     &tensor_new_puttile_modeidx_c,&
                     &tensor_new_puttile_combidx_c
  end interface tensor_put_tile

   contains

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!                   PUT TILES
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine tensor_puttile_modeidx_t(arr,modidx,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer,intent(in) :: modidx(:),nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
        gt= get_cidx(modidx,arr%ntpm,arr%mode)
        n = nelms
        call tensor_puttile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_puttile_modeidx_t

  subroutine tensor_putt88_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int), intent(in) :: globtilenr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_puttile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt88_t
  subroutine tensor_putt84_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int), intent(in) :: globtilenr
     integer(kind=tensor_standard_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_puttile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt84_t
  subroutine tensor_putt48_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_standard_int), intent(in) :: globtilenr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_puttile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt48_t
  subroutine tensor_putt44_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_standard_int), intent(in) :: globtilenr
     integer(kind=tensor_standard_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_puttile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt44_t
  subroutine tensor_new_puttile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
     implicit none
     class(tensor_new),intent(in) :: T
     integer,intent(in) :: modidx(:),nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     type(BasicTensor), pointer :: Tp
     Tp => T%p
     select type(Tp)
     type is (TiledDistributedTensor)
        call tensor_puttile_modeidx_c(Tp,modidx,fort,nelms,flush_it=flush_it,req=req)
     end select
  end subroutine tensor_new_puttile_modeidx_c
  subroutine tensor_new_puttile_combidx_c(T,cidx,fort,nelms,flush_it,req)
     implicit none
     class(tensor_new),intent(in) ::T
     integer,intent(in) :: cidx, nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout),optional :: req
     logical :: ls
     integer(kind=tensor_long_int) :: cidx8, nelms8
     type(BasicTensor), pointer :: Tp
     Tp => T%p
     select type(Tp)
     type is (TiledDistributedTensor)
        cidx8  = cidx
        nelms8 = nelms
        call tensor_putt88_c(Tp,cidx8,fort,nelms8,flush_it=flush_it,req=req)
     end select
  end subroutine tensor_new_puttile_combidx_c
  subroutine tensor_puttile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer,intent(in) :: modidx(:),nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n

     gt= get_cidx(modidx,T%ntpm,T%mode)
     n = nelms
     call TiledDistributedTensor_puttile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_puttile_modeidx_c

  subroutine tensor_putt88_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_long_int), intent(in) :: globtilenr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_puttile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt88_c
  subroutine tensor_putt84_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_long_int), intent(in) :: globtilenr
     integer(kind=tensor_standard_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_puttile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt84_c
  subroutine tensor_putt48_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_standard_int), intent(in) :: globtilenr
     integer(kind=tensor_long_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_puttile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt48_c
  subroutine tensor_putt44_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_standard_int), intent(in) :: globtilenr
     integer(kind=tensor_standard_int), intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_puttile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_putt44_c

  subroutine tensor_puttile_combidx(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     logical :: ls
     integer(kind=tensor_mpi_kind) :: dest
     integer :: pos,dpos
     integer(kind=tensor_long_int) :: p,widx
     integer(kind=tensor_standard_int) :: gt
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     gt = globtilenr

     call get_residence_of_tile(arr,gt,dest,dpos,p,widx)

     ls = arr%lock_set(widx)

     time_pdm_put          = time_pdm_put - mpi_wtime()

     if(.not.ls)call tensor_mpi_win_lock(dest,arr%wi(widx),'s')

     if(present(req))then
        call tensor_mpi_put(fort,nelms,p,dest,arr%wi(widx),req, fl = flush_it)
     else
        call tensor_mpi_put(fort,nelms,p,dest,arr%wi(widx), fl = flush_it)
     endif

     if(present(flush_it))then
        if(flush_it) call tensor_mpi_win_flush(arr%wi(widx), rank=dest, local=.false.)
     endif

     if(.not.ls)call tensor_mpi_win_unlock(dest,arr%wi(widx))

     time_pdm_put          = time_pdm_put + mpi_wtime()
     bytes_transferred_put = bytes_transferred_put + nelms * tensor_dp
     nmsg_put              = nmsg_put + 1

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_puttile_combidx
  subroutine TiledDistributedTensor_puttile_combidx(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     logical :: ls
     integer(kind=tensor_mpi_kind) :: dest
     integer :: pos,dpos
     integer(kind=tensor_long_int) :: p,widx
     integer(kind=tensor_standard_int) :: gt
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     gt = globtilenr

     nnod8 = T%mpi%nnod
     offs8 = T%mpi%offset
     tsze8 = T%tsize
     gt8   = globtilenr

     call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)

     dest = node8
     dpos = pos8
     p    = idx8
     widx = widx8

     ls = T%lock_set(widx)

     time_pdm_put = time_pdm_put - mpi_wtime()

     if(.not.ls)call tensor_mpi_win_lock(dest,T%wi(widx),'s')

     if(present(req))then
        call tensor_mpi_put(fort,nelms,p,dest,T%wi(widx),req, fl = flush_it)
     else
        call tensor_mpi_put(fort,nelms,p,dest,T%wi(widx), fl = flush_it)
     endif

     if(present(flush_it))then
        if(flush_it) call tensor_mpi_win_flush(T%wi(widx), rank=dest, local=.false.)
     endif

     if(.not.ls)call tensor_mpi_win_unlock(dest,T%wi(widx))

     time_pdm_put          = time_pdm_put + mpi_wtime()
     bytes_transferred_put = bytes_transferred_put + nelms * tensor_dp
     nmsg_put              = nmsg_put + 1

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine TiledDistributedTensor_puttile_combidx
end module tensor_get_tile_module
