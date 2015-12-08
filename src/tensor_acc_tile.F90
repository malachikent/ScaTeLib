!@file: this file contains the interfaces necessary for accumulating the tiles
module tensor_acc_tile_module
use tensor_type_def_module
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

#ifdef VAR_MPI
  interface tensor_acc_tile
     module procedure tensor_acct44_t,&
                     &tensor_acct48_t,&
                     &tensor_acct84_t,&
                     &tensor_acct88_t,&
                     &tensor_acctile_modeidx_t
#ifdef VAR_TENSOR_CLASS
     module procedure tensor_acct44_c,&
                     &tensor_acct48_c,&
                     &tensor_acct84_c,&
                     &tensor_acct88_c,&
                     &tensor_acctile_modeidx_c
#endif
  end interface tensor_acc_tile

  real(tensor_dp), save :: time_pdm_acc          = 0.0E0_tensor_dp
  integer(kind=tensor_long_int), save :: bytes_transferred_acc = 0
  integer(kind=tensor_long_int), save :: nmsg_acc = 0
#endif

  public :: tensor_acc_tile
  public :: bytes_transferred_acc,time_pdm_acc,nmsg_acc
  public :: tensor_acct88_c, tensor_acct88_t
  private
  contains

#ifdef VAR_MPI

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!                 ACCUMULATE TILES
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> \brief direct communication routine for the accumulation of arrays,
  !> interface to the combined index routine
  !> \author Patrick Ettenhuber
  subroutine tensor_acctile_modeidx_t(arr,modidx,fort,nelms,flush_it,req)
     implicit none
     !> input array for which a tile should be accumulated
     type(tensor),intent(in) :: arr
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)  :: modidx(:),nelms
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = get_cidx(modidx,arr%ntpm,arr%mode)
     n  = nelms
     call tensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acctile_modeidx_t
  subroutine tensor_acct44_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_standard_int),intent(in) :: globtilenr
     integer(kind=tensor_standard_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct44_t
  subroutine tensor_acct48_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_standard_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct48_t
  subroutine tensor_acct84_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_standard_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct84_t
  subroutine tensor_acct88_t(arr,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call tensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct88_t
  subroutine tensor_accumulate_tile_combidx(arr,gt,fort,nelms,flush_it,req)
     implicit none
     type(tensor),intent(in) :: arr
     integer(kind=tensor_long_int),intent(in) :: gt
     integer(kind=tensor_long_int),intent(in) :: nelms
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_mpi_kind) :: dest
     logical :: ls
     integer(kind=tensor_standard_int) :: dpos
#ifdef VAR_MPI
     integer(kind=tensor_long_int) :: p,pos,widx
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif

     call get_residence_of_tile( arr, gt, dest, dpos, p, widx)

     ls = arr%lock_set(widx)

     time_pdm_acc = time_pdm_acc - mpi_wtime()

     if(.not.ls)call tensor_mpi_win_lock(dest,arr%wi(widx),'s')

     if(present(req))then
        call tensor_mpi_acc(fort,nelms,p,dest,arr%wi(widx),req, fl = flush_it)
     else
        call tensor_mpi_acc(fort,nelms,p,dest,arr%wi(widx), fl = flush_it)
     endif

     if(present(flush_it))then
        if(flush_it) call tensor_mpi_win_flush(arr%wi(widx), rank=dest, local=.false.)
     endif

     if(.not.ls)call tensor_mpi_win_unlock(dest, arr%wi(widx))

     time_pdm_acc = time_pdm_acc + mpi_wtime()
     bytes_transferred_acc = bytes_transferred_acc + nelms * tensor_dp
     nmsg_acc     = nmsg_acc + 1

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine tensor_accumulate_tile_combidx

#ifdef VAR_TENSOR_CLASS
  subroutine tensor_acctile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
     implicit none
     !> input array for which a tile should be accumulated
     type(TiledDistributedTensor),intent(in) :: T
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)  :: modidx(:),nelms
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = get_cidx(modidx,T%ntpm,T%mode)
     n  = nelms
     call TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acctile_modeidx_c
  subroutine tensor_acct44_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_standard_int),intent(in) :: globtilenr
     integer(kind=tensor_standard_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct44_c
  subroutine tensor_acct48_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_standard_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct48_c
  subroutine tensor_acct84_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_standard_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct84_c
  subroutine tensor_acct88_c(T,globtilenr,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor),intent(in) :: T
     integer(kind=tensor_long_int),intent(in) :: globtilenr
     integer(kind=tensor_long_int),intent(in) :: nelms
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_long_int) :: gt
     integer(kind=tensor_long_int) :: n
     gt = globtilenr
     n  = nelms
     call TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,n,flush_it=flush_it,req=req)
  end subroutine tensor_acct88_c
  subroutine TiledDistributedTensor_accumulate_tile_combidx(T,gt,fort,nelms,flush_it,req)
     implicit none
     type(TiledDistributedTensor), intent(in) :: T
     integer(kind=tensor_long_int),intent(in) :: gt
     integer(kind=tensor_long_int),intent(in) :: nelms
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(nelms)
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer(kind=tensor_mpi_kind) :: dest
     logical :: ls
     integer(kind=tensor_standard_int) :: dpos
     integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
#ifdef VAR_MPI
     integer(kind=tensor_long_int) :: p,pos,widx
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif


     nnod8 = T%mpi%nnod
     offs8 = T%mpi%offset
     tsze8 = T%tsize
     gt8   = gt

     call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)

     dest = node8
     dpos = pos8
     p    = idx8
     widx = widx8

     ls   = T%lock_set(widx)

     time_pdm_acc = time_pdm_acc - mpi_wtime()

     if(.not.ls)call tensor_mpi_win_lock(dest,T%wi(widx),'s')

     if(present(req))then
        call tensor_mpi_acc(fort,nelms,p,dest,T%wi(widx),req, fl = flush_it)
     else
        call tensor_mpi_acc(fort,nelms,p,dest,T%wi(widx), fl = flush_it)
     endif

     if(present(flush_it))then
        if(flush_it) call tensor_mpi_win_flush(T%wi(widx), rank=dest, local=.false.)
     endif

     if(.not.ls)call tensor_mpi_win_unlock(dest, T%wi(widx))

     time_pdm_acc = time_pdm_acc + mpi_wtime()
     bytes_transferred_acc = bytes_transferred_acc + nelms * tensor_dp
     nmsg_acc     = nmsg_acc + 1

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
#endif
  end subroutine TiledDistributedTensor_accumulate_tile_combidx
#endif

#else
   subroutine tensor_acc_tile_dummy_non_mpi()
      implicit none
   end subroutine tensor_acc_tile_dummy_non_mpi
#endif

end module tensor_acc_tile_module
