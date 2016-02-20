!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains the tile accumulation routines
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module TiledDistributedTensor_acc_tile_module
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
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: this interface provides a simple access to the necessary rouines for
  !        tile accumulation for the new and old tensor types
  interface TiledDistributedTensor_acc_tile
     module procedure TiledDistributedTensor_acct44_c,&
                     &TiledDistributedTensor_acct48_c,&
                     &TiledDistributedTensor_acct84_c,&
                     &TiledDistributedTensor_acct88_c,&
                     &TiledDistributedTensor_acctile_modeidx_c
  end interface TiledDistributedTensor_acc_tile

  ! Time used for the accumulation operation
  real(tensor_dp), save :: time_pdm_acc          = 0.0E0_tensor_dp
  ! Number of bytes transferred
  integer(kind=tensor_long_int), save :: bytes_transferred_acc = 0
  ! Number of calls to accumulate
  integer(kind=tensor_long_int), save :: nmsg_acc = 0
#endif

#ifdef VAR_MPI
  public :: TiledDistributedTensor_acc_tile
  public :: bytes_transferred_acc,time_pdm_acc,nmsg_acc
  public :: TiledDistributedTensor_acct88_c !, TiledDistributedTensor_acct88_t
#endif

  private

  contains

#ifdef VAR_MPI

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!                 ACCUMULATE TILES
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - modidx:   the mode index of the tile
  !       - fort:     the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RACCUMULATE rater than
  !                   MPI_ACCUMULATE
  !Output:
  !       - arr:      the tensor
!  subroutine TiledDistributedTensor_acctile_modeidx_t(arr,modidx,fort,nelms,flush_it,req)
!     implicit none
!     !> input array for which a tile should be accumulated
!     type(tensor),intent(in) :: arr
!     !> input, the index of the tile in modular form and the number of elements
!     integer,intent(in)  :: modidx(:),nelms
!     !> input the fortan array which should be transferred to the tile
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_long_int) :: gt
!     integer(kind=tensor_long_int) :: n
!     gt = get_cidx(modidx,arr%ntpm,arr%mode)
!     n  = nelms
!     call TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
!  end subroutine TiledDistributedTensor_acctile_modeidx_t
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   October 2015
!  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
!  !        array and a remote update of the tensor is performed with this data
!  !Input:
!  !       - glbtilenr: the combined (column major) index of the tile
!  !       - fort:      the input data for the accumulation
!  !       - nelms:     number of elements in the tile
!  !       - flush_it:  flush the window after the call to accumulate
!  !       - req:       request handle for MPI_RACCUMULATE rater than
!  !                    MPI_ACCUMULATE
!  !Output:
!  !       - arr:       the tensor
!  subroutine TiledDistributedTensor_acct44_t(arr,globtilenr,fort,nelms,flush_it,req)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer(kind=tensor_standard_int),intent(in) :: globtilenr
!     integer(kind=tensor_standard_int),intent(in) :: nelms
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_long_int) :: gt
!     integer(kind=tensor_long_int) :: n
!     gt = globtilenr
!     n  = nelms
!     call TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
!  end subroutine TiledDistributedTensor_acct44_t
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   October 2015
!  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
!  !        array and a remote update of the tensor is performed with this data
!  !Input:
!  !       - glbtilenr: the combined (column major) index of the tile
!  !       - fort:      the input data for the accumulation
!  !       - nelms:     number of elements in the tile
!  !       - flush_it:  flush the window after the call to accumulate
!  !       - req:       request handle for MPI_RACCUMULATE rater than
!  !                    MPI_ACCUMULATE
!  !Output:
!  !       - arr:       the tensor
!  subroutine TiledDistributedTensor_acct48_t(arr,globtilenr,fort,nelms,flush_it,req)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer(kind=tensor_standard_int),intent(in) :: globtilenr
!     integer(kind=tensor_long_int),intent(in) :: nelms
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_long_int) :: gt
!     integer(kind=tensor_long_int) :: n
!     gt = globtilenr
!     n  = nelms
!     call TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
!  end subroutine TiledDistributedTensor_acct48_t
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   October 2015
!  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
!  !        array and a remote update of the tensor is performed with this data
!  !Input:
!  !       - glbtilenr: the combined (column major) index of the tile
!  !       - fort:      the input data for the accumulation
!  !       - nelms:     number of elements in the tile
!  !       - flush_it:  flush the window after the call to accumulate
!  !       - req:       request handle for MPI_RACCUMULATE rater than
!  !                    MPI_ACCUMULATE
!  !Output:
!  !       - arr:       the tensor
!  subroutine TiledDistributedTensor_acct84_t(arr,globtilenr,fort,nelms,flush_it,req)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer(kind=tensor_long_int),intent(in) :: globtilenr
!     integer(kind=tensor_standard_int),intent(in) :: nelms
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_long_int) :: gt
!     integer(kind=tensor_long_int) :: n
!     gt = globtilenr
!     n  = nelms
!     call TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
!  end subroutine TiledDistributedTensor_acct84_t
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   October 2015
!  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
!  !        array and a remote update of the tensor is performed with this data
!  !Input:
!  !       - glbtilenr: the combined (column major) index of the tile
!  !       - fort:      the input data for the accumulation
!  !       - nelms:     number of elements in the tile
!  !       - flush_it:  flush the window after the call to accumulate
!  !       - req:       request handle for MPI_RACCUMULATE rater than
!  !                    MPI_ACCUMULATE
!  !Output:
!  !       - arr:       the tensor
!  subroutine TiledDistributedTensor_acct88_t(arr,globtilenr,fort,nelms,flush_it,req)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer(kind=tensor_long_int),intent(in) :: globtilenr
!     integer(kind=tensor_long_int),intent(in) :: nelms
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_long_int) :: gt
!     integer(kind=tensor_long_int) :: n
!     gt = globtilenr
!     n  = nelms
!     call TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,n,flush_it=flush_it,req=req)
!  end subroutine TiledDistributedTensor_acct88_t
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   October 2015
!  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
!  !        array and a remote update of the tensor is performed with this data
!  !Input:
!  !       - gt:       the combined (column major) index of the tile
!  !       - fort:     the input data for the accumulation
!  !       - nelms:    number of elements in the tile
!  !       - flush_it: flush the window after the call to accumulate
!  !       - req:      request handle for MPI_RACCUMULATE rater than
!  !                   MPI_ACCUMULATE
!  !Output:
!  !       - arr:      the tensor
!  subroutine TiledDistributedTensor_accumulate_tile_combidx(arr,gt,fort,nelms,flush_it,req)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer(kind=tensor_long_int),intent(in) :: gt
!     integer(kind=tensor_long_int),intent(in) :: nelms
!     !> input the fortan array which should be transferred to the tile
!     real(tensor_dp),intent(inout) :: fort(nelms)
!     logical, optional, intent(in) :: flush_it
!     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
!     integer(kind=tensor_mpi_kind) :: dest
!     logical :: ls
!     integer(kind=tensor_standard_int) :: dpos
!#ifdef VAR_MPI
!     integer(kind=tensor_long_int) :: p,pos,widx
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_COMM )
!#endif
!
!     call get_residence_of_tile( arr, gt, dest, dpos, p, widx)
!
!     ls = arr%lock_set(widx)
!
!     time_pdm_acc = time_pdm_acc - mpi_wtime()
!
!     if(.not.ls)call tensor_mpi_win_lock(dest,arr%wi(widx),'s')
!
!     if(present(req))then
!        call tensor_mpi_acc(fort,nelms,p,dest,arr%wi(widx),req, fl = flush_it)
!     else
!        call tensor_mpi_acc(fort,nelms,p,dest,arr%wi(widx), fl = flush_it)
!     endif
!
!     if(present(flush_it))then
!        if(flush_it) call tensor_mpi_win_flush(arr%wi(widx), rank=dest, local=.false.)
!     endif
!
!     if(.not.ls)call tensor_mpi_win_unlock(dest, arr%wi(widx))
!
!     time_pdm_acc = time_pdm_acc + mpi_wtime()
!     bytes_transferred_acc = bytes_transferred_acc + nelms * tensor_dp
!     nmsg_acc     = nmsg_acc + 1
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!#endif
!  end subroutine TiledDistributedTensor_accumulate_tile_combidx

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - modidx:   the mode index of the tile
  !       - fort:     the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RACCUMULATE rater than
  !                   MPI_ACCUMULATE
  !Output:
  !       - T:      the TiledDistributedTensor
  subroutine TiledDistributedTensor_acctile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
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
  end subroutine TiledDistributedTensor_acctile_modeidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - globtilenr: the (colum major) index of the tile
  !       - fort:       the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it:   flush the window after the call to accumulate
  !       - req:        request handle for MPI_RACCUMULATE rater than
  !                     MPI_ACCUMULATE
  !Output:
  !       - T:          the TiledDistributedTensor
  subroutine TiledDistributedTensor_acct44_c(T,globtilenr,fort,nelms,flush_it,req)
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
  end subroutine TiledDistributedTensor_acct44_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - globtilenr: the (colum major) index of the tile
  !       - fort:       the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it:   flush the window after the call to accumulate
  !       - req:        request handle for MPI_RACCUMULATE rater than
  !                     MPI_ACCUMULATE
  !Output:
  !       - T:          the TiledDistributedTensor
  subroutine TiledDistributedTensor_acct48_c(T,globtilenr,fort,nelms,flush_it,req)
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
  end subroutine TiledDistributedTensor_acct48_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - globtilenr: the (colum major) index of the tile
  !       - fort:       the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it:   flush the window after the call to accumulate
  !       - req:        request handle for MPI_RACCUMULATE rater than
  !                     MPI_ACCUMULATE
  !Output:
  !       - T:          the TiledDistributedTensor
  subroutine TiledDistributedTensor_acct84_c(T,globtilenr,fort,nelms,flush_it,req)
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
  end subroutine TiledDistributedTensor_acct84_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - globtilenr: the (colum major) index of the tile
  !       - fort:       the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it:   flush the window after the call to accumulate
  !       - req:        request handle for MPI_RACCUMULATE rater than
  !                     MPI_ACCUMULATE
  !Output:
  !       - T:          the TiledDistributedTensor
  subroutine TiledDistributedTensor_acct88_c(T,globtilenr,fort,nelms,flush_it,req)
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
  end subroutine TiledDistributedTensor_acct88_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a Tiled Distributedensor. The tile data is 
  !        given as a fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - gt:       the (colum major) index of the tile
  !       - fort:     the input data for the accumulation
  !       - nelms:    number of elements in the tile
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RACCUMULATE rater than
  !                   MPI_ACCUMULATE
  !Output:
  !       - T:        the TiledDistributedTensor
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

#else
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Dummy routine for empty compilation
   subroutine TiledDistributedTensor_acc_tile_dummy_non_mpi()
      implicit none
   end subroutine TiledDistributedTensor_acc_tile_dummy_non_mpi
#endif

end module TiledDistributedTensor_acc_tile_module
