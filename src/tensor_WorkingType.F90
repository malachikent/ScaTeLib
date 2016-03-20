!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains the interface tensor for the new types and the
!           associated class functions 
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module tensor_WorkingType_module
use tensor_pdm_basic_module
use tensor_type_def_module
use tensor_error_handler

use tensor_parameters_module
use tensor_counters_module
use tensor_type_allocator_module
use tensor_mpi_interface_module
use reorder_frontend_module
use tensor_pdm_operations_simple_module

use tensor_blas1_like_module
use tensor_DenseTensor_type_module
use tensor_TiledTensor_type_module

#ifdef VAR_MPI
use TiledDistributedTensor_get_tile_module
use TiledDistributedTensor_put_tile_module
use TiledDistributedTensor_acc_tile_module
#endif

type, extends(BasicWorkingTypeTensor) :: tensor
   character :: void
!   contains
!   procedure :: get_nelms               => tensor_get_nelms
!   procedure :: get_mode                => tensor_get_mode
!   procedure :: get_dims                => tensor_get_dims
!   procedure :: get_tdim                => tensor_get_tdim
!   procedure :: get_ntpm                => tensor_get_ntpm
!!   procedure :: get_dims_idx            => tensor_get_dims_idx
!!   procedure :: get_tdim_idx            => tensor_get_tdim_idx
!!   procedure :: get_ntpm_idx            => tensor_get_ntpm_idx
!   procedure :: get_nlti                => tensor_get_nlti
!   procedure :: get_elm                 => tensor_get_elm
!   procedure :: set_elm                 => tensor_set_elm
!   !procedure :: set_data                => tensor_set_data
!   procedure :: init_dense              => tensor_init_Dense
!   procedure :: init_tiled              => tensor_init_Tiled
!   procedure :: print_tiles             => tensor_print_tiles
!   procedure :: norm                    => tensor_norm
!   procedure :: zero                    => tensor_zero
!   procedure :: random                  => tensor_random
!   procedure :: assoc                   => tensor_assoc
!   procedure :: deassoc                 => tensor_deassoc
!   procedure :: get_addr                => tensor_get_addresses
!   procedure :: is_TiledDistributed     => tensor_is_TiledDistributed
!   procedure :: is_TiledReplicated      => tensor_is_TiledReplicated
!   procedure :: is_Dense                => tensor_is_Dense
!   procedure :: is_DenseReplicated      => tensor_is_DenseReplicated
!   procedure :: data_ptr                => tensor_get_data_ptr
!   procedure :: tile_acc                => tensor_acctile_combidx_c
!   procedure :: tile_put                => tensor_puttile_combidx_c
!   procedure :: tile_get                => tensor_gettile_combidx_c
!   procedure :: sync_replicated         => tensor_sync_replicated
!#ifdef VAR_MPI
!!   procedure :: get_mpi_offset          => tensor_get_mpi_offset
!   procedure :: ainit_tiled_replicated  => tensor_ainit_TiledReplicated
!   procedure :: minit_tiled_replicated  => tensor_minit_TiledReplicated
!   procedure :: ainit_tiled_distributed => tensor_ainit_TiledDistributed
!   procedure :: minit_tiled_distributed => tensor_minit_TiledDistributed
!   procedure :: switch_access           => tensor_switch_access
!   procedure :: identify                => tensor_identify
!   procedure :: set_access_type         => tensor_set_access_type
!   procedure :: get_access_type         => tensor_get_access_type
!   procedure :: get_access_type_str     => tensor_get_access_type_str
!   procedure :: scatter                 => tensor_scatter
!   procedure :: gather                  => tensor_gather
!   procedure :: flush_win               => tensor_flush_win
!   procedure :: lock_wins               => tensor_lock_wins
!   procedure :: unlock_wins             => tensor_unlock_wins
!   procedure :: lock_local_wins         => tensor_lock_local_wins
!   procedure :: unlock_local_wins       => tensor_unlock_local_wins
!   procedure :: tile_loc                => tensor_get_residence_of_tile
!   procedure :: local_tile_gt           => tensor_local_tile_gt
!   procedure :: local_tile_dims         => tensor_local_tile_dims
!!   procedure :: local_tile_dims_idx     => tensor_local_tile_dims_idx
!   procedure :: local_tile_ptr          => tensor_local_tile_ptr
!   procedure :: tile_lock_win           => tensor_tile_lock_win
!   procedure :: tile_unlock_win         => tensor_tile_unlock_win
!#endif
!   procedure :: free => tensor_free
end type tensor


public :: tensor
public :: tensor_init_Dense
public :: tensor_init_Tiled
public :: tensor_minit_DenseReplicated
public :: tensor_ainit_DenseReplicated
public :: tensor_ainit_TiledReplicated
public :: tensor_minit_TiledReplicated
public :: tensor_ainit_TiledDistributed
public :: tensor_minit_TiledDistributed
public :: tensor_free
public :: tensor_get_bg
public :: tensor_get_nelms
public :: tensor_get_mode
public :: tensor_get_dims
public :: tensor_get_tdim
public :: tensor_get_actd
public :: tensor_get_amtd
public :: tensor_get_tsze
public :: tensor_get_ntpm
public :: tensor_get_dims_idx
public :: tensor_get_tdim_idx
public :: tensor_get_ntpm_idx
public :: tensor_get_nlti
public :: tensor_get_nti
public :: tensor_get_elm
public :: tensor_set_elm
public :: tensor_upd_elm
public :: tensor_get_win
public :: tensor_set_win_locked
public :: tensor_get_win_locked
!public :: tensor_set_data
public :: tensor_print_tiles
public :: tensor_norm
public :: tensor_zero
public :: tensor_random
public :: tensor_assoc
public :: tensor_deassoc
public :: tensor_identical
public :: tensor_get_address
public :: tensor_get_addresses
public :: tensor_is_TiledDistributed
public :: tensor_is_TiledReplicated
public :: tensor_is_initialized
public :: tensor_is_Dense
public :: tensor_is_DenseReplicated
public :: tensor_get_data_ptr
public :: tensor_sync_replicated
public :: tensor_get_offset
public :: tensor_switch_access
public :: tensor_identify
public :: tensor_get_type
public :: tensor_get_type_str
public :: tensor_set_access_type
public :: tensor_get_access_type
public :: tensor_get_access_type_str
public :: tensor_scatter
public :: tensor_gather
public :: tensor_flush_win
public :: tensor_lock_win
public :: tensor_unlock_win
public :: tensor_lock_wins
public :: tensor_unlock_wins
public :: tensor_lock_local_wins
public :: tensor_unlock_local_wins
public :: tensor_get_residence_of_tile
public :: tensor_local_tile_gt
public :: tensor_local_tile_dims
public :: tensor_local_tile_nelms
public :: tensor_local_tile_dims_idx
public :: tensor_local_tile_ptr
public :: tensor_tile_lock_win
public :: tensor_get_tile
public :: tensor_put_tile
public :: tensor_acc_tile
public :: tensor_get_filename
public :: tensor_get_label
public :: tensor_set_label
public :: BasicTensor_get_filename
public :: BasicTensor_get_label
public :: BasicTensor_get_nlti
public :: BasicTensor_get_ntpm
public :: BasicTensor_local_tile_gt
public :: BasicTensor_local_tile_dims
public :: BasicTensor_local_tile_dims_idx
public :: BasicTensor_get_win_locked
public :: BasicTensor_init_Dense
public :: SweetTensor_cp_data
public :: get_residence_of_tile
public :: tensor_bcast_data
public :: BasicTensor_random
private

#ifdef VAR_MPI

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Wrapper for getting a tile from a tensor
  interface tensor_get_tile
     module procedure tensor_gettile_modeidx_c,tensor_gettile_combidx_c 
  end interface tensor_get_tile
  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Wrapper for putting a tile into a tensor
  interface tensor_put_tile
     module procedure tensor_puttile_modeidx_c,tensor_puttile_combidx_c 
  end interface tensor_put_tile
  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Wrapper for accumulating a tile in a tensor
  interface tensor_acc_tile
     module procedure tensor_acctile_modeidx_c,tensor_acctile_combidx_c 
  end interface tensor_acc_tile
  #endif
  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: calcualte (actual) tile dimensions, wrapper 
  !        to get_Tsize for the general user, where 
  !        input is a tensor
  !Input:
  !       - self: the tensor
  !       - tidx: the global tile index
  !Output:
  !       - tdim: the (actual) tile dimensions
  interface tensor_get_amtd
     module procedure tensor_get_amtd_c,tensor_get_amtd_m
  end interface tensor_get_amtd
  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: calcualte (actual) tile size, wrapper 
  !        to get_Tsize for the general user, where 
  !        input is a tensor
  !Input:
  !       - self: the tensor
  !       - tidx: the global tile index
  !Output:
  !       - tdim: the (actual) tile size
  interface tensor_get_actd
     module procedure tensor_get_actd_c,tensor_get_actd_m
  end interface tensor_get_actd

!calculate the storage parameters of a tile
interface get_residence_of_tile
   module procedure get_residence_of_tile44444, &
                  & get_residence_of_tile44448, &
                  & get_residence_of_tile44484, &
                  & get_residence_of_tile44488, &
                  & get_residence_of_tile44844, &
                  & get_residence_of_tile44848, &
                  & get_residence_of_tile44884, &
                  & get_residence_of_tile44888, &
                  & get_residence_of_tile48444, &
                  & get_residence_of_tile48448, &
                  & get_residence_of_tile48484, &
                  & get_residence_of_tile48488, &
                  & get_residence_of_tile48844, &
                  & get_residence_of_tile48848, &
                  & get_residence_of_tile48884, &
                  & get_residence_of_tile48888, &
                  & get_residence_of_tile84444, &
                  & get_residence_of_tile84448, &
                  & get_residence_of_tile84484, &
                  & get_residence_of_tile84488, &
                  & get_residence_of_tile84844, &
                  & get_residence_of_tile84848, &
                  & get_residence_of_tile84884, &
                  & get_residence_of_tile84888, &
                  & get_residence_of_tile88444, &
                  & get_residence_of_tile88448, &
                  & get_residence_of_tile88484, &
                  & get_residence_of_tile88488, &
                  & get_residence_of_tile88844, &
                  & get_residence_of_tile88848, &
                  & get_residence_of_tile88884, &
                  & get_residence_of_tile88888
end interface get_residence_of_tile

contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the number of elements from a tensor
  !Input:
  !       - self:  the tensor
  !Output:
  !       - nelms: number of elements in the tensor
  pure function tensor_get_nelms(self) result(nelms)
     implicit none
     integer(tensor_long_int)  :: nelms
     class(tensor), intent(in) :: self
     nelms = BasicTensor_get_nelms(self%p)
  end function tensor_get_nelms

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the number of elements from a tensor
  !Input:
  !       - self:  the tensor
  !Output:
  !       - nelms: was it allocated on the bg buffer or not
  pure function tensor_get_bg(self) result(bg)
     implicit none
     logical                   :: bg
     class(tensor), intent(in) :: self
     bg = BasicTensor_get_bg_stat(self%p)
  end function tensor_get_bg

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the mode of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - mode: mode
  pure function tensor_get_mode(self) result(mode)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer :: mode
     mode = BasicTensor_get_mode(self%p)
  end function tensor_get_mode

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the dimensions of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - dims: dimensions
  pure function tensor_get_dims(self) result(dims)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer                   :: dims(tensor_get_mode(self))
     integer                   :: d(tensor_get_mode(self))
     ! Intel workraound
     d    = BasicTensor_get_dims(self%p,tensor_get_mode(self))
     dims = d
  end function tensor_get_dims

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the dimension of mode i of a tensor
  !Input:
  !       - self:   the tensor
  !       - modei : mode i
  !Output:
  !       - d: dimension in the mode
  pure function tensor_get_dims_idx(self,modei) result(d)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer,intent(in)            :: modei
     integer                       :: d
     integer                       :: dims(tensor_get_mode(self))
     ! Intel workraound
     dims = BasicTensor_get_dims(self%p,tensor_get_mode(self))
     d    = dims(modei)
  end function tensor_get_dims_idx

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the addresses in the persisten array of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - addr: address
  subroutine tensor_get_addresses(self,addr)
     implicit none
     class(tensor), intent(in)   :: self
     integer, intent(out)        :: addr(:)

     class(BasicTensor), pointer :: T
     call tensor_stack_push("tensor_get_addresses")

     T => self%p

     select type(T)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        addr = T%mpi%addr
     type is (TiledReplicatedTensor)
        addr = T%mpi%addr
     type is (DenseReplicatedTensor)
        addr = T%mpi%addr
#endif
     class default
        addr = -1
     end select
     call tensor_stack_pop()
  end subroutine tensor_get_addresses
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the addresses in the persisten array of a tensor
  !Input:
  !       - self: the tensor
  !       - rank: MPI rank for the node where the address is requested, default
  !               is the local mpi rank
  !Output:
  !       - addr: address
  function tensor_get_address(self,rank) result(addr)
     implicit none
     integer                       :: addr
     class(tensor), intent(in)     :: self
     integer, optional, intent(in) :: rank

     class(BasicTensor), pointer :: T
     integer(tensor_mpi_kind)    :: rnk, nnd
     call tensor_stack_push("tensor_get_address")

     call tensor_get_rank(rnk)
     call tensor_get_size(nnd)
     if(present(rank)) rnk = rank
     if(rnk>=nnd) then
        call tensor_status_quit("rank >= nnod is invalid",7353) 
     endif

     T => self%p
     select type(T)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        addr = T%mpi%addr(rnk+1)
     type is (TiledReplicatedTensor)
        addr = T%mpi%addr(rnk+1)
     type is (DenseReplicatedTensor)
        addr = T%mpi%addr(rnk+1)
#endif
     class default
        addr = -1
     end select

     call tensor_stack_pop()
  end function tensor_get_address

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the addresses in the persisten array of a tensor
  !Input:
  !       - self: the tensor
  !       - rank: MPI rank for the node where the address is requested, default
  !               is the local mpi rank
  !Output:
  !       - addr: address
  pure function tensor_identical(self,B) result(is_identical)
     implicit none
     logical                       :: is_identical
     class(tensor), intent(in)     :: self,B

     is_identical = associated(self%p,B%p)

  end function tensor_identical

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the (requested) tile dimensions of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - tdim: (requested) tile dimensions
  pure function tensor_get_tdim(self) result(tdim)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer                   :: tdim(tensor_get_mode(self))
     tdim = BasicTensor_get_tdim(self%p,tensor_get_mode(self))
  end function tensor_get_tdim

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the (requested) tile size
  !Input:
  !       - self: the tensor
  !Output:
  !       - tsze: (requested) tile size
  pure function tensor_get_tsze(self) result(tsze)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer                       :: tsze
     tsze = product(BasicTensor_get_tdim(self%p,tensor_get_mode(self)))
  end function tensor_get_tsze
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   Februar 2016
  !Intent: get the dimension of mode i of the requested tensor tile
  !Input:
  !       - self:   the tensor
  !       - modei : mode i
  !Output:
  !       - d: dimension in mode i of the requested tile size
  pure function tensor_get_tdim_idx(self,modei) result(d)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer, intent(in)           :: modei
     integer                       :: d
     integer                       :: tdim(tensor_get_mode(self))
     tdim = BasicTensor_get_tdim(self%p,tensor_get_mode(self))
     d = tdim(modei)
  end function tensor_get_tdim_idx

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the number of tiles per mode of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - ntpm: number of tiles per mode
  pure function tensor_get_ntpm(self) result(ntpm)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer                       :: ntpm(tensor_get_mode(self))
     ntpm = BasicTensor_get_ntpm(self%p,tensor_get_mode(self))
  end function tensor_get_ntpm
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   Februar 2016
  !Intent: get the dimension of mode i of the requested tensor tile
  !Input:
  !       - self:   the tensor
  !       - modei : mode i
  !Output:
  !       - n: number of tiles in mode i
  pure function tensor_get_ntpm_idx(self,modei) result(n)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer, intent(in)           :: modei
     integer                       :: n
     integer                       :: ntpm(tensor_get_mode(self))
     ntpm = BasicTensor_get_ntpm(self%p,tensor_get_mode(self))
     n = ntpm(modei)
  end function tensor_get_ntpm_idx

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the number of local (on the current node) tiles of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - nlti: number of local tiles
  pure function tensor_get_nlti(self) result(nlti)
     implicit none
     !> the tensor to free
     class(tensor), intent(in) :: self
     integer                       :: nlti
     nlti = BasicTensor_get_nlti(self%p)
  end function tensor_get_nlti
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the total number of tiles of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - nti: number of tiles
  pure function tensor_get_nti(self) result(nti)
     implicit none
     class(tensor), intent(in) :: self
     integer                       :: nti
     nti = BasicTensor_get_nti(self%p)
  end function tensor_get_nti

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the global tile index from a local tile index of a tensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !Output:
  !       - gt:     global tile index
  pure function tensor_local_tile_gt(self,lt_idx) result(gt)
     implicit none
     integer                   :: gt
     class(tensor), intent(in) :: self
     integer,       intent(in) :: lt_idx
     gt = BasicTensor_local_tile_gt(self%p,lt_idx)
  end function tensor_local_tile_gt

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the (actual) dimensions of a local 
  !        (on the current node) tile of a tensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !Output:
  !       - dims:   the actual tile dimensions
  pure function tensor_local_tile_dims(self,lt_idx) result(dims)
     implicit none
     integer :: dims(tensor_get_mode(self))
     class(tensor), intent(in) :: self
     integer,intent(in)        :: lt_idx

     integer :: d(tensor_get_mode(self))
     ! Intel workaround
     d    = BasicTensor_local_tile_dims(self%p,lt_idx)
     dims = d
  end function tensor_local_tile_dims

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the (actual) nuber of elements of a local (on the current node) tile of a tensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !Output:
  !       - nelms:   the actual tile dimensions
  pure function tensor_local_tile_nelms(self,lt_idx) result(nelms)
     implicit none
     integer(tensor_long_int)      :: nelms
     class(tensor), intent(in) :: self
     integer,intent(in)            :: lt_idx
     integer :: dims(tensor_get_mode(self))
     dims  = BasicTensor_local_tile_dims(self%p,lt_idx)
     nelms = product(dims)
  end function tensor_local_tile_nelms

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the (actual) mode i dimension of a local (on the current node) tile of a tensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !       - imode:  mode i of the dimension array to be returned
  !Output:
  !       - d:      the actual tile dimension of mode i
  pure function tensor_local_tile_dims_idx(self,lt_idx,imode) result(d)
     implicit none
     integer                   :: d
     class(tensor), intent(in) :: self
     integer,intent(in)        :: lt_idx, imode
     d = BasicTensor_local_tile_dims_idx(self%p,lt_idx,imode)
  end function tensor_local_tile_dims_idx

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get a pointer to a local (on the current node) 
  !        tile of a tensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !Output:
  !       - ptr:   the pointer
  function tensor_local_tile_ptr(self,lt_idx) result(ptr)
     implicit none
     real(tensor_dp), pointer  :: ptr(:)
     class(tensor), intent(in) :: self
     integer,       intent(in) :: lt_idx
     ptr => BasicTensor_local_tile_ptr(self%p,lt_idx)
  end function tensor_local_tile_ptr

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get a pointer to all the (local) data stored for a tensor
  !Input:
  !       - self:   the tensor
  !Output:
  !       - ptr:   the pointer
  function tensor_get_data_ptr(self) result(ptr)
     implicit none
     real(tensor_dp), pointer    :: ptr(:)
     class(tensor),   intent(in) :: self
     ptr => BasicTensor_get_data_ptr(self%p)
  end function tensor_get_data_ptr

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get an element from a tensor
  !Input:
  !       - idx:  the modal index of the element to get
  !Output:
  !       - self: the tensor
  !       - elm:  the element
  function tensor_get_elm(self,idx) result(elm)
     implicit none
     real(tensor_dp)              :: elm
     class(tensor)                :: self
     integer,       intent(in)    :: idx(:)
     elm = tensor_get_element_basic(self%p,idx)
  end function tensor_get_elm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: set an element in a tensor
  !Input:
  !       - idx:  the modal index of the element to set
  !       - elm:  the element to set
  !Output:
  !       - self: the tensor
  subroutine tensor_set_elm(self,idx,elm)
     implicit none
     class(tensor),   intent(inout) :: self
     integer,         intent(in)    :: idx(:)
     real(tensor_dp), intent(in)    :: elm
     call tensor_set_element_basic(self%p,idx,elm)
  end subroutine tensor_set_elm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: update an element in a tensor as self .op. elm
  !Input:
  !       - idx:  the modal index of the element to set
  !       - elm:  the element to set
  !       - op:   an operator specification
  !Output:
  !       - self: the tensor
  subroutine tensor_upd_elm(self,idx,elm,op)
     implicit none
     class(tensor)                         :: self
     integer,         intent(in)           :: idx(:)
     character,       intent(in), optional :: op
     real(tensor_dp), intent(in)           :: elm

     character :: o

     o = '+'
     if(present(op)) o = op

     call tensor_stack_push("tensor_upd_elm op="//o)
  
     select case(o)
     case('+')
        !TODO: Implement an accumulate verion!
        call tensor_set_element_basic(self%p,idx,tensor_get_element_basic(self%p,idx)+elm)
     case('-')
        !TODO: Implement an accumulate verion!
        call tensor_set_element_basic(self%p,idx,tensor_get_element_basic(self%p,idx)-elm)
     case('*')
        call tensor_set_element_basic(self%p,idx,tensor_get_element_basic(self%p,idx)*elm)
     case('/')
        call tensor_set_element_basic(self%p,idx,tensor_get_element_basic(self%p,idx)/elm)
     !case('_')
     !   call tensor_set_element_basic(self%p,idx,elm-tensor_get_element_basic(self%p,idx))
     !case('\')
     !   call tensor_set_element_basic(self%p,idx,elm/tensor_get_element_basic(self%p,idx))
     case default
        call tensor_status_quit("unkown operator, allowed choices are + - * /",7353)
     end select

     call tensor_stack_pop()
  end subroutine tensor_upd_elm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize the tensor as dense
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine tensor_init_Dense(self,dims,bg)
    implicit none
    class(tensor)             :: self
    integer, intent(in)           :: dims(:)
    logical, intent(in), optional :: bg 
    call tensor_stack_push("tensor_init_Dense")

    call BasicTensor_init_Dense(self%p,dims,bg=bg)

    call tensor_stack_pop()
  end subroutine tensor_init_Dense

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: initialize the tensor as Dense Replicated in all access phase
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine tensor_ainit_DenseReplicated(self,dims,bg)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    logical, intent(in), optional :: bg 

    integer :: mode
    
    mode = size(dims)

#ifdef VAR_MPI
    call BasicTensor_ainit_DenseReplicated(self%p,dims,mode,bg=bg)
#endif

  end subroutine tensor_ainit_DenseReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: initialize the tensor as Dense Replicated in master access phase
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine tensor_minit_DenseReplicated(self,dims,bg)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    logical, intent(in), optional :: bg 

    integer :: mode
    
    mode = size(dims)

#ifdef VAR_MPI
    call BasicTensor_minit_DenseReplicated(self%p,dims,mode,bg=bg)
#endif

  end subroutine tensor_minit_DenseReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize the tensor as tiled
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - tdim: segment length of the tiles in each 
  !               mode (tile dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine  tensor_init_Tiled(self,dims,tdim,bg)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 

    call BasicTensor_init_Tiled(self%p,dims,tdim=tdim,bg=bg)

  end subroutine tensor_init_Tiled

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: free all tensors types
  !Output:
  !       - self: the tensor
  subroutine  tensor_free(self)
    implicit none
    class(tensor), intent(inout) :: self
    call tensor_stack_push("tensor_free with: "//trim(tensor_get_label(self)))

    call tensor_free_p(self%p)

    call tensor_stack_pop()
  end subroutine tensor_free

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: print all tiles of a tensor
  !Output:
  !       - self: the tensor
  subroutine  tensor_print_tiles(self)
     implicit none
     !> the tensor to free
     class(tensor) :: self
     call tensor_print_tiles_p(self%p)
  end subroutine tensor_print_tiles

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: calculate an lp-norm elm of the (vecorized) tensor with 
  !        $norm =  \sum{i}^{all elements} |e_i|^x ^{1/x}$, $x$ is
  !        optional, and the 2-norm is the standard output
  !Input:
  !       - self: the tensor
  !       - x:    the factor describe above, optional, standard x=2
  !Output:
  !       - elm: the norm
  function tensor_norm(self,x) result(elm)
     implicit none
     class(tensor),   intent(in)           :: self
     real(tensor_dp)                       :: elm
     real(tensor_dp), intent(in), optional :: x
     call tensor_stack_push("tensor_norm")
     elm = BasicTensor_norm(self%p,x=x)
     call tensor_stack_pop()
  end function tensor_norm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: zero a tensor
  !Output:
  !       - self: the tensor
  subroutine tensor_zero(self)
     implicit none
     class(tensor), intent(inout) :: self
     call tensor_stack_push("tensor_zero")

     call BasicTensor_zero(self%p)

     call tensor_stack_pop()
  end subroutine tensor_zero

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: fill a tensor with random numbers
  !Output:
  !       - self: the tensor
  subroutine tensor_random(self)
     implicit none
     class(tensor), intent(inout) :: self
     call tensor_stack_push("tensor_random")

     call BasicTensor_random(self%p)

     call tensor_stack_pop()
  end subroutine tensor_random

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: automatically switch the access type of a tensor. This routine needs
  !        to be called collectively by all nodes at the same time. If the
  !        tensor is at the beginning:
  !        AT_Master: the master will send information to the slaves
  !                          where the tensor will be identified from the
  !                          persistent array, all will set AT_All for
  !                          the tensor at the exit of this routine
  !        AT_All:    The slaves will nullify the tensor pointer in the
  !                          tensor structure and before exit the access
  !                          type AT_Master will be set on all nodes
  !        Note that this routine is tensor_buffer aware, i.e. if a buffer is
  !        initialized when the routine is called, it will just utilize the
  !        tensor_buffer for all necessary communication purposes
  !Output:
  !       - self: the tensor
  subroutine tensor_switch_access(self)
    implicit none
    !> output  tensor
    class(tensor) :: self
    if(associated(self%p))then
       call tensor_stack_push("tensor_switch_access:"//trim(tensor_get_label(self)))
    else
       call tensor_stack_push("tensor_switch_access slave")
    endif

#ifdef VAR_MPI
    call BasicTensor_switch_access(self%p)
#endif

    call tensor_stack_pop()
  end subroutine tensor_switch_access

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: the master will send information to the slaves where the tensor 
  !        will be identified from the persistent array.
  !        Note that this routine is tensor_buffer aware, i.e. if a buffer is
  !        initialized when the routine is called, it will just utilize the
  !        tensor_buffer for all necessary communication purposes
  !Output:
  !       - self: the tensor
  subroutine tensor_identify(self)
    implicit none
    !> output  tensor
    class(tensor) :: self

#ifdef VAR_MPI
    call BasicTensor_identify(self%p)
#endif

  end subroutine tensor_identify

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: associate a fortan dense type with a tensor
  !Input:
  !       - fort: the double precision fortran array
  !       - dims: the dimension information of how to interpret the data in
  !               fort
  !       - label: label the tensor
  !Output:
  !       - self: the tensor
  subroutine tensor_assoc(self,fort,dims,label)
    implicit none
    !> output  tensor
    class(tensor)           :: self
    integer, intent(in)     :: dims(:)
    real(tensor_dp), target :: fort(product(dims))
    character*(*), intent(in), optional :: label
    call tensor_stack_push("tensor_assoc")

    call DenseTensor_assoc_main(self%p,fort,dims)

    if(present( label )) call tensor_set_label(self,label)

    call tensor_stack_pop()
  end subroutine tensor_assoc

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: deassociate a fortan dense type from a tensor
  !Input:
  !       - fort: the double precision fortran array
  !       - dims: the dimension information of how to interpret the data in
  !               fort
  !Output:
  !       - self: the tensor
  subroutine tensor_deassoc(self)
    implicit none
    !> output  tensor
    class(tensor) :: self
    call tensor_stack_push("tensor_deassoc")

    call tensor_deassoc_p(self%p)

    call tensor_stack_pop()
  end subroutine tensor_deassoc

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: check if tensor is tiled distributed
  !Input:
  !       - self:    The tensor
  !Output:
  !       - is_type: is the tensor a TiledDistributedTensor
  function tensor_is_TiledDistributed(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor),intent(in) :: self
    logical :: is_type
    class(BasicTensor), pointer :: T

#ifdef VAR_MPI
    T => self%p

    select type(T)
    type is (TiledDistributedTensor)
       is_type = .true.
    class default
       is_type = .false.
    end select
#else
    is_type = .false.
#endif

  end function tensor_is_TiledDistributed

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: check if tensor is tiled replicated
  !Input:
  !       - self:    The tensor
  !Output:
  !       - is_type: is the tensor a TiledReplicatedTensor
  function tensor_is_TiledReplicated(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor),intent(in) :: self
    logical :: is_type
    class(BasicTensor), pointer :: T

#ifdef VAR_MPI
    T => self%p

    select type(T)
    type is (TiledReplicatedTensor)
       is_type = .true.
    class default
       is_type = .false.
    end select
#else
    is_type = .false.
#endif

  end function tensor_is_TiledReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: check if tensor is a class DenseTensor
  !Input:
  !       - self:    The tensor
  !Output:
  !       - is_type: is the tensor a DenseTensor
  function tensor_is_Dense(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor),intent(in) :: self
    logical :: is_type
    class(BasicTensor), pointer :: T

    T => self%p

    select type(T)
    class is (DenseTensor)
       is_type = .true.
    class default
       is_type = .false.
    end select

  end function tensor_is_Dense

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: check if tensor is dense replicated
  !Input:
  !       - self:    The tensor
  !Output:
  !       - is_type: is the tensor a DenseReplicatedTensor
  function tensor_is_DenseReplicated(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor),intent(in) :: self
    logical :: is_type
    class(BasicTensor), pointer :: T

#ifdef VAR_MPI
    T => self%p

    select type(T)
    type is (DenseReplicatedTensor)
       is_type = .true.
    class default
       is_type = .false.
    end select
#else
    is_type = .false.
#endif

  end function tensor_is_DenseReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: check if tensor is dense replicated
  !Input:
  !       - from: chose the node which hosts the (original) tensor to replicate.
  !               Default is 0
  !Output:
  !       - self: The tensor
  subroutine tensor_sync_replicated(self,from)
    implicit none
    !> output  tensor
    class(tensor) :: self
    integer,optional, intent(in) :: from
    class(BasicTensor), pointer :: T
    
#ifdef VAR_MPI
    T => self%p

    select type(T)
    type is (DenseReplicatedTensor)
       call DenseReplicatedTensor_sync(T,fromnode=from)
    type is (TiledReplicatedTensor)
       print *,"TILED REPLICATED SYNC NOT YET IMPLEMENTED"
    end select
#endif

  end subroutine tensor_sync_replicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the number of elements in a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - nelms: number of elements
  pure function BasicTensor_get_nelms(self) result(nelms)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer(tensor_long_int) :: nelms
     select type(self)
     class is (SweetTensor)
        nelms = self%nelms
     end select
  end function BasicTensor_get_nelms

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the mode of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - mode: mode
  pure function BasicTensor_get_mode(self) result(mode)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer :: mode
     select type(self)
     class is (SweetTensor)
        mode = self%mode
     class default
        mode = 0
     end select
  end function BasicTensor_get_mode

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the dimensions of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - dims: dimensions
  pure function BasicTensor_get_dims(self,mode) result(dims)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: mode
     integer                        :: dims(mode)
     select type(self)
     class is (SweetTensor)
        dims = self%dims
     end select
  end function BasicTensor_get_dims

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the (requested) tile dimensions of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - dims: dimensions
  pure function BasicTensor_get_tdim(self,mode) result(tdim)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: mode
     integer                        :: tdim(mode)
     select type(self)
     class is (TiledTensor)
        tdim = self%tdim
     class is (DenseTensor)
        tdim = self%dims
     class default
        tdim = -1
     end select
  end function BasicTensor_get_tdim

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the number of tiles per mode of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - ntpm: number of tiles per mode
  pure function BasicTensor_get_ntpm(self,mode) result(ntpm)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: mode
     integer                        :: ntpm(mode)
     select type(self)
     class is (TiledTensor)
        ntpm = self%ntpm
     class is (DenseTensor)
        ntpm = 1
     class default
        ntpm = -1
     end select
  end function BasicTensor_get_ntpm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the number local tiles of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - nlti: number of local tiles
  pure function BasicTensor_get_nlti(self) result(nlti)
     implicit none
     class(BasicTensor), intent(in) :: self
     integer                        :: nlti
     select type(self)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        nlti = self%nlti
#endif
     class is (TiledTensor)
        nlti = self%ntiles
     class is (DenseTensor)
        nlti = 1
     class default
        nlti = -1
     end select
  end function BasicTensor_get_nlti
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the number local tiles of a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - nti: number of tiles
  pure function BasicTensor_get_nti(self) result(nti)
     implicit none
     class(BasicTensor), intent(in) :: self
     integer                        :: nti
     select type(self)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        nti = self%ntiles
#endif
     class is (TiledTensor)
        nti = self%ntiles
     class is (DenseTensor)
        nti = 1
     class default
        nti = -1
     end select
  end function BasicTensor_get_nti

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the global tile index from a local tile index of a BasicTensor
  !Input:
  !       - self:   the tensor
  !       - lt_idx: local tile index
  !Output:
  !       - gt:     global tile index
  pure function BasicTensor_local_tile_gt(self,lt_idx) result(gt)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx
     integer :: gt
     select type(self)
     type is (TiledTensor)
        gt = lt_idx
#ifdef VAR_MPI 
     type is (TiledReplicatedTensor)
        gt = lt_idx
     type is (TiledDistributedTensor)
        gt = self%ti(lt_idx)%gt
#endif
     class is (DenseTensor)
        gt = 1
     class default
        gt = -1
     end select
  end function BasicTensor_local_tile_gt


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get a pointer to all the (local) data stored for a BasicTensor
  !Input:
  !       - self: the BasicTensor
  !Output:
  !       - ptr:  the pointer
  function BasicTensor_get_data_ptr(self) result(ptr)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     real(tensor_dp), pointer :: ptr(:)
     select type(self)
     class is (SweetTensor)
        ptr => self%p
     class default
        ptr => null()
     end select
  end function BasicTensor_get_data_ptr

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get an element from a BasicTensor
  !Input:
  !       - self: the BasicTensor
  !       - idx:  the modal index of the element to get
  !Output:
  !       - elm:  the element
  function tensor_get_element_basic(self,idx) result(elm)
     implicit none
     !> the tensor to free
     class(BasicTensor) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp) :: elm

     select type(self)
     class is (SweetTensor)
        if(size(idx)/=self%mode)then
           call tensor_status_quit("ERROR(tensor_get_element_basic): wrong number of elements in idx",7464)
        endif
     class default
        call tensor_status_quit("ERROR(tensor_get_element_basic): wrong tensor class",4884)
     end select

     select type(self)
     class is (DenseTensor)
        elm = DenseTensor_get_element(self,idx)
     class is (TiledTensor)
        elm = TiledTensor_get_element(self,idx)
     end select
  end function tensor_get_element_basic

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: set an element in a BasicTensor
  !Input:
  !       - idx:  the modal index of the element to set
  !       - elm:  the element to set
  !Output:
  !       - self: the BasicTensor
  subroutine  tensor_set_element_basic(self,idx,elm)
     implicit none
     !> the tensor to free
     class(BasicTensor) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp), intent(in) :: elm

     select type(self)
     class is (SweetTensor)
        if(size(idx)/=self%mode)then
           call tensor_status_quit("ERROR(tensor_set_element_basic): wrong number of elements in idx",7464)
        endif
     class default
        call tensor_status_quit("ERROR(tensor_set_element_basic): wrong tensor class",4884)
     end select

     select type(self)
     class is (DenseTensor)
        call DenseTensor_set_element(self,idx,elm)
     class is (TiledTensor)
        call TiledTensor_set_element(self,idx,elm)
     end select
  end subroutine tensor_set_element_basic

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize a BasicTensor pointer as a DenseTensor
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - T:    The BasicTensor pointer to be allocated as DenseTensor
  subroutine  BasicTensor_init_Dense(T,dims,bg)
    implicit none
    class(BasicTensor), pointer   :: T
    integer, intent(in)           :: dims(:)
    logical, intent(in), optional :: bg 

    integer :: mode

    type(DenseTensor1D) :: Temp1
    type(DenseTensor2D) :: Temp2
    type(DenseTensor3D) :: Temp3
    type(DenseTensor4D) :: Temp4
    type(DenseTensor5D) :: Temp5
    type(DenseTensor6D) :: Temp6
    type(DenseTensor7D) :: Temp7
    type(DenseTensorND) :: TempN
    call tensor_stack_push("BasicTensor_init_Dense")

    mode = size(dims)

    if(associated(T))then
       call tensor_status_quit("tensor is already initialized",83)
    endif

    select case(mode)
    case(1)
       allocate(T, source = Temp1)
    case(2)
       allocate(T, source = Temp2)
    case(3)
       allocate(T, source = Temp3)
    case(4)
       allocate(T, source = Temp4)
    case(5)
       allocate(T, source = Temp5)
    case(6)
       allocate(T, source = Temp6)
    case(7)
       allocate(T, source = Temp7)
    case default
       allocate(T, source = TempN)
    end select

    select type(T)
    class is(DenseTensor)
       call DenseTensor_init_all(T,dims,mode,bg=bg)
    class default
       call tensor_status_quit("wrong class",8484)
    end select

    call tensor_stack_pop()
  end subroutine BasicTensor_init_Dense


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize a BasicTensor pointer as a TiledTensor
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - bg:   allocated on the background buffer
  !Output:
  !       - T:    The BasicTensor pointer to be allocated as TiledTensor
  subroutine BasicTensor_init_Tiled(T,dims,tdim,bg)
    implicit none
    class(BasicTensor), pointer   :: T
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 

    type(TiledTensor) :: Temp

    integer :: mode

    if(associated(T))then
       call tensor_status_quit("ERROR(BasicTensor_init_Tiled): tensor is already initialized",83)
    endif

    mode = size(dims)

    if(present(tdim))then
       if( size(tdim) /= mode )then
          call tensor_status_quit("ERROR(BasicTensor_init_Tiled): tdim and dims &
             &need to be of the same length",7353)
       endif
    endif

    allocate(T, source = Temp)

    select type(T)
    class is(TiledTensor)
       call TiledTensor_init_all(T,dims,mode,tdim=tdim,bg=bg)
    class default
       call tensor_status_quit("ERROR(BasicTensor_init_Tiled): wrong class",83)
    end select

  end subroutine BasicTensor_init_Tiled

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: print all tiles of a BasicTensor
  !Output:
  !       - self: the BasicTensor
  subroutine  tensor_print_tiles_p(self)
     implicit none
     !> the tensor to free
     class(BasicTensor) :: self

     select type(self)
     class is (TiledTensor)
        call TiledTensor_print_local_tiles(self)
     class default
        call tensor_status_quit("ERROR(tensor_print_tiles_p): wrong tensor class",4884)
     end select
  end subroutine tensor_print_tiles_p

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: calculate an lp-norm elm of the (vecorized) BasicTensor with 
  !        $norm =  \sum{i}^{all elements} |e_i|^x ^{1/x}$, $x$ is
  !        optional, and the 2-norm is the standard output
  !Input:
  !       - self: the BasicTensor
  !       - x:    the factor describe above, optional, standard x=2
  !Output:
  !       - elm: the norm
  function BasicTensor_norm(self,x) result(elm)
     implicit none
     class(BasicTensor), pointer :: self
     real(tensor_dp), intent(in), optional :: x
     real(tensor_dp)    :: elm
     integer(tensor_long_int) :: i,t,e,nt
     real(tensor_dp)          :: x_int
     real(tensor_dp), pointer :: tp(:)
     call tensor_stack_push("BasicTensor_norm")

     x_int = 2.0_tensor_dp
     if(present(x)) x_int = x

     elm = 0.0_tensor_dp

     select type(self)
     class is (DenseTensor)
        tp => self%p
        e  =  self%nelms
        do i = 1, e
           elm = elm + abs(tp(i))**x_int
        end do
        elm = elm**(1.0_tensor_dp/x_int)
     type is (TiledTensor)
        nt  =  self%ntiles
        do t = 1, nt
           tp => BasicTensor_local_tile_ptr(self,int(t))
           e  =  self%ti(t)%e
           do i = 1, e
              elm = elm + abs(tp(i))**x_int
           end do
        end do
        elm = elm**(1.0_tensor_dp/x_int)
#ifdef VAR_MPI 
     type is (TiledReplicatedTensor)
        nt  =  self%ntiles
        do t = 1, nt
           tp => BasicTensor_local_tile_ptr(self,int(t))
           e  =  self%ti(t)%e
           do i = 1, e
              elm = elm + abs(tp(i))**x_int
           end do
        end do
        elm = elm**(1.0_tensor_dp/x_int)
     type is (TiledDistributedTensor)
        elm = tensor_TiledDistributed_norm(self,x_int)
#endif
     class default
        call tensor_status_quit("wrong type",38)
     end select

     call tensor_stack_pop()
  end function BasicTensor_norm


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: fill a BasicTensor with random numbers
  !Output:
  !       - self: the BasicTensor
  subroutine BasicTensor_random(p)
     implicit none
     class(BasicTensor), pointer :: p
     integer :: i, ntiles
     type(tile), pointer         :: t(:)
     call tensor_stack_push("BasicTensor_random")

      
     select type(p)
     class is (DenseTensor)
        call random_number(p%p)
     type is (TiledTensor)
        ntiles =  p%ntiles
        t      => p%ti
        !$omp parallel do default(none) shared(t,ntiles) private(i)
        do i=1,ntiles
           call random_number(t(i)%t)
        enddo
        !$omp end parallel do
#ifdef VAR_MPI 
     type is(TiledReplicatedTensor)
        call PDMTiledTensor_random(p)
     type is(TiledDistributedTensor)
        call PDMTiledTensor_random(p)
#endif
     class default
        call tensor_status_quit("not yet implemented",-1)
     end select

     call tensor_stack_pop()
  end subroutine BasicTensor_random

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: associate a fortan dense type with a BasicTensor
  !Input:
  !       - fort: the double precision fortran array
  !       - dims: the dimension information of how to interpret the data in
  !               fort
  !Output:
  !       - self: the BasicTensor
  subroutine DenseTensor_assoc_main(T,fort,dims)
    implicit none
    !> output  tensor
    class(BasicTensor), pointer   :: T
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in)           :: dims(:)
    real(tensor_dp), target       :: fort(product(dims))
    integer :: mode
    !Template tensors
    type(DenseTensor1D) :: Temp1
    type(DenseTensor2D) :: Temp2
    type(DenseTensor3D) :: Temp3
    type(DenseTensor4D) :: Temp4
    type(DenseTensor5D) :: Temp5
    type(DenseTensor6D) :: Temp6
    type(DenseTensor7D) :: Temp7
    type(DenseTensorND) :: TempN

    mode = size(dims)

    if(associated(T))then
       call tensor_status_quit("ERROR(tensor_assoc): tensor is already initialized",83)
    endif

    select case(mode)
    case(1)
       allocate(T, source = Temp1)
    case(2)
       allocate(T, source = Temp2)
    case(3)
       allocate(T, source = Temp3)
    case(4)
       allocate(T, source = Temp4)
    case(5)
       allocate(T, source = Temp5)
    case(6)
       allocate(T, source = Temp6)
    case(7)
       allocate(T, source = Temp7)
    case default
       allocate(T, source = TempN)
    end select

    select type(T)
    class is(DenseTensor)
       call SweetTensor_assoc(T,dims,mode)
       call BasicTensor_init_label(T)
       T%p => fort
       call DenseTensor_assoc(T,dims,mode)
    class default
       call tensor_status_quit("ERROR(tensor_assoc): wrong class",8484)
    end select

  end subroutine DenseTensor_assoc_main

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: deassociate a fortan dense type from a BasicTensor
  !Input:
  !       - fort: the double precision fortran array
  !       - dims: the dimension information of how to interpret the data in
  !               fort
  !Output:
  !       - self: the BasicTensor
  subroutine tensor_deassoc_p(T)
    implicit none
    !> the tensor to free
    class(BasicTensor), pointer, intent(inout) :: T

    if(.not.associated(T))then
       call tensor_status_quit("ERROR(tensor_deassoc): tensor is not initialized",84)
    endif
        
    select type(T)
    class is(DenseTensor)
       call DenseTensor_deassoc(T)
       call BasicTensor_free_label(T)
       T%p => null()
       call SweetTensor_deassoc(T)
    class default
       call tensor_status_quit("ERROR(tensor_deassoc): wrong class",8484)
    end select

    deallocate(T)
    T => null()
  end subroutine tensor_deassoc_p

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the (actual) dimensions of a local (on the current node) tile of a BasicTensor
  !Input:
  !       - self:   the BasicTensor
  !       - lt_idx: local tile index
  !Output:
  !       - dims:   the actual tile dimensions
  pure function BasicTensor_local_tile_dims(self,lt_idx) result(dims)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx
     integer :: dims(BasicTensor_get_mode(self))
     select type(self)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        dims = self%ti(lt_idx)%d
#endif
     class is (TiledTensor)
        dims = self%tdim
     class is (DenseTensor)
        dims = self%dims
     class default
        dims = -1
     end select
  end function BasicTensor_local_tile_dims

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get the (actual) dimensions of a local (on the current node) tile of a BasicTensor
  !Input:
  !       - self:   the BasicTensor
  !       - lt_idx: local tile index
  !Output:
  !       - dims:   the actual tile dimensions
  pure function BasicTensor_local_tile_dims_idx(self,lt_idx,imode) result(d)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx, imode
     integer :: d
     select type(self)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        d = self%ti(lt_idx)%d(imode)
#endif
     class is (TiledTensor)
        d = self%tdim(imode)
     class is (DenseTensor)
        d = self%dims(imode)
     class default
        d = -1
     end select
  end function BasicTensor_local_tile_dims_idx


!MPI DEPENDENT ROUTINES  
#ifdef VAR_MPI

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   November 2015
  !Intent: initialize the tensor as tiled replicated in a collective call by
  !        \emph{all} nodes at the same time
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - tdim: (requested) tile dimensions
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine  tensor_ainit_TiledReplicated(self,dims,tdim,bg)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 

    integer :: mode

    mode = size(dims)

    if(present(tdim))then
       if( size(tdim) /= mode )then
          call tensor_status_quit("ERROR(BasicTensor_ainit_TiledReplicated): tdim and dims &
             &need to be of the same length",7353)
       endif
    endif

    call BasicTensor_ainit_TiledReplicated(self%p,dims,mode,int(AT_All),tdim=tdim,bg=bg)

  end subroutine tensor_ainit_TiledReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   November 2015
  !Intent: initialize the tensor as tiled replicated in a call by the master
  !        node which will wake up all the slaves for the operation
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - tdim: (requested) tile dimensions
  !       - bg:   allocated on the background buffer
  !Output:
  !       - self: the tensor
  subroutine  tensor_minit_TiledReplicated(self,dims,tdim,bg)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 

    integer :: mode

    mode = size(dims)

    if(present(tdim))then
       if( size(tdim) /= mode )then
          call tensor_status_quit("ERROR(BasicTensor_minit_TiledReplicated): tdim and dims &
             &need to be of the same length",7353)
       endif
    endif

    call BasicTensor_minit_TiledReplicated(self%p,dims,mode,tdim=tdim,bg=bg)

  end subroutine tensor_minit_TiledReplicated

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize the tensor as tiled distributed in a collective call by
  !        \emph{all} nodes at the same time
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - tdim: (requested) tile dimensions
  !       - bg:   allocated on the background buffer
  !       - fo:   force a specific offset for the first tile to store
  !Output:
  !       - self: the tensor
  subroutine  tensor_ainit_TiledDistributed(self,dims,tdim,bg,fo)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 
    integer, intent(in), optional :: fo

    integer :: mode

    mode = size(dims)

    if(present(tdim))then
       if( size(tdim) /= mode )then
          call tensor_status_quit("ERROR(BasicTensor_ainit_TiledDistributed): tdim and dims &
             &need to be of the same length",7353)
       endif
    endif

    call BasicTensor_ainit_TiledDistributed(self%p,dims,mode,int(AT_All),tdim=tdim,bg=bg,fo=fo)

  end subroutine tensor_ainit_TiledDistributed

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September 2015
  !Intent: initialize the tensor as tiled distributed in a call by the master
  !        node which will wake up all the slaves for the operation
  !Input:
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - tdim: (requested) tile dimensions
  !       - bg:   allocated on the background buffer
  !       - fo:   force a specific offset for the first tile to store
  !Output:
  !       - self: the tensor
  subroutine  tensor_minit_TiledDistributed(self,dims,tdim,bg,fo)
    implicit none
    class(tensor)                 :: self
    integer, intent(in)           :: dims(:)
    integer, intent(in), optional :: tdim(:)
    logical, intent(in), optional :: bg 
    integer, intent(in), optional :: fo

    integer :: mode
    call tensor_stack_push("tensor_minit_TiledDistributed")

    mode = size(dims)

    if(present(tdim))then
       if( size(tdim) /= mode )then
          call tensor_status_quit("tdim and dims &
             &need to be of the same length",7353)
       endif
    endif

    call BasicTensor_minit_TiledDistributed(self%p,dims,mode,tdim=tdim,bg=bg,fo=fo)

    call tensor_stack_pop()
  end subroutine tensor_minit_TiledDistributed

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: set the access type of a tensor
  !Input:
  !       - at: access type, allowed values are AT_All, AT_Master
  !             and AT_None
  !Output:
  !       - self: the tensor
  subroutine tensor_set_access_type(self,at)
    implicit none
    !> output  tensor
    class(tensor) :: self
    integer, intent(in) :: at

    call tensor_set_access_type_p(self%p,at)

  end subroutine tensor_set_access_type

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: set the access type of a BasicTensor
  !Input:
  !       - at: access type, allowed values are AT_All, AT_Master
  !             and AT_None
  !Output:
  !       - self: the BasicTensor
  subroutine tensor_set_access_type_p(self,at)
    implicit none
    !> output  tensor
    class(BasicTensor) :: self
    integer, intent(in) :: at

    select type(self)
    type is(DenseReplicatedTensor)
       self%mpi%access_type = at
    type is(TiledDistributedTensor)
       self%mpi%access_type = at
    type is(TiledReplicatedTensor)
       self%mpi%access_type = at
    class default
       call tensor_status_quit("ERROR(tensor_get_access_type_p): wrong tensor class",4886)
    end select

  end subroutine tensor_set_access_type_p

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Gather a tensor into a fortran array in random oder. This subroutine
  !        can be used to scale and update the fortran array
  !Input:
  !       - T:     the tensor
  !       - pre1:  scaling factor for the tensor, default 1
  !       - pre2:  scaling factor for the fortran array, default 0
  !       - order: odering of the tensor
  !       - buf:   some buffer specification
  !Output:
  !       - fort: data of the tensor as fortan array
  subroutine tensor_gather(T,fort,pre1,pre2,order,buf)
     implicit none
     class(tensor), intent(in)                    :: T
     real(tensor_dp),   intent(inout)             :: fort(tensor_get_nelms(T))
     real(tensor_dp),   intent(in),    optional   :: pre1,pre2
     integer,           intent(in),    optional   :: order(:)
     type(buffer_spec), intent(inout), optional   :: buf
     class(BasicTensor), pointer :: TD
     real(tensor_dp) :: p1,p2
     call tensor_stack_push("tensor_gather")

     p1 = 1.0E0_tensor_dp
     p2 = 0.0E0_tensor_dp

     if(present(pre1)) p1 = pre1
     if(present(pre2)) p2 = pre2

     TD => T%p

     select type(TD)
     type is (TiledDistributedTensor)
        call TiledDistributedTensor_gather(p1,TD,p2,fort,TD%nelms,order=order,buf=buf)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",7353)
     end select

     call tensor_stack_pop()
  end subroutine tensor_gather

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Scatter a fortan array into a tensor in random oder. This subroutine
  !        can be used to scale and update the Tensor array
  !Input:
  !       - fort:  data of the tensor as fortan array
  !       - pre1:  scaling factor for the fortran array, default 1
  !       - pre2:  scaling factor for the tensor, default 0
  !       - order: odering of the tensor
  !       - buf:   some buffer specification
  !Output:
  !       - T:     the tensor
  subroutine tensor_scatter(T,fort,pre1,pre2,order,buf)
     implicit none
     class(tensor), intent(in)                :: T
     real(tensor_dp),   intent(in)                :: fort(tensor_get_nelms(T))
     real(tensor_dp),   intent(in),    optional   :: pre1,pre2
     integer,           intent(in),    optional   :: order(:)
     type(buffer_spec), intent(inout), optional   :: buf
     class(BasicTensor), pointer :: TD
     real(tensor_dp) :: p1,p2
     call tensor_stack_push("tensor_scatter")

     p1 = 1.0E0_tensor_dp
     p2 = 0.0E0_tensor_dp

     if(present(pre1)) p1 = pre1
     if(present(pre2)) p2 = pre2

     TD => T%p

     select type(TD)
     type is (TiledDistributedTensor)
        call TiledDistributedTensor_scatter(p1,fort,p2,TD,TD%nelms,order=order,buf=buf)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",7353)
     end select

     call tensor_stack_pop()
  end subroutine tensor_scatter

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Flush the MPI windows associated with a tensor
  !Input:
  !       - T:          the tensor
  !       - node:       the destination node of the preceding MPI communication
  !       - gtidx:      flush the window of the tile with global tile index gtidx
  !       - local:      only flush locally
  !       - only_owner: only the owner of the tile flushes (not all nodes)
  subroutine tensor_flush_win(T,node,gtidx,local,only_owner)
     implicit none
     class(tensor) :: T
     integer(tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     class(BasicTensor), pointer :: TD
     call tensor_stack_push("tensor_flush_win")

     TD => T%p

     select type(TD)
     type is (TiledDistributedTensor)
        call  TiledDistributedTensor_flush_win(TD,node=node,gtidx=gtidx,local=local,only_owner=only_owner)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_flush_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Lock a specific tile of a tensor
  !Input:
  !       - T:         the tensor
  !       - widx:      the window index
  !       - locktype:  takes the values 's' (MPI_LOCK_SHARED) and 'e'
  !                    (MPI_LOCK_EXCLUSIVE)
  !       - assert:    MPI assertion for MPI_WIN_LOCK
  subroutine tensor_lock_win(T,widx,locktype,assert)
     implicit none
     class(tensor)                                       :: T
     integer, intent(in)                                 :: widx
     character,                     intent(in)           :: locktype
     integer(tensor_mpi_kind), intent(in), optional :: assert
     call tensor_stack_push("tensor_lock_win")
     call BasicTensor_lock_win(T%p,widx,locktype,assert=assert)
     call tensor_stack_pop()
  end subroutine tensor_lock_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Unlock a specific tile of a tensor
  !Input:
  !       - T:         the tensor
  !       - widx:      the window index
  subroutine tensor_unlock_win(T,widx)
     implicit none
     class(tensor)         :: T
     integer, intent(in)   :: widx
     call tensor_stack_push("tensor_unlock_win")
     call BasicTensor_unlock_win(T%p,widx)
     call tensor_stack_pop()
  end subroutine tensor_unlock_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Lock all MPI windows for a tensor
  !Input:
  !       - T:         the tensor
  !       - locktype:  takes the values 's' (MPI_LOCK_SHARED) and 'e'
  !                    (MPI_LOCK_EXCLUSIVE)
  !       - assert:    MPI assertion for MPI_WIN_LOCK
  !       - all_nodes: call MPI_WIN_LOCK_ALL instead of MPI_WIN_LOCK 
  !       - check:     check whether the window is locked before calling the mpi
  !                    routine
  subroutine tensor_lock_wins(T,locktype,assert,all_nodes,check)
     implicit none
     class(tensor) :: T
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     call tensor_stack_push("tensor_lock_wins")

     call BasicTensor_lock_wins(T%p,locktype,assert=assert,all_nodes=all_nodes,check=check)

     call tensor_stack_pop()
  end subroutine tensor_lock_wins

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Unlock all MPI windows for a tensor
  !Input:
  !       - T:         the tensor
  !       - all_nodes: call MPI_WIN_UNLOCK_ALL instead of MPI_WIN_UNLOCK 
  !       - check:     check whether the window is locked before calling the mpi
  !                    routine
  subroutine tensor_unlock_wins(T,check,all_nodes)
     implicit none
     class(tensor) :: T
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     call tensor_stack_push("tensor_unlock_wins")

     call BasicTensor_unlock_wins(T%p,check=check,all_nodes=all_nodes)

     call tensor_stack_pop()
  end subroutine tensor_unlock_wins

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Lock the MPI windows on the local data for a tensor
  !Input:
  !       - T:         the tensor
  !       - locktype:  takes the values 's' (MPI_LOCK_SHARED) and 'e'
  !                    (MPI_LOCK_EXCLUSIVE)
  !       - assert:    MPI assertion for MPI_WIN_LOCK
  subroutine tensor_lock_local_wins(T,locktype,assert)
     implicit none
     class(tensor) :: T
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     call tensor_stack_push("tensor_lock_local_wins")

     call BasicTensor_lock_local_wins(T%p,locktype,assert=assert)

     call tensor_stack_pop()
  end subroutine tensor_lock_local_wins

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Unlock the MPI windows on the local data for a tensor
  !Input:
  !       - T:         the tensor
  subroutine tensor_unlock_local_wins(T)
     implicit none
     class(tensor) :: T
     call tensor_stack_push("tensor_unlock_local_wins")

     call BasicTensor_unlock_local_wins(T%p)

     call tensor_stack_pop()
  end subroutine tensor_unlock_local_wins

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the position of a tile based on its column major ordered index
  !Input:
  !       - T:         the tensor
  !       - nr:        the global tile number in column major ordering
  !Output:
  !       - residence: node where the tile is stored
  pure function tensor_get_residence_of_tile(self,nr) result(residence)
     implicit none
     integer                   :: residence
     class(tensor), intent(in) :: self
     integer, intent(in)       :: nr
     residence = tensor_get_residence_of_tile_p(self%p,nr)
  end function tensor_get_residence_of_tile

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the position of a tile based on its column major ordered index
  !Input:
  !       - T:         the BasicTensor
  !       - nr:        the global tile number in column major ordering
  !Output:
  !       - residence: node where the tile is stored
  pure function tensor_get_residence_of_tile_p(self,nr) result(residence)
     implicit none
     integer                        :: residence
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: nr


     integer(tensor_long_int) :: nnod, offset, tsize, gtnr, rank, pos, idx, widx
     select type(self)
     type is (TiledDistributedTensor)
        nnod   = self%mpi%nnod
        offset = self%mpi%offset
        tsize  = self%tsize
        gtnr   = nr

        call get_residence_of_tile_basic(nnod,offset,tsize,gtnr,rank,pos,idx,widx)

        residence = rank
     end select
  end function tensor_get_residence_of_tile_p

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - modidx:   the mode index of the tile
  !       - fort:     the input data for the accumulation
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RACCUMULATE rater than
  !                   MPI_ACCUMULATE
  !       - tdim:     the (requested) tile dimensions required when this is 
  !                   called with a DenseTensor
  !Output:
  !       - T:      the tensor
  subroutine tensor_acctile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     !> input array for which a tile should be accumulated
     class(tensor),intent(in)  :: T
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)            :: modidx(tensor_get_mode(T))
     !> input the fortan array which should be transferred to the tile
#if defined(VAR_INTEL) 
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cm(modidx,tensor_get_dims(T),tensor_get_tdim(T),tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_m(T,modidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind),intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     call tensor_stack_push("tensor_acctile_modeidx_c")

     Tp => T%p

     select type(Tp)
     class is (TiledTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_acctile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_acctile_modeidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Get a tile from a tensor. The tile data is given as a 
  !        fortran array and a remote update of the tensor is 
  !        performed with this data
  !Input:
  !       - T:        the tensor
  !       - modidx:   the mode index of the tile
  !       - flush_it: flush the window after the call to get
  !       - req:      request handle for MPI_RGET rater than 
  !                   MPI_GET
  !       - tdim:     the (requested) tile dimensions required 
  !                   when this is called with a DenseTensor
  !Output:
  !       - fort:     the output data from the get operaation
  subroutine tensor_gettile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor),intent(in) ::T
     integer,intent(in)            :: modidx(tensor_get_mode(T))
#if defined(VAR_INTEL) 
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cm(modidx,&
                                     &tensor_get_dims(T),&
                                     &tensor_get_tdim(T),&
                                     &tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_m(T,modidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     call tensor_stack_push("tensor_gettile_modeidx_c")

     Tp => T%p

     select type(Tp)
     type is (TiledDistributedTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_gettile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_gettile_modeidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Put a tile in a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - modidx:   the mode index of the tile
  !       - fort:     the input data for the put operation
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RPUT rater than MPI_PUT
  !       - tdim:     the (requested) tile dimensions required when this is 
  !                   called with a DenseTensor
  !Output:
  !       - T:      the tensor
  subroutine tensor_puttile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor),intent(in) :: T
     integer,intent(in)            :: modidx(tensor_get_mode(T))
#if defined(VAR_INTEL)
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cm(modidx,tensor_get_dims(T),tensor_get_tdim(T),tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_m(T,modidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind), intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     call tensor_stack_push("tensor_puttile_modeidx_c")
      
     Tp => T%p

     select type(Tp)
     type is (TiledDistributedTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_puttile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     class default
        call tensor_status_quit("only for type TiledDistributedTensor",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_puttile_modeidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Lock an MPI window for a tensor tile
  !Input:
  !       - T:         the tensor
  !       - ti_idx:    the global tile index
  !       - locktype:  takes the values 's' (MPI_LOCK_SHARED) and 'e'
  !                    (MPI_LOCK_EXCLUSIVE)
  !       - assert:    MPI assertion for MPI_WIN_LOCK
  subroutine tensor_tile_lock_win(T,ti_idx,locktype,assert)
     implicit none
     class(tensor)     :: T
     integer, intent(in)   :: ti_idx
     character, intent(in) :: locktype
     integer(tensor_mpi_kind), optional,intent(in) :: assert
     call tensor_stack_push("tensor_tile_lock_win")

     call BasicTensor_lock_win(T%p,ti_idx,locktype,assert=assert)

     call tensor_stack_pop()
  end subroutine tensor_tile_lock_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Unlock an MPI window for a tensor tile
  !Input:
  !       - T:         the tensor
  !       - ti_idx:    the global tile index
  subroutine tensor_tile_unlock_win(T,ti_idx)
     implicit none
     class(tensor) :: T
     integer, intent(in)   :: ti_idx
     call tensor_stack_push("tensor_tile_unlock_win")
     call BasicTensor_unlock_win(T%p,ti_idx)
     call tensor_stack_pop()
  end subroutine tensor_tile_unlock_win

! endif VAR_MPI
#endif

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - cidx:     the combined (column major) index of the tile
  !       - fort:     the input data for the accumulation
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RACCUMULATE rater than
  !                   MPI_ACCUMULATE
  !       - tdim:     the (requested) tile dimensions required when this is 
  !                   called with a DenseTensor
  !Output:
  !       - T:      the tensor
  subroutine tensor_acctile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     !> input array for which a tile should be accumulated
     class(tensor),intent(in)  :: T
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)            :: cidx
     !> input the fortan array which should be transferred to the tile
#if defined(VAR_INTEL)
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cc(cidx,tensor_get_dims(T),tensor_get_tdim(T),tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_c(T,cidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind),intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer(tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     integer :: o(tensor_get_mode(T)), i
     call tensor_stack_push("tensor_acctile_combidx_c")

     Tp => T%p

     nelms = tensor_get_actd_c(T,cidx)

     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call TiledDistributedTensor_acct88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call daxpy(nelms,1.0E0_tensor_dp,fort,1,Tp%ti(cidx)%t,1)
#endif
     type is (TiledTensor)
        call daxpy(nelms,1.0E0_tensor_dp,fort,1,Tp%ti(cidx)%t,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_in_fort(1.0e0_tensor_dp,fort,cidx,tdim,1.0e0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),o=o)
     end select

     call tensor_stack_pop()
  end subroutine tensor_acctile_combidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Get a tile from a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - T:        the tensor
  !       - cidx:     the combined (column major) index of the tile
  !       - flush_it: flush the window after the call to get
  !       - req:      request handle for MPI_RGET rater than MPI_GET
  !       - tdim:     the (requested) tile dimensions required when this is 
  !                   called with a DenseTensor
  !Output:
  !       - fort:     the output data from the get operaation
  subroutine tensor_gettile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor),intent(in)  ::T
     integer,intent(in)            :: cidx
#if defined(VAR_INTEL) 
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cc(cidx,tensor_get_dims(T),tensor_get_tdim(T),tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_c(T,cidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: o(tensor_get_mode(T)), i
     logical :: ls
     integer(tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     call tensor_stack_push("tensor_gettile_combidx_c")

     Tp => T%p

     nelms = tensor_get_actd_c(T,cidx)

     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call TiledDistributedTensor_gett88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call dcopy(nelms,Tp%ti(cidx)%t,1,fort,1)
#endif
     type is (TiledTensor)
        call dcopy(nelms,Tp%ti(cidx)%t,1,fort,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_from_fort(1.0E0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),0.0E0_tensor_dp,fort,cidx,tdim,o=o)
     end select

     call tensor_stack_pop()
  end subroutine tensor_gettile_combidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: Accumulate a tile for a tensor. The tile data is given as a fortran
  !        array and a remote update of the tensor is performed with this data
  !Input:
  !       - cidx:     the combined (column major) index of the tile
  !       - fort:     the input data for the put operation
  !       - flush_it: flush the window after the call to accumulate
  !       - req:      request handle for MPI_RPUT rater than MPI_PUT
  !       - tdim:     the (requested) tile dimensions required when this is 
  !                   called with a DenseTensor
  !Output:
  !       - T:      the tensor
  subroutine tensor_puttile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor),intent(in) ::T
     integer,intent(in)            :: cidx
#if defined(VAR_INTEL)
     real(tensor_dp),intent(inout) :: fort(get_Tsize_cc(cidx,tensor_get_dims(T),tensor_get_tdim(T),tensor_get_mode(T)))
#elif defined(VAR_PGI)
     real(tensor_dp),intent(inout) :: fort(:)
#else
     real(tensor_dp),intent(inout) :: fort(tensor_get_actd_c(T,cidx))
#endif
     logical, optional, intent(in) :: flush_it
     integer(tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: o(tensor_get_mode(T)), i
     logical :: ls
     integer(tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     call tensor_stack_push("tensor_gettile_combidx_c")

     Tp => T%p

     nelms = tensor_get_actd_c(T,cidx)
     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call TiledDistributedTensor_putt88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call dcopy(nelms,fort,1,Tp%ti(cidx)%t,1)
#endif
     type is (TiledTensor)
        call dcopy(nelms,fort,1,Tp%ti(cidx)%t,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_in_fort(1.0E0_tensor_dp,fort,cidx,tdim,0.0E0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),o=o)
     end select
     call tensor_stack_pop()
  end subroutine tensor_puttile_combidx_c

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get a window handle from a tensor
  !Input:
  !       - T:    the tensor
  !       - widx: the destination node of the preceding MPI communication
  !Output:
  !       - wi:   the window handle   
  pure function tensor_get_win(T,widx) result(wi)
     implicit none
     class(tensor), intent(in) :: T
     integer, intent(in)       :: widx
     integer(tensor_mpi_kind)  :: wi
     wi = BasicTensor_get_win(T%p,widx)
  end function tensor_get_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get a window handle from a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !       - widx: the destination node of the preceding MPI communication
  !Output:
  !       - wi:   the window handle   
  pure function BasicTensor_get_win(self,widx) result(wi)
     implicit none
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: widx
     integer(tensor_mpi_kind)             :: wi
     select type(self)
#ifdef VAR_MPI
     class is (TiledReplicatedTensor)
        wi = self%Wi(widx)
     class is (TiledDistributedTensor)
        wi = self%Wi(widx)
#endif
     class default
        wi = -1
     end select
  end function BasicTensor_get_win

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get a window lock status from a tensor
  !Input:
  !       - T:    the tensor
  !       - widx: the window index
  !Output:
  !       - l:    is the window marked as locked
  pure function tensor_get_win_locked(T,widx) result(l)
     implicit none
     logical                   :: l
     class(tensor), intent(in) :: T
     integer, intent(in)       :: widx
     l = BasicTensor_get_win_locked(T%p,widx)
  end function tensor_get_win_locked

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get a window lock status from a BasicTensor
  !Input:
  !       - self: The BasicTensor
  !       - widx: the window index
  !Output:
  !       - l:    is the window marked as locked
  pure function BasicTensor_get_win_locked(self,widx) result(l)
     implicit none
     class(BasicTensor), intent(in)            :: self
     integer, intent(in)                       :: widx
     logical                                   :: l
     select type(self)
#ifdef VAR_MPI
     class is (TiledReplicatedTensor)
        l = self%lock_set(widx)
     class is (TiledDistributedTensor)
        l = self%lock_set(widx)
#endif
     class default
        l = .false.
     end select
  end function BasicTensor_get_win_locked
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Set a window lock status for a tensor
  !Input:
  !       - widx: the window index
  !       - l:    is the window marked as locked
  !Output:
  !       - T:    the tensor
  pure subroutine tensor_set_win_locked(T,widx,l)
     implicit none
     class(tensor), intent(inout) :: T
     integer, intent(in)          :: widx
     logical, intent(in)          :: l
     call BasicTensor_set_win_locked(T%p,widx,l)
  end subroutine tensor_set_win_locked

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Set a window lock status for a BasicTensor
  !Input:
  !       - widx: the window index
  !       - l:    is the window marked as locked
  !Output:
  !       - self: The BasicTensor
  pure subroutine BasicTensor_set_win_locked(self,widx,l)
     implicit none
     class(BasicTensor), intent(inout) :: self
     integer, intent(in)               :: widx
     logical, intent(in)               :: l
#ifdef VAR_MPI
     select type(self)
     class is (TiledReplicatedTensor)
        self%lock_set(widx) = l 
     class is (TiledDistributedTensor)
        self%lock_set(widx) = l 
     end select
#endif
  end subroutine BasicTensor_set_win_locked

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the file name for a tensor
  !Input:
  !       - self: The tensor
  !Output:
  !       - fname: the file name
  function tensor_get_filename(self) result(fname)
     implicit none
     class(tensor), intent(in) :: self
     character(tensor_name_length) :: fname
     call tensor_stack_push("tensor_get_filename")

     fname=BasicTensor_get_filename(self%p)

     call tensor_stack_pop()
  end function tensor_get_filename
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the file name for a tensor
  !Input:
  !       - self: The tensor
  !Output:
  !       - label: the label
  pure function tensor_get_label(self) result(label)
     implicit none
     class(tensor), intent(in) :: self
     character(tensor_name_length) :: label
     label=BasicTensor_get_label(self%p)
  end function tensor_get_label
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the file name for a tensor
  !Input:
  !       - label: the label
  !Output:
  !       - self: The tensor
  subroutine tensor_set_label(self,label)
     implicit none
     class(tensor), intent(inout) :: self
     character*(*),intent(in)     :: label
     call BasicTensor_set_label(self%p, label)
  end subroutine tensor_set_label

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the file name for a tensor
  !Input:
  !       - self: The BasicTensor
  !Output:
  !       - fname: the file name
  function BasicTensor_get_filename(self) result(fname)
     implicit none
     class(BasicTensor), intent(in)  :: self
     character(tensor_name_length) :: fname
     call tensor_stack_push("BasicTensor_get_filename")
     fname=label_get_filename(BasicTensor_get_label(self))
     call tensor_stack_pop()
  end function BasicTensor_get_filename

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the label of a tensor
  !Input:
  !       - self:  The BasicTensor
  !Output:
  !       - label: the tensor label
  pure function BasicTensor_get_label(self) result(label)
     implicit none
     class(BasicTensor), intent(in) :: self
     character(tensor_name_length)  :: label
     label=adjustl(trim(self%label))
  end function BasicTensor_get_label

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the mpi offset
  !Input:
  !       - T:      the tensor
  !Output:
  !       - offset: the mpi offset
  pure function tensor_get_offset(T) result(offset)
     implicit none
     integer                   :: offset
     class(tensor), intent(in) :: T
     offset = BasicTensor_get_mpi_offset(T%p)
  end function tensor_get_offset

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the mpi offset
  !Input:
  !       - T:      the tensor
  !Output:
  !       - offset: the mpi offset
  pure function BasicTensor_get_mpi_offset(T) result(offset)
     implicit none
     class(BasicTensor), intent(in) :: T
     integer                        :: offset
     select type(T)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        offset = T%mpi%offset
#endif
     class default
        offset = 0
     end select
  end function BasicTensor_get_mpi_offset

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the mpi offset
  !Input:
  !       - T:    the tensor
  !Output:
  !       - nnod: the number of nodes the tensor is distributed on
  pure function tensor_get_nnod(T) result(nnod)
     implicit none
     class(tensor), intent(in) :: T
     integer                       :: nnod
     nnod = BasicTensor_get_mpi_nnod(T%p)
  end function tensor_get_nnod
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: Get the mpi offset
  !Input:
  !       - T:    the BasicTensor
  !Output:
  !       - nnod: the number of nodes the tensor is distributed on
  pure function BasicTensor_get_mpi_nnod(T) result(nnod)
     implicit none
     class(BasicTensor), intent(in) :: T
     integer                        :: nnod
     select type(T)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        nnod = T%mpi%nnod
     type is (TiledReplicatedTensor)
        nnod = T%mpi%nnod
#endif
     class default
        nnod = 1
     end select
  end function BasicTensor_get_mpi_nnod

  !For all the wrappers: 
  ! - arr is the input tensor for which the information should be generated
  ! - globaltilenumber is the input global tile number
  ! - rank will be the node on which the tile is stored
  ! - pos is the local tile number on the node
  ! - idx is the offset index for the position in the window 
  ! - widx is !the index of the corresponding MPI window
  pure subroutine get_residence_of_tile44444(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44444
  ! Wrapper
  pure subroutine get_residence_of_tile44448(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44448
  ! Wrapper
  pure subroutine get_residence_of_tile44484(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44484
  ! Wrapper
  pure subroutine get_residence_of_tile44488(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44488
  ! Wrapper
  pure subroutine get_residence_of_tile44844(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44844
  ! Wrapper
  pure subroutine get_residence_of_tile44848(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44848
  ! Wrapper
  pure subroutine get_residence_of_tile44884(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44884
  ! Wrapper
  pure subroutine get_residence_of_tile44888(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile44888
  ! Wrapper
  pure subroutine get_residence_of_tile48444(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48444
  ! Wrapper
  pure subroutine get_residence_of_tile48448(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48448
  ! Wrapper
  pure subroutine get_residence_of_tile48484(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48484
  ! Wrapper
  pure subroutine get_residence_of_tile48488(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48488
  ! Wrapper
  pure subroutine get_residence_of_tile48844(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48844
  ! Wrapper
  pure subroutine get_residence_of_tile48848(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48848
  ! Wrapper
  pure subroutine get_residence_of_tile48884(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48884
  ! Wrapper
  pure subroutine get_residence_of_tile48888(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_standard_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile48888
  ! Wrapper
  pure subroutine get_residence_of_tile84444(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84444
  ! Wrapper
  pure subroutine get_residence_of_tile84448(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84448
  ! Wrapper
  pure subroutine get_residence_of_tile84484(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84484
  ! Wrapper
  pure subroutine get_residence_of_tile84488(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84488
  ! Wrapper
  pure subroutine get_residence_of_tile84844(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84844
  ! Wrapper
  pure subroutine get_residence_of_tile84848(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84848
  ! Wrapper
  pure subroutine get_residence_of_tile84884(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84884
  ! Wrapper
  pure subroutine get_residence_of_tile84888(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_standard_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile84888
  ! Wrapper
  pure subroutine get_residence_of_tile88444(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88444
  ! Wrapper
  pure subroutine get_residence_of_tile88448(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88448
  ! Wrapper
  pure subroutine get_residence_of_tile88484(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88484
  ! Wrapper
  pure subroutine get_residence_of_tile88488(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_standard_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88488
  ! Wrapper
  pure subroutine get_residence_of_tile88844(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88844
  ! Wrapper
  pure subroutine get_residence_of_tile88848(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_standard_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88848
  ! Wrapper
  pure subroutine get_residence_of_tile88884(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_standard_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88884
  ! Wrapper
  pure subroutine get_residence_of_tile88888(arr,globaltilenumber,rank,pos,idx,widx)
     implicit none
     type(tensor), intent(in) :: arr
     integer(tensor_long_int), intent(in)  :: globaltilenumber
     integer(tensor_long_int), intent(out) :: rank
     integer(tensor_long_int), intent(out) :: pos
     integer(tensor_long_int), intent(out) :: idx
     integer(tensor_long_int), intent(out) :: widx
     include "get_residence_wrapper.inc"
  end subroutine get_residence_of_tile88888

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: calcualte (actual) tile dimensions, wrapper 
  !        to get_Tsize for the general user, where 
  !        input is a tensor
  !Input:
  !       - self: the tensor
  !       - tidx: the global tile index
  !Output:
  !       - tdim: the (actual) tile dimensions

  !Wrapper
  pure function tensor_get_amtd_c(self,tidx) result(tdim)
     implicit none
     integer                   :: tdim(tensor_get_mode(self))
     class(tensor), intent(in) :: self
     integer,       intent(in) :: tidx
     tdim = get_Tsize_m(tidx,tensor_get_dims(self),tensor_get_tdim(self),tensor_get_mode(self))
  end function tensor_get_amtd_c
  ! Wrapper
  pure function tensor_get_amtd_m(self,tidx) result(tdim)
     implicit none
     integer                   :: tdim(tensor_get_mode(self))
     class(tensor), intent(in) :: self
     integer,       intent(in) :: tidx(tensor_get_mode(self))
     tdim = get_Tsize_m(tidx,tensor_get_dims(self),tensor_get_tdim(self),tensor_get_mode(self))
  end function tensor_get_amtd_m
  ! Wrapper
  pure function tensor_get_actd_c(self,tidx) result(tdim)
     implicit none
     integer                   :: tdim
     class(tensor), intent(in) :: self
     integer,       intent(in) :: tidx
     tdim = get_Tsize_c(tidx,tensor_get_dims(self),tensor_get_tdim(self),tensor_get_mode(self))
  end function tensor_get_actd_c
  ! Wrapper
  pure function tensor_get_actd_m(self,tidx) result(tdim)
     implicit none
     integer                   :: tdim
     class(tensor), intent(in) :: self
     integer,       intent(in) :: tidx(tensor_get_mode(self))
     tdim = get_Tsize_c(tidx,tensor_get_dims(self),tensor_get_tdim(self),tensor_get_mode(self))
  end function tensor_get_actd_m

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: broadcast a tensor structure. This function is tensor_buffer aware
  !Input:
  !       - root, optional root for the bcast, default 0
  !Output:
  !       - self: the tensor to bcast (in for root out for recievers)
  subroutine tensor_bcast_data(self,root)
    implicit none
    class(tensor) :: self
    integer(tensor_mpi_kind), intent(in), optional :: root

    integer :: Ttype
    integer(tensor_mpi_kind) :: iroot
    call tensor_stack_push("tensor_bcast_data")

#ifdef VAR_MPI
    iroot = 0
    if(present(root))iroot = root
    Ttype = tensor_get_type(self)
    call BasicTensor_bcast_data(self%p,Ttype,iroot)
#endif

    call tensor_stack_pop()
  end subroutine tensor_bcast_data

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: copy a sweet tensor
  !Input:
  !       - force_sync: synchronize nodes after the operation
  !       - order: reorder while copying
  !Output:
  !       - f_T: from tensor
  !       - t_T: to   tensor
  !       - buf: optional buffer specification
  subroutine SweetTensor_cp_data(f_T,t_T,order,buf,DataAsync,force_sync)
    implicit none
    class(SweetTensor),intent(in)    :: f_T
    class(SweetTensor),intent(inout) :: t_T
    integer, intent(in),optional :: order(t_T%mode)
    type(buffer_spec), intent(inout), optional :: buf
    logical, intent(in), optional :: force_sync,DataAsync
    integer :: i
    real(tensor_dp) :: tilemem,MemFree
    integer :: o(f_T%mode),ro(f_T%mode), n
    logical :: fs, UpdateFullTensorFromOneNode, simple
    call tensor_stack_push("SweetTensor_cp_data")

    if(f_T%nelms/=t_T%nelms)then
      call tensor_status_quit("arrays need the same number of elements",7353)
    endif

    if(present(order))then
       o = order
    else
       do i=1,f_T%mode
          o(i) = i
       enddo
    endif
    simple = .true.
    do i = 1, f_T%mode
       ro(o(i)) = i
       if(o(i)/=1) simple=.false.
    enddo

    fs = .false.
    if(present(force_sync))fs=force_sync
    UpdateFullTensorFromOneNode=.false.
    if(present(DataAsync))UpdateFullTensorFromOneNode=DataAsync
    
    select type(f_T)
    class is (DenseTensor)

       select type(t_T)

       class is (DenseTensor)

          if( simple )then
             n = size(f_T%p)
             call dcopy(n,f_T%p,1,t_T%p,1)
          else
             call array_reorder(1.0E0_tensor_dp,f_T%p,f_T%dims,o,0.0E0_tensor_dp,t_T%p)
          endif
          fs = .false.

#ifdef VAR_MPI
       type is (TiledDistributedTensor)

          if(UpdateFullTensorFromOneNode)then
             call TiledDistributedTensor_scatter(1.0E0_tensor_dp,f_T%p,0.0E0_tensor_dp,t_T,f_T%nelms,order=order,buf=buf)
          else
             call PDMTensor_cp(t_T,f_T,ro,force_sync=force_sync)
          endif

#endif
       class default
          call tensor_status_quit("operation not yet implemented",lspdm_stdout)
       end select


#ifdef VAR_MPI

    type is (TiledDistributedTensor)

       select type(t_T)
       class is (DenseTensor)

          call TiledDistributedTensor_gather(1.0E0_tensor_dp,f_T,0.0E0_tensor_dp,t_T%p,t_T%nelms,order=order,buf=buf)

       type is (TiledDistributedTensor)

          call PDMTensor_cp(t_T,f_T,ro,force_sync=force_sync)

       class default

          call tensor_status_quit("operation not yet implemented 1",lspdm_stdout)

       end select


#endif
    class default
       call tensor_status_quit("operation not yet implemented 2",lspdm_stdout)
    end select

#ifdef VAR_MPI
    select type(t_T)
    type is (DenseReplicatedTensor)
       call DenseReplicatedTensor_sync(t_T)
    end select
#endif
    call tensor_stack_pop()
  end subroutine SweetTensor_cp_data

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: check if a tensor is initialized
  !Input:
  !       - self: the tensor
  !Output:
  !       - init: .true. if the tensor is initialized, .false. otherwise
  pure function tensor_is_initialized(self) result(init)
     implicit none
     type(tensor),intent(in) :: self
     logical :: init
     init = associated(self%p)
  end function tensor_is_initialized

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the integer type of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - Ttype: integer type defined in tensor_parameters.F90
  function tensor_get_type(self) result(Ttype)
    implicit none
    integer(tensor_standard_int) :: Ttype
    class(tensor),intent(in)     :: self
    call tensor_stack_push("tensor_get_type")

    Ttype = BasicTensor_get_type(self%p)

    call tensor_stack_pop()
  end function tensor_get_type

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the type of a tensor as string for debugging
  !Input:
  !       - self: the tensor
  !Output:
  !       - nom: a string for the type 
  function tensor_get_type_str(self) result(nom)
    implicit none
    character(tensor_name_length) :: nom
    class(tensor),intent(in)      :: self
    integer :: Ttype
    call tensor_stack_push("tensor_get_type_str")

    Ttype = BasicTensor_get_type(self%p)
    select case(Ttype)
    case (TT_DenseTensor)
       nom = "DenseTensor"
    case (TT_TiledTensor)
       nom = "TiledTensor"
#ifdef VAR_MPI
    case (TT_DenseReplicatedTensor)
       nom = "DenseReplicatedTensor"
    case (TT_TiledReplicatedTensor)
       nom = "TiledReplicatedTensor"
    case (TT_TiledDistributedTensor)
       nom = "TiledDistributedTensor"
#endif
    case default
       nom = "Unknown"
    end select

    call tensor_stack_pop()
  end function tensor_get_type_str

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   February, 2016
  !Intent: get the integer type of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - Ttype: integer type defined in tensor_parameters.F90
  function BasicTensor_get_type(self) result(Ttype)
     implicit none
     class(BasicTensor) :: self
     integer :: Ttype
     call tensor_stack_push("BasicTensor_get_type")

     select type(self)
     type is(DenseTensor1D)
        Ttype = TT_DenseTensor
     type is(DenseTensor2D)
        Ttype = TT_DenseTensor
     type is(DenseTensor3D)
        Ttype = TT_DenseTensor
     type is(DenseTensor4D)
        Ttype = TT_DenseTensor
     type is(DenseTensor5D)
        Ttype = TT_DenseTensor
     type is(DenseTensor6D)
        Ttype = TT_DenseTensor
     type is(DenseTensor7D)
        Ttype = TT_DenseTensor
     type is(DenseTensorND)
        Ttype = TT_DenseTensor
#ifdef VAR_MPI
     type is(DenseReplicatedTensor)
        Ttype = TT_DenseReplicatedTensor
     type is(TiledDistributedTensor)
        Ttype = TT_TiledDistributedTensor
     type is(TiledReplicatedTensor)
        Ttype = TT_TiledReplicatedTensor
#endif
     class default
        call tensor_status_quit("unknown tensor type",4886)
     end select

     call tensor_stack_pop()
  end function BasicTensor_get_type

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the access type of a tensor
  !Input:
  !       - self: the tensor
  !Output:
  !       - at: access type, possible values are AT_All, AT_Master
  !             and AT_None
  pure function tensor_get_access_type(self) result(at)
    implicit none
    integer(tensor_standard_int) :: at
    class(tensor), intent(in)    :: self

    at = BasicTensor_get_access_type(self%p)

  end function tensor_get_access_type
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the access type of a tensor as a string for easy printing and
  !        debugging
  !Input:
  !       - self: the tensor
  !Output:
  !       - at: access type as string
  function tensor_get_access_type_str(self) result(ats)
     implicit none
     !> output  tensor
     class(tensor) :: self
     integer :: at
     character(13) :: ats
     call tensor_stack_push("tensor_get_access_type_str")

     at = BasicTensor_get_access_type(self%p)

     select case(at)
     case(AT_None)
        ats = "None"
     case(AT_Master)
        ats = "Master"
     case(AT_All)
        ats = "All"
     case default
        call tensor_status_quit("wrong access type",4886)
     end select

     call tensor_stack_pop()
  end function tensor_get_access_type_str

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get the access type of a BasicTensor
  !Input:
  !       - self: the BasicTensor
  !Output:
  !       - at: access type, possible values are AT_All, AT_Master
  !             and AT_None
  pure function BasicTensor_get_access_type(self) result(at)
    implicit none
    integer                        :: at
    class(BasicTensor), intent(in) :: self

    select type(self)
#ifdef VAR_MPI
    type is(DenseReplicatedTensor)
       at = self%mpi%access_type
    type is(TiledDistributedTensor)
       at = self%mpi%access_type
    type is(TiledReplicatedTensor)
       at = self%mpi%access_type
#endif
    class default
       at = AT_None
    end select

  end function BasicTensor_get_access_type
end module tensor_WorkingType_module
