module tensor_WorkingType_module

use tensor_parameters_module
use tensor_counters_module
use tensor_type_allocator_module
use tensor_mpi_interface_module
use reorder_frontend_module
use tensor_DenseTensor_type_module
use tensor_pdm_operations_module
use tensor_blas1_like_module

use tensor_get_tile_module
use tensor_put_tile_module
use tensor_acc_tile_module

type, extends(BasicWorkingTypeTensor) :: tensor_new
   contains
   procedure :: get_nelms               => tensor_get_nelms
   procedure :: get_mode                => tensor_get_mode
   procedure :: get_dims                => tensor_get_dims
   procedure :: get_tdim                => tensor_get_tdim
   procedure :: get_ntpm                => tensor_new_get_ntpm
   procedure :: get_dims_idx            => tensor_get_dims_idx
   procedure :: get_tdim_idx            => tensor_get_tdim_idx
   procedure :: get_ntpm_idx            => tensor_new_get_ntpm_idx
   procedure :: get_nlti                => tensor_new_get_nlti
   procedure :: get_elm                 => tensor_get_element
   procedure :: set_elm                 => tensor_set_element
   !procedure :: set_data                => tensor_set_data
   procedure :: init_dense              => tensor_init_dense_type
   procedure :: init_tiled              => tensor_init_tiled_type
   procedure :: print_tiles             => tensor_print_tiles
   procedure :: norm                    => tensor_calc_norm_x
   procedure :: zero                    => tensor_zero_new
   procedure :: random                  => tensor_random_new
   procedure :: assoc                   => tensor_assoc
   procedure :: deassoc                 => tensor_deassoc
   procedure :: get_addr                => tensor_get_address
   procedure :: is_TiledDistributed     => tensor_is_TiledDistributed
   procedure :: is_TiledReplicated      => tensor_is_TiledReplicated
   procedure :: is_Dense                => tensor_is_Dense
   procedure :: is_DenseReplicated      => tensor_is_DenseReplicated
   procedure :: data_ptr                => tensor_get_data_ptr
   procedure :: tile_acc                => tensor_new_acctile_combidx_c
   procedure :: tile_put                => tensor_new_puttile_combidx_c
   procedure :: tile_get                => tensor_new_gettile_combidx_c
   procedure :: sync_replicated         => tensor_new_sync_replicated
#ifdef VAR_MPI
   procedure :: get_mpi_offset          => tensor_get_mpi_offset
   procedure :: ainit_tiled_replicated  => tensor_ainit_tiled_replicated_type
   procedure :: minit_tiled_replicated  => tensor_minit_tiled_replicated_type
   procedure :: ainit_tiled_distributed => tensor_ainit_tiled_distributed_type
   procedure :: minit_tiled_distributed => tensor_minit_tiled_distributed_type
   procedure :: switch_access           => tensor_switch_access_type
   procedure :: identify                => tensor_identify
   procedure :: set_access_type         => tensor_set_access_type
   procedure :: get_access_type         => tensor_get_access_type
   procedure :: get_access_type_str     => tensor_get_access_type_str
   procedure :: scatter                 => tensor_new_scatter
   procedure :: gather                  => tensor_new_gather
   procedure :: flush_win               => tensor_new_flush_win
   procedure :: lock_wins               => tensor_new_lock_wins
   procedure :: unlock_wins             => tensor_new_unlock_wins
   procedure :: lock_local_wins         => tensor_new_lock_local_wins
   procedure :: unlock_local_wins       => tensor_new_unlock_local_wins
   procedure :: tile_loc                => tensor_new_get_residence_of_tile
   procedure :: local_tile_gt           => tensor_local_tile_gt
   procedure :: local_tile_dims         => tensor_local_tile_dims
   procedure :: local_tile_dims_idx     => tensor_local_tile_dims_idx
   procedure :: local_tile_ptr          => tensor_local_tile_ptr
   procedure :: tile_lock_win           => tensor_tile_lock_win
   procedure :: tile_unlock_win         => tensor_tile_unlock_win
#endif
   procedure :: free => tensor_free_tf
end type tensor_new

contains

  pure function  tensor_get_nelms(self) result(nelms)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer(kind=tensor_long_int) :: nelms
     nelms = BasicTensor_get_nelms(self%p)
  end function tensor_get_nelms
  pure function  BasicTensor_get_nelms(self) result(nelms)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer(kind=tensor_long_int) :: nelms
     select type(self)
     class is (SweetTensor)
        nelms = self%nelms
     end select
  end function BasicTensor_get_nelms
  pure function  tensor_get_mode(self) result(mode)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer :: mode
     mode = BasicTensor_get_mode(self%p)
  end function tensor_get_mode
  pure function  BasicTensor_get_mode(self) result(mode)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer :: mode
     select type(self)
     class is (SweetTensor)
        mode = self%mode
     end select
  end function BasicTensor_get_mode
  pure function  tensor_get_dims(self) result(dims)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer                       :: dims(tensor_get_mode(self))
     dims = BasicTensor_get_dims(self%p,self%get_mode())
  end function tensor_get_dims
  pure function  BasicTensor_get_dims(self,mode) result(dims)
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
  pure function  tensor_get_dims_idx(self,idx) result(dims)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer, intent(in)           :: idx
     integer                       :: dims
     dims = BasicTensor_get_dims_idx(self%p,idx)
  end function tensor_get_dims_idx
  pure function  BasicTensor_get_dims_idx(self,idx) result(dims)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: idx
     integer                        :: dims
     select type(self)
     class is (SweetTensor)
        dims = self%dims(idx)
     end select
  end function BasicTensor_get_dims_idx

  subroutine tensor_get_address(self,addr)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in)  :: self
     integer, intent(out)           :: addr(:)
     class(BasicTensor), pointer    :: T

     T => self%p
     select type(T)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        addr = T%mpi%addr
#endif
     class default
        addr = -1
     end select
  end subroutine tensor_get_address

  pure function  tensor_get_tdim(self) result(tdim)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer                       :: tdim(tensor_get_mode(self))
     tdim = BasicTensor_get_tdim(self%p,self%get_mode())
  end function tensor_get_tdim
  pure function  BasicTensor_get_tdim(self,mode) result(tdim)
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
  pure function  tensor_get_tdim_idx(self,idx) result(tdim)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer, intent(in)           :: idx
     integer                       :: tdim
     tdim = BasicTensor_get_tdim_idx(self%p,idx)
  end function tensor_get_tdim_idx
  pure function  BasicTensor_get_tdim_idx(self,idx) result(tdim)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: idx
     integer                        :: tdim
     select type(self)
     class is (TiledTensor)
        tdim = self%tdim(idx)
     class is (DenseTensor)
        tdim = self%dims(idx)
     class default
        tdim = -1
     end select
  end function BasicTensor_get_tdim_idx
  pure function  tensor_new_get_ntpm(self) result(ntpm)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer                       :: ntpm(tensor_get_mode(self))
     ntpm = BasicTensor_get_ntpm(self%p,tensor_get_mode(self))
  end function tensor_new_get_ntpm
  pure function  BasicTensor_get_ntpm(self,mode) result(ntpm)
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
  pure function  tensor_new_get_ntpm_idx(self,idx) result(ntpm)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer, intent(in)           :: idx
     integer                       :: ntpm
     ntpm = BasicTensor_get_ntpm_idx(self%p,idx)
  end function tensor_new_get_ntpm_idx
  pure function  BasicTensor_get_ntpm_idx(self,idx) result(ntpm)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: idx
     integer                        :: ntpm
     select type(self)
     class is (TiledTensor)
        ntpm = self%ntpm(idx)
     class is (DenseTensor)
        ntpm = 1
     class default
        ntpm = -1
     end select
  end function BasicTensor_get_ntpm_idx
  pure function  tensor_new_get_nlti(self) result(nlti)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer                       :: nlti
     nlti = BasicTensor_get_nlti(self%p,tensor_get_mode(self))
  end function tensor_new_get_nlti
  pure function  BasicTensor_get_nlti(self,mode) result(nlti)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer, intent(in)            :: mode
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
  pure function  tensor_local_tile_gt(self,lt_idx) result(gt)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer,intent(in) :: lt_idx
     integer :: gt
     gt = BasicTensor_local_tile_gt(self%p,lt_idx)
  end function tensor_local_tile_gt
  pure function  BasicTensor_local_tile_gt(self,lt_idx) result(gt)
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
  pure function  tensor_local_tile_dims(self,lt_idx) result(dims)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer,intent(in) :: lt_idx
     integer :: dims(tensor_get_mode(self))
     dims = BasicTensor_local_tile_dims(self%p,lt_idx)
  end function tensor_local_tile_dims
  pure function  BasicTensor_local_tile_dims(self,lt_idx) result(dims)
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
        dims = self%ti(lt_idx)%d
     class is (DenseTensor)
        dims = self%dims
     class default
        dims = -1
     end select
  end function BasicTensor_local_tile_dims
  pure function  tensor_local_tile_dims_idx(self,lt_idx,idx) result(dims)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer,intent(in) :: lt_idx,idx
     integer :: dims
     dims = BasicTensor_local_tile_dims_idx(self%p,lt_idx,idx)
  end function tensor_local_tile_dims_idx
  pure function  BasicTensor_local_tile_dims_idx(self,lt_idx,idx) result(dims)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx,idx
     integer :: dims
     select type(self)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        dims = self%ti(lt_idx)%d(idx)
#endif
     class is (TiledTensor)
        dims = self%ti(lt_idx)%d(idx)
     class is (DenseTensor)
        dims = self%dims(idx)
     class default
        dims = -1
     end select
  end function BasicTensor_local_tile_dims_idx
  pure function  tensor_local_tile_ptr(self,lt_idx) result(ptr)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer,intent(in) :: lt_idx
     real(tensor_dp), pointer :: ptr(:)
     ptr => BasicTensor_local_tile_ptr(self%p,lt_idx)
  end function tensor_local_tile_ptr
  pure function  BasicTensor_local_tile_ptr(self,lt_idx) result(ptr)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx
     real(tensor_dp), pointer :: ptr(:)
     select type(self)
     class is (TiledTensor)
        ptr => self%ti(lt_idx)%t
     class is (DenseTensor)
        ptr => self%p
     class default
        ptr => null()
     end select
  end function BasicTensor_local_tile_ptr
  pure function  tensor_get_data_ptr(self) result(ptr)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     real(tensor_dp), pointer :: ptr(:)
     ptr => BasicTensor_get_data_ptr(self%p)
  end function tensor_get_data_ptr
  pure function  BasicTensor_get_data_ptr(self) result(ptr)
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
  pure function  tensor_get_mpi_offset(self) result(mpi_offset)
     implicit none
     !> the tensor to free
     class(tensor_new), intent(in) :: self
     integer :: mpi_offset
     mpi_offset = BasicTensor_get_mpi_offset(self%p)
  end function tensor_get_mpi_offset
  pure function  BasicTensor_get_mpi_offset(self) result(mpi_offset)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer :: mpi_offset
     select type(self)
     type is (TiledDistributedTensor)
        mpi_offset = self%mpi%offset
     class default
        mpi_offset = -1
     end select
  end function BasicTensor_get_mpi_offset

  function  tensor_get_element(self,idx) result(elm)
     implicit none
     !> the tensor to free
     class(tensor_new) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp) :: elm
     elm = tensor_get_element_basic(self%p,idx)
  end function tensor_get_element
  function  tensor_get_element_basic(self,idx) result(elm)
     implicit none
     !> the tensor to free
     class(BasicTensor) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp) :: elm

     select type(self)
     class is (SweetTensor)
        if(size(idx)/=self%mode)then
           call tensor_status_quit("ERROR(tensor_get_element): wrong number of elements in idx",7464)
        endif
        elm = self%get_elm(idx)
     class default
        call tensor_status_quit("ERROR(tensor_get_element): wrong tensor class",4884)
     end select
  end function tensor_get_element_basic
  subroutine  tensor_set_element(self,idx,elm)
     implicit none
     !> the tensor to free
     class(tensor_new) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp), intent(in) :: elm
     call tensor_set_element_basic(self%p,idx,elm)
  end subroutine tensor_set_element
  subroutine  tensor_set_element_basic(self,idx,elm)
     implicit none
     !> the tensor to free
     class(BasicTensor) :: self
     integer, intent(in) :: idx(:)
     real(tensor_dp), intent(in) :: elm

     select type(self)
     class is (SweetTensor)
        if(size(idx)/=self%mode)then
           call tensor_status_quit("ERROR(tensor_set_element): wrong number of elements in idx",7464)
        endif
        call self%set_elm(idx,elm)
     class default
        call tensor_status_quit("ERROR(tensor_set_element): wrong tensor class",4884)
     end select
  end subroutine tensor_set_element_basic
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for dense tensors
  subroutine  tensor_init_dense_type(self,dims,mode,bg)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 

    call tensor_init_dense(self%p,dims,mode,bg=bg)

  end subroutine  tensor_init_dense_type

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for dense tensors
  subroutine  tensor_init_dense(T,dims,mode,bg)
    implicit none
    !> output  tensor
    class(BasicTensor), pointer :: T
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 
    !Template tensors
    type(DenseTensor1D) :: Temp1
    type(DenseTensor2D) :: Temp2
    type(DenseTensor3D) :: Temp3
    type(DenseTensor4D) :: Temp4
    type(DenseTensor5D) :: Temp5
    type(DenseTensor6D) :: Temp6
    type(DenseTensor7D) :: Temp7
    type(DenseTensorND) :: TempN

    if(associated(T))then
       call tensor_status_quit("ERROR(tensor_init_dense): tensor is already initialized",83)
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
       call tensor_status_quit("ERROR(tensor_init_dense): wrong class",8484)
    end select

  end subroutine tensor_init_dense

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled tensors
  subroutine  tensor_init_tiled_type(self,dims,mode,bg)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 

    call tensor_init_tiled_type_p(self%p,dims,mode,bg=bg)

  end subroutine  tensor_init_tiled_type

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled tensors
  subroutine tensor_init_tiled_type_p(T,dims,mode,bg)
    implicit none
    !> output  tensor
    class(BasicTensor), pointer :: T
    type(TiledTensor) :: Temp
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    logical, intent(in), optional :: bg 

    if(associated(T))then
       call tensor_status_quit("ERROR(tensor_init_tiled_type): tensor is already initialized",83)
    endif

    allocate(T, source = Temp)

    select type(T)
    class is(TiledTensor)
       call TiledTensor_init_all(T,dims,mode,bg=bg)
    class default
       call tensor_status_quit("ERROR(tensor_init_tiled_type): wrong class",83)
    end select

  end subroutine tensor_init_tiled_type_p



  subroutine  tensor_free_tf(self)
    implicit none
    !> the tensor to free
    class(tensor_new) :: self

    call tensor_free_tf_p(self%p)

  end subroutine tensor_free_tf

  subroutine  tensor_print_tiles(self)
     implicit none
     !> the tensor to free
     class(tensor_new) :: self
     call tensor_print_tiles_p(self%p)
  end subroutine tensor_print_tiles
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

  function  tensor_calc_norm_x(self,x) result(elm)
     implicit none
     class(tensor_new) :: self
     real(tensor_dp), intent(in), optional :: x
     real(tensor_dp) :: elm
     elm = tensor_calc_norm_x_p(self%p,x=x)
  end function tensor_calc_norm_x
  function  tensor_calc_norm_x_p(self,x) result(elm)
     implicit none
     class(BasicTensor), pointer :: self
     real(tensor_dp), intent(in), optional :: x
     real(tensor_dp)    :: elm
     integer(kind=tensor_long_int) :: i,t
     real(tensor_dp)    :: x_int
     x_int = 2.0_tensor_dp
     if(present(x)) x_int = x

     elm = 0.0_tensor_dp

     select type(self)
     class is (DenseTensor)
        do i = 1, self%nelms
           elm = elm + self%p(i)**x_int
        end do
        elm = elm**(1.0_tensor_dp/x_int)
     type is (TiledTensor)
        do t = 1, self%ntiles
           do i = 1, self%ti(t)%e
              elm = elm + self%ti(t)%t(i)**x_int
           end do
        end do
        elm = elm**(1.0_tensor_dp/x_int)
#ifdef VAR_MPI 
     type is (TiledDistributedTensor)
        elm = tensor_TiledDistributed_norm(self,x_int)
#endif
     class default
        stop 1
        call tensor_status_quit("ERROR(tensor_calc_norm_x_p): wrong type",38)
     end select


  end function tensor_calc_norm_x_p
  subroutine tensor_zero_new(self)
     implicit none
     class(tensor_new) :: self

     call BasicTensor_zero(self%p)

  end subroutine tensor_zero_new

  subroutine BasicTensor_zero(p)
     implicit none
     class(BasicTensor), pointer :: p
     integer :: i, ntiles
     type(tile), pointer         :: t(:)

      
     select type(p)
     class is (DenseTensor)
        !$omp workshare
        p%p=0.0E0_tensor_dp
        !$omp end workshare
     type is (TiledTensor)
        ntiles =  p%ntiles
        t      => p%ti
        !$omp parallel do default(none) shared(t,ntiles) private(i)
        do i=1,ntiles
           t(i)%t = 0.0E0_tensor_dp
        enddo
        !$omp end parallel do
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

  subroutine tensor_random_new(self)
     implicit none
     class(tensor_new) :: self

     call BasicTensor_random(self%p)

  end subroutine tensor_random_new

  subroutine BasicTensor_random(p)
     implicit none
     class(BasicTensor), pointer :: p
     integer :: i, ntiles
     type(tile), pointer         :: t(:)

      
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
        call tensor_status_quit("ERROR(tensor_zero):not yet implemented",-1)
     end select

  end subroutine BasicTensor_random

  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief switch the access type of a tensor (collective)
  subroutine tensor_switch_access_type(self)
    implicit none
    !> output  tensor
    class(tensor_new) :: self

#ifdef VAR_MPI
    call BasicTensor_switch_access(self%p)
#endif

  end subroutine tensor_switch_access_type
  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief identify tensor on the slaves (collective) 
  subroutine tensor_identify(self)
    implicit none
    !> output  tensor
    class(tensor_new) :: self

#ifdef VAR_MPI
    call BasicTensor_identify(self%p)
#endif

  end subroutine tensor_identify

  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief associate a fortan dense type with a tensor
  subroutine tensor_assoc(self,fort,dims)
    implicit none
    !> output  tensor
    class(tensor_new)       :: self
    integer, intent(in)     :: dims(:)
    real(tensor_dp), target :: fort(product(dims))

    call tensor_assoc_p(self%p,fort,dims)

  end subroutine tensor_assoc
  subroutine tensor_assoc_p(T,fort,dims)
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
       T%p => fort
       call DenseTensor_assoc(T,dims,mode)
    class default
       call tensor_status_quit("ERROR(tensor_assoc): wrong class",8484)
    end select

  end subroutine tensor_assoc_p

  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief deassociate a fortan dense type from tensor
  subroutine tensor_deassoc(self)
    implicit none
    !> output  tensor
    class(tensor_new) :: self

    call tensor_deassoc_p(self%p)

  end subroutine tensor_deassoc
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
       T%p => null()
       call SweetTensor_deassoc(T)
    class default
       call tensor_status_quit("ERROR(tensor_deassoc): wrong class",8484)
    end select

    deallocate(T)
    T => null()
  end subroutine tensor_deassoc_p

  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief check if tensor is tiled distributed
  function tensor_is_TiledDistributed(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor_new),intent(in) :: self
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
  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief check if tensor is tiled replicated
  function tensor_is_TiledReplicated(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor_new),intent(in) :: self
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
  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief check if tensor is of class Dense
  function tensor_is_Dense(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor_new),intent(in) :: self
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
  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief check if tensor is dense replicated
  function tensor_is_DenseReplicated(self) result(is_type)
    implicit none
    !> output  tensor
    class(tensor_new),intent(in) :: self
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


  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief synchronize the instances fom
  subroutine tensor_new_sync_replicated(self,from)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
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

  end subroutine tensor_new_sync_replicated

!MPI DEPENDENT ROUTINES  
#ifdef VAR_MPI
  !> \author Patrick Ettenhuber
  !> \date November 2015
  !> \brief initialization for tiled replicated tensors
  subroutine  tensor_ainit_tiled_replicated_type(self,dims,mode,tdim,bg)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    integer, intent(in), optional :: tdim(mode)
    logical, intent(in), optional :: bg 

    call tensor_ainit_tiled_replicated_type_p(self%p,dims,mode,int(AT_ALL_ACCESS),tdim=tdim,bg=bg)

  end subroutine  tensor_ainit_tiled_replicated_type
  !> \author Patrick Ettenhuber
  !> \date November 2015
  !> \brief initialization for tiled replicated tensors
  subroutine  tensor_minit_tiled_replicated_type(self,dims,mode,tdim,bg)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    integer, intent(in), optional :: tdim(mode)
    logical, intent(in), optional :: bg 

    call tensor_minit_tiled_replicated_type_p(self%p,dims,mode,tdim=tdim,bg=bg)

  end subroutine  tensor_minit_tiled_replicated_type

  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled distributed tensors
  subroutine  tensor_ainit_tiled_distributed_type(self,dims,mode,tdim,bg,fo)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    integer, intent(in), optional :: tdim(mode)
    logical, intent(in), optional :: bg 
    integer, intent(in), optional :: fo

    call tensor_ainit_tiled_distributed_type_p(self%p,dims,mode,int(AT_ALL_ACCESS),tdim=tdim,bg=bg,fo=fo)

  end subroutine  tensor_ainit_tiled_distributed_type
  !> \author Patrick Ettenhuber
  !> \date September 2015
  !> \brief initialization for tiled distributed tensors
  subroutine  tensor_minit_tiled_distributed_type(self,dims,mode,tdim,bg,fo)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    !> nmodes=order of the array, dims=dimensions in each mode
    integer, intent(in) :: mode
    integer, intent(in) :: dims(mode)
    integer, intent(in), optional :: tdim(mode)
    logical, intent(in), optional :: bg 
    integer, intent(in), optional :: fo

    call tensor_minit_tiled_distributed_type_p(self%p,dims,mode,tdim=tdim,bg=bg,fo=fo)

  end subroutine  tensor_minit_tiled_distributed_type

  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief set the access type of a tensor
  subroutine tensor_set_access_type(self,at)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    integer, intent(in) :: at

    call tensor_set_access_type_p(self%p,at)

  end subroutine  tensor_set_access_type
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

  end subroutine  tensor_set_access_type_p
  !> \author Patrick Ettenhuber
  !> \date October 2015
  !> \brief get the access type of a tensor
  function tensor_get_access_type(self) result(at)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    integer :: at

    at = tensor_get_access_type_p(self%p)

  end function  tensor_get_access_type
  function tensor_get_access_type_p(self) result(at)
    implicit none
    !> output  tensor
    class(BasicTensor) :: self
    integer :: at

    select type(self)
    type is(DenseReplicatedTensor)
       at = self%mpi%access_type
    type is(TiledDistributedTensor)
       at = self%mpi%access_type
    type is(TiledReplicatedTensor)
       at = self%mpi%access_type
    class default
       call tensor_status_quit("ERROR(tensor_get_access_type_p): wrong tensor class",4886)
    end select

  end function  tensor_get_access_type_p
  function tensor_get_access_type_str(self) result(ats)
    implicit none
    !> output  tensor
    class(tensor_new) :: self
    integer :: at
    character(13) :: ats

    at = tensor_get_access_type_p(self%p)

    select case(at)
    case(AT_NO_PDM_ACCESS)
       ats = "NO PDM ACCESS"
    case(AT_MASTER_ACCESS)
       ats = "MASTER ACCESS"
    case(AT_ALL_ACCESS)
       ats = "ALL ACCESS   "
    case default
       call tensor_status_quit("ERROR(tensor_get_access_type_str): wrong access type",4886)
    end select

  end function  tensor_get_access_type_str

  subroutine tensor_new_gather(T,fort,pre1,pre2,order,buf)
     implicit none
     class(tensor_new), intent(in)                :: T
     real(tensor_dp),   intent(inout)             :: fort(tensor_get_nelms(T))
     real(tensor_dp),   intent(in),    optional   :: pre1,pre2
     integer,           intent(in),    optional   :: order(:)
     type(buffer_spec), intent(inout), optional   :: buf
     class(BasicTensor), pointer :: TD
     real(tensor_dp) :: p1,p2

     p1 = 1.0E0_tensor_dp
     p2 = 0.0E0_tensor_dp

     if(present(pre1)) p1 = pre1
     if(present(pre2)) p2 = pre2

     TD => T%p

     select type(TD)
     type is (TiledDistributedTensor)
        call TiledDistributedTensor_gather(p1,TD,p2,fort,TD%nelms,order=order,buf=buf)
     class default
        call tensor_status_quit("ERROR(tensor_gather): only for TiledDistributedTensor",-1)
     end select

  end subroutine tensor_new_gather

  subroutine tensor_new_scatter(T,fort,pre1,pre2,order,buf)
     implicit none
     class(tensor_new), intent(in)                :: T
     real(tensor_dp),   intent(in)                :: fort(tensor_get_nelms(T))
     real(tensor_dp),   intent(in),    optional   :: pre1,pre2
     integer,           intent(in),    optional   :: order(:)
     type(buffer_spec), intent(inout), optional   :: buf
     class(BasicTensor), pointer :: TD
     real(tensor_dp) :: p1,p2

     p1 = 1.0E0_tensor_dp
     p2 = 0.0E0_tensor_dp

     if(present(pre1)) p1 = pre1
     if(present(pre2)) p2 = pre2

     TD => T%p

     select type(TD)
     type is (TiledDistributedTensor)
        call TiledDistributedTensor_scatter(p1,fort,p2,TD,TD%nelms,order=order,buf=buf)
     class default
        call tensor_status_quit("ERROR(tensor_gather): only for TiledDistributedTensor",-1)
     end select
  end subroutine tensor_new_scatter
  subroutine tensor_new_flush_win(T,node,gtidx,local,only_owner)
     implicit none
     class(tensor_new) :: T
     integer(kind=tensor_mpi_kind), intent(in), optional :: node
     integer, intent(in), optional :: gtidx
     logical, intent(in), optional :: local,only_owner
     class(BasicTensor), pointer :: TD
     TD => T%p
     select type(TD)
     type is (TiledDistributedTensor)
        call  TiledDistributedTensor_flush_win(TD,node=node,gtidx=gtidx,local=local,only_owner=only_owner)
     class default
        call tensor_status_quit("ERROR(tensor_new_flush_win): only for TiledDistributedTensor",-1)
     end select

  end subroutine tensor_new_flush_win
  subroutine tensor_new_lock_wins(T,locktype,assert,all_nodes,check)
     implicit none
     class(tensor_new) :: T
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     logical, optional,intent(in) :: all_nodes, check
     call tensor_lock_wins_class(T%p,locktype,assert=assert,all_nodes=all_nodes,check=check)
  end subroutine tensor_new_lock_wins
  subroutine tensor_new_unlock_wins(T,check,all_nodes)
     implicit none
     class(tensor_new) :: T
     logical, intent(in),optional:: check
     logical, optional,intent(in) :: all_nodes
     call tensor_unlock_wins_class(T%p,check=check,all_nodes=all_nodes)
  end subroutine tensor_new_unlock_wins

  subroutine tensor_new_lock_local_wins(T,locktype,assert)
     implicit none
     class(tensor_new) :: T
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     call tensor_lock_local_wins_class(T%p,locktype,assert=assert)
  end subroutine tensor_new_lock_local_wins
  subroutine tensor_new_unlock_local_wins(T)
     implicit none
     class(tensor_new) :: T
     call tensor_unlock_local_wins_class(T%p)
  end subroutine tensor_new_unlock_local_wins

  ! get the position of a tile based on its column major ordered index
  function tensor_new_get_residence_of_tile(self,nr) result(residence)
     implicit none
     class(tensor_new)   :: self
     integer, intent(in) :: nr
     integer :: residence
     residence = tensor_new_get_residence_of_tile_p(self%p,nr)
  end function tensor_new_get_residence_of_tile
  function tensor_new_get_residence_of_tile_p(self,nr) result(residence)
     implicit none
     class(BasicTensor) :: self
     integer, intent(in) :: nr
     integer :: residence
     integer(kind=tensor_long_int) :: nnod, offset, tsize, gtnr, rank, pos, idx, widx
     select type(self)
     type is (TiledDistributedTensor)
        nnod   = self%mpi%nnod
        offset = self%mpi%offset
        tsize  = self%tsize
        gtnr   = nr

        call get_residence_of_tile_basic(nnod,offset,tsize,gtnr,rank,pos,idx,widx)

        residence = rank
     end select
  end function tensor_new_get_residence_of_tile_p
  subroutine tensor_new_acctile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     !> input array for which a tile should be accumulated
     class(tensor_new),intent(in)  :: T
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)            :: modidx(tensor_get_mode(T))
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     Tp => T%p
     select type(Tp)
     class is (TiledTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_new_acctile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     end select
  end subroutine tensor_new_acctile_modeidx_c
  subroutine tensor_new_gettile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor_new),intent(in) ::T
     integer,intent(in)            :: modidx(tensor_get_mode(T))
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     Tp => T%p
     select type(Tp)
     type is (TiledDistributedTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_new_gettile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     end select
  end subroutine tensor_new_gettile_modeidx_c
  subroutine tensor_new_puttile_modeidx_c(T,modidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor_new),intent(in) :: T
     integer,intent(in)            :: modidx(tensor_get_mode(T))
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind), intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: cidx
     class(BasicTensor), pointer :: Tp
     Tp => T%p
     select type(Tp)
     type is (TiledDistributedTensor)
        cidx = get_cidx(modidx,Tp%ntpm,Tp%mode)
        call tensor_new_puttile_combidx_c(T,cidx,fort,flush_it=flush_it,req=req,tdim=tdim)
     end select
  end subroutine tensor_new_puttile_modeidx_c

  subroutine tensor_tile_lock_win(T,ti_idx,locktype,assert)
     implicit none
     class(tensor_new)     :: T
     integer, intent(in)   :: ti_idx
     character, intent(in) :: locktype
     integer(kind=tensor_mpi_kind), optional,intent(in) :: assert
     call tensor_lock_win(T%p,ti_idx,locktype,assert=assert)
  end subroutine tensor_tile_lock_win
  subroutine tensor_tile_unlock_win(T,ti_idx)
     implicit none
     class(tensor_new) :: T
     integer, intent(in)   :: ti_idx
     call tensor_unlock_win(T%p,ti_idx)
  end subroutine tensor_tile_unlock_win
#endif

  subroutine tensor_new_acctile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     !> input array for which a tile should be accumulated
     class(tensor_new),intent(in)  :: T
     !> input, the index of the tile in modular form and the number of elements
     integer,intent(in)            :: cidx
     !> input the fortan array which should be transferred to the tile
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout), optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer(kind=tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     integer :: o(tensor_get_mode(T)), i
     Tp => T%p
     nelms = tensor_get_nelms(T)
     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call tensor_acct88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call daxpy(nelms,1.0E0_tensor_dp,fort,1,Tp%ti(cidx)%t,1)
#endif
     type is (TiledTensor)
        call daxpy(nelms,1.0E0_tensor_dp,fort,1,Tp%ti(cidx)%t,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("error(tensor_new_acctile_combidx_c): tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_in_fort(1.0e0_tensor_dp,fort,cidx,tdim,1.0e0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),o=o)
     end select
  end subroutine tensor_new_acctile_combidx_c
  subroutine tensor_new_gettile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor_new),intent(in)  ::T
     integer,intent(in)            :: cidx
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: o(tensor_get_mode(T)), i
     logical :: ls
     integer(kind=tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     Tp => T%p
     nelms = tensor_get_nelms(T)
     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call tensor_gett88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call dcopy(nelms,Tp%ti(cidx)%t,1,fort,1)
#endif
     type is (TiledTensor)
        call dcopy(nelms,Tp%ti(cidx)%t,1,fort,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("error(tensor_new_gettile_combidx_c): tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_from_fort(1.0E0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),0.0E0_tensor_dp,fort,cidx,tdim,o=o)
     end select
  end subroutine tensor_new_gettile_combidx_c
  subroutine tensor_new_puttile_combidx_c(T,cidx,fort,flush_it,req,tdim)
     implicit none
     class(tensor_new),intent(in) ::T
     integer,intent(in)            :: cidx
     real(tensor_dp),intent(inout) :: fort(tensor_get_nelms(T))
     logical, optional, intent(in) :: flush_it
     integer(kind=tensor_mpi_kind),intent(inout),optional :: req
     integer, optional, intent(in) :: tdim(:)
     integer :: o(tensor_get_mode(T)), i
     logical :: ls
     integer(kind=tensor_long_int) :: cidx8, nelms
     class(BasicTensor), pointer :: Tp
     Tp => T%p
     nelms = tensor_get_nelms(T)
     select type(Tp)
#ifdef VAR_MPI
     type is (TiledDistributedTensor)
        cidx8  = cidx
        call tensor_putt88_c(Tp,cidx8,fort,nelms,flush_it=flush_it,req=req)
     type is (TiledReplicatedTensor)
        call dcopy(nelms,fort,1,Tp%ti(cidx)%t,1)
#endif
     type is (TiledTensor)
        call dcopy(nelms,fort,1,Tp%ti(cidx)%t,1)
     class is (DenseTensor)
        if(.not. present(tdim))then
           call tensor_status_quit("error(tensor_new_puttile_combidx_c): tdim required for a dense tensor",349)
        endif
        do i = 1, tensor_get_mode(t); o(i) = i; enddo
        call tile_in_fort(1.0E0_tensor_dp,fort,cidx,tdim,0.0E0_tensor_dp,Tp%p,int(Tp%dims),int(Tp%mode),o=o)
     end select
  end subroutine tensor_new_puttile_combidx_c
end module tensor_WorkingType_module
