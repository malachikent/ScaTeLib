!> @file
!> here the one sided wrappers should go, so that interfacing with
!different rma vendors is possible
!> \author Patrick Ettenhuber
!> \date April 2013
module tensor_pdm_basic_module

  use get_idx_mod
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_allocator_module
  use tensor_bg_buf_module
  use tensor_type_def_module
  use tensor_mpi_operations_module
#ifdef VAR_MPI
  use tensor_mpi_interface_module
#endif
  use tensor_error_handler
  use tensor_tile_type_module
  use reorder_frontend_module
!  use tensor_WorkingType_module

!  interface get_tile_dim
!    module procedure get_tileinfo_nels_fromarr88,&
!                    &get_tileinfo_nels_fromarr84,&
!                    &get_tileinfo_nels_fromarr48,&
!                    &get_tileinfo_nels_fromarr44,&
!                    &get_tileinfo_nels4_fromarr8mode,&
!                    &get_tileinfo_nels8_fromarr8mode,&
!                    &get_tileinfo_nels4_fromarr4mode,&
!                    &get_tileinfo_nels8_fromarr4mode,&
!                    &get_tileinfo_nelspermode_fromarr4mode,&
!                    &get_tileinfo_nelspermode_fromarr8mode,&
!                    &get_tileinfo_nelspermode_fromarr4,&
!                    &get_tileinfo_nelspermode_fromarr8
!  end interface get_tile_dim

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   March 2013
  !Intent: Calculate the position parameters of a tile. All 
  !        subroutines have the follwoing arguments with 
  !        different integer types.
  !Input:
  !       - arr: is the input tensor for which the information should 
  !              be generated
  !       - globaltilenumber: is the input global tile number
  !Output:
  !       - rank:  will be the node on which the tile is stored
  !       - pos:  is the local tile number on the node
  !       - idx:  is the offset index for the position in the window 
  !       - widx: is the index of the corresponding MPI window
!  interface get_residence_of_tile
!     module procedure get_residence_of_tile44444, &
!                    & get_residence_of_tile44448, &
!                    & get_residence_of_tile44484, &
!                    & get_residence_of_tile44488, &
!                    & get_residence_of_tile44844, &
!                    & get_residence_of_tile44848, &
!                    & get_residence_of_tile44884, &
!                    & get_residence_of_tile44888, &
!                    & get_residence_of_tile48444, &
!                    & get_residence_of_tile48448, &
!                    & get_residence_of_tile48484, &
!                    & get_residence_of_tile48488, &
!                    & get_residence_of_tile48844, &
!                    & get_residence_of_tile48848, &
!                    & get_residence_of_tile48884, &
!                    & get_residence_of_tile48888, &
!                    & get_residence_of_tile84444, &
!                    & get_residence_of_tile84448, &
!                    & get_residence_of_tile84484, &
!                    & get_residence_of_tile84488, &
!                    & get_residence_of_tile84844, &
!                    & get_residence_of_tile84848, &
!                    & get_residence_of_tile84884, &
!                    & get_residence_of_tile84888, &
!                    & get_residence_of_tile88444, &
!                    & get_residence_of_tile88448, &
!                    & get_residence_of_tile88484, &
!                    & get_residence_of_tile88488, &
!                    & get_residence_of_tile88844, &
!                    & get_residence_of_tile88848, &
!                    & get_residence_of_tile88884, &
!                    & get_residence_of_tile88888
!  end interface get_residence_of_tile


  !public :: get_tile_dim
  public :: get_residence_of_tile
  public :: tensor_set_comm
  !public :: memory_allocate_tiles
  private

  contains

  !> \author Patrick Ettenhuber
  !> Purpose: Simple interfaces for the calculation of the size of a tile given by its global 
  !>          index or the indices for each mode, the result is the number of elements in the tile
!  subroutine get_tileinfo_nels4_fromarr8mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_long_int), intent(in) :: tidx(arr%mode)
!     integer(kind=tensor_standard_int)         :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels4_fromarr8mode
!  subroutine get_tileinfo_nels8_fromarr8mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_long_int), intent(in) :: tidx(arr%mode)
!     integer(kind=tensor_long_int)         :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels8_fromarr8mode
!  subroutine get_tileinfo_nels8_fromarr4mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_standard_int), intent(in) :: tidx(arr%mode)
!     integer(kind=tensor_long_int)         :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels8_fromarr4mode
!  subroutine get_tileinfo_nels4_fromarr4mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                       :: arr
!     integer(kind=tensor_standard_int), intent(in) :: tidx(arr%mode)
!     integer(kind=tensor_standard_int)             :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels4_fromarr4mode
!  subroutine get_tileinfo_nels_fromarr88(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_long_int), intent(in) :: tidx
!     integer(kind=tensor_long_int)             :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels_fromarr88
!  subroutine get_tileinfo_nels_fromarr84(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_standard_int), intent(in) :: tidx
!     integer(kind=tensor_long_int)             :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels_fromarr84
!  subroutine get_tileinfo_nels_fromarr48(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_long_int), intent(in) :: tidx
!     integer(kind=tensor_standard_int)         :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels_fromarr48
!  subroutine get_tileinfo_nels_fromarr44(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer(kind=tensor_standard_int), intent(in) :: tidx
!     integer(kind=tensor_standard_int)         :: nels
!     nels = get_Tsize_c(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nels_fromarr44


  !> \author Patrick Ettenhuber
  !> Purpose: Simple interfaces for the calculation of the size of a tile given by its global 
  !>          index or the indices for each mode, the result is the number of elements in each
  !>          mode of a tile
!  subroutine get_tileinfo_nelspermode_fromarr8(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in)                   :: arr
!     integer, intent(out)                      :: nels(arr%mode)
!     integer(kind=tensor_long_int), intent(in) :: tidx
!     nels = get_Tsize_m(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nelspermode_fromarr8
!  subroutine get_tileinfo_nelspermode_fromarr4mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer, intent(out)    :: nels(arr%mode)
!     integer(kind=tensor_standard_int), intent(in) :: tidx(arr%mode)
!     nels = get_Tsize_m(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nelspermode_fromarr4mode
!  subroutine get_tileinfo_nelspermode_fromarr8mode(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer, intent(out)    :: nels(arr%mode)
!     integer(kind=tensor_long_int), intent(in) :: tidx(arr%mode)
!     nels = get_Tsize_m(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nelspermode_fromarr8mode
!  subroutine get_tileinfo_nelspermode_fromarr4(nels,arr,tidx)
!     implicit none
!     type(tensor),intent(in) :: arr
!     integer, intent(out)    :: nels(arr%mode)
!     integer(kind=tensor_standard_int), intent(in) :: tidx
!     nels = get_Tsize_m(int(tidx),int(arr%dims),int(arr%tdim),int(arr%mode))
!  end subroutine get_tileinfo_nelspermode_fromarr4


!  subroutine memory_allocate_window(arr,nwins)
!     implicit none
!     type(tensor),intent(inout) :: arr
!     integer, intent(in), optional :: nwins
!     integer(kind=tensor_long_int) :: vector_size
!     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
!     integer :: n
!
!
!     !call memory_deallocate_array(arr)
!     if(associated(arr%wi)) then
!        call tensor_status_quit("ERROR(memory_allocate_window):array already initialized, please free first",737)
!     endif
!
!     if(present(nwins))then
!        arr%nwins = nwins
!     else
!        arr%nwins = arr%ntiles
!     endif
!
!     vector_size = int( arr%nwins * tensor_mpi_kind, kind=tensor_long_int ) 
!
!     call tensor_alloc_mem( arr%wi, arr%nwins )
!
!     !$OMP CRITICAL
!     tensor_counter_aux_a_mem     = tensor_counter_aux_a_mem     + vector_size
!     tensor_counter_memory_in_use = tensor_counter_memory_in_use + vector_size
!     !$OMP END CRITICAL
!
!
!  end subroutine memory_allocate_window


  !> \brief Allocate memory for general arrays with memory statistics and tiled
  !structure of the data
  !> \author Patrick Ettenhuber 
!  subroutine memory_allocate_tiles(arr,bg)
!     implicit none
!     type(tensor) :: arr
!     logical, intent(in) :: bg
!     integer(kind=tensor_long_int) :: vector_size
!     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
!     integer(kind=tensor_long_int) :: i,counter
!     integer :: j,loc_idx
!     integer, pointer :: idx(:)
!     integer(kind=tensor_mpi_kind) :: ibuf(2)
!     logical :: doit=.true.,lg_master
!     integer(kind=tensor_mpi_kind) :: lg_me,lg_nnod,pc_me,pc_nnod
!     integer(kind=tensor_long_int)       :: ne,tooo
!     integer               :: res
!     integer(kind=tensor_long_int)     :: from, pos, widx
!     integer(kind=tensor_standard_int) :: tidx
!     integer(kind=tensor_mpi_kind), parameter :: master = 0
!
!     call tensor_get_size(lg_nnod)
!     call tensor_get_rank(lg_me)
!     lg_master = (lg_me == master)
!
!     !get zero dummy matrix in size of largest tile --> size(dummy)=tsize
!     if( alloc_in_dummy )then
!        call memory_allocate_dummy(arr,bg, nel = int(arr%tsize*arr%nlti,kind=tensor_long_int))
!#ifdef VAR_MPI
!        call memory_allocate_window(arr,nwins = 1)
!        if(arr%access_type/=AT_NO_PDM_ACCESS)then
!           call tensor_mpi_win_create(arr%dummy,arr%wi(1),arr%tsize*arr%nlti,tensor_work_comm) 
!        endif
!#endif
!     else
!        call memory_allocate_dummy( arr,bg, nel = 1_tensor_long_int)
!        !prepare the integer window in the array --> ntiles windows should be created
!#ifdef VAR_MPI
!        call memory_allocate_window(arr)
!#endif
!     endif
!
!     call tensor_alloc_mem(idx,arr%mode)
!     call tensor_alloc_mem(arr%ti,arr%nlti)
!
!     vector_size = int(arr%nlti*tensor_bytes_per_tile,kind=tensor_long_int)
!     !$OMP CRITICAL
!     tensor_counter_aux_a_mem     = tensor_counter_aux_a_mem     + vector_size
!     tensor_counter_memory_in_use = tensor_counter_memory_in_use + vector_size
!     !$OMP END CRITICAL
!
!     counter = 1 
!     !allocate tiles with zeros wherever there is mod --> this is experimental
!     !and not recommended
!     if(arr%zeros)then
!        do i=1,arr%ntiles
!           doit=.true.
!#ifdef VAR_MPI
!           if(.not.mod(i+arr%offset,lg_nnod)==lg_me)doit=.false.
!#endif
!           if(doit)then
!              call tensor_alloc_mem(arr%ti(counter)%t,arr%tsize)
!              call tensor_alloc_mem(arr%ti(counter)%d,arr%mode)
!              if( tensor_debug_mode )then
!                 arr%ti(counter)%t=0.0E0_tensor_dp
!              endif
!              arr%ti(counter)%e=arr%tsize
!              vector_size = int((arr%ti(counter)%e)*tensor_dp,kind=tensor_long_int)
!              !$OMP CRITICAL
!              tensor_counter_tiled_a_mem   = tensor_counter_tiled_a_mem + vector_size
!              tensor_counter_memory_in_use  = tensor_counter_memory_in_use    + vector_size
!              vector_size                  = int(size(arr%ti(counter)%d)*tensor_standard_int,kind=tensor_long_int)
!              tensor_counter_aux_a_mem     = tensor_counter_aux_a_mem    + vector_size
!              tensor_counter_memory_in_use  = tensor_counter_memory_in_use + vector_size
!              !tensor_counter_max_memory    = max(tensor_counter_max_memory,tensor_counter_memory_in_use)
!              !$OMP END CRITICAL
!              do j=1,arr%mode
!                 arr%ti(counter)%d(j)=arr%tdim(j)
!              enddo
!              counter = counter +1
!           endif
!        enddo
!        !allocate tiles with the rim-tiles of mod dimensions
!     else
!
!        do i=1,arr%ntiles
!
!           tidx = i
!
!           !Check if the current tile resides on the current node
!           doit=.true.
!           call get_residence_of_tile(arr,tidx,res,pos,from,widx)
!#ifdef VAR_MPI
!           if(arr%itype==TT_TILED_DIST.and.res/=lg_me) doit = .false.
!#endif
!           !convert global tile index i to local tile index loc_idx
!           loc_idx=((i-1)/lg_nnod) + 1
!
!           if (arr%itype==TT_TILED_REPL.or.arr%itype==TT_TILED)then
!              loc_idx = i 
!              from    = 1 + ( loc_idx - 1 ) * arr%tsize
!           endif
!
!           if(doit)then
!              !only do these things if tile belongs to node
!              !save global tile number
!              arr%ti(loc_idx)%gt=i
!
!              call tensor_alloc_mem(arr%ti(loc_idx)%d,arr%mode)
!              vector_size = int(size(arr%ti(loc_idx)%d)*tensor_standard_int,kind=tensor_long_int)
!              !$OMP CRITICAL
!              tensor_counter_aux_a_mem = tensor_counter_aux_a_mem + vector_size
!              tensor_counter_memory_in_use  = tensor_counter_memory_in_use  + vector_size
!              !$OMP END CRITICAL
!
!              !get the actual tile size of current tile, here the index is per mode
!              call get_tile_dim(arr%ti(loc_idx)%d,arr,i)
!              !calculate the number of elements from the tile dimensions
!              arr%ti(loc_idx)%e=product(arr%ti(loc_idx)%d)
!
!              if( alloc_in_dummy )then
!                 tooo = from + arr%ti(loc_idx)%e - 1
!                 arr%ti(loc_idx)%t => arr%dummy(from:tooo)
!              else
!#ifdef VAR_MPI
!                 call tensor_alloc_mem(arr%ti(loc_idx)%t,arr%ti(loc_idx)%c,arr%ti(loc_idx)%e,bg=bg)
!#else
!                 call tensor_alloc_mem(arr%ti(loc_idx)%t,arr%ti(loc_idx)%e,bg=bg)
!#endif
!                 vector_size = int(arr%ti(loc_idx)%e*tensor_dp,kind=tensor_long_int)
!                 !$OMP CRITICAL
!                 tensor_counter_tiled_a_mem = tensor_counter_tiled_a_mem + vector_size
!                 tensor_counter_memory_in_use    = tensor_counter_memory_in_use + vector_size
!                 !tensor_counter_max_memory       = max(tensor_counter_max_memory,tensor_counter_memory_in_use)
!                 !$OMP END CRITICAL
!#ifdef VAR_MPI
!                 call tensor_mpi_win_create(arr%ti(loc_idx)%t,arr%wi(i),arr%ti(loc_idx)%e,tensor_work_comm) 
!#endif
!              endif
!
!
!              if( tensor_debug_mode )then
!                 arr%ti(loc_idx)%t=0.0E0_tensor_dp
!              endif
!
!              counter = counter +1
!           else
!
!              !open a window of size zero on the nodes where the tile does not
!              !reside
!#ifdef VAR_MPI
!              if(arr%access_type/=AT_NO_PDM_ACCESS)then
!                 if( .not. alloc_in_dummy  )call tensor_mpi_win_create(arr%dummy,arr%wi(i),0,tensor_work_comm)
!              endif
!#endif
!           endif
!#ifdef VAR_MPI
!           ! fence the window in preparation for comm
!           if( .not. alloc_in_dummy )call tensor_mpi_win_fence(arr%wi(i),.true.)
!#endif
!        enddo
!     endif
!     call tensor_free_mem(idx)
!
!     if(counter-1/=arr%nlti)then
!        print*," counted wrong of node",lg_me,lg_nnod,counter-1,arr%nlti,arr%ntiles,arr%offset
!        call tensor_status_quit("something went wrong with the numbering of tiles on the nodes",lspdm_errout)
!     endif
!
!  end subroutine memory_allocate_tiles
!
!  subroutine memory_allocate_dummy(arr,bg,nel)
!     implicit none
!     type(tensor),intent(inout) :: arr
!     logical, intent(in) :: bg
!     integer(kind=tensor_long_int), intent(in),optional :: nel
!     integer(kind=tensor_long_int) :: nelms
!     integer(kind=tensor_long_int) :: vector_size
!     real(tensor_dp)     :: tcpu1,twall1,tcpu2,twall2
!     integer(kind=tensor_long_int) :: ne
!
!
!     if(bg.and..not.tensor_bg_init())then
!        call tensor_status_quit("ERROR(memory_allocate_dummy): allocation in bg buffer &
!           &requested, but not bg buffer is allocated",488)
!     endif
!
!     if(associated(arr%dummy)) then
!        call tensor_status_quit("ERROR(memory_allocate_dummy):array already initialized, please free first",lspdm_errout)
!     endif
!     if(present(nel))then
!        nelms=nel
!     else
!        nelms=arr%tsize
!     endif
!
!     vector_size = int(nelms*tensor_dp,kind=tensor_long_int)
!#ifdef VAR_MPI
!     call tensor_alloc_mem(arr%dummy,arr%dummyc,nelms,bg=bg)
!#else
!     call tensor_alloc_mem(arr%dummy,nelms,bg=bg)
!#endif
!
!     if( tensor_debug_mode )then
!        arr%dummy = 0.0E0_tensor_dp
!     endif
!
!     !$OMP CRITICAL
!     tensor_counter_aux_a_mem = tensor_counter_aux_a_mem + vector_size
!     tensor_counter_memory_in_use = tensor_counter_memory_in_use + vector_size
!     !$OMP END CRITICAL
!
!
!  end subroutine memory_allocate_dummy






  !For all the wrappers: 
  ! - arr is the input tensor for which the information should be generated
  ! - globaltilenumber is the input global tile number
  ! - rank will be the node on which the tile is stored
  ! - pos is the local tile number on the node
  ! - idx is the offset index for the position in the window 
  ! - widx is !the index of the corresponding MPI window
!  subroutine get_residence_of_tile44444(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44444
!  subroutine get_residence_of_tile44448(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44448
!  subroutine get_residence_of_tile44484(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44484
!  subroutine get_residence_of_tile44488(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44488
!  subroutine get_residence_of_tile44844(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44844
!  subroutine get_residence_of_tile44848(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44848
!  subroutine get_residence_of_tile44884(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44884
!  subroutine get_residence_of_tile44888(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile44888
!  subroutine get_residence_of_tile48444(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48444
!  subroutine get_residence_of_tile48448(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48448
!  subroutine get_residence_of_tile48484(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48484
!  subroutine get_residence_of_tile48488(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48488
!  subroutine get_residence_of_tile48844(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48844
!  subroutine get_residence_of_tile48848(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48848
!  subroutine get_residence_of_tile48884(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48884
!  subroutine get_residence_of_tile48888(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_standard_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile48888
!  subroutine get_residence_of_tile84444(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84444
!  subroutine get_residence_of_tile84448(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84448
!  subroutine get_residence_of_tile84484(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84484
!  subroutine get_residence_of_tile84488(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84488
!  subroutine get_residence_of_tile84844(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84844
!  subroutine get_residence_of_tile84848(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84848
!  subroutine get_residence_of_tile84884(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84884
!  subroutine get_residence_of_tile84888(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_standard_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile84888
!  subroutine get_residence_of_tile88444(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88444
!  subroutine get_residence_of_tile88448(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88448
!  subroutine get_residence_of_tile88484(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88484
!  subroutine get_residence_of_tile88488(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_standard_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88488
!  subroutine get_residence_of_tile88844(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88844
!  subroutine get_residence_of_tile88848(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_standard_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88848
!  subroutine get_residence_of_tile88884(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_standard_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88884
!  subroutine get_residence_of_tile88888(arr,globaltilenumber,rank,pos,idx,widx)
!     implicit none
!     type(tensor_new), intent(in) :: arr
!     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber
!     integer(kind=tensor_long_int), intent(out) :: rank
!     integer(kind=tensor_long_int), intent(out) :: pos
!     integer(kind=tensor_long_int), intent(out) :: idx
!     integer(kind=tensor_long_int), intent(out) :: widx
!     include "get_residence_wrapper.inc"
!  end subroutine get_residence_of_tile88888


  subroutine tensor_set_comm(comm)
     implicit none
     integer(kind=tensor_mpi_kind), target, intent(in) :: comm
     tensor_work_comm => comm
  end subroutine tensor_set_comm

end module tensor_pdm_basic_module
