!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains all the routines for TiledTensor s
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module tensor_TiledTensor_type_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_loc,c_null_ptr

  use tensor_pdm_basic_module
  use tensor_densetensor_type_module
  use tensor_counters_module

  use get_idx_mod
  use tensor_error_handler
  use tensor_allocator_module
  use tensor_tile_type_module
  use tensor_mpi_binding_module
  use tensor_parameters_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_type_def_module

  ! The TiledTensor type:
  ! ---------------------
  ! Child to SweetTensor
  ! The TiledTensor is a type where all the information is stored in tiles of
  ! the dense array, i.e. all the information is local, but the sorted in a way
  ! that makes it possible to operate on tiles rather than the full tensor
  type, extends(SweetTensor) :: TiledTensor

     type(tile), pointer, public                        :: ti(:) => null()       ! tiles, associated to the respective slot of local memory

     integer(tensor_standard_int), pointer, public :: ntpm(:) => null() ! dimensions in the modes, number of tiles per mode, 
     integer(tensor_standard_int), pointer, public :: tdim(:) => null() ! dimension of the tiles per mode(per def symmetric, but needed)

     integer(tensor_standard_int), pointer, public :: tsize => null()  ! tilesize (ts^mode), amount of modes of the array
     integer(tensor_standard_int), pointer, public :: ntiles => null() ! number of tiles, 
     !contains
     !procedure :: get_elm => TiledTensor_get_element
     !procedure :: set_elm => TiledTensor_set_element 
     !procedure :: get_data => TiledTensor_get_data
     !procedure :: set_data => TiledTensor_set_data

     !procedure :: TiledTensorInit => TiledTensor_init_all
     !procedure :: free => TiledTensor_free_all

     !procedure :: print_tiles => TiledTensor_print_local_tiles
  end type TiledTensor


#ifdef VAR_MPI
  ! The TiledReplicatedTensor type:
  ! -------------------------------
  ! Child to TiledTensor
  ! All of the information is stored as in the TiledTensor type, however the
  ! object is allocated and synchronized among all the nodes of the communicator
  type, extends(TiledTensor) :: TiledReplicatedTensor
     type(tensor_mpi_info),             pointer, public :: mpi   => null()
     integer(tensor_mpi_kind),     pointer, public :: Wi(:) => null() ! windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(tensor_int),          pointer, public :: nWins => null() ! number of windows allocated
     logical(kind=tensor_standard_log), pointer, public :: lock_set(:) => null()
     !contains
     !procedure :: free => TiledDistributedTensor_free_all
  end type TiledReplicatedTensor

  ! The TiledDistributedTensor type:
  ! --------------------------------
  ! Child to TiledTensor
  ! The tile of the tiled tensor are distributed among all nodes of the
  ! communicator
  type, extends(TiledTensor) :: TiledDistributedTensor
     type(tensor_mpi_info),             pointer, public :: mpi   => null()
     integer(tensor_standard_int), pointer, public :: nlti  => null()  ! number of local tiles
     integer(tensor_mpi_kind),     pointer, public :: Wi(:) => null()  ! windows for tiles, if matrix should be distributed, there are ntiles windows to be inited
     integer(tensor_int),          pointer, public :: nWins => null () ! number of windows allocated
     logical(kind=tensor_standard_log), pointer, public :: lock_set(:) => null()
     !contains
     !procedure :: TiledDistributedTensorInit => TiledDistributedTensor_init_all
     !procedure :: free => TiledDistributedTensor_free_all
  end type TiledDistributedTensor
#endif

  !public :: TiledTensor
  !public :: TiledDistributedTensor
  !public :: TieldReplicatedTensor
  !private

  contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: get an element from a TiledTensor
  !Input :
  !       - self: the TiledTensor
  !       - idx:  the mode index of the element
  !Output :
  !       - elm:  the element
  function TiledTensor_get_element(self,idx) result(elm)
     implicit none
     class(TiledTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp) :: elm
     integer :: tile_comb, post_comb
     integer :: tile_mode(self%mode)
     integer :: post_mode(self%mode)
     integer :: tile_dims(self%mode)
     integer :: m
     integer(tensor_long_int) :: rank, pos, tidx, widx

     !identify tile and position in tile and the tile dimensions
     do m = 1, self%mode

        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
           call tensor_status_quit("ERROR(TiledTensor_get_element): get out of bounds",838)
        endif

        tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
        post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1
        if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
           tile_dims(m) = self%tdim(m)
        else
           tile_dims(m) = mod( self%dims(m), self%tdim(m))
        endif
     enddo
     tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
     post_comb = get_cidx(post_mode,tile_dims,self%mode)

     select type(self)
     type is(TiledTensor)
        elm = self%ti(tile_comb)%t(post_comb)
#ifdef VAR_MPI
     type is(TiledDistributedTensor)

        call get_residence_of_tile_basic(&
           &int(self%mpi%nnod,  kind=tensor_long_int),&
           &int(self%mpi%offset,kind=tensor_long_int),&
           &int(self%tsize,     kind=tensor_long_int),&
           &int(tile_comb,      kind=tensor_long_int),&
           & rank, pos, tidx, widx)

        if(.not.self%lock_set(widx))then
           call tensor_mpi_win_lock(int(rank,kind=tensor_mpi_kind),self%Wi(widx),'e')
        endif

        call tensor_mpi_get(elm,tidx+post_comb-1,int(rank,kind=tensor_mpi_kind),self%Wi(widx))

        if(.not.self%lock_set(widx))then
           call tensor_mpi_win_unlock(int(rank,kind=tensor_mpi_kind),self%Wi(widx))
        else
           call tensor_mpi_win_flush(int(rank,kind=tensor_mpi_kind),self%Wi(widx))
        endif

#endif
     class default
        call tensor_status_quit("ERROR(TiledTensor_get_element): unkown TiledTensor or VAR_MPI not set",838)
     end select

  end function TiledTensor_get_element

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: set an element in a TiledTensor
  !Input :
  !       - idx:  the mode index of the element
  !       - elm:  the element
  !Output :
  !       - self: the TiledTensor
  subroutine TiledTensor_set_element(self,idx,elm)
     implicit none
     class(TiledTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp), intent(in) :: elm
     integer :: tile_comb, post_comb
     integer :: tile_mode(self%mode)
     integer :: post_mode(self%mode)
     integer :: tile_dims(self%mode)
     integer :: m
     integer(tensor_long_int) :: rank, pos, tidx, widx

     !identify tile and position in tile and the tile dimensions
     do m = 1, self%mode

        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
           call tensor_status_quit("ERROR(TiledTensor_set_element): set out of bounds",838)
        endif

        tile_mode(m) =    ( (idx(m)-1) / self%tdim(m) ) + 1
        post_mode(m) = mod( (idx(m)-1) , self%tdim(m) ) + 1

        if( tile_mode(m) * self%tdim(m) <= self%dims(m))then
           tile_dims(m) = self%tdim(m)
        else
           tile_dims(m) = mod( self%dims(m), self%tdim(m))
        endif

     enddo

     tile_comb = get_cidx(tile_mode,self%ntpm,self%mode)
     post_comb = get_cidx(post_mode,tile_dims,self%mode)

     select type(self)
     type is(TiledTensor)
        self%ti(tile_comb)%t(post_comb) = elm

#ifdef VAR_MPI
     type is(TiledDistributedTensor)

        call get_residence_of_tile_basic(&
           &int(self%mpi%nnod,  kind=tensor_long_int),&
           &int(self%mpi%offset,kind=tensor_long_int),&
           &int(self%tsize,     kind=tensor_long_int),&
           &int(tile_comb,      kind=tensor_long_int),&
           & rank, pos, tidx, widx)

        if(.not.self%lock_set(widx))then
           call tensor_mpi_win_lock(int(rank,kind=tensor_mpi_kind),self%Wi(widx),'e')
        endif

        call tensor_mpi_put(elm,tidx+post_comb-1,int(rank,kind=tensor_mpi_kind),self%Wi(widx))

        if(.not.self%lock_set(widx))then
           call tensor_mpi_win_unlock(int(rank,kind=tensor_mpi_kind),self%Wi(widx))
        else
           call tensor_mpi_win_flush(int(rank,kind=tensor_mpi_kind),self%Wi(widx))
        endif

#endif
     class default
        call tensor_status_quit("ERROR(TiledTensor_set_element): unkown TiledTensor or VAR_MPI not set",838)
     end select

  end subroutine TiledTensor_set_element

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: initialize a TiledTensor 
  !Input :
  !       - dims:         the dimensions
  !       - mode:         the tensor mode (number of dimensions)
  !       - tdim:         enforce a specific tiling pattern (requiested tile dimensions)
  !       - bg:           allocation on the background buffer
  !       - force_offset: specify the node which holds the first tile
  !Output :
  !       - self:         the TiledTensor
  subroutine TiledTensor_init_all(self,dims,mode,tdim,bg,force_offset)
     implicit none
     class(TiledTensor) :: self
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     integer, optional, intent(in) :: tdim(mode)
     integer, optional, intent(in) :: force_offset
     integer(tensor_long_int) :: n
     integer(tensor_mpi_kind) :: me,nnod


     call tensor_alloc_mem(self%tdim,mode)
     if(present(tdim))then
        self%tdim = tdim
     else
        self%tdim = DEFAULT_TDIM
     endif

     if( any( self%tdim <= 0 ) )then
        call tensor_status_quit("ERROR(TiledTensor_init_all): tdim contains an element <= 0",3454)
     endif

     allocate(self%tsize)
     self%tsize = product(self%tdim)

     call tensor_alloc_mem(self%ntpm,mode)
     self%ntpm = get_ntpm(dims,int(self%tdim),mode)

     allocate(self%ntiles)
     self%ntiles = product(self%ntpm)

     select type(self)

     type is (TiledTensor)
        n = self%tsize*self%ntiles

#ifdef VAR_MPI
     type is (TiledReplicatedTensor)
           n = self%tsize*self%ntiles

     type is (TiledDistributedTensor)
        call tensor_get_rank(me)
        call tensor_get_size(nnod)

        if(present(force_offset))then
           self%mpi%offset  = force_offset
        else
           self%mpi%offset  = p_arr%new_offset
           p_arr%new_offset = mod(p_arr%new_offset+self%ntiles,nnod)
        endif

        allocate(self%nlti)
        self%nlti = self%ntiles/nnod

        if(mod(self%ntiles,nnod)>mod(me+nnod-self%mpi%offset,nnod))then
           self%nlti=self%nlti+1
        endif

        n = self%tsize*self%nlti
#endif
     class default
        call tensor_status_quit("ERROR(TiledTensor_init_all): unknown tiled tensor type",3334)
     end select

     call SweetTensor_init_all(self,dims,mode,n,bg=bg)

#ifdef VAR_MPI
     select type(self)
     type is (TiledReplicatedTensor)
        call self%mpi%open_win(self%p,n)
     type is (TiledDistributedTensor)
        call self%mpi%open_win(self%p,n)
        allocate(self%nWins)
        if( alloc_in_dummy )then
           self%nWins = 1
        else
           self%nWins = self%ntiles
        endif
        call tensor_alloc_mem(self%Wi,self%nWins)
        call tensor_alloc_mem(self%lock_set,self%nWins)
        ! initially all point to the same window, which is the full block. 
        ! if .not. alloc_in_dummy these values are overwritten in allcate tiles
        self%Wi       = self%mpi%w
        self%lock_set = .false.
     end select
#endif

    
     call TiledTensor_init_tiles(self)

  end subroutine TiledTensor_init_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: free a TiledTensor 
  !Output :
  !       - self: the TiledTensor
  subroutine TiledTensor_free_all(self)
     implicit none
     class(TiledTensor) :: self
     call tensor_stack_push("TiledTensor_free_all")

     call TiledTensor_free_tiles(self)

#ifdef VAR_MPI
     select type(self)
     type is (TiledReplicatedTensor)
        call self%mpi%close_win()
     type is (TiledDistributedTensor)
        call self%mpi%close_win()
        deallocate(self%nlti)
        deallocate(self%nWins)
        self%nlti  => null()
        self%nWins => null()
        call tensor_free_mem(self%Wi,self%nWins)
        call tensor_free_mem(self%lock_set,self%nWins)
     end select
#endif

     call tensor_free_mem(self%tdim)
     call tensor_free_mem(self%ntpm)

     deallocate( self%tsize  )
     deallocate( self%ntiles )
     self%tsize  => null()
     self%ntiles => null()

     call SweetTensor_free_all(self)

     call tensor_stack_pop()
  end subroutine TiledTensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: initialize the tiles of a TiledTensor 
  !Output :
  !       - self: the TiledTensor
  subroutine TiledTensor_init_tiles(self)
     implicit none
     class(TiledTensor) :: self
     integer(tensor_mpi_kind) :: nnod, me
     logical :: master
     integer(tensor_long_int) :: i, res, pos, from, widx
     integer :: nlti, os, tidx, loc_idx, counter
     integer :: dims(self%mode), tdim(self%mode), mode
     logical :: doit
     integer, pointer :: idx(:)

     mode = self%mode
     dims = self%dims
     tdim = self%tdim
     
     call tensor_get_size( nnod       )
     call tensor_get_rank( me, master )

     call tensor_alloc_mem(idx,self%mode)

     nlti = self%ntiles
     os   = 0
     select type(self)
#ifdef VAR_MPI
     type is(TiledDistributedTensor)
        nlti = self%nlti
        os   = self%mpi%offset
#endif
    end select

    call tensor_alloc_mem(self%ti,nlti)

    counter = 0

    ! Initialize all tiles of the local tensor strcuture
    do i=1,self%ntiles

       tidx = i

       !Check if the current tile resides on the current node

       select type(self)
#ifdef VAR_MPI
        type is(TiledDistributedTensor)
           call get_residence_of_tile_basic(&
              &int(nnod,kind=tensor_long_int),int(os,kind=tensor_long_int),&
             &int(self%tsize,kind=tensor_long_int),i,res,pos,from,widx)
           doit    = (res==me)
           loc_idx = ((i-1)/nnod) + 1
#endif
        class default
           call get_residence_of_tile_basic(&
              & 1_tensor_long_int,0_tensor_long_int,&
              & int(self%tsize,kind=tensor_long_int),i,res,pos,from,widx)
           doit    = .true.
           loc_idx = i 
        end select


        if(doit)then
           !only do these things if tile belongs to node; save global tile number
           self%ti(loc_idx)%gt = i

           call tensor_alloc_mem(self%ti(loc_idx)%d,self%mode)

           !get the actual tile size of current tile, here the index is per mode
           self%ti(loc_idx)%d =  get_Tsize_m(tidx, dims, tdim, mode)
           self%ti(loc_idx)%e =  product(self%ti(loc_idx)%d)
           self%ti(loc_idx)%t => BasicTensor_local_tile_ptr(self,loc_idx)

           counter            = counter +1

           !if( tensor_debug_mode )then
           !   self%ti(loc_idx)%t=0.0E0_tensor_dp
           !endif

#ifdef VAR_MPI
           if(.not. alloc_in_dummy )then
              select type(self)
              type is(TiledDistributedTensor)
                 call tensor_mpi_win_create(self%ti(loc_idx)%t,self%wi(i),self%ti(loc_idx)%e,tensor_work_comm) 
              end select
           endif
        else
           if( .not. alloc_in_dummy  )then
              select type(self)
              type is(TiledDistributedTensor)
                 call tensor_mpi_win_create(self%p,self%wi(i),0,tensor_work_comm)
              end select
           endif
#endif
           endif

#ifdef VAR_MPI
        ! fence the window in preparation for comm
        if( .not. alloc_in_dummy )then
           select type(self)
           type is(TiledDistributedTensor)
              call tensor_mpi_win_fence(self%wi(i),.true.)
           end select
        endif
#endif

     enddo

     call tensor_free_mem( idx )

     if( counter /= nlti )then
        print*," counted wrong of node",me,nnod,counter,nlti,self%ntiles,os
        call tensor_status_quit("something went wrong with the numbering of tiles on the nodes",lspdm_errout)
     endif

  end subroutine TiledTensor_init_tiles

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: free the tiles of a TiledTensor 
  !Output :
  !       - self: the TiledTensor
  subroutine TiledTensor_free_tiles(self)
    implicit none
    class(TiledTensor) :: self
    integer :: i,nlti

    nlti = self%ntiles
#ifdef VAR_MPI
    select type(self)
    type is(TiledDistributedTensor)
        nlti = self%nlti
    end select
#endif


#ifdef VAR_MPI
    if(.not. alloc_in_dummy )then
       select type(self)
       type is(TiledDistributedTensor)
          do i=1,nlti
             call tensor_mpi_win_fence(self%wi(i),.false.)
             call tensor_mpi_win_free(self%wi(i)) 
          enddo
       end select
    endif
#endif

        ! Initialize all tiles of the local tensor strcuture
    do i=1,nlti

       call tensor_free_mem(self%ti(i)%d)
       self%ti(i)%e = 0
       self%ti(i)%t => null()

    enddo

    call tensor_free_mem(self%ti)

  end subroutine TiledTensor_free_tiles


#ifdef VAR_MPI
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: initialize a TiledDistributedTensor 
  !Input :
  !       - dims:        the dimensions
  !       - mode:        the tensor mode (number of dimensions)
  !       - access_type: AT_Master or AT_All (see doc)
  !       - address:     address in the persistent array
  !       - tdim:        enforce a specific tiling pattern (requiested tile dimensions)
  !       - bg:          allocation on the background buffer
  !       - fo:          specify the node which holds the first tile
  !Output :
  !       - self:        the TiledTensor
  subroutine TiledDistributedTensor_init_all(self,dims,mode,access_type,address,tdim,bg,fo)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in) :: address
     integer, intent(in) :: access_type
     logical, optional, intent(in) :: bg
     integer, optional, intent(in) :: tdim(mode)
     integer, optional, intent(in) :: fo
     class(TiledDistributedTensor) :: self

     allocate(self%mpi)
     call self%mpi%init_basic(access_type,address)

     call TiledTensor_init_all(self,dims,mode,tdim=tdim,bg=bg,force_offset=fo)

  end subroutine TiledDistributedTensor_init_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: initialize a TiledReplicatedTensor 
  !Input :
  !       - dims:        the dimensions
  !       - mode:        the tensor mode (number of dimensions)
  !       - access_type: AT_Master or AT_All (see doc)
  !       - address:     address in the persistent array
  !       - tdim:        enforce a specific tiling pattern (requiested tile dimensions)
  !       - bg:          allocation on the background buffer
  !       - fo:          specify the node which holds the first tile
  !Output :
  !       - self:        the TiledTensor
  subroutine TiledReplicatedTensor_init_all(self,dims,mode,access_type,address,tdim,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in) :: address
     integer, intent(in) :: access_type
     logical, optional, intent(in) :: bg
     integer, optional, intent(in) :: tdim(mode)
     class(TiledReplicatedTensor) :: self

     allocate(self%mpi)
     call self%mpi%init_basic(access_type,address)

     call TiledTensor_init_all(self,dims,mode,tdim=tdim,bg=bg)

  end subroutine TiledReplicatedTensor_init_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: free a TiledReplicatedTensor 
  !Output :
  !       - self: the TiledReplicatedTensor
  subroutine TiledReplicatedTensor_free_all(self)
     implicit none
     class(TiledReplicatedTensor) :: self

     call TiledTensor_free_all(self)

     call self%mpi%free()

     deallocate(self%mpi)
     self%mpi=> null()

  end subroutine TiledReplicatedTensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: free a TiledDistributedTensor 
  !Output :
  !       - self: the TiledDistributedTensor
  subroutine TiledDistributedTensor_free_all(self)
     implicit none
     class(TiledDistributedTensor) :: self
     call tensor_stack_push("TiledDistributedTensor_free_all")

     call TiledTensor_free_all(self)

     call self%mpi%free()

     deallocate(self%mpi)
     self%mpi=> null()


     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_free_all
#endif

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Print the local tiles of an TiledTensor 
  !Input :
  !       - self: the TiledDistributedTensor
  subroutine TiledTensor_print_local_tiles(self)
     implicit none
     class(TiledTensor) :: self
     integer :: i,nlti
     integer(tensor_mpi_kind) :: me

     call tensor_get_rank( me )

     nlti = self%ntiles
#ifdef VAR_MPI
     select type(self)
     type is(TiledDistributedTensor)
        nlti = self%nlti
     end select
#endif


     do i=1,nlti

        print *,"tile #:",self%ti(i)%gt," local tile #:",i," on rank: ",me," with dims: ",self%ti(i)%d," is ",self%ti(i)%t

     enddo


  end subroutine TiledTensor_print_local_tiles

  ! to be implemented
  !subroutine TiledTensor_set_data(self,dat,order)
  !   implicit none
  !   class(TiledTensor)            :: self
  !   real(tensor_dp), intent(in),  :: dat(self%nelms)
  !   integer, intent(in), optional :: order(self%mode)
  !   integer :: tile_comb, post_comb
  !   integer(tensor_long_int) :: rank, pos, tidx, widx
  !   integer :: fullfortdims(self%mode)
  !   integer :: i,o(T%mode), fullfortdims(T%mode), gt, td(T%mode), mo
  !   real(tensor_dp), pointer :: tt(:)

  !   if(present(order))then
  !      o = order
  !   else
  !      do  i=1,T%mode
  !         o(i)=i
  !      enddo
  !   endif

  !   do  i=1,T%mode

  !      fullfortdims(o(i)) = T%dims(i)

  !   enddo


  !   select type(self)
  !   type is(TiledTensor)

  !      do i=1,self%ntiles

  !          tt => T%ti(i)%t
  !          gt = int(T%ti(i)%gt)
  !          td = int(T%tdim)
  !          mo = int(T%mode)
  !          call tile_from_fort(1.0E0_tensor_dp,fortA,fullfortdims,mo,0.0E0_tensor_dp,tt,gt,td,o)
  !      enddo

#ifdef VAR_MPI
  !   type is(TiledDistributedTensor)

  !      if( self%mpi%access_type == AT_All )then

  !         do i=1,self%nlti

  !            tt => T%ti(i)%t
  !            gt = int(T%ti(i)%gt)
  !            td = int(T%tdim)
  !            mo = int(T%mode)
  !            call tile_from_fort(1.0E0_tensor_dp,fortA,fullfortdims,mo,0.0E0_tensor_dp,tt,gt,td,o)
  !         enddo

  !      else

  !         call tensor_scatter(1.0E0_tensor_dp,dat,0.0E0_tensor_dp,self,self%nelms,oo=o)
  !      endif
#endif
  !   class default
  !      call tensor_status_quit("ERROR(TiledTensor_set_data): unkown TiledTensor or VAR_MPI not set",838)
  !   end select

  !end subroutine TiledTensor_set_data

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   October 2015
  !Intent: get a pointer to a local (on the current node) tile of a BasicTensor
  !Input:
  !       - self:   the BasicTensor
  !       - lt_idx: local tile index
  !Output:
  !       - ptr:   the pointer
  function BasicTensor_local_tile_ptr(self,lt_idx) result(ptr)
     implicit none
     !> the tensor to free
     class(BasicTensor), intent(in) :: self
     integer,intent(in) :: lt_idx
     real(tensor_dp), pointer :: ptr(:)
     select type(self)
     class is (TiledTensor)
        ptr => self%p(1+(lt_idx-1)*self%tsize:lt_idx*self%tsize)
     class is (DenseTensor)
        ptr => self%p
     class default
        ptr => null()
     end select
  end function BasicTensor_local_tile_ptr
end module tensor_TiledTensor_type_module
