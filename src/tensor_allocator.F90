!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains the allocation and deallocation routines with
!           internal memory management
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module tensor_allocator_module
   use, intrinsic :: iso_c_binding

   use tensor_error_handler
   use tensor_parameters_module
   use tensor_counters_module
   use tensor_bg_buf_module
   use tensor_mpi_binding_module
   use tensor_tile_type_module
#ifdef VAR_FUJI
   use tensor_workarounds_module
#endif

   !Routines for the allocation and deallocation within the tensor module
   public :: tensor_alloc_mem
   public :: tensor_free_mem
   ! Memory inquiry funcions
   public :: tensor_get_total_mem
   public :: tensor_get_total_heap_mem
   public :: tensor_get_total_bg_mem

   private

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: Generic inerface for allocations
   interface tensor_alloc_mem
      module procedure tensor_allocate_tensor_dp_1d,&
                      &tensor_allocate_tensor_dp_1d_std,&
                      &tensor_allocate_tensor_dp_2d_ll,&
                      &tensor_allocate_tensor_dp_2d_ls,&
                      &tensor_allocate_tensor_dp_2d_sl,&
                      &tensor_allocate_tensor_dp_2d_ss,&
                      &tensor_allocate_tensor_dp_1d_mpi_std,&
                      &tensor_allocate_tensor_dp_1d_mpi,&
                      &tensor_allocate_tensor_long_int_1d,&
                      &tensor_allocate_tensor_long_int_1d_std,&
                      &tensor_allocate_tensor_long_int_2d_ll,&
                      &tensor_allocate_tensor_long_int_2d_ls,&
                      &tensor_allocate_tensor_long_int_2d_sl,&
                      &tensor_allocate_tensor_long_int_2d_ss,&
                      &tensor_allocate_tensor_standard_int_1d,&
                      &tensor_allocate_tensor_standard_int_1d_std,&
                      &tensor_allocate_tensor_standard_int_2d_ll,&
                      &tensor_allocate_tensor_standard_int_2d_ls,&
                      &tensor_allocate_tensor_standard_int_2d_sl,&
                      &tensor_allocate_tensor_standard_int_2d_ss,&
                      &tensor_allocate_tensor_long_log_1d,&
                      &tensor_allocate_tensor_long_log_1d_std,&
                      &tensor_allocate_tensor_standard_log_1d,&
                      &tensor_allocate_tensor_standard_log_1d_std,&
                      &tensor_allocate_character_1d,&
                      &tensor_allocate_character_1d_std,&
                      &tensor_allocate_tile_1d,&
                      &tensor_allocate_tile_1d_std
   end interface tensor_alloc_mem

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: Generic inerface for deallocations
   interface tensor_free_mem
      module procedure tensor_free_tensor_dp_1d,&
                      &tensor_free_tensor_dp_2d,&
                      &tensor_free_tensor_dp_1d_mpi,&
                      &tensor_free_tensor_long_int_1d,&
                      &tensor_free_tensor_long_int_2d,&
                      &tensor_free_tensor_standard_int_1d,&
                      &tensor_free_tensor_standard_int_2d,&
                      &tensor_free_tensor_long_log_1d,&
                      &tensor_free_tensor_standard_log_1d,&
                      &tensor_free_character_1d,&
                      &tensor_free_tile_1d
   end interface tensor_free_mem


   abstract interface

      !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
      !Date:   August 2015
      !Intent: Generic inerface for long int pointer frees
      subroutine tensor_aif_long_int(p,idx,stat)
         use tensor_parameters_module
         import
         implicit none
         integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
         integer(kind=tensor_standard_int), intent(in) :: idx
         integer, intent(out), optional                :: stat
      end subroutine tensor_aif_long_int

      !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
      !Date:   August 2015
      !Intent: Generic inerface for standard int pointer frees
      subroutine tensor_aif_standard_int(p,idx,stat)
         use tensor_parameters_module
         import
         implicit none
         integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
         integer(kind=tensor_standard_int), intent(in) :: idx
         integer, intent(out), optional                :: stat
      end subroutine tensor_aif_standard_int

   end interface

   contains


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: get the current number of bytes allocated
   !Output :
   !       - bytes: the number of bytes allocated
   function tensor_get_total_mem() result(bytes)
      implicit none
      integer(kind=tensor_long_int) :: bytes
      integer :: b_heap, b_bg
      call tensor_stack_push("tensor_get_total_mem")

      b_heap = tensor_get_total_heap_mem()
      b_bg   = tensor_get_total_bg_mem()

      bytes = b_heap + b_bg
      call tensor_stack_pop()
   end function tensor_get_total_mem

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: get the current number of bytes allocated on the heap memory
   !Output :
   !       - bytes: the number of bytes allocated
   function tensor_get_total_heap_mem() result(bytes)
      implicit none
      integer(kind=tensor_long_int) :: bytes
      integer :: i
      call tensor_stack_push("tensor_get_total_heap_mem")
      bytes = 0
      do i=1,tensor_nmem_idx
         bytes = bytes + counters(i)%curr_
      enddo
      call tensor_stack_pop()
   end function tensor_get_total_heap_mem

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: get the current number of bytes allocated on the background buffer
   !Output :
   !       - bytes: the number of bytes allocated
   function tensor_get_total_bg_mem() result(bytes)
      implicit none
      integer(kind=tensor_long_int) :: bytes
      integer :: i
      call tensor_stack_push("tensor_get_total_bg_mem")
      bytes = 0
      do i=1,tensor_nmem_idx
         bytes = bytes + counters_bg(i)%curr_
      enddo
      call tensor_stack_pop()
   end function tensor_get_total_bg_mem


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!              ATOMIC TYPE: DOUPLE PRECISION: tensor_dp                     !!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_1d_std(p,n1,bg,stat)
      implicit none
      real(tensor_dp), pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_1d_std")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n = n1
      if(bg_)then
         call tensor_allocate_tensor_dp_basic_bg(p,n,tensor_mem_idx_tensor_dp,buf_tensor_dp,stat=stat)
      else
         call tensor_allocate_tensor_dp_basic(p,n,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_1d(p,n1,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_1d")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n = n1
      if(bg_)then
         call tensor_allocate_tensor_dp_basic_bg(p,n,tensor_mem_idx_tensor_dp,buf_tensor_dp,stat=stat)
      else
         call tensor_allocate_tensor_dp_basic(p,n,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d double precision array using MPI_ALLOC_MEM, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - c:    c pointer needed by MPI_ALLOC_MEM
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_1d_mpi_std(p,c,n1,bg,stat)
      implicit none
      real(tensor_dp), pointer, intent(inout) :: p(:)
      type(c_ptr), intent(inout)              :: c
      integer(kind=tensor_standard_int), intent(in) :: n1
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_1d_mpi_std")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n = n1
      if(bg_)then
         call tensor_allocate_tensor_dp_basic_bg(p,n,tensor_mem_idx_tensor_dp_mpi,buf_tensor_dp,stat=stat)
         c = c_loc(p(1))
      else
         call tensor_allocate_tensor_dp_basic_mpi(p,c,n,tensor_mem_idx_tensor_dp_mpi,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_1d_mpi_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d double precision array using MPI_ALLOC_MEM, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - c:    c pointer needed by MPI_ALLOC_MEM
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_1d_mpi(p,c,n1,bg,stat)
      implicit none
      real(tensor_dp), pointer, intent(inout) :: p(:)
      type(c_ptr), intent(inout)              :: c
      integer(kind=tensor_long_int), intent(in) :: n1
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_1d_mpi")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n = n1
      if(bg_)then
         call tensor_allocate_tensor_dp_basic_bg(p,n,tensor_mem_idx_tensor_dp_mpi,buf_tensor_dp,stat=stat)
         c = c_loc(p(1))
      else
         call tensor_allocate_tensor_dp_basic_mpi(p,c,n,tensor_mem_idx_tensor_dp_mpi,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_1d_mpi

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_2d_ll(p2,n1,n2,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n, n1l, n2l
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_2d_ll")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n1l = n1
      n2l = n2

      if(bg_)then
         call tensor_status_quit("not implemented with bg bufffer",3434)
      else
         call tensor_allocate_tensor_dp_2d_basic(p2,n1l,n2l,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_2d_ll

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_2d_sl(p2,n1,n2,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n, n1l,n2l
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_2d_sl")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n1l = n1
      n2l = n2

      if(bg_)then
         call tensor_status_quit("not implemented with bg bufffer",3434)
      else
         call tensor_allocate_tensor_dp_2d_basic(p2,n1l,n2l,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_2d_sl

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_2d_ls(p2,n1,n2,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_2d_ls")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n1l = n1
      n2l = n2
      
      if(bg_)then
         call tensor_status_quit("not implemented with bg bufffer",3434)
      else
         call tensor_allocate_tensor_dp_2d_basic(p2,n1l,n2l,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_2d_ls

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d double precision array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !       - bg:   allocate on background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_2d_ss(p2,n1,n2,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      logical :: bg_
      call tensor_stack_push("tensor_allocate_tensor_dp_2d_ss")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      n1l = n1
      n2l = n2
      
      if(bg_)then
         call tensor_status_quit("not implemented with bg bufffer",3434)
      else
         call tensor_allocate_tensor_dp_2d_basic(p2,n1l,n2l,tensor_mem_idx_tensor_dp,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_dp_2d_ss


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: free a 1d double precision array, interface routine
   !Input :
   !       - bg:   free from background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_1d(p,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      logical :: bg_
      call tensor_stack_push("tensor_free_tensor_dp_1d")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      if(bg_)then
         call tensor_free_tensor_dp_basic_bg(p,tensor_mem_idx_tensor_dp,buf_tensor_dp,stat=stat)
      else
         call tensor_free_tensor_dp_basic(p,tensor_mem_idx_tensor_dp,stat=stat)
      endif
      call tensor_stack_pop()
   end subroutine tensor_free_tensor_dp_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: free a 1d double precision array allocated wit MPI_ALLOC_MEM, interface routine
   !Input :
   !       - bg:   free from background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - c:    c pointer needed by MPI_ALLOC_MEM
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_1d_mpi(p,c,bg,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      type(c_ptr), intent(inout)             :: c
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      logical :: bg_
      call tensor_stack_push("tensor_free_tensor_dp_1d_mpi")
      bg_=.false.
      if(present(bg)) bg_ = bg
      
      if(bg_)then
         !if( .not. c_associated( c, c_loc(p(1))) )then
         !   call tensor_status_quit("ERROR(tensor_free_tensor_dp_1d_mpi): invalid c/p combination",23)
         !endif
         c = c_null_ptr
         call tensor_free_tensor_dp_basic_bg(p,tensor_mem_idx_tensor_dp_mpi,buf_tensor_dp,stat=stat)
      else
         call tensor_free_tensor_dp_basic_mpi(p,c,tensor_mem_idx_tensor_dp_mpi,stat=stat)
      endif

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_dp_1d_mpi

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: free a 1d double precision array, interface routine
   !Input :
   !       - bg:   free from background buffer, default .false.
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_2d(p2,bg,stat)
      implicit none
#ifdef VAR_PTR_RESHAPE
      real(tensor_dp),pointer, contiguous, intent(inout) :: p2(:,:)
#else
      real(tensor_dp),pointer, intent(inout) :: p2(:,:)
#endif
      logical, intent(in),  optional         :: bg
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tensor_dp_2d")

      call tensor_free_tensor_dp_2d_basic(p2,tensor_mem_idx_tensor_dp,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_dp_2d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 2d allocation
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_2d_basic(p,n1,n2,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:,:)
      character(34), parameter :: srname = "tensor_allocate_tensor_dp_2d_basic"

      include "standard_2d_allocation.inc"

   end subroutine tensor_allocate_tensor_dp_2d_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_basic(p,n,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      character(31), parameter :: srname = "tensor_allocate_tensor_dp_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tensor_dp_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation on the background buffer
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters_bg (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - bg:   the background buffer
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_basic_bg(p,n,idx,buf,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout)        :: p(:)
      integer(kind=tensor_standard_int), intent(in) :: idx
      integer(kind=tensor_long_int), intent(in)     :: n
      type(tensor_bg_buf_dp_type), intent(inout)    :: buf
      integer, intent(out), optional                :: stat
      character(34), parameter :: srname = "tensor_allocate_tensor_dp_basic_bg"

!#ifdef TENSORS_IN_LSDALTON
      include "bg_allocation.inc"
!#else
!      call tensor_status_quit("ERROR(tensor_allocate_tensor_dp_basic_bg):&
!      & currently only available for LSDALTON",-1)
!#endif

   end subroutine tensor_allocate_tensor_dp_basic_bg

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation with MPI_ALLOC_MEM
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - c:    c pointer needed by MPI_ALLOC_MEM
   !       - stat: return the status
   subroutine tensor_allocate_tensor_dp_basic_mpi(p,c,n,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      character(35), parameter :: srname = "tensor_allocate_tensor_dp_basic_mpi"
      include "mpi_alloc_input.inc"

#ifdef VAR_MPI
#ifdef VAR_FUJI
      include "mpi_allocation_fuji.inc"
#else
      include "mpi_allocation.inc"
#endif
#else
      call tensor_stack_push(srname)
      if(present(stat)) stat=223
      call tensor_status_quit("called without mpi",223)
      call tensor_stack_pop()
#endif

   end subroutine tensor_allocate_tensor_dp_basic_mpi

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 2d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_2d_basic(p,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:,:)
      character(30), parameter :: srname = "tensor_free_tensor_dp_2d_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_dp_2d_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_basic(p,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      character(27), parameter :: srname = "tensor_free_tensor_dp_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_dp_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation on the background buffer
   !Input :
   !       - idx:  index of the datatype in counters_bg (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - bg:   the background buffer
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_basic_bg(p,idx,buf,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in) :: idx
      type(tensor_bg_buf_dp_type), intent(inout)    :: buf
      integer, intent(out), optional                :: stat
      character(30), parameter :: srname = "tensor_free_tensor_dp_basic_bg"

!#ifdef TENSORS_IN_LSDALTON
      include "bg_deallocation.inc"
!#else
!      call tensor_status_quit("ERROR(tensor_free_tensor_dp_basic_bg):&
!      & currently only available for LSDALTON",-1)
!#endif

   end subroutine tensor_free_tensor_dp_basic_bg

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation for memory allocated with MPI_ALLOC_MEM
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - c:    c pointer needed by MPI_ALLOC_MEM
   !       - stat: return the status
   subroutine tensor_free_tensor_dp_basic_mpi(p,c,idx,stat)
      implicit none
      real(tensor_dp),pointer, intent(inout) :: p(:)
      character(31), parameter :: srname = "tensor_free_tensor_dp_basic_mpi"
      include "mpi_dealloc_input.inc"
#ifdef VAR_MPI
      include "mpi_deallocation.inc"
#else
      call tensor_stack_push(srname)
      if(present(stat)) stat=223
      call tensor_status_quit("called without mpi",223)
      call tensor_stack_pop()
#endif

   end subroutine tensor_free_tensor_dp_basic_mpi


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!         ATOMIC TYPE: 64bit INTEGER: tensor_long_int             !!!!!!!!!!!!!!!!!!!!!!!!!!                                      
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_1d_std(p,n1,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_long_int_1d_std")
      
      n = n1
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_1d(p,n1,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_long_int_1d")
      
      n = n1
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_2d_ll(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_long_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_long_int_2d_ll")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_2d_ll

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_2d_sl(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_long_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_long_int_2d_sl")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_2d_sl

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_2d_ls(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_long_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_long_int_2d_ls")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_2d_ls

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d long integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_2d_ss(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_long_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_long_int_2d_ss")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_long_int_basic(p,n,tensor_mem_idx_tensor_long_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_int_2d_ss


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 1d long integer array, interface routine
   !Output :
   !       - p:    the pointer to deallocate
   !       - stat: return the status
   subroutine tensor_free_tensor_long_int_1d(p,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tensor_long_int_1d")

      call tensor_free_tensor_long_int_basic(p,tensor_mem_idx_tensor_long_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_long_int_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d long integer array, interface routine
   !Output :
   !       - p:    the pointer to deallocate
   !       - stat: return the status
   subroutine tensor_free_tensor_long_int_2d(p2,stat)
      implicit none
#ifdef VAR_PTR_RESHAPE
      integer(kind=tensor_long_int),pointer,contiguous, intent(inout) :: p2(:,:)
#else
      integer(kind=tensor_long_int),pointer, intent(inout) :: p2(:,:)
#endif
      integer(kind=tensor_long_int),pointer   :: p(:)
      integer(kind=tensor_standard_int)       :: idx  = tensor_mem_idx_tensor_long_int
      procedure(tensor_aif_long_int), pointer :: free

      include "standard_dealloc2d_var.inc"

      call tensor_stack_push("tensor_free_tensor_long_int_2d")
      free => tensor_free_tensor_long_int_basic

#ifdef VAR_PTR_RESHAPE
      include "standard_dealloc2d.inc"
#else
      include "standard_dealloc2d_cptr.inc"
#endif

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_long_int_2d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_int_basic(p,n,idx,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
      character(37), parameter :: srname = "tensor_allocate_tensor_long_int_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tensor_long_int_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to deallocate
   !       - stat: return the status
   subroutine tensor_free_tensor_long_int_basic(p,idx,stat)
      implicit none
      integer(kind=tensor_long_int),pointer, intent(inout) :: p(:)
      character(33), parameter :: srname = "tensor_free_tensor_long_int_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_long_int_basic



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!      ATOMIC TYPE: 32bit INTEGER: tensor_standard_int          !!!!!!!!!!!!!!!!!!!!!!!!!!!!                                      
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_1d_std(p,n1,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_standard_int_1d_std")
      
      n = n1
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_1d(p,n1,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_standard_int_1d")
      
      n = n1
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_2d_ll(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_standard_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_standard_int_2d_ll")
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_2d_ll

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_2d_ls(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_standard_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_standard_int_2d_ls")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_2d_ls

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 2d integer array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_2d_sl(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_long_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n,n1l,n2l
      integer(kind=tensor_standard_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_standard_int_2d_sl")
      
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_2d_sl

   !author: patrick ettenhuber (pettenhuber@gmail.com)
   !date:   august 2015
   !intent: allocate a 2d integer array, interface routine
   !input :
   !       - n1:   length in dim 1
   !       - n2:   length in dim 2
   !output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_2d_ss(p2,n1,n2,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p2(:,:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer(kind=tensor_standard_int), intent(in)   :: n2
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n, n1l, n2l
      integer(kind=tensor_standard_int),pointer :: p(:)
      call tensor_stack_push("tensor_allocate_tensor_standard_int_2d_ss")
     
      n1l = n1
      n2l = n2
      
      n = n1l*n2l
      call tensor_allocate_tensor_standard_int_basic(p,n,tensor_mem_idx_tensor_standard_int,stat=stat)
#ifdef VAR_PTR_RESHAPE
      p2(1:n1l,1:n2l) => p(1:n)
#else
      call c_f_pointer(c_loc(p(1)),p2,[n1l,n2l])
#endif
      p => null()

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_int_2d_ss


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 1d integer array, interface routine
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_standard_int_1d(p,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tensor_standard_int_1d")

      call tensor_free_tensor_standard_int_basic(p,tensor_mem_idx_tensor_standard_int,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_standard_int_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 2d integer array, interface routine
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_standard_int_2d(p2,stat)
      implicit none
#ifdef VAR_PTR_RESHAPE
      integer(kind=tensor_standard_int), pointer, intent(inout), contiguous :: p2(:,:)
#else
      integer(kind=tensor_standard_int), pointer, intent(inout) :: p2(:,:)
#endif
      integer(kind=tensor_standard_int),pointer :: p(:)
      integer(kind=tensor_standard_int)           :: idx  = tensor_mem_idx_tensor_standard_int
      procedure(tensor_aif_standard_int), pointer :: free 
      include "standard_dealloc2d_var.inc"
      call tensor_stack_push("tensor_free_tensor_standard_int_2d")
      free => tensor_free_tensor_standard_int_basic
#ifdef VAR_PTR_RESHAPE
      include "standard_dealloc2d.inc"
#else
      include "standard_dealloc2d_cptr.inc"
#endif

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_standard_int_2d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_int_basic(p,n,idx,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
      character(41), parameter :: srname = "tensor_allocate_tensor_standard_int_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tensor_standard_int_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to deallocate
   !       - stat: return the status
   subroutine tensor_free_tensor_standard_int_basic(p,idx,stat)
      implicit none
      integer(kind=tensor_standard_int),pointer, intent(inout) :: p(:)
      character(37), parameter :: srname = "tensor_free_tensor_standard_int_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_standard_int_basic


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!         ATOMIC TYPE: 64bit LOGICAL: tensor_long_log             !!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d long logical array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_log_1d_std(p,n1,stat)
      implicit none
      logical(kind=tensor_long_log),pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_long_log_1d_std")
      
      n = n1
      call tensor_allocate_tensor_long_log_basic(p,n,tensor_mem_idx_tensor_long_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_log_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d long logical array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_log_1d(p,n1,stat)
      implicit none
      logical(kind=tensor_long_log),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_long_log_1d")
      
      n = n1
      call tensor_allocate_tensor_long_log_basic(p,n,tensor_mem_idx_tensor_long_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_long_log_1d


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 1d long logical array, interface routine
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_long_log_1d(p,stat)
      implicit none
      logical(kind=tensor_long_log),pointer, intent(inout) :: p(:)
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tensor_long_log_1d")

      call tensor_free_tensor_long_log_basic(p,tensor_mem_idx_tensor_long_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_long_log_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_long_log_basic(p,n,idx,stat)
      implicit none
      logical(kind=tensor_long_log),pointer, intent(inout) :: p(:)
      character(37),parameter :: srname = "tensor_allocate_tensor_long_log_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tensor_long_log_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to deallocate
   !       - stat: return the status
   subroutine tensor_free_tensor_long_log_basic(p,idx,stat)
      implicit none
      logical(kind=tensor_long_log),pointer, intent(inout) :: p(:)
      character(34),parameter :: srname = "tensor_free_tensor_long_log_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_long_log_basic



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!      ATOMIC TYPE: 32bit LOGICAL: tensor_standard_log          !!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d standard logical array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_log_1d_std(p,n1,stat)
      implicit none
      logical(kind=tensor_standard_log),pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_standard_log_1d_std")
      
      n = n1
      call tensor_allocate_tensor_standard_log_basic(p,n,tensor_mem_idx_tensor_standard_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_log_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d standard logical array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_log_1d(p,n1,stat)
      implicit none
      logical(kind=tensor_standard_log),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tensor_standard_log_1d")
      
      n = n1
      call tensor_allocate_tensor_standard_log_basic(p,n,tensor_mem_idx_tensor_standard_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tensor_standard_log_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d standard logical array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_standard_log_1d(p,stat)
      implicit none
      logical(kind=tensor_standard_log),pointer, intent(inout) :: p(:)
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tensor_standard_log_1d")

      call tensor_free_tensor_standard_log_basic(p,tensor_mem_idx_tensor_standard_log,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tensor_standard_log_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tensor_standard_log_basic(p,n,idx,stat)
      implicit none
      logical(kind=tensor_standard_log),pointer, intent(inout) :: p(:)
      character(41),parameter :: srname = "tensor_allocate_tensor_standard_log_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tensor_standard_log_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d deallocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tensor_standard_log_basic(p,idx,stat)
      implicit none
      logical(kind=tensor_standard_log),pointer, intent(inout) :: p(:)
      character(38),parameter :: srname = "tensor_free_tensor_standard_log_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tensor_standard_log_basic

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!          ATOMIC TYPE: character: tensor_character             !!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d character array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_character_1d_std(p,n1,stat)
      implicit none
      character, pointer, intent(inout)             :: p(:)
      integer(kind=tensor_standard_int), intent(in) :: n1
      integer, intent(out), optional                :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_character_1d_std")
      
      n = n1
      call tensor_allocate_character_basic(p,n,tensor_mem_idx_character,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_character_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d character array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_character_1d(p,n1,stat)
      implicit none
      character,pointer, intent(inout)          :: p(:)
      integer(kind=tensor_long_int), intent(in) :: n1
      integer, intent(out), optional            :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_character_1d")
      
      n = n1
      call tensor_allocate_character_basic(p,n,tensor_mem_idx_character,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_character_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 1d character array, interface routine
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_character_1d(p,stat)
      implicit none
      character,pointer, intent(inout) :: p(:)
      integer, intent(out), optional   :: stat
      call tensor_stack_push("tensor_free_character_1d")

      call tensor_free_character_basic(p,tensor_mem_idx_character,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_character_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_character_basic(p,n,idx,stat)
      implicit none
      character,pointer, intent(inout) :: p(:)
      character(31),parameter :: srname = "tensor_allocate_character_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_character_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_character_basic(p,idx,stat)
      implicit none
      character,pointer, intent(inout) :: p(:)
      character(28),parameter :: srname = "tensor_free_character_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_character_basic

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!             DERIVED TYPE: tile               !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d tile array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tile_1d_std(p,n1,stat)
      implicit none
      type(tile), pointer, intent(inout) :: p(:)
      integer(kind=tensor_standard_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tile_1d_std")
      
      n = n1
      call tensor_allocate_tile_basic(p,n,tensor_mem_idx_tile,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tile_1d_std

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: allocate a 1d tile array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tile_1d(p,n1,stat)
      implicit none
      type(tile),pointer, intent(inout) :: p(:)
      integer(kind=tensor_long_int), intent(in)   :: n1
      integer, intent(out), optional         :: stat
      integer(kind=tensor_long_int ) :: n
      call tensor_stack_push("tensor_allocate_tile_1d")
      
      n = n1
      call tensor_allocate_tile_basic(p,n,tensor_mem_idx_tile,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_allocate_tile_1d


   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: deallocate a 1d tile array, interface routine
   !Input :
   !       - n1:   length in dim 1
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tile_1d(p,stat)
      implicit none
      type(tile),pointer, intent(inout) :: p(:)
      integer, intent(out), optional         :: stat
      call tensor_stack_push("tensor_free_tile_1d")

      call tensor_free_tile_basic(p,tensor_mem_idx_tile,stat=stat)

      call tensor_stack_pop()
   end subroutine tensor_free_tile_1d

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - n:    length in dim 1
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_allocate_tile_basic(p,n,idx,stat)
      implicit none
      type(tile),pointer, intent(inout) :: p(:)
      character(26),parameter :: srname = "tensor_allocate_tile_basic"

      include "standard_allocation.inc"

   end subroutine tensor_allocate_tile_basic

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   August 2015
   !Intent: basic 1d allocation
   !Input :
   !       - idx:  index of the datatype in counters (tensor_counters.F90)
   !Output :
   !       - p:    the pointer to allocate
   !       - stat: return the status
   subroutine tensor_free_tile_basic(p,idx,stat)
      implicit none
      type(tile),pointer, intent(inout) :: p(:)
      character(22),parameter :: srname = "tensor_free_tile_basic"

      include "standard_deallocation.inc"

   end subroutine tensor_free_tile_basic


end module tensor_allocator_module
