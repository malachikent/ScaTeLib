!\author Patrick Ettenhuber
! The purpose of this module is to make the buffer and async buffer handling as
! simple as possible. therefore a collection of structs is available
module tensor_buffer_handling_module
use tensor_type_def_module
use,intrinsic :: iso_c_binding,only:c_ptr,c_null_ptr,c_loc,c_associated

use tensor_error_handler
use tensor_parameters_module
use tensor_counters_module
use tensor_allocator_module

public buffer_spec
public gm_buf
public global_module_buffer
public tensor_buffer_spec_init
public tensor_buffer_spec_free
public tensor_buffer_spec_set
public tensor_buffer_spec_unset

private

type :: buffer_spec
   private
   real(tensor_dp),pointer             :: wrk(:) => null()  ! data
   real(tensor_dp),pointer             :: p(:)   => null()  ! internal alloc
   integer(tensor_long_int)       :: mem               ! mem in bytes
   integer(tensor_standard_int)   :: gt                ! global ti nr.
   real(tensor_dp),pointer             :: p1(:) => null()      ! associated pointers
   real(tensor_dp),pointer             :: p2(:) => null()      ! 
   real(tensor_dp),pointer             :: p3(:) => null()      ! 
   real(tensor_dp),pointer             :: p4(:) => null()      ! 
   real(tensor_dp),pointer             :: p5(:) => null()      ! 
   real(tensor_dp),pointer             :: p6(:) => null()      ! 
   real(tensor_dp),pointer             :: p7(:) => null()      ! 
   integer(tensor_long_int)       :: nptr              ! mem in bytes
   logical                             :: allocd(7)         ! logical to check whether the pointer was allocated, this has the dimension of pointers in the struct
   !contains
   !procedure,public :: init  => tensor_buffer_spec_init
   !procedure,public :: free  => tensor_buffer_spec_free
   !procedure,public :: set   => tensor_buffer_spec_set
   !procedure,public :: unset => tensor_buffer_spec_unset
end type buffer_spec

! Global communication buffer in this module
type global_module_buffer
   real(tensor_dp), pointer      :: buf(:)
   integer(tensor_long_int) :: n    = 0
   logical                       :: init = .false.
end type global_module_buffer


!define the buffer
type(global_module_buffer), save :: gm_buf

integer, parameter :: USE_GLOBAL_BUFFER   = 1
integer, parameter :: USE_INPUT_WORK      = 2
integer, parameter :: USE_INTERNAL_ALLOC  = 3

contains


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: Initialize a buffer specification handle
  !Input:
  !       -mem: the allowed amount of memory in bytes to allocate
  !       -wrk: some (one dimensional) work space
  !Output:
  !       -buf: the buffer specification handle
  subroutine tensor_buffer_spec_init(buf,mem,wrk)
     implicit none
     class(buffer_spec), intent(inout) :: buf
     integer(tensor_long_int), intent(in), optional :: mem
     real(tensor_dp), target, optional :: wrk(:) 
  
     if(present(mem))then
        buf%mem = mem
     else
        buf%mem = -1
     endif
     if(present(wrk))then
        buf%wrk => wrk
     else
        buf%wrk => null()
     endif
  
  end subroutine tensor_buffer_spec_init

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: Free a buffer specification handle
  !Output:
  !       -buf: the buffer specification handle to free
  subroutine tensor_buffer_spec_free(buf)
     implicit none
     class(buffer_spec) :: buf

     buf%mem = -1
     buf%wrk => null()

  end subroutine tensor_buffer_spec_free

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: set the workspace defined by the buffer 
  !        specification handle
  !Input:
  !       -sizes: an array with the requested sizes 
  !               for the individual buffers
  !       -outsize: requests an "as-big-as possible" 
  !                 workspace if sizes is 1d
  !       -force_alloc: force an allocation rather 
  !                     than using the input buffer
  !                     space
  !Output:
  !       -buf: the buffer specification handle
  !       -p1:  buffer space 1
  !       -p2:  buffer space 2
  !       -p3:  buffer space 3
  !       -p4:  buffer space 4
  !       -p5:  buffer space 5
  !       -p6:  buffer space 6
  !       -p7:  buffer space 7
  subroutine tensor_buffer_spec_set(buf,sizes,outsize,force_alloc,p1,p2,p3,p4,p5,p6,p7)
     implicit none
     class(buffer_spec) :: buf
     integer(tensor_long_int), intent(in)              :: sizes(:)
     integer(tensor_long_int), intent(inout), optional :: outsize
     real(tensor_dp), intent(out), pointer, optional :: p1(:),p2(:),p3(:),p4(:),p5(:),p6(:),p7(:)
     logical, intent(in), optional :: force_alloc
     integer :: i,j, use_wrk_space
     integer(tensor_long_int) :: sze, ordered_sizes(size(sizes)),trace(size(sizes))
     integer(tensor_long_int) :: sze_wrk, sze_mem, sze_bgb
     integer(tensor_long_int) :: beg_wrk, beg_mem, beg_bgb
     integer(tensor_long_int) :: end_wrk, end_mem, end_bgb
     logical :: split, force, AsBigAsPoss
     call tensor_stack_push("tensor_buffer_spec_set")
  
     buf%nptr = size(sizes)
  
     if(buf%nptr > 7) call tensor_status_quit("&
        &more than 7 pointers are currently not supported",393958)
  
     do i=1, buf%nptr
        sze = sizes(i)
        trace(i) = 1 + count( sizes > sze )
        ordered_sizes(trace(i)) = sze 
     enddo
  
     sze_bgb = -1
     sze_wrk = -1
     sze_mem = -1
  
     force = .false.
     AsBigAsPoss = .false.
     if( present( force_alloc )) force       = force_alloc
     if( present( outsize     )) AsBigAsPoss = .true.
   
     
     ! force the internal allocation if none of the options for buffering have
     ! been specified
     force = force .or.                    ( &
        & ( .not.gm_buf%init         ) .and. &
        & ( .not.associated(buf%wrk) ) .and. &
        & ( .not.buf%mem > 0         )         )
     
     if( force ) then
  
        sze_mem = sum(sizes)
  
     else
  
        if( gm_buf%init         ) sze_bgb = gm_buf%n
        if( associated(buf%wrk) ) sze_wrk = size(buf%wrk,kind=tensor_long_int)
        if( buf%mem > 0         ) sze_mem = buf%mem / 8
  
     endif
  
     if( ordered_sizes(1) > max(sze_bgb,sze_wrk,sze_mem))then
        call tensor_status_quit("not enough space",44)
     endif
  
     ! check which of the possibilities to use
     split     = .true.
     if( AsBigAsPoss )then
  
        if( buf%nptr > 1) call tensor_status_quit("outsize only allowed with one argument",44)
        split = .false.
        
        select case( maxloc([sze_bgb,sze_wrk,sze_mem],1) )
        case( USE_GLOBAL_BUFFER )
           use_wrk_space = USE_GLOBAL_BUFFER
           if(present(outsize)) outsize = sze_bgb
        case( USE_INPUT_WORK )
           use_wrk_space = USE_INPUT_WORK
           if(present(outsize)) outsize = sze_wrk
        case( USE_INTERNAL_ALLOC )
           use_wrk_space = USE_INTERNAL_ALLOC
           if(present(outsize)) outsize = sze_mem
        end select
  
     else
        if( sze_bgb >= sum(sizes) )then
           use_wrk_space = USE_GLOBAL_BUFFER
           split     = .false.
        else if( sze_wrk >= sum(sizes) )then
           use_wrk_space = USE_INPUT_WORK
           split     = .false.
           if(present(outsize)) outsize = sze_wrk
        else if( sze_mem >= sum(sizes) )then
           use_wrk_space = USE_INTERNAL_ALLOC
           split     = .false.
        endif
     endif
  
     buf%allocd   = .false.
  
     if( split )then
        call tensor_status_quit("splitting not yet implemented",44)
     else
        beg_wrk = 1
        beg_mem = 1
        beg_bgb = 1
        do i=1, buf%nptr
  
           if( sizes(i) > 0 )then
  
              select case(use_wrk_space)
  
              case( USE_INPUT_WORK )
                 if( AsBigAsPoss )then
                    end_wrk = sze_wrk
                 else
                    end_wrk = beg_wrk + sizes(i) - 1
                 endif
                 buf%p   => buf%wrk
                 select case(i)
                 case(1)
                    buf%p1 => buf%wrk(beg_wrk:end_wrk)
                 case(2)
                    buf%p2 => buf%wrk(beg_wrk:end_wrk)
                 case(3)
                    buf%p3 => buf%wrk(beg_wrk:end_wrk)
                 case(4)
                    buf%p4 => buf%wrk(beg_wrk:end_wrk)
                 case(5)
                    buf%p5 => buf%wrk(beg_wrk:end_wrk)
                 case(6)
                    buf%p6 => buf%wrk(beg_wrk:end_wrk)
                 case(7)
                    buf%p7 => buf%wrk(beg_wrk:end_wrk)
                 end select
                 beg_wrk = end_wrk + 1
  
              case( USE_GLOBAL_BUFFER )
                 if( AsBigAsPoss )then
                    end_bgb = sze_bgb
                 else
                    end_bgb = beg_bgb + sizes(i) - 1
                 endif
                 buf%p => gm_buf%buf
                 select case(i)
                 case(1)
                    buf%p1 => gm_buf%buf(beg_wrk:end_wrk)
                 case(2)
                    buf%p2 => gm_buf%buf(beg_wrk:end_wrk)
                 case(3)
                    buf%p3 => gm_buf%buf(beg_wrk:end_wrk)
                 case(4)
                    buf%p4 => gm_buf%buf(beg_wrk:end_wrk)
                 case(5)
                    buf%p5 => gm_buf%buf(beg_wrk:end_wrk)
                 case(6)
                    buf%p6 => gm_buf%buf(beg_wrk:end_wrk)
                 case(7)
                    buf%p7 => gm_buf%buf(beg_wrk:end_wrk)
                 end select
                 beg_bgb = end_bgb + 1
  
              case( USE_INTERNAL_ALLOC )
  
                 select case(i)
                 case(1)
                    if( AsBigAsPoss )then
                       call tensor_alloc_mem(buf%p1,sze_mem )
                    else
                       call tensor_alloc_mem(buf%p1,sizes(i))
                    endif
                 case(2)
                    call tensor_alloc_mem(buf%p2,sizes(i))
                 case(3)
                    call tensor_alloc_mem(buf%p3,sizes(i))
                 case(4)
                    call tensor_alloc_mem(buf%p4,sizes(i))
                 case(5)
                    call tensor_alloc_mem(buf%p5,sizes(i))
                 case(6)
                    call tensor_alloc_mem(buf%p6,sizes(i))
                 case(7)
                    call tensor_alloc_mem(buf%p7,sizes(i))
                 end select
  
                 buf%allocd(i) = .true.
  
              case default 
                 call tensor_status_quit("unknown buffering scheme",-1)
              end select
           endif
        end do
     endif
  
  
     if(present(p1)) p1 => buf%p1
     if(present(p2)) p2 => buf%p2
     if(present(p3)) p3 => buf%p3
     if(present(p4)) p4 => buf%p4
     if(present(p5)) p5 => buf%p5
     if(present(p6)) p6 => buf%p6
     if(present(p7)) p7 => buf%p7
  
  
     call tensor_stack_pop()
  end subroutine tensor_buffer_spec_set

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: unset the workspace defined by the buffer 
  !        specification handle, includes freeing memory
  !Output:
  !       -buf: the buffer specification handle
  subroutine tensor_buffer_spec_unset(buf)
     implicit none
     class(buffer_spec) :: buf
     integer :: i
     call tensor_stack_push("tensor_buffer_spec_unset")

     do i=1, buf%nptr
        if(buf%allocd(i))then
           select case(i)
           case(1)
              call tensor_free_mem(buf%p1)
           case(2)
              call tensor_free_mem(buf%p2)
           case(3)
              call tensor_free_mem(buf%p3)
           case(4)
              call tensor_free_mem(buf%p4)
           case(5)
              call tensor_free_mem(buf%p5)
           case(6)
              call tensor_free_mem(buf%p6)
           case(7)
              call tensor_free_mem(buf%p7)
           end select
           else
              select case(i)
              case(1)
                 buf%p1 => null()
              case(2)
                 buf%p2 => null()
              case(3)
                 buf%p3 => null()
              case(4)
                 buf%p4 => null()
              case(5)
                 buf%p5 => null()
              case(6)
                 buf%p6 => null()
              case(7)
                 buf%p7 => null()
              end select

              endif
           enddo

           call tensor_stack_pop()
        end subroutine tensor_buffer_spec_unset

end module tensor_buffer_handling_module
