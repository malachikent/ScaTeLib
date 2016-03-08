module tensor_workarounds_module
  use, intrinsic :: iso_c_binding, only: C_INTPTR_T
  use tensor_parameters_module

  private
  public :: int_to_c_ptr
#ifdef VAR_WORKAROUND_CRAY_MEM_ISSUE_LARGE_ASSIGN
  !public :: assign_
  !interface operator(+)
  !end interface

#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
  abstract interface
    ! Workaround for cray compiler
    subroutine subblock_op(drain,source,nel,scal1,scal2)
    import tensor_dp tensor_long_int
    implicit none
    integer(tensor_long_int), intent(in) :: nel
    real(tensor_dp), intent(in), optional :: scal1,scal2
    real(tensor_dp), intent(inout) :: drain(nel)
    real(tensor_dp), intent(in) :: source(nel)
    end subroutine subblock_op
  end interface
#endif
#endif

   ! Convert integer to cptr interface
   interface int_to_c_ptr
     !contains
     subroutine int_to_cptr_dummy ( in_, out_ ) bind (c, name="int_to_cptr_impl" )
       use, intrinsic :: iso_c_binding, only: C_INTPTR_T, C_PTR
       integer(C_INTPTR_T), intent(in) :: in_
       type(C_PTR),              intent(out) :: out_
     end subroutine int_to_cptr_dummy
   end interface int_to_c_ptr

  contains
  
!#ifdef VAR_WORKAROUND_CRAY_MEM_ISSUE_LARGE_ASSIGN
!
!
!  pu
!
!
!  subroutine assign_(drain,op,source,nel,scal1,scal2)
!    implicit none
!    integer(tensor_long_int), intent(in) :: nel
!    character, intent(in) :: op
!    real(tensor_dp),intent(inout) :: drain(nel)
!    real(tensor_dp),intent(in)    :: source(nel)
!    real(tensor_dp), intent(in), optional :: scal1,scal2
!    integer(tensor_long_int) :: block,i
!    integer, parameter :: k = 50000000
!#ifdef COMPILER_UNDERSTANDS_FORTRAN_2003
!    procedure(subblock_op), pointer :: op_blocks
!
!    select case(op)
!    case("+")
!      op_blocks => add_subblock
!    case("=")
!      op_blocks => copy_subblock
!    case("-")
!      op_blocks => subtract_subblock
!    end select
!
!
!    do i = 1, nel, k
!      block = k
!      if( (nel-i)<k .and. mod(nel-i+1,k)/=0 ) block=mod(nel,k)
!      call op_blocks(drain(i:i+block-1),source(i:i+block-1),block,scal1=scal1,scal2=scal2)
!    enddo
!#endif
!  end subroutine assign_
!
!  subroutine copy_subblock(drain,source,nel,scal1,scal2)
!    implicit none
!    integer(tensor_long_int), intent(in) :: nel
!    real(tensor_dp), intent(in), optional :: scal1,scal2
!    real(tensor_dp), intent(inout) :: drain(nel)
!    real(tensor_dp), intent(in) :: source(nel)
!    if(present(scal1))then
!      print *,"ERROR(copy_subblock):wrong input, the scal2 only exists for being&
!      & able to use function pointers"
!    endif
!
!    if(present(scal2))then
!      !OMP WORKSHARE
!      drain = scal2 * source
!      !OMP WORKSHARE
!    else
!      drain = source
!    endif
!
!  end subroutine copy_subblock
!  subroutine add_subblock(drain,source,nel,scal1,scal2)
!    implicit none
!    integer(tensor_long_int), intent(in) :: nel
!    real(tensor_dp), intent(in), optional :: scal1,scal2
!    real(tensor_dp), intent(inout) :: drain(nel)
!    real(tensor_dp), intent(in) :: source(nel)
!
!    if(present(scal1).and.present(scal2))then
!      drain = scal1 * drain + scal2 * source
!    elseif(present(scal1))then
!      drain = scal1 * drain + source
!    elseif(present(scal2))then
!      drain = drain + scal2 * source
!    else
!      drain = drain + source
!    endif
!
!  end subroutine add_subblock
!  subroutine subtract_subblock(drain,source,nel,scal1,scal2)
!    implicit none
!    integer(tensor_long_int), intent(in) :: nel
!    real(tensor_dp), intent(in), optional :: scal1,scal2
!    real(tensor_dp), intent(inout) :: drain(nel)
!    real(tensor_dp), intent(in) :: source(nel)
!
!    if(present(scal1).and.present(scal2))then
!      drain = scal1 * drain - scal2 * source
!    elseif(present(scal1))then
!      drain = scal1 * drain - source
!    elseif(present(scal2))then
!      drain = drain - scal2 * source
!    else
!      drain = drain - source
!    endif
!
!  end subroutine subtract_subblock
!#endif

  ! convert integer to cptr
  subroutine int_to_cptr_impl ( in_, out_ ) bind ( c, name="int_to_c_ptr_impl" )
    integer(C_INTPTR_T), intent(in)  :: in_
    integer(C_INTPTR_T), intent(out) :: out_
    out_ = in_
  end subroutine int_to_cptr_impl
end module tensor_workarounds_module

 
 
 
 
