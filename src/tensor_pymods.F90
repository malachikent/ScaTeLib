
      module tensor_py
        use tensor_interface_module
        implicit none

      contains
        subroutine get_tensor_handle(handle) bind(C, name=&
          "get_tensor_handle")
          use, intrinsic :: iso_c_binding, only: c_ptr, c_loc
          implicit none

          type(c_ptr), intent(out) :: handle
          type(tensor),    pointer :: p
          allocate(p)
          handle = c_loc(p)
        
        end subroutine get_tensor_handle

        subroutine release_tensor_handle(handle) bind(C,name=&
          'release_tensor_handle') 
          use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer,&
          c_associated
          implicit none
        
          type(c_ptr), intent(in) :: handle
          type(tensor), pointer :: p
          
          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle, p)
          deallocate(p)
        
        end subroutine release_tensor_handle

        subroutine c_tensor_initialize(bytes) bind(C, name=&
          "c_tensor_initialize")
          use, intrinsic :: iso_c_binding, only:c_long 
          implicit none
          
          integer(c_long), intent(in), value :: bytes
          integer(tensor_dp) :: bytes_loc
          bytes_loc = bytes
          call tensor_initialize_interface(tensor_comm_null,mem_ctr=&
            bytes_loc)
        
        end subroutine c_tensor_initialize

        subroutine c_tensor_finalize() bind(C, name='c_tensor_finalize')
          use, intrinsic :: iso_c_binding
          implicit none

          call tensor_finalize_interface()
        end subroutine c_tensor_finalize

        subroutine c_tensor_init(handle,dims,num_dims)&
           bind(C, name="c_tensor_init")
          use, intrinsic :: iso_c_binding, only: c_ptr,c_f_pointer,&
            c_loc, c_int, c_associated
          implicit none

          type(c_ptr), intent(in), value    :: handle
          integer(c_int), intent(in), value :: num_dims
          integer(c_int), intent(in)        :: dims(num_dims)
          type(tensor), pointer             :: p
          
          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          
          call c_f_pointer(handle, p)

          if (associated(p)) then
            call tensor_init(p, dims)
          else 
            print *, "Fortran Error:Handle could not be associated with&
                Fortan Pointer"
          end if
       
        end subroutine c_tensor_init
        
        subroutine c_tensor_zero(handle) bind(C, name='c_tensor_zero')
          use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer,&
          c_loc, c_associated
          implicit none

          type(c_ptr), intent(in), value :: handle
          type(tensor), pointer          :: p
          
          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle, p)
          if (associated(p)) then
            call tensor_zero(p)
          else 
            print *, "Fortran Error: Handle could not be associate with&
                 Fortran Pointer"
          end if 
        end subroutine c_tensor_zero
          
        subroutine c_tensor_random(handle) bind(C,&
          name='c_tensor_rand')
          use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer,&
          c_loc, c_associated
          implicit none

          type(c_ptr), intent(in), value :: handle
          type(tensor), pointer          :: p
          
          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle, p)
          if (associated(p)) then
            call tensor_random(p)
          else 
            print *, "Fortran Error:Handle could not be associated with&
                    Fortan Pointer"
          end if

        end subroutine c_tensor_random

        subroutine c_tensor_add(handle1,b,handle2) bind(C, name=&
          "c_tensor_add")
          use, intrinsic :: iso_c_binding, only:c_ptr,c_double, &
          c_f_pointer, c_associated
          implicit none

          type(c_ptr), intent(in), value        :: handle1
          type(c_ptr), intent(in), value        :: handle2
          real(c_double), intent(in), value     :: b
          type(tensor), pointer                 :: x
          type(tensor), pointer                 :: y
          
          if (.not. c_associated(handle1)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle1, x)
          call c_f_pointer(handle2, y)
          if ((.not. associated(x)) .or. (.not. associated(y))) then
            print *,"Fortran Error:Handles could not be associated with&
                 Fortran pointer"
          else
            call tensor_add(x,b,y)
          end if

        end subroutine c_tensor_add
        
        function c_tensor_norm(handle) result(norm) bind(C, name=&
          'c_tensor_norm')
          use, intrinsic :: iso_c_binding, only:c_ptr,c_f_pointer, &
          c_loc, c_double, c_associated
          implicit none

          type(c_ptr), intent(in), value     :: handle
          type(tensor), pointer       :: p
          real(kind=c_double)         :: norm   

          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle, p)
          norm = tensor_norm(p)

        end function c_tensor_norm

        subroutine c_tensor_contract(handle_C,spec_len,contract_spec_c,&
          handle_A, handle_B) bind(C, name='c_tensor_contract')
          use, intrinsic :: iso_c_binding, only: c_ptr, c_char, &
          c_f_pointer, c_null_char, c_size_t
          implicit none

          type(c_ptr), intent(in), value     :: handle_C,handle_A,&
          handle_B
          integer(c_size_t), value, intent(in)    :: spec_len
          character(kind=c_char),intent(in) :: contract_spec_c(spec_len)

          type(tensor), pointer              :: pA, pB, pC
          character(:), allocatable          :: f_contract_spec
          integer, dimension(1)              :: loc
          integer                            :: len_str, i

          loc =  findloc(contract_spec_c,c_null_char,back=.true.)
          len_str= loc(1) -1
          if (len_str < 0) len_str = spec_len !case where null is not found

          !Allocate the Fortran string to the correct length and copy the data
          allocate(character(len_str) :: f_contract_spec)
          do i = 1, len_str
            f_contract_spec(i:i) = contract_spec_c(i)
          end do

          !Convert C handles to Fortran pointers
          call c_f_pointer(handle_A,pA)
          call c_f_pointer(handle_B,pB)
          call c_f_pointer(handle_C,pC)
          
          !Check if all pointers are valid before proceeding
          if ((.not. associated(pA)) .or. (.not. associated(pB)) &
            .or. (.not. associated(pC))) then
            print *, "Error: A handle passed to contract was invalid"
          end if
          
          call tensor_contract(pC, f_contract_spec, pA, pB)

        end subroutine c_tensor_contract


      end module tensor_py

