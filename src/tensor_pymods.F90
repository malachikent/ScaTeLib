
      module tensor_py
        use tensor_interface_module
        implicit none
        private

        public :: get_tensor_handle
        public :: release_tensor_handle
        public :: c_tensor_initialize
        public :: c_tensor_finalize
        public :: c_tensor_init
        public :: c_tensor_allinit
        public :: c_tensor_free
        public :: c_tensor_zero
        public :: c_tensor_random
        public :: c_tensor_add
        public :: c_tensor_norm
        public :: c_tensor_contract
        public :: c_tensor_ddot

      contains
        !Obtains pointer for the tensor derived type and attaches it to a label
        subroutine get_tensor_handle(handle) bind(C, name=&
          "get_tensor_handle")
          use, intrinsic :: iso_c_binding, only: c_ptr, c_loc
          implicit none

          type(c_ptr), intent(out) :: handle
          type(tensor),    pointer :: p
          allocate(p)
          handle = c_loc(p)
        
        end subroutine get_tensor_handle

        !Releases handle on the object that is passed through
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
        
        !Initializes ScaTeLib in memory
        subroutine c_tensor_initialize(com,bytes) bind(C, name=&
          "c_tensor_initialize")
          use, intrinsic :: iso_c_binding, only:c_long,c_int 
          implicit none
          
          integer(c_int), intent(in), value :: com
          integer(c_long),intent(in), value :: bytes
          integer(tensor_int)               :: comm
          integer(tensor_dp)                :: bytes_loc
          comm = com
          bytes_loc = bytes

          call tensor_initialize_interface(comm,mem_ctr=&
            bytes_loc)
        
        end subroutine c_tensor_initialize

        ! This new initializer passes the special signal needed for the Master/Slave model
        subroutine c_initialize_master_slave(comm_c, signal) bind(C, name="c_initialize_master_slave")
            use, intrinsic :: iso_c_binding, only: c_int, c_f_pointer
            implicit none
            integer(c_int), value, intent(in) :: comm_c, signal
            call tensor_initialize_interface(comm_c, pdm_slaves_signal = signal)
        end subroutine c_initialize_master_slave

        ! Finalizes ScaTeLib
        subroutine c_tensor_finalize() bind(C, name='c_tensor_finalize')
          use, intrinsic :: iso_c_binding
          implicit none
          call tensor_finalize_interface()
        end subroutine c_tensor_finalize

        !Initializes tensor object with dimensions
        subroutine c_tensor_init(handle,dims,num_dims)&
           bind(C, name="c_tensor_init")
          use, intrinsic :: iso_c_binding, only: c_ptr,c_f_pointer,&
            c_loc, c_int, c_associated
          implicit none

          type(c_ptr), intent(in), value    :: handle
          integer(c_int), intent(in), value :: num_dims
          integer(c_int), intent(in)        :: dims(*)
          type(tensor), pointer             :: p
          
          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          
          call c_f_pointer(handle, p)

          if (associated(p)) then
            call tensor_init(p, dims=dims(1:num_dims))
          else 
            print *, "Fortran Error:Handle could not be associated with&
                Fortan Pointer"
          end if
       
        end subroutine c_tensor_init

        ! Wrapper for the MASTER/SLAVE init
        subroutine c_tensor_minit(handle, dims, num_dims, ttype, tdims, num_tdims, &
            label, label_len) bind(C, name="c_tensor_minit")
            use, intrinsic :: iso_c_binding, only:c_int, c_f_pointer, c_ptr, c_char
            implicit none
            type(c_ptr), value, intent(in)      :: handle
            integer(c_int), intent(in)          :: dims(*)
            integer(c_int), value, intent(in)   :: num_dims
            integer(c_int), value, intent(in)   :: ttype
            integer(c_int), intent(in)          :: tdims(*)
            integer(c_int), value, intent(in)   :: num_tdims
            character(kind=c_char), intent(in)  :: label(*)
            integer(c_int), value, intent(in)   :: label_len
            
            type(tensor), pointer               :: p
            character(len=label_len)            :: f_label
            call c_f_pointer(handle, p)
            if (label_len > 0) then
                f_label = transfer(source=label(1:label_len), mold=f_label)
            end if
            if (num_tdims > 0) then
                call tensor_minit(p, dims=dims(1:num_dims), Ttype=ttype, tdim=tdims(1:num_tdims))
            else
                call tensor_minit(p, dims=dims(1:num_dims), Ttype=ttype)
            end if
        end subroutine c_tensor_minit

        ! Wrapper for the SLAVE-ONLY listening function
        subroutine c_pdm_tensor_slave() bind(C, name="c_pdm_tensor_slave")
            use, intrinsic :: iso_c_binding
            implicit none
            call pdm_tensor_slave()
        end subroutine c_pdm_tensor_slave

        ! Wrapper for the ALL ACCESS init function
        subroutine c_tensor_ainit(handle, dims, num_dims, ttype, tdims, num_tdims) &
            bind(C, name="c_tensor_ainit")
            use, intrinsic :: iso_c_binding, only: c_int, c_f_pointer, c_ptr
            implicit none
            type(c_ptr), value, intent(in)      :: handle
            integer(c_int), intent(in)          :: dims(*)
            integer(c_int), value, intent(in)   :: num_dims
            integer(c_int), value, intent(in)   :: ttype
            integer(c_int), intent(in)          :: tdims(*)
            integer(c_int), value, intent(in)   :: num_tdims
            type(tensor), pointer               :: p
            call c_f_pointer(handle, p)
            if (num_tdims > 0) then
                call tensor_ainit(p, dims=dims(1:num_dims), Ttype=ttype, tdim=tdims(1:num_tdims))
            else
                call tensor_ainit(p, dims=dims(1:num_dims), Ttype=ttype)
            end if
        end subroutine c_tensor_ainit

        ! Initialize tensor in an "All Access" phase
        subroutine c_tensor_allinit(handle,dims,num_dims) bind(C, name=&
          "c_tensor_allinit")
          use,intrinsic :: iso_c_binding, only:c_ptr,c_int,c_f_pointer,&
          c_associated
          implicit none
          
          type(c_ptr), intent(in), value    :: handle
          integer(c_int), intent(in), value :: num_dims
          integer(c_int), intent(in)        :: dims(*)
          type(tensor), pointer             :: p

          if (.not. c_associated(handle)) then
            print *, "Fortran Error: Recieved null handle"
            return
          end if
          call c_f_pointer(handle, p)
 
          if (associated(p)) then
            call tensor_ainit(p,dims=dims(1:num_dims))
          else
            print *, "Fortran Error:Handle could not be associated with&
              Fortran Pointer"
          end if

        end subroutine c_tensor_allinit
        
        !Frees tensor from memory (needed for MPI)
        subroutine c_tensor_free(handle) bind(C, name="c_tensor_free")
          use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer
          implicit none
          
          type(c_ptr), intent(in), value :: handle
          type(tensor), pointer          :: p

          call c_f_pointer(handle, p)
          call tensor_free(p)
        end subroutine c_tensor_free

        !Fills a tensor object with zeros for all elements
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
        
        !Fills a tensor object with random double precision values for all elements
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

        !Adds two tensors together, allows for scaling if needed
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
        
        !Calculates the norm of a given tensor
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

        !Performs the given contraction based on string input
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
        
        !Performs Dot Product between tensors with identical dimensions
        function c_tensor_ddot(handle1, handle2) result(prod) bind(C,&
            name="c_tensor_ddot")
          use, intrinsic :: iso_c_binding, only: c_ptr, c_double,&
            c_f_pointer
          implicit none
          
          type(c_ptr), intent(in), value  :: handle1, handle2
          real(c_double)                  :: prod
          type(tensor), pointer           :: T1, T2

          call c_f_pointer(handle1, T1)
          call c_f_pointer(handle2, T2)

          prod = tensor_ddot(T1,T2)
        end function c_tensor_ddot

      end module tensor_py

