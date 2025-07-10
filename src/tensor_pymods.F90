
      module tensor_py
        use tensor_interface_module
        implicit none
        private

        public :: get_tensor_handle
        public :: release_tensor_handle
        public :: c_tensor_initialize
        public :: c_tensor_init
        ! public :: c_tensor_ainit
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

        ! ! Wrapper for the ALL ACCESS init function (Technically MPI but works with Serial build)
        ! subroutine c_tensor_ainit(handle, dims, num_dims, ttype, tdims, num_tdims) &
        !     bind(C, name="c_tensor_ainit")
        !     use, intrinsic :: iso_c_binding, only: c_int, c_f_pointer, c_ptr
        !     implicit none
        !     type(c_ptr), value, intent(in)      :: handle
        !     integer(c_int), intent(in)          :: dims(*)
        !     integer(c_int), value, intent(in)   :: num_dims
        !     integer(c_int), value, intent(in)   :: ttype
        !     integer(c_int), intent(in)          :: tdims(*)
        !     integer(c_int), value, intent(in)   :: num_tdims
        !     type(tensor), pointer               :: p
        !     integer(tensor_int)                 :: Tensortype
        !
        !     integer :: ierr, rank, size
        !
        !     ! ===================== CRITICAL DEBUGGING STEP =====================
        !     ! Get the rank and size *inside this subroutine*
        !     call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
        !     call MPI_Comm_size(MPI_COMM_WORLD, size, ierr)
        !
        !     ! Print from EVERY rank to see who they think they are
        !     print *, "DEBUG AINIT: My rank is ", rank, " of ", size
        !     call flush(6)
        !     ! ===================================================================
        !
        !     ! This barrier ensures all ranks have printed their rank before proceeding.
        !     ! If the code hangs here, the problem is before the barrier.
        !     ! If it hangs after, the problem is in your master/slave logic.
        !     call MPI_Barrier(MPI_COMM_WORLD, ierr)
        !
        !     ! Now, check the rank for master/slave logic
        !     if (rank == 0) then
        !         ! Master process logic (e.g., MPI_Bcast, MPI_Send)
        !         print *, "DEBUG AINIT: Rank 0 is entering MASTER logic."
        !         call flush(6)
        !         ! ...
        !     else
        !         ! Slave process logic (e.g., corresponding MPI_Bcast, MPI_Recv)
        !         print *, "DEBUG AINIT: Rank ", rank, " is entering SLAVE logic."
        !         call flush(6)
        !         ! ...
        !     end if
        !
        !     ! =================== DEBUGGING CODE TO ADD ===================
        !     print *, "============================================================"
        !     ! print *, "DEBUG: Inside c_tensor_ainit wrapper on Rank 0"
        !     print *, "------------------------------------------------------------"
        !     print *, "num_dims: ", num_dims, " | dims: ", dims(1:num_dims)
        !     print *, "ttype:    ", ttype
        !     print *, "num_tdims:", num_tdims, " | tdims:", tdims(1:num_tdims)
        !     print *, "============================================================"
        !     ! Flush the output buffer to make sure we see this before a crash
        !     call flush(6) 
        !     ! ==========================================================
        !     Tensortype = ttype
        !     call c_f_pointer(handle, p)
        !     if (num_tdims > 0) then
        !         call tensor_ainit(p, dims=dims(1:num_dims), Ttype=Tensortype,&
        !           tdim=tdims(1:num_tdims))
        !     else
        !         call tensor_ainit(p, dims=dims(1:num_dims), Ttype=Tensortype)
        !     end if
        ! end subroutine c_tensor_ainit
        !-----------------------------------------------------------------------------
        ! c_tensor_from_numpy
        !-----------------------------------------------------------------------------
        !> \brief Populates a ScaTeLib tensor with data from a NumPy array.
        !>
        !> This function is designed to be called from Python. It receives a pointer
        !> to the NumPy array's data and copies it into the target tensor's
        !> internal memory using the library's `tensor_convert` routine.
        !>
        !> \param[in] handle The handle to the pre-initialized ScaTeLib tensor.
        !> \param[in] numpy_array The incoming data array from Python.
        !> \param[in] num_dims The number of dimensions of the array.
        !> \param[in] dims The dimensions of the array.
        !>
        subroutine c_tensor_from_numpy(handle, numpy_array, num_dims, dims) bind(C, name="c_tensor_from_numpy")
            use, intrinsic :: iso_c_binding
            implicit none

            ! Arguments from Python
            type(c_ptr), value, intent(in)      :: handle
            integer(c_int), value, intent(in)   :: num_dims
            integer(c_int), intent(in)          :: dims(num_dims)
            real(c_double), intent(in), target  :: numpy_array(*) ! Assumed-size array

            ! Local Fortran variables
            type(tensor), pointer               :: p
            integer, dimension(:), allocatable  :: f_dims
            integer                             :: i
            integer                             :: total_elements

            ! Create a temporary Fortran array with the TARGET attribute.
            real(c_double), allocatable, target :: temp_array(:)

            ! Pointers for ranks 1-4
            real(c_double), pointer             :: d1(:)
            real(c_double), pointer             :: d2(:,:)
            real(c_double), pointer             :: d3(:,:,:)
            real(c_double), pointer             :: d4(:,:,:,:)

            ! Check if the handle is valid
            if (.not. c_associated(handle)) then
                print *, "Fortran Error: Received null handle in c_tensor_from_numpy"
                return
            end if

            ! Convert the C handle to a Fortran pointer
            call c_f_pointer(handle, p)

            ! Ensure the Fortran pointer is valid
            if (.not. associated(p)) then
                print *, "Fortran Error: Handle could not be associated in c_tensor_from_numpy"
                return
            end if

            ! Convert C integer dimensions to Fortran integer dimensions
            allocate(f_dims(num_dims))
            do i = 1, num_dims
                f_dims(i) = dims(i)
            end do

            ! Allocate the temporary array and copy the data from Python.
            if (num_dims > 0) then
                total_elements = product(f_dims)
            else
                total_elements = 0
            end if

            if (total_elements > 0) then
              allocate(temp_array(total_elements))
              temp_array = numpy_array(1:total_elements)
            end if

            ! Use a SELECT CASE block to create a correctly shaped Fortran pointer
            ! that points to our safe, temporary data. Then, pass that pointer
            ! to the tensor_convert routine.
            select case (num_dims)
            case (1)
                call c_f_pointer(c_loc(temp_array), d1, f_dims)
                call tensor_convert(d1, p)
            case (2)
                call c_f_pointer(c_loc(temp_array), d2, f_dims)
                call tensor_convert(d2, p)
            case (3)
                call c_f_pointer(c_loc(temp_array), d3, f_dims)
                call tensor_convert(d3, p)
            case (4)
                ! **FIX**: Corrected to point to the safe temporary array.
                call c_f_pointer(c_loc(temp_array), d4, f_dims)
                call tensor_convert(d4, p)
            case default
                print *, "Fortran Error: ScaTeLib's tensor_convert does not support rank > 4."
                print *, "Unsupported rank in c_tensor_from_numpy: ", num_dims
            end select

            deallocate(f_dims)
            if (allocated(temp_array)) then
              deallocate(temp_array)
            end if

          end subroutine c_tensor_from_numpy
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

