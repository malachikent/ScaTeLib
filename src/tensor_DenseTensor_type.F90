!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains the dense tensor module in which all necessary
!           operations for the type(DenseTensor) are implemented
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module tensor_DenseTensor_type_module
  use,intrinsic :: iso_c_binding, only:c_ptr,c_loc,c_null_ptr

  use get_idx_mod
  use tensor_error_handler
  use tensor_allocator_module
  use tensor_tile_type_module
  use tensor_mpi_binding_module
  use tensor_parameters_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_type_def_module

  ! The DenseTensor type:
  ! ---------------------
  ! Child to SweetTensor
  ! The DenseTensor class is the parent class of all tensors that are stored
  ! completely in local memory and have easily accessible elements
  ! Procedures defined:
  !  - get_elm is a function which should return a specified element
  !  - set_elm is a subroutine which should set a specified element in the tensor
  !  - free frees all of the structures in the SweetTensor and parent class(es)
  type, abstract, extends(SweetTensor) :: DenseTensor
     contains
     !procedure :: get_elm  => DenseTensor_get_element
     !procedure :: set_elm  => DenseTensor_set_element
     !procedure :: set_data => DenseTensor_set_data
     !procedure :: get_data => DenseTensor_get_data
     !procedure :: DenseTensorInit => DenseTensor_init_all
     !procedure :: free => DenseTensor_free_all
  end type DenseTensor

  ! The DenseTensor1D type:
  ! ---------------------
  ! Child to DenseTensor
  ! The DenseTensor1D type is a vector type tensor
  type, extends(DenseTensor) :: DenseTensor1D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:)   => null()
#endif
  end type DenseTensor1D

  ! The DenseTensor2D type:
  ! ---------------------
  ! Child to DenseTensor
  ! The DenseTensor2D type is a matrix type tensor
  type, extends(DenseTensor) :: DenseTensor2D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:)   => null()
#endif
  end type DenseTensor2D

  ! The DenseTensor3D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor3D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:,:)   => null()
#endif
  end type DenseTensor3D

  ! The DenseTensor4D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor4D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:,:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:,:,:)   => null()
#endif
  end type DenseTensor4D

  ! The DenseTensor5D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor5D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:,:,:,:)   => null()
#endif
  end type DenseTensor5D

  ! The DenseTensor6D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor6D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor6D

  ! The DenseTensor7D type:
  ! ---------------------
  ! Child to DenseTensor
  type, extends(DenseTensor) :: DenseTensor7D
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:,:,:,:,:,:,:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:,:,:,:,:,:,:)   => null()
#endif
  end type DenseTensor7D

  ! The DenseTensorND type:
  ! ---------------------
  ! Child to DenseTensor
  ! As fotrtran only supports 7 mode arrays the general tensor type is used for
  ! every tensor that has a mode >7
  type, extends(DenseTensor) :: DenseTensorND
     private
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer, public :: elm(:)   => null()
#else
     real(tensor_dp), pointer, public             :: elm(:)   => null()
#endif
  end type DenseTensorND

  ! The ReplicatedDenseTensor type:
  ! -------------------------------
  ! Child to DenseTensor
  ! Is a tensor that is allocated on all of the nodes and should always be in
  ! sync, such that the nodes can use a local portion
#ifdef VAR_MPI
  type, extends(DenseTensorND) :: DenseReplicatedTensor
     type(tensor_mpi_info), pointer, public :: mpi
  end type DenseReplicatedTensor
#endif


  contains


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Initialize a DenseTensor
  !Input :
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - bg:   allocated on the background buffer
  !Output :
  !       - self: intialized DenseTensor
  subroutine DenseTensor_init_all(self,dims,mode,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     logical, optional, intent(in) :: bg
     class(DenseTensor) :: self
     integer(tensor_long_int) :: n
     call tensor_stack_push("DenseTensor_init_all")

     n = product(dims)
     call SweetTensor_init_all(self,dims,mode,n,bg=bg)

     call DenseTensor_assoc(self,dims,mode)

     call tensor_stack_pop()
  end subroutine DenseTensor_init_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Associate the %elm element to the BasicTensor %p storage space
  !Input :
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !Output :
  !       - self: DenseTensor to set the data
  subroutine DenseTensor_assoc(self,dims,mode)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     class(DenseTensor) :: self
     call tensor_stack_push("DenseTensor_assoc")

     select type(self)
     class is (DenseTensor1D)

        self%elm(1:dims(1)) => self%p

     class is (DenseTensor2D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor3D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor4D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor5D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor6D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5),1:dims(6)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensor7D)
#ifdef VAR_PTR_RESHAPE
        self%elm(1:dims(1),1:dims(2),1:dims(3),1:dims(4),1:dims(5),1:dims(6),1:dims(7)) => self%p
#else
        call c_f_pointer(c_loc(self%p(1)),self%elm,dims)
#endif
     class is (DenseTensorND)

        self%elm(1:self%nelms) => self%p

     class default
        call tensor_status_quit("wrong tensor type", 43884)
     end select

     call tensor_stack_pop()
  end subroutine DenseTensor_assoc

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Free a DenseTensor
  !Input :
  !       - self: uninitialized DenseTensor
  subroutine DenseTensor_free_all(self)
     implicit none
     class(DenseTensor) :: self
     call tensor_stack_push("DenseTensor_free_all")

     call DenseTensor_deassoc(self)
     call SweetTensor_free_all(self)

     call tensor_stack_pop()
  end subroutine DenseTensor_free_all

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: deassociated %elm of DenseTensor from %p of BasicTensor
  !Input :
  !       - self: uninitialized DenseTensor
  subroutine DenseTensor_deassoc(self)
     implicit none
     class(DenseTensor) :: self
     call tensor_stack_push("DenseTensor_deassoc")

     select type(self)
     class is (DenseTensor1D)
          self%elm  => null()
     class is (DenseTensor2D)
          self%elm  => null()
     class is (DenseTensor3D)
          self%elm  => null()
     class is (DenseTensor4D)
          self%elm  => null()
     class is (DenseTensor5D)
          self%elm  => null()
     class is (DenseTensor6D)
          self%elm  => null()
     class is (DenseTensor7D)
          self%elm  => null()
     class is (DenseTensorND)
          self%elm  => null()
     class default
        call tensor_status_quit("ERROR(DenseTensor_deassoc): wrong tensor type", 43884)
     end select

     call tensor_stack_pop()
  end subroutine DenseTensor_deassoc

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Get an element from a DenseTensor
  !Input :
  !       - self: the DenseTensor
  !       - idx:  (mode) index of the element to get
  !Output :
  !       - elm:  the element
  function DenseTensor_get_element(self,idx) result(elm)
     implicit none
     class(DenseTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp)     :: elm
     integer :: cidx, m
     call tensor_stack_push("DenseTensor_get_element")

     do m = 1, self%mode
        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
           call tensor_status_quit("get out of bounds",838)
        endif
     enddo

     select type(self)
     type is(DenseTensor1D)
        elm = self%elm(idx(1))
     type is(DenseTensor2D)
        elm = self%elm(idx(1),idx(2))
     type is(DenseTensor3D)
        elm = self%elm(idx(1),idx(2),idx(3))
     type is(DenseTensor4D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4))
     type is(DenseTensor5D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5))
     type is(DenseTensor6D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6))
     type is(DenseTensor7D)
        elm = self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7))
     class is(DenseTensorND)
        cidx = get_cidx(idx,self%dims,self%mode)
        elm  = self%elm(cidx)
     class default
        call tensor_status_quit("unkown DenseTensor ",838)
     end select

     call tensor_stack_pop()
  end function DenseTensor_get_element

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2015
  !Intent: Set an element from a DenseTensor
  !Input :
  !       - self: the DenseTensor
  !       - idx:  (mode) index of the element to set
  !       - elm:  the element to set
  subroutine DenseTensor_set_element(self,idx,elm)
     implicit none
     class(DenseTensor)  :: self
     integer, intent(in) :: idx(self%mode)
     real(tensor_dp), intent(in) :: elm
     integer :: cidx, m
     call tensor_stack_push("DenseTensor_set_element")

     do m = 1, self%mode
        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
           call tensor_status_quit("set out of bounds",838)
        endif
     enddo

     select type(self)
     type is(DenseTensor1D)
        self%elm(idx(1)) = elm
     type is(DenseTensor2D)
        self%elm(idx(1),idx(2)) = elm
     type is(DenseTensor3D)
        self%elm(idx(1),idx(2),idx(3)) = elm
     type is(DenseTensor4D)
        self%elm(idx(1),idx(2),idx(3),idx(4)) = elm
     type is(DenseTensor5D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5)) = elm
     type is(DenseTensor6D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6)) = elm
     type is(DenseTensor7D)
        self%elm(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7)) = elm
     class is(DenseTensorND)
        cidx = get_cidx(idx,self%dims,self%mode)
        self%elm(cidx) = elm
     class default
        call tensor_status_quit("unkown DenseTensor ",838)
     end select

     call tensor_stack_pop()
  end subroutine DenseTensor_set_element

  ! may be implemented soon
  !subroutine DenseTensor_set_data(self,dat,order)
  !   implicit none
  !   class(DenseTensor)  :: self
  !   real(tensor_dp), intent(in)   :: dat(self%nelms)
  !   integer, intent(in), optional :: order(self%mode)
  !   integer :: o(self%mode)
  !   integer :: cidx, m

  !   if(present(order))then
  !      simple = .true.
  !      o      = order
  !      do cidx = 1, self%mode
  !         if( o(cidx) /= cidx ) simple = .false.
  !      enddo
  !   else
  !      simple = .true.
  !   endif

  !   if( simple )then
  !      !$omp workshare
  !      self%p = dat
  !      !$omp end workshare
  !   else
  !      call array_reorder(1.0E0_tensor_dp,dat,self%d,o,0.0E0_tensor_dp,self%p)
  !   endif

  !end subroutine DenseTensor_set_data

  ! may be implemented soon
  !subroutine DenseTensor_get_data(self,dat,order)
  !   implicit none
  !   class(DenseTensor)  :: self
  !   real(tensor_dp), intent(inout) :: dat(self%nelms)
  !   integer, intent(in), optional  :: order(self%mode)
  !   integer :: o(self%mode)
  !   integer :: cidx, m

  !   if(present(order))then
  !      simple = .true.
  !      o      = order
  !      do cidx = 1, self%mode
  !         if( o(cidx) /= cidx ) simple = .false.
  !      enddo
  !   else
  !      simple = .true.
  !   endif

  !   if( simple )then
  !      !$omp workshare
  !      dat = self%p
  !      !$omp end workshare
  !   else
  !      call array_reorder(1.0E0_tensor_dp,self%p,self%d,o,0.0E0_tensor_dp,dat)
  !   endif

  !end subroutine DenseTensor_get_data

#ifdef VAR_MPI
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: Initialize a DenseReplicatedTensor
  !Input :
  !       - dims: full dimensions in each mode (dimensions)
  !       - mode: number of modes (dimensions)
  !       - bg:   allocated on the background buffer
  !Output :
  !       - self: intialized DenseTensor
  subroutine DenseReplicatedTensor_init_all(self,dims,mode,access_type,address,bg)
     implicit none
     integer, intent(in) :: mode
     integer, intent(in) :: dims(mode)
     integer, intent(in) :: address
     integer, intent(in) :: access_type
     logical, optional, intent(in) :: bg
     class(DenseReplicatedTensor)  :: self
     integer(tensor_long_int) :: n
     call tensor_stack_push("DenseReplicatedTensor_init_all")

     allocate(self%mpi)
     call self%mpi%init_basic(access_type,address)

     call DenseTensor_init_all(self,dims,mode)

     call tensor_stack_pop()
  end subroutine DenseReplicatedTensor_init_all
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January, 2016
  !Intent: Free a DenseReplicatedTensor
  !Input :
  !       - self: uninitialized DenseTensor
  subroutine DenseReplicatedTensor_free_all(self)
     implicit none
     class(DenseReplicatedTensor)  :: self
     call tensor_stack_push("DenseReplicatedTensor_free_all")

     call DenseTensor_free_all(self)

     call self%mpi%free()
     deallocate(self%mpi)

     self%mpi=> null()

     call tensor_stack_pop()
  end subroutine DenseReplicatedTensor_free_all
#endif

end module tensor_DenseTensor_type_module
