module tensor_IO_module
   use tensor_parameters_module
   use tensor_counters_module
   use tensor_error_handler
   use tensor_type_def_module
   use tensor_allocator_module
   use tensor_mpi_operations_module, only: tensor_get_rank
   use tensor_pdm_operations_advanced_module

   public :: tensor_write, tensor_read
   private

   contains

   function tensor_write(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer                  :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED,TT_TILED,TT_TILED_REPL)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = tensor_write_simple(T)
         else
            errc = 0
         endif
      case(TT_TILED_DIST)
         !errc = tensor_write_mpi(T)
      end select
   end function tensor_write

   function tensor_write_simple(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer      :: errc

      integer :: U
      integer :: stat

      integer(kind=tensor_long_int) :: mode, dims(tensor_get_mode(T))

      U = 773
      errc = 0

      ! Convert integers to 64bit integers
      mode = tensor_get_mode(T)
      dims = tensor_get_dims(T)

      open(unit=U,file=tensor_get_filename(T),access="stream",status="replace",action="write",form="unformatted",iostat=errc)

      if( errc == 0 )then
         write(U,iostat=errc) mode
      else
         call tensor_status_quit("ERROR(tensor_write_simple): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         write(U,iostat=errc) dims
      else
         call tensor_status_quit("ERROR(tensor_write_simple): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         select case(T%itype)
         case( TT_DENSE, TT_REPLICATED)
            write(U,iostat=errc) T%elm1
         case default
            call tensor_status_quit("ERROR(tensor_write_simple): unknown tensor type for writing",errc)
         end select
      else
         call tensor_status_quit("ERROR(tensor_write_simple): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(tensor_write_simple): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(tensor_write_simple): could not close the file",errc)
      endif
   end function tensor_write_simple
   function tensor_read(T) result(errc)
      implicit none
      type(tensor)   :: T
      integer        :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED,TT_TILED,TT_TILED_REPL)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = tensor_read_simple(T)
         else
            errc = 0
         endif
      case(TT_TILED_DIST)
         !errc = tensor_read_mpi(T)
      end select
   end function tensor_read

   function tensor_read_simple(T) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: i

      integer(kind=tensor_long_int) :: mode
      integer(kind=tensor_long_int), pointer :: dims(:)

      U = 773
      errc = 0

      open(unit=U,file=tensor_get_filename(T),access="stream",status="old",action="read",form="unformatted",iostat=errc)

      if( errc == 0 )then
         read(U,iostat=errc) mode
      else
         call tensor_status_quit("ERROR(tensor_read_simple): the file could not be openend",errc)
      endif

      if(mode /= T%get_mode())then
         call tensor_status_quit("ERROR(tensor_read_simple): read mode does not agree with the tensor mode",4884)
      endif

      call tensor_alloc_mem(dims,mode)

      if( errc == 0 )then
         read(U,iostat=errc) dims
      else
         call tensor_status_quit("ERROR(tensor_read_simple): writing the mode did not succeed",errc)
      endif

      do i = 1, mode
         if(dims(i) /= tensor_get_dims_idx(T,i)) then
         call tensor_status_quit("ERROR(tensor_read_simple): read dims do not agree with the tensor dims",4884)
         endif
      enddo

      call tensor_free_mem(dims)

      if( errc == 0 )then
         select case(T%itype)
         case( TT_DENSE, TT_REPLICATED)
            read(U,iostat=errc) T%elm1
         case default
            call tensor_status_quit("ERROR(tensor_read_simple): unknown tensor type for writing",errc)
         end select
      else
         call tensor_status_quit("ERROR(tensor_read_simple): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(tensor_read_simple): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(tensor_read_simple): could not close the file",errc)
      endif
   end function tensor_read_simple


end module tensor_IO_module
