module tensor_IO_module
   use get_idx_mod
   use tensor_parameters_module
   use tensor_counters_module
   use tensor_error_handler
   use tensor_type_def_module
   use tensor_allocator_module
   use tensor_mpi_operations_module, only: tensor_get_rank
   use tensor_pdm_operations_advanced_module

   public :: tensor_write
   public :: tensor_read
   public :: tensor_delete_file
   private

   contains

   function tensor_write(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer                  :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = tensor_write_simple(T)
         else
            errc = 0
         endif
      case(TT_TILED,TT_TILED_REPL)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         !if( me == 0 )then
         !   errc = tensor_write_simple(T)
         !else
         !   errc = 0
         !endif
      case(TT_TILED_DIST)
         !errc = tensor_write_mpi(T)
      end select
   end function tensor_write
   function tensor_read(T) result(errc)
      implicit none
      type(tensor)   :: T
      integer        :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED)
         errc = tensor_read_simple(T)
      case(TT_TILED,TT_TILED_REPL)
         errc = tensor_read_tiled(T)
      case(TT_TILED_DIST)
         !errc = tensor_read_mpi(T)
      end select
   end function tensor_read

   function tensor_read_file_header(T,U) result(errc)
      implicit none
      integer, intent(out) :: U
      type(tensor), intent(inout) :: T
      integer      :: errc

      integer(kind=tensor_long_int) :: mode
      integer(kind=tensor_long_int), pointer :: dims(:)
      integer :: i

      U = 773

      open(unit=U,file=tensor_get_filename(T),access="stream",status="old",action="read",form="unformatted",iostat=errc)

      if( errc == 0 )then
         read(U,iostat=errc) T%label
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         read(U,iostat=errc) mode
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): reading the tensor label failed",errc)
      endif

      if(mode /= T%get_mode())then
         call tensor_status_quit("ERROR(tensor_read_file_header): read mode does not agree with the tensor mode",4884)
      endif

      call tensor_alloc_mem(dims,mode)

      if( errc == 0 )then
         read(U,iostat=errc) dims
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): writing the mode did not succeed",errc)
      endif

      do i = 1, mode
         if(dims(i) /= tensor_get_dims_idx(T,i)) then
         call tensor_status_quit("ERROR(tensor_read_file_header): read dims do not agree with the tensor dims",4884)
         endif
      enddo

      call tensor_free_mem(dims)
   end function tensor_read_file_header

   function tensor_write_file_header(T,U) result(errc)
      implicit none
      integer, intent(out) :: U
      type(tensor), intent(in) :: T
      integer      :: errc

      integer(kind=tensor_long_int) :: mode, dims(tensor_get_mode(T))

      U = 773

      ! Convert integers to 64bit integers
      mode = tensor_get_mode(T)
      dims = tensor_get_dims(T)

      open(unit=U,file=tensor_get_filename(T),access="stream",status="replace",action="write",form="unformatted",iostat=errc)

      if( errc == 0 )then
         write(U,iostat=errc) T%label
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         write(U,iostat=errc) mode
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): writing the tensor label failed",errc)
      endif

      if( errc == 0 )then
         write(U,iostat=errc) dims
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): writing the mode did not succeed",errc)
      endif

   end function tensor_write_file_header

   function tensor_write_simple(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer      :: errc

      integer :: U

      errc = tensor_write_file_header(T,U)

      if( errc == 0 )then
         select case(T%itype)
         case( TT_DENSE, TT_REPLICATED)
            write(U,iostat=errc) T%elm1
         case default
            call tensor_status_quit("ERROR(tensor_write_simple): unknown tensor type for writing",errc)
         end select
      else
         call tensor_status_quit("ERROR(tensor_write_simple): writing the header did not succeed",errc)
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

   function tensor_read_simple(T) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: i

      integer(kind=tensor_long_int) :: mode
      integer(kind=tensor_long_int), pointer :: dims(:)

      errc = tensor_read_file_header(T,U)

      if( errc == 0 )then
         select case(T%itype)
         case( TT_DENSE, TT_REPLICATED)
            read(U,iostat=errc) T%elm1
         case default
            call tensor_status_quit("ERROR(tensor_read_simple): wrong tensor type for writing",errc)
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

   function tensor_write_tiled(T) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)

      errc = tensor_write_file_header(T,U)

      if( errc == 0 )then
         select case(T%itype)
         case( TT_TILED, TT_TILED_REPL)
            ! calculate the number of batches to read
            nfullbtch = T%dims(1)/T%tdim(1) 
            fullbtch  = T%tdim(1)

            nmodbtch  = 0
            modbtch   = fullbtch
            if(mod(T%dims(1),T%tdim(1)) > 0)then
               nmodbtch = 1
               modbtch  = mod(T%dims(1),T%tdim(1))
            endif

            nrepbatch = nfullbtch + nmodbtch
            nbatch    = nrepbatch

            !take account for the other (non-consecutive) dimensions
            if( T%mode > 1) nbatch = nbatch * product(T%dims(2:T%mode))

            !ielm = 1
            do ibatch = 1, nbatch
               ! calculate the global index of the first element of the batch to read
               ielm = 1 + ((ibatch-1) / nrepbatch) * ( nfullbtch * fullbtch + nmodbtch * modbtch ) &
                  &+ mod(ibatch-1,nrepbatch) * fullbtch

               ! calculate the tile index and the index within the tile to read the batch
               call get_midx(ielm,melm,T%dims,T%mode)
               do i = 1, T%mode
                  mtle(i) =     (melm(i) - 1) / T%tdim(i)  + 1
                  itle(i) = mod( melm(i) - 1  , T%tdim(i)) + 1
               enddo
               tile = get_cidx(mtle,T%ntpm,T%mode) 
               b    = get_cidx(itle,T%ti(tile)%d,T%mode)

               ! calculate the indices of the consecutive stretches that can be read from a file
               if(mod(ibatch,nrepbatch) == 0)then
                  nelm = modbtch
               else
                  nelm = fullbtch
               endif

               ! get the last element of the batch
               e = b + nelm - 1

               ! write
               write(U,iostat=errc) T%ti(tile)%t(b:e)

            enddo

            if (ielm + nelm - 1 /= T%nelms)then
               call tensor_status_quit("ERROR(tensor_write_tiled): did not read all elements",4848)
            endif

         case default
            call tensor_status_quit("ERROR(tensor_write_tiled): wrong tensor type for writing",errc)
         end select
      else
         call tensor_status_quit("ERROR(tensor_write_tiled): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(tensor_write_tiled): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(tensor_write_tiled): could not close the file",errc)
      endif
   end function tensor_write_tiled

   function tensor_read_tiled(T) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)

      errc = tensor_read_file_header(T,U)

      if( errc == 0 )then
         select case(T%itype)
         case( TT_TILED, TT_TILED_REPL)
            ! calculate the number of batches to read
            nfullbtch = T%dims(1)/T%tdim(1) 
            fullbtch  = T%tdim(1)

            nmodbtch  = 0
            modbtch   = fullbtch
            if(mod(T%dims(1),T%tdim(1)) > 0)then
               nmodbtch = 1
               modbtch  = mod(T%dims(1),T%tdim(1))
            endif

            nrepbatch = nfullbtch + nmodbtch
            nbatch    = nrepbatch

            !take account for the other (non-consecutive) dimensions
            if( T%mode > 1) nbatch = nbatch * product(T%dims(2:T%mode))

            !ielm = 1
            do ibatch = 1, nbatch
               ! calculate the global index of the first element of the batch to read
               ielm = 1 + ((ibatch-1) / nrepbatch) * ( nfullbtch * fullbtch + nmodbtch * modbtch ) &
                  &+ mod(ibatch-1,nrepbatch) * fullbtch

               ! calculate the tile index and the index within the tile to read the batch
               call get_midx(ielm,melm,T%dims,T%mode)
               do i = 1, T%mode
                  mtle(i) =     (melm(i) - 1) / T%tdim(i)  + 1
                  itle(i) = mod( melm(i) - 1  , T%tdim(i)) + 1
               enddo
               tile = get_cidx(mtle,T%ntpm,T%mode) 
               b    = get_cidx(itle,T%ti(tile)%d,T%mode)

               ! calculate the indices of the consecutive stretches that can be read from a file
               if(mod(ibatch,nrepbatch) == 0)then
                  nelm = modbtch
               else
                  nelm = fullbtch
               endif

               ! get the last element of the batch
               e = b + nelm - 1

               ! read
               read(U,iostat=errc) T%ti(tile)%t(b:e)

               !ielm = ielm + nelm
            enddo

            if (ielm + nelm - 1 /= T%nelms)then
               call tensor_status_quit("ERROR(tensor_read_tiled): did not read all elements",4848)
            endif

         case default
            call tensor_status_quit("ERROR(tensor_read_tiled): wrong tensor type for writing",errc)
         end select
      else
         call tensor_status_quit("ERROR(tensor_read_tiled): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(tensor_read_tiled): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(tensor_read_tiled): could not close the file",errc)
      endif
   end function tensor_read_tiled

   function tensor_delete_file(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer      :: errc

      integer :: U

      U = 666
      errc = 0

      open(unit=U,file=tensor_get_filename(T),access="stream",status="old",action="read",form="unformatted",iostat=errc)
      if (errc == 0) close(U, status='delete',iostat=errc)

   end function tensor_delete_file

end module tensor_IO_module
