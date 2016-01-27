module tensor_IO_module
   use tensor_mpi_binding_module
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

   function tensor_write(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      integer                  :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = tensor_write_simple(T,fname=fname,label=label)
         else
            errc = 0
         endif
      case(TT_TILED,TT_TILED_REPL)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = tensor_write_tiled(T,fname=fname,label=label)
         else
            errc = 0
         endif
      case(TT_TILED_DIST)
         !errc = tensor_write_mpi(T)
      end select
   end function tensor_write
   function tensor_read(T,fname,label) result(errc)
      implicit none
      type(tensor)   :: T
      character*(*), intent(in), optional :: fname, label
      integer        :: errc

      integer :: me

      call tensor_get_rank(me)


      select case (T%itype)
      case(TT_DENSE,TT_REPLICATED)
         errc = tensor_read_simple(T,fname=fname,label=label)
      case(TT_TILED,TT_TILED_REPL)
         errc = tensor_read_tiled(T,fname=fname,label=label)
      case(TT_TILED_DIST)
         !errc = tensor_read_mpi(T)
      end select
   end function tensor_read

   function tensor_read_file_header(T,U,fname,label,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      type(tensor), intent(inout)                :: T
      character*(*), intent(in), optional        :: fname, label
      integer, intent(out), optional             :: offset
      logical, intent(in), optional              :: mpi
      integer(kind=tensor_mpi_kind)              :: errc

      integer(kind=tensor_long_int) :: mode, offs
      integer(kind=tensor_long_int), pointer :: dims(:)
      integer :: i
      character(tensor_name_length) :: fn
      logical :: mpi_m
#ifdef VAR_MPI
      integer(kind=MPI_offset_kind) :: disp
      disp = 0
#endif
      U    = 773
      offs = 0

      mpi_m = .false.
      if(present(mpi))mpi_m = mpi



      if( present(fname) .and. present(label) )then
         call tensor_status_quit("ERROR(tensor_read_file_header): either label or fname, but not both",4884)
      endif


      if(present(fname))then
         fn = trim(fname)
      else if(present(label))then
         fn = label_get_filename(label)
      else
         fn = tensor_get_filename(T)
      endif

      if(mpi_m)then
#ifdef VAR_MPI
         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_rdonly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(tensor_read_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(tensor_read_file_header): setting the file view failed (MPI)",errc)
#endif
      else
         open(unit=U,file=trim(fn),access="stream",status="old",action="read",form="unformatted",iostat=errc)
      endif

      if( errc == 0 )then

         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_read_all(U,T%label,int(tensor_name_length,kind=tensor_mpi_kind),MPI_Character,MPI_STATUS_IGNORE,errc)
#endif
         else
            read(U,iostat=errc) T%label
         endif
         ! Add offset information
         offs = offs + storage_size(T%label)/8
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_read_all(U,mode,int(1,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            read(U,iostat=errc) mode
         endif
         ! Add offset information
         offs = offs + storage_size(mode)/8
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): reading the tensor label failed",errc)
      endif

      if(mode /= T%get_mode())then
         call tensor_status_quit("ERROR(tensor_read_file_header): read mode does not agree with the tensor mode",4884)
      endif

      call tensor_alloc_mem(dims,mode)

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_read_all(U,dims,int(mode,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            read(U,iostat=errc) dims
         endif
         ! Add offset information
         offs = offs + storage_size(dims)/8
      else
         call tensor_status_quit("ERROR(tensor_read_file_header): writing the mode did not succeed",errc)
      endif


      ! check the individual dimensions
      do i = 1, mode
         if(dims(i) /= tensor_get_dims_idx(T,i)) then
            call tensor_status_quit("ERROR(tensor_read_file_header): read dims do not agree with the tensor dims",4884)
         endif
      enddo

      call tensor_free_mem(dims)

      if(present(offset)) offset = offs
   end function tensor_read_file_header

   function tensor_write_file_header(T,U,fname,label,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      type(tensor), intent(in)                   :: T
      character*(*), intent(in), optional        :: fname, label
      integer, intent(out), optional             :: offset
      logical, intent(in), optional              :: mpi
      integer(kind=tensor_mpi_kind)              :: errc

      integer(kind=tensor_long_int) :: offs
      integer(kind=tensor_long_int) :: mode, dims(tensor_get_mode(T))
      integer :: i
      character(tensor_name_length) :: fn
      logical :: mpi_m
#ifdef VAR_MPI
      integer(kind=MPI_offset_kind) :: disp
      disp = 0
#endif
      U    = 773
      offs = 0

      mpi_m = .false.
      if(present(mpi))mpi_m = mpi

      U    = 773
      offs = 0

      ! Convert integers to 64bit integers
      mode = tensor_get_mode(T)
      dims = tensor_get_dims(T)

      if( present(fname) .and. present(label) )then
         call tensor_status_quit("ERROR(tensor_read_file_header): either label or fname, but not both",4884)
      endif

      if(present(fname))then
         fn = trim(fname)
      else if(present(label))then
         fn = label_get_filename(label)
      else
         fn = tensor_get_filename(T)
      endif

      if(mpi_m)then
#ifdef VAR_MPI
         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_wronly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(tensor_write_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(tensor_write_file_header): setting the file view failed (MPI)",errc)
#endif
      else
         open(unit=U,file=trim(fn),access="stream",status="replace",action="write",form="unformatted",iostat=errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_write(U,T%label,int(tensor_name_length,kind=tensor_mpi_kind),MPI_Character,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) T%label
         endif
         ! Add offset information
         offs = offs + storage_size(T%label)/8
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_write(U,mode,int(1,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) mode
         endif
         ! Add offset information
         offs = offs + storage_size(mode)/8
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): writing the tensor label failed",errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            call MPI_File_read_all(U,dims,int(mode,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) dims
         endif
         ! Add offset information
         offs = offs + storage_size(dims)/8
      else
         call tensor_status_quit("ERROR(tensor_write_file_header): writing the mode did not succeed",errc)
      endif

      if(present(offset)) offset = offs
   end function tensor_write_file_header

   function tensor_write_simple(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      integer      :: errc

      integer :: U

      errc = tensor_write_file_header(T,U,fname=fname,label=label)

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

   function tensor_read_simple(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      character*(*), intent(in), optional :: fname, label
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: i

      integer(kind=tensor_long_int) :: mode
      integer(kind=tensor_long_int), pointer :: dims(:)

      errc = tensor_read_file_header(T,U,fname=fname,label=label)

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

   function tensor_write_tiled(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)

      errc = tensor_write_file_header(T,U,fname=fname,label=label)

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

   function tensor_read_tiled(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      character*(*), intent(in), optional :: fname, label
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)

      errc = tensor_read_file_header(T,U,fname=fname,label=label)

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

   function tensor_read_tiled_mpi(T,fname,label) result(errc)
      implicit none
      type(tensor), intent(inout) :: T
      character*(*), intent(in), optional :: fname, label
      integer      :: errc

      integer :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode), offset

      errc = tensor_read_file_header(T,U,fname=fname,label=label,offset=offset,mpi=.true.)
      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(tensor_read_tiled_mpi): writing header did not succeed",errc)
      endif

      print *,"header done"
      stop 0

!#ifdef VAR_MPI
!      !open in read only mode
!      call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_RDONLY,&
!         & MPI_INFO_NULL,infile,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err1',-1)
!      disp=0
!      call MPI_File_set_view(infile, disp, MPI_INTEGER,MPI_INTEGER8,&
!         & "native", MPI_INFO_NULL,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err2',-1)
!      call MPI_File_read_all(infile,dims,2,MPI_INTEGER8,MPI_STATUS_IGNORE,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err3',-1)
!      call MPI_File_close(infile,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err4',-1)
!
!      IF(dims(1).NE.A%nrow .AND. dims(2).NE.A%ncol)THEN
!         print*,'Dimensions read from disk=',dims
!         print*,'Dimensions expected=      ',A%nrow,A%ncol
!         call lsquit('dim mismatch in mat_scalapack_read_single_mat_from_disk_aux',-1)
!      ENDIF
!
!      !Step 2 create the darray that will read in the data
!
!      pdims(1) = SLGrid%nprow
!      pdims(2) = SLGrid%npcol
!      dimsMPI = [A%nrow,A%ncol]
!      distribs = [MPI_DISTRIBUTE_CYCLIC, MPI_DISTRIBUTE_CYCLIC]
!      dargs = [BLOCK_SIZE,BLOCK_SIZE]
!      call MPI_Type_create_darray(scalapack_nodtot,scalapack_mynum,2,dimsMPI,&
!         & distribs,dargs,pdims, MPI_ORDER_FORTRAN, MPI_DOUBLE_PRECISION, &
!         & darray2, ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err5',-1)
!      call MPI_Type_commit(darray2,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err6',-1)
!      call MPI_Type_size(darray2, locsize, ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err7',-1)
!      nelements = locsize/8
!      call MPI_Type_get_extent(darray2, lb, locextent, ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err8',-1)
!
!      !Step 3 readin the data (READONLY MODE) 
!      call MPI_File_open(scalapack_comm,trim(filename),MPI_MODE_RDONLY,&
!         & MPI_INFO_NULL, infile, ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err9',-1)
!      disp = 16
!      call MPI_File_set_view(infile,disp,MPI_DOUBLE_PRECISION,darray2,"native",&
!         & MPI_INFO_NULL,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err10',-1)
!      A%p = 0.0E0_realk
!      call MPI_File_read_all(infile, A%p,nelements,MPI_DOUBLE_PRECISION,&
!         & MPI_STATUS_IGNORE,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err11',-1)
!      call MPI_File_close(infile,ierr)
!      IF(ierr.NE.0)call lsquit('mat_scalapack_read_single_mat_from_disk_aux err12',-1)
!
!
!
!      if( errc == 0 )then
!         select case(T%itype)
!         case( TT_TILED, TT_TILED_REPL)
!            ! calculate the number of batches to read
!            nfullbtch = T%dims(1)/T%tdim(1) 
!            fullbtch  = T%tdim(1)
!
!            nmodbtch  = 0
!            modbtch   = fullbtch
!            if(mod(T%dims(1),T%tdim(1)) > 0)then
!               nmodbtch = 1
!               modbtch  = mod(T%dims(1),T%tdim(1))
!            endif
!
!            nrepbatch = nfullbtch + nmodbtch
!            nbatch    = nrepbatch
!
!            !take account for the other (non-consecutive) dimensions
!            if( T%mode > 1) nbatch = nbatch * product(T%dims(2:T%mode))
!
!            !ielm = 1
!            do ibatch = 1, nbatch
!               ! calculate the global index of the first element of the batch to read
!               ielm = 1 + ((ibatch-1) / nrepbatch) * ( nfullbtch * fullbtch + nmodbtch * modbtch ) &
!                  &+ mod(ibatch-1,nrepbatch) * fullbtch
!
!               ! calculate the tile index and the index within the tile to read the batch
!               call get_midx(ielm,melm,T%dims,T%mode)
!               do i = 1, T%mode
!                  mtle(i) =     (melm(i) - 1) / T%tdim(i)  + 1
!                  itle(i) = mod( melm(i) - 1  , T%tdim(i)) + 1
!               enddo
!               tile = get_cidx(mtle,T%ntpm,T%mode) 
!               b    = get_cidx(itle,T%ti(tile)%d,T%mode)
!
!               ! calculate the indices of the consecutive stretches that can be read from a file
!               if(mod(ibatch,nrepbatch) == 0)then
!                  nelm = modbtch
!               else
!                  nelm = fullbtch
!               endif
!
!               ! get the last element of the batch
!               e = b + nelm - 1
!
!               ! read
!               read(U,iostat=errc) T%ti(tile)%t(b:e)
!
!               !ielm = ielm + nelm
!            enddo
!
!            if (ielm + nelm - 1 /= T%nelms)then
!               call tensor_status_quit("ERROR(tensor_read_tiled): did not read all elements",4848)
!            endif
!
!         case default
!            call tensor_status_quit("ERROR(tensor_read_tiled): wrong tensor type for writing",errc)
!         end select
!      else
!         call tensor_status_quit("ERROR(tensor_read_tiled): writing the mode did not succeed",errc)
!      endif
!
!      if( errc == 0 )then
!         close(unit=U,iostat=errc)
!      else
!         call tensor_status_quit("ERROR(tensor_read_tiled): writing data did not succeed",errc)
!      endif
!
!      if( errc /= 0 )then
!         call tensor_status_quit("ERROR(tensor_read_tiled): could not close the file",errc)
!      endif
!#endif
   end function tensor_read_tiled_mpi


end module tensor_IO_module
