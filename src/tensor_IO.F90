!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     January, 2016
! File:     This file contains all the routines necessary for tensor IO, for 
!           both local and parallel distributed tensors 
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module tensor_IO_module
   use tensor_mpi_binding_module
   use get_idx_mod
   use tensor_parameters_module
   use tensor_counters_module
   use tensor_error_handler
   use tensor_type_def_module
   use tensor_allocator_module
   use tensor_mpi_operations_module, only: tensor_get_rank, tensor_buffer, tensor_buffer_finalize
   use tensor_pdm_operations_simple_module
   use tensor_pdm_operations_advanced_module
   use tensor_pdm_jobs_module
   use tensor_WorkingType_module

   public :: tensor_write
   public :: tensor_read
   public :: tensor_delete_file
   public :: tensor_Ext_Fhandle
   public :: tensor_Ext_Fhandle_free
   public :: tensor_Ext_Fhandle_init
#ifdef VAR_MPI
   public :: TiledTensor_read_mpi
   public :: TiledTensor_write_mpi
#endif
   private

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: file handle structure tensor_Ext_Fhandle used for handling files not
   !        produced by the tensor library.
   type tensor_Ext_Fhandle
      logical                       :: i = .false. ! initialized
      character(tensor_name_length) :: fname       ! file name
      character(tensor_name_length) :: label       ! label for the tensor
      integer(kind=tensor_long_int) :: offs        ! offset in the file
      contains
      procedure :: init => tensor_Ext_Fhandle_init ! initialize
      procedure :: free => tensor_Ext_Fhandle_free ! free

   end type tensor_Ext_Fhandle

   contains

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Initalize the external file handle structure tensor_Ext_Fhandle
   !Input :
   !       - ext_name: external file name (including extension)
   !       - offset:   number of elements in front of the actual tensor data to
   !                   read
   !       - label :   a label for the tensor to use for an internal file name
   !Output :
   !       - fh:   file handle
   subroutine tensor_Ext_Fhandle_init(fh,ext_name,offset,label)
      implicit none
      class(tensor_Ext_Fhandle), intent(inout) :: fh
      character*(*), intent(in) :: ext_name
      integer,intent(in)        :: offset
      character*(*), intent(in), optional :: label

      logical :: exists
      integer :: errc


      if(fh%i)then
         call tensor_status_quit("ERROR(tensor_Ext_Fhandle_init): file handle already initialized",7353)
      endif

      inquire(file=ext_name,exist=exists,iostat=errc)
      if( errc /= 0) call tensor_status_quit("ERROR(tensor_Ext_Fhandle_init): inquiry error",errc)

      if( exists )then
         ! Set the external file name
         write(fh%fname,*) trim(ext_name)
         fh%fname = adjustl(fh%fname)
      else 
         call tensor_status_quit("ERROR(tensor_Ext_Fhandle_init): the file does not exist",7353)
      endif

      ! Set the label for the tensor
      if(present(label))then
         write(fh%label,*) trim(label)
      else
         write(fh%label,*) trim(fh%fname)
      endif
      fh%label = adjustl(fh%label)

      ! CHeck and set the offset
      if(offset<0)then
         call tensor_status_quit("ERROR(tensor_Ext_Fhandle_init): a negative offset is not supported",7353)
      endif
      fh%offs  = offset

      ! Set initialized
      fh%i     = .true.
   end subroutine tensor_Ext_Fhandle_init

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Free the external file handle structure tensor_Ext_Fhandle
   !Output :
   !       - fh:   file handle
   subroutine tensor_Ext_Fhandle_free(fh)
      implicit none
      class(tensor_Ext_Fhandle), intent(inout) :: fh

      if(.not.fh%i)then
         call tensor_status_quit("ERROR(tensor_Ext_Fhandle_free): file handle not initialized",7353)
      endif

      write(fh%fname,*) ""
      fh%fname = adjustl(fh%fname)

      fh%offs  = -1

      fh%i     = .false.
   end subroutine tensor_Ext_Fhandle_free

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Delete the file associated with a tensor (label)
   !Input :
   !       - T:    the tensor
   !Output :
   !       - errc: error code
   function tensor_delete_file(T) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      integer      :: errc

      errc = fname_delete_file(tensor_get_filename(T))

   end function tensor_delete_file

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Delete a file
   !Input :
   !       - fname: the file name
   !Output :
   !       - errc:  error code
   function fname_delete_file(fname) result(errc)
      implicit none
      character(tensor_name_length), intent(in) :: fname
      integer      :: errc

      integer(kind=tensor_mpi_kind) :: U

      U = 666
      errc = 0

      !open and close delete it immediately
      open(unit=U,file=fname,access="stream",status="old",action="read",form="unformatted",iostat=errc)
      if (errc == 0) close(U, status='delete',iostat=errc)

   end function fname_delete_file

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Dump the data of a tensor to a file
   !Input :
   !       - T:        The tensor
   !       - fname:    use fname as the file name instead of the tensor label
   !       - label:    use label instead of the tensor label
   !       - ext_file: an external file handle
   !Output :
   !       - errc:     error code
   function tensor_write(T,fname,label,ext_file) result(errc)
      implicit none
      type(tensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer                  :: errc
      errc = BasicTensor_write(T%p,fname=fname,label=label,ext_file=ext_file)
   end function tensor_write

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   February, 2016
   !Intent: Dump the data of a BasicTensor to a file
   !Input :
   !       - T:        The BasicTensor
   !       - fname:    use fname as the file name instead of the tensor label
   !       - label:    use label instead of the tensor label
   !       - ext_file: an external file handle
   !Output :
   !       - errc:     error code
   function BasicTensor_write(T,fname,label,ext_file) result(errc)
      implicit none
      class(BasicTensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer                  :: errc

      integer(kind=tensor_mpi_kind) :: me

      call tensor_get_rank(me)

      select type (T)
      class is(DenseTensor)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = DenseTensor_write(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
      type is(TiledTensor)
         if( me == 0 )then
            errc = TiledTensor_write(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
#ifdef VAR_MPI
      type is(TiledReplicatedTensor)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = TiledTensor_write(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
      type is(TiledDistributedTensor)
         errc = TiledTensor_write_mpi(T,fname=fname,label=label,ext_file=ext_file)
#endif
      class default
         errc = 128
      end select
   end function BasicTensor_write

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Read the data of a tensor from a file
   !Input :
   !       - fname:    use fname as the file name instead of the tensor label
   !       - label:    use label instead of the tensor label
   !       - ext_file: an external file handle
   !Output :
   !       - T:        The tensor
   !       - errc:     error code
   function tensor_read(T,fname,label,ext_file) result(errc)
      implicit none
      type(tensor)   :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer        :: errc
      errc = BasicTensor_read(T%p,fname=fname,label=label,ext_file=ext_file)
   end function tensor_read
   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: Read the data of a tensor from a file
   !Input :
   !       - fname:    use fname as the file name instead of the tensor label
   !       - label:    use label instead of the tensor label
   !       - ext_file: an external file handle
   !Output :
   !       - T:        The BasicTensor
   !       - errc:     error code
   function BasicTensor_read(T,fname,label,ext_file) result(errc)
      implicit none
      class(BasicTensor)   :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer        :: errc

      integer(kind=tensor_mpi_kind) :: me

      call tensor_get_rank(me)

      select type (T)
      class is(DenseTensor)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = DenseTensor_read(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
      type is(TiledTensor)
         if( me == 0 )then
            errc = TiledTensor_read(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
#ifdef VAR_MPI
      type is(TiledReplicatedTensor)
         !TODO: make a special case for the replicated types to take advantage of MPI IO
         if( me == 0 )then
            errc = TiledTensor_read(T,fname=fname,label=label,ext_file=ext_file)
         else
            errc = 0
         endif
      type is(TiledDistributedTensor)
         errc = TiledTensor_read_mpi(T,fname=fname,label=label,ext_file=ext_file)
#endif
      class default
         errc = 128
      end select
   end function BasicTensor_read

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: open a file and skip the header of an external file according 
   !        to offset such that reading can commence at the desired position
   !Input :
   !       - F:      an external file handle
   !       - offset: the offset to skip at the beginning of the file
   !       - mpi:    use MPI-IO
   !Output :
   !       - U:      the file Unit/MPI file handle
   !       - errc:   error code
   function external_read_file_header(F,U,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      type(tensor_Ext_Fhandle), intent(in)       :: F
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
#else 
      integer :: disp
#endif

      character, pointer :: b(:)

      U    = 773
      offs = F%offs
      disp = offs

      call tensor_alloc_mem(b,offs)

      if(.not.F%i) then
         call tensor_status_quit("ERROR(external_read_file_header): file handle is not initiallized",7353)
      endif

      mpi_m = .false.
      if(present(mpi))mpi_m = mpi

      fn = trim(F%fname)

      if(mpi_m)then
#ifdef VAR_MPI
         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_rdonly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(external_read_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(external_read_file_header): setting the file view failed (MPI)",errc)
#endif
      else
         open(unit=U,file=trim(fn),access="stream",status="old",action="read",form="unformatted",iostat=errc)
         read(U,iostat=errc) b
      endif

      if(present(offset)) offset = offs

      call tensor_free_mem(b)

   end function external_read_file_header

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: open a file and read the header of a file produced by the tensor library
   !Input :
   !       - fname:  file name to use instead of the tensor label
   !       - label:  label to use instead of the tensor label
   !       - offset: the offset to skip at the beginning of the file
   !       - mpi:    use MPI-IO
   !Output :
   !       - T:      the tensor
   !       - U:      the file Unit/MPI file handle
   !       - errc:   error code
   function SweetTensor_read_file_header(T,U,fname,label,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      class(SweetTensor), intent(inout)          :: T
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
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): either label or fname, but not both",4884)
      endif


      if(present(fname))then
         fn = trim(fname)
      else if(present(label))then
         fn = label_get_filename(label)
      else
         fn = label_get_filename(BasicTensor_get_label(T))
      endif

      if(mpi_m)then
#ifdef VAR_MPI
         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_rdonly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(SweetTensor_read_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(SweetTensor_read_file_header): setting the file view failed (MPI)",errc)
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
         offs = offs + len(T%label)
      else
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): the file could not be openend",errc)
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
         offs = offs + 8
      else
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): reading the tensor label failed",errc)
      endif

      if(mode /= T%mode)then
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): read mode does not agree with the tensor mode",4884)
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
         offs = offs + mode*8
      else
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): writing the mode did not succeed",errc)
      endif


      ! check the individual dimensions
      do i = 1, mode
         if(dims(i) /= T%dims(i)) then
            call tensor_status_quit("ERROR(SweetTensor_read_file_header): read dims do not agree with the tensor dims",4884)
         endif
      enddo

      call tensor_free_mem(dims)

      if(present(offset)) offset = offs
   end function SweetTensor_read_file_header

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: open an existing external file and skip the header of an external file according 
   !        to offset such that writing can commence at the desired position
   !Input :
   !       - F:      an external file handle
   !       - offset: the offset to skip at the beginning of the file
   !       - mpi:    use MPI-IO
   !Output :
   !       - U:      the file Unit/MPI file handle
   !       - errc:   error code
   function external_write_file_header(F,U,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      type(tensor_Ext_Fhandle), intent(in)       :: F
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
#else 
      integer :: disp
#endif
      U    = 773
      offs = F%offs
      disp = offs

      mpi_m = .false.
      if(present(mpi))mpi_m = mpi

      if(.not.F%i) then
         call tensor_status_quit("ERROR(external_write_file_header): file handle is not initiallized",7353)
      endif

      fn = trim(F%fname)

      if(mpi_m)then
#ifdef VAR_MPI
         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_wronly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(external_write_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(external_write_file_header): setting the file view failed (MPI)",errc)
#endif
      else
         open(unit=U,file=trim(fn),position="append",access="stream",status="old",action="write",form="unformatted",iostat=errc)
      endif

      if(present(offset)) offset = offs
   end function external_write_file_header

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: produce a file and write the header of a .tns file
   !Input :
   !       - T:      the tensor
   !       - fname:  file name to use instead of the tensor label
   !       - label:  label to use instead of the tensor label
   !       - offset: the offset to skip at the beginning of the file
   !       - mpi:    use MPI-IO
   !Output :
   !       - U:      the file Unit/MPI file handle
   !       - errc:   error code
   function SweetTensor_write_file_header(T,U,fname,label,offset,mpi) result(errc)
      implicit none
      integer(kind=tensor_mpi_kind), intent(out) :: U
      class(SweetTensor), intent(in)             :: T
      character*(*), intent(in), optional        :: fname, label
      integer, intent(out), optional             :: offset
      logical, intent(in), optional              :: mpi
      integer(kind=tensor_mpi_kind)              :: errc

      integer(kind=tensor_long_int) :: offs
      integer(kind=tensor_long_int) :: mode, dims(T%mode)
      integer :: i
      character(tensor_name_length) :: fn, lab
      logical :: mpi_m, fn_exists, master
      integer(kind=tensor_mpi_kind) :: me
#ifdef VAR_MPI
      integer(kind=MPI_offset_kind) :: disp
      disp = 0
#endif
      call tensor_get_rank(me,master)

      U    = 773
      offs = 0

      mpi_m = .false.
      if(present(mpi))mpi_m = mpi

      ! Convert integers to 64bit integers
      mode = T%mode
      dims = T%dims

      if( present(fname) .and. present(label) )then
         call tensor_status_quit("ERROR(SweetTensor_read_file_header): either label or fname, but not both",4884)
      endif

      if(present(fname))then
         fn = trim(fname)
      else if(present(label))then
         fn = label_get_filename(label)
      else
         fn = label_get_filename(BasicTensor_get_label(T))
      endif

      if( len(trim(T%label)) == 0 )then
         lab = fn
      else
         lab = T%label
      endif

      if(mpi_m)then
#ifdef VAR_MPI
         !inquire(file=fn,exist=fn_exists)
         !if( master .and. fn_exists ) errc = fname_delete_file(fn)

         call MPI_File_open(tensor_work_comm,trim(fn),MPI_Mode_create+MPI_mode_wronly,mpi_info_null,U,errc)
         if(errc/=0)call tensor_status_quit("ERROR(SweetTensor_write_file_header): the file could not be openend (MPI)",errc)
         call MPI_File_set_view(U,disp,MPI_Integer8,mpi_integer8,"native", mpi_info_null,errc)
         if(errc/=0)call tensor_status_quit("ERROR(SweetTensor_write_file_header): setting the file view failed (MPI)",errc)
#endif
      else
         open(unit=U,file=trim(fn),access="stream",status="replace",action="write",form="unformatted",iostat=errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            if(master)call MPI_File_write(U,lab,int(tensor_name_length,kind=tensor_mpi_kind),&
               &MPI_Character,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) lab
         endif
         ! Add offset information
         offs = offs + len(T%label)
      else
         call tensor_status_quit("ERROR(SweetTensor_write_file_header): the file could not be openend",errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            if(master) call MPI_File_write(U,mode,int(1,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) mode
         endif
         ! Add offset information
         offs = offs + 8
      else
         call tensor_status_quit("ERROR(SweetTensor_write_file_header): writing the tensor label failed",errc)
      endif

      if( errc == 0 )then
         if( mpi_m )then
#ifdef VAR_MPI
            if(master) call MPI_File_write(U,dims,int(mode,kind=tensor_mpi_kind),MPI_Integer8,MPI_STATUS_IGNORE,errc)
#endif
         else
            write(U,iostat=errc) dims
         endif
         ! Add offset information
         offs = offs + mode*8
      else
         call tensor_status_quit("ERROR(SweetTensor_write_file_header): writing the mode did not succeed",errc)
      endif

      if(present(offset)) offset = offs
   end function SweetTensor_write_file_header

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: write a .tns file for a dense tensor
   !Input :
   !       - T:        the DenseTensor
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - errc:   error code
   function DenseTensor_write(T,fname,label,ext_file) result(errc)
      implicit none
      class(DenseTensor), intent(in)      :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer      :: errc
      integer(kind=tensor_long_int) :: i

      integer(kind=tensor_mpi_kind) :: U

      if(present(ext_file))then
         errc = external_write_file_header(ext_file,U)
      else
         errc = SweetTensor_write_file_header(T,U,fname=fname,label=label)
      endif

      if( errc == 0 )then
         do i = 1, T%nelms
            write(U,iostat=errc) T%p(i)
         enddo
      else
         call tensor_status_quit("ERROR(DenseTensor_write): writing the header did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(DenseTensor_write): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(DenseTensor_write): could not close the file",errc)
      endif
   end function DenseTensor_write

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: read a .tns file for a dense tensor
   !Input :
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - T:      the tensor
   !       - errc:   error code
   function DenseTensor_read(T,fname,label,ext_file) result(errc)
      implicit none
      class(DenseTensor), intent(inout)   :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer      :: errc

      integer(kind=tensor_mpi_kind) :: U
      integer :: stat
      
      integer(kind=tensor_long_int) :: i

      integer(kind=tensor_long_int) :: mode
      integer(kind=tensor_long_int), pointer :: dims(:)

      if(present(ext_file))then
         errc = external_read_file_header(ext_file,U)
      else
         errc = SweetTensor_read_file_header(T,U,fname=fname,label=label)
      endif

      if( errc == 0 )then
         do i = 1, T%nelms
            read(U,iostat=errc) T%p(i)
         enddo
      else
         call tensor_status_quit("ERROR(DenseTensor_read): reading the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(DenseTensor_read): reading data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(DenseTensor_read): could not close the file",errc)
      endif
   end function DenseTensor_read

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: write a .tns file for a tiled tensor
   !Input :
   !       - T:        the tensor
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - errc:   error code
   function TiledTensor_write(T,fname,label,ext_file) result(errc)
      implicit none
      class(TiledTensor), intent(in) :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer(kind=tensor_mpi_kind)      :: errc

      integer(kind=tensor_mpi_kind) :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)

      if(present(ext_file))then
         errc = external_write_file_header(ext_file,U)
      else
         errc = SweetTensor_write_file_header(T,U,fname=fname,label=label)
      endif

      if( errc == 0 )then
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
            do i=b,e
               write(U,iostat=errc) T%ti(tile)%t(i)
            enddo

         enddo

         if (ielm + nelm - 1 /= T%nelms)then
            call tensor_status_quit("ERROR(TiledTensor_write): did not read all elements",4848)
         endif

      else
         call tensor_status_quit("ERROR(TiledTensor_write): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(TiledTensor_write): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(TiledTensor_write): could not close the file",errc)
      endif
   end function TiledTensor_write

   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: read a .tns file for a tiled tensor
   !Input :
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - T:      the tensor
   !       - errc:   error code
   function TiledTensor_read(T,fname,label,ext_file) result(errc)
      implicit none
      class(TiledTensor), intent(inout)   :: T
      character*(*), intent(in), optional :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer(kind=tensor_mpi_kind)      :: errc

      integer(kind=tensor_mpi_kind) :: U
      integer :: stat
      
      integer :: tile,i
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)
      integer(tensor_mpi_kind) :: me

      call tensor_get_rank(me)

      if(present(ext_file))then
         errc = external_read_file_header(ext_file,U)
      else
         errc = SweetTensor_read_file_header(T,U,fname=fname,label=label)
      endif


      if( errc == 0 )then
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
            do i = b,e
               read(U,iostat=errc) T%ti(tile)%t(i)
            enddo
            print *,T%ti(tile)%t(b:e)

         enddo
         
         if (ielm + nelm - 1 /= T%nelms)then
            call tensor_status_quit("ERROR(TiledTensor_read): did not read all elements",4848)
         endif

      else
         call tensor_status_quit("ERROR(TiledTensor_read): writing the mode did not succeed",errc)
      endif

      if( errc == 0 )then
         close(unit=U,iostat=errc)
      else
         call tensor_status_quit("ERROR(TiledTensor_read): writing data did not succeed",errc)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(TiledTensor_read): could not close the file",errc)
      endif
   end function TiledTensor_read

#ifdef VAR_MPI
   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: write a .tns file for a tiled distributed tensor
   !Input :
   !       - T:        the tensor
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - errc:   error code
   function TiledTensor_write_mpi(T,fname,label,ext_file) result(errc)
      implicit none
      type(TiledDistributedTensor), intent(in) :: T
      character*(*), intent(in), optional            :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer(kind=tensor_mpi_kind)     :: errc

      integer(kind=tensor_mpi_kind) :: U
      integer :: stat

      real(tensor_dp), pointer      :: p(:)
      integer :: tile,i,j,k, maxl
      integer(kind=tensor_mpi_kind) :: tdim(T%mode), begs(T%mode), dims_mpi(T%mode)
      integer(kind=tensor_mpi_kind) :: tdim_mpi(T%mode), tidx(T%mode), ne
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)
      integer                                  :: offset_int
      integer(kind=tensor_mpi_kind)            :: me, mode_mpi, nn
      integer(kind=tensor_mpi_kind), parameter :: root = 0
      character(tensor_name_length)            :: trans
      logical :: master
      integer(kind=tensor_mpi_kind)            :: tile_type
      integer(kind=MPI_offset_kind) :: disp
      type(tensor_Ext_Fhandle) :: e_fh

      call tensor_get_rank(me,master)
      call tensor_get_size(nn)

      if(T%mpi%access_type==AT_Master.and.master)then
         call pdm_tensor_sync(JOB_TENSOR_WRITE_MPI,T)

         call tensor_buffer(present(fname),root=root,comm=tensor_work_comm)
         if(present(fname))then
            if(len(trim(fname))>tensor_name_length)then
               call tensor_status_quit("ERROR(TiledTensor_read_mpi): fname too long",errc)
            endif
            write(trans,*)trim(fname)
            call tensor_buffer(trans)
         endif
         call tensor_buffer(present(label))
         if(present(label))then
            if(len(trim(label))>tensor_name_length)then
               call tensor_status_quit("ERROR(TiledTensor_read_mpi): label too long",errc)
            endif
            write(trans,*)trim(label)
            call tensor_buffer(trans)
         endif
         call tensor_buffer(present(ext_file))
         if(present(ext_file))then
            call tensor_buffer(ext_file%label)
            call tensor_buffer(ext_file%fname)
            call tensor_buffer(ext_file%offs)
         endif
         call tensor_buffer_finalize()
      endif

      if( present(ext_file)) then
         errc = external_write_file_header(ext_file,U,offset=offset_int,mpi=.true.)
      else
         errc = SweetTensor_write_file_header(T,U,fname=fname,label=label,offset=offset_int,mpi=.true.)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(TiledTensor_read_mpi): reading header did not succeed",errc)
      endif

      ! TODO: WHEN CHANGING THE TILE DISTRIBUTION THIS ROUTINE CAN BE OPTIMIZED
      ! USING ONLY ONE MPI_FILE_READ_ALL CALL

      disp=offset_int

      mode_mpi = T%mode
      dims_mpi = T%dims
      tdim_mpi = T%tdim

      maxl = T%ntiles / nn
      if( mod(T%ntiles , nn) > 0 ) maxl = maxl + 1

      ! The nodes are synchronous throughout these loops, thus we have to be
      ! careful when we can call read and read_all
      do j = 1, maxl

         if( j <= T%nlti )then

            i  =  T%ti(j)%gt
            ne =  T%ti(j)%e
            p  => T%ti(j)%t

            ! Get sizes and beginnings of tiles to set the file view
            tdim = get_Tsize_m(i,int(T%dims),int(T%tdim),int(T%mode))
            call get_midx(i,tidx,T%ntpm,T%mode)
            do k = 1, T%mode; begs(k) = (tidx(k)-1) * tdim_mpi(k);  enddo

            call MPI_Type_create_subarray(mode_mpi,dims_mpi,tdim,begs,MPI_Order_Fortran,MPI_Double_precision,tile_type,errc)

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): creating MPI type did not succeed",errc)

            call MPI_Type_commit(tile_type,errc)

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): committing MPI type did not succeed",errc)

            ! Set the file view for the current local tile
            call MPI_File_set_view(U,disp,MPI_Double_precision,tile_type,"native",MPI_INFO_NULL,errc)
            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): view set failed",errc)

            ! Read the elements all nodes if (i<=ntiles/nnodes) only a few nodes otherwise
            !if( i <= T%ntiles / nn)then
            !   call MPI_File_write_all(U,p,ne,MPI_DOUBLE_PRECISION,MPI_STATUS_IGNORE,errc)
            !else
            call MPI_File_write(U,p,ne,MPI_DOUBLE_PRECISION,MPI_STATUS_IGNORE,errc)
            !endif

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): reading the tile failed",errc)

            call MPI_Type_free(tile_type,errc)

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): freeing MPI type did not succeed",errc)

         else

            ! Set a dummy file view
            call MPI_File_set_view(U,disp,MPI_Double_precision,MPI_Double_precision,"native",MPI_INFO_NULL,errc)
            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): dummy view set failed",errc)

         endif

      enddo

      call MPI_File_close(U,errc)
      if(errc /= 0 )call tensor_status_quit("ERROR(TiledTensor_read_mpi): closing the file did not succeed",errc)

   end function TiledTensor_write_mpi
#endif


#ifdef VAR_MPI
   !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
   !Date:   January, 2016
   !Intent: read a .tns file for a tiled distributed tensor
   !Input :
   !       - fname:    file name to use instead of the tensor label
   !       - label:    label to use instead of the tensor label
   !       - ext_file: external file handle
   !Output :
   !       - T:      the tensor
   !       - errc:   error code
   function TiledTensor_read_mpi(T,fname,label,ext_file) result(errc)
      implicit none
      class(TiledDistributedTensor), intent(inout)   :: T
      character*(*), intent(in), optional            :: fname, label
      type(tensor_Ext_Fhandle), intent(in), optional :: ext_file
      integer(kind=tensor_mpi_kind)                  :: errc

      integer(kind=tensor_mpi_kind) :: U
      integer :: stat

      real(tensor_dp), pointer      :: p(:)
      integer :: tile,i,j,k, maxl
      integer(kind=tensor_mpi_kind) :: tdim(T%mode), begs(T%mode), dims_mpi(T%mode)
      integer(kind=tensor_mpi_kind) :: tdim_mpi(T%mode), tidx(T%mode), ne
      integer(kind=tensor_long_int) :: ibatch,nbatch, ielm, nfullbtch, nmodbtch, nrepbatch,b,e,nelm,modbtch,fullbtch
      integer :: melm(T%mode), mtle(T%mode), itle(T%mode)
      integer :: offset_int
      integer(kind=tensor_mpi_kind)            :: me, mode_mpi, nn
      integer(kind=tensor_mpi_kind), parameter :: root = 0
      character(tensor_name_length)            :: trans
      logical :: master
      integer(kind=tensor_mpi_kind)            :: tile_type
      integer(kind=MPI_offset_kind) :: disp
      type(tensor_Ext_Fhandle) :: e_fh

      call tensor_get_rank(me,master)
      call tensor_get_size(nn)

      if(T%mpi%access_type==AT_Master.and.master)then
         call pdm_tensor_sync(JOB_TENSOR_READ_MPI,T)

         call tensor_buffer(present(fname),root=root,comm=tensor_work_comm)
         if(present(fname))then
            if(len(trim(fname))>tensor_name_length)then
               call tensor_status_quit("ERROR(TiledTensor_read_mpi): fname too long",errc)
            endif
            write(trans,*)trim(fname)
            call tensor_buffer(trans)
         endif
         call tensor_buffer(present(label))
         if(present(label))then
            if(len(trim(label))>tensor_name_length)then
               call tensor_status_quit("ERROR(TiledTensor_read_mpi): label too long",errc)
            endif
            write(trans,*)trim(label)
            call tensor_buffer(trans)
         endif
         call tensor_buffer(present(ext_file))
         if(present(ext_file))then
            call tensor_buffer(ext_file%label)
            call tensor_buffer(ext_file%fname)
            call tensor_buffer(ext_file%offs)
         endif
         call tensor_buffer_finalize()
      endif

      if( present(ext_file)) then
         errc = external_read_file_header(ext_file,U,offset=offset_int,mpi=.true.)
      else
         errc = SweetTensor_read_file_header(T,U,fname=fname,label=label,offset=offset_int,mpi=.true.)
      endif

      if( errc /= 0 )then
         call tensor_status_quit("ERROR(TiledTensor_read_mpi): reading header did not succeed",errc)
      endif

      ! TODO: WHEN CHANGING THE TILE DISTRIBUTION THIS ROUTINE CAN BE OPTIMIZED
      ! USING ONLY ONE MPI_FILE_READ_ALL CALL

      disp=offset_int

      mode_mpi = T%mode
      dims_mpi = T%dims
      tdim_mpi = T%tdim

      maxl = T%ntiles / nn
      if( mod(T%ntiles , nn) > 0 ) maxl = maxl + 1

      ! The nodes are synchronous throughout these loops, thus we have to be
      ! careful when we can call read and read_all
      do j = 1, maxl

         if( j <= T%nlti )then

            i  =  T%ti(j)%gt
            ne =  T%ti(j)%e
            p  => T%ti(j)%t

            ! Get sizes and beginnings of tiles to set the file view
            tdim = get_Tsize_m(i,int(T%dims),int(T%tdim),int(T%mode))
            call get_midx(i,tidx,T%ntpm,T%mode)
            do k = 1, T%mode; begs(k) = (tidx(k)-1) * tdim_mpi(k);  enddo

            call MPI_Type_create_subarray(mode_mpi,dims_mpi,tdim,begs,MPI_Order_Fortran,MPI_Double_precision,tile_type,errc)

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): creating MPI type did not succeed",errc)

            call MPI_Type_commit(tile_type,errc)

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): committing MPI type did not succeed",errc)

            ! Set the file view for the current local tile
            call MPI_File_set_view(U,disp,MPI_Double_precision,tile_type,"native",MPI_INFO_NULL,errc)
            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): view set failed",errc)
            !call MPI_Type_size(tile_type(i), locsize, errc)

            ! Read the elements all nodes if (i<=ntiles/nnodes) only a few nodes otherwise
            !if( i <= T%ntiles / nn)then
            !   call MPI_File_read_all(U,p,ne,MPI_DOUBLE_PRECISION,MPI_STATUS_IGNORE,errc)
            !else
            call MPI_File_read(U,p,ne,MPI_DOUBLE_PRECISION,MPI_STATUS_IGNORE,errc)
            !endif

            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): reading the tile failed",errc)

            call MPI_Type_free(tile_type,errc)
            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): freeing MPI type did not succeed",errc)

         else

            ! Set a dummy file view
            call MPI_File_set_view(U,disp,MPI_Double_precision,MPI_Double_precision,"native",MPI_INFO_NULL,errc)
            if(errc/=0) call tensor_status_quit("ERROR(TiledTensor_read_mpi): dummy view set failed",errc)

         endif

      enddo

      call MPI_File_close(U,errc)
      if(errc /= 0 )call tensor_status_quit("ERROR(TiledTensor_read_mpi): closing the file did not succeed",errc)

   end function TiledTensor_read_mpi
#endif


end module tensor_IO_module
