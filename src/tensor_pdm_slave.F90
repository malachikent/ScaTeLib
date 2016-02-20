
!subroutine pdm_tensor_slave()
!
!   use tensor_parameters_module
!   use tensor_error_handler
!   use tensor_counters_module
!   use tensor_allocator_module
!#ifdef VAR_MPI
!   use tensor_mpi_interface_module
!#endif
!   use tensor_mpi_operations_module
!
!   !this is a special case since this slave routine is associated with the tensor
!   !structure it is allwed to use lspdm_tensor_operaions, otherwise this is not
!   !allowed
!   use tensor_pdm_operations_simple_module
!   use tensor_pdm_operations_advanced_module
!   use tensor_pdm_operations_cc_module
!   use tensor_interface_module
!   use tensor_pdm_jobs_module
!   use tensor_IO_module
!
!   IMPLICIT NONE
!   INTEGER(kind=tensor_mpi_kind) :: comm
!   type(tensor)  :: A, B, C, D, AUX
!   CHARACTER    :: T(2)
!   INTEGER      :: JOB
!   real(tensor_dp),pointer :: realar1(:)
!   integer(kind=tensor_long_int), pointer  :: lintar1(:), lintar2(:)
!   integer, pointer  :: intarr1(:), intarr2(:), intarr3(:), intarr4(:)
!   integer(kind=tensor_mpi_kind)     :: MIT1
!   integer(kind=tensor_long_int)     :: LIN1
!   integer(kind=tensor_standard_int) :: SIN1
!   integer                           :: INT1,       INT2,       INT3,       INT4
!   real(tensor_dp)                   :: REAL1,      REAL2
!   logical                           :: LOG1,       LOG2,       LOG3
!   logical :: loc
!   character, pointer                :: charr1(:), charr2(:) 
!   character(tensor_name_length)     :: label, fname
!   integer(kind=tensor_mpi_kind), parameter :: master = 0
!   type(tensor_Ext_Fhandle)          :: fh
!   character (4) :: at 
!#ifdef VAR_MPI
!
!   comm = tensor_work_comm
!
!   call PDM_TENSOR_SYNC(JOB,A,B,C,D) !Job is output
!
!   SELECT CASE(JOB)
!   case(JOB_GENERIC_C)
!      if(.not. associated(slave_c)) call tensor_status_quit("ERROR(pdm_tensor_slave) slave_c not associated",484)
!      call slave_c(comm)
!   case(JOB_GENERIC)
!      if(.not. associated(slave_r)) call tensor_status_quit("ERROR(pdm_tensor_slave) slave_r not associated",484)
!      call slave_r()
!   case(JOB_BARRIER)
!      call tensor_barrier(.false.)
!   case(JOB_INIT_TENSOR_TILED)
!
!      call tensor_alloc_mem(intarr2,A%mode)
!      call tensor_alloc_mem(intarr1,A%mode)
!      intarr2 = A%tdim
!      intarr1 = A%dims
!      call tensor_free_aux(A)
!      SIN1    = -1
!
!      call tensor_init_tiled(A,intarr1,int(A%mode),at,SIN1,AT_Master,.false.,tdims=intarr2) 
!
!      call tensor_free_mem(intarr2)
!      call tensor_free_mem(intarr1)
!
!   CASE(JOB_FREE_TENSOR_STD)
!      call tensor_free_pdm(A) 
!   CASE(JOB_FREE_tensor_PDM)
!      call tensor_free_pdm(A) 
!   CASE(JOB_INIT_tensor_REPLICATED)
!      call tensor_alloc_mem(intarr1,A%mode)
!      intarr1 =A%dims
!      call tensor_free_aux(A)
!      call tensor_init_replicated(A,intarr1,int(A%mode),AT_Master,.false.) 
!      call tensor_free_mem(intarr1)
!   CASE(JOB_GET_NRM2_TILED)
!      REAL1 = tensor_tiled_pdm_get_nrm2(A)
!   CASE(JOB_GET_TILE_SEND)
!      !INT1,realar1 and INT2 are just dummy arguments
!      call tensor_get_tile(A,SIN1,realar1,INT2)
!   CASE(JOB_PRINT_TI_NRM)
!      call tensor_tiled_pdm_print_ti_nrm(A,0)
!   CASE(JOB_SYNC_REPLICATED)
!      call tensor_sync_replicated(A)
!   CASE(JOB_GET_NORM_REPLICATED)
!      REAL1 = tensor_print_norm_repl(A)
!   CASE(JOB_PREC_DOUBLES_PAR)
!      call precondition_doubles_parallel(A,B,C,D)
!   CASE(JOB_DDOT_PAR)
!      REAL1 = tensor_ddot_par(A,B,0)
!   CASE(JOB_ADD_PAR)
!      INT1 = A%mode
!      call tensor_alloc_mem(intarr1,INT1)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(intarr1,INT1,root=master,comm=comm)
!      call tensor_buffer(REAL1)
!      call tensor_buffer(REAL2,finalize=.true.)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!
!      call tensor_add_par(REAL1,A,REAL2,B,intarr1)
!
!      call tensor_free_mem(intarr1)
!
!   CASE(JOB_DMUL_PAR)
!      INT1 = A%mode
!      call tensor_alloc_mem(intarr1,INT1)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(intarr1,INT1,root=master,comm=comm)
!      call tensor_buffer(REAL1)
!      call tensor_buffer(REAL2)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(realar1,INT2)
!      call tensor_buffer(realar1,INT2,finalize=.true.)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!
!      call tensor_dmul_normal_par(REAL1,A,REAL2,realar1,B,intarr1)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free_mem(realar1)
!
!   CASE(JOB_HMUL_PAR)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(real1,root=master,comm=comm)
!      call tensor_buffer(int1)
!      call tensor_alloc_mem(intarr1,int1)
!      call tensor_buffer(intarr1,int1,finalize=.true.)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!      call tensor_hmul_par(A,B,pre1=real1,order=intarr1)
!
!      call tensor_free_mem(intarr1)
!
!   CASE(JOB_CP_ARR)
!      INT1 = A%mode
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_mpi_bcast(intarr1,INT1,master,comm)
!      call tensor_cp_tiled(A,B,intarr1)
!      call tensor_free_mem(intarr1)
!   CASE(JOB_tensor_ZERO)
!      call tensor_zero_tiled_dist(A)
!   CASE(JOB_GET_CC_ENERGY)
!      REAL1 = get_cc_energy_parallel(A,B,C)
!   CASE(JOB_GET_MP2_ENERGY)
!      REAL1 = get_cc_energy_parallel(A,B)
!   CASE(JOB_GET_FRAG_CC_ENERGY)
!      !the counterpart to this buffer is in get_fragment_cc_energy
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(INT1,root=master,comm=comm)
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_buffer(intarr2,INT2,finalize=.true.)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!
!      REAL1 = get_fragment_cc_energy_parallel(A,B,C,INT1,INT2,intarr1,intarr2)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free_mem(intarr2)
!   CASE(JOB_CHANGE_ACCESS_TYPE)
!      call change_access_type_td(A,INT1)
!   CASE(JOB_tensor_SCALE)
!      call tensor_mpi_bcast(REAL1,master,comm)
!      call tensor_scale_td(A,REAL1)
!   CASE(JOB_GET_RPA_ENERGY)
!      write(*,*) 'Johannes RPA ene'
!      REAL1 = get_rpa_energy_parallel(A,B)
!   CASE(JOB_GET_SOS_ENERGY)
!      write(*,*) 'Johannes SOS ene'
!      REAL1 = get_sosex_cont_parallel(A,B)
!   CASE(JOB_TENSOR_CONTRACT_SIMPLE)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(INT1,root=master,comm=comm)
!
!      INT2 = INT1
!      INT3 = C%mode
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_alloc_mem(intarr3,INT3)
!
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(intarr2,INT2)
!      call tensor_buffer(intarr3,INT3)
!      call tensor_buffer(REAL1)
!      call tensor_buffer(REAL2)
!      call tensor_buffer(LOG1, finalize = .true.)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!
!      if(LOG1)then
!         call lspdm_tensor_contract_simple(REAL1,A,B,intarr1,intarr2,INT1,REAL2,C,intarr3,force_sync=LOG1)
!      else
!         call lspdm_tensor_contract_simple(REAL1,A,B,intarr1,intarr2,INT1,REAL2,C,intarr3)
!      endif
!
!      call tensor_free_mem(intarr1)
!      call tensor_free_mem(intarr2)
!      call tensor_free_mem(intarr3)
!   CASE(JOB_TENSOR_CONTRACT_BDENSE)
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_COMM)
!#endif
!      call tensor_buffer(INT1,root=master,comm=comm)
!      INT2 = INT1
!      INT3 = B%mode
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_alloc_mem(intarr3,INT3)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(intarr2,INT2)
!      call tensor_buffer(intarr3,INT3)
!      call tensor_buffer(REAL1)
!      call tensor_buffer(REAL2)
!      call tensor_buffer(LOG1)
!      call tensor_buffer(INT4)
!      call tensor_alloc_mem(intarr4,INT4)
!      call tensor_buffer(intarr4,INT4)
!
!      call tensor_init(AUX,intarr4,int4)
!
!      call tensor_buffer(AUX%elm1,AUX%nelms, finalize=.true.)
!
!#ifdef TENSORS_IN_LSDALTON
!      call time_start_phase(PHASE_WORK)
!#endif
!
!      if(LOG1)then
!         call lspdm_tensor_contract_simple(REAL1,A,AUX,intarr1,intarr2,INT1,REAL2,B,intarr3,force_sync=LOG1)
!      else
!         call lspdm_tensor_contract_simple(REAL1,A,AUX,intarr1,intarr2,INT1,REAL2,B,intarr3)
!      endif
!
!      call tensor_free(AUX)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free_mem(intarr2)
!      call tensor_free_mem(intarr3)
!      call tensor_free_mem(intarr4)
!   CASE(JOB_TENSOR_EXTRACT_VEOS)
!      call tensor_buffer(INT1,root=master,comm=comm)
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_buffer(intarr2,INT2,finalize=.true.)
!
!      call tensor_init(AUX,intarr2,INT2)
!
!      call tensor_free_mem(intarr2)
!
!      call tensor_zero(AUX)
!
!      call lspdm_extract_eos_indices_virt(AUX,A,INT1,intarr1)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free(AUX)
!
!   CASE(JOB_TENSOR_EXTRACT_OEOS)
!      call tensor_buffer(INT1,root=master,comm=comm)
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_buffer(intarr2,INT2,finalize=.true.)
!      
!      call tensor_init(AUX,intarr2,INT2)
!
!      call tensor_free_mem(intarr2)
!
!      call tensor_zero(AUX)
!
!      call lspdm_extract_eos_indices_occ(AUX,A,INT1,intarr1)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free(AUX)
!
!   CASE(JOB_TENSOR_EXTRACT_VDECNP)
!      call tensor_buffer(INT1,root=master,comm=comm)
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_buffer(intarr2,INT2,finalize=.true.)
!      
!      call tensor_init(AUX,intarr2,INT2)
!
!      call tensor_free_mem(intarr2)
!
!      call tensor_zero(AUX)
!
!      call lspdm_extract_decnp_indices_virt(AUX,A,INT1,intarr1)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free(AUX)
!
!   CASE(JOB_TENSOR_EXTRACT_ODECNP)
!      call tensor_buffer(INT1,root=master,comm=comm)
!      call tensor_alloc_mem(intarr1,INT1)
!      call tensor_buffer(intarr1,INT1)
!      call tensor_buffer(INT2)
!      call tensor_alloc_mem(intarr2,INT2)
!      call tensor_buffer(intarr2,INT2,finalize=.true.)
!      
!      call tensor_init(AUX,intarr2,INT2)
!
!      call tensor_free_mem(intarr2)
!
!      call tensor_zero(AUX)
!
!      call lspdm_extract_decnp_indices_occ(AUX,A,INT1,intarr1)
!
!      call tensor_free_mem(intarr1)
!      call tensor_free(AUX)
!
!   CASE(JOB_GET_COMBINEDT1T2_1)
!
!      call lspdm_get_combined_SingleDouble_amplitudes(A,B,C)
!
!   CASE(JOB_GET_COMBINEDT1T2_2)
!
!      call tensor_alloc_mem(intarr1,2)
!
!      call tensor_buffer(intarr1,2,root=master,comm=comm)
!      call tensor_init(AUX,intarr1,2)
!      call tensor_buffer(AUX%elm1,AUX%nelms,finalize=.true.)
!
!      call tensor_free_mem(intarr1)
!
!      call lspdm_get_combined_SingleDouble_amplitudes(AUX,A,B)
!
!      call tensor_free(AUX)
!   CASE(JOB_GET_MP2_ST_GUESS)
!      call tensor_mpi_bcast(INT1,master,comm)
!      call tensor_mpi_bcast(LOG1,master,comm)
!      call lspdm_get_starting_guess(A,B,C,D,INT1,LOG1)
!   CASE(JOB_tensor_rand)
!      call tensor_rand_tiled_dist(A)
!
!   case(JOB_LSPDM_INIT_GLOBAL_BUFFER)
!      call lspdm_init_global_buffer(.false.)
!   case(JOB_LSPDM_FREE_GLOBAL_BUFFER)
!      call lspdm_free_global_buffer(.false.)
!   case(JOB_SET_TENSOR_SEG_LENGTH)
!      call tensor_set_global_segment_length(LIN1)
!   case(JOB_SET_TENSOR_DEBUG_TRUE)
!      call tensor_set_debug_mode_true(.false.)
!   case(JOB_SET_TENSOR_ALWAYS_SYNC_TRUE)
!      call tensor_set_always_sync_true(.false.)
!   case(JOB_SET_TENSOR_BACKEND_TRUE)
!      call tensor_set_dil_backend_true(.false.)
!
!   case(JOB_TENSOR_READ_MPI)
!
!      call tensor_buffer(log1,root=master,comm=comm)
!      if(log1)then
!         call tensor_buffer(label)
!      endif
!      call tensor_buffer(log2)
!      if(log2)then
!         call tensor_buffer(label)
!      endif
!      call tensor_buffer(log3)
!      if(log3)then
!         call tensor_buffer(label)
!         call tensor_buffer(fname)
!         call tensor_buffer(LIN1)
!         INT1 = LIN1
!         call tensor_Ext_Fhandle_init(fh,fname,INT1,label=label)
!      endif
!      call tensor_buffer_finalize()
!
!      if(log1)then
!         int4 = tensor_read_tiled_mpi(A,fname=label)
!      else if (log2) then
!         int4 = tensor_read_tiled_mpi(A,label=label)
!      else if (log3) then
!         int4 = tensor_read_tiled_mpi(A,ext_file=fh)
!         call tensor_Ext_Fhandle_free(fh)
!      else
!         int4 = tensor_read_tiled_mpi(A)
!      endif
!
!   case(JOB_TENSOR_WRITE_MPI)
!
!      call tensor_buffer(log1,root=master,comm=comm)
!      if(log1)then
!         call tensor_buffer(label)
!      endif
!      call tensor_buffer(log2)
!      if(log2)then
!         call tensor_buffer(label)
!      endif
!      call tensor_buffer(log3)
!      if(log3)then
!         call tensor_buffer(label)
!         call tensor_buffer(fname)
!         call tensor_buffer(LIN1)
!         INT1 = LIN1
!         call tensor_Ext_Fhandle_init(fh,fname,INT1,label=label)
!      endif
!      call tensor_buffer_finalize()
!
!      if(log1)then
!         int4 = tensor_write_tiled_mpi(A,fname=label)
!      else if (log2) then
!         int4 = tensor_write_tiled_mpi(A,label=label)
!      else if (log3) then
!         int4 = tensor_write_tiled_mpi(A,ext_file=fh)
!         call tensor_Ext_Fhandle_free(fh)
!      else
!         int4 = tensor_write_tiled_mpi(A)
!      endif
!
!   case(JOB_TENSOR_SET_LABEL)
!
!      call tensor_buffer(label,init_size=tensor_name_length,root=master,comm=comm)
!      call tensor_buffer_finalize()
!
!      call tensor_set_label(A,label)
!
!   case default
!        call tensor_status_quit("ERROR(pdm_tensor_slave): Unknown job",37)
!   end select
!#endif
!end subroutine pdm_tensor_slave

#ifdef VAR_TENSOR_CLASS
subroutine pdm_tensor_slave_tens_class()

   use tensor_parameters_module
   use tensor_error_handler
   use tensor_counters_module
   use tensor_allocator_module
#ifdef VAR_MPI
   use tensor_mpi_interface_module
#endif
   use tensor_mpi_operations_module

   !this is a special case since this slave routine is associated with the tensor
   !structure it is allwed to use lspdm_tensor_operaions, otherwise this is not
   !allowed
   use tensor_pdm_operations_simple_module
   use tensor_pdm_operations_advanced_module
   use tensor_pdm_operations_cc_module
   use tensor_pdm_jobs_module
   use tensor_interface_module
   use tensor_blas1_like_module
   use tensor_WorkingType_module

   IMPLICIT NONE
   INTEGER(kind=tensor_mpi_kind) :: comm
   type(BasicWorkingTypeTensor), pointer   :: TensorArray(:)
   CHARACTER    :: T(2)
   INTEGER      :: JOB, n
   real(tensor_dp),pointer :: realar1(:)
   integer(kind=tensor_long_int), pointer  :: lintar1(:), lintar2(:)
   integer, pointer  :: intarr1(:), intarr2(:), intarr3(:), intarr4(:)
   integer(kind=tensor_mpi_kind)     :: MIT1
   integer(kind=tensor_long_int)     :: LIN1
   integer(kind=tensor_standard_int) :: SIN1
   integer                           :: INT1,       INT2,       INT3,       INT4
   real(tensor_dp)                   :: REAL1,      REAL2
   logical                           :: LOG1
   logical :: bg
   integer(kind=tensor_mpi_kind), parameter :: root = 0
   character (4) :: at 
   class(BasicTensor), pointer :: A,B,C,D
#ifdef VAR_MPI

   comm = tensor_work_comm
   TensorArray => null()
   A => null()
   B => null()
   C => null()
   D => null()
   n = 0
   bg = .false.
   call pdm_tensor_sync(JOB,TensorArray,n) !Job is output

   select case(JOB)
   case(JOB_GENERIC_C)
      if(.not. associated(slave_c)) call tensor_status_quit("ERROR(pdm_tensor_slave) slave_c not associated",484)
      call slave_c(comm)
   case(JOB_GENERIC)
      if(.not. associated(slave_r)) call tensor_status_quit("ERROR(pdm_tensor_slave) slave_r not associated",484)
      call slave_r()
   case(JOB_BARRIER)
      call tensor_barrier(.false.)
   case(JOB_FREE_TENSOR_PDM)
      if(n==1)call tensor_free_p(TensorArray(1)%p)

   CASE(JOB_GET_NRM2_TILED)

      A=>TensorArray(1)%p
      call tensor_buffer(REAL1,root=root,comm=comm)
      call tensor_buffer_finalize()
      select type(A)
      type is (TiledDistributedTensor)
         REAL2 = tensor_TiledDistributed_norm(A,REAL1)
      end select
      A=>null()

   CASE(JOB_TENSOR_ZERO)

      A=>TensorArray(1)%p
      select type(A)
      class is (TiledTensor)
         call PDMTiledTensor_zero(A)
      end select
      A => null()

   CASE(JOB_TENSOR_DDOT)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2,finalize=.true.)

      A=>TensorArray(1)%p
      B=>TensorArray(2)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            REAL1 = PDMTensor_dot_par(A,B,0,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)

      A=>null()
      B=>null()

   CASE(JOB_TENSOR_DDOT_BDENSE)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2)
      call tensor_alloc_mem(intarr2,SIN1)
      call tensor_buffer(intarr2,SIN1)
      call BasicTensor_init_Dense(B,intarr2,bg=bg)
      call tensor_free_mem(intarr2)
      select type(B)
      class is (SweetTensor)
         call tensor_buffer(B%p,B%nelms,finalize=.true.)
      end select

      A=>TensorArray(1)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            REAL1 = PDMTensor_dot_par(A,B,0,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_all(B)

      A=>null()
      B=>null()

   CASE(JOB_ADD_PAR)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2,finalize=.true.)

      A=>TensorArray(1)%p
      B=>TensorArray(2)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            call PDMTensor_add_par(REAL1,A,REAL2,B,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)

      A=>null()
      B=>null()

   CASE(JOB_ADD_PAR_BDENSE)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2)
      call tensor_alloc_mem(intarr2,SIN1)
      call tensor_buffer(intarr2,SIN1)
      call BasicTensor_init_Dense(B,intarr2,bg=bg)
      call tensor_free_mem(intarr2)
      select type(B)
      class is (SweetTensor)
         call tensor_buffer(B%p,B%nelms,finalize=.true.)
      end select

      A=>TensorArray(1)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            call PDMTensor_add_par(REAL1,A,REAL2,B,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_all(B)

      A=>null()
      B=>null()

   CASE(JOB_HMUL_PAR)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2,finalize=.true.)

      A=>TensorArray(1)%p
      B=>TensorArray(2)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            call PDMTensor_hmul_par(REAL1,A,B,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)

      A=>null()
      B=>null()

   CASE(JOB_HMUL_PAR_BDENSE)

      call tensor_buffer(SIN1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,SIN1)
      call tensor_buffer(intarr1,SIN1)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2)
      call tensor_alloc_mem(intarr2,SIN1)
      call tensor_buffer(intarr2,SIN1)
      call BasicTensor_init_Dense(B,intarr2,bg=bg)
      call tensor_free_mem(intarr2)
      call tensor_buffer(B%p,product(intarr2),finalize=.true.)

      A=>TensorArray(1)%p

      select type(A)
      type is (TiledDistributedTensor)
         select type(B)
         class is (SweetTensor)
            call PDMTensor_hmul_par(REAL1,A,B,intarr1)
         end select
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_all(B)

      A=>null()
      B=>null()

   CASE(  JOB_TENSOR_CONTRACT_SIMPLE,  &
         &JOB_TENSOR_CONTRACT_ABDENSE, &
         &JOB_TENSOR_CONTRACT_ADENSE,  &
         &JOB_TENSOR_CONTRACT_BDENSE)

      call tensor_buffer(INT1,root=root,comm=comm)
      call tensor_buffer(INT3)

      INT2 = INT1
      call tensor_alloc_mem(intarr1,INT1)
      call tensor_alloc_mem(intarr2,INT2)
      call tensor_alloc_mem(intarr3,INT3)

      call tensor_buffer(intarr1,INT1)
      call tensor_buffer(intarr2,INT2)
      call tensor_buffer(intarr3,INT3)
      call tensor_buffer(REAL1)
      call tensor_buffer(REAL2)
      call tensor_buffer(LOG1)
      if(JOB == JOB_TENSOR_CONTRACT_ADENSE.or.JOB == JOB_TENSOR_CONTRACT_ABDENSE)then
          call tensor_buffer(INT4)
          call tensor_alloc_mem(intarr4,INT4)
          call tensor_buffer(intarr4,INT4)
          call BasicTensor_init_Dense(A,intarr4,bg=bg)
          call tensor_buffer(A%p,product(intarr4))
          call tensor_free_mem(intarr4)
      endif
      if(JOB == JOB_TENSOR_CONTRACT_BDENSE.or.JOB == JOB_TENSOR_CONTRACT_ABDENSE)then
          call tensor_buffer(INT4)
          call tensor_alloc_mem(intarr4,INT4)
          call tensor_buffer(intarr4,INT4)
          call BasicTensor_init_Dense(B,intarr4,bg=bg)
          call tensor_buffer(B%p,product(intarr4))
          call tensor_free_mem(intarr4)
      endif
      call tensor_buffer_finalize()
#ifdef TENSORS_IN_LSDALTON
      call time_start_phase(PHASE_WORK)
#endif

      select case(JOB)
      case(JOB_TENSOR_CONTRACT_SIMPLE)
         A=>TensorArray(1)%p
         B=>TensorArray(2)%p
         C=>TensorArray(3)%p
      case(JOB_TENSOR_CONTRACT_ABDENSE)
         C=>TensorArray(1)%p
      case(JOB_TENSOR_CONTRACT_ADENSE)
         B=>TensorArray(1)%p
         C=>TensorArray(2)%p
      case(JOB_TENSOR_CONTRACT_BDENSE)
         A=>TensorArray(1)%p
         C=>TensorArray(2)%p
      end select

      select type(A)
      class is (SweetTensor)
      select type(B)
      class is (SweetTensor)
      select type(C)
      class is (TiledDistributedTensor)

      call lspdm_tensor_contract_class(REAL1,A,B,intarr1,intarr2,INT1,REAL2,C,intarr3,force_sync=LOG1)

      end select
      end select
      end select

      select case(JOB)
      case(JOB_TENSOR_CONTRACT_ABDENSE)
         call tensor_free_all(A)
         call tensor_free_all(B)
      case(JOB_TENSOR_CONTRACT_ADENSE)
         call tensor_free_all(A)
      case(JOB_TENSOR_CONTRACT_BDENSE)
         call tensor_free_all(B)
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_mem(intarr2)
      call tensor_free_mem(intarr3)


      A => null()
      B => null()
      C => null()

   CASE(JOB_TENSOR_EXTRACT_VEOS)
      A=>TensorArray(1)%p

      call tensor_buffer(INT1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,INT1)
      call tensor_buffer(intarr1,INT1)
      call tensor_buffer(LOG1)
      call tensor_buffer(INT2)
      call tensor_alloc_mem(intarr2,INT2)
      call tensor_buffer(intarr2,INT2,finalize=.true.)

      call BasicTensor_init_Dense(B,intarr2)

      call tensor_free_mem(intarr2)

      select type(B)
      class is (DenseTensor)
         select type(A)
         type is (TiledDistributedTensor)
            call TiledDistributedTensor_extract_eos_virt(B,A,INT1,intarr1,LOG1)
         end select
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_all(B)

      A => null()
      B => null()

   CASE(JOB_TENSOR_EXTRACT_OEOS)
      A=>TensorArray(1)%p

      call tensor_buffer(INT1,root=root,comm=comm)
      call tensor_alloc_mem(intarr1,INT1)
      call tensor_buffer(intarr1,INT1)
      call tensor_buffer(LOG1)
      call tensor_buffer(INT2)
      call tensor_alloc_mem(intarr2,INT2)
      call tensor_buffer(intarr2,INT2,finalize=.true.)

      call BasicTensor_init_Dense(B,intarr2)

      call tensor_free_mem(intarr2)

      select type(B)
      class is (DenseTensor)
         select type(A)
         type is (TiledDistributedTensor)
            call TiledDistributedTensor_extract_eos_occ(B,A,INT1,intarr1,LOG1)
         end select
      end select

      call tensor_free_mem(intarr1)
      call tensor_free_all(B)

      A => null()
      B => null()

   case default
        call tensor_status_quit("ERROR(pdm_tensor_slave_tens_class): Unknown job",37)
   end select

   if( associated(A) ) deallocate(A)
#endif
end subroutine pdm_tensor_slave_tens_class
#endif

subroutine pdm_tensor_slave_tens_void()

   use tensor_parameters_module
   use tensor_error_handler
   use tensor_counters_module
   use tensor_allocator_module
#ifdef VAR_MPI
   use tensor_mpi_interface_module
#endif
   use tensor_mpi_operations_module

   !this is a special case since this slave routine is associated with the tensor
   !structure it is allwed to use lspdm_tensor_operaions, otherwise this is not
   !allowed
   use tensor_pdm_operations_simple_module
   use tensor_pdm_operations_advanced_module
   use tensor_pdm_operations_cc_module
   use tensor_pdm_jobs_module
   use tensor_interface_module

   IMPLICIT NONE
   INTEGER(kind=tensor_mpi_kind) :: comm
   INTEGER      :: JOB
   integer(kind=tensor_mpi_kind), parameter :: master = 0
   real(tensor_dp),pointer :: realar1(:)
   integer(kind=tensor_long_int), pointer  :: lintar1(:), lintar2(:)
   integer, pointer  :: intarr1(:), intarr2(:), intarr3(:), intarr4(:)
   integer(kind=tensor_mpi_kind)     :: MIT1
   integer(kind=tensor_long_int)     :: LIN1
   integer(kind=tensor_standard_int) :: SIN1
   integer                           :: INT1,       INT2,       INT3,       INT4
   real(tensor_dp)                   :: REAL1,      REAL2
   logical                           :: LOG1, LOG2
   class(BasicTensor), pointer       :: T => null()
#ifdef VAR_MPI

   comm = tensor_work_comm

   call PDM_TENSOR_SYNC(JOB) !Job is output

   select case(JOB)
   case(JOB_GENERIC_C)
      if(.not. associated(slave_c)) call tensor_status_quit("ERROR(pdm_tensor_slave_void) slave_c not associated",484)
      call slave_c(comm)
   case(JOB_GENERIC)
      if(.not. associated(slave_r)) call tensor_status_quit("ERROR(pdm_tensor_slave_void) slave_r not associated",484)
      call slave_r()
   case(JOB_BARRIER)
      call tensor_barrier(.false.)
#ifdef VAR_TENSOR_CLASS
   case(JOB_INIT_TENSOR_TILED)

      call tensor_buffer(INT1,root=0_tensor_mpi_kind,comm=tensor_work_comm)
      call tensor_alloc_mem(intarr1,INT1)
      call tensor_buffer(intarr1,INT1)
      call tensor_buffer(LOG1)
      call tensor_buffer(INT2)
      call tensor_buffer(LOG2)
      if(LOG2)then
         call tensor_alloc_mem(intarr2,INT1)
         call tensor_buffer(intarr2, INT1, finalize=.true.)
         call BasicTensor_ainit_TiledDistributed(T,intarr1,INT1,at=int(AT_Master),tdim=intarr2,bg=LOG1, fo=INT2)
         call tensor_free_mem(intarr2)
      else
         call tensor_buffer_finalize()
         call BasicTensor_ainit_TiledDistributed(T,intarr1,INT1,at=int(AT_Master),bg=LOG1,fo=INT2)
      endif
      call tensor_free_mem(intarr1)

   case(JOB_INIT_TENSOR_TILED_REPL)

      call tensor_buffer(INT1,root=0_tensor_mpi_kind,comm=tensor_work_comm)
      call tensor_alloc_mem(intarr1,INT1)
      call tensor_buffer(intarr1,INT1)
      call tensor_buffer(LOG1)
      call tensor_buffer(LOG2)
      if(LOG2)then
         call tensor_alloc_mem(intarr2,INT1)
         call tensor_buffer(intarr2, INT1, finalize=.true.)
         call BasicTensor_ainit_TiledReplicated(T,intarr1,INT1,at=int(AT_Master),tdim=intarr2,bg=LOG1 )
         call tensor_free_mem(intarr2)
      else
         call tensor_buffer_finalize()
         call BasicTensor_ainit_TiledReplicated(T,intarr1,INT1,at=int(AT_Master),bg=LOG1)
      endif
      call tensor_free_mem(intarr1)

#endif
   CASE(JOB_PRINT_MEM_INFO1)
      call print_mem_per_node(lspdm_stdout,.false.)
   CASE(JOB_PRINT_MEM_INFO2)
      call tensor_get_size_for_comm(comm,MIT1)
      call tensor_alloc_mem(lintar1,9*MIT1)
      call tensor_alloc_mem(lintar2,MIT1)
      lintar1 = 0
      lintar2 = 0
      call print_mem_per_node(lspdm_stdout,.false.,lintar1,lintar2)
      call tensor_free_mem(lintar1)
      call tensor_free_mem(lintar2)
   case(JOB_LSPDM_INIT_GLOBAL_BUFFER)
      call lspdm_init_global_buffer(.false.)
   case(JOB_LSPDM_FREE_GLOBAL_BUFFER)
      call lspdm_free_global_buffer(.false.)
   case(JOB_SET_TENSOR_SEG_LENGTH)
      call tensor_set_global_segment_length(LIN1)
   case(JOB_SET_TENSOR_DEBUG_TRUE)
      call tensor_set_debug_mode_true(.false.)
   case(JOB_SET_TENSOR_ALWAYS_SYNC_TRUE)
      call tensor_set_always_sync_true(.false.)
   case(JOB_SET_TENSOR_BACKEND_TRUE)
      call tensor_set_dil_backend_true(.false.)
   case default
        call tensor_status_quit("ERROR(pdm_tensor_slave_tens_void): Unknown job",37)
   end select
#endif
end subroutine pdm_tensor_slave_tens_void
