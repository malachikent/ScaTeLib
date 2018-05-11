!> @file
!> Operations for general tensors
!> \author Patrick Ettenhuber

module tensor_interface_module
  use tensor_allocator_module
  use tensor_pdm_jobs_module
  use tensor_pdm_basic_module
  use tensor_basic_module
  use tensor_type_def_module
  use tensor_error_handler

  use tensor_parameters_module
  use tensor_counters_module
  use tensor_type_allocator_module
  use tensor_mpi_interface_module
  use reorder_frontend_module
  use tensor_pdm_operations_simple_module
  use tensor_pdm_operations_advanced_module
  use tensor_pdm_operations_cc_module
  use tensor_WorkingType_module
#ifdef VAR_TENSOR_CLASS
  use tensor_blas1_like_module
  use tensor_DenseTensor_type_module
  use tensor_TiledTensor_type_module
#endif
#ifdef VAR_MPI
  use TiledDistributedTensor_acc_tile_module, only: TiledDistributedTensor_acc_tile
  use TiledDistributedTensor_put_tile_module, only: TiledDistributedTensor_put_tile
  use TiledDistributedTensor_get_tile_module, only: TiledDistributedTensor_get_tile
  use tensor_algebra_dil   !`DIL: Tensor Algebra subroutines and definitions
#endif
  use tensor_IO_module
  

  !This defines the public interface to the tensors
  !================================================

  !Call these function prior to any other and as the very last functions
  !---------------------------------------------------------------------
  public tensor_initialize_interface         ! initialize the tensor interface; this is the first function that has to be called
  public tensor_finalize_interface           ! finalize the tensor interface; this is the last function that has to be called


  public tensor                              ! The tensor type itself
  public tile                                ! The tile type
  public BasicTensor                         ! The basic tensor type
  public SweetTensor                         ! The abstract sweet tensor type which categorizes all derived types with mode and dims(mode)
  public DenseTensor                         ! The dense tensor type
  public TiledTensor                         ! The dense tensor type
  public DenseTensor1D                       ! 1D tensor
  public DenseTensor2D                       ! 2D tensor
  public DenseTensor3D                       ! 3D tensor
  public DenseTensor4D                       ! 4D tensor
  public DenseTensor5D                       ! 5D tensor
  public DenseTensor6D                       ! 6D tensor
  public DenseTensor7D                       ! 7D tensor
  public DenseTensorND                       ! ND tensor
#ifdef VAR_MPI
  public TiledDistributedTensor              ! The tiled distributed tensor type
  public DenseReplicatedTensor               ! The dense replicated tensor type
#endif


  public get_ntpm
  public get_cidx
  public get_midx

  !The different integer values for the implemented types of tensors 
  public TT_DenseTensor                            ! local dense
  public TT_DenseReplicatedTensor                  ! dense replicated on all nodes
  public TT_TiledTensor                            ! local tiled
  public TT_TiledReplicatedTensor                  ! tiled replicated on all nodes
  public TT_TiledDistributedTensor                 ! tiled distributed on all nodes

  !The different access types in order to swith between master mediated and all at the same time accesses
  public AT_None                    ! no pdm access
  public AT_Master                    ! master directed access to tensor routines
  public AT_All                       ! concerted access to tensor routines

  public TENSOR_SLAVES_TO_SLAVE_ROUTINE_STD  ! public signal to direct slaves to the tensor specific slave routine

#ifdef VAR_MPI
  public MAX_TENSOR_RANK                     ! max allowed tensor rank for DIL tensor algebra
  public DIL_TC_EACH                         ! parameter for <tensor_contract>: Each MPI process performs its own tensor contraction
  public DIL_TC_ALL                          ! parameter for <tensor_contract>: All MPI processes work on the same tensor contraction
  public DIL_ALLOC_NOT                       ! status "NOT ALLOCATED"
  public DIL_ALLOC_BASIC                     ! Fortran allocate() will be used for buffer allocation in <tensor_algebra_dil>
  public DIL_ALLOC_PINNED                    ! cudaMallocHost() will be used for buffer allocation in <tensor_algebra_dil>
  public DIL_ALLOC_MPI                       ! MPI_ALLOC_MEM() will be used for buffer allocation in <tensor_algebra_dil> (default for MPI)
  public DIL_ALLOC_EXT                       ! external buffer will be used in <tensor_algebra_dil>
  public DIL_CONS_OUT                        ! output file handle for DIL messages
  public DIL_DEBUG                           ! DIL debugging switch
#endif

  !MPI dependend public variables of the tensor library
  public alloc_in_dummy                      ! cryptic identifyier if the lib has been compiled using MPI3
  public TENSOR_MSG_LEN                      ! defines the maximum MPI message length in the tensor lib
  public tensor_set_comm                     ! set the default communicator to equal an external communicator
  public tensor_comm_null                    ! invalid communicator in the tensor library

  !Tensor timing
  public tensor_time_init                    ! initialize timing

  !special memroy handling (only implemented in LSDALTON)
  public tensor_initialize_bg_buf_from_lsdalton_bg_buf ! intialize the background buffer struct
  public tensor_free_bg_buf                  ! free the background buffer struct

  ! buffer specification handling
  public buffer_spec                         ! the buffer specification type
  public tensor_buffer_spec_init             ! initialize the buffer specification
  public tensor_buffer_spec_free             ! free the buffer specification
  ! tensor mpi buffer
  public tensor_buffer                       ! initialize the mpi buffer
  public tensor_buffer_finalize              ! explicitly finalize the buffer if implict not possible

  ! User-level subroutines for the tensor allocation and deallocation
  public tensor_init                         ! standard initialization should only be used without MPI or by experts
  public tensor_minit                        ! master directed initialization; sets the master directed flag AT_Master
  public tensor_ainit                        ! concerted initialization; sets the concerted flag AT_All
  public tensor_free                         ! free the tensor
  public tensor_free_all                     ! free all types of tensors
  public tensor_init_dense
  public tensor_init_tiled_type
  public lspdm_get_combined_SingleDouble_amplitudes

  ! modify the behaviour of the tensor lib
  public tensor_set_mpi_msg_len              ! set the maximum message length of a call to MPI
  public tensor_set_always_sync_true         ! force synchronization after parallel operations
  public tensor_set_debug_mode_true          ! switch on debugging mode
  public tensor_set_dil_backend_true         ! switch on the dil backend for tensor contractions
  public tensor_set_dil_backend              ! set the dil tensor contraction backend 

  ! User-level subroutines for different tensor operations
  public tensor_get_data_ptr                 ! get a pointer to the local data portion of a tensor
  public tensor_get_type                     ! get the integer type of a tensor
  public tensor_get_type_str                 ! get the string identifier of a tensor
  public tensor_get_win                      ! get the window handle of a tensor
  public tensor_get_access_type              ! get the access type of a tensor
  public tensor_set_elm                      ! set a specific element of a tensor
  public tensor_get_elm                      ! get a specific element of a tensor
  public tensor_upd_elm                      ! updated a specific element of a tensor
  public tensor_get_nti                      ! get a specific element of a tensor
  public tensor_get_win_locked
  public tensor_set_win_locked
  public tensor_convert                      ! converts tensors from one type to another
  public print_norm                          ! prints the 2-norm of a tensor
  public tensor_print_tile_norm              ! prints the 2-norm of a tile of a tensor
  public tensor_add                          ! adds two tensors
  public tensor_contract                     ! general tensor contraction
  public tensor_transform_basis              ! index transformation on each mode with a set of transformation matrices
  public tensor_ddot                         ! dot product between two tensors of the same mode
  public tensor_reorder                      ! reorder a tensor (THIS IS DEPRECATED AND SHOULD NOT BE USED)
  public tensor_cp_data                      ! cp data from one tensor to another
  public tensor_zero                         ! zero a tensor
  public tensor_scale                        ! scale a tensor
  public tensor_random                       ! set random numbers in a tensor
  public tensor_allocate_dense               ! allocate the local dense portion of a tensor
  public tensor_deallocate_dense             ! deallocate the local dense portion
  public tensor_hmul                         ! calculate the hadamard-product of two tensors
  public tensor_dmul                         ! if the tensors are matrices, multiply a matrix with a diagonal matrix
  public tensor_norm                         ! calculate the lp-norm of a tensor, default is the 2-norm
  public tensor_print_norm_nrm               ! specific norm printing routine for a tensor
  public tensor_barrier                      ! a barrier that is carried out in both modes AT_Master and AT_All
#ifdef VAR_MPI
  public dil_tens_contr_t                    ! tensor contraction specification
  public subtens_t                           ! subtensor (tensor slice) specification
  public dil_subtensor_set                   ! subtensor (tensor slice) initialization
  public dil_set_alloc_type                  ! set default memory allocation flags (BASIC,MPI_ALLOC,PINNED,etc.)
  public dil_clean_tens_contr                ! clean the tensor contraction handle
  public dil_set_tens_contr_args             ! set up an argument for a tensor contraction
  public dil_set_tens_contr_spec             ! define the tensor contraction specification
  public dil_get_min_buf_size                ! get the minimal buffer size needed to perform the tensor contraction
  public dil_prepare_buffer                  ! prepare a work buffer for a tensor contraction
  public dil_tensor_contract                 ! contract tensors (pipelined)
  public dil_tensor_contract_finalize        ! finalize a non-blocking tensor contraction
  public dil_tensor_redistribute             ! makes a copy of a distributed tensor with a different tiling or dimension order
  public dil_debug_to_file_start             ! start redirecting debugging information into a file
  public dil_debug_to_file_finish            ! finish redirecting debugging information into a file
  public dil_array_print                     ! print a whole (local) array or its part
  public dil_tensor_print                    ! print a distributed tensor
  public dil_array_init                      ! initialize a local array
  public dil_tensor_init                     ! initialize a distributed tensor
  public dil_array_norm1                     ! compute the 1-norm of a local array
  public dil_array_sym_norm1                 ! compute the 1-norm of a part of a local array with index symmetries
  public dil_array_sym_hash                  ! compute a hash of a part of a local array with index symmetries
  public dil_tensor_norm1                    ! compute the 1-norm of a distributed tensor (blocking)
  public dil_tensor_sym_norm1                ! compute the 1-norm of a part of a distributed tensor with index symmetries
  public dil_tensor_sym_hash                 ! compute a hash of a part of a distributed tensor with index symmetries
  public dil_tens_fetch_start                ! non-blocking tensor slice fetching (start)
  public dil_tens_fetch_finish_prep          ! non-blocking tensor slice fetching (finish)
  public dil_tens_prep_upload_start          ! non-blocking tensor slice uploading (start)
  public dil_tens_upload_finish              ! non-blocking tensor slice uploading (finish)
  public dil_tens_fetch                      ! blocking tensor slice fetching (low memory overhead)
  public dil_tens_upload                     ! blocking tensor slice uploading (low memory overhead)
  public dil_will_malloc_succeed             ! tells whether a given malloc() request can succeed if issued at this time
  public dil_tens_pack_sym2                  ! packs two symmetric dimensions of a local tensor into a single composite dimension
  public dil_distr_tens_insert_sym2          ! D(p,q,...,r,s)+=S(p,q,...,r<=s), where r, s, and [r<=s] can have arbitrary positions
  public dil_update_abij_with_abc            ! omega2+=o2ilej with symmetric indices i<=j
  public thread_wtime                        ! OMP thread wall time
  public process_wtime                       ! MPI process wall time
  public int2str                             ! converts integers to strings
  public dil_buf_size                        ! tensor contraction buffer volume
  public dil_buffer                          ! tensor contraction buffer
  public tensor_switch_access                ! switch the access phase of a tensor and identify it
  public tensor_identify                     ! only identify the tensor without switching the access phase
#endif

#ifdef VAR_TENSOR_CLASS
  ! BasicTensor functions
  public BasicTensor_switch_access           ! switch the access type for pdm tensor types
  public BasicTensor_identify                ! identify the tensor on the slaces for pdm tensor types
#endif

  !Tensor IO functions
  public tensor_set_label                    ! set a tensor label which determines the file name
  public tensor_get_label                    ! inquiry function for the tensor label
  public tensor_get_filename                 ! inquiry function for the tensor file name
  public tensor_write                        ! write a tensor to file
  public tensor_read                         ! read a tensor from file
  public tensor_delete_file                  ! delete the file associated with a tensor label
  public tensor_Ext_Fhandle                  ! external file handle
  public tensor_Ext_Fhandle_free             ! free the external file handle TODO: remve this once PGI supports class functions
  public tensor_Ext_Fhandle_init             ! initalize the external file handle TODO: remve this once PGI supports class functions

  ! PDM interface to the tensor structure
  public pdm_tensor_sync                     ! synchronize the tensors in AT_Master mode
  public new_group_reset_persistent_array    ! reset persistent array where the tensors are stored
#ifdef VAR_MPI
  public tensor_get_tile                     ! get a tile of a tensor
  public tensor_put_tile                     ! put a tile in a tensor
  public tensor_acc_tile                     ! accumulate a tile in a tensor
  public tensor_scatter                      ! distribute a local dense tensor to become a tiled distributed tensor
  public tensor_gather                       ! gather a tiled distributed tensor to become a local dense tensor
  public tensor_fetch_cols                   ! fetch specific columns (and rows) of a matrix
  public tensor_lock_win                     ! lock the window of a specific tile
  public tensor_lock_wins                    ! lock all windows of a tensor
  public tensor_lock_local_wins              ! lock the local windows of a tensor
  public tensor_unlock_win                   ! unlock the window of a specific tile
  public tensor_unlock_wins                  ! unlock all windows of a tensor
  public tensor_unlock_local_wins            ! unlock the local windows of a tensor
  public tensor_flush_win                    ! flush the window of a tile
  public tensor_sync_replicated              ! synchronize the replicated portions of a tensor
#endif
  public get_tensor_from_parr                ! identify a tensor in the persistent array
  public tensor_mv_dense2tiled               ! move the local dense portion of a tensor to its tiled distributed portion
  public tensor_change_atype_to_d            ! change the tensor type to dense
  public tensor_cp_tiled2dense               ! cp the tiled distributed portion of a tensor into its local dense part
  public tensor_change_atype_to_rep          ! change the tensor type to replicated
  public get_residence_of_tile               ! change the tensor type to replicated

  ! Special operations with tensors
  public tensor_extract_eos_indices          ! DEC specific: extract eos indices of a four mode tensor
  public tensor_extract_eos_indices_unrest   ! DEC specific: extract UNRESTRICTED eos indices
  public get_fragment_cc_energy_parallel     ! DEC specific: calculate the coupled cluster energy of a fragment
  public get_cc_energy_parallel              ! CC specific: calculate the coupled cluster energy
  public get_info_for_mpi_get_and_reorder_t1 !
  public get_rpa_energy_parallel             ! CC specific: calculate the rpa energy
  public get_sosex_cont_parallel             ! CC specific: calculate the sosex contribution to the rpa energy
  public get_starting_guess                  ! CC specific: get the MP2 starting guess for a CC calculation
  public precondition_doubles_parallel       ! CC specific: preconditioning of doubles
  public precondition_doubles_unrest_parallel! CC specific: preconditioning of doubles

!#ifdef VAR_PGI
  ! tensor class functions workaround for PGI
  public :: tensor_get_nelms
  public :: tensor_get_mode
  public :: tensor_get_nlti
  public :: tensor_get_dims
  public :: tensor_get_tdim
  public :: tensor_get_tsze
  public :: tensor_local_tile_nelms
  public :: tensor_local_tile_ptr
  public :: tensor_local_tile_dims_idx
  public :: tensor_get_actd
  public :: tensor_get_amtd
  public :: tensor_get_ntpm
  public :: tensor_get_dims_idx
  public :: tensor_get_tdim_idx
  public :: tensor_get_ntpm_idx
  public :: tensor_get_offset
  public :: tensor_assoc
  public :: tensor_deassoc
  public :: tensor_identical
  public :: tensor_get_address
  public :: tensor_get_addresses
  public :: tensor_is_initialized
  public :: tensor_is_TiledDistributed
  public :: tensor_is_TiledReplicated
  public :: tensor_is_Dense
  public :: tensor_is_DenseReplicated
  public :: tensor_local_tile_gt
  public :: tensor_local_tile_dims
  public :: tensor_bcast_data
!#endif

  ! Atomic datatypes used in the tensor lib
  public tensor_int                 ! standard integer defined in the tensor library
  public tensor_standard_int                 ! standard integer defined in the tensor library
  public tensor_long_int                     ! long integer
  public tensor_dp                           ! double precision
  public tensor_mpi_kind                     ! special mpi kind integer -> equals the default integer of the mpi library
#ifdef VAR_MPI
  public INTD,INTL                           ! integer sizes for DIL tensor algebra (default, long)
#endif

  ! Only for testing and debugging
  public tensor_print_mem_info               ! print the current allocation status

  ! Auxiliary functions on the user level
  public get_symm_tensor_segmenting_simple   ! segmenting suggestion for tensors
  !public tensor_get_ntpm                     ! calculte the number of tiles per mode of a tensor 
  public get_tile_dim                        ! calculate the dimensions of a specific tile
  public tensor_set_global_segment_length    ! set the maximum length for a segment of a dimension in a tile
  public check_if_new_instance_needed        ! buffering maintenance: check if a new tile is required
  public find_free_pos_in_buf                ! buffering maintenance: get a free position in the buffer
  public find_tile_pos_in_buf                ! buffering maintenance: get the position of the tile in a buffer
  public assoc_ptr_to_buf                    ! associate a pointer to the specific portion of the buffer where a tile is stored
  public lspdm_init_global_buffer            ! initialize a global bg buffer to be used in the tensors
  public lspdm_free_global_buffer            ! free the global bg buffer
  public tensor_set_slave_c                  ! set the generic slave routine

  !TODO: Modify lsdalton to remove this
  public memory_deallocate_tensor_dense

  private


  !> Number of created arrays
  integer(tensor_long_int) :: ArraysCreated      = 0
  !> Number of destroyed arrays
  integer(tensor_long_int) :: ArraysDestroyed    = 0
  !> Number of created arrays
  integer(tensor_long_int) :: CreatedPDMArrays   = 0
  integer(tensor_long_int) :: DestroyedPDMArrays = 0


  
  !> TIMINGS
  real(tensor_dp) :: tensor_time_init = 0



  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2012
  !Intent: Convert a fortran array to a tensor and convert a tensor 
  !        to a fortran array depending on the order of the input 
  !        arguments
  interface tensor_convert
     module procedure tensor_conv_fort2tensor_wrapper1, &
                    & tensor_conv_fort2tensor_wrapper2, &
                    & tensor_conv_fort2tensor_wrapper3, &
                    & tensor_conv_fort2tensor_wrapper4, &
                    & tensor_conv_tensor2fort_wrapper1, &
                    & tensor_conv_tensor2fort_wrapper2, &
                    & tensor_conv_tensor2fort_wrapper3, &
                    & tensor_conv_tensor2fort_wrapper4
  end interface tensor_convert
  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2012
  !Intent: print the norm of a tensor or a fortan array
  interface print_norm
     module procedure print_norm_fort_wrapper1_nrm,&
        &print_norm_fort_wrapper2_nrm,&
        &print_norm_fort_wrapper3_nrm,&
        &print_norm_fort_wrapper4_nrm,&
        &tensor_print_norm_nrm,&
        &print_norm_fort_wrapper1_customprint,&
        &print_norm_fort_wrapper2_customprint,&
        &print_norm_fort_wrapper3_customprint,&
        &print_norm_fort_wrapper4_customprint,&
        &tensor_print_norm_customprint,&
        &print_norm_fort_nolen1_customprint,&
        &print_norm_fort_nolen2_customprint,&
        &print_norm_fort_nolen3_customprint,&
        &print_norm_fort_nolen4_customprint
  end interface print_norm

 
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface for zeroing a tensor 
!  interface tensor_zero
!     module procedure tensor_zero_old
!  end interface tensor_zero

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Initialize a tensor for a call from all nodes at the same time
!  interface tensor_ainit
!     module procedure tensor_ainit88,&
!                     &tensor_ainit84,&
!                     &tensor_ainit48,&
!                     &tensor_ainit44
!  end interface tensor_ainit


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Copy the data from one tensor to another
  interface tensor_cp_data
!     module procedure tensor_cp_data_normal
!#ifdef VAR_TENSOR_CLASS
     module procedure SweetTensor_cp_data,&
                    & tensor_cp_data_class
!#endif
  end interface tensor_cp_data

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Calculate general tensor contractions (internal contractions 
  !        are not suppoted yet)
  interface tensor_contract
     module procedure tensor_contract_symbolic_class,tensor_contract_class
  end interface tensor_contract

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface for tensor initializations
  interface tensor_init
     module procedure tensor_init_normal,&
                    & tensor_init_from_tensor
  end interface tensor_init

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2014
  !Intent: reorder a tenosor, DEPRECATED
  interface tensor_reorder
!     module procedure tensor_reorder_old
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_reorder_new
!#endif
  end interface tensor_reorder

contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   probably 2013
  !Intent: This subroutine initializes the tensor interface by setting 
  !        the required information in the tensor modules.
  !Input:
  !       -comm: the communicator to be used by the tensors, if a 
  !              non-mpi build is made this argument is not used and 
  !              may be given as tensor_comm_null
  !       -mem_ctr: optional external memory counter which is updated 
  !                 by the tensor lib
  !       -pdm_slaves_signal: an integer identifyier which is sent to 
  !                           the slaves when they are supposed to 
  !                           call pdm_tensor_sync
  subroutine tensor_initialize_interface(comm,mem_ctr,pdm_slaves_signal)
     implicit none
     integer(tensor_mpi_kind), intent(in)                   :: comm
     integer(tensor_long_int), intent(in), optional, target :: mem_ctr
     integer(tensor_int),      intent(in), optional :: pdm_slaves_signal

     integer(tensor_mpi_kind) :: me,ierr

     !Set the communicator
     call tensor_set_comm(comm)

     ! Set the error handler for rank "me". NOTE: tensor_get_rank can not be
     ! used here, since it uses the error handler
#ifdef VAR_MPI
     call mpi_comm_rank(comm,me,ierr)
#else
     me = 0
#endif
     call tensor_stack_init(me)

     !Set the memory counter
     if(present(mem_ctr)) call set_external_mem_ctr(mem_ctr)

     !Set the slaves signal to go to pdm_tensor_sync
     if(present(pdm_slaves_signal)) call set_signal_for_slaves(pdm_slaves_signal)

     !Initalize all counters
     call tensor_init_counters()

     !Initalize the persistent array where all tensors are stored
     call init_persistent_array()

#ifdef TENSORS_IN_LSDALTON
     !nullify pointers of the tensor internal bg_buf structure
     call tensor_free_bg_buf
#endif
  end subroutine tensor_initialize_interface


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   probably 2013
  !Intent: Finalize the tensor interface and free all counters
  subroutine tensor_finalize_interface()
     implicit none
     call tensor_stack_push("tensor_finalize_interface")

     ! free the persisten array
     call free_persistent_array()

     ! free all counters
     call tensor_free_counters()

     ! free the external memory counter
     if(associated(tensor_counter_ext_mem))call unset_external_mem_ctr()

     ! Free the error handler, pop the the current routine from the stack before
     call tensor_stack_pop()
     call tensor_stack_free()

  end subroutine tensor_finalize_interface

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   probably 2013
  !Intent: Set the global MPI message length used in the tensor library. All
  !        larger messages will be divided into several smaller messages
  !Input:
  !       -len: length of the max message in #elements TODO: implement this to
  !             be #bytes rather than #elements
  subroutine tensor_set_mpi_msg_len(len)
     implicit none
     integer(tensor_long_int) :: len
     TENSOR_MPI_MSG_LEN = len
  end subroutine tensor_set_mpi_msg_len

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Intent: Set the maximum length of a segment used for the construction of
  !        tiles
  !Input:
  !       -seg_len: length of the segment in #elements
  subroutine tensor_set_global_segment_length(seg_len)
     implicit none
     integer(tensor_long_int), intent(in) :: seg_len
     integer(tensor_mpi_kind) :: me, master
     integer(tensor_long_int) :: seg
     me     = 0
     master = 0
     seg    = seg_len

#ifdef VAR_MPI
     !get my rank
     call tensor_get_rank(me)

     !get the slaves
     if( me == 0 )then
        call pdm_tensor_sync(JOB_SET_TENSOR_SEG_LENGTH)
     endif
     !broadcast the segment length to the slaves
     call tensor_mpi_bcast(seg,master,tensor_work_comm)
#endif

     !a negative length does not make sense
     if( seg<=0 )then
        call tensor_status_quit("ERROR(tensor_set_global_segment_length): invalid length",-1)
     endif

     !setting the length
     print *,"SETTING LENGTH TO",seg
     tensor_segment_length_set  = .true.
     tensor_segment_length      = seg

  end subroutine tensor_set_global_segment_length

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Intent: setting the tensor lib to debug mode
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_debug_mode_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(tensor_mpi_kind) :: me
     me = 0
#ifdef VAR_MPI
     !get my rank
     call tensor_get_rank(me)
     if( me == 0 .and. call_slaves )then
        call pdm_tensor_sync(JOB_SET_TENSOR_DEBUG_TRUE)
     endif
#endif

     !setting debug mode
     tensor_debug_mode  = .true.
     tensor_always_sync = .true.
  end subroutine tensor_set_debug_mode_true

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Intent: Always synchronize the nodes after an operation for debugging
  !        purposes
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_always_sync_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(tensor_mpi_kind) :: me
     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)
     if( me == 0 .and. call_slaves )then
        call pdm_tensor_sync(JOB_SET_TENSOR_ALWAYS_SYNC_TRUE)
     endif
#endif

     tensor_always_sync = .true.
  end subroutine tensor_set_always_sync_true

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Intent: Set tensor lib that the the dil backend for contractions is enabled
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_dil_backend_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(tensor_mpi_kind) :: me
     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)
     if( me == 0.and. call_slaves )then
        call pdm_tensor_sync(JOB_SET_TENSOR_BACKEND_TRUE)
     endif
#endif
     tensor_contract_dil_backend = alloc_in_dummy !works only with MPI-3
  end subroutine tensor_set_dil_backend_true

  !Author: Dmitry Liakh
  !Intent: Set dil backend
  subroutine tensor_set_dil_backend(lv)
   implicit none
   logical, intent(in):: lv
   tensor_contract_dil_backend=(lv.and.alloc_in_dummy) !works only with MPI-3
  end subroutine tensor_set_dil_backend


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: add a scaled array to another array. The data may have 
  !        different distributions in the two arrays to be added.
  !        adding according to x = (a *) x + b * y where a is optional
  !Input:
  !       -b: scaling factor for y
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from x to match y  (x -> y)
  !       -DataAsync: do remote updates from the calling node
  !       -force_sync: synchronize the nodes after the operation, this
  !                    argument is ignored for if DataAsync=.true.
  !Output:
  !       -x:   result tensor
  !       -buf: buffer information
  subroutine tensor_add(x,b,y,a,order,buf,DataAsync,force_sync)
     implicit none
     type(tensor), intent(inout)        :: x
     type(tensor), intent(in)           :: y
     real(tensor_dp),  intent(in)           :: b
     integer,          intent(in),    optional :: order(:)
     real(tensor_dp),  intent(in),    optional :: a
     type(buffer_spec),intent(inout), optional :: buf
     logical, intent(in) ,optional         :: DataAsync,force_sync

#ifdef VAR_TENSOR_CLASS
     class(BasicTensor), pointer :: T1, T2
     call tensor_stack_push("tensor_add")

     T1 => x%p
     T2 => y%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_add(T1,b,T2,a=a,order=order,buf=buf,DataAsync=DataAsync,force_sync=force_sync)

        end select
     end select
#endif

     call tensor_stack_pop()
  end subroutine tensor_add

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: add a scaled array to another array. The data may have 
  !        different distributions in the two arrays to be added.
  !        adding according to x = (a *) x + b * y where a is optional
  !Input:
  !       -b: scaling factor for y
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from x to match y  (x -> y)
  !       -DataAsync: do remote updates from the calling node
  !       -force_sync: synchronize the nodes after the operation, this
  !                    argument is ignored for if DataAsync=.true.
  !Output:
  !       -x:   result tensor
  !       -buf: buffer information
  subroutine SweetTensor_add(x,b,y,a,order,buf,DataAsync,force_sync)
     implicit none
     !> array input, this is the result array with overwritten data
     class(SweetTensor), intent(inout) :: x
     !> array to add
     class(SweetTensor), intent(in)    :: y
     !> scaling factor for array y
     real(tensor_dp),intent(in) :: b
     !> order the second array such that it fits the first
     integer, intent(in), optional :: order(x%mode)
     !> optional argument to scale x on the fly
     real(tensor_dp), intent(in), optional :: a
     type(buffer_spec), optional           :: buf
     logical, intent(in) ,optional         :: DataAsync, force_sync
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: pre1
     integer :: ti,i,nel,o(x%mode), ro(x%mode)
     logical :: UpdateFullTensorFromOneNode
     call tensor_stack_push("SweetTensor_add")

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     pre1 = 1.0E0_tensor_dp
     if(present(a))pre1 = a

     UpdateFullTensorFromOneNode=.false.
     if(present(DataAsync))UpdateFullTensorFromOneNode=DataAsync


     if(x%mode/=y%mode)call tensor_status_quit("ERROR(SweetTensor_add): modes of arrays not compatible",-1)

     do i=1,x%mode
        if(present(order))then
           o(i) = order(i)
        else
           o(i) = i
        endif
        if(x%dims(o(i)) /= y%dims(i))call tensor_status_quit("ERROR(SweetTensor_add): dims of arrays not &
           &compatible (with the given order)",-1)
     enddo
     do i = 1, x%mode
        ro(o(i)) = i
     enddo


     select type(x)

     class is (DenseTensor)

        select type(y)
        class is (DenseTensor)

           if( x%mode == 1 .or. .not.present(order))then
              if(present(a))then
                 if(a==0.0E0_tensor_dp)then
                    !$omp workshare
                    x%p = 0.0E0_tensor_dp
                    !$omp end workshare
                 else if(a/=1.0E0_tensor_dp)then
                    call dscal(int(x%nelms),a,x%p,1)
                 endif
              endif
              call daxpy(int(x%nelms),b,y%p,1,x%p,1)
           else
              call array_reorder(b,y%p,y%dims,ro,pre1,x%p)
           end if

#ifdef VAR_MPI

        type is (TiledDistributedTensor)

           call TiledDistributedTensor_gather(b,y,pre1,x%p,x%nelms,order=ro,buf=buf)

#endif

        class default
           call tensor_status_quit("ERROR(SweetTensor_add):not yet implemented y%itype 1",lspdm_stdout)
        end select

#ifdef VAR_MPI
     type is (TiledDistributedTensor)

        select type(y)
        class is (DenseTensor)

        if( UpdateFullTensorFromOneNode )then
           call TiledDistributedTensor_scatter(b,y%p,pre1,x,y%nelms,buf=buf)
        else
           call PDMTensor_add_par(pre1,x,b,y,o,buf=buf,force_sync=force_sync)
        endif

        class is (TiledDistributedTensor)

           call PDMTensor_add_par(pre1,x,b,y,o,buf=buf,force_sync=force_sync)

        class default
           call tensor_status_quit("ERROR(SweetTensor_add):not yet implemented y%itype 2",lspdm_stdout)
        end select

#endif

     class default
           call tensor_status_quit("ERROR(SweetTensor_add):not yet implemented x%itype",lspdm_stdout)
     end select


#ifdef VAR_MPI
     select type(x)
     type is (DenseReplicatedTensor)
        call DenseReplicatedTensor_sync(x)
     end select
#endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_stack_pop()
  end subroutine SweetTensor_add


  !Author: Patrick Ettenhuber (based on Thomas Kjaergaads implementation)
  !Intent: a scaled diagonal matrix d times a matrix y is added to a scaled
  !        matrix a*x according to x = (a *) x + b * d * y where a is optional
  !Input:
  !       -x: result tensor
  !       -b: scaling factor for y
  !       -d: diagonal matrix
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from y to match x  (y -> x) (here
  !               only transposition)
  subroutine tensor_dmul(x,b,d,y,a,order)
     implicit none
     !> array input, this is the result array with overwritten data
     type(tensor),intent(inout) :: x
     !> array to add
     type(tensor),intent(in) :: y
     !> scaling factor for array y
     real(tensor_dp),intent(in) :: b,d(:)
     !> order the second array such that it fits the first
     integer, intent(in), optional :: order(:)
     !> optional argument to scale x on the fly
     real(tensor_dp), intent(in), optional :: a
     class(BasicTensor), pointer :: T1, T2

     T1 => x%p
     T2 => y%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_dmul(T1,b,d,T2,a=a,order=order)

        end select
     end select

  end subroutine tensor_dmul

  !Author: Patrick Ettenhuber (based on Thomas Kjaergaads implementation)
  !Intent: a scaled diagonal matrix d times a matrix y is added to a scaled
  !        matrix a*x according to x = (a *) x + b * d * y where a is optional
  !Input:
  !       -x: result tensor
  !       -b: scaling factor for y
  !       -d: diagonal matrix
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from y to match x  (y -> x) (here
  !               only transposition)
  subroutine SweetTensor_dmul(x,b,d,y,a,order)
     implicit none
     !> array input, this is the result array with overwritten data
     class(SweetTensor),intent(inout) :: x
     !> array to add
     class(SweetTensor),intent(in) :: y
     !> scaling factor for array y
     real(tensor_dp),intent(in) :: b,d(:)
     !> order the second array such that it fits the first
     integer, intent(in), optional :: order(x%mode)
     !> optional argument to scale x on the fly
     real(tensor_dp), intent(in), optional :: a
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: pre2
     integer :: ti,i,nel,o(x%mode),m,n
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     pre2 = 1.0E0_tensor_dp
     if(present(a))pre2 = a

     if(x%mode /= 2) call tensor_status_quit("ERROR(SweetTensor_dmul): only implemented for mode 2 tensors",-1)

     if(x%mode/=y%mode)call tensor_status_quit("ERROR(SweetTensor_dmul): modes of arrays not compatible",-1)

     do i=1,x%mode
        if(present(order))then
           o(i) = order(i)
        else
           o(i) = i
        endif
        if(x%dims(i) /= y%dims(o(i)))call tensor_status_quit("ERROR(SweetTensor_dmul): dims of arrays not &
           &compatible (with the given order)",-1)
     enddo


     select type(x)

     class is (DenseTensor)

        select type(y)
        class is (DenseTensor)

           n = x%dims(1)
           m = x%dims(2)

           if(abs(pre2)<1.0E-15)then
              x%p = 0.0E0_tensor_dp
           else if(abs(pre2-1.0E0_tensor_dp)>1.0E-15)then
              call dscal(x%nelms,pre2,x%p,1)
           endif

           if (o(1) == 1 .and. o(2) == 2) then

              do i=1,n
                 call daxpy(m,b*d(i),y%p(i),n,x%p(i),n)
              enddo

           else if (o(1)==2 .and. o(2)==1) then

              do i=1,m
                 call daxpy(n,b*d(i),y%p(n*(i-1)+1),1,x%p(i),m)
              enddo
           else
              call tensor_status_quit("ERROR(SweetTensor_dmul): wrong order",-1)
           end if


        class default
           call tensor_status_quit("ERROR(SweetTensor_dmul): not yet implemented type y",lspdm_stdout)
        end select

#ifdef VAR_MPI
     type is (TiledDistributedTensor)

        select type(y)
        type is (TiledDistributedTensor)

           call TiledDistributedTensor_dmul_par(pre2,x,b,d,y,o)

        class default
           call tensor_status_quit("ERROR(SweetTensor_dmul):not yet implemented y type 2",lspdm_stdout)
        end select

#endif
     class default
           call tensor_status_quit("ERROR(SweetTensor_dmul):not yet implemented x type",lspdm_stdout)
     end select

#ifdef VAR_MPI
     select type(x)
     type is (DenseReplicatedTensor)
        call DenseReplicatedTensor_sync(x)
     end select
#endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  end subroutine SweetTensor_dmul

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Intent: Transform the basis of each mode of all input tensors
  !Input: -> see the respective input arguments below
  subroutine tensor_transform_basis(U,nus,tens,whichU,t,maxtensmode,ntens,bg)
     implicit none
     !> specify the number of thensors that should be transformed
     integer, intent(in) :: ntens,nus,maxtensmode
     !list of which index of the trafo matrices to contract with the tensor index
     integer, intent(in) :: t(maxtensmode,ntens)
     ! list of which u to use to contract with the tensor index
     integer, intent(in) :: whichU(maxtensmode,ntens)
     !this contains the transformation matrices
     type(tensor), intent(in) :: U(nus)
     !this contains the tensors
     type(tensor), target, intent(in) :: tens(ntens)
     !use bg buf for temp alloc
     logical, intent(in), optional :: bg

     !internal variables
     integer :: itens, imode, it_mode, isort
     integer :: ord(maxtensmode)
     type(tensor), target :: AUX
     type(tensor), pointer :: AUX1, AUX2
     real(tensor_dp), parameter :: p10 = 1.0E0_tensor_dp
     real(tensor_dp), parameter :: p00 = 0.0E0_tensor_dp
     call tensor_stack_push("tensor_transform_basis")

     do itens=1,ntens

        it_mode = tensor_get_mode(tens(itens))


        !initialize a tensor that has exactly the same type and distribution as
        !the one that should be tansformed
        call tensor_init(AUX, tensor_get_dims(tens(itens)), &
           & Ttype = tensor_get_type(tens(itens)), &
           & Atype = tensor_get_access_type(tens(itens)), &
           & tdim  = tensor_get_tdim(tens(itens)), &
           & fo    = tensor_get_offset(tens(itens)), &
           & bg    = bg ) 


        do imode = 1, it_mode

           do isort = 1, it_mode
              if(isort == imode)then
                 ord(isort) = 1
              else if(isort < imode )then
                 ord(isort) = isort+1
              else if(isort > imode )then
                 ord(isort) = isort
              endif
           enddo

           !USE ALIASES FOR THE ACTUAL CONTRACTION
           if( mod(imode,2) == 0)then
              AUX1 => AUX
              AUX2 => tens(itens)
           else
              AUX1 => tens(itens)
              AUX2 => AUX
           endif

           call tensor_contract_class(p10,U(whichU(imode,itens)),AUX1,[t(imode,itens)],&
              &[imode],1,p00,AUX2,ord(1:it_mode),force_sync=.true.)

        enddo

        call tensor_free(AUX)
     enddo

     call tensor_stack_pop()
  end subroutine tensor_transform_basis


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: add a scaled array to another array. The data may 
  !        have different distributions in the two arrays.
  !        adding according to A = alpha * A * B 
  !Input:
  !       -B: second tensor of the product
  !       -alpha: scaling factor for the result
  !       -order: optional reorder argument from A to match B  (A -> B)
  !Output:
  !       -A: result tensor
  subroutine tensor_hmul(alpha,A,B,order)
     implicit none
     real(tensor_dp),intent(in) :: alpha
     type(tensor),intent(inout) :: A
     type(tensor),intent(in)    :: B
     integer, intent(in), optional  :: order(:)
     class(BasicTensor), pointer :: T1, T2
     call tensor_stack_push("tensor_hmul")

     T1 => A%p
     T2 => B%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_hmul(alpha,T1,T2,order=order)

        end select
     end select

     call tensor_stack_pop()
  end subroutine tensor_hmul

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: add a scaled array to another array. The data may have different
  !        distributions in the two arrays to be added.
  !        adding according to A = alpha * A * B 
  !Input:
  !       -A: result tensor
  !       -B: second tensor of the product
  !       -alpha: scaling factor for the result
  !       -order: optional reorder argument from A to match B  (A -> B)
  subroutine SweetTensor_hmul(alpha,x,y,order)
     implicit none
     !> scaling factor 
     real(tensor_dp),intent(in) :: alpha
     !> array input, this is the result array with overwritten data
     class(SweetTensor), intent(inout) :: x
     !> array to add
     class(SweetTensor), intent(in)    :: y
     !> order the second array such that it fits the first
     integer, intent(in), optional :: order(x%mode)
     real(tensor_dp),pointer :: xp(:), yp(:)
     real(tensor_dp) :: pre1
     integer :: ti,i,nel,o(x%mode), ro(x%mode), m
     integer :: mx(x%mode), my(y%mode), xm
     integer :: xd(x%mode), yd(y%mode), ym
     logical :: simple_order
     integer(tensor_long_int) :: nelms
     call tensor_stack_push("SweetTensor_hmul")

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     pre1 = alpha

     if(x%mode/=y%mode)call tensor_status_quit("modes of arrays not compatible",-1)

     simple_order = .true.
     do i=1,x%mode
        if(present(order))then
           o(i) = order(i)
           if( o(i) /= i ) simple_order = .false.
        else
           o(i) = i
        endif
        if(x%dims(o(i)) /= y%dims(i))call tensor_status_quit("dims of arrays not &
           &compatible (with the given order)",-1)
     enddo
     do i = 1, x%mode
        ro(o(i)) = i
     enddo


     select type(x)

     class is (DenseTensor)

        select type(y)
        class is (DenseTensor)
           xp => x%p
           yp => y%p

           nelms = x%nelms

           xd = x%dims
           yd = y%dims

           xm = x%mode
           ym = y%mode

           if( simple_order )then
              !omp parallel do default(none) private(i) shared(xp,yp,nelms,pre1,nelms)
              do i = 1, nelms
                 xp(i) = pre1*xp(i)*yp(i)
              end do
              !omp end parallel do
           else
              !$omp parallel do default(none) private(i,mx,my) shared(xp,yp,xd,yd,xm,ym,o,pre1,nelms)
              do i = 1, nelms
                 call get_midx(i,mx,xd,xm)
                 do m=1,xm
                    my(m)=mx(o(m))
                 enddo

                 xp(i) = pre1*xp(i)*yp(get_cidx(my,yd,ym))
              end do
              !$omp end parallel do
           endif

        class is (TiledTensor)

           call tensor_warning("needs to be implemented efficiently for tiled tensors")

           if( simple_order )then
              do i = 1, x%nelms
                 call get_midx(i,my,x%dims,x%mode)
                 x%p(i) = pre1*x%p(i)*TiledTensor_get_element(y,my)
              end do
           else

              do i = 1, x%nelms
                 call get_midx(i,mx,x%dims,x%mode)
                 do m=1,x%mode
                    my(m)=mx(o(m))
                 enddo

                 x%p(i) = pre1*x%p(i)*TiledTensor_get_element(y,my)
              end do
           endif

        class default
           call tensor_status_quit("not yet implemented y type",lspdm_stdout)
        end select

#ifdef VAR_MPI
     type is (TiledDistributedTensor)

        select type(y)
        class is (SweetTensor)

           call PDMTensor_hmul_par(pre1,x,y,o)

        class default
           call tensor_status_quit("not yet implemented y%itype 2",lspdm_stdout)
        end select

#endif
     class default
           call tensor_status_quit("not yet implemented x%itype",lspdm_stdout)
     end select


#ifdef VAR_MPI
     select type(x)
     type is (DenseReplicatedTensor)
        call DenseReplicatedTensor_sync(x)
     end select
#endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
     call tensor_stack_pop()
  end subroutine SweetTensor_hmul

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !        Dmitry I. Lyakh (MPI-3 DIL backend)
  !Date:   beginning 2014
  !Intent: General tensor contraction of the type 
  !        C = pre1 * A * B + pre2*C
  !Input:
  !       - pre1 : the scaling factor for A*B
  !       - A :    tensor A
  !       - B :    tensor B
  !       - m2cA : modes to contract in tensor A (matiching modes in 
  !                sequence with m2cB)
  !       - m2cB : modes to contract in tensor B (matching modes in 
  !                sequence with m2cA)
  !       - nm2c : number of modes to contract = length of m2cA 
  !                and m2cB
  !       - pre2     : the scaling factor for C
  !       - order    : reorder argument for C after the contraction. 
  !                    The reordering is chosen with respect to the 
  !                    hypothecial C ordering that occurs when 
  !                    eliminating the contracted indices from A*B. For 
  !                    example in the contraction A(cdij)*B(cbda) we 
  !                    would eliminate c and d, giving the hypthetical 
  !                    ordering (ijba) which is the basis for the order 
  !                    argument. If C(abij) is wanted, order=[4,3,1,2]
  !       - force_sync : synchronize all nodes after the contraction 
  !Output:
  !       - buf  : optional buffer specification
  !       - C    : result tensor
  subroutine tensor_contract_class(pre1,A,B,m2cA,m2cB,nm2c,pre2,C,&
        &order,buf,force_sync)
     implicit none
     type(tensor), intent(in)     :: A,B
     type(tensor), intent(inout)  :: C
     real(tensor_dp),  intent(in) :: pre1,pre2
     integer,          intent(in) :: nm2c
     integer,          intent(in) :: m2cA(nm2c), m2cB(nm2c)
     integer,                       intent(in),    optional :: order(:)
     type(buffer_spec),             intent(inout), optional :: buf
     logical,                       intent(in),    optional :: force_sync
     real(tensor_dp), pointer      :: w(:)
     integer(tensor_long_int) :: ws
     call tensor_stack_push("tensor_contract_class")

     if(present(buf))then
        call tensor_buffer_spec_set(buf,[1_tensor_long_int],outsize=ws,p1=w)
        call tensor_contract_cp(pre1,A%p,B%p,m2cA,m2cB,nm2c,pre2,C%p,order=order,wrk=w,iwrk=ws,force_sync=force_sync)
        call tensor_buffer_spec_unset(buf)
     else
        call tensor_contract_cp(pre1,A%p,B%p,m2cA,m2cB,nm2c,pre2,C%p,order=order,force_sync=force_sync)
     endif

     call tensor_stack_pop()
  end subroutine tensor_contract_class

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !        Dmitry I. Lyakh (MPI-3 DIL backend)
  !Date:   beginning 2014
  !Intent: General tensor contraction of the type 
  !        C = pre1 * A * B + pre2*C
  !Input:
  !       - pre1 : the scaling factor for A*B
  !       - A :    tensor A
  !       - B :    tensor B
  !       - m2cA : modes to contract in tensor A (matiching modes in 
  !                sequence with m2cB)
  !       - m2cB : modes to contract in tensor B (matching modes in 
  !                sequence with m2cA)
  !       - nmodes2c : number of modes to contract = length of m2cA 
  !                    and m2cB
  !       - pre2     : the scaling factor for C
  !       - order    : reorder argument for C after the contraction. 
  !                    The reordering is chosen with respect to the 
  !                    hypothecial C ordering that occurs when 
  !                    eliminating the contracted indices from A*B. For 
  !                    example in the contraction A(cdij)*B(cbda) we 
  !                    would eliminate c and d, giving the hypthetical 
  !                    ordering (ijba) which is the basis for the order 
  !                    argument. If C(abij) is wanted, order=[4,3,1,2]
  !       - iwrk : optional lenght of the working space
  !       - force_sync : synchronize all nodes after the contraction 
  !Output:
  !       - wrk  : optional working space
  !       - C    : result tensor
  subroutine tensor_contract_cp(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,&
        &order,wrk,iwrk,force_sync)
     implicit none
     class(BasicTensor), intent(in)    :: A,B
     class(BasicTensor), intent(inout) :: C
     real(tensor_dp),    intent(in)    :: pre1,pre2
     integer,            intent(in)    :: nmodes2c
     integer,            intent(in)    :: m2cA(nmodes2c), m2cB(nmodes2c)
     integer,                       intent(in),    optional :: order(:)
     real(tensor_dp),               intent(inout), optional :: wrk(:)
     integer(tensor_long_int), intent(in),    optional :: iwrk
     logical,                       intent(in),    optional :: force_sync
     call tensor_stack_push("tensor_contract_cp")

     select type(A)
     class is (SweetTensor)
        select type(B)
        class is (SweetTensor)
           select type(C)
           class is (SweetTensor)
              call tensor_contract_class_sweet(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,&
                    &order=order,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
           class default
              call tensor_status_quit("C needs to be class SweetTensor",-1)
           end select
        class default
           call tensor_status_quit("B needs to be class SweetTensor",-1)
        end select
     class default
        call tensor_status_quit("A needs to be class SweetTensor",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_contract_cp

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   beginning 2014
  !Intent: General tensor contraction of the type 
  !        C = pre1 * A * B + pre2*C
  !        This provides a simple interface to the the tensor contract 
  !        routines via a contraction pattern given as a string. E.g. 
  !        we may specify a contraction as 
  !        C(ijkl) += alpha* A(i,alpha,k,beta) * B(j,beta,alpha,l)
  !        where both, comma separated lists (i,alpha,k,beta) and 
  !        strings of idices (ijkl) may be used. If C is to be scaled 
  !        we may use "=" instead of the update operator "+=" and add 
  !        + beta*C(ijkl) to the contraction specification. Note
  !        that alpha and beta are interchangable
  !Input:
  !       - contract_spec : the contraction specification as 
  !                         exemplified above
  !       - A :    tensor A, right argument 1
  !       - B :    tensor B, right argument 2
  !       - alpha: optional, the alpha prefactor, default : 1.0
  !       - beta:  optional, the beta prefactor,  default : 1.0
  !       - force_sync : synchronize all nodes after the contraction
  !Output:
  !       - buf  : buffer specification
  !       - err  : optional error code
  !       - C    : result tensor, left argument
  subroutine tensor_contract_symbolic_class(C,contract_spec,A,B,&
     &alpha,beta,err,force_sync,buf)
     implicit none
     type(tensor), intent(inout)  :: C
     character*(*),    intent(in) :: contract_spec
     type(tensor), intent(in)     :: A,B
     integer,           intent(out),   optional :: err
     real(tensor_dp),   intent(in),    optional :: alpha,beta
     logical,           intent(in),    optional :: force_sync
     type(buffer_spec), intent(inout), optional :: buf

     !internal variables (PETT)
     integer :: i,j, pos_eq, first, last
     integer :: lleft_p,  lright_p
     integer :: r1left_p, r1right_p
     integer :: r2left_p, r2right_p
     integer :: r3left_p, r3right_p
     real(tensor_dp) :: pre1,pre2
     integer :: left_arg_len
     character, pointer :: left1_order(:), left2_order(:), right1_order(:), right2_order(:)
     character(5), parameter:: alpha_s = 'alpha'
     character(4), parameter:: beta_s  = 'beta'
     integer :: argC_pl, argC_pr, alpha_p, beta_p, eq_p
     integer :: k,l,m,n, offs, idxs, r,s, nfree, ncontr, strlen
     integer :: nlpar, nrpar, neqs, npar, sublen, isearch, jsearch
     integer :: maxcharlen, maxcharlenA, maxcharlenB, maxcharlenC
     integer :: lcontr_par(2), rcontr_par(2), lfree_par(2), rfree_par(2)
     character, pointer :: spec(:), str(:), arg_idx(:,:)
     character(len(contract_spec)+1) :: cspec, cstr, dstr, estr
     character(len(contract_spec)+1) :: left_arg_label, right1_arg_label, right2_arg_label
     integer, pointer :: left_par_pos(:), right_par_pos(:), idx(:)
     logical :: stands_with, comm_s,  comm_sA, comm_sB, comm_sC, check_left, check_right
     integer, pointer :: cmA(:), cmB(:), ordC(:)
     integer :: nm2c
     logical :: foundRight
     call tensor_stack_push("tensor_contract_symbolic_class with:"//contract_spec)

     if(present(err)) err = 0


     ! we assume that the order of tensors reference in the input string is C=1, A=2 and B=3

     ! Remove blank characters from input string and adjust l to new length
     l = 0; j = 0
     do i =1, len(contract_spec); if( contract_spec(i:i) /= ' ' ) l = l + 1; enddo
     call tensor_alloc_mem(spec,l); call tensor_alloc_mem(idx,l); call tensor_alloc_mem(str,l)
     do i =1, len(contract_spec)
        if( contract_spec(i:i) /= ' ' )then
           j = j + 1
           spec(j:j) = contract_spec(i:i)
        endif
     enddo

     ! align spec and cspec and work with whatever is more convenient
     write(cspec,*) spec
     cspec = adjustl(cspec)
     
     pre1 = 1.0E0_tensor_dp

     ! sanity check: the number of openened and closed parenthesis has to match,
     ! and continue only using npar as the number of consistently closed
     ! parenthesis
     nlpar = count( spec == '(' ); nrpar = count( spec == ')' )
     if( nlpar < 3 )then
        call tensor_status_quit("not enough index bearing arguments",4884)
     endif
     if( nlpar > 4 )then
        call tensor_status_quit("too many index bearing arguments",4884)
     endif
     if( nlpar /= nrpar)then
        call tensor_status_quit("unbalanced parenthesis",4884)
     endif
     npar = nlpar
     call tensor_alloc_mem(left_par_pos,npar); call tensor_alloc_mem(right_par_pos,npar)

     ! find the equal sign to split left from right arguments
     neqs = count( spec == '=' )
     if( neqs /= 1 )then
        call tensor_status_quit("exactly one equal sign allowed/necessary",4884)
     endif
     idx = index( spec, '=' ); do i = 1,l; if (idx(i)==1)then; eq_p = i; exit; endif; enddo

     ! find the arguments in the input string
     idx = index( spec, '(' ); j=0; do i = 1,l; if (idx(i)==1)then; j = j + 1; left_par_pos(j)  = i; endif; enddo
     idx = index( spec, ')' ); j=0; do i = 1,l; if (idx(i)==1)then; j = j + 1; right_par_pos(j) = i; endif; enddo

     ! define the index strings for all arguments, find out whether to use ","
     ! comma separated or character indices for the lists and transform them
     ! into the internal index format
     maxcharlenA = 1; maxcharlenB = 1; maxcharlenC = 1
     alpha_p     = 0; beta_p      = 0

     ! check that no alpha or beta is specified for the left argument (excpet in
     ! the parenthesis)
     write(cstr,*) spec(1:left_par_pos(1)),spec(right_par_pos(1):eq_p)
     if( index( trim(cstr), alpha_s ) /= 0 ) then
        call tensor_status_quit("alpha not allowd on the left side of =",4884)
     endif
     if( index( trim(cstr), beta_s ) /= 0 ) then
        call tensor_status_quit("beta not allowd on the left side of =",4884)
     endif

     lfree_par = 0; rfree_par = 0
     ncontr = 0; nfree = 0
     do i = 1, npar

        maxcharlen = 1

        if( left_par_pos(i)>=right_par_pos(i) ) then
           call tensor_status_quit("something went wrong finding the parenthesis",4884)
        endif

        ! If a comma is detected between the parenthesis we assume a comma
        ! separated list for the  parenthesis
        comm_s = any( spec(left_par_pos(i):right_par_pos(i)) == "," ) 
        if( comm_s ) then
           ! use a comma separated list 
           sublen = right_par_pos(i)-left_par_pos(i)-1
           idx(1:sublen) = index(spec(left_par_pos(i)+1:right_par_pos(i)-1),',')
           k = 0; idxs = 1
           do j = 1,sublen
              if( idx(j) == 0 )then
                 k = k + 1
                 maxcharlen = max(maxcharlen,k)
              else
                 k = 0
                 idxs = idxs + 1
              endif
           enddo
        else
           ! use the indices given as a string
           idxs = right_par_pos(i)-left_par_pos(i)-1
        endif

        ! extract the string between two parenthesis to check for the presence of alpha or beta
        r = right_par_pos(i)
        if( i < npar)then
           s = left_par_pos(i+1)
        else
           s = l
        endif
        write(cstr,*) spec( r : s )

        ! check alpha input sanity
        j = index( trim(cstr), alpha_s )
        if( j /= 0 )then
           if( alpha_p /= 0)then
              call tensor_status_quit("prefactor alpha may only appear once",4884)
           endif
           alpha_p = r + j
        endif

        ! check beta input sanity
        j = index( trim(cstr), beta_s )
        if( j /= 0 )then
           if( beta_p /= 0)then
              call tensor_status_quit("prefactor beta may only appear once",4884)
           endif
           beta_p = r + j
        endif

        ! Identify the parenthesis that specify the contraction
        stands_with = .false.

        if(i>1)then
           check_left = .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '=' ) )
           check_left = check_left .and. .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '+' ) )
           check_left = check_left .and. .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '-' ) )
        else
           check_left = .false.
        endif
        if(i<npar)then
           check_right = .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '=' ) )
           check_right = check_right .and. .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '+' ) )
           check_right = check_right .and. .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '-' ) )
        else
           check_right = .false.
        endif
        stands_with = check_left .or. check_right

        if( stands_with ) then
           ncontr = ncontr + 1
           if( ncontr > 2 )then
              call tensor_status_quit("too many arguments for the contraction",4884)
           endif
           lcontr_par(ncontr) = left_par_pos(i); rcontr_par(ncontr) = right_par_pos(i)
           if( ncontr == 1) then
              if( idxs /= tensor_get_mode(A) )then
                 call tensor_status_quit("the argument and the input tensor for A have different modes",488)
              endif
              maxcharlenA = maxcharlen; comm_sA     = comm_s
           else
              if( idxs /= tensor_get_mode(B) )then
                 call tensor_status_quit("the argument and the input tensor for B have different modes",488)
              endif
              maxcharlenB = maxcharlen; comm_sB     = comm_s
           endif
        else
           nfree = nfree + 1
           if( nfree > 2 )then
              call tensor_status_quit("only one additional tensor for addition from the right",488)
           endif
           if( nfree == 2 .and. maxcharlen /= maxcharlenC)then
              call tensor_status_quit(" wrong input for the indices in C",488)
           endif
           lfree_par(nfree) = left_par_pos(i)
           rfree_par(nfree) = right_par_pos(i)
           if( idxs /= tensor_get_mode(C) )then
              call tensor_status_quit(" the argument and the input tensor for C have different modes",488)
           endif
           maxcharlenC = maxcharlen
           comm_sC     = comm_s
        endif

     enddo

     if( (alpha_p /= 0 .and. .not. present(alpha)) .or. (alpha_p == 0 .and. present(alpha)))then
        call tensor_status_quit("inconsistent string/input for alpha",4884)
     endif
     if( (beta_p /= 0 .and. .not. present(beta)) .or. (beta_p == 0 .and. present(beta)))then
        call tensor_status_quit("inconsistent string/input for beta",4884)
     endif

     if(ncontr/=2)then
        call tensor_status_quit("something wrong with the contraction specification",4884)
     endif

     ! get the index strings
     call tensor_alloc_mem(left1_order,  maxcharlenC*tensor_get_mode(C))
     call get_internal_order(spec(lfree_par(1)+1:rfree_par(1)-1),left1_order, maxcharlenC, int(tensor_get_mode(C)))

     ! check whether the orders of C coincide
     if( nfree == 2 )then
        call tensor_alloc_mem(left2_order,  maxcharlenC*tensor_get_mode(C))
        call get_internal_order(spec(lfree_par(2)+1:rfree_par(2)-1),left2_order, maxcharlenC, int(tensor_get_mode(C)))
        write(cstr,*)left1_order; write(dstr,*)left2_order
        if( trim(cstr) /= trim(dstr) )then
           call tensor_status_quit("C has to have the same order left and right of =",4884)
        endif
        call tensor_free_mem(left2_order)
     endif

     ! define the left argument name
     left_arg_len = left_par_pos(1) - 1

     write(left_arg_label,*) spec(1:left_arg_len)
     left_arg_label = adjustl(left_arg_label)

     ! check if the label of C occurs once more in the string besides being left argument
     argC_pl    = index( cspec, trim(left_arg_label) )
     argC_pr    = index( cspec, trim(left_arg_label), back=.true. )
     n          = 0
     foundRight = .false.

     do while (argC_pr /= argC_pl)
        m = argC_pr !store the value for argC_pr

        ! check whether the label on the right hand side was really the label we have been looking for
        isearch = argC_pr; jsearch = argC_pr; do while( isearch <= l .and. spec(isearch)/='('); isearch = isearch + 1; end do
        do while( spec(jsearch)/=')'.and.&
                 &spec(jsearch)/='*'.and.&
                 &spec(jsearch)/='+'.and.&
                 &spec(jsearch)/='-'.and.&
                 &spec(jsearch)/='='.and.jsearch>0)
           jsearch=jsearch - 1
        enddo
        ! See if it really is the label for c by comparing the lengths
        jsearch    = jsearch + 1
        foundRight = (argC_pr /= argC_pl) .and. (isearch - jsearch == left_arg_len)
        
        if(foundRight) n = n + 1

        !find the next in the shortened string
        argC_pr = index( cspec(1:argC_pr-1), trim(left_arg_label), back=.true. )
     enddo

     if( foundRight ) argC_pr = m

     if( n>1 ) call tensor_status_quit("label for C identified more than once to the right of =",4884)

     if( nfree==2 .and. argC_pr==argC_pl)then
        call tensor_status_quit("labels for C left and right do not match",4884)
     endif

     ! check how to update or overwrite the left argument
     if( spec(eq_p-1) == "+" )then

        if(  argC_pr > 1 )then
           call tensor_status_quit("update specification douplicated by += and additional specification of C",4884)
        endif

        ! Update
        pre2 = 1.0E0_tensor_dp

     else

        if( foundRight )then

           ! Scaled addition
           pre2 = 1.0E0_tensor_dp

           ! check if argument C is disconnnected from alpha or beta  by one of the critical characters
           ! check alpha
           if( alpha_p /= 0 )then
              stands_with = .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '=' ) 
              stands_with = stands_with .and. .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '+' )
              stands_with = stands_with .and. .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '-' ) 
              if( stands_with) pre2 = pre2 * alpha
           endif

           ! check beta
           if( beta_p /= 0 )then
              stands_with = .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '=' )
              stands_with = stands_with .and. .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '+' )
              stands_with = stands_with .and. .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '-' )
              if( stands_with) pre2 = pre2 * beta
           endif

        else

           ! overwrite
           pre2 = 0.0E0_tensor_dp

        endif

     endif
     
     maxcharlen = max(maxcharlenA,maxcharlenB,maxcharlenC)

     ! get the right index strings
     call tensor_alloc_mem(right1_order,maxcharlenA*tensor_get_mode(A))
     call tensor_alloc_mem(right2_order,maxcharlenB*tensor_get_mode(B))

     call get_internal_order(spec(lcontr_par(1)+1:rcontr_par(1)-1),right1_order, maxcharlenA, int(tensor_get_mode(A)))
     call get_internal_order(spec(lcontr_par(2)+1:rcontr_par(2)-1),right2_order, maxcharlenB, int(tensor_get_mode(B)))

     ! Find scaling factor for A*B
     pre1 = 1.0E0_tensor_dp

     ! check if argument A is disconnnected from alpha or beta  by one of the critical characters
     ! check alpha
     if( alpha_p /= 0 )then
        stands_with = .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '=' ) 
        stands_with = stands_with .and. .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '+' )
        stands_with = stands_with .and. .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '-' ) 
        if( stands_with ) pre1 = pre1 * alpha
     endif

     ! check beta
     if( beta_p /= 0 )then
        stands_with = .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '=' )
        stands_with = stands_with .and. .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '+' )
        stands_with = stands_with .and. .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '-' )
        if( stands_with) pre1 = pre1 * beta
     endif

     nm2c = 0
     do j = 1, tensor_get_mode(B)

        write( dstr, * ) right2_order(1+(j-1)*maxcharlenB:maxcharlenB+(j-1)*maxcharlenB)

        do i = 1, tensor_get_mode(A)

           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)

           if( trim(cstr) == trim(dstr) ) nm2c = nm2c + 1
        enddo
     enddo

     call tensor_alloc_mem(cmA,nm2c)
     call tensor_alloc_mem(cmB,nm2c)
     call tensor_alloc_mem(ordC,tensor_get_mode(C))
     k = 0; m = 0; r = 1; s = 1

     do j = 1, tensor_get_mode(B)

        ! Convert the string from B
        write( dstr, * ) right2_order(1+(j-1)*maxcharlenB:maxcharlenB+(j-1)*maxcharlenB)

        do i = 1, tensor_get_mode(A)

           ! convert the string from A
           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)

           if( cstr == dstr )then
              m = m + 1
              cmA(m) = i
              cmB(m) = j
           endif

        enddo
     enddo

     k = 0
     do i = 1, tensor_get_mode(A)
        if( .not. any( cmA == i ) )then

           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)

           CloopA: do j = 1, tensor_get_mode(C)

              write( estr, * ) left1_order(1+(j-1)*maxcharlenC:maxcharlenC+(j-1)*maxcharlenC)

              if( trim(cstr) == trim(estr) )then
                 k = k + 1
                 ordC(j) = k
                 exit CloopA
              endif

           enddo CloopA
        endif
     enddo
     do i = 1, tensor_get_mode(B)
        if( .not. any( cmB == i ) )then

           write( cstr, * ) right2_order(1+(i-1)*maxcharlenB:maxcharlenB+(i-1)*maxcharlenB)

           CloopB: do j = 1, tensor_get_mode(C)

              write( estr, * ) left1_order(1+(j-1)*maxcharlenC:maxcharlenC+(j-1)*maxcharlenC)

              if( trim(cstr) == trim(estr) )then
                 k = k + 1
                 ordC(j) = k
                 exit CloopB
              endif

           enddo CloopB
        endif
     enddo

     call tensor_contract_class(pre1,A,B,cmA,cmB,nm2c,pre2,C,ordC,buf=buf,force_sync=force_sync)

     !! Free all
     call tensor_free_mem(left1_order)
     call tensor_free_mem(right1_order)
     call tensor_free_mem(right2_order)
     call tensor_free_mem(spec)
     call tensor_free_mem(str)
     call tensor_free_mem(idx)
     call tensor_free_mem(left_par_pos)
     call tensor_free_mem(right_par_pos)
     call tensor_free_mem(cmA)
     call tensor_free_mem(cmB)
     call tensor_free_mem(ordC)

     call tensor_stack_pop()
  end subroutine tensor_contract_symbolic_class

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: General tensor contraction of the type 
  !Input:
  !       - str :  string containing the extracted argument list from the
  !       - mC :   maximum lenght of one of the elements
  !       - mode : mode of the argument list (number of elements)
  !Output:
  !       - ord : the internal argument list 
  pure subroutine get_internal_order(str,ord,mC,mode)
     implicit none
     character, intent(in)  :: str(:)
     integer,   intent(in)  :: mc,mode
     character, intent(out) :: ord(mc*mode)
     logical :: comma_separated
     integer :: i,j,n,k,m

     ord = " "
     m = size(str) 
     n = 1

     comma_separated = any( str == ',' )

     if( comma_separated )then
        do i = 1,mode
           j = 0
           LoopIdxName: do k = n, m
              if( .not. any( str(k:k) == ',') )then
                 j = j + 1
                 ord(j+(i-1)*mC:j+(i-1)*mC) = str(k:k)
              else
                 n = k + 1
                 exit LoopIdxName
              endif
           enddo LoopIdxName
        enddo
     else
        ord = str
     endif
  end subroutine get_internal_order

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   beginning 2014
  !Intent: General tensor contraction of the type 
  !        C = pre1 * A * B + pre2*C
  !Input:
  !       - pre1 : the scaling factor for A*B
  !       - A :    tensor A
  !       - B :    tensor B
  !       - m2cA : modes to contract in tensor A (matiching modes in 
  !                sequence with m2cB)
  !       - m2cB : modes to contract in tensor B (matching modes in 
  !                sequence with m2cA)
  !       - nmodes2c : number of modes to contract = length of m2cA 
  !                    and m2cB
  !       - pre2     : the scaling factor for C
  !       - order    : reorder argument for C after the contraction. 
  !                    The reordering is chosen with respect to the 
  !                    hypothecial C ordering that occurs when 
  !                    eliminating the contracted indices from A*B. For 
  !                    example in the contraction A(cdij)*B(cbda) we 
  !                    would eliminate c and d, giving the hypthetical 
  !                    ordering (ijba) which is the basis for the order 
  !                    argument. If C(abij) is wanted, order=[4,3,1,2]
  !       - iwrk : optional lenght of the working space
  !       - force_sync : synchronize all nodes after the contraction 
  !Output:
  !       - wrk  : optional working space
  !       - C    : result tensor
  subroutine tensor_contract_class_sweet(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,wrk,iwrk,force_sync)
     implicit none
     class(SweetTensor), intent(in):: A,B                       !left and right tensors
     class(SweetTensor), intent(inout):: C                      !destination tensor
     !Arguments specifying the contraction
     real(tensor_dp), intent(in):: pre1,pre2                   ! prefactors
     integer, intent(in) :: nmodes2c                           ! number of contracted dims
     integer, intent(in) :: m2cA(nmodes2c), m2cB(nmodes2c)     ! contracted dims in left and right tensors
     !Optional arguments
     integer, intent(in), optional :: order(C%mode)             ! order argument for the last tensor 
     real(tensor_dp), intent(inout), optional:: wrk(:)          ! external buffer
     integer(tensor_long_int), intent(in), optional:: iwrk ! length of external buffer to use, has to be provided with wrk 
     logical, intent(in), optional:: force_sync                 ! invoke a barrier after the contraction
     integer:: i,j,k
     logical:: contraction_mode
     integer:: rorder(C%mode), o(C%mode), sw_order(C%mode)
     character(26), parameter:: elett='abcdefghijklmnopqrstuvwxyz'
     integer(4):: i0,i1,i2,tcm(128)
     call tensor_stack_push("tensor_contract_class_sweet")

     !Argument check:
     if( (A%mode-nmodes2c) + (B%mode-nmodes2c) /= C%mode) then
        call tensor_status_quit("invalid contraction pattern",-1)
     endif
     
     if(present(order))then
        o = order
     else
        do i = 1,C%mode
           o(i) = i
        enddo
     endif

     do i = 1,C%mode
        rorder(o(i)) = i
     enddo

     do i = 1,nmodes2c
        if(A%dims(m2cA(i))/=B%dims(m2cB(i))) then
           call tensor_status_quit("Contracted modes in A and B incompatible",-1)
        endif
     enddo


     select type(A)
     class is (DenseTensor)
#ifdef VAR_MPI
     type is(TiledDistributedTensor)
#endif
     class default
        call tensor_status_quit("Not implemented for type of A",-1)
     end select

     select type(B)
     class is (DenseTensor)
#ifdef VAR_MPI
     type is(TiledDistributedTensor)
#endif
     class default
        call tensor_status_quit("Not implemented for type of B",-1)
     end select

     select type(C)
     class is (DenseTensor)
        select type(B)
        class is (DenseTensor)
        select type(A)
        class is (DenseTensor)

           call DenseTensor_contract(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,wrk=wrk,iwrk=iwrk)

        class default
           call tensor_status_quit("If C is a DenseTensor, currently A has to be a DenseTensor,too",-1)
        end select
        class default
           call tensor_status_quit("If C is a DenseTensor, currently B has to be a DenseTensor,too",-1)
        end select

#ifdef VAR_MPI
     type is(TiledDistributedTensor)

        call lspdm_tensor_contract_class(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,&
           & wrk=wrk,iwrk=iwrk,force_sync=force_sync)
#endif
     class default
        call tensor_status_quit("Not implemented for type of C",-1)
     end select
      
     !i0 = 0
     !i1 = 0
     !k = 1
     !do i = 1, A%mode
     !   i0 = i0 + 1
     !   contraction_mode=.false.
     !   do j=1,nmodes2c
     !      !           contraction_mode = contraction_mode.or.(m2cA(j) == i)
     !      if(m2cA(j) == i) then
     !         contraction_mode = .true.
     !         i2=j
     !         exit
     !      endif
     !   enddo
     !   if(.not.contraction_mode) then
     !      i1 = i1 + 1
     !      tcm(i0) = i1
     !      if(A%dims(i) /= C%dims(rorder(k))) then
     !         call tensor_status_quit("ERROR(tensor_contract): Uncontracted modes in A and C incompatible",-1)
     !      endif
     !      k=k+1
     !   else
     !      tcm(i0) = -i2
     !   endif
     !enddo
     !do i = 1, B%mode
     !   i0 = i0 + 1
     !   contraction_mode=.false.
     !   do j=1,nmodes2c
     !      !           contraction_mode = contraction_mode.or.(m2cB(j) == i)
     !      if(m2cB(j) == i) then
     !         contraction_mode = .true.
     !         i2=j
     !         exit
     !      endif
     !   enddo
     !   if(.not.contraction_mode) then
     !      i1 = i1 + 1
     !      tcm(i0) = i1
     !      if(B%dims(i) /= C%dims(rorder(k))) then
     !         call tensor_status_quit("ERROR(tensor_contract): Uncontracted modes in B and C incompatible",-1)
     !      endif
     !      k=k+1
     !   else
     !      tcm(i0) = -i2
     !   endif
     !enddo

     !if(k-1/=C%mode) then
     !   call tensor_status_quit("ERROR(tensor_contract): this should have resulted in a seg fault earlier",-1)
     !endif

     call tensor_stack_pop()
  end subroutine tensor_contract_class_sweet


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   beginning 2014
  !Intent: General tensor contraction of the type 
  !        C = pre1 * A * B + pre2*C for Dense tensors
  !Input:
  !       - pre1 : the scaling factor for A*B
  !       - A :    tensor A
  !       - B :    tensor B
  !       - m2cA : modes to contract in tensor A (matiching modes in 
  !                sequence with m2cB)
  !       - m2cB : modes to contract in tensor B (matching modes in 
  !                sequence with m2cA)
  !       - nmodes2c : number of modes to contract = length of m2cA 
  !                    and m2cB
  !       - pre2     : the scaling factor for C
  !       - order    : reorder argument for C after the contraction. 
  !                    The reordering is chosen with respect to the 
  !                    hypothecial C ordering that occurs when 
  !                    eliminating the contracted indices from A*B. For 
  !                    example in the contraction A(cdij)*B(cbda) we 
  !                    would eliminate c and d, giving the hypthetical 
  !                    ordering (ijba) which is the basis for the order 
  !                    argument. If C(abij) is wanted, order=[4,3,1,2]
  !       - iwrk : optional lenght of the working space
  !Output:
  !       - wrk  : optional working space
  !       - C    : result tensor
  subroutine DenseTensor_contract(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,mem,wrk,iwrk)
     implicit none
     real(tensor_dp),    intent(in)    :: pre1,pre2
     class(DenseTensor), intent(in)    :: A,B
     integer, intent(in)               :: nmodes2c
     integer, intent(in)               :: m2cA(nmodes2c), m2cB(nmodes2c)
     class(DenseTensor), intent(inout) :: C
     integer, intent(inout)            :: order(C%mode)
     real(tensor_dp), intent(in),    optional :: mem
     real(tensor_dp), intent(inout), target, optional :: wrk(:)
     integer(tensor_long_int), intent(in),     optional :: iwrk
     !internal variables
     real(tensor_dp), pointer :: wA(:),  wB(:), wC(:)
     integer :: ordA(A%mode), ordB(B%mode), ro(C%mode), dims_product(C%mode)
     integer :: m_gemm, n_gemm, k_gemm, ldA,ldB
     integer :: i,j,k,l
     logical :: contraction_mode, use_wrk_space
     character :: tA, tB
     call tensor_stack_push("DenseTensor_contract")

     !in the case of simle matrices do not allocate buffer space
     ! TODO: this can be generalized for cases where the modes to contract are
     ! the outer modes of a tensor
     if(A%mode == 2 .and. B%mode == 2 .and. C%mode == 2)then

        m_gemm = C%dims(1)
        n_gemm = C%dims(2)
        wC => C%p

        if(order(1) == 1 .and. order(2) == 2)then

           select case (m2cA(1))
           case(1)
              tA = 't'
              k_gemm = A%dims(1)
           case(2)
              tA = 'n'
              k_gemm = A%dims(2)
           case default
              call tensor_status_quit("undefined contraction mode A",-1)
           end select
           select case (m2cB(1))
           case(1)
              tB = 'n'
           case(2)
              tB = 't'
           case default
              call tensor_status_quit("undefined contraction mode B",-1)
           end select


           wA => A%p
           ldA = A%dims(1)
           wB => B%p
           ldB = B%dims(1)


        else if(order(1) == 2 .and. order(2) == 1)then

           select case (m2cA(1))
           case(1)
              tB = 'n'
              k_gemm = A%dims(1)
           case(2)
              tB = 't'
              k_gemm = A%dims(2)
           case default
              call tensor_status_quit("undefined contraction mode A",-1)
           end select
           select case (m2cB(1))
           case(1)
              tA = 't'
           case(2)
              tA = 'n'
           case default
              call tensor_status_quit("undefined contraction mode B",-1)
           end select

           wA => B%p
           ldA = B%dims(1)
           wB => A%p
           ldB = A%dims(1)

        endif

        call dgemm(tA,tB,m_gemm,n_gemm,k_gemm,pre1,wA,ldA,wB,ldB,pre2,wC,m_gemm)

        wA => null()
        wB => null()
        wC => null()

     !GENERAL TENSOR CONTRACTION
     else

        do i = 1, C%mode
           ro(order(i)) = i
        enddo

        if(present(mem))then
           !use provided memory information to allcate space
           if(mem < (((A%nelms + B%nelms + C%nelms) * 8.0 )/ 1024.0**3))then
              call tensor_warning("little memory given, will try to allocate needed space anyways")
           endif
           use_wrk_space = .false.
        else if(present(wrk).and.present(iwrk))then
           !just assoctiate pointers to work space provided
           if(A%nelms + B%nelms + C%nelms > iwrk)then
              call tensor_warning("too small work space given, will try to allocate needed space")
              use_wrk_space = .false.
           else
              use_wrk_space = .true.
           endif
        else
           use_wrk_space = .false.
        endif

        if(use_wrk_space)then
           wA => wrk(1:A%nelms)
           wB => wrk(A%nelms + 1 : A%nelms + B%nelms )
           wC => wrk(A%nelms + B%nelms + 1 : A%nelms + B%nelms + C%nelms )
        else
           call tensor_alloc_mem(wA,A%nelms)
           call tensor_alloc_mem(wB,B%nelms)
           call tensor_alloc_mem(wC,C%nelms)
        endif

        m_gemm = 1
        n_gemm = 1
        !get the uncontracted mode indices of the A and B arrays
        k = 1
        do i = 1, A%mode
           if(.not.any(m2cA == i))then
              ordA(k) = i
              m_gemm  = m_gemm * C%dims(ro(k))
              k=k+1
           endif
        enddo

        if(k-1/=A%mode-nmodes2c)then
           call tensor_status_quit("something wrong in ordering",-1)
        endif

        k_gemm = 1
        do i = 1,nmodes2c
           ordA(k-1+i) = m2cA(i)
           ordB(i)     = m2cB(i)
           k_gemm      = k_gemm * A%dims(m2cA(i))
        end do

        l = 1
        do i = 1, B%mode
           if(.not.any(m2cB == i))then
              ordB(nmodes2c+l) = i
              n_gemm           = n_gemm * C%dims(ro(k))
              k=k+1
              l=l+1
           endif
        enddo

        call array_reorder(1.0E0_tensor_dp,A%p,A%dims,ordA,0.0E0_tensor_dp,wA)

        call array_reorder(1.0E0_tensor_dp,B%p,B%dims,ordB,0.0E0_tensor_dp,wB)

        call dgemm('n','n',m_gemm,n_gemm,k_gemm,1.0E0_tensor_dp,wA,m_gemm,wB,k_gemm,0.0E0_tensor_dp,wC,m_gemm)

        do i=1,C%mode
           dims_product(i) = C%dims(ro(i))
        enddo

        !ADD THE FINALIZED TILE TO THE LOCAL TILE IN THE CORRECT ORDER
        call array_reorder(pre1,wC,dims_product,order,pre2,C%p)

        if(use_wrk_space)then
           wA => null()
           wB => null()
           wC => null()
        else
           call tensor_free_mem(wA)
           call tensor_free_mem(wB)
           call tensor_free_mem(wC)
        endif
     endif
     call tensor_stack_pop()
  end subroutine DenseTensor_contract


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   mid 2015
  !Intent: Tensor dot product
  !Input:
  !       - T1 : tensor 1
  !       - T2 : tensor 2
  !       - opt_par : optional integer specifying on which 
  !                   node the result should be stored,
  !                   default 0
  !       - order : order argument T1 -[order]-> T2
  !Output:
  !       - res :  result of the operation
  function tensor_ddot(T1,T2,opt_par,order) result(res)
     implicit none
     real(tensor_dp)               :: res
     type(tensor),      intent(in) :: T1, T2
     integer, optional, intent(in) :: opt_par
     integer, optional, intent(in) :: order(:)

     class(BasicTensor), pointer   :: A, B
     call tensor_stack_push("tensor_ddot")

     A => T1%p
     B => T2%p
    
     select type(A)
     class is (SweetTensor)
        select type(B)
        class is (SweetTensor)
           res = SweetTensor_dot( A, B, opt_par=opt_par, order = order)
        end select
     end select

     call tensor_stack_pop()
  end function tensor_ddot

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   mid 2015
  !Intent: SweetTensor dot product
  !Input:
  !       - T1 : tensor 1
  !       - T2 : tensor 2
  !       - opt_par : optional integer specifying on which node the result
  !                   should be stored, default 0
  !       - order : order argument T1 -[order]-> T2
  !Output:
  !       - res :  result of the operation
  function SweetTensor_dot(T1,T2,opt_par,order) result(res)
    implicit none
    !> the two arrays to calculate the dotproduct from
    class(SweetTensor), intent(in) :: T1
    class(SweetTensor), intent(in) :: T2
    !> optional integer specifying on which node the result should be stored
    integer, optional, intent(in)  :: opt_par
    !> optional, T1 -[order]-> T2
    integer, optional, intent(in)  :: order(T1%mode)
    real(tensor_dp) :: res
    real(tensor_dp), pointer :: w(:)
    integer :: dest, i
    integer :: o(T1%mode), ro(T1%mode)
    logical :: simple
    integer(tensor_long_int) :: itest
    real(tensor_dp), external :: ddot
     call tensor_stack_push("SweetTensor_dot")

    if(present(order))then
       o = order
    else
       do i =1, T1%mode
          o(i) = i
       enddo
    endif

    if(T1%mode/=T2%mode)then
       call tensor_status_quit("operation not defined for arrays with&
          & different mode",lspdm_stdout)
    endif
    

    if(T1%nelms/=T2%nelms)then
       call tensor_status_quit("operation not defined for arrays with&
          & different nelms",lspdm_stdout)
    endif


    do i =1, T1%mode
       if(T1%dims(o(i)) /= T2%dims(i)) call tensor_status_quit("wrong order",lspdm_stdout)
    enddo


    ! Calculate the dot product
    select type(T1)
    class is (DenseTensor)

       select type(T2)
       class is (DenseTensor)

          simple = .true.
          do i =1,T1%mode
             if(o(i) /= i) simple = .false.
          end do

          if( simple )then

             res = ddot(int(T1%nelms),T1%p,1,T2%p,1)

          else

             !TODO: Lower the memory requirements 

             itest = T1%nelms

             if(gm_buf%init)then
                call lspdm_reinit_global_buffer(itest)
                w => gm_buf%buf
             else
                call tensor_alloc_mem(w,itest)
             endif

             call array_reorder(1.0E0_tensor_dp,T1%p,T1%dims,order,0.0E0_tensor_dp,w)

             res = ddot(int(T1%nelms),w,1,T2%p,1)
                
             if(.not.gm_buf%init)then
                call tensor_free_mem(w)
             endif

          endif

#ifdef VAR_MPI
       type is(TiledDistributedTensor)

          dest = -1
          if(T2%mpi%access_type==AT_Master)dest=0
          if(present(opt_par))dest=opt_par

          do i =1, T1%mode
             ro(o(i)) = i
          enddo

       
          res = PDMTensor_dot_par( T2, T1, dest, ro, force_sync=.false. )
#endif

       class default

          call tensor_status_quit("operation not yet implemented",lspdm_stdout)

       end select

#ifdef VAR_MPI
    type is(TiledDistributedTensor)

       select type(T2)
       class is (DenseTensor)

          dest = -1
          if(T1%mpi%access_type==AT_Master)dest=0
          if(present(opt_par))dest=opt_par

          res = PDMTensor_dot_par( T1, T2, dest, o, force_sync=.false.)

       type is(TiledDistributedTensor)

          dest = -1
          if(T1%mpi%access_type==AT_Master)dest=0
          if(present(opt_par))dest=opt_par

          res = PDMTensor_dot_par( T1,T2,dest, o, force_sync=.false.)

       class default

          call tensor_status_quit("operation not yet implemented",lspdm_stdout)

       end select

#endif
    class default

        call tensor_status_quit("operation not yet implemented",lspdm_stdout)

    end select

    call tensor_stack_pop()
  end function SweetTensor_dot



  ! Remove this, DO NOT USE
  subroutine tensor_reorder_new(arr,order)

     implicit none
     type(tensor), intent(inout) :: arr
     integer,  intent(in) :: order(:)
     class(BasicTensor), pointer :: T
     call tensor_stack_push("tensor_reorder_new")

     T => arr%p

     select type(T)
     class is (SweetTensor)
        call tensor_reorder_new_p(T,order)
     end select

     call tensor_stack_pop()
  end subroutine tensor_reorder_new
  ! Remove this, DO NOT USE
  subroutine tensor_reorder_new_p(arr,order)

     implicit none
     class(SweetTensor), intent(inout) :: arr
     integer, dimension(arr%mode), intent(in) :: order
     integer, dimension(arr%mode) :: new_dims,order1,order2
     real(tensor_dp), pointer :: new_data(:)
     integer :: a,b,c,d
     integer :: dim1,dim2,dim3,dim4
     integer :: i,j
     integer :: aa,bb,cc,dd
     integer :: order_type,m,n
     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
     integer(tensor_long_int) :: nelms
     logical :: bg
     call tensor_stack_push("tensor_reorder_new_p")


     call tensor_warning("THIS FUNCTION IS DEPRECATED AND SHOULD NOT BE USED ANYMORE")
     call tensor_warning("REALLY, I MEAN IT, DO NOT! ALLOCATE A SECOND TENSOR INSTEAD")


     nelms = arr%nelms
     do i=1,arr%mode
        new_dims(i) = arr%dims(order(i))
     end do

     bg=(tensor_bg_init().and.nelms<=tensor_bg_free())

     select type(arr)
     class is (DenseTensor)

        ! Allocate space for reordered data

        call tensor_alloc_mem( new_data,nelms,bg=bg )
        call array_reorder(1.0E0_tensor_dp,arr%p,arr%dims,order,0.0E0_tensor_dp,new_data)

        arr%dims=new_dims

        !$omp workshare
        arr%p = new_data
        !$omp end workshare

        call tensor_free_mem(new_data,bg=bg)

     class default
        call tensor_status_quit("only implemented for dense and will \emph{not} be extended",-1)
     end select

     select type(arr)
     type is (DenseTensor2D)
        arr%elm(1:arr%dims(1),1:arr%dims(2)) => arr%p
     type is (DenseTensor3D)
        arr%elm(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3)) => arr%p
     type is (DenseTensor4D)
        arr%elm(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4)) => arr%p
     end select


     call tensor_stack_pop()
  end subroutine tensor_reorder_new_p


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!! Tensor init ROUTINES      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January 2015
  !Intent: Initialization interface in a master access phase
  !Input:
  !       - dims:  the dimensions
  !       - Ttype: the integer type TT_<something> (see doc)
  !       - local: overwrite the requested type by TT_DenseTensor
  !       - tdim:  enforce a specific tiling pattern (requiested tile 
  !                dimensions)
  !       - fo:    specify the node which holds the first tile
  !       - bg:    allocation on the background buffer
  !       - label: label the tensor
  !Output:
  !       - T:      the tensor to initialize
  subroutine tensor_minit(T, dims, Ttype, local, tdim, fo, bg, label)
     implicit none
     type(tensor),                 intent(inout)        :: T
     integer,                      intent(in)           :: dims(:)
     integer(tensor_standard_int), intent(in), optional :: Ttype
     integer,                      intent(in), optional :: tdim(:)
     logical,                      intent(in), optional :: local, bg
     integer,                      intent(in), optional :: fo
     character*(*),                intent(in), optional :: label
     integer(tensor_standard_int) :: tt
     logical :: loc
     real(tensor_dp) :: time_minit
     call tensor_stack_push("tensor_minit")

     !set defaults
     tt  = TT_DenseTensor
     if(present(Ttype)) tt  = Ttype
     loc = .false.
     if(present(local)) loc = local

     if(loc) tt = TT_DenseTensor

     call tensor_init_normal(T,dims,Ttype=tt,Atype=AT_Master,tdim=tdim,bg=bg,label=label)

     call tensor_stack_pop()
  end subroutine tensor_minit

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January 2015
  !Intent: Initialization interface in a all access phase
  !Input:
  !       - dims:  the dimensions
  !       - Ttype: the integer type TT_<something> (see doc)
  !       - local: overwrite the requested type by TT_DenseTensor
  !       - tdim:  enforce a specific tiling pattern (requiested tile 
  !                dimensions)
  !       - fo:    specify the node which holds the first tile
  !       - bg:    allocation on the background buffer
  !       - label: label the tensor
  !Output:
  !       - T:      the tensor to initialize
  subroutine tensor_ainit(T, dims, Ttype, local, tdim, fo, bg, label)
     implicit none
     type(tensor),                 intent(inout)        :: T
     integer,                      intent(in)           :: dims(:)
     integer(tensor_standard_int), intent(in), optional :: Ttype
     integer,                      intent(in), optional :: tdim(:)
     logical,                      intent(in), optional :: local, bg
     integer,                      intent(in), optional :: fo
     character*(*),                intent(in), optional :: label
     integer(tensor_standard_int) :: tt
     logical :: loc
     real(tensor_dp) :: time_minit
     call tensor_stack_push("tensor_ainit")

     !set defaults
     tt  = TT_DenseTensor
     if(present(Ttype)) tt  = Ttype
     loc = .false.
     if(present(local)) loc = local

     if(loc) tt = TT_DenseTensor

     call tensor_init_normal(T,dims,Ttype=tt,Atype=AT_All,tdim=tdim,bg=bg,label=label)

     call tensor_stack_pop()
  end subroutine tensor_ainit

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   January 2015
  !Intent: General tensor initialization
  !Input:
  !       - dims:  the dimensions
  !       - Ttype: the integer type TT_<something> (see doc)
  !       - Atype: the access type AT_Master or AT_All (see doc)
  !       - tdim:  enforce a specific tiling pattern (requiested tile 
  !                dimensions)
  !       - fo:    specify the node which holds the first tile
  !       - bg:    allocation on the background buffer
  !       - label: label the tensor
  !Output:
  !       - T:      the tensor to initialize
  subroutine tensor_init_normal(T,dims,Ttype,Atype,tdim,fo,bg,label)
     implicit none
     type(tensor), intent(inout)  :: T
     integer,      intent(in)     :: dims(:)
     integer(tensor_standard_int), intent(in),optional :: Ttype
     integer, intent(in),optional :: tdim(:)
     integer(tensor_standard_int), intent(in),optional :: Atype
     integer, intent(in),optional :: fo
     logical, intent(in),optional :: bg 
     character*(*),                intent(in), optional :: label

     integer :: it, at, i
     call tensor_stack_push("tensor_init_normal")

     ! Sanity check: initialized
     if(associated(T%p))then
        if( associated(T%p%p)) then
           if( len(trim(tensor_get_label(T))) > 0 )then
              call tensor_status_quit("Tensor is initialized as: "//trim(tensor_get_label(T)),-1)
           else
              call tensor_status_quit("Tensor is initialized",-1)
           endif
        else
           call tensor_status_quit("Tensor is initialized incorrectly",-1)
        endif
     endif

     ! Sanity check: dimensionality
     do i=1, size(dims)
        if (dims(i) == 0) call tensor_status_quit("0 dimendion not allowed",-1)
     end do

     ! Sanity check: tiled dimensions
     if(present(tdim))then
        if( size(tdim) /= size(dims) )then
           call tensor_status_quit("tdim and dims need to have the same mode (size)",7353)
        endif
     endif

     ! Defaults to dense and no access type specified
     it = TT_DenseTensor
     if(present(Ttype)) it = Ttype
     at = AT_None
     if(present(Atype)) at = Atype

     !select corresponding routine
     select case(it)
     case(TT_DenseTensor)
        call tensor_init_Dense(T,dims,bg=bg)
     case(TT_TiledTensor)
        call tensor_init_Tiled(T,dims,tdim=tdim,bg=bg)
#ifdef VAR_MPI
     case(TT_DenseReplicatedTensor)
        select case(at)
        case (AT_Master)
           call tensor_minit_DenseReplicated(T,dims,bg=bg)
        case(AT_All)
           call tensor_ainit_DenseReplicated(T,dims,bg=bg)
        case default
           call tensor_status_quit("for MPI tensors&
           & you need to specify an access_type TT_DenseReplicatedTensor",7353)
        end select
     case(TT_TiledReplicatedTensor)
        select case(at)
        case (AT_Master)
           call tensor_minit_TiledReplicated(T,dims,tdim=tdim,bg=bg)
        case(AT_All)
           call tensor_ainit_TiledReplicated(T,dims,tdim=tdim,bg=bg)
        case default
           call tensor_status_quit("for MPI tensors&
           & you need to specify an access_type TT_TiledReplicatedTensor",7353)
        end select
     case(TT_TiledDistributedTensor)
        select case(at)
        case (AT_Master)
           call tensor_minit_TiledDistributed(T,dims,tdim=tdim,bg=bg,fo=fo)
        case(AT_All)
           call tensor_ainit_TiledDistributed(T,dims,tdim=tdim,bg=bg,fo=fo)
        case default
           call tensor_status_quit("for MPI tensors&
           & you need to specify an access_type, TT_TiledDistributedTensor",7353)
        end select
#endif
     end select

     if(present(label)) call tensor_set_label(T,label)

     call tensor_stack_pop()
  end subroutine tensor_init_normal

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: copy intialization
  !Input:
  !       - template: the template tensor is unmodified
  !       - Ttype:    the integer type TT_<something> (see doc) to 
  !                   overwrite the template type
  !       - local:    overwrite the template type and Ttype by 
  !                   TT_DenseTensor
  !       - order:    reorder argument template -[order]-> self
  !       - bg:       initialize the new tensor on the background buffer
  !       - label:    label the tensor whith a different label 
  !                   than template
  !Output:
  !       - self:     the tensor to initialize
  subroutine tensor_init_from_tensor(self,template,Ttype,local,order,&
        &bg,label)
     implicit none
     class(tensor)                 :: self
     class(tensor), intent(in)     :: template
     logical, intent(in), optional :: local
     logical, intent(in), optional :: bg 
     integer, intent(in), optional :: order(tensor_get_mode(template))
     integer(tensor_standard_int), intent(in),optional :: Ttype
     character*(*),                intent(in), optional :: label
     logical :: bgint
     integer :: o(tensor_get_mode(template))
     integer :: tt(tensor_get_mode(template))
     integer :: td(tensor_get_mode(template))
     integer :: nt(tensor_get_mode(template))
     integer :: nd(tensor_get_mode(template))
     integer(tensor_standard_int)  :: temp_Ttype
     integer :: mode, i
     character(tensor_name_length) :: lab
     call tensor_stack_push("tensor_init_from_tensor")

     ! bg allocation ?
     bgint = tensor_get_bg(template)
     if(present(bg)) bgint = bg

     ! set the tensor type
     temp_Ttype = tensor_get_type(template)
     if(present(Ttype)) temp_Ttype = Ttype
     if(present(local))then
        if(local) temp_Ttype = TT_DenseTensor
     endif

     ! set the tensor label
     if(present(label))then
        write(lab,*) trim(label)
     else
        write(lab,*) "Copy of "//trim(tensor_get_label(template))
     endif

     mode = tensor_get_mode(template)

     ! set the tensor order
     td = tensor_get_dims(template)
     tt = tensor_get_tdim(template)
     if(present(order))then
        o = order
     else
        do i=1,mode; o(i)=i; enddo
     endif
     do i=1,mode; nd(i) = td(o(i)); nt(i) = tt(o(i)); enddo

     call tensor_init_normal(self,nd,Ttype=temp_Ttype,tdim=nt,Atype=tensor_get_access_type(template),&
        &fo=tensor_get_offset(template),bg=bgint,label=lab)

     call tensor_cp_data(template,self,order=o,force_sync=.true.)

     call tensor_stack_pop()
  end subroutine tensor_init_from_tensor



  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!! Conversion routines       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: all wrappers for converting a tensor to a fortran array
  !Input:
  !       - T:     the tensor from which the data should be extracted
  !       - order: order argument
  !Output:
  !       - buf: order argument
  !       - fort: the fortran array where the tensor data shall be stored
  subroutine tensor_conv_tensor2fort_wrapper1(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_tensor2fort_wrapper1")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fort) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_tensor2fort_wrapper1
  ! Wrapper
  subroutine tensor_conv_tensor2fort_wrapper2(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_tensor2fort_wrapper2")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fort) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_tensor2fort_wrapper2
  ! Wrapper
  subroutine tensor_conv_tensor2fort_wrapper3(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    p=>T%p
    call tensor_stack_push("tensor_conv_tensor2fort_wrapper3")
    select type(p)
    class is (SweetTensor)
       if( size(fort) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_tensor2fort_wrapper3
  ! Wrapper
  subroutine tensor_conv_tensor2fort_wrapper4(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:,:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_tensor2fort_wrapper4")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fort) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_tensor2fort_wrapper4

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: all wrappers for converting a fortran array to a tensor
  !Input:
  !       - fortA: the fortran array with the data
  !       - order: order argument
  !Output:
  !       - buf: order argument
  !       - T:   the target tensor
  subroutine tensor_conv_fort2tensor_wrapper1(fortA,T,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(in) :: fortA(:)
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_fort2tensor_wrapper1")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fortA) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_fort2tensor_wrapper1
  ! Wrapper
  subroutine tensor_conv_fort2tensor_wrapper2(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:)
    type(tensor), intent(inout) :: T
    type(buffer_spec), intent(inout), optional :: buf
    integer, intent(in),optional :: order(:)
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_fort2tensor_wrapper2")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fortA) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_fort2tensor_wrapper2
  ! Wrapper
  subroutine tensor_conv_fort2tensor_wrapper3(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:,:)
    type(tensor), intent(inout) :: T
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_fort2tensor_wrapper3")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fortA) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_fort2tensor_wrapper3
  ! Wrapper
  subroutine tensor_conv_fort2tensor_wrapper4(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:,:,:)
    type(tensor), intent(inout) :: T
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
    class(BasicTensor), pointer :: p
    call tensor_stack_push("tensor_conv_fort2tensor_wrapper4")
    p=>T%p
    select type(p)
    class is (SweetTensor)
       if( size(fortA) < p%nelms ) call tensor_status_quit('fortran array too small',7353)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
    call tensor_stack_pop()
  end subroutine tensor_conv_fort2tensor_wrapper4

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: main conversion routine for converting a fortran 
  !        array to a tensor
  !Input:
  !       - fortA: the fortran array with the data
  !       - nelms: number of elements
  !       - order: order argument
  !Output:
  !       - buf: order argument
  !       - T:   the target tensor
  subroutine tensor_conv_fort2T(fortA,T,nelms,order,buf)
    implicit none
    !> number of elements to copy from the fortan Tay to the Tay
    integer(8), intent(in) :: nelms
    !> the fortran Tay with the data
    real(tensor_dp), intent(in) :: fortA(nelms)
    !> the Tensor which should contain the data after the operation
    class(SweetTensor), intent(inout) :: T
    !> if the Tay should have a different ordering than the fortran Tay,
    ! this can be specified with order
    integer, intent(in),optional :: order(T%mode)
    type(buffer_spec), intent(inout), optional :: buf
    real(tensor_dp) :: tilemem,MemFree
    integer :: i,o(T%mode),fullfortdims(T%mode), gt, td(T%mode), mo
    real(tensor_dp), pointer :: tt(:)
    logical :: simpleord
    call tensor_stack_push("tensor_conv_fort2T")

    simpleord = .true.

    do  i=1,T%mode
       o(i)=i
    enddo
    if(present(order))o=order
    do  i=1,T%mode
       fullfortdims(o(i))=T%dims(i)
    enddo

    do  i=1,T%mode
       simpleord = simpleord.and.(o(i)==i)
    enddo

    if(nelms/=T%nelms)call tensor_status_quit("dimensions are not the same",-1)

    select type(T)
    class is (DenseTensor)
       if(simpleord)then
          call dcopy(int(nelms),fortA,1,T%p,1)
       else
          call array_reorder(1.0E0_tensor_dp,fortA,fullfortdims,o,0.0E0_tensor_dp,T%p)
       endif


    type is (TiledTensor)

       !call cp_data2tiled_lowmem(T,fortA,T%dims,int(T%mode))
       call tensor_status_quit("type not implemented",-1)

#ifdef VAR_MPI
    type is(TiledDistributedTensor)

       if(T%mpi%access_type==AT_All)then
          do i=1,T%nlti
             tt => T%ti(i)%t
             gt = int(T%ti(i)%gt)
             td = int(T%tdim)
             mo = int(T%mode)
             call tile_from_fort(1.0E0_tensor_dp,fortA,fullfortdims,mo,0.0E0_tensor_dp,tt,gt,td,o)
          enddo
       else
          !call tensor_scatter(1.0E0_tensor_dp,fortA,0.0E0_tensor_dp,T,nelms,order=o,buf=buf)
          call TiledDistributedTensor_scatter(1.0E0_tensor_dp,fortA,0.0E0_tensor_dp,T,nelms,order=o,buf=buf)
       endif

#endif
    class default
       call tensor_status_quit("the Tay type is not implemented",-1)
    end select


#ifdef VAR_MPI
    select type(T)
    type is (DenseReplicatedTensor)
       call DenseReplicatedTensor_sync(T)
    end select
#endif

    call tensor_stack_pop()
 end subroutine tensor_conv_fort2T

  
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: main conversion routine for converting a tensor 
  !        to a fortran array
  !Input:
  !       - T:     the tensor containing the data
  !       - nelms: number of elements
  !       - order: order argument
  !Output:
  !       - buf:   order argument
  !       - fortA: the target fortran array
  subroutine tensor_conv_tensor2fort(T,fort,nelms,order,buf)
    implicit none
    !> array with the data at the beginning
    class(SweetTensor), intent(inout) :: T
    !> number of elements to convert, must be the same as elements in the array
    integer(8), intent(in) :: nelms
    !> fortan array to contain the data in the end
    real(tensor_dp), intent(inout) :: fort(nelms)
    !> if the fortan array has a different order than the array this specifies
    !the reordering
    integer, intent(in), optional :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
    real(tensor_dp) :: tilemem,MemFree
    integer :: i,o(T%mode),fullfortdims(T%mode)
    logical :: simpleord
    call tensor_stack_push("tensor_conv_tensor2fort")

    simpleord = .true.

    do  i=1,T%mode
      o(i)=i
    enddo
    if(present(order))o=order
    do  i=1,T%mode
      fullfortdims(o(i))=T%dims(i)
    enddo

    do  i=1,T%mode
      simpleord = simpleord.and.(o(i)==i)
    enddo


    if(nelms/=T%nelms)call tensor_status_quit("array dimensions are not the same",7353)


    select type(T)

    class is (DenseTensor)

       if(simpleord)then
          call dcopy(int(nelms),T%p,1,fort,1)
       else

          call array_reorder(1.0E0_tensor_dp,T%p,T%dims,o,0.0E0_tensor_dp,fort)

       endif

    type is (TiledTensor)
       call TiledTensor_cp_data2fort(T,fort,nelms,order=order)
#ifdef VAR_MPI
    type is (TiledDistributedTensor) 
       !call tensor_gather(1.0E0_tensor_dp,T,0.0E0_tensor_dp,fort,nelms,order=order,buf=buf)
       call TiledDistributedTensor_gather(1.0E0_tensor_dp,T,0.0E0_tensor_dp,fort,nelms,order=order,buf=buf)
#endif
    end select

    call tensor_stack_pop()
  end subroutine tensor_conv_tensor2fort

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: copy data from a tensor to a tensor
  !Input:
  !       - f_T :  from Tensor
  !       - order : optional reorder argument 
  !       - force_sync : force synchronization of the nodes after the operation
  !       - DataAsync : perform remote update from one node only (One-sided)
  !Output:
  !       - t_T :   to Tensor
  !       - fort :  result array
  !       - buf :   optional buffer space
  subroutine tensor_cp_data_class(f_T,t_T,order,buf,DataAsync,force_sync)
     implicit none
     type(tensor),intent(in)    :: f_T
     type(tensor),intent(inout) :: t_T
     integer, intent(in),optional :: order(:)
     type(buffer_spec), intent(inout), optional :: buf
     logical, intent(in) ,optional         :: DataAsync,force_sync
     class(BasicTensor), pointer :: T1, T2
     call tensor_stack_push("tensor_cp_data_class from: "//trim(tensor_get_label(f_T))//" to: "//trim(tensor_get_label(t_T)))

     T1 => f_T%p
     T2 => t_T%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)
          
           call SweetTensor_cp_data(T1,T2,order=order,buf=buf,DataAsync=DataAsync,force_sync=force_sync)

        end select
     end select

     call tensor_stack_pop()
  end subroutine tensor_cp_data_class

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: tensor print norm
  !Input:
  !       - T :  the Tensor
  !       - returnsquared :  return the squared norm
  !Output:
  !       - nrm : optional nrm output, if present the routine will not print
  !               anything
  subroutine tensor_print_norm_nrm(T,nrm,returnsquared)
    implicit none
    type(tensor),    intent(in) :: T
    real(tensor_dp), intent(inout), optional :: nrm
    logical,         intent(in),    optional :: returnsquared
    real(tensor_dp)::norm
    integer(8) :: i,j
    logical :: squareback
    call tensor_stack_push("tensor_print_norm_nrm")
    squareback=.false.
    if(present(returnsquared))squareback=returnsquared

    norm=tensor_norm(T,x=2.0E0_tensor_dp)

    if( squareback ) norm = norm*norm

    if(.not.squareback.and..not.present(nrm)) print *,"NORM:",norm
    if(     squareback.and..not.present(nrm)) print *,"NORM^2:",norm
    if(                         present(nrm)) nrm=norm
    call tensor_stack_pop()
  end subroutine tensor_print_norm_nrm

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: tensor print norm
  !Input:
  !       - T :             the Tensor
  !       - returnsquared : return the squared norm
  !       - msg :           the messageto print
  !       - print :         shall we print?
  subroutine tensor_print_norm_customprint(T,msg,returnsquared,print_)
    implicit none
    character*(*), intent(in) :: msg
    type(tensor),  intent(in) :: T
    logical,       intent(in), optional :: returnsquared
    logical,       intent(in), optional :: print_
    real(tensor_dp) ::norm
    integer(8) :: i,j
    logical :: squareback, prnt
    call tensor_stack_push("tensor_print_norm_customprint")

    prnt = .false.
    if(present(print_))prnt = print_

    squareback=.false.
    if(present(returnsquared))squareback=returnsquared

    norm=tensor_norm(T,x=2.0E0_tensor_dp)

    if(squareback) norm = norm*norm

    if(prnt) print *,msg,norm

    call tensor_stack_pop()
  end subroutine tensor_print_norm_customprint


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   back in 2012
  !Intent: print memory information
  !Input:
  !       - output: output file number
  !       - print_all_nodes: print the memory information for all nodes
  !       - allaccess: is it called from an all access phase
  !Output:
  !       - reducetocheck: reduce the memory info to the master to check
  !                        consistency
  subroutine tensor_print_mem_info(output,print_all_nodes,allaccess,reducetocheck)
    implicit none
    integer, intent(in) :: output
    logical, intent(in),    optional :: print_all_nodes
    logical, intent(in),    optional :: allaccess
    integer, intent(inout), optional :: reducetocheck
    logical :: alln,red,master
    integer(tensor_mpi_kind) :: nod, nnod, me
    integer(tensor_long_int),pointer :: red_info(:),narr(:)
    alln   = .false.
    red    = .false.
    call tensor_get_rank(me  )
    call tensor_get_size(nnod)
    master = (me == 0)

    if(present(print_all_nodes))alln=print_all_nodes
    if(present(reducetocheck))then
      red=.true.
      call tensor_alloc_mem(red_info,nnod*9)
      call tensor_alloc_mem(narr,nnod)
      red_info = 0
      narr     = 0
    endif
#ifdef VAR_MPI
    if(alln)then
      if(present(allaccess).and.red)call print_mem_per_node(output,allaccess,red_info,narr)
      if(.not.present(allaccess).and.red)call print_mem_per_node(output,.false.,red_info,narr)
      if(present(allaccess).and..not.red)call print_mem_per_node(output,allaccess)
      if(.not.present(allaccess).and..not.red)call print_mem_per_node(output,.false.)
    else
      call tensor_print_memory_currents(output)
    endif
#endif

    if(red)then
       !set test status
      reducetocheck=0
      do nod=1,nnod
         !check position 7 for each node, this ist the total memory currently
         !allocated in the tensor structure
         if(red_info(7+(nod-1)*9) /= 0) reducetocheck = 1
         if(narr(nod) /= 0)             reducetocheck = 1
      enddo
      call tensor_free_mem(red_info)
      call tensor_free_mem(narr)
    endif

  end subroutine tensor_print_mem_info

  ! Wrapper
  subroutine print_norm_fort_wrapper1_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    integer(8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper1_nrm
  ! Wrapper
  subroutine print_norm_fort_wrapper2_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    integer(8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper2_nrm
  ! Wrapper
  subroutine print_norm_fort_wrapper3_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    integer(8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper3_nrm
  ! Wrapper
  subroutine print_norm_fort_wrapper4_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    integer(8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper4_nrm
  ! Wrapper
  subroutine print_norm_fort_nolen1_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    character*(*),intent(in) :: msg
    integer(8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen1_customprint
  ! Wrapper
  subroutine print_norm_fort_nolen2_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    character*(*),intent(in) :: msg
    integer(8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen2_customprint
  ! Wrapper
  subroutine print_norm_fort_nolen3_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    character*(*),intent(in) :: msg
    integer(8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen3_customprint
  ! Wrapper
  subroutine print_norm_fort_nolen4_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    character*(*),intent(in) :: msg
    integer(8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen4_customprint
  ! Wrapper
  subroutine print_norm_fort_wrapper1_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    integer(8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper1_customprint
  ! Wrapper
  subroutine print_norm_fort_wrapper2_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    integer(8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper2_customprint
  ! Wrapper
  subroutine print_norm_fort_wrapper3_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    integer(8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper3_customprint
  ! Wrapper
  subroutine print_norm_fort_wrapper4_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    integer(8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper4_customprint

  ! print a norm of a fortran array
  subroutine print_norm_fort_nrm(fort,nelms,nrm,returnsquared)
    implicit none
    real(tensor_dp),intent(in) :: fort(*)
    integer(8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: returnsquared
    integer(8) :: i
    real(tensor_dp) :: norm
    logical :: squareback
    squareback=.false.
    if(present(returnsquared))squareback=returnsquared
    norm=0.0E0_tensor_dp
    do i=1,nelms
      norm = norm + fort(i) * fort(i)
    enddo
    if(.not.squareback)norm = sqrt(norm)
    if(.not.present(nrm).and..not.squareback)print *,"NORM:",norm
    if(.not.present(nrm).and.squareback)print *,"NORM^2:",norm
    if(present(nrm))nrm=norm
  end subroutine print_norm_fort_nrm
  ! print a norm of a fortran array with a customized message
  subroutine print_norm_fort_customprint(fort,nelms,string,returnsquared)
    implicit none
    real(tensor_dp),intent(in) :: fort(*)
    integer(8),intent(in) ::  nelms
    character*(*),intent(in) :: string
    logical,intent(in),optional :: returnsquared
    integer(8) :: i
    real(tensor_dp) :: norm
    logical :: squareback
    squareback=.false.
    if(present(returnsquared))squareback=returnsquared
    norm=0.0E0_tensor_dp
    do i=1,nelms
      norm = norm + fort(i) * fort(i)
    enddo
    if(.not.squareback)norm = sqrt(norm)
    print *,string,norm
  end subroutine print_norm_fort_customprint


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Scale a tensor
  !Input:
  !       - sc : the scaling factor
  !       - force_sync : force_sync
  !Output:
  !       - T :  the scaled tensor
  subroutine tensor_scale(T,sc,force_sync)
    implicit none
    type(tensor)                  :: T
    real(tensor_dp),   intent(in) :: sc
    logical, optional, intent(in) :: force_sync
    
    call BasicTensor_scale(T%p,sc,force_sync=force_sync)

  end subroutine tensor_scale


  ! find batch sizes for a tensor
  subroutine get_symm_tensor_segmenting_simple(nnodes,a,b,a_seg,b_seg,mem_p_tile,seg_scheme)
     implicit none
     integer, intent(in)  :: a,b,nnodes,seg_scheme
     integer, intent(out) :: a_seg, b_seg
     real(tensor_dp), intent(in) :: mem_p_tile
     integer :: counter
     integer :: modtilea, modtileb
     real(tensor_dp) :: max_mem_p_tile_in_GB
     !get segmenting for tensors, divide dimensions until tiles are less than
     !100MB and/or until enough tiles are available such that each node gets at
     !least one and as long as a_seg>=2 and b_seg>=2
     b_seg    = b
     a_seg    = a
     modtilea = 0
     modtileb = 0

     if( tensor_segment_length_set )then
        b_seg    = tensor_segment_length
        a_seg    = tensor_segment_length
     else
        max_mem_p_tile_in_GB = mem_p_tile

        select case(seg_scheme)
        case (1)

           counter  = 1

           !FIRST a then b

           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 & .or.((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)                  )&
                 & .and. (b_seg>=1.or.a_seg>=1) .and. (a/a_seg+modtilea) <= 4 )

              a_seg = a / counter + mod(a,counter)

              counter = counter + 1

              modtilea = 0
              if(mod(a,a_seg)/=0)modtilea = 1

           enddo

           counter  = 1

           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)      )&
                 & .and. (b_seg>=1.or.a_seg>=1)  .and. (b/b_seg+modtileb) <= 4   )

              b_seg = b / counter + mod(b,counter)

              counter = counter + 1

              modtileb = 0
              if(mod(b,b_seg)/=0)modtileb = 1

           enddo

        case(2)

           !FIRST b then a
           counter  = 1

           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)      )&
                 & .and. (b_seg>=1.or.a_seg>=1)   .and. (b/b_seg+modtileb) <= 4   )

              b_seg = b / counter + mod(b,counter)

              counter = counter + 1

              modtileb = 0
              if(mod(b,b_seg)/=0)modtileb = 1

           enddo

           counter  = 1

           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)      )&
                 & .and. (b_seg>=1.or.a_seg>=1)  .and. (a/a_seg+modtilea) <= 4  )

              a_seg = a / counter + mod(a,counter)

              counter = counter + 1

              modtilea = 0
              if(mod(a,a_seg)/=0)modtilea = 1

           enddo
        case (3)

           counter  = 1

           !FIRST a then b

           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 & .or.((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)                  )&
                 & .and. (b_seg>=1.or.a_seg>=1) .and. (a/a_seg+modtilea) <= 4 )

              a_seg = min(a,b) / counter + mod(min(a,b),counter)
              b_seg = a_seg

              counter = counter + 1

              modtilea = 0
              if(mod(a,a_seg)/=0)modtilea = 1

           enddo

        case (4)

           counter  = 1

           !BOTH a and b
           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)      )&
                 & .and. (b_seg>=10.or.a_seg>=10)  .and. (a/a_seg+modtilea) <= 4 .and. (b/b_seg+modtileb) <= 4  )

              b_seg = b / counter + mod(b,counter)
              a_seg = a / counter + mod(a,counter)

              counter = counter + 1

              modtilea = 0
              if(mod(a,a_seg)/=0)modtilea = 1

              modtileb = 0
              if(mod(b,b_seg)/=0)modtileb = 1

           enddo

           !then make sure that pure virtual batches have a size < thr

           do while(   ( ( b_seg**4)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**4 < nnodes) )&
                 & .and. ( b_seg>=10 )  )

              b_seg = b / counter + mod(b,counter)

              counter = counter + 1

              modtileb = 0
              if(mod(b,b_seg)/=0)modtileb = 1

           enddo

        case default

           counter  = 1

           !BOTH a and b
           do while(   ( ( b_seg**2*a_seg**2)*8.0E0_tensor_dp/(1024.0E0_tensor_dp**3) > max_mem_p_tile_in_GB &
                 &  .or. ((b/b_seg+modtileb)**2*(a/a_seg+modtilea)**2<nnodes)      )&
                 & .and. (b_seg>=2.or.a_seg>=2)  .and. (a/a_seg+modtilea) <= 4 .and. (b/b_seg+modtileb) <= 4  )

              b_seg = b / counter + mod(b,counter)
              a_seg = a / counter + mod(a,counter)

              counter = counter + 1

              modtilea = 0
              if(mod(a,a_seg)/=0)modtilea = 1

              modtileb = 0
              if(mod(b,b_seg)/=0)modtileb = 1

           enddo

        end select
        endif

  end subroutine get_symm_tensor_segmenting_simple

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   August 2014
  !Intent: Extract EOS indices from array for both occupied
  !        and virtual partitioning schemes:
  !          1. tensor_occEOS: The occupied orbitals not 
  !             assigned to the central atom are removed 
  !             while the virtual indices are unchanged.
  !          2. tensor_virtEOS: The virtual orbitals not 
  !             assigned to the central atom are removed 
  !             while the occupied indices are unchanged.
  !Input:
  !       - tensor_orig: the original tensor from which 
  !                      the data is to be extracted
  !       - noE: number of occupied Eos indices
  !       - nvE: number of virtual  Eos indices
  !       - idxo: index mapping, pos refers to occupied EOS
  !               the number at that position to the AOS
  !       - idxv: index mapping, pos refers to virtual EOS
  !               the number at that position to the AOS
  !       - decnp: extract DECNP indices rather than normal
  !                EOS indices
  !Output:
  !       - tensor_occEOS: resulting tensor allocated as 
  !                        DenseTensor containing oEOS
  !       - tensor_virtEOS: resulting tensor allocated as 
  !                        DenseTensor containing vEOS
  subroutine tensor_extract_eos_indices(tensor_orig,noE,nvE,&
                     &idxo,idxv,tensor_occEOS,tensor_virtEOS,decnp)
    implicit none
    type(tensor),intent(in) :: tensor_orig
    integer,     intent(in) :: noE, nvE
    integer,     intent(in) :: idxo(noE), idxv(nvE)

    logical,     intent(in),   optional :: decnp
    type(tensor),intent(inout),optional :: tensor_occEOS
    type(tensor),intent(inout),optional :: tensor_virtEOS

    class(BasicTensor), pointer :: Tin, Tout
    integer :: noA,nvA
    integer, dimension(4) :: new_dims
    logical :: np
    call tensor_stack_push("tensor_extract_eos_indices")

    ! Initialize stuff
    ! ****************
    noA = tensor_get_dims_idx(tensor_orig,4)   ! Total number of occupied orbitals
    nvA = tensor_get_dims_idx(tensor_orig,1)   ! Total number of virtual orbitals
    np  = .false.
    if(present(decnp))np = decnp

    ! Extract virtual EOS indices and leave occupied indices untouched
    ! ****************************************************************

    if(present(tensor_virtEOS))then

       ! Set the correct dimensions
       if(np)then
          new_dims = [nvE,noA,nvA,noA] 
       else
          new_dims = [nvE,noA,nvE,noA] 
       endif

       call tensor_init(tensor_virtEOS,new_dims)

       Tin  => tensor_orig%p
       Tout => tensor_virtEOS%p

       select type(Tin)
       class is (SweetTensor)
          select type(Tout)
          type is (DenseTensor4D)
             call tensor_extract_eos_indices_virt(Tout,Tin,nvE,idxv(1:nvE),np)
          end select
       end select

    endif

    ! Extract occupied EOS indices and leave virtual indices untouched
    ! ****************************************************************

    if(present(tensor_occEOS))then
       ! Set the correct dimensions
       if(np)then
          new_dims = [nvA,noE,nvA,noA] 
       else
          new_dims = [nvA,noE,nvA,noE] 
       endif

       call tensor_init(tensor_occEOS,new_dims)

       Tin  => tensor_orig%p
       Tout => tensor_occEOS%p

       select type(Tin)
       class is (SweetTensor)
          select type(Tout)
          type is (DenseTensor4D)
             call tensor_extract_eos_indices_occ(Tout,Tin,noE,idxo(1:noE),np)
          end select
       end select

    endif

    call tensor_stack_pop()
  end subroutine tensor_extract_eos_indices

  !Author: Dmytro Bykov (dmytro.bykov@gmail.com)
  !Date:   September 2016
  !        Convention here is (ALPHA,ALPHA,BETA,BETA)
  !Intent: Extract APHA and BETA EOS indices from array for 
  !        both occupied and virtual partitioning schemes:
  !          1. tensor_occEOS: The occupied orbitals not 
  !             assigned to the central atom are removed 
  !             while the virtual indices are unchanged.
  !          2. tensor_virtEOS: The virtual orbitals not 
  !             assigned to the central atom are removed 
  !             while the occupied indices are unchanged.
  !Input:
  !       - tensor_orig: the original tensor from which 
  !                      the data is to be extracted
  !       - noE:  number of ALPHA occupied Eos indices
  !       - nvE:  number of ALPHA virtual  Eos indices
  !       - noEb: number of BETA  occupied Eos indices
  !       - nvEb: number of BETA  virtual  Eos indices
  !       - idxo: index mapping, pos refers to occupied EOS
  !               the number at that position to the AOS
  !       - idxv: index mapping, pos refers to virtual EOS
  !               the number at that position to the AOS
  !       - idxob: the same from above but for BETA
  !       - idxvb: the same from above but for BETA
  !       - decnp: extract DECNP indices rather than normal
  !                EOS indices
  !Output:
  !       - tensor_occEOS: resulting tensor allocated as 
  !                        DenseTensor containing oEOS
  !       - tensor_virtEOS: resulting tensor allocated as 
  !                        DenseTensor containing vEOS
  subroutine tensor_extract_eos_indices_unrest(tensor_orig,noE,nvE,&
        &idxo,idxv,tensor_occEOS,tensor_virtEOS,decnp,noEb,nvEb,idxob,idxvb)
    implicit none
    type(tensor),intent(in) :: tensor_orig
    integer,     intent(in) :: noE, nvE
    integer,     intent(in) :: idxo(noE), idxv(nvE)

    logical,     intent(in),   optional :: decnp
    type(tensor),intent(inout),optional :: tensor_occEOS
    type(tensor),intent(inout),optional :: tensor_virtEOS
    integer,     intent(in) :: noEb,nvEb
    integer,     intent(in) :: idxob(noEb), idxvb(nvEb)

    class(BasicTensor), pointer :: Tin, Tout
    integer :: noA,nvA
    integer :: noAb,nvAb
    integer, dimension(4) :: new_dims
    logical :: np
    call tensor_stack_push("tensor_extract_eos_indices")

    ! Initialize stuff
    ! ****************
    noA = tensor_get_dims_idx(tensor_orig,2)   ! Total number of occupied orbitals
    nvA = tensor_get_dims_idx(tensor_orig,1)   ! Total number of virtual orbitals
    noAb = tensor_get_dims_idx(tensor_orig,4)   ! Total number of occupied orbitals
    nvAb = tensor_get_dims_idx(tensor_orig,3)   ! Total number of virtual orbitals
    np  = .false.
    if(present(decnp))np = decnp

    ! Extract virtual EOS indices and leave occupied indices untouched
    ! ****************************************************************

    if(present(tensor_virtEOS))then

       ! Set the correct dimensions
       if(np)then
          new_dims = [nvE,noA,nvA,noA] 
       else
          new_dims = [nvE,noA,nvEb,noAb] 
       endif

       call tensor_init(tensor_virtEOS,new_dims)

       Tin  => tensor_orig%p
       Tout => tensor_virtEOS%p

       select type(Tin)
       class is (SweetTensor)
          select type(Tout)
          type is (DenseTensor4D)
             call tensor_extract_eos_indices_virt(Tout,Tin,nvE,idxv(1:nvE),np)
          end select
       end select

    endif

    ! Extract occupied EOS indices and leave virtual indices untouched
    ! ****************************************************************

    if(present(tensor_occEOS))then
       ! Set the correct dimensions
       if(np)then
          new_dims = [nvA,noE,nvA,noA] 
       else
          new_dims = [nvA,noE,nvAb,noEb] 
       endif

       call tensor_init(tensor_occEOS,new_dims)

       Tin  => tensor_orig%p
       Tout => tensor_occEOS%p

       select type(Tin)
       class is (SweetTensor)
          select type(Tout)
          type is (DenseTensor4D)
             call tensor_extract_eos_indices_occ_unrest(Tout,Tin,noE,&
                          &idxo(1:noE),np,noEb,idxob(1:noEb))
          end select
       end select

    endif

    call tensor_stack_pop()
  end subroutine tensor_extract_eos_indices_unrest


  ! Extract virtual EOS indices and leave occupied indices untouched
  subroutine tensor_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)

     implicit none
     !> Array output where EOS indices are extracted
     type(DenseTensor4D),intent(inout) :: Arr
     !> Original array
     class(SweetTensor),intent(in)    :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ax,bx
     call tensor_stack_push("tensor_extract_eos_indices_virt")

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)   ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)   ! Total number of virtual orbitals

     ! Sanity checks
     ! *************

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('Negative or zero number of orbitals!',7353)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('Arr dimensions does not match (virt,occ,virt,occ) structure!',7353)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of virt orbitals
     if(nEOS > nvirt) then
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        write(lspdm_stdout,*) 'nEOS  = ', nEOS
        call tensor_status_quit('Number of EOS orbitals must be smaller than (or equal to) total number of &
           & virtual orbitals!',7474)
     end if

     ! 4. EOS indices must not exceed total number of virtual orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nvirt) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
           write(lspdm_stdout,*) 'nvirt   = ', nvirt
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('EOS index value larger than nvirt!',lspdm_stdout)
        end if
     end do

     ! Extract virtual EOS indices and store in Arr
     ! ********************************************

     ! Initiate Arr with new dimensions (nvirt_EOS,nocc,nvirt_EOS,nocc) on the
     ! local node, as the tensor will be small enough to store locally

     select type ( tensor_full )
     type is ( DenseTensor4D )


        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
        if( decnp )then
           do j=1,nocc
              do b=1,nvirt
                 do i=1,nocc
                    do a=1,nEOS
                       ax=EOS_idx(a)
                       Arr%elm(a,i,b,j) = tensor_full%elm(ax,i,b,j)
                    end do
                 end do
              end do
           end do
        else
           do j=1,nocc
              do b=1,nEOS
                 bx=EOS_idx(b)
                 do i=1,nocc
                    do a=1,nEOS
                       ax=EOS_idx(a)
                       Arr%elm(a,i,b,j) = tensor_full%elm(ax,i,bx,j)
                    end do
                 end do
              end do
           end do
        endif


#ifdef VAR_MPI
     type is( TiledDistributedTensor )

        call TiledDistributedTensor_extract_eos_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)
#endif
     class default
        call tensor_status_quit("Tensor type not implemented yet",-1)
     end select

     call tensor_stack_pop()
  end subroutine tensor_extract_eos_indices_virt

  ! Extract occupied EOS indices and leave virtual indices untouched
  subroutine tensor_extract_eos_indices_occ(Arr,tensor_full,&
                                        &nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     type(DenseTensor4D),intent(inout) :: Arr
     !> Original array
     class(SweetTensor),intent(in)     :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer :: noccb,nvirtb
     integer, dimension(4) :: new_dims
     call tensor_stack_push("tensor_extract_eos_indices_occ")

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals

     ! Sanity checks
     ! *************
     if( tensor_full%mode /= 4)then
        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): wrong mode of tensor_full",-1)
     endif

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
     if(nEOS > nocc) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nEOS = ', nEOS
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of occupied orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nocc) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
           write(lspdm_stdout,*) 'nocc = ', nocc
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('tensor_extract_eos_indices_occ: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do

     ! Extract occupied EOS indices and store in Arr
     ! *********************************************

     ! Initiate Arr with new dimensions (nvirt,nocc_EOS,nvirt,nocc_EOS)
     !call tensor_init(Arr,new_dims,4)

     select type ( tensor_full )
     type is ( DenseTensor4D )

        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
        if( decnp )then
           do j=1,nocc
              do b=1,nvirt
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       Arr%elm(a,i,b,j) = tensor_full%elm(a,ix,b,j)
                    end do
                 end do
              end do
           end do
        else
           do j=1,nEOS
              jx=EOS_idx(j)
              do b=1,nvirt
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       Arr%elm(a,i,b,j) = tensor_full%elm(a,ix,b,jx)
                    end do
                 end do
              end do
           end do
        endif

#ifdef VAR_MPI
     type is( TiledDistributedTensor )

        call TiledDistributedTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
#endif
     class default
        call tensor_status_quit("Tensor type not implemented yet",-1)
     end select


     call tensor_stack_pop()
  end subroutine tensor_extract_eos_indices_occ

  ! Extract occupied EOS indices and leave virtual indices untouched
  subroutine tensor_extract_eos_indices_occ_unrest(Arr,tensor_full,&
                                        &nEOS,EOS_idx,decnp,nEOSb,EOS_idxb)
     implicit none
     !> Array where EOS indices where are extracted
     type(DenseTensor4D),intent(inout) :: Arr
     !> Original array
     class(SweetTensor),intent(in)     :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> Number of beta EOS indices
     integer,intent(in) :: nEOSb
     !> List of beta EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOSb),intent(in) :: EOS_idxb
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer :: noccb,nvirtb
     integer, dimension(4) :: new_dims
     call tensor_stack_push("tensor_extract_eos_indices_occ")

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     noccb     = tensor_full%dims(4)  ! Total number of beta occupied orbitals
     nvirtb    = tensor_full%dims(3)  ! Total number of beta virtual orbitals

     ! Sanity checks
     ! *************
     if( tensor_full%mode /= 4)then
        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): wrong mode of tensor_full",-1)
     endif

     ! 1. Positive number of orbitals
     if( (noccb<1) .or. (nvirtb<1) ) then
        write(lspdm_stdout,*) 'noccb = ', noccb
        write(lspdm_stdout,*) 'nvirtb = ', nvirtb
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirtb/=tensor_full%dims(3)) .or. (noccb/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('tensor_extract_eos_indices_occ_unrest: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
     if(nEOSb > noccb) then
        write(lspdm_stdout,*) 'noccb = ', noccb
        write(lspdm_stdout,*) 'nEOSb = ', nEOSb
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if
     if(nEOS > nocc) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nEOS = ', nEOS
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of occupied orbitals
     do i=1,nEOSb
        if(EOS_idxb(i) > noccb) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than noccb!'
           write(lspdm_stdout,*) 'noccb = ', noccb
           write(lspdm_stdout,*) 'EOS_idxb = ', EOS_idxb(i)
           call tensor_status_quit('tensor_extract_eos_indices_occ: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do
     do i=1,nEOS
        if(EOS_idx(i) > nocc) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
           write(lspdm_stdout,*) 'nocc = ', nocc
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('tensor_extract_eos_indices_occ: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do

     ! Extract occupied EOS indices and store in Arr
     ! *********************************************

     ! Initiate Arr with new dimensions (nvirt,nocc_EOS,nvirt,nocc_EOS)
     !call tensor_init(Arr,new_dims,4)

     select type ( tensor_full )
     type is ( DenseTensor4D )

        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
        if( decnp )then
           do j=1,noccb
              do b=1,nvirtb
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       Arr%elm(a,i,b,j) = tensor_full%elm(a,ix,b,j)
                    end do
                 end do
              end do
           end do
        else
print*,"I am dense BETA EOS extraction"
           do j=1,nEOSb
              jx=EOS_idxb(j)
              do b=1,nvirtb
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       Arr%elm(a,i,b,j) = tensor_full%elm(a,ix,b,jx)
                    end do
                 end do
              end do
           end do
        endif

#ifdef VAR_MPI
     type is( TiledDistributedTensor )

        call TiledDistributedTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
#endif
     class default
        call tensor_status_quit("Tensor type not implemented yet",-1)
     end select


     call tensor_stack_pop()
  end subroutine tensor_extract_eos_indices_occ_unrest

end module tensor_interface_module

