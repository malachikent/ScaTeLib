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
  use tensor_acc_tile_module, only: tensor_acc_tile
  use tensor_put_tile_module, only: tensor_put_tile
  use tensor_get_tile_module, only: tensor_get_tile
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
  public TT_DenseReplicatedTensor                       ! dense replicated on all nodes
  public TT_TiledTensor                            ! local tiled
  public TT_TiledDistributedTensor                       ! tiled distributed on all nodes

  !The different access types in order to swith between master mediated and all at the same time accesses
  public AT_NO_PDM_ACCESS                    ! no pdm access
  public AT_MASTER_ACCESS                    ! master directed access to tensor routines
  public AT_ALL_ACCESS                       ! concerted access to tensor routines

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

  ! User-level subroutines for the tensor allocation and deallocation
  public tensor_init                         ! standard initialization should only be used without MPI or by experts
  public tensor_minit                        ! master directed initialization; sets the master directed flag AT_MASTER_ACCESS
  public tensor_ainit                        ! concerted initialization; sets the concerted flag AT_ALL_ACCESS
  public tensor_free                         ! free the tensor
  public tensor_free_tf                      ! free the tensor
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
  public tensor_set_elm                      ! set a specific element of a tensor
  public tensor_get_elm                      ! get a specific element of a tensor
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
  public tensor_print_norm_nrm               ! specific norm printing routine for a tensor
  public tensor_barrier                      ! a barrier that is carried out in both modes AT_MASTER_ACCESS and AT_ALL_ACCESS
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
  public dil_buf_size                        !tensor contraction buffer volume
  public dil_buffer                          !tensor contraction buffer
  public tensor_switch_access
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
  public pdm_tensor_sync                     ! synchronize the tensors in AT_MASTER_ACCESS mode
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
  public tensor_extract_decnp_indices        ! DEC specific: extract decnp indices of a four mode tensor
  public get_fragment_cc_energy_parallel     ! DEC specific: calculate the coupled cluster energy of a fragment
  public get_cc_energy_parallel              ! CC specific: calculate the coupled cluster energy
  public get_info_for_mpi_get_and_reorder_t1 !
  public get_rpa_energy_parallel             ! CC specific: calculate the rpa energy
  public get_sosex_cont_parallel             ! CC specific: calculate the sosex contribution to the rpa energy
  public get_starting_guess                  ! CC specific: get the MP2 starting guess for a CC calculation
  public precondition_doubles_parallel       ! CC specific: preconditioning of doubles

!#ifdef VAR_PGI
  ! tensor class functions workaround for PGI
  public :: tensor_get_nelms
  public :: tensor_get_mode
  public :: tensor_get_nlti
  public :: tensor_get_dims
  public :: tensor_get_tdim
  public :: tensor_get_ntpm
  public :: tensor_get_dims_idx
  public :: tensor_get_tdim_idx
  public :: tensor_get_ntpm_idx
  public :: tensor_assoc
  public :: tensor_deassoc
  public :: tensor_get_address
  public :: tensor_is_TiledDistributed
  public :: tensor_is_TiledReplicated
  public :: tensor_is_Dense
  public :: tensor_is_DenseReplicated
  public :: tensor_local_tile_gt
  public :: tensor_local_tile_dims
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
  integer(kind=tensor_long_int) :: ArraysCreated      = 0
  !> Number of destroyed arrays
  integer(kind=tensor_long_int) :: ArraysDestroyed    = 0
  !> Number of created arrays
  integer(kind=tensor_long_int) :: CreatedPDMArrays   = 0
  integer(kind=tensor_long_int) :: DestroyedPDMArrays = 0


  
  !> TIMINGS
  real(tensor_dp) :: tensor_time_init = 0



  !Author: Patrick Ettenhuber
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
  
  !Author: Patrick Ettenhuber
  !Date:   late 2012
  !Intent: print the norm of a tensor or a fortan array
  interface print_norm
     module procedure print_norm_fort_wrapper1_nrm,&
        &print_norm_fort_wrapper2_nrm,&
        &print_norm_fort_wrapper3_nrm,&
        &print_norm_fort_wrapper4_nrm,&
        !&tensor_print_norm_nrm,&
        &print_norm_fort_wrapper1_customprint,&
        &print_norm_fort_wrapper2_customprint,&
        &print_norm_fort_wrapper3_customprint,&
        &print_norm_fort_wrapper4_customprint,&
        !&tensor_print_norm_customprint,&
        &print_norm_fort_nolen1_customprint,&
        &print_norm_fort_nolen2_customprint,&
        &print_norm_fort_nolen3_customprint,&
        &print_norm_fort_nolen4_customprint
  end interface print_norm

 
  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface for tensor additions for the old and 
  !        the new types
  interface tensor_add
!     module procedure tensor_add_normal,&
!                    & tensor_add_arr2fullfort,&
!                    & tensor_add_fullfort2arr
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_add_class
!#endif
  end interface tensor_add

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface for zeroing a tensor 
!  interface tensor_zero
!     module procedure tensor_zero_old
!  end interface tensor_zero

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Initialize a tensor for a call from all nodes at the same time
!  interface tensor_ainit
!     module procedure tensor_ainit88,&
!                     &tensor_ainit84,&
!                     &tensor_ainit48,&
!                     &tensor_ainit44
!  end interface tensor_ainit

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Calculate the dot product between two vectorized tensors
  interface tensor_ddot
!     module procedure tensor_ddot_old
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_dot_new
!#endif
  end interface tensor_ddot

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface for scaling a tensor for the new and old types
  interface tensor_scale
!     module procedure tensor_scale_old
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_scale_new
!#endif
  end interface tensor_scale

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Calculate the hadamard product between two tensors
  interface tensor_hmul
!     module procedure tensor_hmul_normal
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_hmul_class
!#endif
  end interface tensor_hmul

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Multiply a matrix (mode 2 tensor) with a diagonal matrix
  interface tensor_dmul
!     module procedure tensor_dmul_normal
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_dmul_class
!#endif
  end interface tensor_dmul

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Copy the data from one tensor to another
  interface tensor_cp_data
!     module procedure tensor_cp_data_normal
!#ifdef VAR_TENSOR_CLASS
     module procedure SweetTensor_cp_data,&
                    & tensor_cp_data_class
!#endif
  end interface tensor_cp_data

  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: Calculate general tensor contractions (internal contractions 
  !        are not suppoted yet)
  interface tensor_contract
!     module procedure tensor_contract_symbolic, tensor_contract_normal
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_contract_symbolic_class
!#endif
  end interface tensor_contract

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: Interface to tensor initializations for the old and 
  !        the new types
  interface tensor_init
     module procedure tensor_init_normal,&
                    & tensor_init_from_tensor, &
                    & tensor_init_from_BasicTensor
  end interface tensor_init

  !Author: Patrick Ettenhuber
  !Date:   September, 2014
  !Intent: reorder a tenosor, DEPRECATED
  interface tensor_reorder
!     module procedure tensor_reorder_old
!#ifdef VAR_TENSOR_CLASS
     module procedure tensor_reorder_new
!#endif
  end interface tensor_reorder

  !Author: Patrick Ettenhuber
  !Date:   September, 2014
  !Intent: extract the EOS indices of a 4 dimensional tensor 
  !        (Divide-expand-consolidate coupled cluster specific)
!  interface tensor_extract_eos_indices
!     module procedure tensor_extract_eos_indices_tensor
!     !module procedure tensor_extract_eos_indices_tensor
!  end interface tensor_extract_eos_indices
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
  !       -st: same as pdm_slaves_signal for the new tensor types
  !       -sv: same as pdm_slaves_signal for routines without input 
  !            argument
  subroutine tensor_initialize_interface(comm,mem_ctr,pdm_slaves_signal&
        &,st,sv)
     implicit none
     integer(kind=tensor_mpi_kind), intent(in)                   :: comm
     integer(kind=tensor_long_int), target, intent(in), optional :: mem_ctr
     integer, intent(in), optional :: pdm_slaves_signal
     integer, intent(in), optional :: st,sv

     !Set the communicator
     call tensor_set_comm(comm)

     !Set the memory counter
     if(present(mem_ctr)) call set_external_mem_ctr(mem_ctr)

     !Set the slaves signal to go to pdm_tensor_sync
     if(present(pdm_slaves_signal)) call set_signal_for_slaves(pdm_slaves_signal,st=st,sv=sv)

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

     ! free the persisten array
     call free_persistent_array()

     ! free all counters
     call tensor_free_counters()

     ! free the external memory counter
     if(associated(tensor_counter_ext_mem))call unset_external_mem_ctr()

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
     integer(kind=tensor_long_int) :: len
     TENSOR_MPI_MSG_LEN = len
  end subroutine tensor_set_mpi_msg_len

  !Author: Patrick Ettenhuber
  !Intent: Set the maximum length of a segment used for the construction of
  !        tiles
  !Input:
  !       -seg_len: length of the segment in #elements
  subroutine tensor_set_global_segment_length(seg_len)
     implicit none
     integer(kind=tensor_long_int), intent(in) :: seg_len
     integer(kind=tensor_mpi_kind) :: me, master
     integer(kind=tensor_long_int) :: seg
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

  !Author: Patrick Ettenhuber
  !Intent: setting the tensor lib to debug mode
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_debug_mode_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(kind=tensor_mpi_kind) :: me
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

  !Author: Patrick Ettenhuber
  !Intent: Always synchronize the nodes after an operation for debugging
  !        purposes
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_always_sync_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(kind=tensor_mpi_kind) :: me
     me = 0
#ifdef VAR_MPI
     call tensor_get_rank(me)
     if( me == 0 .and. call_slaves )then
        call pdm_tensor_sync(JOB_SET_TENSOR_ALWAYS_SYNC_TRUE)
     endif
#endif

     tensor_always_sync = .true.
  end subroutine tensor_set_always_sync_true

  !Author: Patrick Ettenhuber
  !Intent: Set tensor lib that the the dil backend for contractions is enabled
  !Input:
  !       -call_slaves: tell the routine whether it is necessary to call the
  !                     slaves through pdm_tensor_sync
  subroutine tensor_set_dil_backend_true(call_slaves)
     implicit none
     logical, intent(in) :: call_slaves
     integer(kind=tensor_mpi_kind) :: me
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

  !Author: Patrick Ettenhuber
  !Intent: Allocate the dense portion of a tensor
  !Input:
  !       -T: Tensor
  !       -bg: allocate the dense portion on the background buffer (LSDALTON)
  !       -change: change the tensor type to TT_DenseTensor
!  subroutine tensor_allocate_dense(T,bg,change)
!     implicit none
!     type(tensor), intent(inout) :: T
!     logical, optional, intent(in) :: bg, change
!     logical :: bg_int, change_int
!
!     bg_int = .false.
!     if(present(bg))bg_int = bg
!     change_int = .false.
!     if(present(change))change_int = change
!
!     call memory_allocate_tensor_dense(T, bg_int)
!
!     if(change_int)T%itype=TT_DenseTensor
!
!  end subroutine tensor_allocate_dense



  !Author: Patrick Ettenhuber
  !Date:   2013
  !Intent: add a scaled array to another array. The data may have 
  !        different distributions in the two arrays to be added.
  !        adding according to x = (a *) x + b * y where a is optional
  !Input:
  !       -b: scaling factor for y
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from x to match y  (x -> y)
  !Output:
  !       -x: result tensor
!  subroutine tensor_add_normal(x,b,y,a,order)
!     implicit none
!     type(tensor),    intent(inout)        :: x
!     type(tensor),    intent(in)           :: y
!     real(tensor_dp), intent(in)           :: b
!     integer,         intent(in), optional :: order(x%mode)
!     real(tensor_dp), intent(in), optional :: a
!
!     real(tensor_dp),pointer :: buffer(:)
!     real(tensor_dp) :: pre2
!     integer :: ti,i,nel,o(x%mode),ro(x%mode)
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!
!     pre2 = 1.0E0_tensor_dp
!     if(present(a))pre2 = a
!
!     if(x%mode/=y%mode)call tensor_status_quit("ERROR(tensor_add_normal): modes of arrays not compatible",-1)
!
!     do i=1,x%mode
!        if(present(order))then
!           o(i) = order(i)
!        else
!           o(i) = i
!        endif
!        if(x%dims(o(i)) /= y%dims(i))call tensor_status_quit("ERROR(tensor_add_normal): dims of arrays not &
!           &compatible (with the given order)",-1)
!     enddo
!
!     do i = 1, x%mode
!        ro(o(i)) = i
!     enddo
!
!     select case(x%itype)
!
!     case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!        select case(y%itype)
!        case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!           if( x%mode == 1 .or. .not.present(order))then
!              if(present(a))then
!                 if(a==0.0E0_tensor_dp)then
!                    x%elm1 = 0.0E0_tensor_dp
!                 else if(a/=1.0E0_tensor_dp)then
!                    call dscal(int(x%nelms),a,x%elm1,1)
!                 endif
!              endif
!              call daxpy(int(x%nelms),b,y%elm1,1,x%elm1,1)
!           else
!              call array_reorder(b,y%elm1,y%dims,ro,pre2,x%elm1)
!           end if
!
!#ifdef VAR_MPI
!           if(x%itype==TT_DenseReplicatedTensor)call tensor_sync_replicated(x)
!#endif
!
!        case(TT_TiledDistributedTensor)
!#ifdef VAR_MPI
!
!           call tensor_alloc_mem(buffer,y%tsize)
!           !TODO:IMPLEMENT MULTIPLE BUFFERING AND MOVE TO lspdm_tensor_operations!!!!!!
!           do ti=1,y%ntiles
!              call get_tile_dim(nel,y,ti)
!
!#ifdef TENSORS_IN_LSDALTON
!              call time_start_phase( PHASE_COMM )
!#endif
!              call tensor_get_tile(y,int(ti,kind=tensor_standard_int),buffer,nel)
!#ifdef TENSORS_IN_LSDALTON
!              call time_start_phase( PHASE_WORK )
!#endif
!
!              call tile_in_fort(b,buffer,ti,int(y%tdim),pre2,x%elm1,x%dims,int(x%mode),ro)
!           enddo
!           call tensor_free_mem(buffer)
!
!#ifdef TENSORS_IN_LSDALTON
!           call time_start_phase( PHASE_COMM )
!#endif
!           if(x%itype==TT_DenseReplicatedTensor)call tensor_sync_replicated(x)
!#ifdef TENSORS_IN_LSDALTON
!           call time_start_phase( PHASE_WORK )
!#endif
!
!#endif 
!
!        case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_add):not yet implemented y%itype 1",lspdm_stdout)
!        end select
!
!#ifdef VAR_MPI
!     case(TT_TiledDistributedTensor)
!
!        select case(y%itype)
!        case(TT_TiledDistributedTensor)
!
!           call tensor_add_par(pre2,x,b,y,ro)
!
!        case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_add):not yet implemented y%itype 2",lspdm_stdout)
!        end select
!
!#endif
!     case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_add_normal):not yet implemented x%itype",lspdm_stdout)
!     end select
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!  end subroutine tensor_add_normal
  !Author: Patrick Ettenhuber
  !Date:   September, 2015
  !Intent: add a scaled array to another array. The data may have 
  !        different distributions in the two arrays to be added.
  !        adding according to x = (a *) x + b * y where a is optional
  !Input:
  !       -b: scaling factor for y
  !       -y: tensor to be scaled and added to x
  !       -a: optional scaling of x
  !       -order: optional reorder argument from x to match y  (x -> y)
  !Output:
  !       -x:   result tensor
  !       -buf: buffer information
  subroutine tensor_add_class(x,b,y,a,order,buf)
     implicit none
     type(tensor), intent(inout)        :: x
     type(tensor), intent(in)           :: y
     real(tensor_dp),  intent(in)           :: b
     integer,          intent(in),    optional :: order(:)
     real(tensor_dp),  intent(in),    optional :: a
     type(buffer_spec),intent(inout), optional :: buf

#ifdef VAR_TENSOR_CLASS
     class(BasicTensor), pointer :: T1, T2

     T1 => x%p
     T2 => y%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_add(T1,b,T2,a=a,order=order,buf=buf)

        end select
     end select
#endif

  end subroutine tensor_add_class

#ifdef VAR_TENSOR_CLASS
  subroutine SweetTensor_add(x,b,y,a,order,buf)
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
     type(buffer_spec), optional :: buf
     real(tensor_dp),pointer :: buffer(:)
     real(tensor_dp) :: pre1
     integer :: ti,i,nel,o(x%mode), ro(x%mode)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     pre1 = 1.0E0_tensor_dp
     if(present(a))pre1 = a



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

           call tensor_alloc_mem(buffer,y%tsize)
           !TODO:IMPLEMENT MULTIPLE BUFFERING AND MOVE TO lspdm_tensor_operations!!!!!!
           do ti=1,y%ntiles

              nel = get_Tsize_c(int(ti),int(y%dims),int(y%tdim),int(y%mode))

#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif
              call tensor_get_tile(y,int(ti,kind=tensor_standard_int),buffer,nel)
#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_WORK )
#endif

              call tile_in_fort(b,buffer,ti,int(y%tdim),pre1,x%p,x%dims,int(x%mode),ro)
           enddo
           call tensor_free_mem(buffer)

#endif

        class default
           call tensor_status_quit("ERROR(SweetTensor_add):not yet implemented y%itype 1",lspdm_stdout)
        end select

#ifdef VAR_MPI
     type is (TiledDistributedTensor)

        select type(y)
        class is (SweetTensor)

           call PDMTensor_add_par(pre1,x,b,y,o,buf=buf)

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
  end subroutine SweetTensor_add
#endif

  !Author: Thomas Kjaergaard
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
!  subroutine tensor_dmul_normal(x,b,d,y,a,order)
!     implicit none
!     !> array input, this is the result array with overwritten data
!     type(tensor),intent(inout) :: x
!     !> array to add
!     type(tensor),intent(in) :: y
!     !> scaling factor for array y
!     real(tensor_dp),intent(in) :: b,d(:)
!     !> order the second array such that it fits the first
!     integer, intent(in), optional :: order(x%mode)
!     !> optional argument to scale x on the fly
!     real(tensor_dp), intent(in), optional :: a
!     real(tensor_dp),pointer :: buffer(:)
!     real(tensor_dp) :: pre2
!     integer :: ti,i,nel,o(x%mode),m,n
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!
!     pre2 = 1.0E0_tensor_dp
!     if(present(a))pre2 = a
!
!     if(x%mode /= 2) call tensor_status_quit("ERROR(tensor_dmul_normal): only implemented for mode 2 tensors",-1)
!
!     if(x%mode/=y%mode)call tensor_status_quit("ERROR(tensor_dmul_normal): modes of arrays not compatible",-1)
!
!     do i=1,x%mode
!        if(present(order))then
!           o(i) = order(i)
!        else
!           o(i) = i
!        endif
!        if(x%dims(i) /= y%dims(o(i)))call tensor_status_quit("ERROR(tensor_dmul_normal): dims of arrays not &
!           &compatible (with the given order)",-1)
!     enddo
!
!
!     select case(x%itype)
!
!     case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!        select case(y%itype)
!        case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!           n = x%dims(1)
!           m = x%dims(2)
!
!           if(abs(pre2)<1.0E-15)then
!              x%elm1 = 0.0E0_tensor_dp
!           else if(abs(pre2-1.0E0_tensor_dp)>1.0E-15)then
!              call dscal(x%nelms,pre2,x%elm1,1)
!           endif
!
!           if (o(1) == 1 .and. o(2) == 2) then
!
!              do i=1,n
!                 call daxpy(m,b*d(i),y%elm1(i),n,x%elm1(i),n)
!              enddo
!
!           else if (o(1)==2 .and. o(2)==1) then
!
!              do i=1,m
!                 call daxpy(n,b*d(i),y%elm1(n*(i-1)+1),1,x%elm1(i),m)
!              enddo
!           else
!              call tensor_status_quit("ERROR(tensor_dmul_normal): wrong order",-1)
!           end if
!
!#ifdef VAR_MPI
!           if(x%itype==TT_DenseReplicatedTensor)call tensor_sync_replicated(x)
!#endif
!
!        case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_add):not yet implemented y%itype 1",lspdm_stdout)
!        end select
!
!     case(TT_TiledDistributedTensor)
!
!        select case(y%itype)
!#ifdef VAR_MPI
!        case(TT_TiledDistributedTensor)
!
!           call tensor_dmul_normal_par(pre2,x,b,d,y,o)
!#endif
!
!        case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_add):not yet implemented y%itype 2",lspdm_stdout)
!        end select
!
!     case default
!           print *,x%itype,y%itype
!           call tensor_status_quit("ERROR(tensor_dmul_normal):not yet implemented x%itype",lspdm_stdout)
!     end select
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!  end subroutine tensor_dmul_normal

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
  subroutine tensor_dmul_class(x,b,d,y,a,order)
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
#ifdef VAR_TENSOR_CLASS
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
#endif

  end subroutine tensor_dmul_class

#ifdef VAR_TENSOR_CLASS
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
#endif

  !Author: Patrick Ettenhuber
  !Intent: Transform the basis of each mode of all input tensors
  !Input: -> see the respective input arguments below
!  subroutine tensor_transform_basis(U,nus,tens,whichU,t,maxtensmode,ntens,bg)
!     implicit none
!     !> specify the number of thensors that should be transformed
!     integer, intent(in) :: ntens,nus,maxtensmode
!     !list of which index of the trafo matrices to contract with the tensor index
!     integer, intent(in) :: t(maxtensmode,ntens)
!     ! list of which u to use to contract with the tensor index
!     integer, intent(in) :: whichU(maxtensmode,ntens)
!     !this contains the transformation matrices
!     type(tensor), intent(in) :: U(nus)
!     !this contains the tensors
!     type(tensor), intent(in) :: tens(ntens)
!     !use bg buf for temp alloc
!     logical, intent(in), optional :: bg
!
!     !internal variables
!     integer :: itens, imode, it_mode, isort
!     integer :: ord(maxtensmode)
!     type(tensor) :: AUX, AUX1, AUX2
!     real(tensor_dp), parameter :: p10 = 1.0E0_tensor_dp
!     real(tensor_dp), parameter :: p00 = 0.0E0_tensor_dp
!
!     do itens=1,ntens
!
!        it_mode = tens(itens)%mode
!
!
!        !initialize a tensor that has exactly the same type and distribution as
!        !the one that should be tansformed
!        call tensor_init(AUX, tens(itens)%dims, it_mode, &
!           & pdm         = tens(itens)%access_type, &
!           & tensor_type = tens(itens)%itype, &
!           & tdims       = int(tens(itens)%tdim), &
!           & fo          = int(tens(itens)%offset), &
!           & bg          = bg ) 
!
!
!        do imode = 1, it_mode
!
!           do isort = 1, it_mode
!              if(isort == imode)then
!                 ord(isort) = 1
!              else if(isort < imode )then
!                 ord(isort) = isort+1
!              else if(isort > imode )then
!                 ord(isort) = isort
!              endif
!           enddo
!
!           !USE ALIASES FOR THE ACTUAL CONTRACTION
!           if( mod(imode,2) == 0)then
!              AUX1 = AUX
!              AUX2 = tens(itens)
!           else
!              AUX1 = tens(itens)
!              AUX2 = AUX
!           endif
!
!           call tensor_contract_normal(p10,U(whichU(imode,itens)),AUX1,[t(imode,itens)],&
!              &[imode],1,p00,AUX2,ord(1:it_mode),force_sync=.true.)
!
!        enddo
!
!        call tensor_free(AUX)
!     enddo
!
!  end subroutine tensor_transform_basis


  !Author: Patrick Ettenhuber
  !Date:   late 2012
  !Intent: add a scaled fortran array to a tensor. The data may have 
  !        different distributions in the two arrays to be added
  !        x = x + b * y
  !Input:
  !       - b :        scaling factor for fortarry
  !       - fortarry : array to be scaled and added to x
  !       - order :    optional reorder argument from x to match y  
  !                    (x -> y)
  !       - iwrk :     optional length of the working space
  !Output:
  !       - arrx :     result tensor
  !       - wrk :      optional working space
!  subroutine tensor_add_fullfort2arr(arrx,b,fortarry,order,wrk,iwrk)
!    implicit none
!    real(tensor_dp), intent(in)    :: fortarry(*)
!    real(tensor_dp), intent(in)    :: b
!    type(tensor),    intent(inout) :: arrx
!    integer,         intent(in),   optional    :: order(arrx%mode)
!    integer(kind=tensor_long_int), intent(in),    optional :: iwrk
!    real(tensor_dp),               intent(inout), optional :: wrk(*)
!
!    integer :: o(arrx%mode)
!    !> check if there is enough memory to send a full tile, this will die out
!    integer :: i
!    real(tensor_dp) :: MemFree,tilemem
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase( PHASE_WORK )
!#endif
!
!    do i=1,arrx%mode
!      o(i) = i
!    enddo
!    if(present(order))o=order
!    select case(arrx%itype)
!      case(TT_DenseTensor)
!        if(.not.present(order))then
!          call daxpy(int(arrx%nelms),b,fortarry,1,arrx%elm1,1)
!        else
!          call tensor_status_quit("ERROR(tensor_add_fullfort2arr1):not implemented",-1)
!        endif
!      case(TT_TiledTensor)
!        call tensor_status_quit("ERROR(tensor_add_fullfort2arr):not implemented",-1)
!      case(TT_TiledDistributedTensor)
!#ifdef VAR_MPI
!        call tensor_scatter(b,fortarry,1.0E0_tensor_dp,arrx,arrx%nelms,oo=order,wrk=wrk,iwrk=iwrk)
!#endif
!    end select
!
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase( PHASE_WORK )
!#endif
!  end subroutine tensor_add_fullfort2arr
!
!  !Author: Patrick Ettenhuber
!  !Date:   late 2012
!  !Intent: add a scaled tensor to a fortran array. The data may have 
!  !        different distributions in the two arrays to be added.
!  !        adding according to x =  x + b * y
!  !Input:
!  !       - b :        scaling factor for fortarry
!  !       - arry :     tensor to be scaled and added to x
!  !       - order :    optional reorder argument from x to match y  
!  !                    (x -> y)
!  !       - iwrk :     optional length of the working space
!  !Output:
!  !       - fortarrx : result fortran array
!  !       - wrk :      optional working space
!  subroutine tensor_add_arr2fullfort(fortarrx,b,arry,order,wrk,iwrk)
!    implicit none
!    real(tensor_dp), intent(inout) :: fortarrx(*)
!    real(tensor_dp), intent(in)    :: b
!    type(tensor),    intent(in)    :: arry
!    integer,         intent(in),    optional   :: order(arry%mode)
!    integer(kind=tensor_long_int), intent(in),    optional :: iwrk
!    real(tensor_dp),               intent(inout), optional :: wrk(*)
!
!    !> check if there is enough memory to send a full tile, this will die out
!    integer :: i
!    real(tensor_dp) :: MemFree,tilemem
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase( PHASE_WORK )
!#endif
!
!    select case(arry%itype)
!      case(TT_DenseTensor)
!        call daxpy(int(arry%nelms),b,arry%elm1,1,fortarrx,1)
!      case(TT_TiledTensor)
!        call tensor_status_quit("ERROR(tensor_add_fullfort2arr):not implemented",-1)
!      !case(TT_TiledDistributedTensor)
!      !  !call add_tileddata2fort(arry,b,fortarrx,arry%nelms,.true.,order = order)
!      !  call tensor_gather(b,arry,1.0E0_tensor_dp,fortarrx,arry%nelms,oo=order,wrk=wrk,iwrk=iwrk)
!     case default
!        call tensor_status_quit("ERROR(tensor_add_arr2fullfort) not implemented",-1)
!    end select
!
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase( PHASE_WORK )
!#endif
!  end subroutine tensor_add_arr2fullfort
!
!  !> \brief Hadamard product Aij = pre1*Aij*Bij
!  !> \author Patrick Ettenhuber
!  !> \date 2015
!  subroutine tensor_hmul_normal(A,B,pre1,order)
!     implicit none
!     !> array input, this is the result array with overwritten data
!     type(tensor),intent(inout) :: A
!     type(tensor),intent(in) :: B
!     !> scaling factor for array A and B
!     real(tensor_dp),intent(in), optional :: pre1
!     integer,        intent(in), optional :: order(:)
!     real(tensor_dp),pointer :: xp(:), yp(:)
!     integer :: o(A%mode), ro(A%mode), m
!     integer :: mx(A%mode), my(B%mode), xm
!     integer :: xd(A%mode), yd(B%mode), ym
!     logical :: simple_order
!     integer(tensor_long_int) :: nelms,i
!     real(tensor_dp) :: pre
!
!     if(A%mode/=B%mode)call tensor_status_quit("ERROR(tensor_hmul_normal): modes of arrays not compatible",-1)
!
!     if( present(pre1) ) then
!        pre = pre1
!     else
!        pre = 1.0E0_tensor_dp
!     endif
!
!     if(A%mode/=B%mode)call tensor_status_quit("ERROR(SweetTensor_hmul): modes of arrays not compatible",-1)
!
!     simple_order = .true.
!     do i=1,A%mode
!        if(present(order))then
!           o(i) = order(i)
!           if( o(i) /= i ) simple_order = .false.
!        else
!           o(i) = i
!        endif
!        if(A%dims(o(i)) /= B%dims(i))call tensor_status_quit("ERROR(SweetTensor_hmul): dims of arrays not &
!           &compatible (with the given order)",-1)
!     enddo
!     do i = 1, A%mode
!        ro(o(i)) = i
!     enddo
!
!        
!     select case(A%itype)
!
!     case(TT_DenseTensor)
!        
!        select case(B%itype)
!
!        case(TT_DenseTensor)
!
!           xp => A%elm1
!           yp => B%elm1
!
!           nelms = A%nelms
!
!           xd = A%dims
!           yd = B%dims
!
!           xm = A%mode
!           ym = B%mode
!
!           if( simple_order )then
!
!              if( abs(pre - 1.0E0_tensor_dp) > 1.0E-13_tensor_dp)then
!                 !omp parallel do default(none) private(i) shared(xp,yp,nelms,pre)
!                 do i = 1, nelms
!                    xp(i) = pre*xp(i)*yp(i)
!                 end do
!                 !omp end parallel do
!              else
!                 !omp parallel do default(none) private(i) shared(xp,yp,nelms)
!                 do i = 1, nelms
!                    xp(i) = xp(i)*yp(i)
!                 end do
!                 !omp end parallel do
!              endif
!           else
!              if( abs(pre - 1.0E0_tensor_dp) > 1.0E-13_tensor_dp)then
!                 !$omp parallel do default(none) private(i,mx,my) shared(xp,yp,xd,yd,xm,ym,o,pre)
!                 do i = 1, nelms
!                    call get_midx(i,mx,xd,xm)
!                    do m=1,xm
!                       my(m)=mx(o(m))
!                    enddo
!
!                    xp(i) = pre*xp(i)*yp(get_cidx(my,yd,ym))
!                 end do
!                 !$omp end parallel do
!              else
!                 !$omp parallel do default(none) private(i,mx,my) shared(xp,yp,xd,yd,xm,ym,o)
!                 do i = 1, nelms
!                    call get_midx(i,mx,xd,xm)
!                    do m=1,xm
!                       my(m)=mx(o(m))
!                    enddo
!
!                    xp(i) = xp(i)*yp(get_cidx(my,yd,ym))
!                 end do
!                 !$omp end parallel do
!              endif
!           endif
!
!        case default
!           print *,A%itype,B%itype
!           call tensor_status_quit("ERROR(tensor_hmul_normal):not yet implemented B%itype",lspdm_stdout)
!        end select
!
!#ifdef VAR_MPI
!     case(TT_TiledDistributedTensor)
!        
!        select case(B%itype)
!
!        case(TT_TiledDistributedTensor)
!
!           call tensor_hmul_par(A,B,pre1=pre1)
!        case default
!           print *,A%itype,B%itype
!           call tensor_status_quit("ERROR(tensor_hmul_normal):not yet implemented B%itype",lspdm_stdout)
!        end select
!#endif
!     case default
!        print *,A%itype,B%itype
!        call tensor_status_quit("ERROR(tensor_hmul_normal):not available A%itype",lspdm_stdout)
!     end select
!    
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!   end subroutine tensor_hmul_normal

  !Author: Patrick Ettenhuber
  !Intent: add a scaled array to another array. The data may have different
  !        distributions in the two arrays to be added.
  !        adding according to A = alpha * A * B 
  !Input:
  !       -A: result tensor
  !       -B: second tensor of the product
  !       -alpha: scaling factor for the result
  !       -order: optional reorder argument from A to match B  (A -> B)
  subroutine tensor_hmul_class(alpha,A,B,order)
     implicit none
     real(tensor_dp),intent(in)     :: alpha
     type(tensor),intent(inout) :: A
     type(tensor),intent(in)    :: B
     integer, intent(in), optional  :: order(:)
     !Internal
#ifdef VAR_TENSOR_CLASS
     class(BasicTensor), pointer :: T1, T2

     T1 => A%p
     T2 => B%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_hmul(alpha,T1,T2,order=order)

        end select
     end select
#endif
   end subroutine tensor_hmul_class
#ifdef VAR_TENSOR_CLASS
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

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     pre1 = alpha

     if(x%mode/=y%mode)call tensor_status_quit("ERROR(SweetTensor_hmul): modes of arrays not compatible",-1)

     simple_order = .true.
     do i=1,x%mode
        if(present(order))then
           o(i) = order(i)
           if( o(i) /= i ) simple_order = .false.
        else
           o(i) = i
        endif
        if(x%dims(o(i)) /= y%dims(i))call tensor_status_quit("ERROR(SweetTensor_hmul): dims of arrays not &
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

           print *,"WARNING(SweetTensor_hmul): needs to be implemented efficiently for tiled tensors"

           if( simple_order )then
              do i = 1, x%nelms
                 call get_midx(i,my,x%dims,x%mode)
                 x%p(i) = pre1*x%p(i)*y%get_elm(my)
              end do
           else

              do i = 1, x%nelms
                 call get_midx(i,mx,x%dims,x%mode)
                 do m=1,x%mode
                    my(m)=mx(o(m))
                 enddo

                 x%p(i) = pre1*x%p(i)*y%get_elm(my)
              end do
           endif

        class default
           call tensor_status_quit("ERROR(SweetTensor_hmul):not yet implemented y%itype 1",lspdm_stdout)
        end select

#ifdef VAR_MPI
     type is (TiledDistributedTensor)

        select type(y)
        class is (SweetTensor)

           call PDMTensor_hmul_par(pre1,x,y,o)

        class default
           call tensor_status_quit("ERROR(SweetTensor_hmul):not yet implemented y%itype 2",lspdm_stdout)
        end select

#endif
     class default
           call tensor_status_quit("ERROR(SweetTensor_hmul):not yet implemented x%itype",lspdm_stdout)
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
  end subroutine SweetTensor_hmul
#endif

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
  !       - mem  : optional memory argument, how many bytes may be 
  !                allocated
  !       - iwrk : optional lenght of the working space
  !       - force_sync : synchronize all nodes after the contraction 
  !Output:
  !       - wrk  : optional working space
  !       - C    : result tensor
  subroutine tensor_contract_class(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,&
        &order,mem,wrk,iwrk,force_sync)
     implicit none
     type(tensor), intent(in)    :: A,B
     type(tensor), intent(inout) :: C
     real(tensor_dp),  intent(in)    :: pre1,pre2
     integer,          intent(in)             :: nmodes2c
     integer,          intent(in):: m2cA(nmodes2c), m2cB(nmodes2c)
     integer,                       intent(in),    optional :: order(:)
     real(tensor_dp),               intent(in),    optional :: mem
     real(tensor_dp),               intent(inout), optional :: wrk(:)
     integer(kind=tensor_long_int), intent(in),    optional :: iwrk
     logical,                       intent(in),    optional :: force_sync

#ifdef VAR_TENSOR_CLASS
     call tensor_contract_cp(pre1,A%p,B%p,m2cA,m2cB,nmodes2c,pre2,C%p,&
           &order=order,mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
#endif

  end subroutine tensor_contract_class

#ifdef VAR_TENSOR_CLASS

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
  !       - mem  : optional memory argument, how many bytes may be 
  !                allocated
  !       - iwrk : optional lenght of the working space
  !       - force_sync : synchronize all nodes after the contraction 
  !Output:
  !       - wrk  : optional working space
  !       - C    : result tensor
  subroutine tensor_contract_cp(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,&
        &order,mem,wrk,iwrk,force_sync)
     implicit none
     class(BasicTensor), intent(in)    :: A,B
     class(BasicTensor), intent(inout) :: C
     real(tensor_dp),    intent(in)    :: pre1,pre2
     integer,            intent(in)    :: nmodes2c
     integer,            intent(in)    :: m2cA(nmodes2c), m2cB(nmodes2c)
     integer,                       intent(in),    optional :: order(:)
     real(tensor_dp),               intent(in),    optional :: mem
     real(tensor_dp),               intent(inout), optional :: wrk(:)
     integer(kind=tensor_long_int), intent(in),    optional :: iwrk
     logical,                       intent(in),    optional :: force_sync

     select type(A)
     class is (SweetTensor)
        select type(B)
        class is (SweetTensor)
           select type(C)
           class is (SweetTensor)
              call tensor_contract_class_sweet(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,&
                    &order=order,mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
           class default
              call tensor_status_quit("ERROR(tensor_contract_cp): C needs to be class SweetTensor",-1)
           end select
        class default
           call tensor_status_quit("ERROR(tensor_contract_cp): B needs to be class SweetTensor",-1)
        end select
     class default
        call tensor_status_quit("ERROR(tensor_contract_cp): A needs to be class SweetTensor",-1)
     end select

  end subroutine tensor_contract_cp

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !        Dmitry I. Lyakh (MPI-3 DIL backend)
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
     type(tensor), intent(inout):: C
     character*(*),    intent(in)   :: contract_spec
     type(tensor), intent(in)   :: A,B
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
     integer :: nlpar, nrpar, neqs, npar, sublen
     integer :: maxcharlen, maxcharlenA, maxcharlenB, maxcharlenC
     integer :: lcontr_par(2), rcontr_par(2), lfree_par(2), rfree_par(2)
     character, pointer :: spec(:), str(:), arg_idx(:,:)
     character(len(contract_spec)) :: cspec, cstr, dstr, estr
     character(len(contract_spec)) :: left_arg_label, right1_arg_label, right2_arg_label
     integer, pointer :: left_par_pos(:), right_par_pos(:), idx(:)
     logical :: stands_with, comm_s,  comm_sA, comm_sB, comm_sC, check_left, check_right
     integer, pointer :: cmA(:), cmB(:), ordC(:)
     integer :: nm2c
     real(tensor_dp), pointer      :: w(:)
     integer(kind=tensor_long_int) :: ws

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
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): not enough index bearing arguments",4884)
     endif
     if( nlpar > 4 )then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): too many index bearing arguments",4884)
     endif
     if( nlpar /= nrpar)then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): unbalanced parenthesis",4884)
     endif
     npar = nlpar
     call tensor_alloc_mem(left_par_pos,npar); call tensor_alloc_mem(right_par_pos,npar)

     ! find the equal sign to split left from right arguments
     neqs = count( spec == '=' )
     if( neqs /= 1 )then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): exactly one equal sign allowed/necessary",4884)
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
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): alpha not allowd on the left side of =",4884)
     endif
     if( index( trim(cstr), beta_s ) /= 0 ) then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): beta not allowd on the left side of =",4884)
     endif

     lfree_par = 0; rfree_par = 0
     ncontr = 0; nfree = 0
     do i = 1, npar

        maxcharlen = 1

        if( left_par_pos(i)>=right_par_pos(i) ) then
           call tensor_status_quit("ERROR(tensor_contract_symbolic_class): something went wrong finding the parenthesis",4884)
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

        ! extract the string between two parenthesis to check for the presence
        ! of alpha or beta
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
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): prefactor alpha may only appear once",4884)
           endif
           alpha_p = r + j
        endif

        ! check beta input sanity
        j = index( trim(cstr), beta_s )
        if( j /= 0 )then
           if( beta_p /= 0)then
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): prefactor beta may only appear once",4884)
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
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): too many arguments &
                 &for the contraction",4884)
           endif
           lcontr_par(ncontr) = left_par_pos(i)
           rcontr_par(ncontr) = right_par_pos(i)
           if( ncontr == 1) then
              if( idxs /= tensor_get_mode(A) )then
                 call tensor_status_quit("ERROR(tensor_contract_symbolic_class): the argument and the&
                    & input tensor for A have different modes",488)
              endif
              maxcharlenA = maxcharlen
              comm_sA     = comm_s
           else
              if( idxs /= tensor_get_mode(B) )then
                 call tensor_status_quit("ERROR(tensor_contract_symbolic_class): the argument and the&
                    & input tensor for B have different modes",488)
              endif
              maxcharlenB = maxcharlen
              comm_sB     = comm_s
           endif
        else
           nfree = nfree + 1
           if( nfree > 2 )then
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): only one additional &
                 &tensor for addition from the right",488)
           endif
           if( nfree == 2 .and. maxcharlen /= maxcharlenC)then
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): wrong input for the indices in C",488)
           endif
           lfree_par(nfree) = left_par_pos(i)
           rfree_par(nfree) = right_par_pos(i)
           if( idxs /= tensor_get_mode(C) )then
              call tensor_status_quit("ERROR(tensor_contract_symbolic_class): the argument and the&
                 & input tensor for C have different modes",488)
           endif
           maxcharlenC = maxcharlen
           comm_sC     = comm_s
        endif

     enddo

     if( (alpha_p /= 0 .and. .not. present(alpha)) .or. (alpha_p == 0 .and. present(alpha)))then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): inconsistent string/input for alpha",4884)
     endif
     if( (beta_p /= 0 .and. .not. present(beta)) .or. (beta_p == 0 .and. present(beta)))then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): inconsistent string/input for beta",4884)
     endif

     if(ncontr/=2)then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): something wrong with the contraction specification",4884)
     endif

     ! get the index strings
     call tensor_alloc_mem(left1_order,  maxcharlenC*tensor_get_mode(C))
     call get_internal_order(spec(lfree_par(1)+1:rfree_par(1)-1),left1_order, maxcharlenC, int(tensor_get_mode(C)))
     ! check whether the orders of C coincide
     if( nfree == 2 )then
        call tensor_alloc_mem(left2_order,  maxcharlenC*tensor_get_mode(C))
        call get_internal_order(spec(lfree_par(2)+1:rfree_par(2)-1),left2_order, maxcharlenC, int(tensor_get_mode(C)))
        write(cstr,*)left1_order
        write(dstr,*)left2_order
        if( trim(cstr) /= trim(dstr) )then
           call tensor_status_quit("ERROR(tensor_contract_symbolic_class): C has to have the same order left and right of =",4884)
        endif
        call tensor_free_mem(left2_order)
     endif

     ! define the left argument name
     left_arg_len = left_par_pos(1) - 1

     write(left_arg_label,*) spec(1:left_arg_len)
     left_arg_label = adjustl(left_arg_label)

     ! check if the label of C occurs once more in the string besides being left argument
     argC_pl = index( cspec, trim(left_arg_label) )
     argC_pr = index( cspec, trim(left_arg_label), back=.true. )

     if( nfree==2 .and. argC_pr==argC_pl)then
        call tensor_status_quit("ERROR(tensor_contract_symbolic_class): labels for C left and right do not match",4884)
     endif

     ! check how to update or overwrite the left argument
     if( spec(eq_p-1) == "+" )then

        if(  argC_pr > 1 )then
           call tensor_status_quit("ERROR(tensor_contract_symbolic_class): update specification douplicated by&
              & += and additional specification of C",4884)
        endif

        ! Update
        pre2 = 1.0E0_tensor_dp

     else

        if(  argC_pr /= argC_pl)then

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

     if(present(buf))then
        call tensor_buffer_spec_set(buf,[1_tensor_long_int],outsize=ws,p1=w)
        call tensor_contract_class(pre1,A,B,cmA,cmB,nm2c,pre2,C,ordC,wrk=w,iwrk=ws,force_sync=force_sync)
        call tensor_buffer_spec_unset(buf)
     else
        call tensor_contract_class(pre1,A,B,cmA,cmB,nm2c,pre2,C,ordC,force_sync=force_sync)
     endif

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

  end subroutine tensor_contract_symbolic_class
#endif

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !        Dmitry I. Lyakh (MPI-3 DIL backend)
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
!  subroutine tensor_contract_symbolic(C,contract_spec,A,B,&
!        &alpha,beta,err,force_sync,buf)
!     implicit none
!     type(tensor),    intent(inout):: C
!     character*(*),   intent(in)   :: contract_spec
!     type(tensor),    intent(in)   :: A,B
!     integer,           intent(out),   optional :: err
!     real(tensor_dp),   intent(in),    optional :: alpha,beta
!     logical,           intent(in),    optional :: force_sync
!     type(buffer_spec), intent(inout), optional :: buf
!
!     !internal variables (PETT)
!     integer :: i,j, pos_eq, first, last
!     integer :: lleft_p,  lright_p
!     integer :: r1left_p, r1right_p
!     integer :: r2left_p, r2right_p
!     integer :: r3left_p, r3right_p
!     real(tensor_dp) :: pre1,pre2
!     integer :: left_arg_len
!     character, pointer :: left1_order(:), left2_order(:), right1_order(:), right2_order(:)
!     character(5), parameter:: alpha_s = 'alpha'
!     character(4), parameter:: beta_s  = 'beta'
!     integer :: argC_pl, argC_pr, alpha_p, beta_p, eq_p
!     integer :: k,l,m,n, offs, idxs, r,s, nfree, ncontr, strlen
!     integer :: nlpar, nrpar, neqs, npar, sublen
!     integer :: maxcharlen, maxcharlenA, maxcharlenB, maxcharlenC
!     integer :: lcontr_par(2), rcontr_par(2), lfree_par(2), rfree_par(2)
!     character, pointer :: spec(:), str(:), arg_idx(:,:)
!     character(len(contract_spec)+1) :: cspec, cstr, dstr, estr
!     character(len(contract_spec)+1) :: left_arg_label, right1_arg_label, right2_arg_label
!     integer, pointer :: left_par_pos(:), right_par_pos(:), idx(:)
!     logical :: stands_with, comm_s,  comm_sA, comm_sB, comm_sC, check_left, check_right
!     integer, pointer :: cmA(:), cmB(:), ordC(:)
!     integer :: nm2c
!     real(tensor_dp), pointer      :: w(:)
!     integer(kind=tensor_long_int) :: ws
!
!     if(present(err)) err = 0
!
!     ! we assume that the order of tensors reference in the input string is C=1, A=2 and B=3
!
!     ! Remove blank characters from input string and adjust l to new length
!     l = 0; j = 0
!     do i =1, len(contract_spec); if( contract_spec(i:i) /= ' ' ) l = l + 1; enddo
!     call tensor_alloc_mem(spec,l); call tensor_alloc_mem(idx,l); call tensor_alloc_mem(str,l)
!     do i =1, len(contract_spec)
!        if( contract_spec(i:i) /= ' ' )then
!           j = j + 1
!           spec(j:j) = contract_spec(i:i)
!        endif
!     enddo
!
!     ! align spec and cspec and work with whatever is more convenient
!     write(cspec,*) spec(1:j)
!     cspec = adjustl(cspec)
!     
!     pre1 = 1.0E0_tensor_dp
!
!     ! sanity check: the number of openened and closed parenthesis has to match,
!     ! and continue only using npar as the number of consistently closed
!     ! parenthesis
!     nlpar = count( spec == '(' ); nrpar = count( spec == ')' )
!     if( nlpar < 3 )then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): not enough index bearing arguments",4884)
!     endif
!     if( nlpar > 4 )then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): too many index bearing arguments",4884)
!     endif
!     if( nlpar /= nrpar)then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): unbalanced parenthesis",4884)
!     endif
!     npar = nlpar
!     call tensor_alloc_mem(left_par_pos,npar); call tensor_alloc_mem(right_par_pos,npar)
!
!     ! find the equal sign to split left from right arguments
!     neqs = count( spec == '=' )
!     if( neqs /= 1 )then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): exactly one equal sign allowed/necessary",4884)
!     endif
!     idx = index( spec, '=' ); do i = 1,l; if (idx(i)==1)then; eq_p = i; exit; endif; enddo
!
!     ! find the arguments in the input string
!     idx = index( spec, '(' ); j=0; do i = 1,l; if (idx(i)==1)then; j = j + 1; left_par_pos(j)  = i; endif; enddo
!     idx = index( spec, ')' ); j=0; do i = 1,l; if (idx(i)==1)then; j = j + 1; right_par_pos(j) = i; endif; enddo
!
!     ! define the index strings for all arguments, find out whether to use ","
!     ! comma separated or character indices for the lists and transform them
!     ! into the internal index format
!     maxcharlenA = 1; maxcharlenB = 1; maxcharlenC = 1
!     alpha_p     = 0; beta_p      = 0
!
!     ! check that no alpha or beta is specified for the left argument (excpet in
!     ! the parenthesis)
!     write(cstr,*) spec(1:left_par_pos(1)),spec(right_par_pos(1):eq_p)
!     if( index( trim(cstr), alpha_s ) /= 0 ) then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): alpha not allowd on the left side of =",4884)
!     endif
!     if( index( trim(cstr), beta_s ) /= 0 ) then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): beta not allowd on the left side of =",4884)
!     endif
!
!     lfree_par = 0; rfree_par = 0
!     ncontr = 0; nfree = 0
!     do i = 1, npar
!
!        maxcharlen = 1
!
!        if( left_par_pos(i)>=right_par_pos(i) ) then
!           call tensor_status_quit("ERROR(tensor_contract_symbolic): something went wrong finding the parenthesis",4884)
!        endif
!
!        ! If a comma is detected between the parenthesis we assume a comma
!        ! separated list for the  parenthesis
!        comm_s = any( spec(left_par_pos(i):right_par_pos(i)) == "," ) 
!        if( comm_s ) then
!           ! use a comma separated list 
!           sublen = right_par_pos(i)-left_par_pos(i)-1
!           idx(1:sublen) = index(spec(left_par_pos(i)+1:right_par_pos(i)-1),',')
!           k = 0; idxs = 1
!           do j = 1,sublen
!              if( idx(j) == 0 )then
!                 k = k + 1
!                 maxcharlen = max(maxcharlen,k)
!              else
!                 k = 0
!                 idxs = idxs + 1
!              endif
!           enddo
!        else
!           ! use the indices given as a string
!           idxs = right_par_pos(i)-left_par_pos(i)-1
!        endif
!
!        ! extract the string between two parenthesis to check for the presence
!        ! of alpha or beta
!        r = right_par_pos(i)
!        if( i < npar)then
!           s = left_par_pos(i+1)
!        else
!           s = l
!        endif
!        write(cstr,*) spec( r : s )
!
!        ! check alpha input sanity
!        j = index( trim(cstr), alpha_s )
!        if( j /= 0 )then
!           if( alpha_p /= 0)then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): prefactor alpha may only appear once",4884)
!           endif
!           alpha_p = r + j
!        endif
!
!        ! check beta input sanity
!        j = index( trim(cstr), beta_s )
!        if( j /= 0 )then
!           if( beta_p /= 0)then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): prefactor beta may only appear once",4884)
!           endif
!           beta_p = r + j
!        endif
!
!        ! Identify the parenthesis that specify the contraction
!        stands_with = .false.
!
!        if(i>1)then
!           check_left = .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '=' ) )
!           check_left = check_left .and. .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '+' ) )
!           check_left = check_left .and. .not. (any( spec(right_par_pos(i-1):left_par_pos(i))  == '-' ) )
!        else
!           check_left = .false.
!        endif
!        if(i<npar)then
!           check_right = .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '=' ) )
!           check_right = check_right .and. .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '+' ) )
!           check_right = check_right .and. .not. (any( spec(right_par_pos(i):left_par_pos(i+1))  == '-' ) )
!        else
!           check_right = .false.
!        endif
!        stands_with = check_left .or. check_right
!
!        if( stands_with ) then
!           ncontr = ncontr + 1
!           if( ncontr > 2 )then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): too many arguments for the contraction",4884)
!           endif
!           lcontr_par(ncontr) = left_par_pos(i)
!           rcontr_par(ncontr) = right_par_pos(i)
!           if( ncontr == 1) then
!              if( idxs /= A%mode )then
!                 call tensor_status_quit("ERROR(tensor_contract_symbolic): the argument and the&
!                    & input tensor for A have different modes",488)
!              endif
!              maxcharlenA = maxcharlen
!              comm_sA     = comm_s
!           else
!              if( idxs /= B%mode )then
!                 call tensor_status_quit("ERROR(tensor_contract_symbolic): the argument and the&
!                    & input tensor for B have different modes",488)
!              endif
!              maxcharlenB = maxcharlen
!              comm_sB     = comm_s
!           endif
!        else
!           nfree = nfree + 1
!           if( nfree > 2 )then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): only one additional tensor for addition from the right",488)
!           endif
!           if( nfree == 2 .and. maxcharlen /= maxcharlenC)then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): wrong input for the indices in C",488)
!           endif
!           lfree_par(nfree) = left_par_pos(i)
!           rfree_par(nfree) = right_par_pos(i)
!           if( idxs /= C%mode )then
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): the argument and the&
!                 & input tensor for C have different modes",488)
!           endif
!           maxcharlenC = maxcharlen
!           comm_sC     = comm_s
!        endif
!
!     enddo
!
!     if( (alpha_p /= 0 .and. .not. present(alpha)) .or. (alpha_p == 0 .and. present(alpha)))then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): inconsistent string/input for alpha",4884)
!     endif
!     if( (beta_p /= 0 .and. .not. present(beta)) .or. (beta_p == 0 .and. present(beta)))then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): inconsistent string/input for beta",4884)
!     endif
!
!     if(ncontr/=2)then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): something wrong with the contraction specification",4884)
!     endif
!
!     ! get the index strings
!     call tensor_alloc_mem(left1_order,  maxcharlenC*C%mode)
!     call get_internal_order(spec(lfree_par(1)+1:rfree_par(1)-1),left1_order, maxcharlenC, int(C%mode))
!     ! check whether the orders of C coincide
!     if( nfree == 2 )then
!        call tensor_alloc_mem(left2_order,  maxcharlenC*C%mode)
!        call get_internal_order(spec(lfree_par(2)+1:rfree_par(2)-1),left2_order, maxcharlenC, int(C%mode))
!        write(cstr,*)left1_order
!        write(dstr,*)left2_order
!        if( trim(cstr) /= trim(dstr) )then
!           if(present(err))then
!              err = 4484
!           else
!              call tensor_status_quit("ERROR(tensor_contract_symbolic): C has to have the same order left and right of =",4884)
!           endif
!        endif
!        call tensor_free_mem(left2_order)
!     endif
!
!     ! define the left argument name
!     left_arg_len = left_par_pos(1) - 1
!
!     write(left_arg_label,*) spec(1:left_arg_len)
!     left_arg_label = adjustl(left_arg_label)
!
!     ! check if the label of C occurs once more in the string besides being left argument
!     argC_pl = index( cspec, trim(left_arg_label) )
!     argC_pr = index( cspec, trim(left_arg_label), back=.true. )
!
!     if( nfree==2 .and. argC_pr==argC_pl)then
!        call tensor_status_quit("ERROR(tensor_contract_symbolic): labels for C left and right do not match",4884)
!     endif
!
!     ! check how to update or overwrite the left argument
!     if( spec(eq_p-1) == "+" )then
!
!        if(  argC_pr > 1 )then
!           call tensor_status_quit("ERROR(tensor_contract_symbolic): update specification douplicated by&
!              & += and additional specification of C",4884)
!        endif
!
!        ! Update
!        pre2 = 1.0E0_tensor_dp
!
!     else
!
!        if(  argC_pr /= argC_pl)then
!
!           ! Scaled addition
!           pre2 = 1.0E0_tensor_dp
!
!           ! check if argument C is disconnnected from alpha or beta  by one of the critical characters
!           ! check alpha
!           if( alpha_p /= 0 )then
!              stands_with = .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '=' ) 
!              stands_with = stands_with .and. .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '+' )
!              stands_with = stands_with .and. .not. any( spec(min(argC_pr, alpha_p) : max(argC_pr, alpha_p))  == '-' ) 
!              if( stands_with) pre2 = pre2 * alpha
!           endif
!
!           ! check beta
!           if( beta_p /= 0 )then
!              stands_with = .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '=' )
!              stands_with = stands_with .and. .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '+' )
!              stands_with = stands_with .and. .not.  any( spec(min(argC_pr, beta_p) : max(argC_pr, beta_p)) == '-' )
!              if( stands_with) pre2 = pre2 * beta
!           endif
!
!        else
!
!           ! overwrite
!           pre2 = 0.0E0_tensor_dp
!
!        endif
!
!     endif
!     
!     maxcharlen = max(maxcharlenA,maxcharlenB,maxcharlenC)
!
!     ! get the right index strings
!     call tensor_alloc_mem(right1_order,maxcharlenA*A%mode)
!     call tensor_alloc_mem(right2_order,maxcharlenB*B%mode)
!
!     call get_internal_order(spec(lcontr_par(1)+1:rcontr_par(1)-1),right1_order, maxcharlenA, int(A%mode))
!     call get_internal_order(spec(lcontr_par(2)+1:rcontr_par(2)-1),right2_order, maxcharlenB, int(B%mode))
!
!     ! Find scaling factor for A*B
!     pre1 = 1.0E0_tensor_dp
!
!     ! check if argument A is disconnnected from alpha or beta  by one of the critical characters
!     ! check alpha
!     if( alpha_p /= 0 )then
!        stands_with = .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '=' ) 
!        stands_with = stands_with .and. .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '+' )
!        stands_with = stands_with .and. .not. any( spec(min(lcontr_par(1), alpha_p) : max(lcontr_par(1), alpha_p))  == '-' ) 
!        if( stands_with ) pre1 = pre1 * alpha
!     endif
!
!     ! check beta
!     if( beta_p /= 0 )then
!        stands_with = .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '=' )
!        stands_with = stands_with .and. .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '+' )
!        stands_with = stands_with .and. .not.  any( spec(min(lcontr_par(1), beta_p) : max(lcontr_par(1), beta_p)) == '-' )
!        if( stands_with) pre1 = pre1 * beta
!     endif
!
!     nm2c = 0
!     do j = 1, B%mode
!
!        write( dstr, * ) right2_order(1+(j-1)*maxcharlenB:maxcharlenB+(j-1)*maxcharlenB)
!
!        do i = 1, A%mode
!
!           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)
!
!           if( trim(cstr) == trim(dstr) ) nm2c = nm2c + 1
!        enddo
!     enddo
!
!     call tensor_alloc_mem(cmA,nm2c)
!     call tensor_alloc_mem(cmB,nm2c)
!     call tensor_alloc_mem(ordC,C%mode)
!     k = 0; m = 0; r = 1; s = 1
!
!     do j = 1, B%mode
!
!        ! Convert the string from B
!        write( dstr, * ) right2_order(1+(j-1)*maxcharlenB:maxcharlenB+(j-1)*maxcharlenB)
!
!        do i = 1, A%mode
!
!           ! convert the string from A
!           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)
!
!           if( cstr == dstr )then
!              m = m + 1
!              cmA(m) = i
!              cmB(m) = j
!           endif
!
!        enddo
!     enddo
!
!     k = 0
!     do i = 1, A%mode
!        if( .not. any( cmA == i ) )then
!
!           write( cstr, * ) right1_order(1+(i-1)*maxcharlenA:maxcharlenA+(i-1)*maxcharlenA)
!
!           CloopA: do j = 1, C%mode
!
!              write( estr, * ) left1_order(1+(j-1)*maxcharlenC:maxcharlenC+(j-1)*maxcharlenC)
!
!              if( trim(cstr) == trim(estr) )then
!                 k = k + 1
!                 ordC(j) = k
!                 exit CloopA
!              endif
!
!           enddo CloopA
!        endif
!     enddo
!     do i = 1, B%mode
!        if( .not. any( cmB == i ) )then
!
!           write( cstr, * ) right2_order(1+(i-1)*maxcharlenB:maxcharlenB+(i-1)*maxcharlenB)
!
!           CloopB: do j = 1, C%mode
!
!              write( estr, * ) left1_order(1+(j-1)*maxcharlenC:maxcharlenC+(j-1)*maxcharlenC)
!
!              if( trim(cstr) == trim(estr) )then
!                 k = k + 1
!                 ordC(j) = k
!                 exit CloopB
!              endif
!
!           enddo CloopB
!        endif
!     enddo
!
!     if(present(buf))then
!        call tensor_buffer_spec_set(buf,[1_tensor_long_int],outsize=ws,p1=w)
!        call tensor_contract_normal(pre1,A,B,cmA,cmB,nm2c,pre2,C,ordC,wrk=w,iwrk=ws,force_sync=force_sync)
!        call tensor_buffer_spec_unset(buf)
!     else
!        call tensor_contract_normal(pre1,A,B,cmA,cmB,nm2c,pre2,C,ordC,force_sync=force_sync)
!     endif
!
!     !! Free all
!     call tensor_free_mem(left1_order)
!     call tensor_free_mem(right1_order)
!     call tensor_free_mem(right2_order)
!     call tensor_free_mem(spec)
!     call tensor_free_mem(str)
!     call tensor_free_mem(idx)
!     call tensor_free_mem(left_par_pos)
!     call tensor_free_mem(right_par_pos)
!     call tensor_free_mem(cmA)
!     call tensor_free_mem(cmB)
!     call tensor_free_mem(ordC)
!
!  end subroutine tensor_contract_symbolic

  subroutine get_internal_order(str,ord,mC,mode)
     implicit none
     character, intent(in) :: str(:)
     integer, intent(in)   :: mc,mode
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

#ifdef VAR_TENSOR_CLASS
  !> \brief simple general tensor conraction of the type C = pre1 * A * B + pre2 * C
  !> \author Patrick Ettenhuber, Dmitry I. Lyakh (MPI-3 DIL backend)
  recursive subroutine tensor_contract_class_sweet(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,mem,wrk,iwrk,force_sync)
     implicit none
     class(SweetTensor), intent(in):: A,B                       !left and right tensors
     class(SweetTensor), intent(inout):: C                      !destination tensor
     !Arguments specifying the contraction
     real(tensor_dp), intent(in):: pre1,pre2                   ! prefactors
     integer, intent(in) :: nmodes2c                           ! number of contracted dims
     integer, intent(in) :: m2cA(nmodes2c), m2cB(nmodes2c)     ! contracted dims in left and right tensors
     !Optional arguments
     integer, intent(in), optional :: order(C%mode)             ! order argument for the last tensor 
     real(tensor_dp), intent(in), optional:: mem                ! memory to use for buffering if no external buffer provided
     real(tensor_dp), intent(inout), optional:: wrk(:)          ! external buffer
     integer(kind=tensor_long_int), intent(in), optional:: iwrk ! length of external buffer to use, has to be provided with wrk 
     logical, intent(in), optional:: force_sync                 ! invoke a barrier after the contraction
     integer:: i,j,k
     logical:: contraction_mode
     integer:: rorder(C%mode), o(C%mode), sw_order(C%mode)
     character(26), parameter:: elett='abcdefghijklmnopqrstuvwxyz'
     integer(4):: i0,i1,i2,tcm(128)

     !Argument check:
     if( (A%mode-nmodes2c) + (B%mode-nmodes2c) /= C%mode) then
        call tensor_status_quit("ERROR(tensor_contract): invalid contraction pattern",-1)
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
           call tensor_status_quit("ERROR(tensor_contract): Contracted modes in A and B incompatible",-1)
        endif
     enddo


#ifdef VAR_MPI
     select type(A)
     class is (DenseTensor)
     type is(TiledDistributedTensor)
     class default
        call tensor_status_quit("ERROR(tensor_contract): Not implemented for type of A",-1)
     end select
     select type(B)
     class is (DenseTensor)
     type is(TiledDistributedTensor)
     class default
        call tensor_status_quit("ERROR(tensor_contract): Not implemented for type of B",-1)
     end select
     select type(C)
     class is (DenseTensor)
     type is(TiledDistributedTensor)
     class default
        call tensor_status_quit("ERROR(tensor_contract): Not implemented for type of C",-1)
     end select
      
     select type(C)
     type is(TiledDistributedTensor)
        select type(A)
        class is (DenseTensor)
           select type(B)
           class is (DenseTensor)
              !call tensor_contract_dense_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,&
              !   &mem=mem,wrk=wrk,iwrk=iwrk)
              print *,"needs to be implemented"
           type is(TiledDistributedTensor)
              do i=1,A%mode-nmodes2c
                 sw_order((B%mode-nmodes2c)+i) = o(i)
              enddo
              do i=1,B%mode-nmodes2c
                 sw_order(i) = o((A%mode-nmodes2c)+i)
              enddo
              call tensor_contract_class_sweet(pre1,B,A,m2cB,m2cA,nmodes2c,pre2,C,&
                    &order=sw_order,mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
           end select
        type is(TiledDistributedTensor)
           call lspdm_tensor_contract_class(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,o,&
              & mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
        end select
     class default
        call tensor_status_quit("ERROR(tensor_contract): Not implemented for type of C",-1)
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
#endif

  end subroutine tensor_contract_class_sweet
#endif

  !> \brief simple general tensor conraction of the type C = pre1 * A * B + pre2 * C
  !> \author Patrick Ettenhuber, Dmitry I. Lyakh (MPI-3 DIL backend)
!  subroutine tensor_contract_normal(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,mem,wrk,iwrk,force_sync)
!     implicit none
!     real(tensor_dp), intent(in):: pre1,pre2                  !prefactors
!     type(tensor), intent(in):: A,B                       !left and right tensors
!     integer, intent(in):: nmodes2c                       !number of contracted dims
!     integer, intent(in):: m2cA(nmodes2c), m2cB(nmodes2c) !contracted dims in left and right tensors
!     type(tensor), intent(inout):: C                      !destination tensor
!     integer, intent(inout):: order(C%mode)               !C dim x maps onto (A*B) dim order(x)
!     real(tensor_dp), intent(in), optional:: mem              !???
!     real(tensor_dp), intent(inout), optional:: wrk(:)        !external buffer
!     integer(kind=tensor_long_int), intent(in), optional:: iwrk      !???
!     logical, intent(in), optional:: force_sync           !???
!     !internal variables (PETT)
!     integer:: i,j,k
!     logical:: contraction_mode
!     integer:: rorder(C%mode), o(C%mode), sw_order(C%mode)
!     !internal variables (DIL)
!     character(256):: tcs
!#ifdef VAR_MPI
!     type(dil_tens_contr_t):: tch
!     integer(INTL):: dil_mem
!     integer(INTD):: i0,i1,i2,i3,tcl,errc,tcm(MAX_TENSOR_RANK*2)
!     integer(INTD):: tens_rank,tens_dims(MAX_TENSOR_RANK),tens_bases(MAX_TENSOR_RANK)
!     integer(INTD):: ddims(MAX_TENSOR_RANK),ldims(MAX_TENSOR_RANK),rdims(MAX_TENSOR_RANK)
!     integer(INTD):: dbase(MAX_TENSOR_RANK),lbase(MAX_TENSOR_RANK),rbase(MAX_TENSOR_RANK)
!#endif
!     character(26), parameter:: elett='abcdefghijklmnopqrstuvwxyz'
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!
!!Argument check:
!     if( (A%mode-nmodes2c) + (B%mode-nmodes2c) /= C%mode) then
!        call tensor_status_quit("ERROR(tensor_contract): invalid contraction pattern",-1)
!     endif
!
!     do i = 1,C%mode
!        rorder(order(i)) = i
!     enddo
!
!     do i = 1,nmodes2c
!        if(A%dims(m2cA(i))/=B%dims(m2cB(i))) then
!           call tensor_status_quit("ERROR(tensor_contract): Contracted modes in A and B incompatible",-1)
!        endif
!     enddo
!
!
!!Execute tensor contraction:
!     if(.not.tensor_contract_dil_backend) then !PETT backend
!
!      select case(A%itype)
!      case(TT_DenseTensor,TT_DenseReplicatedTensor)
!        select case(B%itype)
!        case(TT_DenseTensor,TT_DenseReplicatedTensor)
!           select case(C%itype)
!           case(TT_DenseTensor,TT_DenseReplicatedTensor)
!              call tensor_contract_dense_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,&
!                 &mem=mem,wrk=wrk,iwrk=iwrk)
!#ifdef VAR_MPI
!              if(C%itype==TT_DenseReplicatedTensor)call tensor_sync_replicated(C)
!#endif
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_simple): C%itype not implemented",-1)
!           end select
!        case(TT_TiledDistributedTensor)
!           select case(C%itype)
!           case(TT_TiledDistributedTensor)
!              do i=1,A%mode-nmodes2c
!                 do j=1,C%mode
!                    if(order(j) == i)then
!                       sw_order(j) = i + (B%mode-nmodes2c)
!                    endif
!                 enddo
!              enddo
!              do i=1,B%mode-nmodes2c
!                 do j=1,C%mode
!                    if(order(j)-(A%mode-nmodes2c) == i)then
!                       sw_order(j) = i + (A%mode-nmodes2c) - 1
!                    endif
!                 enddo
!              enddo
!#ifdef VAR_MPI
!              call lspdm_tensor_contract_simple(pre1,B,A,m2cB,m2cA,nmodes2c,pre2,C,sw_order,&
!                 & mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
!#endif
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_simple): C%itype not implemented",-1)
!           end select
!        case default
!           call tensor_status_quit("ERROR(tensor_contract_simple): B%itype not implemented",-1)
!        end select
!      case(TT_TiledDistributedTensor)
!
!        select case(B%itype)
!
!        case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!           select case(C%itype)
!#ifdef VAR_MPI
!           case(TT_TiledDistributedTensor)
!
!              call lspdm_tensor_contract_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,&
!                 & mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
!#endif
!           case default
!              call tensor_status_quit("error(tensor_contract_simple): c%itype not implemented",-1)
!           end select
!
!        case(TT_TiledDistributedTensor)
!           select case(C%itype)
!#ifdef VAR_MPI
!           case(TT_TiledDistributedTensor)
!              call lspdm_tensor_contract_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,&
!                 & mem=mem,wrk=wrk,iwrk=iwrk,force_sync=force_sync)
!#endif
!           case default
!              call tensor_status_quit("error(tensor_contract_simple): c%itype not implemented",-1)
!           end select
!
!        case default
!           call tensor_status_quit("ERROR(tensor_contract_simple): B%itype not implemented",-1)
!        end select
!      case default
!        call tensor_status_quit("ERROR(tensor_contract_simple): A%itype not implemented",-1)
!      end select
!
!     else !`DIL backend (Fortran-2008 & MPI-3)
!#ifdef VAR_MPI
!        i0 = 0
!        i1 = 0
!        k = 1
!        do i = 1, A%mode
!           i0 = i0 + 1
!           contraction_mode=.false.
!           do j=1,nmodes2c
!              !           contraction_mode = contraction_mode.or.(m2cA(j) == i)
!              if(m2cA(j) == i) then
!                 contraction_mode = .true.
!                 i2=j
!                 exit
!              endif
!           enddo
!           if(.not.contraction_mode) then
!              i1 = i1 + 1
!              tcm(i0) = i1
!              if(A%dims(i) /= C%dims(rorder(k))) then
!                 call tensor_status_quit("ERROR(tensor_contract): Uncontracted modes in A and C incompatible",-1)
!              endif
!              k=k+1
!           else
!              tcm(i0) = -i2
!           endif
!        enddo
!        do i = 1, B%mode
!           i0 = i0 + 1
!           contraction_mode=.false.
!           do j=1,nmodes2c
!              !           contraction_mode = contraction_mode.or.(m2cB(j) == i)
!              if(m2cB(j) == i) then
!                 contraction_mode = .true.
!                 i2=j
!                 exit
!              endif
!           enddo
!           if(.not.contraction_mode) then
!              i1 = i1 + 1
!              tcm(i0) = i1
!              if(B%dims(i) /= C%dims(rorder(k))) then
!                 call tensor_status_quit("ERROR(tensor_contract): Uncontracted modes in B and C incompatible",-1)
!              endif
!              k=k+1
!           else
!              tcm(i0) = -i2
!           endif
!        enddo
!
!        if(k-1/=C%mode) then
!           call tensor_status_quit("ERROR(tensor_contract): this should have resulted in a seg fault earlier",-1)
!        endif
!        !Get the symbolic tensor contraction pattern:
!        tcs(1:2)='D('; tcl=2; i1=C%mode
!        do i0=1,i1; tcs(tcl+1:tcl+2)=elett(i0:i0)//','; tcl=tcl+2; enddo
!        if(tcs(tcl:tcl).ne.',') tcl=tcl+1; tcs(tcl:tcl)=')'
!        tcs(tcl+1:tcl+4)='+=L('; tcl=tcl+4; i2=0
!        do i0=1,A%mode
!           i2=i2+1; i3=abs(tcm(i2))
!           if(tcm(i2).gt.0) then !uncontracted index
!             tcs(tcl+1:tcl+2)=elett(i3:i3)//','; tcl=tcl+2
!           elseif(tcm(i2).lt.0) then !contracted index
!             tcs(tcl+1:tcl+2)=elett(i1+i3:i1+i3)//','; tcl=tcl+2
!           else
!             call tensor_status_quit('ERROR(tensor_contract): DIL backend: symbolic part failed (A)!',-1)
!           endif
!        enddo
!        if(tcs(tcl:tcl).ne.',') tcl=tcl+1; tcs(tcl:tcl)=')'
!        tcs(tcl+1:tcl+3)='*R('; tcl=tcl+3
!        do i0=1,B%mode
!           i2=i2+1; i3=abs(tcm(i2))
!           if(tcm(i2).gt.0) then !uncontracted index
!             tcs(tcl+1:tcl+2)=elett(i3:i3)//','; tcl=tcl+2
!           elseif(tcm(i2).lt.0) then !contracted index
!             tcs(tcl+1:tcl+2)=elett(i1+i3:i1+i3)//','; tcl=tcl+2
!           else
!             call tensor_status_quit('ERROR(tensor_contract): DIL backend: symbolic part failed (B)!',-1)
!           endif
!        enddo
!        if(tcs(tcl:tcl).ne.',') tcl=tcl+1; tcs(tcl:tcl)=')'
!        if(DIL_DEBUG) write(*,*) '#DEBUG(DIL): symbolic: '//tcs(1:tcl)
!        !Set tensor arguments:
!        call dil_clean_tens_contr(tch)
!
!        !Set the formal tensor contraction specification:
!
!        !Perform the tensor contraction:
!#endif
!
!     endif
!
!#ifdef TENSORS_IN_LSDALTON
!     call time_start_phase( PHASE_WORK )
!#endif
!  end subroutine tensor_contract_normal

!  subroutine tensor_contract_dense_simple(pre1,A,B,m2cA,m2cB,nmodes2c,pre2,C,order,mem,wrk,iwrk)
!     implicit none
!     real(tensor_dp), intent(in)    :: pre1,pre2
!     type(tensor), intent(in)    :: A,B
!     integer, intent(in)        :: nmodes2c
!     integer, intent(in)        :: m2cA(nmodes2c), m2cB(nmodes2c)
!     type(tensor), intent(inout) :: C
!     integer, intent(inout)     :: order(C%mode)
!     real(tensor_dp), intent(in),    optional :: mem
!     real(tensor_dp), intent(inout), target, optional :: wrk(:)
!     integer(kind=tensor_long_int), intent(in),     optional :: iwrk
!     !internal variables
!     real(tensor_dp), pointer :: wA(:),  wB(:), wC(:)
!     integer :: ordA(A%mode), ordB(B%mode), ro(C%mode), dims_product(C%mode)
!     integer :: m_gemm, n_gemm, k_gemm, ldA,ldB
!     integer :: i,j,k,l
!     logical :: contraction_mode, use_wrk_space
!     character :: tA, tB
!
!     !in the case of simle matrices do not allocate buffer space
!     ! TODO: this can be generalized for cases where the modes to contract are
!     ! the outer modes of a tensor
!     if(A%mode == 2 .and. B%mode == 2 .and. C%mode == 2)then
!
!        m_gemm = C%dims(1)
!        n_gemm = C%dims(2)
!        wC => C%elm1
!
!        if(order(1) == 1 .and. order(2) == 2)then
!
!           select case (m2cA(1))
!           case(1)
!              tA = 't'
!              k_gemm = A%dims(1)
!           case(2)
!              tA = 'n'
!              k_gemm = A%dims(2)
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_dense_simple): undefined contraction mode A",-1)
!           end select
!           select case (m2cB(1))
!           case(1)
!              tB = 'n'
!           case(2)
!              tB = 't'
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_dense_simple): undefined contraction mode B",-1)
!           end select
!
!
!           wA => A%elm1
!           ldA = A%dims(1)
!           wB => B%elm1
!           ldB = B%dims(1)
!
!
!        else if(order(1) == 2 .and. order(2) == 1)then
!
!           select case (m2cA(1))
!           case(1)
!              tB = 'n'
!              k_gemm = A%dims(1)
!           case(2)
!              tB = 't'
!              k_gemm = A%dims(2)
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_dense_simple): undefined contraction mode A",-1)
!           end select
!           select case (m2cB(1))
!           case(1)
!              tA = 't'
!           case(2)
!              tA = 'n'
!           case default
!              call tensor_status_quit("ERROR(tensor_contract_dense_simple): undefined contraction mode B",-1)
!           end select
!
!           wA => B%elm1
!           ldA = B%dims(1)
!           wB => A%elm1
!           ldB = A%dims(1)
!
!        endif
!
!        call dgemm(tA,tB,m_gemm,n_gemm,k_gemm,pre1,wA,ldA,wB,ldB,pre2,wC,m_gemm)
!
!        wA => null()
!        wB => null()
!        wC => null()
!
!     !GENERAL TENSOR CONTRACTION
!     else
!
!        do i = 1, C%mode
!           ro(order(i)) = i
!        enddo
!
!        if(present(mem))then
!           !use provided memory information to allcate space
!           if(mem < (((A%nelms + B%nelms + C%nelms) * 8.0 )/ 1024.0**3))then
!              print *,"WARNING(tensor_contract_dense_simple): too little memory &
!                 &given, will try to allocate needed space anyways"
!           endif
!           use_wrk_space = .false.
!        else if(present(wrk).and.present(iwrk))then
!           !just assoctiate pointers to work space provided
!           if(A%nelms + B%nelms + C%nelms > iwrk)then
!              print *,"WARNING(tensor_contract_dense_simple): too small work space &
!                 &given, will try to allocate needed space"
!              use_wrk_space = .false.
!           else
!              use_wrk_space = .true.
!           endif
!        else
!           use_wrk_space = .false.
!        endif
!
!        if(use_wrk_space)then
!           wA => wrk(1:A%nelms)
!           wB => wrk(A%nelms + 1 : A%nelms + B%nelms )
!           wC => wrk(A%nelms + B%nelms + 1 : A%nelms + B%nelms + C%nelms )
!        else
!           call tensor_alloc_mem(wA,A%nelms)
!           call tensor_alloc_mem(wB,B%nelms)
!           call tensor_alloc_mem(wC,C%nelms)
!        endif
!
!        m_gemm = 1
!        n_gemm = 1
!        !get the uncontracted mode indices of the A and B arrays
!        k = 1
!        do i = 1, A%mode
!           contraction_mode=.false.
!           do j=1,nmodes2c
!              contraction_mode = contraction_mode.or.(m2cA(j) == i)
!           enddo
!           if(.not.contraction_mode)then
!              ordA(k) = i
!              m_gemm  = m_gemm * C%dims(ro(k))
!              k=k+1
!           endif
!        enddo
!
!        if(k-1/=A%mode-nmodes2c)then
!           call tensor_status_quit("ERROR(tensor_contract_dense_simple): something wrong in ordering",-1)
!        endif
!
!        k_gemm = 1
!        do i = 1,nmodes2c
!           ordA(k-1+i) = m2cA(i)
!           ordB(i)     = m2cB(i)
!           k_gemm      = k_gemm * A%dims(m2cA(i))
!        end do
!
!        l = 1
!        do i = 1, B%mode
!           contraction_mode=.false.
!           do j=1,nmodes2c
!              contraction_mode = contraction_mode.or.(m2cB(j) == i)
!           enddo
!           if(.not.contraction_mode)then
!              ordB(nmodes2c+l) = i
!              n_gemm           = n_gemm * C%dims(ro(k))
!              k=k+1
!              l=l+1
!           endif
!        enddo
!
!        call array_reorder(1.0E0_tensor_dp,A%elm1,A%dims,ordA,0.0E0_tensor_dp,wA)
!
!        call array_reorder(1.0E0_tensor_dp,B%elm1,B%dims,ordB,0.0E0_tensor_dp,wB)
!
!        call dgemm('n','n',m_gemm,n_gemm,k_gemm,1.0E0_tensor_dp,wA,m_gemm,wB,k_gemm,0.0E0_tensor_dp,wC,m_gemm)
!
!        do i=1,C%mode
!           dims_product(i) = C%dims(ro(i))
!        enddo
!
!        !ADD THE FINALIZED TILE TO THE LOCAL TILE IN THE CORRECT ORDER
!        call array_reorder(pre1,wC,dims_product,order,pre2,C%elm1)
!
!        if(use_wrk_space)then
!           wA => null()
!           wB => null()
!           wC => null()
!        else
!           call tensor_free_mem(wA)
!           call tensor_free_mem(wB)
!           call tensor_free_mem(wC)
!        endif
!     endif
!  end subroutine tensor_contract_dense_simple


  !> \brief array dotprduct, the arrays may have different distributions
  !> \author Patrick Ettenhuber
  !> \date some time at the end 2012
  function tensor_dot_new(T1,T2,opt_par,order) result(res)
    implicit none
    !> the two arrays to calculate the dotproduct from
    type(tensor), intent(in)  :: T1, T2
    !> optional integer specifying on which node the result should be stored
    integer, optional, intent(in) :: opt_par
    !> optional, T1 -[order]-> T2
    integer, optional, intent(in) :: order(:)
    real(tensor_dp) :: res
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer   :: A, B

    A => T1%p
    B => T2%p
    
    select type(A)
    class is (SweetTensor)
       select type(B)
       class is (SweetTensor)
          res = SweetTensor_dot( A, B, opt_par=opt_par, order = order)
       end select
    end select
#else
    res = 0.0E0_tensor_dp
#endif

  end function tensor_dot_new

#ifdef VAR_TENSOR_CLASS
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
    integer(kind=tensor_long_int) :: itest
    real(tensor_dp), external :: ddot

    if(present(order))then
       o = order
    else
       do i =1, T1%mode
          o(i) = i
       enddo
    endif

    if(T1%mode/=T2%mode)then
       call tensor_status_quit("ERROR(SweetTensor_ddot):operation not defined for arrays with&
          & different mode",lspdm_stdout)
    endif
    

    if(T1%nelms/=T2%nelms)then
       call tensor_status_quit("ERROR(BasicTensor_ddot):operation not defined for arrays with&
          & different nelms",lspdm_stdout)
    endif


    do i =1, T1%mode
       if(T1%dims(o(i)) /= T2%dims(i)) call tensor_status_quit("ERROR(BasicTensor_ddot): wrong order",lspdm_stdout)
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
          if(T2%mpi%access_type==AT_MASTER_ACCESS)dest=0
          if(present(opt_par))dest=opt_par

          do i =1, T1%mode
             ro(o(i)) = i
          enddo

       
          res = PDMTensor_dot_par( T2, T1, dest, ro )
#endif

       class default

          call tensor_status_quit("ERROR(BasicTensor_ddot):operation not yet implemented",lspdm_stdout)

       end select

#ifdef VAR_MPI
    type is(TiledDistributedTensor)

       select type(T2)
       class is (DenseTensor)

          dest = -1
          if(T1%mpi%access_type==AT_MASTER_ACCESS)dest=0
          if(present(opt_par))dest=opt_par

          res = PDMTensor_dot_par( T1, T2, dest, o)

       type is(TiledDistributedTensor)

          dest = -1
          if(T1%mpi%access_type==AT_MASTER_ACCESS)dest=0
          if(present(opt_par))dest=opt_par

          res = PDMTensor_dot_par( T1,T2,dest, o)

       class default

          call tensor_status_quit("ERROR(BasicTensor_ddot):operation not yet implemented",lspdm_stdout)

       end select

#endif
    class default

        call tensor_status_quit("ERROR(BasicTensor_ddot):operation not yet implemented",lspdm_stdout)

    end select

  end function SweetTensor_dot
#endif


  !> \brief array dotprduct, the arrays may have different distributions
  !> \author Patrick Ettenhuber
  !> \date some time at the end 2012
!  function tensor_ddot_old(arr1,arr2,opt_par) result(res)
!    implicit none
!    !> the two arrays to calculate the dotproduct from
!    type(tensor),intent(in) :: arr1,arr2
!    !> optional integer specifying on which node the result should be stored
!    integer,optional,intent(in) :: opt_par
!    real(tensor_dp) :: res
!    integer :: dest
!    real(tensor_dp), external :: ddot
!    
!    if(arr1%nelms/=arr2%nelms)then
!      call tensor_status_quit("ERROR(tensor_ddot_old):operation not defined for arrays with&
!      & different nelms",lspdm_stdout)
!    endif
!
!    !get the destination of the contraction
!    dest = -1
!    if(arr1%access_type==AT_MASTER_ACCESS)dest=0
!    if(present(opt_par))dest=opt_par
!
!    select case(arr1%itype)
!    case(TT_DenseTensor)
!      select case(arr2%itype)
!      case(TT_DenseTensor)
!        res=ddot(int(arr1%nelms),arr1%elm1,1,arr2%elm1,1)
!      case default
!        call tensor_status_quit("ERROR(tensor_ddot_old):operation not yet&
!        & implemented",lspdm_stdout)
!      end select
!            
!    case(TT_TiledDistributedTensor)
!      select case(arr2%itype)
!#ifdef VAR_MPI
!      case(TT_TiledDistributedTensor)
!        res=tensor_ddot_par(arr1,arr2,dest)
!#endif
!      case default
!        call tensor_status_quit("ERROR(tensor_ddot_old):operation not yet&
!        & implemented",lspdm_stdout)
!      end select
!    case default
!      call tensor_status_quit("ERROR(tensor_ddot_old):operation not yet&
!      & implemented",lspdm_stdout)
!    end select
!
!  end function tensor_ddot_old
!
!
!  !> \brief Reorder indices with additional memory allocation
!  !> \author Patrick Ettenhuber
!  subroutine tensor_reorder_old(arr,order)
!
!     implicit none
!     type(tensor), intent(inout) :: arr
!     integer, dimension(arr%mode), intent(in) :: order
!     integer, dimension(arr%mode) :: new_dims,order1,order2
!     real(tensor_dp), pointer :: new_data(:)
!     integer :: a,b,c,d
!     integer :: dim1,dim2,dim3,dim4
!     integer :: i,j
!     integer :: aa,bb,cc,dd
!     integer :: order_type,m,n
!     real(tensor_dp) :: tcpu1,twall1,tcpu2,twall2
!     integer(kind=tensor_long_int) :: nelms
!     logical :: bg
!
!
!     print*,"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
!     print*,"THIS FUNCTION IS DEPRECATED AND SHOULD NOT BE USED ANYMORE: tensor_reorder"
!
!
!     nelms = arr%nelms
!     do i=1,arr%mode
!        new_dims(i) = arr%dims(order(i))
!     end do
!     bg=(tensor_bg_init().and.nelms<=tensor_bg_free())
!
!     if( arr%itype == TT_DenseTensor )then
!
!        ! Allocate space for reordered data
!
!        call deassoc_ptr_arr(arr)
!
!        call tensor_alloc_mem( new_data,nelms,bg=bg )
!        call array_reorder(1.0E0_tensor_dp,arr%elm1,arr%dims,order,0.0E0_tensor_dp,new_data)
!
!        arr%dims=new_dims
!
!        !$omp workshare
!        arr%elm1 = new_data
!        !$omp end workshare
!
!        call tensor_free_mem(new_data,bg=bg)
!
!        call assoc_ptr_arr(arr)
!
!     else
!        call tensor_status_quit("ERROR(tensor_reorder) only implemented for dense arrs yet",-1)
!     endif
!
!
!  end subroutine tensor_reorder_old

  subroutine tensor_reorder_new(arr,order)

     implicit none
     type(tensor), intent(inout) :: arr
     integer,  intent(in) :: order(:)
#ifdef VAR_TENSOR_CLASS
     class(BasicTensor), pointer :: T


     T => arr%p


     select type(T)
     class is (SweetTensor)
        call tensor_reorder_new_p(T,order)
     end select
#endif

  end subroutine tensor_reorder_new
#ifdef VAR_TENSOR_CLASS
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
     integer(kind=tensor_long_int) :: nelms
     logical :: bg


     print*,"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
     print*,"THIS FUNCTION IS DEPRECATED AND SHOULD NOT BE USED ANYMORE: tensor_reorder"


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
        call tensor_status_quit("ERROR(tensor_reorder) only implemented for dense arrs yet",-1)
     end select
     select type(arr)
     type is (DenseTensor2D)
        arr%elm(1:arr%dims(1),1:arr%dims(2)) => arr%p
     type is (DenseTensor3D)
        arr%elm(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3)) => arr%p
     type is (DenseTensor4D)
        arr%elm(1:arr%dims(1),1:arr%dims(2),1:arr%dims(3),1:arr%dims(4)) => arr%p
     end select


  end subroutine tensor_reorder_new_p
#endif


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!   ARRAY de-/init ROUTINES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> \author Patrick Ettenhuber
  !> \date January 2013
!  subroutine tensor_minit(arr, dims, nmodes, local, atype, tdims, fo, bg)
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer, intent(in)              :: nmodes, dims(nmodes)
!    integer, intent(in),optional     :: tdims(nmodes)
!    logical, intent(in),optional     :: local, bg
!    character(4),intent(in),optional :: atype
!    integer,intent(in),optional :: fo
!    character(4)  :: at
!    integer(kind=tensor_standard_int) :: it
!    logical :: loc, bg_int
!    real(tensor_dp) :: time_minit
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase(PHASE_WORK, twall = time_minit )
!#endif
!
!    bg_int = .false.
!    if(present(bg))bg_int = bg
!
!    ! Sanity check
!    if(arr%initialized)call tensor_status_quit("ERROR(tensor_minit):array already initialized",-1) 
!
!    do i=1, nmodes
!      if (dims(i) == 0) call tensor_status_quit("ERROR(tensor_minit): 0 dimendion not allowed",-1)
!    end do
!
!    !set defaults
!    loc = .true.
!    at  = 'LDAR'
!    if(present(atype)) at  = atype
!
!
!    !Default is to check at, but forcable with local
!    if(present(local))then
!       loc = local
!    else
!       select case(at)
!       case('LDAR')
!          loc = .true.
!       case('REAR','REPD','TDAR','TDPD')
!          loc = .false.
!       end select
!    endif
!
!#ifdef VAR_MPI
!    if(loc) then
!      select case(at)
!      case('LDAR','REAR','REPD','TDAR','TDPD','RTAR')
!        call tensor_init_standard(arr,dims,nmodes,AT_NO_PDM_ACCESS,bg_int)
!        arr%atype='LDAR'
!      !case('TDAR','TDPD')
!      !  arr=tensor_init_tiled(dims,nmodes,pdm=AT_NO_PDM_ACCESS)
!      !  arr%atype='LTAR'
!      case default
!        call tensor_status_quit("ERROR(tensor_minit): atype not known",-1)
!      end select
!    else
!      select case(at)
!      case('LDAR')
!        !INITIALIZE a Local Dense ARray
!        call tensor_init_standard(arr,dims,nmodes,AT_MASTER_ACCESS,bg_int)
!        arr%atype        = 'LDAR'
!      case('TDAR')
!        !INITIALIZE a Tiled Distributed ARray
!        it               = TT_TiledDistributedTensor
!        call tensor_init_tiled(arr, dims,nmodes,at,it,AT_MASTER_ACCESS,bg_int,tdims=tdims,force_offset = fo)
!        CreatedPDMArrays = CreatedPDMArrays+1
!      case('RTAR')
!        !INITIALIZE a Replicated Tiled ARray (all nodes have all tiles)
!        it               = TT_TiledReplicatedTensor
!        call tensor_init_tiled(arr,dims,nmodes,at,it,AT_MASTER_ACCESS,bg_int,tdims=tdims,force_offset = fo)
!        CreatedPDMArrays = CreatedPDMArrays+1
!      case('REAR')
!        !INITIALIZE a REplicated ARray
!        call tensor_init_replicated(arr,dims,nmodes,AT_MASTER_ACCESS,bg_int)
!        CreatedPDMArrays = CreatedPDMArrays+1
!        arr%itype        = TT_DenseReplicatedTensor
!        arr%atype        = 'REAR'
!      case('TDPD')
!        !INITIALIZE a Tiled Distributed Pseudo Dense array
!        it               = TT_TiledDistributedTensor ! for tensor_init_tiled routine
!        call tensor_init_tiled(arr,dims,nmodes,at,it,AT_MASTER_ACCESS,bg_int,tdims=tdims,ps_d=.true.,force_offset=fo)
!        arr%itype        = TT_DenseTensor ! back to dense after init
!        CreatedPDMArrays = CreatedPDMArrays+1
!      case('REPD')
!        !INITIALIZE a REplicated Pseudo Dense array
!        call tensor_init_replicated(arr,dims,nmodes,AT_MASTER_ACCESS,bg_int)
!        CreatedPDMArrays = CreatedPDMArrays+1
!        arr%itype        = TT_DenseTensor
!        arr%atype        = 'REPD'
!      case default 
!        call tensor_status_quit("ERROR(tensor_minit): atype not known",-1)
!      end select
!    endif
!#else
!    call tensor_init(arr,dims,nmodes,bg=bg)
!    arr%atype='LDAR'
!#endif
!    arr%initialized=.true.
!
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase(PHASE_WORK, ttot = time_minit )
!    tensor_time_init = tensor_time_init + time_minit
!#endif
!
!  end subroutine tensor_minit
!
!  subroutine tensor_ainit88(arr, dims, nmodes, local, atype, tdims, fo, bg )
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer(kind=tensor_long_int), intent(in)              :: nmodes
!    integer(kind=tensor_long_int), intent(in)              :: dims(nmodes)
!    integer(kind=tensor_int), intent(in),optional     :: tdims(nmodes)
!    logical, intent(in),optional     :: local
!    logical, intent(in),optional     :: bg
!    character(4),intent(in),optional :: atype
!    integer(kind=tensor_int),intent(in),optional :: fo
!    call tensor_ainit_central(arr, &
!       &int(dims,kind=tensor_long_int), &
!       &int(nmodes,kind=tensor_long_int), local=local, atype=atype, &
!       &tdims=tdims, fo=fo, bg=bg )
!  end subroutine tensor_ainit88
!  subroutine tensor_ainit84(arr, dims, nmodes, local, atype, tdims, fo, bg )
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer(kind=tensor_standard_int), intent(in)              :: nmodes
!    integer(kind=tensor_long_int), intent(in)              :: dims(nmodes)
!    integer(kind=tensor_int), intent(in),optional     :: tdims(nmodes)
!    logical, intent(in),optional     :: local
!    logical, intent(in),optional     :: bg
!    character(4),intent(in),optional :: atype
!    integer(kind=tensor_int),intent(in),optional :: fo
!    call tensor_ainit_central(arr, &
!       &int(dims,kind=tensor_long_int), &
!       &int(nmodes,kind=tensor_long_int), local=local, atype=atype, &
!       &tdims=tdims, fo=fo, bg=bg )
!  end subroutine tensor_ainit84
!  subroutine tensor_ainit48(arr, dims, nmodes, local, atype, tdims, fo, bg )
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer(kind=tensor_long_int), intent(in)              :: nmodes
!    integer(kind=tensor_standard_int), intent(in)              :: dims(nmodes)
!    integer(kind=tensor_int), intent(in),optional     :: tdims(nmodes)
!    logical, intent(in),optional     :: local
!    logical, intent(in),optional     :: bg
!    character(4),intent(in),optional :: atype
!    integer(kind=tensor_int),intent(in),optional :: fo
!    call tensor_ainit_central(arr, &
!       &int(dims,kind=tensor_long_int), &
!       &int(nmodes,kind=tensor_long_int), local=local, atype=atype, &
!       &tdims=tdims, fo=fo, bg=bg )
!  end subroutine tensor_ainit48
!  subroutine tensor_ainit44(arr, dims, nmodes, local, atype, tdims, fo, bg )
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer(kind=tensor_standard_int), intent(in)                  :: nmodes
!    integer(kind=tensor_standard_int), intent(in)              :: dims(nmodes)
!    integer(kind=tensor_int), intent(in),optional     :: tdims(nmodes)
!    logical, intent(in),optional     :: local
!    logical, intent(in),optional     :: bg
!    character(4),intent(in),optional :: atype
!    integer(kind=tensor_int),intent(in),optional :: fo
!    call tensor_ainit_central(arr, &
!       &int(dims,kind=tensor_long_int), &
!       &int(nmodes,kind=tensor_long_int), local=local, atype=atype, &
!       &tdims=tdims, fo=fo, bg=bg )
!  end subroutine tensor_ainit44
!
!  subroutine tensor_ainit_central(arr, dims_in, nmodes_in, local, atype, tdims, fo, bg )
!    !> the output array
!    type(tensor),intent(inout) :: arr
!    !> nmodes=order of the array, dims=dimensions in each mode
!    integer(kind=tensor_long_int), intent(in)              :: nmodes_in
!    integer(kind=tensor_long_int), intent(in)              :: dims_in(nmodes_in)
!    integer, intent(in),optional     :: tdims(nmodes_in)
!    logical, intent(in),optional     :: local, bg
!    character(4),intent(in),optional :: atype
!    integer(kind=tensor_int),intent(in),optional :: fo
!    character(4)  :: at
!    integer(kind=tensor_standard_int):: it
!    logical :: loc, bg_int
!    real(tensor_dp) :: time_ainit
!    integer :: dims(nmodes_in),nmodes
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase(PHASE_WORK, twall = time_ainit )
!#endif
!    dims   = dims_in
!    nmodes = nmodes_in
! 
!    bg_int = .false.
!    if(present(bg))bg_int = bg
!
!    ! Sanity check
!    if(arr%initialized)call tensor_status_quit("ERROR(tensor_ainit_central):tensor already initialized",-1) 
!    do i=1, nmodes
!      if (dims(i) == 0) call tensor_status_quit("ERROR(tensor_ainit_central): 0 dimendion not allowed",-1)
!    end do
! 
!    !set defaults
!    loc = .true.
!    at  = 'LDAR'
!    if(present(atype)) at  = atype
!
!    !Default is to check at, but forcable with local
!    if(present(local))then
!       loc = local
!    else
!       select case(at)
!       case('LDAR')
!          loc = .true.
!       case('REAR','REPD','TDAR','TDPD')
!          loc = .false.
!       end select
!    endif
!
!#ifdef VAR_MPI
!    if(loc) then
!      select case(at)
!      case('LDAR','REAR','REPD','TDAR','TDPD')
!        !if local recast to a local dense array
!        call tensor_init_standard(arr,int(dims),int(nmodes),AT_NO_PDM_ACCESS,bg_int)
!        arr%atype='LDAR'
!      !case('TDAR','TDPD')
!      !  arr=tensor_init_tiled(dims,nmodes,pdm=AT_NO_PDM_ACCESS)
!      !  arr%atype='LTAR'
!      case default
!        call tensor_status_quit("ERROR(tensor_minit): atype not known",-1)
!      end select
!    else
!      select case(at)
!      case('LDAR')
!        !INITIALIZE a Local Dense ARray
!        call tensor_init_standard(arr,dims,nmodes,AT_ALL_ACCESS,bg_int)
!        arr%atype        = 'LDAR'
!      case('TDAR')
!        !INITIALIZE a Tiled Distributed Array
!        it               = TT_TiledDistributedTensor
!        call tensor_init_tiled(arr,dims,nmodes,at,it,AT_ALL_ACCESS,bg_int,tdims=tdims,force_offset=fo)
!        CreatedPDMArrays = CreatedPDMArrays+1
!      case('REAR')
!        !INITIALIZE a REplicated ARray
!        call tensor_init_replicated(arr,dims,nmodes,AT_ALL_ACCESS,bg_int)
!        CreatedPDMArrays = CreatedPDMArrays+1
!        arr%itype        = TT_DenseReplicatedTensor
!        arr%atype        = 'REAR'
!      case('TDPD')
!        !INITIALIZE a Tiled Distributed Pseudo Dense array
!        it               = TT_TiledDistributedTensor ! for tensor_init_tiled routine
!        call tensor_init_tiled(arr,dims,nmodes,at,it,AT_ALL_ACCESS,bg_int,tdims=tdims,ps_d=.true.,force_offset=fo)
!        arr%itype        = TT_DenseTensor ! back to dense after init
!        CreatedPDMArrays = CreatedPDMArrays+1
!      case('REPD')
!        !INITIALIZE a REplicated Pseudo Dense array
!        call tensor_init_replicated(arr,dims,nmodes,AT_ALL_ACCESS,bg_int)
!        CreatedPDMArrays = CreatedPDMArrays+1
!        arr%itype        = TT_DenseTensor
!        arr%atype        = 'REPD'
!      case default 
!        call tensor_status_quit("ERROR(tensor_ainit_central): atype not known",-1)
!      end select
!    endif
!#else
!    call tensor_init_standard(arr,dims,nmodes,AT_NO_PDM_ACCESS,bg_int)
!    arr%atype='LDAR'
!#endif
!    arr%initialized=.true.
!
!#ifdef TENSORS_IN_LSDALTON
!    call time_start_phase(PHASE_WORK, ttot = time_ainit )
!    tensor_time_init = tensor_time_init + time_ainit
!#endif
!  end subroutine tensor_ainit_central

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2012
  !Intent: Main initialization routine
  !Input:
  !       - dims:   the dimensions
  !       - nmodes: the tensor mode (number of dimensions)
  !       - tensor_type: the integer type TT_<something> (see doc)
  !       - access_type: the access type AT_MASTER_ACCESS or 
  !                 AT_ALL_ACCESS (see doc)
  !       - tdims:  enforce a specific tiling pattern (requiested tile 
  !                 dimensions)
  !       - fo:     specify the node which holds the first tile
  !       - bg:     allocation on the background buffer
  !Output:
  !       - T:      the tensor to initialize
  subroutine tensor_init_normal(T,dims,tensor_type,access_type,tdim,fo,bg)
     implicit none
     type(tensor), intent(inout)  :: T
     integer,      intent(in)     :: dims(:)
     integer(kind=tensor_standard_int), intent(in),optional :: tensor_type
     integer, intent(in),optional :: tdim(:)
     integer(kind=tensor_standard_int), intent(in),optional :: access_type
     integer, intent(in),optional :: fo
     logical, intent(in),optional :: bg 

     integer :: it, at

     if(present(tdim))then
        if( size(tdim) /= size(dims) )then
           call tensor_status_quit("ERROR(tensor_init_normal): tdim and dims &
              &need to have the same size",7353)
        endif
     endif

     ! Defaults to dense and no access type specified
     it = TT_DenseTensor
     if(present(tensor_type)) it = tensor_type
     at = AT_NO_PDM_ACCESS
     if(present(access_type)) at = access_type

     !select corresponding routine
     select case(it)
     case(TT_DenseTensor)
        call tensor_init_Dense(T,dims,bg=bg)
     case(TT_TiledTensor)
        call tensor_init_Tiled(T,dims,tdim=tdim,bg=bg)
#ifdef VAR_MPI
     case(TT_DenseReplicatedTensor)
        select case(at)
        case (AT_MASTER_ACCESS)
           call tensor_minit_DenseReplicated(T,dims,bg=bg)
        case(AT_ALL_ACCESS)
           call tensor_ainit_DenseReplicated(T,dims,bg=bg)
        case default
           call tensor_status_quit("ERROR(tensor_init_normal): for MPI tensors&
           & you need to specify an access_type",7353)
        end select
     case(TT_TiledDistributedTensor)
        select case(at)
        case (AT_MASTER_ACCESS)
           call tensor_minit_TiledDistributed(T,dims,tdim=tdim,bg=bg)
        case(AT_ALL_ACCESS)
           call tensor_ainit_TiledDistributed(T,dims,tdim=tdim,bg=bg)
        case default
           call tensor_status_quit("ERROR(tensor_init_normal): for MPI tensors&
           & you need to specify an access_type",7353)
        end select
#endif
     end select

  end subroutine tensor_init_normal

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: initialization for dense tensors from a tensor
  !Input:
  !       - template: the template tensor
  !       - bg:       initialize the new tensor on the
  !                   background buffer
  !Output:
  !       - self:    the tensor to initialize
  subroutine tensor_init_from_tensor(self,template,bg)
    implicit none
    class(tensor)             :: self
    class(tensor), intent(in) :: template
    logical, intent(in), optional :: bg 

    call tensor_init_from_BasicTensor(self,template%p,tensor_get_dims(template),bg=bg)

  end subroutine tensor_init_from_tensor

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   September, 2015
  !Intent: initialization for dense tensors from a tensor
  !Input:
  !       - template: the template tensor
  !       - bg:       initialize the new tensor on the
  !                   background buffer
  !Output:
  !       - self:    the tensor to initialize
  subroutine tensor_init_from_BasicTensor(self,template,dims,bg)
    implicit none
    class(tensor)                           :: self
    class(BasicTensor), pointer, intent(in) :: template
    integer, intent(in)                     :: dims(:)
    logical, intent(in), optional :: bg 

    class(BasicTensor), pointer :: S
    integer                     :: mode

    mode = size(dims)

    select type(template)
    class is (DenseTensor)
       call BasicTensor_init_Dense(self%p,dims,bg=bg)
    type is (TiledTensor)
       call BasicTensor_init_Tiled(self%p,dims,tdim=int(template%tdim),bg=bg)
#ifdef VAR_MPI
    !type is (DenseReplicatedTensor)
    !   select case(template%mpi%access_type)
    !   case( AT_ALL_ACCESS )
    !      call BasicTensor_ainit_DenseReplicated(self%p,dims,%mode,int(AT_ALL_ACCESS),tdim=int(template%tdim),bg=bg)
    !   case( AT_MASTER_ACCESS )
    !      call BasicTensor_minit_DenseReplicated(self%p,dims,mode,tdim=int(template%tdim),bg=bg)
    !   endif
    !type is (TiledReplicatedTensor)
    !   select case(template%mpi%access_type)
    !   case( AT_ALL_ACCESS )
    !      call BasicTensor_ainit_TiledReplicated(self%p,dims,%mode,int(AT_ALL_ACCESS),tdim=int(template%tdim),bg=bg)
    !   case( AT_MASTER_ACCESS )
    !      call BasicTensor_minit_TiledReplicated(self%p,dims,mode,tdim=int(template%tdim),bg=bg)
    !   endif
    type is (TiledDistributedTensor)
       select case(template%mpi%access_type)
       case( AT_ALL_ACCESS )
          call BasicTensor_ainit_TiledDistributed(self%p,dims,mode,int(AT_ALL_ACCESS),tdim=int(template%tdim),bg=bg)
       case( AT_MASTER_ACCESS )
          call BasicTensor_minit_TiledDistributed(self%p,dims,mode,tdim=int(template%tdim),bg=bg)
       end select
#endif
    class default
       call tensor_status_quit("ERROR(tensor_init_from_tensor_p): template type not implemented",38848)
    end select

    S => self%p

    select type(template)
    class is (SweetTensor)
    select type(S)
    class is (SweetTensor)
       call SweetTensor_cp_data(template,S)
    end select
    end select

  end subroutine tensor_init_from_BasicTensor


  !> \author Patrick Ettenhuber
  !> \date September 2012
  !> \brief get mode index from composite index
!  subroutine tensor_init_standard(arr,dims,nmodes,pdm,bg)
!    implicit none
!    integer, intent(in)   :: nmodes,dims(nmodes)
!    integer(kind=tensor_standard_int), intent(in)   :: pdm
!    type(tensor),intent(inout) :: arr
!    logical, intent(in)   :: bg
!    logical               :: master
!    integer               :: i,addr,tdimdummy(nmodes)
!    integer,pointer       :: buf(:)
!    integer(kind=tensor_long_int)    :: nelms
!    integer(kind=tensor_mpi_kind) :: pc_nnodes,me
!
!    master    = .true.
!    me        = 0
!    
!    
!    !find space in the persistent array
!    p_arr%curr_addr_on_node   = get_free_address(.true.)
!    addr                      = p_arr%curr_addr_on_node
!    p_arr%arrays_in_use       = p_arr%arrays_in_use + 1
!    p_arr%a(addr)%local_addr  = addr
!    p_arr%a(addr)%initialized = .true.
!    !set to invalid, since not used here
!    p_arr%a(addr)%nnod        = -1
!    p_arr%a(addr)%comm        = -1
!
!    !SET MODE
!    p_arr%a(addr)%mode      = nmodes
!
!    !SET DIMS
!    call tensor_set_dims(p_arr%a(addr),dims,nmodes)
!
!    !SET ARRAY TYPE
!    p_arr%a(addr)%itype     = TT_DenseTensor
!
!    !SET INIT TYPE
!    !default
!    allocate( p_arr%a(addr)%access_type )
!    p_arr%a(addr)%access_type = AT_NO_PDM_ACCESS
!    allocate( p_arr%a(addr)%label )
!    write(p_arr%a(addr)%label, *) ""
!
!    !if one uses comm threads the following replace the access_type
!    !if( pdm == AT_MASTER_ACCESS .and. lspdm_use_comm_proc )&
!    !& p_arr%a(addr)%access_type = AT_MASTER_ACCESS
!    !if( pdm == AT_ALL_ACCESS .and. lspdm_use_comm_proc )&
!    !& p_arr%a(addr)%access_type = AT_ALL_ACCESS
!
!    !SET IF ALLOCATED WITH COMM PROCS
!    !p_arr%a(addr)%allocd_w_c_p = lspdm_use_comm_proc
!
!    !SET NELMS
!    nelms=1
!    do i=1,nmodes
!      nelms=nelms*dims(i)
!    enddo
!    p_arr%a(addr)%nelms=nelms
!
!    !put 0 in tdim, since for the replicated array it is not important
!    tdimdummy=0
!    call tensor_set_tdims(p_arr%a(addr),tdimdummy,nmodes)
!
!    !ALLOCATE STORAGE SPACE FOR THE ARRAY
!    call memory_allocate_tensor_dense(p_arr%a(addr),bg)
!
!    !RETURN THE CURRENLY ALLOCATE ARRAY
!    arr=p_arr%a(addr)
!
!  end subroutine tensor_init_standard
!
!  
!
!  subroutine tensor_free_standard(arr)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    integer :: me
!    logical :: parent
! 
!    me     = 0
!    parent = .true.
!    p_arr%free_addr_on_node(arr%local_addr)=.true.
!    p_arr%arrays_in_use = p_arr%arrays_in_use - 1 
!    call tensor_free_basic(p_arr%a(arr%local_addr)) 
!    call tensor_reset_value_defaults(p_arr%a(arr%local_addr)) 
!    call tensor_nullify_pointers(arr)
!
!  end subroutine tensor_free_standard
!
!  !> \author Patrick Ettenhuber
!  !> \date January 2013
!  !> \brief free a replicated matrix wich is pseudo dense for the routines,
!  !> wrapper for use without mpi
!  !> without mpi
!  subroutine tensor_free_rpseudo_dense(arr,local)
!    !> the array to free
!    type(tensor) :: arr
!    logical, intent(in) :: local
!#ifdef VAR_MPI
!    if(.not.local)then
!      arr%itype=TT_DenseReplicatedTensor
!    endif
!#endif
!    call tensor_free(arr)
!  end subroutine tensor_free_rpseudo_dense
!
!  !> \author Patrick Ettenhuber
!  !> \date January 2013
!  !> \brief free a td matrix wich is pseudo dense for the routines,
!  !> wrapper for use without mpi
!  !> without mpi
!  subroutine tensor_free_tdpseudo_dense(arr,local)
!    !> the array to free
!    type(tensor) :: arr
!    logical, intent(in) :: local
!#ifdef VAR_MPI
!    if( .not. local ) then
!      arr%itype=TT_TiledDistributedTensor
!    endif
!#endif
!    call tensor_free(arr)
!  end subroutine tensor_free_tdpseudo_dense
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   probably 2012
!  !Intent: Free a tensor
!  !Output:
!  !       - arr : The tensor to free
!  subroutine tensor_free(arr)
!    implicit none
!    type(tensor),intent(inout) :: arr
!
!    if(.not.arr%initialized)call tensor_status_quit("ERROR(tensor_free):array not initialized",-1) 
!
!    select case(arr%atype)
!    case('LDAR','TIAR')
!      call tensor_free_standard(arr)
!    case('TDAR','REAR','TDPD','REPD','RTAR')
!#ifdef VAR_MPI
!      call tensor_free_pdm(arr)
!#endif
!      DestroyedPDMArrays = DestroyedPDMArrays + 1
!    case default 
!        call tensor_status_quit("ERROR(tensor_free): atype not known",-1)
!    end select
!    arr%initialized = .false. 
!  end subroutine tensor_free
!
!
!  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  !!!!!   ARRAY CONVERSION ROUTINES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!  !> \brief deallocate the dense part of an array and change the type to tiled
!  !distributed array. in the case of non mpi builds, this routine does nothing,
!  !so that implementations still run
!  !> \author Patrick Ettenhuber
!  !> \date January 2013
!  subroutine tensor_change_itype_to_td(arr,local)
!    implicit none
!    !> array to change the array type
!    type(tensor),intent(inout) :: arr
!    logical, intent(in) :: local
!#ifdef VAR_MPI
!    if( .not. local )then
!      arr%itype=TT_TiledDistributedTensor
!      if(associated(arr%elm1))then
!        call tensor_deallocate_dense(arr)
!      endif
!    endif
!#else
!    return
!#endif
!  end subroutine tensor_change_itype_to_td
!
!  !> \brief change the array type to replicated, no action in case of
!  !non-mpi-build
!  !> \author Patrick Ettenhuber
!  !> \date January 2012
!  subroutine tensor_change_atype_to_rep(arr,local)
!    implicit none
!    !> array to change the array type
!    type(tensor),intent(inout) :: arr
!    logical, intent(in) :: local
!#ifdef VAR_MPI
!    if(.not.local)then
!      arr%itype=TT_DenseReplicatedTensor
!    endif
!#else
!    return
!#endif
!  end subroutine tensor_change_atype_to_rep
!
!  !> \brief change the array type to replicated, no action in case of
!  !non-mpi-build
!  !> \author Patrick Ettenhuber
!  !> \date January 2012
!  subroutine tensor_change_atype_to_d(arr)
!    implicit none
!    !> array to change the array type
!    type(tensor),intent(inout) :: arr
!#ifdef VAR_MPI
!    arr%itype=TT_DenseTensor
!#else
!    return
!#endif
!  end subroutine tensor_change_atype_to_d
!
!  !> \brief copy the tiled data of an array to its dense part, if change is
!  !true, also change the %itype to TT_DenseTensor, but NO deallocation of the tiled
!  !distributed part
!  !> \author Patrick Ettenhuber
!  !> \date January 2012
!  subroutine tensor_cp_tiled2dense(arr,change,order,bg)
!    implicit none
!    !> array to copy data from the tiled to its dense part
!    type(tensor),intent(inout) :: arr
!    !> logical to specify whether to change the atype
!    logical :: change
!    !> if order is given the dense part will be reordered with respect to the
!    !tiled distributed part
!    integer,intent(in),optional:: order(arr%mode)
!    logical, intent(in),optional :: bg
!    logical :: pdm, bg_int
!#ifdef VAR_MPI
!    pdm=.false.
!    bg_int = .false.
!    if(present(bg)) bg_int = bg
!
!    if(arr%itype/=TT_DenseTensor.and.arr%itype/=TT_DenseReplicatedTensor)then
!      if(.not.associated(arr%elm1))then
!        call memory_allocate_tensor_dense(arr,bg_int)
!      else
!        call tensor_status_quit("ERROR(tensor_cp_tiled2dense):dense is already allocated,&
!        & please make sure you are not doing someting stupid",lspdm_stdout)
!      endif
!      if(arr%access_type>0)pdm=.true.
!      if(.not.present(order))call cp_tileddata2fort(arr,arr%elm1,arr%nelms,pdm)
!      if(present(order))call cp_tileddata2fort(arr,arr%elm1,arr%nelms,pdm,order)
!      if(change)arr%itype=TT_DenseTensor
!    endif
!#endif
!  end subroutine tensor_cp_tiled2dense
!
!  !> \brief copy the dense part of an array to its tiled distributed part and
!  !delallocate the dense part afterwards, if desired change the atype. no
!  !action if non-mpi build.
!  !> \author Patrick Ettenhuber
!  !> \date January 2012
!  subroutine tensor_mv_dense2tiled(arr,change,dealloc_local)
!    implicit none
!    !> array to copy dense to tiled and deallocate dense part
!    type(tensor),intent(inout) :: arr
!    logical, intent(in) :: change
!    logical, intent(in),optional :: dealloc_local
!    logical :: pdm,dl
!#ifdef VAR_MPI
!    pdm=.false.
!    if(.not.associated(arr%elm1))then
!      call tensor_status_quit("ERROR(tensor_cp_dense2tiled):dense is NOT allocated,&
!      & please make sure you are not doing someting stupid",lspdm_stdout)
!    endif
!
!    dl = .true.
!    if(present(dealloc_local))dl = dealloc_local
!
!    if(arr%access_type>0)pdm=.true.
!    if(change)arr%itype=TT_TiledDistributedTensor
!    call tensor_convert_fort2arr(arr%elm1,arr,arr%nelms)
!    if(dl)call tensor_deallocate_dense(arr)
!#else
!    return
!#endif
!  end subroutine tensor_mv_dense2tiled
!
!
!  !\brief all the following wrappers are necessary to use the conversion routine
!  !in an interface for different shapes of the fortran array  
!  subroutine tensor_convert_tensor2fort_wrapper1(arr,fort,order,wrk,iwrk)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp), intent(inout) :: fort(:)
!    integer, intent(in), optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_tensor2fort(arr,fort,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_tensor2fort_wrapper1
!  subroutine tensor_convert_tensor2fort_wrapper2(arr,fort,order,wrk,iwrk)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp), intent(inout) :: fort(:,:)
!    integer, intent(in), optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_tensor2fort(arr,fort,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_tensor2fort_wrapper2
!  subroutine tensor_convert_tensor2fort_wrapper3(arr,fort,order,wrk,iwrk)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp), intent(inout) :: fort(:,:,:)
!    integer, intent(in), optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_tensor2fort(arr,fort,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_tensor2fort_wrapper3
!  subroutine tensor_convert_tensor2fort_wrapper4(arr,fort,order,wrk,iwrk)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp), intent(inout) :: fort(:,:,:,:)
!    integer, intent(in), optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_tensor2fort(arr,fort,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_tensor2fort_wrapper4
!
!  !\brief all the following wrappers are necessary to use the conversion routine
!  !in an interface for different shapes of the fortran array  
!  subroutine tensor_convert_fort2tensor_wrapper1(fortarr,arr,order,wrk,iwrk)
!    implicit none
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp), intent(in) :: fortarr(arr%nelms)
!    integer, intent(in),optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_fort2arr(fortarr,arr,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_fort2tensor_wrapper1
!  subroutine tensor_convert_fort2tensor_wrapper2(fortarr,arr,order,wrk,iwrk)
!    implicit none
!    real(tensor_dp), intent(in) :: fortarr(:,:)
!    type(tensor), intent(inout) :: arr
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    integer, intent(in),optional :: order(arr%mode)
!    call tensor_convert_fort2arr(fortarr,arr,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_fort2tensor_wrapper2
!  subroutine tensor_convert_fort2tensor_wrapper3(fortarr,arr,order,wrk,iwrk)
!    implicit none
!    real(tensor_dp), intent(in) :: fortarr(:,:,:)
!    type(tensor), intent(inout) :: arr
!    integer, intent(in),optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_fort2arr(fortarr,arr,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_fort2tensor_wrapper3
!  subroutine tensor_convert_fort2tensor_wrapper4(fortarr,arr,order,wrk,iwrk)
!    implicit none
!    real(tensor_dp), intent(in) :: fortarr(:,:,:,:)
!    type(tensor), intent(inout) :: arr
!    integer, intent(in),optional :: order(arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    call tensor_convert_fort2arr(fortarr,arr,arr%nelms,order=order,wrk=wrk,iwrk=iwrk)
!  end subroutine tensor_convert_fort2tensor_wrapper4
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   late 2012
!  !Intent: put data of a basic fortran array into a tensor
!  !Input:
!  !       - fortarr : result array
!  !       - nelms :   number of elements of fort
!  !       - order :   optional reorder argument 
!  !       - iwrk :    optional length of the working space
!  !Output:
!  !       - arr :     the tensor
!  !       - wrk :     optional working space
!  subroutine tensor_convert_fort2arr(fortarr,arr,nelms,order,wrk,iwrk)
!    implicit none
!    integer(kind=tensor_long_int), intent(in)    :: nelms
!    real(tensor_dp),               intent(in)    :: fortarr(nelms)
!    type(tensor),                  intent(inout) :: arr
!    integer,                  intent(in),    optional :: order(arr%mode)
!    real(tensor_dp),          intent(inout), optional, target :: wrk(*)
!    integer(kind=tensor_long_int), intent(in), optional, target :: iwrk
!
!    real(tensor_dp) :: tilemem,MemFree
!    integer :: i,o(arr%mode),fullfortdims(arr%mode), gt, td(arr%mode), mo
!    real(tensor_dp), pointer :: t(:)
!    logical :: simpleord
!
!    simpleord = .true.
!
!    do  i=1,arr%mode
!      o(i)=i
!    enddo
!    if(present(order))o=order
!    do  i=1,arr%mode
!      fullfortdims(o(i))=arr%dims(i)
!    enddo
!
!    do  i=1,arr%mode
!      simpleord = simpleord.and.(o(i)==i)
!    enddo
!    
!    if(nelms/=arr%nelms)call tensor_status_quit("ERROR(tensor_convert_fort2arr):array&
!       &dimensions are not the same",-1)
!
!    select case(arr%itype)
!    case(TT_DenseTensor,TT_DenseReplicatedTensor)
!       if(simpleord)then
!          call dcopy(int(nelms),fortarr,1,arr%elm1,1)
!       else
!          call array_reorder(1.0E0_tensor_dp,fortarr,fullfortdims,o,0.0E0_tensor_dp,arr%elm1)
!       endif
!
!#ifdef VAR_MPI
!       if(arr%itype==TT_DenseReplicatedTensor)call tensor_sync_replicated(arr)
!#endif
!
!    case(TT_TiledTensor)
!
!       call cp_data2tiled_lowmem(arr,fortarr,arr%dims,int(arr%mode))
!
!    case(TT_TiledDistributedTensor)
!
!#ifdef VAR_MPI
!       if(arr%access_type==AT_ALL_ACCESS)then
!          do i=1,arr%nlti
!             t => arr%ti(i)%t
!             gt = int(arr%ti(i)%gt)
!             td = int(arr%tdim)
!             mo = int(arr%mode)
!             call tile_from_fort(1.0E0_tensor_dp,fortarr,fullfortdims,mo,0.0E0_tensor_dp,t,gt,td,o)
!          enddo
!       else
!          call tensor_scatter(1.0E0_tensor_dp,fortarr,0.0E0_tensor_dp,arr,nelms,oo=o,wrk=wrk,iwrk=iwrk)
!       endif
!#endif
!
!    case default
!       call tensor_status_quit("ERROR(tensor_convert_fort2arr) the array type is not implemented",-1)
!    end select
! end subroutine tensor_convert_fort2arr

  !\brief all the following wrappers are necessary to use the conversion routine
  !in an interface for different shapes of the fortran Tay  
  subroutine tensor_conv_tensor2fort_wrapper1(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_tensor2fort_wrapper1
  subroutine tensor_conv_tensor2fort_wrapper2(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_tensor2fort_wrapper2
  subroutine tensor_conv_tensor2fort_wrapper3(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_tensor2fort_wrapper3
  subroutine tensor_conv_tensor2fort_wrapper4(T,fort,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(inout) :: fort(:,:,:,:)
    integer, intent(in), optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_tensor2fort(p,fort,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_tensor2fort_wrapper4

  !\brief all the following wrappers are necessary to use the conversion routine
  !in an interface for different shapes of the fortran Tay  
  subroutine tensor_conv_fort2tensor_wrapper1(fortA,T,order,buf)
    implicit none
    type(tensor), intent(inout) :: T
    real(tensor_dp), intent(in) :: fortA(*)
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_fort2tensor_wrapper1
  subroutine tensor_conv_fort2tensor_wrapper2(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:)
    type(tensor), intent(inout) :: T
    type(buffer_spec), intent(inout), optional :: buf
    integer, intent(in),optional :: order(:)
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_fort2tensor_wrapper2
  subroutine tensor_conv_fort2tensor_wrapper3(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:,:)
    type(tensor), intent(inout) :: T
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_fort2tensor_wrapper3
  subroutine tensor_conv_fort2tensor_wrapper4(fortA,T,order,buf)
    implicit none
    real(tensor_dp), intent(in) :: fortA(:,:,:,:)
    type(tensor), intent(inout) :: T
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: p
    p=>T%p
    select type(p)
    class is (SweetTensor)
       call tensor_conv_fort2T(fortA,p,p%nelms,order=order,buf=buf)
    end select
#endif
  end subroutine tensor_conv_fort2tensor_wrapper4

#ifdef VAR_TENSOR_CLASS
  !> \brief put data of a fortan array into an arbitrary array
  !> \author Patrick Ettenhuber
  !> \date late 2012
  subroutine tensor_conv_fort2T(fortA,T,nelms,order,buf)
    implicit none
    !> number of elements to copy from the fortan Tay to the Tay
    integer(kind=8), intent(in) :: nelms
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

    if(nelms/=T%nelms)call tensor_status_quit("ERROR(tensor_conv_fort2T): dimensions are not the same",-1)

    select type(T)
    class is (DenseTensor)
       if(simpleord)then
          call dcopy(int(nelms),fortA,1,T%p,1)
       else
          call array_reorder(1.0E0_tensor_dp,fortA,fullfortdims,o,0.0E0_tensor_dp,T%p)
       endif


    type is (TiledTensor)

       !call cp_data2tiled_lowmem(T,fortA,T%dims,int(T%mode))
       call tensor_status_quit("ERROR(tensor_conv_fort2T): type not implemented",-1)

#ifdef VAR_MPI
    type is(TiledDistributedTensor)

       if(T%mpi%access_type==AT_ALL_ACCESS)then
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
       call tensor_status_quit("ERROR(tensor_conv_fort2T) the Tay type is not implemented",-1)
    end select


#ifdef VAR_MPI
    select type(T)
    type is (DenseReplicatedTensor)
       call DenseReplicatedTensor_sync(T)
    end select
#endif

 end subroutine tensor_conv_fort2T
#endif

 !> \brief change the init type for a fortan array
 !> \author Patrick Ettenhuber
 !> \date late 2012
! subroutine change_access_type(arr,totype)
!    implicit none
!    !> array to chage the init type
!    type(tensor),intent(inout) :: arr
!    !> type to change it to
!    integer,intent(in) :: totype
!#ifdef VAR_MPI
!    if(arr%itype==TT_TiledDistributedTensor.or.arr%itype==TT_DenseReplicatedTensor.or. &
!       & totype==TT_TiledDistributedTensor.or.totype==TT_DenseReplicatedTensor)then
!       call change_access_type_td(arr,totype)
!    else
!       call tensor_status_quit("ERROR(change_access_type): what you want to do is not implemented",-1)
!    endif
!#endif
!  end subroutine change_access_type

  
#ifdef VAR_TENSOR_CLASS
  !> \brief put data of an arbitrary array into a basic fortan type array
  !> \author Patrick Ettenhuber
  !> \date October 2015
  subroutine tensor_conv_tensor2fort(T,fort,nelms,order,buf)
    implicit none
    !> array with the data at the beginning
    class(SweetTensor), intent(inout) :: T
    !> number of elements to convert, must be the same as elements in the array
    integer(kind=8), intent(in) :: nelms
    !> fortan array to contain the data in the end
    real(tensor_dp), intent(inout) :: fort(nelms)
    !> if the fortan array has a different order than the array this specifies
    !the reordering
    integer, intent(in), optional :: order(T%mode)
     type(buffer_spec), intent(inout), optional :: buf
    real(tensor_dp) :: tilemem,MemFree
    integer :: i,o(T%mode),fullfortdims(T%mode)
    logical :: simpleord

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


    if(nelms/=T%nelms)call tensor_status_quit("ERROR(tensor_convert_tensor2fort):array&
       &dimensions are not the same",lspdm_stdout)


    select type(T)

    class is (DenseTensor)

       if(simpleord)then
          call dcopy(int(nelms),T%p,1,fort,1)
       else

          select case(T%mode)
          case(2)
             call array_reorder_2d(1.0E0_tensor_dp,T%p,T%dims(1),T%dims(2),&
                &o,0.0E0_tensor_dp,fort)
          case(3)
             call array_reorder_3d(1.0E0_tensor_dp,T%p,T%dims(1),T%dims(2),&
                &T%dims(3),o,0.0E0_tensor_dp,fort)
          case(4)
             call array_reorder_4d(1.0E0_tensor_dp,T%p,T%dims(1),T%dims(2),&
                &T%dims(3),T%dims(4),o,0.0E0_tensor_dp,fort)
          case default
             call tensor_status_quit("ERROR(tensor_convert_fort2T): mode not implemented",-1)
          end select

       endif

    type is (TiledTensor)
       call TiledTensor_cp_data2fort(T,fort,nelms,order=order)
#ifdef VAR_MPI
    type is (TiledDistributedTensor) 
       !call tensor_gather(1.0E0_tensor_dp,T,0.0E0_tensor_dp,fort,nelms,order=order,buf=buf)
       call TiledDistributedTensor_gather(1.0E0_tensor_dp,T,0.0E0_tensor_dp,fort,nelms,order=order,buf=buf)
#endif
    end select
  end subroutine tensor_conv_tensor2fort
#endif

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2012
  !Intent: put data of an arbitrary array into a basic fortan type array
  !Input:
  !       - nelms : number of elements of fort
  !       - order : optional reorder argument 
  !       - iwrk :  optional length of the working space
  !Output:
  !       - arr :   input tensor (data not modified)
  !       - fort :  result array
  !       - wrk :   optional working space
!  subroutine tensor_convert_tensor2fort(arr,fort,nelms,order,wrk,iwrk)
!    implicit none
!    type(tensor),                  intent(inout)     :: arr
!    integer(kind=tensor_long_int), intent(in)        :: nelms
!    real(tensor_dp),               intent(inout)     :: fort(nelms)
!    integer,         intent(in),    optional         :: order(arr%mode)
!    real(tensor_dp), intent(inout), optional, target :: wrk(*)
!    integer(kind=tensor_long_int), intent(in), optional, target :: iwrk
!
!    real(tensor_dp) :: tilemem,MemFree
!    integer :: i,o(arr%mode),fullfortdims(arr%mode)
!    logical :: simpleord
!
!    simpleord = .true.
!
!    do  i=1,arr%mode
!      o(i)=i
!    enddo
!    if(present(order))o=order
!    do  i=1,arr%mode
!      fullfortdims(o(i))=arr%dims(i)
!    enddo
!
!    do  i=1,arr%mode
!      simpleord = simpleord.and.(o(i)==i)
!    enddo
!
!
!    if(nelms/=arr%nelms)call tensor_status_quit("ERROR(tensor_convert_tensor2fort):array&
!    &dimensions are not the same",lspdm_stdout)
!
!
!    select case(arr%itype)
!
!    case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!       if(simpleord)then
!          call dcopy(int(nelms),arr%elm1,1,fort,1)
!       else
!          call array_reorder(1.0E0_tensor_dp,arr%elm1,arr%dims,o,0.0E0_tensor_dp,fort)
!       endif
!
!    case(TT_TiledTensor)
!       call cp_tileddata2fort(arr,fort,nelms,.false.,order=order)
!    case(TT_TiledDistributedTensor)
!#ifdef VAR_MPI
!       call tensor_gather(1.0E0_tensor_dp,arr,0.0E0_tensor_dp,fort,nelms,oo=order,wrk=wrk,iwrk=iwrk)
!#endif
!    end select
!  end subroutine tensor_convert_tensor2fort
!
!
!  
!
!  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  !!!!!   ARRAY UTILITIES !!!!!!!!! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  subroutine tensor_cp_data_normal(from_arr,to_arr,order,wrk,iwrk)
!    implicit none
!    type(tensor),intent(inout) :: from_arr
!    type(tensor),intent(inout) :: to_arr
!    integer, intent(in),optional :: order(to_arr%mode)
!    real(tensor_dp),intent(inout),target,optional :: wrk(*)
!    integer(kind=8),intent(in),optional,target:: iwrk
!    integer :: i
!    real(tensor_dp) :: tilemem,MemFree
!    integer :: o(from_arr%mode)
!    if(from_arr%nelms/=to_arr%nelms)then
!      call tensor_status_quit("ERROR(tensor_cp_data_normal):arrays need the same number of& 
!      & elements",lspdm_stdout)
!    endif
!
!    do i=1,from_arr%mode
!       o(i) = i
!    enddo
!    if(present(order)) o = order
!    
!    select case(from_arr%itype)
!
!
!    case(TT_DenseTensor,TT_DenseReplicatedTensor)
!       select case(to_arr%itype)
!
!       case(TT_DenseTensor,TT_DenseReplicatedTensor)
!
!          call tensor_convert(from_arr, to_arr%elm1, order = o)
!#ifdef VAR_MPI
!          if(to_arr%itype == TT_DenseReplicatedTensor)call tensor_sync_replicated(to_arr)
!#endif
!
!       case(TT_TiledDistributedTensor)
!
!#ifdef VAR_MPI
!          if(to_arr%access_type==AT_ALL_ACCESS)then
!             do i=1,to_arr%nlti
!                call tile_from_fort(1.0E0_tensor_dp,from_arr%elm1,from_arr%dims,int(to_arr%mode),&
!                   &0.0E0_tensor_dp,to_arr%ti(i)%t,int(to_arr%ti(i)%gt),int(to_arr%tdim),o)
!             enddo
!          else
!             call tensor_scatter(1.0E0_tensor_dp,from_arr%elm1,0.0E0_tensor_dp,to_arr,from_arr%nelms,oo=o,wrk=wrk,iwrk=iwrk)
!          endif
!#endif
!
!       case default
!          call tensor_status_quit("ERROR(tensor_cp_data_normal):operation not yet implemented",lspdm_stdout)
!       end select
!
!
!
!    case(TT_TiledDistributedTensor)
!
!       select case(to_arr%itype)
!       case(TT_DenseTensor)
!
!          call cp_tileddata2fort(from_arr,to_arr%elm1,from_arr%nelms,.true.,order = o)
!
!#ifdef VAR_MPI
!       case(TT_TiledDistributedTensor)
!
!          call tensor_cp_tiled(from_arr,to_arr,o)
!#endif
!
!       case default
!
!          call tensor_status_quit("ERROR(tensor_cp_data_normal):operation not yet  implemented",lspdm_stdout)
!
!       end select
!
!
!    case default
!        call tensor_status_quit("ERROR(tensor_cp_data_normal):operation not yet  implemented",lspdm_stdout)
!    end select
!
!  end subroutine tensor_cp_data_normal
  subroutine tensor_cp_data_class(f_T,t_T,order,buf)
    implicit none
    type(tensor),intent(inout) :: f_T
    type(tensor),intent(inout) :: t_T
    integer, intent(in),optional :: order(:)
    type(buffer_spec), intent(inout), optional :: buf
#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: T1, T2

     T1 => f_T%p
     T2 => t_T%p

     select type(T1)
     class is (SweetTensor)
        select type(T2)
        class is (SweetTensor)

           call SweetTensor_cp_data(T1,T2,order=order,buf=buf)

        end select
     end select
#endif

  end subroutine tensor_cp_data_class
#ifdef VAR_TENSOR_CLASS
  subroutine SweetTensor_cp_data(f_T,t_T,order,buf)
    implicit none
    class(SweetTensor),intent(inout) :: f_T
    class(SweetTensor),intent(inout) :: t_T
    integer, intent(in),optional :: order(t_T%mode)
     type(buffer_spec), intent(inout), optional :: buf
    integer :: i
    real(tensor_dp) :: tilemem,MemFree
    integer :: o(f_T%mode),ro(f_T%mode)
    if(f_T%nelms/=t_T%nelms)then
      call tensor_status_quit("ERROR(SweetTensor_cp_data):arrays need the same number of& 
      & elements",lspdm_stdout)
    endif

    if(present(order))then
       o = order
    else
       do i=1,f_T%mode
          o(i) = i
       enddo
    endif
    do i = 1, f_T%mode
       ro(o(i)) = i
    enddo
    
    select type(f_T)
    class is (DenseTensor)

       select type(t_T)

       class is (DenseTensor)

          call array_reorder(0.0E0_tensor_dp,f_T%p,t_T%dims,o,0.0E0_tensor_dp,t_T%p)

#ifdef VAR_MPI
       type is (TiledDistributedTensor)

          if(t_T%mpi%access_type==AT_ALL_ACCESS)then

             do i=1,t_T%nlti
                call tile_from_fort(1.0E0_tensor_dp,f_T%p,f_T%dims,int(t_T%mode),&
                   &0.0E0_tensor_dp,t_T%ti(i)%t,int(t_T%ti(i)%gt),int(t_T%tdim),o)
             enddo

          else

             !call tensor_scatter(1.0E0_tensor_dp,f_T%p,0.0E0_tensor_dp,t_T,f_T%nelms,order=order,buf=buf)
             call TiledDistributedTensor_scatter(1.0E0_tensor_dp,f_T%p,0.0E0_tensor_dp,t_T,f_T%nelms,order=order,buf=buf)

          endif

#endif
       class default
          call tensor_status_quit("ERROR(SweetTensor_cp_data):operation not yet implemented",lspdm_stdout)
       end select


#ifdef VAR_MPI

    type is (TiledDistributedTensor)

       select type(t_T)
       class is (DenseTensor)

          !call cp_tileddata2fort(f_T,t_T%elm1,f_T%nelms,.true.,order = o)
          call TiledDistributedTensor_gather(1.0E0_tensor_dp,f_T,0.0E0_tensor_dp,t_T%p,t_T%nelms,order=order,buf=buf)

       type is (TiledDistributedTensor)

             call PDMTensor_cp(t_T,f_T,ro)

       class default

          call tensor_status_quit("ERROR(SweetTensor_cp_data):operation not yet  implemented",lspdm_stdout)

       end select


#endif
    class default
       call tensor_status_quit("ERROR(SweetTensor_cp_data):operation not yet  implemented",lspdm_stdout)
    end select

#ifdef VAR_MPI
    select type(t_T)
    type is (DenseReplicatedTensor)
       call DenseReplicatedTensor_sync(t_T)
    end select
#endif
  end subroutine SweetTensor_cp_data
#endif

!  subroutine tensor_zero_old(zeroed)
!     implicit none
!     type(tensor) :: zeroed
!     integer :: i
!
!      
!     select case(zeroed%itype)
!     case(TT_DenseTensor)
!        zeroed%elm1=0.0E0_tensor_dp
!     case(TT_DenseReplicatedTensor)
!        zeroed%elm1=0.0E0_tensor_dp
!#ifdef VAR_MPI
!        call tensor_sync_replicated(zeroed)
!#endif
!     case(TT_TiledTensor)
!        if (zeroed%atype=='RTAR') then
!#ifdef VAR_MPI
!           call tensor_zero_tiled_dist(zeroed)
!#endif
!        else
!           do i=1,zeroed%ntiles
!              zeroed%ti(i)%t=0.0E0_tensor_dp
!           enddo
!        end if
!     case(TT_TiledDistributedTensor,TT_TiledReplicatedTensor)
!#ifdef VAR_MPI
!        call tensor_zero_tiled_dist(zeroed)
!#endif
!     case default
!        call tensor_status_quit("ERROR(tensor_zero):not yet implemented",-1)
!     end select
!
!  end subroutine tensor_zero_old
!
!
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   late 2012
!  !Intent: Fill a tensor with random numbers
!  !Output:
!  !       - T : the randomized tensor
!  subroutine tensor_random(T)
!     implicit none
!     type(tensor), intent(inout) :: T
!     integer :: i
!
!     select case(T%itype)
!     case(TT_DenseTensor)
!        call random_seed()
!        call random_number(T%elm1)
!     case(TT_DenseReplicatedTensor)
!        call random_seed()
!        call random_number(T%elm1)
!#ifdef VAR_MPI
!        call tensor_sync_replicated(T)
!#endif
!     case(TT_TiledTensor)
!        if (T%atype=='RTAR') then
!#ifdef VAR_MPI
!           call tensor_rand_tiled_dist(T)
!#endif
!        else
!           call random_seed()
!           do i=1,T%ntiles
!              call random_number(T%ti(i)%t)
!           enddo
!        end if
!     case(TT_TiledDistributedTensor,TT_TiledReplicatedTensor)
!#ifdef VAR_MPI
!        call tensor_rand_tiled_dist(T)
!#endif
!     case default
!        call tensor_status_quit("ERROR(tensor_rand):not yet implemented",-1)
!     end select
!
!  end subroutine tensor_random
!
!
!  subroutine tensor_print_tile_norm(arr,globtinr,nrm,returnsquared)
!    implicit none
!    type(tensor),intent(in) :: arr
!    integer,intent(in) :: globtinr
!    real(tensor_dp),intent(inout),optional::nrm
!    logical,intent(in),optional :: returnsquared
!    real(tensor_dp)::norm
!    integer :: loctinr,i,j,on
!    logical :: squareback
!    squareback=.false.
!    if(present(returnsquared))squareback=returnsquared
!    norm=0.0d0
!    if(globtinr>arr%ntiles)then
!      call tensor_status_quit("ERROR(tensor_print_tile_norm):tile does not exist",lspdm_stdout)
!    endif 
!    select case(arr%itype)
!      case(TT_DenseTensor)
!        print *,"WARNING INVALID OPTION(tensor_print_tile_norm):no tiles in dense array"     
!        do i=1,arr%nelms
!          norm=norm+arr%elm1(i)*arr%elm1(i)
!        enddo
!        on = 1
!      case(TT_TiledTensor)
!        do j=1,arr%ti(globtinr)%e
!          norm=norm + arr%ti(globtinr)%t(j) * arr%ti(globtinr)%t(j)
!        enddo
!        on = 1
!#ifdef VAR_MPI
!      case(TT_TiledDistributedTensor)
!        call tensor_tiled_pdm_print_ti_nrm(arr,globtinr,on,norm)
!#endif
!    end select
!    if(.not.squareback)norm=sqrt(norm)
!    if(present(nrm))nrm=norm
!    if(.not.present(nrm))then
!    if(.not.squareback)write(lspdm_stdout,'("LOCAL TILE NORM ON",I3,f20.15)')on,norm
!    if(squareback)write(lspdm_stdout,'("LOCAL TILE NORM^2 ON",I3,f20.15)')on,norm
!    endif
!  end subroutine tensor_print_tile_norm
!
!  subroutine tensor_print_norm_nrm(arr,nrm,returnsquared)
!    implicit none
!    real(tensor_dp),intent(inout),optional :: nrm
!    type(tensor),intent(in) :: arr
!    logical,intent(in),optional :: returnsquared
!    real(tensor_dp)::norm
!    integer(kind=8) :: i,j
!    logical :: squareback
!    squareback=.false.
!    if(present(returnsquared))squareback=returnsquared
!    norm=0.0d0
!    select case(arr%itype)
!      case(TT_DenseTensor)
!        do i=1,arr%nelms
!          norm=norm+arr%elm1(i)*arr%elm1(i)
!        enddo
!      case(TT_DenseReplicatedTensor)
!#ifdef VAR_MPI
!        norm = tensor_print_norm_repl(arr)
!#endif
!      case(TT_TiledTensor)
!        do i=1,arr%nlti
!          do j=1,arr%ti(i)%e
!            !ISNAN is gfort intrinsic, so this options should be commented out in
!            !general
!            !if(ISNAN(arr%ti(i)%t(j)))then
!            !  write(*,'("NaN detected in norm_t, tile:",I5," element: ",I5)')i,j
!            !  stop 1
!            !endif
!            norm=norm + arr%ti(i)%t(j) * arr%ti(i)%t(j)
!          enddo
!        enddo
!      case(TT_TiledDistributedTensor)
!#ifdef VAR_MPI
!        norm=tensor_tiled_pdm_get_nrm2(arr)
!#endif
!    end select
!    if(.not.squareback)norm = sqrt(norm)
!    if(.not.squareback.and..not.present(nrm))print *,"NORM:",norm
!    if(squareback.and..not.present(nrm))print *,"NORM^2:",norm
!    if(present(nrm))nrm=norm
!  end subroutine tensor_print_norm_nrm
!
!  subroutine tensor_print_norm_customprint(arr,msg,returnsquared,print_)
!    implicit none
!    character*(*),intent(in) :: msg
!    type(tensor),intent(in) :: arr
!    logical,intent(in),optional :: returnsquared
!    logical,intent(in),optional :: print_
!    real(tensor_dp)::norm
!    integer(kind=8) :: i,j
!    logical :: squareback, prnt
!    prnt = .false.
!    if(present(print_))prnt = print_
!
!    squareback=.false.
!
!    if(present(returnsquared))squareback=returnsquared
!
!    norm=0.0d0
!    select case(arr%itype)
!    case(TT_DenseTensor)
!       do i=1,arr%nelms
!          norm=norm+arr%elm1(i)*arr%elm1(i)
!       enddo
!    case(TT_DenseReplicatedTensor)
!#ifdef VAR_MPI
!       norm = tensor_print_norm_repl(arr)
!#endif
!    case(TT_TiledTensor)
!       do i=1,arr%nlti
!          do j=1,arr%ti(i)%e
!             norm=norm + arr%ti(i)%t(j) * arr%ti(i)%t(j)
!          enddo
!       enddo
!    case(TT_TiledDistributedTensor,TT_TiledReplicatedTensor)
!#ifdef VAR_MPI
!       norm=tensor_tiled_pdm_get_nrm2(arr)
!#endif
!    end select
!
!    if(.not.squareback)norm = sqrt(norm)
!
!    if(prnt)print *,msg,norm
!
!  end subroutine tensor_print_norm_customprint


  !> \brief Master routine for getting memory information in different shapes
  !> \autonr Patrick Ettenhuber
  subroutine tensor_print_mem_info(output,print_all_nodes,allaccess,reducetocheck)
    implicit none
    !> integer controling the output, if there should be any
    integer, intent(in) :: output
    !> optional logigal whether all nodes should print their information
    logical, intent(in), optional :: print_all_nodes
    !> optional logical if all nodes access this routine at the same time
    logical, intent(in), optional :: allaccess
    !> optional logigal stating that the informaion should be gathered on master
    integer, intent(inout), optional :: reducetocheck
    logical :: alln,red,master
    integer(kind=tensor_mpi_kind) :: nod, nnod, me
    integer(kind=tensor_long_int),pointer :: red_info(:),narr(:)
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

  subroutine print_norm_fort_wrapper1_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    integer(kind=8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper1_nrm
  subroutine print_norm_fort_wrapper2_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    integer(kind=8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper2_nrm
  subroutine print_norm_fort_wrapper3_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    integer(kind=8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper3_nrm
  subroutine print_norm_fort_wrapper4_nrm(fort,nelms,nrm,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    integer(kind=8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: square
    if(present(nrm))call print_norm_fort_nrm(fort,nelms,nrm)
    if(present(nrm).and.present(square))call print_norm_fort_nrm(fort,nelms,nrm,square)
    if(.not.present(nrm).and..not.present(square))call print_norm_fort_nrm(fort,nelms)
  end subroutine print_norm_fort_wrapper4_nrm
  subroutine print_norm_fort_nolen1_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    character*(*),intent(in) :: msg
    integer(kind=8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen1_customprint
  subroutine print_norm_fort_nolen2_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    character*(*),intent(in) :: msg
    integer(kind=8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen2_customprint
  subroutine print_norm_fort_nolen3_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    character*(*),intent(in) :: msg
    integer(kind=8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen3_customprint
  subroutine print_norm_fort_nolen4_customprint(fort,msg)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    character*(*),intent(in) :: msg
    integer(kind=8) ::  nelms
    nelms = size(fort)
    call print_norm_fort_customprint(fort,nelms,msg)
  end subroutine print_norm_fort_nolen4_customprint
  subroutine print_norm_fort_wrapper1_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:)
    integer(kind=8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper1_customprint
  subroutine print_norm_fort_wrapper2_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:)
    integer(kind=8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper2_customprint
  subroutine print_norm_fort_wrapper3_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:)
    integer(kind=8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper3_customprint
  subroutine print_norm_fort_wrapper4_customprint(fort,nelms,msg,square)
    implicit none
    real(tensor_dp),intent(in) :: fort(:,:,:,:)
    integer(kind=8),intent(in) ::  nelms
    character*(*),intent(in) :: msg
    logical,intent(in),optional :: square
    if(.not.present(square))call print_norm_fort_customprint(fort,nelms,msg)
    if(present(square))call print_norm_fort_customprint(fort,nelms,msg,square)
  end subroutine print_norm_fort_wrapper4_customprint

  subroutine print_norm_fort_nrm(fort,nelms,nrm,returnsquared)
    implicit none
    real(tensor_dp),intent(in) :: fort(*)
    integer(kind=8),intent(in) ::  nelms
    real(tensor_dp),intent(out),optional :: nrm
    logical,intent(in),optional :: returnsquared
    integer(kind=8) :: i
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
  subroutine print_norm_fort_customprint(fort,nelms,string,returnsquared)
    implicit none
    real(tensor_dp),intent(in) :: fort(*)
    integer(kind=8),intent(in) ::  nelms
    character*(*),intent(in) :: string
    logical,intent(in),optional :: returnsquared
    integer(kind=8) :: i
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
  !Output:
  !       - T :  the scaled tensor
  subroutine tensor_scale_new(T,sc)
    implicit none
    type(tensor)             :: T
    real(tensor_dp), intent(in)  :: sc
    
#ifdef VAR_TENSOR_CLASS
    call BasicTensor_scale(T%p,sc)
#endif
  end subroutine tensor_scale_new

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2012
  !Intent: Scale a tensor
  !Input:
  !       - sc :   the scaling factor
  !Output:
  !       - arr :  the scaled tensor
!  subroutine tensor_scale_old(arr,sc)
!    implicit none
!    type(tensor)                :: arr
!    real(tensor_dp), intent(in) :: sc
!    
!    select case(arr%itype)
!    case(TT_DenseTensor)
!      call dscal(int(arr%nelms),sc,arr%elm1,1)
!    case(TT_DenseReplicatedTensor)
!      call dscal(int(arr%nelms),sc,arr%elm1,1)
!#ifdef VAR_MPI
!      call tensor_sync_replicated(arr)
!#endif
!    case(TT_TiledDistributedTensor)
!#ifdef VAR_MPI
!      call tensor_scale_td(arr,sc)
!#endif
!    case default
!      call tensor_status_quit("ERROR(tensor_scale):not yet implemented",lspdm_stdout)
!    end select
!  end subroutine tensor_scale_old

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

     !if(DECinfo%PL>2)then
     !   print *,"SPLITTING OF DIMS IN A^2B^2"
     !   print *,"#a",a,"seg:",a_seg
     !   print *,"#b",b,"seg:",b_seg
     !endif

  end subroutine get_symm_tensor_segmenting_simple


  !subroutine tensor_set_data(self,dat,order)
  !   implicit none
  !   !> the tensor to free
  !   class(tensor) :: self
  !   real(tensor_dp), intent(in) :: idx(size(self%p%p))
  !   integer, optional, intent(in) :: order(:)
  !   class(BasicTensor), pointer :: T
  !   T => self%p
  !   select type(T)
  !   class is (SweetTensor)
  !      call SweetTensor_set_data(T,dat,order=order)
  !   end select
  !end subroutine tensor_set_data
  !subroutine SweetTensor_set_data(self,dat,order)
  !   implicit none
  !   !> the tensor to free
  !   class(SweetTensor) :: self
  !   real(tensor_dp), intent(in)   :: dat(self%nelms)
  !   integer, optional, intent(in) :: order(self%mode)

  !   select type(self)
  !   class is (SweetTensor)
  !      call self%set_data(idx,elm, order=order)
  !   class default
  !      call tensor_status_quit("ERROR(SweetTensor_set_data): wrong tensor class",4884)
  !   end select

  !end subroutine SweetTensor_set_data

  !> \brief Extract EOS indices from array for both occupied and virtual partitioning schemes:
  !> 1. tensor_occEOS: The occupied orbitals not assigned to the central atom are removed while
  !>                the virtual indices are unchanged.
  !> 2. tensor_virtEOS: The virtual orbitals not assigned to the central atom are removed while
  !>                 the occupied indices are unchanged.
  !> \author Patrick Ettenhuber, adapted from Kasper Kristensen
  !> \date August 2014
!  subroutine tensor_extract_eos_indices_tensor(tensor_orig,no,nv,idxo,idxv,tensor_occEOS,tensor_virtEOS)
!
!
!    implicit none
!    !> Original array with AOS fragment indices for both occ and virt spaces
!    type(tensor),intent(in) :: tensor_orig
!    !number of occupied and virtual EOS indices
!    integer, intent(in) :: no, nv
!    !mapping arrays
!    integer, intent(in) :: idxo(no), idxv(nv)
!
!    !> Array where occupied EOS indices are extracted
!    type(tensor),intent(inout),optional :: tensor_occEOS
!    !> Array where virtual EOS indices are extracted
!    type(tensor),intent(inout),optional :: tensor_virtEOS
!
!    ! Extract virtual EOS indices and leave occupied indices untouched
!    ! ****************************************************************
!
!    if(present(tensor_virtEOS))then
!       call tensor_extract_eos_indices_virt(tensor_virtEOS,tensor_orig,nv,idxv(1:nv))
!    endif
!
!    ! Extract occupied EOS indices and leave virtual indices untouched
!    ! ****************************************************************
!
!    if(present(tensor_occEOS))then
!       call tensor_extract_eos_indices_occ(tensor_occEOS,tensor_orig,no,idxo(1:no))
!    endif
!
!  end subroutine tensor_extract_eos_indices_tensor
!
!
!  subroutine tensor_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx)
!
!     implicit none
!     !> Array output where EOS indices are extracted
!     type(tensor),intent(inout) :: Arr
!     !> Original array
!     type(tensor),intent(in) :: tensor_full
!     !> Number of EOS indices
!     integer,intent(in) :: nEOS
!     !> List of EOS indices in the total (EOS+buffer) list of orbitals
!     integer, dimension(nEOS),intent(in) :: EOS_idx
!     integer :: nocc,nvirt,i,a,b,j,ax,bx
!     integer, dimension(4) :: new_dims
!
!     ! Initialize stuff
!     ! ****************
!     nocc     = tensor_full%dims(2)   ! Total number of occupied orbitals
!     nvirt    = tensor_full%dims(1)   ! Total number of virtual orbitals
!     new_dims = [nEOS,nocc,nEOS,nocc] ! nEOS=Number of virtual EOS orbitals
!
!     call tensor_init(Arr,[nEOS,nocc,nEOS,nocc],4)
!
!     ! Sanity checks
!     ! *************
!
!     ! 1. Positive number of orbitals
!     if( (nocc<1) .or. (nvirt<1) ) then
!        write(lspdm_stdout,*) 'nocc = ', nocc
!        write(lspdm_stdout,*) 'nvirt = ', nvirt
!        call tensor_status_quit('tensor_extract_eos_indices_virt: &
!           & Negative or zero number of orbitals!',lspdm_stdout)
!     end if
!
!     ! 2. Array structure is (virt,occ,virt,occ)
!     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
!        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
!        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
!        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
!        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
!        call tensor_status_quit('tensor_extract_eos_indices_virt: &
!           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
!     end if
!
!     ! 3. EOS dimension must be smaller than (or equal to) total number of virt orbitals
!     if(nEOS > nvirt) then
!        write(lspdm_stdout,*) 'nvirt = ', nvirt
!        write(lspdm_stdout,*) 'nEOS  = ', nEOS
!        call tensor_status_quit('array_extract_eos_indices_virt_memory: &
!           & Number of EOS orbitals must be smaller than (or equal to) total number of &
!           & virtual orbitals!',lspdm_stdout)
!     end if
!
!     ! 4. EOS indices must not exceed total number of virtual orbitals
!     do i=1,nEOS
!        if(EOS_idx(i) > nvirt) then
!           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
!           write(lspdm_stdout,*) 'nvirt   = ', nvirt
!           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
!           call tensor_status_quit('array_extract_eos_indices_virt_memory: &
!              & EOS index value larger than nvirt!',lspdm_stdout)
!        end if
!     end do
!
!     ! Extract virtual EOS indices and store in Arr
!     ! ********************************************
!
!     ! Initiate Arr with new dimensions (nvirt_EOS,nocc,nvirt_EOS,nocc) on the
!     ! local node, as the tensor will be small enough to store locally
!     !call tensor_init(Arr,new_dims,4)
!
!     select case ( tensor_full%itype )
!     case( TT_DenseTensor, TT_DenseReplicatedTensor )
!
!        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
!        do j=1,nocc
!           do b=1,nEOS
!              bx=EOS_idx(b)
!              do i=1,nocc
!                 do a=1,nEOS
!                    ax=EOS_idx(a)
!                    Arr%elm4(a,i,b,j) = tensor_full%elm4(ax,i,bx,j)
!                 end do
!              end do
!           end do
!        end do
!
!     case( TT_TiledDistributedTensor )
!
!        Arr%elm1 = 0.0E0_tensor_dp
!
!        call lspdm_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx)
!
!     case default
!        call tensor_status_quit("ERROR(tensor_extract_eos_indices_virt): NO PDM version implemented yet",-1)
!     end select
!
!
!  end subroutine tensor_extract_eos_indices_virt
!
!  subroutine tensor_extract_eos_indices_occ(Arr,tensor_full,nEOS,EOS_idx)
!     implicit none
!     !> Array where EOS indices where are extracted
!     type(tensor),intent(inout) :: Arr
!     !> Original array
!     type(tensor),intent(in) :: tensor_full
!     !> Number of EOS indices
!     integer,intent(in) :: nEOS
!     !> List of EOS indices in the total (EOS+buffer) list of orbitals
!     integer, dimension(nEOS),intent(in) :: EOS_idx
!     integer :: nocc,nvirt,i,a,b,j,ix,jx
!     integer, dimension(4) :: new_dims
!
!     ! Initialize stuff
!     ! ****************
!     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
!     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
!     new_dims = [nvirt,nEOS,nvirt,nEOS] ! nEOS=Number of occupied EOS orbitals
!
!     call tensor_init(Arr,[nvirt,nEOS,nvirt,nEOS],4)
!
!     ! Sanity checks
!     ! *************
!     if( tensor_full%mode /= 4)then
!        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): wrong mode of tensor_full",-1)
!     endif
!
!     ! 1. Positive number of orbitals
!     if( (nocc<1) .or. (nvirt<1) ) then
!        write(lspdm_stdout,*) 'nocc = ', nocc
!        write(lspdm_stdout,*) 'nvirt = ', nvirt
!        call tensor_status_quit('tensor_extract_eos_indices_occ: &
!           & Negative or zero number of orbitals!',lspdm_stdout)
!     end if
!
!     ! 2. Array structure is (virt,occ,virt,occ)
!     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
!        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
!        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
!        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
!        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
!        call tensor_status_quit('tensor_extract_eos_indices_occ: &
!           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
!     end if
!
!     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
!     if(nEOS > nocc) then
!        write(lspdm_stdout,*) 'nocc = ', nocc
!        write(lspdm_stdout,*) 'nEOS = ', nEOS
!        call tensor_status_quit('tensor_extract_eos_indices_occ: &
!           & Number of EOS orbitals must be smaller than (or equal to) total number of &
!           & occupied orbitals!',lspdm_stdout)
!     end if
!
!     ! 4. EOS indices must not exceed total number of occupied orbitals
!     do i=1,nEOS
!        if(EOS_idx(i) > nocc) then
!           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
!           write(lspdm_stdout,*) 'nocc = ', nocc
!           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
!           call tensor_status_quit('tensor_extract_eos_indices_occ: &
!              & EOS index value larger than nocc!',lspdm_stdout)
!        end if
!     end do
!
!
!     ! Extract occupied EOS indices and store in Arr
!     ! *********************************************
!
!     ! Initiate Arr with new dimensions (nvirt,nocc_EOS,nvirt,nocc_EOS)
!     !call tensor_init(Arr,new_dims,4)
!
!     select case( tensor_full%itype )
!     case( TT_DenseTensor, TT_DenseReplicatedTensor )
!
!        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
!        do j=1,nEOS
!           jx=EOS_idx(j)
!           do b=1,nvirt
!              do i=1,nEOS
!                 ix=EOS_idx(i)
!                 do a=1,nvirt
!                    Arr%elm4(a,i,b,j) = tensor_full%elm4(a,ix,b,jx)
!                 end do
!              end do
!           end do
!        end do
!
!     case( TT_TiledDistributedTensor )
!
!        Arr%elm1 = 0.0E0_tensor_dp
!
!        call lspdm_extract_eos_indices_occ(Arr,tensor_full,nEOS,EOS_idx)
!
!     case default
!        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): NO PDM version implemented yet",-1)
!     end select
!
!
!  end subroutine tensor_extract_eos_indices_occ
!
!  !> Purpose: Extract energy indices for DECNP calculation, based on Patrick routine
!  !
!  !> Author:  Pablo Baudin
!  !> Date:    Feb. 2015
!  subroutine tensor_extract_decnp_indices(tensor_full,noEOS,nvEOS,idxo,idxv,ArrOcc,ArrVir)
!
!     implicit none
!
!     !> Original array
!     type(tensor),intent(in) :: tensor_full
!     integer, intent(in) :: noEOS, nvEOS
!     integer, target, intent(in) :: idxo(noEOS), idxv(nvEOS)
!     !> Array where EOS indices where are extracted
!     type(tensor),intent(inout) :: ArrOcc, ArrVir
!
!     !> Number of EOS indices
!     integer :: nEOS
!     !> List of EOS indices in the total (EOS+buffer) list of orbitals
!     integer, pointer :: EOS_idx(:)
!     integer :: nocc,nvirt,i,a,b,j,ix,ax
!     integer, dimension(4) :: new_dims
!
!     !---------------------------------------------------------------------
!     !                 EXTRACT OCCUPIED PARTITIONING ARRAY
!     !---------------------------------------------------------------------
!
!     ! Initialize stuff
!     ! ****************
!     nEOS     = noEOS
!     EOS_idx  => idxo(1:nEOS)
!     nocc     = tensor_full%dims(2)     ! Total number of occupied orbitals
!     nvirt    = tensor_full%dims(1)     ! Total number of virtual orbitals
!     new_dims = [nvirt,nEOS,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals
!
!     ! Sanity checks
!     ! *************
!     if( tensor_full%mode /= 4)then
!        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): wrong mode of tensor_full",-1)
!     endif
!
!     ! 1. Positive number of orbitals
!     if( (nocc<1) .or. (nvirt<1) ) then
!        write(lspdm_stdout,*) 'nocc = ', nocc
!        write(lspdm_stdout,*) 'nvirt = ', nvirt
!        call tensor_status_quit('tensor_extract_decnp_indices: &
!           & Negative or zero number of orbitals!',lspdm_stdout)
!     end if
!
!     ! 2. Array structure is (virt,occ,virt,occ)
!     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
!        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
!        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
!        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
!        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
!        call tensor_status_quit('tensor_extract_decnp_indices: &
!           & ArrOcc dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
!     end if
!
!     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
!     if(nEOS > nocc) then
!        write(lspdm_stdout,*) 'nocc = ', nocc
!        write(lspdm_stdout,*) 'nEOS = ', nEOS
!        call tensor_status_quit('tensor_extract_decnp_indices: &
!           & Number of EOS orbitals must be smaller than (or equal to) total number of &
!           & occupied orbitals!',lspdm_stdout)
!     end if
!
!     ! 4. EOS indices must not exceed total number of occupied orbitals
!     do i=1,nEOS
!        if(EOS_idx(i) > nocc) then
!           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
!           write(lspdm_stdout,*) 'nocc = ', nocc
!           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
!           call tensor_status_quit('tensor_extract_decnp_indices: &
!              & EOS index value larger than nocc!',lspdm_stdout)
!        end if
!     end do
!
!
!     ! Extract occupied EOS indices and store in ArrOcc
!     ! ************************************************
!
!     ! Initiate ArrOcc with new dimensions (nvirt,nocc,nvirt,nocc_EOS)
!     call tensor_init(ArrOcc,new_dims,4)
!
!     select case( tensor_full%itype )
!     case( TT_DenseTensor, TT_DenseReplicatedTensor )
!
!        ! Set ArrOcc equal to the EOS indices of the original ArrOcc array (tensor_full)
!        do j=1,nocc
!           do b=1,nvirt
!              do i=1,nEOS
!                 ix=EOS_idx(i)
!                 do a=1,nvirt
!                    ArrOcc%elm4(a,i,b,j) = tensor_full%elm4(a,ix,b,j)
!                 end do
!              end do
!           end do
!        end do
!
!     case( TT_TiledDistributedTensor )
!
!        ArrOcc%elm1 = 0.0E0_tensor_dp
!
!        call lspdm_extract_decnp_indices_occ(ArrOcc,tensor_full,nEOS,EOS_idx)
!
!     case default
!        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): NO PDM version implemented yet",-1)
!     end select
!
!     !---------------------------------------------------------------------
!     !                 EXTRACT VIRTUAL PARTITIONING ARRAY
!     !---------------------------------------------------------------------
!
!     ! Initialize stuff
!     ! ****************
!     nEOS     = nvEOS
!     EOS_idx  => idxv(1:nEOS)
!     new_dims = [nEOS,nocc,nvirt,nocc]  ! nEOS=Number of virtual EOS orbitals
!
!
!     ! Sanity checks
!     ! *************
!
!     ! 5. EOS dimension must be smaller than (or equal to) total number of virt orbitals
!     if(nEOS > nvirt) then
!        write(lspdm_stdout,*) 'nvirt = ', nvirt
!        write(lspdm_stdout,*) 'nEOS  = ', nEOS
!        call tensor_status_quit('tensor_extract_decnp_indices: &
!           & Number of EOS orbitals must be smaller than (or equal to) total number of &
!           & virtual orbitals!',lspdm_stdout)
!     end if
!
!     ! 6. EOS indices must not exceed total number of virtual orbitals
!     do i=1,nEOS
!        if(EOS_idx(i) > nvirt) then
!           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
!           write(lspdm_stdout,*) 'nvirt   = ', nvirt
!           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
!           call tensor_status_quit('tensor_extract_decnp_indices: &
!              & EOS index value larger than nvirt!',lspdm_stdout)
!        end if
!     end do
!
!     ! Extract virtual EOS indices and store in ArrVir
!     ! ***********************************************
!
!     ! Initiate ArrVir with new dimensions (nvirt_EOS,nocc,nvirt_EOS,nocc) on the
!     ! local node, as the tensor will be small enough to store locally
!     call tensor_init(ArrVir,new_dims,4)
!
!     select case ( tensor_full%itype )
!     case( TT_DenseTensor, TT_DenseReplicatedTensor )
!
!        ! Set ArrVir equal to the EOS indices of the original ArrVir array (tensor_full)
!        do j=1,nocc
!           do b=1,nvirt
!              do i=1,nocc
!                 do a=1,nEOS
!                    ax=EOS_idx(a)
!                    ArrVir%elm4(a,i,b,j) = tensor_full%elm4(ax,i,b,j)
!                 end do
!              end do
!           end do
!        end do
!
!     case( TT_TiledDistributedTensor )
!
!        ArrVir%elm1 = 0.0E0_tensor_dp
!
!        call lspdm_extract_decnp_indices_virt(ArrVir,tensor_full,nEOS,EOS_idx)
!
!     case default
!        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): NO PDM version implemented yet",-1)
!     end select
!
!     EOS_idx  => null()
!
!  end subroutine tensor_extract_decnp_indices
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   January, 2016
!  !Intent: Get an element from a tensor
!  !Input:
!  !       - self: the tensor of which to get the element
!  !       - idx:  index array as you would address an element in 
!  !               a fortran array. This index is the global position 
!  !               of the element
!  !Output:
!  !       - elm:  the element 
!  function tensor_get_elm(self,idx) result(elm)
!     implicit none
!     real(tensor_dp)              :: elm
!     type(tensor), intent(in)     :: self
!     integer,      intent(in)     :: idx(:)
!
!     integer :: cidx, m
!
!#ifdef VAR_DEBUG
!     if( size(idx) /= self%mode )then
!        call tensor_status_quit("ERROR(tensor_get_element): idx and tensor mode inconsistent",7353)
!     endif
!
!     do m = 1, self%mode
!        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
!           call tensor_status_quit("ERROR(tensor_get_element): get out of bounds",7353)
!        endif
!     enddo
!#endif
!
!     select case (self%itype )
!     case (TT_DenseTensor, TT_DenseReplicatedTensor)
!        select case (size(idx))
!        case (1)
!           elm = self%elm1(idx(1))
!        case (2)
!           elm = self%elm2(idx(1),idx(2))
!        case (3)
!           elm = self%elm3(idx(1),idx(2),idx(3))
!        case (4)
!           elm = self%elm4(idx(1),idx(2),idx(3),idx(4))
!        case (5)
!           elm = self%elm5(idx(1),idx(2),idx(3),idx(4),idx(5))
!        case (6)
!           elm = self%elm6(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6))
!        case (7)
!           elm = self%elm7(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7))
!        case default
!           cidx = get_cidx(idx,self%dims,self%mode)
!           elm  = self%elm1(cidx)
!        end select
!
!     case( TT_TiledTensor,TT_TiledDistributedTensor,TT_TiledReplicatedTensor)
!        elm = tensor_get_element_tiled(self,idx)
!     case default
!        call tensor_status_quit("ERROR(tensor_get_element): Tensor itype unknown ",7353)
!     end select
!
!  end function tensor_get_elm
!
!  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
!  !Date:   January, 2016
!  !Intent: Set an element in a tensor
!  !Input:
!  !       - idx:  index array as you would address an element in 
!  !               a fortran array. This index is the global position 
!  !               of the element
!  !       - elm:  the value to set 
!  !Output:
!  !       - self: the tensor for which to set the element
!  subroutine tensor_set_elm(self,idx,elm)
!     implicit none
!     type(tensor), intent(inout)  :: self
!     integer, intent(in) :: idx(:)
!     real(tensor_dp), intent(in) :: elm
!     integer :: cidx, m
!
!#ifdef VAR_DEBUG
!     if( size(idx) /= self%mode )then
!        call tensor_status_quit("ERROR(tensor_set_element): idx and tensor mode inconsistent",7353)
!     endif
!
!     do m = 1, self%mode
!        if(idx(m) <= 0 .or. idx(m) > self%dims(m))then
!           call tensor_status_quit("ERROR(tensor_set_element): set out of bounds",7353)
!        endif
!     enddo
!#endif
!
!     select case (self%itype )
!     case (TT_DenseTensor, TT_DenseReplicatedTensor)
!        select case (size(idx))
!        case(1)
!           self%elm1(idx(1)) = elm
!        case(2)
!           self%elm2(idx(1),idx(2)) = elm
!        case(3)
!           self%elm3(idx(1),idx(2),idx(3)) = elm
!        case(4)
!           self%elm4(idx(1),idx(2),idx(3),idx(4)) = elm
!        case(5)
!           self%elm5(idx(1),idx(2),idx(3),idx(4),idx(5)) = elm
!        case(6)
!           self%elm6(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6)) = elm
!        case(7)
!           self%elm7(idx(1),idx(2),idx(3),idx(4),idx(5),idx(6),idx(7)) = elm
!        case default
!           cidx = get_cidx(idx,self%dims,self%mode)
!           self%elm1(cidx) = elm
!        end select
!    case( TT_TiledTensor,TT_TiledDistributedTensor,TT_TiledReplicatedTensor)
!       call tensor_set_element_tiled(self,idx,elm)
!    case default
!       call tensor_status_quit("ERROR(tensor_set_element): Tensor itype unknown ",7353)
!    end select
!
!  end subroutine tensor_set_elm

end module tensor_interface_module

