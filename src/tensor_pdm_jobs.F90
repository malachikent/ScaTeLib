
module tensor_pdm_jobs_module
use tensor_type_def_module
use tensor_counters_module
  ! job parameters for pdm jobs
  integer,parameter :: JOB_GENERIC_C                   =  1
  integer,parameter :: JOB_BARRIER                     =  2
  integer,parameter :: JOB_FREE_TENSOR_STD             =  3
  integer,parameter :: JOB_INIT_TENSOR_TILED           =  4
  integer,parameter :: JOB_FREE_TENSOR_PDM             =  5
  integer,parameter :: JOB_INIT_TENSOR_REPLICATED      =  6
  integer,parameter :: JOB_PRINT_MEM_INFO1             =  7
  integer,parameter :: JOB_PRINT_MEM_INFO2             =  8
  integer,parameter :: JOB_GET_NRM2_TILED              =  9
  integer,parameter :: JOB_DATA2TILED_DIST             = 10
  integer,parameter :: JOB_GET_TILE_SEND               = 11
  integer,parameter :: JOB_PRINT_TI_NRM                = 12
  integer,parameter :: JOB_SYNC_REPLICATED             = 13
  integer,parameter :: JOB_GET_NORM_REPLICATED         = 14
  integer,parameter :: JOB_PREC_DOUBLES_PAR            = 15
  integer,parameter :: JOB_DDOT_PAR                    = 16
  integer,parameter :: JOB_ADD_PAR                     = 17
  integer,parameter :: JOB_CP_ARR                      = 18
  integer,parameter :: JOB_TENSOR_ZERO                 = 19
  integer,parameter :: JOB_GET_CC_ENERGY               = 20
  integer,parameter :: JOB_GET_FRAG_CC_ENERGY          = 21
  integer,parameter :: JOB_CHANGE_ACCESS_TYPE          = 22
  integer,parameter :: JOB_TENSOR_SCALE                = 23
  integer,parameter :: JOB_GENERIC                     = 24
  integer,parameter :: JOB_GET_MP2_ENERGY              = 25
  integer,parameter :: JOB_GET_RPA_ENERGY              = 26
  integer,parameter :: JOB_GET_SOS_ENERGY              = 27
  integer,parameter :: JOB_TENSOR_CONTRACT_SIMPLE      = 28
  integer,parameter :: JOB_TENSOR_CONTRACT_BDENSE      = 29
  integer,parameter :: JOB_TENSOR_EXTRACT_VEOS         = 30
  integer,parameter :: JOB_TENSOR_EXTRACT_OEOS         = 31
  integer,parameter :: JOB_TENSOR_EXTRACT_ODECNP       = 32
  integer,parameter :: JOB_TENSOR_EXTRACT_VDECNP       = 33
  integer,parameter :: JOB_INIT_TENSOR_TILED_REPL      = 34
  integer,parameter :: JOB_TENSOR_SET_LABEL            = 35
  integer,parameter :: JOB_GET_MP2_ST_GUESS            = 36
  integer,parameter :: JOB_tensor_rand                 = 37
  integer,parameter :: JOB_HMUL_PAR                    = 38
  integer,parameter :: JOB_DMUL_PAR                    = 39
  integer,parameter :: JOB_LSPDM_INIT_GLOBAL_BUFFER    = 40
  integer,parameter :: JOB_LSPDM_FREE_GLOBAL_BUFFER    = 41
  integer,parameter :: JOB_SET_TENSOR_SEG_LENGTH       = 42
  integer,parameter :: JOB_SET_TENSOR_DEBUG_TRUE       = 43
  integer,parameter :: JOB_SET_TENSOR_ALWAYS_SYNC_TRUE = 44
  integer,parameter :: JOB_SET_TENSOR_BACKEND_TRUE     = 45
  integer,parameter :: JOB_TENSOR_CONTRACT_CLASS       = 46
  integer,parameter :: JOB_TENSOR_CONTRACT_CBDENSE     = 47
  integer,parameter :: JOB_TENSOR_DDOT                 = 48
  integer,parameter :: JOB_TENSOR_DDOT_BDENSE          = 49
  integer,parameter :: JOB_ADD_PAR_BDENSE              = 50
  integer,parameter :: JOB_HMUL_PAR_BDENSE             = 51
  integer,parameter :: JOB_CP_ARR_BDENSE               = 52
  integer,parameter :: JOB_GET_COMBINEDT1T2_1          = 53
  integer,parameter :: JOB_GET_COMBINEDT1T2_2          = 54
  integer,parameter :: JOB_TENSOR_READ_MPI             = 55
  integer,parameter :: JOB_TENSOR_WRITE_MPI            = 56
  integer,parameter :: JOB_TENSOR_CONTRACT_ABDENSE     = 57
  integer,parameter :: JOB_TENSOR_CONTRACT_ADENSE      = 58

  contains

  subroutine lspdm_slave_jobs_module_dummy()
     implicit none
  end subroutine lspdm_slave_jobs_module_dummy

end module tensor_pdm_jobs_module
