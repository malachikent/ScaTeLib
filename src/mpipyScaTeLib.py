import ctypes
import numpy as np
import time
import mpi4py
mpi4py.rc.initialize = False
from mpi4py import MPI
import os
#export PYTHONFAULTHANDLER=1

# In mpipyScaTeLib.py

# --- ScaTeLib Tensor Type Constants ---
TT_None = 0
TT_DenseTensor = 1            # Serial/Local
TT_DenseReplicatedTensor = 2  # Parallel
TT_TiledTensor = 3            # Serial/Local
TT_TiledDistributedTensor = 4 # Parallel
TT_TiledReplicatedTensor = 5  # Parallel

# --- ScaTeLib Access Type Constants
AT_NONE = 0
AT_MASTER = 1
AT_ALL = 2



# --- Load the Shared Library ---
lib = ctypes.CDLL("/ccs/home/kentm/scatelib/ScaTeLib/py_build_mpi/src/libScaTeLib.so")

# Determining Config flags for ScaTeLib
lib.get_library_config.argtypes = []
lib.get_library_config.restype = ctypes.c_int

c_int_type = lib.get_library_config()
print(c_int_type)

if c_int_type in [2,3,6,7]:
    npint = np.int64
    cint = ctypes.c_longlong
    if c_int_type == 7:
        mpi_int = ctypes.c_int
    else:
        mpi_int = ctypes.c_longlong                 
else:
    npint = np.int32
    cint = ctypes.c_int
    mpi_int = ctypes.c_int

# --- New MPI Binding Function Prototypes ---
lib.c_mpi_barrier.argtypes = []
# --- Handle Acquisition ---
lib.get_tensor_handle.argtypes = [ctypes.POINTER(ctypes.c_void_p)]

################# ScaTeLib Initializations ################# 
lib.c_initialize_mpi.argtypes = [
        ctypes.POINTER(mpi_int),                    # rank
        ctypes.POINTER(mpi_int),                    # size
        ctypes.POINTER(cint),                       # signal
        ]
lib.c_tensor_initialize.argtypes = [
        ctypes.c_int,                               # comm
        ctypes.c_long]                              # bytes
lib.c_tensor_finalize.argtypes = []                 # Explicitly no arguments
lib.c_pdm_tensor_slave.argtypes = []

############## Serial Tensor init ################
lib.c_tensor_init.argtypes = [
      ctypes.c_void_p,                              #handle
      ctypes.POINTER(cint),                         #dims
      cint                                          #num_dims
                            ]

#################### Parallel Master Tensor init ##################
lib.c_tensor_minit.argtypes = [
       ctypes.c_void_p,                             # handle
       np.ctypeslib.ndpointer(dtype=npint),         # dims
       cint,                                        # num_dims
       cint,                                        # ttype (tensor type)
       np.ctypeslib.ndpointer(dtype=npint),         # tdim_dims
       cint,                                        # num_tdims
       # ctypes.c_char_p,                             # label
       # cint,                              # label_len
                                    ]
#################### Parallel All Access Tensor init ####################
lib.c_tensor_ainit.argtypes = [
       ctypes.c_void_p,                             # handle
       np.ctypeslib.ndpointer(dtype=npint),         # dims
       cint,                                        # num_dims
       cint,                                        # ttype (tensor type)
       np.ctypeslib.ndpointer(dtype=npint),      # tdim_dims
       cint,                                        # num_tdims
                                    ]

lib.c_tensor_free.argtypes = [ctypes.c_void_p]      #handle
lib.c_tensor_zero.argtypes = [ctypes.c_void_p]      #handle   
lib.c_tensor_rand.argtypes = [ctypes.c_void_p]      #handle
                        
lib.c_tensor_add.argtypes = [ctypes.c_void_p,       #handle1
                             ctypes.c_double,       #b
                             ctypes.c_void_p,       #handle2
                           ]
lib.c_tensor_norm.argtypes = [ctypes.c_void_p]
lib.c_tensor_norm.restype = ctypes.c_double

lib.c_tensor_contract.argtypes = [
      ctypes.c_void_p,                              #handle_C
      ctypes.c_size_t,                              #The length argument
      ctypes.c_char_p,                              #The contraction string
      ctypes.c_void_p,                              #handle_A
      ctypes.c_void_p,                              #handle_B
                                  ]

################## SLAVE DEBUGGING #####################
lib.c_slave_listener_loop.argtypes = []
lib.c_master_send_exit_signal.argtypes = []


#---Timing Data Storage --
timing_data = {}
# In mpipyScaTeLib.py, after the argtype definitions

# --- Main parallel logic ---
rank = mpi_int()
size = mpi_int()


BYTES_USED = 0
JOB_TENSOR_SYNC = 3
TERMINATE_SIGNAL = -1
#
BYTES_USED = ctypes.c_long(0)
JOB_TENSOR_SYNC = cint(3)
init_start_time = MPI.Wtime()
# All processes call the initializer with the same communicator
lib.c_initialize_mpi(ctypes.byref(rank), ctypes.byref(size), ctypes.byref(JOB_TENSOR_SYNC))

init_end_time = MPI.Wtime()
timing_data['library_initialization_time'] = init_end_time - init_start_time

py_rank = rank.value
py_size = size.value
print("I am py_size:", py_size)


if py_rank == 0:
    print(f"ScaTeLib initialized across {py_size} MPI processes.")
    
    # --- Problem Definition (Modify for Strong vs. Weak Scaling) ---
    # For weak scaling, you would scale this base dimension
    scale = 1
    base_dim = 140 * scale
    print('I am base_dim type: ', type(base_dim))
    
    # Example for weak scaling:
    # scaled_dim = base_dim * size
    # dims_x = np.array([scaled_dim, 144, 124, 180], dtype=np.int32)
    

# Define tensor dimensions
    dims_x = np.array([base_dim, 144, 124, 180], dtype=npint)#, order='F')
    dims_y = np.array([180, base_dim, 144], dtype=npint)#, order='F')
    dims_z = np.array([base_dim, 124, base_dim], dtype=npint)#, order='F')

    print('I am dims_x: ', dims_x, 'and type: ', type(dims_x))
    print('I am length of dims_x: ', len(dims_x), 'and type: ', type(len(dims_x)))

    tdims_x = np.array([12, 14, 8, 20], dtype=npint)#, order='F')
    tdims_y = np.array([20, 12, 14], dtype=npint)#, order='F')
    tdims_z = np.array([12, 8, 12], dtype=npint)#, order='F')

    print('I am dims_x: ', dims_x, 'and type: ', type(dims_x))
    print('I am length of dims_x: ', len(dims_x), 'and type: ', type(len(dims_x)))

    timing_data['problem_size_dims_x'] = [int(el) for el in dims_x]
    # dims_x = np.array([30, 50], dtype=np.int32)#, order='F')
    # dims_y = np.array([50, 40], dtype=np.int32)#, order='F')
    # dims_z = np.array([30, 40], dtype=np.int32)#, order='F')

# Get handles for tensor objects in every process
    x = ctypes.c_void_p()
    y = ctypes.c_void_p()
    z = ctypes.c_void_p()
    lib.get_tensor_handle(ctypes.byref(x))
    lib.get_tensor_handle(ctypes.byref(y))
    lib.get_tensor_handle(ctypes.byref(z))

    label_A = b"TensorA"
    label_B = b"TensorB"
    label_C = b"TensorC"

# All processes initialize their tensors.
# If these were distributed tensors, ScaTeLib would handle the distribution.
    print("Initializing Master/Slave Tensors!")
    tensor_init_start = MPI.Wtime()
    lib.c_tensor_minit(x,dims_x, len(dims_x), TT_TiledDistributedTensor, tdims_x, len(tdims_x), label_A, len(label_A))
    lib.c_tensor_minit(y,dims_y, len(dims_y), TT_TiledDistributedTensor, tdims_y, len(tdims_y), label_B, len(label_B))
    lib.c_tensor_minit(z,dims_z, len(dims_z), TT_TiledDistributedTensor, tdims_z, len(tdims_z), label_C, len(label_C))
    tensor_init_end = MPI.Wtime()
    print("Initialization Complete!")
    timing_data['tensor_creation_time'] = tensor_init_end - tensor_init_start
    
    # lib.c_mpi_barrier()
# All processes populate their tensors with random data.
# Note: With MPI, each process has its own random seed by default,
# so the tensors will be identical across processes (as if replicated).
    print("Randomized elements for tensors")
    rand_start = MPI.Wtime()
    lib.c_tensor_rand(x)
    lib.c_tensor_rand(y)
    rand_end = MPI.Wtime()
    print("Element inputs complete")
    timing_data['data_randomization_time'] = rand_end - rand_start

# Perform the contraction in parallel.
# Every process calls this function. ScaTeLib's internals will
# use MPI to perform the operation efficiently.
    # contract_string = "C(ij) = A(ik) * B(kj)"
    contract_string = "C(mki) = A(ijkl) * B(lmj)"
    b_contract_string = contract_string.encode('utf-8')
    print("Starting Contraction")
    contraction_start_time = MPI.Wtime()
    lib.c_tensor_contract(z, len(b_contract_string), b_contract_string, x, y)
    contraction_end_time = MPI.Wtime()
    print("Tensor_contract complete")
    timing_data['contraction_time'] = contraction_end_time - contraction_start_time
# The result of the contraction is now in tensor z on all processes.
# Let's have only the master process (rank 0) print the result.
    print("Tensor contraction completed in parallel.")
    norm_x = lib.c_tensor_norm(x)
    norm_y = lib.c_tensor_norm(y)
    norm_z = lib.c_tensor_norm(z)
    print(f"Norm of A: {norm_x:.4f}")
    print(f"Norm of B: {norm_y:.4f}")
    print(f"Norm of C = A * B: {norm_z:.4f}")

# You must free aall the tensors before finalizing
# --- ROBUST CLEANUP LOGIC ---
    print("\nMaster: Freeing tensors in parallel...")
    lib.c_tensor_free(x)
    lib.c_tensor_free(y)
    lib.c_tensor_free(z)
    print("Master: All tasks complete.")
    print("Master: Sending exit signal to slaves...")
    lib.c_master_send_exit_signal()

else:
    # --- SLAVE CODE (runs on all other ranks) ---
    print(f"Slave rank {py_rank}: Entering listener loop...")
    lib.c_slave_listener_loop()
    print(f"Slave rank {py_rank}: Listener loop finished.")

lib.c_mpi_barrier()
# comm.Barrier()

if py_size > 1:
    # Only finalize the library in a true parallel run
    lib.c_tensor_finalize()
    if py_rank == 0:
        print("ScaTeLib finalized successfully.")

# lib.c_mpi_finalize()
if py_rank == 0:
    print("\n" + "="*50)
    print("--- SCALABILITY TEST RESULTS ---")
    print(f"Timestamp: {time.ctime()}")
    print(f"Number of MPI Ranks: {py_size}")
    print(f"Problem Size (dims_x): {timing_data.get('problem_size_dims_x', 'N/A')}")
    print("\n--- TIMING DATA (seconds) ---")
    
    # Prepare data for CSV output
    csv_header = "num_ranks," + ",".join(timing_data.keys())
    csv_data = f"{py_size}," + ",".join(map(str, timing_data.values()))

    for key, value in timing_data.items():
        if "time" in key:
            print(f"{key:<30}: {value:.6f}")
            
    print("="*50 + "\n")

    # Append results to a CSV file for easy analysis and plotting
    output_filename = os.getenv('OUTPUT_CSV_PATH', 'scalability_results.csv')#"scalability_results.csv"
    try:
        with open(output_filename, 'a') as f:
            # Write header only if the file is new/empty
            if f.tell() == 0:
                f.write(csv_header + "\n")
            f.write(csv_data + "\n")
        print(f"Results appended to {output_filename}")
    except IOError as e:
        print(f"Error writing to file: {e}")
    print("Exiting.")




