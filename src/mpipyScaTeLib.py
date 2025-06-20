import ctypes
import numpy as np
from mpi4py import MPI
#export PYTHONFAULTHANDLER=1

# --- MPI Setup ---
# This gets the global communicator
comm = MPI.COMM_WORLD
# This gets the rank (ID) of the current process
rank = comm.Get_rank()
# This gets the total number of processes
size = comm.Get_size()

# --- Load the Shared Library ---
lib = ctypes.CDLL("/ccs/home/kentm/scatelib/ScaTeLib/py_build_mpi/src/libScaTeLib.so")

lib.get_tensor_handle.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
lib.release_tensor_handle.argtypes = [ctypes.c_void_p]
lib.c_tensor_initialize.argtypes = [ctypes.c_int]             # comm
lib.c_tensor_finalize.argtypes = []                           # Explicitly no arguments

lib.c_tensor_init.argtypes = [ctypes.c_void_p,                #handle
                              ctypes.POINTER(ctypes.c_int),   #dims
                              ctypes.c_int                    #num_dims
                            ]
lib.c_tensor_allinit.argtypes = [ctypes.c_void_p,             #handle
                                 np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"), # This tells ctypes to accept a NumPy array
                                 #ctypes.POINTER(ctypes.c_int),#dims
                                 ctypes.c_int                 #num_dims
                            ]
lib.c_tensor_free.argtypes = [ctypes.c_void_p]                #handle
lib.c_tensor_zero.argtypes = [ctypes.c_void_p]                #handle   
lib.c_tensor_rand.argtypes = [ctypes.c_void_p]                #handle
                        
lib.c_tensor_add.argtypes = [ctypes.c_void_p,                 #handle1
                             ctypes.c_double,                 #b
                             ctypes.c_void_p,                 #handle2
                           ]
lib.c_tensor_norm.argtypes = [ctypes.c_void_p]
lib.c_tensor_norm.restype = ctypes.c_double

lib.c_tensor_contract.argtypes = [ctypes.c_void_p,            #handle_C
                                  ctypes.c_size_t,            #The length argument
                                  ctypes.c_char_p,            #The contraction string
                                  ctypes.c_void_p,            #handle_A
                                  ctypes.c_void_p,            #handle_B
                                  ]

# --- Main parallel logic ---

# Get the integer handle for the communicator
# This is the key step to pass the communicator to Fortran
comm_fortran = comm.py2f()

# All processes call the initializer with the same communicator
lib.c_tensor_initialize(comm_fortran)

if rank == 0:
    print(f"ScaTeLib initialized across {size} MPI processes.")

# Define tensor dimensions
dims_x = np.array([30, 50], dtype=np.int32)#, order='F')
dims_y = np.array([50, 40], dtype=np.int32)#, order='F')
dims_z = np.array([30, 40], dtype=np.int32)#, order='F')

# Get handles for tensor objects in every process
x = ctypes.c_void_p()
y = ctypes.c_void_p()
z = ctypes.c_void_p()
lib.get_tensor_handle(ctypes.byref(x))
lib.get_tensor_handle(ctypes.byref(y))
lib.get_tensor_handle(ctypes.byref(z))

# All processes initialize their tensors.
# If these were distributed tensors, ScaTeLib would handle the distribution.
lib.c_tensor_allinit(x, dims_x, len(dims_x))
lib.c_tensor_allinit(y, dims_y, len(dims_y))
lib.c_tensor_allinit(z, dims_z, len(dims_z))

# All processes populate their tensors with random data.
# Note: With MPI, each process has its own random seed by default,
# so the tensors will be identical across processes (as if replicated).
lib.c_tensor_rand(x)
lib.c_tensor_rand(y)

# Perform the contraction in parallel.
# Every process calls this function. ScaTeLib's internals will
# use MPI to perform the operation efficiently.
contract_string = "C(ij) = A(ik) * B(kj)"
b_contract_string = contract_string.encode('utf-8')

lib.c_tensor_contract(z, len(b_contract_string), b_contract_string, x, y)

# The result of the contraction is now in tensor z on all processes.
# Let's have only the master process (rank 0) print the result.
if rank == 0:
    print("Tensor contraction completed in parallel.")
    norm_x = lib.c_tensor_norm(x)
    norm_y = lib.c_tensor_norm(y)
    norm_z = lib.c_tensor_norm(z)
    print(f"Norm of A: {norm_x:.4f}")
    print(f"Norm of B: {norm_y:.4f}")
    print(f"Norm of C = A * B: {norm_z:.4f}")

# You must free aall the tensors before finalizing
# comm.Barrier()
#
# if rank == 0:
#     lib.c_tensor_free(x)
#     lib.c_tenosr_free(y)
#     lib.c_tensor_free(z)
#
#
#     print("Freed tensors x, y, and z.")
#
# comm.Barrier()
# # All processes must call the finalizer
# lib.c_tensor_finalize()
#
if rank == 0:
    # print("ScaTeLib finalized.")
    print("\nProgram finished. Bypassing ScaTeLib cleanup to avoid MPI errors")



########################## original Testing ##############################
# x = ctypes.c_void_p()
# y = ctypes.c_void_p()
# z = ctypes.c_void_p()
#
# # --- This is how you define and pass the dims array ---
# dims_list = [140, 144, 124, 180]
# num_dims = len(dims_list)
# dims_array = (ctypes.c_int * num_dims)(*dims_list) # C-style array
#
# dims_x = [30,50]
# dims_y = [50,40]
# dims_z = [30,40]
#
# num_dimsx = len(dims_x)
# num_dimsy = len(dims_y)
# num_dimsz = len(dims_z)
#
# dims_xarray = (ctypes.c_int * num_dimsx)(*dims_x)
# dims_yarray = (ctypes.c_int * num_dimsy)(*dims_y)
# dims_zarray = (ctypes.c_int * num_dimsz)(*dims_z)
#
# b = 1.0
#
# lib.get_tensor_handle(ctypes.byref(x))
# #lib.release_tensor_handle(ctypes.byref(x))
#
# print(type(x))
#
# lib.get_tensor_handle(ctypes.byref(y))
# #lib.release_tensor_handle(y)
#
# print(type(y))
#
# lib.get_tensor_handle(ctypes.byref(z))
# #lib.release_tensor_handle(z)
#
# lib.c_tensor_initialize()
# #lib.release_tensor_handle(x)
# print(type(ctypes.byref(x)))
#
# lib.c_tensor_init(x,dims_xarray,num_dimsx)
# lib.c_tensor_init(y,dims_yarray,num_dimsy)
# lib.c_tensor_init(z,dims_zarray,num_dimsz)
# print(type(x))
#
# print('About to add random values')
# lib.c_tensor_rand(x)
# print('should have random values now')
# print(type(x))
# normx = lib.c_tensor_norm(x)
# print("This is x's norm: ", normx)
# #numpy_array = np.ctypeslib.as_array(buffer1)
# print('Now adding random to y')
# lib.c_tensor_rand(y)
# normy = lib.c_tensor_norm(y)
# print("This is y's norm: ", normy)
#
# #print(type(y))
# #print(type(b))
# # print("Attempting tensor_add with x and y")
# # lib.c_tensor_add(x,b,y)
# # print("Add completed")
# # sum_norm = lib.c_tensor_norm(x)
# # print("THis is the norm of the sum of x and y: ", sum_norm)
# print("Initializing contract arguments")
# contract_string = "C(ij) = A(ik) * B(kj)"
# b_contract_string = contract_string.encode('utf-8')
# string_len = len(b_contract_string)
#
# print(f"Attempting tensor_contract with x and y on ",{contract_string},"...")
#
# lib.c_tensor_contract(z,string_len,b_contract_string,x,y)
#
# print("Contract Finished")
#
# normz = lib.c_tensor_norm(z)
#
# print("Norm z from contract: ", normz)

