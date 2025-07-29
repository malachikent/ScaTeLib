import ctypes
import numpy as np
import time
import multiprocessing
#export PYTHONFAULTHANDLER=1

# Ensure this is an accurate build directory
lib = ctypes.CDLL("/ccs/home/kentm/scatelib/ScaTeLib/build_int64/src/libScaTeLib.so")

lib.get_library_config.argtypes = []
lib.get_library_config.restype = ctypes.c_int

c_int_type = lib.get_library_config()
print(c_int_type)

if c_int_type in [2,3,6,7]:
    npint = np.int64
    cint = ctypes.c_longlong
else:
    npint = np.int32
    cint = ctypes.c_int

lib.get_tensor_handle.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
lib.release_tensor_handle.argtypes = [ctypes.c_void_p]
lib.c_tensor_initialize.argtypes = []                         # Explicitly no arguments

lib.c_tensor_init.argtypes = [ctypes.c_void_p,                #handle
                              # ctypes.POINTER(ctypes.c_int),   #dims
                              np.ctypeslib.ndpointer(dtype=npint), #dims(numpy alternative)
                              cint                    #num_dims
                            ]

lib.c_tensor_zero.argtypes = [ctypes.c_void_p]                #handle   
lib.c_tensor_rand.argtypes = [ctypes.c_void_p]                #handle
                        
lib.c_tensor_add.argtypes = [ctypes.c_void_p,                 #handle1
                             ctypes.c_double,                 #b
                             ctypes.c_void_p,                 #handle2
                           ]
lib.c_tensor_norm.argtypes = [ctypes.c_void_p]
lib.c_tensor_norm.restype = ctypes.c_double

lib.c_tensor_ddot.argtypes = [ctypes.c_void_p,
                              ctypes.c_void_p,
                              ]
lib.c_tensor_ddot.restype = ctypes.c_double

lib.c_tensor_contract.argtypes = [ctypes.c_void_p,            #handle_C
                                  ctypes.c_size_t,            #The length argument
                                  ctypes.c_char_p,            #The contraction string
                                  ctypes.c_void_p,            #handle_A
                                  ctypes.c_void_p,            #handle_B
                                  ]

# Add the prototype for the new function
lib.c_tensor_from_numpy.argtypes = [
    ctypes.c_void_p,                                        # handle
    np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS"), # numpy_array
    cint,                                           # num_dims
    ctypes.POINTER(cint),
    # np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")  # dims
]

x = ctypes.c_void_p()
y = ctypes.c_void_p()
z = ctypes.c_void_p()

timing_data = {}

base_dim = 140*5

dims_x = np.array([base_dim, 144, 124, 180], dtype=npint)#, order='F')
dims_y = np.array([180, base_dim, 144], dtype=npint)#, order='F')
dims_z = np.array([base_dim, 124, base_dim], dtype=npint)#, order='F')

b = 1.0

timing_data['problem_size_dims_x'] = [int(el) for el in dims_x]



# grabs a C type memory handle for your tensor
lib.get_tensor_handle(ctypes.byref(x))
lib.get_tensor_handle(ctypes.byref(y))
lib.get_tensor_handle(ctypes.byref(z))

# Initializes ScaTeLib in memory
init_start_time = time.time()
lib.c_tensor_initialize()
init_end_time = time.time()

timing_data['library_initialization_time'] = init_end_time - init_start_time

# Takes C type memory handle and initializes tensors in ScaTeLib
tensor_init_start = time.time()
lib.c_tensor_init(x,dims_x,len(dims_x))
lib.c_tensor_init(y,dims_y,len(dims_y))
lib.c_tensor_init(z,dims_z,len(dims_z))
tensor_init_end = time.time()

timing_data['tensor_creation_time'] = tensor_init_end - tensor_init_start

print('About to add random values')
rand_start = time.time()
lib.c_tensor_rand(x)
# print('should have random values now')
# normx = lib.c_tensor_norm(x)
# print("This is x's norm: ", normx)
# print('Now adding random to y')
lib.c_tensor_rand(y)
rand_end = time.time()
print('should have random values now')

timing_data['data_randomization_time'] = rand_end - rand_start

# normy = lib.c_tensor_norm(y)
# print("This is y's norm: ", normy)
#
# # Performs Dot product on Matrices with same number of elements (i.e. identical dimensions)
#
# dot = lib.c_tensor_ddot(x,x)
# print("This is the norm of Dot Product of x and y: ", dot)
#
# Perfoms Tensor addition and returns it as the first tensors handle
# X = X + b*Y
# print("Attempting tensor_add with x and y")
# lib.c_tensor_add(x,b,y)
# print("Add completed")
# sum_norm = lib.c_tensor_norm(x)
# print("THis is the norm of the sum of x and y: ", sum_norm)

# Performs tensor contraction based on symbolic string input
print("Initializing contract arguments")
# contract_string = "C(ij) = A(ik) * B(kj)"
contract_string = "C(mki) = A(ijkl) * B(lmj)"
b_contract_string = contract_string.encode('utf-8')
string_len = len(b_contract_string)
print(f"Attempting tensor_contract with x and y on ",{contract_string},"...")
contraction_start_time = time.time()
lib.c_tensor_contract(z,string_len,b_contract_string,x,y)
contraction_end_time = time.time()
print("Contract Finished")
normz = lib.c_tensor_norm(z)
print("Norm z from contract: ", normz)

timing_data['contraction_time'] = contraction_end_time - contraction_start_time

num_cores = multiprocessing.cpu_count()


print("--- SCALABILITY TEST RESULTS ---")
print(f"Timestamp: {time.ctime()}")
print(f"Number of cores: {num_cores}")
print(f"Problem Size (dims_x): {timing_data.get('problem_size_dims_x', 'N/A')}")
print("\n--- TIMING DATA (seconds) ---")

# Prepare data for CSV output
csv_header = "num_cores," + ",".join(timing_data.keys())
csv_data = f"{num_cores}," + ",".join(map(str, timing_data.values()))

for key, value in timing_data.items():
    if "time" in key:
        print(f"{key:<30}: {value:.6f}")
        
print("="*50 + "\n")

# Append results to a CSV file for easy analysis and plotting
output_filename = "serial_results.csv"
try:
    with open(output_filename, 'a') as f:
        # Write header only if the file is new/empty
        if f.tell() == 0:
            f.write(csv_header + "\n")
        f.write(csv_data + "\n")
    print(f"Results appended to {output_filename}")
except IOError as e:
    print(f"Error writing to file: {e}")

################## Numerical/Analytical Accuracy Testing ####################
#
# x = ctypes.c_void_p()
# n = 10
# np_dims = np.array([n], dtype=np.int32)
# # x_array = np.arange(1, n+1, dtype=np.float64)
# x_array = np.arange(1, np.prod(np_dims)+1, dtype=np.float64).reshape(np_dims)
# print('I am len of x_array: ', len(x_array))
# dims_for_init = (ctypes.c_int * len(np_dims))(*np_dims)
# print(dims_for_init)
# print(x_array.shape)
# x_array = np.sqrt(x_array)
# print(x_array)
# f_array = np.asfortranarray(x_array)
# print(f_array)
# print(type(f_array))
#
# numerical_dotprod = np.dot(x_array,x_array)
# print('Numerical dot product: %20.14f' % (numerical_dotprod))
#
# analytical_dotprod = ( (n+1)*n) / 2.0
# print('Analytical dot product: %20.14f' % (analytical_dotprod))
# #
# lib.get_tensor_handle(ctypes.byref(x))
# #
# lib.c_tensor_initialize()
# #
# # #lib.c_tensor_init(x,dims_x,len(dims_x))
# print("\nInitializing tensor")
# lib.c_tensor_init(x,dims_for_init,len(np_dims))
#
# print(x_array)
# print("\nCopying data from NumPy array to ScaTeLib tensor...")
# lib.c_tensor_from_numpy(x, f_array, 1, dims_for_init)
# print("Copy complete.")
# print(x_array)
# scatelib_dotprod = lib.c_tensor_ddot(x,x)
# print("\nScaTeLib numerical dot product: %20.14f" % scatelib_dotprod)
#
# numerical_norm = np.linalg.norm(x_array)
# analytical_norm = np.sqrt( ( (n+1)*n) / 2.0 )
# print('\nNumerical  norm: %20.14f' % (numerical_norm))
# print('Analytical norm: %20.14f' % (analytical_norm))
#
# normx = lib.c_tensor_norm(x)
# print("ScaTeLib numerical norm: %20.14f" % normx)