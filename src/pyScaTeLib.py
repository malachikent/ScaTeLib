import ctypes
import numpy as np
#export PYTHONFAULTHANDLER=1

lib = ctypes.CDLL("/ccs/home/kentm/scatelib/ScaTeLib/py_build/src/libScaTeLib.so")

lib.get_tensor_handle.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
lib.release_tensor_handle.argtypes = [ctypes.c_void_p]
lib.c_tensor_initialize.argtypes = []                         # Explicitly no arguments

lib.c_tensor_init.argtypes = [ctypes.c_void_p,                #handle
                              ctypes.POINTER(ctypes.c_int),   #dims
                              # np.ctypeslib.ndpointer(dtype=np.int32), #dims(numpy alternative)
                              ctypes.c_int                    #num_dims
                            ]
lib.c_tensor_ainit.argtypes = [
        ctypes.c_void_p,                                      #handle
        #ctypes.POINTER(ctypes.c_int),                        #dims
        np.ctypeslib.ndpointer(dtype=np.int32),               #dims(numpy alternative)
        ctypes.c_int                                          #num_dims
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
    ctypes.c_int,                                           # num_dims
    ctypes.POINTER(ctypes.c_int),
    # np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")  # dims
]

# x = ctypes.c_void_p()
# y = ctypes.c_void_p()
# z = ctypes.c_void_p()

# --- This is how you define and pass the dims array ---
# dims_x = [30,50]
# dims_y = [30,50]
# dims_z = [30,40]
#
# num_dimsx = len(dims_x)
# num_dimsy = len(dims_y)
# num_dimsz = len(dims_z)
#
# dims_xarray = (ctypes.c_int * num_dimsx)(*dims_x) #C style array |
# dims_yarray = (ctypes.c_int * num_dimsy)(*dims_y) #              V
# dims_zarray = (ctypes.c_int * num_dimsz)(*dims_z)

# b = 1.0

# grabs a C type memory handle for your tensor
# lib.get_tensor_handle(ctypes.byref(x))
# lib.get_tensor_handle(ctypes.byref(y))
# lib.get_tensor_handle(ctypes.byref(z))
    
# Initializes ScaTeLib in memory
# lib.c_tensor_initialize()

# Takes C type memory handle and initializes tensors in ScaTeLib
# lib.c_tensor_init(x,dims_xarray,num_dimsx)
# lib.c_tensor_init(y,dims_yarray,num_dimsy)
# lib.c_tensor_init(z,dims_zarray,num_dimsz)

# print('About to add random values to x')
# lib.c_tensor_rand(x)
# print('should have random values now')
# normx = lib.c_tensor_norm(x)
# print("This is x's norm: ", normx)
# print('Now adding random to y')
# lib.c_tensor_rand(y)
# normy = lib.c_tensor_norm(y)
# print("This is y's norm: ", normy)

# Performs Dot product on Matrices with same number of elements (i.e. identical dimensions)

# dot = lib.c_tensor_ddot(x,x)
# print("This is the norm of Dot Product of x and y: ", dot)

# Perfoms Tensor addition and returns it as the first tensors handle
# X = X + b*Y
# print("Attempting tensor_add with x and y")
# lib.c_tensor_add(x,b,y)
# print("Add completed")
# sum_norm = lib.c_tensor_norm(x)
# print("THis is the norm of the sum of x and y: ", sum_norm)

# Performs tensor contraction based on symbolic string input
# print("Initializing contract arguments")
# contract_string = "C(ij) = A(ik) * B(kj)"
# b_contract_string = contract_string.encode('utf-8')
# string_len = len(b_contract_string)
# print(f"Attempting tensor_contract with x and y on ",{contract_string},"...")
# lib.c_tensor_contract(z,string_len,b_contract_string,x,y)
# print("Contract Finished")
# normz = lib.c_tensor_norm(z)
# print("Norm z from contract: ", normz)


################## Numerical/Analytical Accuracy Testing ####################

x = ctypes.c_void_p()
n = 10
np_dims = np.array([n], dtype=np.int32)
# x_array = np.arange(1, n+1, dtype=np.float64)
x_array = np.arange(1, np.prod(np_dims)+1, dtype=np.float64).reshape(np_dims)
print('I am len of x_array: ', len(x_array))
dims_for_init = (ctypes.c_int * len(np_dims))(*np_dims)
print(dims_for_init)
print(x_array.shape)
x_array = np.sqrt(x_array)
print(x_array)
f_array = np.asfortranarray(x_array)
print(f_array)
print(type(f_array))

numerical_dotprod = np.dot(x_array,x_array)
print('Numerical dot product: %20.14f' % (numerical_dotprod))

analytical_dotprod = ( (n+1)*n) / 2.0
print('Analytical dot product: %20.14f' % (analytical_dotprod))
#
lib.get_tensor_handle(ctypes.byref(x))
#
lib.c_tensor_initialize()
#
# #lib.c_tensor_init(x,dims_x,len(dims_x))
print("\nInitializing tensor")
lib.c_tensor_init(x,dims_for_init,len(np_dims))

print(x_array)
print("\nCopying data from NumPy array to ScaTeLib tensor...")
lib.c_tensor_from_numpy(x, f_array, 1, dims_for_init)
print("Copy complete.")
print(x_array)
scatelib_dotprod = lib.c_tensor_ddot(x,x)
print("\nScaTeLib numerical dot product: %20.14f" % scatelib_dotprod)

numerical_norm = np.linalg.norm(x_array)
analytical_norm = np.sqrt( ( (n+1)*n) / 2.0 )
print('\nNumerical  norm: %20.14f' % (numerical_norm))
print('Analytical norm: %20.14f' % (analytical_norm))

normx = lib.c_tensor_norm(x)
print("ScaTeLib numerical norm: %20.14f" % normx)