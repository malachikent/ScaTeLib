Overview:
---------
This project provides a flexible implementation of a tensor type in the fortran language.
The two main types of tensors currently implemented are dense tensors and parallel distributed
tensors and BLAS-1 like operations for the as well as tensor contractions for both tensor types.

Installation:
-------------
The current installation procedure uses the src/CMakeLists.txt. Building without MPI
FC=gfortran cmake <path/to/src>
Building with MPI
FC=mpif90 cmake <path/to/src> -DENABLE\_MPI=1
ctest is not yet implemented however once compiled the individual tests (z=1,2,3) can be run (on y nodes)
with (mpirun -n y) ./TENSOR\_LIB.x z

Documentation:
--------------
no current documentation available


Developers:
------------
Patrick Ettenhuber (pettenhuber@gmail.com)\\
Dmitry Liakh       (quant4me@gmail.com)

other contributions:\\
Radovan Bast\\
Thomas Kjaergaard\\
Janus Juul Eriksen\\
