bname=`basename "$0"`
##########

source /opt/openmpi-1.8.5-gnu-4.8/source.bash

wrk=/home/pett/cdash_testing
lib=tensor_lib
cd $wrk
git clone git@gitlab.com:pett/tensor_lib.git $lib
cd $lib
./setup.py --fc=mpif90 --omp --int64 --coverage --cmake-options="-DBUILDNAME=$bname"
cd build
ctest -D Nightly
cd $wrk
rm -rf $lib
