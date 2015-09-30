bname=`basename "$0"`
##########

source /opt/mpich-3.1.4-gnu-4.8/source.bash

wrk=/home/pett/cdash_testing
lib=tensor_lib_${bname/.bash/}

if [ ! -d $wrk/$lib ]
then
   cd $wrk
   git clone git@gitlab.com:pett/tensor_lib.git $lib
fi

cd $wrk/$lib
if [ ! -d $wrk/$lib/$bname ]   
then
   ./setup.py --fc=mpif90 --omp --cmake-options="-DBUILDNAME=$bname" $bname
fi
cd $bname
ctest -D Continuous
