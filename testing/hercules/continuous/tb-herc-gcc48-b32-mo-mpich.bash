bname=$(basename "$0")
bname=${bname/.bash/}
##########

source /opt/mpich-3.1.4-gnu-4.8/source.bash

wrk=$1
lib=tensor_lib_$bname

if [ ! -d $wrk/$lib ]
then
   cd $wrk
   git clone git@gitlab.com:pett/tensor_lib.git $lib
fi

cd $wrk/$lib
git checkout tensor_class
if [ ! -d $wrk/$lib/$bname ]   
then
   ./setup.py --fc=mpif90 --omp --mpi --type=debug --cmake-options="-DBUILDNAME=$bname" $bname
fi
cd $bname
ctest -D Continuous
