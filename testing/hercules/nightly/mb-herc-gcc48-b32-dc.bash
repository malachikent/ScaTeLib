bname=$(basename "$0")
bname=${bname/.bash/}
##########
wrk=$1
lib=tensor_lib_$bname
#
if [ ! -d $wrk/$lib ]
then
   cd $wrk
   git clone git@gitlab.com:pett/tensor_lib.git $lib
fi
#
cd $wrk/$lib
#
if [ ! -d $wrk/$lib/$bname ]   
then
   ./setup.py --fc=gfortran --type=debug --coverage --cmake-options="-DBUILDNAME=$bname" $bname
fi
#
cd $bname
#
ctest -D Nightly
