bname=`basename "$0"`
##########
wrk=/home/pett/cdash_testing
lib=tensor_lib
cd $wrk
git clone git@gitlab.com:pett/tensor_lib.git $lib
cd $lib
./setup.py --fc=gfortran --type=debug --coverage --cmake-options="-DBUILDNAME=$bname"
cd build
ctest -D Nightly
cd $wrk
rm -rf $lib
