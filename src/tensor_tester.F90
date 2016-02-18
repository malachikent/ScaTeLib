! This file contains all the routines required for testing the tensor 
! interface and the underlying routines
! Patrick Ettenhuber

module tensor_tester_module
#ifdef VAR_MPI
#ifdef USE_MPI_MOD_F08
  use mpi_f08
#elif defined(USE_MPI_MOD_F90)
  use mpi
#else
  include 'mpif.h'
#endif
#endif

  !use tensor_type_def_module
  use tensor_error_handler
  use tensor_pdm_operations_advanced_module
  use tensor_get_tile_module
  use tensor_put_tile_module
  use tensor_acc_tile_module
  use tensor_workingtype_module

  !use tensor_basic_module, only: memory_allocate_tensor_dense
  !use tensor_pdm_basic_module, only: get_residence_of_tile
  use reorder_tester_module
#ifdef VAR_MPI
  use tensor_mpi_interface_module, only: tensor_mpi_bcast, tensor_mpi_barrier, &
     &tensor_mpi_sendrecv, tensor_mpi_allreduce, tensor_get_rank_for_comm, &
     &tensor_get_size_for_comm
#endif
  use tensor_mpi_operations_module, only: tensor_get_rank, tensor_get_size
  use tensor_interface_module


  !LIST OF TEST JOBS
!  integer, parameter :: TESTJOB_OVERALL_STRUCT = 1
  integer, parameter :: TESTJOB_EXAMPLE        = 2
  integer, parameter :: TESTJOB_REORDERINGS    = 3
#ifdef VAR_TENSOR_CLASS
  integer, parameter :: TESTJOB_NEWTYPES       = 4
  integer, parameter :: TESTJOB_DDOT           = 5
  integer, parameter :: TESTJOB_DDOT_MASTER    = 6
  integer, parameter :: TESTJOB_ADD            = 7
  integer, parameter :: TESTJOB_ADD_MASTER     = 8
  integer, parameter :: TESTJOB_HMUL           = 9
  integer, parameter :: TESTJOB_HMUL_MASTER    = 10
#endif
  integer, parameter :: TESTJOB_READ_WRITE     = 11

  integer, parameter :: MAINTENANCE_JOB_INIT   = 51
  integer, parameter :: MAINTENANCE_JOB_FREE   = 52
  integer, parameter :: MAINTENANCE_JOB_SLAVE  = 53
  integer, parameter :: MAINTENANCE_JOB_TENS   = 54
  integer, parameter :: MAINTENANCE_JOB_VOID   = 55

  integer, parameter :: TESTJOB_QUIT           = 125

  integer(kind=tensor_long_int) :: mem_use

#ifdef VAR_MPI
#ifdef VAR_INT64
  integer(kind=tensor_mpi_kind), parameter :: TMPII = MPI_INTEGER8
#else
  integer(kind=tensor_mpi_kind), parameter :: TMPII = MPI_INTEGER
#endif
#endif

  contains
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!   ARRAY TESTCASES !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


  !> \brief Test the array structure 
  !> \author Patrick Ettenhuber
  !> \date September 2012
!  function test_tensor_struct(fu_out) result(success)
!    implicit none
!
!    logical :: success
!
!    integer, intent(in) :: fu_out
!
!    type(tensor) :: test1,test2,test3
!    real(tensor_dp),pointer :: dummy1(:),tileget(:),dummy2(:)
!    real(tensor_dp),pointer :: tileget2(:),buf1(:), buf2(:), buf3(:)
!    real(tensor_dp) :: normher,ref,ref2,ref3
!    integer(kind=tensor_long_int) :: testint
!    logical :: master
!    integer :: no,nv,nb,na,i,j,succ,to_get_from,ti,midx(4),output
!    integer(kind=tensor_mpi_kind) :: sender, recver, nnod, rnk, me, dpos,didx,dwidx
!    character(len=7) :: teststatus
!    character(tensor_MSG_LEN) :: msg
!    integer,pointer :: ord(:)
!    !type(tile) :: test
!    type(tensor) :: tens
!    integer(kind=tensor_mpi_kind), parameter :: root = 0
!
!    call  tensor_get_rank(me)
!    call  tensor_get_size(nnod)
!    master = (me==root)
!#ifdef VAR_MPI
!    if(nnod < 3) print*,"WARNING(test_tensor_struct): not enough MPI processes to test1 all features"
!
!    output = fu_out
!#endif
!    nb =  21
!    nv =  18
!    no =  12
!    na =  7
!   
!    success = .true.
!
!#ifdef VAR_MPI
!    if(master)then
!       !print *,"TILE SIZE!",sizeof(test)
!       !print *,"Tens SIZE!",sizeof(tens)
!
!      !call tensor_print_mem_info(output,.true.,.false.,succ)
!
!      write(output,*)"TESTING PDM TT_TILED ARRAY ALLOCATIONS"
!      write(output,'(" Using",f8.3," GB of mem for the testarray")')&
!      &(nv*no*(nv+nb)*8.0E0_tensor_dp)/(1024.E0_tensor_dp*1024.E0_tensor_dp*1024.E0_tensor_dp)
!      testint=2
!
!      call tensor_alloc_mem(dummy1,nb*na*nv*no)
!      call tensor_alloc_mem(dummy2,nb*na*nv*no)
!      call random_number(dummy1)
!      call print_norm(dummy1,int(nb*na*nv*no,kind=8),ref)
!      write(output,'("REFERENCE NORM:",f19.12)')ref
!     
!
!      !DIFFERENT ALLOCATION AND DEALLOCATION STEPS
!      write (output,*) ""
!      write (output,*) ""
!      write (output,*) "TESTING SIMPLE ARRAY FUNCTIONS - MASTER DIRECTED"
!      write (output,*) ""
!      write (output,*)"ALLOC-DEALLOC TESTS"
!      teststatus="SUCCESS"
!      call tensor_init(test1,[nv,na,nv,nb],4,TT_TILED_DIST,AT_MASTER_ACCESS,[nv,no-1,1,2])
!      call tensor_init(test2,[na,nb,nv,no],4,TT_TILED_DIST,AT_MASTER_ACCESS,[nv,no-1,1,2])
!      call tensor_free(test2)
!      call tensor_init(test2,[no,no+1,no-1,no+1],4,TT_TILED_DIST,AT_MASTER_ACCESS,[no,no-1,nv,nb])
!      call tensor_free(test1)
!      call tensor_free(test2)
!      call tensor_print_mem_info(output,.true.,.false.,succ)
!      if(succ/=0)teststatus=" FAILED"
!      success = success .and. (succ==0)
!      call tensor_init(test2,[nb,no,nv,no+1],4,TT_TILED_DIST,AT_MASTER_ACCESS,[nb,2,3,4])
!      write (output,'(" ALLOC-DEALLOC TESTS: ",A7)')teststatus  
!      print *,"DIFFERENT ALLOCATION AND DEALLOCATION STEPS: ",teststatus
!
!      !ALLOCATING A FULL MATRIX AND PUT IT TO DISTRIBUTED MEMORY
!      !check for errors via norm
!      write(output,*)""
!      write(output,*)""
!      print *,"conversion test 1"
!      teststatus="SUCCESS"
!      call tensor_init(test1,[nb,na,nv,no],4,TT_TILED_DIST,AT_MASTER_ACCESS,[nb,na-1,3,no/2])
!      write (output,*) "CONVERT PREVIOUS ARRAY TO PDM TT_TILED" 
!      call tensor_convert(dummy1,test1,[1,2,3,4])
!      call print_norm(test1,normher)
!      write(output,'("NORM OF PDM ARRAY  : ",f20.15)')normher
!      if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!      success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!      write (output,'("CNVRT: NORM, TEST STATUS:",f19.10," : ",A7)')normher,teststatus
!      print *,"ALLOCATING A FULL MATRIX AND PUT IT TO DISTRIBUTED MEMORY: ",normher,abs(normher-ref)/abs(ref),&
!            &abs(normher-ref),abs(ref),teststatus
!
!
!      !GET A TILE OF A PDM ARRAY
!      !calculate how many elements are in the desired tile, and allocate the
!      !respective amount of memory in a fortran array
!      print *,"conversion test 2"
!      write(output,*)""
!      write(output,*)""
!      write(output,*)"TESTING MPI_GET"
!      do ti = 1, test1%ntiles
!        call get_residence_of_tile(test1,ti,to_get_from,dpos,didx,dwidx)
!        if(to_get_from /= me .or. nnod==1)then
!         testint = ti
!         exit
!        endif 
!      enddo
!      call get_tile_dim(j,test1,testint)
!      print *,"trying to get",testint," with size", j
!      call tensor_alloc_mem(tileget,j)
!      call random_number(tileget)
!      !initiatilize with some weird number here 10 and after get compare the
!      !norms of the tile and the local fortran array
!      teststatus="SUCCESS"
!      if(nnod>1) call tensor_print_tile_norm(test1,ti,ref)
!      write(output,'("NORM OF TILE IN ARRAY   : ",f20.15)')ref
!      if(nnod>1) call print_norm(tileget,int(j,kind=8),normher)
!      write(output,'("NORM OF FORT BEFORE GET : ",f20.15)')normher
!      if(nnod>1) call tensor_get_tile(test1,int(ti,kind=tensor_standard_int),tileget,j)
!      if(nnod>1) call print_norm(tileget,int(j,kind=8),normher)
!      write(output,'("NORM OF FORT AFTER GET  : ",f20.15)')normher
!      if(nnod>1)then
!        if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!        success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!      else
!        print *,"GET A TILE OF A PDM ARRAY has been skipped"
!      endif
!      write (output,'("GET: NORM, TEST STATUS:  ",f20.15," : ",A7)')normher,teststatus
!      call tensor_free_mem(tileget)
!      print *,"GET A TILE OF A PDM ARRAY: ",normher,teststatus
!
!      write(output,*)""
!      write(output,*)""
!      write(output,*)"TESTING MPI_PUT"
!      teststatus="SUCCESS"
!      do ti = test1%ntiles,1, -1
!        call get_residence_of_tile(test1,ti,to_get_from,dpos,didx,dwidx)
!        if(to_get_from /= me .or. nnod==1)then
!         testint = ti
!         exit
!        endif 
!      enddo
!      call get_tile_dim(j,test1,testint)
!      call tensor_alloc_mem(tileget,j)
!      call random_number(tileget)
!      !initiatilize with some weird number here 10 and after get compare the
!      !norms of the tile and the local fortran array
!      if(nnod>1) call tensor_print_tile_norm(test1,ti,normher)
!      write(output,'("NORM OF TILE BEFORE PUT : ",f20.15)')normher
!      if(nnod>1) call print_norm(tileget,int(j,kind=8),ref)
!      write(output,'("NORM OF FORT TO PUT     : ",f20.15)')ref
!      if(nnod>1) call tensor_put_tile(test1,ti,tileget,j)
!      if(nnod>1) call tensor_print_tile_norm(test1,ti,normher)
!      write(output,'("NORM OF TILE AFTER PUT  : ",f20.15)')normher
!      if(nnod>1)then 
!        if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!        success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!      else
!        print *,"PUT A TILE OF A PDM ARRAY has been skipped"
!      endif
!      write (output,'("PUT: NORM, TEST STATUS:  ",f20.15," : ",A7)')normher,teststatus
!      print *,"TESTING MPI_PUT",normher,teststatus
!     
!
!      !GET A TILE FROM YOURSELF AS CHECK
!      !testint=1
!      !call tensor_free_mem(tileget)
!      !j=get_tileinfo_nels(test1,testint)
!      !call tensor_alloc_mem(tileget,j)
!      !call tensor_get_tile(test1,1,tileget,j)
!      !call print_norm(tileget,j)
!      !call tensor_print_tile_norm(test1,1)
!      !call sleep(4)
!
!
!      !CHECK MPI PUT AND ACCUMULATE IN THE SAME WAY
!      !add three to the current tile and print the norm
!      write(output,*)""
!      write(output,*)""
!      write(output,*)"TESTING MPI_ACCUMULATE"
!      teststatus="SUCCESS"
!      if(nnod>1)then
!        do i=1,j
!          tileget(i)=tileget(i)+3.0E0_tensor_dp
!        enddo
!        call print_norm(tileget,int(j,kind=8),ref)
!      endif
!      write(output,'("NORM LOCAL ACCUMULATION : ",f20.15)')ref
!      !initialize the local tile with 3 and accumulate it --> compare norm
!      tileget=3.0E0_tensor_dp
!      if(nnod>1) call print_norm(tileget,int(j,kind=8),normher)
!      write(output,'("NORM OF FORT TO ADD:      ",f20.15)')normher
!      if(nnod>1) call tensor_acc_tile(test1,ti,tileget,j)
!      if(nnod>1) call tensor_print_tile_norm(test1,ti,normher)
!      write(output,'("NORM REMOTE ACCUMULATION: ",f20.15)')normher
!      !use the tile with three in it, print its norm put and compare norms
!      if(nnod>1)then 
!        if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!        success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!      else
!        print *,"ACCUMULATE A TILE OF A PDM ARRAY has been skipped"
!      endif
!      write (output,'("ACC: NORM, TEST STATUS:  ",f20.15," : ",A7)')normher,teststatus
!      print *,"TESTING MPI_ACCUMULATE: ",normher,teststatus
!
!      print *,"conversion test foo"
!
!      call tensor_free(test1)
!      call tensor_init(test1,[nb,na,nv,no],4,TT_TILED_DIST,AT_MASTER_ACCESS)
!      write(output,*)""
!      write(output,*)""
!      write(output,*)"TESTING CONVERSION TO FORT"
!      call tensor_convert(dummy1,test1)
!      teststatus="SUCCESS"
!      call print_norm(dummy1,int(nb*na*nv*no,kind=8),ref)
!      write(output,'("NORM OF TT_DENSE ARRAY:      ",f20.15)')ref
!      call print_norm(dummy1,int(no*nv*na*nb,kind=8),normher)
!      write(output,'("NORM OF PDM ARRAY :       ",f20.15)')normher
!      dummy2=1.0E13_tensor_dp
!      call tensor_convert(test1,dummy2)
!      call print_norm(dummy2,int(no*nv*na*nb,kind=8),normher)
!      write(output,'("NORM OF CONTRACTED ARRAY: ",f20.15)')normher
!      if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!      success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!      write (output,'("CTR: NORM, TEST STATUS:  ",f20.15," : ",A7)')normher,teststatus
!      teststatus="SUCCESS"
!      do i=1,no*nv*na*nb
!        if(abs(dummy1(i)-dummy2(i))/abs(dummy2(i))>1.0E-12)then
!          print *,"element",i,dummy1(i),dummy2(i)
!          teststatus=" FAILED"
!          success = .false.
!        endif
!      enddo
!      write (output,'("ORDER: TEST STATUS:                              ",A7)')teststatus
!      print *,"TESTING CONVERSION TO FORT: ",teststatus
!
!
!
!      call tensor_free_mem(dummy1)
!      call tensor_free_mem(dummy2)
!      call tensor_free_mem(tileget)
!      !call tensor_print_mem_info(output,.true.,.false.)
!      call tensor_free(test1)
!      call tensor_free(test2)
!
!      teststatus="SUCCESS"
!      call tensor_print_mem_info(output,.true.,.false.,succ)
!      !call tensor_print_mem_info(output,.true.,.false.)
!      if(succ/=0)teststatus=" FAILED"
!      success = success .and. (succ==0)
!       write (output,'("FIRST HALF ALLOCATION: ",A7)')teststatus  
!    endif
!    !get the slaves into this routine
!    if(master)then
!      print *,"MASTER GETTING SLAVES"
!      call tensor_mpi_bcast(TESTJOB_OVERALL_STRUCT,root,tensor_work_comm)
!      write (output,*)""
!      write (output,*)""
!      write (output,*)"TESTING PARALLEL ACCESS TO THE SAME ROUTINES"
!      write (output,*)""
!    else
!      print *,"SLAVE ARRIVED",me
!    endif
!    call tensor_mpi_bcast(output,root,tensor_work_comm)
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    !!!!!!ALL OF THE SLAVES WILL BE HERE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    testint=2
!
!    !initialize a matrix
!    teststatus="SUCCESS"
!    if(master) write (output,*)"ALLOC-DEALLOC TESTS:"
!    call tensor_init(test1,[nb,nb+2,nb+3,nb+4],4,TT_TILED_DIST,AT_ALL_ACCESS,[nb,nb+2,40,2])
!    call tensor_init(test2,[no+3,no+2,no+1,no],4,TT_TILED_DIST,AT_ALL_ACCESS,[no,40,40,10])
!    call tensor_free(test1)
!    call tensor_free(test2)
!    call tensor_init(test2,[nb,na,nv,no],4,TT_TILED_DIST,AT_ALL_ACCESS,[nb,nv-1,1,2])
!    call tensor_free(test2)
!    call tensor_print_mem_info(output,.true.,.true.,succ)
!    if(succ/=0)teststatus=" FAILED"
!    success = success .and. (succ==0)
!    call tensor_init(test2,[nb,no,nv,no+1],4,TT_TILED_DIST,AT_ALL_ACCESS,[nb,2,3,4])
!    if(master) write (output,'(" ALLOC-DEALLOC TESTS: ",A7)')teststatus  
!    if(master) write (output,*)"DONE -- NOW COMMUNICATION"
!    if(master) write(output,*)""
!    if(master) write(output,*)""
!    if(master) print *,"ALL-INIT ALLOC-DEALLOC TESTS:",teststatus
!    !call tensor_mpi_barrier(tensor_work_comm)
!
!    !IF MY RANK IS NNOD-1, PUT A MATRIX CONTAINING 10 the first tile not on the
!    !current rank
!    teststatus="SUCCESS"
!    rnk = nnod - 1
!    do ti = test1%ntiles,1, -1
!      call get_residence_of_tile(test1,ti,to_get_from,dpos,didx,dwidx)
!      if(to_get_from /= nnod-1 .and. to_get_from/=nnod-2)then
!       testint = ti
!       exit
!      endif 
!    enddo
!
!
!    if((me==rnk.or.master).and. nnod > 2)then
!
!      recver=rnk
!
!      if(.not.master)then
!        call get_tile_dim(j,test2,ti)
!        call tensor_alloc_mem(tileget,j)
!        tileget = 1.0E1_tensor_dp
!        call tensor_put_tile(test2,ti,tileget,j)
!        call print_norm(tileget,int(j,kind=8),normher)
!        call tensor_mpi_sendrecv(normher,tensor_work_comm,recver,root)
!        call tensor_free_mem(tileget)
!
!      else
!        call tensor_mpi_sendrecv(ref,tensor_work_comm,recver,root)
!        write(output,'("NORM PARALLEL 3LPN: ",f20.15)')ref
!      endif
!
!    else
!      if(master) print*,"WARNING: skipping test1 NORM PARALLEL 3LPN, not enough nodes"
!    endif
!
!
!    !BEFORE rank NNOD - 2  CAN GET THE TILE
!    rnk = nnod - 2
!
!    
!    call tensor_mpi_barrier(tensor_work_comm)
!    if((me==rnk.or.master).and.nnod>2)then
!      recver=rnk
!      if(.not.master)then
!        call get_tile_dim(j,test2,ti)
!        call tensor_alloc_mem(tileget,j)
!        call tensor_get_tile(test2,int(ti,kind=tensor_standard_int),tileget,j)
!        call print_norm(tileget,int(j,kind=8),normher)
!        call tensor_mpi_sendrecv(normher,tensor_work_comm,recver,root)
!        do i=1,j
!          tileget(i) = tileget(i) + 2.4E0_tensor_dp
!        enddo
!        call print_norm(tileget,int(j,kind=8),normher)
!        call tensor_mpi_sendrecv(normher,tensor_work_comm,recver,root)
!        tileget = 2.4E0_tensor_dp
!        call get_midx(ti,midx,test2%ntpm,test2%mode)
!        call tensor_acc_tile(test2,midx,tileget,j)
!        call tensor_free_mem(tileget)
!      else
!        teststatus="SUCCESS"
!        call tensor_mpi_sendrecv(normher,tensor_work_comm,recver,root)
!        write(output,'("NORM PARALLEL 2LGN: ",f20.15)')normher
!        if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!        success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!        write (output,'("PUT-GET: NORM, TEST STATUS: ",f19.10," : ",A7)')normher,teststatus
!
!        call tensor_mpi_sendrecv(ref,tensor_work_comm,recver,root)
!        write(output,'("NORM PARALLEL 2LAC: ",f20.15)')ref
!      endif
!    endif
!
!    !BE CAREFUL ABOUT WHETER THE INFORMATION IS ALREADY TRANSMITTED --> AT
!    !CRITICAL POINTS INSERT BARRIER STATEMENTS TO SYNCHONIZE THE NODES 
!    call tensor_mpi_barrier(tensor_work_comm)
!
!    if(nnod>2)call tensor_print_tile_norm(test2,ti,normher)
!    call tensor_free(test2)
!    if(master)then
!       teststatus="SUCCESS"
!       write(output,'("NORM PARALLEL WORK: ",f20.15)')normher
!       if(nnod>2)then
!         if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!         success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!       else
!         print *,"AS TEST WAS SKIPPED WE DO NOT CHECK FOR THE RESULT"
!       endif
!       write (output,'("ACC2    : NORM, TEST STATUS: ",f19.10," : ",A7)')ref,teststatus
!       print *,"ACC2    : NORM, TEST STATUS:",teststatus
!    endif
!    if(master) write (output,*)""
!
!  
!    !test1 extracting a tile with a different ordering than the dense matrix, put
!    !that into pdm, get these tiles on each node and put them in reversed
!    !reordering back into the full array, check norms and order
!    teststatus="SUCCESS"
!    call tensor_mpi_barrier(tensor_work_comm)
!    call tensor_init(test2,[no-4,nv+3,nv/7,no],4,TT_TILED_DIST,AT_ALL_ACCESS,[no-4,nv+3,5,2])
!    call tensor_init(test1,[nv/7,nv+3,no,no-4],4,TT_TILED_DIST,AT_ALL_ACCESS)
!    call memory_allocate_tensor_dense(test1,.false.)
!    call random_number(test1%elm1)
!    call tensor_mpi_allreduce(test1%elm1,test1%nelms,tensor_work_comm)
!    call print_norm(test1%elm1,test1%nelms,ref)
!    if(me==0)then
!      write (*,*)"local test1 norm master: ",ref
!    else if(me /= 0 .and. nnod>1)then
!      write (*,*)"local test1 norm slave:  ",ref
!    endif
!
!    call tensor_convert(test1%elm1,test2,[4,2,1,3])
!    call tensor_mpi_barrier(tensor_work_comm)
!
!    call print_norm(test2,normher)
!    print *,me,"convert",ref,normher
!    call tensor_mv_dense2tiled(test1,.false.)
!    call memory_allocate_tensor_dense(test2,.false.)
!    call tensor_mpi_barrier(tensor_work_comm)
!    test2%elm1=0.0E0_tensor_dp
!    do i=1,test2%ntiles
!      call get_tile_dim(j,test2,i)
!      call tensor_alloc_mem(tileget,j)
!      call tensor_get_tile(test2,int(i,kind=tensor_standard_int),tileget,j)
!      call tile_in_fort(1.0E0_tensor_dp,tileget,i,int(test2%tdim),0.0E0_tensor_dp,&
!                        &test2%elm1,test1%dims,4,[3,2,4,1])
!      call tensor_free_mem(tileget)
!    enddo
!    call tensor_mpi_barrier(tensor_work_comm)
!    call tensor_cp_tiled2dense(test1,.true.)
!    call tensor_mpi_barrier(tensor_work_comm)
!    if(me==0)then
!      write (msg,*)"local test1 2 norm master"
!      call print_norm(test2%elm1,test2%nelms,msg)
!    endif
!    if(nnod>1)then
!      rnk = 1
!    else
!      rnk = 0
!    endif
!    if(me==rnk)then
!      write (msg,*)"local test1 2 norm slave"
!      call print_norm(test2%elm1,test2%nelms,msg)
!    endif
!    call print_norm(test2%elm1,test2%nelms,normher)
!    do i=1,test1%nelms
!      if(abs(test1%elm1(i)-test2%elm1(i))/abs(test2%elm1(i))>1.0E-12)then
!        teststatus=" FAILED"
!        success = .false.
!      endif
!    enddo
!    call tensor_deallocate_dense(test1)
!    call tensor_deallocate_dense(test2)
!    test1%itype=TT_TILED_DIST
!    test2%itype=TT_TILED_DIST
!    call tensor_free(test1)
!    call tensor_free(test2)
!    if(master)then
!       write(output,'("PDM REORDERINGS: ",f20.15)')normher
!       if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp)teststatus=" FAILED"
!       success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!       write (output,'("PDMR    : NORM, TEST STATUS: ",f19.10," : ",A7)')ref,teststatus
!    endif
!    if(master) write (output,*)""
!
!    !Test parallel tensor contractions
!    teststatus="SUCCESS"
!    call tensor_ainit(test1,[no,nv,no,nv],4,tdims=[no/2,nv/2,no/2,nv/2],atype="TDPD")
!    call tensor_ainit(test2,[nv,no,nv],   3,tdims=[nv/2,no/2,nv/2],     atype="TDPD")
!    call tensor_ainit(test3,[nv,no,nv],   3,tdims=[nv/2,no/2,nv/2],     atype="TDAR")
!    call tensor_zero(test3)
!    !do the local reference calculation on the master
!    call tensor_alloc_mem(buf3,nv*no*nv)
!    if(master)then
!       call random_number(test1%elm1)
!       call random_number(test2%elm1)
!       call print_norm(test1%elm1,int(no*nv*no*nv,kind=8))
!       call print_norm(test2%elm1,int(nv*no*nv,kind=8))
!       call tensor_alloc_mem(buf1,no*nv*no*nv)
!       call tensor_alloc_mem(buf2,nv*no*nv)
!       call array_reorder_4d(1.0E0_tensor_dp,test1%elm1,no,nv,no,nv,[1,4,2,3],0.0E0_tensor_dp,buf1)
!       call array_reorder_3d(1.0E0_tensor_dp,test2%elm1,nv,no,nv,     [3,2,1],0.0E0_tensor_dp,buf2)
!       call dgemm('n','n',no*nv,nv,no*nv,1.0E0_tensor_dp,buf1,no*nv,buf2,no*nv,0.0E0_tensor_dp,buf3,no*nv)
!       call print_norm(buf3,int(no*nv*nv,kind=8),ref)
!       call tensor_free_mem(buf1)
!       call tensor_free_mem(buf2)
!    endif
!    call tensor_mpi_bcast(test1%elm1,test1%nelms,root,tensor_work_comm)
!    call tensor_mpi_bcast(test2%elm1,test2%nelms,root,tensor_work_comm)
!    call tensor_mpi_barrier(tensor_work_comm)
!    call tensor_mv_dense2tiled(test1,.true.)
!    call tensor_mv_dense2tiled(test2,.true.)
!    call tensor_mpi_barrier(tensor_work_comm)
!    call print_norm(test1)
!    call print_norm(test2)
!
!    call tensor_alloc_mem(ord,3)
!    call tensor_alloc_mem(buf2,nv*no*nv)
!
!    ord = [2,1,3]
!    buf2 = 0.0E0_tensor_dp
!
!    call tensor_lock_local_wins(test3,'e')
!    !call tensor_contract(1.0E0_tensor_dp,test1,test2,[2,3],[3,2],2,0.0E0_tensor_dp,test3,ord)
!    call tensor_contract(test3,'C(dae)=A(abcd)B(ecb)',test1,test2)
!    call tensor_unlock_local_wins(test3)
!
!    call tensor_free_mem(ord)
!
!    call tensor_gather(1.0E0_tensor_dp,test3,0.0E0_tensor_dp,buf2,test3%nelms,oo=[2,1,3])
!    call print_norm(buf2,test3%nelms,normher)
!    if(master)then
!       write(output,'("PDM CONTRACTION: ",f20.15)') normher
!       if(abs(normher-ref)/abs(ref)>1.0E-12_tensor_dp) teststatus=" FAILED"
!       success = success .and. (abs(normher-ref)/abs(ref)<1.0E-12_tensor_dp)
!       write (output,'("PDCONTR : NORM, TEST STATUS: ",f19.10," : ",A7)') ref,teststatus
!    endif
!    if(master)then
!       do i=1,test3%nelms
!          if(abs(buf2(i)-buf3(i))/abs(buf3(i))>1.0E-10_tensor_dp)then
!             teststatus=" FAILED"
!             success = .false.
!             if(me==0)print *,i,buf2(i),buf3(i)
!          endif
!       end do
!       write (output,'("PDCWORD :       TEST STATUS:                     : ",A7)') teststatus
!    endif 
!
!    call tensor_free_mem(buf2)
!    call tensor_free_mem(buf3)
!
!    call tensor_free(test1)
!    call tensor_free(test2)
!    call tensor_free(test3)
!
!
!    print *,"done"
!#endif
!
!  end function test_tensor_struct 
!
!
!  function tensor_example_contraction() result(success)
!     implicit none
!     logical :: success
!     !This is my internal memory counter in bytes, keeping track of all allocd mem
!     !in the user code
!     integer(kind=8) :: my_mem_counter
!     integer :: order(3)
!     type(tensor)    :: al, bl
!     type(tensor)    :: a, b ,c
!     integer         :: i, j, k, l, m
!     integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
!     logical :: stay
!     integer :: job
!     integer, parameter :: GOTO_TENSOR_SLAVE  = 601
!     integer, parameter :: SLAVE_BARRIER      = 737
!     integer, parameter :: EXIT_SLAVE_ROUTINE = 35
!     integer(kind=4), pointer :: addr(:)
!     integer(kind=tensor_mpi_kind), parameter :: root = 0
!     real(tensor_dp) :: norm_ref, norm_test
!
!     rank = 0
!     nnod = 1
!     comm = tensor_comm_null
!     success = .true.
!#ifdef VAR_MPI
!     comm = MPI_COMM_WORLD
!     !here mpi_init should be called in a plain program, in this case it happens
!     !outside this subroutine, instead we call the slaves by bcast
!
!     call mpi_comm_rank(comm,rank,ierr)
!     call mpi_comm_size(comm,nnod,ierr)
!     
!     if( rank == 0 )then
!        call mpi_bcast(TESTJOB_EXAMPLE,1_tensor_mpi_kind,TMPII,root,MPI_COMM_WORLD,ierr)
!     endif
!
!     call mpi_barrier(comm,ierr)
!
!     allocate(addr(nnod))
!#endif
!
!     my_mem_counter = 0
!
!     print *,"initializing the tensor interface", my_mem_counter
!     call tensor_initialize_interface(comm,pdm_slaves_signal=GOTO_TENSOR_SLAVE,mem_ctr=my_mem_counter)
!
!     i=24;j=77;k=12;l=166;m=88
!
!     if( rank == 0 )then
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        !THIS PART DEMONSTRATES THE LOCAL EXECUTION OF TENSOR CONTRATIONS!
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!        print *,"LOCAL: simple tensor intialization",my_mem_counter
!        call tensor_init(al, [i,j,k],   3)
!        call tensor_init(bl, [l,k,j,m], 4)
!        call tensor_init(c,  [l,i,m],   3)
!
!        print *,"LOCAL: simple tensor data",my_mem_counter
!        call tensor_random(al)
!        call tensor_random(bl)
!        call tensor_zero(c)
!
!        call print_norm(al,"NORM(al):",print_=.true.)
!        call print_norm(bl,"NORM(bl):",print_=.true.)
!
!
!        print *,"LOCAL: simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)",my_mem_counter
!        !the order is obtained by removing all the contracted indices from the right
!        !hand side of the contraction string and then find the necessary ordering
!        !pattern to match the left hand side
!        order = [2,1,3]
!        !call tensor_contract(1.0D0,al,bl,[2,3],[3,2],2,0.0D0,c,order)
!        call tensor_contract(c,"foo(fim) = beta*foo(fim) + alpha * A(i,j,foo) * B(f,foo,j,m)",al,bl,alpha=1.0D0,beta=0.0D0)
!
!        print *,"LOCAL: get the norm of the result tensor", my_mem_counter
!        call print_norm(c,"NORM(c):",print_=.true.)
!        call print_norm(c,norm_ref)
!
!        print *,"LOCAL: free the tensors",my_mem_counter
!        call tensor_free(c)
!
!#ifdef VAR_MPI
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        !THIS IS THE MASTER DRIVEN MPI DEPENDENT EXECUTION FOR THE SAME CONTRACTION!
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        if( nnod > 1 )then
!
!           !A parallel distributed tensor in a master-slave type of parallel phase is
!           !initialized as follows:
!           call tensor_minit(a, [i,j,k],   3, atype="TDAR")
!           call tensor_minit(b, [l,k,j,m], 4, atype="TDAR")
!           call tensor_minit(c, [l,i,m],   3, atype="TDAR")
!
!           !We can convert the previous dense tensors to parallel distributed tensors
!           call tensor_convert(al%elm1,a)
!           call tensor_convert(bl%elm1,b)
!
!           ! contraction with b dense
!           call tensor_contract(c,"C(fim) = beta*C(fim) + alpha * A(ijk) * B(fkjm)",a,bl,alpha=1.0D0,beta=0.0D0,force_sync=.true.)
!           call print_norm(c,"NORM(c td1)",print_=.true.)
!           call print_norm(c,norm_test)
!           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)
!
!           ! contraction with a dense
!           call tensor_contract(c,"C(fim) = beta*C(fim) + alpha * A(ijk) * B(fkjm)",al,b,alpha=1.0D0,beta=0.0D0,force_sync=.true.)
!           !call tensor_contract(1.0D0,al,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)
!           call print_norm(c,"NORM(c td1)",print_=.true.)
!           call print_norm(c,norm_test)
!           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)
!
!        endif
!#endif
!
!        !Free the local tensors
!        call tensor_free(al)
!        call tensor_free(bl)
!
!#ifdef VAR_MPI
!        if( nnod > 1 )then
!
!           !To make sure that the data is stored in the new containers, we can print
!           !the norms of the tensors
!           call print_norm(a,"NORM(a):",print_=.true.)
!           call print_norm(b,"NORM(b):",print_=.true.)
!
!           !again zero c
!           call tensor_zero(c)
!
!
!           !MASTER DRIVEN: simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)
!           !the order is obtained by removing all the contracted indices from the right
!           !hand side of the contraction string and then find the necessary ordering
!           !pattern to match the left hand side
!           order = [2,1,3]
!           !The contraction now may (or may not) need the force_sync keyword to force
!           !all the processes to complete the operation before exiting this routine
!           !call tensor_contract(1.0D0,a,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)
!           call tensor_contract(c,"C(fim) = A(ijk) * B(fkjm)",a,b,force_sync=.true.)
!           !A synchronization may otherwise be obained by setting an explict
!           !barrier in the user code and thereby allowing for some more
!           !asynchronizity
!           call job_to_slave( SLAVE_BARRIER )
!           call mpi_barrier( comm, ierr )
!
!           !To compare with the local tensor contraction we may print the norm again
!           call print_norm(c,"NORM(c td3)",print_=.true.)
!           call print_norm(c,norm_test)
!           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)
!
!           ! Free the result tensor
!           call tensor_free(c)
!
!           !Tell the slaves to exit the slave routine, thereby identify the arrays
!           !a and b on the slaves
!           call job_to_slave( EXIT_SLAVE_ROUTINE )
!           !call mpi_bcast( a%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
!           !call mpi_bcast( b%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
!        endif
!#endif
!
!     else
!
!#ifdef VAR_MPI
!        !THIS SIMULATES A SLAVE ROUTINE
!        stay = .true.
!
!        do while(stay)
!           call job_to_slave(job)
!
!           select case(job)
!           case(GOTO_TENSOR_SLAVE)
!              call pdm_tensor_slave
!           case(SLAVE_BARRIER)
!              call mpi_barrier(comm,ierr)
!           case(EXIT_SLAVE_ROUTINE)
!              stay =.false.
!              addr = 0
!           case default
!              print *,"This is a wrong exit"
!              stay =.false.
!              stop 2
!           end select
!
!        enddo
!
!#else
!        print *,"This should never happen"
!        success = .false.
!#endif
!
!     endif
!
!#ifdef VAR_MPI
!     if( nnod > 1 )then
!        !This is how the tensors may me identified on the slaves
!        call tensor_switch_access(a)
!        call tensor_switch_access(b)
!
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!        !THIS IS THE MPI DEPENDENT OPERATION FOR THE SAME CONTRACTION, WHEN THE SLAVES AND THE MASTER CALL IT AT THE SAME TIME!
!        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!        !Initialize a parallel distributed tensor in a phase where all processes work
!        !together, call tensor_ainit instead of tensor_minit
!        call tensor_ainit(c, [l,i,m],   3, atype="TDAR")
!
!        !Once the initializaiton is done all the following routines shold work the
!        !same way as before
!        call tensor_zero(c)
!
!        order = [2,1,3]
!        !call tensor_contract(1.0D0,a,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)
!        call tensor_contract(c,"C(fim) = A(ijk) * B(fkjm)",a,b,force_sync=.true.)
!
!        call print_norm(c,"NORM(c td4)",print_=(rank==0))
!        call print_norm(c,norm_test)
!        if( rank == 0 )then
!           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)
!        endif
!
!        !Now we free all the pdm tensors
!        call tensor_free(a)
!        call tensor_free(b)
!        call tensor_free(c)
!     endif
!#endif
!
!
!     print *,"free the tensor interface", my_mem_counter
!     call tensor_finalize_interface()
!
!     print *,"current memory use:", my_mem_counter, success
!
!#ifdef VAR_MPI
!     deallocate(addr)
!     !call mpi_finalize --> here it is done after the routine
!
!     contains
!
!     subroutine job_to_slave(job)
!        implicit none
!        integer :: job
!        integer(kind=tensor_mpi_kind) :: ierr
!        integer(kind=tensor_mpi_kind), parameter :: root = 0
!        call mpi_bcast( job, 1_tensor_mpi_kind, TMPII, root , MPI_COMM_WORLD, ierr )
!     end subroutine job_to_slave
!
!#endif
!
!
!  end function tensor_example_contraction

#ifdef VAR_TENSOR_CLASS
  function test_tensor_types(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4, T5, T6
    integer, parameter :: mode = 3
    integer, parameter :: d1   = 24
    integer, parameter :: d2   = 5
    integer, parameter :: d3   = 3
    integer :: i,j,k
    real(tensor_dp)    :: c, reference1, reference2, check1, check2
    real(tensor_dp)    :: reference3,check3
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0

    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
#ifdef VAR_MPI
    comm = MPI_COMM_WORLD
    !here mpi_init should be called in a plain program, in this case it happens
    !outside this subroutine, instead we call the slaves by bcast

    call mpi_comm_rank(comm,rank,ierr)
    call mpi_comm_size(comm,nnod,ierr)
#endif

    !Test DenseTensor allocation and element setting
    call tensor_init_dense_type(T1,[d1,d2,d3],mode)
    c = 0.0d0
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             c = c + 1.0d0
             call tensor_new_set_elm(T1,[i,j,k],c)
             if( i==2.and.j==2.and.k==1) reference1 = c
             if( i==1.and.j==2.and.k==3)then
                call tensor_new_set_elm(T1,[i,j,k],-1.0d0*c)
                reference2 = -1.0d0*c
             endif
          enddo
       enddo
    enddo
    check1  = tensor_new_get_elm(T1,[2,2,1])
    check2  = tensor_new_get_elm(T1,[1,2,3])
    success = (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,"DenseTensor: Have an element",check1,check2,tensor_calc_norm_x(T1)
    call tensor_free_tf(T1)

    !Test TiledTensor allocation and element setting
    call tensor_init_tiled_type(T1,[d1,d2,d3],mode)
    c = 0.0d0
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             c = c + 1.0d0
             call tensor_new_set_elm(T1,[i,j,k],c)
             if( i==1.and.j==2.and.k==3)then
                call tensor_new_set_elm(T1,[i,j,k],-1.0d0*c)
             endif
          enddo
       enddo
    enddo
    check1  = tensor_new_get_elm(T1,[2,2,1])
    check2  = tensor_new_get_elm(T1,[1,2,3])
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,"TiledTensor: Have an element",check1,check2,tensor_calc_norm_x(T1)
    call tensor_free_tf(T1)

#ifdef VAR_MPI
    !Test TiledReplicatedTensor allocation and element setting, master
    if( rank == 0 )then
       call tensor_minit_tiled_distributed_type(T1,[d1,d2,d3],mode,tdim=[d1/2+1,d2/3+1,d3/4+1])
       c = 0.0d0
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 1.0d0
                call tensor_new_set_elm(T1,[i,j,k],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_new_set_elm(T1,[i,j,k],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
       check1  = tensor_new_get_elm(T1,[2,2,1])
       check2  = tensor_new_get_elm(T1,[1,2,3])
       success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
       print *,rank,"TiledDistributedTensor: master Have an element",check1,check2
       call mpi_bcast(TESTJOB_NEWTYPES,1_tensor_mpi_kind,TMPII,root,MPI_COMM_WORLD,ierr)
    endif

    ! get slaves and wait for them to perform the same tests
    call tensor_new_switch_access_type(T1)

    call tensor_print_tiles(T1)

    ! all at the same time
    check1  = tensor_new_get_elm(T1,[2,2,1])
    check2  = tensor_new_get_elm(T1,[1,2,3])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,rank,"TiledDistributedTensor: all1 Have an element",check1,check2,tensor_calc_norm_x(T1),success
    call tensor_free_tf(T1)

    call tensor_ainit_tiled_distributed_type(T1,[d1,d2,d3],mode,tdim=[1,1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    if( rank == 0 )then
       c = 0.0d0
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 1.0d0
                call tensor_new_set_elm(T1,[i,j,k],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_new_set_elm(T1,[i,j,k],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
    endif
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    check1  = tensor_new_get_elm(T1,[2,2,1])
    check2  = tensor_new_get_elm(T1,[1,2,3])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,rank,"TiledDistributedTensor: all2 Have an element",check1,check2,success


    !Now try a tiled tiled multiplication
    call tensor_ainit_tiled_distributed_type(T2,[d3,d1,d2],mode,tdim=[1,1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    if( rank == 0 )then
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                call random_number(c)
                call tensor_new_set_elm(T2,[k,i,j],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_new_set_elm(T2,[k,i,j],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
    endif

    call tensor_ainit_tiled_distributed_type(T3,[d1,d1],2,tdim=[1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    print *,"global copy of T2",tensor_calc_norm_x(T2)


    !call tensor_contract(1.0E0_tensor_dp,T1,T2,[2,3],[3,1],2,0.0E0_tensor_dp,T3,force_sync=.true.)
    call tensor_contract(T3,'T3(ij) = T1(ikl) * T2(ljk)',T1,T2,force_sync=.true.)

    call tensor_print_tiles(T3)

    reference3 = tensor_calc_norm_x(T3)

    !Now try a tiled tiled multiplication
    call tensor_init_dense_type(T4,[d3,d1,d2],mode)
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             call tensor_new_set_elm(T4,[k,i,j],tensor_new_get_elm(T2,[k,i,j]))
          enddo
       enddo
    enddo

    call mpi_barrier(MPI_COMM_WORLD, ierr)

    call tensor_free_tf(T2)

    call tensor_contract(T3,'T3(ij) = T1(ikl) * T4(ljk)',T1,T4,force_sync=.true.)
    !call tensor_contract(1.0E0_tensor_dp,T1,T4,[2,3],[3,1],2,0.0E0_tensor_dp,T3,force_sync=.true.)

    check3 = tensor_calc_norm_x(T3)

    success = success .and. (abs(check3-reference3)/abs(reference3)<1.0d-12)
    print *,rank,"TiledDistributedTensor: contract 1",reference3,check3, success

    call tensor_ainit_tiled_distributed_type(T5,[d1,d1],2,tdim=[1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)

    call tensor_contract(T5,'T5(ji) = T4(ljk) T1(ikl) ',T4,T1,force_sync=.true.)
    !call tensor_contract(1.0E0_tensor_dp,T4,T1,[3,1],[2,3],2,0.0E0_tensor_dp,T5,force_sync=.true.)

    do j = 1, d1
       do i = 1,d1
          success = success .and. ( abs((tensor_new_get_elm(T3,[i,j]) - &
             &tensor_new_get_elm(T5,[j,i]))/tensor_new_get_elm(T3,[i,j])) < 1.0d-12 )
       enddo
    enddo

    check3 = tensor_calc_norm_x(T5)

    success = success .and. (abs(check3-reference3)/abs(reference3)<1.0d-12)
    print *,rank,"TiledDistributedTensor: contract 2",reference3,check3, success

    call tensor_free_tf(T4)

    call tensor_new_switch_access_type(T1)
    call tensor_new_switch_access_type(T3)
    call tensor_new_switch_access_type(T5)

    if( rank == 0 )then
       call tensor_free_tf(T1)
       call tensor_free_tf(T3)
       call tensor_free_tf(T5)
    endif

#endif

  end function test_tensor_types

  function test_tensor_ddot(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp), external :: ddot


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
#ifdef VAR_MPI
    comm = MPI_COMM_WORLD
    !here mpi_init should be called in a plain program, in this case it happens
    !outside this subroutine, instead we call the slaves by bcast

    call mpi_comm_rank(comm,rank,ierr)
    call mpi_comm_size(comm,nnod,ierr)
    if( rank == root ) call mpi_bcast(TESTJOB_DDOT,1_tensor_mpi_kind,TMPII,root,MPI_COMM_WORLD,ierr)
#endif

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_zero_new(T1)
    call tensor_zero_new(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_new_set_elm(T1,[i,j,k,l],c)
                call tensor_new_set_elm(T2,[k,j,l,i],d)
             enddo
          enddo
       enddo
    enddo

    allocate(buf(d1*d2*d3*d4))
    call array_reorder_4d(1.0D0,T1%p%p,d1,d2,d3,d4,[3,2,4,1],0.0D0,buf)
    reference1 = ddot(d1*d2*d3*d4,buf,1,T2%p%p,1)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    check1 = tensor_ddot(T1,T2,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: ddot           ",check1

#ifdef VAR_MPI
    call tensor_ainit_tiled_distributed_type(T3,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_ainit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])

    call tensor_convert(T1%p%p,T3)
    call tensor_convert(T2%p%p,T4)

    call tensor_barrier(.false.)

    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                if(abs(tensor_new_get_elm(T1,[i,j,k,l]) - tensor_new_get_elm(t3,[i,j,k,l]))&
                   &/abs(tensor_new_get_elm(T1,[i,j,k,l])) > 1.0d-12)then
                   success = .false.
                endif
                if(abs(tensor_new_get_elm(T2,[k,j,l,i]) - tensor_new_get_elm(t4,[k,j,l,i]))&
                   &/abs(tensor_new_get_elm(T2,[k,j,l,i])) > 1.0d-12)then
                   success = .false.
                endif
             enddo
          enddo
       enddo
    enddo
    call tensor_barrier(.false.)

    check1 = tensor_ddot(T1,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: ddot               ",check1

    check1 = tensor_ddot(T3,T2,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: ddot               ",check1
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

#ifdef VAR_MPI
    check1 = tensor_ddot(T3,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: ddot",check1

    call tensor_free_tf(T3)
    call tensor_free_tf(T4)
#endif

  end function test_tensor_ddot

  function test_tensor_ddot_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp), external :: ddot


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_zero_new(T1)
    call tensor_zero_new(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_new_set_elm(T1,[i,j,k,l],c)
                call tensor_new_set_elm(T2,[k,j,l,i],d)
             enddo
          enddo
       enddo
    enddo

    allocate(buf(d1*d2*d3*d4))
    call array_reorder_4d(1.0D0,T1%p%p,d1,d2,d3,d4,[3,2,4,1],0.0D0,buf)
    reference1 = ddot(d1*d2*d3*d4,buf,1,T2%p%p,1)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    check1 = tensor_ddot(T1,T2,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: ddot           ",check1

#ifdef VAR_MPI
    call tensor_minit_tiled_distributed_type(T3,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_minit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])

    call tensor_zero_new(T3)
    call tensor_zero_new(T4)

    call tensor_convert(T1%p%p,T3)
    call tensor_convert(T2%p%p,T4)

    call tensor_barrier(.true.)

    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                if(abs(tensor_new_get_elm(T1,[i,j,k,l]) - tensor_new_get_elm(t3,[i,j,k,l]))&
                   &/abs(tensor_new_get_elm(T1,[i,j,k,l])) > 1.0d-12)then
                   success = .false.
                endif
                if(abs(tensor_new_get_elm(T2,[k,j,l,i]) - tensor_new_get_elm(t4,[k,j,l,i]))&
                   &/abs(tensor_new_get_elm(T2,[k,j,l,i])) > 1.0d-12)then
                   success = .false.
                endif
             enddo
          enddo
       enddo
    enddo
    print *,"Conversion: ",success
    call tensor_barrier(.true.)

    check1 = tensor_ddot(T1,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: ddot               ",check1

    check1 = tensor_ddot(T3,T2,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: ddot               ",check1
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

#ifdef VAR_MPI
    check1 = tensor_ddot(T3,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: ddot",check1

    call tensor_free_tf(T3)
    call tensor_free_tf(T4)
#endif

  end function test_tensor_ddot_master

  function test_tensor_add(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    type(tensor_new) :: TT
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1, pre2, x


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    call random_number(pre1)
    call random_number(pre2)
    call random_number(x)
#ifdef VAR_MPI
    comm = MPI_COMM_WORLD
    !here mpi_init should be called in a plain program, in this case it happens
    !outside this subroutine, instead we call the slaves by bcast

    call mpi_comm_rank(comm,rank,ierr)
    call mpi_comm_size(comm,nnod,ierr)
    if( rank == root ) call mpi_bcast(TESTJOB_ADD,1_tensor_mpi_kind,TMPII,root,comm,ierr)
    call mpi_allreduce(pre1,MPI_IN_PLACE,1_tensor_mpi_kind,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    call mpi_allreduce(pre2,MPI_IN_PLACE,1_tensor_mpi_kind,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
    call mpi_allreduce(x,MPI_IN_PLACE,1_tensor_mpi_kind,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
#endif

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_zero_new(T1)
    call tensor_zero_new(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_new_set_elm(T1,[i,j,k,l],c)
                call tensor_new_set_elm(T2,[k,j,l,i],d)
             enddo
          enddo
       enddo
    enddo

    allocate(buf(d1*d2*d3*d4))
    !omp workshare
    buf = T2%p%p
    !omp end workshare
    call array_reorder_4d(pre1,T1%p%p,d1,d2,d3,d4,[3,2,4,1],pre2,buf)

    reference1 = 0.0D0
    do i = 1, size(buf)
       reference1 = reference1 + buf(i)**x
    enddo
    reference1 = reference1**(1/x)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: add            ",check1

#ifdef VAR_MPI
    call tensor_ainit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.false.)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: add                ",check1

    call tensor_ainit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: add                ",check1

    call tensor_ainit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: add ",check1

    call tensor_free_tf(T4)
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

  end function test_tensor_add

  function test_tensor_add_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    type(tensor_new) :: TT
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1, pre2, x


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    call random_number(pre1)
    call random_number(pre2)
    call random_number(x)

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_random_new(T1)
    call tensor_random_new(T2)

    allocate(buf(d1*d2*d3*d4))
    !omp workshare
    buf = T2%p%p
    !omp end workshare
    call array_reorder_4d(pre1,T1%p%p,d1,d2,d3,d4,[3,2,4,1],pre2,buf)

    reference1 = 0.0D0
    do i = 1, size(buf)
       reference1 = reference1 + buf(i)**x
    enddo
    reference1 = reference1**(1/x)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: add            ",check1

#ifdef VAR_MPI
    call tensor_minit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.true.)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: add                ",check1

    call tensor_minit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: add                ",check1

    call tensor_minit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT,x=x)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: add ",check1

    call tensor_free_tf(T4)
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

  end function test_tensor_add_master

  function test_tensor_hmul(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    type(tensor_new) :: TT
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    call random_number(pre1)
#ifdef VAR_MPI
    comm = MPI_COMM_WORLD
    !here mpi_init should be called in a plain program, in this case it happens
    !outside this subroutine, instead we call the slaves by bcast

    call mpi_comm_rank(comm,rank,ierr)
    call mpi_comm_size(comm,nnod,ierr)
    if( rank == root ) call mpi_bcast(TESTJOB_HMUL,1_tensor_mpi_kind,TMPII,root,comm,ierr)
    call mpi_allreduce(pre1,MPI_IN_PLACE,1_tensor_mpi_kind,MPI_DOUBLE_PRECISION,MPI_SUM,comm,ierr)
#endif

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_zero_new(T1)
    call tensor_zero_new(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_new_set_elm(T1,[i,j,k,l],c)
                call tensor_new_set_elm(T2,[k,j,l,i],d)
             enddo
          enddo
       enddo
    enddo

    allocate(buf(d1*d2*d3*d4))

    call array_reorder_4d(1.0D0,T1%p%p,d1,d2,d3,d4,[3,2,4,1],0.0D0,buf)
    reference1 = 0.0D0
    do i = 1, size(buf)
       reference1 = reference1 + (pre1*buf(i)*T2%p%p(i))**2
    enddo
    reference1 = sqrt(reference1)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: hmul            ",check1

#ifdef VAR_MPI
    call tensor_ainit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.false.)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: hmul                ",check1

    call tensor_ainit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: hmul               ",check1

    call tensor_ainit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: hmul",check1

    call tensor_free_tf(T4)
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

  end function test_tensor_hmul

  function test_tensor_hmul_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor_new) :: T1, T2, T3, T4
    type(tensor_new) :: TT
    integer, parameter :: mode = 4
    !integer, parameter :: d1   = 58
    !integer, parameter :: d2   = 77
    !integer, parameter :: d3   = 90
    !integer, parameter :: d4   = 110
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 19
    integer, parameter :: d3   = 18
    integer, parameter :: d4   = 17
    integer :: i,j,k,l
    real(tensor_dp)    :: c, d, reference1, check1, check2
    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(kind=tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    call random_number(pre1)

    call tensor_init_dense_type(T1,[d1,d2,d3,d4],mode)
    call tensor_init_dense_type(T2,[d3,d2,d4,d1],mode)

    call tensor_random_new(T1)
    call tensor_random_new(T2)

    allocate(buf(d1*d2*d3*d4))

    call array_reorder_4d(1.0D0,T1%p%p,d1,d2,d3,d4,[3,2,4,1],0.0D0,buf)
    reference1 = 0.0D0
    do i = 1, size(buf)
       reference1 = reference1 + (pre1*buf(i)*T2%p%p(i))**2
    enddo
    reference1 = sqrt(reference1)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: hmul            ",check1

#ifdef VAR_MPI
    call tensor_minit_tiled_distributed_type(T4,[d3,d2,d4,d1],mode,tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.true.)

    call tensor_init_dense_type(TT,[d1,d2,d3,d4],mode)
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: hmul                ",check1

    call tensor_minit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: hmul               ",check1

    call tensor_minit_tiled_distributed_type(TT,[d1,d2,d3,d4],mode,tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_calc_norm_x(TT)
    call tensor_free_tf(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: hmul",check1

    call tensor_free_tf(T4)
#endif

    call tensor_free_tf(T2)
    call tensor_free_tf(T1)

  end function test_tensor_hmul_master
#endif

!  function test_tensor_read_write_master(fu_out) result(success)
!    implicit none
!    logical :: success
!
!    integer, intent(in) :: fu_out
!    type(tensor_new) :: T1
!    type(tensor)     :: TA
!    integer, parameter :: mode = 4
!    integer, parameter :: d1   = 20
!    integer, parameter :: d2   = 23
!    integer, parameter :: d3   = 24
!    integer, parameter :: d4   = 15
!    integer :: i,j,k,l
!    real(tensor_dp)    :: reference1, check1, check2
!    integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
!    integer(kind=tensor_mpi_kind), parameter :: root=0
!    real(tensor_dp), pointer  :: buf(:)
!    real(tensor_dp) :: pre1
!    character(tensor_name_length) :: fname, label
!    type(tensor_Ext_Fhandle)      :: fh
!
!
!    rank = 0
!    nnod = 1
!    comm = tensor_comm_null
!    success = .true.
!
!    write(label,*)"This Is My IÅTest Tensor"
!    ! Dense tensor read write
!    call tensor_init(TA,[d1,d2,d3,d4],mode)
!    call tensor_set_label(TA,label)
!    call tensor_random(TA)
!    call print_norm(TA,reference1)
!    fname = tensor_get_filename(TA)
!    print *,"TEST:",reference1,"  in Tensor : ",trim(tensor_get_label(TA))," with filename:",trim(fname)
!
!    ierr = tensor_write(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"writing dense failed"
!
!    call tensor_zero(TA)
!
!    ierr = tensor_read(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading dense failed"
!
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"dense norm wrong"
!
!    call tensor_free(TA)
!
!    ! Read the file of the original tensor into a tiled format
!    call tensor_init(TA,[d1,d2,d3,d4],mode,tdims=[4,5,6,7],tensor_type=TT_TILED)
!
!    ierr = tensor_read(TA,fname=fname); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading tiled failed"
!
!
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"tiled norm wrong"
!
!    ierr = tensor_write(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"writing tiled failed"
!
!    call tensor_free(TA)
!
!    ! Use an external file handle for reading the info
!    call tensor_Ext_Fhandle_init(fh,fname,tensor_name_length+(mode+1)*8,label=label)
!
!    call tensor_init(TA,[d1,d2,d3,d4],mode,tdims=[5,4,3,2],tensor_type=TT_TILED)
!    ierr = tensor_read(TA,fname=fname); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading tiled ext_fh failed"
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"tiled ext_fh norm wrong"
!    call tensor_free(TA)
!
!#ifdef VAR_MPI
!    call tensor_minit(TA,[d1,d2,d3,d4],mode,tdims=[7,3,2,4],atype="TDAR")
!    ierr = tensor_read(TA,label=label); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading tiled distributed failed"
!
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"tiled distributed norm wrong"
!
!    ! Overwrite the file with MPI IO
!    ierr = tensor_write(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"writing tiled distributed failed"
!
!    call tensor_free(TA)
!
!    call tensor_minit(TA,[d1,d2,d3,d4],mode,tdims=[2,8,1,5],atype="TDAR")
!    ierr = tensor_read(TA,ext_file=fh); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading tiled ext_fh distributed failed"
!
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"tiled ext_fh distributed norm wrong"
!
!    call tensor_free(TA)
!#endif
!
!    ! READ the file one last time to check the format and then delete it
!    call tensor_init(TA,[d1,d2,d3,d4],mode)
!    call tensor_set_label(TA,label)
!    ierr = tensor_read(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"reading dense final failed"
!    call print_norm(TA,check1); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
!    if(.not.success) print *,"dense norm final wrong"
!    ! Delete file before freeing the tensor
!    ierr = tensor_delete_file(TA); success = success .and. (ierr==0)
!    if(ierr/=0) print *,"delete file failed"
!    call tensor_free(TA)
!
!    call tensor_Ext_Fhandle_free(fh)
!
!#ifdef VAR_TENSOR_CLASS
!#endif
!  end function test_tensor_read_write_master

  function run_test_nr(nr,comm,opt_quit) result(success)
     implicit none
     integer :: nr
     integer(kind=tensor_mpi_kind), intent(in)  :: comm
     logical, intent(inout), optional :: opt_quit
     integer(kind=tensor_mpi_kind) :: rank,nnod
     logical :: success
#ifdef VAR_MPI
     call tensor_get_rank_for_comm(comm,rank)
     call tensor_get_size_for_comm(comm,nnod)
#endif

     select case(nr)
!     case(TESTJOB_OVERALL_STRUCT)
!        success = test_tensor_struct(6)
!     case(TESTJOB_EXAMPLE)
!        success = tensor_example_contraction()
     case(TESTJOB_REORDERINGS)
        success = test_array_reorderings(6)
#ifdef VAR_TENSOR_CLASS
     case(TESTJOB_NEWTYPES)
        success = test_tensor_types(6)
     case(TESTJOB_DDOT)
        success = test_tensor_ddot(6)
     case(TESTJOB_DDOT_MASTER)
        success = test_tensor_ddot_master(6)
     case(TESTJOB_ADD)
        success = test_tensor_add(6)
     case(TESTJOB_ADD_MASTER)
        success = test_tensor_add_master(6)
     case(TESTJOB_HMUL)
        success = test_tensor_hmul(6)
     case(TESTJOB_HMUL_MASTER)
        success = test_tensor_hmul_master(6)
#endif
!     case(TESTJOB_READ_WRITE)
!        success = test_tensor_read_write_master(6)

     case(MAINTENANCE_JOB_INIT)
        call test_init_tensor(comm)
        success = .true.
     case(MAINTENANCE_JOB_SLAVE)
        !call pdm_tensor_slave
        success = .true.
#ifdef VAR_TENSOR_CLASS
     case(MAINTENANCE_JOB_TENS)
        call pdm_tensor_slave_tens_class
        success = .true.
#endif
     case(MAINTENANCE_JOB_VOID)
        call pdm_tensor_slave_tens_void
        success = .true.
     case(MAINTENANCE_JOB_FREE)
        call test_free_tensor(comm)
        success = .true.

     case(TESTJOB_QUIT)
        if(.not.present(opt_quit))then
           call tensor_status_quit("ERROR(run_test_nr): invalid job ID for MASTER",238)
           success = .false.
        endif
        opt_quit = .true.
        success = .true.
     case default
        call tensor_status_quit("ERROR(tensor_tester_slave): invalid job ID",238)
        success = .false.
     end select

  end function run_test_nr


  subroutine tensor_tester_slave(comm)
     implicit none
     integer(kind=tensor_mpi_kind), intent(in) :: comm
#ifdef VAR_MPI
     integer(kind=tensor_mpi_kind), parameter  :: root = 0
     integer(kind=tensor_mpi_kind) :: ierr, rank
     integer :: TESTJOB
     logical :: quit, success, non

     call mpi_comm_rank(comm,rank,ierr)

     quit    = .false.
     success = .true.
     do while( .not. quit)

        call mpi_bcast(TESTJOB,1_tensor_mpi_kind,TMPII,root,comm,ierr)

        success = success .and. run_test_nr(TESTJOB,comm,opt_quit=quit)

     enddo

     if(success)then
        print *,"SUCCESS ON SLAVE",rank
     else
        print *,"FAILURE ON SLAVE",rank
     endif

     call mpi_reduce(success,non,1_tensor_mpi_kind,MPI_LOGICAL,MPI_LAND,root,&
         &MPI_COMM_WORLD,ierr)

#endif
  end subroutine tensor_tester_slave

  subroutine test_init_tensor(comm)
     implicit none
     integer(kind=tensor_mpi_kind), intent(in) :: comm
     integer(kind=tensor_mpi_kind),parameter :: root=0
     integer(kind=tensor_mpi_kind) :: ierr,rank,nnod
#ifdef VAR_MPI
     call mpi_comm_rank(comm,rank,ierr)
     call mpi_comm_size(comm,nnod,ierr)
     if( rank == 0 .and. nnod>1)then
        call mpi_bcast(MAINTENANCE_JOB_INIT,1_tensor_mpi_kind,TMPII,root,comm,ierr)
     endif

     call tensor_initialize_interface(comm,&
           &pdm_slaves_signal=MAINTENANCE_JOB_SLAVE,&
           &st=MAINTENANCE_JOB_TENS,&
           &sv=MAINTENANCE_JOB_VOID,&
           &mem_ctr=mem_use)

     call mpi_barrier(comm,ierr)
#else
     call tensor_initialize_interface(comm,mem_ctr=mem_use)
#endif
  end subroutine test_init_tensor

  subroutine test_free_tensor(comm)
     implicit none
     integer(kind=tensor_mpi_kind), intent(in) :: comm
     integer(kind=tensor_mpi_kind),parameter :: root=0
     integer(kind=tensor_mpi_kind) :: ierr,rank,nnod
#ifdef VAR_MPI
     call mpi_comm_rank(comm,rank,ierr)
     call mpi_comm_size(comm,nnod,ierr)
     if( rank == 0 .and. nnod>1)then
        call mpi_bcast(MAINTENANCE_JOB_FREE,1_tensor_mpi_kind,TMPII,root,comm,ierr)
     endif
#endif

     call tensor_finalize_interface()
#ifdef VAR_MPI
     call mpi_barrier(comm,ierr)
#endif
  end subroutine test_free_tensor

end module tensor_tester_module


