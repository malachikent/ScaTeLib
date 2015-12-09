program tensor_main
   use tensor_tester_module, only:run_test_nr,tensor_mpi_kind,&
      &tensor_comm_null, TESTJOB_EXAMPLE, TESTJOB_QUIT, tensor_tester_slave, &
      &test_init_tensor, test_free_tensor, tensor_set_slave_c
#ifdef VAR_MPI
#ifdef USE_MPI_MOD_F08
  use mpi_f08
#elif defined(USE_MPI_MOD_F90)
  use mpi
#else
  include 'mpif.h'
#endif
#endif

   implicit none
   integer :: job, narg
   character(len=32) :: arg
   integer(kind=tensor_mpi_kind), parameter :: root=0
   integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
   logical :: success, success_all

   success     = .false.
   success_all = .false.
   
   rank = 0
   comm = tensor_comm_null
#ifdef VAR_MPI
   call mpi_init(ierr)
   comm = MPI_COMM_WORLD
   call mpi_comm_rank(comm,rank,ierr)
   call mpi_comm_size(comm,nnod,ierr)
   print *,"HELLO FROM RANK",rank,"OF",nnod
   call tensor_set_slave_c(tensor_tester_slave)
   call mpi_barrier(MPI_COMM_WORLD,ierr)
#endif

   if( rank == 0 )then

      narg = 1

      call get_command_argument(narg, arg)
      
      if (len_trim(arg) /= 0)then

         read( arg ,'(i2)') job

         print *,"RUNNING JOB",job, trim(arg)

         if(job /= TESTJOB_EXAMPLE) call test_init_tensor(comm)

         success = run_test_nr(job,comm)

         if(job /= TESTJOB_EXAMPLE) call test_free_tensor(comm)
            
      else
         write (*,*) "You need to give ONE argument"
      endif

      if( .not. success )then
         print *,"FAILURE ON MASTER"
      endif

#ifdef VAR_MPI
#ifdef VAR_INT64
      call mpi_bcast(TESTJOB_QUIT,1_tensor_mpi_kind,MPI_INTEGER8,root,MPI_COMM_WORLD,ierr)
#else
      call mpi_bcast(TESTJOB_QUIT,1_tensor_mpi_kind,MPI_INTEGER,root,MPI_COMM_WORLD,ierr)
#endif
      call mpi_reduce(MPI_IN_PLACE,success,1_tensor_mpi_kind,MPI_LOGICAL,MPI_LAND,root,&
         & MPI_COMM_WORLD,ierr)
#endif

   else
#ifdef VAR_MPI
      call tensor_tester_slave(MPI_COMM_WORLD)
#endif
   endif

#ifdef VAR_MPI
   call mpi_finalize(ierr)
#endif

   if( rank == 0 )then
      if(.not. success) then
         print *,"Test ",job," failed!!!"
         stop 1
      else
         print *,"Test ",job," succeeded!"
      endif
   endif

end program tensor_main
