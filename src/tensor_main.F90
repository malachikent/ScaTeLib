program tensor_main
#ifdef VAR_MPI
   use mpi
#endif
   use reorder_tester_module
   use tensor_tester_module
   use tensor_interface_module
   implicit none
   !This is my internal memory counter in bytes, keeping track of all allocd mem
   !in the user code
   integer(kind=8) :: my_mem_counter
   integer :: order(3)
   type(tensor)    :: al, bl
   type(tensor)    :: a, b ,c
   integer         :: i, j, k, l, m
   integer(kind=tensor_mpi_kind) :: ierr,comm,rank,nnod
   logical :: stay
   integer :: job
   integer, parameter :: GOTO_TENSOR_SLAVE  = 601
   integer, parameter :: SLAVE_BARRIER      = 737
   integer, parameter :: EXIT_SLAVE_ROUTINE = 35
   integer, pointer :: addr(:)
   integer(kind=tensor_mpi_kind), parameter :: root = 0

   rank = 0
   nnod = 1
   comm = tensor_comm_null
#ifdef VAR_MPI
   call mpi_init(ierr)
   comm = MPI_COMM_WORLD
   call mpi_comm_rank(comm,rank,ierr)
   call mpi_comm_size(comm,nnod,ierr)
   print *,"HELLO FROM RANK",rank,"OF",nnod
   call mpi_barrier(comm,ierr)
   allocate(addr(nnod))
#endif
   

   my_mem_counter = 0
   
   print *,"initializing the tensor interface", my_mem_counter
   call tensor_initialize_interface(comm,pdm_slaves_signal=GOTO_TENSOR_SLAVE,mem_ctr=my_mem_counter)

   i=24;j=77;k=12;l=166;m=88

   if( rank == 0 )then
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !THIS PART DEMONSTRATES THE LOCAL EXECUTION OF TENSOR CONTRATIONS!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      print *,"LOCAL: simple tensor intialization",my_mem_counter
      call tensor_init(al, [i,j,k],   3)
      call tensor_init(bl, [l,k,j,m], 4)
      call tensor_init(c,  [l,i,m],   3)

      print *,"LOCAL: simple tensor data",my_mem_counter
      call tensor_random(al)
      call tensor_random(bl)
      call tensor_zero(c)

      call print_norm(al,"NORM(al):",print_=.true.)
      call print_norm(bl,"NORM(bl):",print_=.true.)


      print *,"LOCAL: simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)",my_mem_counter
      !the order is obtained by removing all the contracted indices from the right
      !hand side of the contraction string and then find the necessary ordering
      !pattern to match the left hand side
      order = [2,1,3]
      call tensor_contract(1.0D0,al,bl,[2,3],[3,2],2,0.0D0,c,order)

      print *,"LOCAL: get the norm of the result tensor", my_mem_counter
      call print_norm(c,"NORM(c):",print_=.true.)

      print *,"LOCAL: free the tensors",my_mem_counter
      call tensor_free(c)

#ifdef VAR_MPI
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !THIS IS THE MASTER DRIVEN MPI DEPENDENT EXECUTION FOR THE SAME CONTRACTION!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if( nnod > 1 )then

         !A parallel distributed tensor in a master-slave type of parallel phase is
         !initialized as follows:
         call tensor_minit(a, [i,j,k],   3, atype="TDAR")
         call tensor_minit(b, [l,k,j,m], 4, atype="TDAR")
         call tensor_minit(c, [l,i,m],   3, atype="TDAR")

         !We can convert the previous dense tensors to parallel distributed tensors
         call tensor_convert(al%elm1,a)
         call tensor_convert(bl%elm1,b)

      endif
#endif

      !Free the local tensors
      call tensor_free(al)
      call tensor_free(bl)

#ifdef VAR_MPI
      if( nnod > 1 )then

         !To make sure that the data is stored in the new containers, we can print
         !the norms of the tensors
         call print_norm(a,"NORM(a):",print_=.true.)
         call print_norm(b,"NORM(b):",print_=.true.)

         !again zero c
         call tensor_zero(c)


         !MASTER DRIVEN: simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)
         !the order is obtained by removing all the contracted indices from the right
         !hand side of the contraction string and then find the necessary ordering
         !pattern to match the left hand side
         order = [2,1,3]
         !The contraction now may (or may not) need the force_sync keyword to force
         !all the processes to complete the operation before exiting this routine
         call tensor_contract(1.0D0,a,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)
         !A synchronization may otherwise be obained by setting an explict
         !barrier in the user code and thereby allowing for some more
         !asynchronizity
         call job_to_slave( SLAVE_BARRIER )
         call mpi_barrier( comm, ierr )

         !To compare with the local tensor contraction we may print the norm again
         call print_norm(c,"NORM(c)",print_=.true.)

         ! Free the result tensor
         call tensor_free(c)

         !Tell the slaves to exit the slave routine, thereby identify the arrays
         !a and b on the slaves
         call job_to_slave( EXIT_SLAVE_ROUTINE )
         call mpi_bcast( a%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
         call mpi_bcast( b%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
      endif
#endif

   else

#ifdef VAR_MPI
      !THIS SIMULATES A SLAVE ROUTINE
      stay = .true.

      do while(stay)
         call job_to_slave(job)

         select case(job)
         case(GOTO_TENSOR_SLAVE)
            call pdm_tensor_slave
         case(SLAVE_BARRIER)
            call mpi_barrier(comm,ierr)
         case(EXIT_SLAVE_ROUTINE)
            stay =.false.
            addr = 0
            !This is how the tensors may me identified on the slaves
            call mpi_bcast( addr, nnod, MPI_INTEGER, root , comm, ierr )
            a = get_tensor_from_parr(addr(rank+1))
            call mpi_bcast( addr, nnod, MPI_INTEGER, root , comm, ierr )
            b = get_tensor_from_parr(addr(rank+1))
         case default
            print *,"This is a wrong exit"
            stay =.false.
            stop 0
         end select

      enddo

#else
      print "This is an error"
#endif

   endif

#ifdef VAR_MPI
   if( nnod > 1 )then
      !When moving from a master-slave based phase to a part of the code where the
      !nodes have the same priority the acces type needs to be switched in the
      !following way:
      a%access_type = AT_ALL_ACCESS
      b%access_type = AT_ALL_ACCESS

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !THIS IS THE MPI DEPENDENT OPERATION FOR THE SAME CONTRACTION, WHEN THE SLAVES AND THE MASTER CALL IT AT THE SAME TIME!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      !Initialize a parallel distributed tensor in a phase where all processes work
      !together, call tensor_ainit instead of tensor_minit
      call tensor_ainit(c, [l,i,m],   3, atype="TDAR")

      !Once the initializaiton is done all the following routines shold work the
      !same way as before
      call tensor_zero(c)

      order = [2,1,3]
      call tensor_contract(1.0D0,a,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)

      call print_norm(c,"NORM(c)",print_=(rank==0))

      !Now we free all the pdm tensors
      call tensor_free(a)
      call tensor_free(b)
      call tensor_free(c)
   endif
#endif


   print *,"free the tensor interface", my_mem_counter
   call tensor_finalize_interface()

   print *,"current memory use:", my_mem_counter

#ifdef VAR_MPI
   deallocate(addr)
   call mpi_finalize(ierr)

   contains
   
   subroutine job_to_slave(job)
      implicit none
      integer :: job
      integer(kind=tensor_mpi_kind) :: ierr
      integer(kind=tensor_mpi_kind), parameter :: root = 0
      call mpi_bcast( job, 1_tensor_mpi_kind, MPI_INTEGER, root , MPI_COMM_WORLD, ierr )
   end subroutine job_to_slave


#endif


end program tensor_main
