!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains the tesing routines for the tensors
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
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

  !use Ttype_def_module
  use tensor_error_handler
  use tensor_pdm_operations_advanced_module
  use tensor_WorkingType_module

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

  integer, parameter :: TESTJOB_QUIT           = 125

  integer(tensor_long_int) :: mem_use

#ifdef VAR_MPI
#ifdef VAR_INT64
  integer(tensor_mpi_kind), parameter :: TMPII = MPI_INTEGER8
#else
  integer(tensor_mpi_kind), parameter :: TMPII = MPI_INTEGER
#endif
#endif

  contains

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: tensor example contractions
  !Output:
  !       -success: is the test a success
  function tensor_example_contraction() result(success)
     implicit none
     logical :: success
     !This is my internal memory counter in bytes, keeping track of all allocd mem
     !in the user code
     integer(8) :: my_mem_counter
     integer :: order(3)
     type(tensor)    :: al, bl
     type(tensor)    :: a, b ,c
     integer         :: i, j, k, l, m, counter1, counter2
     integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
     logical :: stay
     integer :: job
     integer, parameter :: GOTO_TENSOR_SLAVE  = 601
     integer, parameter :: SLAVE_BARRIER      = 737
     integer, parameter :: EXIT_SLAVE_ROUTINE = 35
     integer(4), pointer :: addr(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     real(tensor_dp) :: norm_ref, norm_test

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
     
     if( rank == 0 )then
        call mpi_bcast(TESTJOB_EXAMPLE,1_tensor_mpi_kind,TMPII,root,MPI_COMM_WORLD,ierr)
     endif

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
        call tensor_init(al, [i,j,k]   )
        call tensor_init(bl, [l,k,j,m] )
        call tensor_init(c,  [l,i,m]   )

        print *,"LOCAL: simple tensor data",my_mem_counter
        call tensor_random(al)
        call tensor_random(bl)
        call tensor_zero(c)

        print *,"NORM(al):", tensor_norm(al)
        print *,"NORM(bl):", tensor_norm(bl)


        print *,"LOCAL: simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)",my_mem_counter
        !the order is obtained by removing all the contracted indices from the right
        !hand side of the contraction string and then find the necessary ordering
        !pattern to match the left hand side

        call tensor_contract(c,"foo(fim) = beta*foo(fim) + alpha * A(i,j,foo) * B(f,foo,j,m)",al,bl,alpha=1.0D0,beta=0.0D0)

        print *,"LOCAL: get the norm of the result tensor", my_mem_counter
        call print_norm(c,"NORM(c):",print_=.true.)
        call print_norm(c,norm_ref)

        print *,"LOCAL: free the tensors",my_mem_counter
        call tensor_free(c)

#ifdef VAR_MPI
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !THIS IS THE MASTER DRIVEN MPI DEPENDENT EXECUTION FOR THE SAME CONTRACTION!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if( nnod > 1 )then

           !A parallel distributed tensor in a master-slave type of parallel phase is
           !initialized as follows:
           call tensor_minit(a, [i,j,k],   Ttype=TT_TiledDistributedTensor)
           call tensor_minit(b, [l,k,j,m], Ttype=TT_TiledDistributedTensor)
           call tensor_minit(c, [l,i,m],   Ttype=TT_TiledDistributedTensor)

           !We can convert the previous dense tensors to parallel distributed tensors
           call tensor_convert(al%p%p,a)
           call tensor_convert(bl%p%p,b)

           ! contraction with b dense
           call tensor_contract(c,"C(fim) = beta*C(fim) + alpha * A(ijk) * B(fkjm)",a,bl,alpha=1.0D0,beta=0.0D0,force_sync=.true.)
           call print_norm(c,"NORM(c td1)",print_=.true.)
           call print_norm(c,norm_test)
           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)

           ! contraction with a dense
           call tensor_contract(c,"C(fim) = beta*C(fim) + alpha * A(ijk) * B(fkjm)",al,b,alpha=1.0D0,beta=0.0D0,force_sync=.true.)
           !call tensor_contract(1.0D0,al,b,[2,3],[3,2],2,0.0D0,c,order,force_sync=.true.)
           call print_norm(c,"NORM(c td1)",print_=.true.)
           call print_norm(c,norm_test)
           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)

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
           !call tensor_contract(c,"C(fim) = A(ijk) * B(fkjm)",a,b,force_sync=.true.)
           !A synchronization may otherwise be obained by setting an explict
           !barrier in the user code and thereby allowing for some more
           !asynchronizity
           call job_to_slave( SLAVE_BARRIER )
           call mpi_barrier( comm, ierr )

           !To compare with the local tensor contraction we may print the norm again
           call print_norm(c,"NORM(c td3)",print_=.true.)
           call print_norm(c,norm_test)
           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)

           ! Free the result tensor
           call tensor_free(c)

           !Tell the slaves to exit the slave routine, thereby identify the arrays
           !a and b on the slaves
           call job_to_slave( EXIT_SLAVE_ROUTINE )
           !call mpi_bcast( a%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
           !call mpi_bcast( b%addr_p_arr, nnod, MPI_INTEGER, root , comm, ierr )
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
           case default
              print *,"This is a wrong exit"
              stay =.false.
              stop 2
           end select

        enddo

#else
        print *,"This should never happen"
        success = .false.
#endif

     endif

#ifdef VAR_MPI
     if( nnod > 1 )then
        !This is how the tensors may me identified on the slaves
        call tensor_switch_access(a)
        call tensor_switch_access(b)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !THIS IS THE MPI DEPENDENT OPERATION FOR THE SAME CONTRACTION, WHEN THE SLAVES AND THE MASTER CALL IT AT THE SAME TIME!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        !Initialize a parallel distributed tensor in a phase where all processes work
        !together, call tensor_ainit instead of tensor_minit
        call tensor_ainit(c, [l,i,m], Ttype=TT_TiledDistributedTensor)

        !Once the initializaiton is done all the following routines shold work the
        !same way as before
        call tensor_zero(c)

        order = [2,1,3]
        call tensor_contract(c,"C(fim) = A(ijk) * B(fkjm)",a,b,force_sync=.true.)

        call print_norm(c,"NORM(c td4)",print_=(rank==0))
        call print_norm(c,norm_test)
        if( rank == 0 )then
           success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)
        endif

        !Now we free all the pdm tensors
        call tensor_free(a)
        call tensor_free(b)
        call tensor_free(c)

        call tensor_ainit(a, [i,k],    Ttype=TT_DenseReplicatedTensor)
        call tensor_ainit(b, [i,j,k,l],Ttype=TT_TiledDistributedTensor,tdim=[i/2,j/2,k/2,l/2])
        call tensor_ainit(c, [l,j],    Ttype=TT_TiledDistributedTensor,tdim=[l/2,j/2])

        call tensor_random(a)
        call tensor_random(b)
        call tensor_random(c)

        call tensor_contract(c,"C(lj) = A(ik) * B(ijkl)",a,b,force_sync=.true.)

        call tensor_free(a)
        call tensor_free(b)
        call tensor_free(c)

        call tensor_ainit(a, [i],   Ttype=TT_DenseTensor)
        call tensor_ainit(b, [j],   Ttype=TT_DenseTensor)
        call tensor_ainit(c, [j,i], Ttype=TT_TiledDistributedTensor,tdim=[i/2,j/2])

        do counter1 = 1,i
           call tensor_set_elm(a,[counter1],dble(counter1))
        enddo
        do counter1 = 1,j
           call tensor_set_elm(b,[counter1],dble(counter1))
        enddo
        norm_ref = 0
        do counter1 = 1,i
           do counter2 = 1,j
              norm_ref = norm_ref + dble((counter1*counter2)**2)
           enddo
        enddo
        norm_ref = sqrt(norm_ref)

        call tensor_contract(c,"C(ji) = A(i) * B(j)",a,b,force_sync=.true.)

        call print_norm(c,norm_test)
        success = success .and. (abs(norm_test-norm_ref)/norm_ref<1.0D-12)

        call tensor_free(a)
        call tensor_free(b)
        call tensor_free(c)
     endif
#endif


     print *,"free the tensor interface", my_mem_counter
     call tensor_finalize_interface()

     print *,"current memory use:", my_mem_counter, success

#ifdef VAR_MPI
     deallocate(addr)
     !call mpi_finalize --> here it is done after the routine

     contains

     ! Send a job to the slaves
     subroutine job_to_slave(job)
        implicit none
        integer :: job
        integer(tensor_mpi_kind) :: ierr
        integer(tensor_mpi_kind), parameter :: root = 0
        call mpi_bcast( job, 1_tensor_mpi_kind, TMPII, root , MPI_COMM_WORLD, ierr )
     end subroutine job_to_slave

#endif


  end function tensor_example_contraction

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor basic type de/allocation
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_Ttypes(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4, T5, T6
    integer, parameter :: mode = 3
    integer, parameter :: d1   = 24
    integer, parameter :: d2   = 5
    integer, parameter :: d3   = 3
    integer :: i,j,k
    real(tensor_dp)    :: c, reference1, reference2, check1, check2
    real(tensor_dp)    :: reference3,check3
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0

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
    call tensor_init_dense(T1,[d1,d2,d3])
    c = 0.0d0
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             c = c + 1.0d0
             call tensor_set_elm(T1,[i,j,k],c)
             if( i==2.and.j==2.and.k==1) reference1 = c
             if( i==1.and.j==2.and.k==3)then
                call tensor_set_elm(T1,[i,j,k],-1.0d0*c)
                reference2 = -1.0d0*c
             endif
          enddo
       enddo
    enddo
    check1  = tensor_get_elm(T1,[2,2,1])
    check2  = tensor_get_elm(T1,[1,2,3])
    success = (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,"DenseTensor: Have an element",check1,check2,tensor_norm(T1)
    call tensor_free(T1)

    !Test TiledTensor allocation and element setting
    call tensor_init_Tiled(T1,[d1,d2,d3])
    c = 0.0d0
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             c = c + 1.0d0
             call tensor_set_elm(T1,[i,j,k],c)
             if( i==1.and.j==2.and.k==3)then
                call tensor_set_elm(T1,[i,j,k],-1.0d0*c)
             endif
          enddo
       enddo
    enddo
    check1  = tensor_get_elm(T1,[2,2,1])
    check2  = tensor_get_elm(T1,[1,2,3])
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,"TiledTensor: Have an element",check1,check2,tensor_norm(T1)
    call tensor_free(T1)

#ifdef VAR_MPI
    !Test TiledReplicatedTensor allocation and element setting, master
    if( rank == 0 )then
       call tensor_minit_TiledDistributed(T1,[d1,d2,d3],tdim=[d1/2+1,d2/3+1,d3/4+1])
       c = 0.0d0
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 1.0d0
                call tensor_set_elm(T1,[i,j,k],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_set_elm(T1,[i,j,k],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
       check1  = tensor_get_elm(T1,[2,2,1])
       check2  = tensor_get_elm(T1,[1,2,3])
       success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
       print *,rank,"TiledDistributedTensor: master Have an element",check1,check2
       call mpi_bcast(TESTJOB_NEWTYPES,1_tensor_mpi_kind,TMPII,root,MPI_COMM_WORLD,ierr)
    endif

    ! get slaves and wait for them to perform the same tests
    call tensor_switch_access(T1)

    call tensor_print_tiles(T1)

    ! all at the same time
    check1  = tensor_get_elm(T1,[2,2,1])
    check2  = tensor_get_elm(T1,[1,2,3])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,rank,"TiledDistributedTensor: all1 Have an element",check1,check2,tensor_norm(T1),success
    call tensor_free(T1)

    call tensor_ainit_TiledDistributed(T1,[d1,d2,d3],tdim=[1,1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    if( rank == 0 )then
       c = 0.0d0
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 1.0d0
                call tensor_set_elm(T1,[i,j,k],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_set_elm(T1,[i,j,k],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
    endif
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    check1  = tensor_get_elm(T1,[2,2,1])
    check2  = tensor_get_elm(T1,[1,2,3])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    success = success .and. (abs(check1-reference1)<1.0d-12) .and. (abs(check2-reference2)<1.0d-12)
    print *,rank,"TiledDistributedTensor: all2 Have an element",check1,check2,success


    !Now try a tiled tiled multiplication
    call tensor_ainit_TiledDistributed(T2,[d3,d1,d2],tdim=[1,1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    if( rank == 0 )then
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                call random_number(c)
                call tensor_set_elm(T2,[k,i,j],c)
                if( i==1.and.j==2.and.k==3)then
                   call tensor_set_elm(T2,[k,i,j],-1.0d0*c)
                endif
             enddo
          enddo
       enddo
    endif

    call tensor_ainit_TiledDistributed(T3,[d1,d1],tdim=[1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)
    print *,"global copy of T2",tensor_norm(T2)


    !call tensor_contract(1.0E0_tensor_dp,T1,T2,[2,3],[3,1],2,0.0E0_tensor_dp,T3,force_sync=.true.)
    call tensor_contract(T3,'T3(ij) = T1(ikl) * T2(ljk)',T1,T2,force_sync=.true.)

    call tensor_print_tiles(T3)

    reference3 = tensor_norm(T3)

    !Now try a tiled tiled multiplication
    call tensor_init_dense(T4,[d3,d1,d2])
    do k = 1, d3
       do j = 1, d2
          do i = 1,d1
             call tensor_set_elm(T4,[k,i,j],tensor_get_elm(T2,[k,i,j]))
          enddo
       enddo
    enddo

    call mpi_barrier(MPI_COMM_WORLD, ierr)

    call tensor_free(T2)

    call tensor_contract(T3,'T3(ij) = beta*T3(ij) + T3T1T3(ikl) *  T5(ljk)',T1,T4,force_sync=.true.,beta=0.0d0)
    !call tensor_contract(1.0E0_tensor_dp,T1,T4,[2,3],[3,1],2,0.0E0_tensor_dp,T3,force_sync=.true.)

    check3 = tensor_norm(T3)

    success = success .and. (abs(check3-reference3)/abs(reference3)<1.0d-12)
    print *,rank,"TiledDistributedTensor: contract 1",reference3,check3, success

    call tensor_ainit_TiledDistributed(T5,[d1,d1],tdim=[1,1])
    call mpi_barrier(MPI_COMM_WORLD, ierr)

    call tensor_contract(T5,'T5(ji) = T4(ljk) T1(ikl) ',T4,T1,force_sync=.true.)
    !call tensor_contract(1.0E0_tensor_dp,T4,T1,[3,1],[2,3],2,0.0E0_tensor_dp,T5,force_sync=.true.)

    do j = 1, d1
       do i = 1,d1
          success = success .and. ( abs((tensor_get_elm(T3,[i,j]) - &
             &tensor_get_elm(T5,[j,i]))/tensor_get_elm(T3,[i,j])) < 1.0d-12 )
       enddo
    enddo

    check3 = tensor_norm(T5)

    success = success .and. (abs(check3-reference3)/abs(reference3)<1.0d-12)
    print *,rank,"TiledDistributedTensor: contract 2",reference3,check3, success

    call tensor_free(T4)

    call tensor_switch_access(T1)
    call tensor_switch_access(T3)
    call tensor_switch_access(T5)

    if( rank == 0 )then
       call tensor_free(T1)
       call tensor_free(T3)
       call tensor_free(T5)
    endif

#endif

  end function test_Ttypes

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_ddot all access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_ddot(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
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

    call tensor_init_Dense(T1,[d1,d2,d3,d4])
    call tensor_init_Dense(T2,[d3,d2,d4,d1])

    call tensor_zero(T1)
    call tensor_zero(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_set_elm(T1,[i,j,k,l],c)
                call tensor_set_elm(T2,[k,j,l,i],d)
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
    call tensor_ainit_TiledDistributed(T3,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_ainit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])

    call tensor_convert(T1%p%p,T3)
    call tensor_convert(T2%p%p,T4)

    call tensor_barrier(.false.)

    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                if(abs(tensor_get_elm(T1,[i,j,k,l]) - tensor_get_elm(t3,[i,j,k,l]))&
                   &/abs(tensor_get_elm(T1,[i,j,k,l])) > 1.0d-12)then
                   success = .false.
                endif
                if(abs(tensor_get_elm(T2,[k,j,l,i]) - tensor_get_elm(t4,[k,j,l,i]))&
                   &/abs(tensor_get_elm(T2,[k,j,l,i])) > 1.0d-12)then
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

    call tensor_free(T2)
    call tensor_free(T1)

#ifdef VAR_MPI
    check1 = tensor_ddot(T3,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: ddot",check1

    call tensor_free(T3)
    call tensor_free(T4)
#endif

  end function test_tensor_ddot

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_ddot master access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_ddot_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp), external :: ddot


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.

    call tensor_init_Dense(T1,[d1,d2,d3,d4])
    call tensor_init_Dense(T2,[d3,d2,d4,d1])

    call tensor_zero(T1)
    call tensor_zero(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_set_elm(T1,[i,j,k,l],c)
                call tensor_set_elm(T2,[k,j,l,i],d)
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
    call tensor_minit_TiledDistributed(T3,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_minit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])

    call tensor_zero(T3)
    call tensor_zero(T4)

    call tensor_convert(T1%p%p,T3)
    call tensor_convert(T2%p%p,T4)

    call tensor_barrier(.true.)

    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                if(abs(tensor_get_elm(T1,[i,j,k,l]) - tensor_get_elm(t3,[i,j,k,l]))&
                   &/abs(tensor_get_elm(T1,[i,j,k,l])) > 1.0d-12)then
                   success = .false.
                endif
                if(abs(tensor_get_elm(T2,[k,j,l,i]) - tensor_get_elm(t4,[k,j,l,i]))&
                   &/abs(tensor_get_elm(T2,[k,j,l,i])) > 1.0d-12)then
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

    call tensor_free(T2)
    call tensor_free(T1)

#ifdef VAR_MPI
    check1 = tensor_ddot(T3,T4,order=[3,2,4,1])

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: ddot",check1

    call tensor_free(T3)
    call tensor_free(T4)
#endif

  end function test_tensor_ddot_master

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_add all access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_add(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
    type(tensor) :: TT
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1, pre2, x


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    pre1=0
    pre2=0
    do while (pre1.LE.pre2)
      call random_number(pre1)
      call random_number(pre2)
    enddo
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

    call tensor_ainit(T1,[d1,d2,d3,d4],local=(nnod==1),Ttype=TT_DenseReplicatedTensor)
    call tensor_ainit(T2,[d3,d2,d4,d1],Ttype=TT_DenseTensor)

    call tensor_zero(T1)
    call tensor_zero(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_set_elm(T1,[i,j,k,l],c)
                call tensor_set_elm(T2,[k,j,l,i],d)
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

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: add            ",check1

#ifdef VAR_MPI
    call tensor_ainit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.false.)

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: add                ",check1

    call tensor_ainit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: add                ",check1

    call tensor_ainit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: add ",check1

    call tensor_free(T4)
#endif

    call tensor_free(T2)
    call tensor_free(T1)

  end function test_tensor_add

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_add master access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_add_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
    type(tensor) :: TT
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1, pre2, x

    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
#ifdef VAR_MPI
    comm = MPI_COMM_WORLD
    call mpi_comm_rank(comm,rank,ierr)
    call mpi_comm_size(comm,nnod,ierr)
#endif

    call random_number(pre1)
    call random_number(pre2)
    call random_number(x)

    call tensor_minit(T1,[d1,d2,d3,d4],local=(nnod==1),Ttype=TT_DenseReplicatedTensor)
    call tensor_minit(T2,[d3,d2,d4,d1],Ttype=TT_DenseTensor)

    call tensor_random(T1)
    call tensor_random(T2)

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

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: add            ",check1

#ifdef VAR_MPI
    call tensor_minit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.true.)

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: add                ",check1

    call tensor_minit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_add(TT,pre2,T2,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: add                ",check1

    call tensor_minit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_add(TT,pre2,T4,a=pre1,order=[3,2,4,1])
    check1 = tensor_norm(TT,x=x)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: add ",check1

    call tensor_free(T4)
#endif

    call tensor_free(T2)
    call tensor_free(T1)

  end function test_tensor_add_master

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_hmul all access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_hmul(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
    type(tensor) :: TT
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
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

    call tensor_init_dense(T1,[d1,d2,d3,d4])
    call tensor_init_dense(T2,[d3,d2,d4,d1])

    call tensor_zero(T1)
    call tensor_zero(T2)
    c = 0.0D0
    d = 0.0D0
    do l = 1, d4
       do k = 1, d3
          do j = 1, d2
             do i = 1,d1
                c = c + 0.0001D0
                d = d - 0.0001D0 
                call tensor_set_elm(T1,[i,j,k,l],c)
                call tensor_set_elm(T2,[k,j,l,i],d)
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

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: hmul            ",check1

#ifdef VAR_MPI
    call tensor_ainit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.false.)

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: hmul                ",check1

    call tensor_ainit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: hmul               ",check1

    call tensor_ainit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.false.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: hmul",check1

    call tensor_free(T4)
#endif

    call tensor_free(T2)
    call tensor_free(T1)

  end function test_tensor_hmul

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor_hmul master access
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_hmul_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1, T2, T3, T4
    type(tensor) :: TT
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
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.
    call random_number(pre1)

    call tensor_init_dense(T1,[d1,d2,d3,d4])
    call tensor_init_dense(T2,[d3,d2,d4,d1])

    call tensor_random(T1)
    call tensor_random(T2)

    allocate(buf(d1*d2*d3*d4))

    call array_reorder_4d(1.0D0,T1%p%p,d1,d2,d3,d4,[3,2,4,1],0.0D0,buf)
    reference1 = 0.0D0
    do i = 1, size(buf)
       reference1 = reference1 + (pre1*buf(i)*T2%p%p(i))**2
    enddo
    reference1 = sqrt(reference1)
    print *,rank,"Reference:                  ",reference1
    deallocate(buf)

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"DenseTensor: hmul            ",check1

#ifdef VAR_MPI
    call tensor_minit_TiledDistributed(T4,[d3,d2,d4,d1],tdim=[7,6,8,5])
    call tensor_convert(T2%p%p,T4)
    call tensor_barrier(.true.)

    call tensor_init_dense(TT,[d1,d2,d3,d4])
    call tensor_convert(T1%p%p,TT)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 1: hmul                ",check1

    call tensor_minit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"Mixed 2: hmul               ",check1

    call tensor_minit_TiledDistributed(TT,[d1,d2,d3,d4],tdim=[5,6,7,8])
    call tensor_convert(T1%p%p,TT)
    call tensor_barrier(.true.)

    call tensor_hmul(pre1,TT,T2,order=[3,2,4,1])
    check1 = tensor_norm(TT)
    call tensor_free(TT)

    success = success .and. (abs(check1-reference1)/abs(check1)<1.0d-12)
    print *,rank,"TiledDistributedTensor: hmul",check1

    call tensor_free(T4)
#endif

    call tensor_free(T2)
    call tensor_free(T1)

  end function test_tensor_hmul_master

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: test tensor IO
  !Input:
  !       -fu_out: file unit for the output (6=stdout)
  !Output:
  !       -success: is the test a success
  function test_tensor_read_write_master(fu_out) result(success)
    implicit none
    logical :: success

    integer, intent(in) :: fu_out
    type(tensor) :: T1
    type(tensor)     :: TA
    integer, parameter :: mode = 4
    integer, parameter :: d1   = 20
    integer, parameter :: d2   = 3
    integer, parameter :: d3   = 4
    integer, parameter :: d4   = 5
    !integer, parameter :: d2   = 23
    !integer, parameter :: d3   = 24
    !integer, parameter :: d4   = 15
    integer :: i,j,k,l
    real(tensor_dp)    :: reference1, check1, check2
    integer(tensor_mpi_kind) :: ierr,comm,rank,nnod
    integer(tensor_mpi_kind), parameter :: root=0
    real(tensor_dp), pointer  :: buf(:)
    real(tensor_dp) :: pre1
    character(tensor_name_length) :: fname, label
    type(tensor_Ext_Fhandle)      :: fh


    rank = 0
    nnod = 1
    comm = tensor_comm_null
    success = .true.

    write(label,*)"This Is My IÅTest Tensor"
    ! Dense tensor read write
    call tensor_init(TA,[d1,d2,d3,d4])
    call tensor_set_label(TA,label)
    call tensor_random(TA)
    reference1 = tensor_norm(TA)
    fname = tensor_get_filename(TA)
    print *,"TEST:",reference1,"  in Tensor : ",trim(tensor_get_label(TA))," with filename:",trim(fname)

    ierr = tensor_write(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"writing dense failed"

    call tensor_zero(TA)

    ierr = tensor_read(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading dense failed"

    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"dense norm wrong",check1,reference1

    call tensor_free(TA)

    ! Read the file of the original tensor into a tiled format
    call tensor_init(TA,[d1,d2,d3,d4],tdim=[4,5,6,7],Ttype=TT_TiledTensor)
    call tensor_zero(TA)

    ierr = tensor_read(TA,fname=fname); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading tiled failed"

    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"tiled norm wrong: ", check1,reference1

    ierr = tensor_write(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"writing tiled failed"

    call tensor_free(TA)

    ! Use an external file handle for reading the info
    call tensor_Ext_Fhandle_init(fh,fname,tensor_name_length+(mode+1)*8,label=label)

    call tensor_init(TA,[d1,d2,d3,d4],tdim=[5,4,3,2],Ttype=TT_TiledTensor)
    ierr = tensor_read(TA,fname=fname); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading tiled ext_fh failed"
    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"tiled ext_fh norm wrong"
    call tensor_free(TA)

#ifdef VAR_MPI
    call tensor_init(TA,[d1,d2,d3,d4],tdim=[7,3,2,4],Ttype=TT_TiledTensor,Atype=AT_Master)
    ierr = tensor_read(TA,label=label); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading tiled distributed failed"

    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"tiled distributed norm wrong"

    ! Overwrite the file with MPI IO
    ierr = tensor_write(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"writing tiled distributed failed"

    call tensor_free(TA)

    call tensor_init(TA,[d1,d2,d3,d4],tdim=[2,8,1,5],Ttype=TT_TiledTensor,Atype=AT_Master)
    ierr = tensor_read(TA,ext_file=fh); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading tiled ext_fh distributed failed"

    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"tiled ext_fh distributed norm wrong"

    call tensor_free(TA)
#endif

    ! READ the file one last time to check the format and then delete it
    call tensor_init(TA,[d1,d2,d3,d4])
    call tensor_set_label(TA,label)
    ierr = tensor_read(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"reading dense final failed"
    check1 = tensor_norm(TA); success = success .and. (abs(reference1-check1)/abs(reference1)<1.0d-12)
    if(abs(reference1-check1)/abs(reference1)>1.0d-12) print *,"dense norm final wrong",check1,reference1
    ! Delete file before freeing the tensor
    ierr = tensor_delete_file(TA); success = success .and. (ierr==0)
    if(ierr/=0) print *,"delete file failed"
    call tensor_free(TA)

    call tensor_Ext_Fhandle_free(fh)

  end function test_tensor_read_write_master

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: tensor tester slave routine
  !Input:
  !       -nr:   the test nr
  !       -comm: the communicator
  !Output:
  !       -success: is the test a success
  function run_test_nr(nr,comm,opt_quit) result(success)
     implicit none
     integer :: nr
     integer(tensor_mpi_kind), intent(in)  :: comm
     logical, intent(inout), optional :: opt_quit
     integer(tensor_mpi_kind) :: rank,nnod,ierr
     logical :: success
#ifdef VAR_MPI
     call mpi_comm_rank(comm,rank,ierr)
     call mpi_comm_size(comm,nnod,ierr)
#endif

     select case(nr)
!     case(TESTJOB_OVERALL_STRUCT)
!        success = test_tensor_struct(6)
     case(TESTJOB_EXAMPLE)
        success = tensor_example_contraction()
     case(TESTJOB_REORDERINGS)
        success = test_array_reorderings(6)
     case(TESTJOB_NEWTYPES)
        success = test_Ttypes(6)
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
     case(TESTJOB_READ_WRITE)
        success = test_tensor_read_write_master(6)

     case(MAINTENANCE_JOB_INIT)
        call test_init_tensor(comm)
        success = .true.
     case(MAINTENANCE_JOB_SLAVE)
        call pdm_tensor_slave
        success = .true.
     case(MAINTENANCE_JOB_FREE)
        call test_free_tensor(comm)
        success = .true.

     case(TESTJOB_QUIT)
        if(.not.present(opt_quit))then
           print *,"ERROR(run_test_nr): invalid job ID for MASTER"
           stop 1
           success = .false.
        endif
        opt_quit = .true.
        success = .true.
     case default
        print *,"ERROR(tensor_tester_slave): invalid job ID"
        stop 1
        success = .false.
     end select

  end function run_test_nr


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: tensor tester slave routine
  !Input:
  !       -comm: the communicator
  subroutine tensor_tester_slave(comm)
     implicit none
     integer(tensor_mpi_kind), intent(in) :: comm
#ifdef VAR_MPI
     integer(tensor_mpi_kind), parameter  :: root = 0
     integer(tensor_mpi_kind) :: ierr, rank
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

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: initialize the tensor interface for the tensor tester
  !Input:
  !       -comm: the communicator on which the tensor interface 
  !             is to be initialized
  subroutine test_init_tensor(comm)
     implicit none
     integer(tensor_mpi_kind), intent(in) :: comm
     integer(tensor_mpi_kind),parameter :: root=0
     integer(tensor_mpi_kind) :: ierr,rank,nnod
#ifdef VAR_MPI
     call mpi_comm_rank(comm,rank,ierr); call mpi_comm_size(comm,nnod,ierr)
     if( rank == 0 .and. nnod>1)then
        call mpi_bcast(MAINTENANCE_JOB_INIT,1_tensor_mpi_kind,TMPII,root,comm,ierr)
     endif

     call tensor_initialize_interface(comm,pdm_slaves_signal=MAINTENANCE_JOB_SLAVE,mem_ctr=mem_use)

     call mpi_barrier(comm,ierr)
#else
     call tensor_initialize_interface(comm,mem_ctr=mem_use)
#endif
  end subroutine test_init_tensor

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   late 2015
  !Intent: finalize the tensor interface for the tensor tester
  !Input:
  !       -comm: the communicator on which the tensor interface
  !              is to be freed
  subroutine test_free_tensor(comm)
     implicit none
     integer(tensor_mpi_kind), intent(in) :: comm
     integer(tensor_mpi_kind), parameter  :: root=0
     integer(tensor_mpi_kind) :: ierr,rank,nnod
#ifdef VAR_MPI
     call mpi_comm_rank(comm,rank,ierr); call mpi_comm_size(comm,nnod,ierr)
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


