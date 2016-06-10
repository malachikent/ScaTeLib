!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Author:   Patrick Ettenhuber (pettenhuber@gmail.com)
! Date:     June, 2015
! File:     This file contains coupled cluster specific operations
! License : This file is subject to all the licensing conditions under which
!           ScaTeLib is distributed
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module tensor_pdm_operations_cc_module
  use,intrinsic :: iso_c_binding,only:c_f_pointer,c_loc,c_ptr

  use get_idx_mod
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_mpi_binding_module
  use tensor_bg_buf_module
  use tensor_buffer_handling_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_type_allocator_module
  use tensor_tiledtensor_type_module
  use tensor_densetensor_type_module
  use tensor_type_def_module
  use tensor_error_handler

#ifdef VAR_MPI
  use TiledDistributedTensor_get_tile_module
#endif

  use tensor_basic_module
  use tensor_pdm_basic_module
  use tensor_pdm_jobs_module
  
  use tensor_pdm_operations_simple_module
  use tensor_pdm_operations_advanced_module
  use tensor_WorkingType_module


  !interface tensor_extract_eos_indices
  !   module procedure tensor_extract_eos_indices_tensor,tensor_extract_eos_indices_tensor
  !end interface tensor_extract_eos_indices

  public :: get_cc_energy_parallel
  public :: lspdm_extract_eos_indices_virt
  public :: lspdm_extract_eos_indices_occ
  public :: lspdm_extract_decnp_indices_virt
  public :: lspdm_extract_decnp_indices_occ
  public :: precondition_doubles_parallel
  public :: precondition_doubles_unrest_parallel
  public :: get_fragment_cc_energy_parallel
  public :: get_rpa_energy_parallel
  public :: get_sosex_cont_parallel
  public :: lspdm_get_combined_SingleDouble_amplitudes
  public :: get_starting_guess
  public :: lspdm_get_starting_guess
  public :: TiledDistributedTensor_extract_eos_occ
  public :: TiledDistributedTensor_extract_eos_virt
  public :: TiledDistributedTensor_get_rpa_energy_parallel
  public :: TiledDistributedTensor_get_starting_guess
  public :: PDMget_cc_energy_parallel
  public :: TiledDistributedTensor_precondition_doubles

  private

  contains

  !> \author Patrick Ettenhuber
  !> \date December 2012, modified several times afterwards
  !> \brief calculate aos cc energy in parallel (PDM)
  function get_cc_energy_parallel(t2,gmo,t1,buf,pref) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> singles amplitudes, optional so that an MP2 contribution can be calculated
     type(tensor), intent(inout),optional :: t1
     type(buffer_spec), intent(inout), optional :: buf
     real(tensor_dp) :: Ec
     real(tensor_dp), intent(in),optional :: pref
     class(BasicTensor), pointer :: g,O,T
     call tensor_stack_push("get_cc_energy_parallel")
#ifdef VAR_MPI

     g => gmo%p
     T => t2%p
     if(present(t1))then
        O => t1%p
     else
        O => null()
     endif

     Ec = 0.0E0_tensor_dp

     select type(g)
     type is (TiledDistributedTensor)
     select type (T)
     type is (TiledDistributedTensor)
      
      if(present(pref))then
        if(present(t1))then

           select type (O)
           class is (DenseReplicatedTensor)

              Ec = PDMget_cc_coulomb_energy_parallel(T,g,t1=O,buf=buf,pref=pref)

           class default

              call tensor_status_quit("Singles need to be type DenseTensor",7353)

           end select

        else

           Ec = PDMget_cc_coulomb_energy_parallel(T,g,buf=buf,pref=pref)

        endif
      else
        if(present(t1))then

           select type (O)
           class is (DenseReplicatedTensor)

              Ec = PDMget_cc_energy_parallel(T,g,t1=O,buf=buf)

           class default

              call tensor_status_quit("Singles need to be type DenseTensor",7353)

           end select

        else

           Ec = PDMget_cc_energy_parallel(T,g,buf=buf)

        endif
      endif
     end select
     end select

#else

     Ec = 0.0E0_tensor_dp

#endif
     call tensor_stack_pop()
  end function get_cc_energy_parallel

#ifdef VAR_MPI
  !> \author Dmytro Bykov
  !> \date May 2016, modified from Patrick to get UNREST functionality
  !> \brief calculate cc coulomb energy in parallel (PDM)
  function PDMget_cc_coulomb_energy_parallel(t2,gmo,t1,buf,pref) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(TiledDistributedTensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(TiledDistributedTensor), intent(in) :: t2
     !> singles amplitudes, optional so that an MP2 contribution can be calculated
     class(DenseReplicatedTensor), intent(inout), optional :: t1
     type(buffer_spec),            intent(inout), optional :: buf
     real(tensor_dp),              intent(in),    optional :: pref

     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t2tile(:,:,:,:),gmotile(:,:,:,:),gmotile1d(:)
     real(tensor_dp),pointer :: gmo_tile(:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj,gmo_ts
     integer :: gmo_ctidx(gmo%mode), gmo_ctdim(gmo%mode), cbuf
     real(tensor_dp), pointer :: gmo_ctile_buf(:,:),gmo_ctile(:,:,:,:)
     integer(tensor_standard_int) :: gmo_ccidx
     real(tensor_dp), pointer :: t1p(:,:)
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: gmo_tile_buf(:,:), tmp(:)
#else
     real(tensor_dp), pointer :: gmo_tile_buf(:,:), tmp(:)
#endif
     integer :: nt,nbuffs,nbuffs_c
     integer(tensor_mpi_kind) :: mode
     integer(tensor_long_int) :: tiledim
     integer, pointer :: table_iajb(:,:), table_ibja(:,:)
     integer(tensor_mpi_kind), pointer :: reqC(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     type(buffer_spec) :: buf_
     integer :: t1d(2)
     !integer, parameter, dimension(4) :: order_c   = [2,4,1,3]
     integer, parameter, dimension(4) :: order_c   = [1,2,3,4]
     logical :: calls
     !integer, parameter, dimension(4) :: order_e   = [4,2,1,3]
     call tensor_stack_push("PDMget_cc_coulomb_energy_parallel")
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     mode = MPI_MODE_NOCHECK

     !reorder gmo to have the same order as t2 - both coulomb and exchange parts
     do i=1,gmo%mode
        if(gmo%dims(order_c(i)) /= t2%dims(i))then
           call tensor_status_quit("the assumed sorting of the&
              & gmos and t2 amplitudes is incorrect",443)
        endif
     enddo
     
     if( present(buf) )then
        buf_ = buf
     else
        call tensor_buffer_spec_init(buf_)
     endif

     !Get the slaves to this routine
     calls = .false.
     if(call_slaves(t2) .and. call_slaves(gmo))then
     calls = .true.
     else if(.not.call_slaves(t2) .and. call_slaves(gmo))then
     call tensor_status_quit("wrong input",7353)
     else if(call_slaves(t2) .and. .not.call_slaves(gmo))then
     call tensor_status_quit("wrong input",7353)
     endif
     if(calls)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(present(t1))then
           call pdm_tensor_sync(JOB_GET_CC_ENERGY,t2,gmo,t1)
        else
           call pdm_tensor_sync(JOB_GET_MP2_ENERGY,t2,gmo)
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     nbuffs = 6
     if(mod(nbuffs,2)/=0) call tensor_status_quit("nbuffs must be an even number",3)


     nbuffs_c = nbuffs/2

     !call tensor_alloc_mem(gmo_tile_buf,int(gmo%tsize),int(nbuffs))
     call tensor_buffer_spec_set(buf_,[2_tensor_long_int*gmo%tsize*nbuffs], p1=tmp)
     gmo_tile_buf(1:gmo%tsize,1:nbuffs) => tmp

     if(present(t1))then
        t1d = t1%dims
        t1p(1:t1d(1),1:t1d(2)) => t1%p
     endif

     E1=0.0E0_tensor_dp
     E2=0.0E0_tensor_dp
     Ec=0.0E0_tensor_dp

     if( alloc_in_dummy )then
        call BasicTensor_lock_wins(gmo,'s',all_nodes = .true.)
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(reqC,nbuffs_c)
#endif
     endif

     !Preload nbuffs_c tiles
     do lt=1,min(nbuffs_c-1,t2%nlti)

        !get offset for global indices and tile indices for gmo
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           gmo_ctidx(order_c(j)) = o(j)
        enddo

        gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

        gmo_ts = product(gmo_ctdim)

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)

        !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))
#else
        if( .not. alloc_in_dummy )then
           call BasicTensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
        endif
        call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

     enddo

     !DO LOOP OVER LOCAL TILES OF T2
     do lt=1,t2%nlti

        !PREFETCH TILES
        nt = lt + nbuffs_c - 1
        if( nt <= t2%nlti )then
           !get offset for global indices and tile indices for gmo
           call get_midx(t2%ti(nt)%gt,o,t2%ntpm,t2%mode)
           do j=1,t2%mode
              gmo_ctidx(order_c(j)) = o(j)
           enddo

           gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

           gmo_ts = product(gmo_ctdim)

           cbuf = mod(nt,nbuffs_c) + 1

           gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)

           !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
           call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))
#else
           if( .not. alloc_in_dummy )then
              call BasicTensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
           endif
           call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif

        endif

        !get offset for global indices and tile indices for gmo
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           gmo_ctidx(order_c(j)) = o(j)
           o(j)=(o(j)-1)*t2%tdim(j)
        enddo

        gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

        gmo_ts = product(gmo_ctdim)

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_mpi_wait(reqC(cbuf))
#else
        if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
           call BasicTensor_flush_win(gmo, gtidx = int(gmo_ccidx))
#else
           call BasicTensor_flush_win(gmo, gtidx = int(gmo_ccidx), local = .false., only_owner=.true.)
#endif
        else
           call BasicTensor_unlock_win(gmo,int(gmo_ccidx))
        endif
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

#if defined(VAR_PTR_RESHAPE)
        gmo_ctile(1:gmo_ctdim(1),1:gmo_ctdim(2),1:gmo_ctdim(3),1:gmo_ctdim(4)) => gmo_tile_buf(1:,cbuf)
        t2tile(1:t2%ti(lt)%d(1),1:t2%ti(lt)%d(2),1:t2%ti(lt)%d(3),1:t2%ti(lt)%d(4)) => t2%ti(lt)%t
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        call c_f_pointer(c_loc(gmo_tile_buf(1,cbuf)),gmo_ctile,gmo_ctdim)
        call c_f_pointer(c_loc(t2%ti(lt)%t(1)),t2tile,t2%ti(lt)%d)
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        da = t2%ti(lt)%d(1)
        db = t2%ti(lt)%d(3)
        di = t2%ti(lt)%d(2)
        dj = t2%ti(lt)%d(4)
        !count over local indices
        !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t2tile,gmo_ctile,&
        !$OMP  da,db,di,dj,pref) PRIVATE(i,j,a,b) REDUCTION(+:E1,E2) COLLAPSE(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da
                   E2 = E2 + t2tile(a,i,b,j) * &
                      & pref *  gmo_ctile(a,i,b,j)
                 enddo 
              enddo
           enddo
        enddo
        !$OMP END PARALLEL DO

        if(present(t1))then
           !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t1p,gmo_ctile,&
           !$OMP  da,db,di,dj,pref) PRIVATE(i,j,a,b) REDUCTION(+:E1,E2) COLLAPSE(3)
           do j=1,dj
              do i=1,di
                 do b=1,db
                    do a=1,da
                        E1 = E1 + ( t1p(a+o(1),i+o(3))*t1p(b+o(2),j+o(4)) ) * &
                                  & pref * gmo_ctile(a,i,b,j)
                     enddo 
                  enddo
               enddo
            enddo
            !$OMP END PARALLEL DO
        endif
        t2tile    => null()
        gmo_ctile => null()
     enddo

     if( alloc_in_dummy )then
        call BasicTensor_unlock_wins(gmo,all_nodes = .true.)
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(reqC)
#endif
     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     if(present(t1))call tensor_mpi_reduce(E1,root,tensor_work_comm)
     if(calls)then
       call tensor_mpi_reduce(E2,root,tensor_work_comm)
     else
       call tensor_mpi_allreduce(E2,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     if(present(t1))then
        Ec=E1+E2
     else
        Ec=E2
     endif

     gmo_tile_buf => null()
     tmp          => null()
     call tensor_buffer_spec_unset(buf_)

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

     if( .not. present(buf) )then
        call tensor_buffer_spec_free(buf_)
     endif
#else
     Ec = 0.0E0_tensor_dp
#endif
     call tensor_stack_pop()
  end function PDMget_cc_coulomb_energy_parallel
#endif

#ifdef VAR_MPI
  !> \author Patrick Ettenhuber
  !> \date December 2012, modified several times afterwards
  !> \brief calculate aos cc energy in parallel (PDM)
  function PDMget_cc_energy_parallel(t2,gmo,t1,buf) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(TiledDistributedTensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(TiledDistributedTensor), intent(in) :: t2
     !> singles amplitudes, optional so that an MP2 contribution can be calculated
     class(DenseReplicatedTensor), intent(inout), optional :: t1
     type(buffer_spec),            intent(inout), optional :: buf

     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t2tile(:,:,:,:),gmotile(:,:,:,:),gmotile1d(:)
     real(tensor_dp),pointer :: gmo_tile(:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj,gmo_ts
     integer :: gmo_ctidx(gmo%mode), gmo_ctdim(gmo%mode), cbuf
     real(tensor_dp), pointer :: gmo_ctile_buf(:,:),gmo_ctile(:,:,:,:)
     integer :: gmo_etidx(gmo%mode), gmo_etdim(gmo%mode), ebuf
     integer(tensor_standard_int) :: gmo_ccidx, gmo_ecidx
     real(tensor_dp), pointer :: gmo_etile(:,:,:,:), t1p(:,:)
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: gmo_tile_buf(:,:), tmp(:)
#else
     real(tensor_dp), pointer :: gmo_tile_buf(:,:), tmp(:)
#endif
     integer :: nt,nbuffs,nbuffs_c, nbuffs_e
     integer(tensor_mpi_kind) :: mode
     integer(tensor_long_int) :: tiledim
     integer, pointer :: table_iajb(:,:), table_ibja(:,:)
     integer(tensor_mpi_kind), pointer :: reqC(:),reqE(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     type(buffer_spec) :: buf_
     integer :: t1d(2)
     integer, parameter, dimension(4) :: order_c   = [2,4,1,3]
     integer, parameter, dimension(4) :: order_e   = [4,2,1,3]
     call tensor_stack_push("PDMget_cc_energy_parallel")
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     mode = MPI_MODE_NOCHECK

     !reorder gmo to have the same order as t2 - both coulomb and exchange parts
     do i=1,gmo%mode
        if(gmo%dims(order_c(i)) /= t2%dims(i))then
           call tensor_status_quit("the assumed sorting of the&
              & gmos and t2 amplitudes is incorrect",443)
        endif
     enddo
     
     if( present(buf) )then
        buf_ = buf
     else
        call tensor_buffer_spec_init(buf_)
     endif

     !Get the slaves to this routine
     if(me == root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if(present(t1))then
           call pdm_tensor_sync(JOB_GET_CC_ENERGY,t2,gmo,t1)
        else
           call pdm_tensor_sync(JOB_GET_MP2_ENERGY,t2,gmo)
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     nbuffs = 6
     if(mod(nbuffs,2)/=0) call tensor_status_quit("nbuffs must be an even number",3)


     nbuffs_c = nbuffs/2
     nbuffs_e = nbuffs/2

     !call tensor_alloc_mem(gmo_tile_buf,int(gmo%tsize),int(nbuffs))
     call tensor_buffer_spec_set(buf_,[2_tensor_long_int*gmo%tsize*nbuffs], p1=tmp)
     gmo_tile_buf(1:gmo%tsize,1:nbuffs) => tmp

     if(present(t1))then
        t1d = t1%dims
        t1p(1:t1d(1),1:t1d(2)) => t1%p
     endif

     E1=0.0E0_tensor_dp
     E2=0.0E0_tensor_dp
     Ec=0.0E0_tensor_dp

     if( alloc_in_dummy )then
        call BasicTensor_lock_wins(gmo,'s',all_nodes = .true.)
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_alloc_mem(reqC,nbuffs_c)
        call tensor_alloc_mem(reqE,nbuffs_e)
#endif
     endif

     !Preload nbuffs_c tiles
     do lt=1,min(nbuffs_c-1,t2%nlti)

        !get offset for global indices and tile indices for gmo
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           gmo_ctidx(order_c(j)) = o(j)
           gmo_etidx(order_e(j)) = o(j)
        enddo

        gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))
        gmo_etdim = get_Tsize_m(gmo_etidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

        gmo_ts = product(gmo_ctdim)
#ifdef VAR_DEBUG
        do j=1,gmo%mode
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("something wrong with the gmo tiles",-1)
           endif
        enddo
#endif

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
        gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

        !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))
#else
        if( .not. alloc_in_dummy )then
           call BasicTensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
        endif
        call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        !GET EXCHANGE TILE
        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
           call TiledDistributedTensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))
#else
           if( .not. alloc_in_dummy )then
              call BasicTensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
           endif
           call TiledDistributedTensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        else
           ebuf = cbuf
        endif


     enddo


     !DO LOOP OVER LOCAL TILES OF T2
     do lt=1,t2%nlti


        !PREFETCH TILES
        nt = lt + nbuffs_c - 1
        if( nt <= t2%nlti )then
           !get offset for global indices and tile indices for gmo
           call get_midx(t2%ti(nt)%gt,o,t2%ntpm,t2%mode)
           do j=1,t2%mode
              gmo_ctidx(order_c(j)) = o(j)
              gmo_etidx(order_e(j)) = o(j)
           enddo

           gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))
           gmo_etdim = get_Tsize_m(gmo_etidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

           gmo_ts = product(gmo_ctdim)
#ifdef VAR_DEBUG
           do j=1,gmo%mode
              if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
                 print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
                 call tensor_status_quit("something wrong with the gmo tiles",-1)
              endif
           enddo
#endif

           cbuf = mod(nt,nbuffs_c) + 1

           gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
           gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

           !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
           call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))
#else
           if( .not. alloc_in_dummy )then
              call BasicTensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
           endif
           call TiledDistributedTensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif

           !GET EXCHANGE TILE
           if(gmo_ccidx/=gmo_ecidx)then
              ebuf = nbuffs_c + mod(nt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
              call TiledDistributedTensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))
#else
              if( .not. alloc_in_dummy )then
                 call BasicTensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
              endif
              call TiledDistributedTensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)
#endif
#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_WORK )
#endif
           else
              ebuf = cbuf
           endif

        endif

        !get offset for global indices and tile indices for gmo
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           gmo_ctidx(order_c(j)) = o(j)
           gmo_etidx(order_e(j)) = o(j)
           o(j)=(o(j)-1)*t2%tdim(j)
        enddo

        gmo_ctdim = get_Tsize_m(gmo_ctidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))
        gmo_etdim = get_Tsize_m(gmo_etidx,int(gmo%dims),int(gmo%tdim),int(gmo%mode))

        gmo_ts = product(gmo_ctdim)
#ifdef VAR_DEBUG
        do j=1,gmo%mode
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("something wrong with the gmo tiles",-1)
           endif
        enddo
#endif

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
        gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_mpi_wait(reqC(cbuf))
#else
        if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
           call BasicTensor_flush_win(gmo, gtidx = int(gmo_ccidx))
#else
           call BasicTensor_flush_win(gmo, gtidx = int(gmo_ccidx), local = .false., only_owner=.true.)
#endif
        else
           call BasicTensor_unlock_win(gmo,int(gmo_ccidx))
        endif
#endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
#ifdef USE_REQUEST_MPI3_ROUTINES
           call tensor_mpi_wait(reqE(cbuf))
#else
           if( alloc_in_dummy )then
#ifdef VAR_BRUTE_FLUSH
              call BasicTensor_flush_win(gmo, gtidx = int(gmo_ecidx) )
#else
              call BasicTensor_flush_win(gmo, gtidx = int(gmo_ecidx), local = .false., only_owner=.true.)
#endif
           else
              call BasicTensor_unlock_win(gmo,int(gmo_ecidx))
           endif
#endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        else
           ebuf = cbuf
        endif

#if defined(VAR_PTR_RESHAPE)
        gmo_ctile(1:gmo_ctdim(1),1:gmo_ctdim(2),1:gmo_ctdim(3),1:gmo_ctdim(4)) => gmo_tile_buf(1:,cbuf)
        gmo_etile(1:gmo_etdim(1),1:gmo_etdim(2),1:gmo_etdim(3),1:gmo_etdim(4)) => gmo_tile_buf(1:,ebuf)
        t2tile(1:t2%ti(lt)%d(1),1:t2%ti(lt)%d(2),1:t2%ti(lt)%d(3),1:t2%ti(lt)%d(4)) => t2%ti(lt)%t
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        call c_f_pointer(c_loc(gmo_tile_buf(1,cbuf)),gmo_ctile,gmo_ctdim)
        call c_f_pointer(c_loc(gmo_tile_buf(1,ebuf)),gmo_etile,gmo_etdim)
        call c_f_pointer(c_loc(t2%ti(lt)%t(1)),t2tile,t2%ti(lt)%d)
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        da = t2%ti(lt)%d(1)
        db = t2%ti(lt)%d(2)
        di = t2%ti(lt)%d(3)
        dj = t2%ti(lt)%d(4)
        !count over local indices
        !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t2tile,gmo_ctile,gmo_etile,&
        !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E1,E2) COLLAPSE(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da

                    E2 = E2 + t2tile(a,b,i,j)*&
                       & (2.0E0_tensor_dp*  gmo_ctile(i,a,j,b) - gmo_etile(i,b,j,a))
                 enddo 
              enddo
           enddo
        enddo
        !$OMP END PARALLEL DO

        if(present(t1))then
           !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t1p,gmo_ctile,gmo_etile,&
           !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E1,E2) COLLAPSE(3)
           do j=1,dj
              do i=1,di
                 do b=1,db
                    do a=1,da

                       E1 = E1 + ( t1p(a+o(1),i+o(3))*t1p(b+o(2),j+o(4)) ) * &
                          (2.0E0_tensor_dp*gmo_ctile(i,a,j,b)-gmo_etile(i,b,j,a))

                    enddo 
                 enddo
              enddo
           enddo
           !$OMP END PARALLEL DO
        endif
        t2tile    => null()
        gmo_ctile => null()
        gmo_etile => null()
     enddo

     if( alloc_in_dummy )then
        call BasicTensor_unlock_wins(gmo,all_nodes = .true.)
#ifdef USE_REQUEST_MPI3_ROUTINES
        call tensor_free_mem(reqC)
        call tensor_free_mem(reqE)
#endif
     endif

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     if(present(t1))call tensor_mpi_reduce(E1,root,tensor_work_comm)
     call tensor_mpi_reduce(E2,root,tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     if(present(t1))then
        Ec=E1+E2
     else
        Ec=E2
     endif

     gmo_tile_buf => null()
     tmp          => null()
     call tensor_buffer_spec_unset(buf_)

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

     if( .not. present(buf) )then
        call tensor_buffer_spec_free(buf_)
     endif
#else
     Ec = 0.0E0_tensor_dp
#endif
     call tensor_stack_pop()
  end function PDMget_cc_energy_parallel
#endif


#ifdef VAR_MPI

  ! extract occ EOS and DECNP indices
  subroutine TiledDistributedTensor_extract_eos_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     type(DenseTensor4D),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(TiledDistributedTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> extract decnp indices
     logical, intent(in)                 :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o, dims, ntpm
     integer, pointer :: idxatil(:), idxbtil(:)
     integer :: lt, gt, di, da, dj, db, nidxa, nidxb, a_eos,b_eos, nlti
     real(tensor_dp), pointer :: tile(:,:,:,:), Eos(:,:,:,:), tp(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     call tensor_stack_push("TiledDistributedTensor_extract_eos_virt")

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     nlti     = tensor_full%nlti
     ntpm     = tensor_full%ntpm

#ifdef VAR_MPI
     if(me == root.and.tensor_full%mpi%access_type==AT_Master)then

        call pdm_tensor_sync(JOB_TENSOR_EXTRACT_VEOS,tensor_full)

        call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
        call tensor_buffer(EOS_idx,nEOS)
        call tensor_buffer(decnp)
        call tensor_buffer(int(Arr%mode))
        call tensor_buffer(int(Arr%dims),Arr%mode,finalize=.true.)

     endif

     Arr%p=0.0E0_tensor_dp

     Eos => Arr%elm

     call tensor_alloc_mem(idxatil,nEOS)
     call tensor_alloc_mem(idxbtil,nEOS)


     do lt=1,nlti

        gt = BasicTensor_local_tile_gt(tensor_full,lt)

        call get_midx(gt,o,ntpm,4)

        da = BasicTensor_local_tile_dims_idx(tensor_full,lt,1)
        di = BasicTensor_local_tile_dims_idx(tensor_full,lt,2)
        db = BasicTensor_local_tile_dims_idx(tensor_full,lt,3)
        dj = BasicTensor_local_tile_dims_idx(tensor_full,lt,4)
        tp   => BasicTensor_local_tile_ptr(tensor_full,lt)

#ifdef VAR_PTR_RESHAPE
        tile(1:da,1:di,1:db,1:dj) => tp
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        all c_f_pointer(c_loc(tp(1)),tile,[da,di,db,dj])
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        !get offset for tile counting
        do j=1,tensor_full%mode
           o(j)=(o(j)-1)*tensor_full%tdim(j)
        enddo


        ! GET EOS mapping to the tile
        nidxa = 0
        do a_eos = 1, nEOS
           do a = 1, da
              if( o(1) + a == EOS_idx(a_eos))then
                 idxatil(nidxa+1) = a
                 nidxa = nidxa + 1
              endif
           enddo
        enddo

        if( decnp )then !NORMAL DECNP INDICES
           if(nidxa > 0)then

              do j=1,dj
                 do b=1,db
                    do i=1,di
                       do a=1,nidxa
                          Eos(o(1)+idxatil(a),o(2)+i,o(3)+b,o(4)+j) = tile(idxatil(a),i,b,j)
                       end do
                    end do
                 end do
              end do

           endif
        else !NORMAL DEC EOS INDICES
           nidxb = 0
           do b_eos = 1, nEOS
              do b = 1, db
                 if( o(3) + b == EOS_idx(b_eos))then
                    idxbtil(nidxb+1) = b
                    nidxb = nidxb + 1
                 endif
              enddo
           enddo

           if(nidxa > 0 .and. nidxb>0)then

              do j=1,dj
                 do b=1,nidxb
                    do i=1,di
                       do a=1,nidxa
                          Eos(o(1)+idxatil(a),o(2)+i,o(3)+idxbtil(b),o(4)+j) = tile(idxatil(a),i,idxbtil(b),j)
                       end do
                    end do
                 end do
              end do

           endif
        endif

        tile => null()
     enddo


     call tensor_free_mem(idxatil)
     call tensor_free_mem(idxbtil)

     if(tensor_full%mpi%access_type==AT_Master)then
        call tensor_mpi_reduce(Arr%p,Arr%nelms,root,tensor_work_comm)
     else if(tensor_full%mpi%access_type==AT_All)then
        call tensor_mpi_allreduce(Arr%p,Arr%nelms,tensor_work_comm)
     endif

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_extract_eos_virt

  ! extract occ EOS and DECNP indices
  subroutine TiledDistributedTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     class(DenseTensor4D),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(TiledDistributedTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> extract decnp indices
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o, dims, ntpm
     integer, pointer :: idxitil(:), idxjtil(:)
     integer :: lt, gt, di, da, dj, db, nidxi, nidxj, i_eos, j_eos, nlti
     real(tensor_dp), pointer :: tile(:,:,:,:), Eos(:,:,:,:), tp(:)
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     call tensor_stack_push("TiledDistributedTensor_extract_eos_occ")

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     nlti     = tensor_full%nlti
     ntpm     = tensor_full%ntpm

#ifdef VAR_MPI
     if(me == root.and.tensor_full%mpi%access_type==AT_Master)then

        call pdm_tensor_sync(JOB_TENSOR_EXTRACT_OEOS,tensor_full)

        call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
        call tensor_buffer(EOS_idx,nEOS)
        call tensor_buffer(decnp)
        call tensor_buffer(int(Arr%mode))
        call tensor_buffer(int(Arr%dims),Arr%mode,finalize=.true.)

     endif

     Arr%p=0.0E0_tensor_dp

     Eos => Arr%elm

     call tensor_alloc_mem(idxitil,nEOS)
     call tensor_alloc_mem(idxjtil,nEOS)

     do lt=1,nlti

        gt = BasicTensor_local_tile_gt(tensor_full,lt)

        call get_midx(gt,o,ntpm,4)

        da = BasicTensor_local_tile_dims_idx(tensor_full,lt,1)
        di = BasicTensor_local_tile_dims_idx(tensor_full,lt,2)
        db = BasicTensor_local_tile_dims_idx(tensor_full,lt,3)
        dj = BasicTensor_local_tile_dims_idx(tensor_full,lt,4)
        tp   => BasicTensor_local_tile_ptr(tensor_full,lt)

#ifdef VAR_PTR_RESHAPE
        tile(1:da,1:di,1:db,1:dj) => tp
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        all c_f_pointer(c_loc(tp(1)),tile,[da,di,db,dj])
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        !get offset for tile counting
        do j=1,tensor_full%mode
           o(j)=(o(j)-1)*tensor_full%tdim(j)
        enddo

        ! GET EOS mapping to the tile
        nidxi = 0
        do i_eos = 1, nEOS
           do i = 1, di
              if( o(2) + i == EOS_idx(i_eos))then
                 idxitil(nidxi+1) = i
                 nidxi = nidxi + 1
              endif
           enddo
        enddo

        if( decnp )then !NORMAL DECNP INDICES
           if(nidxi > 0)then

              do j=1,dj
                 do b=1,db
                    do i=1,nidxi
                       do a=1,da
                          Eos(o(1)+a,o(2)+idxitil(i),o(3)+b,o(4)+j) = tile(a,idxitil(i),b,j)
                       end do
                    end do
                 end do
              end do

           endif
        else !NORMAL DEC EOS INDICES
           nidxj = 0
           do j_eos = 1, nEOS
              do j = 1, dj
                 if( o(4) + j == EOS_idx(j_eos))then
                    idxjtil(nidxj+1) = j
                    nidxj = nidxj + 1
                 endif
              enddo
           enddo

           if(nidxi > 0 .and. nidxj>0)then

              do j=1,nidxj
                 do b=1,db
                    do i=1,nidxi
                       do a=1,da
                          Eos(o(1)+a,o(2)+idxitil(i),o(3)+b,o(4)+idxjtil(j)) = tile(a,idxitil(i),b,idxjtil(j))
                       end do
                    end do
                 end do
              end do

           endif
        endif

        tile => null()
     enddo

     call tensor_free_mem(idxitil)
     call tensor_free_mem(idxjtil)

     if(tensor_full%mpi%access_type==AT_Master)then
        call tensor_mpi_reduce(Arr%p,Arr%nelms,root,tensor_work_comm)
     else if(tensor_full%mpi%access_type==AT_All)then
        call tensor_mpi_allreduce(Arr%p,Arr%nelms,tensor_work_comm)
     endif

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_extract_eos_occ
#endif

  ! get rpa energy in parallel
  function get_rpa_energy_parallel(t2,gmo) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: Ec

     class(BasicTensor), pointer :: T,G
     call tensor_stack_push("get_rpa_energy_parallel t2="//trim(tensor_get_label(t2))//" gmo="//trim(tensor_get_label(gmo)))

     T => t2%p
     G => gmo%p

     ! Avoid compiler warnings
     Ec = 0.0E0_tensor_dp

#ifdef VAR_MPI
     select type(T)
     type is (TiledDistributedTensor)
     select type(G)
     type is (TiledDistributedTensor)

        Ec = TiledDistributedTensor_get_rpa_energy_parallel(T,G,.false.)

     end select
     end select
#endif

     call tensor_stack_pop()
  end function get_rpa_energy_parallel
  ! so sex
  function get_sosex_cont_parallel(t2,gmo) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: Ec

     class(BasicTensor), pointer :: T,G
     call tensor_stack_push("get_sosex_parallel t2="//trim(tensor_get_label(t2))//" gmo="//trim(tensor_get_label(gmo)))

     T => t2%p
     G => gmo%p

     ! Avoid compiler warnings
     Ec = 0.0E0_tensor_dp

#ifdef VAR_MPI
     select type(T)
     type is (TiledDistributedTensor)
     select type(G)
     type is (TiledDistributedTensor)

        Ec = TiledDistributedTensor_get_rpa_energy_parallel(T,G,.true.)

     end select
     end select
#endif

     call tensor_stack_pop()
  end function get_sosex_cont_parallel
#ifdef VAR_MPI

  ! get rpa energy in parallel
  function TiledDistributedTensor_get_rpa_energy_parallel(t2,gmo,sos) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(TiledDistributedTensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(TiledDistributedTensor), intent(in) :: t2
     logical, intent(in) :: sos
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t(:,:,:,:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     class(BasicTensor),  pointer :: gmo_local
     type(DenseTensor4D), pointer :: glp
     call tensor_stack_push("TiledDistributedTensor_get_rpa_energy_parallel")

     print *,"Consider using another function which does not require an allocation of nv nv no no"

     call tensor_get_rank(me)

#ifdef VAR_MPI
     !Get the slaves to this routine
     if(call_slaves(t2).and.call_slaves(gmo))then
        if( sos )then
           call pdm_tensor_sync(JOB_GET_SOS_ENERGY,t2,gmo)
        else
           call pdm_tensor_sync(JOB_GET_RPA_ENERGY,t2,gmo)
        endif
     endif

     call BasicTensor_init_Dense(gmo_local,gmo%dims)

     select type(gmo_local)
     type is(DenseTensor4D)
        call SweetTensor_cp_data(gmo,gmo_local)
        glp => gmo_local
     end select

     E2=0.0E0_tensor_dp
     Ec=0.0E0_tensor_dp
     do lt=1,t2%nlti

#ifdef VAR_PTR_RESHAPE
        t(1:t2%ti(lt)%d(1),1:t2%ti(lt)%d(2),1:t2%ti(lt)%d(3),1:t2%ti(lt)%d(4)) => t2%ti(lt)%t
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        call c_f_pointer(c_loc(t2%ti(lt)%t(1)),t,t2%ti(lt)%d)
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        !get offset for global indices
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           o(j)=(o(j)-1)*t2%tdim(j)
        enddo

        da = t2%ti(lt)%d(1)
        db = t2%ti(lt)%d(2)
        di = t2%ti(lt)%d(3)
        dj = t2%ti(lt)%d(4)

        if( sos )then
           !count over local indices
           !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(glp,o,t,&
           !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E2) COLLAPSE(3)
           do j=1,dj
              do i=1,di
                 do b=1,db
                    do a=1,da

                       E2 = E2 + t(a,b,i,j)*&
                          & (-0.5E0_tensor_dp* glp%elm(i+o(3),b+o(2),j+o(4),a+o(1)) )

                    enddo 
                 enddo
              enddo
           enddo
           !$OMP END PARALLEL DO

        else
           !count over local indices
           !count over local indices
           !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(glp,o,t,&
           !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E2) COLLAPSE(3)
           do j=1,dj
              do i=1,di
                 do b=1,db
                    do a=1,da

                       E2 = E2 + t(a,b,i,j)*&
                          & (1.0E0_tensor_dp*  glp%elm(i+o(3),a+o(1),j+o(4),b+o(2)))

                    enddo 
                 enddo
              enddo
           enddo
           !$OMP END PARALLEL DO
        endif

        nullify(t)
     enddo

     glp => null()
     call tensor_free_p(gmo_local)

     call tensor_mpi_reduce(E2,root,tensor_work_comm)

     Ec = E2
     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
     Ec = 0.0E0_tensor_dp
#endif

     call tensor_stack_pop()
  end function TiledDistributedTensor_get_rpa_energy_parallel
#endif

  ! precondition the doubles UNRESTRICTED (divide omega2 by the diagonal parts of pp and qq fock)
  subroutine precondition_doubles_unrest_parallel(omega2,ppfock,qqfock,ppfockb,qqfockb,prec,freq)

     implicit none
     !> doubles residual, occupied and virtual blocks of the fock matrix
     type(tensor), intent(in) :: omega2, ppfock, qqfock
     type(tensor), intent(in) ::         ppfockb,qqfockb
     !> output is the preconditioned doubles residual
     type(tensor), intent(inout) :: prec
     real(tensor_dp), intent(in), optional :: freq

     class(BasicTensor), pointer :: r,p,o,v,ob,vb
     call tensor_stack_push("precondition_doubles_parallel")

     r  => omega2%p
     p  => prec%p
     o  => ppfock%p
     v  => qqfock%p
     ob => ppfockb%p
     vb => qqfockb%p


#ifdef VAR_MPI
     select type(r)
     type is (TiledDistributedTensor)
     select type(p)
     type is (TiledDistributedTensor)
     select type(o)
     class is (DenseTensor)
     select type(v)
     class is (DenseTensor)
     select type(ob)
     class is (DenseTensor)
     select type(vb)
     class is (DenseTensor)

        call TiledDistributedTensor_precondition_doubles_unrest(r,o,v,ob,vb,p,freq=freq) 

     end select
     end select
     end select
     end select
     end select
     end select
#endif


     call tensor_stack_pop()
  end subroutine precondition_doubles_unrest_parallel


  ! precondition the doubles (divide omega2 by the diagonal parts of pp and qq fock)
  subroutine precondition_doubles_parallel(omega2,ppfock,qqfock,prec,order,freq)

     implicit none
     !> doubles residual, occupied and virtual blocks of the fock matrix
     type(tensor), intent(in) :: omega2,ppfock,qqfock
     !> output is the preconditioned doubles residual
     type(tensor), intent(inout) :: prec
     character(4),    intent(in) :: order
     real(tensor_dp), intent(in), optional :: freq

     class(BasicTensor), pointer :: r,o,v,p
     call tensor_stack_push("precondition_doubles_parallel")

     r => omega2%p
     o => ppfock%p
     v => qqfock%p
     p => prec%p


#ifdef VAR_MPI
     select type(r)
     type is (TiledDistributedTensor)
     select type(p)
     type is (TiledDistributedTensor)
     select type(o)
     class is (DenseTensor)
     select type(v)
     class is (DenseTensor)

        call TiledDistributedTensor_precondition_doubles(r,o,v,p,order,freq=freq) 

     end select
     end select
     end select
     end select
#endif


     call tensor_stack_pop()
  end subroutine precondition_doubles_parallel


#ifdef VAR_MPI

  !> \brief doubles preconditionning routine for pdm distributed doubles
  !UNRESTRICTED amplitudes
  !> \author Dmytro Bykov
  !> \date june 2016
  subroutine TiledDistributedTensor_precondition_doubles_unrest(omega2,ppfock,qqfock,ppfockb,qqfockb,prec,freq)
     implicit none
     !> doubles residual, occupied and virtual blocks of the fock matrix
     type(TiledDistributedTensor), intent(in)    :: omega2
     class(DenseTensor), intent(in)              :: ppfock,qqfock
     class(DenseTensor), intent(in)              :: ppfockb,qqfockb
     !> output is the preconditioned doubles residual
     type(TiledDistributedTensor), intent(inout) :: prec
     real(tensor_dp), intent(in), optional :: freq

     integer :: lt,a, b, i, j, dims(4)
     real(tensor_dp),pointer :: drain_m(:,:,:,:), of(:,:), vf(:,:), ofb(:,:), vfb(:,:)
     real(tensor_dp),pointer :: source_p(:), source_m(:,:,:,:), drain_p(:)
     real(tensor_dp) :: nrm
     integer :: t(4), d1, d2, d3, d4, gt, nv, no, nvb, nob
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     integer(tensor_long_int) :: tilenel
     logical :: mode2
     character(4) :: ord(4)
     call tensor_stack_push("TiledDistributedTensor_precondition_doubles")

#ifdef VAR_MPI
     call tensor_get_rank(me)

     !CHECK if the distributions are the same, if it becomes necessary, that they
     !are not, then this routine has to be rewritten
     do i = 1, omega2%mode
        if(omega2%dims(i)/=prec%dims(i)) call tensor_status_quit("omega2 and prec have different dimensions", 489)
        if(omega2%tdim(i)/=prec%tdim(i)) call tensor_status_quit("omega2 and prec have different distributions", 489)
     enddo

     !Get the slaves to this routine
     if(call_slaves(omega2).and.call_slaves(ppfock,ignore=.true.).and.call_slaves(qqfock,ignore=.true.).and.call_slaves(prec))then
        call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR,omega2,ppfock,qqfock,prec)
        call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR,omega2,ppfockb,qqfockb,prec)
        call tensor_buffer(2,root=root,comm=tensor_work_comm)
        call tensor_buffer(present(freq))
        if(present(freq)) call tensor_buffer(freq)
        call tensor_buffer_finalize()

     else if(call_slaves(omega2).and.call_slaves(prec))then
        call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR_FOCKDENSE,omega2,prec)
        call tensor_buffer(2,root=root,comm=tensor_work_comm)
        call tensor_buffer(present(freq))
        if(present(freq)) call tensor_buffer(freq)
        call tensor_buffer(ppfock%mode)
        call tensor_buffer(ppfock%dims,ppfock%mode)
        call tensor_buffer(ppfock%p,ppfock%nelms)
        call tensor_buffer(ppfockb%mode)
        call tensor_buffer(ppfockb%dims,ppfockb%mode)
        call tensor_buffer(ppfockb%p,ppfockb%nelms)
        call tensor_buffer(qqfockb%mode)
        call tensor_buffer(qqfockb%dims,qqfockb%mode)
        call tensor_buffer(qqfockb%p,qqfockb%nelms)
        call tensor_buffer(qqfock%mode)
        call tensor_buffer(qqfock%dims,qqfock%mode)
        call tensor_buffer(qqfock%p,qqfock%nelms,finalize=.true.)
     endif

     ! Works for both vovo and vvoo but needs to be changed for any other
     ! orderings
     dims = omega2%dims
     nv  = dims(1)
     no  = dims(2)
     nvb = dims(3)
     nob = dims(4)

     if(ppfock%mode == 2 .and. qqfock%mode == 2) then
#ifdef VAR_PTR_RESHAPE
        of(1:no,1:no) => ppfock%p
        vf(1:nv,1:nv) => qqfock%p
        ofb(1:nob,1:nob) => ppfockb%p
        vfb(1:nvb,1:nvb) => qqfockb%p
#else
        call c_f_pointer(c_loc(ppfock%p(1)),of,[no,no])
        call c_f_pointer(c_loc(qqfock%p(1)),vf,[nv,nv])
        call c_f_pointer(c_loc(ppfockb%p(1)),ofb,[nob,nob])
        call c_f_pointer(c_loc(qqfockb%p(1)),vfb,[nvb,nvb])
#endif
        mode2 = .true.
     else if (ppfock%mode == 1 .and. qqfock%mode == 1) then
#ifdef VAR_PTR_RESHAPE
        of(1:no,1:1) => ppfock%p
        vf(1:nv,1:1) => qqfock%p
        ofb(1:nob,1:1) => ppfockb%p
        vfb(1:nvb,1:1) => qqfockb%p
#else
        call c_f_pointer(c_loc(ppfock%p(1)),of,[no,1])
        call c_f_pointer(c_loc(qqfock%p(1)),vf,[nv,1])
        call c_f_pointer(c_loc(ppfockb%p(1)),ofb,[nob,1])
        call c_f_pointer(c_loc(qqfockb%p(1)),vfb,[nvb,1])
#endif
        mode2 = .false.
     else
        call tensor_status_quit("ppfock must both be mode=1 or mode=2", 489)
     endif

     !TODO: introduce prefetching of tiles, but not so important if the offset
     !for prec and omega2 is chosen to be the same

     !do a loop over the local tiles of the preconditioned matrix and get the
     !corresponding tiles of the residual to form the preconditioned residual
     do lt=1,prec%nlti


        drain_p => prec%ti(lt)%t
        tilenel  = prec%ti(lt)%e
        gt       = prec%ti(lt)%gt

        d1 = prec%ti(lt)%d(1)
        d2 = prec%ti(lt)%d(2)
        d3 = prec%ti(lt)%d(3)
        d4 = prec%ti(lt)%d(4)


        if( prec%mpi%offset == omega2%mpi%offset )then
           source_p => omega2%ti(lt)%t
        else
           source_p => prec%ti(lt)%t
           call TiledDistributedTensor_get_tile(omega2,gt,source_p,tilenel,flush_it=.true.)
        endif


#ifdef VAR_PTR_RESHAPE
        source_m(1:d1,1:d2,1:d3,1:d4) => source_p
        drain_m(1:d1,1:d2,1:d3,1:d4)  => drain_p
#else
        call c_f_pointer(c_loc(source_p(1)),source_m,[d1,d2,d3,d4])
        call c_f_pointer(c_loc(drain_p(1)), drain_m, [d1,d2,d3,d4])
#endif

        !get offset for global indices
        call get_midx(prec%ti(lt)%gt,dims,prec%ntpm,prec%mode)
        do j=1,prec%mode
           dims(j)=(dims(j)-1)*prec%tdim(j)
        enddo

        call Tile_precondition_doubles_unrest(drain_m,source_m,of,vf,ofb,vfb,dims,freq=freq)

        drain_m  => null()
        drain_p  => null()
        source_m => null()
        source_p => null()
     enddo

     !crucial barrier, wait for all slaves to finish their jobs
     call tensor_mpi_barrier(tensor_work_comm)

#endif
     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_precondition_doubles_unrest

  !> \brief doubles preconditionning routine for pdm distributed doubles
  !amplitudes
  !> \author Patrick Ettenhuber
  !> \date december 2012
  subroutine TiledDistributedTensor_precondition_doubles(omega2,ppfock,qqfock,prec,order,freq)
     implicit none
     !> doubles residual, occupied and virtual blocks of the fock matrix
     type(TiledDistributedTensor), intent(in)    :: omega2
     class(DenseTensor), intent(in)              :: ppfock,qqfock
     !> output is the preconditioned doubles residual
     type(TiledDistributedTensor), intent(inout) :: prec
     character(4),         intent(in)            :: order
     real(tensor_dp), intent(in), optional :: freq

     integer :: lt,a, b, i, j, dims(4)
     real(tensor_dp),pointer :: drain_m(:,:,:,:), of(:,:), vf(:,:)
     real(tensor_dp),pointer :: source_p(:), source_m(:,:,:,:), drain_p(:)
     real(tensor_dp) :: nrm
     integer :: t(4), d1, d2, d3, d4, gt, nv, no
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     integer(tensor_long_int) :: tilenel
     logical :: mode2
     character(4) :: ord(4)
     call tensor_stack_push("TiledDistributedTensor_precondition_doubles")

#ifdef VAR_MPI
     call tensor_get_rank(me)

     !CHECK if the distributions are the same, if it becomes necessary, that they
     !are not, then this routine has to be rewritten
     do i = 1, omega2%mode
        if(omega2%dims(i)/=prec%dims(i)) call tensor_status_quit("omega2 and prec have different dimensions", 489)
        if(omega2%tdim(i)/=prec%tdim(i)) call tensor_status_quit("omega2 and prec have different distributions", 489)
     enddo

     !Get the slaves to this routine
     if(call_slaves(omega2).and.call_slaves(ppfock,ignore=.true.).and.call_slaves(qqfock,ignore=.true.).and.call_slaves(prec))then
        call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR,omega2,ppfock,qqfock,prec)
        select case(order)
        case('vvoo')
           call tensor_buffer(1,root=root,comm=tensor_work_comm)
        case('vovo')
           call tensor_buffer(2,root=root,comm=tensor_work_comm)
        end select

        call tensor_buffer(present(freq))
        if(present(freq)) call tensor_buffer(freq)
        call tensor_buffer_finalize()

     else if(call_slaves(omega2).and.call_slaves(prec))then
        call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR_FOCKDENSE,omega2,prec)

        select case(order)
        case('vvoo')
           call tensor_buffer(1,root=root,comm=tensor_work_comm)
        case('vovo')
           call tensor_buffer(2,root=root,comm=tensor_work_comm)
        end select

        call tensor_buffer(present(freq))
        if(present(freq)) call tensor_buffer(freq)
        call tensor_buffer(ppfock%mode)
        call tensor_buffer(ppfock%dims,ppfock%mode)
        call tensor_buffer(ppfock%p,ppfock%nelms)
        call tensor_buffer(qqfock%mode)
        call tensor_buffer(qqfock%dims,qqfock%mode)
        call tensor_buffer(qqfock%p,qqfock%nelms,finalize=.true.)
     endif

     ! Works for both vovo and vvoo but needs to be changed for any other
     ! orderings
     dims = prec%dims
     nv   = dims(1)
     no   = dims(4)

     if(ppfock%mode == 2 .and. qqfock%mode == 2) then
#ifdef VAR_PTR_RESHAPE
        of(1:no,1:no) => ppfock%p
        vf(1:nv,1:nv) => qqfock%p
#else
        call c_f_pointer(c_loc(ppfock%p(1)),of,[no,no])
        call c_f_pointer(c_loc(qqfock%p(1)),vf,[nv,nv])
#endif
        mode2 = .true.
     else if (ppfock%mode == 1 .and. qqfock%mode == 1) then
#ifdef VAR_PTR_RESHAPE
        of(1:no,1:1) => ppfock%p
        vf(1:nv,1:1) => qqfock%p
#else
        call c_f_pointer(c_loc(ppfock%p(1)),of,[no,1])
        call c_f_pointer(c_loc(qqfock%p(1)),vf,[nv,1])
#endif
        mode2 = .false.
     else
        call tensor_status_quit("ppfock must both be mode=1 or mode=2", 489)
     endif

     !TODO: introduce prefetching of tiles, but not so important if the offset
     !for prec and omega2 is chosen to be the same

     !do a loop over the local tiles of the preconditioned matrix and get the
     !corresponding tiles of the residual to form the preconditioned residual
     do lt=1,prec%nlti


        drain_p => prec%ti(lt)%t
        tilenel  = prec%ti(lt)%e
        gt       = prec%ti(lt)%gt

        d1 = prec%ti(lt)%d(1)
        d2 = prec%ti(lt)%d(2)
        d3 = prec%ti(lt)%d(3)
        d4 = prec%ti(lt)%d(4)


        if( prec%mpi%offset == omega2%mpi%offset )then
           source_p => omega2%ti(lt)%t
        else
           source_p => prec%ti(lt)%t
           call TiledDistributedTensor_get_tile(omega2,gt,source_p,tilenel,flush_it=.true.)
        endif


#ifdef VAR_PTR_RESHAPE
        source_m(1:d1,1:d2,1:d3,1:d4) => source_p
        drain_m(1:d1,1:d2,1:d3,1:d4)  => drain_p
#else
        call c_f_pointer(c_loc(source_p(1)),source_m,[d1,d2,d3,d4])
        call c_f_pointer(c_loc(drain_p(1)), drain_m, [d1,d2,d3,d4])
#endif

        !get offset for global indices
        call get_midx(prec%ti(lt)%gt,dims,prec%ntpm,prec%mode)
        do j=1,prec%mode
           dims(j)=(dims(j)-1)*prec%tdim(j)
        enddo

        call Tile_precondition_doubles(drain_m,source_m,of,vf,dims,order,freq=freq)

        drain_m  => null()
        drain_p  => null()
        source_m => null()
        source_p => null()
     enddo

     !crucial barrier, wait for all slaves to finish their jobs
     call tensor_mpi_barrier(tensor_work_comm)

#endif
     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_precondition_doubles

  subroutine Tile_precondition_doubles_unrest(prec,source,of,vf,ofb,vfb,dims,freq)
     implicit none
     real(tensor_dp), intent(inout) :: prec(:,:,:,:)
     real(tensor_dp), intent(in) :: source(:,:,:,:)
     real(tensor_dp), intent(in) :: of(:,:)
     real(tensor_dp), intent(in) :: vf(:,:)
     real(tensor_dp), intent(in) :: ofb(:,:)
     real(tensor_dp), intent(in) :: vfb(:,:)
     integer,         intent(in) :: dims(4)
     real(tensor_dp), intent(in), optional :: freq
     logical :: mode2
     integer :: da, db, di, dj
     integer ::  a,  b,  i,  j
     call tensor_stack_push("Tile_precondition_doubles with vovo" )
     
     ! Does not matter if this is not true for small systems where no or nv == 1
     mode2 = size(of,2) /= 1
     
     da = size(prec,1)
     di = size(prec,2)
     db = size(prec,3)
     dj = size(prec,4)

     if( mode2 )then
        if(present(freq))then
           !$omp parallel do default(none) shared(source,prec,dims,&
           !$omp vf,of,vfb,ofb,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
           do j=1,dj
              do b=1,db
                 do i=1,di
                    do a=1,da

                       prec(a,i,b,j) = source(a,i,b,j) / &
                          ( -of(i+dims(2),i+dims(2)) + vf(a+dims(1),a+dims(1)) - &
                          ofb(j+dims(4),j+dims(4)) + vfb(b+dims(3),b+dims(3)) + freq)

                    enddo 
                 enddo
              enddo
           enddo
           !$omp end parallel do
        else
           !$omp parallel do default(none) shared(source,prec,dims,&
           !$omp vf,of,vfb,ofb,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
           do j=1,dj
              do b=1,db
                 do i=1,di
                    do a=1,da

                       prec(a,i,b,j) = source(a,i,b,j) / &
                          ( -of(i+dims(2),i+dims(2)) + vf(a+dims(1),a+dims(1)) - &
                          ofb(j+dims(4),j+dims(4)) + vfb(b+dims(3),b+dims(3)) )

                    enddo 
                 enddo
              enddo
           enddo
           !$omp end parallel do
        endif
     else
        if(present(freq))then
           !$omp parallel do default(none) shared(source,prec,dims,&
           !$omp vf,of,vfb,ofb,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
           do j=1,dj
              do b=1,db
                 do i=1,di
                    do a=1,da

                       prec(a,i,b,j) = source(a,i,b,j) / &
                          ( -of(i+dims(2),1) + vf(a+dims(1),1) - &
                          ofb(j+dims(4),1) + vfb(b+dims(3),1) + freq)

                    enddo 
                 enddo
              enddo
           enddo
           !$omp end parallel do
        else
           !$omp parallel do default(none) shared(source,prec,dims,&
           !$omp vf,of,vfb,ofb,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
           do j=1,dj
              do b=1,db
                 do i=1,di
                    do a=1,da

                       prec(a,i,b,j) = source(a,i,b,j) / &
                          ( -of(i+dims(2),1) + vf(a+dims(1),1) - &
                          ofb(j+dims(4),1) + vfb(b+dims(3),1) )

                    enddo 
                 enddo
              enddo
           enddo
           !$omp end parallel do
        endif
     endif

     call tensor_stack_pop()
  end subroutine Tile_precondition_doubles_unrest

  subroutine Tile_precondition_doubles(prec,source,of,vf,dims,order,freq)
     implicit none
     real(tensor_dp), intent(inout) :: prec(:,:,:,:)
     real(tensor_dp), intent(in) :: source(:,:,:,:)
     real(tensor_dp), intent(in) :: of(:,:)
     real(tensor_dp), intent(in) :: vf(:,:)
     integer,         intent(in) :: dims(4)
     character(4),    intent(in) :: order
     real(tensor_dp), intent(in), optional :: freq
     logical :: mode2
     integer :: da, db, di, dj
     integer ::  a,  b,  i,  j
     call tensor_stack_push("Tile_precondition_doubles with "//order )
     
     ! Does not matter if this is not true for small systems where no or nv == 1
     mode2 = size(of,2) /= 1
     

     select case(order)
     case('vvoo')

        da = size(prec,1)
        db = size(prec,2)
        di = size(prec,3)
        dj = size(prec,4)

        if( mode2 )then
           if(present(freq))then
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          prec(a,b,i,j) = source(a,b,i,j) / &
                             ( of(i+dims(3),i+dims(3)) - vf(a+dims(1),a+dims(1)) + &
                             of(j+dims(4),j+dims(4)) - vf(b+dims(2),b+dims(2)) + freq)

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           else
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          prec(a,b,i,j) = source(a,b,i,j) / &
                             ( of(i+dims(3),i+dims(3)) - vf(a+dims(1),a+dims(1)) + &
                             of(j+dims(4),j+dims(4)) - vf(b+dims(2),b+dims(2)) )

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           endif
        else
           if(present(freq))then
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          prec(a,b,i,j) = source(a,b,i,j) / &
                             ( of(i+dims(3),1) - vf(a+dims(1),1) + &
                             of(j+dims(4),1) - vf(b+dims(2),1) + freq )

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           else
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          prec(a,b,i,j) = source(a,b,i,j) / &
                             ( of(i+dims(3),1) - vf(a+dims(1),1) + &
                             of(j+dims(4),1) - vf(b+dims(2),1) )

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           endif
        endif

     case('vovo')
        da = size(prec,1)
        di = size(prec,2)
        db = size(prec,3)
        dj = size(prec,4)

        if( mode2 )then
           if(present(freq))then
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do b=1,db
                    do i=1,di
                       do a=1,da

                          prec(a,i,b,j) = source(a,i,b,j) / &
                             ( of(i+dims(2),i+dims(2)) - vf(a+dims(1),a+dims(1)) + &
                             of(j+dims(4),j+dims(4)) - vf(b+dims(3),b+dims(3)) + freq)

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           else
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do b=1,db
                    do i=1,di
                       do a=1,da

                          prec(a,i,b,j) = source(a,i,b,j) / &
                             ( of(i+dims(2),i+dims(2)) - vf(a+dims(1),a+dims(1)) + &
                             of(j+dims(4),j+dims(4)) - vf(b+dims(3),b+dims(3)) )

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           endif
        else
           if(present(freq))then
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj,freq) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do b=1,db
                    do i=1,di
                       do a=1,da

                          prec(a,i,b,j) = source(a,i,b,j) / &
                             ( of(i+dims(2),1) - vf(a+dims(1),1) + &
                             of(j+dims(4),1) - vf(b+dims(3),1) + freq)

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           else
              !$omp parallel do default(none) shared(source,prec,dims,&
              !$omp vf,of,da,db,di,dj) private(i,j,a,b) collapse(3) schedule(static)
              do j=1,dj
                 do b=1,db
                    do i=1,di
                       do a=1,da

                          prec(a,i,b,j) = source(a,i,b,j) / &
                             ( of(i+dims(2),1) - vf(a+dims(1),1) + &
                             of(j+dims(4),1) - vf(b+dims(3),1) )

                       enddo 
                    enddo
                 enddo
              enddo
              !$omp end parallel do
           endif
        endif
     case default
        call tensor_status_quit("only vvoo and vovo supported", 489)
     end select
     call tensor_stack_pop()
  end subroutine Tile_precondition_doubles
#endif


  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   2014
  !Intent: Generate a starting guess for the CC solver in LSDalton 
  !        for TiledDistrbutedTensors
  !Input:
  !       -oof: occupied-occupied fock matrix
  !       -vvf: virtual-virtual fock matrix
  !       -local: use the DenseTensor algorithm
  !       -prec: use oof and vvf to precondition the starting guess
  !       -spec: which kind of starting guess
  !Output:
  !       -iajb: the two electron integrals on input 
  !              (indices according to the name)
  !       -t2: the starting guess given as (abij)
  subroutine get_starting_guess( t2, oof, vvf, local)
     implicit none
     type(tensor), intent(inout) :: t2, oof, vvf
     logical, intent(in)         :: local

     class(BasicTensor), pointer :: t,of,vf
     call tensor_stack_push("get_starting_guess")

     t  => t2%p
     of => oof%p
     vf => vvf%p

     select type(t)
     class is (SweetTensor)
     select type(of)
     class is (DenseTensor)
     select type(vf)
     class is (DenseTensor)

        call SweetTensor_get_starting_guess(t,of,vf,local)

     end select
     end select
     end select

     call tensor_stack_pop()
  end subroutine get_starting_guess

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   2014
  !Intent: Generate a starting guess for the CC solver in LSDalton 
  !        for TiledDistrbutedTensors
  !Input:
  !       -oof: occupied-occupied fock matrix
  !       -vvf: virtual-virtual fock matrix
  !       -local: use the DenseTensor algorithm
  !       -prec: use oof and vvf to precondition the starting guess
  !       -spec: which kind of starting guess
  !Output:
  !       -t2: the starting guess given as (abij)
  subroutine SweetTensor_get_starting_guess(t2, oof, vvf, local)
     implicit none
     class(SweetTensor), intent(inout) :: t2
     class(DenseTensor), intent(inout) :: oof, vvf
     logical,            intent(in)    :: local

     real(tensor_dp), pointer :: o2v2(:)
     real(tensor_dp), pointer :: wrk(:)
     integer(tensor_long_int) :: iwrk
     integer :: no,nv,i,j,a,b, specint
     real(tensor_dp), pointer :: elm4(:,:,:,:), of(:,:), vf(:,:)
     call tensor_stack_push("SweetTensor_get_starting_guess")

     nv = t2%dims(1)
     no = t2%dims(4)

     if( local )then

#ifdef VAR_MPI
        select type (t2)
        type is (TiledDistributedTensor)
           call tensor_status_quit("when local=.true. t2 needs to be class DenseTensor",7353)
        end select
#endif

        elm4(1:t2%dims(1),1:t2%dims(2),1:t2%dims(3),1:t2%dims(4)) => t2%p
        of(1:oof%dims(1),1:oof%dims(2)) => oof%p
        vf(1:vvf%dims(1),1:vvf%dims(2)) => vvf%p

        !$omp parallel do collapse(3) default(none) private(i,a,j,b) shared(no,nv,elm4,of,vf) schedule(static)
        do j = 1, no
           do i = 1, no
              do b = 1, nv
                 do a = 1, nv
                    elm4(a,b,i,j) = elm4(a,b,i,j) / (of(i,i) - vf(a,a) + of(j,j) - vf(b,b))
                 enddo
              enddo
           enddo
        enddo
        !$omp end parallel do

#ifdef VAR_MPI
     else

        select type (t2)
        type is (TiledDistributedTensor)

           
           select type (oof)
           type is (DenseReplicatedTensor)
           select type (vvf)
           type is (DenseReplicatedTensor)

              call TiledDistributedTensor_get_starting_guess(t2,oof,vvf)

           class default
              call tensor_status_quit("when local=.false. vvf needs to be class type DenseReplicatedTensor",7353)
           end select
           class default
              call tensor_status_quit("when local=.false. oof needs to be class type DenseReplicatedTensor",7353)
           end select

        class default
           call tensor_status_quit("when local=.false. t2 needs to be class type TiledDistributedTensor",7353)
        end select
#endif

     endif

     call tensor_stack_pop()
  end subroutine SweetTensor_get_starting_guess

#ifdef VAR_MPI

  !Author: Patrick Ettenhuber (pettenhuber@gmail.com)
  !Date:   2014
  !Intent: Generate a starting guess for the CC solver in LSDalton 
  !        for TiledDistrbutedTensors
  !Input:
  !       -oof: occupied-occupied fock matrix
  !       -vvf: virtual-virtual fock matrix
  !       -prec: use oof and vvf to precondition the starting guess
  !Output:
  !       -t2: the starting guess given as (abij)
  subroutine TiledDistributedTensor_get_starting_guess(t2,oof,vvf) 
     implicit none
     type(TiledDistributedTensor), intent(inout) :: t2
     type(DenseReplicatedTensor),  intent(in)    :: oof,vvf

     real(tensor_dp), pointer :: buf_c(:),buf_e(:),t(:,:,:,:),c(:,:,:,:), e(:,:,:,:), h(:), of(:,:), vf(:,:)
     integer :: gtidx,lt,o(t2%mode),da,db,di,dj,a,b,i,j,nelms,bcast_spec
     logical :: bcast_prec
     integer :: t2tdim(4)
     integer(tensor_standard_int) :: gmo_ccidx, gmo_ecidx
     integer, parameter :: MP2AMP       = 1
     integer, parameter :: CCSD_LAG_RHS = 2
     integer(tensor_mpi_kind), parameter :: root = 0
     integer(tensor_mpi_kind) :: me, nnod
     integer :: no, nv
     call tensor_stack_push("TiledDistributedTensor_get_starting_guess")

     call tensor_get_rank(me)

     no = oof%dims(1)
     nv = vvf%dims(1)

     !sanity checks
     if(t2%mpi%access_type /= oof%mpi%access_type)then
        call tensor_status_quit("pdm tensors should have the same access types",-1)
     endif
     if(t2%mpi%access_type /= vvf%mpi%access_type)then
        call tensor_status_quit("pdm tensors should have the same access types",-1)
     endif


     if(call_slaves(t2))then

        call pdm_tensor_sync(JOB_GET_MP2_ST_GUESS,t2,oof,vvf)

     endif

     of(1:no,1:no) => oof%p
     vf(1:nv,1:nv) => vvf%p

     do lt=1,t2%nlti

        gtidx  = BasicTensor_local_tile_gt(t2,lt)
        t2tdim = BasicTensor_local_tile_dims(t2,lt)
        nelms  = product(t2tdim)

        da = t2tdim(1)
        db = t2tdim(2)
        di = t2tdim(3)
        dj = t2tdim(4)

        h => BasicTensor_local_tile_ptr(t2,lt)
#ifdef VAR_PTR_RESHAPE
        t(1:da,1:db,1:di,1:dj) => h
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
        call c_f_pointer( c_loc(h(1)),     t, t2tdim )
#else
        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

        call get_midx(gtidx,o,t2%ntpm,t2%mode)
        do j=1,t2%mode; o(j)=(o(j)-1)*t2%tdim(j); enddo

        !count over local indices
        !$omp  parallel do default(none) shared(o,t,of,vf,&
        !$omp  da,db,di,dj) private(i,j,a,b) collapse(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da

                    t(a,b,i,j) = t(a,b,i,j) / &
                       & (of(o(3)+i,o(3)+i) &
                       &- vf(o(1)+a,o(1)+a) &
                       &+ of(o(4)+j,o(4)+j) &
                       &- vf(o(2)+b,o(2)+b))

                 enddo 
              enddo
           enddo
        enddo
        !$omp end parallel do

        t => null()
     enddo

     call tensor_mpi_barrier(tensor_work_comm)

     call tensor_stack_pop()
  end subroutine TiledDistributedTensor_get_starting_guess
#endif

end module tensor_pdm_operations_cc_module
