module tensor_pdm_special_cc_module
  use,intrinsic :: iso_c_binding,only:c_f_pointer,c_loc

  use get_idx_mod
  use tensor_parameters_module
  use tensor_counters_module
  use tensor_mpi_binding_module
  use tensor_bg_buf_module
  use tensor_buffer_handling_module
  use tensor_mpi_interface_module
  use tensor_mpi_operations_module
  use tensor_type_allocator_module

  use tensor_basic_module
  use tensor_pdm_basic_module
  use tensor_pdm_jobs_module

  use tensor_get_tile_module
  use tensor_put_tile_module
  use tensor_acc_tile_module

  
  use tensor_pdm_operations_module
  use tensor_WorkingType_module

  interface get_cc_energy_parallel
     module procedure get_cc_energy_parallel_tensor, get_cc_energy_parallel_tensor_new
  end interface get_cc_energy_parallel

  interface tensor_extract_eos_indices
     module procedure tensor_extract_eos_indices_tensor,tensor_extract_eos_indices_tensor_new
  end interface tensor_extract_eos_indices

  contains

  !> \author Patrick Ettenhuber
  !> \date December 2012
  !> \brief calculate fragment eos cc energy in parallel (PDM)
  function get_fragment_cc_energy_parallel(t1,t2,gmo,occ_num,virt_num,occ_idx,virt_idx) result(fEc)
     implicit none
     !> singles amplitudes
     type(tensor), intent(inout) :: t1
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> number of occupied indices
     integer, intent(in) :: occ_num
     !> number of virtual indices
     integer, intent(in) :: virt_num
     !> referencing the occupied indices of the fragment to the full basis
     integer, intent(in) :: occ_idx(occ_num)
     !> referencing the virtueal indices of the fragment to the full basis
     integer, intent(in) :: virt_idx(virt_num)
     !> return-calue fEc contains the fragment correlation energy
     real(tensor_dp) :: Evirt,Eocc,fEc
     real(tensor_dp),pointer :: t(:,:,:,:)
     integer :: lt,i,j,a,b,o(t2%mode),fr_i,fr_j,fr_a,fr_b
     integer :: i_high,j_high,a_high,b_high
     logical :: use_bg
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: rank, nnod

     Eocc  = 0.0E0_tensor_dp
     Evirt = 0.0E0_tensor_dp
     fEc   = 0.0E0_tensor_dp

     call tensor_get_rank(rank)
     call tensor_get_size(nnod)

#ifdef VAR_MPI
     !Get the slaves to this routine
     if(rank == root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif

        call pdm_tensor_sync(JOB_GET_FRAG_CC_ENERGY,t1,t2,gmo)

        call tensor_buffer(occ_num,root=root,comm=tensor_work_comm)
        call tensor_buffer(occ_idx,occ_num)
        call tensor_buffer(virt_num)
        call tensor_buffer(virt_idx,virt_num,finalize=.true.)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
     endif
     use_bg = (tensor_bg_init()) .and. (tensor_bg_free() > gmo%nelms)
     call memory_allocate_tensor_dense(gmo,use_bg)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_COMM)
#endif
     call cp_tileddata2fort(gmo,gmo%elm1,gmo%nelms,.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif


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

        !find the limits of the current tile
        a_high= t2%ti(lt)%d(1)
        b_high= t2%ti(lt)%d(2)
        i_high= t2%ti(lt)%d(3)
        j_high= t2%ti(lt)%d(4)


        ! Energy using occupied scheme
        ! ****************************
        do j=1,occ_num
           fr_j = occ_idx(j)-o(4)   ! occupied EOS index in occupied AOS list
           if(j_high>=fr_j.and.fr_j>0)then 
              do i=1,occ_num
                 fr_i = occ_idx(i)-o(3)
                 if(i_high>=fr_i.and.fr_i>0)then
                    do b=1,t2%ti(lt)%d(2)
                       do a=1,t2%ti(lt)%d(1)

                          Eocc = Eocc + &
                             & ( t(a,b,fr_i,fr_j) + t1%elm2(a+o(1),fr_i+o(3))*t1%elm2(b+o(2),fr_j+o(4)) ) * &
                             & ( 2.0E0_tensor_dp*gmo%elm4(fr_i+o(3),a+o(1),fr_j+o(4),b+o(2)) &
                             & - gmo%elm4(fr_i+o(3),b+o(2),fr_j+o(4),a+o(1)) )

                       end do
                    end do
                 endif
              end do
           endif
        end do

        ! Energy using virtual scheme
        do a=1,virt_num
           fr_a = virt_idx(a)-o(1)
           if(a_high>=fr_a.and.fr_a>0)then
              do j=1,t2%ti(lt)%d(4)
                 do b=1,virt_num
                    fr_b = virt_idx(b)-o(2)  ! virtual EOS index in occupied AOS list
                    if(b_high>=fr_b.and.fr_b>0)then
                       do i=1,t2%ti(lt)%d(3)

                          Evirt = Evirt + &
                             & ( t(fr_a,fr_b,i,j) + t1%elm2(fr_a+o(1),i+o(3))*t1%elm2(fr_b+o(2),j+o(4)) ) * &
                             & ( 2.0E0_tensor_dp*gmo%elm4(i+o(3),fr_a+o(1),j+o(4),fr_b+o(2)) &
                             &- gmo%elm4(i+o(3),fr_b+o(2),j+o(4),fr_a+o(1)) )

                       end do
                    endif
                 end do
              end do
           endif
        end do

        nullify(t)

     enddo

     ! Hybrid scheme: Mixture of occupied and virtual partitioning schemes
     ! Ehybrid = 1/2* (Eocc + Evirt)

     call tensor_deallocate_dense(gmo)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_COMM)
#endif
     call tensor_mpi_reduce(Eocc,  root, tensor_work_comm)
     call tensor_mpi_reduce(Evirt, root, tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     fEc = 0.50E0_tensor_dp*(Eocc + Evirt)

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

#endif
  end function get_fragment_cc_energy_parallel

  !> \author Patrick Ettenhuber
  !> \date December 2012, modified several times afterwards
  !> \brief calculate aos cc energy in parallel (PDM)
  function get_cc_energy_parallel_tensor(t2,gmo,t1) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> singles amplitudes, optional so that an MP2 contribution can be calculated
     type(tensor), intent(inout),optional :: t1
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t2tile(:,:,:,:),gmotile(:,:,:,:),gmotile1d(:)
     real(tensor_dp),pointer :: gmo_tile(:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj,gmo_ts
     integer :: order_c(gmo%mode), gmo_ctidx(gmo%mode), gmo_ctdim(gmo%mode), cbuf
     real(tensor_dp), pointer :: gmo_ctile_buf(:,:),gmo_ctile(:,:,:,:)
     integer :: order_e(gmo%mode), gmo_etidx(gmo%mode), gmo_etdim(gmo%mode), ebuf
     integer(kind=tensor_standard_int) :: gmo_ccidx, gmo_ecidx
     real(tensor_dp), pointer :: gmo_etile(:,:,:,:)
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: gmo_tile_buf(:,:)
#else
     real(tensor_dp), pointer :: gmo_tile_buf(:,:)
#endif
     integer :: nt,nbuffs,nbuffs_c, nbuffs_e
     integer(kind=tensor_mpi_kind) :: mode
     integer(kind=tensor_long_int) :: tiledim
     integer, pointer :: table_iajb(:,:), table_ibja(:,:)
     integer(kind=tensor_mpi_kind), pointer :: reqC(:),reqE(:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
     integer :: tdim(4)
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     mode = MPI_MODE_NOCHECK

     !reorder gmo to have the same order as t2 - both coulomb and exchange parts
     order_c   = [2,4,1,3]
     order_e   = [4,2,1,3]

     do i=1,gmo%mode
        if(gmo%dims(order_c(i)) /= t2%dims(i))then
           call tensor_status_quit("ERROR(get_cc_energy_parallel):the assumed sorting of the&
              & gmos and t2 amplitudes is incorrect",443)
        endif
     enddo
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
     if(mod(nbuffs,2)/=0)call tensor_status_quit("ERROR(get_cc_energy_parallel): nbuffs must be an even number",3)
     nbuffs_c = nbuffs/2
     nbuffs_e = nbuffs/2

     call tensor_alloc_mem(gmo_tile_buf,int(gmo%tsize),int(nbuffs))

     E1=0.0E0_tensor_dp
     E2=0.0E0_tensor_dp
     Ec=0.0E0_tensor_dp

     if( alloc_in_dummy )then
        call tensor_lock_wins(gmo,'s',all_nodes = .true.)
        call tensor_alloc_mem(reqC,nbuffs_c)
        call tensor_alloc_mem(reqE,nbuffs_e)
     endif

     !Preload nbuffs_c tiles
     do lt=1,min(nbuffs_c-1,t2%nlti)

        !get offset for global indices and tile indices for gmo
        call get_midx(t2%ti(lt)%gt,o,t2%ntpm,t2%mode)
        do j=1,t2%mode
           gmo_ctidx(order_c(j)) = o(j)
           gmo_etidx(order_e(j)) = o(j)
        enddo

        call get_tile_dim(gmo_ctdim,gmo,gmo_ctidx)
        call get_tile_dim(gmo_etdim,gmo,gmo_etidx)


        gmo_ts = 1
        do j=1,gmo%mode
#ifdef VAR_LSDEBUG
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
           endif
#endif
           gmo_ts = gmo_ts * gmo_ctdim(j)
        enddo

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
        gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

        !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if( alloc_in_dummy )then

           call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))

        else

           call tensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
           call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)

        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        !GET EXCHANGE TILE
        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( alloc_in_dummy )then

              call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))

           else
              call tensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
              call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)

           endif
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

           call get_tile_dim(gmo_ctdim,gmo,gmo_ctidx)
           call get_tile_dim(gmo_etdim,gmo,gmo_etidx)


           gmo_ts = 1
           do j=1,gmo%mode
#ifdef VAR_LSDEBUG
              if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
                 print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
                 call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
              endif
#endif
              gmo_ts = gmo_ts * gmo_ctdim(j)
           enddo

           cbuf = mod(nt,nbuffs_c) + 1

           gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
           gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

           !GET COULOMB TILE
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( alloc_in_dummy )then

              call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))

           else
              call tensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
              call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
           endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif

           !GET EXCHANGE TILE
           if(gmo_ccidx/=gmo_ecidx)then
              ebuf = nbuffs_c + mod(nt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif
              if( alloc_in_dummy )then

                 call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))

              else
                 call tensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
                 call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)
              endif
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

        call get_tile_dim(gmo_ctdim,gmo,gmo_ctidx)
        call get_tile_dim(gmo_etdim,gmo,gmo_etidx)


        gmo_ts = 1
        do j=1,gmo%mode
#ifdef VAR_LSDEBUG
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
           endif
#endif
           gmo_ts = gmo_ts * gmo_ctdim(j)
        enddo

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
        gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if( alloc_in_dummy )then
           call tensor_mpi_wait(reqC(cbuf))
        else
           call tensor_unlock_win(gmo,int(gmo_ccidx))
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( alloc_in_dummy )then
              call tensor_mpi_wait(reqE(cbuf))
           else
              call tensor_unlock_win(gmo,int(gmo_ecidx))
           endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif
        else
           ebuf = cbuf
        endif

        tdim = t2%ti(lt)%d
#ifdef VAR_PTR_RESHAPE
     gmo_ctile(1:gmo_ctdim(1),1:gmo_ctdim(2),1:gmo_ctdim(3),1:gmo_ctdim(4)) => gmo_tile_buf(1:,cbuf)
     gmo_etile(1:gmo_etdim(1),1:gmo_etdim(2),1:gmo_etdim(3),1:gmo_etdim(4)) => gmo_tile_buf(1:,ebuf)
     t2tile(1:tdim(1),1:tdim(2),1:tdim(3),1:tdim(4)) => t2%ti(lt)%t
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(gmo_tile_buf(1,cbuf)),gmo_ctile,gmo_ctdim)
     call c_f_pointer(c_loc(gmo_tile_buf(1,ebuf)),gmo_etile,gmo_etdim)
     call c_f_pointer(c_loc(t2%ti(lt)%t(1)),t2tile,tdim)
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

     da = tdim(1)
     db = tdim(2)
     di = tdim(3)
     dj = tdim(4)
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
        !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t1,gmo_ctile,gmo_etile,&
        !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E1,E2) COLLAPSE(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da

                    E1 = E1 + ( t1%elm2(a+o(1),i+o(3))*t1%elm2(b+o(2),j+o(4)) ) * &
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
     call tensor_unlock_wins(gmo,all_nodes = .true.)
     call tensor_free_mem(reqC)
     call tensor_free_mem(reqE)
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

  call tensor_free_mem(gmo_tile_buf)

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
  Ec = 0.0E0_tensor_dp
#endif
  end function get_cc_energy_parallel_tensor

  !> \author Patrick Ettenhuber
  !> \date December 2012, modified several times afterwards
  !> \brief calculate aos cc energy in parallel (PDM)
  function get_cc_energy_parallel_tensor_new(t2,gmo,t1,buf) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor_new), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor_new), intent(in) :: t2
     !> singles amplitudes, optional so that an MP2 contribution can be calculated
     type(tensor_new), intent(inout),optional :: t1
     type(buffer_spec), intent(inout), optional :: buf
     real(tensor_dp) :: Ec
#if defined(VAR_TENSOR_CLASS) && defined(VAR_MPI)
     class(BasicTensor), pointer :: g,O,T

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
           if(present(t1))then
              select type (O)
              class is (DenseTensor)
                 Ec = PDMget_cc_energy_parallel(T,g,t1=O,buf=buf)
              class default
                 print *,"WARNING(get_cc_energy_parallel_tensor_new): singles&
                 & have the wrong type, your cc energy will be zero"
              end select
           else
              Ec = PDMget_cc_energy_parallel(T,g,buf=buf)
           endif
        end select
     end select
#endif


  end function get_cc_energy_parallel_tensor_new

#if defined(VAR_TENSOR_CLASS) && defined(VAR_MPI)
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
     class(DenseTensor), intent(inout), optional :: t1
     type(buffer_spec), intent(inout), optional :: buf
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t2tile(:,:,:,:),gmotile(:,:,:,:),gmotile1d(:)
     real(tensor_dp),pointer :: gmo_tile(:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj,gmo_ts
     integer :: gmo_ctidx(gmo%mode), gmo_ctdim(gmo%mode), cbuf
     real(tensor_dp), pointer :: gmo_ctile_buf(:,:),gmo_ctile(:,:,:,:)
     integer :: gmo_etidx(gmo%mode), gmo_etdim(gmo%mode), ebuf
     integer(kind=tensor_standard_int) :: gmo_ccidx, gmo_ecidx
     real(tensor_dp), pointer :: gmo_etile(:,:,:,:), t1p(:,:)
#ifdef VAR_PTR_RESHAPE
     real(tensor_dp), contiguous, pointer :: gmo_tile_buf(:,:), tmp(:)
#else
     real(tensor_dp), pointer :: gmo_tile_buf(:,:), tmp(:)
#endif
     integer :: nt,nbuffs,nbuffs_c, nbuffs_e
     integer(kind=tensor_mpi_kind) :: mode
     integer(kind=tensor_long_int) :: tiledim
     integer, pointer :: table_iajb(:,:), table_ibja(:,:)
     integer(kind=tensor_mpi_kind), pointer :: reqC(:),reqE(:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
     type(buffer_spec) :: buf_
     integer :: t1d(2)
     integer, parameter, dimension(4) :: order_c   = [2,4,1,3]
     integer, parameter, dimension(4) :: order_e   = [4,2,1,3]
#ifdef VAR_MPI
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     mode = MPI_MODE_NOCHECK

     !reorder gmo to have the same order as t2 - both coulomb and exchange parts
     do i=1,gmo%mode
        if(gmo%dims(order_c(i)) /= t2%dims(i))then
           call tensor_status_quit("ERROR(get_cc_energy_parallel):the assumed sorting of the&
              & gmos and t2 amplitudes is incorrect",443)
        endif
     enddo
     
     if( present(buf) )then
        buf_ = buf
     else
        call buf_%init()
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
     if(mod(nbuffs,2)/=0) call tensor_status_quit("ERROR(get_cc_energy_parallel): nbuffs must be an even number",3)


     nbuffs_c = nbuffs/2
     nbuffs_e = nbuffs/2

     !call tensor_alloc_mem(gmo_tile_buf,int(gmo%tsize),int(nbuffs))
     call buf_%set([2_tensor_long_int*gmo%tsize*nbuffs], p1=tmp)
     gmo_tile_buf(1:gmo%tsize,1:nbuffs) => tmp

     if(present(t1))then
        t1d = t1%dims
        t1p(1:t1d(1),1:t1d(2)) => t1%p
     endif

     E1=0.0E0_tensor_dp
     E2=0.0E0_tensor_dp
     Ec=0.0E0_tensor_dp

     if( alloc_in_dummy )then
        call tensor_lock_wins(gmo,'s',all_nodes = .true.)
        call tensor_alloc_mem(reqC,nbuffs_c)
        call tensor_alloc_mem(reqE,nbuffs_e)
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
#ifdef VAR_LSDEBUG
        do j=1,gmo%mode
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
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
        if( alloc_in_dummy )then

           call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))

        else

           call tensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
           call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)

        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        !GET EXCHANGE TILE
        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( alloc_in_dummy )then

              call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))

           else
              call tensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
              call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)

           endif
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
#ifdef VAR_LSDEBUG
           do j=1,gmo%mode
              if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
                 print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
                 call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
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
           if( alloc_in_dummy )then

              call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts,req=reqC(cbuf))

           else
              call tensor_lock_win(gmo,gmo_ccidx,'s',assert = mode)
              call tensor_get_tile(gmo,gmo_ccidx,gmo_tile_buf(:,cbuf),gmo_ts)
           endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_WORK )
#endif

           !GET EXCHANGE TILE
           if(gmo_ccidx/=gmo_ecidx)then
              ebuf = nbuffs_c + mod(nt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
              call time_start_phase( PHASE_COMM )
#endif
              if( alloc_in_dummy )then

                 call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts,req=reqE(cbuf))

              else
                 call tensor_lock_win(gmo,gmo_ecidx,'s',assert = mode)
                 call tensor_get_tile(gmo,gmo_ecidx,gmo_tile_buf(:,ebuf),gmo_ts)
              endif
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
#ifdef VAR_LSDEBUG
        do j=1,gmo%mode
           if(gmo_ctdim(order_c(j)) /= gmo_etdim(order_e(j)))then
              print *,me,j,"wrong",gmo_ctdim(order_c(j)),gmo_etdim(order_e(j)),"tdim",gmo_ctdim,",",gmo_etdim
              call tensor_status_quit("ERROR(get_cc_energy_parallel): something wrong with the gmo tiles",-1)
           endif
        enddo
#endif

        cbuf = mod(lt,nbuffs_c) + 1

        gmo_ccidx = get_cidx(gmo_ctidx,gmo%ntpm,gmo%mode)
        gmo_ecidx = get_cidx(gmo_etidx,gmo%ntpm,gmo%mode)

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        if( alloc_in_dummy )then
           call tensor_mpi_wait(reqC(cbuf))
        else
           call tensor_unlock_win(gmo,int(gmo_ccidx))
        endif
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif

        if(gmo_ccidx/=gmo_ecidx)then
           ebuf = nbuffs_c + mod(lt,nbuffs_c) + 1
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase( PHASE_COMM )
#endif
           if( alloc_in_dummy )then
              call tensor_mpi_wait(reqE(cbuf))
           else
              call tensor_unlock_win(gmo,int(gmo_ecidx))
           endif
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
     call tensor_unlock_wins(gmo,all_nodes = .true.)
     call tensor_free_mem(reqC)
     call tensor_free_mem(reqE)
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
  call buf_%unset()

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)

  if( .not. present(buf) )then
     call buf_%free()
  endif
#else
  Ec = 0.0E0_tensor_dp
#endif
  end function PDMget_cc_energy_parallel
#endif

  subroutine lspdm_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx)
     implicit none
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o
     integer, pointer :: idxatil(:), idxbtil(:)
     integer :: lt, di, da, dj, db, nidxa, nidxb, a_eos,b_eos
     real(tensor_dp), pointer :: tile(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     new_dims = [nEOS,nocc,nEOS,nocc] ! nEOS=Number of occupied EOS orbitals
#ifdef VAR_MPI
     if(me == root.and.tensor_full%access_type==AT_MASTER_ACCESS)then

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call pdm_tensor_sync(JOB_TENSOR_EXTRACT_VEOS,tensor_full)

     call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
     call tensor_buffer(EOS_idx,nEOS)
     call tensor_buffer(4)
     call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  endif

  call tensor_alloc_mem(idxatil,nEOS)
  call tensor_alloc_mem(idxbtil,nEOS)

  do lt=1,tensor_full%nlti

     call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

     !#ifdef VAR_PTR_RESHAPE
     !        tile(1:tensor_full%ti(lt)%d(1),1:tensor_full%ti(lt)%d(2),&
     !        &1:tensor_full%ti(lt)%d(3),1:tensor_full%ti(lt)%d(4)) => tensor_full%ti(lt)%t
     !#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(tensor_full%ti(lt)%t(1)),tile,tensor_full%ti(lt)%d)
     !#else
     !        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
     !#endif

     !get offset for tile counting
     do j=1,tensor_full%mode
        o(j)=(o(j)-1)*tensor_full%tdim(j)
     enddo

     da = tensor_full%ti(lt)%d(1)
     di = tensor_full%ti(lt)%d(2)
     db = tensor_full%ti(lt)%d(3)
     dj = tensor_full%ti(lt)%d(4)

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
                    Arr%elm4(o(1)+idxatil(a),o(2)+i,o(3)+idxbtil(b),o(4)+j) = tile(idxatil(a),i,idxbtil(b),j)
                 end do
              end do
           end do
        end do

     endif

     tile => null()
  enddo

  call tensor_free_mem(idxatil)
  call tensor_free_mem(idxbtil)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(tensor_full%access_type==AT_MASTER_ACCESS)then
     call tensor_mpi_reduce(Arr%elm1,Arr%nelms,root,tensor_work_comm)
  else if(tensor_full%access_type==AT_ALL_ACCESS)then
     call tensor_mpi_allreduce(Arr%elm1,Arr%nelms,tensor_work_comm)
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine lspdm_extract_eos_indices_virt

  subroutine lspdm_extract_eos_indices_occ(Arr,tensor_full,nEOS,EOS_idx)
     implicit none
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o
     integer, pointer :: idxitil(:), idxjtil(:)
     integer :: lt, di, da, dj, db, nidxi, nidxj, i_eos, j_eos
     real(tensor_dp), pointer :: tile(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     new_dims = [nvirt,nEOS,nvirt,nEOS] ! nEOS=Number of occupied EOS orbitals

#ifdef VAR_MPI
     if(me == root.and.tensor_full%access_type==AT_MASTER_ACCESS)then
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call pdm_tensor_sync(JOB_TENSOR_EXTRACT_OEOS,tensor_full)

     call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
     call tensor_buffer(EOS_idx,nEOS)
     call tensor_buffer(4)
     call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  endif

  call tensor_alloc_mem(idxitil,nEOS)
  call tensor_alloc_mem(idxjtil,nEOS)

  do lt=1,tensor_full%nlti

     call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

     !#ifdef VAR_PTR_RESHAPE
     !        tile(1:tensor_full%ti(lt)%d(1),1:tensor_full%ti(lt)%d(2),&
     !        &1:tensor_full%ti(lt)%d(3),1:tensor_full%ti(lt)%d(4)) => tensor_full%ti(lt)%t
     !#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(tensor_full%ti(lt)%t(1)),tile,tensor_full%ti(lt)%d)
     !#else
     !        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
     !#endif

     !get offset for tile counting
     do j=1,tensor_full%mode
        o(j)=(o(j)-1)*tensor_full%tdim(j)
     enddo

     da = tensor_full%ti(lt)%d(1)
     di = tensor_full%ti(lt)%d(2)
     db = tensor_full%ti(lt)%d(3)
     dj = tensor_full%ti(lt)%d(4)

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
                    Arr%elm4(o(1)+a,o(2)+idxitil(i),o(3)+b,o(4)+idxjtil(j)) = tile(a,idxitil(i),b,idxjtil(j))
                 end do
              end do
           end do
        end do

     endif

     tile => null()
  enddo

  call tensor_free_mem(idxitil)
  call tensor_free_mem(idxjtil)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(tensor_full%access_type==AT_MASTER_ACCESS)then
     call tensor_mpi_reduce(Arr%elm1,Arr%nelms,root,tensor_work_comm)
  else if(tensor_full%access_type==AT_ALL_ACCESS)then
     call tensor_mpi_allreduce(Arr%elm1,Arr%nelms,tensor_work_comm)
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine lspdm_extract_eos_indices_occ

#if defined(VAR_TENSOR_CLASS) && defined(VAR_MPI)
  subroutine TiledDistributedTensor_extract_eos_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     class(DenseTensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(TiledDistributedTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> extract decnp indices
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o, dims
     integer, pointer :: idxatil(:), idxbtil(:)
     integer :: lt, di, da, dj, db, nidxa, nidxb, a_eos,b_eos
     real(tensor_dp), pointer :: tile(:,:,:,:), Eos(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)
     call tensor_get_size(nnod)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals

     if( decnp )then
        new_dims = [nEOS,nocc,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals
        Eos(1:nEOS,1:nocc,1:nvirt,1:nocc) => Arr%p
     else
        new_dims = [nEOS,nocc,nEOS,nocc] ! nEOS=Number of occupied EOS orbitals
        Eos(1:nEOS,1:nocc,1:nEOS,1:nocc) => Arr%p
     endif

#ifdef VAR_MPI
     if(me == root.and.tensor_full%mpi%access_type==AT_MASTER_ACCESS)then

#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_COMM )
#endif
        call pdm_tensor_sync(JOB_TENSOR_EXTRACT_VEOS,tensor_full)

        call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
        call tensor_buffer(EOS_idx,nEOS)
        call tensor_buffer(decnp)
        call tensor_buffer(4)
        call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase( PHASE_WORK )
#endif
     endif

     !$omp workshare
     Arr%p=0.0E0_tensor_dp
     !$omp end workshare

     call tensor_alloc_mem(idxatil,nEOS)
     call tensor_alloc_mem(idxbtil,nEOS)

     if( decnp )then
        do lt=1,tensor_full%nlti

           call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

           dims = tensor_full%ti(lt)%d
           tile(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => tensor_full%ti(lt)%t

           !get offset for tile counting
           do j=1,tensor_full%mode
              o(j)=(o(j)-1)*tensor_full%tdim(j)
           enddo

           da = tensor_full%ti(lt)%d(1)
           di = tensor_full%ti(lt)%d(2)
           db = tensor_full%ti(lt)%d(3)
           dj = tensor_full%ti(lt)%d(4)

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

           tile => null()
        enddo

     else

        do lt=1,tensor_full%nlti

           call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

           dims = tensor_full%ti(lt)%d
           tile(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => tensor_full%ti(lt)%t

           !get offset for tile counting
           do j=1,tensor_full%mode
              o(j)=(o(j)-1)*tensor_full%tdim(j)
           enddo

           da = tensor_full%ti(lt)%d(1)
           di = tensor_full%ti(lt)%d(2)
           db = tensor_full%ti(lt)%d(3)
           dj = tensor_full%ti(lt)%d(4)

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

           tile => null()
        enddo

     endif

     call tensor_free_mem(idxatil)
     call tensor_free_mem(idxbtil)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     if(tensor_full%mpi%access_type==AT_MASTER_ACCESS)then
        call tensor_mpi_reduce(Arr%p,Arr%nelms,root,tensor_work_comm)
     else if(tensor_full%mpi%access_type==AT_ALL_ACCESS)then
        call tensor_mpi_allreduce(Arr%p,Arr%nelms,tensor_work_comm)
     endif
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine TiledDistributedTensor_extract_eos_virt

  subroutine TiledDistributedTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     class(DenseTensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(TiledDistributedTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> extract decnp indices
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims, o, dims
     integer, pointer :: idxitil(:), idxjtil(:)
     integer :: lt, di, da, dj, db, nidxi, nidxj, i_eos, j_eos
     real(tensor_dp), pointer :: tile(:,:,:,:), Eos(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals

     if( decnp )then
        new_dims = [nvirt,nEOS,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals
        Eos(1:nvirt,1:nEOS,1:nvirt,1:nocc) => Arr%p
     else
        new_dims = [nvirt,nEOS,nvirt,nEOS] ! nEOS=Number of occupied EOS orbitals
        Eos(1:nvirt,1:nEOS,1:nvirt,1:nEOS) => Arr%p
     endif

#ifdef VAR_MPI
     if(me == root.and.tensor_full%mpi%access_type==AT_MASTER_ACCESS)then
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call pdm_tensor_sync(JOB_TENSOR_EXTRACT_OEOS,tensor_full)

     call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
     call tensor_buffer(EOS_idx,nEOS)
     call tensor_buffer(decnp)
     call tensor_buffer(4)
     call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  endif

  call tensor_alloc_mem(idxitil,nEOS)
  call tensor_alloc_mem(idxjtil,nEOS)

  if( decnp )then
     do lt=1,tensor_full%nlti

        call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

        dims = tensor_full%ti(lt)%d
        tile(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => tensor_full%ti(lt)%t

        !get offset for tile counting
        do j=1,tensor_full%mode
           o(j)=(o(j)-1)*tensor_full%tdim(j)
        enddo

        da = tensor_full%ti(lt)%d(1)
        di = tensor_full%ti(lt)%d(2)
        db = tensor_full%ti(lt)%d(3)
        dj = tensor_full%ti(lt)%d(4)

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

        tile => null()
     enddo

  else
     do lt=1,tensor_full%nlti

        call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

        dims = tensor_full%ti(lt)%d
        tile(1:dims(1),1:dims(2),1:dims(3),1:dims(4)) => tensor_full%ti(lt)%t

        !get offset for tile counting
        do j=1,tensor_full%mode
           o(j)=(o(j)-1)*tensor_full%tdim(j)
        enddo

        da = tensor_full%ti(lt)%d(1)
        di = tensor_full%ti(lt)%d(2)
        db = tensor_full%ti(lt)%d(3)
        dj = tensor_full%ti(lt)%d(4)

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

        tile => null()
     enddo
  endif

  call tensor_free_mem(idxitil)
  call tensor_free_mem(idxjtil)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(tensor_full%mpi%access_type==AT_MASTER_ACCESS)then
     call tensor_mpi_reduce(Arr%p,Arr%nelms,root,tensor_work_comm)
  else if(tensor_full%mpi%access_type==AT_ALL_ACCESS)then
     call tensor_mpi_allreduce(Arr%p,Arr%nelms,tensor_work_comm)
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine TiledDistributedTensor_extract_eos_occ
#endif

  subroutine lspdm_extract_decnp_indices_virt(Arr,tensor_full,nEOS,EOS_idx)
     implicit none
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j
     integer, dimension(4) :: new_dims, o
     integer, pointer :: idxatil(:)
     integer :: lt, di, da, dj, db, nidxa, a_eos
     real(tensor_dp), pointer :: tile(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)    ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)    ! Total number of virtual orbitals
     new_dims = [nEOS,nocc,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals

#ifdef VAR_MPI
     if(me == root.and. tensor_full%access_type==AT_MASTER_ACCESS)then

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call pdm_tensor_sync(JOB_TENSOR_EXTRACT_VDECNP,tensor_full)

     call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
     call tensor_buffer(EOS_idx,nEOS)
     call tensor_buffer(4)
     call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  endif

  call tensor_alloc_mem(idxatil,nEOS)

  do lt=1,tensor_full%nlti

     call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

     !#ifdef VAR_PTR_RESHAPE
     !        tile(1:tensor_full%ti(lt)%d(1),1:tensor_full%ti(lt)%d(2),&
     !        &1:tensor_full%ti(lt)%d(3),1:tensor_full%ti(lt)%d(4)) => tensor_full%ti(lt)%t
     !#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(tensor_full%ti(lt)%t(1)),tile,tensor_full%ti(lt)%d)
     !#else
     !        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
     !#endif

     !get offset for tile counting
     do j=1,tensor_full%mode
        o(j)=(o(j)-1)*tensor_full%tdim(j)
     enddo

     da = tensor_full%ti(lt)%d(1)
     di = tensor_full%ti(lt)%d(2)
     db = tensor_full%ti(lt)%d(3)
     dj = tensor_full%ti(lt)%d(4)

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

     if(nidxa > 0)then

        do j=1,dj
           do b=1,db
              do i=1,di
                 do a=1,nidxa
                    Arr%elm4(o(1)+idxatil(a),o(2)+i,o(3)+b,o(4)+j) = tile(idxatil(a),i,b,j)
                 end do
              end do
           end do
        end do

     endif

     tile => null()
  enddo

  call tensor_free_mem(idxatil)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(tensor_full%access_type==AT_MASTER_ACCESS)then
     call tensor_mpi_reduce(Arr%elm1,Arr%nelms,root,tensor_work_comm)
  else if(tensor_full%access_type==AT_ALL_ACCESS)then
     call tensor_mpi_allreduce(Arr%elm1,Arr%nelms,tensor_work_comm)
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine lspdm_extract_decnp_indices_virt


  subroutine lspdm_extract_decnp_indices_occ(Arr,tensor_full,nEOS,EOS_idx)
     implicit none
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array in the order nv,no,nv,no
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j
     integer, dimension(4) :: new_dims, o
     integer, pointer :: idxitil(:)
     integer :: lt, di, da, dj, db, nidxi, i_eos
     real(tensor_dp), pointer :: tile(:,:,:,:)
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif

     call tensor_get_rank(me)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)     ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)     ! Total number of virtual orbitals
     new_dims = [nvirt,nEOS,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals

#ifdef VAR_MPI
     if(me == root.and.tensor_full%access_type==AT_MASTER_ACCESS)then

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_COMM )
#endif
     call pdm_tensor_sync(JOB_TENSOR_EXTRACT_ODECNP,tensor_full)

     call tensor_buffer(nEOS,root=root,comm=tensor_work_comm)
     call tensor_buffer(EOS_idx,nEOS)
     call tensor_buffer(4)
     call tensor_buffer(new_dims,4,finalize=.true.)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase( PHASE_WORK )
#endif
  endif

  call tensor_alloc_mem(idxitil,nEOS)

  do lt=1,tensor_full%nlti

     call get_midx(tensor_full%ti(lt)%gt,o,tensor_full%ntpm,tensor_full%mode)

     !#ifdef VAR_PTR_RESHAPE
     !        tile(1:tensor_full%ti(lt)%d(1),1:tensor_full%ti(lt)%d(2),&
     !        &1:tensor_full%ti(lt)%d(3),1:tensor_full%ti(lt)%d(4)) => tensor_full%ti(lt)%t
     !#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(tensor_full%ti(lt)%t(1)),tile,tensor_full%ti(lt)%d)
     !#else
     !        call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
     !#endif

     !get offset for tile counting
     do j=1,tensor_full%mode
        o(j)=(o(j)-1)*tensor_full%tdim(j)
     enddo

     da = tensor_full%ti(lt)%d(1)
     di = tensor_full%ti(lt)%d(2)
     db = tensor_full%ti(lt)%d(3)
     dj = tensor_full%ti(lt)%d(4)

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

     if(nidxi > 0)then

        do j=1,dj
           do b=1,db
              do i=1,nidxi
                 do a=1,da
                    Arr%elm4(o(1)+a,o(2)+idxitil(i),o(3)+b,o(4)+j) = tile(a,idxitil(i),b,j)
                 end do
              end do
           end do
        end do

     endif

     tile => null()
  enddo

  call tensor_free_mem(idxitil)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_COMM )
#endif
  if(tensor_full%access_type==AT_MASTER_ACCESS)then
     call tensor_mpi_reduce(Arr%elm1,Arr%nelms,root,tensor_work_comm)
  else if(tensor_full%access_type==AT_ALL_ACCESS)then
     call tensor_mpi_allreduce(Arr%elm1,Arr%nelms,tensor_work_comm)
  endif
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase( PHASE_WORK )
#endif

  if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#endif

  end subroutine lspdm_extract_decnp_indices_occ


  subroutine get_info_for_mpi_get_and_reorder_t1(arr,table_iajb,table_ibja, &
        & dims,ord,t1,t1tile)
     implicit none

     type(tensor), intent(in) :: arr, t1
     integer, intent(inout) :: table_iajb(:,:), table_ibja(:,:)   
     integer, intent(in) :: dims(4), ord(4)
     real(tensor_dp), intent(inout) :: t1tile(:)

     !> mode and combined idices of the tile:
     integer :: timode(4), ticomb
     !> mode index of the elmt in the tile:
     integer :: modeinti(4)
     !> mode idex of the elmt in dense array
     integer ::  modeinde(4)

     integer :: source, pos, k, idx, da, db, di, dj, a, b, i, j, dpos, didx, dwidx
#ifdef VAR_MPI
     da = dims(1)
     db = dims(2)
     di = dims(3)
     dj = dims(4)

     ! Make table of indices:
     !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(arr,ord,t1,t1tile, &
     !$OMP  table_iajb,table_ibja,da,db,di,dj) PRIVATE(i,j,k,a,b,idx,pos, &
     !$OMP  source,modeinde,modeinti,timode,ticomb,dpos,didx,dwidx) COLLAPSE(3)
     do j=1,dj
        do i=1,di
           do b=1,db
              do a=1,da
                 ! get combined index for tiles:
                 idx = a + (b-1)*da + (i-1)*da*db + (j-1)*da*db*di

                 ! GET G_IAJB ELMT FROM PDM ARRAY:    
                 modeinde = [i+ord(3),a+ord(1),j+ord(4),b+ord(2)]
                 ! get tile mode index:
                 do k=1,arr%mode
                    timode(k)   = (modeinde(k)-1)/arr%tdim(k) + 1
                    modeinti(k) = mod((modeinde(k)-1) , arr%tdim(k)) + 1
                 end do
                 ticomb = get_cidx(timode,arr%ntpm,arr%mode)
                 pos    = get_cidx(modeinti,arr%tdim,arr%mode)
                 call get_residence_of_tile(arr, ticomb, source, dpos, didx, dwidx)

                 ! get tile elmts from source:
                 table_iajb(idx,:) = [pos,source,ticomb]

                 ! GET G_IBJA ELMT FROM PDM ARRAY:    
                 modeinde = [i+ord(3),b+ord(2),j+ord(4),a+ord(1)]
                 ! get tile mode index:
                 do k=1,arr%mode
                    timode(k)   = (modeinde(k)-1)/arr%tdim(k) + 1
                    modeinti(k) = mod((modeinde(k)-1) , arr%tdim(k)) + 1
                 end do
                 ticomb = get_cidx(timode,arr%ntpm,arr%mode)
                 pos    = get_cidx(modeinti,arr%tdim,arr%mode)
                 call get_residence_of_tile(arr, ticomb, source, dpos, didx, dwidx)

                 ! get tile elmts from source:
                 table_ibja(idx,:) = [pos,source,ticomb]

                 ! reorder t1 contributions into one big tile:
                 t1tile(idx) = t1%elm2(a+ord(1),i+ord(3))*t1%elm2(b+ord(2),j+ord(4))
              enddo 
           enddo
        enddo
     enddo
     !$OMP END PARALLEL DO
#endif
  end subroutine get_info_for_mpi_get_and_reorder_t1


  function get_rpa_energy_parallel(t2,gmo) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E1,E2,Ec
     real(tensor_dp),pointer :: t(:,:,:,:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj
     logical :: use_bg
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod

     call tensor_get_rank(me)

#ifdef VAR_MPI
     !Get the slaves to this routine
     if(me==root)then
        call pdm_tensor_sync(JOB_GET_RPA_ENERGY,t2,gmo)
     endif

     use_bg = (tensor_bg_init()) .and. (tensor_bg_free() > gmo%nelms)

     call memory_allocate_tensor_dense(gmo, use_bg)
     call cp_tileddata2fort(gmo,gmo%elm1,gmo%nelms,.true.)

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
        !count over local indices
        !count over local indices
        !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(gmo,o,t,&
        !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E2) COLLAPSE(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da

                    E2 = E2 + t(a,b,i,j)*&
                       & (1.0E0_tensor_dp*  gmo%elm4(i+o(3),a+o(1),j+o(4),b+o(2)))

                 enddo 
              enddo
           enddo
        enddo
        !$OMP END PARALLEL DO
        nullify(t)
     enddo

     call tensor_deallocate_dense(gmo)

     call tensor_mpi_reduce(E2,root,tensor_work_comm)

     Ec = E2
     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
     Ec = 0.0E0_tensor_dp
#endif
  end function get_rpa_energy_parallel


  function get_sosex_cont_parallel(t2,gmo) result(Ec)
     implicit none
     !> two electron integrals in the mo-basis
     type(tensor), intent(inout) :: gmo
     !> doubles amplitudes
     type(tensor), intent(in) :: t2
     !> on return Ec contains the correlation energy
     real(tensor_dp) :: E2,Ec
     real(tensor_dp),pointer :: t(:,:,:,:)
     integer :: lt,i,j,a,b,o(t2%mode),da,db,di,dj
     logical :: use_bg
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod

     call tensor_get_rank(me)

#ifdef VAR_MPI
     !Get the slaves to this routine
     if(me==root)then
        call pdm_tensor_sync(JOB_GET_SOS_ENERGY,t2,gmo)
     endif

     use_bg = (tensor_bg_init()) .and. (tensor_bg_free() > gmo%nelms)

     call memory_allocate_tensor_dense(gmo,use_bg)
     call cp_tileddata2fort(gmo,gmo%elm1,gmo%nelms,.true.)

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
        !count over local indices
        !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(gmo,o,t,&
        !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) REDUCTION(+:E2) COLLAPSE(3)
        do j=1,dj
           do i=1,di
              do b=1,db
                 do a=1,da

                    E2 = E2 + t(a,b,i,j)*&
                       & (-0.5E0_tensor_dp* gmo%elm4(i+o(3),b+o(2),j+o(4),a+o(1)) )

                 enddo 
              enddo
           enddo
        enddo
        !$OMP END PARALLEL DO
        nullify(t)
     enddo

     call tensor_deallocate_dense(gmo)

     call tensor_mpi_reduce(E2,root,tensor_work_comm)

     Ec = E2
     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
#else
     Ec = 0.0E0_tensor_dp
#endif
  end function get_sosex_cont_parallel

  subroutine lspdm_get_starting_guess(iajb,t2,oof,vvf,spec,prec) 
     implicit none
     type(tensor), intent(inout) :: iajb,t2,oof,vvf
     real(tensor_dp), pointer :: buf_c(:),buf_e(:),t(:,:,:,:),c(:,:,:,:), e(:,:,:,:)
     integer, intent(in) :: spec
     logical, intent(in) :: prec
     integer :: gtidx,lt,o(t2%mode),da,db,di,dj,a,b,i,j,nelms,bcast_spec
     logical :: bcast_prec
     integer :: order_c(4), order_e(4), gmo_ctidx(4), gmo_etidx(4)
     integer(kind=tensor_standard_int) :: gmo_ccidx, gmo_ecidx
     integer, parameter :: MP2AMP       = 1
     integer, parameter :: CCSD_LAG_RHS = 2
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)
#ifdef VAR_MPI

     order_c = [3,1,4,2]
     order_e = [3,2,4,1]

     !sanity checks
     if(t2%access_type /= iajb%access_type)then
        call tensor_status_quit("ERROR(lspdm_get_mp2_starting_guess): pdm tensors should have the same access types",-1)
     endif
     if(oof%itype /= vvf%itype)then
        call tensor_status_quit("ERROR(lspdm_get_mp2_starting_guess): Fock matrices should have the same types",-1)
     endif

     do i=1,t2%mode
        if( iajb%dims(i) /= t2%dims(order_c(i)))then
           call tensor_status_quit("ERROR(lspdm_get_mp2_starting_guess): dimensions of iajb and t2 not in the assumed order",-1)
        endif
        if( iajb%tdim(i) /= t2%tdim(order_c(i)))then
           call tensor_status_quit("ERROR(lspdm_get_mp2_starting_guess): tiling of iajb and t2 not as expected",-1)
        endif
     enddo

     if(t2%access_type == AT_MASTER_ACCESS .and. me == root)then
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_COMM)
#endif
        call pdm_tensor_sync(JOB_GET_MP2_ST_GUESS,iajb,t2,oof,vvf)
#ifdef TENSORS_IN_LSDALTON
        call time_start_phase(PHASE_WORK)
#endif
        bcast_spec = spec
        bcast_prec = prec
        call tensor_mpi_bcast(bcast_spec,root,tensor_work_comm)
        call tensor_mpi_bcast(bcast_prec,root,tensor_work_comm)
     endif

     if( oof%itype == TT_DENSE .or. oof%itype == TT_REPLICATED )then

        !TODO: introduce prefetching of tiles and adapt to alloc_in_dummy
        call tensor_alloc_mem(buf_c,iajb%tsize)
        if( spec == CCSD_LAG_RHS )then
           call tensor_alloc_mem(buf_e,iajb%tsize)
        endif

        do lt=1,t2%nlti

           gtidx = t2%ti(lt)%gt
           nelms = t2%ti(lt)%e

           da = t2%ti(lt)%d(1)
           db = t2%ti(lt)%d(2)
           di = t2%ti(lt)%d(3)
           dj = t2%ti(lt)%d(4)

           !get offset for global indices
           call get_midx(gtidx,o,t2%ntpm,t2%mode)

           !get tile numbers for e and c tiles
           do j=1,t2%mode
              gmo_ctidx(j) = o(order_c(j))
              gmo_etidx(j) = o(order_e(j))
           enddo
           gmo_ccidx = get_cidx(gmo_ctidx,iajb%ntpm,iajb%mode)
           gmo_ecidx = get_cidx(gmo_etidx,iajb%ntpm,iajb%mode)

#ifdef TENSORS_IN_LSDALTON
           call time_start_phase(PHASE_COMM)
#endif
           call tensor_get_tile(iajb,gmo_ccidx,buf_c,nelms)
           if( spec == CCSD_LAG_RHS .and. gmo_ccidx/=gmo_ecidx)then
              call tensor_get_tile(iajb,gmo_ecidx,buf_e,nelms)
           endif
#ifdef TENSORS_IN_LSDALTON
           call time_start_phase(PHASE_WORK)
#endif

#ifdef VAR_PTR_RESHAPE
           t(1:t2%ti(lt)%d(1),1:t2%ti(lt)%d(2),1:t2%ti(lt)%d(3),1:t2%ti(lt)%d(4)) => t2%ti(lt)%t
           c(1:di,1:da,1:dj,1:db) => buf_c
           if( spec == CCSD_LAG_RHS )then
              if(gmo_ccidx/=gmo_ecidx)then
                 e(1:di,1:db,1:dj,1:da) => buf_e
              else
                 e(1:di,1:db,1:dj,1:da) => buf_c
              endif
           endif
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
           call c_f_pointer( c_loc(t2%ti(lt)%t(1)), t, t2%ti(lt)%d )
           call c_f_pointer( c_loc(buf_c(1)), c, [di,da,dj,db] )
           if( spec == CCSD_LAG_RHS )then
              if(gmo_ccidx/=gmo_ecidx)then
                 call c_f_pointer( c_loc(buf_e(1)), e, [di,db,dj,da] )
              else
                 call c_f_pointer( c_loc(buf_c(1)), e, [di,db,dj,da] )
              endif
           endif
#else
           call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

           do j=1,t2%mode
              o(j)=(o(j)-1)*t2%tdim(j)
           enddo

           !count over local indices
           select case(spec)
           case(MP2AMP)
              !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(c,o,t,oof,vvf,&
              !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) COLLAPSE(3)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          t(a,b,i,j) = c(i,a,j,b) 

                       enddo 
                    enddo
                 enddo
              enddo
              !$OMP END PARALLEL DO
           case(CCSD_LAG_RHS)
              !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(c,e,o,t,oof,vvf,&
              !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) COLLAPSE(3)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          t(a,b,i,j) = -4.0E0_tensor_dp * c(i,a,j,b) + 2.0E0_tensor_dp * e(i,b,j,a) 

                       enddo 
                    enddo
                 enddo
              enddo
              !$OMP END PARALLEL DO
           case default
              call tensor_status_quit("ERROR(lspdm_get_starting_guess): wrong coice of spec",-1)
           end select

           if(prec)then
              !count over local indices
              !$OMP  PARALLEL DO DEFAULT(NONE) SHARED(o,t,oof,vvf,&
              !$OMP  da,db,di,dj) PRIVATE(i,j,a,b) COLLAPSE(3)
              do j=1,dj
                 do i=1,di
                    do b=1,db
                       do a=1,da

                          t(a,b,i,j) = t(a,b,i,j) / &
                             & (oof%elm2(o(3)+i,o(3)+i) - vvf%elm2(o(1)+a,o(1)+a) &
                             &+ oof%elm2(o(4)+j,o(4)+j) - vvf%elm2(o(2)+b,o(2)+b))

                       enddo 
                    enddo
                 enddo
              enddo
              !$OMP END PARALLEL DO
           endif

           t => null()
           c => null()
           e => null()

        enddo

        call tensor_free_mem(buf_c)
        if( spec == CCSD_LAG_RHS )then
           call tensor_free_mem(buf_e)
        endif

     else
        call tensor_status_quit("ERROR(lspdm_get_mp2_starting_guess): the routine does not accept this type of fock matrix",-1)
     end if

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_IDLE)
#endif
     call tensor_mpi_barrier(tensor_work_comm)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
#endif
  end subroutine lspdm_get_starting_guess



  !> \brief doubles preconditionning routine for pdm distributed doubles
  !amplitudes
  !> \author Patrick Ettenhuber
  !> \date december 2012
  subroutine precondition_doubles_parallel(omega2,ppfock,qqfock,prec)
     implicit none
     !> doubles residual, occupied and virtual blocks of the fock matrix
     type(tensor), intent(in) :: omega2,ppfock,qqfock
     !> output is the preconditioned doubles residual
     type(tensor), intent(inout) :: prec
     integer :: lt,a, b, i, j, dims(4)
     real(tensor_dp),pointer :: om(:,:,:,:),pp(:,:),qq(:,:),p(:,:,:,:)
     real(tensor_dp) :: nrm
     integer :: t(4),da,db,di,dj
     integer(kind=tensor_mpi_kind), parameter :: root = 0
     integer(kind=tensor_mpi_kind) :: me, nnod
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif

     call tensor_get_rank(me)

#ifdef VAR_MPI

     !CHECK if the distributions are the same, if it becomes necessary, that they
     !are not, then this routine has to be rewritten
     if(omega2%tdim(1)/=prec%tdim(1).or.omega2%tdim(2)/=prec%tdim(2).or.&
        &omega2%tdim(3)/=prec%tdim(3).or.omega2%tdim(4)/=prec%tdim(4))then
     call tensor_status_quit("ERROR(precondition_doubles_parallel):omega2 and prec have&
        &different distributions", lspdm_stdout)
  endif
  !Get the slaves to this routine
  if(me==root)then
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_COMM)
#endif
     call pdm_tensor_sync(JOB_PREC_DOUBLES_PAR,omega2,ppfock,qqfock,prec)
#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif
  endif

  dims=prec%dims

  !TODO: introduce prefetching of tiles, but not so important if the offset
  !for prec and omega2 is chosen to be the same

  !do a loop over the local tiles of the preconditioned matrix and get the
  !corresponding tiles of the residual to form the preconditioned residual
  do lt=1,prec%nlti

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_COMM)
#endif

     call tensor_get_tile(omega2,prec%ti(lt)%gt,prec%ti(lt)%t,prec%ti(lt)%e)

#ifdef TENSORS_IN_LSDALTON
     call time_start_phase(PHASE_WORK)
#endif


#ifdef VAR_PTR_RESHAPE
     om(1:prec%ti(lt)%d(1),1:prec%ti(lt)%d(2),1:prec%ti(lt)%d(3),1:prec%ti(lt)%d(4)) => prec%ti(lt)%t
#elif defined(COMPILER_UNDERSTANDS_FORTRAN_2003)
     call c_f_pointer(c_loc(prec%ti(lt)%t(1)),om,prec%ti(lt)%d)
#else
     call tensor_status_quit("ERROR, YOUR COMPILER IS NOT F2003 COMPATIBLE",-1)
#endif

     !get offset for global indices
     call get_midx(prec%ti(lt)%gt,dims,prec%ntpm,prec%mode)
     do j=1,prec%mode
        dims(j)=(dims(j)-1)*prec%tdim(j)
     enddo

     !workaround for intel OMP error
     da = prec%ti(lt)%d(1)
     db = prec%ti(lt)%d(2)
     di = prec%ti(lt)%d(3)
     dj = prec%ti(lt)%d(4)

     !count over local indices
     !$OMP  PARALLEL DO DEFAULT(NONE)  SHARED(om,dims,&
     !$OMP  ppfock,qqfock,da,db,di,dj) PRIVATE(i,j,a,b) COLLAPSE(3)
     do j=1,dj
        do i=1,di
           do b=1,db
              do a=1,da

                 om(a,b,i,j) = om(a,b,i,j) / &
                    ( ppfock%elm2(i+dims(3),i+dims(3)) - qqfock%elm2(a+dims(1),a+dims(1)) + &
                    ppfock%elm2(j+dims(4),j+dims(4)) - qqfock%elm2(b+dims(2),b+dims(2)) )

              enddo 
           enddo
        enddo
     enddo
     !$OMP END PARALLEL DO
     nullify(om)
  enddo

  !crucial barrier, wait for all slaves to finish their jobs
#ifdef TENSORS_IN_LSDALTON
  call time_start_phase(PHASE_IDLE)
#endif

  call tensor_mpi_barrier(tensor_work_comm)

#ifdef TENSORS_IN_LSDALTON
  call time_start_phase(PHASE_WORK)
#endif
#endif
  end subroutine precondition_doubles_parallel

  !> \brief Extract EOS indices from array for both occupied and virtual partitioning schemes:
  !> 1. tensor_occEOS: The occupied orbitals not assigned to the central atom are removed while
  !>                the virtual indices are unchanged.
  !> 2. tensor_virtEOS: The virtual orbitals not assigned to the central atom are removed while
  !>                 the occupied indices are unchanged.
  !> \author Patrick Ettenhuber, adapted from Kasper Kristensen
  !> \date August 2014
  subroutine tensor_extract_eos_indices_tensor(tensor_orig,no,nv,idxo,idxv,tensor_occEOS,tensor_virtEOS)


    implicit none
    !> Original array with AOS fragment indices for both occ and virt spaces
    type(tensor),intent(in) :: tensor_orig
    !number of occupied and virtual EOS indices
    integer, intent(in) :: no, nv
    !mapping arrays
    integer, intent(in) :: idxo(no), idxv(nv)

    !> Array where occupied EOS indices are extracted
    type(tensor),intent(inout),optional :: tensor_occEOS
    !> Array where virtual EOS indices are extracted
    type(tensor),intent(inout),optional :: tensor_virtEOS

    ! Extract virtual EOS indices and leave occupied indices untouched
    ! ****************************************************************

    if(present(tensor_virtEOS))then
       call tensor_extract_eos_indices_virt(tensor_virtEOS,tensor_orig,nv,idxv(1:nv))
    endif

    ! Extract occupied EOS indices and leave virtual indices untouched
    ! ****************************************************************

    if(present(tensor_occEOS))then
       call tensor_extract_eos_indices_occ(tensor_occEOS,tensor_orig,no,idxo(1:no))
    endif

  end subroutine tensor_extract_eos_indices_tensor


  subroutine tensor_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx)

     implicit none
     !> Array output where EOS indices are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j,ax,bx
     integer, dimension(4) :: new_dims

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)   ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)   ! Total number of virtual orbitals
     new_dims = [nEOS,nocc,nEOS,nocc] ! nEOS=Number of virtual EOS orbitals


     ! Sanity checks
     ! *************

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('tensor_extract_eos_indices_virt: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('tensor_extract_eos_indices_virt: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of virt orbitals
     if(nEOS > nvirt) then
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        write(lspdm_stdout,*) 'nEOS  = ', nEOS
        call tensor_status_quit('array_extract_eos_indices_virt_memory: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & virtual orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of virtual orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nvirt) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
           write(lspdm_stdout,*) 'nvirt   = ', nvirt
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('array_extract_eos_indices_virt_memory: &
              & EOS index value larger than nvirt!',lspdm_stdout)
        end if
     end do

     ! Extract virtual EOS indices and store in Arr
     ! ********************************************

     ! Initiate Arr with new dimensions (nvirt_EOS,nocc,nvirt_EOS,nocc) on the
     ! local node, as the tensor will be small enough to store locally
     !call tensor_init(Arr,new_dims,4)

     select case ( tensor_full%itype )
     case( TT_DENSE, TT_REPLICATED )

        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
        do j=1,nocc
           do b=1,nEOS
              bx=EOS_idx(b)
              do i=1,nocc
                 do a=1,nEOS
                    ax=EOS_idx(a)
                    Arr%elm4(a,i,b,j) = tensor_full%elm4(ax,i,bx,j)
                 end do
              end do
           end do
        end do

     case( TT_TILED_DIST )

        Arr%elm1 = 0.0E0_tensor_dp

        call lspdm_extract_eos_indices_virt(Arr,tensor_full,nEOS,EOS_idx)

     case default
        call tensor_status_quit("ERROR(tensor_extract_eos_indices_virt): NO PDM version implemented yet",-1)
     end select


  end subroutine tensor_extract_eos_indices_virt

  subroutine tensor_extract_eos_indices_occ(Arr,tensor_full,nEOS,EOS_idx)
     implicit none
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: Arr
     !> Original array
     type(tensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     new_dims = [nvirt,nEOS,nvirt,nEOS] ! nEOS=Number of occupied EOS orbitals

     ! Sanity checks
     ! *************
     if( tensor_full%mode /= 4)then
        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): wrong mode of tensor_full",-1)
     endif

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
     if(nEOS > nocc) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nEOS = ', nEOS
        call tensor_status_quit('tensor_extract_eos_indices_occ: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of occupied orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nocc) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
           write(lspdm_stdout,*) 'nocc = ', nocc
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('tensor_extract_eos_indices_occ: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do


     ! Extract occupied EOS indices and store in Arr
     ! *********************************************

     ! Initiate Arr with new dimensions (nvirt,nocc_EOS,nvirt,nocc_EOS)
     !call tensor_init(Arr,new_dims,4)

     select case( tensor_full%itype )
     case( TT_DENSE, TT_REPLICATED )

        ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
        do j=1,nEOS
           jx=EOS_idx(j)
           do b=1,nvirt
              do i=1,nEOS
                 ix=EOS_idx(i)
                 do a=1,nvirt
                    Arr%elm4(a,i,b,j) = tensor_full%elm4(a,ix,b,jx)
                 end do
              end do
           end do
        end do

     case( TT_TILED_DIST )

        Arr%elm1 = 0.0E0_tensor_dp

        call lspdm_extract_eos_indices_occ(Arr,tensor_full,nEOS,EOS_idx)

     case default
        call tensor_status_quit("ERROR(tensor_extract_eos_indices_occ): NO PDM version implemented yet",-1)
     end select


  end subroutine tensor_extract_eos_indices_occ

  !> \brief Extract EOS indices from array for both occupied and virtual partitioning schemes:
  !> 1. tensor_occEOS: The occupied orbitals not assigned to the central atom are removed while
  !>                the virtual indices are unchanged.
  !> 2. tensor_virtEOS: The virtual orbitals not assigned to the central atom are removed while
  !>                 the occupied indices are unchanged.
  !> \author Patristensen
  !> \date August 2014
  subroutine tensor_extract_eos_indices_tensor_new(tensor_orig,noEOS,nvEOS,idxo,idxv,tensor_occEOS,tensor_virtEOS,decnp)

    implicit none
    !> Original array with AOS fragment indices for both occ and virt spaces
    type(tensor_new),intent(in) :: tensor_orig
    !number of occupied and virtual EOS indices
    integer, intent(in) :: noEOS, nvEOS
    !mapping arrays
    integer, intent(in) :: idxo(noEOS), idxv(nvEOS)
    !> Array where occupied EOS indices are extracted
    type(tensor_new),intent(inout),optional :: tensor_occEOS
    !> Array where virtual EOS indices are extracted
    type(tensor_new),intent(inout),optional :: tensor_virtEOS
    ! decnp indices?
    logical, intent(in), optional :: decnp

#ifdef VAR_TENSOR_CLASS
    class(BasicTensor), pointer :: T,V,O
    integer :: no, nv
    integer :: dims(4)
    logical :: decnp_int
    T => tensor_orig%p

    decnp_int = .false.
    if(present(decnp)) decnp_int = decnp

    dims = tensor_orig%get_dims()
    nv   = dims(1)
    no   = dims(2)

    select type(T)
    class is (SweetTensor)

       ! Extract virtual EOS indices and leave occupied indices untouched
       ! ****************************************************************

       if(present(tensor_virtEOS))then
          if( decnp )then
             call tensor_init_dense(tensor_virtEOS%p,[nvEOS,no,nv,no],4)
          else
             call tensor_init_dense(tensor_virtEOS%p,[nvEOS,no,nvEOS,no],4)
          endif

          V=>tensor_virtEOS%p

          select type(V)
          class is (DenseTensor)
             call SweetTensor_extract_eos_virt(V,T,nvEOS,idxv(1:nvEOS),decnp_int)
          end select

          V => null()

       endif

       ! Extract occupied EOS indices and leave virtual indices untouched
       ! ****************************************************************

       if(present(tensor_occEOS))then
          if( decnp )then
             call tensor_init_dense(tensor_occEOS%p,[nv,noEOS,nv,no],4)
          else
             call tensor_init_dense(tensor_occEOS%p,[nv,noEOS,nv,noEOS],4)
          endif

          O=>tensor_occEOS%p

          select type(O)
          class is (DenseTensor)
             call SweetTensor_extract_eos_occ(O,T,noEOS,idxo(1:noEOS),decnp_int)
          end select

          O => null()

       endif
    end select
#endif

  end subroutine tensor_extract_eos_indices_tensor_new
#ifdef VAR_TENSOR_CLASS
  subroutine SweetTensor_extract_eos_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)

     implicit none
     !> Array output where EOS indices are extracted
     class(DenseTensor),intent(inout) :: Arr
     !> Original array
     class(SweetTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> extract decnp indices ? if not normal eos indices
     logical, intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ax,bx
     integer, dimension(4) :: new_dims
     real(tensor_dp), pointer :: h1(:,:,:,:), h2(:,:,:,:)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)   ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)   ! Total number of virtual orbitals
     new_dims = [nEOS,nocc,nEOS,nocc] ! nEOS=Number of virtual EOS orbitals


     ! Sanity checks
     ! *************

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('SweetTensor_extract_eos_virt: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('SweetTensor_extract_eos_virt: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of virt orbitals
     if(nEOS > nvirt) then
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        write(lspdm_stdout,*) 'nEOS  = ', nEOS
        call tensor_status_quit('array_extract_eos_indices_virt_memory: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & virtual orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of virtual orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nvirt) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
           write(lspdm_stdout,*) 'nvirt   = ', nvirt
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('array_extract_eos_indices_virt_memory: &
              & EOS index value larger than nvirt!',lspdm_stdout)
        end if
     end do

     ! Extract virtual EOS indices and store in Arr
     ! ********************************************
     select type ( tensor_full )
     class is ( DenseTensor )

        h1(1:nvirt,1:nocc,1:nvirt,1:nocc) => tensor_full%p

        if( decnp )then
           h2(1:nEOS,1:nocc,1:nvirt,1:nocc)   => Arr%p

           ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
           !$omp parallel do default(none) shared(h1,h2,nocc,nEOS,EOS_idx,nvirt) private(i,j,a,b,ax,bx) collapse(2)
           do j=1,nocc
              do b=1,nvirt
                 do i=1,nocc
                    do a=1,nEOS
                       ax=EOS_idx(a)
                       h2(a,i,b,j) = h1(ax,i,b,j)
                    end do
                 end do
              end do
           end do
           !$omp end parallel do
        else
           h2(1:nEOS,1:nocc,1:nEOS,1:nocc)   => Arr%p

           ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
           !$omp parallel do default(none) shared(h1,h2,nocc,nEOS,EOS_idx) private(i,j,a,b,ax,bx) collapse(2)
           do j=1,nocc
              do b=1,nEOS
                 bx=EOS_idx(b)
                 do i=1,nocc
                    do a=1,nEOS
                       ax=EOS_idx(a)
                       h2(a,i,b,j) = h1(ax,i,bx,j)
                    end do
                 end do
              end do
           end do
           !$omp end parallel do
        endif

        h1 => null()
        h2 => null()

#ifdef VAR_MPI
     type is ( TiledDistributedTensor )

        !$omp workshare
        Arr%p = 0.0E0_tensor_dp
        !$omp end workshare

        call TiledDistributedTensor_extract_eos_virt(Arr,tensor_full,nEOS,EOS_idx,decnp)
#endif

     class default
        call tensor_status_quit("ERROR(SweetTensor_extract_eos_virt): NO PDM version implemented yet",-1)
     end select


  end subroutine SweetTensor_extract_eos_virt

  subroutine SweetTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
     implicit none
     !> Array where EOS indices where are extracted
     class(DenseTensor),intent(inout) :: Arr
     !> Original array
     class(SweetTensor),intent(in) :: tensor_full
     !> Number of EOS indices
     integer,intent(in) :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, dimension(nEOS),intent(in) :: EOS_idx
     !> decnp stuff
     logical,intent(in) :: decnp
     integer :: nocc,nvirt,i,a,b,j,ix,jx
     integer, dimension(4) :: new_dims
     real(tensor_dp), pointer :: h1(:,:,:,:), h2(:,:,:,:)

     ! Initialize stuff
     ! ****************
     nocc     = tensor_full%dims(2)  ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)  ! Total number of virtual orbitals
     new_dims = [nvirt,nEOS,nvirt,nEOS] ! nEOS=Number of occupied EOS orbitals

     ! Sanity checks
     ! *************
     if( tensor_full%mode /= 4)then
        call tensor_status_quit("ERROR(SweetTensor_extract_eos_occ): wrong mode of tensor_full",-1)
     endif

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('SweetTensor_extract_eos_occ: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('SweetTensor_extract_eos_occ: &
           & Arr dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
     if(nEOS > nocc) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nEOS = ', nEOS
        call tensor_status_quit('SweetTensor_extract_eos_occ: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of occupied orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nocc) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
           write(lspdm_stdout,*) 'nocc = ', nocc
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('SweetTensor_extract_eos_occ: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do


     ! Extract occupied EOS indices and store in Arr
     ! *********************************************

     select type ( tensor_full )
     class is ( DenseTensor )

        h1(1:nvirt,1:nocc,1:nvirt,1:nocc) => tensor_full%p

        if( decnp )then
           h2(1:nvirt,1:nEOS,1:nvirt,1:nocc)  => Arr%p

           ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
           !$omp parallel do default(none) shared(h1,h2,nocc,nEOS,EOS_idx,nvirt) private(i,j,a,b,ix) collapse(2)
           do j=1,nocc
              do b=1,nvirt
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       h2(a,i,b,j) = h1(a,ix,b,j)
                    end do
                 end do
              end do
           end do
           !$omp end parallel do
        else
           h2(1:nvirt,1:nEOS,1:nvirt,1:nEOS)  => Arr%p

           ! Set Arr equal to the EOS indices of the original Arr array (tensor_full)
           !$omp parallel do default(none) shared(h1,h2,nvirt,nEOS,EOS_idx) private(i,j,a,b,ix,jx)
           do j=1,nEOS
              jx=EOS_idx(j)
              do b=1,nvirt
                 do i=1,nEOS
                    ix=EOS_idx(i)
                    do a=1,nvirt
                       h2(a,i,b,j) = h1(a,ix,b,jx)
                    end do
                 end do
              end do
           end do
           !$omp end parallel do
        endif

        h1 => null()
        h2 => null()

#ifdef VAR_MPI
     type is ( TiledDistributedTensor )

        !$omp workshare
        Arr%p = 0.0E0_tensor_dp
        !$omp end workshare

        call TiledDistributedTensor_extract_eos_occ(Arr,tensor_full,nEOS,EOS_idx,decnp)
#endif

     class default
        call tensor_status_quit("ERROR(SweetTensor_extract_eos_occ): NO PDM version implemented yet",-1)
     end select


  end subroutine SweetTensor_extract_eos_occ
#endif


  !> Purpose: Extract energy indices for DECNP calculation, based on Patrick routine
  !
  !> Author:  Pablo Baudin
  !> Date:    Feb. 2015
  subroutine tensor_extract_decnp_indices(tensor_full,noEOS,nvEOS,idxo,idxv,ArrOcc,ArrVir)

     implicit none

     !> Original array
     type(tensor),intent(in) :: tensor_full
     integer, intent(in) :: noEOS, nvEOS
     integer, target, intent(in) :: idxo(noEOS), idxv(nvEOS)
     !> Array where EOS indices where are extracted
     type(tensor),intent(inout) :: ArrOcc, ArrVir

     !> Number of EOS indices
     integer :: nEOS
     !> List of EOS indices in the total (EOS+buffer) list of orbitals
     integer, pointer :: EOS_idx(:)
     integer :: nocc,nvirt,i,a,b,j,ix,ax
     integer, dimension(4) :: new_dims

     !---------------------------------------------------------------------
     !                 EXTRACT OCCUPIED PARTITIONING ARRAY
     !---------------------------------------------------------------------

     ! Initialize stuff
     ! ****************
     nEOS     = noEOS
     EOS_idx  => idxo(1:nEOS)
     nocc     = tensor_full%dims(2)     ! Total number of occupied orbitals
     nvirt    = tensor_full%dims(1)     ! Total number of virtual orbitals
     new_dims = [nvirt,nEOS,nvirt,nocc] ! nEOS=Number of occupied EOS orbitals

     ! Sanity checks
     ! *************
     if( tensor_full%mode /= 4)then
        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): wrong mode of tensor_full",-1)
     endif

     ! 1. Positive number of orbitals
     if( (nocc<1) .or. (nvirt<1) ) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        call tensor_status_quit('tensor_extract_decnp_indices: &
           & Negative or zero number of orbitals!',lspdm_stdout)
     end if

     ! 2. Array structure is (virt,occ,virt,occ)
     if( (nvirt/=tensor_full%dims(3)) .or. (nocc/=tensor_full%dims(4)) ) then
        write(lspdm_stdout,*) 'tensor_full%dims(1) = ', tensor_full%dims(1)
        write(lspdm_stdout,*) 'tensor_full%dims(2) = ', tensor_full%dims(2)
        write(lspdm_stdout,*) 'tensor_full%dims(3) = ', tensor_full%dims(3)
        write(lspdm_stdout,*) 'tensor_full%dims(4) = ', tensor_full%dims(4)
        call tensor_status_quit('tensor_extract_decnp_indices: &
           & ArrOcc dimensions does not match (virt,occ,virt,occ) structure!',lspdm_stdout)
     end if

     ! 3. EOS dimension must be smaller than (or equal to) total number of occ orbitals
     if(nEOS > nocc) then
        write(lspdm_stdout,*) 'nocc = ', nocc
        write(lspdm_stdout,*) 'nEOS = ', nEOS
        call tensor_status_quit('tensor_extract_decnp_indices: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & occupied orbitals!',lspdm_stdout)
     end if

     ! 4. EOS indices must not exceed total number of occupied orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nocc) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nocc!'
           write(lspdm_stdout,*) 'nocc = ', nocc
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('tensor_extract_decnp_indices: &
              & EOS index value larger than nocc!',lspdm_stdout)
        end if
     end do


     ! Extract occupied EOS indices and store in ArrOcc
     ! ************************************************

     ! Initiate ArrOcc with new dimensions (nvirt,nocc,nvirt,nocc_EOS)
     !call tensor_init(ArrOcc,new_dims,4)

     select case( tensor_full%itype )
     case( TT_DENSE, TT_REPLICATED )

        ! Set ArrOcc equal to the EOS indices of the original ArrOcc array (tensor_full)
        do j=1,nocc
           do b=1,nvirt
              do i=1,nEOS
                 ix=EOS_idx(i)
                 do a=1,nvirt
                    ArrOcc%elm4(a,i,b,j) = tensor_full%elm4(a,ix,b,j)
                 end do
              end do
           end do
        end do

     case( TT_TILED_DIST )

        ArrOcc%elm1 = 0.0E0_tensor_dp

        call lspdm_extract_decnp_indices_occ(ArrOcc,tensor_full,nEOS,EOS_idx)

     case default
        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): NO PDM version implemented yet",-1)
     end select

     !---------------------------------------------------------------------
     !                 EXTRACT VIRTUAL PARTITIONING ARRAY
     !---------------------------------------------------------------------

     ! Initialize stuff
     ! ****************
     nEOS     = nvEOS
     EOS_idx  => idxv(1:nEOS)
     new_dims = [nEOS,nocc,nvirt,nocc]  ! nEOS=Number of virtual EOS orbitals


     ! Sanity checks
     ! *************

     ! 5. EOS dimension must be smaller than (or equal to) total number of virt orbitals
     if(nEOS > nvirt) then
        write(lspdm_stdout,*) 'nvirt = ', nvirt
        write(lspdm_stdout,*) 'nEOS  = ', nEOS
        call tensor_status_quit('tensor_extract_decnp_indices: &
           & Number of EOS orbitals must be smaller than (or equal to) total number of &
           & virtual orbitals!',lspdm_stdout)
     end if

     ! 6. EOS indices must not exceed total number of virtual orbitals
     do i=1,nEOS
        if(EOS_idx(i) > nvirt) then
           write(lspdm_stdout,'(a,i6,a)') 'EOS index number ', i, ' is larger than nvirt!'
           write(lspdm_stdout,*) 'nvirt   = ', nvirt
           write(lspdm_stdout,*) 'EOS_idx = ', EOS_idx(i)
           call tensor_status_quit('tensor_extract_decnp_indices: &
              & EOS index value larger than nvirt!',lspdm_stdout)
        end if
     end do

     ! Extract virtual EOS indices and store in ArrVir
     ! ***********************************************

     ! Initiate ArrVir with new dimensions (nvirt_EOS,nocc,nvirt_EOS,nocc) on the
     ! local node, as the tensor will be small enough to store locally
     !call tensor_init(ArrVir,new_dims,4)

     select case ( tensor_full%itype )
     case( TT_DENSE, TT_REPLICATED )

        ! Set ArrVir equal to the EOS indices of the original ArrVir array (tensor_full)
        do j=1,nocc
           do b=1,nvirt
              do i=1,nocc
                 do a=1,nEOS
                    ax=EOS_idx(a)
                    ArrVir%elm4(a,i,b,j) = tensor_full%elm4(ax,i,b,j)
                 end do
              end do
           end do
        end do

     case( TT_TILED_DIST )

        ArrVir%elm1 = 0.0E0_tensor_dp

        call lspdm_extract_decnp_indices_virt(ArrVir,tensor_full,nEOS,EOS_idx)

     case default
        call tensor_status_quit("ERROR(tensor_extract_decnp_indices): NO PDM version implemented yet",-1)
     end select

     EOS_idx  => null()

  end subroutine tensor_extract_decnp_indices


  subroutine get_starting_guess(iajb,t2, oof, vvf, local, spec, prec)
     implicit none
     type(tensor), intent(inout) :: iajb, t2, oof, vvf
     logical, intent(in) :: local, prec
     character(*), intent(in) :: spec
     real(tensor_dp), pointer :: o2v2(:)
     real(tensor_dp), pointer :: wrk(:)
     integer(kind=tensor_long_int) :: iwrk
     integer :: no,nv,i,j,a,b, specint
     real(tensor_dp), pointer :: elm4(:,:,:,:)

     no = t2%dims(4)
     nv = t2%dims(1)

     if( local )then


        select case(spec)
        case("MP2AMP")

           call array_reorder_4d(1.0E0_tensor_dp,iajb%elm1,iajb%dims(1),iajb%dims(2),&
              &iajb%dims(3),iajb%dims(4),[2,4,1,3],0.0E0_tensor_dp,t2%elm1)

        case ("CCSD_LAG_RHS")

           call array_reorder_4d(-4.0E0_tensor_dp,iajb%elm1,iajb%dims(1),iajb%dims(2),&
              &iajb%dims(3),iajb%dims(4),[2,4,1,3],0.0E0_tensor_dp,t2%elm1)
           call array_reorder_4d(2.0E0_tensor_dp,iajb%elm1,iajb%dims(1),iajb%dims(2),&
              &iajb%dims(3),iajb%dims(4),[2,4,3,1],1.0E0_tensor_dp,t2%elm1)

        case default
           call tensor_status_quit("ERROR(get_starting_guess): unknown spec",-1)
        end select

        if( prec )then
           !$OMP PARALLEL DO COLLAPSE(3) DEFAULT(NONE) PRIVATE(i,a,j,b) SHARED(no,nv,t2,oof,vvf)
           do j = 1, no
              do i = 1, no
                 do b = 1, nv
                    do a = 1, nv
                       t2%elm4(a,b,i,j) = t2%elm4(a,b,i,j) / &
                          &(oof%elm2(i,i) - vvf%elm2(a,a) + oof%elm2(j,j) - vvf%elm2(b,b) )
                    enddo
                 enddo
              enddo
           enddo
           !$OMP END PARALLEL DO
        endif


     else

        select case(spec)
        case("MP2AMP")
           specint = 1
        case ("CCSD_LAG_RHS")
           specint = 2
        case default
           call tensor_status_quit("ERROR(get_starting_guess): unknown spec par",-1)
        end select
        call lspdm_get_starting_guess(iajb,t2,oof,vvf,specint,prec)

     endif
  end subroutine get_starting_guess
end module tensor_pdm_special_cc_module
