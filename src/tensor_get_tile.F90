!@file: this file contains the interfaces necessary for getting the tiles
module tensor_get_tile_module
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
  use lspdm_basic_module
  use lspdm_slave_jobs_module

  use tensor_DenseTensor_type_module
  use tensor_TiledTensor_type_module

  interface tensor_get_tile
     module procedure tensor_gett44_t,&
                     &tensor_gett48_t,&
                     &tensor_gett84_t,&
                     &tensor_gett88_t,&
                     &tensor_gettile_modeidx_t
     module procedure tensor_gett44_c,&
                     &tensor_gett48_c,&
                     &tensor_gett84_c,&
                     &tensor_gett88_c,&
                     &tensor_gettile_modeidx_c,&
                     &tensor_new_gettile_modeidx_c,&
                     &tensor_new_gettile_combidx_c
   end interface tensor_get_tile

   contains

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!                   GET TILES
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !interface to the tensor_gettile_combidx
   subroutine tensor_gettile_modeidx_t(arr,modidx,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) ::arr
         integer,intent(in) :: modidx(:),nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         logical :: ls
         integer(kind=tensor_long_int) :: cidx
         cidx=get_cidx(modidx,arr%ntpm,arr%mode)
         call tensor_gettile_combidx(arr,cidx,fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gettile_modeidx_t
   subroutine tensor_gett88_t(arr,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) :: arr
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call tensor_gettile_combidx(arr,globtilenr,&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett88_t
   subroutine tensor_gett48_t(arr,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) :: arr
         integer(kind=tensor_standard_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call tensor_gettile_combidx(arr,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett48_t
   subroutine tensor_gett84_t(arr,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) :: arr
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_standard_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call tensor_gettile_combidx(arr,globtilenr,&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett84_t
   subroutine tensor_gett44_t(arr,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) :: arr
         integer(kind=tensor_standard_int),intent(in) :: globtilenr
         integer(kind=tensor_standard_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call tensor_gettile_combidx(arr,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett44_t
   subroutine tensor_new_gettile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
         implicit none
         class(tensor_new),intent(in) ::T
         integer,intent(in) :: modidx(:),nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         logical :: ls
         integer(kind=tensor_long_int) :: cidx
         type(BasicTensor), pointer :: Tp
         Tp => T%p
         select type(Tp)
         type is (TiledDistributedTensor)
            call tensor_gettile_modeidx_c(Tp,modidx,fort,nelms,flush_it=flush_it,req=req)
         end select
   end subroutine tensor_new_gettile_modeidx_c
   subroutine tensor_new_gettile_combidx_c(T,cidx,fort,nelms,flush_it,req)
         implicit none
         class(tensor_new),intent(in) ::T
         integer,intent(in) :: cidx, nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         logical :: ls
         integer(kind=tensor_long_int) :: cidx8, nelms8
         type(BasicTensor), pointer :: Tp
         Tp => T%p
         select type(Tp)
         type is (TiledDistributedTensor)
            cidx8  = cidx
            nelms8 = nelms
            call tensor_gett88_c(Tp,cidx8,fort,nelms8,flush_it=flush_it,req=req)
         end select
   end subroutine tensor_new_gettile_combidx_c
   subroutine tensor_gettile_modeidx_c(T,modidx,fort,nelms,flush_it,req)
         implicit none
         type(TiledDistributedTensor),intent(in) ::T
         integer,intent(in) :: modidx(:),nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         logical :: ls
         integer(kind=tensor_long_int) :: cidx
         cidx=get_cidx(modidx,T%ntpm,T%mode)
         call TiledDistributedTensor_gettile_combidx(T,cidx,fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gettile_modeidx_c
   subroutine tensor_gett88_c(T,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(TiledDistributedTensor),intent(in) :: T
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call TiledDistributedTensor_gettile_combidx(T,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett88_c
   subroutine tensor_gett48_c_c(T,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(TiledDistributedTensor),intent(in) :: T
         integer(kind=tensor_standard_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call TiledDistributedTensor_gettile_combidx(T,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett48_c_c
   subroutine tensor_gett84(T,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(TiledDistributedTensor),intent(in) :: T
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_standard_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call TiledDistributedTensor_gettile_combidx(T,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett84
   subroutine tensor_gett44_c(T,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(TiledDistributedTensor),intent(in) :: T
         integer(kind=tensor_standard_int),intent(in) :: globtilenr
         integer(kind=tensor_standard_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         call TiledDistributedTensor_gettile_combidx(T,int(globtilenr,kind=tensor_long_int),&
               &fort,int(nelms,kind=tensor_long_int),flush_it=flush_it,req=req)
   end subroutine tensor_gett44_c

   subroutine tensor_gettile_combidx(arr,globtilenr,fort,nelms,flush_it,req)
         implicit none
         type(tensor),intent(in) :: arr
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         integer(kind=tensor_mpi_kind) :: source,r
         integer(kind=tensor_standard_int) :: gt
         logical :: ls
#ifdef VAR_MPI
         integer(kind=tensor_long_int) :: p, dpos, widx
#ifdef TENSORS_IN_LSDALTON
         call time_start_phase( PHASE_COMM )
#endif

         gt = globtilenr

         call get_residence_of_tile(arr,gt,source,dpos,p,widx)

         ls = arr%lock_set(widx)

         time_pdm_get = time_pdm_get - mpi_wtime()

         if(.not.ls)call tensor_mpi_win_lock(source,arr%wi(widx),'s')

         if(present(req))then
            call tensor_mpi_get(fort,nelms,p,source,arr%wi(widx),req, fl = flush_it)
         else
            call tensor_mpi_get(fort,nelms,p,source,arr%wi(widx), fl = flush_it)
         endif

         if(present(flush_it))then
            if(flush_it) call tensor_mpi_win_flush(arr%wi(widx), rank=source, local=.false.)
         endif

         if(.not.ls)call tensor_mpi_win_unlock(source,arr%wi(widx))

         time_pdm_get = time_pdm_get + mpi_wtime()
         bytes_transferred_get = bytes_transferred_get + nelms * tensor_dp
         nmsg_get = nmsg_get + 1

#ifdef TENSORS_IN_LSDALTON
         call time_start_phase( PHASE_WORK )
#endif
#endif
   end subroutine tensor_gettile_combidx
   subroutine TiledDistributedTensor_gettile_combidx(T,globtilenr,fort,nelms,flush_it,req)
         implicit none
         class(TiledDistributedTensor),intent(in) :: T
         integer(kind=tensor_long_int),intent(in) :: globtilenr
         integer(kind=tensor_long_int),intent(in) :: nelms
         real(tensor_dp),intent(inout) :: fort(nelms)
         logical, optional, intent(in) :: flush_it
         integer(kind=tensor_mpi_kind),intent(inout),optional :: req
         integer(kind=tensor_mpi_kind) :: source,r
         integer(kind=tensor_standard_int) :: gt
         integer(kind=tensor_long_int) :: nnod8, offs8, tsze8, gt8, node8, pos8, idx8, widx8
         logical :: ls
#ifdef VAR_MPI
         integer(kind=tensor_long_int) :: p, dpos, widx
#ifdef TENSORS_IN_LSDALTON
         call time_start_phase( PHASE_COMM )
#endif

         gt = globtilenr

         nnod8 = T%mpi%nnod
         offs8 = T%mpi%offset
         tsze8 = T%tsize
         gt8   = globtilenr

         call get_residence_of_tile_basic(nnod8,offs8,tsze8,gt8,node8,pos8,idx8,widx8)

         source = node8
         dpos   = pos8
         p      = idx8
         widx   = widx8

         ls     = T%lock_set(widx)

         time_pdm_get = time_pdm_get - mpi_wtime()

         if(.not.ls)call tensor_mpi_win_lock(source,T%Wi(widx),'s')

         if(present(req))then
            call tensor_mpi_get(fort,nelms,p,source,T%wi(widx),req, fl = flush_it)
         else
            call tensor_mpi_get(fort,nelms,p,source,T%wi(widx), fl = flush_it)
         endif

         if(present(flush_it))then
            if(flush_it) call tensor_mpi_win_flush(T%wi(widx), rank=source, local=.false.)
         endif

         if(.not.ls)call tensor_mpi_win_unlock(source,T%wi(widx))

         time_pdm_get = time_pdm_get + mpi_wtime()
         bytes_transferred_get = bytes_transferred_get + nelms * tensor_dp
         nmsg_get = nmsg_get + 1

#ifdef TENSORS_IN_LSDALTON
         call time_start_phase( PHASE_WORK )
#endif
#endif
   end subroutine TiledDistributedTensor_gettile_combidx
end module tensor_get_tile_module
