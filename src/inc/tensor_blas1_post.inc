
     enddo LocalTiles

     if(.not.B_dense)then
        call asyncB%check_l()
        call asyncB%free()
     endif

     call tensor_buffer_spec_unset(buf_)

     if( alloc_in_dummy )then

        if(.not.B_dense)then
           if(.not.locB)call BasicTensor_unlock_wins(B,all_nodes=.true.)
        endif

     endif

     !critical barrier if synchronization is not achieved by other measures
     if( tensor_always_sync ) call tensor_mpi_barrier(tensor_work_comm)
