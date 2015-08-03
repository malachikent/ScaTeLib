module reorder_tester_module
  use reorder_frontend_module
  contains
  subroutine test_array_reorderings(LUPRI)
    implicit none

    real(tensor_dp),pointer :: in1(:),sto(:)
    real(tensor_dp),pointer :: res(:),til(:)
    real(tensor_dp) :: ref(6),ref1s,ref2s,ref1,ref2
    integer :: tile_idx,LUPRI
    logical :: master,rigorous
    integer :: a,na,b,nb,c,nc,d,nd
    integer :: p1,p2
    real(tensor_dp) :: pr1,pr2,begc1,begw1,endc1,endw1,begc2,begw2,endc2,endw2
    character(len=7) :: teststatus
    logical :: test2d_normal,test3d_normal,test4d_normal
    logical :: test2d_tiled,test3d_tiled,test4d_tiled
    master = .true.
    test2d_normal=.true.
    test3d_normal=.true.
    test4d_normal=.true.
    test2d_tiled=.true.
    test3d_tiled=.true.
    test4d_tiled=.true.
    rigorous=.true.
    if(test2d_normal)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 2D REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=709
      nb=715
      call tensor_alloc_mem(in1,na*nb)
      call tensor_alloc_mem(res,na*nb)
      call tensor_alloc_mem(sto,na*nb)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_2d(pr1,in1,na,nb,[1,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(a+(b-1)*na)&
                &-res(a+(b-1)*na))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-12 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_2d(pr1,in1,na,nb,[2,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(b+(a-1)*nb)&
                &-res(b+(a-1)*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-21 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
    if(test3d_normal)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 3D REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=88
      nb=87
      nc=86
      call tensor_alloc_mem(in1,na*nb*nc)
      call tensor_alloc_mem(res,na*nb*nc)
      call tensor_alloc_mem(sto,na*nb*nc)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[1,2,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(a+(b-1)*na+(c-1)*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[1,3,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(c-1)*na+(b-1)*na*nc)&
                  &-res(a+(c-1)*na+(b-1)*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[2,1,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(b+(a-1)*nb+(c-1)*nb*na)&
                  &-res(b+(a-1)*nb+(c-1)*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[2,3,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(b+(c-1)*nb+(a-1)*nb*nc)&
                  &-res(b+(c-1)*nb+(a-1)*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[3,1,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(c+(a-1)*nc+(b-1)*nc*na)&
                  &-res(c+(a-1)*nc+(b-1)*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_3d(pr1,in1,na,nb,nc,[3,2,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(c+(b-1)*nc+(a-1)*nc*nb)&
                  &-res(c+(b-1)*nc+(a-1)*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
    if(test4d_normal)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 4D REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=30
      nb=27
      nc=29
      nd=36
      call tensor_alloc_mem(in1,na*nb*nc*nd)
      call tensor_alloc_mem(res,na*nb*nc*nd)
      call tensor_alloc_mem(sto,na*nb*nc*nd)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,2,3,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1234 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,2,4,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(d-1)*na*nb+(c-1)*na*nb*nd)&
                    &-res(a+(b-1)*na+(d-1)*na*nb+(c-1)*na*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1243 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,3,2,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(c-1)*na+(b-1)*na*nc+(d-1)*na*nc*nb)&
                    &-res(a+(c-1)*na+(b-1)*na*nc+(d-1)*na*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1324 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,3,4,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(c-1)*na+(d-1)*na*nc+(b-1)*na*nc*nd)&
                    &-res(a+(c-1)*na+(d-1)*na*nc+(b-1)*na*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1342 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,4,2,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(d-1)*na+(b-1)*na*nd+(c-1)*na*nd*nb)&
                    &-res(a+(d-1)*na+(b-1)*na*nd+(c-1)*na*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1423 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[1,4,3,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(d-1)*na+(c-1)*na*nd+(b-1)*na*nd*nc)&
                    &-res(a+(d-1)*na+(c-1)*na*nd+(b-1)*na*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1432 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,1,3,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(a-1)*nb+(c-1)*nb*na+(d-1)*nb*na*nc)&
                    &-res(b+(a-1)*nb+(c-1)*nb*na+(d-1)*nb*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2134 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,1,4,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(a-1)*nb+(d-1)*nb*na+(c-1)*nb*na*nd)&
                    &-res(b+(a-1)*nb+(d-1)*nb*na+(c-1)*nb*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2143 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,3,1,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(c-1)*nb+(a-1)*nb*nc+(d-1)*nb*nc*na)&
                    &-res(b+(c-1)*nb+(a-1)*nb*nc+(d-1)*nb*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2314 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,3,4,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(c-1)*nb+(d-1)*nb*nc+(a-1)*nb*nc*nd)&
                    &-res(b+(c-1)*nb+(d-1)*nb*nc+(a-1)*nb*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2341 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,4,1,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(d-1)*nb+(a-1)*nb*nd+(c-1)*nb*nd*na)&
                    &-res(b+(d-1)*nb+(a-1)*nb*nd+(c-1)*nb*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2413 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[2,4,3,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(d-1)*nb+(c-1)*nb*nd+(a-1)*nb*nd*nc)&
                    &-res(b+(d-1)*nb+(c-1)*nb*nd+(a-1)*nb*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2431 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,1,2,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(a-1)*nc+(b-1)*nc*na+(d-1)*nc*na*nb)&
                    &-res(c+(a-1)*nc+(b-1)*nc*na+(d-1)*nc*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3124 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,1,4,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(a-1)*nc+(d-1)*nc*na+(b-1)*nc*na*nd)&
                    &-res(c+(a-1)*nc+(d-1)*nc*na+(b-1)*nc*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3142 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,2,1,4],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(b-1)*nc+(a-1)*nc*nb+(d-1)*nc*nb*na)&
                    &-res(c+(b-1)*nc+(a-1)*nc*nb+(d-1)*nc*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3214 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,2,4,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(b-1)*nc+(d-1)*nc*nb+(a-1)*nc*nb*nd)&
                    &-res(c+(b-1)*nc+(d-1)*nc*nb+(a-1)*nc*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3241 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,4,1,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(d-1)*nc+(a-1)*nc*nd+(b-1)*nc*nd*na)&
                    &-res(c+(d-1)*nc+(a-1)*nc*nd+(b-1)*nc*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3412 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[3,4,2,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(d-1)*nc+(b-1)*nc*nd+(a-1)*nc*nd*nb)&
                    &-res(c+(d-1)*nc+(b-1)*nc*nd+(a-1)*nc*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3421 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,1,2,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(a-1)*nd+(b-1)*nd*na+(c-1)*nd*na*nb)&
                    &-res(d+(a-1)*nd+(b-1)*nd*na+(c-1)*nd*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,1,3,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(a-1)*nd+(c-1)*nd*na+(b-1)*nd*na*nc)&
                    &-res(d+(a-1)*nd+(c-1)*nd*na+(b-1)*nd*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,2,1,3],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(b-1)*nd+(a-1)*nd*nb+(c-1)*nd*nb*na)&
                    &-res(d+(b-1)*nd+(a-1)*nd*nb+(c-1)*nd*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,2,3,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(b-1)*nd+(c-1)*nd*nb+(a-1)*nd*nb*nc)&
                    &-res(d+(b-1)*nd+(c-1)*nd*nb+(a-1)*nd*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,3,1,2],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(c-1)*nd+(a-1)*nd*nc+(b-1)*nd*nc*na)&
                    &-res(d+(c-1)*nd+(a-1)*nd*nc+(b-1)*nd*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          call array_reorder_4d(pr1,in1,na,nb,nc,nd,[4,3,2,1],pr2,res)
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(c-1)*nd+(b-1)*nd*nc+(a-1)*nd*nc*nb)&
                    &-res(d+(c-1)*nd+(b-1)*nd*nc+(a-1)*nd*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
    if(test2d_tiled)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 2D TILED REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=716
      nb=1431
      call tensor_alloc_mem(til,na*(nb/2))
      call tensor_alloc_mem(in1,na*nb)
      call tensor_alloc_mem(res,na*nb)
      call tensor_alloc_mem(sto,na*nb)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb],2,0.0E0_tensor_dp,til,tile_idx,[na,nb/2],[1,2])
            call tile_in_fort(pr1,til,tile_idx,[na,nb/2],pr2,res,[na,nb],2,[1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(a+(b-1)*na)&
                &-res(a+(b-1)*na))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-12 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb],2,0.0E0_tensor_dp,til,tile_idx,[na,nb/2],[1,2])
            call tile_from_fort(pr1,in1,[na,nb],2,pr2,til,tile_idx,[na,nb/2],[1,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nb/2],0.0E0_tensor_dp,res,[na,nb],2,[1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(a+(b-1)*na)&
                &-res(a+(b-1)*na))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-12 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb],2,0.0E0_tensor_dp,til,tile_idx,[na,nb/2],[1,2])
            call tile_in_fort(pr1,til,tile_idx,[na,nb/2],pr2,res,[nb,na],2,[2,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(b+(a-1)*nb)&
                &-res(b+(a-1)*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-21 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb],2,0.0E0_tensor_dp,til,tile_idx,[nb/2,na],[2,1])
            call tile_from_fort(pr1,in1,[na,nb],2,pr2,til,tile_idx,[nb/2,na],[2,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb/2,na],0.0E0_tensor_dp,res,[nb,na],2,[1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do b=1,nb
              do a=1,na
                if(abs(pr1*in1(a+(b-1)*na)+pr2*sto(a+(b-1)*na)&
                &-res(b+(a-1)*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-21 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(til)
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
    if(test3d_tiled)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 3D TILED REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=80
      nb=88
      nc=177
      call tensor_alloc_mem(til,na*nb*(nc/2))
      call tensor_alloc_mem(in1,na*nb*nc)
      call tensor_alloc_mem(res,na*nb*nc)
      call tensor_alloc_mem(sto,na*nb*nc)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[na,nb,nc],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(a+(b-1)*na+(c-1)*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],0.0E0_tensor_dp,res,[na,nb,nc],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(a+(b-1)*na+(c-1)*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[na,nc,nb],3,[1,3,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(c-1)*na+(b-1)*na*nc)&
                  &-res(a+(c-1)*na+(b-1)*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nc/2,nb],[1,3,2])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[na,nc/2,nb],[1,3,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nc/2,nb],0.0E0_tensor_dp,res,[na,nc,nb],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(a+(c-1)*na+(b-1)*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[nb,na,nc],3,[2,1,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(b+(a-1)*nb+(c-1)*nb*na)&
                  &-res(b+(a-1)*nb+(c-1)*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[nb,na,nc/2],[2,1,3])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[nb,na,nc/2],[2,1,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,na,nc/2],0.0E0_tensor_dp,res,[nb,na,nc],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(b+(a-1)*nb+(c-1)*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[nb,nc,na],3,[2,3,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(b+(c-1)*nb+(a-1)*nb*nc)&
                  &-res(b+(c-1)*nb+(a-1)*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[nb,nc/2,na],[2,3,1])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[nb,nc/2,na],[2,3,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,nc/2,na],0.0E0_tensor_dp,res,[nb,nc,na],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(b+(c-1)*nb+(a-1)*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[nc,na,nb],3,[3,1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(c+(a-1)*nc+(b-1)*nc*na)&
                  &-res(c+(a-1)*nc+(b-1)*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[nc/2,na,nb],[3,1,2])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[nc/2,na,nb],[3,1,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc/2,na,nb],0.0E0_tensor_dp,res,[nc,na,nb],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(c+(a-1)*nc+(b-1)*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc/2],[1,2,3])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc/2],pr2,res,[nc,nb,na],3,[3,2,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(c+(b-1)*nc+(a-1)*nc*nb)&
                  &-res(c+(b-1)*nc+(a-1)*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc],3,0.0E0_tensor_dp,til,tile_idx,[nc/2,nb,na],[3,2,1])
            call tile_from_fort(pr1,in1,[na,nb,nc],3,pr2,til,tile_idx,[nc/2,nb,na],[3,2,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc/2,nb,na],0.0E0_tensor_dp,res,[nc,nb,na],3,[1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do c=1,nc
              do b=1,nb
                do a=1,na
                  if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb)+pr2*sto(a+(b-1)*na+(c-1)*na*nb)&
                  &-res(c+(b-1)*nc+(a-1)*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(til)
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
    if(test4d_tiled)then
      write (LUPRI,*)""
      write (LUPRI,*)"TESTING 4D TILED REORDERINGS"
      write (LUPRI,*)"**********************"
      write (LUPRI,*)""
      na=30
      nb=35
      nc=33
      nd=55
      call tensor_alloc_mem(til,na*nb*nc*(nd/2))
      call tensor_alloc_mem(in1,na*nb*nc*nd)
      call tensor_alloc_mem(res,na*nb*nc*nd)
      call tensor_alloc_mem(sto,na*nb*nc*nd)
      call random_number(in1)
      call random_number(sto)

      do p1=1,2
        do p2=0,2
          pr1 = float(p1)
          pr2 = float(p2)
          if (p1==2) call random_number(pr1)
          if (p2==2) call random_number(pr2)

          write (LUPRI,'(A3,f4.1,A3,f4.1,A2)')"B= ",pr1,"*A+",pr2,"*B"

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nb,nc,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1234 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],0.0E0_tensor_dp,res,[na,nb,nc,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1234 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nb,nd,nc],4,[1,2,4,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(d-1)*na*nb+(c-1)*na*nb*nd)&
                    &-res(a+(b-1)*na+(d-1)*na*nb+(c-1)*na*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1243 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nd/2,nc],[1,2,4,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nb,nd/2,nc],[1,2,4,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nb,nd/2,nc],0.0E0_tensor_dp,res,[na,nb,nd,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(b-1)*na+(d-1)*na*nb+(c-1)*na*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1243 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nc,nb,nd],4,[1,3,2,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(c-1)*na+(b-1)*na*nc+(d-1)*na*nc*nb)&
                    &-res(a+(c-1)*na+(b-1)*na*nc+(d-1)*na*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1324 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nc,nb,nd/2],[1,3,2,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nc,nb,nd/2],[1,3,2,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nc,nb,nd/2],0.0E0_tensor_dp,res,[na,nc,nb,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(c-1)*na+(b-1)*na*nc+(d-1)*na*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1324 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nc,nd,nb],4,[1,3,4,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(c-1)*na+(d-1)*na*nc+(b-1)*na*nc*nd)&
                    &-res(a+(c-1)*na+(d-1)*na*nc+(b-1)*na*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1342 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nc,nd/2,nb],[1,3,4,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nc,nd/2,nb],[1,3,4,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nc,nd/2,nb],0.0E0_tensor_dp,res,[na,nc,nd,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(c-1)*na+(d-1)*na*nc+(b-1)*na*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1342 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nd,nb,nc],4,[1,4,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(d-1)*na+(b-1)*na*nd+(c-1)*na*nd*nb)&
                    &-res(a+(d-1)*na+(b-1)*na*nd+(c-1)*na*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1423 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nd/2,nb,nc],[1,4,2,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nd/2,nb,nc],[1,4,2,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nd/2,nb,nc],0.0E0_tensor_dp,res,[na,nd,nb,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(d-1)*na+(b-1)*na*nd+(c-1)*na*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1423 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[na,nd,nc,nb],4,[1,4,3,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(d-1)*na+(c-1)*na*nd+(b-1)*na*nd*nc)&
                    &-res(a+(d-1)*na+(c-1)*na*nd+(b-1)*na*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1432 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nd/2,nc,nb],[1,4,3,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[na,nd/2,nc,nb],[1,4,3,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[na,nd/2,nc,nb],0.0E0_tensor_dp,res,[na,nd,nc,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(a+(d-1)*na+(c-1)*na*nd+(b-1)*na*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-1432 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,na,nc,nd],4,[2,1,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(a-1)*nb+(c-1)*nb*na+(d-1)*nb*na*nc)&
                    &-res(b+(a-1)*nb+(c-1)*nb*na+(d-1)*nb*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2134 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,na,nc,nd/2],[2,1,3,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,na,nc,nd/2],[2,1,3,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,na,nc,nd/2],0.0E0_tensor_dp,res,[nb,na,nc,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(a-1)*nb+(c-1)*nb*na+(d-1)*nb*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2134 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,na,nd,nc],4,[2,1,4,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(a-1)*nb+(d-1)*nb*na+(c-1)*nb*na*nd)&
                    &-res(b+(a-1)*nb+(d-1)*nb*na+(c-1)*nb*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2143 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,na,nd/2,nc],[2,1,4,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,na,nd/2,nc],[2,1,4,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,na,nd/2,nc],0.0E0_tensor_dp,res,[nb,na,nd,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(a-1)*nb+(d-1)*nb*na+(c-1)*nb*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2143 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,nc,na,nd],4,[2,3,1,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(c-1)*nb+(a-1)*nb*nc+(d-1)*nb*nc*na)&
                    &-res(b+(c-1)*nb+(a-1)*nb*nc+(d-1)*nb*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2314 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,nc,na,nd/2],[2,3,1,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,nc,na,nd/2],[2,3,1,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,nc,na,nd/2],0.0E0_tensor_dp,res,[nb,nc,na,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(c-1)*nb+(a-1)*nb*nc+(d-1)*nb*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2314 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,nc,nd,na],4,[2,3,4,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(c-1)*nb+(d-1)*nb*nc+(a-1)*nb*nc*nd)&
                    &-res(b+(c-1)*nb+(d-1)*nb*nc+(a-1)*nb*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2341 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,nc,nd/2,na],[2,3,4,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,nc,nd/2,na],[2,3,4,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,nc,nd/2,na],0.0E0_tensor_dp,res,[nb,nc,nd,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(c-1)*nb+(d-1)*nb*nc+(a-1)*nb*nc*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2341 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,nd,na,nc],4,[2,4,1,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(d-1)*nb+(a-1)*nb*nd+(c-1)*nb*nd*na)&
                    &-res(b+(d-1)*nb+(a-1)*nb*nd+(c-1)*nb*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2413 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,nd/2,na,nc],[2,4,1,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,nd/2,na,nc],[2,4,1,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,nd/2,na,nc],0.0E0_tensor_dp,res,[nb,nd,na,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(d-1)*nb+(a-1)*nb*nd+(c-1)*nb*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2413 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nb,nd,nc,na],4,[2,4,3,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(b+(d-1)*nb+(c-1)*nb*nd+(a-1)*nb*nd*nc)&
                    &-res(b+(d-1)*nb+(c-1)*nb*nd+(a-1)*nb*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2431 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nb,nd/2,nc,na],[2,4,3,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nb,nd/2,nc,na],[2,4,3,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nb,nd/2,nc,na],0.0E0_tensor_dp,res,[nb,nd,nc,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(b+(d-1)*nb+(c-1)*nb*nd+(a-1)*nb*nd*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-2431 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,na,nb,nd],4,[3,1,2,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(a-1)*nc+(b-1)*nc*na+(d-1)*nc*na*nb)&
                    &-res(c+(a-1)*nc+(b-1)*nc*na+(d-1)*nc*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3124 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,na,nb,nd/2],[3,1,2,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,na,nb,nd/2],[3,1,2,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,na,nb,nd/2],0.0E0_tensor_dp,res,[nc,na,nb,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(a-1)*nc+(b-1)*nc*na+(d-1)*nc*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3124 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,na,nd,nb],4,[3,1,4,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(a-1)*nc+(d-1)*nc*na+(b-1)*nc*na*nd)&
                    &-res(c+(a-1)*nc+(d-1)*nc*na+(b-1)*nc*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3142 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,na,nd/2,nb],[3,1,4,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,na,nd/2,nb],[3,1,4,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,na,nd/2,nb],0.0E0_tensor_dp,res,[nc,na,nd,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(a-1)*nc+(d-1)*nc*na+(b-1)*nc*na*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3142 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,nb,na,nd],4,[3,2,1,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(b-1)*nc+(a-1)*nc*nb+(d-1)*nc*nb*na)&
                    &-res(c+(b-1)*nc+(a-1)*nc*nb+(d-1)*nc*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3214 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,nb,na,nd/2],[3,2,1,4])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,nb,na,nd/2],[3,2,1,4])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,nb,na,nd/2],0.0E0_tensor_dp,res,[nc,nb,na,nd],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(b-1)*nc+(a-1)*nc*nb+(d-1)*nc*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3214 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,nb,nd,na],4,[3,2,4,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(b-1)*nc+(d-1)*nc*nb+(a-1)*nc*nb*nd)&
                    &-res(c+(b-1)*nc+(d-1)*nc*nb+(a-1)*nc*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3241 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,nb,nd/2,na],[3,2,4,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,nb,nd/2,na],[3,2,4,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,nb,nd/2,na],0.0E0_tensor_dp,res,[nc,nb,nd,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(b-1)*nc+(d-1)*nc*nb+(a-1)*nc*nb*nd))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3241 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,nd,na,nb],4,[3,4,1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(d-1)*nc+(a-1)*nc*nd+(b-1)*nc*nd*na)&
                    &-res(c+(d-1)*nc+(a-1)*nc*nd+(b-1)*nc*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3412 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,nd/2,na,nb],[3,4,1,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,nd/2,na,nb],[3,4,1,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,nd/2,na,nb],0.0E0_tensor_dp,res,[nc,nd,na,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(d-1)*nc+(a-1)*nc*nd+(b-1)*nc*nd*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3412 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nc,nd,nb,na],4,[3,4,2,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(c+(d-1)*nc+(b-1)*nc*nd+(a-1)*nc*nd*nb)&
                    &-res(c+(d-1)*nc+(b-1)*nc*nd+(a-1)*nc*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3421 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nc,nd/2,nb,na],[3,4,2,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nc,nd/2,nb,na],[3,4,2,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nc,nd/2,nb,na],0.0E0_tensor_dp,res,[nc,nd,nb,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(c+(d-1)*nc+(b-1)*nc*nd+(a-1)*nc*nd*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-3421 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,na,nb,nc],4,[4,1,2,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(a-1)*nd+(b-1)*nd*na+(c-1)*nd*na*nb)&
                    &-res(d+(a-1)*nd+(b-1)*nd*na+(c-1)*nd*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,na,nb,nc],[4,1,2,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,na,nb,nc],[4,1,2,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,na,nb,nc],0.0E0_tensor_dp,res,[nd,na,nb,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(a-1)*nd+(b-1)*nd*na+(c-1)*nd*na*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4123 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,na,nc,nb],4,[4,1,3,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(a-1)*nd+(c-1)*nd*na+(b-1)*nd*na*nc)&
                    &-res(d+(a-1)*nd+(c-1)*nd*na+(b-1)*nd*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,na,nc,nb],[4,1,3,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,na,nc,nb],[4,1,3,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,na,nc,nb],0.0E0_tensor_dp,res,[nd,na,nc,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(a-1)*nd+(c-1)*nd*na+(b-1)*nd*na*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4132 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,nb,na,nc],4,[4,2,1,3])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(b-1)*nd+(a-1)*nd*nb+(c-1)*nd*nb*na)&
                    &-res(d+(b-1)*nd+(a-1)*nd*nb+(c-1)*nd*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,nb,na,nc],[4,2,1,3])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,nb,na,nc],[4,2,1,3])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,nb,na,nc],0.0E0_tensor_dp,res,[nd,nb,na,nc],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(b-1)*nd+(a-1)*nd*nb+(c-1)*nd*nb*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4213 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,nb,nc,na],4,[4,2,3,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(b-1)*nd+(c-1)*nd*nb+(a-1)*nd*nb*nc)&
                    &-res(d+(b-1)*nd+(c-1)*nd*nb+(a-1)*nd*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,nb,nc,na],[4,2,3,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,nb,nc,na],[4,2,3,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,nb,nc,na],0.0E0_tensor_dp,res,[nd,nb,nc,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(b-1)*nd+(c-1)*nd*nb+(a-1)*nd*nb*nc))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4231 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,nc,na,nb],4,[4,3,1,2])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(c-1)*nd+(a-1)*nd*nc+(b-1)*nd*nc*na)&
                    &-res(d+(c-1)*nd+(a-1)*nd*nc+(b-1)*nd*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,nc,na,nb],[4,3,1,2])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,nc,na,nb],[4,3,1,2])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,nc,na,nb],0.0E0_tensor_dp,res,[nd,nc,na,nb],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(c-1)*nd+(a-1)*nd*nc+(b-1)*nd*nc*na))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4312 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,in1,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[na,nb,nc,nd/2],[1,2,3,4])
            call tile_in_fort(pr1,til,tile_idx,[na,nb,nc,nd/2],pr2,res,[nd,nc,nb,na],4,[4,3,2,1])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(d+(c-1)*nd+(b-1)*nd*nc+(a-1)*nd*nc*nb)&
                    &-res(d+(c-1)*nd+(b-1)*nd*nc+(a-1)*nd*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          !call LSTIMER('START',begc1,begw1,LUPRI,.false.)
          teststatus="SUCCESS"
          !res = sto
          call dcopy(na*nb*nc*nd,sto,1,res,1)
          !call LSTIMER('START',begc2,begw2,LUPRI,.false.)
          do tile_idx=1,3
            call tile_from_fort(1.0E0_tensor_dp,sto,[na,nb,nc,nd],4,0.0E0_tensor_dp,til,tile_idx,[nd/2,nc,nb,na],[4,3,2,1])
            call tile_from_fort(pr1,in1,[na,nb,nc,nd],4,pr2,til,tile_idx,[nd/2,nc,nb,na],[4,3,2,1])
            call tile_in_fort(1.0E0_tensor_dp,til,tile_idx,[nd/2,nc,nb,na],0.0E0_tensor_dp,res,[nd,nc,nb,na],4,[1,2,3,4])
          enddo
          !call LSTIMER('START',endc2,endw2,LUPRI,.false.)
          if(rigorous)then
            do d=1,nd
              do c=1,nc
                do b=1,nb
                  do a=1,na
                    if(abs(pr1*in1(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)+pr2*sto(a+(b-1)*na+(c-1)*na*nb+(d-1)*na*nb*nc)&
                    &-res(d+(c-1)*nd+(b-1)*nd*nc+(a-1)*nd*nc*nb))>1.0E-11_tensor_dp)teststatus="FAILED "
                  enddo
                enddo
              enddo
            enddo
          endif
          !call LSTIMER('START',endc1,endw1,LUPRI,.false.)
          write (LUPRI,&
          &'(I1,I1,"-4321 C-T1: ",f9.4," W-T1: ",f9.4," C-T2: ",f9.4," W-T2: ",f9.4," STATUS=",A7)')&
          &p1,p2,endc1-begc1,endw1-begw1,endc2-begc2,endw2-begw2,teststatus

          write (LUPRI,*)""

        enddo
      enddo
      call tensor_free_mem(til)
      call tensor_free_mem(in1)
      call tensor_free_mem(res)
      call tensor_free_mem(sto)
    endif
  end subroutine test_array_reorderings
end module reorder_tester_module