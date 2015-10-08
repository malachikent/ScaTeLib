      character*(*),intent(in) :: msg
      integer, optional :: rank
      print *, msg
      print *, "Tensor status quit has been called with:",stat
      if(present(rank)) print*,"Called on rank",rank
      stop 1
