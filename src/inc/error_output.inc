      character*(*),intent(in) :: msg
      call tensor_error_preamble()
      print *, error_b//trim(tensor_stack%s(tensor_stack%c))//error_e//adjustl(trim(msg))
      !print *, "Tensor status quit has been called with:",stat
      call tensor_print_stack()
      stop 1
