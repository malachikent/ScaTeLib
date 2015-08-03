program tensor_main
   use tensor_interface_module
   implicit none
   !This is my internal memory counter in bytes, keeping track of all allocd mem
   !in the user code
   integer(kind=8) :: my_mem_counter
   integer :: order(3)
   type(tensor)    :: a, b ,c
   integer         :: i, j, k, l, m

   my_mem_counter = 0
   
   print *,"initializing the tensor interface", my_mem_counter
   call tensor_initialize_interface(tensor_comm_null,mem_ctr=my_mem_counter)

   print *,"simple tensor intialization",my_mem_counter
   i=24;j=77;k=12;l=166;m=88
   call tensor_init(a,[i,j,k],3)
   call tensor_init(b,[l,k,j,m],4)
   call tensor_init(c,[l,i,m],3)

   print *,"simple tensor data",my_mem_counter
   call tensor_random(a)
   call tensor_random(b)
   call tensor_zero(c)

   
   print *,"simple tensor contraction C(l,i,m) = A(i,j,k) * B(l,k,j,m)",my_mem_counter
   !the order is obtained by removing all the contracted indices from the right
   !hand side of the contraction string and then find the necessary ordering
   !pattern to match the left hand side
   order = [2,1,3]
   call tensor_contract(1.0D0,a,b,[2,3],[3,2],2,0.0D0,c,order)

   print *,"get the norm of the result tensor", my_mem_counter
   call print_norm(c)

   print *,"free the tensors",my_mem_counter
   call tensor_free(a)
   call tensor_free(b)
   call tensor_free(c)

   print *,"free the tensor interface", my_mem_counter
   call tensor_finalize_interface()

   print *,"current memory use:", my_mem_counter

end program tensor_main
