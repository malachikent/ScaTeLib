module get_idx_mod
  use tensor_parameters_module
  
  public :: get_midx, get_cidx
  public :: get_ntpm
  public :: get_residence_of_tile_basic
  public :: get_Tsize_c, get_Tsize_m

  private

  interface get_midx
    module procedure get_mode_idx8888,&
                    &get_mode_idx8884,&
                    &get_mode_idx8848,&
                    &get_mode_idx8844,&
                    &get_mode_idx8488,&
                    &get_mode_idx8484,&
                    &get_mode_idx8448,&
                    &get_mode_idx8444,&
                    &get_mode_idx4888,&
                    &get_mode_idx4844,&
                    &get_mode_idx4484,&
                    &get_mode_idx4444
  end interface get_midx

  interface get_cidx
    module procedure get_comp_idx888,&
                    &get_comp_idx884,&
                    &get_comp_idx848,&
                    &get_comp_idx844,&
                    &get_comp_idx488,&
                    &get_comp_idx484,&
                    &get_comp_idx448,&
                    &get_comp_idx444
  end interface get_cidx

  interface get_ntpm
     module procedure tensor_get_ntpm8888,&
                     &tensor_get_ntpm8488,&
                     &tensor_get_ntpm4444
  end interface get_ntpm

  interface get_Tsize_m
     module procedure get_Tsize_mm, get_Tsize_mc
  end interface get_Tsize_m
  interface get_Tsize_c
     module procedure get_Tsize_cm, get_Tsize_cc
  end interface get_Tsize_c


  contains

  !> \author Patrick Ettenhuber
  !> \date June 2012
  !> \brief get mode index from composite index
  !> \author Patrick Ettenhuber
  !> \date June 2012
  !> \brief get mode index from composite index
  subroutine get_mode_idx8888(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8888
  subroutine get_mode_idx8884(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8884
  subroutine get_mode_idx8848(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8848
  subroutine get_mode_idx8844(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8844
  subroutine get_mode_idx8488(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8488
  subroutine get_mode_idx8484(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8484
  subroutine get_mode_idx8448(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8448
  subroutine get_mode_idx8444(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_long_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx8444
  subroutine get_mode_idx4888(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_standard_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx4888
  subroutine get_mode_idx4844(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_standard_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(inout) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx4844
  subroutine get_mode_idx4488(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_standard_int),intent(in)    :: a
    integer(kind=tensor_long_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    include "midx.inc"
  end subroutine get_mode_idx4488
  subroutine get_mode_idx4484(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_standard_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_long_int),intent(in)    :: dims(modes)
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    include "midx.inc"
  end subroutine get_mode_idx4484
  subroutine get_mode_idx4444(a,inds,dims,modes)
    implicit none
    integer(kind=tensor_standard_int),intent(in)    :: a
    integer(kind=tensor_standard_int),intent(in)    :: modes
    integer(kind=tensor_standard_int),intent(in)    :: dims(modes)
    integer(kind=tensor_standard_int),intent(inout) :: inds(modes)
    include "midx.inc"
  end subroutine get_mode_idx4444

  !> \author Patrick Ettenhuber
  !> \date June 2012
  !> \brief get composite index from mode index
  function get_comp_idx888(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_long_int),intent(in) :: modes
    integer(kind=tensor_long_int),intent(in) :: inds(modes)
    integer(kind=tensor_long_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx888
  function get_comp_idx884(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_standard_int),intent(in) :: modes
    integer(kind=tensor_long_int),intent(in) :: inds(modes)
    integer(kind=tensor_long_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx884
  function get_comp_idx848(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_long_int),intent(in) :: modes
    integer(kind=tensor_long_int),intent(in) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx848
  function get_comp_idx844(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_standard_int),intent(in) :: modes
    integer(kind=tensor_long_int),intent(in) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx844
  function get_comp_idx488(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_long_int),intent(in) :: modes
    integer(kind=tensor_standard_int),intent(in) :: inds(modes)
    integer(kind=tensor_long_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx488
  function get_comp_idx484(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_standard_int),intent(in) :: modes
    integer(kind=tensor_standard_int),intent(in) :: inds(modes)
    integer(kind=tensor_long_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx484
  function get_comp_idx448(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_long_int),intent(in) :: modes
    integer(kind=tensor_standard_int),intent(in) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx448
  function get_comp_idx444(inds,dims,modes) result(a)
    implicit none
    integer(kind=tensor_standard_int),intent(in) :: modes
    integer(kind=tensor_standard_int),intent(in) :: inds(modes)
    integer(kind=tensor_standard_int),intent(in) :: dims(modes)
    include "cidx.inc"
  end function get_comp_idx444

  !> \brief calculate the number of tiles per mode
  !> \author Patrick Ettenhuber
  !> \date march 2013
  subroutine tensor_get_ntpm8888(dims,tdim,mode,ntpm,ntiles)
     implicit none
     integer(kind=tensor_long_int), intent(in)  :: mode
     integer(kind=tensor_long_int), intent(out) :: ntpm(mode)
     integer(kind=tensor_int),      intent(in)  :: dims(mode)
     integer(kind=tensor_long_int), intent(in)  :: tdim(mode)
     integer(kind=tensor_long_int), optional, intent(out) :: ntiles
     include "get_ntpm.inc"
  end subroutine tensor_get_ntpm8888
  subroutine tensor_get_ntpm8488(dims,tdim,mode,ntpm,ntiles)
     implicit none
     integer(kind=tensor_long_int), intent(in)  :: mode
     integer(kind=tensor_long_int), intent(out) :: ntpm(mode)
     integer(kind=tensor_int),      intent(in)  :: dims(mode)
     integer(kind=tensor_standard_int), intent(in)  :: tdim(mode)
     integer(kind=tensor_long_int), optional, intent(out) :: ntiles
     include "get_ntpm.inc"
  end subroutine tensor_get_ntpm8488
  subroutine tensor_get_ntpm4444(dims,tdim,mode,ntpm,ntiles)
     implicit none
     integer(kind=tensor_standard_int), intent(in)  :: mode
     integer(kind=tensor_standard_int), intent(out) :: ntpm(mode)
     integer(kind=tensor_int),          intent(in)  :: dims(mode)
     integer(kind=tensor_standard_int), intent(in)  :: tdim(mode)
     integer(kind=tensor_standard_int), optional, intent(out) :: ntiles
     include "get_ntpm.inc"
  end subroutine tensor_get_ntpm4444

  subroutine get_residence_of_tile_basic(nnod,offset,tsize,globaltilenumber,rank,pos,idx,widx)
     implicit none
     ! INPUT
     integer(kind=tensor_long_int), intent(in)  :: nnod              ! number of nodes
     integer(kind=tensor_long_int), intent(in)  :: offset            ! offset for the first tile
     integer(kind=tensor_long_int), intent(in)  :: tsize             ! size of the largest tile
     integer(kind=tensor_long_int), intent(in)  :: globaltilenumber  ! global index of the tile
     ! OUTPUT
     integer(kind=tensor_long_int), intent(out) :: rank ! rank on which globaltilenumber is stored
     integer(kind=tensor_long_int), intent(out) :: pos  ! local number of the tile on rank
     integer(kind=tensor_long_int), intent(out) :: idx  ! local index of the first element of the tile in the window
     integer(kind=tensor_long_int), intent(out) :: widx ! index of the window

     rank = mod(globaltilenumber-1+offset,nnod)

     if( alloc_in_dummy ) then
        widx = 1
        pos  = (globaltilenumber-1)/nnod + 1
        idx  = 1 + ( pos - 1 ) * tsize
     else
        widx = globaltilenumber
        pos  = 1
        idx  = 1 
     endif

  end subroutine get_residence_of_tile_basic

  function get_Tsize_mm(tileidx,dims,tdim,mode) result(sze)
     implicit none
     integer :: sze(mode)
     integer, intent(in)  :: mode
     integer, intent(in)  :: tileidx(mode),dims(mode),tdim(mode)
     integer :: j
     !find the size of the tile in each mode
     do j=1, mode
        if(((dims(j)-(tileidx(j)-1)*tdim(j))/tdim(j))>=1)then
           sze(j)=tdim(j)
        else
           sze(j)=mod(dims(j),tdim(j))
        endif
     enddo
  end function get_Tsize_mm
  function get_Tsize_mc(tileidx,dims,tdim,mode) result(sze)
     implicit none
     integer :: sze(mode)
     integer, intent(in)  :: mode
     integer, intent(in)  :: tileidx,dims(mode),tdim(mode)
     integer :: j,tidx_mode(mode),ntpm(mode)
     integer(kind=tensor_int) :: dims_long(mode)
     integer(kind=tensor_standard_int) :: tdim_std(mode),ntpm_std(mode)
     integer(kind=tensor_standard_int) :: mode_std
     !Get the number of tiles in each of the modes
     dims_long = dims
     tdim_std  = tdim
     mode_std  = mode
     call get_ntpm(dims_long,tdim_std,mode_std,ntpm_std)
     ntpm = ntpm_std
     !get the indices of the tile in the modes
     call get_midx(tileidx,tidx_mode,ntpm,mode)
     !get the size per mode
     sze = get_Tsize_mm(tidx_mode,dims,tdim,mode)
  end function get_Tsize_mc

  function get_Tsize_cc(tileidx,dims,tdim,mode) result(sze)
     implicit none
     integer :: sze
     integer, intent(in) :: mode
     integer,intent(in) :: tileidx,dims(mode),tdim(mode)
     sze = product(get_Tsize_mc(tileidx,dims,tdim,mode))
  end function get_Tsize_cc
  function get_Tsize_cm(tileidx,dims,tdim,mode) result(sze)
     implicit none
     integer :: sze
     integer, intent(in) :: mode
     integer, intent(in) :: tileidx(mode),dims(mode),tdim(mode)
     sze = product(get_Tsize_mm(tileidx,dims,tdim,mode))
  end function get_Tsize_cm

end module get_idx_mod

