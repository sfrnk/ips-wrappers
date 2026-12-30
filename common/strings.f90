! String functions used by prepare_toric_input and prepare_cql3d_input
module strings

  implicit none
  private
  public :: to_upper

contains

  pure function to_upper(string) result(upper)
    character(len=*), intent(in) :: string
    character(len=len(string)) :: upper
    integer :: i, k

    upper = string
    do i = 1, len(string)
       k = iachar(string(i:i))
       if (k >= iachar('a') .and. k <= iachar('z')) upper(i:i) = achar(k - 32)
    enddo
  end function to_upper

end module strings
