module math
implicit none

type :: atom 
    character(20) :: label
    real(kind=8), dimension(3) :: coords
end type atom

contains
 
    
function cross_product(u, v) 
    real(kind=8), dimension(3), intent(in) :: u, v
    real(kind=8), dimension(3) :: cross_product

    cross_product(1) = u(2)*v(3) - u(3)*v(2)
    cross_product(2) = u(3)*v(1) - u(1)*v(3)
    cross_product(3) = u(1)*v(2) - u(2)*v(1)
end function cross_product
end module math
