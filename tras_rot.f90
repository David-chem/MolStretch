MODULE tras_rot
use math
implicit none
contains

! Translates the entire molecule so that 'selected_atom' is placed at (0,0,0)
function calc(selected_atom, mol, ta)
    integer, intent(in) :: selected_atom, ta
    type(atom), dimension(:), intent(in) :: mol
    type(atom), dimension(:), allocatable :: calc
    integer :: i
    allocate(calc(ta))
    do i=1, ta
        calc(i)%label = mol(i)%label
        calc(i)%coords = mol(i)%coords - mol(selected_atom)%coords
    end do
end function calc

! Rotates the molecule around the origin using Rodrigues' rotation formula
! so that the vector from selected_atom to atom_2 aligns with the target axis
function rotar(atom_2, axe,ta, d, calc)
    character(len=1), intent(in) :: axe
    integer, intent(in) :: atom_2, ta
    integer :: i 
    real(kind=8) :: coseno, seno, factor
    real(kind=8) :: u(3), v(3), k(3), p(3)
    real(kind=8), dimension(:), allocatable, intent(in) :: d
    type(atom), dimension(:), allocatable, intent(in) :: calc
    type(atom), dimension(:), allocatable :: rotar
    rotar=calc
    ! Unit vector along the target bond
        v=calc(atom_2)%coords/d(atom_2)
    
    ! Target unit vector
    if (axe == 'x' .or. axe=='X') then
        u=[1.0d0,0.0d0,0.0d0]
    else if (axe=='y'.or.axe=='Y') then
        u=[0.0d0,1.0d0,0.0d0]
    else if (axe =='z'.or.axe=='Z') then
        u=[0.0d0,0.0d0,1.0d0]
    end if
    k=cross_product(v,u)
    seno=sqrt(k(1)**2+k(2)**2+k(3)**2)
    coseno=dot_product(v,u)
    
    ! Handle edge cases (0º and 180º) to avoid division by zero
    if (seno<1.d-8) then
            if (coseno>0) then
                rotar=calc
     else
         k(1)=u(2)
         k(2)=u(3)
         k(3)=u(1)
         do i=1,ta
             p=calc(i)%coords
             rotar(i)%coords=2*dot_product(k,p)*k-p
         end do
                end if
     else
         factor = (1.0d0 - coseno) / seno**2
!Equation of Rodrigues.
    do i = 1, ta
        p = calc(i)%coords
        rotar(i)%coords = p * coseno + cross_product(k, p) + k * (dot_product(k, p) * factor)
    end do
    end if
end function rotar

END MODULE tras_rot
