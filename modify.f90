MODULE modify
use math
implicit none
contains
 
! Calculation of the distance of every atom from the origin (selected_atom)
function dist(calc, ta)
    type(atom), dimension(:), intent(in) :: calc
    integer, intent(in) :: ta
    integer :: i
    real(kind=8), dimension(:), allocatable :: dist
    allocate(dist(ta))
    do i=1, ta
        dist(i)=sqrt(sum(calc(i)%coords**2)) 
    end do

end function dist

! Sorts atom indices in ascending order of distance to the reference atom (Selection Sort)
function order(d,ta)
    integer, intent(in) :: ta
    integer :: i, j,min_idx, temporal_i
    integer, dimension(:), allocatable :: order
    real(kind=8), dimension(:), allocatable, intent(in) :: d
    allocate(order(ta))
    do i=1,ta
        order(i)=i
    end do 
        do i=1, ta-1
            min_idx=i
            do j=i+1, ta
                if(d(order(j)) < d(order(min_idx))) then
                    min_idx=j
                end if
            end do
            if (min_idx /= i) then
                temporal_i = order(i)
                order(i) = order(min_idx)
                order(min_idx) = temporal_i                    
            end if
      end do      
end function order

! Generates an array of 'n' linearly spaced bond lengths between Lmin and LMax
function length(n,Lmin,LMax)
    integer, intent(in) :: n
    integer :: i
    real(kind=8), intent(in) :: Lmin, LMax
    real(kind=8) :: dL
    real(kind=8), dimension(:), allocatable :: length

    allocate(length(n))
    if (n<=1) then
        dL=0.0d0
    else
        dL=(LMax-Lmin)/(n-1)
    end if

    do i=1,n
        length(i)=Lmin+(i-1)*dL
    end do
end function length

! Identifies all atoms covalently bonded to atom_2 (excluding selected_atom)
! so the entire substituent fragment moves rigidly without distorting internal bonds
subroutine find_fragment(selected_atom, atom_2, ta, mol, move)
    integer, intent(in) :: selected_atom, atom_2, ta
    type(atom), dimension(:), intent(in) :: mol
    integer, dimension(:), allocatable, intent(out) :: move
    real(kind=8) :: diff(3), limite
    integer :: i, j, n

    allocate(move(ta))
    move = 0
    move(atom_2) = 1
    do n = 1, ta
      do i = 1, ta
        do j = 1, ta
          if (move(i)==1 .and. move(j)==0 .and. j/=selected_atom) then
            diff = mol(i)%coords - mol(j)%coords
            ! Covalent distance cutoff (in Angstroms) for standard organic molecules (C, N, O, H).
            ! A tighter threshold (1.2 A) is applied when hydrogen is involved to prevent
            ! false bonding between geminal/vicinal H atoms (e.g., H--H ~ 1.77 A in methyl groups).
            limite = 1.8d0
            if (mol(i)%label(1:1)=='H' .or. mol(j)%label(1:1)=='H') then
              limite = 1.2d0
            end if
            if (sqrt(sum(diff**2)) < limite) then
              move(j) = 1
            end if
          end if
        end do
      end do
    end do
    !Evaluation if it is a ring
    do i = 1, ta
    if (move(i)==1 .and. i/=atom_2) then
        diff = mol(i)%coords - mol(selected_atom)%coords
        limite = 1.8d0
        if (mol(i)%label(1:1)=='H' .or. mol(selected_atom)%label(1:1)=='H') then
            limite = 1.2d0
        end if
        if (sqrt(sum(diff**2)) < limite) then
            print*, "Error: the selected bond belongs to a ring"
            stop
        end if
    end if
end do
end subroutine find_fragment

! Displaces the mobile fragment along the chosen alignment axis to match target bond length L(n)
function new_bond(n, L, struct, ta, axe, atom_2, move)
    integer, intent(in) :: n, ta, atom_2
    character(len=1), intent(in) :: axe
    real(kind=8), dimension(:), intent(in) :: L
    type(atom), dimension(:), intent(in) :: struct
    integer, dimension(:), intent(in) :: move
    type(atom), dimension(ta) :: new_bond
    integer :: i, iaxis

    iaxis = 1
    if (axe=='y' .or. axe=='Y') iaxis = 2
    if (axe=='z' .or. axe=='Z') iaxis = 3

    new_bond = struct
    do i = 1, ta
        if (move(i)==1) then
            new_bond(i)%coords(iaxis) = struct(i)%coords(iaxis) + L(n) - struct(atom_2)%coords(iaxis)
        end if
    end do
end function new_bond


END MODULE modify
