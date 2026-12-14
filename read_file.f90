MODULE leer
implicit none
contains

subroutine read_parameters(parametros, name_file, selected_atom, atom_2, axe, number_replica, bond_length)
character(len=20), intent(in) :: parametros
character(len=20), intent(out) :: name_file, axe
integer, intent(out) :: selected_atom, atom_2, number_replica
real(kind=8), intent(out) :: bond_length
open(unit=44, file=parametros)
 read(44,*) name_file
 read(44,*) selected_atom
 read(44,*) atom_2
 read(44,*) axe
 read(44,*) number_replica
 read(44,*) bond_length
 close(unit=44)
end subroutine read_parameters 

subroutine read_file(name_file, ta, struc, at_ID)
    character(len=20),intent(in) :: name_file
    character(len=20), dimension(:), allocatable, intent(out) :: at_ID
    real(kind=8), dimension(:,:),allocatable, intent(out) :: struc
    integer, intent(out) :: ta
    integer :: i,j !with intent(inout) they are dummy variable

open(unit=55, file=name_file)
read(55,*) ta
read(55,*)
allocate(at_ID(ta))
allocate(struc(ta,3))

do i=1,ta
   read(55,*) at_ID(i),(struc(i,j),j=1,3)
end do

print*, '*********************'
print*, 'The number of atoms of the mollecule are: ', ta

close(unit=55)

!open(unit=101, file='prueba.txt')

end subroutine read_file

function calc(selected_atom, struc, ta)
    integer :: selected_atom
    real(kind=8), dimension(:,:),allocatable :: struc
    real(kind=8), dimension(:,:),allocatable :: calc
    integer :: ta,i,j
    allocate(calc(ta,3))
    do i=1, ta
        calc(i,:)=struc(i,:)-struc(selected_atom,:)
    end do
end function calc

function dist(selected_atom, calc, ta)
        integer :: selected_atom
        real(kind=8), dimension(:,:), allocatable :: calc
        integer :: ta, i, j
        real(kind=8), dimension(:), allocatable :: dist
        allocate(dist(ta))
        do i=1, ta
                dist(i)=sqrt(calc(i,1)**2+calc(i,2)**2+calc(i,3)**2) 
        end do

end function dist
function order(d,ta)
       integer :: ta, i, j,min_idx, temporal_i
       integer, dimension(:), allocatable :: order
       real(kind=8), dimension(:), allocatable :: d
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

function rotar(selected_atom, atom_2, axe, bond_length)
        character(len=1) :: axe, rotar
        integer :: selected_atom, atom_2
        real(kind=8) :: bond_length

        if (axe == 'x') then
        endif
                
end function rotar

END MODULE leer
