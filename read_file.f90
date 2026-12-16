MODULE leer
implicit none
contains

subroutine read_parameters(parametros, name_file, selected_atom, atom_2, axe, number_replica, Lmin, LMax)
character(len=20), intent(in) :: parametros
character(len=20), intent(out) :: name_file, axe
integer, intent(out) :: selected_atom, atom_2, number_replica
real(kind=8), intent(out) :: Lmin, LMax
open(unit=44, file=parametros)
 read(44,*) name_file
 read(44,*) selected_atom
 read(44,*) atom_2
 read(44,*) axe
 read(44,*) number_replica
 read(44,*) Lmin
 read(44,*) LMax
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

function rotar(selected_atom, atom_2, axe,ta, d, calc)
        use math
        character(len=1) :: axe
        integer :: selected_atom, atom_2, ta,i ,j
        real(kind=8) :: coseno, seno, factor
        real(kind=8) :: u(3), v(3), k(3), p(3)
        real(kind=8), dimension(:), allocatable :: d
        real(kind=8), dimension(:,:), allocatable :: calc
        real(kind=8), dimension(:,:), allocatable :: rotar
        allocate(rotar(ta,3))
        do j=1,3
          v(j)=calc(atom_2,j)/d(atom_2)
        end do

        if (axe == 'x') then
            u=[1.0,0.0,0.0]
        else if (axe=='y') then
            u=[0.0,1.0,0.0]
        else if (axe =='z') then
            u=[0.0,0.0,1.0]
        end if
        k=cross_product(v,u)
        seno=sqrt(k(1)**2+k(2)**2+k(3)**2)
        coseno=dot_product(v,u)
        
        factor = (1.0d0 - coseno) / seno**2
!Equation of Rodrigues.
        do i = 1, ta
            p = calc(i, 1:3)
            rotar(i, 1:3) = p * coseno + cross_product(k, p) + k * (dot_product(k, p) * factor)
        end do
                
end function rotar

function length(n,Lmin,LMax)
    integer :: n, i
    real(kind=8) :: Lmin, LMax, dL
    real(kind=8), dimension(:), allocatable :: length
    
    allocate(length(n))
    dL=(LMax-Lmin)/(n-1)
    print*,dL
    do i=1,n
        length(i)=Lmin+(i-1)*dL
    end do
end function length    

function new_bond(n,L,struct, ta, axe, atom_2)
        integer :: n, ta, i,j, atom_2
        character(len=1) :: axe
        real(kind=8), dimension(:), allocatable :: L
        real(kind=8), dimension(:,:), allocatable :: struct
        real(kind=8), dimension(:,:), allocatable :: new_bond
        real(kind=8) :: d

        allocate(new_bond(ta,3))
                
        
            if (axe == 'x' .or. axe == 'X') then
                d=struct(atom_2,1)
                do i=1, ta
                    if (struct(i,1) >= 0.05) then
                        write(*,*) i,struct(i,1)
                        struct(i,1) = struct(i,1)-d+L(n)
                        write(*,*) i,struct(i,1)
                    end if    
                end do

            else if (axe == 'y' .or. axe == 'Y') then
                d=struct(atom_2,2)
                do i=1, ta
                    if (struct(i,2) >= 0.05) then
                        write(*,*) i,struct(i,2)
                        struct(i,2) = struct(i,2)-d+L(n)
                        write(*,*) i,struct(i,2)
                    end if    
                end do
            else if (axe == 'z' .or. axe == 'Z')then
                d=struct(atom_2,3)
                do i=1, ta
                    if (struct(i,3) >= 0.05) then
                        write(*,*) i,struct(i,3)
                        struct(i,3) = struct(i,3)-d+L(n)
                        write(*,*) i,struct(i,3)
                    end if    
                end do
            end if
        do i=1,ta
                do j=1,3
                        new_bond(i,j)=struct(i,j)
                end do
        end do
end function new_bond


END MODULE leer
