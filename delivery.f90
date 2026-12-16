program distance_calc
use leer
implicit none
character(len=20):: parametros='parameters.txt'
character(len=20):: name_file, axe 
integer :: selected_atom, atom_2, number_replica
character(len=20),dimension(:), allocatable :: at_ID 
real(kind=8),dimension(:,:), allocatable :: struc, struc_nova, struc_rot, final_struct
real(kind=8),dimension(:), allocatable :: d, bond_Length
integer, dimension(:),allocatable :: ordered
integer ::a, i, j, tot_atoms, primero, segundo
real(kind=8) :: distance, L_min, L_max

call read_parameters(parametros, name_file, selected_atom,atom_2, axe, number_replica, L_min, L_max)
print*, name_file
call read_file(name_file,tot_atoms,struc,at_ID)
!print*, "The value of the original structure is: "
!print*, tot_atoms
!do i=1,tot_atoms
!  write(*,'(A4,3f12.6)') at_ID(i),(struc(i,j),j=1,3)
!end do
struc_nova=calc(selected_atom, struc, tot_atoms)

!print*, "The value is now new "
!do i=1,tot_atoms
!   write(*,'(A4,3f12.6)') at_ID(i),(struc_nova(i,j),j=1,3)
!end do
d=dist(selected_atom, struc_nova, tot_atoms)

print*, "The distance for each atom is:"
do i=1, tot_atoms
   write(*,'(A4,f12.6)') at_ID(i),(d(i))
end do

ordered=order(d,tot_atoms)


if (atom_2==0)then
    print*, "The 4 nearest atoms are showed in the screen:"
    do i=2, 5
        write(*,*) ordered(i), at_ID(ordered(i)), d(ordered(i))
    end do
    print*, "Please select one, but take care that it is one atow which is bonded with the selected atom."
    print*, "In order to avoid mistakes select always the first one."
    read(*,*) atom_2
end if
struc_rot=rotar(selected_atom, atom_2, axe, tot_atoms, d, struc_nova)

do i=1,tot_atoms
    write(*,'(A4,3f12.6)') at_ID(i),(struc_rot(i,j),j=1,3)
end do

bond_Length=length(number_replica, L_min, L_max)

do i=1, number_replica
    write(*,*) i, bond_Length(i)
end do
do i=1, number_replica
        final_struct=new_bond(i,bond_length,struc_rot, tot_atoms, axe, atom_2)
        write(*,*) "Replica:", i
        do a=1,tot_atoms
                write(*,'(A4,3f12.6)') at_ID(a),(final_struct(a,j),j=1,3)
        end do
end do
deallocate(at_ID,struc, d, struc_nova, struc_rot)

end program distance_calc
