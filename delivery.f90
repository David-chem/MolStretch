program mol_stretch
use leer
use tras_rot
use modify
use math
implicit none
character(len=100):: parametros='parameters.dat'
character(len=100):: name_file 
character(len=100) ::output
character(len=1) :: axe
integer :: selected_atom, atom_2, number_replica
type(atom), dimension(:), allocatable :: mol, mol_nova, mol_rot
real(kind=8),dimension(:), allocatable :: d, bond_Length
integer :: i, j, tot_atoms
real(kind=8) :: L_min, L_max
integer, dimension(:),allocatable :: ordered, move

! 1. Read input configuration and molecular geometry
call read_parameters(parametros, name_file, selected_atom,atom_2, axe, number_replica, L_min, L_max,output)
print *, "Input file: ", trim(name_file)
call read_file(name_file,tot_atoms,mol)

! Check for selected_atom
if (selected_atom < 1 .or. selected_atom > tot_atoms) then
    print*, "Error: selected_atom is out of range"
    stop !It stops the program. It is very useful to finish if there is any error in the input data
end if

write(*,*) tot_atoms
do i=1,tot_atoms
  write(*,'(A4,3f12.6)') mol(i)%label,(mol(i)%coords(j),j=1,3)
end do

! 2. Translate selected atom to the origin and compute distances
mol_nova=calc(selected_atom, mol, tot_atoms)
d=dist(mol_nova, tot_atoms)
ordered=order(d,tot_atoms)

! Optional interactive selection of the second atom if atom_2 == 0
if (atom_2==0)then
    print*, "The 4 nearest atoms are shown in the screen:"
    do i = 2, min(5, tot_atoms)
        write(*,*) ordered(i), mol(ordered(i))%label, d(ordered(i))
    end do
    print*, "Please select one, but take care that it is one atom which is bonded with the selected atom."
    print*, "In order to avoid mistakes select always the first one."
    read(*,*) atom_2
end if
! Check for atom_2
if (atom_2 < 1 .or. atom_2 > tot_atoms .or. atom_2 == selected_atom) then
    print*, "Error: atom_2 is not valid"
    stop
end if

! 3. Rotate the molecule so the selected bond aligns with the chosen axis
mol_rot=rotar(atom_2, axe, tot_atoms, d, mol_nova)

! 4. Compute scan grid, detect mobile fragment, and write output trajectory
bond_Length=length(number_replica, L_min, L_max)
call find_fragment(selected_atom, atom_2, tot_atoms, mol_rot, move)
call write_file(output,tot_atoms,mol_nova, mol_rot, number_replica, bond_length, atom_2, axe, move)
print*, "The output has been generated correctly in: ", output

! Free dynamically allocated memory
deallocate(mol, d, mol_nova, mol_rot,bond_length, move, ordered)

end program mol_stretch
