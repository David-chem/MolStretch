MODULE leer
use math
implicit none
contains

! It reads the parameters file which contains the data of the input file, what atoms are selected, the axis, number of replicas and distances
subroutine read_parameters(parametros, name_file, selected_atom, atom_2, axe, number_replica, Lmin, LMax,output)
character(len=100), intent(in) :: parametros
character(len=100), intent(out) :: name_file, output
character(len=1), intent(out) :: axe
integer, intent(out) :: selected_atom, atom_2, number_replica
real(kind=8), intent(out) :: Lmin, LMax
!This section reads every value for the different variables which are used in the code
open(unit=44, file=parametros)
 read(44,*) name_file
 read(44,*) selected_atom
 read(44,*) atom_2
 read(44,*) axe
!check that axis are writed correctly
 if (axe/='x' .and. axe/='X' .and. axe/='y' .and. axe/='Y' .and. axe/='z' .and. axe/='Z') then
    print*, "Error: the axis must be x, y or z"
    stop
 end if
 read(44,*) number_replica
 read(44,*) Lmin
 read(44,*) LMax
 read(44,*) output
 close(unit=44)
end subroutine read_parameters

!This subroutine read the file.xyz indicated in the parameters.dat.
subroutine read_file(name_file, ta, mol)
    character(len=100),intent(in) :: name_file
    type(atom), dimension(:),allocatable, intent(out) :: mol
    integer, intent(out) :: ta
    integer :: i,j 
!Here it readed the total number of atoms, and created the vector with atoms label and the matrix with the positions
open(unit=55, file=name_file)
read(55,*) ta
read(55,*)
allocate(mol(ta)) ! It is allocated to generalise for any kind of molecule and not have to modify the code each time the mollecule change

do i=1,ta !Save the atom label and its positions
   read(55,*) mol(i)%label, (mol(i)%coords(j), j=1,3)
end do

print*, '*********************'
print*, 'The number of atoms of the mollecule are: ', ta

close(unit=55)

end subroutine read_file

!Here is where the output file is created.
subroutine write_file(output, ta, mol_nova, mol_rot, number_replica, bond_length, atom_2, axe, move)
    use modify
    character(len=100),intent(in) :: output
    character(len=1), intent(in) :: axe
    type(atom), dimension(:), intent(in) :: mol_nova, mol_rot
    integer, intent(in) :: ta, number_replica, atom_2
    integer, dimension(:), intent(in) :: move
    integer :: i,j,a
    real(kind=8), dimension(:), intent(in) :: bond_length
    type(atom), dimension(ta) :: final_struct 
    open(unit=55,file=output)
    !here is the traslation
    write(55,*) ta
    write(55,*) 'Translation to (0,0,0)'
    do i=1,ta
        write(55,'(A4,3f12.6)') mol_nova(i)%label,(mol_nova(i)%coords(j),j=1,3)
    end do
!The rotation
write(55,*) ta
write(55,*) 'Rotation to the axis: ',axe    
do i=1,ta
    write(55,'(A4,3f12.6)') mol_rot(i)%label,(mol_rot(i)%coords(j),j=1,3)
end do
!The modification of the bond length for each replica.
do i=1, number_replica
    final_struct=new_bond(i,bond_length,mol_rot, ta, axe, atom_2, move)
    write(55,*) ta
    write(55,*) "Replica number:", i, '    Bond length=', bond_length(i)
    do a=1,ta
        write(55,'(A4,3f12.6)') final_struct(a)%label,(final_struct(a)%coords(j),j=1,3)
    end do
end do
close(55)
end subroutine write_file

END MODULE leer
