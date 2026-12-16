# Fortran_delivery                                                                                                     
   
The program 

## What it does
1. Moves the whole molecule so that your reference atom (`selected_atom`) sits at the origin.
2. Rotates it, using Rodrigues' rotation formula, so that the bond to a second atom (`atom_2`) lies along the x, y or z axis.
3. Generates a series of geometries with bond lengths evenly spaced between `Lmin` and `LMax`.
## Requirements
   
You must have the gfortran compilator and make installed in your computer
   
## Repository Structure

* `Makefile`: Build script to automate compilation and cleanup.
* `math.f90` (Module `math`): Vector algebra utilities, specifically the 3D `cross_product` function.
* `read_file.f90` (Module `leer`): Core module handling parameter/coordinate I/O, distance sorting, Rodrigues' rotation, and coordinate displacement along the target bond.
* `delivery.f90` (Program `distance_calc`): Main driver program that orchestrates the workflow and writes the output trajectory.
* `parameters.txt`: Configuration file specifying the input `.xyz` filename, atom indices, target axis, and scan parameters.

## How to compile?
This proyect include a `Makefile`, to handle module dependencies automatically. Ensure you have `make` and a Fortran co    mpiler (such as `gfortran`) installed, then run:
  
```Bash
make
```
It will give the executable `delivery.exe`.
  
The `Makefile` also include a clean up rule to remove `.o`,`.mod` and `.exe`
  
```Bash
make clean
```
  
The other way is compiling step by step using:
```Bash
gfortran -c math.f90
gfortran -c read_file_2.f90
gfortran math.o read_file_2.o delivery_2.f90 -o molecule.exe 
```
### 1. `parameters.txt`
The executable reads `parameters.txt` from the working directory. Because Fortran list-directed I/O (`read(44,*)`) is used, inline comments starting with `!` are supported and the filename should be enclosed in single quotes:

```text
"file.xyz"       ! File name (enclosed in single quotes)
1                   ! Selected reference atom (placed at the origin)
0                   ! Atom 2 for the bond (set to 0 to select interactively from the 4 nearest neighbors)
x                   ! Selected alignment axis (x, y, or z)
2                   ! Number of replicas to generate if it is 1 or less it use the minimun bond length
1.0                 ! Minimum bond length (Lmin) in Angstroms
4.0                 ! Maximum bond length (LMax) in Angstroms
```
### 2. Geometry File (`.xyz`)
Standard `.xyz` format containing the total number of atoms on the first line, a title/comment line on the second, and atomic labels (e.g., `C`, `H`, `O`, ...) followed by $X, Y, Z$ Cartesian coordinates in Angstroms:

```text
<n_at>
comment line
<label_atom1> <x_coord_atom1> <y_coord_atom1> <z_coord_atom1>
<label_atom2> <x_coord_atom2> <y_coord_atom2> <z_coord_atom2>
<label_atom3> <x_coord_atom3> <y_coord_atom3> <z_coord_atom3>
<label_atom4> <x_coord_atom4> <y_coord_atom4> <z_coord_atom4>
<label_atom5> <x_coord_atom5> <y_coord_atom5> <z_coord_atom5>
... ... ... ...
```

## Output
The program generates **`output.dat`**, a multi-frame coordinate file containing:
1. The geometry translated so that `selected_atom` is at $(0, 0, 0)$.
2. The rotated geometry with the target bond aligned along the chosen axis.
3. All $N$ generated replicas (`Replica number: 1` to `N`) corresponding to each linearly spaced bond length between `Lmin` and `LMax`.


