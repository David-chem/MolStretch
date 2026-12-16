================================================================================
MolStretch - Molecular Alignment and Rigid Bond Scan in Fortran 90
================================================================================

WHAT IT DOES
------------
1. Reads a molecular geometry in standard Cartesian .xyz format and a configuration 
   file (parameters.dat).
2. Translates the entire molecule so that a chosen reference atom (selected_atom) 
   sits at the Cartesian origin (0, 0, 0).
3. Rotates the molecule using Rodrigues' rotation formula so that the bond between 
   selected_atom and atom_2 aligns along the x, y, or z axis.
4. Identifies the molecular fragment covalently attached to atom_2 and generates N 
   replicas with bond lengths linearly spaced between Lmin and LMax.

REQUIREMENTS
------------
- gfortran compiler
- GNU make

REPOSITORY STRUCTURE
--------------------
* Makefile        : Automates compilation, dependency tracking, and cleanup.
* math.f90        : Module 'math' containing the derived data type 'atom' 
                    and 3D vector algebra (cross_product).
* leer.f90        : Module 'leer' handling parameter parsing and .xyz I/O.
* tras_rot.f90    : Module 'tras_rot' performing origin translation and
                    Rodrigues' rotation.
* modify.f90      : Module 'modify' handling distance sorting, fragment
                    connectivity detection, and bond length scaling.
* delivery.f90    : Main program ('mol_stretch') orchestrating the workflow.
* parameters.dat  : Input configuration file.
* benzene.xyz     : Sample input molecular geometry.
* methane.xyz     : Another sample input

HOW TO COMPILE AND RUN
----------------------
Using the included Makefile:
  $ make
  $ ./delivery.exe

To clean compiled object (.o), module (.mod), and executable files:
  $ make clean

Manual step-by-step compilation:
  $ gfortran -c math.f90 modify.f90 tras_rot.f90 leer.f90 delivery.f90
  $ gfortran math.o modify.o tras_rot.o leer.o delivery.o -o delivery.exe

INPUT FILES
-----------
1. parameters.dat (read from the current working directory):
   'benzene.xyz'    ! Input .xyz file name (enclosed in quotes)
   1                ! Reference atom index (placed at the origin)
   2                ! Second atom index defining the bond (0 for interactive)
   x                ! Target alignment axis (x, y, or z)
   10               ! Number of replicas to generate
   1.0              ! Minimum bond length Lmin (Angstroms)
   4.0              ! Maximum bond length LMax (Angstroms)
   'output.xyz'     ! Output multi-frame .xyz file name

2. Geometry file (.xyz):
   Standard .xyz format (number of atoms on line 1, comment on line 2,
   followed by atomic symbols and X, Y, Z coordinates in Angstroms).

OUTPUT
------
Generates the multi-frame .xyz file specified in parameters.txt (default:
output.xyz) containing:
- Frame 1: Translated geometry (selected_atom at origin).
- Frame 2: Rotated geometry (target bond aligned along chosen axis).
- Frames 3 to N+2: Replicas with bond lengths linearly spaced from Lmin to LMax.
================================================================================
