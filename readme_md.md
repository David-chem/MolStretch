# MolStretch

**Molecular Alignment and Rigid Bond Scan in Fortran 90**

`MolStretch` is a modular Fortran 90 command-line tool designed for computational chemistry workflows. It reads Cartesian molecular geometries (`.xyz`), aligns a target chemical bond along a chosen Cartesian axis via Rodrigues' rotation formula, and performs a rigid bond-length scan while preserving the internal geometry of attached substituent fragments.

---

## Features

1. **Origin Translation:** Shifts the entire molecular system so that a chosen reference atom (`selected_atom`) sits at the Cartesian origin $(0, 0, 0)$.
2. **Rodrigues' Rotation Alignment:** Computes the rotation axis and angle (including collinear $0^\circ$ and $180^\circ$ edge cases) to align the vector from `selected_atom` to `atom_2` along the $x$, $y$, or $z$ axis.
3. **Topological Fragment Detection:** Automatically identifies all atoms covalently bonded to `atom_2` (with ring-bond safety checks) so the substituent moves as a rigid body without distorting internal bond lengths or angles.
4. **Rigid Bond Scan:** Generates $N$ linearly spaced geometries between $L_{\min}$ and $L_{\max}$ and exports the complete trajectory in standard multi-frame `.xyz` format.

---

## Requirements

* **Fortran Compiler:** `gfortran` (Fortran 90/2003+ standard)
* **Build Tool:** GNU `make`

---

## Repository Structure

| File | Module / Program | Description |
| :--- | :--- | :--- |
| `Makefile` | — | Build script automating module dependency resolution, strict compiler checks (`-Wall -Wextra -fcheck=all`), and cleanup. |
| `math.f90` | `module math` | Defines the `atom` derived data type (`label`, `coords(3)`) and 3D vector utilities (`cross_product`). |
| `leer.f90` | `module leer` | Handles configuration parsing (`parameters.dat`) and `.xyz` file reading/writing. |
| `tras_rot.f90` | `module tras_rot` | Implements Cartesian translation (`calc`) and Rodrigues' rotation (`rotar`). |
| `modify.f90` | `module modify` | Handles Euclidean distance calculation, selection sorting, covalent fragment detection (`find_fragment`), and bond displacement (`new_bond`). |
| `delivery.f90` | `program mol_stretch` | Main driver program orchestrating input validation, geometry transformations, and trajectory output. |
| `parameters.dat` | — | Runtime configuration file. |
| `benzene.xyz` | — | Sample input geometry (benzene). |
| `methane.xyz` | — | Sample input geometry (methane). |

---

## Compilation & Execution

### Using `Makefile` (Recommended)
Compile the project:
```bash
make
```

Run the executable:
```bash
./delivery.exe
```

Clean compiled object (`.o`), module (`.mod`), and executable files:
```bash
make clean
```

### Manual Step-by-Step Compilation
```bash
gfortran -c math.f90 modify.f90 tras_rot.f90 leer.f90 delivery.f90
gfortran math.o modify.o tras_rot.o leer.o delivery.o -o delivery.exe
```

---

## Input Files

### 1. `parameters.dat`
Read automatically from the working directory using Fortran list-directed I/O (inline comments starting with `!` are supported, and filenames must be enclosed in single quotes):

```text
'benzene.xyz'    ! Input .xyz file name (enclosed in single quotes)
1                ! Reference atom index (placed at the origin)
7                ! Second atom index defining the bond (set to 0 for interactive selection)
x                ! Target alignment axis (x, y, or z)
10               ! Number of scan replicas to generate
1.0              ! Minimum bond length Lmin (Angstroms)
4.0              ! Maximum bond length LMax (Angstroms)
'output.xyz'     ! Output multi-frame .xyz file name
```

### 2. Geometry File (`.xyz`)
Standard Cartesian `.xyz` format with the total atom count on line 1, a comment/title line on line 2, and atomic symbols followed by $X, Y, Z$ coordinates in Angstroms:

```text
12
Benzene molecule
C     1.20712    0.69695    0.00000
C     0.00000    1.39389    0.00000
...
```

---

## Output

The program generates the multi-frame `.xyz` file specified in `parameters.dat` (default: `output.xyz`), which can be visualized directly in **VMD**, **Avogadro**, or **ASE**:

* **Frame 1:** Translated geometry (`selected_atom` at $(0, 0, 0)$).
* **Frame 2:** Rotated geometry (target bond aligned along the chosen Cartesian axis).
* **Frames $3$ to $N+2$:** Scan replicas with bond lengths evenly spaced from $L_{\min}$ to $L_{\max}$.