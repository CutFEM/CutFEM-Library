# About 
This library contains implementations of CutFEM algorithms on simple numerical examples. It is maintained and developed by Thomas Frachon, Sebastian Myrbäck and Erik Nilsson at the Department of Mathematics, KTH Royal Institute of Technology, Stockholm, Sweden.

The library is free software, licensed under the GNU General Public License, either version 3 or (at your option) any later version (GPL-3.0-or-later); see the file [LICENCE](LICENCE).

# Citing

If you use the library, please cite it, see [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button) or:

> T. Frachon, S. Myrbäck, E. Nilsson, *CutFEM-Library*, version 1.0.0, Zenodo, 2026. https://doi.org/10.5281/zenodo.25559856

# Installing the CutFEM Library

1. **Install dependencies**
    * For the default configuration, you need CMake, a C++20 compiler (tested: GCC 10, Clang 15 and 19; GCC 9 is too old), MPI, MUMPS, SuiteSparse (UMFPACK), OpenBLAS and LAPACKE.
    * Gmsh (library and header `gmsh.h`) is optional; some examples (e.g. the Maxwell source problems) are only built if it is found.

2. **Clone**
    ```
    git clone https://github.com/CutFEM/CutFEM-Library.git
    ```
3. **Configure**
    ```
    cd CutFEM-Library
    mkdir build
    cd build
    cmake .. -DCMAKE_CXX_FLAGS=-O2
    ```
    By default, the library is not configured in optimized mode, hence adding the -O2 flag makes the code significantly faster. 

4. **Compile** \
    If you want to compile all files in the [cpp/example](cpp/example) folder, write ```make```.

5. **Run**
   Compiling creates an executable file in the ```build/bin``` folder. To run a file with executable name ```<ex_name>``` run the code by writing ```./bin/<ex_name>```.

6. **Other settings** \
    If you want to configure the library with other settings, such as being able to use mumps for solving linear systems, you can change the settings in the [CMakeLists.txt](CMakeLists.txt) file.


# Reproducing data


## *Cut finite element methods for Maxwell's equations and the role of boundary condition treatment*, 2026, S. Myrbäck, E. Nilsson, S. Zahedi.
The code used for this paper is version 1.0.0, archived on Zenodo (https://doi.org/10.5281/zenodo.25559856).

This paper investigates two problems: the time-harmonic Maxwell source and eigenvalue problems.

* **Source problem.** The C++ files are located in [cpp/example/maxwell/](cpp/example/maxwell/), one for each method: ```wave_source.cpp```, ```kikuchi_source.cpp``` and ```3field_source.cpp```. The options (`#define unfitted` or `#define fitted`) are set by `#define` lines before `main` in each file. These files need Gmsh. The data and the code for generating the figures corresponding to these files are found in [cpp/example/maxwell/data/source_figures.ipynb](cpp/example/maxwell/data/source_figures.ipynb).
* **Eigenvalue problem.** `eigenvalues.cpp` assembles the matrices `A`, `B` of `A x = k^2 B x`, and `reproduce.py` runs it for all 19 cases of the paper (methods Wave, Kikuchi and three-field; cut and fitted meshes; the sphere, and the spherical shell with both the standard and the reversed boundary condition) and computes the eigenvalues and eigenspace angles with SLEPc. The files of a complete run are in [cpp/example/maxwell/data/](cpp/example/maxwell/data/).

### Requirements
* **C++**: C++20 compiler (GCC >= 10 or Clang), CMake, MPI, MUMPS, SuiteSparse (UMFPACK), OpenBLAS, LAPACKE.
  Gmsh is needed for the source-problem files; for `eigenvalues` it is optional (only to regenerate
  fitted-ball meshes; the meshes used are in `cpp/example/maxwell/meshes/`).
* **Python**: Python 3 with `numpy`, `scipy`, and `petsc4py` + `slepc4py` built against a
  PETSc configured with MUMPS (used: Python 3.12, PETSc 3.21, slepc4py 3.21). The figure notebooks in
  `cpp/example/maxwell/data/` also need `matplotlib`, Jupyter and LaTeX with the `libertine` and `libertinust1math` packages.

### Build and run the C++ files
Follow the installation steps above. The Maxwell files are built from the `build` folder with
```
make -j8 eigenvalues wave_source kikuchi_source 3field_source
./bin/wave_source
```
(`./bin/kikuchi_source`, `./bin/3field_source`). Results are written to `../output_files/maxwell/`
relative to the folder it is run from. `eigenvalues` takes command-line arguments and is normally run by `reproduce.py` below.

System directories, `/usr/local` and `/opt/homebrew` are searched. If a dependency is installed
elsewhere (a conda environment, a cluster module, ...), add its prefix:
`cmake .. -DCMAKE_PREFIX_PATH=<prefix>` (`MUMPS_DIR=<prefix>` also works for MUMPS). Library paths
can also be set by editing the search hints in `cmake/FindMUMPS.cmake`, `cmake/FindLAPACKE.cmake` and
the UMFPACK block of `cpp/solver/CMakeLists.txt`, or given directly, e.g.
`-DMUMPS_INCLUDE_DIR=... -DMUMPS_DMUMPS_LIBRARY=...`.

### Run python scripts
From the repository root, after building `eigenvalues`:
```
python cpp/example/maxwell/reproduce.py all --out results
```

### Output (in `results/`)

* `reference_eigenvalues.csv`: geometry, cluster, k2, multiplicity (exact eigenvalues)
* `eigenvalues.csv`: case, geometry, method, bc, level, h, ndof, target, nev, rank, k2 (eigenvalues
  returned by the shift-and-invert solve with shift `target`; the kernel is omitted)
* `spectrum_summary.csv`: case, level, h, ndof, target, nev, n_kernel, n_negative
* `angles.csv`: case, level, h, ndof, cluster, k2_exact, sin_theta, best_approximation,
  n_eig_in_0.01_11 (eigenspace error and eigenvalue count of the sphere)
* `tables/*.tex`: the tables of the paper; `figures/sphere_eigen_combined.pdf`: its eigenspace-angle figure, redrawn from `angles.csv` by `sphere_eigen.ipynb`

The files of a complete run are in `cpp/example/maxwell/data/`. The sphere results for `h = pi/96` were computed on a
cluster (1.0 x 10^6 and 3.7 x 10^6 unknowns) and are given in `data/angles_level3_cluster.csv`;
`reproduce.py` does not recompute them. See [cpp/example/maxwell/data/README.md](cpp/example/maxwell/data/README.md).

## *A High-Order Conservative Cut Finite Element Method for Problems in Time-Dependent Domains*, 2024, S. Myrbäck, S. Zahedi.

This paper presents a conservative space-time CutFEM for solving convection-diffusion equations in bulk, or bulk-surface domains. [Link here](https://www.sciencedirect.com/science/article/pii/S0045782524005012)

The files are located in [cpp/example/convection_diffusion](cpp/example/convection_diffusion/) and consist of two files: [bulk.cpp](cpp/example/convection_diffusion/bulk.cpp), and [coupled.cpp](cpp/example/convection_diffusion/coupled.cpp).

To run them you first need to build them, by writing e.g. ```make -j4 bulk```, unless you've already built them when installing the library above.

To execute and run the files, there are several options/parameters to choose from:

#### Bulk

1. **Example**: ```circle/kite```
2. **Method**: ```conservative/non_conservative```
3. **Polynomial order in space**: ```1/2/3```
4. **Polynomial order in time**: ```0/1/2/3```
5. **Ghost-penalty stabilization technique**: ```fullstab/macro```

These options are set by defining preprocessor variables before the main function, e.g. ```#define circle```. Other user variables, such as stabilization constant, macroelement parameter, and number of quadrature nodes in time and space, are changed inside the main function. The code is then executed as:

```
./bin/bulk
```


#### Coupled

1. **Method**: ```conservative/non_conservative```
2. **Polynomial order in space**: ```1/2```
3. **Polynomial order in time**: ```0/1/2/3```
4. **Ghost-penalty stabilization technique**: ```fullstab/macro```

Stabilization constants, macroelement parameters, number of quadrature nodes in time and space, etc, are changed inside the main function. The code is then executed as:

```
./bin/coupled
```
Convergence history is printed both in the terminal and in the files "output_bulk.dat" and "output_coupled.dat". 


## *A divergence preserving cut finite element method for Darcy flow*, 2024, Thomas Frachon, Erik Nilsson, Sara Zahedi
To create the Darcy problem to reproduce results using Python:
1 - All options can be OFF apart from CUTFEM_BUILD_PYTHON_WRAPPER
2. "cmake ..; make -j4;"
2 - Go to the python folder
"cd ../../python/darcy;"
3 - In the darcy_wrapper.py file one must link to the library. Verify that the good extension is used.
4 - run darcy.py


Note: It is important to turn off the options for finding libraries if they are not installed, otherwise the compilation will not succeed.

Note: When compiling the python library, the MPI option should be turned off.

On another hand, to update all modules (test, solver etc) one can do
"git submodule update --init --recursive"


# TO INSTALL A SUBMODULE
git submodule update --init --recusive submodule_name

# TO INSTALL UMFPACK
1. add the module SuiteSparse
"git submodule update --init --SuiteSparse"
2. Go to UMFPACK folder
"make local; make install;
3. Fixe the cmake/FindUMFPACK.cmake



