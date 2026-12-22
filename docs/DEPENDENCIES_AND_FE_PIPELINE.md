# Dependencies and finite-element computation

Source audit: 2026-10-20, branch `development`, HEAD `cb4d3732d6a81f3b12e5d6d07d3121081de561e9`,
including the pre-existing uncommitted build configuration. This describes this checkout;
other machines can have different numerical backends. No library code or build configuration
was changed for the audit.

## Dependency roles

CutFEM implements its own meshes, finite elements, function spaces, weak-form expressions,
assembly, stabilization, and VTK output. It does not delegate FE assembly to another FE framework.
The main external numerical components are cut quadrature and linear algebra.

| Component | Role and integration |
| --- | --- |
| MUMPS (`dmumps`, `mumps_common`) | Default sparse direct solver. The wrapper uses double precision, general unsymmetric matrices (`sym=0`), and separate analysis, factorization, solve phases. |
| Scotch | Requested sequential fill-reducing ordering inside MUMPS: `ICNTL(28)=1`, `ICNTL(7)=3`. Sequential analysis does not make the subsequent factorization serial. |
| METIS, ParMETIS, PT-Scotch | Optional dependencies collected by `FindMUMPS.cmake`, also present in the installed local MUMPS dependency chain. Presence does not establish that their ordering routines execute in a given solve. |
| PORD | Required by the current MUMPS finder and present in the local MUMPS common-library dependencies. An alternative ordering backend; it is not the ordering selected by the local probe below. |
| ScaLAPACK / BLACS | Distributed dense algebra and communication support used beneath MUMPS. The local ScaLAPACK library exports BLACS symbols; a separate BLACS library is not explicitly linked by the current finder. |
| BLAS / LAPACK | Dense numerical kernels underneath the sparse solvers and ScaLAPACK. Locally, both library symlinks resolve to OpenBLAS. |
| LAPACKE | C interface to LAPACK. Direct calls include `dgels` in the dense least-squares helper, `dgesvd` and `dggevx` in Algoim's Bernstein routines, and `dgesvd` in an optional triangular quadrature correction. These are distinct from the main sparse FE solve. |
| UMFPACK / SuiteSparse | Alternative sparse direct solver, selected with `"umfpack"`. The wrapper performs symbolic analysis, numeric factorization, and solve. The build links AMD, COLAMD, SuiteSparse_config, BLAS/LAPACK; the installed UMFPACK also depends on CHOLMOD. |
| Built-in CG | `"cg"` uses the library's own map-to-CSR conversion and CG, optionally with Jacobi scaling. The CG implementation targets SPD systems. |
| MPI | Used through `MPIcf` for assembly work splitting, reductions, MUMPS participation and solution broadcast. The local implementation is Open MPI. |
| OpenMP | Optional assembly parallelism (`USE_OMP`). Disabled in the local CutFEM configuration, although external numerical libraries still bring an OpenMP runtime. |
| Algoim | Bundled headers in `cpp/algoim/`, integrated through the Algoim geometry and assembly classes. Provides implicit-domain volume/surface quadrature and closest-point functionality. The selected driver/options determine which algorithms execute. |

`USE_MPI`, `USE_MUMPS`, `USE_UMFPACK`, and `USE_LAPACK` are all ON in
the inspected local CMake cache; `USE_OMP` is OFF. Enabling a backend makes it available;
it does not mean every solve uses it. `ProblemOption::solver_name_` defaults to `"mumps"`.

The old direct METIS/ParMETIS implementation in `cpp/parallel/partitioner.cpp` is not
in `PARALLEL_SOURCES`; corresponding classes in its header are commented out. The current
standard element loops split work by rank index (cyclic by default, optionally blocks),
rather than invoking a graph mesh partitioner.

Finder files for PETSc, Gmsh and RapidYAML do not establish active core dependencies.
PETSc's solver include is commented out. Mesh readers support Gmsh-format input without
requiring the Gmsh API; a separate example source contains Gmsh API calls but is not in
the current example target list. Example targets additionally discover/link Python.
ParaView is an external viewer: the library writes VTK files itself.

## FE computation pipeline

1. **Mesh and geometry.** `cpp/common/` provides background meshes, connectivity, reference
   maps, level-set interfaces and active meshes. Active meshes retain the background cells
   relevant to the physical domain/interface; cutting need not remesh the background grid.
2. **Spaces and coefficients.** `cpp/FESpace/` implements basis evaluation, derivatives,
   transformations, local-to-global DOF numbering, FE functions (`FunFEM`) and cut spaces
   (`CutFESpace`). Compiled sources include Lagrange P0-P4, discontinuous P1-P3, RT0/RT2,
   BDM1, Ned0 and P2BR; support depends on mesh/dimension. A declaration in `DataFE` is
   not sufficient evidence that every family is compiled for every mesh.
3. **Weak form.** `TestFunction`, `grad`, `div`, `innerProduct`, averages and jumps build
   variational-form items. `addBilinear` contributes matrix terms and `addLinear` RHS terms.
   Mixed spaces have separate global offsets. Boundary/interface terms, multipliers,
   face/patch ghost penalties and time-slab terms are supplied by the formulation/driver.
4. **Quadrature and assembly.** The assembly code selects integration points, maps them,
   evaluates basis values/derivatives and coefficients, and accumulates weighted products.
   Standard rules are implemented in `QuadratureFormular.*`; cut integration has geometric
   subdivision and Algoim routes. The opt-in triangular parametric rule reconstructs a
   polynomial arc and builds boundary and star-point volume quadrature internally.
   The spatial bilinear hot loop accumulates dense scratch blocks, then a per-thread
   local hash map, then the rank's global `std::map<(row,col),double>`. Other assembly
   overloads also use the local contribution accumulator.
5. **Linear solve.** The MUMPS wrapper converts rank-local maps into one-based coordinate
   triplets (despite the helper name `saveMatrixToCSR`), supplies distributed assembled
   input (`ICNTL(18)=3`), reduces the RHS to the host, then runs analysis, factorization
   and solve. The host solution is broadcast to all ranks. UMFPACK and CG have their own
   storage conversions; they do not contain the MUMPS wrapper's distributed assembly
   reduction/solution-broadcast machinery.
6. **Postprocessing and evolution.** Solvers overwrite `rhs_` with the coefficient vector;
   a `FunFEM` interprets it in the chosen FE space. Norms, interpolation, projections,
   interface/level-set evolution and VTK output use the library's own code. A time-dependent
   driver repeats geometry updates, assembly and solves as its scheme requires.

Thus a typical default solve follows:

```text
CutFEM mesh + FE basis + weak form
  -> quadrature (standard / cut / Algoim / parametric)
  -> rank-local sparse assembly
  -> MUMPS analysis (requested Scotch ordering)
  -> MUMPS factorization/solve (MPI, BLAS/LAPACK, ScaLAPACK/BLACS)
  -> FE coefficients, norms and VTK
```

## Evidence and limits

- Inspected source: [CMake options](../CMakeLists.txt), [package configuration](../cpp/CMakeLists.txt),
  [solver target](../cpp/solver/CMakeLists.txt), [MUMPS finder](../cmake/FindMUMPS.cmake),
  [solver dispatch](../cpp/solver/solver.cpp), [MUMPS MPI wrapper](../cpp/solver/solverMumpsMPI.cpp),
  [assembly](../cpp/problem/baseProblem_Function.hpp), [matrix storage](../cpp/problem/problem.hpp),
  [rank loops](../cpp/parallel/cfmpi.hpp), [FE target](../cpp/FESpace/CMakeLists.txt).
- Inspected the existing local `build/CMakeCache.txt`, generated link commands, and Mach-O
  dependencies with `otool -L`. Link commands list more libraries than the resulting binary's
  direct dependencies because unused direct dependencies can be stripped and dependencies
  can instead be transitive. Cache search leftovers (for example MKL candidates) do not
  establish the selected BLAS implementation.
- A temporary, single-rank, 3-by-3 MUMPS analysis-only probe copied the wrapper's ordering
  controls and reported `MUMPS 5.8.1`, `INFOG(7)=3`, `INFOG(32)=1`, `INFOG(1)=0`:
  successful sequential Scotch analysis for that installed library and test matrix. The
  sandbox emitted an MPI TCP bind warning, but the analysis completed successfully.
- This was a source/build audit and a small backend probe, not a library rebuild or FE
  convergence verification. Existing binaries are not certified to match every current
  source edit. No ordering claim about another machine follows from this local probe;
  query `INFOG(7)`/`INFOG(32)` there to establish the actual backend.
