# Library build configuration

For dependency roles and the assembly/solver pipeline, see
[Dependencies and finite-element computation](DEPENDENCIES_AND_FE_PIPELINE.md).

Shared CMakePresets.json provides orientation and disables optional examples/documentation.
Ignored CMakeUserPresets.json captures this machine's compiler, MPI, MUMPS and other dependencies.
Create a local preset from the existing working CMakeCache.txt with the hub's
`scripts/local_presets.py --role development --repo <development> --cache <cache> --apply`.

Use `cmake --preset local`, then `cmake --build --preset local --target solver -j 4`
when the task calls for configuring/rebuilding the library. Build all required library targets
for a fresh checkout. Do not silently reconfigure a running production build.

## Generated configuration header

The configure step writes `src/cutFEMConfig.h` (ignored by Git) into the source tree, and `cfmpi.hpp`
includes it from there, so the library binary directory can be anywhere. Library builds that need
different options use a separate source checkout.

The library's existing FindMUMPS accepts explicit cached include/library paths and the MUMPS_DIR
environment variable. Preserve the local workstation's MPI/MUMPS/BLAS linkage configuration.
The restructuring does not claim a tested Linux or Dardel library rebuild.
