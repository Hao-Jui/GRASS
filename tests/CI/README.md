# CI parameter files

CTest and the Make test targets compile the solver against
`tests/CI/para_panel.f90`. Production executables continue to compile against
`src/para_panel.f90`, so changing run parameters cannot silently change a
regression fixture.

The active production panel is ignored. Both build systems copy the CI panel
to that local path only when missing, preserving existing production settings.
Keep the public `para_mod` schema and allocation routines identical in both
files. Change values in the CI copy only when intentionally updating a test
case and its reference output.

Export destinations follow the same rule: production compiles
`src/export_paths.f90`, tests compile `tests/CI/export_paths.f90`. A test run
therefore writes its SACRA export to `./Res/` of its working directory and
never to the production folder. Keep the constant names identical in both
files when adding a destination.
