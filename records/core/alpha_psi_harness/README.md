Disposable comparison harness (not a deliverable). `driver.f90` is the prototype's `bench_alpha.f90` with its
prototype-only selectors cut, `solver.f90` its `rotation_solver_mod.f90` (tolerance and settled-field loop),
`shim.f90` stands in for the removed symbols. Linked against `build/libgrass_ci.a` of a tree:

    for f in shim solver driver; do gfortran -O3 -march=native -ffree-line-length-none -I<tree>/build/ci_mod -J. -c $f.f90; done
    gfortran -O3 -Wl,-stack_size,0x4000000 driver.o solver.o shim.o <tree>/build/libgrass_ci.a -framework Accelerate -lfftw3 -o bench
    bench <case> <sdiv> <mdiv> <LEG|CHEB|UNI> <label> 10 1e-10 1 cmp <reference .bin>

References: the prototype's 1601x81 / 3201x81 dumps in the scratch folder named in HANDOFF (2026-11-22 elliptic alpha).
Writes only ./Cont and ./Res; set output = .false., so no export.
