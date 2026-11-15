Read-only independent audit, 2026-11-14; no edits, builds, runs or symbolic check.
Static metric basis, fluid normalisation, areal-radius y conversion, and exact
Schwarzschild match consistent with accepted formulation. Aligned-source half
weight consistent with measured second-order self convergence. Surface-y
extraction uses interior stencils clear of the endpoint.
Edge issue: archived test_static_tide.f90:93 fallback omits surface_source_weight,
so diagnostic surface-full would revert to half-weight if fallback occurred.
Fallback was never reached; left unchanged after mandatory G5 STOP.
Limit: stationary_f_mode_mod.f90:565 only corrects an aligned surface node;
arbitrary even grids unverified. Source review cannot diagnose the G5 numerical
identity failure. No further numerical or implementation work authorised after it.
