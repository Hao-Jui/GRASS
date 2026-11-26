# Test utilities (compiled once, linked by all unit tests)
add_library(test_utils OBJECT unit/test_utils.f90)
target_link_libraries(test_utils grass_ci_lib)

# Geroch--Hansen extraction and parameter wrapper
add_executable(test_gh_moments unit/test_gh_moments.f90)
target_link_libraries(test_gh_moments grass_ci_lib)
add_test(NAME test_gh_moments COMMAND test_gh_moments)
add_executable(test_gh_binding unit/test_gh_binding.f90)
target_link_libraries(test_gh_binding grass_ci_lib)
add_test(NAME test_gh_binding COMMAND test_gh_binding)

# Unit tests
set(UNIT_TESTS test_spline test_interp test_spectral test_brent test_eos test_d02pcf
  test_shoot_fix2_rp
  test_restart_format
  test_assertions
  test_bh_toroid_params test_bh_toroid_radial_map test_bh_toroid_green
  test_bh_toroid_updates test_bh_toroid_solver)
foreach(test ${UNIT_TESTS})
  add_executable(${test} unit/${test}.f90)
  target_link_libraries(${test} test_utils grass_ci_lib)
  add_test(NAME ${test} COMMAND ${test})
endforeach()
add_executable(test_tov_love unit/test_tov_love.f90)
target_link_libraries(test_tov_love test_utils grass_ci_lib)
add_test(NAME test_tov_love COMMAND test_tov_love)
add_test(NAME test_regression_gate
  COMMAND bash ${CMAKE_SOURCE_DIR}/tests/unit/test_regression_gate.sh)
add_test(NAME test_physical_f_mode_gate
  COMMAND bash ${CMAKE_SOURCE_DIR}/tests/unit/test_physical_f_mode_gate.sh)

set(NEUTRAL_TESTS test_neutral_trial_functions test_neutral_energy_projection
  test_neutral_continuation test_neutral_derivatives test_stationary_metric
  test_axisymmetric_fluid_rows)
foreach(test ${NEUTRAL_TESTS})
  add_executable(${test} neutral/${test}.f90)
  target_link_libraries(${test} test_utils grass_ci_lib)
  add_test(NAME ${test} COMMAND ${test})
endforeach()
add_executable(test_neutral_dispatch neutral/test_neutral_dispatch.f90)
add_executable(physical_f_mode_driver neutral/physical_f_mode_driver.f90)
target_link_libraries(physical_f_mode_driver grass_ci_lib)
target_link_libraries(test_neutral_dispatch grass_ci_lib)
add_executable(neutral_polytrope_table ${CMAKE_SOURCE_DIR}/eos/Polytrope/make_gamma_tab.f90)
add_test(NAME neutral_polytrope_table
  COMMAND neutral_polytrope_table ${CMAKE_SOURCE_DIR}/tests/neutral/N1_polytrope.nml)
set_tests_properties(neutral_polytrope_table PROPERTIES FIXTURES_SETUP NeutralEOS)
set_tests_properties(test_tov_love PROPERTIES FIXTURES_REQUIRED NeutralEOS)
set_tests_properties(test_eos PROPERTIES FIXTURES_REQUIRED NeutralEOS)
add_executable(test_static_tide neutral/test_static_tide.f90)
target_link_libraries(test_static_tide test_utils grass_ci_lib)
add_test(NAME test_static_tide COMMAND test_static_tide)
set_tests_properties(test_static_tide PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "static_tide: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_static_tide_low_compactness COMMAND test_static_tide low-compactness)
set_tests_properties(test_static_tide_low_compactness PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "static_tide: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_static_tide_refined COMMAND test_static_tide refined)
set_tests_properties(test_static_tide_refined PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 120
  PASS_REGULAR_EXPRESSION "static_tide: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_static_tide_refinement_refused COMMAND test_static_tide refinement-refused)
set_tests_properties(test_static_tide_refinement_refused PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 120
  PASS_REGULAR_EXPRESSION "background_refinement must be at least 1"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_m0_tangent neutral/test_m0_tangent.f90)
target_link_libraries(test_m0_tangent test_utils grass_ci_lib)
add_test(NAME test_m0_tangent
  COMMAND test_m0_tangent ${CMAKE_SOURCE_DIR}/tests/neutral/m0_tangent.nml)
set_tests_properties(test_m0_tangent PROPERTIES
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "m0_tangent: [0-9]+ passed, 0 failed")
add_executable(test_m0_radial neutral/test_m0_radial.f90)
target_link_libraries(test_m0_radial test_utils grass_ci_lib)
add_test(NAME test_m0_radial
  COMMAND test_m0_radial ${CMAKE_SOURCE_DIR}/tests/neutral/m0_radial.nml)
set_tests_properties(test_m0_radial PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 300
  PASS_REGULAR_EXPRESSION "m0_radial: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_qnm_pointwise qnm/test_qnm_pointwise.f90)
target_link_libraries(test_qnm_pointwise test_utils grass_ci_lib)
add_test(NAME test_qnm_pointwise COMMAND test_qnm_pointwise)
set_tests_properties(test_qnm_pointwise PROPERTIES
  PASS_REGULAR_EXPRESSION "qnm_pointwise: [0-9]+ passed, 0 failed")
add_executable(test_qnm_surface_moments qnm/test_qnm_surface_moments.f90)
target_link_libraries(test_qnm_surface_moments test_utils grass_ci_lib)
# Gamma = 1.8 and 4/3 polytrope tails for the node-crossing rows (Gamma = 2 is the NeutralEOS table).
add_test(NAME surface_tail_table_g18
  COMMAND neutral_polytrope_table ${CMAKE_SOURCE_DIR}/tests/qnm/surface_moments/G18_polytrope.nml)
add_test(NAME surface_tail_table_g43
  COMMAND neutral_polytrope_table ${CMAKE_SOURCE_DIR}/tests/qnm/surface_moments/G43_polytrope.nml)
set_tests_properties(surface_tail_table_g18 surface_tail_table_g43 PROPERTIES FIXTURES_SETUP SurfaceTails)
add_test(NAME test_qnm_surface_moments
  COMMAND test_qnm_surface_moments ${CMAKE_SOURCE_DIR}/tests/qnm/surface_moments/manufactured.nml)
set_tests_properties(test_qnm_surface_moments PROPERTIES FIXTURES_REQUIRED "NeutralEOS;SurfaceTails"
  PASS_REGULAR_EXPRESSION "qnm_surface_moments: [0-9]+ passed, 0 failed")
add_executable(test_qnm_tensor_grid qnm/test_qnm_tensor_grid.f90)
target_link_libraries(test_qnm_tensor_grid test_utils grass_ci_lib)
add_test(NAME test_qnm_tensor_grid COMMAND test_qnm_tensor_grid)
set_tests_properties(test_qnm_tensor_grid PROPERTIES TIMEOUT 120
  PASS_REGULAR_EXPRESSION "qnm_tensor_grid: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_qnm_block_sweep qnm/test_qnm_block_sweep.f90)
target_link_libraries(test_qnm_block_sweep test_utils grass_ci_lib)
add_test(NAME test_qnm_block_sweep COMMAND test_qnm_block_sweep)
set_tests_properties(test_qnm_block_sweep PROPERTIES TIMEOUT 120
  PASS_REGULAR_EXPRESSION "qnm_block_sweep: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_qnm_sampled_roots qnm/test_qnm_sampled_roots.f90)
target_link_libraries(test_qnm_sampled_roots test_utils grass_ci_lib)
add_test(NAME test_qnm_sampled_roots
  COMMAND test_qnm_sampled_roots ${CMAKE_SOURCE_DIR}/tests/qnm/qnm_sampled_roots.nml)
set_tests_properties(test_qnm_sampled_roots PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 600
  PASS_REGULAR_EXPRESSION "qnm_sampled_roots: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_qnm_band_survey qnm/test_qnm_band_survey.f90)
target_link_libraries(test_qnm_band_survey test_utils grass_ci_lib)
add_test(NAME test_qnm_band_survey
  COMMAND test_qnm_band_survey ${CMAKE_SOURCE_DIR}/tests/qnm/qnm_band_survey.nml)
add_test(NAME test_displacement_survey_loewner
  COMMAND test_qnm_band_survey ${CMAKE_SOURCE_DIR}/tests/qnm/displacement_survey_loewner.nml)
set_tests_properties(test_qnm_band_survey test_displacement_survey_loewner
  PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 120
  PASS_REGULAR_EXPRESSION "qnm_band_survey: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_potential_qnm qnm/test_potential_qnm.f90)
target_link_libraries(test_potential_qnm test_utils grass_ci_lib)
add_test(NAME test_potential_qnm
  COMMAND test_potential_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/potential_qnm.nml)
set_tests_properties(test_potential_qnm PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "potential_qnm: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_potential_qnm_survey
  COMMAND test_potential_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/potential_qnm_survey.nml survey)
add_test(NAME test_potential_qnm_survey_rational
  COMMAND test_potential_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/potential_qnm_survey_rational.nml survey)
set_tests_properties(test_potential_qnm_survey test_potential_qnm_survey_rational
  PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "potential_qnm: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_potential_qnm_rotating
  COMMAND test_potential_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/potential_qnm_rotating.nml rotating_ci)
set_tests_properties(test_potential_qnm_rotating PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 240
  PASS_REGULAR_EXPRESSION "potential_qnm: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_displacement_qnm qnm/test_displacement_qnm.f90)
target_link_libraries(test_displacement_qnm test_utils grass_ci_lib)
add_test(NAME test_displacement_qnm
  COMMAND test_displacement_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/displacement_qnm.nml)
set_tests_properties(test_displacement_qnm PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 360
  PASS_REGULAR_EXPRESSION "displacement_qnm: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_m0_rotating_qnm qnm/test_m0_rotating_qnm.f90)
target_link_libraries(test_m0_rotating_qnm test_utils grass_ci_lib)
add_test(NAME test_m0_rotating_qnm
  COMMAND test_m0_rotating_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/m0_rotating_qnm.nml)
set_tests_properties(test_m0_rotating_qnm PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 600
  PASS_REGULAR_EXPRESSION "m0_rotating_qnm: [0-9]+ passed, 0 failed"
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_executable(test_dirac_qnm qnm/test_dirac_qnm.f90)
target_link_libraries(test_dirac_qnm test_utils grass_ci_lib)
foreach(case loose unstable spectrum)
  set(dirac_case ${case})
  if(case STREQUAL "spectrum")
    # Share the strict cold background and monopole solve with the five-field checks.
    set(dirac_case certify)
  endif()
  set(name test_dirac_qnm_${case})
  add_test(NAME ${name}
    COMMAND test_dirac_qnm ${CMAKE_SOURCE_DIR}/tests/qnm/dirac_qnm.nml ${dirac_case})
  set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED NeutralEOS
    TIMEOUT 120
    PASS_REGULAR_EXPRESSION "dirac_qnm: [0-9]+ passed, 0 failed"
    ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_executable(test_m0_rotating neutral/test_m0_rotating.f90)
target_link_libraries(test_m0_rotating test_utils grass_ci_lib)
add_test(NAME test_m0_rotating
  COMMAND test_m0_rotating ${CMAKE_SOURCE_DIR}/tests/neutral/m0_rotating.nml)
set_tests_properties(test_m0_rotating PROPERTIES FIXTURES_REQUIRED NeutralEOS
  TIMEOUT 600
  PASS_REGULAR_EXPRESSION "m0_rotating: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
# The rotating m=0 solve with a planted non-finite row, point or tangent must refuse (plant_neutral_nan.cmake).
set(planted_neutral "${CMAKE_CURRENT_BINARY_DIR}/axisymmetric_neutral_planted.f90")
set(neutral_source "${CMAKE_SOURCE_DIR}/src/neutral/axisymmetric/axisymmetric_neutral_mod.f90")
set(plant_script "${CMAKE_CURRENT_SOURCE_DIR}/neutral/plant_neutral_nan.cmake")
add_custom_command(OUTPUT "${planted_neutral}"
  COMMAND ${CMAKE_COMMAND} "-DSOURCE=${neutral_source}" "-DOUTPUT=${planted_neutral}" -P "${plant_script}"
  DEPENDS "${neutral_source}" "${plant_script}" VERBATIM)
add_executable(test_m0_rotating_planted "${planted_neutral}" neutral/test_m0_rotating.f90)
set_target_properties(test_m0_rotating_planted PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/planted_mod")
# Its own module directory hides the one of test_utils: name it, behind the CI library's.
target_include_directories(test_m0_rotating_planted PRIVATE
  "${CMAKE_BINARY_DIR}/ci_mod" "${CMAKE_Fortran_MODULE_DIRECTORY}")
target_link_libraries(test_m0_rotating_planted test_utils grass_ci_lib)
foreach(plant baryon delta_j refused tangent)
  add_test(NAME test_m0_rotating_nan_${plant}
    COMMAND test_m0_rotating_planted ${CMAKE_SOURCE_DIR}/tests/neutral/m0_rotating.nml ${plant})
  set_tests_properties(test_m0_rotating_nan_${plant} PROPERTIES FIXTURES_REQUIRED NeutralEOS
    TIMEOUT 300
    PASS_REGULAR_EXPRESSION "ROTATING_FAILURE status +4 +[0-9]+ m=0 neutral: non-finite residual or defect"
    ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()
add_test(NAME test_neutral_dispatch
  COMMAND bash ${CMAKE_SOURCE_DIR}/tests/neutral/test_neutral_dispatch.sh
    $<TARGET_FILE:test_neutral_dispatch> .)
# The dispatch driver also owns the near-sphere check. It is a row of its own in the GR group: its laws pass
# internal procedures to brent, which the sanitizer CI job (that runs test_neutral_*) excludes.
add_test(NAME test_gr_near_sphere COMMAND test_neutral_dispatch near-sphere)
set_tests_properties(test_gr_near_sphere PROPERTIES
  TIMEOUT 120
  PASS_REGULAR_EXPRESSION "near_sphere: [0-9]+ starts passed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

foreach(model newtonian relativistic fixed_mass weighted_normalization)
  add_test(NAME physical_f_mode_${model}
    COMMAND bash ${CMAKE_SOURCE_DIR}/tests/neutral/test_physical_f_mode.sh
      $<TARGET_FILE:physical_f_mode_driver> ${CMAKE_SOURCE_DIR}/tests/neutral/${model}.nml)
  set_tests_properties(physical_f_mode_${model} PROPERTIES
    FIXTURES_REQUIRED NeutralEOS TIMEOUT 240
    ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()

# The fixed_mass model with one tightened test-only tolerance must fail exactly that acceptance check.
foreach(guard continuity point)
  if(guard STREQUAL "continuity")
    set(expected "neutral: null candidate fails physical conservation")
  else()
    set(expected "neutral: trial enrichment shifts the neutral axis ratio")
  endif()
  add_test(NAME physical_f_mode_reject_${guard}
    COMMAND bash ${CMAKE_SOURCE_DIR}/tests/neutral/test_physical_f_mode.sh
      $<TARGET_FILE:physical_f_mode_driver> ${CMAKE_SOURCE_DIR}/tests/neutral/reject_${guard}.nml
      "${expected}")
  set_tests_properties(physical_f_mode_reject_${guard} PROPERTIES
    FIXTURES_REQUIRED NeutralEOS TIMEOUT 240
    ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()

set_tests_properties(physical_f_mode_relativistic physical_f_mode_fixed_mass PROPERTIES TIMEOUT 540)
set_tests_properties(physical_f_mode_weighted_normalization PROPERTIES TIMEOUT 600)
set_tests_properties(physical_f_mode_reject_continuity physical_f_mode_reject_point PROPERTIES TIMEOUT 480)
# A NaN benchmark tolerance must fail that benchmark, not switch it off.
add_test(NAME physical_f_mode_reject_nan_benchmark
  COMMAND physical_f_mode_driver ${CMAKE_SOURCE_DIR}/tests/neutral/reject_nan_benchmark.nml)
set_tests_properties(physical_f_mode_reject_nan_benchmark PROPERTIES
  FIXTURES_REQUIRED NeutralEOS TIMEOUT 120
  PASS_REGULAR_EXPRESSION "physical_f_mode_driver: T/.W. benchmark"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

# Integration tests with regression checking
add_executable(test_quasiradial_block qnm/test_quasiradial_block.f90)
target_link_libraries(test_quasiradial_block grass_ci_lib)
add_test(NAME test_quasiradial_block
  COMMAND bash ${CMAKE_SOURCE_DIR}/tests/run_regression.sh
    $<TARGET_FILE:test_quasiradial_block> Cont/properties.dat
    ${CMAKE_SOURCE_DIR}/tests/reference/test_quasiradial_block.ref
    ${CMAKE_SOURCE_DIR}/tests/qnm/quasiradial_block.nml)
add_test(NAME test_quasiradial_block_rotating
  COMMAND bash ${CMAKE_SOURCE_DIR}/tests/run_regression.sh
    $<TARGET_FILE:test_quasiradial_block> Cont/properties.dat
    ${CMAKE_SOURCE_DIR}/tests/reference/test_quasiradial_block_rotating.ref
    ${CMAKE_SOURCE_DIR}/tests/qnm/quasiradial_block_rotating.nml)
set_tests_properties(test_quasiradial_block test_quasiradial_block_rotating PROPERTIES
  FIXTURES_REQUIRED NeutralEOS TIMEOUT 120
  ENVIRONMENT "MallocLargeCache=0;OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

add_executable(test_nonradial_block qnm/test_nonradial_block.f90)
target_link_libraries(test_nonradial_block grass_ci_lib)
foreach(case nonradial_block nonradial_block_rotating)
  unset(disabled_case)
  if(case STREQUAL "nonradial_block")
    set(disabled_case
      ${CMAKE_SOURCE_DIR}/tests/reference/test_nonradial_block_off.ref
      ${CMAKE_SOURCE_DIR}/tests/qnm/nonradial_block_off.nml)
  endif()
  add_test(NAME test_${case}
    COMMAND bash ${CMAKE_SOURCE_DIR}/tests/qnm/check_nonradial_block.sh
      $<TARGET_FILE:test_nonradial_block> Cont/properties.dat ${disabled_case}
      ${CMAKE_SOURCE_DIR}/tests/reference/test_${case}.ref
      ${CMAKE_SOURCE_DIR}/tests/qnm/${case}.nml)
  set_tests_properties(test_${case} PROPERTIES
    FIXTURES_REQUIRED NeutralEOS TIMEOUT 240)
endforeach()

set(INTEG_TESTS test_gr_uniform test_gr_constj test_gr_uryu
  test_st_uniform test_st_spherical)
foreach(test ${INTEG_TESTS})
  add_executable(${test} integration/${test}.f90)
  target_link_libraries(${test} grass_ci_lib)
  # Scalar-tensor models write properties_st.dat (miscellaneous_mod).
  set(properties_file properties.dat)
  if(test MATCHES "^test_st_")
    set(properties_file properties_st.dat)
  endif()
  add_test(NAME ${test}
    COMMAND bash ${CMAKE_SOURCE_DIR}/tests/run_regression.sh
      $<TARGET_FILE:${test}>
      Cont/${properties_file}
      ${CMAKE_SOURCE_DIR}/tests/reference/${test}.ref)
  set_tests_properties(${test} PROPERTIES
    TIMEOUT 120
    ENVIRONMENT "GRASS_TIMING=0;GRASS_E_CENTER=0.8e15")
endforeach()
set_tests_properties(test_gr_uniform PROPERTIES TIMEOUT 480)
add_executable(test_green_rule integration/test_green_rule.f90)
target_link_libraries(test_green_rule test_utils grass_ci_lib)
add_test(NAME test_green_rule COMMAND test_green_rule)
set_tests_properties(test_green_rule PROPERTIES TIMEOUT 120
  PASS_REGULAR_EXPRESSION "green_rule: [0-9]+ passed, 0 failed"
  ENVIRONMENT "OMP_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
add_test(NAME test_green_rule_export_refused COMMAND test_green_rule export-refused)
set_tests_properties(test_green_rule_export_refused PROPERTIES TIMEOUT 60
  PASS_REGULAR_EXPRESSION "an export grid other than the solver grid needs green_rule = GREEN_CELL")
set_tests_properties(test_gr_uryu PROPERTIES
  ENVIRONMENT "GRASS_TIMING=0")

# Restart test (convergence check only, no regression)
add_executable(test_restart integration/test_restart.f90)
target_link_libraries(test_restart grass_ci_lib)
add_test(NAME test_restart COMMAND test_restart)
set_tests_properties(test_restart PROPERTIES
  TIMEOUT 420
  ENVIRONMENT "GRASS_TIMING=0;GRASS_E_CENTER=0.8e15")

# Run each test with its own relative Cont/ and Res/ paths. EOS generators
# retain their ../table.dat convention inside their own result directories.
get_property(suite_tests DIRECTORY PROPERTY TESTS)
set(suite_artifacts "${CMAKE_SOURCE_DIR}/artefact")
include(create_output_dirs.cmake)
foreach(test IN LISTS suite_tests)
  test_runtime_paths("${test}")
  get_property(required_fixtures TEST "${test}" PROPERTY FIXTURES_REQUIRED)
  foreach(fixture IN LISTS required_fixtures)
    list(APPEND "${fixture}_consumers" "${test}")
  endforeach()
  set_property(TEST "${test}" PROPERTY WORKING_DIRECTORY "${work_dir}")
  set_property(TEST "${test}" APPEND PROPERTY FIXTURES_REQUIRED OutputDirs)
  set_property(TEST "${test}" APPEND PROPERTY ENVIRONMENT "TMPDIR=${res_dir}")
endforeach()

add_test(NAME create_output_dirs
  COMMAND ${CMAKE_COMMAND}
    "-Dsource_dir=${CMAKE_SOURCE_DIR}"
    "-Dsuite_tests=${suite_tests}"
    "-Dsuite_artifacts=${suite_artifacts}"
    "-Dneutral_eos_consumers=${NeutralEOS_consumers}"
    "-Dsurface_tails_consumers=${SurfaceTails_consumers}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/create_output_dirs.cmake")
set_tests_properties(create_output_dirs PROPERTIES FIXTURES_SETUP OutputDirs)
