FC ?= gfortran
FFLAGS ?=
LIBGRASS ?= ../bin/libgrass_ci.a
LIBS ?= -llapack -lblas -lfftw3
BINDIR := bin
MPA1_WORK := $(CURDIR)/$(BINDIR)/mpa1
MPA1_TABLE := $(MPA1_WORK)/eos/MPA1.dat
NEUTRAL_TABLE := $(MPA1_WORK)/eos/neutral_N1_K100.dat

UNIT_TESTS := test_spline test_spectral test_brent test_eos test_d02pcf \
  test_shoot_fix2_rp \
  test_assertions \
  test_bh_toroid_params test_bh_toroid_radial_map test_bh_toroid_green \
  test_bh_toroid_updates test_bh_toroid_solver
INTEG_TESTS := test_gr_uniform test_gr_constj test_gr_uryu test_st_uniform test_st_spherical
RESTART_TEST := test_restart
SHELL_TESTS := test_regression_gate test_physical_f_mode_gate
NEUTRAL_TESTS := test_neutral_trial_functions test_neutral_energy_projection \
  test_neutral_continuation test_neutral_derivatives test_stationary_metric \
  test_axisymmetric_fluid_rows

.PHONY: unit integration sanitizer $(SHELL_TESTS)
.NOTPARALLEL: integration

unit: $(UNIT_TESTS) $(SHELL_TESTS) test_gh_moments test_gh_binding neutral

.PHONY: neutral $(NEUTRAL_TESTS) test_neutral_dispatch test_m0_tangent test_m0_radial test_m0_rotating
neutral: $(NEUTRAL_TESTS) test_neutral_dispatch test_m0_tangent test_m0_radial test_m0_rotating

$(MPA1_TABLE): ../eos/PWP_Read/piecewisepoly.F90 $(LIBGRASS)
	@mkdir -p "$(MPA1_WORK)/eos/generator" "$(MPA1_WORK)/Cont" "$(MPA1_WORK)/Res"
	$(FC) $(FFLAGS) -o "$(MPA1_WORK)/eos/generator/mpa1_table" $< $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)/eos/generator" && "$(MPA1_WORK)/eos/generator/mpa1_table" name=MPA1

$(NEUTRAL_TABLE): neutral/N1_polytrope.nml $(BINDIR)/neutral_polytrope_table
	@mkdir -p "$(MPA1_WORK)/eos/generator"
	@cd "$(MPA1_WORK)/eos/generator" && "$(CURDIR)/$(BINDIR)/neutral_polytrope_table" "$(CURDIR)/$<"

$(NEUTRAL_TESTS): %: neutral/%.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)
	@$(BINDIR)/$@

test_m0_tangent: neutral/test_m0_tangent.f90 unit/test_utils.f90 $(LIBGRASS) $(MPA1_TABLE)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)" && "$(CURDIR)/$(BINDIR)/$@" "$(CURDIR)/neutral/m0_tangent.nml"

test_m0_radial: neutral/test_m0_radial.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)
	@cd .. && mkdir -p Cont Res && tests/$(BINDIR)/$@ tests/neutral/m0_radial.nml

test_m0_rotating: neutral/test_m0_rotating.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)
	@cd .. && mkdir -p Cont Res && tests/$(BINDIR)/$@ tests/neutral/m0_rotating.nml

test_neutral_dispatch: neutral/test_neutral_dispatch.f90 $(LIBGRASS) $(MPA1_TABLE) $(NEUTRAL_TABLE)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $< $(LIBGRASS) $(LIBS)
	@bash neutral/test_neutral_dispatch.sh "$(CURDIR)/$(BINDIR)/$@" "$(MPA1_WORK)"
	@cd "$(MPA1_WORK)" && "$(CURDIR)/$(BINDIR)/$@" near-sphere | grep -E 'near_sphere: [0-9]+ starts passed'

.PHONY: neutral-physical
neutral-physical: $(BINDIR)/physical_f_mode_driver $(BINDIR)/neutral_polytrope_table
	@cd ../eos/Polytrope && ../../tests/$(BINDIR)/neutral_polytrope_table ../../tests/neutral/N1_polytrope.nml
	@cd .. && mkdir -p Cont Res && for model in newtonian relativistic weighted_normalization; do \
	  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
	  bash tests/neutral/test_physical_f_mode.sh tests/$(BINDIR)/physical_f_mode_driver tests/neutral/$$model.nml || exit; done
	@cd .. && OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
	  bash tests/neutral/test_physical_f_mode.sh tests/$(BINDIR)/physical_f_mode_driver tests/neutral/fixed_mass.nml \
	  --shared tests/neutral/reject_continuity.nml tests/neutral/reject_point.nml
	@cd .. && tests/$(BINDIR)/physical_f_mode_driver tests/neutral/reject_nan_benchmark.nml 2>&1 \
	  | grep -Fq 'physical_f_mode_driver: T/|W| benchmark'

$(BINDIR)/physical_f_mode_driver: neutral/physical_f_mode_driver.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $< $(LIBGRASS) $(LIBS)

$(BINDIR)/neutral_polytrope_table: ../eos/Polytrope/make_gamma_tab.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $< $(LIBGRASS) $(LIBS)

.PHONY: test_qnm_band_survey
test_qnm_band_survey: $(BINDIR)/test_qnm_band_survey $(BINDIR)/neutral_polytrope_table
	@cd ../eos/Polytrope && ../../tests/$(BINDIR)/neutral_polytrope_table ../../tests/neutral/N1_polytrope.nml
	@cd .. && mkdir -p Cont Res && MallocLargeCache=0 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
	  OPENBLAS_NUM_THREADS=1 tests/$(BINDIR)/test_qnm_band_survey tests/qnm/qnm_band_survey.nml

$(BINDIR)/test_qnm_band_survey: qnm/test_qnm_band_survey.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)

.PHONY: test_gh_moments test_gh_binding
test_gh_moments: unit/test_gh_moments.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $< $(LIBGRASS) $(LIBS)
	@$(BINDIR)/$@

test_gh_binding: unit/test_gh_binding.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $(BINDIR)/$@ $< $(LIBGRASS) $(LIBS)
	@$(BINDIR)/$@

.PHONY: test_quasiradial_block
test_quasiradial_block: $(BINDIR)/test_quasiradial_block $(BINDIR)/neutral_polytrope_table
	@cd ../eos/Polytrope && ../../tests/$(BINDIR)/neutral_polytrope_table ../../tests/neutral/N1_polytrope.nml
	@cd .. && mkdir -p Cont Res && MallocLargeCache=0 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
	  OPENBLAS_NUM_THREADS=1 timeout 120 bash tests/run_regression.sh tests/$(BINDIR)/$@ \
	  Cont/properties.dat tests/reference/$@.ref tests/qnm/quasiradial_block.nml

$(BINDIR)/test_quasiradial_block: qnm/test_quasiradial_block.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $< $(LIBGRASS) $(LIBS)

integration: $(INTEG_TESTS) $(RESTART_TEST) test_quasiradial_block test_green_rule

test_green_rule: integration/test_green_rule.f90 unit/test_utils.f90 $(LIBGRASS) $(MPA1_TABLE)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 integration/test_green_rule.f90 $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)" && OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
	  timeout 120 "$(CURDIR)/$(BINDIR)/$@" | grep "green_rule: [0-9]* passed, 0 failed"

sanitizer: test_gr_uniform
	@echo "Sanitizer build passed."

test_regression_gate:
	@bash unit/test_regression_gate.sh

test_physical_f_mode_gate:
	@bash unit/test_physical_f_mode_gate.sh

$(filter-out test_spline test_eos,$(UNIT_TESTS)): %: unit/%.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 unit/$*.f90 $(LIBGRASS) $(LIBS)
	@printf "  $@: " && cd .. && timeout 10 tests/$(BINDIR)/$@

test_eos: unit/test_eos.f90 unit/test_utils.f90 $(LIBGRASS) $(MPA1_TABLE) $(BINDIR)/neutral_polytrope_table
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 $< $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)/eos/generator" && "$(CURDIR)/$(BINDIR)/neutral_polytrope_table" "$(CURDIR)/neutral/N1_polytrope.nml"
	@printf "  $@: " && cd "$(MPA1_WORK)" && timeout 10 "$(CURDIR)/$(BINDIR)/$@"

test_spline: unit/test_spline.f90 unit/test_utils.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ unit/test_utils.f90 unit/test_spline.f90 $(LIBGRASS) $(LIBS)
	@printf "  test_spline: " && cd .. && timeout 10 tests/$(BINDIR)/test_spline

$(filter-out test_gr_uryu,$(INTEG_TESTS)): %: integration/%.f90 $(LIBGRASS) $(MPA1_TABLE)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ $< $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)" && GRASS_TIMING=0 GRASS_E_CENTER=0.8e15 timeout 120 \
	  bash "$(CURDIR)/run_regression.sh" "$(CURDIR)/$(BINDIR)/$@" \
	  $(if $(filter test_st_%,$@),Cont/properties_st.dat,Cont/properties.dat) "$(CURDIR)/reference/$@.ref" \
	  || (printf "  $@: FAIL\n" && exit 1)

test_gr_uryu: integration/test_gr_uryu.f90 $(LIBGRASS) $(MPA1_TABLE)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/$@ $< $(LIBGRASS) $(LIBS)
	@cd "$(MPA1_WORK)" && GRASS_TIMING=0 timeout 120 \
	  bash "$(CURDIR)/run_regression.sh" "$(CURDIR)/$(BINDIR)/$@" Cont/properties.dat "$(CURDIR)/reference/$@.ref" \
	  || (printf "  $@: FAIL\n" && exit 1)

# Restart test: runs after all integration tests, reads whatever Res/res.rst exists.
# Only checks convergence (exit code 0), not reference values — the restart source varies.
$(RESTART_TEST): $(INTEG_TESTS) integration/test_restart.f90 $(LIBGRASS)
	@mkdir -p $(BINDIR)
	@$(FC) $(FFLAGS) -o $(BINDIR)/test_restart integration/test_restart.f90 $(LIBGRASS) $(LIBS)
	@printf "  test_restart: " && cd "$(MPA1_WORK)" \
	  && GRASS_TIMING=0 GRASS_E_CENTER=0.8e15 timeout 120 "$(CURDIR)/$(BINDIR)/test_restart" > /dev/null 2>&1 \
	  && echo "PASS (convergence)" || (echo "FAIL" && exit 1)
