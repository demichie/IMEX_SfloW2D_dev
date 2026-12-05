# Build the solver in its source subdirectory.
SUBDIRS = src

# Test fixtures keep one lowercase input file; test copies use the solver's
# required uppercase filename to avoid case-only aliases in Git.
EXTRA_DIST = \
  COPYING \
  CITATION.cff \
  CONTRIBUTING.md \
  README.md \
  TESTS/run_tests.sh \
  TESTS/TEST_LIE_CONVERGENCE/run_test.sh \
  TESTS/TEST_LIE_CONVERGENCE/check_convergence.py \
  TESTS/TEST_LIE_CONVERGENCE/README.md \
  TESTS/TEST_SPATIAL_OPERATOR/reference/kt_python_2d_core.py \
  TESTS/TEST_SPATIAL_OPERATOR/reference/hp_pccu_2d_core.py \
  TESTS/TEST_SPATIAL_OPERATOR/reference/hp_pccu_1d_core.py \
  TESTS/TEST_VERTICAL_PROFILES/biagioli.nml \
  TESTS/TEST_VERTICAL_PROFILES/cerminara.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-domain.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-adaptive-limit.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-adaptive-axis.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-adaptive-storage.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-keim-resolution.nml \
  TESTS/TEST_VERTICAL_PROFILES/invalid-resolution.nml \
  TESTS/TEST_VERTICAL_PROFILES/keim.nml \
  TESTS/TEST_VERTICAL_PROFILES/run_test.sh \
  TESTS/TEST_VERTICAL_PROFILES/test_netcdf.f90 \
  TESTS/TEST_VERTICAL_PROFILES/test_profiles.f90 \
  TESTS/TEST_VERTICAL_PROFILES/test_runtime.f90 \
  TESTS/TEST_VERTICAL_PROFILES/validate_offgrid.py \
  TESTS/TEST_VERTICAL_PROFILES/validate_inverse.py \
  TESTS/TEST_VERTICAL_PROFILES/run_validation.py \
  TESTS/TEST_VERTICAL_PROFILES/run_spatial_comparison.py \
  TESTS/TEST_VERTICAL_PROFILES/run_keim_energy_study.py \
  TESTS/TEST_VERTICAL_PROFILES/run_keim_column_study.py \
  TESTS/TEST_VERTICAL_PROFILES/keim_spatial_energy.py \
  TESTS/TEST_VERTICAL_PROFILES/run_keim_spatial_validation.py \
  TESTS/TEST_VERTICAL_PROFILES/run_biagioli_spatial_validation.py \
  TESTS/TEST_VERTICAL_PROFILES/prepare_biagioli_s1.py \
  EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/README.md \
  EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/IMEX_SfloW2D.inp \
  EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/prepare.py \
  EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/.gitignore \
  TESTS/TEST_VERTICAL_PROFILES/run_keim_thin_validation.py \
  TESTS/TEST_VERTICAL_PROFILES/test_keim_column_time_grid.py \
  TESTS/TEST_VERTICAL_PROFILES/test_keim_spatial_budget.py \
  TESTS/TEST_VERTICAL_PROFILES/README.md \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/create_example.py \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/IMEX_SfloW2D.template \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/keim_drag.nml \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/.gitignore \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/DEM/README.md \
  EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/INITIAL_CONDITIONS/README.md \
  TESTS/TEST_VERTICAL_PROFILES/benchmark_runtime.py \
  TESTS/TEST_VERTICAL_PROFILES/run_benchmark.sh \
  TESTS/TEST_VERTICAL_PROFILES/uniform.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/uniform.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/biagioli.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim_wide_depth.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim_wide_speed.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim_wide_stratification.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim_full_range.nml \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/.gitignore \
  EXAMPLES/EXAMPLE_VERTICAL_PROFILES/README.md \
  TESTS/INTEGRATION_CI.md \
  TESTS/FINH_TIMESTEP_DIAGNOSTICS.md \
  TESTS/compare_finh_timestep.py \
  TESTS/test_compare_finh_timestep.py \
  TESTS/TEST_SOURCE_REGISTRY/README.md \
  TESTS/TEST_SOURCE_REGISTRY/run_test.sh \
  TESTS/TEST_SOURCE_REGISTRY/test_source_registry.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/README.md \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/run_test.sh \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/test_source_modules.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/test_analytic_velocity.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/test_lava_cooling.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/test_pore_pressure_diffusion.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/test_model_names.f90 \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/check_inputs.py \
  TESTS/TEST_RHEOLOGY_CELL_LOCAL/check_stages.py \
  TESTS/TEST_SOURCE_MASS/README.md \
  TESTS/TEST_SOURCE_MASS/run_test.sh \
  TESTS/TEST_SOURCE_MASS/make_cases.py \
  TESTS/TEST_SOURCE_MASS/check_mass.py \
  TESTS/TEST_OUTPUT_PATHS/run_test.sh \
  TESTS/TEST_OUTPUT_PATHS/test_snapshot_index.f90 \
  TESTS/TEST_2D/IMEX_sfloW2D.inp \
  TESTS/TEST_2D/INIT_2D_0000.q_2d \
  TESTS/TEST_2D/cleanFolder.sh \
  TESTS/TEST_2D/topography_dem.asc \
  TESTS/TEST_BOX/IMEX_sfloW2D.inp \
  TESTS/TEST_BOX/INIT_BOX_0000.q_2d \
  TESTS/TEST_BOX/cleanFolder.sh \
  TESTS/TEST_BOX/topography_dem.asc \
  TESTS/TEST_BW/IMEX_sfloW2D.inp \
  TESTS/TEST_BW/INIT_BW_0000.q_2d \
  TESTS/TEST_BW/cleanFolder.sh \
  TESTS/TEST_BW/topography_dem.asc \
  TESTS/TEST_CF/IMEX_sfloW2D.inp \
  TESTS/TEST_CF/cleanFolder.sh \
  TESTS/TEST_TAAL/IMEX_sfloW2D.inp \
  TESTS/TEST_TAAL/cleanFolder.sh \
  TESTS/TEST_DAMBREAK/TEST_DYNAMIC_FINH/IMEX_SfloW2D.inp \
  TESTS/TEST_DAMBREAK/TEST_DYNAMIC_FINH/cleanFolder.sh \
  TESTS/TEST_DAMBREAK/TEST_DYNAMIC_FINH/example_2D_0000.q_2d \
  TESTS/TEST_DAMBREAK/TEST_DYNAMIC_FINH/topography_dem.asc \
  TESTS/TEST_DAMBREAK/TEST_OFF_FINH/IMEX_SfloW2D.inp \
  TESTS/TEST_DAMBREAK/TEST_OFF_FINH/cleanFolder.sh \
  TESTS/TEST_DAMBREAK/TEST_OFF_FINH/example_2D_0000.q_2d \
  TESTS/TEST_DAMBREAK/TEST_OFF_FINH/topography_dem.asc \
  TESTS/TEST_DAMBREAK/TEST_STATIC_FINH/IMEX_SfloW2D.inp \
  TESTS/TEST_DAMBREAK/TEST_STATIC_FINH/cleanFolder.sh \
  TESTS/TEST_DAMBREAK/TEST_STATIC_FINH/example_2D_0000.q_2d \
  TESTS/TEST_DAMBREAK/TEST_STATIC_FINH/topography_dem.asc \
  TESTS/TEST_DAMBREAK/TEST_STEP_FINH/IMEX_SfloW2D.inp \
  TESTS/TEST_DAMBREAK/TEST_STEP_FINH/cleanFolder.sh \
  TESTS/TEST_DAMBREAK/TEST_STEP_FINH/example_2D_0000.q_2d \
  TESTS/TEST_DAMBREAK/TEST_STEP_FINH/topography_dem.asc \
  EXAMPLES/EXAMPLE_CF/DEM/topo.zip \
  EXAMPLES/EXAMPLE_TAAL/DEM/topography_dem.zip \
  EXAMPLES/EXAMPLE_ETNA/IMEX_SfloW2D.inp \
  EXAMPLES/EXAMPLE_ETNA/create_input_ellipsoid.py \
  EXAMPLES/EXAMPLE_ETNA/input_ellipsoid.py \
  EXAMPLES/EXAMPLE_ETNA/DEM/Etna2014_crop.zip \
  EXAMPLES/EXAMPLE_ETNA/DEM/README.md \
  EXAMPLES/EXAMPLE_ETNA/README.md \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/.gitignore \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/README.md \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/IMEX_SfloW2D.inp \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/prepare.py \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/test_prepare.py \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/DEM/README.md \
  EXAMPLES/EXAMPLE_ETNA_TWO_LAYER/INITIAL_CONDITIONS/README.md \
  TESTS/DIAGNOSTICS/README.md \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/README.md \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/hp_pccu_1d_core.py \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/kt_v2_1d.py \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/run_inclined_1d.py \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/smooth_bump_reconstruction_1d.py \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/fortran_inclined_1d/README.md \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/fortran_inclined_1d/create_case.py \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/fortran_inclined_1d/IMEX_SfloW2D.inp \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/fortran_inclined_1d/inclined_excavation_1D_0000.q_2d \
  TESTS/DIAGNOSTICS/HP_PCCU_1D/fortran_inclined_1d/topography_dem.asc \
  TESTS/DIAGNOSTICS/ARCHIVE/README.md \
  TESTS/DIAGNOSTICS/ARCHIVE/kt_v2_original_1d.py \
  TESTS/DIAGNOSTICS/ARCHIVE/kt_ritter_1d.f90

check-local:
	python3 -m unittest discover -s $(top_srcdir)/TESTS -p 'test_compare_finh_timestep.py'
	python3 -m unittest discover -s $(top_srcdir)/EXAMPLES/EXAMPLE_ETNA_TWO_LAYER -p 'test_*.py'
	$(SHELL) $(top_srcdir)/TESTS/TEST_OUTPUT_PATHS/run_test.sh \
	  "$(FC)" "$(OPENMP_FCFLAGS)" "$(abs_top_builddir)/src"
	$(SHELL) $(top_srcdir)/TESTS/run_tests.sh \
	  "$(abs_top_builddir)/src/IMEX_SfloW2D"
