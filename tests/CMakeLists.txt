# ###############################################################################
# Tests
# ###############################################################################

set(test_sources
  test_al_solver.cpp
  test_direction_filter.cpp
  test_contact_cache.cpp
  test_trim_loop_guard.cpp
  test_clamped_contacts.cpp
  test_gradient_balance_dofs.cpp
  test_contact_stiffness_mapping.cpp
  test_hex_collision_surface.cpp
  test_hex_basis_layout.cpp
  test_semi_implicit_coefficients.cpp
  test_kappa_continuity.cpp
  test_objective_generation.cpp
  test_friction_lag.cpp
  test_resource_containment.cpp
  test_step_rollback.cpp
  test_input_validation.cpp
  test_material_envelope.cpp
  test_model_fiber_oracles.cpp
  test_linear_elastic_time.cpp
  test_output_kinematics.cpp
  test_fully_prescribed.cpp
  test_constraint_rank.cpp
  test_run_manifest.cpp
  test_assembler.cpp
  test_bases.cpp
  test_clipping.cpp
  test_cmesh.cpp
  test_mesh3d_storage.cpp
  test_mesh_geometry.cpp
  test_mesh_readers.cpp
  test_mmg_remesh.cpp
  test_collision_proxy.cpp
  test_geometry_utils.cpp
  test_growth_elasticity.cpp
  test_growth_law.cpp
  test_hdf5.cpp
  test_interpolation.cpp
  test_jacobian.cpp
  test_matrix.cpp
  test_ncmesh.cpp
  test_normal.cpp
  test_navier_stokes_forms.cpp
  test_restart.cpp
  test_output.cpp
  test_periodic_boundary.cpp
  test_problem.cpp
  test_pressure_assembler.cpp
  test_pressure_export.cpp
  test_pressure_patch_classification.cpp
  test_pressure_tensor_product.cpp
  test_physics_oracles.cpp
  test_quadrature.cpp
  test_rbf.cpp
  test_tbb.cpp
  test_time_integrators.cpp
  test_utils.cpp
  test_varform_factory.cpp
  verify_run.cpp
  test_hgo_dispersion.cpp
)

if(POLYFEM_WITH_OPTIMIZATION)
  list(APPEND test_sources
    test_diff.cpp
    test_opt.cpp
    test_form_derivatives.cpp
    test_parametrizations.cpp
  )
endif()

add_executable(unit_tests ${test_sources})
# set_property(TARGET unit_tests PROPERTY COMPILE_WARNING_AS_ERROR ON)

################################################################################
# Required Libraries
################################################################################

target_link_libraries(unit_tests PUBLIC polyfem::polyfem)

include(polyfem_warnings)
target_link_libraries(unit_tests PUBLIC polyfem::warnings)

include(catch2)
target_link_libraries(unit_tests PUBLIC Catch2::Catch2WithMain)

include(finite_diff)
target_link_libraries(unit_tests PUBLIC finitediff::finitediff)

include(polyfem_data)
target_link_libraries(unit_tests PUBLIC polyfem::data)

include(polyfem_pref)
target_link_libraries(unit_tests PUBLIC polyfem::pref)

include(polyfem_polyspline)
target_link_libraries(unit_tests PUBLIC polyfem::polyspline)

include(polyfem_diff)
target_link_libraries(unit_tests PUBLIC polyfem::diff)

################################################################################
# Compiler options
################################################################################

target_compile_definitions(unit_tests PUBLIC -DPOLYFEM_TEST_DIR=\"${CMAKE_SOURCE_DIR}/tests\")
find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(POLYFEM_TEST_PYTHON_EXECUTABLE "${Python3_EXECUTABLE}" CACHE FILEPATH "Python executable used by integration tests")
target_compile_definitions(unit_tests PUBLIC
  POLYFEM_SOURCE_DIR=\"${CMAKE_SOURCE_DIR}\"
  POLYFEM_TEST_PYTHON_EXECUTABLE=\"${POLYFEM_TEST_PYTHON_EXECUTABLE}\")

target_compile_definitions(unit_tests PUBLIC CATCH_CONFIG_ENABLE_BENCHMARKING)

################################################################################
# Register tests
################################################################################

FetchContent_GetProperties(catch2)
list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)

# Register tests
set(PARSE_CATCH_TESTS_ADD_TO_CONFIGURE_DEPENDS ON)
catch_discover_tests(unit_tests ADD_TAGS_AS_LABELS EXTRA_ARGS --rng-seed 1)

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND AND TARGET PolyFEM_bin)
  # The full sequence of Debug cases and their restarts exceeds one timeout.
  # Keep the same timeout per group and distribute the complete case list.
  foreach(part RANGE 1 5)
    add_test(NAME simulation_oracles_${part}
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_simulation_oracles.py"
              --binary "$<TARGET_FILE:PolyFEM_bin>" --partition ${part} 5)
    set_tests_properties(simulation_oracles_${part} PROPERTIES LABELS "cli;simulation_oracles" TIMEOUT 180)
  endforeach()

  # In Debug, running all six cases and their checkpoint continuations in
  # sequence can exceed 120 seconds. Keep the same timeout for each group.
  add_test(NAME nonlinear_transient_oracles
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_nonlinear_transient_oracles.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>"
            --case consistent_nodal_async --case lumped_traction_sync --case active_contact_restart)
  add_test(NAME nonlinear_transient_oracles_friction
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_nonlinear_transient_oracles.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>"
            --case lagging_stop_reason --case sliding_nodal_async --case sliding_surface_sync)
  set_tests_properties(nonlinear_transient_oracles nonlinear_transient_oracles_friction
    PROPERTIES LABELS "cli;nonlinear_transient_oracles" TIMEOUT 120)

  add_test(NAME houdini_measurements
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_houdini_measurements.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>")
  set_tests_properties(houdini_measurements PROPERTIES LABELS "cli;houdini_measurements" TIMEOUT 180)

  add_test(NAME pressure_oracles
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_pressure_oracles.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>")
  set_tests_properties(pressure_oracles PROPERTIES LABELS "cli;pressure_oracles" TIMEOUT 120)

  add_test(NAME elastic_material_time_oracles
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_elastic_material_time_oracles.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>")
  set_tests_properties(elastic_material_time_oracles PROPERTIES LABELS "cli;elastic_material_time_oracles" TIMEOUT 180)

  add_test(NAME newton_decrement_oracles
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_newton_decrement_oracles.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>")
  set_tests_properties(newton_decrement_oracles PROPERTIES LABELS "cli;newton_decrement_oracles" TIMEOUT 120)

  # RB-12: the executable's contract end to end (build identity, a public
  # smoke with its run manifest, the exit statuses of a resource failure and of
  # a refused input), through the real PolyFEM_bin. Standard-library Python.
  add_test(NAME cli_contract
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/rb12/cli_check.py"
            --binary "$<TARGET_FILE:PolyFEM_bin>"
            --output "${CMAKE_CURRENT_BINARY_DIR}/cli_contract" --keep)
  set_tests_properties(cli_contract PROPERTIES LABELS "rb12;cli" TIMEOUT 1200)
else()
  message(STATUS "cli_contract test not registered (Python3 interpreter or PolyFEM_bin missing)")
endif()
add_test(NAME package_json_hdf5
  COMMAND "${POLYFEM_TEST_PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_package_json_hdf5.py")
