# data (https://github.com/sdast9/polyfem-data, branch fable-fixtures-upstream-merge: the
# upstream https://github.com/polyfem/polyfem-data set plus this fork's fixture
# changes -- CI-03 (2026-09-21): three historical friction fixtures state the
# lag budget their references were generated under and get current-defaults
# twins; see docs/ci-03-validation.md -- CI-05 (2026-09-28/29): the
# microstructure fixture gains an explicit max_candidate_emissions budget (the
# automatic global broad-phase default is unchanged) and, like the CI-03
# fixtures, states the historical friction_iterations: 1 lag budget its
# reference was generated under, with a microstructure-friction-defaults twin
# at the solver's current default -- CI-06 (2026-09-29): gcp-contact/
# cube-on-floor/run.json's reference regenerated at the deterministic value
# produced with the canonical-order ipc-toolkit (f8dafef39e8); its margin is
# 5e-3 since aed03ab (the fork's AL mass normalization makes the scene
# roundoff-sensitive, one-ulp spread up to 3e-3); see
# docs/ci-portability-plan.md and docs/ci-06-validation.md)
# The gradient reference audit updates 55 individual err_linf_grad values
# only. See docs/gradient-reference-audit.md for the independent checks.
# License: MIT

if(TARGET polyfem::data)
    return()
endif()

include(ExternalProject)

set(POLYFEM_DATA_DIR "${PROJECT_SOURCE_DIR}/data/" CACHE PATH "Where should polyfem download and look for test data?")
option(POLYFEM_USE_EXISTING_DATA_DIR "Use and existing data directory instead of downloading it" OFF)

if(POLYFEM_USE_EXISTING_DATA_DIR)
    ExternalProject_Add(
        polyfem_data_download
        PREFIX ${FETCHCONTENT_BASE_DIR}/polyfem-test-data
        SOURCE_DIR ${POLYFEM_DATA_DIR}

        # NOTE: No download step
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND ""
        LOG_DOWNLOAD ON
    )
else()
    ExternalProject_Add(
        polyfem_data_download
        PREFIX ${FETCHCONTENT_BASE_DIR}/polyfem-test-data
        SOURCE_DIR ${POLYFEM_DATA_DIR}
        GIT_REPOSITORY https://github.com/sdast9/polyfem-data
        GIT_TAG 15486b21e6b5060173e06c6ef564e174015dff08
        CONFIGURE_COMMAND ""
        BUILD_COMMAND ""
        INSTALL_COMMAND ""
        LOG_DOWNLOAD ON
    )
endif()

# Create a dummy target for convenience
add_library(polyfem_data INTERFACE)
add_library(polyfem::data ALIAS polyfem_data)

add_dependencies(polyfem_data polyfem_data_download)

target_compile_definitions(polyfem_data INTERFACE POLYFEM_DATA_DIR=\"${POLYFEM_DATA_DIR}\")
