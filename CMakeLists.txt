cmake_minimum_required(VERSION 3.20)
project(hyphy3 VERSION 3.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
    message(FATAL_ERROR "In-source builds are not permitted. Please configure an out-of-source build directory (e.g. cmake -B build).")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
endif()

# Base warning flags (optimization level is applied per-config on hyphy3_core below)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra")

# Build-speed options -----------------------------------------------------------
# All targets share the same large header stack (nlohmann/json, Eigen, core and
# analysis headers), so full builds parse it once per translation unit.
#
# - ccache: if found on PATH, identical translation units are served from
#   cache. Harmless when absent.
find_program(HYPHY3_CCACHE_PROGRAM ccache)
if(HYPHY3_CCACHE_PROGRAM)
    set(CMAKE_CXX_COMPILER_LAUNCHER "${HYPHY3_CCACHE_PROGRAM}")
endif()
#
# - HYPHY3_FAST_COMPILE=ON: compiles at -O1 for faster iteration builds.
#   Release artifacts must be built without it.
option(HYPHY3_FAST_COMPILE "Trade optimization for compile speed (dev builds)" OFF)
option(HYPHY3_NATIVE_ARCH "Enable host-specific SIMD (-march=native / -mcpu=native)" OFF)
option(HYPHY3_X86_AVX2 "Enable AVX2+FMA on x86_64 non-Debug builds" ON)
option(HYPHY3_USE_BLAS "Enable Apple Accelerate / BLAS backend for Eigen GEMM" ON)
#
# - HYPHY3_PCH (default ON): precompile the stable part of the shared header
#   stack once (src/pch.hpp) and reuse it for every target. Set
#   -DHYPHY3_PCH=OFF to disable.
option(HYPHY3_PCH "Shared precompiled header for all executable targets" ON)
#
# - HYPHY3_BUILD_TESTS (default ON): build the test executables and register the
#   ctest suite. Needs tests/ and benchmarks/data. The Dockerfile passes
#   -DHYPHY3_BUILD_TESTS=OFF so the image build does not need them.
option(HYPHY3_BUILD_TESTS "Build the test suite" ON)
#
# - HYPHY3_STANDALONE_SYMLINKS (default OFF): the hyphy3 driver already
#   dispatches on argv[0], so the hyphy3-* CLI names work as symlinks to the
#   driver. Enabling this skips ~20 duplicate app-TU compilations (~40% of the
#   build) and shrinks installs by not embedding the analysis code in 18
#   separate binaries. Build-tree targets hyphy3-fel etc. are not created when
#   ON; the names appear at install time.
option(HYPHY3_STANDALONE_SYMLINKS "Install hyphy3-* names as symlinks to hyphy3 instead of separate executables" OFF)

# Header-only Eigen 3.4.0 (SOURCE_SUBDIR points to a non-existent subdir so
# FetchContent_MakeAvailable populates the headers without running Eigen's
# legacy CMakeLists.txt or triggering CMP0169 warnings).
include(FetchContent)
FetchContent_Declare(
    Eigen3
    URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_SUBDIR _cmake_header_only_noop
)
FetchContent_MakeAvailable(Eigen3)

# Core interface library
add_library(hyphy3_core INTERFACE)
add_library(hyphy_core ALIAS hyphy3_core)

target_include_directories(hyphy3_core INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${eigen3_SOURCE_DIR}
)

# Build metadata for the JSON output software block (consumed by
# include/hyphy/core/json_output.hpp). git_commit is captured at configure
# time; falls back to "unknown" outside a git checkout. Pass
# -DHYPHY3_GIT_COMMIT=<value> to pin it: the commit becomes a compile
# definition of every target, so a value that changes per commit defeats ccache
# (CI pins it to "ci").
if(NOT DEFINED HYPHY3_GIT_COMMIT)
    execute_process(
        COMMAND git rev-parse --short HEAD
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        OUTPUT_VARIABLE HYPHY3_GIT_COMMIT
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
endif()
if(NOT HYPHY3_GIT_COMMIT)
    set(HYPHY3_GIT_COMMIT "unknown")
endif()
if(NOT CMAKE_BUILD_TYPE)
    set(HYPHY3_BUILD_TYPE_VALUE "unknown")
else()
    set(HYPHY3_BUILD_TYPE_VALUE "${CMAKE_BUILD_TYPE}")
endif()
if(HYPHY3_FAST_COMPILE)
    target_compile_options(hyphy3_core INTERFACE -O1)
else()
    target_compile_options(hyphy3_core INTERFACE $<$<NOT:$<CONFIG:Debug>>:-O3>)
endif()
if(NOT EMSCRIPTEN)
    if(HYPHY3_NATIVE_ARCH)
        if(APPLE AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$")
            target_compile_options(hyphy3_core INTERFACE -mcpu=native)
        else()
            target_compile_options(hyphy3_core INTERFACE -march=native)
        endif()
    elseif(HYPHY3_X86_AVX2 AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)$")
        target_compile_options(hyphy3_core INTERFACE $<$<NOT:$<CONFIG:Debug>>:-mavx2 -mfma>)
    endif()
endif()
target_compile_definitions(hyphy3_core INTERFACE
    HYPHY3_VERSION="${PROJECT_VERSION}"
    HYPHY3_GIT_COMMIT="${HYPHY3_GIT_COMMIT}"
    HYPHY3_BUILD_TYPE="${HYPHY3_BUILD_TYPE_VALUE}"
    $<$<NOT:$<CONFIG:Debug>>:NDEBUG EIGEN_NO_DEBUG>
)

# OpenMP support (skipped under Emscripten WASM cross-compilation)
if(NOT EMSCRIPTEN)
    find_package(OpenMP)
    if(NOT OpenMP_CXX_FOUND)
        foreach(_omp_prefix "/opt/homebrew/opt/libomp" "/usr/local/opt/libomp")
            if(EXISTS "${_omp_prefix}")
                set(OpenMP_ROOT "${_omp_prefix}")
                find_package(OpenMP)
                if(OpenMP_CXX_FOUND)
                    break()
                endif()
            endif()
        endforeach()
    endif()
    if(OpenMP_CXX_FOUND)
        message(STATUS "OpenMP CXX found: ${OpenMP_CXX_VERSION}")
        target_link_libraries(hyphy3_core INTERFACE OpenMP::OpenMP_CXX)
    endif()
endif()

# Apple Accelerate (AMX / vDSP) hardware BLAS backend for batched 61xP GEMM Inside-Outside
if(HYPHY3_USE_BLAS AND APPLE AND NOT EMSCRIPTEN)
    find_library(ACCELERATE_FRAMEWORK Accelerate)
    if(ACCELERATE_FRAMEWORK)
        message(STATUS "Apple Accelerate framework found: ${ACCELERATE_FRAMEWORK}")
        target_link_libraries(hyphy3_core INTERFACE ${ACCELERATE_FRAMEWORK})
        target_compile_definitions(hyphy3_core INTERFACE EIGEN_USE_BLAS ACCELERATE_NEW_LAPACK)
    endif()
endif()

if(EMSCRIPTEN)
    message(STATUS "Configuring HyPhy 3 WALRUS for WebAssembly (Emscripten SIMD128)")
    set(HYPHY3_BUILD_TESTS OFF CACHE BOOL "Disable tests under Emscripten" FORCE)
    set(HYPHY3_PCH OFF CACHE BOOL "Disable PCH under Emscripten" FORCE)
    target_compile_options(hyphy3_core INTERFACE -msimd128 -fexceptions)
endif()

# HTML results viewer (viz/fel-viewer), embedded into the binaries at build time so hyphy3 can
# write self-contained reports with no Node, Python or companion files (cmake/EmbedViewer.cmake)
set(HYPHY3_VIEWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}/viz/fel-viewer)
set(HYPHY3_OHMIC_VIEWER_DIR ${CMAKE_CURRENT_SOURCE_DIR}/viz/ohmic-viewer)
set(HYPHY3_GENERATED_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated)
set(HYPHY3_VIEWER_HEADER ${HYPHY3_GENERATED_DIR}/hyphy/report/viewer_assets.hpp)
set(HYPHY3_VIEWER_CPP ${HYPHY3_GENERATED_DIR}/viewer_assets.cpp)
set(HYPHY3_VIEWER_STAMP ${HYPHY3_GENERATED_DIR}/viewer_assets.stamp)
file(GLOB_RECURSE HYPHY3_VIEWER_SOURCES CONFIGURE_DEPENDS
    ${HYPHY3_VIEWER_DIR}/src/*.js
    ${HYPHY3_VIEWER_DIR}/src/*.css
    ${HYPHY3_OHMIC_VIEWER_DIR}/src/*.js
    ${HYPHY3_OHMIC_VIEWER_DIR}/src/*.css
)
add_custom_command(
    OUTPUT ${HYPHY3_VIEWER_STAMP}
    BYPRODUCTS ${HYPHY3_VIEWER_HEADER} ${HYPHY3_VIEWER_CPP}
    COMMAND ${CMAKE_COMMAND}
        -DVIEWER_DIR=${HYPHY3_VIEWER_DIR}
        -DOHMIC_VIEWER_DIR=${HYPHY3_OHMIC_VIEWER_DIR}
        -DOUTPUT=${HYPHY3_VIEWER_HEADER}
        -DOUTPUT_CPP=${HYPHY3_VIEWER_CPP}
        -DSTAMP=${HYPHY3_VIEWER_STAMP}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedViewer.cmake
    DEPENDS ${HYPHY3_VIEWER_SOURCES} ${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedViewer.cmake
    COMMENT "Embedding HTML results viewer"
    VERBATIM
)
set_source_files_properties(${HYPHY3_VIEWER_CPP} PROPERTIES GENERATED TRUE SKIP_PRECOMPILE_HEADERS ON)
add_custom_target(hyphy3_viewer_assets DEPENDS ${HYPHY3_VIEWER_STAMP})

add_library(hyphy3_report INTERFACE)
target_include_directories(hyphy3_report INTERFACE ${HYPHY3_GENERATED_DIR})
target_link_libraries(hyphy3_report INTERFACE hyphy3_core)
add_dependencies(hyphy3_report hyphy3_viewer_assets)

# Also expose generated viewer_assets.hpp on hyphy3_core so any target including
# hyphy/core/cli_common.hpp -> hyphy/report/html_report.hpp finds it cleanly.
target_include_directories(hyphy3_core INTERFACE ${HYPHY3_GENERATED_DIR})
add_dependencies(hyphy3_core hyphy3_viewer_assets)

# Shared precompiled headers (non-PIC for CLI/libs, PIC for hyphy3_emitters).
if(HYPHY3_PCH)
    add_library(hyphy3_pch STATIC src/pch.cpp)
    target_link_libraries(hyphy3_pch PUBLIC hyphy3_core)
    target_precompile_headers(hyphy3_pch PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/pch.hpp>")

    add_library(hyphy3_pch_pic STATIC src/pch.cpp)
    target_link_libraries(hyphy3_pch_pic PUBLIC hyphy3_core)
    set_target_properties(hyphy3_pch_pic PROPERTIES POSITION_INDEPENDENT_CODE ON)
    target_precompile_headers(hyphy3_pch_pic PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/pch.hpp>")
endif()

# Out-of-line JSON emitters (src/analyses/*.cpp), out-of-line hierarchical .hdb SQLite adapter,
# and out-of-line embedded viewer assets.
add_library(hyphy3_emitters STATIC
    src/core/hierarchical_hdb.cpp
    src/analyses/absrel.cpp
    src/analyses/busted.cpp
    src/analyses/contrast_fel.cpp
    src/analyses/directional_fel.cpp
    src/analyses/fel.cpp
    src/analyses/forecast.cpp
    src/analyses/fubar.cpp
    src/analyses/gard.cpp
    src/analyses/meme.cpp
    src/analyses/mss.cpp
    src/analyses/ohmic.cpp
    src/analyses/prime.cpp
    src/analyses/relax.cpp
    src/analyses/slac.cpp
    src/analyses/toggle.cpp
    src/analyses/tree_engine.cpp
    ${HYPHY3_VIEWER_CPP}
)
target_link_libraries(hyphy3_emitters PUBLIC hyphy3_core)
add_dependencies(hyphy3_emitters hyphy3_viewer_assets)
# The nanobind module links this static lib into a MODULE: it needs PIC.
set_target_properties(hyphy3_emitters PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(HYPHY3_PCH)
    target_precompile_headers(hyphy3_emitters REUSE_FROM hyphy3_pch_pic)
endif()

# Native Tier-2 SQLite (.hdb) archive reader, strictly isolated inside hyphy3_emitters
# so hyphy3_core and src/pch.hpp remain 100% SQLite-free.
set(HYPHY3_ENABLE_SQLITE "AUTO" CACHE STRING "Enable native .hdb SQLite support (AUTO|ON|OFF)")
set_property(CACHE HYPHY3_ENABLE_SQLITE PROPERTY STRINGS AUTO ON OFF)
if(EMSCRIPTEN)
    set(HYPHY3_ENABLE_SQLITE "OFF" CACHE STRING "Disabled under Emscripten" FORCE)
endif()
if(NOT EMSCRIPTEN AND NOT "${HYPHY3_ENABLE_SQLITE}" STREQUAL "OFF")
    if("${HYPHY3_ENABLE_SQLITE}" STREQUAL "AUTO" AND DEFINED SKBUILD)
        message(STATUS "Wheel build (SKBUILD): keeping .hdb SQLite disabled by default (.hnex active)")
    else()
        find_package(SQLite3 QUIET)
        if(SQLite3_FOUND)
            message(STATUS "SQLite3 found (${SQLite3_VERSION}): enabling native .hdb hierarchical archives")
            if(TARGET SQLite3::SQLite3)
                target_link_libraries(hyphy3_emitters PRIVATE SQLite3::SQLite3)
            else()
                target_link_libraries(hyphy3_emitters PRIVATE SQLite::SQLite3)
            endif()
            target_compile_definitions(hyphy3_emitters PUBLIC HYPHY3_HAS_SQLITE=1)
        elseif("${HYPHY3_ENABLE_SQLITE}" STREQUAL "ON")
            message(FATAL_ERROR "HYPHY3_ENABLE_SQLITE=ON requested, but SQLite3 development files were not found.")
        else()
            message(STATUS "SQLite3 not found: .hdb support disabled (.hnex remains active)")
        endif()
    endif()
endif()

# Shared ExpCM & per-site optimizer objects compiled once across CLI + tests.
add_library(hyphy3_expcm_opt STATIC
    src/analyses/expcm_optimizer.cpp
    src/analyses/persite_optimizer.cpp
)
target_link_libraries(hyphy3_expcm_opt PUBLIC hyphy3_core hyphy3_emitters)
if(HYPHY3_PCH)
    target_precompile_headers(hyphy3_expcm_opt REUSE_FROM hyphy3_pch)
endif()

# Test targets (HYPHY3_SOURCE_DIR is scoped strictly to test targets so production
# libraries and binaries share identical compile flags and ccache entries across configs).
if(HYPHY3_BUILD_TESTS)
    enable_testing()
    if(HYPHY3_PCH)
        add_library(hyphy3_test_pch STATIC src/pch.cpp)
        target_link_libraries(hyphy3_test_pch PUBLIC hyphy3_core)
        target_compile_definitions(hyphy3_test_pch PUBLIC HYPHY3_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
        target_precompile_headers(hyphy3_test_pch PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/pch.hpp>")
    endif()

    set(_hyphy3_test_targets)

    add_executable(hyphy_test tests/test_core.cpp)
    list(APPEND _hyphy3_test_targets hyphy_test)
    add_test(NAME CoreTests COMMAND hyphy_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_fel_test tests/test_fel.cpp)
    list(APPEND _hyphy3_test_targets hyphy_fel_test)
    add_test(NAME FELTests COMMAND hyphy_fel_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_fel_cd2_parity_test tests/test_fel_cd2_parity.cpp)
    list(APPEND _hyphy3_test_targets hyphy_fel_cd2_parity_test)
    add_test(NAME CD2ParityTest COMMAND hyphy_fel_cd2_parity_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_fel_multi_dataset_test tests/test_fel_multi_dataset.cpp)
    list(APPEND _hyphy3_test_targets hyphy_fel_multi_dataset_test)
    add_test(NAME MultiDatasetParityTest COMMAND hyphy_fel_multi_dataset_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_meme_test tests/test_meme.cpp)
    list(APPEND _hyphy3_test_targets hyphy_meme_test)
    add_test(NAME MEMEParityTest COMMAND hyphy_meme_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_busted_test tests/test_busted.cpp)
    list(APPEND _hyphy3_test_targets hyphy_busted_test)
    add_test(NAME BUSTEDTest COMMAND hyphy_busted_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_busted_mh_test tests/test_busted_mh.cpp)
    list(APPEND _hyphy3_test_targets hyphy_busted_mh_test)
    add_test(NAME BUSTEDMHTest COMMAND hyphy_busted_mh_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_cpp_autograd_test tests/test_cpp_autograd.cpp)
    list(APPEND _hyphy3_test_targets hyphy_cpp_autograd_test)
    add_test(NAME CppAutogradTest COMMAND hyphy_cpp_autograd_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_absrel_test tests/test_absrel.cpp)
    list(APPEND _hyphy3_test_targets hyphy_absrel_test)
    add_test(NAME ABSRELTest COMMAND hyphy_absrel_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_relax_test tests/test_relax.cpp)
    list(APPEND _hyphy3_test_targets hyphy_relax_test)
    add_test(NAME RELAXTest COMMAND hyphy_relax_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_contrast_fel_test tests/test_contrast_fel.cpp)
    list(APPEND _hyphy3_test_targets hyphy_contrast_fel_test)
    add_test(NAME ContrastFELTest COMMAND hyphy_contrast_fel_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_fubar_test tests/test_fubar.cpp)
    list(APPEND _hyphy3_test_targets hyphy_fubar_test)
    add_test(NAME FUBARTest COMMAND hyphy_fubar_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_prime_test tests/test_prime.cpp)
    list(APPEND _hyphy3_test_targets hyphy_prime_test)
    add_test(NAME PRIMETest COMMAND hyphy_prime_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_toggle_test tests/test_toggle.cpp)
    list(APPEND _hyphy3_test_targets hyphy_toggle_test)
    add_test(NAME ToggleTest COMMAND hyphy_toggle_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_forecast_test tests/test_forecast.cpp)
    list(APPEND _hyphy3_test_targets hyphy_forecast_test)
    add_test(NAME ForecastTest COMMAND hyphy_forecast_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_gard_test tests/test_gard.cpp)
    list(APPEND _hyphy3_test_targets hyphy_gard_test)
    add_test(NAME GARDTest COMMAND hyphy_gard_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_slac_test tests/test_slac.cpp)
    list(APPEND _hyphy3_test_targets hyphy_slac_test)
    add_test(NAME SLACTest COMMAND hyphy_slac_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_dfel_test tests/test_dfel.cpp)
    list(APPEND _hyphy3_test_targets hyphy_dfel_test)
    add_test(NAME DirectionalFELTest COMMAND hyphy_dfel_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_mss_test tests/test_mss.cpp)
    list(APPEND _hyphy3_test_targets hyphy_mss_test)
    add_test(NAME MSSTest COMMAND hyphy_mss_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_ohmic_test tests/test_ohmic.cpp)
    list(APPEND _hyphy3_test_targets hyphy_ohmic_test)
    add_test(NAME OhmicTest COMMAND hyphy_ohmic_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_report_test tests/test_report.cpp)
    target_link_libraries(hyphy_report_test PRIVATE hyphy3_report)
    list(APPEND _hyphy3_test_targets hyphy_report_test)
    add_test(NAME ReportTest COMMAND hyphy_report_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_tree_engine_test tests/test_tree_engine.cpp)
    list(APPEND _hyphy3_test_targets hyphy_tree_engine_test)
    add_test(NAME TreeEngineTest COMMAND hyphy_tree_engine_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_joint_align_test tests/test_joint_align.cpp)
    list(APPEND _hyphy3_test_targets hyphy_joint_align_test)
    add_test(NAME JointAlignTest COMMAND hyphy_joint_align_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_characterize_test tests/test_characterize.cpp)
    list(APPEND _hyphy3_test_targets hyphy_characterize_test)
    add_test(NAME CharacterizeTest COMMAND hyphy_characterize_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_hierarchical_test tests/test_hierarchical_alignment.cpp)
    list(APPEND _hyphy3_test_targets hyphy_hierarchical_test)
    add_test(NAME HierarchicalAlignmentTest COMMAND hyphy_hierarchical_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_expcm_test tests/test_expcm.cpp)
    list(APPEND _hyphy3_test_targets hyphy_expcm_test)
    add_test(NAME ExpcmTest COMMAND hyphy_expcm_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_expcm_optimizer_test tests/test_expcm_optimizer.cpp)
    target_link_libraries(hyphy_expcm_optimizer_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_expcm_optimizer_test)
    add_test(NAME ExpcmOptimizerTest COMMAND hyphy_expcm_optimizer_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_gradient_validation_test tests/test_gradient_validation.cpp)
    target_link_libraries(hyphy_gradient_validation_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_gradient_validation_test)
    add_test(NAME GradientValidationTest COMMAND hyphy_gradient_validation_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_optimizer_quick_test tests/test_optimizer_quick.cpp)
    target_link_libraries(hyphy_optimizer_quick_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_optimizer_quick_test)
    add_test(NAME OptimizerQuickTest COMMAND hyphy_optimizer_quick_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_phase4_persite_test tests/test_phase4_persite.cpp)
    list(APPEND _hyphy3_test_targets hyphy_phase4_persite_test)
    add_test(NAME Phase4PersiteTest COMMAND hyphy_phase4_persite_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_phase4_optimizer_test tests/test_phase4_optimizer.cpp)
    target_link_libraries(hyphy_phase4_optimizer_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_phase4_optimizer_test)
    add_test(NAME Phase4OptimizerTest COMMAND hyphy_phase4_optimizer_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_phase4_validation_test tests/test_phase4_validation.cpp)
    target_link_libraries(hyphy_phase4_validation_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_phase4_validation_test)
    add_test(NAME Phase4ValidationTest COMMAND hyphy_phase4_validation_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_esm_selection_test tests/test_esm_selection.cpp)
    list(APPEND _hyphy3_test_targets hyphy_esm_selection_test)
    add_test(NAME ESMSelectionTest COMMAND hyphy_esm_selection_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_hyphaeon_gen_test tests/hyphy_hyphaeon_gen_test.cpp)
    list(APPEND _hyphy3_test_targets hyphy_hyphaeon_gen_test)
    add_test(NAME HyphaeonGenTest COMMAND hyphy_hyphaeon_gen_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave1_code_scan_test tests/test_wave1_and_code_scan.cpp)
    list(APPEND _hyphy3_test_targets hyphy_wave1_code_scan_test)
    add_test(NAME Wave1AndCodeScanTest COMMAND hyphy_wave1_code_scan_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave3_audit_fixes_test tests/test_wave3_audit_fixes.cpp)
    list(APPEND _hyphy3_test_targets hyphy_wave3_audit_fixes_test)
    add_test(NAME Wave3AuditFixesTests COMMAND hyphy_wave3_audit_fixes_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave4_extensions_test tests/test_wave4_extensions.cpp)
    list(APPEND _hyphy3_test_targets hyphy_wave4_extensions_test)
    add_test(NAME Wave4ExtensionsTests COMMAND hyphy_wave4_extensions_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave5a_qc_fixes_test tests/test_wave5a_qc_fixes.cpp)
    target_link_libraries(hyphy_wave5a_qc_fixes_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_wave5a_qc_fixes_test)
    add_test(NAME Wave5AQCFixesTests COMMAND hyphy_wave5a_qc_fixes_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave5b_speedups_test tests/test_wave5b_speedups.cpp)
    target_link_libraries(hyphy_wave5b_speedups_test PRIVATE hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_wave5b_speedups_test)
    add_test(NAME Wave5BSpeedupsTests COMMAND hyphy_wave5b_speedups_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_wave5c_integration_test tests/test_wave5c_integration.cpp)
    target_link_libraries(hyphy_wave5c_integration_test PRIVATE hyphy3_report hyphy3_expcm_opt)
    list(APPEND _hyphy3_test_targets hyphy_wave5c_integration_test)
    add_test(NAME Wave5CIntegrationTests COMMAND hyphy_wave5c_integration_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_adversarial_inputs_test tests/test_adversarial_inputs.cpp)
    list(APPEND _hyphy3_test_targets hyphy_adversarial_inputs_test)
    add_test(NAME AdversarialInputsTest COMMAND hyphy_adversarial_inputs_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    add_executable(hyphy_metamorphic_test tests/test_metamorphic_reductions.cpp)
    list(APPEND _hyphy3_test_targets hyphy_metamorphic_test)
    add_test(NAME MetamorphicReductionsTest COMMAND hyphy_metamorphic_test WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

    foreach(_test_tgt IN LISTS _hyphy3_test_targets)
        target_link_libraries(${_test_tgt} PRIVATE hyphy3_core hyphy3_emitters)
        if(HYPHY3_PCH AND NOT "${_test_tgt}" STREQUAL "hyphy_mss_test")
            target_precompile_headers(${_test_tgt} REUSE_FROM hyphy3_test_pch)
        endif()
        target_compile_definitions(${_test_tgt} PRIVATE HYPHY3_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    endforeach()

    add_test(NAME HTMLReportEndToEndTest
        COMMAND ${CMAKE_COMMAND}
            -DHYPHY3=$<TARGET_FILE:hyphy3>
            -DDATA_DIR=${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/data
            -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/html_report_test
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_html_report.cmake
    )

    # Slow tests (a minute or more each on CI) carry the "deep" label: CI runs them nightly,
    # on manual dispatch and on PRs labelled full-ci; every other run uses `ctest -LE deep`.
    # Label any new test that takes a minute or more. The Python tests (PythonAutogradTest,
    # JSONSchemaTest) only exist when nanobind is installed, which only the deep tier does.
    set_tests_properties(
        MultiDatasetParityTest MEMEParityTest BUSTEDTest BUSTEDMHTest ABSRELTest
        RELAXTest ContrastFELTest PRIMETest MSSTest JointAlignTest
        ToggleTest ForecastTest OhmicTest CharacterizeTest HierarchicalAlignmentTest
        ESMSelectionTest HyphaeonGenTest Wave1AndCodeScanTest Wave3AuditFixesTests Wave4ExtensionsTests
        PROPERTIES LABELS deep
    )

    # Viewer unit tests (node:test, no packages). Node expands the glob itself; a bare
    # directory argument is resolved as a module by Node 22 and fails.
    find_program(NODE_EXECUTABLE node)
    if(NODE_EXECUTABLE)
        add_test(NAME ViewerUnitTests
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/viz/fel-viewer/tests/*.test.mjs)
        add_test(NAME OhmicViewerUnitTests
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/viz/ohmic-viewer/tests/*.test.mjs)
        add_test(NAME WebRemoteFetchTests
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_web_remote_fetch.mjs)
        add_test(NAME CorsRelaySecurityTests
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cors_relay.mjs)
        add_test(NAME WalrusTrack2WasmRegression
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_walrus_track2.mjs)
        set_tests_properties(WalrusTrack2WasmRegression PROPERTIES LABELS deep TIMEOUT 1800)
        add_test(NAME HtmlRenderersTortureTests
            COMMAND ${NODE_EXECUTABLE} --test ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_html_renderers_torture.mjs)
        set_tests_properties(HtmlRenderersTortureTests PROPERTIES
            ENVIRONMENT "HYPHY3_BIN=$<TARGET_FILE:hyphy3>"
        )
    endif()
endif()


# Shared CLI subcommand archive: compiled once and shared across hyphy3 and standalone binaries.
add_library(hyphy3_apps STATIC
    src/core/cli_common.cpp
    src/apps/hyphy_fel.cpp
    src/apps/hyphy_contrast_fel.cpp
    src/apps/hyphy_meme.cpp
    src/apps/hyphy_busted.cpp
    src/apps/hyphy_absrel.cpp
    src/apps/hyphy_relax.cpp
    src/apps/hyphy_fubar.cpp
    src/apps/hyphy_prime.cpp
    src/apps/hyphy_toggle.cpp
    src/apps/hyphy_forecast.cpp
    src/apps/hyphy_gard.cpp
    src/apps/hyphy_slac.cpp
    src/apps/hyphy_dfel.cpp
    src/apps/hyphy_mss.cpp
    src/apps/hyphy_ohmic.cpp
    src/apps/hyphy_tree.cpp
    src/apps/hyphy_joint_align.cpp
    src/apps/hyphy_characterize.cpp
    src/apps/hyphy_expcm.cpp
    src/apps/hyphy_hyphaeon_gen.cpp
    src/apps/hyphy_code_scan.cpp
    src/apps/hyphy_dual_frame.cpp
    src/apps/hyphy_report.cpp
)
target_link_libraries(hyphy3_apps PUBLIC hyphy3_core hyphy3_report hyphy3_emitters hyphy3_expcm_opt)
if(HYPHY3_PCH)
    target_precompile_headers(hyphy3_apps REUSE_FROM hyphy3_pch)
endif()

# Unified HyPhy 3 CLI Driver
add_executable(hyphy3 src/apps/hyphy3.cpp)
target_link_libraries(hyphy3 PRIVATE hyphy3_apps)
if(HYPHY3_PCH)
    target_precompile_headers(hyphy3 REUSE_FROM hyphy3_pch)
endif()

# Standalone CLI Applications & Symlinks
# Canonical <alias>:<entry_fn> registry used identically for standalone
# executables (HYPHY3_STANDALONE_SYMLINKS=OFF), install(TARGETS), installed
# symlinks (HYPHY3_STANDALONE_SYMLINKS=ON), and subcommand parity tests.
set(_hyphy3_subcommands
    walrus:run_characterize
    characterize:run_characterize
    fel:run_fel
    contrast-fel:run_contrast_fel
    meme:run_meme
    busted:run_busted
    busted-ph:run_busted_ph
    absrel:run_absrel
    relax:run_relax
    fubar:run_fubar
    prime:run_prime
    toggle:run_toggle
    forecast:run_forecast
    gard:run_gard
    slac:run_slac
    dfel:run_dfel
    mss:run_mss
    ohmic:run_ohmic
    tree:run_tree
    joint-align:run_joint_align
    expcm:run_expcm
    esm-busted:run_esm_busted
    esm-fel:run_esm_fel
    esm-meme:run_esm_meme
    esm-relax:run_esm_relax
    esm-contrast-fel:run_esm_contrast_fel
    hyphaeon-gen:run_hyphaeon_gen
    code-scan:run_code_scan
    dual-frame:run_dual_frame
    report:run_report
)
set(_hyphy3_subcommand_aliases "")
foreach(_spec IN LISTS _hyphy3_subcommands)
    string(REPLACE ":" ";" _parts "${_spec}")
    list(GET _parts 0 _alias)
    list(APPEND _hyphy3_subcommand_aliases "${_alias}")
endforeach()

set(_hyphy3_cli_targets hyphy3)

# With HYPHY3_STANDALONE_SYMLINKS these targets are not built at all: every
# standalone main() is a thin wrapper forwarding to libhyphy3_apps::run_*()
# (which hyphy3 also exposes through argv[0] dispatch).
if(NOT HYPHY3_STANDALONE_SYMLINKS)
    function(hyphy3_add_standalone _target_name _legacy_alias _entry_fn)
        add_executable(${_target_name} src/apps/standalone_main.cpp)
        target_compile_definitions(${_target_name} PRIVATE HYPHY3_STANDALONE_ENTRY=${_entry_fn})
        target_link_libraries(${_target_name} PRIVATE hyphy3_apps)
        if(_legacy_alias)
            add_executable(${_legacy_alias} ALIAS ${_target_name})
        endif()
    endfunction()

    foreach(_spec IN LISTS _hyphy3_subcommands)
        string(REPLACE ":" ";" _parts "${_spec}")
        list(GET _parts 0 _alias)
        list(GET _parts 1 _entry_fn)
        hyphy3_add_standalone(hyphy3-${_alias} hyphy-${_alias} ${_entry_fn})
        list(APPEND _hyphy3_cli_targets hyphy3-${_alias})
    endforeach()
endif()

include(GNUInstallDirs)
# Wheel builds (scikit-build-core) install only the nanobind module via the
# _hyphy3 rule below; the CLI driver + alias symlinks are packaged separately
# (e.g. the conda `hyphy3` package).
if(NOT DEFINED SKBUILD)
    install(TARGETS ${_hyphy3_cli_targets}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
    if(HYPHY3_STANDALONE_SYMLINKS)
        # Same names the standalone executables would have installed. Created
        # relative so the links keep working if the install tree is relocated
        # (conda prefix relocation, moved DESTDIR staging, etc.). Declared after
        # install(TARGETS) so the driver and bindir already exist; install()
        # commands run in declaration order.
        foreach(_alias IN LISTS _hyphy3_subcommand_aliases)
            install(CODE "
                file(MAKE_DIRECTORY
                    \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR}\")
                execute_process(COMMAND \"${CMAKE_COMMAND}\" -E create_symlink
                    hyphy3
                    \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR}/hyphy3-${_alias}\")
            ")
        endforeach()
    endif()
endif()

if(HYPHY3_BUILD_TESTS)
    string(REPLACE ";" "," _hyphy3_subcommand_aliases_csv "${_hyphy3_subcommand_aliases}")
    add_test(NAME StandaloneSubcommandParityTest
        COMMAND ${CMAKE_COMMAND}
            -DHYPHY3=$<TARGET_FILE:hyphy3>
            -DBIN_DIR=$<TARGET_FILE_DIR:hyphy3>
            -DEXE_EXT=${CMAKE_EXECUTABLE_SUFFIX}
            -DSTANDALONE_SYMLINKS=${HYPHY3_STANDALONE_SYMLINKS}
            -DSUBCOMMAND_ALIASES=${_hyphy3_subcommand_aliases_csv}
            -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/subcommand_parity_test
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_standalone_subcommands.cmake
    )
endif()

# WebAssembly (Emscripten) One-Button WALRUS Engine Target
if(EMSCRIPTEN)
    add_executable(hyphy3_wasm src/apps/hyphy_wasm.cpp)
    target_link_libraries(hyphy3_wasm PRIVATE hyphy3_core hyphy3_emitters)
    set_target_properties(hyphy3_wasm PROPERTIES
        OUTPUT_NAME "hyphy3_walrus"
        SUFFIX ".js"
        LINK_FLAGS "-O3 -msimd128 -fexceptions -sMODULARIZE=1 -sEXPORT_NAME=createWalrusModule -sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=67108864 -sMAXIMUM_MEMORY=2147483648 -sSTACK_SIZE=8388608 -sENVIRONMENT=web,worker,node -sFILESYSTEM=1 -sEXPORTED_FUNCTIONS=['_walrus_stage0_run','_walrus_stage1_run','_walrus_stage2_run','_walrus_stage3_run','_walrus_ping_run','_walrus_get_last_json','_walrus_get_last_html','_walrus_get_last_error','_walrus_render_html_from_json','_malloc','_free'] -sEXPORTED_RUNTIME_METHODS=['ccall','cwrap','UTF8ToString','stringToNewUTF8','FS']"
    )
else()
    add_custom_target(wasm
        COMMAND /bin/bash "${CMAKE_SOURCE_DIR}/scripts/build_wasm.sh"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        COMMENT "Cross-compiling HyPhy-3 WALRUS engine to WebAssembly (hyphy3_walrus.js + hyphy3_walrus.wasm)"
        USES_TERMINAL
    )
endif()

# Python & nanobind bindings
if(NOT EMSCRIPTEN)
find_package(Python 3.8 COMPONENTS Interpreter Development.Module)
if(Python_FOUND)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_DIR
        RESULT_VARIABLE nanobind_STATUS
    )
    if(nanobind_STATUS EQUAL 0 AND EXISTS "${nanobind_DIR}")
        list(APPEND CMAKE_PREFIX_PATH "${nanobind_DIR}")
        find_package(nanobind CONFIG)
        if(nanobind_FOUND)
            message(STATUS "Building Python bindings with nanobind")
            nanobind_add_module(_hyphy3 NB_STATIC
                src/python/bindings.cpp
            )
            target_link_libraries(_hyphy3 PRIVATE hyphy3_core hyphy3_emitters)
            if(NOT DEFINED SKBUILD)
                set_target_properties(_hyphy3 PROPERTIES
                    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/python"
                )
            endif()
            # Wheel/sdist installs (scikit-build-core): extension lands at the
            # wheel root so `import _hyphy3` works after `pip install .`.
            if(DEFINED SKBUILD)
                install(TARGETS _hyphy3 LIBRARY DESTINATION .)
            else()
                install(TARGETS _hyphy3 LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
            endif()

            if(HYPHY3_BUILD_TESTS)
                add_test(NAME PythonAutogradTest
                    COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/python/tests/test_python_autograd.py"
                    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                )
                set_tests_properties(PythonAutogradTest PROPERTIES
                    LABELS deep
                    ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python;KMP_DUPLICATE_LIB_OK=TRUE"
                )

                add_test(NAME JSONSchemaTest
                    COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_json_schema.py"
                    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                )
                set_tests_properties(JSONSchemaTest PROPERTIES
                    LABELS deep
                    ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python;KMP_DUPLICATE_LIB_OK=TRUE"
                )

                add_test(NAME SemanticInvariantsTest
                    COMMAND "${Python_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_semantic_invariants.py"
                    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                )
                set_tests_properties(SemanticInvariantsTest PROPERTIES
                    LABELS deep
                    ENVIRONMENT "HYPHY3_BIN=$<TARGET_FILE:hyphy3>;PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python;KMP_DUPLICATE_LIB_OK=TRUE"
                )
            endif()
        endif()
    endif()
endif()
endif()
