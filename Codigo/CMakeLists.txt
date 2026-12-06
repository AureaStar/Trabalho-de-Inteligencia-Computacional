cmake_minimum_required(VERSION 3.16)

project(gtoc_traj_opt VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(project_options INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(project_options INTERFACE
        -Wall
        -Wextra
        $<$<CONFIG:Release>:-O3>
    )
endif()

add_library(traj_opt_core STATIC
    src/project_info.cpp
    src/astro/kepler.cpp
    src/astro/lambert.cpp
    src/astro/conic_flyby.cpp
    src/problem/catalog.cpp
    src/problem/mission_instance.cpp
    src/problem/evaluator.cpp
    src/ga/repair.cpp
    src/ga/operators.cpp
    src/ga/local_search.cpp
    src/ga/genetic_algorithm.cpp
    src/experiment/runner.cpp
    src/experiment/stats.cpp
    src/experiment/exporter.cpp
)
target_include_directories(traj_opt_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(traj_opt_core
    PUBLIC
        project_options
)

find_package(OpenMP QUIET COMPONENTS CXX)
if(OpenMP_CXX_FOUND)
    target_link_libraries(traj_opt_core PRIVATE OpenMP::OpenMP_CXX)
endif()

add_executable(gtoc_opt
    src/main.cpp
)
target_link_libraries(gtoc_opt
    PRIVATE
        traj_opt_core
        project_options
)

target_compile_definitions(gtoc_opt PRIVATE GTOC_CODE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

include(CTest)
if(BUILD_TESTING)
    add_executable(test_build_smoke
        tests/test_build_smoke.cpp
    )
    target_link_libraries(test_build_smoke
        PRIVATE
            traj_opt_core
            project_options
    )
    add_test(NAME test_build_smoke COMMAND test_build_smoke)

    add_executable(test_astro_and_catalogs
        tests/test_astro_and_catalogs.cpp
    )
    target_link_libraries(test_astro_and_catalogs
        PRIVATE
            traj_opt_core
            project_options
    )
    target_compile_definitions(test_astro_and_catalogs
        PRIVATE
            GTOC_WORKSPACE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
    )
    add_test(NAME test_astro_and_catalogs COMMAND test_astro_and_catalogs)

    add_executable(test_sanity_physics
        tests/test_sanity_physics.cpp
    )
    target_link_libraries(test_sanity_physics
        PRIVATE
            traj_opt_core
            project_options
    )
    target_compile_definitions(test_sanity_physics
        PRIVATE
            GTOC_WORKSPACE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
    )
    add_test(NAME test_sanity_physics COMMAND test_sanity_physics)

    foreach(test_name IN ITEMS test_repair_operators test_incremental_cache test_budget_determinism)
        add_executable(${test_name} tests/${test_name}.cpp)
        target_link_libraries(${test_name} PRIVATE traj_opt_core project_options)
        add_test(NAME ${test_name} COMMAND ${test_name})
    endforeach()
    target_compile_definitions(test_incremental_cache
        PRIVATE GTOC_WORKSPACE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
    )
    target_compile_definitions(test_budget_determinism
        PRIVATE GTOC_WORKSPACE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
    )
endif()
