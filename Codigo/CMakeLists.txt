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
)
target_include_directories(traj_opt_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(traj_opt_core
    PUBLIC
        project_options
)

add_executable(gtoc_opt
    src/main.cpp
)
target_link_libraries(gtoc_opt
    PRIVATE
        traj_opt_core
        project_options
)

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
endif()
