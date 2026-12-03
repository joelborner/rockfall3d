cmake_minimum_required(VERSION 3.21)

option(ROCKFALL3D_WITH_OBSTACLES "Build static obstacle collision support" ON)
if(ROCKFALL3D_WITH_OBSTACLES)
    list(APPEND VCPKG_MANIFEST_FEATURES obstacles)
endif()

project(rockfall3d VERSION 0.1.0 LANGUAGES CXX)

include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(ROCKFALL3D_WITH_GDAL "Build with GDAL-based raster and shapefile support" ON)

find_package(Git QUIET)
set(interface_generated_dir "${CMAKE_CURRENT_BINARY_DIR}/generated")
# Refresh provenance on every build; configure_file only rewrites changed output.
add_custom_target(rockfall3d_interface_metadata
    COMMAND "${CMAKE_COMMAND}"
        "-DROCKFALL3D_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
        "-DROCKFALL3D_GENERATED_DIR=${interface_generated_dir}"
        "-DROCKFALL3D_VERSION=${PROJECT_VERSION}"
        "-DROCKFALL3D_WITH_OBSTACLES=${ROCKFALL3D_WITH_OBSTACLES}"
        "-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/GenerateInterface.cmake"
    BYPRODUCTS "${interface_generated_dir}/interface_description.hpp"
    VERBATIM
)

add_executable(rockfall3d
    rockfall3d/main.cpp
    rockfall3d/rock.cpp
    rockfall3d/terrain.cpp
    rockfall3d/roughness.cpp
    rockfall3d/time_stepper.cpp
    rockfall3d/config_io.hpp
    rockfall3d/contact_wmat.hpp
    rockfall3d/deposition_output.hpp
    rockfall3d/fast_io.hpp
    rockfall3d/jor_solver.hpp
    rockfall3d/math_alias.hpp
    rockfall3d/polygon_utils.hpp
    rockfall3d/raster_output.hpp
    rockfall3d/rock.hpp
    rockfall3d/rotational_integrator.hpp
    rockfall3d/rolling_friction.hpp
    rockfall3d/roughness.hpp
    rockfall3d/sor_solver.hpp
    rockfall3d/terrain.hpp
    rockfall3d/terrain_export.hpp
    rockfall3d/terrain_interactions.hpp
    rockfall3d/terrain_io.hpp
    rockfall3d/time_stepper.hpp
    rockfall3d/trajectory_format.hpp
    rockfall3d/trajectory_recorder.hpp
)
add_dependencies(rockfall3d rockfall3d_interface_metadata)

target_include_directories(rockfall3d
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d
        ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d/external/quickhull/include
        ${interface_generated_dir}
)

find_package(Eigen3 3.4 QUIET NO_MODULE)
if(TARGET Eigen3::Eigen)
    target_link_libraries(rockfall3d PRIVATE Eigen3::Eigen)
else()
    find_path(EIGEN3_INCLUDE_DIR
        NAMES Eigen/Dense
        DOC "Path to the Eigen headers"
    )
    if(NOT EIGEN3_INCLUDE_DIR)
        message(FATAL_ERROR "Eigen3 was not found. Install Eigen or configure EIGEN3_INCLUDE_DIR.")
    endif()

    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}"
    )
    target_link_libraries(rockfall3d PRIVATE Eigen3::Eigen)
endif()

add_library(rockfall3d_obstacles STATIC rockfall3d/obstacle_collision.cpp)
target_include_directories(rockfall3d_obstacles PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d)
target_link_libraries(rockfall3d_obstacles PUBLIC Eigen3::Eigen)
if(ROCKFALL3D_WITH_OBSTACLES)
    find_package(Bullet CONFIG REQUIRED)
    target_compile_definitions(rockfall3d_obstacles PRIVATE ROCKFALL3D_WITH_OBSTACLES BT_USE_DOUBLE_PRECISION)
    target_include_directories(rockfall3d_obstacles SYSTEM PRIVATE ${BULLET_INCLUDE_DIRS})
    target_link_libraries(rockfall3d_obstacles PRIVATE BulletCollision LinearMath)
endif()
target_link_libraries(rockfall3d PRIVATE rockfall3d_obstacles)

if(BUILD_TESTING)
    add_test(NAME interface_description_tests
        COMMAND "${CMAKE_COMMAND}"
            "-DEXECUTABLE=$<TARGET_FILE:rockfall3d>"
            "-DEXPECTED_DESCRIPTION=${interface_generated_dir}/interface-description.json"
            "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/interface command test/$<CONFIG>"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/interface_description_test.cmake"
    )

    add_executable(rotational_integrator_tests
        tests/rotational_integrator_tests.cpp
        rockfall3d/math_alias.hpp
        rockfall3d/rotational_integrator.hpp
    )
    target_include_directories(rotational_integrator_tests
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d
    )
    target_link_libraries(rotational_integrator_tests PRIVATE Eigen3::Eigen)
    add_test(NAME rotational_integrator_tests COMMAND rotational_integrator_tests)

    add_executable(rolling_friction_tests
        tests/rolling_friction_tests.cpp
        rockfall3d/jor_solver.hpp
        rockfall3d/math_alias.hpp
        rockfall3d/rolling_friction.hpp
        rockfall3d/sor_solver.hpp
    )
    target_include_directories(rolling_friction_tests
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d
    )
    target_link_libraries(rolling_friction_tests PRIVATE Eigen3::Eigen)
    add_test(NAME rolling_friction_tests COMMAND rolling_friction_tests)

    add_executable(contact_solver_tests tests/contact_solver_tests.cpp)
    target_include_directories(contact_solver_tests
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d
    )
    target_link_libraries(contact_solver_tests PRIVATE Eigen3::Eigen)
    add_test(NAME contact_solver_tests COMMAND contact_solver_tests)

    add_executable(terrain_interaction_tests
        tests/terrain_interaction_tests.cpp
        rockfall3d/math_alias.hpp
        rockfall3d/terrain_interactions.hpp
    )
    target_include_directories(terrain_interaction_tests
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d
    )
    target_link_libraries(terrain_interaction_tests PRIVATE Eigen3::Eigen)
    add_test(NAME terrain_interaction_tests COMMAND terrain_interaction_tests)

    add_executable(seed_config_tests tests/seed_config_tests.cpp)
    target_include_directories(seed_config_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d)
    target_link_libraries(seed_config_tests PRIVATE Eigen3::Eigen)
    add_test(NAME seed_config_tests COMMAND seed_config_tests
        "${CMAKE_CURRENT_BINARY_DIR}/seed config test/$<CONFIG>")

    add_executable(contact_parameters_tests tests/contact_parameters_tests.cpp)
    target_link_libraries(contact_parameters_tests PRIVATE rockfall3d_obstacles)
    add_test(NAME contact_parameters_tests COMMAND contact_parameters_tests)

    add_executable(obstacle_io_tests tests/obstacle_io_tests.cpp)
    target_link_libraries(obstacle_io_tests PRIVATE rockfall3d_obstacles)
    add_test(NAME obstacle_io_tests COMMAND obstacle_io_tests "${CMAKE_CURRENT_BINARY_DIR}/obstacle io test/$<CONFIG>")

    if(ROCKFALL3D_WITH_OBSTACLES)
        add_executable(obstacle_tests tests/obstacle_tests.cpp rockfall3d/rock.cpp
            rockfall3d/terrain.cpp rockfall3d/roughness.cpp rockfall3d/time_stepper.cpp)
        target_include_directories(obstacle_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/rockfall3d/external/quickhull/include)
        target_link_libraries(obstacle_tests PRIVATE rockfall3d_obstacles)
        add_test(NAME obstacle_tests COMMAND obstacle_tests)
        add_test(NAME obstacle_demo_tests
            COMMAND "${CMAKE_COMMAND}"
                "-DEXECUTABLE=$<TARGET_FILE:rockfall3d>"
                "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/sample_data/obstacle_demo"
                "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/obstacle demo test/$<CONFIG>"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/obstacle_demo_test.cmake")
    endif()
endif()

if(ROCKFALL3D_WITH_GDAL)
    find_package(GDAL REQUIRED)
    foreach(target IN ITEMS rockfall3d seed_config_tests)
        if(TARGET ${target})
            target_compile_definitions(${target} PRIVATE WITH_GDAL)
            if(TARGET GDAL::GDAL)
                target_link_libraries(${target} PRIVATE GDAL::GDAL)
            else()
                target_include_directories(${target} PRIVATE ${GDAL_INCLUDE_DIRS})
                target_link_libraries(${target} PRIVATE ${GDAL_LIBRARIES})
            endif()
        endif()
    endforeach()
endif()

if(MSVC)
    target_compile_options(rockfall3d PRIVATE /W3 /permissive- /EHsc)
else()
    target_compile_options(rockfall3d PRIVATE -Wall -Wextra -Wpedantic)
endif()
