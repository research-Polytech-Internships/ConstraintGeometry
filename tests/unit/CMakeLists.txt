# This file lists all the unit tests for the plugin.

sofa_find_package(Sofa.Testing REQUIRED)
sofa_find_package(Sofa.Component.StateContainer REQUIRED)

set(UNIT_TEST_SOURCES
    FirstConstraintGeometryTest.cpp
    ConstraintNormalTest.cpp
    ConstraintProximityTest.cpp
    ResolutionTest.cpp
    InternalConstraintTest.cpp
    BarrierClearanceTest.cpp
    BarrierContactTest.cpp
    BarrierAllPairsTest.cpp
    BarrierWholeEdgesTest.cpp
    IncrementalPotentialSchemeTest.cpp
    SweptConstraintTest.cpp
    PersistentIdsTest.cpp
)

foreach(test_file ${UNIT_TEST_SOURCES})
    get_filename_component(test_name ${test_file} NAME_WE)

    # Follow the SOFA convention: test executables must end with "_test" so that
    # they are discovered by sofa-framework/ci scripts/unit-tests.sh.
    string(REGEX REPLACE "Test$" "" test_name "${test_name}")
    set(test_target "ConstraintGeometry_${test_name}_test")

    add_executable(${test_target} ${test_file})
    target_link_libraries(${test_target} Sofa.Testing Sofa.Component.StateContainer ConstraintGeometry)
    target_compile_definitions(${test_target} PRIVATE SCENES_DIR="${PROJECT_SOURCE_DIR}/tests/scenes")

    # A test that reaches the components through headers only may use no symbol of the plugin library. With --as-needed
    # (the default on Ubuntu) the linker then drops the dependency.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(${test_target} PRIVATE "LINKER:--no-as-needed")
    endif()

    # sofa-framework/ci runs the unit tests found in <build_dir>/bin.
    set_target_properties(${test_target} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
    )

    add_test(NAME ${test_target} COMMAND ${test_target})
endforeach()
