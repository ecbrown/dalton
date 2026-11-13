include(ExternalProject)

# add_external(<project> [<test command>])
# The sources are taken from ${ExternalProjectSourceDir} if set,
# otherwise from external/<project> (git submodule).
macro(add_external _project)

    if(ExternalProjectSourceDir)
        set(_external_source_dir ${ExternalProjectSourceDir})
    else()
        set(_external_source_dir ${PROJECT_SOURCE_DIR}/external/${_project})
    endif()

    find_program(DALTON_PYTHON_EXECUTABLE NAMES python3 python)
    if(NOT DALTON_PYTHON_EXECUTABLE)
        message(FATAL_ERROR "Python is required to build external libraries")
    endif()
    add_custom_target(
        check_external_timestamp_${_project}
        COMMAND ${DALTON_PYTHON_EXECUTABLE} ${PROJECT_SOURCE_DIR}/cmake/check_external_timestamp.py
                       ${PROJECT_BINARY_DIR}/external/${_project}-stamp/${_project}-configure
                       ${PROJECT_BINARY_DIR}/external/${_project}-stamp
                       ${_external_source_dir}
    )

    set(_testing_command "${ARGV1}")

    if("${_testing_command}" STREQUAL "")
       ExternalProject_Add(${_project}
           DOWNLOAD_COMMAND echo
           DOWNLOAD_DIR ${PROJECT_SOURCE_DIR}
           SOURCE_DIR ${_external_source_dir}
           BINARY_DIR ${PROJECT_BINARY_DIR}/external/${_project}-build
           STAMP_DIR ${PROJECT_BINARY_DIR}/external/${_project}-stamp
           TMP_DIR ${PROJECT_BINARY_DIR}/external/${_project}-tmp
           INSTALL_DIR ${PROJECT_BINARY_DIR}/external
           CMAKE_ARGS ${ExternalProjectCMakeArgs}
           BUILD_BYPRODUCTS ${ExternalProjectBuildByproducts}
           )
    else()
       # For unfathomable reasons, CMake expects the TEST_COMMAND to be ;-separated list...
       separate_arguments(_testing_command)
       ExternalProject_Add(${_project}
           DOWNLOAD_COMMAND echo
           DOWNLOAD_DIR ${PROJECT_SOURCE_DIR}
           SOURCE_DIR ${_external_source_dir}
           BINARY_DIR ${PROJECT_BINARY_DIR}/external/${_project}-build
           STAMP_DIR ${PROJECT_BINARY_DIR}/external/${_project}-stamp
           TMP_DIR ${PROJECT_BINARY_DIR}/external/${_project}-tmp
           INSTALL_DIR ${PROJECT_BINARY_DIR}/external
           CMAKE_ARGS ${ExternalProjectCMakeArgs}
           BUILD_BYPRODUCTS ${ExternalProjectBuildByproducts}
	   TEST_BEFORE_INSTALL 1
	   TEST_COMMAND "${_testing_command}"
	   LOG_TEST 1
           )
    endif()

    link_directories(${PROJECT_BINARY_DIR}/external/lib)
    link_directories(${PROJECT_BINARY_DIR}/external/${_project}-build/external/lib)

    add_dependencies(${_project} check_external_timestamp_${_project})

endmacro()
