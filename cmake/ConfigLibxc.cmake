if(NOT ENABLE_LIBXC)
    return()
endif()

if(ENABLE_BUNDLED_LIBXC)
    if(CMAKE_VERSION VERSION_LESS 3.21)
        message(FATAL_ERROR "Building bundled libxc 7.1.2 requires CMake 3.21 or newer")
    endif()
    if(NOT "${LIBXC_MAX_DERIVATIVE_ORDER}" MATCHES "^[234]$")
        message(FATAL_ERROR "LIBXC_MAX_DERIVATIVE_ORDER must be 2, 3, or 4")
    endif()
    if(NOT EXISTS "${PROJECT_SOURCE_DIR}/external/libxc/CMakeLists.txt")
        message(FATAL_ERROR
            "The libxc submodule is missing. Run git submodule update --init external/libxc, "
            "or use -DENABLE_BUNDLED_LIBXC=OFF with an installed libxc 7.x library.")
    endif()

    set(_libxc_prefix "${PROJECT_BINARY_DIR}/external/libxc-install")
    set(_libxc_library "${_libxc_prefix}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}xc${CMAKE_STATIC_LIBRARY_SUFFIX}")
    # Save the initial flags before Dalton replaces them in the parent cache.
    # Keep these on reconfigure, so Dalton's fast-math flags do not leak into
    # libxc. They can also be overridden independently for libxc.
    set(LIBXC_C_FLAGS "${CMAKE_C_FLAGS}" CACHE STRING "C flags for bundled libxc")
    mark_as_advanced(LIBXC_C_FLAGS)
    set(_libxc_flags "-DCMAKE_C_FLAGS:STRING=${LIBXC_C_FLAGS}")
    foreach(_libxc_config DEBUG RELEASE RELWITHDEBINFO MINSIZEREL PROFILE)
        set(LIBXC_C_FLAGS_${_libxc_config} "${CMAKE_C_FLAGS_${_libxc_config}}"
            CACHE STRING "${_libxc_config} C flags for bundled libxc")
        mark_as_advanced(LIBXC_C_FLAGS_${_libxc_config})
        list(APPEND _libxc_flags
            "-DCMAKE_C_FLAGS_${_libxc_config}:STRING=${LIBXC_C_FLAGS_${_libxc_config}}")
    endforeach()
    set(ExternalProjectCMakeArgs
        -DCMAKE_INSTALL_PREFIX=${_libxc_prefix}
        -DCMAKE_INSTALL_LIBDIR=lib
        -DCMAKE_INSTALL_INCLUDEDIR=include
        -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        ${_libxc_flags}
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5
        -DBUILD_SHARED_LIBS=OFF
        -DBUILD_TESTING=OFF
        -DENABLE_FORTRAN=OFF
        -DENABLE_PYTHON=OFF
        # Remove deprecated caps left in existing libxc 7.0 build caches;
        # otherwise they override MAXORDER when upgrading to 7.1.2.
        -UDISABLE_VXC
        -UDISABLE_FXC
        -UDISABLE_KXC
        -UDISABLE_LXC
        -DMAXORDER=${LIBXC_MAX_DERIVATIVE_ORDER}
        )
    foreach(_libxc_platform_option CMAKE_C_COMPILER_ARG1 CMAKE_TOOLCHAIN_FILE
            CMAKE_SYSROOT CMAKE_OSX_SYSROOT CMAKE_OSX_ARCHITECTURES CMAKE_OSX_DEPLOYMENT_TARGET)
        if(DEFINED ${_libxc_platform_option})
            list(APPEND ExternalProjectCMakeArgs
                "-D${_libxc_platform_option}:STRING=${${_libxc_platform_option}}")
        endif()
    endforeach()
    set(ExternalProjectBuildByproducts "${_libxc_library}")
    add_external(libxc)
    unset(ExternalProjectBuildByproducts)
    unset(ExternalProjectCMakeArgs)

    # Imported targets require the include directory to exist at generation
    # time. Headers and the archive are populated by libxc's install step.
    file(MAKE_DIRECTORY "${_libxc_prefix}/include")
    add_library(Dalton::Libxc STATIC IMPORTED)
    set_target_properties(Dalton::Libxc PROPERTIES
        IMPORTED_LOCATION "${_libxc_library}"
        INTERFACE_INCLUDE_DIRECTORIES "${_libxc_prefix}/include")
    if(UNIX)
        set_property(TARGET Dalton::Libxc APPEND PROPERTY INTERFACE_LINK_LIBRARIES m)
    endif()
    add_dependencies(Dalton::Libxc libxc)
    set(DALTON_LIBXC_TARGET Dalton::Libxc)
    message(STATUS "Libxc C backend: bundled (maximum derivative order ${LIBXC_MAX_DERIVATIVE_ORDER})")
    return()
endif()

# External installations retain their own derivative capabilities.
set(_libxc_components C)
if(ENABLE_STATIC_LINKING)
    list(APPEND _libxc_components static)
endif()
find_package(Libxc 7 CONFIG QUIET COMPONENTS ${_libxc_components})
if(Libxc_FOUND AND TARGET Libxc::xc)
    set(DALTON_LIBXC_TARGET Libxc::xc)
    message(STATUS "Libxc C backend: ${Libxc_VERSION} (CMake package)")
else()
    find_package(PkgConfig QUIET)
    if(PKG_CONFIG_FOUND)
        pkg_check_modules(DALTON_LIBXC QUIET IMPORTED_TARGET "libxc>=7.0")
    endif()
    if(NOT DALTON_LIBXC_FOUND OR NOT DALTON_LIBXC_VERSION VERSION_LESS 8)
        message(FATAL_ERROR
            "ENABLE_LIBXC=ON requires an installed libxc 7.x C library. "
            "Set Libxc_DIR or CMAKE_PREFIX_PATH for its CMake package, or "
            "PKG_CONFIG_PATH for libxc.pc. Disable with -DENABLE_LIBXC=OFF.")
    endif()
    add_library(Dalton::Libxc INTERFACE IMPORTED)
    if(ENABLE_STATIC_LINKING)
        # The normal pkg-config imported target omits Libs.private. Resolve
        # --static's complete dependency list to archives instead.
        set(_libxc_static_libraries)
        foreach(_lib ${DALTON_LIBXC_STATIC_LIBRARIES})
            unset(_libxc_archive CACHE)
            find_library(_libxc_archive NAMES "lib${_lib}.a"
                HINTS ${DALTON_LIBXC_STATIC_LIBRARY_DIRS})
            if(NOT _libxc_archive)
                message(FATAL_ERROR "Static libxc dependency lib${_lib}.a not found")
            endif()
            list(APPEND _libxc_static_libraries "${_libxc_archive}")
        endforeach()
        unset(_libxc_archive CACHE)
        set_target_properties(Dalton::Libxc PROPERTIES
            INTERFACE_INCLUDE_DIRECTORIES "${DALTON_LIBXC_INCLUDE_DIRS}"
            INTERFACE_COMPILE_OPTIONS "${DALTON_LIBXC_CFLAGS_OTHER}"
            INTERFACE_LINK_LIBRARIES "${_libxc_static_libraries};${DALTON_LIBXC_STATIC_LDFLAGS_OTHER}")
    else()
        set_target_properties(Dalton::Libxc PROPERTIES
            INTERFACE_LINK_LIBRARIES PkgConfig::DALTON_LIBXC)
    endif()
    if(UNIX)
        # Upstream 7.0.0's libxc.pc omits libm, including from Libs.private.
        set_property(TARGET Dalton::Libxc APPEND PROPERTY INTERFACE_LINK_LIBRARIES m)
    endif()
    set(DALTON_LIBXC_TARGET Dalton::Libxc)
    message(STATUS "Libxc C backend: ${DALTON_LIBXC_VERSION} (pkg-config)")
endif()

# Catch wrong headers or incomplete installations before compiling Dalton.
include(CheckCSourceCompiles)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_LIBRARIES ${DALTON_LIBXC_TARGET})
unset(DALTON_LIBXC_C_API_WORKS CACHE)
check_c_source_compiles("
#include <xc.h>
#if XC_MAJOR_VERSION != 7
#error Dalton currently supports libxc 7.x
#endif
int main(void) {
    xc_func_type *p = xc_func_alloc();
    int status = xc_func_init(p, 1, XC_POLARIZED);
    if (!status) xc_func_end(p);
    xc_func_free(p);
    return status;
}" DALTON_LIBXC_C_API_WORKS)
cmake_pop_check_state()
if(NOT DALTON_LIBXC_C_API_WORKS)
    message(FATAL_ERROR "Libxc C API compile/link check failed; an installed libxc 7.x C library is required")
endif()
