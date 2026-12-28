set(DALTON_LIBS)
if(ENABLE_VPOTDAMP)
    add_definitions(-DENABLE_VPOTDAMP)
    add_subdirectory(DALTON/1e_cpp ${CMAKE_BINARY_DIR}/vpotdamp)
    set(DALTON_LIBS
        vpotdamp
        ${LIBS}
        )
endif()

if(ENABLE_CHEMSHELL)
    set(DALTON_FIXED_FORTRAN_SOURCES
        ${DALTON_FIXED_FORTRAN_SOURCES}
        ${CMAKE_SOURCE_DIR}/DALTON/main/dalton.F
        )
endif()

add_library(
    dalton
    ${DALTON_C_SOURCES}
    ${DALTON_FREE_FORTRAN_SOURCES}
    ${DALTON_FIXED_FORTRAN_SOURCES}
    ${CMAKE_BINARY_DIR}/binary_info.F90
    )

if(ENABLE_PCMSOLVER)
  add_dependencies(dalton pcmsolver)
  get_target_property(_incdirs dalton INCLUDE_DIRECTORIES)
  set(_incdirs ${_incdirs} ${PROJECT_BINARY_DIR}/external/pcmsolver/src/pcmsolver-build/modules)
  set_target_properties(dalton PROPERTIES INCLUDE_DIRECTORIES "${_incdirs}")
  set(DALTON_LIBS
    ${PCMSOLVER_LIBS}
    ${DALTON_LIBS}
    )
endif()

add_dependencies(dalton generate_binary_info)

if(ENABLE_MPI AND TARGET MPI::MPI_C AND TARGET MPI::MPI_Fortran)
    # FindMPI's modern imported targets carry both C and Fortran MPI linkage.
    # This is needed for lifecycle tests and library consumers as well.
    target_link_libraries(dalton MPI::MPI_C MPI::MPI_Fortran)
endif()

if(ENABLE_LIBXC)
    # Plain-signature linkage is transitive, including for ChemShell, and
    # compatible with the existing target_link_libraries call in LibsPElib.
    target_link_libraries(dalton ${DALTON_LIBXC_TARGET})
    target_compile_definitions(dalton PRIVATE ENABLE_LIBXC)
endif()

if(ENABLE_AIM_DIRECT)
    find_package(Threads REQUIRED)
    target_link_libraries(dalton Threads::Threads m)
    # The libraries found for AIM in an LP64 build; an ILP64 build takes Dalton's own (EXTERNAL_LIBS) only.
    if(NOT ENABLE_64BIT_INTEGERS)
        target_link_libraries(dalton ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
    endif()
    if(HDF5_FOUND)
        if(TARGET HDF5::HDF5)
            target_link_libraries(dalton HDF5::HDF5)
        elseif(HDF5_C_LIBRARIES)
            target_link_libraries(dalton ${HDF5_C_LIBRARIES})
        elseif(HDF5_LIBRARIES)
            target_link_libraries(dalton ${HDF5_LIBRARIES})
        endif()
    endif()
endif()

if(ENABLE_GEN1INT)
    add_subdirectory(DALTON/gen1int ${CMAKE_BINARY_DIR}/gen1int)
    add_dependencies(dalton gen1int_interface)
    set(DALTON_LIBS
        gen1int_interface
        ${PROJECT_BINARY_DIR}/external/lib/libgen1int.a
        ${DALTON_LIBS}
        )
endif()

include(LibsPElib)

# qfitlib is now included directly in Dalton /14.Feb.2025, hjaaj
# include(LibsQFITlib)

if(NOT ENABLE_CHEMSHELL)
    add_executable(
        dalton.x
        ${CMAKE_SOURCE_DIR}/DALTON/main/dalton.F
        )

    set_property(TARGET dalton.x PROPERTY LINKER_LANGUAGE Fortran)

    target_link_libraries(
        dalton.x
        dalton
        ${DALTON_LIBS}
        ${EXTERNAL_LIBS}
        )
endif()

add_subdirectory(DALTON/tools ${CMAKE_BINARY_DIR}/tools)
