if(CMAKE_Fortran_COMPILER_ID MATCHES GNU) # this is gfortran
    add_definitions(-DVAR_GFORTRAN)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fcray-pointer -fdec -std=legacy")
    if(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER 10.0.0)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-invalid-boz -fallow-argument-mismatch")
    endif()
    set(CMAKE_Fortran_FLAGS_DEBUG   "-Og -g -fbacktrace -fcray-pointer -Wuninitialized")
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -g1 -fbacktrace -ffast-math -funroll-loops -ftree-vectorize -w")
    set(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE} -g -pg")
    if(ENABLE_STATIC_LINKING)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -static"
            )
    endif()
    if(ENABLE_64BIT_INTEGERS)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -fdefault-integer-8"
            )
    endif()
    if(ENABLE_BOUNDS_CHECK)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -fbounds-check -Waliasing -Wampersand -Wcharacter-truncation -Wline-truncation -Wsurprising -Wunderflow"
            )
    endif()
    if(ENABLE_CODE_COVERAGE)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -fprofile-arcs -ftest-coverage"
            )
    endif()
endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES Intel)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -traceback -fpp -assume byterecl")
    set(CMAKE_Fortran_FLAGS_DEBUG   "-O0 -g")
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -g1 -diag-disable 8290 -diag-disable 8291")
    set(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE} -g -pg")

    if(DEFINED MKL_FLAG)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${MKL_FLAG}")
    endif()

    if(ENABLE_STATIC_LINKING)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -static-libgcc -static-intel"
            )
    endif()
    if(ENABLE_64BIT_INTEGERS)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -i8"
            )
    endif()
    if(ENABLE_BOUNDS_CHECK)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -check all -debug all -ftrapuv"
            )
    endif()
endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES NVHPC)
    if(NOT ${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
        if(${CMAKE_SYSTEM_PROCESSOR} MATCHES "x86_64")
            set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -mcmodel=medium")
        endif()
        if(${CMAKE_SYSTEM_PROCESSOR} MATCHES "aarch64")
            set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -mcmodel=large")
        endif()
    endif()
# Simen: added to include c++ libraries needed for the final linking
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -c++libs")
    set(CMAKE_Fortran_FLAGS_DEBUG   "-g -O0 -Mframe -traceback")
    # -Mnoinline: nvfortran 25.3 internal compiler errors caused by inlining
    # with -O2/-O3 (e.g. cc3_fmat.F, cc_qmmm.F)
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -Mnoinline")
    set(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE} -g -pg")
    if(ENABLE_64BIT_INTEGERS)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -i8 -i8storage"
            )
    endif()
    # nvfortran 25.3 -O2/-O3: loop unrolling miscompiles cc_exgr.F
    # (wrong CC2/CCSD excited state properties in test cc_exgr_prop)
    set_source_files_properties(${PROJECT_SOURCE_DIR}/DALTON/cc/cc_exgr.F
        PROPERTIES COMPILE_FLAGS "-Mnounroll")
endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES XL)
    add_definitions(-DVAR_XLF)
    set(CMAKE_Fortran_FLAGS         "-qzerosize -qextname")
    set(CMAKE_Fortran_FLAGS_DEBUG   "-g")
    set(CMAKE_Fortran_FLAGS_RELEASE "-qstrict -O3")
    set(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE} -g -pg")
    if(ENABLE_64BIT_INTEGERS)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -q64"
            )
    endif()
    set_source_files_properties(${DALTON_FREE_FORTRAN_SOURCES}    PROPERTIES COMPILE_FLAGS "-qfree -qlanglvl=extended -qinit=f90ptr")
    set_source_files_properties(${DALTON_FIXED_FORTRAN_SOURCES}   PROPERTIES COMPILE_FLAGS "-qfixed")
    set_source_files_properties(${DALTON_OWN_BLAS_SOURCES}        PROPERTIES COMPILE_FLAGS "-qfixed")
    set_source_files_properties(${DALTON_OWN_LAPACK_SOURCES}      PROPERTIES COMPILE_FLAGS "-qfixed")
    if(ENABLE_BOUNDS_CHECK)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -C"
            )
    endif()

endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES Cray)
    add_definitions(-DVAR_CRAY)

    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -DVAR_CRAY -eZ")

    set(CMAKE_Fortran_FLAGS_DEBUG   "-O0 -g")
    set(CMAKE_Fortran_FLAGS_RELEASE " ")
    set(CMAKE_Fortran_FLAGS_PROFILE "-g")
    if(ENABLE_64BIT_INTEGERS)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -s integer64"
            )
    endif()
    if(ENABLE_BOUNDS_CHECK)
        set(CMAKE_Fortran_FLAGS
            "${CMAKE_Fortran_FLAGS} -R bps"
            )
    endif()
endif()

if(ENABLE_NATIVE_ARCH)
    # optimize for the CPU of the build machine (also instruction set extensions
    # such as AVX-512); the executable may not run on other (older) CPUs
    if(CMAKE_Fortran_COMPILER_ID MATCHES GNU OR CMAKE_Fortran_COMPILER_ID MATCHES Clang)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -march=native")
    elseif(CMAKE_Fortran_COMPILER_ID MATCHES Intel)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -xHost")
    elseif(CMAKE_Fortran_COMPILER_ID MATCHES NVHPC)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -tp=native")
    else()
        message(WARNING "ENABLE_NATIVE_ARCH: no native-architecture flag known for Fortran compiler ${CMAKE_Fortran_COMPILER_ID}")
    endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES NVHPC AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64")
    # NVHPC compiles for the CPU of the build machine by default (-tp=host);
    # x86-64-v3 (AVX2, e.g. Intel Haswell and newer) is portable to all
    # recent x86-64 CPUs (and the minimum for nvfortran 25.3)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -tp=x86-64-v3")
endif()

if(DEFINED EXTRA_Fortran_FLAGS)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${EXTRA_Fortran_FLAGS}")
endif()

save_compiler_flags(Fortran)
