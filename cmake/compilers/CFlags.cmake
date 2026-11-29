if(CMAKE_C_COMPILER_ID MATCHES GNU)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -std=c99 -DRESTRICT=restrict -DFUNDERSCORE=1 -DHAVE_NO_LSEEK64 -Wall")
    set(CMAKE_C_FLAGS_DEBUG   "-Og -g3")
    set(CMAKE_C_FLAGS_RELEASE "-g1 -O3 -ffast-math -funroll-loops -ftree-vectorize -Wno-unused")
    set(CMAKE_C_FLAGS_PROFILE "${CMAKE_C_FLAGS_RELEASE} -g -pg")
    if (ENABLE_CODE_COVERAGE)
        set (CMAKE_C_FLAGS
            "${CMAKE_C_FLAGS} -fprofile-arcs -ftest-coverage")
        set (CMAKE_C_LINK_FLAGS "-fprofile-arcs -ftest-coverage")
    endif()
    if(ENABLE_STATIC_LINKING)
        set(CMAKE_C_FLAGS
            "${CMAKE_C_FLAGS} -static -fpic"
            )
    endif()
endif()

if(CMAKE_C_COMPILER_ID MATCHES Intel)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -g -DRESTRICT=restrict")
    set(CMAKE_C_FLAGS_DEBUG   "-O0")
    set(CMAKE_C_FLAGS_RELEASE "-g1 -O3")
    set(CMAKE_C_FLAGS_PROFILE "${CMAKE_C_FLAGS_RELEASE} -g -pg")
    set(CMAKE_C_LINK_FLAGS "${CMAKE_C_LINK_FLAGS} -shared-intel")

    if(DEFINED MKL_FLAG)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${MKL_FLAG}")
    endif()
endif()

if(CMAKE_C_COMPILER_ID MATCHES NVHPC)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Mpreprocess")
    set(CMAKE_C_FLAGS_DEBUG   "-g -O0 -c9x")
    set(CMAKE_C_FLAGS_RELEASE "-O3 -fast -Munroll -Mvect=idiom -c9x -DRESTRICT=restrict")
    set(CMAKE_C_FLAGS_PROFILE "${CMAKE_C_FLAGS_RELEASE} -g -pg")
endif()

if(CMAKE_C_COMPILER_ID MATCHES XL)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS}")
    set(CMAKE_C_FLAGS_DEBUG   "-DVAR_DEBUG ")
    set(CMAKE_C_FLAGS_RELEASE " ")
    set(CMAKE_C_FLAGS_PROFILE " ")
endif()

if(CMAKE_C_COMPILER_ID MATCHES Cray)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DVAR_CRAY -eZ")
    set(CMAKE_C_FLAGS_DEBUG   "-g -O0")
    set(CMAKE_C_FLAGS_RELEASE " ")
    set(CMAKE_C_FLAGS_PROFILE "-g")
endif()

if(ENABLE_NATIVE_ARCH)
    # optimize for the CPU of the build machine (also instruction set extensions
    # such as AVX-512); the executable may not run on other (older) CPUs
    if(CMAKE_C_COMPILER_ID MATCHES GNU OR CMAKE_C_COMPILER_ID MATCHES Clang)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
    elseif(CMAKE_C_COMPILER_ID MATCHES Intel)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -xHost")
    elseif(CMAKE_C_COMPILER_ID MATCHES NVHPC)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -tp=native")
    else()
        message(WARNING "ENABLE_NATIVE_ARCH: no native-architecture flag known for C compiler ${CMAKE_C_COMPILER_ID}")
    endif()
elseif(CMAKE_C_COMPILER_ID MATCHES NVHPC AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64")
    # NVHPC compiles for the CPU of the build machine by default (-tp=host);
    # x86-64-v3 (AVX2, e.g. Intel Haswell and newer) is portable to all
    # recent x86-64 CPUs (and the minimum for nvfortran 25.3)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -tp=x86-64-v3")
endif()

if(DEFINED EXTRA_C_FLAGS)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${EXTRA_C_FLAGS}")
endif()

save_compiler_flags(C)
