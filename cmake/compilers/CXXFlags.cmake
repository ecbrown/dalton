if(CMAKE_CXX_COMPILER_ID MATCHES GNU)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -Wall -fno-rtti -fno-exceptions")
    set(CMAKE_CXX_FLAGS_DEBUG   "-Og -g3")
    set(CMAKE_CXX_FLAGS_RELEASE "-g1 -O3 -ffast-math -funroll-loops -ftree-vectorize -Wno-unused")
    set(CMAKE_CXX_FLAGS_PROFILE "${CMAKE_CXX_FLAGS_RELEASE} -g -pg")
    if (ENABLE_CODE_COVERAGE)
        set (CMAKE_CXX_FLAGS
            "${CMAKE_CXX_FLAGS} -fprofile-arcs -ftest-coverage")
        set (CMAKE_CXX_LINK_FLAGS "-fprofile-arcs -ftest-coverage")
    endif()
    if(ENABLE_STATIC_LINKING)
        set(CMAKE_CXX_FLAGS
            "${CMAKE_CXX_FLAGS} -static -fpic"
            )
    endif()
endif()

if (CMAKE_CXX_COMPILER_ID MATCHES Intel)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -fno-rtti -fno-exceptions -Wall")
    set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")
    set(CMAKE_CXX_FLAGS_RELEASE "-g1 -O3")
    set(CMAKE_CXX_FLAGS_PROFILE "${CMAKE_CXX_FLAGS_RELEASE} -g -pg")
    set (CMAKE_CXX_LINK_FLAGS "${CMAKE_CXX_LINK_FLAGS} -shared-intel")

    if(DEFINED MKL_FLAG)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${MKL_FLAG}")
    endif()
endif ()

if(CMAKE_CXX_COMPILER_ID MATCHES NVHPC)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Mpreprocess")
    set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -fast -Munroll -Mvect=idiom -DRESTRICT=restrict")
    set(CMAKE_CXX_FLAGS_PROFILE "${CMAKE_CXX_FLAGS_RELEASE} -g -pg")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES XL)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
    set(CMAKE_CXX_FLAGS_DEBUG   "-DVAR_DEBUG ")
    set(CMAKE_CXX_FLAGS_RELEASE " ")
    set(CMAKE_CXX_FLAGS_PROFILE " ")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES Cray)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DVAR_CRAY -eZ")
    set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")
    set(CMAKE_CXX_FLAGS_RELEASE " ")
    set(CMAKE_CXX_FLAGS_PROFILE "-g")
endif()

if(ENABLE_NATIVE_ARCH)
    # optimize for the CPU of the build machine (also instruction set extensions
    # such as AVX-512); the executable may not run on other (older) CPUs
    if(CMAKE_CXX_COMPILER_ID MATCHES GNU OR CMAKE_CXX_COMPILER_ID MATCHES Clang)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES Intel)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -xHost")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES NVHPC)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -tp=native")
    else()
        message(WARNING "ENABLE_NATIVE_ARCH: no native-architecture flag known for CXX compiler ${CMAKE_CXX_COMPILER_ID}")
    endif()
elseif(CMAKE_CXX_COMPILER_ID MATCHES NVHPC AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64")
    # NVHPC compiles for the CPU of the build machine by default (-tp=host);
    # x86-64-v3 (AVX2, e.g. Intel Haswell and newer) is portable to all
    # recent x86-64 CPUs (and the minimum for nvfortran 25.3)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -tp=x86-64-v3")
endif()

if(DEFINED EXTRA_CXX_FLAGS)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${EXTRA_CXX_FLAGS}")
endif()

save_compiler_flags(CXX)
