add_library(interpolate STATIC
    ../spl_three_to_five.f90
    acc_spline_build_order5.f90
    batch_interpolate_types.f90
    batch_interpolate_1d.f90
    batch_interpolate_2d.f90
    batch_interpolate_3d.f90
    batch_interpolate.f90
    cgls_dense.f90
    periodic_grid.f90
    interpolate.f90)

if(LIBNEO_BUILD_TESTING)
    target_compile_definitions(interpolate PRIVATE LIBNEO_ENABLE_SPLINE_ORACLE=1)
endif()

# Apply OpenACC to interpolate library only (avoids nvfortran bugs in other modules)
# Link options must be INTERFACE so executables linking this library get -acc flag
if(ENABLE_OPENACC AND CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    # Memory model: "managed" keeps allocatable derived-type components such as
    # BatchSplineData%coeff coherent host<->device. Without it nvfortran does not
    # transfer the deep coeff array on "update self", so the host copy stays zero.
    # Must match the value used by consuming executables (e.g. SIMPLE).
    set(LIBNEO_OPENACC_MEM "managed" CACHE STRING
        "OpenACC memory model: managed|unified|separate")
    set(LIBNEO_OPENACC_GPU_ARCH "ccnative" CACHE STRING
        "NVHPC OpenACC GPU architecture (for example ccnative or cc75)")
    # NVHPC 23.x accepts only the legacy -gpu=managed spelling.  Newer
    # compilers require the explicit mem: prefix; unlike the legacy spelling,
    # it is not accepted together with another -gpu memory-model option.
    if(CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "24.0" AND
       LIBNEO_OPENACC_MEM STREQUAL "managed")
        set(_libneo_openacc_mem_option "managed")
    else()
        set(_libneo_openacc_mem_option "mem:${LIBNEO_OPENACC_MEM}")
    endif()
    target_compile_options(interpolate PRIVATE -acc
        -gpu=${LIBNEO_OPENACC_GPU_ARCH},${_libneo_openacc_mem_option})
    target_link_options(interpolate INTERFACE -acc
        -gpu=${LIBNEO_OPENACC_GPU_ARCH},${_libneo_openacc_mem_option})
endif()

# Without it the compiler skips the OpenMP directives here and in vmec_support and
# boozer, which inherit it: loops run serially and threadprivate data is shared.
if(ENABLE_OPENMP)
    target_link_libraries(interpolate PUBLIC OpenMP::OpenMP_Fortran)
endif()

set_property(TARGET interpolate PROPERTY
    INTERFACE_INCLUDE_DIRECTORIES ${CMAKE_Fortran_MODULE_DIRECTORY})
# The specialised kernels repeat the general kernels' operations in the same
# order and must give the same bits (SIMPLE's golden records). Flang contracts
# multiply-adds differently per kernel, so contraction is off there.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
    target_compile_options(interpolate PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-ffp-contract=off>)
endif()
add_library(LIBNEO::interpolate ALIAS interpolate)
