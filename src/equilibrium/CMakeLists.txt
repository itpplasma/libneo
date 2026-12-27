add_library(equilibrium STATIC
    equilibrium_base.f90
    equilibrium_bspline.f90
    equilibrium_mesh.f90
    equilibrium_vmec.f90
    equilibrium_desc.f90
    equilibrium_gvec.f90
    equilibrium_consistency.f90
    equilibrium_lambda.f90
    equilibrium_files.f90
)

find_package(LAPACK REQUIRED)
target_link_libraries(equilibrium PUBLIC
    nctools
    interpolate
    fortio::fortio
    LAPACK::LAPACK
)

set_property(TARGET equilibrium PROPERTY
    INTERFACE_INCLUDE_DIRECTORIES ${CMAKE_Fortran_MODULE_DIRECTORY})
add_library(LIBNEO::equilibrium ALIAS equilibrium)

# Deferred-length messages need reallocation on assignment, which libneo disables
# globally with -fno-realloc-lhs.
target_compile_options(equilibrium PRIVATE
    $<$<Fortran_COMPILER_ID:GNU>:-frealloc-lhs>)
