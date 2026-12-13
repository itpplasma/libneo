# CMake gives every language on Apple the -F framework search flag, which the
# flang driver rejects, so FindBLAS fails on Accelerate.framework.
if(APPLE AND CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
    set(CMAKE_Fortran_FRAMEWORK_SEARCH_FLAG "")
endif()
