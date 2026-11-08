# Windows wheel build with static MKL and compiler runtimes, and shared OpenMP.
set(CMAKE_SYSTEM_NAME Windows)
file(TO_CMAKE_PATH "$ENV{CONDA_PREFIX}" _ifx_prefix)
set(_ifx_library "${_ifx_prefix}/Library")
set(CMAKE_Fortran_COMPILER "${_ifx_library}/bin/ifx.exe")
set(CMAKE_Fortran_PREPROCESS ON)
set(CMAKE_Fortran_FLAGS "/fpp /libs:static")
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
set(CMAKE_PREFIX_PATH "${_ifx_library}")
add_link_options("/LIBPATH:${_ifx_library}/lib")
# The static Fortran runtime uses console support routines from ifconsol.lib.
set(ARPACK_ALLOW_IFCONSOL ON CACHE BOOL "Allow Intel Fortran's default ifconsol.lib on Windows")

set(MKL_LINK static CACHE STRING "MKL linkage")
set(MKL_INTERFACE lp64 CACHE STRING "MKL integer interface")
set(MKL_THREADING intel_thread CACHE STRING "MKL threading layer")

# libiomp5md.lib is the import library for the OpenMP runtime DLL.
set(_ifx_mkl_libs "")
foreach(_name IN ITEMS mkl_intel_lp64 mkl_intel_thread mkl_core libiomp5md)
  set(_lib "${_ifx_library}/lib/${_name}.lib")
  if(NOT EXISTS "${_lib}")
    message(FATAL_ERROR "Missing required Windows link library: ${_lib}")
  endif()
  list(APPEND _ifx_mkl_libs "${_lib}")
endforeach()

set(BLAS_LIBRARIES "${_ifx_mkl_libs}" CACHE STRING "BLAS libraries")
set(LAPACK_LIBRARIES "${_ifx_mkl_libs}" CACHE STRING "LAPACK libraries")
set(BLAS_FOUND TRUE CACHE BOOL "BLAS available")
set(LAPACK_FOUND TRUE CACHE BOOL "LAPACK available")
