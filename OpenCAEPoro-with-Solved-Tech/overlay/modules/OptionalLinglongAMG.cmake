# Optional external FP64 CUDA SDK; the original FASP dependency remains required.
option(OCP_USE_LINGLONGAMG "Enable LinglongAMG for IMPEC scalar systems" OFF)
set(LINGLONGAMG_DIR "" CACHE PATH "External LinglongAMG SDK root")

if(OCP_USE_LINGLONGAMG)
  if(CMAKE_VERSION VERSION_LESS 3.17)
    message(FATAL_ERROR "LinglongAMG requires CMake >= 3.17 (FindCUDAToolkit)")
  endif()
  find_path(LINGLONGAMG_INCLUDE_DIR linglongamg.h
    HINTS "${LINGLONGAMG_DIR}" "$ENV{LINGLONGAMG_DIR}"
    PATH_SUFFIXES lib include)
  find_library(LINGLONGAMG_LIBRARY NAMES linglongamg
    HINTS "${LINGLONGAMG_DIR}" "$ENV{LINGLONGAMG_DIR}"
    PATH_SUFFIXES lib lib64)
  if(NOT LINGLONGAMG_INCLUDE_DIR OR NOT LINGLONGAMG_LIBRARY)
    message(FATAL_ERROR "Set LINGLONGAMG_DIR to the external LinglongAMG SDK")
  endif()
  find_package(CUDAToolkit 13.1 REQUIRED)
  add_library(LinglongAMG::LinglongAMG SHARED IMPORTED GLOBAL)
  set_target_properties(LinglongAMG::LinglongAMG PROPERTIES
    IMPORTED_LOCATION "${LINGLONGAMG_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${LINGLONGAMG_INCLUDE_DIR}")
  target_compile_definitions(${LIBNAME} PUBLIC OCP_USE_LINGLONGAMG=1)
  target_link_libraries(${LIBNAME} PUBLIC LinglongAMG::LinglongAMG
    CUDA::cudart CUDA::cusparse CUDA::cuda_driver)
  if(TARGET CUDA::nvJitLink)
    target_link_libraries(${LIBNAME} PUBLIC CUDA::nvJitLink)
  endif()
  if(UNIX AND NOT APPLE)
    target_link_options(${LIBNAME} PUBLIC
      "LINKER:-rpath-link,${CUDAToolkit_LIBRARY_DIR}"
      "LINKER:-rpath-link,${CUDAToolkit_LIBRARY_DIR}/stubs")
  endif()
endif()
