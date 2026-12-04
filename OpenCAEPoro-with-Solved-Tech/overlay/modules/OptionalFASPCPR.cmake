# ##############################################################################
# For FASPCPR
# ##############################################################################

option(USE_FASPCPR "Use FASPCPR" OFF)
option(OCP_FASP_LINGLONGAMG_BRIDGE "Allow FASP CPR to use a LinglongAMG pressure V-cycle" OFF)

if(USE_FASPCPR)

  # set the path to find specific modules
  set(FASPCPR_DIR "${FASPCPR_DIR}")

  find_package(FASPCPR)
  if(FASPCPR_FOUND)
    if(OCP_FASP_LINGLONGAMG_BRIDGE)
      find_package(CUDAToolkit REQUIRED)
      find_path(LINGLONGAMG_INCLUDE_DIR linglongamg.h HINTS "${LINGLONGAMG_DIR}" PATH_SUFFIXES include lib REQUIRED)
      set(_bridge "${PROJECT_SOURCE_DIR}/plugins/fasp_pressure")
      add_library(faspcpr STATIC "${_bridge}/SolBSR_Res.c" "${_bridge}/PreBSR.c"
        "${_bridge}/PreDecouple.c" "${_bridge}/AuxGetblkBSR.c" "${_bridge}/LinglongPressure.cpp")
      target_include_directories(faspcpr PRIVATE "${FASP_INCLUDE_DIRS}" "${LINGLONGAMG_INCLUDE_DIR}")
      target_link_libraries(faspcpr PUBLIC CUDA::cudart ${CMAKE_DL_LIBS})
    else()
    add_library(faspcpr STATIC IMPORTED GLOBAL)
    set_property(
      TARGET faspcpr
      APPEND
      PROPERTY IMPORTED_LOCATION ${FASPCPR_LIBRARIES})
    endif()
    set_property(
      TARGET faspcpr
      APPEND
      PROPERTY INTERFACE_COMPILE_DEFINITIONS "WITH_FASPCPR=1")
    set_property(
      TARGET faspcpr
      APPEND
      PROPERTY INTERFACE_INCLUDE_DIRECTORIES ${FASPCPR_INCLUDE_DIRS})
    if(OCP_FASP_LINGLONGAMG_BRIDGE)
      target_include_directories(faspcpr PRIVATE "${FASPCPR_INCLUDE_DIRS}")
    endif()
    target_link_libraries(${LIBNAME} PUBLIC faspcpr)
  else(FASPCPR_FOUND)
    message(
      WARNING
        "WARNING: FASPCPR was requested but not found! Continue without it."
    )
  endif(FASPCPR_FOUND)

endif(USE_FASPCPR)
