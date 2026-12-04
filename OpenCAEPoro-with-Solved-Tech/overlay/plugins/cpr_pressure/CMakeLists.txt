find_path(LINGLONGAMG_INCLUDE_DIR linglongamg.h REQUIRED)

add_library(xk_cpr_pressure_provider SHARED PressureCorrection.cu)
set_target_properties(xk_cpr_pressure_provider PROPERTIES
    CUDA_STANDARD 17
    CUDA_STANDARD_REQUIRED ON
    CUDA_VISIBILITY_PRESET hidden)
target_include_directories(xk_cpr_pressure_provider PRIVATE
    "$<TARGET_PROPERTY:XianzhiKrylov::XianzhiKrylov,INTERFACE_INCLUDE_DIRECTORIES>"
    "${LINGLONGAMG_INCLUDE_DIR}")
target_link_libraries(xk_cpr_pressure_provider PRIVATE CUDA::cudart ${CMAKE_DL_LIBS})
install(TARGETS xk_cpr_pressure_provider LIBRARY DESTINATION lib)
