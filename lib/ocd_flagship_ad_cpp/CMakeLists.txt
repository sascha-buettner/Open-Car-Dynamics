cmake_minimum_required(VERSION 3.12)
set(PROJECT_NAME ocd_flagship_ad_cpp)
project(${PROJECT_NAME})

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

find_package(ament_cmake REQUIRED)
find_package(ocd_point_mass_model_cpp REQUIRED)

# Header-only: the flagship vehicle as one ODE templated on the scalar type (double, Dual1, Dual2)
add_library(${PROJECT_NAME} INTERFACE)
target_include_directories(${PROJECT_NAME}
  INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_link_libraries(${PROJECT_NAME} INTERFACE ocd_point_mass_model_cpp::ocd_point_mass_model_cpp)
target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_17)

install(DIRECTORY include/ DESTINATION include)
install(
  TARGETS ${PROJECT_NAME}
  EXPORT export_${PROJECT_NAME}
  DESTINATION lib/${PROJECT_NAME}
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
  RUNTIME DESTINATION bin
  INCLUDES DESTINATION include
)
ament_export_targets(export_${PROJECT_NAME} HAS_LIBRARY_TARGET)
ament_export_dependencies(ocd_point_mass_model_cpp)

# Integrates the model from simulator snapshots and compares with the simulator (snapshot CSV from the
# flagship harness); also checks the derivatives against finite differences
add_executable(flagship_ad_verify test/verify.cpp)
target_link_libraries(flagship_ad_verify ${PROJECT_NAME})
# Rollout sensitivities: forward mode over a whole input-row rollout vs central differences
add_executable(flagship_ad_sensitivities test/sensitivities.cpp)
target_link_libraries(flagship_ad_sensitivities ${PROJECT_NAME})
install(TARGETS flagship_ad_verify flagship_ad_sensitivities RUNTIME DESTINATION lib/${PROJECT_NAME})

ament_package()
