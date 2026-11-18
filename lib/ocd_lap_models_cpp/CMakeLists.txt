cmake_minimum_required(VERSION 3.12)
set(PROJECT_NAME ocd_lap_models_cpp)
project(${PROJECT_NAME})

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

find_package(ament_cmake REQUIRED)
find_package(ocd_point_mass_model_cpp REQUIRED)

# Header-only: lap-time vehicle models (single / double track, MF6.2 forces) templated on the scalar type
add_library(${PROJECT_NAME} INTERFACE)

target_include_directories(${PROJECT_NAME}
  INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_link_libraries(${PROJECT_NAME} INTERFACE ocd_point_mass_model_cpp::ocd_point_mass_model_cpp)
target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_17)

install(
  DIRECTORY include/
  DESTINATION include
)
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

# MF6.2 forces against MF52::evaluate (FITTYP 62) and their exact derivatives
option(OCD_BUILD_MODEL_PROBES "Build optional synthetic model probes" OFF)
if(OCD_BUILD_MODEL_PROBES)
  # the installed tire package does not export its dependencies
  find_package(Eigen3 REQUIRED)
  find_package(tum_helpers_cpp REQUIRED)
  find_package(param_management_cpp REQUIRED)
  find_package(ocd_tire_model_base_cpp REQUIRED)
  find_package(ocd_tire_models_cpp REQUIRED)
  enable_testing()
  add_executable(lap_models_mf62_test test/mf62.cpp)
  target_link_libraries(lap_models_mf62_test ${PROJECT_NAME} ocd_tire_models_cpp::ocd_tire_models_cpp)
  add_test(NAME lap_models_mf62_test COMMAND lap_models_mf62_test)
endif()

ament_package()
