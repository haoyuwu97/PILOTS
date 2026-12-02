cmake_minimum_required(VERSION 3.16)
project(PILOTS VERSION 0.2.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CTest)

set(CMAKE_CXX_EXTENSIONS OFF)
option(PILOTS_ENABLE_OPENMP "Enable OpenMP parallelism" ON)

# Static libraries normally discard translation units with only static factory
# registrations. Give each module a reference from the registry implementation.
file(GLOB measure_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/measures/*.cpp")
list(REMOVE_ITEM measure_sources "${CMAKE_CURRENT_SOURCE_DIR}/src/measures/template_measure.cpp")
set(module_sources "")
set(module_declarations "")
set(module_references "")
foreach(source IN LISTS measure_sources)
  get_filename_component(module_filename "${source}" NAME)
  get_filename_component(module_stem "${source}" NAME_WE)
  string(MAKE_C_IDENTIFIER "link_${module_stem}" anchor)
  string(APPEND module_declarations "void ${anchor}();\n")
  string(APPEND module_references "  detail::${anchor}();\n")
  set(wrapper "${CMAKE_CURRENT_BINARY_DIR}/modules/${module_stem}_module.cpp")
  configure_file(cmake/MeasureModule.cpp.in "${wrapper}" @ONLY)
  list(APPEND module_sources "${wrapper}")
endforeach()
configure_file(cmake/MeasureRegistry.cpp.in modules/MeasureRegistry.cpp @ONLY)

add_library(pilots_core
  src/LammpsDumpReader.cpp
  src/PilotsFramesReader.cpp
  src/TrajectoryReader.cpp
  src/Runner.cpp
  "${CMAKE_CURRENT_BINARY_DIR}/modules/MeasureRegistry.cpp"
  ${module_sources}
)
set_target_properties(pilots_core PROPERTIES EXPORT_NAME core WINDOWS_EXPORT_ALL_SYMBOLS ON)
add_library(PILOTS::core ALIAS pilots_core)
target_compile_features(pilots_core PUBLIC cxx_std_20)
target_include_directories(pilots_core
  PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
  PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/measures"
)
target_compile_definitions(pilots_core PUBLIC PILOTS_VERSION_STR="${PROJECT_VERSION}-dev1")

set(PILOTS_WITH_OPENMP OFF)
if(PILOTS_ENABLE_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    set(PILOTS_WITH_OPENMP ON)
    target_link_libraries(pilots_core PUBLIC OpenMP::OpenMP_CXX)
  else()
    message(STATUS "OpenMP not found; building without OpenMP")
  endif()
endif()
target_compile_definitions(pilots_core PUBLIC PILOTS_HAS_OPENMP=$<BOOL:${PILOTS_WITH_OPENMP}>)

add_executable(pilots src/main.cpp)
add_executable(PILOTS::pilots ALIAS pilots)
target_link_libraries(pilots PRIVATE pilots_core)

if(BUILD_SHARED_LIBS AND UNIX)
  file(RELATIVE_PATH lib_from_bin "${CMAKE_INSTALL_FULL_BINDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
  if(APPLE)
    set(origin "@loader_path")
  else()
    set(origin "$ORIGIN")
  endif()
  set_target_properties(pilots PROPERTIES INSTALL_RPATH "${origin}/${lib_from_bin}")
endif()

set(package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/PILOTS")
install(TARGETS pilots_core pilots EXPORT PILOTSTargets
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
)
install(DIRECTORY include/pilots DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/PILOTS")
install(EXPORT PILOTSTargets NAMESPACE PILOTS:: DESTINATION "${package_dir}")
configure_package_config_file(cmake/PILOTSConfig.cmake.in PILOTSConfig.cmake
  INSTALL_DESTINATION "${package_dir}")
write_basic_package_version_file(PILOTSConfigVersion.cmake
  VERSION "${PROJECT_VERSION}" COMPATIBILITY SameMinorVersion)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/PILOTSConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/PILOTSConfigVersion.cmake"
  DESTINATION "${package_dir}")

if(BUILD_TESTING)
  # Smoke configs write relative to their own directory. Keep their outputs
  # away from the source tree and its committed historical results fixture.
  set(fixture_dir "${CMAKE_CURRENT_BINARY_DIR}/fixtures")
  file(GLOB fixture_inputs RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/tests" CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/configs/*.ini" "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/*")
  foreach(input_file IN LISTS fixture_inputs)
    configure_file("tests/${input_file}" "${fixture_dir}/${input_file}" COPYONLY)
  endforeach()

  add_executable(reader_atom_ids tests/reader_atom_ids.cpp)
  target_link_libraries(reader_atom_ids PRIVATE pilots_core)
  add_test(NAME reader_atom_ids COMMAND reader_atom_ids "${CMAKE_CURRENT_BINARY_DIR}")
  add_executable(periodic_geometry tests/periodic_geometry.cpp)
  target_link_libraries(periodic_geometry PRIVATE pilots_core)
  add_test(NAME periodic_geometry COMMAND periodic_geometry "${CMAKE_CURRENT_BINARY_DIR}")
  add_executable(correlator_time_support tests/correlator_time_support.cpp)
  target_link_libraries(correlator_time_support PRIVATE pilots_core)
  add_test(NAME correlator_time_support COMMAND correlator_time_support)
  add_executable(registered_reader tests/installed_consumer/registered_reader.cpp)
  target_link_libraries(registered_reader PRIVATE pilots_core)
  add_test(NAME registered_reader COMMAND registered_reader "${CMAKE_CURRENT_BINARY_DIR}")
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME frames_adapter COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/frames_adapter.py" "$<TARGET_FILE:pilots>")
    add_test(NAME lammps_scaled_positions COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/lammps_scaled_positions.py" "$<TARGET_FILE:pilots>")
    add_test(NAME lammps_metadata COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/lammps_metadata.py" "$<TARGET_FILE:pilots>")
    add_test(NAME expected_frame_count COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/expected_frame_count.py" "$<TARGET_FILE:pilots>")
    add_test(NAME input_fingerprint COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/input_fingerprint.py" "$<TARGET_FILE:pilots>")
    add_test(NAME charge_displacement COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/charge_displacement.py" "$<TARGET_FILE:pilots>")
    add_test(NAME simple_liquid_coordination COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/simple_liquid.py" "$<TARGET_FILE:pilots>")
    add_test(NAME coordination_per_center COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/coordination_per_center.py" "$<TARGET_FILE:pilots>")
    add_test(NAME cylindrical_geometry COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/cylindrical_geometry.py" "$<TARGET_FILE:pilots>")
    add_test(NAME projected_map COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/projected_map.py" "$<TARGET_FILE:pilots>")
    add_test(NAME projected_accessibility COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/projected_accessibility.py" "$<TARGET_FILE:pilots>")
    add_test(NAME insertion_support COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/insertion_support.py" "$<TARGET_FILE:pilots>")
    add_test(NAME nonconducting_polymer_msd COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/nonconducting_polymer.py" "$<TARGET_FILE:pilots>")
    add_test(NAME trajectory_time_support COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/trajectory_time_support.py" "$<TARGET_FILE:pilots>")
    add_test(NAME checkpoint_resume COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/checkpoint_resume.py" "$<TARGET_FILE:pilots>")
  endif()

  add_test(
    NAME msd_config_smoke
    COMMAND pilots --config "${fixture_dir}/configs/msd.ini"
  )

  add_test(
    NAME slab_fragment_dielectric_smoke
    COMMAND pilots --config "${fixture_dir}/configs/slab_fragment_dielectric.ini"
  )

  add_test(
    NAME slab_bg_dielectric_smoke
    COMMAND pilots --config "${fixture_dir}/configs/slab_bg_dielectric.ini"
  )

  add_test(
    NAME slab_bg_dielectric_partial_cover_optin_smoke
    COMMAND pilots --config "${fixture_dir}/configs/slab_bg_dielectric_partial_cover_allowed.ini"
  )

  add_test(
    NAME slab_bg_dielectric_partial_cover_rejected
    COMMAND pilots --config "${fixture_dir}/configs/slab_bg_dielectric_partial_cover.ini"
  )
  set_tests_properties(slab_bg_dielectric_partial_cover_rejected PROPERTIES
    WILL_FAIL TRUE
  )
endif()
