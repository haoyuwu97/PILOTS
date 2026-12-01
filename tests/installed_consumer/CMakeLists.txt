cmake_minimum_required(VERSION 3.16)
project(pilots_consumer LANGUAGES CXX)

find_package(PILOTS 0.2 CONFIG REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE PILOTS::core)
add_executable(external_reader registered_reader.cpp)
target_link_libraries(external_reader PRIVATE PILOTS::core)
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/external-reader-$<CONFIG>.txt"
     CONTENT "$<TARGET_FILE:external_reader>\n")

# Expose the actual paths picked by the consuming build, including with
# multiconfig generators. The relocation test checks their provenance.
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/paths-$<CONFIG>.txt"
    CONTENT "${PILOTS_CONFIG}\n$<TARGET_FILE:PILOTS::pilots>\n$<TARGET_FILE:PILOTS::core>\n$<TARGET_FILE:consumer>\n$<TARGET_PROPERTY:PILOTS::core,INTERFACE_INCLUDE_DIRECTORIES>\n")
