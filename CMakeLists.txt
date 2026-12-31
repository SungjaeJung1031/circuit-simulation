cmake_minimum_required(VERSION 3.20)
project(circuit_simulation LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O2")

function(add_program name source)
  add_executable(${name} ${source})
  target_compile_features(${name} PRIVATE cxx_std_20)
  set_target_properties(${name} PROPERTIES CXX_EXTENSIONS OFF)
  target_include_directories(${name} PRIVATE include tests)
  target_compile_options(${name} PRIVATE -Wall -Wextra -Wpedantic -Wshadow -Wconversion)
endfunction()

add_program(flatten apps/flatten.cpp)
add_program(parse_speed apps/parse_speed.cpp)
add_program(netlist_test tests/netlist_test.cpp)

enable_testing()
add_test(NAME netlist COMMAND netlist_test)
