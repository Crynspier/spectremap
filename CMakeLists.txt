cmake_minimum_required(VERSION 3.16)
project(spectremap C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

add_library(spectremap INTERFACE)
target_include_directories(spectremap INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)

enable_testing()
add_executable(test_spectremap tests/test_spectremap.c)
target_link_libraries(test_spectremap PRIVATE spectremap)
if(UNIX)
  target_link_libraries(test_spectremap PRIVATE m)
endif()
if(MSVC)
  target_compile_options(test_spectremap PRIVATE /W4 /WX)
else()
  target_compile_options(test_spectremap PRIVATE -Wall -Wextra -Werror -O3)
endif()

add_test(NAME spectremap_unit_tests COMMAND test_spectremap WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
