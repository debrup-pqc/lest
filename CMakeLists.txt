# CMake build, mainly for Windows (MSVC) and IDEs; the Makefile is the primary build on Unix.
#
#   cmake -B build-cmake -DCMAKE_BUILD_TYPE=Release
#   cmake --build build-cmake --config Release
#   ctest --test-dir build-cmake -C Release
cmake_minimum_required(VERSION 3.16)
project(lest VERSION 0.4.0 LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

file(GLOB LEST_SOURCES CONFIGURE_DEPENDS src/*.c)
list(REMOVE_ITEM LEST_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/src/main.c)

add_library(lestcore STATIC ${LEST_SOURCES})
target_include_directories(lestcore PUBLIC include PRIVATE src)

# Results must follow IEEE double arithmetic to track the reference: no fast-math, no
# contraction into fused multiply-adds.
if(MSVC)
  # C4244/C4267 (int64_t to double, size_t narrowing) are intended throughout
  target_compile_options(lestcore PUBLIC /fp:precise /W3 /wd4244 /wd4267)
  target_compile_definitions(lestcore PUBLIC _USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS)
else()
  target_compile_options(lestcore PUBLIC -Wall -Wextra -Wpedantic -ffp-contract=off)
  target_compile_definitions(lestcore PUBLIC _POSIX_C_SOURCE=200809L _DARWIN_C_SOURCE)
  find_package(Threads REQUIRED)
  target_link_libraries(lestcore PUBLIC m Threads::Threads)
endif()

add_executable(lest src/main.c)
target_link_libraries(lest PRIVATE lestcore)
install(TARGETS lest RUNTIME DESTINATION bin)

enable_testing()
foreach(t beta_cdf beta_tail chi2 gb sage_sqrt validate)
  add_executable(test_${t} tests/test_${t}.c)
  target_include_directories(test_${t} PRIVATE src)
  target_link_libraries(test_${t} PRIVATE lestcore)
  add_test(NAME ${t} COMMAND test_${t} WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endforeach()
