cmake_minimum_required(VERSION 3.16)
project(ms-r-index
    VERSION 0.1.0
    DESCRIPTION "Multi-String r-Index: Cross-String Homology BWT Run Compression"
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Compiler flags
if(MSVC)
    add_compile_options(/W4 /O2)
else()
    add_compile_options(-Wall -Wextra -O2)
endif()

# Header-only library
add_library(ms_r_index INTERFACE)
target_include_directories(ms_r_index INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# Correctness test executable
add_executable(test_correctness test/test_correctness.cpp)
target_link_libraries(test_correctness PRIVATE ms_r_index)

# Three-goals test executable (eBWT ingestion, exact doc listing, Move LF)
add_executable(test_goals test/test_goals.cpp)
target_link_libraries(test_goals PRIVATE ms_r_index)

# Benchmark executable (end-to-end, synthetic chr20-like data)
add_executable(benchmark bench/benchmark.cpp)
target_link_libraries(benchmark PRIVATE ms_r_index)

# Document-array compressibility measurement (Conjecture support, Sec. Listing)
add_executable(measure_da bench/measure_da.cpp)
target_link_libraries(measure_da PRIVATE ms_r_index)

# Competitor baseline comparison (plain r-index / eBWT r-index head-to-head)
add_executable(compare_baseline bench/compare_baseline.cpp)
target_link_libraries(compare_baseline PRIVATE ms_r_index)

# Enable testing
enable_testing()
add_test(NAME correctness COMMAND test_correctness)
add_test(NAME goals COMMAND test_goals)
