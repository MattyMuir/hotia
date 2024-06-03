# GLOBAL - hotia

# === Includes ===
include(macros.cmake)

# === Configuration ===
cmake_minimum_required(VERSION 3.13)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Enable multi-processor build
enable_mp()

# Options
option(WARNINGS "Enables warnings" OFF)
if (WARNINGS)
	add_compile_options("-Wall")
    add_compile_options("-Wextra")
    add_compile_options("-Wpedantic")
    enable_clangtidy()
endif()

enable_testing()
set(CTEST_OUTPUT_ON_FAILURE ON)

# === Projects ===
project("hotia")
add_subdirectory("src")

add_subdirectory("examples")

# === Tests ===
add_subdirectory("tests")

add_test(NAME PowabSample COMMAND powtests 0)
add_test(NAME PowabSubset COMMAND powtests 1)