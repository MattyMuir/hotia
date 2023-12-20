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

# === Projects ===
project("hotia")
add_subdirectory("src")

project("example")
add_subdirectory("examples")