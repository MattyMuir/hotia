# EXECUTABLE PROJECT - powtests

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(../macros.cmake)

# === Create Executable ===
add_executable(powtests "powtests.cpp" "testutil.h")

# === Libraries ===
target_link_libraries(powtests PUBLIC hotia)
target_include_directories(powtests PUBLIC "../include/")

# === Feature Enables ===
set_property(TARGET powtests PROPERTY CXX_STANDARD 20)
enable_ipo(powtests)
set_arch(powtests)