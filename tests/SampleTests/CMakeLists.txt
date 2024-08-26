# EXECUTABLE PROJECT - sampletests

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(../../macros.cmake)

# === Create Executable ===
add_executable(sampletests "sampletests.cpp")

# === Libraries ===
target_link_libraries(sampletests PUBLIC hotia)
target_include_directories(sampletests PUBLIC "../../include/")

# === Feature Enables ===
set_property(TARGET sampletests PROPERTY CXX_STANDARD 20)
enable_ipo(sampletests)
set_arch(sampletests)