# EXECUTABLE PROJECT - sampletests

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(../../macros.cmake)

# === Create Executable ===
add_executable(sampletests "sampletests.cpp" "ReferenceLambertW.cpp" "ReferenceLambertW.h")

# === Libraries ===
target_link_libraries(sampletests PUBLIC hotia)
target_include_directories(sampletests PUBLIC "../../include/")

target_link_libraries(sampletests PUBLIC "C:/vcpkg/installed/x64-windows-static/lib/gmp.lib")
target_link_libraries(sampletests PUBLIC "C:/vcpkg/installed/x64-windows-static/lib/mpfr.lib")
target_include_directories(sampletests PUBLIC "C:/vcpkg/installed/x64-windows-static/include")

# === Feature Enables ===
if (HOTIA_MSVC_STATIC_RUNTIME)
	set_property(TARGET sampletests PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
set_property(TARGET sampletests PROPERTY CXX_STANDARD 20)
enable_ipo(sampletests)
set_arch(sampletests)