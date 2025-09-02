# EXECUTABLE PROJECT - bench

# === Create Executable ===
add_executable(bench "bench.cpp" "nooptimize.h" "nooptimize.cpp")
add_dependencies(bench hotia)

# === Libraries ===
target_link_libraries(bench PUBLIC hotia)
target_include_directories(bench PUBLIC "../include/")

find_package(PkgConfig)
pkg_check_modules(mpfr REQUIRED IMPORTED_TARGET mpfr)
target_link_libraries(bench PRIVATE PkgConfig::mpfr)

find_package(flttestlib REQUIRED)
target_link_libraries(bench PRIVATE flttestlib::flttestlib)

find_package(ReferenceLambertW)
target_link_libraries(bench PRIVATE ReferenceLambertW::ReferenceLambertW)

# === Feature Enables ===
if (HOTIA_MSVC_STATIC_RUNTIME)
	set_property(TARGET bench PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
set_property(TARGET bench PROPERTY CXX_STANDARD 20)
enable_ipo(bench)
set_arch(bench)
enable_precise_math(bench)