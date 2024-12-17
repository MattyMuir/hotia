# EXECUTABLE PROJECT - sampletests

# === Create Executable ===
add_executable(sampletests "sampletests.cpp"  )

# === Libraries ===
target_link_libraries(sampletests PUBLIC hotia)
target_include_directories(sampletests PUBLIC "../../include/")

find_package(PkgConfig)
pkg_check_modules(mpfr REQUIRED IMPORTED_TARGET mpfr)
target_link_libraries(sampletests PRIVATE PkgConfig::mpfr)

find_package(sleef REQUIRED)
target_link_libraries(sampletests PUBLIC sleef::sleef)
target_include_directories(sampletests PRIVATE ${SLEEF_INCLUDE_DIR})

find_package(flttestlib REQUIRED)
target_link_libraries(sampletests PRIVATE flttestlib::flttestlib)

find_package(ReferenceLambertW)
target_link_libraries(sampletests PRIVATE ReferenceLambertW::ReferenceLambertW)

# === Feature Enables ===
if (HOTIA_MSVC_STATIC_RUNTIME)
	set_property(TARGET sampletests PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
set_property(TARGET sampletests PROPERTY CXX_STANDARD 20)
enable_ipo(sampletests)
set_arch(sampletests)