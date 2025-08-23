# EXECUTABLE PROJECT - powtests

# === Create Executable ===
add_executable(powtests "powtests.cpp")

# === Libraries ===
target_link_libraries(powtests PUBLIC hotia)
target_include_directories(powtests PUBLIC "../../include/")

find_package(flttestlib REQUIRED)
target_link_libraries(powtests PRIVATE flttestlib::flttestlib)

# === Feature Enables ===
if (HOTIA_MSVC_STATIC_RUNTIME)
	set_property(TARGET powtests PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
set_property(TARGET powtests PROPERTY CXX_STANDARD 20)
enable_ipo(powtests)
set_arch(powtests)
enable_precise_math(powtests)