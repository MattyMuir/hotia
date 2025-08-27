# GLOBAL - hotia

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(cmake/macros.cmake)

# === Configuration ===
cmake_minimum_required(VERSION 3.21)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Enable multi-processor build
enable_mp()

# Options
set(WARNINGS OFF CACHE BOOL "Enables warnings" )
if (WARNINGS)
	add_compile_options("-Wall")
    add_compile_options("-Wextra")
    add_compile_options("-Wpedantic")
    enable_clangtidy()
endif()

set(HOTIA_NO_ITERATOR_DEBUGGING OFF CACHE BOOL "Disable iterator debugging")
if (HOTIA_NO_ITERATOR_DEBUGGING)
    add_compile_definitions(_HAS_ITERATOR_DEBUGGING=0)
endif()

set(HOTIA_MSVC_STATIC_RUNTIME OFF CACHE BOOL "Use static C runtime library when taregting MSVC ABI")
if (HOTIA_MSVC_STATIC_RUNTIME)
    use_static_msvc_crt()
endif()

# === Projects ===
project("hotia")
add_subdirectory("src")

add_subdirectory("examples")
add_subdirectory("bench")

# === Tests ===
enable_testing()
set(CTEST_OUTPUT_ON_FAILURE ON)

add_subdirectory("tests/PowTests")
add_subdirectory("tests/SampleTests")

add_test(NAME PowabSample COMMAND powtests 0)
add_test(NAME PowabSubset COMMAND powtests 1)

add_test(NAME UnaryMinusSample COMMAND sampletests 0)
add_test(NAME ExpSample COMMAND sampletests 1)
add_test(NAME SqrtSample COMMAND sampletests 2)
add_test(NAME LnSample COMMAND sampletests 3)
add_test(NAME Log2Sample COMMAND sampletests 4)
add_test(NAME Log10Sample COMMAND sampletests 5)
add_test(NAME AbsSample COMMAND sampletests 6)
add_test(NAME GammaSample COMMAND sampletests 7)
add_test(NAME FactorialSample COMMAND sampletests 8)
add_test(NAME ErfSample COMMAND sampletests 9)
add_test(NAME ErfcSample COMMAND sampletests 10)
add_test(NAME FloorSample COMMAND sampletests 11)
add_test(NAME CeilSample COMMAND sampletests 12)
add_test(NAME RoundSample COMMAND sampletests 13)
add_test(NAME TruncSample COMMAND sampletests 14)
add_test(NAME SignSample COMMAND sampletests 15)
add_test(NAME SinSample COMMAND sampletests 16)
add_test(NAME CosSample COMMAND sampletests 17)
add_test(NAME TanSample COMMAND sampletests 18)
add_test(NAME AsinSample COMMAND sampletests 19)
add_test(NAME AcosSample COMMAND sampletests 20)
add_test(NAME AtanSample COMMAND sampletests 21)
add_test(NAME SinhSample COMMAND sampletests 22)
add_test(NAME CoshSample COMMAND sampletests 23)
add_test(NAME TanhSample COMMAND sampletests 24)
add_test(NAME AsinhSample COMMAND sampletests 25)
add_test(NAME AcoshSample COMMAND sampletests 26)
add_test(NAME AtanhSample COMMAND sampletests 27)
add_test(NAME LambertW0Sample COMMAND sampletests 28)
add_test(NAME LambertWM1Sample COMMAND sampletests 29)