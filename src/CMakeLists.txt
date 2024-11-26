# LIBRARY PROJECT - hotia

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(../macros.cmake)
include(GNUInstallDirs)

# === Create Library ===
add_library(hotia "Arithmetic/addsub.cpp" "Utility/extract.cpp" "Interval/Interval.cpp" "Arithmetic/mul.cpp"
"Utility/nudge.cpp"  "Reduction/reduction.cpp" "Reduction/simdsort.cpp" "Trinary/Trinary.cpp"

"Arithmetic/addsub.h" "Arithmetic/arithmetic.h" "Utility/extract.h"
"../include/hotia.h" "Interval/Interval.h" "IO/io.h" "Utility/macros.h" "Arithmetic/mul.h" "Utility/nudge.h" "Pairwise/pairwise.h" "Pairwise/pairwise4.h"
"Random/random.h" "Reduction/reduction.h" "Reduction/simdsort.h" "Trinary/Trinary.h" "Utility/unreachable.h" "IO/Timer.h"   "Arithmetic/div.h" "Arithmetic/div.cpp"   "Random/random.cpp" "Comparison/equal.h" "Comparison/equal.cpp" "Comparison/comparison.h"  "Reduction/reduce4.h" "Reduction/reduce4.cpp" "Reduction/PermutePair.h" "Utility/broadcast.h" "Utility/hash.h" "Utility/hash.cpp"  "Interface/singleExtract.cpp" "Comparison/greater.h" "Comparison/greater.cpp" "Special/abs.h" "Special/abs.cpp" "Special/special.h" "Trigonometry/trig.h" "Trigonometry/sin.h" "Trigonometry/sin.cpp" "Utility/constants.h" "Exponential/exponential.h" "Exponential/exp.h" "Exponential/exp.cpp" "Interleave/interleave.h" "Arithmetic/minus.h" "Arithmetic/minus.cpp" "Trigonometry/cos.h" "Trigonometry/cos.cpp" "Trigonometry/trigutil.cpp" "Trigonometry/tan.h" "Trigonometry/tan.cpp" "Trigonometry/sinh.h" "Trigonometry/tanh.h" "Trigonometry/asinh.h" "Trigonometry/sinh.cpp" "Trigonometry/tanh.cpp" "Trigonometry/asinh.cpp" "Trigonometry/atan.h" "Trigonometry/atan.cpp" "Trigonometry/cosh.h" "Trigonometry/cosh.cpp" "Special/sign.h" "Special/sign.cpp" "Testing/ReductionSet.h" "Testing/ReductionSet.cpp" "Testing/naivereduce.h" "Testing/naivereduce.cpp" "Exponential/sqrt.h" "Exponential/sqrt.cpp" "Exponential/log.h" "Exponential/log.cpp"   "Trigonometry/asin.h" "Trigonometry/asin.cpp" "Utility/domain.h" "Utility/domain.cpp" "Trigonometry/acos.h" "Trigonometry/acos.cpp" "Trigonometry/acosh.h" "Trigonometry/acosh.cpp" "Trigonometry/atanh.h" "Trigonometry/atanh.cpp" "Special/floor.h" "Special/floor.cpp" "Special/rounding.h"  "Special/ceil.h" "Special/ceil.cpp" "Special/round.h" "Special/round.cpp" "Special/gamma.h" "Special/gamma.cpp" "Special/gammaturning.h" "Special/factorial.h" "Special/factorial.cpp" "Special/min.h" "Special/min.cpp" "Special/max.h" "Special/max.cpp" "Exponential/logab.h" "Exponential/logab.cpp" "Pairwise/pairwise8.h"   "Interleave/binaryinterleave.h" "Pairwise/pairwiseminmax.h" "Utility/horizontal.h" "Utility/horizontal.cpp" "Comparison/less.h" "Comparison/less.cpp" "Exponential/log2.h" "Exponential/log2.cpp" "Exponential/log10.h" "Exponential/log10.cpp" "Arithmetic/recip.h" "Arithmetic/recip.cpp" "Utility/compress.h" "Utility/compress.cpp" "Utility/PackPair.h" "Exponential/powbase.h" "Exponential/powbase.cpp" "Exponential/powconstants.h" "Exponential/powexp.h" "Exponential/powexp.cpp" "Sleef/hotiasleef.h" "Special/erf.h" "Special/erf.cpp" "Special/trunc.h" "Special/trunc.cpp" "Exponential/powab.h" "Exponential/powab.cpp" "Testing/subset.h" "Testing/subset.cpp" "Exponential/lambertw.h" "Exponential/lambertw.cpp" "Arithmetic/plus.h" "Arithmetic/plus.cpp"     "Random/ReciprocalDistribution.h" "Random/ReciprocalDistribution.cpp" "Random/ReciprocalDistributionEx.h" "Random/SampleDistribution.h" "Random/SpecialDistribution.h" "Random/ReciprocalDistributionEx.cpp" "Random/SampleDistribution.cpp" "Random/SpecialDistribution.cpp" "Double/dbl.h"   "Double/exponentialdbl.cpp"  "Double/arithdbl.cpp" "Double/dbldbl.cpp" "Double/specialdbl.cpp" "Double/lambertwdbl.cpp" "Double/trigdbl.cpp")

target_include_directories(${PROJECT_NAME}
    PUBLIC
        $<BUILD_INTERFACE:>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# === Link Libraries ===
find_package(sleef REQUIRED)
target_link_libraries(hotia PUBLIC sleef::sleef)
target_include_directories(hotia PRIVATE ${SLEEF_INCLUDE_DIR})

find_package(MuirLambertW REQUIRED)
target_link_libraries(hotia PUBLIC MuirLambertW::MuirLambertW)
get_target_property(MUIRLAMBERTW_INCLUDE_DIR MuirLambertW::MuirLambertW INTERFACE_INCLUDE_DIRECTORIES)
target_include_directories(hotia PRIVATE "${MUIRLAMBERTW_INCLUDE_DIR}")

# === Feature Enables ===
if (CMAKE_BUILD_TYPE STREQUAL "Debug")
    target_compile_definitions(hotia PRIVATE HOTIA_DEBUG)
endif()
if (HOTIA_MSVC_STATIC_RUNTIME)
    set_property(TARGET hotia PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
target_compile_features(hotia PUBLIC cxx_std_20)
enable_ipo(hotia)
set_arch(hotia)

# === Install ===
# Paths for binaries and headers
install(TARGETS ${PROJECT_NAME}
    EXPORT "${PROJECT_NAME}Config"
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} # lib
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} # lib
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} # include
    PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${PROJECT_NAME} # include/SomeLibrary
)

# Export includes
install(FILES "../include/hotia.h" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY "../src"
        DESTINATION ${CMAKE_INSTALL_PREFIX}
        FILES_MATCHING
        PATTERN "*.h")

# CMake config name, namespace and path
install(
    EXPORT "${PROJECT_NAME}Config"
    FILE "${PROJECT_NAME}Config.cmake"
    NAMESPACE hotia::
    DESTINATION cmake
)