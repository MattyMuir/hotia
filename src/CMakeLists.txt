# LIBRARY PROJECT - hotia

# === Includes ===
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# === Create Library ===
add_library(hotia "Arithmetic/addsub.cpp" "Utility/extract.cpp" "Interval/Interval.cpp" "Arithmetic/mul.cpp"
"Utility/nudge.cpp"  "Reduction/reduction.cpp" "Reduction/simdsort.cpp" "Trinary/Trinary.cpp"

"Arithmetic/addsub.h" "Arithmetic/arithmetic.h" "Utility/extract.h"
"../include/hotia.h" "Interval/Interval.h" "IO/io.h" "Utility/macros.h" "Arithmetic/mul.h" "Utility/nudge.h" "Pairwise/pairwise21.h" "Pairwise/pairwise42.h"
"Random/random.h" "Reduction/reduction.h" "Reduction/simdsort.h" "Trinary/Trinary.h" "Utility/unreachable.h" "IO/Timer.h"   "Arithmetic/div.h" "Arithmetic/div.cpp"   "Random/random.cpp" "Comparison/equal.h" "Comparison/equal.cpp" "Comparison/comparison.h"  "Reduction/reduce4.h" "Reduction/reduce4.cpp" "Reduction/PermutePair.h" "Utility/broadcast.h" "Utility/hash.h" "Utility/hash.cpp"  "Interface/singleExtract.cpp" "Comparison/greater.h" "Comparison/greater.cpp" "Special/abs.h" "Special/abs.cpp" "Special/special.h" "Trigonometry/trig.h" "Trigonometry/sin.h" "Trigonometry/sin.cpp" "Utility/constants.h" "Exponential/exponential.h" "Exponential/exp.h" "Exponential/exp.cpp" "Interleave/interleave.h" "Arithmetic/minus.h" "Arithmetic/minus.cpp" "Trigonometry/cos.h" "Trigonometry/cos.cpp" "Trigonometry/trigutil.cpp" "Trigonometry/tan.h" "Trigonometry/tan.cpp" "Trigonometry/sinh.h" "Trigonometry/tanh.h" "Trigonometry/asinh.h" "Trigonometry/sinh.cpp" "Trigonometry/tanh.cpp" "Trigonometry/asinh.cpp" "Trigonometry/atan.h" "Trigonometry/atan.cpp" "Trigonometry/cosh.h" "Trigonometry/cosh.cpp" "Special/sign.h" "Special/sign.cpp" "Testing/ReductionSet.h" "Testing/ReductionSet.cpp" "Testing/naivereduce.h" "Testing/naivereduce.cpp" "Exponential/sqrt.h" "Exponential/sqrt.cpp" "Exponential/log.h" "Exponential/log.cpp"   "Trigonometry/asin.h" "Trigonometry/asin.cpp" "Utility/domain.h" "Utility/domain.cpp" "Trigonometry/acos.h" "Trigonometry/acos.cpp" "Trigonometry/acosh.h" "Trigonometry/acosh.cpp" "Trigonometry/atanh.h" "Trigonometry/atanh.cpp" "Special/floor.h" "Special/floor.cpp" "Special/rounding.h"  "Special/ceil.h" "Special/ceil.cpp" "Special/round.h" "Special/round.cpp" "Special/gamma.h" "Special/gamma.cpp" "Special/gammaturning.h" "Special/factorial.h" "Special/factorial.cpp" "Special/min.h" "Special/min.cpp" "Special/max.h" "Special/max.cpp" "Exponential/logab.h" "Exponential/logab.cpp"    "Interleave/binaryinterleave.h" "Pairwise/pairwiseminmax.h" "Utility/horizontal.h" "Utility/horizontal.cpp" "Comparison/less.h" "Comparison/less.cpp" "Exponential/log2.h" "Exponential/log2.cpp" "Exponential/log10.h" "Exponential/log10.cpp" "Arithmetic/recip.h" "Arithmetic/recip.cpp" "Utility/compress.h" "Utility/compress.cpp" "Utility/PackPair.h" "Exponential/powbase.h" "Exponential/powbase.cpp" "Exponential/powconstants.h" "Exponential/powexp.h" "Exponential/powexp.cpp" "Sleef/hotiasleef.h" "Special/erf.h" "Special/erf.cpp" "Special/trunc.h" "Special/trunc.cpp" "Exponential/powab.h" "Exponential/powab.cpp" "Testing/subset.h" "Testing/subset.cpp" "Exponential/lambertw.h" "Exponential/lambertw.cpp" "Arithmetic/plus.h" "Arithmetic/plus.cpp"        "Random/SampleDistribution.h"     "Double/dbl.h"   "Double/exponentialdbl.cpp"  "Double/arithdbl.cpp" "Double/dbldbl.cpp" "Double/specialdbl.cpp" "Double/lambertwdbl.cpp" "Double/trigdbl.cpp"   "Random/IntSampleDistribution.h" "Special/gcd.h" "Special/gcd.cpp" "Reduction/prereduction.h" "Reduction/prereduction.cpp" "Pairwise/pairwise22.h" "Pairwise/permcontrols.h" "Trigonometry/atan2.h"  "Trigonometry/atan2.cpp" "Special/mod.h" "Special/mod.cpp" "Random/SubsetDistribution.h")

# === Link Libraries ===
find_package(sleef REQUIRED)
target_link_libraries(hotia PUBLIC sleef::sleef)

find_package(MuirLambertW REQUIRED)
target_link_libraries(hotia PUBLIC MuirLambertW::MuirLambertW)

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
enable_precise_math(hotia)

# === Install ===
# Install binaries and headers
install(TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}Config
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} # static library files
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} # includes
)

# Export includes
install(DIRECTORY "../include"
        DESTINATION ${CMAKE_INSTALL_PREFIX})
install(DIRECTORY "../src"
        DESTINATION ${CMAKE_INSTALL_PREFIX}
        FILES_MATCHING
        PATTERN "*.h")

# Configure the main config.cmake file
configure_package_config_file(
    ${CMAKE_SOURCE_DIR}/cmake/${PROJECT_NAME}Config.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)

# Install the export set and configuration files
install(EXPORT ${PROJECT_NAME}Config
    FILE ${PROJECT_NAME}Targets.cmake
    NAMESPACE ${PROJECT_NAME}::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)

install(
    FILES
        ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}
)