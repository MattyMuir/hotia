# LIBRARY PROJECT - hotia

# === Includes ===
cmake_policy(SET CMP0069 NEW)
include(../macros.cmake)

# === Create Library ===
add_library(hotia "Arithmetic/addsub.cpp" "Utility/extract.cpp" "Interval/Interval.cpp" "Arithmetic/mul.cpp"
"Utility/nudge.cpp" "Pairwise/pairwisemul.cpp" "Reduction/reduction.cpp" "Reduction/simdsort.cpp" "Trinary/Trinary.cpp"

"Arithmetic/addsub.h" "Arithmetic/arithmetic.h" "Utility/extract.h" "PackArray/PackArray.h"
"../include/hotia.h" "Interval/Interval.h" "IO/io.h" "Utility/macros.h" "Arithmetic/mul.h" "Utility/nudge.h" "Pairwise/pairwise.h" "Pairwise/pairwisemul.h"
"Random/random.h" "Reduction/reduction.h" "Reduction/simdsort.h" "Trinary/Trinary.h" "Utility/unreachable.h" "IO/Timer.h" "Arithmetic/recip.h" "Arithmetic/recip.cpp" "Arithmetic/div.h" "Arithmetic/div.cpp"   "Random/random.cpp" "Comparison/equal.h" "Comparison/equal.cpp" "Comparison/comparison.h" "Utility/insertextract.h" "Reduction/reduce4.h" "Reduction/reduce4.cpp" "Reduction/PermutePair.h" "Utility/broadcast.h" "Utility/hash.h" "Utility/hash.cpp"  "Interface/singleExtract.cpp" "Comparison/greater.h" "Comparison/greater.cpp" "Special/abs.h" "Special/abs.cpp" "Special/special.h" "Trigonometry/trig.h" "Trigonometry/sin.h" "Trigonometry/sin.cpp" "Utility/constants.h")

# === Link Libraries ===
find_package(sleef REQUIRED)
target_link_libraries(hotia PRIVATE sleef::sleef)
target_include_directories(hotia PRIVATE ${SLEEF_INCLUDE_DIR})

# === Feature Enables ===
set_property(TARGET hotia PROPERTY CXX_STANDARD 20)
enable_ipo(hotia)
set_arch(hotia)