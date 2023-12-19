#ifdef __clang__
#define unreachable __builtin_unreachable()
#else
#include <utility>
#define unreachable /*std::unreachable()*/
#endif