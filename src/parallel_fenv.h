#pragma once

#ifdef _OPENMP
#include <cfenv>

// Copy the caller's floating-point environment to each worker.
struct HDELWorkerFloatingEnvironment {
  std::fenv_t portable;
#if defined(_WIN32) && defined(__GNUC__) && defined(__x86_64__)
  unsigned short x87;
  unsigned int mxcsr;
#endif

  bool capture() {
#if defined(_WIN32) && (!defined(__GNUC__) || !defined(__x86_64__))
    return false;
#else
    if (std::fegetenv(&portable) != 0) return false;
#if defined(_WIN32) && defined(__GNUC__) && defined(__x86_64__)
    __asm__ __volatile__ ("fnstcw %0" : "=m"(x87));
    __asm__ __volatile__ ("stmxcsr %0" : "=m"(mxcsr));
    // Leave externally enabled floating-point traps on the caller.
    if ((x87 & 0x003fu) != 0x003fu || (mxcsr & 0x1f80u) != 0x1f80u) return false;
#endif
    return true;
#endif
  }

  bool install() const {
    const bool restored = std::fesetenv(&portable) == 0;
#if defined(_WIN32) && defined(__GNUC__) && defined(__x86_64__)
    // On MinGW, also copy x87 precision control for libm.
    __asm__ __volatile__ ("fldcw %0" : : "m"(x87) : "memory");
    __asm__ __volatile__ ("ldmxcsr %0" : : "m"(mxcsr) : "memory");
#endif
    return restored;
  }
};
#endif
