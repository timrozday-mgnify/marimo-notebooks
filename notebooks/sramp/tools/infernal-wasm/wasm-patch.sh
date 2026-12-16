#!/usr/bin/env bash
# Patch Infernal's source tree ($1), its own copies of HMMER and Easel with it, for
# Emscripten: SSE through SIMD128's headers (it has no x86intrin.h), and no cpuid
# (SIMD128 provides SSE to SSE4.1, which is what wasm32 runs).
set -euo pipefail
cd "$1"
H='#include <xmmintrin.h>\n#include <emmintrin.h>\n#include <pmmintrin.h>\n#include <tmmintrin.h>\n#ifdef __SSE4_1__\n#include <smmintrin.h>\n#endif'
# shellcheck disable=SC2046
sed -i "s|#include <x86intrin.h>|$H|" $(grep -rl --include='*.[ch]' --include=configure 'x86intrin.h' .)
perl -0pi -e 's/(cpu_run_id\(uint32_t eax, uint32_t ecx, uint32_t \*abcd\)\n\{\n)#if defined\(_MSC_VER\)/$1#if defined(__EMSCRIPTEN__)\n  abcd[0] = abcd[1] = abcd[2] = abcd[3] = 0xffffffffu; (void) eax; (void) ecx;\n#elif defined(_MSC_VER)/' easel/esl_cpu.c
grep -q __EMSCRIPTEN__ easel/esl_cpu.c
# A negative float cast straight to uint8_t is undefined: x86 wraps it (-5 -> 251), which
# biased_byteify() relies on, and wasm saturates it to 0, losing every positive emission
# score (SSV then passes nothing). Through int, both wrap.
sed -i 's/(uint8_t) sc/(uint8_t) (int) sc/g' hmmer/src/impl_sse/p7_oprofile.c
grep -q '(uint8_t) (int) sc + om->bias_b' hmmer/src/impl_sse/p7_oprofile.c
# hmmer.h's FM-index struct holds __m128i under eslENABLE_SSE, and on x86 the system
# headers bring it in; here nothing does, so hmmer.h includes SSE2's header itself.
perl -0pi -e 's/(#include "esl_stopwatch.h"[^\n]*\n)/$1#if defined(eslENABLE_SSE)\n#include <emmintrin.h>\n#endif\n/' hmmer/src/hmmer.h
grep -q '#include <emmintrin.h>' hmmer/src/hmmer.h
