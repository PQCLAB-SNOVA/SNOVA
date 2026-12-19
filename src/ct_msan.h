// SPDX-License-Identifier: MIT

/**
 * Taint tracking support for the MemorySanitizer constant time test, see ct_msan.c.
 *
 * This file is included before all of the source files when building the test. It is not used in any other build.
 *
 * MemorySanitizer (MSan) does not propagate the shadow correctly for some of the operations that SNOVA uses. Without this
 * file secrets would be considered public after such an operation, and leaks would not be detected:
 *
 *  - Inline assembly. MSan reports a secret operand and then marks the result as public.
 *  - Byte shuffles, permutations and GFNI instructions. MSan ors the shadows of the operands, ignoring that the bits move.
 *
 * The replacements below are conservative. A byte that depends on a secret may be marked as completely secret.
 */

#ifndef CT_MSAN_H
#define CT_MSAN_H

#if !defined(__clang__) || !(defined(__x86_64__) || defined(__aarch64__)) || !defined(__linux__)
#error "The MSan constant time test requires clang on x86-64 or AArch64 Linux"
#endif

#include <stddef.h>
#include <stdint.h>

// Address of the MSan shadow of an object on Linux
#if defined(__x86_64__)
#define CT_SHADOW(ptr) ((void *)((uintptr_t)(ptr) ^ 0x500000000000ull))
#else
#define CT_SHADOW(ptr) ((void *)((uintptr_t)(ptr) ^ 0xB00000000000ull))
#endif

// MSan must not instrument code that accesses the shadow
#define CT_NO_MSAN __attribute__((noinline, unused, disable_sanitizer_instrumentation))

/**
 * Replaces __asm__("" : "+r"(x)), see the Makefile. The function is opaque to the compiler, so it hides the value as well.
 * If any bit of x is secret then all bits become secret. This is also needed as MSan only considers the lowest bit of
 * -(secret & 1) to be secret.
 */
void ct_msan_barrier(void *ptr, size_t size);
#define CT_MSAN_BARRIER(x) ct_msan_barrier(&(x), sizeof(x))

#if defined(__AVX2__)
#include <immintrin.h>

#define CT_NONZERO_256(x, w) \
    _mm256_xor_si256(_mm256_cmpeq_epi##w(x, _mm256_setzero_si256()), _mm256_set1_epi8(-1))
#define CT_NONZERO_128(x, w) _mm_xor_si128(_mm_cmpeq_epi##w(x, _mm_setzero_si128()), _mm_set1_epi8(-1))

/**
 * Define a replacement for the intrinsic EXPR of a and b. SHADOW is the shadow of the result, using the shadows sa and sb.
 */
#define CT_WRAP(NAME, TYPE, EXPR, SHADOW)                                            \
    CT_NO_MSAN static void NAME##_impl(TYPE *res, const TYPE *pa, const TYPE *pb) { \
        const TYPE a = *pa;                                                          \
        const TYPE b = *pb;                                                          \
        const TYPE sa = *(const TYPE *)CT_SHADOW(pa);                                \
        const TYPE sb = *(const TYPE *)CT_SHADOW(pb);                                \
        (void)a;                                                                     \
        (void)b;                                                                     \
        *res = EXPR;                                                                 \
        *(TYPE *)CT_SHADOW(res) = SHADOW;                                            \
    }                                                                                \
    __attribute__((unused)) static inline TYPE NAME(TYPE a, TYPE b) {                \
        TYPE res;                                                                    \
        NAME##_impl(&res, &a, &b);                                                   \
        return res;                                                                  \
    }

CT_WRAP(ct_shuffle_256, __m256i, _mm256_shuffle_epi8(a, b), _mm256_or_si256(_mm256_shuffle_epi8(sa, b), CT_NONZERO_256(sb, 8)))
CT_WRAP(ct_shuffle_128, __m128i, _mm_shuffle_epi8(a, b), _mm_or_si128(_mm_shuffle_epi8(sa, b), CT_NONZERO_128(sb, 8)))
CT_WRAP(ct_permutevar_256, __m256i, _mm256_permutevar8x32_epi32(a, b),
        _mm256_or_si256(_mm256_permutevar8x32_epi32(sa, b), CT_NONZERO_256(sb, 32)))
CT_WRAP(ct_add8_256, __m256i, _mm256_add_epi8(a, b), CT_NONZERO_256(_mm256_or_si256(sa, sb), 8))

#define _mm256_shuffle_epi8(a, b) ct_shuffle_256(a, b)
#define _mm_shuffle_epi8(a, b) ct_shuffle_128(a, b)
#define _mm256_permutevar8x32_epi32(a, b) ct_permutevar_256(a, b)
#define _mm256_add_epi8(a, b) ct_add8_256(a, b)

#if defined(__GFNI__)
CT_WRAP(ct_gfmul_256, __m256i, _mm256_gf2p8mul_epi8(a, b), CT_NONZERO_256(_mm256_or_si256(sa, sb), 8))
CT_WRAP(ct_gfmul_128, __m128i, _mm_gf2p8mul_epi8(a, b), CT_NONZERO_128(_mm_or_si128(sa, sb), 8))
// b contains an 8x8 bit matrix for each group of 8 bytes
CT_WRAP(ct_gfaffine_256, __m256i, _mm256_gf2p8affine_epi64_epi8(a, b, 0),
        _mm256_or_si256(CT_NONZERO_256(sa, 8), CT_NONZERO_256(sb, 64)))
CT_WRAP(ct_gfaffine_128, __m128i, _mm_gf2p8affine_epi64_epi8(a, b, 0),
        _mm_or_si128(CT_NONZERO_128(sa, 8), CT_NONZERO_128(sb, 64)))
CT_WRAP(ct_gfaffineinv_256, __m256i, _mm256_gf2p8affineinv_epi64_epi8(a, b, 0),
        _mm256_or_si256(CT_NONZERO_256(sa, 8), CT_NONZERO_256(sb, 64)))

#undef _mm256_gf2p8affineinv_epi64_epi8
#undef _mm256_gf2p8affine_epi64_epi8
#undef _mm_gf2p8affine_epi64_epi8
#define _mm256_gf2p8mul_epi8(a, b) ct_gfmul_256(a, b)
#define _mm_gf2p8mul_epi8(a, b) ct_gfmul_128(a, b)
// The constant is public, and does not affect the shadow
#define _mm256_gf2p8affine_epi64_epi8(a, b, c) _mm256_xor_si256(ct_gfaffine_256(a, b), _mm256_set1_epi8((char)(c)))
#define _mm_gf2p8affine_epi64_epi8(a, b, c) _mm_xor_si128(ct_gfaffine_128(a, b), _mm_set1_epi8((char)(c)))
#define _mm256_gf2p8affineinv_epi64_epi8(a, b, c) \
    _mm256_xor_si256(ct_gfaffineinv_256(a, b), _mm256_set1_epi8((char)(c)))
#endif

#endif

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>

#define CT_NEON_NONZERO8(x) vtstq_u8(x, x)
#define CT_NEON_NONZERO32(x) vtstq_u32(x, x)

/**
 * Define a replacement for the intrinsic EXPR of a (of type TYPE) and b (of type BTYPE). SHADOW is the shadow of the result,
 * using the shadows sa and sb. MSan does not handle all of these intrinsics, and older clang versions report every secret
 * operand of an intrinsic that MSan does not know.
 */
#define CT_WRAP_NEON(NAME, TYPE, BTYPE, EXPR, SHADOW)                                  \
    CT_NO_MSAN static void NAME##_impl(TYPE *res, const TYPE *pa, const BTYPE *pb) { \
        const TYPE a = *pa;                                                            \
        const BTYPE b = *pb;                                                           \
        const TYPE sa = *(const TYPE *)CT_SHADOW(pa);                                  \
        const BTYPE sb = *(const BTYPE *)CT_SHADOW(pb);                                \
        (void)a;                                                                       \
        (void)b;                                                                       \
        *res = EXPR;                                                                   \
        *(TYPE *)CT_SHADOW(res) = SHADOW;                                              \
    }                                                                                  \
    __attribute__((unused)) static inline TYPE NAME(TYPE a, BTYPE b) {                 \
        TYPE res;                                                                      \
        NAME##_impl(&res, &a, &b);                                                     \
        return res;                                                                    \
    }

// Table lookup. A byte of the result is secret if its index is secret, or if it selects a secret byte of the table.
CT_WRAP_NEON(ct_tbl_128, uint8x16_t, uint8x16_t, vqtbl1q_u8(a, b),
             vorrq_u8(vqtbl1q_u8(sa, b), CT_NEON_NONZERO8(sb)))
// MSan ignores carries
CT_WRAP_NEON(ct_add8_128, uint8x16_t, uint8x16_t, vaddq_u8(a, b), CT_NEON_NONZERO8(vorrq_u8(sa, sb)))
CT_WRAP_NEON(ct_padd8_128, uint8x16_t, uint8x16_t, vpaddq_u8(a, b), CT_NEON_NONZERO8(vpmaxq_u8(sa, sb)))
// Shift by a vector of shift amounts. A secret shift amount makes the whole lane secret.
CT_WRAP_NEON(ct_shl32_128, uint32x4_t, int32x4_t, vshlq_u32(a, b),
             vorrq_u32(vshlq_u32(sa, b), CT_NEON_NONZERO32(vreinterpretq_u32_s32(sb))))
// Shift and insert. The shadow moves exactly like the data. Only a shift of 4 is supported, see the macros below.
CT_WRAP_NEON(ct_sli4_128, uint8x16_t, uint8x16_t, vsliq_n_u8(a, b, 4), vsliq_n_u8(sa, sb, 4))
CT_WRAP_NEON(ct_sri4_128, uint8x16_t, uint8x16_t, vsriq_n_u8(a, b, 4), vsriq_n_u8(sa, sb, 4))

#undef vsliq_n_u8
#undef vsriq_n_u8
#define vqtbl1q_u8(a, b) ct_tbl_128(a, b)
#define vaddq_u8(a, b) ct_add8_128(a, b)
#define vpaddq_u8(a, b) ct_padd8_128(a, b)
#define vshlq_u32(a, b) ct_shl32_128(a, b)
// Any shift other than a literal 4 fails to compile
#define vsliq_n_u8(a, b, n) ct_sli##n##_128(a, b)
#define vsriq_n_u8(a, b, n) ct_sri##n##_128(a, b)
#endif

#endif
