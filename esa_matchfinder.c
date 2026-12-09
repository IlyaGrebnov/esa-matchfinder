/*--

This file is a part of esa-matchfinder, a library for efficient
Lempel-Ziv factorization using enhanced suffix array (ESA).

   Copyright (c) 2022-2026 Ilya Grebnov <ilya.grebnov@gmail.com>

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

Please see the file LICENSE for full copyright and license details.

--*/

// This file uses the libsais library for linear time suffix array (SA)
// and permuted longest common prefix array (PLCP) construction.
//
// See https://github.com/IlyaGrebnov/libsais for more information.
//
// The libsais library is released under Apache License 2.0 with LLVM Exceptions.
// Copyright (c) 2021-2026 Ilya Grebnov <ilya.grebnov@gmail.com>
//

#if !defined(ESA_MF_TEMPLATE_BITS)

#include "esa_matchfinder.h"
#include "libsais/libsais.h"

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#if defined(ESA_MATCHFINDER_OPENMP)
    #include <omp.h>

    #define ESA_MF_NUM_THREADS_MAX      (256)
    #define ESA_MF_TREES_PER_THREAD     (16)
    #define ESA_MF_LOCAL_BUFFER_SIZE    (1024)
#else
    #define ESA_MF_UNUSED(_x)           (void)(_x)
    #define ESA_MF_NUM_THREADS_MAX      (1)
    #define ESA_MF_TREES_PER_THREAD     (1)
#endif

#define ESA_MF_NUM_TREES_MAX            (ESA_MF_NUM_THREADS_MAX * ESA_MF_TREES_PER_THREAD)

#define ESA_MF_TOTAL_BITS               (64)
#define ESA_MF_MIN_MATCH_LENGTH         (2)

#define ESA_MF_STORAGE_PADDING          (128)

#define ESA_MF_PIPELINE_LEVELS_MAX              (16)
#define ESA_MF_PIPELINE_LEVELS                  (8)
#define ESA_MF_PIPELINE_LEVELS_MIN              (4)
#define ESA_MF_PIPELINE_LEVELS_FAST             (2)
#define ESA_MF_PIPELINE_DISTANCE                (8)
#define ESA_MF_PIPELINE_SIZE                    (ESA_MF_PIPELINE_LEVELS * ESA_MF_PIPELINE_DISTANCE)
#define ESA_MF_PIPELINE_PERIOD                  (1024)
#define ESA_MF_PIPELINE_DEEPEN                  (ESA_MF_PIPELINE_PERIOD / 2)
#define ESA_MF_PIPELINE_SHORTEN                 (ESA_MF_PIPELINE_DEEPEN / 2)
#define ESA_MF_PIPELINE_LENGTHEN                (ESA_MF_PIPELINE_PERIOD / 4)
#define ESA_MF_PIPELINE_CUT                     (ESA_MF_PIPELINE_LENGTHEN / 2)
#define ESA_MF_PIPELINE_SMALL_TREE_BYTES        (512 * 1024)
#define ESA_MF_PIPELINE_PROBES                  (ESA_MF_PIPELINE_PERIOD / ESA_MF_PIPELINE_SIZE)
#define ESA_MF_PIPELINE_COLD_AGE                (ESA_MF_PIPELINE_SIZE)
#define ESA_MF_PIPELINE_SHORT_COLD              (ESA_MF_PIPELINE_PROBES)
#define ESA_MF_PIPELINE_SHORT_DEEP              (ESA_MF_PIPELINE_PROBES)
#define ESA_MF_PIPELINE_SHORT_LONG              (ESA_MF_PIPELINE_PROBES / 2)

#define ESA_MF_UNPREDICTABLE_RUNS       (16)
#define ESA_MF_UNPREDICTABLE_RUN_LENGTH (64)
#define ESA_MF_UNPREDICTABLE_HISTORY    (8)
#define ESA_MF_UNPREDICTABLE_GOLDEN_32  (0x9E3779B9u)
#define ESA_MF_UNPREDICTABLE_STEP_COST  (3)
#define ESA_MF_UNPREDICTABLE_MISS_COST  (16)

#define ESA_MF_EQUAL_LCP_STEP_GAIN      (2)
#define ESA_MF_PAGE_CELLS               (1024)

#define ESA_MF_BUILDER_SAMPLE           (0)
#define ESA_MF_BUILDER_UNPREDICTABLE    (1)
#define ESA_MF_BUILDER_EQUAL_LCP_DIRECT (2)
#define ESA_MF_BUILDER_INPLACE          (3)

#if defined(__clang__)
    #pragma clang diagnostic push
    #pragma clang diagnostic ignored "-Wunreachable-code"
    #pragma clang diagnostic ignored "-Wstrict-aliasing"
    #pragma clang diagnostic ignored "-Wuninitialized"
#elif defined(__GNUC__)
    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wunreachable-code"
    #pragma GCC diagnostic ignored "-Wstrict-aliasing"
    #pragma GCC diagnostic ignored "-Wuninitialized"
#elif defined(_MSC_VER)
    #pragma warning(push)
    #pragma warning(disable: 4127)
    #pragma warning(disable: 4820)
#endif

#if defined(__GNUC__) || defined(__clang__)
    #define ESA_MF_RESTRICT __restrict__
#elif defined(_MSC_VER) || defined(__INTEL_COMPILER)
    #define ESA_MF_RESTRICT __restrict
#else
    #error Your compiler, configuration or platform is not supported.
#endif

struct ESA_MF_CONTEXT;
typedef ESA_MATCHFINDER_MATCH (* ESA_MF_FIND_BEST_MATCH_METHOD)(struct ESA_MF_CONTEXT * ESA_MF_RESTRICT const, const uint64_t, const size_t);
typedef ESA_MATCHFINDER_MATCH * (* ESA_MF_FIND_ALL_MATCHES_FUNCTION)(void *, ESA_MATCHFINDER_MATCH *);
typedef ESA_MATCHFINDER_MATCH * (* ESA_MF_FIND_ALL_MATCHES_IN_WINDOW_FUNCTION)(void *, ESA_MATCHFINDER_MATCH *, int32_t);
typedef void (* ESA_MF_ADVANCE_FUNCTION)(void *, int32_t);

typedef struct ESA_MF_METHOD_SET
{
    ESA_MF_FIND_BEST_MATCH_METHOD               best[2][6];
} ESA_MF_METHOD_SET;

typedef struct ESA_MF_TREE_STATE
{
    ptrdiff_t                                   interval_tree_start;
    ptrdiff_t                                   interval_tree_end;
} ESA_MF_TREE_STATE;

typedef struct ESA_MF_CONTEXT
{
    uint32_t                                    pipeline[ESA_MF_PIPELINE_LEVELS][ESA_MF_PIPELINE_SIZE];
    size_t                                      position;
    size_t                                      fast_limit;
    uint32_t                                    pipeline_levels;
    uint32_t                                    pipeline_mid_count;
    uint32_t                                    pipeline_deep_count;
    uint32_t                                    pipeline_long_count;
    size_t                                      pipeline_adapt_position;
    size_t                                      pipeline_passed;
    size_t                                      run_reference;
    uint64_t                                    run_pending;
    uint64_t                                    tier_matches[4];
    uint64_t                                    prefetch[4][8];
    uint64_t                                    run_from;
    size_t                                      pipeline_valid_from;
    uint32_t                                    pipeline_valid_levels;

    uint64_t *                                  sa_parent_link;
    uint32_t *                                  plcp_leaf_link;
    uint64_t                                    min_match_length_minus_1;

    int32_t *                                   esa_storage;
    void *                                      libsais_ctx;

    int32_t                                     block_size;
    int32_t                                     max_block_size;
    int32_t                                     min_match_length;
    int32_t                                     max_match_length;
    int32_t                                     num_threads;
    int32_t                                     skipped;

    ESA_MF_TREE_STATE                           trees[ESA_MF_NUM_TREES_MAX];
    int32_t                                     num_trees;
    uint32_t                                    pipeline_tail[ESA_MF_PIPELINE_LEVELS_MAX - ESA_MF_PIPELINE_LEVELS][ESA_MF_PIPELINE_SIZE];
    uint32_t                                    small_tree;
    uint32_t                                    pipeline_probe[6];
    int32_t                                     lcp_bits;
    ESA_MF_FIND_ALL_MATCHES_FUNCTION            find_all_matches;
    ESA_MF_FIND_ALL_MATCHES_IN_WINDOW_FUNCTION  find_all_matches_in_window;
    ESA_MF_FIND_BEST_MATCH_METHOD               best_method;
    ESA_MF_FIND_BEST_MATCH_METHOD               best_method_period;
    ESA_MF_ADVANCE_FUNCTION                     advance;
    ESA_MF_ADVANCE_FUNCTION                     skip;
    const ESA_MF_METHOD_SET *                   method_set;
} ESA_MF_CONTEXT;

#if defined(__GNUC__) || defined(__clang__)
    #define ESA_MF_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
    #define ESA_MF_NOINLINE __declspec(noinline)
#else
    #define ESA_MF_NOINLINE
#endif

#if defined(__GNUC__) || defined(__clang__)
    #define ESA_MF_INLINE               static inline __attribute__((always_inline))
    #define ESA_MF_LIKELY(_c)           __builtin_expect(!!(_c), 1)
    #define ESA_MF_UNLIKELY(_c)         __builtin_expect(!!(_c), 0)
#else
    #define ESA_MF_INLINE               static __forceinline
    #define ESA_MF_LIKELY(_c)           (_c)
    #define ESA_MF_UNLIKELY(_c)         (_c)
#endif

#if defined(_MSC_VER) && !defined(__clang__)
    #include <intrin.h>
    static inline uint32_t esa_matchfinder_ctz32(uint32_t v) { unsigned long i; _BitScanForward(&i, v); return (uint32_t)i; }
#else
    static inline uint32_t esa_matchfinder_ctz32(uint32_t v) { return (uint32_t)__builtin_ctz(v); }
#endif

#if defined(__GNUC__) && !defined(__clang__) && (defined(__x86_64__) || defined(__aarch64__))
    #define esa_matchfinder_select_64u(c, a, b) ((b) ^ (((b) ^ (a)) & (uint64_t)-(int64_t)(c)))
#else
    #define esa_matchfinder_select_64u(c, a, b) ((c) ? (a) : (b))
#endif

#if defined(__has_builtin)
    #if __has_builtin(__builtin_unpredictable)
        #define ESA_MF_HAS_BUILTIN_UNPREDICTABLE
    #endif
#endif

#if defined(ESA_MF_HAS_BUILTIN_UNPREDICTABLE)
    #define esa_matchfinder_select_unpredictable_64u(c, a, b)   (__builtin_unpredictable((long)(c)) ? (a) : (b))
#else
    #define esa_matchfinder_select_unpredictable_64u(c, a, b)   ((b) ^ (((b) ^ (a)) & (uint64_t)-(int64_t)(c)))
#endif

#if defined(__has_builtin)
    #if __has_builtin(__builtin_prefetch)
        #define ESA_MF_HAS_BUILTIN_PREFECTCH
    #endif
#elif defined(__GNUC__) && (((__GNUC__ == 3) && (__GNUC_MINOR__ >= 2)) || (__GNUC__ >= 4))
    #define ESA_MF_HAS_BUILTIN_PREFECTCH
#endif

#if defined(ESA_MF_HAS_BUILTIN_PREFECTCH)
    #define esa_matchfinder_prefetchr(address) __builtin_prefetch((const void *)(address), 0, 3)
    #define esa_matchfinder_prefetchw(address) __builtin_prefetch((const void *)(address), 1, 3)
#elif (defined (_M_IX86) || defined (_M_AMD64)) && !defined (_M_ARM64EC)
    #include <intrin.h>
    #define esa_matchfinder_prefetchr(address) _mm_prefetch((const void *)(address), _MM_HINT_T0)
    #define esa_matchfinder_prefetchw(address) _m_prefetchw((const void *)(address))
#elif defined (_M_ARM)
    #include <intrin.h>
    #define esa_matchfinder_prefetchr(address) __prefetch((const void *)(address))
    #define esa_matchfinder_prefetchw(address) __prefetchw((const void *)(address))
#elif defined (_M_ARM64) || defined (_M_ARM64EC)
    #include <intrin.h>
    #define esa_matchfinder_prefetchr(address) __prefetch2((const void *)(address), 0)
    #define esa_matchfinder_prefetchw(address) __prefetch2((const void *)(address), 16)
#else
    #error Your compiler, configuration or platform is not supported.
#endif

#define ESA_MF_CPU_FEATURE_NONE         (0)
#define ESA_MF_CPU_FEATURE_A64          (1)
#define ESA_MF_CPU_FEATURE_SSE2         (2)
#define ESA_MF_CPU_FEATURE_AVX2         (3)

#if !defined(ESA_MF_CPU_FEATURE)
    #if defined(__AVX2__)
        #define ESA_MF_CPU_FEATURE ESA_MF_CPU_FEATURE_AVX2
    #elif (defined(__SSE2__) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2) || defined(_M_AMD64) || defined(_M_X64)) && !defined(_M_ARM64EC)
        #define ESA_MF_CPU_FEATURE ESA_MF_CPU_FEATURE_SSE2
    #elif (defined(__aarch64__) && !defined(__AARCH64EB__)) || defined(_M_ARM64)
        #define ESA_MF_CPU_FEATURE ESA_MF_CPU_FEATURE_A64
    #else
        #define ESA_MF_CPU_FEATURE ESA_MF_CPU_FEATURE_NONE
    #endif
#endif

#if (ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_NONE) && (ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_A64) && (ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_SSE2) && (ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_AVX2)
    #error Your compiler, configuration or platform is not supported.
#endif

#if ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_SSE2
    #if defined(_MSC_VER)
        #include <intrin.h>
    #elif defined(__GNUC__)
        #include <x86intrin.h>
    #endif
#elif ESA_MF_CPU_FEATURE == ESA_MF_CPU_FEATURE_A64
    #include <arm_neon.h>
    #if defined(_MSC_VER) && !defined(__clang__)
        #pragma warning(disable: 4223)
    #endif
#endif

#if !defined(__LITTLE_ENDIAN__) && !defined(__BIG_ENDIAN__)
    #if (defined(_LITTLE_ENDIAN) && !defined(_BIG_ENDIAN)) \
            || (defined(BYTE_ORDER) && defined(LITTLE_ENDIAN) && BYTE_ORDER == LITTLE_ENDIAN) \
            || (defined(_BYTE_ORDER) && defined(_LITTLE_ENDIAN) && _BYTE_ORDER == _LITTLE_ENDIAN) \
            || (defined(__BYTE_ORDER) && defined(__LITTLE_ENDIAN) && __BYTE_ORDER == __LITTLE_ENDIAN) \
            || (defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
        #define __LITTLE_ENDIAN__
    #elif (defined(_BIG_ENDIAN) && !defined(_LITTLE_ENDIAN)) \
            || (defined(BYTE_ORDER) && defined(BIG_ENDIAN) && BYTE_ORDER == BIG_ENDIAN) \
            || (defined(_BYTE_ORDER) && defined(_BIG_ENDIAN) && _BYTE_ORDER == _BIG_ENDIAN) \
            || (defined(__BYTE_ORDER) && defined(__BIG_ENDIAN) && __BYTE_ORDER == __BIG_ENDIAN) \
            || (defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__)
        #define __BIG_ENDIAN__
    #elif defined(_WIN32)
        #define __LITTLE_ENDIAN__
    #else
        #error Your compiler, configuration or platform is not supported.
    #endif
#endif

#if defined(__LITTLE_ENDIAN__) && !defined(__BIG_ENDIAN__)
    #define esa_matchfinder_le64(x) (x)
#elif !defined(__LITTLE_ENDIAN__) && defined(__BIG_ENDIAN__)
    #if defined(__has_builtin)
        #if __has_builtin(__builtin_bswap64)
            #define ESA_MF_HAS_BUILTIN_BSWAP64
        #endif
    #elif defined(__GNUC__) && (((__GNUC__ == 4) && (__GNUC_MINOR__ >= 3)) || (__GNUC__ >= 5))
        #define ESA_MF_HAS_BUILTIN_BSWAP64
    #endif

    #if defined(ESA_MF_HAS_BUILTIN_BSWAP64)
        #define esa_matchfinder_bswap64(x) (__builtin_bswap64(x))
    #else
        #define esa_matchfinder_bswap64(x) (((x) << 56) | (((x) << 40) & 0x00ff000000000000ull) | (((x) << 24) & 0x0000ff0000000000ull) | (((x) << 8) & 0x000000ff00000000ull) | (((x) >> 8) & 0x00000000ff000000ull) | (((x) >> 24) & 0x0000000000ff0000ull) | (((x) >> 40) & 0x000000000000ff00ull) | ((x) >> 56))
    #endif

    #define esa_matchfinder_le64(x) (esa_matchfinder_bswap64(x))
#else
    #error Your compiler, configuration or platform is not supported.
#endif

#if (ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_NONE) && defined(__BIG_ENDIAN__)
    #error Your compiler, configuration or platform is not supported.
#endif

#if defined(__GNUC__) || defined(__clang__)
    #define esa_matchfinder_ctz64(x) ((ptrdiff_t)__builtin_ctzll((unsigned long long)(x)))
#elif defined(_M_X64) || defined(_M_ARM64)
    static ptrdiff_t esa_matchfinder_ctz64(uint64_t x) { unsigned long index; _BitScanForward64(&index, x); return (ptrdiff_t)index; }
#else
    static ptrdiff_t esa_matchfinder_ctz64(uint64_t x) { unsigned long index; if ((uint32_t)x != 0) { _BitScanForward(&index, (unsigned long)(uint32_t)x); return (ptrdiff_t)index; } _BitScanForward(&index, (unsigned long)(uint32_t)(x >> 32)); return (ptrdiff_t)index + 32; }
#endif

#define esa_matchfinder_equal_bytes64(x) (esa_matchfinder_ctz64(esa_matchfinder_le64(x)) >> 3)

ESA_MF_INLINE void esa_matchfinder_store_match(ESA_MATCHFINDER_MATCH * match, uint64_t value)
{
#if defined(__LITTLE_ENDIAN__) && !defined(__BIG_ENDIAN__)
    if (offsetof(ESA_MATCHFINDER_MATCH, length) == 0 && offsetof(ESA_MATCHFINDER_MATCH, offset) == 4)
    {
        memcpy(match, &value, sizeof(value));
    }
    else
#endif
    {
        match->length = (int32_t)(value      );
        match->offset = (int32_t)(value >> 32);
    }
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_compute_lcp_direct(const uint8_t * ESA_MF_RESTRICT T, ptrdiff_t n, ptrdiff_t p, ptrdiff_t q, ptrdiff_t max_lcp)
{
    ptrdiff_t available = n - (p > q ? p : q), l = 0;

    while (l < max_lcp && l + (ptrdiff_t)sizeof(uint64_t) <= available)
    {
        uint64_t a, b; memcpy(&a, &T[p + l], sizeof(uint64_t)); memcpy(&b, &T[q + l], sizeof(uint64_t));

        if (a != b) { l += esa_matchfinder_equal_bytes64(a ^ b); return l < max_lcp ? l : max_lcp; }

        l += (ptrdiff_t)sizeof(uint64_t);
    }

    while (l < max_lcp && l < available && T[p + l] == T[q + l]) { l += 1; }

    return l < max_lcp ? l : max_lcp;
}

static void * esa_matchfinder_align_up(const void * address, size_t alignment)
{
    return (void *)((((ptrdiff_t)address) + ((ptrdiff_t)alignment) - 1) & (-((ptrdiff_t)alignment)));
}

static void * esa_matchfinder_alloc_aligned(size_t size, size_t alignment)
{
    void * address = malloc(size + sizeof(short) + alignment - 1);
    if (address != NULL)
    {
        void * aligned_address = esa_matchfinder_align_up((void *)((ptrdiff_t)address + (ptrdiff_t)(sizeof(short))), alignment);
        ((short *)aligned_address)[-1] = (short)((ptrdiff_t)aligned_address - (ptrdiff_t)address);

        return aligned_address;
    }

    return NULL;
}

static void esa_matchfinder_free_aligned(void * aligned_address)
{
    if (aligned_address != NULL)
    {
        free((void *)((ptrdiff_t)aligned_address - ((short *)aligned_address)[-1]));
    }
}

#define ESA_MF_CAT_(_a, _b)             _a##_b
#define ESA_MF_CAT(_a, _b)              ESA_MF_CAT_(_a, _b)
#define ESA_MF_INSTANCE(_name)          ESA_MF_CAT(_name, ESA_MF_TEMPLATE_BITS)

#define ESA_MF_ENTRY                    static ESA_MF_NOINLINE

#define ESA_MF_TEMPLATE_BITS            6
#include "esa_matchfinder.c"
#undef ESA_MF_TEMPLATE_BITS

#define ESA_MF_TEMPLATE_BITS            8
#include "esa_matchfinder.c"
#undef ESA_MF_TEMPLATE_BITS

#define ESA_MF_TEMPLATE_BITS            10
#include "esa_matchfinder.c"
#undef ESA_MF_TEMPLATE_BITS

static int32_t esa_matchfinder_lcp_bits(int32_t min_match_length, int32_t max_match_length)
{
    const int64_t lcp_max = (int64_t)max_match_length - (int64_t)min_match_length + 1;

    return lcp_max <= 63 ? 6 : lcp_max <= 255 ? 8 : lcp_max <= 1023 ? 10 : 0;
}

#define ESA_MF_SELECT(_mf, _name, _args) \
    switch (((const ESA_MF_CONTEXT *)(_mf))->lcp_bits) { case 8: return _name##8 _args; case 6: return _name##6 _args; default: return _name##10 _args; }
#define ESA_MF_SELECT_VOID(_mf, _name, _args) \
    switch (((const ESA_MF_CONTEXT *)(_mf))->lcp_bits) { case 8: _name##8 _args; return; case 6: _name##6 _args; return; default: _name##10 _args; return; }

void * esa_matchfinder_create(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length)
{
    const int32_t   bits    = esa_matchfinder_lcp_bits(min_match_length, max_match_length);
    void *          mf      = NULL;

    switch (bits)
    {
        case 6: mf = esa_matchfinder_create_6(max_block_size, min_match_length, max_match_length); break;
        case 8: mf = esa_matchfinder_create_8(max_block_size, min_match_length, max_match_length); break;
        case 10: mf = esa_matchfinder_create_10(max_block_size, min_match_length, max_match_length); break;
        default: return NULL;
    }

    if (mf != NULL)
    {
        ESA_MF_CONTEXT * matchfinder_ctx = (ESA_MF_CONTEXT *)mf;

        matchfinder_ctx->lcp_bits = bits;

        switch (bits)
        {
            case 6:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_6;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_6;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_6;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_6;
                break;
            case 8:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_8;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_8;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_8;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_8;
                break;
            default:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_10;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_10;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_10;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_10;
                break;
        }
    }

    return mf;
}

#if defined(ESA_MATCHFINDER_OPENMP)

void * esa_matchfinder_create_omp(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length, int32_t num_threads)
{
    const int32_t   bits    = esa_matchfinder_lcp_bits(min_match_length, max_match_length);
    void *          mf      = NULL;

    switch (bits)
    {
        case 6: mf = esa_matchfinder_create_omp_6(max_block_size, min_match_length, max_match_length, num_threads); break;
        case 8: mf = esa_matchfinder_create_omp_8(max_block_size, min_match_length, max_match_length, num_threads); break;
        case 10: mf = esa_matchfinder_create_omp_10(max_block_size, min_match_length, max_match_length, num_threads); break;
        default: return NULL;
    }

    if (mf != NULL)
    {
        ESA_MF_CONTEXT * matchfinder_ctx = (ESA_MF_CONTEXT *)mf;

        matchfinder_ctx->lcp_bits = bits;

        switch (bits)
        {
            case 6:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_6;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_6;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_6;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_6;
                break;
            case 8:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_8;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_8;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_8;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_8;
                break;
            default:
                matchfinder_ctx->find_all_matches           = esa_matchfinder_find_all_matches_10;
                matchfinder_ctx->find_all_matches_in_window = esa_matchfinder_find_all_matches_in_window_10;
                matchfinder_ctx->advance                    = esa_matchfinder_advance_10;
                matchfinder_ctx->skip                       = esa_matchfinder_skip_10;
                break;
        }
    }

    return mf;
}

#endif

void esa_matchfinder_destroy(void * mf)
{
    if (mf != NULL) { ESA_MF_SELECT_VOID(mf, esa_matchfinder_destroy_, (mf)) }
}

int32_t esa_matchfinder_parse(void * mf, const uint8_t * block, int32_t block_size)
{
    if (mf == NULL) { return ESA_MATCHFINDER_BAD_PARAMETER; }

    ESA_MF_SELECT(mf, esa_matchfinder_parse_, (mf, block, block_size))
}

int32_t esa_matchfinder_get_position(void * mf)
{
    ESA_MF_SELECT(mf, esa_matchfinder_get_position_, (mf))
}

int32_t esa_matchfinder_rewind(void * mf, int32_t position)
{
    if (mf == NULL) { return ESA_MATCHFINDER_BAD_PARAMETER; }

    ESA_MF_SELECT(mf, esa_matchfinder_rewind_, (mf, position))
}

ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches(void * mf, ESA_MATCHFINDER_MATCH * matches)
{
    return ((ESA_MF_CONTEXT *)mf)->find_all_matches(mf, matches);
}

ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_in_window(void * mf, ESA_MATCHFINDER_MATCH * matches, int32_t window_size)
{
    return ((ESA_MF_CONTEXT *)mf)->find_all_matches_in_window(mf, matches, window_size);
}

ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match(void * mf)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    const size_t                                    position            = matchfinder_ctx->position++;

    if (position < matchfinder_ctx->fast_limit)
    {
        switch (((const ESA_MF_CONTEXT *)mf)->lcp_bits)
        {
            case 8: return esa_matchfinder_find_best_match_short_8(matchfinder_ctx, (uint64_t)(uint32_t)-1, position);
            case 6: return esa_matchfinder_find_best_match_short_6(matchfinder_ctx, (uint64_t)(uint32_t)-1, position);
            default: return esa_matchfinder_find_best_match_short_10(matchfinder_ctx, (uint64_t)(uint32_t)-1, position);
        }
    }

    if (ESA_MF_UNLIKELY((position & (ESA_MF_PIPELINE_PERIOD - 1)) == 0)) { return matchfinder_ctx->best_method_period(matchfinder_ctx, (uint64_t)(uint32_t)-1, position); }

    return matchfinder_ctx->best_method(matchfinder_ctx, (uint64_t)(uint32_t)-1, position);
}

ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_in_window(void * mf, int32_t window_size)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    const size_t                                    position            = matchfinder_ctx->position++;
    const uint64_t                                  match_cutoff        = (position > (uint64_t)window_size ? (position - (uint64_t)window_size) << 32 : 0) + (uint64_t)(uint32_t)-1;

    if (position < matchfinder_ctx->fast_limit)
    {
        switch (((const ESA_MF_CONTEXT *)mf)->lcp_bits)
        {
            case 8: return esa_matchfinder_find_best_match_short_8(matchfinder_ctx, match_cutoff, position);
            case 6: return esa_matchfinder_find_best_match_short_6(matchfinder_ctx, match_cutoff, position);
            default: return esa_matchfinder_find_best_match_short_10(matchfinder_ctx, match_cutoff, position);
        }
    }

    if (ESA_MF_UNLIKELY((position & (ESA_MF_PIPELINE_PERIOD - 1)) == 0)) { return matchfinder_ctx->best_method_period(matchfinder_ctx, match_cutoff, position); }

    return matchfinder_ctx->best_method(matchfinder_ctx, match_cutoff, position);
}

void esa_matchfinder_advance(void * mf, int32_t count)
{
    ((ESA_MF_CONTEXT *)mf)->advance(mf, count);
}

void esa_matchfinder_skip(void * mf, int32_t count)
{
    ((ESA_MF_CONTEXT *)mf)->skip(mf, count);
}

#if defined(__clang__)
    #pragma clang diagnostic pop
#elif defined(__GNUC__)
    #pragma GCC diagnostic pop
#elif defined(_MSC_VER)
    #pragma warning(pop)
#endif

#else

#define ESA_MF_LCP_BITS                 (ESA_MF_TEMPLATE_BITS)
#define ESA_MF_LCP_MAX                  (((uint64_t)1 << ESA_MF_LCP_BITS) - 1)
#define ESA_MF_LCP_SHIFT                (ESA_MF_TOTAL_BITS - ESA_MF_LCP_BITS)
#define ESA_MF_LCP_MASK                 (ESA_MF_LCP_MAX << ESA_MF_LCP_SHIFT)

#define ESA_MF_OFFSET_BITS              (ESA_MF_LCP_SHIFT / 2)
#define ESA_MF_OFFSET_MAX               (((uint64_t)1 << ESA_MF_OFFSET_BITS) - 1)
#define ESA_MF_OFFSET_SHIFT             (ESA_MF_TOTAL_BITS - ESA_MF_LCP_BITS - ESA_MF_OFFSET_BITS)
#define ESA_MF_OFFSET_MASK              (ESA_MF_OFFSET_MAX << ESA_MF_OFFSET_SHIFT)

#define ESA_MF_PARENT_BITS              (ESA_MF_OFFSET_SHIFT)
#define ESA_MF_PARENT_MAX               (((uint64_t)1 << ESA_MF_PARENT_BITS) - 1)
#define ESA_MF_PARENT_SHIFT             (ESA_MF_TOTAL_BITS - ESA_MF_LCP_BITS - ESA_MF_OFFSET_BITS - ESA_MF_PARENT_BITS)
#define ESA_MF_PARENT_MASK              (ESA_MF_PARENT_MAX << ESA_MF_PARENT_SHIFT)

#define ESA_MF_MAX_MATCH_LENGTH         (1 << ESA_MF_TEMPLATE_BITS)
#define ESA_MF_MAX_BLOCK_SIZE           (1 << ((64 - ESA_MF_TEMPLATE_BITS) / 2))

#define esa_matchfinder_pipeline_advance                                        ESA_MF_INSTANCE(esa_matchfinder_pipeline_advance_)
#define esa_matchfinder_pipeline_advance_tail                                   ESA_MF_INSTANCE(esa_matchfinder_pipeline_advance_tail_)
#define esa_matchfinder_pipeline_fill_tail                                      ESA_MF_INSTANCE(esa_matchfinder_pipeline_fill_tail_)
#define esa_matchfinder_pipeline_advance_max                                    ESA_MF_INSTANCE(esa_matchfinder_pipeline_advance_max_)
#define esa_matchfinder_pipeline_fill                                           ESA_MF_INSTANCE(esa_matchfinder_pipeline_fill_)
#define esa_matchfinder_pipeline_probe                                          ESA_MF_INSTANCE(esa_matchfinder_pipeline_probe_)
#define esa_matchfinder_set_methods                                             ESA_MF_INSTANCE(esa_matchfinder_set_methods_)
#define esa_matchfinder_select                                                  ESA_MF_INSTANCE(esa_matchfinder_select_)
#define esa_matchfinder_pipeline_adapt_small                                    ESA_MF_INSTANCE(esa_matchfinder_pipeline_adapt_small_)
#define esa_matchfinder_pipeline_adapt                                          ESA_MF_INSTANCE(esa_matchfinder_pipeline_adapt_)
#define esa_matchfinder_run_flush                                               ESA_MF_INSTANCE(esa_matchfinder_run_flush_)
#define esa_matchfinder_update_path                                             ESA_MF_INSTANCE(esa_matchfinder_update_path_)
#define esa_matchfinder_step_run                                                ESA_MF_INSTANCE(esa_matchfinder_step_run_)
#define esa_matchfinder_settle_run                                              ESA_MF_INSTANCE(esa_matchfinder_settle_run_)
#define esa_matchfinder_pipeline_invalidate                                     ESA_MF_INSTANCE(esa_matchfinder_pipeline_invalidate_)
#define esa_matchfinder_pipeline_rebuild                                        ESA_MF_INSTANCE(esa_matchfinder_pipeline_rebuild_)
#define esa_matchfinder_pipeline_validate                                       ESA_MF_INSTANCE(esa_matchfinder_pipeline_validate_)
#define esa_matchfinder_set_position                                            ESA_MF_INSTANCE(esa_matchfinder_set_position_)
#define esa_matchfinder_alloc_ctx                                               ESA_MF_INSTANCE(esa_matchfinder_alloc_ctx_)
#define esa_matchfinder_free_ctx                                                ESA_MF_INSTANCE(esa_matchfinder_free_ctx_)
#define esa_matchfinder_convert_32u_to_64u                                      ESA_MF_INSTANCE(esa_matchfinder_convert_32u_to_64u_)
#define esa_matchfinder_convert_inplace_32u_to_64u                              ESA_MF_INSTANCE(esa_matchfinder_convert_inplace_32u_to_64u_)
#define esa_matchfinder_convert_inplace_32u_to_64u_omp                          ESA_MF_INSTANCE(esa_matchfinder_convert_inplace_32u_to_64u_omp_)
#define esa_matchfinder_reset_interval_tree                                     ESA_MF_INSTANCE(esa_matchfinder_reset_interval_tree_)
#define esa_matchfinder_reset_interval_trees_omp                                ESA_MF_INSTANCE(esa_matchfinder_reset_interval_trees_omp_)
#define esa_matchfinder_fast_forward                                            ESA_MF_INSTANCE(esa_matchfinder_fast_forward_)
#define esa_matchfinder_build_interval_tree_tail                                ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_tail_)
#define esa_matchfinder_build_interval_tree                                     ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_)
#define esa_matchfinder_build_interval_tree_direct                              ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_direct_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail             ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u                  ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u_unpredictable    ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_unpredictable_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp        ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_)
#define esa_matchfinder_compute_unpredictable_sample                            ESA_MF_INSTANCE(esa_matchfinder_compute_unpredictable_sample_)
#define esa_matchfinder_compute_equal_lcp_sample                                ESA_MF_INSTANCE(esa_matchfinder_compute_equal_lcp_sample_)
#define esa_matchfinder_compute_direct_lcp_sample                               ESA_MF_INSTANCE(esa_matchfinder_compute_direct_lcp_sample_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_direct      ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_direct_)
#define esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_direct ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_direct_)
#define esa_matchfinder_find_breakpoint                                         ESA_MF_INSTANCE(esa_matchfinder_find_breakpoint_)
#define esa_matchfinder_compare_range_size                                      ESA_MF_INSTANCE(esa_matchfinder_compare_range_size_)
#define esa_matchfinder_build_interval_trees_largest_first                      ESA_MF_INSTANCE(esa_matchfinder_build_interval_trees_largest_first_)
#define esa_matchfinder_build_interval_tree_omp                                 ESA_MF_INSTANCE(esa_matchfinder_build_interval_tree_omp_)
#define esa_matchfinder_find_all_matches_run                                    ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_run_)
#define esa_matchfinder_find_best_match_run                                     ESA_MF_INSTANCE(esa_matchfinder_find_best_match_run_)
#define esa_matchfinder_find_all_matches_prefetch                               ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_prefetch_)
#define esa_matchfinder_find_best_match_prefetch                                ESA_MF_INSTANCE(esa_matchfinder_find_best_match_prefetch_)
#define esa_matchfinder_update_prefetch                                         ESA_MF_INSTANCE(esa_matchfinder_update_prefetch_)
#define esa_matchfinder_find_all_matches_chase                                  ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_chase_)
#define esa_matchfinder_find_all_matches_long                                   ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_long_)
#define esa_matchfinder_find_all_matches_deep                                   ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_deep_)
#define esa_matchfinder_find_all_matches_deep_depth_16                          ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_deep_depth_16_)
#define esa_matchfinder_find_all_matches_adapt                                  ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_adapt_)
#define esa_matchfinder_find_all_matches_flush                                  ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_flush_)
#define esa_matchfinder_find_all_matches_short_general                          ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_short_general_)
#define esa_matchfinder_find_all_matches_general_depth_16                       ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_general_depth_16_)
#define esa_matchfinder_find_all_matches_in_window_general_depth_16             ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_in_window_general_depth_16_)
#define esa_matchfinder_find_all_matches_general_inline                         ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_general_inline_)
#define esa_matchfinder_find_all_matches_general_inline_depth_16                ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_general_inline_depth_16_)
#define esa_matchfinder_find_all_matches_general_any                            ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_general_any_)
#define esa_matchfinder_find_all_matches_short                                  ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_short_)
#define esa_matchfinder_find_all_matches_in_window_general                      ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_in_window_general_)
#define esa_matchfinder_find_all_matches_general                                ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_general_)
#define esa_matchfinder_update_chase                                            ESA_MF_INSTANCE(esa_matchfinder_update_chase_)
#define esa_matchfinder_update_long                                             ESA_MF_INSTANCE(esa_matchfinder_update_long_)
#define esa_matchfinder_update_levels_8                                         ESA_MF_INSTANCE(esa_matchfinder_update_levels_8_)
#define esa_matchfinder_update_levels_8_depth_16                                ESA_MF_INSTANCE(esa_matchfinder_update_levels_8_depth_16_)
#define esa_matchfinder_update_levels_4                                         ESA_MF_INSTANCE(esa_matchfinder_update_levels_4_)
#define esa_matchfinder_update_levels_4_depth_16                                ESA_MF_INSTANCE(esa_matchfinder_update_levels_4_depth_16_)
#define esa_matchfinder_update_deep_inline                                      ESA_MF_INSTANCE(esa_matchfinder_update_deep_inline_)
#define esa_matchfinder_update_deep_inline_depth_16                             ESA_MF_INSTANCE(esa_matchfinder_update_deep_inline_depth_16_)
#define esa_matchfinder_update_deep                                             ESA_MF_INSTANCE(esa_matchfinder_update_deep_)
#define esa_matchfinder_update_deep_depth_16                                    ESA_MF_INSTANCE(esa_matchfinder_update_deep_depth_16_)
#define esa_matchfinder_update_short_general                                    ESA_MF_INSTANCE(esa_matchfinder_update_short_general_)
#define esa_matchfinder_update                                                  ESA_MF_INSTANCE(esa_matchfinder_update_)
#define esa_matchfinder_find_best_match_long                                    ESA_MF_INSTANCE(esa_matchfinder_find_best_match_long_)
#define esa_matchfinder_find_best_match_update_long                             ESA_MF_INSTANCE(esa_matchfinder_find_best_match_update_long_)
#define esa_matchfinder_find_best_match_deep_value                              ESA_MF_INSTANCE(esa_matchfinder_find_best_match_deep_value_)
#define esa_matchfinder_find_best_match_deep_value_depth_16                     ESA_MF_INSTANCE(esa_matchfinder_find_best_match_deep_value_depth_16_)
#define esa_matchfinder_find_best_match_chase                                   ESA_MF_INSTANCE(esa_matchfinder_find_best_match_chase_)
#define esa_matchfinder_find_best_match_update                                  ESA_MF_INSTANCE(esa_matchfinder_find_best_match_update_)
#define esa_matchfinder_find_best_match_update_depth_16                         ESA_MF_INSTANCE(esa_matchfinder_find_best_match_update_depth_16_)
#define esa_matchfinder_find_best_match_deep                                    ESA_MF_INSTANCE(esa_matchfinder_find_best_match_deep_)
#define esa_matchfinder_find_best_match_deep_depth_16                           ESA_MF_INSTANCE(esa_matchfinder_find_best_match_deep_depth_16_)
#define esa_matchfinder_find_best_match_adapt                                   ESA_MF_INSTANCE(esa_matchfinder_find_best_match_adapt_)
#define esa_matchfinder_find_best_match_flush                                   ESA_MF_INSTANCE(esa_matchfinder_find_best_match_flush_)
#define esa_matchfinder_find_best_match_short_general                           ESA_MF_INSTANCE(esa_matchfinder_find_best_match_short_general_)
#define esa_matchfinder_find_best_match_general_depth_16                        ESA_MF_INSTANCE(esa_matchfinder_find_best_match_general_depth_16_)
#define esa_matchfinder_find_best_match_general_inline                          ESA_MF_INSTANCE(esa_matchfinder_find_best_match_general_inline_)
#define esa_matchfinder_find_best_match_general_at_depth                        ESA_MF_INSTANCE(esa_matchfinder_find_best_match_general_at_depth_)
#define esa_matchfinder_find_best_match_general_inline_depth_16                 ESA_MF_INSTANCE(esa_matchfinder_find_best_match_general_inline_depth_16_)
#define esa_matchfinder_find_best_match_general_any                             ESA_MF_INSTANCE(esa_matchfinder_find_best_match_general_any_)
#define esa_matchfinder_find_best_match_short                                   ESA_MF_INSTANCE(esa_matchfinder_find_best_match_short_)
#define esa_matchfinder_advance_backwards                                       ESA_MF_INSTANCE(esa_matchfinder_advance_backwards_)
#define esa_matchfinder_find_best_match_method_short                            ESA_MF_INSTANCE(esa_matchfinder_find_best_match_method_short_)
#define esa_matchfinder_find_best_match_method_depth_2                          ESA_MF_INSTANCE(esa_matchfinder_find_best_match_method_depth_2_)
#define esa_matchfinder_find_best_match_method_depth_4                          ESA_MF_INSTANCE(esa_matchfinder_find_best_match_method_depth_4_)
#define esa_matchfinder_find_best_match_method_depth_8                          ESA_MF_INSTANCE(esa_matchfinder_find_best_match_method_depth_8_)
#define esa_matchfinder_find_best_match_method_depth_16                         ESA_MF_INSTANCE(esa_matchfinder_find_best_match_method_depth_16_)
#define esa_matchfinder_method_set                                              ESA_MF_INSTANCE(esa_matchfinder_method_set_)

ESA_MF_INLINE void esa_matchfinder_pipeline_advance
(
    uint32_t                    (* ESA_MF_RESTRICT pipeline)[ESA_MF_PIPELINE_SIZE],
    const uint64_t *            sa_parent_link,
    const uint32_t *            plcp_leaf_link,
    size_t                      position,
    ptrdiff_t                   levels
)
{
    const size_t slot          = position & (ESA_MF_PIPELINE_SIZE - 1);
    const size_t previous_slot = (position - ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1);

    esa_matchfinder_prefetchr(&plcp_leaf_link[position + ESA_MF_PIPELINE_SIZE + ESA_MF_PIPELINE_DISTANCE]);

    if (levels == ESA_MF_PIPELINE_LEVELS)
    {
        const size_t reference7 = (size_t)(sa_parent_link[pipeline[6][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[7][slot] = (uint32_t)reference7; esa_matchfinder_prefetchw(&sa_parent_link[reference7]);
        const size_t reference6 = (size_t)(sa_parent_link[pipeline[5][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[6][slot] = (uint32_t)reference6; esa_matchfinder_prefetchw(&sa_parent_link[reference6]);
        const size_t reference5 = (size_t)(sa_parent_link[pipeline[4][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[5][slot] = (uint32_t)reference5; esa_matchfinder_prefetchw(&sa_parent_link[reference5]);
        const size_t reference4 = (size_t)(sa_parent_link[pipeline[3][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[4][slot] = (uint32_t)reference4; esa_matchfinder_prefetchw(&sa_parent_link[reference4]);
        const size_t reference3 = (size_t)(sa_parent_link[pipeline[2][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[3][slot] = (uint32_t)reference3; esa_matchfinder_prefetchw(&sa_parent_link[reference3]);
        const size_t reference2 = (size_t)(sa_parent_link[pipeline[1][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[2][slot] = (uint32_t)reference2; esa_matchfinder_prefetchw(&sa_parent_link[reference2]);
    }
    else if (levels == ESA_MF_PIPELINE_LEVELS_MIN)
    {
        const size_t reference3 = (size_t)(sa_parent_link[pipeline[2][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[3][slot] = (uint32_t)reference3; esa_matchfinder_prefetchw(&sa_parent_link[reference3]);
        const size_t reference2 = (size_t)(sa_parent_link[pipeline[1][previous_slot]] & ESA_MF_PARENT_MASK); pipeline[2][slot] = (uint32_t)reference2; esa_matchfinder_prefetchw(&sa_parent_link[reference2]);
    }
    else if (levels != ESA_MF_PIPELINE_LEVELS_FAST)
    {
        for (ptrdiff_t level = levels - 1; level > 1; level -= 1)
        {
            const size_t reference = (size_t)(sa_parent_link[pipeline[level - 1][previous_slot]] & ESA_MF_PARENT_MASK);

            pipeline[level][slot] = (uint32_t)reference;
            esa_matchfinder_prefetchw(&sa_parent_link[reference]);
        }
    }

    if (levels > 1)
    {
        const size_t reference = (size_t)(sa_parent_link[plcp_leaf_link[position + ESA_MF_PIPELINE_SIZE - ESA_MF_PIPELINE_DISTANCE]] & ESA_MF_PARENT_MASK);

        pipeline[1][slot] = (uint32_t)reference;
        esa_matchfinder_prefetchw(&sa_parent_link[reference]);
    }

    esa_matchfinder_prefetchw(&sa_parent_link[plcp_leaf_link[position + ESA_MF_PIPELINE_SIZE]]);
}

ESA_MF_INLINE void esa_matchfinder_pipeline_advance_tail
(
    uint32_t                    (* ESA_MF_RESTRICT pipeline)[ESA_MF_PIPELINE_SIZE],
    uint32_t                    (* ESA_MF_RESTRICT tail)[ESA_MF_PIPELINE_SIZE],
    const uint64_t *            sa_parent_link,
    size_t                      position
)
{
    const size_t slot          = (position + ESA_MF_PIPELINE_LEVELS_MAX - 1) & (ESA_MF_PIPELINE_SIZE - 1);
    const size_t previous_slot = (position + ESA_MF_PIPELINE_LEVELS_MAX - 2) & (ESA_MF_PIPELINE_SIZE - 1);

    {
        const size_t reference15 = (size_t)(sa_parent_link[tail[6][previous_slot]] & ESA_MF_PARENT_MASK); tail[7][slot] = (uint32_t)reference15; esa_matchfinder_prefetchw(&sa_parent_link[reference15]);
        const size_t reference14 = (size_t)(sa_parent_link[tail[5][previous_slot]] & ESA_MF_PARENT_MASK); tail[6][slot] = (uint32_t)reference14; esa_matchfinder_prefetchw(&sa_parent_link[reference14]);
        const size_t reference13 = (size_t)(sa_parent_link[tail[4][previous_slot]] & ESA_MF_PARENT_MASK); tail[5][slot] = (uint32_t)reference13; esa_matchfinder_prefetchw(&sa_parent_link[reference13]);
        const size_t reference12 = (size_t)(sa_parent_link[tail[3][previous_slot]] & ESA_MF_PARENT_MASK); tail[4][slot] = (uint32_t)reference12; esa_matchfinder_prefetchw(&sa_parent_link[reference12]);
        const size_t reference11 = (size_t)(sa_parent_link[tail[2][previous_slot]] & ESA_MF_PARENT_MASK); tail[3][slot] = (uint32_t)reference11; esa_matchfinder_prefetchw(&sa_parent_link[reference11]);
        const size_t reference10 = (size_t)(sa_parent_link[tail[1][previous_slot]] & ESA_MF_PARENT_MASK); tail[2][slot] = (uint32_t)reference10; esa_matchfinder_prefetchw(&sa_parent_link[reference10]);
        const size_t reference9  = (size_t)(sa_parent_link[tail[0][previous_slot]] & ESA_MF_PARENT_MASK); tail[1][slot] = (uint32_t)reference9;  esa_matchfinder_prefetchw(&sa_parent_link[reference9]);
    }

    {
        const size_t reference = (size_t)(sa_parent_link[pipeline[ESA_MF_PIPELINE_LEVELS - 1][(position - 1) & (ESA_MF_PIPELINE_SIZE - 1)]] & ESA_MF_PARENT_MASK);

        tail[0][slot] = (uint32_t)reference;
        esa_matchfinder_prefetchw(&sa_parent_link[reference]);
    }
}

static void esa_matchfinder_pipeline_fill_tail(ESA_MF_CONTEXT * matchfinder_ctx, size_t first_position)
{
    const uint64_t * sa_parent_link = matchfinder_ctx->sa_parent_link;

    for (ptrdiff_t distance = 0; distance < ESA_MF_PIPELINE_LEVELS_MAX - 1 - ESA_MF_PIPELINE_LEVELS; distance += 1)
    {
        const size_t    position    = first_position + (size_t)distance;
        size_t          reference   = matchfinder_ctx->pipeline[ESA_MF_PIPELINE_LEVELS - 1][(position + (ESA_MF_PIPELINE_LEVELS - 1) * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        for (ptrdiff_t level = ESA_MF_PIPELINE_LEVELS; level < ESA_MF_PIPELINE_LEVELS_MAX - 1 - distance; level += 1)
        {
            reference = sa_parent_link[reference] & ESA_MF_PARENT_MASK;
            matchfinder_ctx->pipeline_tail[level - ESA_MF_PIPELINE_LEVELS][(position + (uint64_t)level) & (ESA_MF_PIPELINE_SIZE - 1)] = (uint32_t)reference;
        }
    }
}

static ESA_MF_NOINLINE void esa_matchfinder_pipeline_advance_max(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, matchfinder_ctx->sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
    esa_matchfinder_pipeline_advance_tail(matchfinder_ctx->pipeline, matchfinder_ctx->pipeline_tail, matchfinder_ctx->sa_parent_link, position);
}

static void esa_matchfinder_pipeline_fill(ESA_MF_CONTEXT * matchfinder_ctx, size_t position, ptrdiff_t first_level, ptrdiff_t last_level)
{
    const uint64_t * sa_parent_link = matchfinder_ctx->sa_parent_link;

    for (uint64_t end = position + (uint64_t)(ESA_MF_PIPELINE_LEVELS - first_level) * ESA_MF_PIPELINE_DISTANCE; position < end; position += 1)
    {
        size_t reference = matchfinder_ctx->pipeline[first_level - 1][(position + (uint64_t)(first_level - 1) * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        for (ptrdiff_t level = first_level; level <= last_level; level += 1)
        {
            reference = sa_parent_link[reference] & ESA_MF_PARENT_MASK;
            matchfinder_ctx->pipeline[level][(position + (uint64_t)level * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)] = (uint32_t)reference;
        }
    }
}

#define ESA_MF_IS_COLD(_reference, _interval)   ((uint32_t)((_reference) != 0) & (uint32_t)(((uint32_t)((_interval) >> ESA_MF_OFFSET_SHIFT) & (uint32_t)(ESA_MF_OFFSET_MASK >> ESA_MF_OFFSET_SHIFT)) + ESA_MF_PIPELINE_COLD_AGE < (uint32_t)position))
#define ESA_MF_IS_LONG_COLD(_interval)          ((uint32_t)(((uint32_t)((_interval) >> ESA_MF_OFFSET_SHIFT) & (uint32_t)(ESA_MF_OFFSET_MASK >> ESA_MF_OFFSET_SHIFT)) + ESA_MF_PIPELINE_PERIOD < (uint32_t)position))

static void esa_matchfinder_pipeline_probe(const ESA_MF_CONTEXT * matchfinder_ctx, size_t position, uint32_t counts[6])
{
    const uint64_t *    sa_parent_link  = matchfinder_ctx->sa_parent_link;
    const uint32_t *    plcp_leaf_link  = matchfinder_ctx->plcp_leaf_link;
    uint64_t            references[ESA_MF_PIPELINE_PROBES];

    for (ptrdiff_t k = 0; k < ESA_MF_PIPELINE_PROBES; k += 1)
    {
        const uint64_t probe_position = position + (uint64_t)k * (ESA_MF_PIPELINE_PERIOD / ESA_MF_PIPELINE_PROBES);

        references[k] = probe_position < (uint64_t)matchfinder_ctx->block_size && plcp_leaf_link[probe_position] != plcp_leaf_link[probe_position - 1] ? plcp_leaf_link[probe_position] : 0;
    }

    for (ptrdiff_t level = 1, slot = 0; level <= 8; level += 1)
    {
        for (ptrdiff_t k = 0; k < ESA_MF_PIPELINE_PROBES; k += 1) { references[k] = sa_parent_link[references[k]] & ESA_MF_PARENT_MASK; }

        if (level == 2 || level == 4 || level == 8)
        {
            for (ptrdiff_t k = 0; k < ESA_MF_PIPELINE_PROBES; k += 1)
            {
                counts[slot + 0] += (uint32_t)(references[k] != 0);
                counts[slot + 1] += ESA_MF_IS_COLD(references[k], sa_parent_link[references[k]]);
            }

            slot += 2;
        }
    }
}

#define ESA_MF_METHOD_HINTED            (0)
#define ESA_MF_METHOD_SHORT             (1)
#define ESA_MF_METHOD_D2                (2)
#define ESA_MF_METHOD_D4                (3)
#define ESA_MF_METHOD_D8                (4)
#define ESA_MF_METHOD_D16               (5)

static void esa_matchfinder_set_methods(ESA_MF_CONTEXT * matchfinder_ctx, uint32_t method)
{
    const ESA_MF_METHOD_SET * const set = matchfinder_ctx->method_set;

    matchfinder_ctx->best_method        = set->best[0][method];
    matchfinder_ctx->best_method_period = set->best[1][method];
}

ESA_MF_INLINE void esa_matchfinder_select(ESA_MF_CONTEXT * matchfinder_ctx)
{
    const uint32_t levels = matchfinder_ctx->pipeline_levels;
    const uint32_t method = matchfinder_ctx->fast_limit != 0 ? ESA_MF_METHOD_SHORT : levels == 0 ? ESA_MF_METHOD_HINTED : levels == ESA_MF_PIPELINE_LEVELS_FAST ? ESA_MF_METHOD_D2
                          : levels == ESA_MF_PIPELINE_LEVELS_MIN ? ESA_MF_METHOD_D4 : levels == ESA_MF_PIPELINE_LEVELS ? ESA_MF_METHOD_D8 : ESA_MF_METHOD_D16;

    esa_matchfinder_set_methods(matchfinder_ctx, method);
}

static ESA_MF_NOINLINE int esa_matchfinder_pipeline_adapt_small(ESA_MF_CONTEXT * matchfinder_ctx, size_t position)
{
    uint32_t counts[6] = { 0, 0, 0, 0, 0, 0 };

    esa_matchfinder_pipeline_probe(matchfinder_ctx, position, counts);

    const uint32_t cold2 = counts[1] + matchfinder_ctx->pipeline_probe[1];
    const uint32_t deep4 = counts[2] + matchfinder_ctx->pipeline_probe[2];
    const uint32_t deep8 = counts[4] + matchfinder_ctx->pipeline_probe[4];

    for (ptrdiff_t k = 0; k < 6; k += 1) { matchfinder_ctx->pipeline_probe[k] = counts[k]; }

    const uint32_t slack = matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_FAST ? ESA_MF_PIPELINE_DEEPEN / ESA_MF_PIPELINE_SHORTEN : 1;

    if (cold2 < ESA_MF_PIPELINE_SHORT_COLD && deep4 < slack * ESA_MF_PIPELINE_SHORT_DEEP && deep8 < slack * ESA_MF_PIPELINE_SHORT_LONG)
    {
        matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS_FAST; esa_matchfinder_select(matchfinder_ctx);
        return 1;
    }

    return 0;
}

static ESA_MF_NOINLINE void esa_matchfinder_pipeline_adapt(ESA_MF_CONTEXT * matchfinder_ctx, size_t position)
{
    const uint32_t mid_count  = matchfinder_ctx->pipeline_mid_count;  matchfinder_ctx->pipeline_mid_count  = 0;
    const uint32_t deep_count = matchfinder_ctx->pipeline_deep_count; matchfinder_ctx->pipeline_deep_count = 0;
    const uint32_t long_count = matchfinder_ctx->pipeline_long_count; matchfinder_ctx->pipeline_long_count = 0;
    const uint64_t walked     = (uint64_t)(position - matchfinder_ctx->pipeline_adapt_position - matchfinder_ctx->pipeline_passed);

    matchfinder_ctx->pipeline_adapt_position = position; matchfinder_ctx->pipeline_passed = 0;

    if (matchfinder_ctx->small_tree && esa_matchfinder_pipeline_adapt_small(matchfinder_ctx, position)) { return; }

    if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_FAST)
    {
        if (mid_count > ESA_MF_PIPELINE_DEEPEN)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS_MIN; esa_matchfinder_select(matchfinder_ctx);
            matchfinder_ctx->fast_limit      = 0; esa_matchfinder_select(matchfinder_ctx);
            esa_matchfinder_pipeline_fill(matchfinder_ctx, position, ESA_MF_PIPELINE_LEVELS_FAST, ESA_MF_PIPELINE_LEVELS_MIN - 1);
        }
    }
    else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MIN)
    {
        if (deep_count > ESA_MF_PIPELINE_DEEPEN)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS; esa_matchfinder_select(matchfinder_ctx);
            esa_matchfinder_pipeline_fill(matchfinder_ctx, position, ESA_MF_PIPELINE_LEVELS_MIN, ESA_MF_PIPELINE_LEVELS - 1);
        }
        else if (mid_count < ESA_MF_PIPELINE_SHORTEN)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS_FAST; esa_matchfinder_select(matchfinder_ctx);
        }
    }
    else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS)
    {
        if ((uint64_t)long_count * ESA_MF_PIPELINE_PERIOD > (uint64_t)ESA_MF_PIPELINE_LENGTHEN * walked)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS_MAX; esa_matchfinder_select(matchfinder_ctx);
            esa_matchfinder_pipeline_fill_tail(matchfinder_ctx, position);
        }
        else if (deep_count < ESA_MF_PIPELINE_SHORTEN)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS_MIN; esa_matchfinder_select(matchfinder_ctx);
        }
    }
    else
    {
        if ((uint64_t)long_count * ESA_MF_PIPELINE_PERIOD < (uint64_t)ESA_MF_PIPELINE_CUT * walked)
        {
            matchfinder_ctx->pipeline_levels = ESA_MF_PIPELINE_LEVELS; esa_matchfinder_select(matchfinder_ctx);
        }
    }
}

static ESA_MF_NOINLINE void esa_matchfinder_run_flush(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const    sa_parent_link  = matchfinder_ctx->sa_parent_link;
    const uint64_t                      new_offset      = ((uint64_t)position - 1) << ESA_MF_OFFSET_SHIFT;
    size_t                              reference       = matchfinder_ctx->run_reference;

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    matchfinder_ctx->run_pending = 0;
}

static void esa_matchfinder_update_path(uint64_t * ESA_MF_RESTRICT sa_parent_link, uint64_t reference, uint64_t new_offset)
{
    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = interval & ESA_MF_PARENT_MASK;
    }
}

static uint64_t esa_matchfinder_step_run(ESA_MF_CONTEXT * ESA_MF_RESTRICT matchfinder_ctx, uint64_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  reference           = matchfinder_ctx->plcp_leaf_link[position];
    const uint64_t                                  interval            = sa_parent_link[reference];

    if (matchfinder_ctx->plcp_leaf_link[position + 2] != reference)
    {
        esa_matchfinder_update_path(sa_parent_link, reference, position << ESA_MF_OFFSET_SHIFT);
    }

    return (uint64_t)matchfinder_ctx->min_match_length_minus_1 + (interval >> ESA_MF_LCP_SHIFT) + ((position - 1) << 32);
}

static void esa_matchfinder_settle_run(ESA_MF_CONTEXT * matchfinder_ctx, uint64_t next_position)
{
    const uint64_t position = next_position - 1;

    if (position < next_position && position > matchfinder_ctx->run_from)
    {
        const uint32_t * ESA_MF_RESTRICT const plcp_leaf_link = matchfinder_ctx->plcp_leaf_link;
        const uint64_t reference = plcp_leaf_link[position];

        if (reference != 0 && reference == plcp_leaf_link[position - 1] && reference == plcp_leaf_link[position + 1] && reference == plcp_leaf_link[position + 2])
        {
            esa_matchfinder_update_path(matchfinder_ctx->sa_parent_link, reference, position << ESA_MF_OFFSET_SHIFT);
        }
    }
}

static void esa_matchfinder_pipeline_invalidate(ESA_MF_CONTEXT * matchfinder_ctx, size_t position)
{
    if (matchfinder_ctx->pipeline_levels != 0) { matchfinder_ctx->pipeline_valid_levels = matchfinder_ctx->pipeline_levels; }

    matchfinder_ctx->pipeline_levels      = 0; esa_matchfinder_select(matchfinder_ctx);
    matchfinder_ctx->pipeline_valid_from  = position + ESA_MF_PIPELINE_SIZE;
    matchfinder_ctx->run_from             = (uint64_t)position;
    matchfinder_ctx->run_reference        = (size_t)-1;
    matchfinder_ctx->fast_limit           = 0; esa_matchfinder_select(matchfinder_ctx);
}

ESA_MF_INLINE void esa_matchfinder_pipeline_rebuild(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    const size_t    step      = position + ESA_MF_PIPELINE_SIZE - matchfinder_ctx->pipeline_valid_from;
    const ptrdiff_t reachable = 1 + (ptrdiff_t)(step / ESA_MF_PIPELINE_DISTANCE);
    const ptrdiff_t depth     = matchfinder_ctx->pipeline_valid_levels < ESA_MF_PIPELINE_LEVELS ? (ptrdiff_t)matchfinder_ctx->pipeline_valid_levels : ESA_MF_PIPELINE_LEVELS;

    esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, matchfinder_ctx->sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, reachable < depth ? reachable : depth);
}

static ESA_MF_NOINLINE void esa_matchfinder_pipeline_validate(ESA_MF_CONTEXT * matchfinder_ctx, const size_t next_position)
{
    esa_matchfinder_settle_run(matchfinder_ctx, (uint64_t)next_position);

    matchfinder_ctx->run_from         = (uint64_t)-1;
    matchfinder_ctx->run_reference    = (size_t)-1;
    matchfinder_ctx->run_pending      = 0;
    matchfinder_ctx->pipeline_levels  = matchfinder_ctx->pipeline_valid_levels; esa_matchfinder_select(matchfinder_ctx);

    if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX) { esa_matchfinder_pipeline_fill_tail(matchfinder_ctx, next_position); }
}

static void esa_matchfinder_set_position(ESA_MF_CONTEXT * matchfinder_ctx, size_t position)
{
    matchfinder_ctx->position       = position;
    matchfinder_ctx->fast_limit     = 0; esa_matchfinder_select(matchfinder_ctx);
    matchfinder_ctx->run_reference  = (size_t)-1;
    matchfinder_ctx->run_pending    = 0;
    matchfinder_ctx->skipped        = 0;

    matchfinder_ctx->pipeline_adapt_position = position;
    matchfinder_ctx->pipeline_passed = 0;

    memset(matchfinder_ctx->pipeline_probe, 0, sizeof(matchfinder_ctx->pipeline_probe));

    if (position != (size_t)-1)
    {
        ptrdiff_t nodes = 0;
        for (ptrdiff_t tree = 0; tree < matchfinder_ctx->num_trees; tree += 1) { nodes += matchfinder_ctx->trees[tree].interval_tree_start < matchfinder_ctx->trees[tree].interval_tree_end ? matchfinder_ctx->trees[tree].interval_tree_end - matchfinder_ctx->trees[tree].interval_tree_start : 0; }

        matchfinder_ctx->small_tree = (size_t)nodes * sizeof(uint64_t) <= ESA_MF_PIPELINE_SMALL_TREE_BYTES;
    }

    memset(matchfinder_ctx->prefetch, 0, sizeof(matchfinder_ctx->prefetch));
    esa_matchfinder_pipeline_invalidate(matchfinder_ctx, position);
}

static ESA_MF_CONTEXT * esa_matchfinder_alloc_ctx(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length, int32_t num_threads, const ESA_MF_METHOD_SET * method_set)
{
    num_threads                             = num_threads < ESA_MF_NUM_THREADS_MAX ? num_threads : ESA_MF_NUM_THREADS_MAX;
    max_block_size                          = (max_block_size + ESA_MF_STORAGE_PADDING - 1) & (-ESA_MF_STORAGE_PADDING);

    if ((size_t)max_block_size > ((size_t)PTRDIFF_MAX / sizeof(int32_t) - 3 * ESA_MF_STORAGE_PADDING) / 3) { return NULL; }

    ESA_MF_CONTEXT *    matchfinder_ctx     = (ESA_MF_CONTEXT *)esa_matchfinder_alloc_aligned(sizeof(ESA_MF_CONTEXT), ESA_MF_STORAGE_PADDING);
    int32_t *           esa_storage         = (int32_t *)esa_matchfinder_alloc_aligned((2 * ESA_MF_STORAGE_PADDING + 3 * (size_t)max_block_size) * sizeof(int32_t), ESA_MF_STORAGE_PADDING);

#if defined(ESA_MATCHFINDER_OPENMP) && defined(LIBSAIS_OPENMP)
    void *              libsais_ctx         = libsais_create_ctx_omp(num_threads);
#else
    void *              libsais_ctx         = libsais_create_ctx();
#endif

    if (matchfinder_ctx != NULL && esa_storage != NULL && libsais_ctx != NULL)
    {
        matchfinder_ctx->esa_storage                = esa_storage;
        matchfinder_ctx->libsais_ctx                = libsais_ctx;
        matchfinder_ctx->method_set                 = method_set;

        matchfinder_ctx->block_size                 = -1;
        matchfinder_ctx->max_block_size             = max_block_size;
        matchfinder_ctx->min_match_length           = min_match_length;
        matchfinder_ctx->max_match_length           = max_match_length;
        matchfinder_ctx->num_threads                = num_threads;
        matchfinder_ctx->num_trees                  = 0;
        matchfinder_ctx->pipeline_levels            = ESA_MF_PIPELINE_LEVELS;
        matchfinder_ctx->pipeline_mid_count         = 0;
        matchfinder_ctx->pipeline_deep_count        = 0;
        matchfinder_ctx->pipeline_long_count        = 0;
        matchfinder_ctx->small_tree                 = 0;
        matchfinder_ctx->pipeline_valid_levels      = ESA_MF_PIPELINE_LEVELS;

        matchfinder_ctx->sa_parent_link             = (uint64_t *)(void *)(matchfinder_ctx->esa_storage + ESA_MF_STORAGE_PADDING) + 0 * matchfinder_ctx->max_block_size;
        matchfinder_ctx->plcp_leaf_link             = (uint32_t *)(void *)(matchfinder_ctx->esa_storage + ESA_MF_STORAGE_PADDING) + 2 * matchfinder_ctx->max_block_size;
        matchfinder_ctx->min_match_length_minus_1   = (uint64_t)matchfinder_ctx->min_match_length - 1;

        esa_matchfinder_set_position(matchfinder_ctx, (size_t)-1);

        return matchfinder_ctx;
    }

    libsais_free_ctx(libsais_ctx);

    esa_matchfinder_free_aligned(esa_storage);
    esa_matchfinder_free_aligned(matchfinder_ctx);

    return NULL;
}

static void esa_matchfinder_free_ctx(ESA_MF_CONTEXT * matchfinder_ctx)
{
    if (matchfinder_ctx != NULL)
    {
        libsais_free_ctx(matchfinder_ctx->libsais_ctx);

        esa_matchfinder_free_aligned(matchfinder_ctx->esa_storage);
        esa_matchfinder_free_aligned(matchfinder_ctx);
    }
}

#if defined(ESA_MATCHFINDER_OPENMP)

#if ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_NONE
#define ESA_MF_DIRECT_WINDOW            (64)
#else
#define ESA_MF_DIRECT_WINDOW            (0)
#endif

static ESA_MF_NOINLINE void esa_matchfinder_convert_32u_to_64u(const uint8_t * ESA_MF_RESTRICT T, uint32_t * ESA_MF_RESTRICT S, uint64_t * ESA_MF_RESTRICT D, ptrdiff_t n, ptrdiff_t cap, ptrdiff_t first, ptrdiff_t omp_block_start, ptrdiff_t omp_block_size)
{
    ptrdiff_t i, j;
    if (cap == 0)
    {
        for (i = omp_block_start, j = omp_block_start + omp_block_size; i < j; i += 1) { D[i] = (uint64_t)S[i]; }

        return;
    }

    i = omp_block_start; j = omp_block_start + omp_block_size;
    if (i < j && i + first == 0) { D[i] = (uint64_t)S[i]; i += 1; }
    if (i >= j) { return; }

#if ESA_MF_CPU_FEATURE != ESA_MF_CPU_FEATURE_NONE
    const ptrdiff_t prefetch_distance = 64;

    const uint64_t  cap_bit = cap < ESA_MF_DIRECT_WINDOW ? (uint64_t)1 << cap : 0;
    const ptrdiff_t edge    = n - ESA_MF_DIRECT_WINDOW;
    ptrdiff_t       q       = (ptrdiff_t)S[i - 1];

#if ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_AVX2
    __m256i q0 = _mm256_setzero_si256(), q1 = q0;
    if (q <= edge)
    {
        q0 = _mm256_loadu_si256((const __m256i *)(const void *)&T[q + 0]);
        q1 = _mm256_loadu_si256((const __m256i *)(const void *)&T[q + 32]);
    }
#elif ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_SSE2
    __m128i q0 = _mm_setzero_si128(), q1 = q0, q2 = q0, q3 = q0;
    if (q <= edge)
    {
        q0 = _mm_loadu_si128((const __m128i *)(const void *)&T[q + 0]);
        q1 = _mm_loadu_si128((const __m128i *)(const void *)&T[q + 16]);
        q2 = _mm_loadu_si128((const __m128i *)(const void *)&T[q + 32]);
        q3 = _mm_loadu_si128((const __m128i *)(const void *)&T[q + 48]);
    }
#else
    const uint8x16_t b = vreinterpretq_u8_u64(vdupq_n_u64(0x8040201008040201ull));
    uint8x16_t q0 = vdupq_n_u8(0), q1 = q0, q2 = q0, q3 = q0;
    if (q <= edge)
    {
        q0 = vld1q_u8(&T[q + 0]);
        q1 = vld1q_u8(&T[q + 16]);
        q2 = vld1q_u8(&T[q + 32]);
        q3 = vld1q_u8(&T[q + 48]);
    }
#endif

    for (; i < j; i += 1)
    {
        if (i + prefetch_distance < j)
        {
            ptrdiff_t t = (ptrdiff_t)S[i + prefetch_distance];

            esa_matchfinder_prefetchr(&T[t]);
            esa_matchfinder_prefetchr(&T[t + 63 < n ? t + 63 : n - 1]);
        }

        ptrdiff_t p = (ptrdiff_t)S[i], lcp;

        if (p <= edge && q <= edge)
        {
#if ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_AVX2
            __m256i p0 = _mm256_loadu_si256((const __m256i *)(const void *)&T[p + 0]), p1 = _mm256_loadu_si256((const __m256i *)(const void *)&T[p + 32]);
            uint64_t e = ~((uint64_t)(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(p0, q0)) | ((uint64_t)(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(p1, q1)) << 32)) | cap_bit;
            q0 = p0; q1 = p1;
#elif ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_SSE2
            __m128i p0 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 0]), p1 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 16]);
            __m128i p2 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 32]), p3 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 48]);
            uint64_t e = ~((uint64_t)(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(p0, q0)) | ((uint64_t)(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(p1, q1)) << 16)
                         | ((uint64_t)(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(p2, q2)) << 32) | ((uint64_t)(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(p3, q3)) << 48)) | cap_bit;
            q0 = p0; q1 = p1; q2 = p2; q3 = p3;
#else
            uint8x16_t p0 = vld1q_u8(&T[p + 0]), p1 = vld1q_u8(&T[p + 16]), p2 = vld1q_u8(&T[p + 32]), p3 = vld1q_u8(&T[p + 48]);
            uint8x16_t c  = vpaddq_u8(vpaddq_u8(vandq_u8(vceqq_u8(p0, q0), b), vandq_u8(vceqq_u8(p1, q1), b)), vpaddq_u8(vandq_u8(vceqq_u8(p2, q2), b), vandq_u8(vceqq_u8(p3, q3), b)));
            uint64_t e = ~vgetq_lane_u64(vreinterpretq_u64_u8(vpaddq_u8(c, c)), 0) | cap_bit;
            q0 = p0; q1 = p1; q2 = p2; q3 = p3;
#endif
            lcp = esa_matchfinder_ctz64(e | 0x8000000000000000ull) + (e == 0);
        }
        else
        {
            lcp = esa_matchfinder_compute_lcp_direct(T, n, p, q, cap);

            if (p <= edge)
            {
#if ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_AVX2
                q0 = _mm256_loadu_si256((const __m256i *)(const void *)&T[p + 0]); q1 = _mm256_loadu_si256((const __m256i *)(const void *)&T[p + 32]);
#elif ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_SSE2
                q0 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 0]); q1 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 16]); q2 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 32]); q3 = _mm_loadu_si128((const __m128i *)(const void *)&T[p + 48]);
#else
                q0 = vld1q_u8(&T[p + 0]); q1 = vld1q_u8(&T[p + 16]); q2 = vld1q_u8(&T[p + 32]); q3 = vld1q_u8(&T[p + 48]);
#endif
            }
            else
            {
#if ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_AVX2
                q0 = _mm256_setzero_si256(); q1 = q0;
#elif ESA_MF_CPU_FEATURE >= ESA_MF_CPU_FEATURE_SSE2
                q0 = _mm_setzero_si128(); q1 = q0; q2 = q0; q3 = q0;
#else
                q0 = vdupq_n_u8(0); q1 = q0; q2 = q0; q3 = q0;
#endif
            }
        }

        q = p;

        D[i] = (uint64_t)p + ((uint64_t)lcp << 32);
    }
#else
    for (; i < j; i += 1)
    {
        ptrdiff_t p = (ptrdiff_t)S[i];

        D[i] = (uint64_t)p + ((uint64_t)esa_matchfinder_compute_lcp_direct(T, n, p, (ptrdiff_t)S[i - 1], cap) << 32);
    }
#endif
}

static void esa_matchfinder_convert_inplace_32u_to_64u(uint32_t * ESA_MF_RESTRICT V, const uint32_t * ESA_MF_RESTRICT plcp_leaf_link, ptrdiff_t cap, ptrdiff_t omp_block_start, ptrdiff_t omp_block_size)
{
    ptrdiff_t i, j;
    for (i = omp_block_start + omp_block_size - 1, j = omp_block_start; i >= j; i -= 1)
    {
        uint32_t p = V[i];

        uint64_t entry = (uint64_t)p + (cap == 0 ? 0 : (uint64_t)plcp_leaf_link[p] << 32);

        memcpy(&V[i + i], &entry, sizeof(uint64_t));
    }
}

static void esa_matchfinder_convert_inplace_32u_to_64u_omp(const uint8_t * ESA_MF_RESTRICT T, uint32_t * ESA_MF_RESTRICT V, uint32_t * ESA_MF_RESTRICT plcp_leaf_link, ptrdiff_t n, ptrdiff_t cap, ptrdiff_t num_threads)
{
    ptrdiff_t m = n, tail = n;

    while (tail >= 65536) { tail -= tail >> 1; }

    while (m >= 65536)
    {
        ptrdiff_t block_size = m >> 1; m -= block_size;

#if defined(ESA_MATCHFINDER_OPENMP)
        #pragma omp parallel num_threads(num_threads) if(num_threads > 1)
#endif
        {
#if defined(ESA_MATCHFINDER_OPENMP)
            ptrdiff_t omp_thread_num      = omp_get_thread_num();
            ptrdiff_t omp_num_threads     = omp_get_num_threads();
#else
            ESA_MF_UNUSED(num_threads);

            ptrdiff_t omp_thread_num      = 0;
            ptrdiff_t omp_num_threads     = 1;
#endif
            ptrdiff_t omp_block_stride    = (block_size / omp_num_threads) & (-16);
            ptrdiff_t omp_block_start     = omp_thread_num * omp_block_stride;
            ptrdiff_t omp_block_size      = omp_thread_num < omp_num_threads - 1 ? omp_block_stride : block_size - omp_block_start;

            if (m + block_size == n && cap != 0)
            {
                ptrdiff_t omp_page_stride     = (n / omp_num_threads) & (-(ptrdiff_t)ESA_MF_PAGE_CELLS);
                ptrdiff_t omp_page_start      = omp_thread_num * omp_page_stride;
                ptrdiff_t omp_page_end        = omp_thread_num < omp_num_threads - 1 ? omp_page_start + omp_page_stride : n;

                for (ptrdiff_t k = omp_page_start; k < omp_page_end; k += ESA_MF_PAGE_CELLS) { plcp_leaf_link[k] = 0; }

                #pragma omp barrier

                ptrdiff_t omp_tail_stride     = (tail / omp_num_threads) & (-16);
                ptrdiff_t omp_tail_start      = omp_thread_num * omp_tail_stride;
                ptrdiff_t omp_tail_end        = omp_thread_num < omp_num_threads - 1 ? omp_tail_start + omp_tail_stride : tail;

                for (ptrdiff_t k = omp_tail_start; k < omp_tail_end; k += ESA_MF_LOCAL_BUFFER_SIZE)
                {
                    uint64_t  entries[ESA_MF_LOCAL_BUFFER_SIZE];
                    ptrdiff_t entries_count = omp_tail_end - k < ESA_MF_LOCAL_BUFFER_SIZE ? omp_tail_end - k : ESA_MF_LOCAL_BUFFER_SIZE;

                    esa_matchfinder_convert_32u_to_64u(T, V + k, entries, n, cap, k, 0, entries_count);

                    for (ptrdiff_t x = 0; x < entries_count; x += 1) { plcp_leaf_link[(uint32_t)entries[x]] = (uint32_t)(entries[x] >> 32); }
                }
            }

            esa_matchfinder_convert_32u_to_64u(T, ((uint32_t *)(void *)V) + m, ((uint64_t *)(void *)V) + m, n, cap, m, omp_block_start, omp_block_size);
        }
    }

    esa_matchfinder_convert_inplace_32u_to_64u(V, plcp_leaf_link, cap, 0, m);
}

#endif

static void esa_matchfinder_reset_interval_tree(uint64_t * ESA_MF_RESTRICT sa_parent_link, ptrdiff_t omp_block_start, ptrdiff_t omp_block_size)
{
    ptrdiff_t i, j; for (i = omp_block_start, j = omp_block_start + omp_block_size; i < j; i += 1) { sa_parent_link[i] &= (~ESA_MF_OFFSET_MASK); }
}

static void esa_matchfinder_reset_interval_trees_omp(uint64_t * ESA_MF_RESTRICT sa_parent_link, const ESA_MF_TREE_STATE * trees, ptrdiff_t num_trees, ptrdiff_t num_threads)
{
    ptrdiff_t n = 0;

    for (ptrdiff_t tree = 0; tree < num_trees; tree += 1)
    {
        n += trees[tree].interval_tree_start < trees[tree].interval_tree_end ? trees[tree].interval_tree_end - trees[tree].interval_tree_start : 0;
    }

#if defined(ESA_MATCHFINDER_OPENMP)
    #pragma omp parallel num_threads(num_threads) if(num_threads > 1 && n >= 65536)
#endif
    {
#if defined(ESA_MATCHFINDER_OPENMP)
        ptrdiff_t omp_thread_num      = omp_get_thread_num();
        ptrdiff_t omp_num_threads     = omp_get_num_threads();
#else
        ESA_MF_UNUSED(num_threads);
        ESA_MF_UNUSED(n);

        ptrdiff_t omp_thread_num      = 0;
        ptrdiff_t omp_num_threads     = 1;
#endif
        for (ptrdiff_t tree = 0; tree < num_trees; tree += 1)
        {
            ptrdiff_t tree_size = trees[tree].interval_tree_end - trees[tree].interval_tree_start;

            if (tree_size > 0)
            {
                ptrdiff_t omp_block_stride    = (tree_size / omp_num_threads) & (-16);
                ptrdiff_t omp_block_start     = omp_thread_num * omp_block_stride;
                ptrdiff_t omp_block_size      = omp_thread_num < omp_num_threads - 1 ? omp_block_stride : tree_size - omp_block_start;

                esa_matchfinder_reset_interval_tree(sa_parent_link + trees[tree].interval_tree_start, omp_block_start, omp_block_size);
            }
        }
    }
}

static void esa_matchfinder_fast_forward
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    target_position
)
{
    const uint64_t  prefetch_distance   = 64;
    uint64_t        position            = target_position - 1;

    sa_parent_link[0] = ESA_MF_OFFSET_MASK;

    for (; position >= prefetch_distance; position -= 1)
    {
        esa_matchfinder_prefetchr(&plcp_leaf_link[(ptrdiff_t)position - 2 * (ptrdiff_t)prefetch_distance]);
        esa_matchfinder_prefetchw(&sa_parent_link[plcp_leaf_link[position - prefetch_distance]]);

        const uint64_t offset           = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        uint64_t reference              = plcp_leaf_link[position];
        uint64_t interval               = sa_parent_link[reference];

        while ((interval & ESA_MF_OFFSET_MASK) == 0)
        {
            sa_parent_link[reference]   = interval + offset;
            reference                   = (uint32_t)interval;
            interval                    = sa_parent_link[reference];
        }
    }

    for (; position > 0; position -= 1)
    {
        const uint64_t offset           = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        uint64_t reference              = plcp_leaf_link[position];
        uint64_t interval               = sa_parent_link[reference];

        while ((interval & ESA_MF_OFFSET_MASK) == 0)
        {
            sa_parent_link[reference]   = interval + offset;
            reference                   = (uint32_t)interval;
            interval                    = sa_parent_link[reference];
        }
    }

    sa_parent_link[0] = 0;
}

#if defined(ESA_MATCHFINDER_OPENMP)

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_tail
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   i,
    uint64_t * ESA_MF_RESTRICT  stack,
    uint64_t                    top_interval,
    uint64_t                    next_interval_index,
    ptrdiff_t                   direct
)
{
    const ptrdiff_t             prefetch_distance       = 64;

    for (; i >= omp_block_start; i -= 1)
    {
        esa_matchfinder_prefetchr(&sa_parent_link[i - 2 * prefetch_distance > -ESA_MF_STORAGE_PADDING / 2 ? i - 2 * prefetch_distance : -ESA_MF_STORAGE_PADDING / 2]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  (uint32_t)sa_parent_link[i];
        uint64_t next_lcp                   =  (direct ? (sa_parent_link[i] >> 32) : (uint64_t)plcp_leaf_link[next_pos]) - min_match_length;

        if ((int64_t)next_lcp < 0)          {  next_lcp = 0; }
        if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  top_interval >> ESA_MF_LCP_SHIFT;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;
            
            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;
            
            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }
    }

    return (ptrdiff_t)(next_interval_index + 1);
}

static ptrdiff_t esa_matchfinder_build_interval_tree
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH];

    const ptrdiff_t             prefetch_distance       = 64;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals;
    uint64_t                    top_interval            = stack[0] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    ahead_lcp_1             = 0;
    uint64_t                    ahead_lcp_2             = 0;
    uint64_t                    prev_lcp                = 0;

    if (i >= omp_block_start + prefetch_distance)
    {
        ahead_lcp_1                         =  (uint64_t)plcp_leaf_link[sa_parent_link[i]] - min_match_length;

        if ((int64_t)ahead_lcp_1 < 0)       {  ahead_lcp_1 = 0; }
        if (ahead_lcp_1 > max_match_length) {  ahead_lcp_1 = max_match_length; }

        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[sa_parent_link[i - 1]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }
    }

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&sa_parent_link[i - 2 * prefetch_distance]);

        esa_matchfinder_prefetchw(&plcp_leaf_link[sa_parent_link[i - prefetch_distance]]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  sa_parent_link[i];
        uint64_t next_lcp                   =  ahead_lcp_1;

        ahead_lcp_1                         =  ahead_lcp_2;
        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[sa_parent_link[i - 2]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_tail(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index, 0);
}

static ptrdiff_t esa_matchfinder_build_interval_tree_direct
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH];

    const ptrdiff_t             prefetch_distance       = 64;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals;
    uint64_t                    top_interval            = stack[0] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    ahead_lcp_1             = 0;
    uint64_t                    ahead_lcp_2             = 0;
    uint64_t                    prev_lcp                = 0;

    if (i >= omp_block_start + prefetch_distance)
    {
        ahead_lcp_1                         =  (sa_parent_link[i] >> 32) - min_match_length;

        if ((int64_t)ahead_lcp_1 < 0)       {  ahead_lcp_1 = 0; }
        if (ahead_lcp_1 > max_match_length) {  ahead_lcp_1 = max_match_length; }

        ahead_lcp_2                         =  (sa_parent_link[i - 1] >> 32) - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }
    }

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&sa_parent_link[i - 2 * prefetch_distance]);

        esa_matchfinder_prefetchw(&plcp_leaf_link[(uint32_t)sa_parent_link[i - prefetch_distance]]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  (uint32_t)sa_parent_link[i];
        uint64_t next_lcp                   =  ahead_lcp_1;

        ahead_lcp_1                         =  ahead_lcp_2;
        ahead_lcp_2                         =  (sa_parent_link[i - 2] >> 32) - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_tail(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index, 1);
}

#endif

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   i,
    uint64_t * ESA_MF_RESTRICT  stack,
    uint64_t                    top_interval,
    uint64_t                    next_interval_index
)
{
    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;

    for (; i >= omp_block_start; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        uint64_t next_lcp                   =  (uint64_t)plcp_leaf_link[next_pos] - min_match_length;

        if ((int64_t)next_lcp < 0)          {  next_lcp = 0; }
        if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  top_interval >> ESA_MF_LCP_SHIFT;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }
    }

    return (ptrdiff_t)(next_interval_index + 1);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH];

    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals;
    uint64_t                    top_interval            = stack[0] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    ahead_lcp_1             = 0;
    uint64_t                    ahead_lcp_2             = 0;
    uint64_t                    prev_lcp                = 0;

    if (i >= omp_block_start + prefetch_distance)
    {
        ahead_lcp_1                         =  (uint64_t)plcp_leaf_link[SA[i]] - min_match_length;

        if ((int64_t)ahead_lcp_1 < 0)       {  ahead_lcp_1 = 0; }
        if (ahead_lcp_1 > max_match_length) {  ahead_lcp_1 = max_match_length; }

        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[SA[i - 1]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }
    }

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);

        esa_matchfinder_prefetchw(&plcp_leaf_link[SA[i - prefetch_distance]]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        uint64_t next_lcp                   =  ahead_lcp_1;

        ahead_lcp_1                         =  ahead_lcp_2;
        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[SA[i - 2]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u_unpredictable
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH + 4];

    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals + 2;
    uint64_t                    top_interval            = stack[0] = stack[-1] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    ahead_lcp_1             = 0;
    uint64_t                    ahead_lcp_2             = 0;
    uint64_t                    prev_lcp                = 0;

    if (i >= omp_block_start + prefetch_distance)
    {
        ahead_lcp_1                         =  (uint64_t)plcp_leaf_link[SA[i]] - min_match_length;

        if ((int64_t)ahead_lcp_1 < 0)       {  ahead_lcp_1 = 0; }
        if (ahead_lcp_1 > max_match_length) {  ahead_lcp_1 = max_match_length; }

        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[SA[i - 1]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }
    }

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);

        esa_matchfinder_prefetchw(&plcp_leaf_link[SA[i - prefetch_distance]]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        uint64_t next_lcp                   =  ahead_lcp_1;

        ahead_lcp_1                         =  ahead_lcp_2;
        ahead_lcp_2                         =  (uint64_t)plcp_leaf_link[SA[i - 2]] - min_match_length;

        if ((int64_t)ahead_lcp_2 < 0)       {  ahead_lcp_2 = 0; }
        if (ahead_lcp_2 > max_match_length) {  ahead_lcp_2 = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        uint64_t closed_interval_1          =  top_interval;
        uint64_t under_interval_1           =  stack[-1];
        uint64_t popped_1                   =  next_lcp < prev_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)esa_matchfinder_select_unpredictable_64u(next_lcp > prev_lcp, next_interval, top_interval);

        top_interval                        =  esa_matchfinder_select_unpredictable_64u(popped_1, under_interval_1, top_interval);
        stack                               -= popped_1;

        top_interval_lcp                    =  top_interval >> ESA_MF_LCP_SHIFT;
        uint64_t pushed_1                   =  next_lcp > top_interval_lcp;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_unpredictable_64u(pushed_1, next_interval, top_interval);
        next_interval_index                 -= pushed_1;
        stack                               += pushed_1;

        uint64_t * parent_1                 =  (uint64_t *)(uintptr_t)esa_matchfinder_select_unpredictable_64u(popped_1, (uint64_t)(uintptr_t)&sa_parent_link[(uint32_t)closed_interval_1], (uint64_t)(uintptr_t)&intervals[0]);
        parent_1[0]                         =  (uint32_t)top_interval + (closed_interval_1 & ESA_MF_LCP_MASK);

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH];

    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals;
    uint64_t                    top_interval            = stack[0] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    prev_lcp                = 0;

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);

        esa_matchfinder_prefetchw(&plcp_leaf_link[SA[i - prefetch_distance]]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        uint64_t next_lcp                   =  (uint64_t)plcp_leaf_link[next_pos] - min_match_length;

        if ((int64_t)next_lcp <= 0)         {  next_lcp = 0; }
        if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        if (next_lcp == top_interval_lcp)
        {
            plcp_leaf_link[next_pos]        =  (uint32_t)top_interval;
            continue;
        }

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_compute_unpredictable_sample
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   n,
    ptrdiff_t *                 fall_misses
)
{
    uint8_t counters[1 << ESA_MF_UNPREDICTABLE_HISTORY];

    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    ptrdiff_t                   samples                 = (n >> 7) < ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH ? (n >> 7) : ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   runs                    = samples / ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   misses                  = 0;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    memset(counters, 1, sizeof(counters));

    for (ptrdiff_t run = 1; run <= runs; run += 1)
    {
        ptrdiff_t i         = ESA_MF_UNPREDICTABLE_RUN_LENGTH + (ptrdiff_t)(((uint64_t)(uint32_t)((uint32_t)run * ESA_MF_UNPREDICTABLE_GOLDEN_32) * (uint64_t)(n - 2 * ESA_MF_UNPREDICTABLE_RUN_LENGTH)) >> 32);
        uint64_t prev_lcp   = (uint64_t)plcp_leaf_link[SA[i + 1]] - min_match_length;
        uint32_t history    = 0;

        if ((int64_t)prev_lcp < 0)          {  prev_lcp = 0; }
        if (prev_lcp > max_match_length)    {  prev_lcp = max_match_length; }

        for (ptrdiff_t t = 0; t < ESA_MF_UNPREDICTABLE_RUN_LENGTH; t += 1, i -= 1)
        {
            uint64_t next_lcp = (uint64_t)plcp_leaf_link[SA[i]] - min_match_length;

            if ((int64_t)next_lcp < 0)          {  next_lcp = 0; }
            if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

            uint32_t fall       = next_lcp < prev_lcp;
            uint8_t * counter   = &counters[history & ((1 << ESA_MF_UNPREDICTABLE_HISTORY) - 1)];

            misses              += (t >= ESA_MF_UNPREDICTABLE_RUN_LENGTH / 2) & ((uint32_t)(counter[0] >> 1) != fall);
            counter[0]          = (uint8_t)(fall ? (counter[0] < 3 ? counter[0] + 1 : 3) : (counter[0] > 0 ? counter[0] - 1 : 0));
            history             = (history << 1) | fall;
            prev_lcp            = next_lcp;
        }
    }

    fall_misses[0] = misses;

    return ESA_MF_UNPREDICTABLE_MISS_COST * misses > ESA_MF_UNPREDICTABLE_STEP_COST * runs * (ESA_MF_UNPREDICTABLE_RUN_LENGTH / 2);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_compute_equal_lcp_sample
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   n,
    ptrdiff_t                   fall_misses
)
{
    uint8_t counters[1 << ESA_MF_UNPREDICTABLE_HISTORY];

    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    ptrdiff_t                   samples                 = (n >> 7) < ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH ? (n >> 7) : ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   runs                    = samples / ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   equal                   = 0;
    ptrdiff_t                   misses                  = 0;
    ptrdiff_t                   entries                 = 0;
    ptrdiff_t                   matches                 = 0;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    memset(counters, 1, sizeof(counters));

    for (ptrdiff_t run = 1; run <= runs; run += 1)
    {
        ptrdiff_t i         = ESA_MF_UNPREDICTABLE_RUN_LENGTH + (ptrdiff_t)(((uint64_t)(uint32_t)((uint32_t)run * ESA_MF_UNPREDICTABLE_GOLDEN_32) * (uint64_t)(n - 2 * ESA_MF_UNPREDICTABLE_RUN_LENGTH)) >> 32);
        uint64_t prev_lcp   = (uint64_t)plcp_leaf_link[SA[i + 1]] - min_match_length;
        uint32_t history    = 0;

        if ((int64_t)prev_lcp < 0)          {  prev_lcp = 0; }
        if (prev_lcp > max_match_length)    {  prev_lcp = max_match_length; }

        for (ptrdiff_t t = 0; t < ESA_MF_UNPREDICTABLE_RUN_LENGTH; t += 1, i -= 1)
        {
            uint64_t next_lcp = (uint64_t)plcp_leaf_link[SA[i]] - min_match_length;

            if ((int64_t)next_lcp < 0)          {  next_lcp = 0; }
            if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

            uint32_t same       = next_lcp == prev_lcp;
            uint8_t * counter   = &counters[history & ((1 << ESA_MF_UNPREDICTABLE_HISTORY) - 1)];

            equal               += (t >= ESA_MF_UNPREDICTABLE_RUN_LENGTH / 2) & same;
            misses              += (t >= ESA_MF_UNPREDICTABLE_RUN_LENGTH / 2) & ((uint32_t)(counter[0] >> 1) != same);
            counter[0]          = (uint8_t)(same ? (counter[0] < 3 ? counter[0] + 1 : 3) : (counter[0] > 0 ? counter[0] - 1 : 0));
            history             = (history << 1) | same;
            prev_lcp            = next_lcp;

            if (i >= prefetch_distance)
            {
                uint32_t page_0 = SA[i] & (ESA_MF_PAGE_CELLS - 1);
                uint32_t page_1 = SA[i - 1] & (ESA_MF_PAGE_CELLS - 1);
                uint32_t page_2 = SA[i - 2] & (ESA_MF_PAGE_CELLS - 1);
                uint32_t page_p = SA[i - prefetch_distance] & (ESA_MF_PAGE_CELLS - 1);

                entries         += 1;
                matches         += (page_0 == page_1 || page_0 == page_2) && (page_p == page_0 || page_p == page_1);
            }
        }
    }

    return ESA_MF_EQUAL_LCP_STEP_GAIN * equal > ESA_MF_UNPREDICTABLE_MISS_COST * (misses + fall_misses) && !(ESA_MF_UNPREDICTABLE_MISS_COST * matches > ESA_MF_EQUAL_LCP_STEP_GAIN * (entries - matches));
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_compute_direct_lcp_sample
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    const uint8_t * ESA_MF_RESTRICT T,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   n
)
{
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    ptrdiff_t                   samples                 = (n >> 7) < ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH ? (n >> 7) : ESA_MF_UNPREDICTABLE_RUNS * ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   runs                    = samples / ESA_MF_UNPREDICTABLE_RUN_LENGTH;
    ptrdiff_t                   pairs                   = runs * (ESA_MF_UNPREDICTABLE_RUN_LENGTH + 1);
    ptrdiff_t                   long_pairs              = 0;
    ptrdiff_t                   fall_misses             = 0;

    if (max_match_length * 2 > (uint64_t)runs * sizeof(uint64_t))
    {
        return ESA_MF_BUILDER_SAMPLE;
    }

    for (ptrdiff_t i = 0; i < n; i += ESA_MF_PAGE_CELLS) { plcp_leaf_link[i] = 0; }

    for (ptrdiff_t run = 1; run <= runs; run += 1)
    {
        ptrdiff_t i         = ESA_MF_UNPREDICTABLE_RUN_LENGTH + (ptrdiff_t)(((uint64_t)(uint32_t)((uint32_t)run * ESA_MF_UNPREDICTABLE_GOLDEN_32) * (uint64_t)(n - 2 * ESA_MF_UNPREDICTABLE_RUN_LENGTH)) >> 32);

        for (ptrdiff_t j = i + 1; j > i - ESA_MF_UNPREDICTABLE_RUN_LENGTH; j -= 1)
        {
            ptrdiff_t p     = (ptrdiff_t)SA[j];
            ptrdiff_t q     = (ptrdiff_t)SA[j - 1];
            ptrdiff_t lcp;

            if (n - (p > q ? p : q) >= (ptrdiff_t)sizeof(uint64_t))
            {
                uint64_t a, b; memcpy(&a, &T[p], sizeof(uint64_t)); memcpy(&b, &T[q], sizeof(uint64_t));

                lcp         = a != b ? esa_matchfinder_equal_bytes64(a ^ b) : (ptrdiff_t)sizeof(uint64_t) + esa_matchfinder_compute_lcp_direct(T, n, p + (ptrdiff_t)sizeof(uint64_t), q + (ptrdiff_t)sizeof(uint64_t), (ptrdiff_t)max_match_length - (ptrdiff_t)sizeof(uint64_t));
            }
            else
            {
                lcp         = esa_matchfinder_compute_lcp_direct(T, n, p, q, (ptrdiff_t)max_match_length);
            }

            long_pairs      += lcp >= (ptrdiff_t)sizeof(uint64_t);

            if ((uint64_t)long_pairs * max_match_length > (uint64_t)pairs * sizeof(uint64_t))
            {
                return ESA_MF_BUILDER_SAMPLE;
            }

            plcp_leaf_link[SA[j]] = (uint32_t)lcp;
        }
    }

    if (esa_matchfinder_compute_unpredictable_sample(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, n, &fall_misses))
    {
        return ESA_MF_BUILDER_UNPREDICTABLE;
    }

    return esa_matchfinder_compute_equal_lcp_sample(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, n, fall_misses) ? ESA_MF_BUILDER_EQUAL_LCP_DIRECT : ESA_MF_BUILDER_INPLACE;
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_direct
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    const uint8_t * ESA_MF_RESTRICT T,
    ptrdiff_t                   n,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   i,
    uint64_t * ESA_MF_RESTRICT  stack,
    uint64_t                    top_interval,
    uint64_t                    next_interval_index
)
{
    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    const ptrdiff_t             cap                     = (ptrdiff_t)(max_match_length + min_match_length);

    for (; i >= omp_block_start; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        ptrdiff_t direct_lcp                =  0;

        if (i > 0)
        {
            ptrdiff_t prev_pos              =  (ptrdiff_t)SA[i - 1];

            if (n - ((ptrdiff_t)next_pos > prev_pos ? (ptrdiff_t)next_pos : prev_pos) >= (ptrdiff_t)sizeof(uint64_t))
            {
                uint64_t a, b; memcpy(&a, &T[next_pos], sizeof(uint64_t)); memcpy(&b, &T[prev_pos], sizeof(uint64_t));

                direct_lcp                  =  a != b ? esa_matchfinder_equal_bytes64(a ^ b) : (ptrdiff_t)sizeof(uint64_t) + esa_matchfinder_compute_lcp_direct(T, n, (ptrdiff_t)next_pos + (ptrdiff_t)sizeof(uint64_t), prev_pos + (ptrdiff_t)sizeof(uint64_t), cap - (ptrdiff_t)sizeof(uint64_t));
            }
            else
            {
                direct_lcp                  =  esa_matchfinder_compute_lcp_direct(T, n, (ptrdiff_t)next_pos, prev_pos, cap);
            }
        }

        uint64_t next_lcp                   =  (uint64_t)direct_lcp - min_match_length;

        if ((int64_t)next_lcp < 0)          {  next_lcp = 0; }
        if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  top_interval >> ESA_MF_LCP_SHIFT;

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }
    }

    return (ptrdiff_t)(next_interval_index + 1);
}

static ESA_MF_NOINLINE ptrdiff_t esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_direct
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    const uint8_t * ESA_MF_RESTRICT T,
    ptrdiff_t                   n,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size
)
{
    uint64_t intervals[2 * ESA_MF_MAX_MATCH_LENGTH];

    const ptrdiff_t             prefetch_distance       = 64;
    const uint32_t *            SA                      = (const uint32_t *)(const void *)sa_parent_link;
    uint64_t * ESA_MF_RESTRICT  stack                   = intervals;
    uint64_t                    top_interval            = stack[0] = 0;
    uint64_t                    next_interval_index     = (uint64_t)(omp_block_start + omp_block_size - 1);
    ptrdiff_t                   i                       = omp_block_start + omp_block_size - 1;

    const ptrdiff_t             cap                     = (ptrdiff_t)max_match_length;

    min_match_length -= 1;
    max_match_length -= min_match_length;

    uint64_t                    prev_lcp                = 0;

    for (; i >= omp_block_start + prefetch_distance; i -= 1)
    {
        esa_matchfinder_prefetchr(&SA[i - 2 * prefetch_distance]);

        {
            ptrdiff_t t = (ptrdiff_t)SA[i - prefetch_distance];

            esa_matchfinder_prefetchr(&T[t]);
            esa_matchfinder_prefetchr(&T[t + 63 < n ? t + 63 : n - 1]);
            esa_matchfinder_prefetchw(&plcp_leaf_link[t]);
        }
        esa_matchfinder_prefetchw(&sa_parent_link[(ptrdiff_t)next_interval_index - prefetch_distance]);

        uint64_t next_pos                   =  SA[i];
        ptrdiff_t prev_pos                  =  (ptrdiff_t)SA[i - 1];
        ptrdiff_t direct_lcp;

        if (n - ((ptrdiff_t)next_pos > prev_pos ? (ptrdiff_t)next_pos : prev_pos) >= (ptrdiff_t)sizeof(uint64_t))
        {
            uint64_t a, b; memcpy(&a, &T[next_pos], sizeof(uint64_t)); memcpy(&b, &T[prev_pos], sizeof(uint64_t));

            direct_lcp                      =  a != b ? esa_matchfinder_equal_bytes64(a ^ b) : (ptrdiff_t)sizeof(uint64_t) + esa_matchfinder_compute_lcp_direct(T, n, (ptrdiff_t)next_pos + (ptrdiff_t)sizeof(uint64_t), prev_pos + (ptrdiff_t)sizeof(uint64_t), cap - (ptrdiff_t)sizeof(uint64_t));
        }
        else
        {
            direct_lcp                      =  esa_matchfinder_compute_lcp_direct(T, n, (ptrdiff_t)next_pos, prev_pos, cap);
        }

        uint64_t next_lcp                   =  (uint64_t)direct_lcp - min_match_length;

        if ((int64_t)next_lcp <= 0)         {  next_lcp = 0; }
        if (next_lcp > max_match_length)    {  next_lcp = max_match_length; }

        uint64_t next_interval              =  (next_lcp << ESA_MF_LCP_SHIFT) + next_interval_index;
        uint64_t top_interval_lcp           =  prev_lcp;

        if (next_lcp == top_interval_lcp)
        {
            plcp_leaf_link[next_pos]        =  (uint32_t)top_interval;
            continue;
        }

        stack[1]                            =  next_interval;
        top_interval                        =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
        next_interval_index                 -= next_lcp > top_interval_lcp;
        stack                               += next_lcp > top_interval_lcp;

        plcp_leaf_link[next_pos]            =  (uint32_t)top_interval;

        while (next_lcp < top_interval_lcp)
        {
            uint64_t closed_interval        =  top_interval;

            stack                           =  stack - 1;
            top_interval                    =  stack[0];
            top_interval_lcp                =  top_interval >> ESA_MF_LCP_SHIFT;

            stack[1]                        =  next_interval;
            top_interval                    =  esa_matchfinder_select_64u(next_lcp > top_interval_lcp, next_interval, top_interval);
            next_interval_index             -= next_lcp > top_interval_lcp;
            stack                           += next_lcp > top_interval_lcp;

            sa_parent_link[(uint32_t)closed_interval] = (uint32_t)top_interval + (closed_interval & ESA_MF_LCP_MASK);
        }

        prev_lcp                            =  next_lcp;
    }

    return esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_direct(sa_parent_link, plcp_leaf_link, T, n, min_match_length, max_match_length, omp_block_start, i, stack, top_interval, next_interval_index);
}

#if defined(ESA_MATCHFINDER_OPENMP)

static ptrdiff_t esa_matchfinder_find_breakpoint
(
    const uint8_t * ESA_MF_RESTRICT T,
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    ptrdiff_t                   n,
    uint32_t                    min_match_length,
    ptrdiff_t                   omp_block_start,
    ptrdiff_t                   omp_block_size,
    ptrdiff_t                   direct
)
{
    ptrdiff_t lo = omp_block_start, hi = omp_block_start + omp_block_size - 1, key = (ptrdiff_t)(uint32_t)sa_parent_link[hi];

    if ((direct ? (sa_parent_link[hi] >> 32) : (uint64_t)plcp_leaf_link[sa_parent_link[hi]]) < min_match_length)
    {
        return hi;
    }

    while (lo < hi)
    {
        ptrdiff_t mid = lo + ((hi - lo) >> 1);

        if (esa_matchfinder_compute_lcp_direct(T, n, (ptrdiff_t)(uint32_t)sa_parent_link[mid], key, (ptrdiff_t)min_match_length) == (ptrdiff_t)min_match_length) { hi = mid; } else { lo = mid + 1; }
    }

    return (direct ? (sa_parent_link[lo] >> 32) : (uint64_t)plcp_leaf_link[sa_parent_link[lo]]) < min_match_length ? lo : -1;
}

static int esa_matchfinder_compare_range_size(const void * a, const void * b)
{
    ptrdiff_t a_size = ((const ESA_MF_TREE_STATE *)a)->interval_tree_end - ((const ESA_MF_TREE_STATE *)a)->interval_tree_start;
    ptrdiff_t b_size = ((const ESA_MF_TREE_STATE *)b)->interval_tree_end - ((const ESA_MF_TREE_STATE *)b)->interval_tree_start;

    return (a_size < b_size) - (a_size > b_size);
}

static ESA_MF_NOINLINE void esa_matchfinder_build_interval_trees_largest_first
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    const uint8_t * ESA_MF_RESTRICT T,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   n,
    ptrdiff_t                   omp_thread_num,
    ptrdiff_t                   omp_num_threads,
    ESA_MF_TREE_STATE *         trees,
    ptrdiff_t *                 num_trees,
    ptrdiff_t *                 next_range,
    ptrdiff_t                   cap
)
{
    ptrdiff_t num_ranges = ESA_MF_TREES_PER_THREAD * omp_num_threads, range_stride = (n / num_ranges) & (-16), range;

    for (range = omp_thread_num; range < num_ranges - 1; range += omp_num_threads)
    {
        trees[range].interval_tree_end = esa_matchfinder_find_breakpoint(T, sa_parent_link, plcp_leaf_link, n, (uint32_t)min_match_length, range * range_stride, range_stride, cap != 0);
    }

    #pragma omp barrier

    #pragma omp single
    {
        ptrdiff_t range_start = 0;

        trees[num_ranges - 1].interval_tree_end = n;

        for (range = 0; range < num_ranges; range += 1)
        {
            if (trees[range].interval_tree_end == -1) { trees[range].interval_tree_end = range_start; }

            trees[range].interval_tree_start = range_start;
            range_start = trees[range].interval_tree_end;
        }

        qsort(trees, (size_t)num_ranges, sizeof(ESA_MF_TREE_STATE), esa_matchfinder_compare_range_size);

        *num_trees = num_ranges;
    }

    for (;;)
    {
        #pragma omp critical(esa_matchfinder_build_interval_trees_largest_first)
        {
            range = (*next_range)++;
        }

        if (range >= num_ranges) { break; }

        if (trees[range].interval_tree_start < trees[range].interval_tree_end)
        {
            trees[range].interval_tree_start = cap == 0
                ? esa_matchfinder_build_interval_tree(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, trees[range].interval_tree_start, trees[range].interval_tree_end - trees[range].interval_tree_start)
                : esa_matchfinder_build_interval_tree_direct(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, trees[range].interval_tree_start, trees[range].interval_tree_end - trees[range].interval_tree_start);
        }
    }
}

#endif

static ptrdiff_t esa_matchfinder_build_interval_tree_omp
(
    uint64_t * ESA_MF_RESTRICT  sa_parent_link,
    uint32_t * ESA_MF_RESTRICT  plcp_leaf_link,
    const uint8_t * ESA_MF_RESTRICT T,
    uint64_t                    min_match_length,
    uint64_t                    max_match_length,
    ptrdiff_t                   n,
    ptrdiff_t                   builder,
    ptrdiff_t                   num_threads,
    ESA_MF_TREE_STATE *         trees
)
{
#if defined(ESA_MATCHFINDER_OPENMP)
    ptrdiff_t breakpoints[ESA_MF_NUM_THREADS_MAX];

    for (ptrdiff_t thread = 0; thread < num_threads; thread += 1)
    {
        trees[thread].interval_tree_start = 0;
        trees[thread].interval_tree_end   = 0;
    }

    if (num_threads == 1 || n < 65536)
#else
    ESA_MF_UNUSED(num_threads);
#endif
    {
        ptrdiff_t fall_misses = 0;

        trees[0].interval_tree_end   = n;

        if (builder == ESA_MF_BUILDER_EQUAL_LCP_DIRECT)
        {
            trees[0].interval_tree_start = esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_direct(
                sa_parent_link,
                plcp_leaf_link,
                T,
                n,
                min_match_length,
                max_match_length,
                0,
                n);
        }
        else if (builder == ESA_MF_BUILDER_UNPREDICTABLE || (builder == ESA_MF_BUILDER_SAMPLE && esa_matchfinder_compute_unpredictable_sample(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, n, &fall_misses)))
        {
            trees[0].interval_tree_start = esa_matchfinder_build_interval_tree_inplace_32u_to_64u_unpredictable(
                sa_parent_link,
                plcp_leaf_link,
                min_match_length,
                max_match_length,
                0,
                n);
        }
        else if (builder == ESA_MF_BUILDER_SAMPLE && esa_matchfinder_compute_equal_lcp_sample(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, n, fall_misses))
        {
            trees[0].interval_tree_start = esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp(
                sa_parent_link,
                plcp_leaf_link,
                min_match_length,
                max_match_length,
                0,
                n);
        }
        else
        {
            trees[0].interval_tree_start = esa_matchfinder_build_interval_tree_inplace_32u_to_64u(
                sa_parent_link,
                plcp_leaf_link,
                min_match_length,
                max_match_length,
                0,
                n);
        }

        sa_parent_link[0] = 0;

        return 1;
    }

#if defined(ESA_MATCHFINDER_OPENMP)
    ptrdiff_t cap = max_match_length <= ESA_MF_DIRECT_WINDOW && n / num_threads >= 65536 ? (ptrdiff_t)max_match_length : 0;

    esa_matchfinder_convert_inplace_32u_to_64u_omp(T, (uint32_t *)(void *)sa_parent_link, plcp_leaf_link, n, cap, num_threads);

    ptrdiff_t num_trees = num_threads, next_range = 0;

    #pragma omp parallel num_threads(num_threads) if(num_threads > 1 && n >= 65536)
    {
        ptrdiff_t omp_thread_num      = omp_get_thread_num();
        ptrdiff_t omp_num_threads     = omp_get_num_threads();
        ptrdiff_t omp_block_stride    = (n / omp_num_threads) & (-16);
        ptrdiff_t omp_block_start     = omp_thread_num * omp_block_stride;
        ptrdiff_t omp_block_size      = omp_thread_num < omp_num_threads - 1 ? omp_block_stride : n - omp_block_start;
        ptrdiff_t omp_block_end       = omp_block_start + omp_block_size;

        if (omp_num_threads == 1)
        {
            trees[omp_thread_num].interval_tree_end   = omp_block_end;
            trees[omp_thread_num].interval_tree_start = cap == 0
                ? esa_matchfinder_build_interval_tree(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, omp_block_end - omp_block_start)
                : esa_matchfinder_build_interval_tree_direct(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, omp_block_end - omp_block_start);

            num_trees = 1;
        }
        else
        {
            {
                breakpoints[omp_thread_num] = omp_thread_num < omp_num_threads - 1
                    ? esa_matchfinder_find_breakpoint(T, sa_parent_link, plcp_leaf_link, n, (uint32_t)min_match_length, omp_block_start, omp_block_end - omp_block_start, cap != 0)
                    : n;
            }

            #pragma omp barrier

            ptrdiff_t num_ranges = ESA_MF_TREES_PER_THREAD * omp_num_threads, range, even = 1;

            for (range = 0; range < omp_num_threads - 1; range += 1)
            {
                even &= breakpoints[range] >= (range + 1) * omp_block_stride - n / num_ranges;
            }

            if (even || n / omp_num_threads < 65536)
            {
                if (breakpoints[omp_thread_num] != -1)
                {
                    omp_block_end       = breakpoints[omp_thread_num];
                    omp_block_start     = 0;

                    for (ptrdiff_t thread = omp_thread_num - 1; thread >= 0; thread -= 1)
                    { 
                        if (breakpoints[thread] != -1) { omp_block_start = breakpoints[thread]; break; }
                    }

                    if (omp_block_start < omp_block_end)
                    {
                        trees[omp_thread_num].interval_tree_end   = omp_block_end;
                        trees[omp_thread_num].interval_tree_start = cap == 0
                            ? esa_matchfinder_build_interval_tree(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, omp_block_end - omp_block_start)
                            : esa_matchfinder_build_interval_tree_direct(sa_parent_link, plcp_leaf_link, min_match_length, max_match_length, omp_block_start, omp_block_end - omp_block_start);
                    }
                }
            }
            else
            {
                esa_matchfinder_build_interval_trees_largest_first(sa_parent_link, plcp_leaf_link, T, min_match_length, max_match_length, n, omp_thread_num, omp_num_threads, trees, &num_trees, &next_range, cap);
            }
        }
    }

    {
        sa_parent_link[0] = 0;
    }

    return num_trees;
#endif
}

ESA_MF_ENTRY void ESA_MF_INSTANCE(esa_matchfinder_destroy_)(void * mf)
{
    esa_matchfinder_free_ctx((ESA_MF_CONTEXT *)mf);
}

ESA_MF_ENTRY int32_t ESA_MF_INSTANCE(esa_matchfinder_parse_)(void * mf, const uint8_t * block, int32_t block_size)
{
    ESA_MF_CONTEXT * matchfinder_ctx = (ESA_MF_CONTEXT *)mf;

    if ((matchfinder_ctx == NULL) || (block == NULL) || (block_size < 0) || (block_size > matchfinder_ctx->max_block_size))
    {
        return ESA_MATCHFINDER_BAD_PARAMETER;
    }

    matchfinder_ctx->block_size = block_size;
    memset(matchfinder_ctx->esa_storage + 0 * ESA_MF_STORAGE_PADDING + 0 * matchfinder_ctx->max_block_size + 0 * matchfinder_ctx->block_size, 0, ESA_MF_STORAGE_PADDING * sizeof(int32_t));
    memset(matchfinder_ctx->esa_storage + 1 * ESA_MF_STORAGE_PADDING + 2 * matchfinder_ctx->max_block_size + 1 * matchfinder_ctx->block_size, 0, ESA_MF_STORAGE_PADDING * sizeof(int32_t));

    int32_t result = libsais_ctx(
        matchfinder_ctx->libsais_ctx,
        block,
        (int32_t *)(void *)matchfinder_ctx->sa_parent_link,
        matchfinder_ctx->block_size,
        (2 * matchfinder_ctx->max_block_size) - matchfinder_ctx->block_size,
        NULL);

    if (result == ESA_MATCHFINDER_NO_ERROR)
    {
        ptrdiff_t builder = ESA_MF_BUILDER_SAMPLE;

#if defined(ESA_MATCHFINDER_OPENMP)
        if (matchfinder_ctx->num_threads == 1 || matchfinder_ctx->block_size < 65536)
#endif
        {
            builder = esa_matchfinder_compute_direct_lcp_sample(
                matchfinder_ctx->sa_parent_link,
                matchfinder_ctx->plcp_leaf_link,
                block,
                (uint64_t)matchfinder_ctx->min_match_length,
                (uint64_t)matchfinder_ctx->max_match_length,
                matchfinder_ctx->block_size);
        }

        if (builder != ESA_MF_BUILDER_EQUAL_LCP_DIRECT
#if defined(ESA_MATCHFINDER_OPENMP)
            && (matchfinder_ctx->num_threads == 1 || matchfinder_ctx->block_size / matchfinder_ctx->num_threads < 65536 || matchfinder_ctx->max_match_length > ESA_MF_DIRECT_WINDOW)
#endif
        )
        {
#if defined(ESA_MATCHFINDER_OPENMP) && defined(LIBSAIS_OPENMP)
            result = libsais_plcp_omp(
                block,
                (int32_t *)(void *)matchfinder_ctx->sa_parent_link,
                (int32_t *)(void *)matchfinder_ctx->plcp_leaf_link,
                matchfinder_ctx->block_size,
                matchfinder_ctx->num_threads);
#else
            result = libsais_plcp(
                block,
                (int32_t *)(void *)matchfinder_ctx->sa_parent_link,
                (int32_t *)(void *)matchfinder_ctx->plcp_leaf_link,
                block_size);
#endif
        }

        if (result == ESA_MATCHFINDER_NO_ERROR)
        {
            matchfinder_ctx->num_trees = (int32_t)esa_matchfinder_build_interval_tree_omp(
                matchfinder_ctx->sa_parent_link,
                matchfinder_ctx->plcp_leaf_link,
                block,
                (uint64_t)matchfinder_ctx->min_match_length,
                (uint64_t)matchfinder_ctx->max_match_length,
                matchfinder_ctx->block_size,
                builder,
                matchfinder_ctx->num_threads,
                matchfinder_ctx->trees);

            esa_matchfinder_set_position(matchfinder_ctx, 0);
        }
    }

    return result;
}

ESA_MF_ENTRY int32_t ESA_MF_INSTANCE(esa_matchfinder_get_position_)(void * mf)
{
    return (int32_t)((ESA_MF_CONTEXT *)mf)->position;
}

ESA_MF_ENTRY int32_t ESA_MF_INSTANCE(esa_matchfinder_rewind_)(void * mf, int32_t position)
{
    ESA_MF_CONTEXT * matchfinder_ctx = (ESA_MF_CONTEXT *)mf;

    if ((matchfinder_ctx == NULL) || (position < 0) || (position >= matchfinder_ctx->block_size))
    {
        return ESA_MATCHFINDER_BAD_PARAMETER;
    }

    if (matchfinder_ctx->position != (uint64_t)position || matchfinder_ctx->skipped)
    {
        if (matchfinder_ctx->position != 0)
        {
            esa_matchfinder_reset_interval_trees_omp(
                matchfinder_ctx->sa_parent_link,
                matchfinder_ctx->trees,
                matchfinder_ctx->num_trees,
                matchfinder_ctx->num_threads);
        }

        if (position > 0)
        {
            esa_matchfinder_fast_forward(matchfinder_ctx->sa_parent_link, matchfinder_ctx->plcp_leaf_link, (uint64_t)position);
        }

        esa_matchfinder_set_position(matchfinder_ctx, (size_t)position);
    }

    return ESA_MATCHFINDER_NO_ERROR;
}

#define ESA_MF_NEXT_BEST(_window, _best, _match) ((_window) && (int64_t)(_best) > (int64_t)(_match) ? (_best) : (_match))

#define ESA_MF_INTERVAL_MATCH(_interval) (min_match_length + ((_interval) >> ESA_MF_LCP_SHIFT) + (((_interval) & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)))

#define ESA_MF_EMIT_MATCH(_interval)                                                                                                \
    do                                                                                                                              \
    {                                                                                                                               \
        const uint64_t match = ESA_MF_INTERVAL_MATCH(_interval);                                                                    \
        esa_matchfinder_store_match(next_match, match);                                                                             \
        next_match += (best_match - match) >> 63;                                                                                   \
        best_match = ESA_MF_NEXT_BEST(window, best_match, match);                                                                   \
    } while (0)

#define ESA_MF_TIER_MATCH(_interval, _k)                                                                                            \
    do                                                                                                                              \
    {                                                                                                                               \
        const uint64_t match = ESA_MF_INTERVAL_MATCH(_interval);                                                                    \
        tier_matches[_k] = match;                                                                                                   \
        tier_flags |= (uint32_t)(match > match_cutoff) << (_k);                                                                     \
    } while (0)

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_run(ESA_MF_CONTEXT * ESA_MF_RESTRICT matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t position, uint64_t best_match)
{
    const uint64_t match = esa_matchfinder_step_run(matchfinder_ctx, position);

#if defined(__LITTLE_ENDIAN__) && !defined(__BIG_ENDIAN__)
    if (offsetof(ESA_MATCHFINDER_MATCH, length) == 0 && offsetof(ESA_MATCHFINDER_MATCH, offset) == 4)
    {
        memcpy(next_match, &match, sizeof(match));
    }
    else
#endif
    {
        next_match->length      = (int32_t)(match      );
        next_match->offset      = (int32_t)(match >> 32);
    }

    return next_match + (match > best_match);
}

static ESA_MF_NOINLINE uint64_t esa_matchfinder_find_best_match_run(ESA_MF_CONTEXT * ESA_MF_RESTRICT matchfinder_ctx, uint64_t position, uint64_t match_cutoff)
{
    const uint64_t match = esa_matchfinder_step_run(matchfinder_ctx, position);

    return match > match_cutoff ? match : 0;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_prefetch(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    const uint64_t                                  prefetch_distance   = 4;

    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t * ESA_MF_RESTRICT const                plcp_leaf_link      = matchfinder_ctx->plcp_leaf_link;
    uint64_t * ESA_MF_RESTRICT const                prefetch            = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

    esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position + 8 * prefetch_distance])]);
    esa_matchfinder_prefetchr(&plcp_leaf_link[position + 9 * prefetch_distance]);

    esa_matchfinder_pipeline_rebuild(matchfinder_ctx, position);

    const uint64_t min_match_length = (uint64_t)matchfinder_ctx->min_match_length_minus_1;
    const uint64_t new_offset       = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    uint64_t reference              = plcp_leaf_link[position];

    if (reference != 0 && reference == plcp_leaf_link[position + 1] && position > matchfinder_ctx->run_from && reference == plcp_leaf_link[position - 1])
    {
        next_match                  = esa_matchfinder_find_all_matches_run(matchfinder_ctx, next_match, (uint64_t)position, best_match);
        reference                   = 0;
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];
        const uint64_t match        = min_match_length + (interval >> ESA_MF_LCP_SHIFT) + ((interval & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT));

        esa_matchfinder_store_match(next_match, match);

        next_match                 += match > best_match;
        best_match                  = match > best_match ? match : best_match;

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = interval & ESA_MF_PARENT_MASK;
    }

    if (ESA_MF_UNLIKELY(position + 1 >= matchfinder_ctx->pipeline_valid_from)) { esa_matchfinder_pipeline_validate(matchfinder_ctx, position + 1); }

    return next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_prefetch(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    const uint64_t                                  prefetch_distance   = 4;

    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t * ESA_MF_RESTRICT const                plcp_leaf_link      = matchfinder_ctx->plcp_leaf_link;
    uint64_t * ESA_MF_RESTRICT const                prefetch            = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

    esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position + 8 * prefetch_distance])]);
    esa_matchfinder_prefetchr(&plcp_leaf_link[position + 9 * prefetch_distance]);

    esa_matchfinder_pipeline_rebuild(matchfinder_ctx, position);

    const uint64_t min_match_length = (uint64_t)matchfinder_ctx->min_match_length_minus_1;
    const uint64_t new_offset       = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    uint64_t best_match             = 0;
    uint64_t reference              = plcp_leaf_link[position];

    if (reference != 0 && reference == plcp_leaf_link[position + 1] && position > matchfinder_ctx->run_from && reference == plcp_leaf_link[position - 1])
    {
        best_match                  = esa_matchfinder_find_best_match_run(matchfinder_ctx, (uint64_t)position, match_cutoff);
        reference                   = 0;
    }

    if (reference != 0)
    {
        {
            const uint64_t interval     = sa_parent_link[reference];
                  uint64_t match        = min_match_length + (interval >> ESA_MF_LCP_SHIFT) + ((interval & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT));

            match                       = match > match_cutoff          ? match : best_match;
            best_match                  = best_match == 0               ? match : best_match;

            sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
            reference                   = interval & ESA_MF_PARENT_MASK;
        }

        if (reference != 0)
        {
            {
                const uint64_t interval     = sa_parent_link[reference];
                      uint64_t match        = min_match_length + (interval >> ESA_MF_LCP_SHIFT) + ((interval & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT));

                match                       = match > match_cutoff          ? match : best_match;
                best_match                  = best_match == 0               ? match : best_match;

                sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                reference                   = interval & ESA_MF_PARENT_MASK;
            }

            if (reference != 0)
            {
                {
                    const uint64_t interval     = sa_parent_link[reference];
                          uint64_t match        = min_match_length + (interval >> ESA_MF_LCP_SHIFT) + ((interval & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT));

                    match                       = match > match_cutoff          ? match : best_match;
                    best_match                  = best_match == 0               ? match : best_match;

                    sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                    reference                   = interval & ESA_MF_PARENT_MASK;
                }

                if (reference != 0)
                {
                    if (best_match != 0)
                    {
                        do
                        {
                            {
                                const uint64_t interval     = sa_parent_link[reference];

                                sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                                reference                   = interval & ESA_MF_PARENT_MASK;
                            }
                            {
                                const uint64_t interval     = sa_parent_link[reference];

                                sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                                reference                   = interval & ESA_MF_PARENT_MASK;
                            }
                        }
                        while (reference != 0);

                        sa_parent_link[0]           = 0;
                    }
                    else
                    {
                        while (reference != 0)
                        {
                            const uint64_t interval     = sa_parent_link[reference];
                                  uint64_t match        = min_match_length + (interval >> ESA_MF_LCP_SHIFT) + ((interval & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT));

                            match                       = match > match_cutoff          ? match : best_match;
                            best_match                  = best_match == 0               ? match : best_match;

                            sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                            reference                   = interval & ESA_MF_PARENT_MASK;
                        }
                    }
                }
            }
        }
    }

    if (ESA_MF_UNLIKELY(position + 1 >= matchfinder_ctx->pipeline_valid_from)) { esa_matchfinder_pipeline_validate(matchfinder_ctx, position + 1); }

    {
        ESA_MATCHFINDER_MATCH match;

        esa_matchfinder_store_match(&match, best_match);

        return match;
    }
}

static ESA_MF_NOINLINE void esa_matchfinder_update_prefetch(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    const uint64_t                                  prefetch_distance   = 4;

    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t * ESA_MF_RESTRICT const                plcp_leaf_link      = matchfinder_ctx->plcp_leaf_link;
    uint64_t * ESA_MF_RESTRICT const                prefetch            = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

    esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
    esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position + 8 * prefetch_distance])]);
    esa_matchfinder_prefetchr(&plcp_leaf_link[position + 9 * prefetch_distance]);

    esa_matchfinder_pipeline_rebuild(matchfinder_ctx, position);

    const uint64_t new_offset       = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    uint64_t reference              = plcp_leaf_link[position];

    if (reference == 0 || reference != plcp_leaf_link[position + 1] || position <= matchfinder_ctx->run_from || reference != plcp_leaf_link[position - 1] || reference != plcp_leaf_link[position + 2])
    {
        if (reference != 0)
        {
            do
            {
                {
                    const uint64_t interval     = sa_parent_link[reference];

                    sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                    reference                   = interval & ESA_MF_PARENT_MASK;
                }
                {
                    const uint64_t interval     = sa_parent_link[reference];

                    sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
                    reference                   = interval & ESA_MF_PARENT_MASK;
                }
            }
            while (reference != 0);

            sa_parent_link[0]           = 0;
        }
    }

    if (ESA_MF_UNLIKELY(position + 1 >= matchfinder_ctx->pipeline_valid_from)) { esa_matchfinder_pipeline_validate(matchfinder_ctx, position + 1); }
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_chase(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position, size_t reference)
{
    const int                                       window              = 1;
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];
        const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

        esa_matchfinder_store_match(next_match, match);

        next_match                 += (best_match - match) >> 63;
        best_match                  = ESA_MF_NEXT_BEST(window, best_match, match);

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    return next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_long(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    const int                                       window              = 1;
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const tail)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline_tail;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference;

    const size_t reference8 = tail[0][(position + 8) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference9 = tail[1][(position + 9) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference10 = tail[2][(position + 10) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference11 = tail[3][(position + 11) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval8 = sa_parent_link[reference8];
    const uint64_t interval9 = sa_parent_link[reference9];
    const uint64_t interval10 = sa_parent_link[reference10];
    const uint64_t interval11 = sa_parent_link[reference11];

    ESA_MF_EMIT_MATCH(interval8);
    ESA_MF_EMIT_MATCH(interval9);
    ESA_MF_EMIT_MATCH(interval10);
    ESA_MF_EMIT_MATCH(interval11);

    sa_parent_link[reference8] = (interval8 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference9] = (interval9 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference10] = (interval10 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference11] = (interval11 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    reference = (size_t)(interval11 & ESA_MF_PARENT_MASK);

    if (reference != 0)
    {
        const size_t reference12 = tail[4][(position + 12) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference13 = tail[5][(position + 13) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference14 = tail[6][(position + 14) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference15 = tail[7][(position + 15) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval12 = sa_parent_link[reference12];
        const uint64_t interval13 = sa_parent_link[reference13];
        const uint64_t interval14 = sa_parent_link[reference14];
        const uint64_t interval15 = sa_parent_link[reference15];

        ESA_MF_EMIT_MATCH(interval12);
        ESA_MF_EMIT_MATCH(interval13);
        ESA_MF_EMIT_MATCH(interval14);
        ESA_MF_EMIT_MATCH(interval15);

        sa_parent_link[reference12] = (interval12 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference13] = (interval13 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference14] = (interval14 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference15] = (interval15 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval15 & ESA_MF_PARENT_MASK);
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];
        const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

        esa_matchfinder_store_match(next_match, match);

        next_match                 += (best_match - match) >> 63;
        best_match                  = ESA_MF_NEXT_BEST(window, best_match, match);

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    return next_match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_deep(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position, const int window)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference           = 0;

    matchfinder_ctx->pipeline_mid_count += 1;

    const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval2 = sa_parent_link[reference2];
    const uint64_t interval3 = sa_parent_link[reference3];

    ESA_MF_EMIT_MATCH(interval2);
    ESA_MF_EMIT_MATCH(interval3);

    sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    if (reference3 != 0)
    {
        matchfinder_ctx->pipeline_deep_count += 1;

        if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels >= ESA_MF_PIPELINE_LEVELS))
        {
            const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
            const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
            const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
            const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
            const uint64_t interval4 = sa_parent_link[reference4];
            const uint64_t interval5 = sa_parent_link[reference5];
            const uint64_t interval6 = sa_parent_link[reference6];
            const uint64_t interval7 = sa_parent_link[reference7];

            ESA_MF_EMIT_MATCH(interval4);
            ESA_MF_EMIT_MATCH(interval5);
            ESA_MF_EMIT_MATCH(interval6);
            ESA_MF_EMIT_MATCH(interval7);

            sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[0] = 0;

            reference = (size_t)(interval7 & ESA_MF_PARENT_MASK);

            if (reference != 0)
            {
                matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);
            }
        }
        else
        {
            reference = (size_t)(interval3 & ESA_MF_PARENT_MASK);
        }
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];
        const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

        esa_matchfinder_store_match(next_match, match);

        next_match                 += (best_match - match) >> 63;
        best_match                  = ESA_MF_NEXT_BEST(window, best_match, match);

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    return next_match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_deep_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position, const int window)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference           = 0;

    matchfinder_ctx->pipeline_mid_count += 1;

    const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval2 = sa_parent_link[reference2];
    const uint64_t interval3 = sa_parent_link[reference3];

    ESA_MF_EMIT_MATCH(interval2);
    ESA_MF_EMIT_MATCH(interval3);

    sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    if (reference3 != 0)
    {
        matchfinder_ctx->pipeline_deep_count += 1;

        const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval4 = sa_parent_link[reference4];
        const uint64_t interval5 = sa_parent_link[reference5];
        const uint64_t interval6 = sa_parent_link[reference6];
        const uint64_t interval7 = sa_parent_link[reference7];

        ESA_MF_EMIT_MATCH(interval4);
        ESA_MF_EMIT_MATCH(interval5);
        ESA_MF_EMIT_MATCH(interval6);
        ESA_MF_EMIT_MATCH(interval7);

        sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval7 & ESA_MF_PARENT_MASK);

        if (reference != 0)
        {
            matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);

            return esa_matchfinder_find_all_matches_long(matchfinder_ctx, next_match, best_match, position);
        }
    }

    return next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_adapt(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position);
static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_flush(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position);

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_short_general(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];

    esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

    if (reference0 == matchfinder_ctx->run_reference)
    {
        const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);

        esa_matchfinder_store_match(next_match, match);
        matchfinder_ctx->run_pending = 1;
        matchfinder_ctx->fast_limit  = 0; esa_matchfinder_select(matchfinder_ctx);

        return next_match + (match > best_match);
    }

    if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, position); }
    matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);
    matchfinder_ctx->fast_limit = (position | (ESA_MF_PIPELINE_PERIOD - 1)) + 1; esa_matchfinder_select(matchfinder_ctx);
    matchfinder_ctx->pipeline_mid_count += (uint32_t)((sa_parent_link[reference0] & ESA_MF_PARENT_MASK) != 0);

    return reference0 != 0 ? esa_matchfinder_find_all_matches_chase(matchfinder_ctx, next_match, best_match, position, reference0) : next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position);
static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_in_window_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position);

ESA_MF_INLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general_inline(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position, const int window)
{
    {
        uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
        uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
        const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
        const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
        const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        if (ESA_MF_UNLIKELY(matchfinder_ctx->run_pending != 0) && reference0 != matchfinder_ctx->run_reference) { return esa_matchfinder_find_all_matches_flush(matchfinder_ctx, next_match, best_match, position); }

        if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS))
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
        }
        else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MIN)
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_MIN);
        }
        else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX)
        {
            return window ? esa_matchfinder_find_all_matches_in_window_general_depth_16(matchfinder_ctx, next_match, best_match, position) : esa_matchfinder_find_all_matches_general_depth_16(matchfinder_ctx, next_match, best_match, position);
        }
        else
        {
            return esa_matchfinder_find_all_matches_short_general(matchfinder_ctx, next_match, best_match, position);
        }

        if (reference0 == matchfinder_ctx->run_reference)
        {
            const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);

            esa_matchfinder_store_match(next_match, match);
            matchfinder_ctx->run_pending = 1;

            return next_match + (match > best_match);
        }

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        ESA_MF_EMIT_MATCH(interval0);
        ESA_MF_EMIT_MATCH(interval1);

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference1 != 0) { return esa_matchfinder_find_all_matches_deep(matchfinder_ctx, next_match, best_match, position, window); }
    }

    return next_match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general_inline_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position, const int window)
{
    {
        uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
        uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
        const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
        const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
        const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        if (ESA_MF_UNLIKELY(matchfinder_ctx->run_pending != 0) && reference0 != matchfinder_ctx->run_reference) { return esa_matchfinder_find_all_matches_flush(matchfinder_ctx, next_match, best_match, position); }

        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
        esa_matchfinder_pipeline_advance_tail(matchfinder_ctx->pipeline, matchfinder_ctx->pipeline_tail, sa_parent_link, position);

        if (reference0 == matchfinder_ctx->run_reference)
        {
            const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);

            esa_matchfinder_store_match(next_match, match);
            matchfinder_ctx->run_pending = 1;

            return next_match + (match > best_match);
        }

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        ESA_MF_EMIT_MATCH(interval0);
        ESA_MF_EMIT_MATCH(interval1);

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference1 != 0) { return esa_matchfinder_find_all_matches_deep_depth_16(matchfinder_ctx, next_match, best_match, position, window); }
    }

    return next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    return esa_matchfinder_find_all_matches_general_inline_depth_16(matchfinder_ctx, next_match, best_match, position, 0);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_in_window_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    return esa_matchfinder_find_all_matches_general_inline_depth_16(matchfinder_ctx, next_match, best_match, position, 1);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general_any(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    return esa_matchfinder_find_all_matches_general_inline(matchfinder_ctx, next_match, best_match, position, 1);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_adapt(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    esa_matchfinder_pipeline_adapt(matchfinder_ctx, position);

    return esa_matchfinder_find_all_matches_general_any(matchfinder_ctx, next_match, best_match, position);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_flush(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    esa_matchfinder_run_flush(matchfinder_ctx, position);

    return esa_matchfinder_find_all_matches_general_any(matchfinder_ctx, next_match, best_match, position);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_short(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT next_match, uint64_t best_match, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];

    if (ESA_MF_UNLIKELY(reference0 == matchfinder_ctx->run_reference)) { return esa_matchfinder_find_all_matches_short_general(matchfinder_ctx, next_match, best_match, position); }

    {
        const size_t reference1   = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

        const uint64_t interval0    = sa_parent_link[reference0];
        const uint64_t match        = (matchfinder_ctx->min_match_length_minus_1 + (interval0 >> ESA_MF_LCP_SHIFT) + ((interval0 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        esa_matchfinder_store_match(next_match, match);
        next_match                 += (best_match - match) >> 63;

        sa_parent_link[reference0]  = (interval0 & (~ESA_MF_OFFSET_MASK)) + ((uint64_t)position << ESA_MF_OFFSET_SHIFT);
        sa_parent_link[0]           = 0;

        if (ESA_MF_UNLIKELY(reference1 != 0)) { matchfinder_ctx->pipeline_mid_count += 1; return esa_matchfinder_find_all_matches_chase(matchfinder_ctx, next_match, ESA_MF_NEXT_BEST(1, best_match, match), position, reference1); }
    }

    return next_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_in_window_general(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT matches, uint64_t best_match, const size_t position)
{
    return esa_matchfinder_find_all_matches_general_inline(matchfinder_ctx, matches, best_match, position, 1);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_general(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, ESA_MATCHFINDER_MATCH * ESA_MF_RESTRICT matches, uint64_t best_match, const size_t position)
{
    return esa_matchfinder_find_all_matches_general_inline(matchfinder_ctx, matches, best_match, position, 0);
}

ESA_MF_ENTRY ESA_MATCHFINDER_MATCH * ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_)(void * mf, ESA_MATCHFINDER_MATCH * matches)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    const size_t                                    position            = matchfinder_ctx->position++;

    if (position < matchfinder_ctx->fast_limit) { return esa_matchfinder_find_all_matches_short(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == 0)) { return esa_matchfinder_find_all_matches_prefetch(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position); }
    if (ESA_MF_UNLIKELY((position & (ESA_MF_PIPELINE_PERIOD - 1)) == 0)) { return esa_matchfinder_find_all_matches_adapt(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX)) { return esa_matchfinder_find_all_matches_general_depth_16(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_FAST)) { return esa_matchfinder_find_all_matches_short_general(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position); }

    return esa_matchfinder_find_all_matches_general(matchfinder_ctx, matches, (uint64_t)(uint32_t)-1, position);
}

ESA_MF_ENTRY ESA_MATCHFINDER_MATCH * ESA_MF_INSTANCE(esa_matchfinder_find_all_matches_in_window_)(void * mf, ESA_MATCHFINDER_MATCH * matches, int32_t window_size)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    const size_t                                    position            = matchfinder_ctx->position++;
    const uint64_t                                  best_match          = (position > (uint64_t)window_size ? (position - (uint64_t)window_size) << 32 : 0) + (uint64_t)(uint32_t)-1;

    if (position < matchfinder_ctx->fast_limit) { return esa_matchfinder_find_all_matches_short(matchfinder_ctx, matches, best_match, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == 0)) { return esa_matchfinder_find_all_matches_prefetch(matchfinder_ctx, matches, best_match, position); }
    if (ESA_MF_UNLIKELY((position & (ESA_MF_PIPELINE_PERIOD - 1)) == 0)) { return esa_matchfinder_find_all_matches_adapt(matchfinder_ctx, matches, best_match, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX)) { return esa_matchfinder_find_all_matches_in_window_general_depth_16(matchfinder_ctx, matches, best_match, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_FAST)) { return esa_matchfinder_find_all_matches_short_general(matchfinder_ctx, matches, best_match, position); }

    return esa_matchfinder_find_all_matches_in_window_general(matchfinder_ctx, matches, best_match, position);
}

static ESA_MF_NOINLINE void esa_matchfinder_update_chase(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position, size_t reference)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }
}

static ESA_MF_NOINLINE void esa_matchfinder_update_long(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const tail)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline_tail;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    size_t                                          reference;

    const size_t reference8 = tail[0][(position + 8) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference9 = tail[1][(position + 9) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference10 = tail[2][(position + 10) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference11 = tail[3][(position + 11) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval8 = sa_parent_link[reference8];
    const uint64_t interval9 = sa_parent_link[reference9];
    const uint64_t interval10 = sa_parent_link[reference10];
    const uint64_t interval11 = sa_parent_link[reference11];

    sa_parent_link[reference8] = (interval8 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference9] = (interval9 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference10] = (interval10 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference11] = (interval11 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    reference = (size_t)(interval11 & ESA_MF_PARENT_MASK);

    if (reference != 0)
    {
        const size_t reference12 = tail[4][(position + 12) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference13 = tail[5][(position + 13) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference14 = tail[6][(position + 14) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference15 = tail[7][(position + 15) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval12 = sa_parent_link[reference12];
        const uint64_t interval13 = sa_parent_link[reference13];
        const uint64_t interval14 = sa_parent_link[reference14];
        const uint64_t interval15 = sa_parent_link[reference15];

        sa_parent_link[reference12] = (interval12 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference13] = (interval13 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference14] = (interval14 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference15] = (interval15 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval15 & ESA_MF_PARENT_MASK);
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }
}

ESA_MF_INLINE void esa_matchfinder_update_levels_8(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position, size_t reference)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    if (reference != 0)
    {
        matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }
}

ESA_MF_INLINE void esa_matchfinder_update_levels_8_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position, size_t reference)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;

    if (reference != 0)
    {
        matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);

        esa_matchfinder_update_long(matchfinder_ctx, position); return;
    }
}

ESA_MF_INLINE void esa_matchfinder_update_levels_4(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position, size_t reference)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels >= ESA_MF_PIPELINE_LEVELS))
    {
        const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval4 = sa_parent_link[reference4];
        const uint64_t interval5 = sa_parent_link[reference5];
        const uint64_t interval6 = sa_parent_link[reference6];
        const uint64_t interval7 = sa_parent_link[reference7];

        sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        esa_matchfinder_update_levels_8(matchfinder_ctx, position, interval7 & ESA_MF_PARENT_MASK);
        return;
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }
}

ESA_MF_INLINE void esa_matchfinder_update_levels_4_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval4 = sa_parent_link[reference4];
    const uint64_t interval5 = sa_parent_link[reference5];
    const uint64_t interval6 = sa_parent_link[reference6];
    const uint64_t interval7 = sa_parent_link[reference7];

    sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    esa_matchfinder_update_levels_8_depth_16(matchfinder_ctx, position, interval7 & ESA_MF_PARENT_MASK);
}

ESA_MF_INLINE void esa_matchfinder_update_deep_inline(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    matchfinder_ctx->pipeline_mid_count += 1;

    const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval2 = sa_parent_link[reference2];
    const uint64_t interval3 = sa_parent_link[reference3];

    sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    if (reference3 != 0)
    {
        matchfinder_ctx->pipeline_deep_count += 1;

        esa_matchfinder_update_levels_4(matchfinder_ctx, position, interval3 & ESA_MF_PARENT_MASK);
    }
}

ESA_MF_INLINE void esa_matchfinder_update_deep_inline_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;

    matchfinder_ctx->pipeline_mid_count += 1;

    const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
    const uint64_t interval2 = sa_parent_link[reference2];
    const uint64_t interval3 = sa_parent_link[reference3];

    sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
    sa_parent_link[0] = 0;

    if (reference3 != 0)
    {
        matchfinder_ctx->pipeline_deep_count += 1;

        esa_matchfinder_update_levels_4_depth_16(matchfinder_ctx, position);
    }
}

ESA_MF_INLINE void esa_matchfinder_update_deep(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    esa_matchfinder_update_deep_inline(matchfinder_ctx, position);
}

ESA_MF_INLINE void esa_matchfinder_update_deep_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    esa_matchfinder_update_deep_inline_depth_16(matchfinder_ctx, position);
}

static ESA_MF_NOINLINE void esa_matchfinder_update_short_general(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];

    esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

    if (reference0 == matchfinder_ctx->run_reference) { matchfinder_ctx->run_pending = 1; matchfinder_ctx->fast_limit = 0; esa_matchfinder_select(matchfinder_ctx); return; }

    if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, position); }
    matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);
    matchfinder_ctx->fast_limit = (position | (ESA_MF_PIPELINE_PERIOD - 1)) + 1; esa_matchfinder_select(matchfinder_ctx);
    matchfinder_ctx->pipeline_mid_count += (uint32_t)((sa_parent_link[reference0] & ESA_MF_PARENT_MASK) != 0);

    esa_matchfinder_update_chase(matchfinder_ctx, position, reference0);
}

ESA_MF_INLINE void esa_matchfinder_update(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
    const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

    if (position < matchfinder_ctx->fast_limit)
    {
        if (ESA_MF_UNLIKELY(reference0 == matchfinder_ctx->run_reference)) { esa_matchfinder_update_short_general(matchfinder_ctx, position); return; }

        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

            const uint64_t interval0 = sa_parent_link[reference0];

            matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

            sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[0] = 0;

            if (ESA_MF_UNLIKELY(reference1 != 0)) { matchfinder_ctx->pipeline_mid_count += 1; esa_matchfinder_update_chase(matchfinder_ctx, position, reference1); }
        }

        return;
    }

    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == 0)) { esa_matchfinder_update_prefetch(matchfinder_ctx, position); return; }

    if ((position & (ESA_MF_PIPELINE_PERIOD - 1)) == 0) { esa_matchfinder_pipeline_adapt(matchfinder_ctx, position); }

    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_FAST)) { esa_matchfinder_update_short_general(matchfinder_ctx, position); return; }

    if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS))
    {
        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
    }
    else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MIN)
    {
        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_MIN);
    }
    else
    {
        esa_matchfinder_pipeline_advance_max(matchfinder_ctx, position);

        if (reference0 == matchfinder_ctx->run_reference) { matchfinder_ctx->run_pending = 1; return; }

        if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, position); }
        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        {
            const uint64_t interval0 = sa_parent_link[reference0];
            const uint64_t interval1 = sa_parent_link[reference1];

            sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
            sa_parent_link[0] = 0;
        }

        if (reference1 != 0) { esa_matchfinder_update_deep_depth_16(matchfinder_ctx, position); }

        return;
    }

    if (reference0 == matchfinder_ctx->run_reference) { matchfinder_ctx->run_pending = 1; return; }

    if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, position); }
    matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

    {
        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;
    }

    if (reference1 != 0) { esa_matchfinder_update_deep(matchfinder_ctx, position); }
}

static ESA_MF_NOINLINE uint64_t esa_matchfinder_find_best_match_long(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const tail)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline_tail;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference;
    uint64_t                                        best_match          = 0;

    {
        const size_t reference8 = tail[0][(position + 8) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference9 = tail[1][(position + 9) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference10 = tail[2][(position + 10) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference11 = tail[3][(position + 11) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval8 = sa_parent_link[reference8];
        const uint64_t interval9 = sa_parent_link[reference9];
        const uint64_t interval10 = sa_parent_link[reference10];
        const uint64_t interval11 = sa_parent_link[reference11];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval8, 0);
        ESA_MF_TIER_MATCH(interval9, 1);
        ESA_MF_TIER_MATCH(interval10, 2);
        ESA_MF_TIER_MATCH(interval11, 3);

        sa_parent_link[reference8] = (interval8 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference9] = (interval9 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference10] = (interval10 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference11] = (interval11 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval11 & ESA_MF_PARENT_MASK);

        if (tier_flags != 0) { best_match = tier_matches[esa_matchfinder_ctz32(tier_flags)]; }
    }

    if (best_match == 0 && reference != 0)
    {
        const size_t reference12 = tail[4][(position + 12) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference13 = tail[5][(position + 13) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference14 = tail[6][(position + 14) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference15 = tail[7][(position + 15) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval12 = sa_parent_link[reference12];
        const uint64_t interval13 = sa_parent_link[reference13];
        const uint64_t interval14 = sa_parent_link[reference14];
        const uint64_t interval15 = sa_parent_link[reference15];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval12, 0);
        ESA_MF_TIER_MATCH(interval13, 1);
        ESA_MF_TIER_MATCH(interval14, 2);
        ESA_MF_TIER_MATCH(interval15, 3);

        sa_parent_link[reference12] = (interval12 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference13] = (interval13 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference14] = (interval14 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference15] = (interval15 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval15 & ESA_MF_PARENT_MASK);

        if (tier_flags != 0) { best_match = tier_matches[esa_matchfinder_ctz32(tier_flags)]; }
    }

    if (best_match == 0)
    {
        while (reference != 0)
        {
            const uint64_t interval     = sa_parent_link[reference];
            const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

            sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
            reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);

            if (match > match_cutoff) { best_match = match; break; }
        }
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    return best_match;
}

static ESA_MF_NOINLINE uint64_t esa_matchfinder_find_best_match_update_long(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t best_match, const size_t position)
{
    esa_matchfinder_update_long(matchfinder_ctx, position);

    return best_match;
}

ESA_MF_INLINE uint64_t esa_matchfinder_find_best_match_deep_value(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference           = 0;
    uint64_t                                        best_match          = 0;

    matchfinder_ctx->pipeline_mid_count += 1;

    {
        const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval2 = sa_parent_link[reference2];
        const uint64_t interval3 = sa_parent_link[reference3];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval2, 0);
        ESA_MF_TIER_MATCH(interval3, 1);

        sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference3 == 0) { return tier_flags != 0 ? tier_matches[esa_matchfinder_ctz32(tier_flags)] : 0; }

        matchfinder_ctx->pipeline_deep_count += 1;

        if (tier_flags != 0)
        {
            esa_matchfinder_update_levels_4(matchfinder_ctx, position, interval3 & ESA_MF_PARENT_MASK);

            return tier_matches[esa_matchfinder_ctz32(tier_flags)];
        }

        reference = (size_t)(interval3 & ESA_MF_PARENT_MASK);
    }

    if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels >= ESA_MF_PIPELINE_LEVELS))
    {
        const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval4 = sa_parent_link[reference4];
        const uint64_t interval5 = sa_parent_link[reference5];
        const uint64_t interval6 = sa_parent_link[reference6];
        const uint64_t interval7 = sa_parent_link[reference7];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval4, 0);
        ESA_MF_TIER_MATCH(interval5, 1);
        ESA_MF_TIER_MATCH(interval6, 2);
        ESA_MF_TIER_MATCH(interval7, 3);

        sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval7 & ESA_MF_PARENT_MASK);

        if (tier_flags != 0)
        {
            best_match = tier_matches[esa_matchfinder_ctz32(tier_flags)];
        }

        if (reference != 0)
        {
            matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);
        }
    }

    if (best_match == 0)
    {
        while (reference != 0)
        {
            const uint64_t interval     = sa_parent_link[reference];
            const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

            sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
            reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);

            if (match > match_cutoff) { best_match = match; break; }
        }
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    return best_match;
}

ESA_MF_INLINE uint64_t esa_matchfinder_find_best_match_deep_value_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    size_t                                          reference           = 0;
    uint64_t                                        best_match          = 0;

    matchfinder_ctx->pipeline_mid_count += 1;

    {
        const size_t reference2 = path[2][(position + 2 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference3 = path[3][(position + 3 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval2 = sa_parent_link[reference2];
        const uint64_t interval3 = sa_parent_link[reference3];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval2, 0);
        ESA_MF_TIER_MATCH(interval3, 1);

        sa_parent_link[reference2] = (interval2 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference3] = (interval3 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference3 == 0) { return tier_flags != 0 ? tier_matches[esa_matchfinder_ctz32(tier_flags)] : 0; }

        matchfinder_ctx->pipeline_deep_count += 1;

        if (tier_flags != 0)
        {
            esa_matchfinder_update_levels_4_depth_16(matchfinder_ctx, position);

            return tier_matches[esa_matchfinder_ctz32(tier_flags)];
        }

        reference = (size_t)(interval3 & ESA_MF_PARENT_MASK);
    }

    {
        const size_t reference4 = path[4][(position + 4 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference5 = path[5][(position + 5 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference6 = path[6][(position + 6 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const size_t reference7 = path[7][(position + 7 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];
        const uint64_t interval4 = sa_parent_link[reference4];
        const uint64_t interval5 = sa_parent_link[reference5];
        const uint64_t interval6 = sa_parent_link[reference6];
        const uint64_t interval7 = sa_parent_link[reference7];

        uint64_t * ESA_MF_RESTRICT const tier_matches = matchfinder_ctx->tier_matches; uint32_t tier_flags = 0;
        ESA_MF_TIER_MATCH(interval4, 0);
        ESA_MF_TIER_MATCH(interval5, 1);
        ESA_MF_TIER_MATCH(interval6, 2);
        ESA_MF_TIER_MATCH(interval7, 3);

        sa_parent_link[reference4] = (interval4 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference5] = (interval5 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference6] = (interval6 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference7] = (interval7 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        reference = (size_t)(interval7 & ESA_MF_PARENT_MASK);

        if (tier_flags != 0)
        {
            best_match = tier_matches[esa_matchfinder_ctz32(tier_flags)];

            if (reference != 0)
            {
                matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);

                return esa_matchfinder_find_best_match_update_long(matchfinder_ctx, best_match, position);
            }

            return best_match;
        }

        if (reference != 0)
        {
            matchfinder_ctx->pipeline_long_count += ESA_MF_IS_LONG_COLD(sa_parent_link[reference]);

            return esa_matchfinder_find_best_match_long(matchfinder_ctx, match_cutoff, position);
        }
    }

    return best_match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_chase(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position, size_t reference, uint64_t best_match)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    ESA_MATCHFINDER_MATCH                           best;

    while (best_match == 0 && reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];
        const uint64_t match        = ESA_MF_INTERVAL_MATCH(interval);

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);

        if (match > match_cutoff) { best_match = match; }
    }

    while (reference != 0)
    {
        const uint64_t interval     = sa_parent_link[reference];

        sa_parent_link[reference]   = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
        reference                   = (size_t)(interval & ESA_MF_PARENT_MASK);
    }

    esa_matchfinder_store_match(&best, best_match);

    return best;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_update(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t best_match, const size_t position)
{
    ESA_MATCHFINDER_MATCH match;

    esa_matchfinder_update_deep_inline(matchfinder_ctx, position);
    esa_matchfinder_store_match(&match, best_match);

    return match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_update_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t best_match, const size_t position)
{
    ESA_MATCHFINDER_MATCH match;

    esa_matchfinder_update_deep_inline_depth_16(matchfinder_ctx, position);
    esa_matchfinder_store_match(&match, best_match);

    return match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_deep(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    ESA_MATCHFINDER_MATCH match;

    esa_matchfinder_store_match(&match, esa_matchfinder_find_best_match_deep_value(matchfinder_ctx, match_cutoff, position));

    return match;
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_deep_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    ESA_MATCHFINDER_MATCH match;

    esa_matchfinder_store_match(&match, esa_matchfinder_find_best_match_deep_value_depth_16(matchfinder_ctx, match_cutoff, position));

    return match;
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_adapt(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position);
static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_flush(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position);

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_short_general(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];

    esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

    if (reference0 == matchfinder_ctx->run_reference)
    {
        const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);
        ESA_MATCHFINDER_MATCH run_match;

        esa_matchfinder_store_match(&run_match, match & (0 - (uint64_t)(match > match_cutoff)));
        matchfinder_ctx->run_pending = 1;
        matchfinder_ctx->fast_limit  = 0; esa_matchfinder_select(matchfinder_ctx);

        return run_match;
    }

    matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);
    matchfinder_ctx->fast_limit = (position | (ESA_MF_PIPELINE_PERIOD - 1)) + 1; esa_matchfinder_select(matchfinder_ctx);
    matchfinder_ctx->pipeline_mid_count += (uint32_t)((sa_parent_link[reference0] & ESA_MF_PARENT_MASK) != 0);

    return esa_matchfinder_find_best_match_chase(matchfinder_ctx, match_cutoff, position, reference0, 0);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position);

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_inline(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position, const int adapt)
{
    if (adapt) { return esa_matchfinder_find_best_match_adapt(matchfinder_ctx, match_cutoff, position); }

    {
        uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
        uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
        const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
        const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
        const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        if (ESA_MF_UNLIKELY(matchfinder_ctx->run_pending != 0) && reference0 != matchfinder_ctx->run_reference) { return esa_matchfinder_find_best_match_flush(matchfinder_ctx, match_cutoff, position); }

        if (ESA_MF_LIKELY(matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS))
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
        }
        else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MIN)
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_MIN);
        }
        else if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX)
        {
            return esa_matchfinder_find_best_match_general_depth_16(matchfinder_ctx, match_cutoff, position);
        }
        else
        {
            return esa_matchfinder_find_best_match_short_general(matchfinder_ctx, match_cutoff, position);
        }

        if (reference0 == matchfinder_ctx->run_reference)
        {
            const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);
            ESA_MATCHFINDER_MATCH run_match;

            esa_matchfinder_store_match(&run_match, match & (0 - (uint64_t)(match > match_cutoff)));
            matchfinder_ctx->run_pending = 1;

            return run_match;
        }

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        const uint64_t match0 = (min_match_length + (interval0 >> ESA_MF_LCP_SHIFT) + ((interval0 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        const uint64_t match1 = (min_match_length + (interval1 >> ESA_MF_LCP_SHIFT) + ((interval1 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        uint64_t best_match = match0 & (0 - (uint64_t)(match0 > match_cutoff));
        best_match |= match1 & (0 - (uint64_t)((match1 > match_cutoff) & (best_match == 0)));

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference1 != 0)
        {
            return best_match != 0 ? esa_matchfinder_find_best_match_update(matchfinder_ctx, best_match, position) : esa_matchfinder_find_best_match_deep(matchfinder_ctx, match_cutoff, position);
        }

        {
            ESA_MATCHFINDER_MATCH best;

            esa_matchfinder_store_match(&best, best_match);

            return best;
        }
    }
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_at_depth(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position, const int depth)
{
    {
        uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
        uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
        const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
        const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
        const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        if (ESA_MF_UNLIKELY(matchfinder_ctx->run_pending != 0) && reference0 != matchfinder_ctx->run_reference) { return esa_matchfinder_find_best_match_flush(matchfinder_ctx, match_cutoff, position); }

        if (ESA_MF_LIKELY(depth == ESA_MF_PIPELINE_LEVELS))
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
        }
        else if (depth == ESA_MF_PIPELINE_LEVELS_MIN)
        {
            esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_MIN);
        }
        else if (depth == ESA_MF_PIPELINE_LEVELS_MAX)
        {
            return esa_matchfinder_find_best_match_general_depth_16(matchfinder_ctx, match_cutoff, position);
        }
        else
        {
            return esa_matchfinder_find_best_match_short_general(matchfinder_ctx, match_cutoff, position);
        }

        if (reference0 == matchfinder_ctx->run_reference)
        {
            const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);
            ESA_MATCHFINDER_MATCH run_match;

            esa_matchfinder_store_match(&run_match, match & (0 - (uint64_t)(match > match_cutoff)));
            matchfinder_ctx->run_pending = 1;

            return run_match;
        }

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        const uint64_t match0 = (min_match_length + (interval0 >> ESA_MF_LCP_SHIFT) + ((interval0 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        const uint64_t match1 = (min_match_length + (interval1 >> ESA_MF_LCP_SHIFT) + ((interval1 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        uint64_t best_match = match0 & (0 - (uint64_t)(match0 > match_cutoff));
        best_match |= match1 & (0 - (uint64_t)((match1 > match_cutoff) & (best_match == 0)));

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference1 != 0)
        {
            return best_match != 0 ? esa_matchfinder_find_best_match_update(matchfinder_ctx, best_match, position) : esa_matchfinder_find_best_match_deep(matchfinder_ctx, match_cutoff, position);
        }

        {
            ESA_MATCHFINDER_MATCH best;

            esa_matchfinder_store_match(&best, best_match);

            return best;
        }
    }
}

ESA_MF_INLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_inline_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    {
        uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
        uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
        const uint64_t                                  new_offset          = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
        const uint64_t                                  min_match_length    = matchfinder_ctx->min_match_length_minus_1;
        const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];
        const size_t                                    reference1          = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS);
        esa_matchfinder_pipeline_advance_tail(matchfinder_ctx->pipeline, matchfinder_ctx->pipeline_tail, sa_parent_link, position);

        if (reference0 == matchfinder_ctx->run_reference)
        {
            const uint64_t match = min_match_length + (sa_parent_link[reference0] >> ESA_MF_LCP_SHIFT) + (((uint64_t)position - 1) << 32);
            ESA_MATCHFINDER_MATCH run_match;

            esa_matchfinder_store_match(&run_match, match & (0 - (uint64_t)(match > match_cutoff)));
            matchfinder_ctx->run_pending = 1;

            return run_match;
        }

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        const uint64_t interval0 = sa_parent_link[reference0];
        const uint64_t interval1 = sa_parent_link[reference1];

        const uint64_t match0 = (min_match_length + (interval0 >> ESA_MF_LCP_SHIFT) + ((interval0 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        const uint64_t match1 = (min_match_length + (interval1 >> ESA_MF_LCP_SHIFT) + ((interval1 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        uint64_t best_match = match0 & (0 - (uint64_t)(match0 > match_cutoff));
        best_match |= match1 & (0 - (uint64_t)((match1 > match_cutoff) & (best_match == 0)));

        sa_parent_link[reference0] = (interval0 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[reference1] = (interval1 & (~ESA_MF_OFFSET_MASK)) + new_offset;
        sa_parent_link[0] = 0;

        if (reference1 != 0)
        {
            return best_match != 0 ? esa_matchfinder_find_best_match_update_depth_16(matchfinder_ctx, best_match, position) : esa_matchfinder_find_best_match_deep_depth_16(matchfinder_ctx, match_cutoff, position);
        }

        {
            ESA_MATCHFINDER_MATCH best;

            esa_matchfinder_store_match(&best, best_match);

            return best;
        }
    }
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_inline_depth_16(matchfinder_ctx, match_cutoff, position);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_general_any(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_inline(matchfinder_ctx, match_cutoff, position, 0);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_adapt(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    esa_matchfinder_pipeline_adapt(matchfinder_ctx, position);

    return esa_matchfinder_find_best_match_general_any(matchfinder_ctx, match_cutoff, position);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_flush(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    esa_matchfinder_run_flush(matchfinder_ctx, position);

    return esa_matchfinder_find_best_match_general_any(matchfinder_ctx, match_cutoff, position);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_short(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t (* ESA_MF_RESTRICT const path)[ESA_MF_PIPELINE_SIZE]       = matchfinder_ctx->pipeline;
    const size_t                                    reference0          = matchfinder_ctx->plcp_leaf_link[position];

    if (ESA_MF_UNLIKELY(reference0 == matchfinder_ctx->run_reference)) { return esa_matchfinder_find_best_match_short_general(matchfinder_ctx, match_cutoff, position); }

    {
        const size_t reference1   = path[1][(position + 1 * ESA_MF_PIPELINE_DISTANCE) & (ESA_MF_PIPELINE_SIZE - 1)];

        esa_matchfinder_pipeline_advance(matchfinder_ctx->pipeline, sa_parent_link, matchfinder_ctx->plcp_leaf_link, position, ESA_MF_PIPELINE_LEVELS_FAST);

        const uint64_t interval0    = sa_parent_link[reference0];
        const uint64_t match        = (matchfinder_ctx->min_match_length_minus_1 + (interval0 >> ESA_MF_LCP_SHIFT) + ((interval0 & ESA_MF_OFFSET_MASK) << (32 - ESA_MF_OFFSET_SHIFT)));
        const uint64_t best_match   = match & (0 - (uint64_t)(match > match_cutoff));

        matchfinder_ctx->run_reference = reference0 - (size_t)(reference0 == 0);

        sa_parent_link[reference0]  = (interval0 & (~ESA_MF_OFFSET_MASK)) + ((uint64_t)position << ESA_MF_OFFSET_SHIFT);
        sa_parent_link[0]           = 0;

        if (ESA_MF_UNLIKELY(reference1 != 0)) { matchfinder_ctx->pipeline_mid_count += 1; return esa_matchfinder_find_best_match_chase(matchfinder_ctx, match_cutoff, position, reference1, best_match); }

        {
            ESA_MATCHFINDER_MATCH best;

            esa_matchfinder_store_match(&best, best_match);

            return best;
        }
    }
}

static ESA_MF_NOINLINE void esa_matchfinder_advance_backwards(void * mf, int32_t count)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, matchfinder_ctx->position); }
    esa_matchfinder_settle_run(matchfinder_ctx, (uint64_t)matchfinder_ctx->position);
    matchfinder_ctx->run_reference = (size_t)-1;
    matchfinder_ctx->fast_limit    = 0; esa_matchfinder_select(matchfinder_ctx);

    const uint64_t                                  prefetch_distance   = 4;
    const uint64_t                                  current_position    = matchfinder_ctx->position;
    const uint64_t                                  target_position     = matchfinder_ctx->position += (uint64_t)count;

    matchfinder_ctx->pipeline_passed += (size_t)count;

    uint64_t * ESA_MF_RESTRICT const                sa_parent_link      = matchfinder_ctx->sa_parent_link;
    uint32_t * ESA_MF_RESTRICT const                plcp_leaf_link      = matchfinder_ctx->plcp_leaf_link;

    sa_parent_link[0] = ESA_MF_OFFSET_MASK;

    memset(matchfinder_ctx->prefetch, 0, sizeof(matchfinder_ctx->prefetch));

    for (uint64_t position = target_position + prefetch_distance * 8; position-- != target_position; )
    {
        uint64_t * ESA_MF_RESTRICT const prefetch = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

        esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
        esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position - 8 * prefetch_distance])]);
        esa_matchfinder_prefetchr(&plcp_leaf_link[position - 9 * prefetch_distance]);
    }

    {
        uint64_t position = target_position - 1;

        for (; position + 1 >= current_position + 2; position -= 2)
        {
            if (position - 0 >= (uint64_t)(8 * prefetch_distance))
            {
                uint64_t * ESA_MF_RESTRICT const prefetch = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

                esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position - 8 * prefetch_distance])]);
                esa_matchfinder_prefetchr(&plcp_leaf_link[(ptrdiff_t)position - 9 * (ptrdiff_t)prefetch_distance]);
            }

            if (position - 1 >= (uint64_t)(8 * prefetch_distance))
            {
                uint64_t * ESA_MF_RESTRICT const prefetch = &matchfinder_ctx->prefetch[(position - 1) & (prefetch_distance - 1)][0];

                esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[(position - 1) - 8 * prefetch_distance])]);
                esa_matchfinder_prefetchr(&plcp_leaf_link[(ptrdiff_t)(position - 1) - 9 * (ptrdiff_t)prefetch_distance]);
            }

            const uint64_t new_offset_0     = (uint64_t)(position - 0) << ESA_MF_OFFSET_SHIFT;
            const uint64_t new_offset_1     = new_offset_0 - ((uint64_t)1 << ESA_MF_OFFSET_SHIFT);
            uint64_t reference_0            = plcp_leaf_link[position - 0];
            uint64_t reference_1            = plcp_leaf_link[position - 1];
            uint64_t interval_0             = sa_parent_link[reference_0];

            for (;;)
            {
                const uint64_t new_interval_0   = (interval_0 & (~ESA_MF_OFFSET_MASK)) + new_offset_0;

                if (new_interval_0 <= interval_0)
                {
                    uint64_t interval_1         = sa_parent_link[reference_1];

                    uint64_t new_interval = (interval_1 & (~ESA_MF_OFFSET_MASK)) + new_offset_1;

                    while (new_interval > interval_1)
                    {
                        sa_parent_link[reference_1] = new_interval;
                        reference_1                 = interval_1 & ESA_MF_PARENT_MASK;
                        interval_1                  = sa_parent_link[reference_1];
                        new_interval                = (interval_1 & (~ESA_MF_OFFSET_MASK)) + new_offset_1;
                    }

                    break;
                }

                sa_parent_link[reference_0]     = new_interval_0;
                reference_0                     = interval_0 & ESA_MF_PARENT_MASK;

                const uint64_t interval_1       = sa_parent_link[reference_1];
                const uint64_t new_interval_1   = (interval_1 & (~ESA_MF_OFFSET_MASK)) + new_offset_1;

                if (new_interval_1 <= interval_1)
                {
                    interval_0                  = sa_parent_link[reference_0];

                    uint64_t new_interval = (interval_0 & (~ESA_MF_OFFSET_MASK)) + new_offset_0;

                    while (new_interval > interval_0)
                    {
                        sa_parent_link[reference_0] = new_interval;
                        reference_0                 = interval_0 & ESA_MF_PARENT_MASK;
                        interval_0                  = sa_parent_link[reference_0];
                        new_interval                = (interval_0 & (~ESA_MF_OFFSET_MASK)) + new_offset_0;
                    }

                    break;
                }

                sa_parent_link[reference_1]     = new_interval_1;
                reference_1                     = interval_1 & ESA_MF_PARENT_MASK;
                interval_0                      = sa_parent_link[reference_0];
            }
        }

        if (position == current_position)
        {
            if (position >= (uint64_t)(8 * prefetch_distance))
            {
                uint64_t * ESA_MF_RESTRICT const prefetch = &matchfinder_ctx->prefetch[position & (prefetch_distance - 1)][0];

                esa_matchfinder_prefetchw(&sa_parent_link[              (sa_parent_link[prefetch[0]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[0] = (sa_parent_link[prefetch[1]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[1] = (sa_parent_link[prefetch[2]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[2] = (sa_parent_link[prefetch[3]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[3] = (sa_parent_link[prefetch[4]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[4] = (sa_parent_link[prefetch[5]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[5] = (sa_parent_link[prefetch[6]] & ESA_MF_PARENT_MASK)]);
                esa_matchfinder_prefetchw(&sa_parent_link[prefetch[6] = (plcp_leaf_link[position - 8 * prefetch_distance])]);
                esa_matchfinder_prefetchr(&plcp_leaf_link[(ptrdiff_t)position - 9 * (ptrdiff_t)prefetch_distance]);
            }

            const uint64_t new_offset       = (uint64_t)position << ESA_MF_OFFSET_SHIFT;
            uint64_t reference              = plcp_leaf_link[position];
            uint64_t interval               = sa_parent_link[reference];

            uint64_t new_interval = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;

            while (new_interval > interval)
            {
                sa_parent_link[reference]   = new_interval;
                reference                   = interval & ESA_MF_PARENT_MASK;
                interval                    = sa_parent_link[reference];
                new_interval                = (interval & (~ESA_MF_OFFSET_MASK)) + new_offset;
            }
        }
    }

    sa_parent_link[0] = 0;

    memset(matchfinder_ctx->prefetch, 0, sizeof(matchfinder_ctx->prefetch));

    if (matchfinder_ctx->pipeline_levels != 0) { matchfinder_ctx->pipeline_valid_levels = matchfinder_ctx->pipeline_levels; }

    matchfinder_ctx->pipeline_valid_from = (size_t)target_position;

    for (uint64_t position = target_position - ESA_MF_PIPELINE_SIZE; position != target_position; position += 1)
    {
        esa_matchfinder_pipeline_rebuild(matchfinder_ctx, (size_t)position);
    }

    matchfinder_ctx->pipeline_levels    = matchfinder_ctx->pipeline_valid_levels; esa_matchfinder_select(matchfinder_ctx);

    if (matchfinder_ctx->pipeline_levels == ESA_MF_PIPELINE_LEVELS_MAX) { esa_matchfinder_pipeline_fill_tail(matchfinder_ctx, (size_t)target_position); }

    matchfinder_ctx->run_from           = (uint64_t)-1;
    matchfinder_ctx->run_reference      = (size_t)-1;
    matchfinder_ctx->run_pending        = 0;
    matchfinder_ctx->fast_limit         = 0; esa_matchfinder_select(matchfinder_ctx);
}

ESA_MF_ENTRY void ESA_MF_INSTANCE(esa_matchfinder_advance_)(void * mf, int32_t count)
{
    if (count >= /*ESA_MF_ADVANCE_BACKWARDS_THRESHOLD*/ 64)
    {
        esa_matchfinder_advance_backwards(mf, count);
        return;
    }

    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    const size_t                                    current_position    = matchfinder_ctx->position;
    const size_t                                    target_position     = matchfinder_ctx->position += (size_t)count;

    for (size_t position = current_position; position < target_position; position += 1)
    {
        esa_matchfinder_update(matchfinder_ctx, position);
    }
}

ESA_MF_ENTRY void ESA_MF_INSTANCE(esa_matchfinder_skip_)(void * mf, int32_t count)
{
    ESA_MF_CONTEXT * ESA_MF_RESTRICT const          matchfinder_ctx     = (ESA_MF_CONTEXT *)mf;

    if (count > 0)
    {
        const size_t target_position = matchfinder_ctx->position + (size_t)count;

        if (matchfinder_ctx->pipeline_levels != 0)
        {
            if (matchfinder_ctx->run_pending) { esa_matchfinder_run_flush(matchfinder_ctx, matchfinder_ctx->position); }

            memset(matchfinder_ctx->prefetch, 0, sizeof(matchfinder_ctx->prefetch));

            matchfinder_ctx->pipeline_valid_levels  = matchfinder_ctx->pipeline_levels;
            matchfinder_ctx->pipeline_levels        = 0; esa_matchfinder_select(matchfinder_ctx);
            matchfinder_ctx->run_reference          = (size_t)-1;
            matchfinder_ctx->fast_limit             = 0; esa_matchfinder_select(matchfinder_ctx);
        }
        else
        {
            esa_matchfinder_settle_run(matchfinder_ctx, (uint64_t)matchfinder_ctx->position);

            if ((size_t)count >= 32) { memset(matchfinder_ctx->prefetch, 0, sizeof(matchfinder_ctx->prefetch)); }
        }

        matchfinder_ctx->position               = target_position;
        matchfinder_ctx->pipeline_valid_from    = target_position + ESA_MF_PIPELINE_SIZE;
        matchfinder_ctx->run_from               = (uint64_t)target_position;
        matchfinder_ctx->skipped                = 1;
    }
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_method_short(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    if (position < matchfinder_ctx->fast_limit) { return esa_matchfinder_find_best_match_short(matchfinder_ctx, match_cutoff, position); }
    if (ESA_MF_UNLIKELY(matchfinder_ctx->pipeline_levels == 0)) { return esa_matchfinder_find_best_match_prefetch(matchfinder_ctx, match_cutoff, position); }

    return esa_matchfinder_find_best_match_general_inline(matchfinder_ctx, match_cutoff, position, 1);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_method_depth_2(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_at_depth(matchfinder_ctx, match_cutoff, position, ESA_MF_PIPELINE_LEVELS_FAST);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_method_depth_4(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_at_depth(matchfinder_ctx, match_cutoff, position, ESA_MF_PIPELINE_LEVELS_MIN);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_method_depth_8(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_at_depth(matchfinder_ctx, match_cutoff, position, ESA_MF_PIPELINE_LEVELS);
}

static ESA_MF_NOINLINE ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_method_depth_16(ESA_MF_CONTEXT * ESA_MF_RESTRICT const matchfinder_ctx, const uint64_t match_cutoff, const size_t position)
{
    return esa_matchfinder_find_best_match_general_at_depth(matchfinder_ctx, match_cutoff, position, ESA_MF_PIPELINE_LEVELS_MAX);
}

static const ESA_MF_METHOD_SET esa_matchfinder_method_set =
{
    {
        {
            esa_matchfinder_find_best_match_prefetch,
            esa_matchfinder_find_best_match_method_short,
            esa_matchfinder_find_best_match_method_depth_2,
            esa_matchfinder_find_best_match_method_depth_4,
            esa_matchfinder_find_best_match_method_depth_8,
            esa_matchfinder_find_best_match_method_depth_16,
        },
        {
            esa_matchfinder_find_best_match_prefetch,
            esa_matchfinder_find_best_match_method_short,
            esa_matchfinder_find_best_match_adapt,
            esa_matchfinder_find_best_match_adapt,
            esa_matchfinder_find_best_match_adapt,
            esa_matchfinder_find_best_match_adapt,
        },
    }
};

ESA_MF_ENTRY void * ESA_MF_INSTANCE(esa_matchfinder_create_)(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length)
{
    if ((max_block_size     < 0) ||
        (max_block_size     > ESA_MF_MAX_BLOCK_SIZE) ||
        (min_match_length   < ESA_MF_MIN_MATCH_LENGTH) ||
        ((int64_t)max_match_length > (int64_t)ESA_MF_LCP_MAX + min_match_length - 1) ||
        (max_match_length   < min_match_length))
    {
        return NULL;
    }

    return (void *)esa_matchfinder_alloc_ctx(max_block_size, min_match_length, max_match_length, 1, &esa_matchfinder_method_set);
}

#if defined(ESA_MATCHFINDER_OPENMP)

ESA_MF_ENTRY void * ESA_MF_INSTANCE(esa_matchfinder_create_omp_)(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length, int32_t num_threads)
{
    if ((max_block_size     < 0) ||
        (max_block_size     > ESA_MF_MAX_BLOCK_SIZE) ||
        (min_match_length   < ESA_MF_MIN_MATCH_LENGTH) ||
        ((int64_t)max_match_length > (int64_t)ESA_MF_LCP_MAX + min_match_length - 1) ||
        (max_match_length   < min_match_length) ||
        (num_threads        < 0))
    {
        return NULL;
    }

    num_threads = num_threads > 0 ? num_threads : (omp_get_max_threads() / omp_get_num_threads());
    num_threads = num_threads > 0 ? num_threads : 1;

    return (void *)esa_matchfinder_alloc_ctx(max_block_size, min_match_length, max_match_length, num_threads, &esa_matchfinder_method_set);
}

#endif

#undef esa_matchfinder_pipeline_advance
#undef esa_matchfinder_pipeline_advance_tail
#undef esa_matchfinder_pipeline_fill_tail
#undef esa_matchfinder_pipeline_advance_max
#undef esa_matchfinder_pipeline_fill
#undef esa_matchfinder_pipeline_probe
#undef esa_matchfinder_set_methods
#undef esa_matchfinder_select
#undef esa_matchfinder_pipeline_adapt_small
#undef esa_matchfinder_pipeline_adapt
#undef esa_matchfinder_run_flush
#undef esa_matchfinder_update_path
#undef esa_matchfinder_step_run
#undef esa_matchfinder_settle_run
#undef esa_matchfinder_pipeline_invalidate
#undef esa_matchfinder_pipeline_rebuild
#undef esa_matchfinder_pipeline_validate
#undef esa_matchfinder_set_position
#undef esa_matchfinder_alloc_ctx
#undef esa_matchfinder_free_ctx
#undef esa_matchfinder_convert_32u_to_64u
#undef esa_matchfinder_convert_inplace_32u_to_64u
#undef esa_matchfinder_convert_inplace_32u_to_64u_omp
#undef esa_matchfinder_reset_interval_tree
#undef esa_matchfinder_reset_interval_trees_omp
#undef esa_matchfinder_fast_forward
#undef esa_matchfinder_build_interval_tree_tail
#undef esa_matchfinder_build_interval_tree
#undef esa_matchfinder_build_interval_tree_direct
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u_unpredictable
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp
#undef esa_matchfinder_compute_unpredictable_sample
#undef esa_matchfinder_compute_equal_lcp_sample
#undef esa_matchfinder_compute_direct_lcp_sample
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u_tail_direct
#undef esa_matchfinder_build_interval_tree_inplace_32u_to_64u_equal_lcp_direct
#undef esa_matchfinder_find_breakpoint
#undef esa_matchfinder_compare_range_size
#undef esa_matchfinder_build_interval_trees_largest_first
#undef esa_matchfinder_build_interval_tree_omp
#undef esa_matchfinder_find_all_matches_run
#undef esa_matchfinder_find_best_match_run
#undef esa_matchfinder_find_all_matches_prefetch
#undef esa_matchfinder_find_best_match_prefetch
#undef esa_matchfinder_update_prefetch
#undef esa_matchfinder_find_all_matches_chase
#undef esa_matchfinder_find_all_matches_long
#undef esa_matchfinder_find_all_matches_deep
#undef esa_matchfinder_find_all_matches_deep_depth_16
#undef esa_matchfinder_find_all_matches_adapt
#undef esa_matchfinder_find_all_matches_flush
#undef esa_matchfinder_find_all_matches_short_general
#undef esa_matchfinder_find_all_matches_general_depth_16
#undef esa_matchfinder_find_all_matches_in_window_general_depth_16
#undef esa_matchfinder_find_all_matches_general_inline
#undef esa_matchfinder_find_all_matches_general_inline_depth_16
#undef esa_matchfinder_find_all_matches_general_any
#undef esa_matchfinder_find_all_matches_short
#undef esa_matchfinder_find_all_matches_in_window_general
#undef esa_matchfinder_find_all_matches_general
#undef esa_matchfinder_update_chase
#undef esa_matchfinder_update_long
#undef esa_matchfinder_update_levels_8
#undef esa_matchfinder_update_levels_8_depth_16
#undef esa_matchfinder_update_levels_4
#undef esa_matchfinder_update_levels_4_depth_16
#undef esa_matchfinder_update_deep_inline
#undef esa_matchfinder_update_deep_inline_depth_16
#undef esa_matchfinder_update_deep
#undef esa_matchfinder_update_deep_depth_16
#undef esa_matchfinder_update_short_general
#undef esa_matchfinder_update
#undef esa_matchfinder_find_best_match_long
#undef esa_matchfinder_find_best_match_update_long
#undef esa_matchfinder_find_best_match_deep_value
#undef esa_matchfinder_find_best_match_deep_value_depth_16
#undef esa_matchfinder_find_best_match_chase
#undef esa_matchfinder_find_best_match_update
#undef esa_matchfinder_find_best_match_update_depth_16
#undef esa_matchfinder_find_best_match_deep
#undef esa_matchfinder_find_best_match_deep_depth_16
#undef esa_matchfinder_find_best_match_adapt
#undef esa_matchfinder_find_best_match_flush
#undef esa_matchfinder_find_best_match_short_general
#undef esa_matchfinder_find_best_match_general_depth_16
#undef esa_matchfinder_find_best_match_general_inline
#undef esa_matchfinder_find_best_match_general_at_depth
#undef esa_matchfinder_find_best_match_general_inline_depth_16
#undef esa_matchfinder_find_best_match_general_any
#undef esa_matchfinder_find_best_match_short
#undef esa_matchfinder_advance_backwards
#undef esa_matchfinder_find_best_match_method_short
#undef esa_matchfinder_find_best_match_method_depth_2
#undef esa_matchfinder_find_best_match_method_depth_4
#undef esa_matchfinder_find_best_match_method_depth_8
#undef esa_matchfinder_find_best_match_method_depth_16
#undef esa_matchfinder_method_set
#undef ESA_MF_LCP_BITS
#undef ESA_MF_LCP_MAX
#undef ESA_MF_LCP_SHIFT
#undef ESA_MF_LCP_MASK
#undef ESA_MF_OFFSET_BITS
#undef ESA_MF_OFFSET_MAX
#undef ESA_MF_OFFSET_SHIFT
#undef ESA_MF_OFFSET_MASK
#undef ESA_MF_PARENT_BITS
#undef ESA_MF_PARENT_MAX
#undef ESA_MF_PARENT_SHIFT
#undef ESA_MF_PARENT_MASK
#undef ESA_MF_MAX_MATCH_LENGTH
#undef ESA_MF_MAX_BLOCK_SIZE

#endif
