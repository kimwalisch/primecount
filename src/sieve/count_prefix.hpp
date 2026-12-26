///
/// @file  count_prefix.hpp
/// @brief Highly optimized methods to count the number of 1 bits
///        in the sieve array in the special leaves algorithm
///        (used in the combinatorial prime counting algorithms
///        e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat, Gourdon).
///
///        The Sieve::count_prefix(stop) methods defined in this file
///        use the prefix sums of init_prefix_sums(), one per 8
///        counters. These methods are called very frequently.
///        Therefore, they have all been annotated using ALWAYS_INLINE.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef COUNT_PREFIX_HPP
#define COUNT_PREFIX_HPP

#include "Sieve.hpp"
#include "count_simd.hpp"

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <min.hpp>
#include <popcnt.hpp>

#include <stdint.h>

/// POPCNT64 /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using POPCNT64
#define SIEVE_COUNT_PREFIX_POPCNT64(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t shift = counter_.log2_dist - 3; \
  uint64_t iters = 1ull << shift; \
  uint64_t c = word >> shift; \
  uint64_t first = c << shift; \
  uint64_t words = word - first; \
  const uint32_t* counter = &counter_.counter[c & ~7ull]; \
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)]; \
  const uint64_t* sieve = &sieve_[first]; \
  uint64_t cnt = counter_.prefix[c / 8]; \
  \
  /* Summing the counters in a separate uint32_t variable */ \
  /* allows the compiler to vectorize these 8 additions. */ \
  uint32_t counter_cnt = counter[0] & counter_mask[0]; \
  counter_cnt += counter[1] & counter_mask[1]; \
  counter_cnt += counter[2] & counter_mask[2]; \
  counter_cnt += counter[3] & counter_mask[3]; \
  counter_cnt += counter[4] & counter_mask[4]; \
  counter_cnt += counter[5] & counter_mask[5]; \
  counter_cnt += counter[6] & counter_mask[6]; \
  counter_cnt += counter[7] & counter_mask[7]; \
  \
  /* This loop iterates over all words of counter c, the words */ \
  /* >= the stop word are masked out. The number of iterations */ \
  /* only depends on counter_.dist, which is constant for the */ \
  /* lifetime of the Sieve object. Hence this loop causes */ \
  /* virtually zero branch mispredictions. Iterating only up */ \
  /* to the stop word reads fewer words but is not faster, as */ \
  /* its variable number of iterations causes mispredictions. */ \
  for (uint64_t i = 0; i < iters; i += 8) \
  { \
    uint64_t n = min(words, 8); \
    const uint64_t* mask = &first_words[8 - n]; \
    words -= n; \
    \
    cnt += popcnt64(sieve[i + 0] & mask[0]); \
    cnt += popcnt64(sieve[i + 1] & mask[1]); \
    cnt += popcnt64(sieve[i + 2] & mask[2]); \
    cnt += popcnt64(sieve[i + 3] & mask[3]); \
    cnt += popcnt64(sieve[i + 4] & mask[4]); \
    cnt += popcnt64(sieve[i + 5] & mask[5]); \
    cnt += popcnt64(sieve[i + 6] & mask[6]); \
    cnt += popcnt64(sieve[i + 7] & mask[7]); \
  } \
  \
  cnt += counter_cnt; \
  cnt += popcnt64(sieve_[word] & unset_larger[stop % 240]);

/// ARM NEON /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM NEON. The
/// counters, the words of counter c and the stop word are
/// summed in 32-bit lanes, which are reduced only once.
///
#define SIEVE_COUNT_PREFIX_ARM_NEON(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t shift = counter_.log2_dist - 3; \
  uint64_t iters = 1ull << shift; \
  uint64_t c = word >> shift; \
  uint64_t first = c << shift; \
  uint64_t words = word - first; \
  const uint32_t* counter = &counter_.counter[c & ~7ull]; \
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)]; \
  const uint64_t* sieve = &sieve_[first]; \
  uint64x1_t stop_word = vld1_u64(&sieve_[word]); \
  uint64x1_t stop_mask = vld1_u64(&unset_larger[stop % 240]); \
  uint8x8_t stop_cnt = vcnt_u8(vreinterpret_u8_u64(vand_u64(stop_word, stop_mask))); \
  uint32x4_t counters0 = vandq_u32(vld1q_u32(&counter[0]), vld1q_u32(&counter_mask[0])); \
  uint32x4_t counters1 = vandq_u32(vld1q_u32(&counter[4]), vld1q_u32(&counter_mask[4])); \
  uint32x4_t vcnt = vaddq_u32(counters0, counters1); \
  vcnt = vaddw_u16(vcnt, vpaddl_u8(stop_cnt)); \
  \
  /* Same loop as in SIEVE_COUNT_PREFIX_POPCNT64() */ \
  for (uint64_t i = 0; i < iters; i += 8) \
  { \
    uint64_t n = min(words, 8); \
    const uint64_t* mask = &first_words[8 - n]; \
    words -= n; \
    \
    uint64x2_t vec0 = vandq_u64(vld1q_u64(&sieve[i + 0]), vld1q_u64(&mask[0])); \
    uint64x2_t vec1 = vandq_u64(vld1q_u64(&sieve[i + 2]), vld1q_u64(&mask[2])); \
    uint64x2_t vec2 = vandq_u64(vld1q_u64(&sieve[i + 4]), vld1q_u64(&mask[4])); \
    uint64x2_t vec3 = vandq_u64(vld1q_u64(&sieve[i + 6]), vld1q_u64(&mask[6])); \
    uint8x16_t cnt0 = vcntq_u8(vreinterpretq_u8_u64(vec0)); \
    uint8x16_t cnt1 = vcntq_u8(vreinterpretq_u8_u64(vec1)); \
    uint8x16_t cnt2 = vcntq_u8(vreinterpretq_u8_u64(vec2)); \
    uint8x16_t cnt3 = vcntq_u8(vreinterpretq_u8_u64(vec3)); \
    uint8x16_t cnt8 = vaddq_u8(vaddq_u8(cnt0, cnt1), vaddq_u8(cnt2, cnt3)); \
    vcnt = vpadalq_u16(vcnt, vpaddlq_u8(cnt8)); \
  } \
  \
  uint64_t cnt = counter_.prefix[c / 8] + vaddvq_u32(vcnt);

/// ARM SVE //////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM SVE. The counters
/// that precede c and the words that precede the stop word
/// are selected using predicates instead of mask tables. The
/// counters, the words of counter c and the stop word are
/// summed in 32-bit lanes, which are reduced only once.
///
#define SIEVE_COUNT_PREFIX_ARM_SVE(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t shift = counter_.log2_dist - 3; \
  uint64_t iters = 1ull << shift; \
  uint64_t c = word >> shift; \
  uint64_t first = c << shift; \
  uint64_t words = word - first; \
  uint64_t lanes = svcntd(); \
  const uint32_t* counter = &counter_.counter[c & ~7ull]; \
  const uint64_t* sieve = &sieve_[first]; \
  svbool_t all = svptrue_b32(); \
  svbool_t first_lane = svptrue_pat_b64(SV_VL1); \
  svuint64_t stop_word = svld1_u64(first_lane, &sieve_[word]); \
  svuint64_t stop_mask = svld1_u64(first_lane, &unset_larger[stop % 240]); \
  svuint64_t stop_bits = svand_u64_x(all, stop_word, stop_mask); \
  svuint32_t counters0 = svld1_u32(svwhilelt_b32(uint64_t(0), c & 7), counter); \
  svuint32_t counters1 = svld1_vnum_u32(svwhilelt_b32(lanes * 2, c & 7), counter, 1); \
  svuint32_t vcnt = svadd_u32_x(all, counters0, counters1); \
  vcnt = svadd_u32_x(all, vcnt, svcnt_u32_x(all, svreinterpret_u32_u64(stop_bits))); \
  \
  /* Same loop as in SIEVE_COUNT_PREFIX_POPCNT64(), */ \
  /* 128-bit SVE counts 8 words per iteration */ \
  for (uint64_t i = 0; i < iters; i += lanes * 4) \
  { \
    svuint64_t vec0 = svld1_u64(svwhilelt_b64(i, words), &sieve[i]); \
    svuint64_t vec1 = svld1_vnum_u64(svwhilelt_b64(i + lanes, words), &sieve[i], 1); \
    svuint64_t vec2 = svld1_vnum_u64(svwhilelt_b64(i + lanes * 2, words), &sieve[i], 2); \
    svuint64_t vec3 = svld1_vnum_u64(svwhilelt_b64(i + lanes * 3, words), &sieve[i], 3); \
    svuint32_t cnt0 = svcnt_u32_x(all, svreinterpret_u32_u64(vec0)); \
    svuint32_t cnt1 = svcnt_u32_x(all, svreinterpret_u32_u64(vec1)); \
    svuint32_t cnt2 = svcnt_u32_x(all, svreinterpret_u32_u64(vec2)); \
    svuint32_t cnt3 = svcnt_u32_x(all, svreinterpret_u32_u64(vec3)); \
    svuint32_t cnt01 = svadd_u32_x(all, cnt0, cnt1); \
    svuint32_t cnt23 = svadd_u32_x(all, cnt2, cnt3); \
    vcnt = svadd_u32_x(all, vcnt, svadd_u32_x(all, cnt01, cnt23)); \
  } \
  \
  uint64_t cnt = counter_.prefix[c / 8] + svaddv_u32(all, vcnt);

/// AVX2 /////////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using AVX2. The counters
/// and the words of counter c are summed in 32-bit lanes,
/// which are reduced only once. The bitmasks are computed
/// using vector compares.
///
#define SIEVE_COUNT_PREFIX_AVX2(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t shift = counter_.log2_dist - 3; \
  uint64_t iters = 1ull << shift; \
  uint64_t c = word >> shift; \
  uint64_t first = c << shift; \
  uint64_t words = word - first; \
  const uint32_t* counter = &counter_.counter[c & ~7ull]; \
  const uint64_t* sieve = &sieve_[first]; \
  __m256i low_mask = _mm256_set1_epi8(0xf); \
  __m256i lookup = _mm256_setr_epi8( \
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, \
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4); \
  __m256i lanes32 = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7); \
  __m256i counter_mask = _mm256_cmpgt_epi32(_mm256_set1_epi32(c & 7), lanes32); \
  __m256i counters = _mm256_loadu_si256((const __m256i*) counter); \
  __m256i vcnt = _mm256_and_si256(counters, counter_mask); \
  __m256i vwords = _mm256_set1_epi64x(words); \
  __m256i lanes0 = _mm256_setr_epi64x(0, 1, 2, 3); \
  __m256i lanes1 = _mm256_setr_epi64x(4, 5, 6, 7); \
  \
  /* Same loop as in SIEVE_COUNT_PREFIX_POPCNT64() */ \
  for (uint64_t i = 0; i < iters; i += 8) \
  { \
    __m256i mask0 = _mm256_cmpgt_epi64(vwords, lanes0); \
    __m256i mask1 = _mm256_cmpgt_epi64(vwords, lanes1); \
    __m256i vec0 = _mm256_loadu_si256((const __m256i*) &sieve[i]); \
    __m256i vec1 = _mm256_loadu_si256((const __m256i*) &sieve[i + 4]); \
    \
    /* Count the 1 bits of each byte using 4-bit lookup tables */ \
    vec0 = _mm256_and_si256(vec0, mask0); \
    __m256i low0 = _mm256_and_si256(vec0, low_mask); \
    __m256i high0 = _mm256_and_si256(_mm256_srli_epi16(vec0, 4), low_mask); \
    __m256i cnt0 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low0), _mm256_shuffle_epi8(lookup, high0)); \
    vec1 = _mm256_and_si256(vec1, mask1); \
    __m256i low1 = _mm256_and_si256(vec1, low_mask); \
    __m256i high1 = _mm256_and_si256(_mm256_srli_epi16(vec1, 4), low_mask); \
    __m256i cnt1 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low1), _mm256_shuffle_epi8(lookup, high1)); \
    \
    __m256i cnt8 = _mm256_add_epi8(cnt0, cnt1); \
    vcnt = _mm256_add_epi32(vcnt, _mm256_sad_epu8(cnt8, _mm256_setzero_si256())); \
    lanes0 = _mm256_add_epi64(lanes0, _mm256_set1_epi64x(8)); \
    lanes1 = _mm256_add_epi64(lanes1, _mm256_set1_epi64x(8)); \
  } \
  \
  __m128i sum = _mm_add_epi32(_mm256_castsi256_si128(vcnt), _mm256_extracti128_si256(vcnt, 1)); \
  sum = _mm_add_epi32(sum, _mm_unpackhi_epi64(sum, sum)); \
  sum = _mm_add_epi32(sum, _mm_shuffle_epi32(sum, _MM_SHUFFLE(2, 3, 0, 1))); \
  uint64_t cnt = counter_.prefix[c / 8]; \
  cnt += _mm_cvtsi128_si32(sum); \
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

/// AVX512 ///////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using AVX512. The counters
/// and the words of counter c are summed in 64-bit lanes,
/// which are reduced only once. The bitmasks are computed
/// using vector compares.
///
#define SIEVE_COUNT_PREFIX_AVX512(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t shift = counter_.log2_dist - 3; \
  uint64_t iters = 1ull << shift; \
  uint64_t c = word >> shift; \
  uint64_t first = c << shift; \
  uint64_t words = word - first; \
  const uint32_t* counter = &counter_.counter[c & ~7ull]; \
  const uint64_t* sieve = &sieve_[first]; \
  __m512i lanes = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7); \
  __mmask8 counter_mask = _mm512_cmpgt_epi64_mask(_mm512_set1_epi64(c & 7), lanes); \
  __m256i counters = _mm256_loadu_si256((const __m256i*) counter); \
  __m512i vcnt = _mm512_maskz_cvtepu32_epi64(counter_mask, counters); \
  __m512i vwords = _mm512_set1_epi64(words); \
  \
  /* Same loop as in SIEVE_COUNT_PREFIX_POPCNT64() */ \
  for (uint64_t i = 0; i < iters; i += 8) \
  { \
    __mmask8 mask = _mm512_cmpgt_epi64_mask(vwords, lanes); \
    __m512i vec = _mm512_loadu_si512(&sieve[i]); \
    vec = _mm512_maskz_popcnt_epi64(mask, vec); \
    vcnt = _mm512_add_epi64(vcnt, vec); \
    lanes = _mm512_add_epi64(lanes, _mm512_set1_epi64(8)); \
  } \
  \
  uint64_t cnt = counter_.prefix[c / 8]; \
  cnt += _mm512_reduce_add_epi64(vcnt); \
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

namespace primecount {

/// Count 1 bits inside [0, stop] using the prefix sums of
/// init_prefix_sums(), one per 8 counters. Each counter
/// spans 2^shift words. Let c be the counter that contains
/// the stop word, the result is the sum of: prefix[c / 8]
/// (the 1 bits of all previous groups of 8 counters), the
/// counters of c's group that precede c, the words of
/// counter c that precede the stop word and the bits <= stop
/// of the stop word. Use the fastest algorithm supported by
/// the compiler flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_prefix(uint64_t stop) const
{
  return SIEVE_COUNT_PREFIX_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop]
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_PREFIX_DEFAULT(uint64_t stop) const
{
  SIEVE_COUNT_PREFIX_KERNEL_DEFAULT(stop);
  return cnt;
}

#if defined(ENABLE_MULTIARCH_AVX2)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx2(uint64_t stop) const
{
  SIEVE_COUNT_PREFIX_AVX2(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx512(uint64_t stop) const
{
  SIEVE_COUNT_PREFIX_AVX512(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_prefix_arm_sve(uint64_t stop) const
{
  SIEVE_COUNT_PREFIX_ARM_SVE(stop);
  return cnt;
}

#endif

} // namespace

#endif
