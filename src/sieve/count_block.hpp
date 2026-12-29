///
/// @file  count_block.hpp
/// @brief Highly optimized methods to count the number of 1 bits
///        in the sieve array in the special leaves algorithm
///        (used in the combinatorial prime counting algorithms
///        e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat, Gourdon).
///
///        The Sieve::count_block(stop) methods defined in this file
///        use the prefix sums of init_count_method(), one per 64-byte
///        block. These methods are called very frequently. Therefore,
///        they have all been annotated using ALWAYS_INLINE.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef COUNT_BLOCK_HPP
#define COUNT_BLOCK_HPP

#include "Sieve.hpp"
#include "count_simd.hpp"

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <popcnt.hpp>

#include <stdint.h>

/// POPCNT64 /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using POPCNT64. The result is
/// the sum of: prefix[block] (the 1 bits of all previous
/// blocks), the words of the block that precede the stop word
/// and the bits <= stop of the stop word. We always count all
/// 8 words of the block using masks, as a loop over word % 8
/// words would cause branch mispredictions.
///
#define SIEVE_COUNT_BLOCK_POPCNT64(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t block = word / 8; \
  const uint64_t* sieve = &sieve_[block * 8]; \
  const uint64_t* mask = &first_words[8 - word % 8]; \
  uint64_t cnt = counter_.prefix[block]; \
  \
  cnt += popcnt64(sieve[0] & mask[0]); \
  cnt += popcnt64(sieve[1] & mask[1]); \
  cnt += popcnt64(sieve[2] & mask[2]); \
  cnt += popcnt64(sieve[3] & mask[3]); \
  cnt += popcnt64(sieve[4] & mask[4]); \
  cnt += popcnt64(sieve[5] & mask[5]); \
  cnt += popcnt64(sieve[6] & mask[6]); \
  cnt += popcnt64(sieve[7] & mask[7]); \
  cnt += popcnt64(sieve_[word] & unset_larger[stop % 240]);

/// ARM NEON /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM NEON. The 1 bits
/// of the block's words and of the stop word are summed in
/// 8-bit lanes, which are reduced only once.
///
#define SIEVE_COUNT_BLOCK_ARM_NEON(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t block = word / 8; \
  const uint64_t* sieve = &sieve_[block * 8]; \
  const uint64_t* mask = &first_words[8 - word % 8]; \
  uint64x1_t stop_word = vld1_u64(&sieve_[word]); \
  uint64x1_t stop_mask = vld1_u64(&unset_larger[stop % 240]); \
  uint8x8_t stop_cnt = vcnt_u8(vreinterpret_u8_u64(vand_u64(stop_word, stop_mask))); \
  \
  uint64x2_t vec0 = vandq_u64(vld1q_u64(&sieve[0]), vld1q_u64(&mask[0])); \
  uint64x2_t vec1 = vandq_u64(vld1q_u64(&sieve[2]), vld1q_u64(&mask[2])); \
  uint64x2_t vec2 = vandq_u64(vld1q_u64(&sieve[4]), vld1q_u64(&mask[4])); \
  uint64x2_t vec3 = vandq_u64(vld1q_u64(&sieve[6]), vld1q_u64(&mask[6])); \
  uint8x16_t cnt0 = vcntq_u8(vreinterpretq_u8_u64(vec0)); \
  uint8x16_t cnt1 = vcntq_u8(vreinterpretq_u8_u64(vec1)); \
  uint8x16_t cnt2 = vcntq_u8(vreinterpretq_u8_u64(vec2)); \
  uint8x16_t cnt3 = vcntq_u8(vreinterpretq_u8_u64(vec3)); \
  \
  /* Each 8-bit lane is <= 40, hence it cannot overflow */ \
  uint8x16_t vcnt = vaddq_u8(vaddq_u8(cnt0, cnt1), vaddq_u8(cnt2, cnt3)); \
  vcnt = vaddq_u8(vcnt, vcombine_u8(stop_cnt, vdup_n_u8(0))); \
  uint64_t cnt = counter_.prefix[block] + vaddlvq_u8(vcnt);

/// ARM SVE //////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM SVE. The words of
/// the block that precede the stop word are selected using
/// predicates. 128-bit SVE needs 4 vectors. With wider SVE the
/// predicates of the vectors beyond the block are all false.
/// This is faster in D(x) than skipping these vectors using
/// branches, which increase the register pressure.
///
#define SIEVE_COUNT_BLOCK_ARM_SVE(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t block = word / 8; \
  uint64_t words = word % 8; \
  uint64_t lanes = svcntd(); \
  const uint64_t* sieve = &sieve_[block * 8]; \
  svbool_t all = svptrue_b64(); \
  svbool_t first = svptrue_pat_b64(SV_VL1); \
  svuint64_t stop_word = svld1_u64(first, &sieve_[word]); \
  svuint64_t stop_mask = svld1_u64(first, &unset_larger[stop % 240]); \
  svuint64_t stop_bits = svand_u64_x(all, stop_word, stop_mask); \
  \
  svuint64_t vec0 = svld1_u64(svwhilelt_b64(uint64_t(0), words), sieve); \
  svuint64_t vec1 = svld1_vnum_u64(svwhilelt_b64(lanes, words), sieve, 1); \
  svuint64_t vec2 = svld1_vnum_u64(svwhilelt_b64(lanes * 2, words), sieve, 2); \
  svuint64_t vec3 = svld1_vnum_u64(svwhilelt_b64(lanes * 3, words), sieve, 3); \
  svuint64_t cnt01 = svadd_u64_x(all, svcnt_u64_x(all, vec0), svcnt_u64_x(all, vec1)); \
  svuint64_t cnt23 = svadd_u64_x(all, svcnt_u64_x(all, vec2), svcnt_u64_x(all, vec3)); \
  svuint64_t vcnt = svadd_u64_x(all, svcnt_u64_x(all, stop_bits), cnt01); \
  vcnt = svadd_u64_x(all, vcnt, cnt23); \
  uint64_t cnt = counter_.prefix[block] + svaddv_u64(all, vcnt);

/// AVX2 /////////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using AVX2. The words that
/// precede the stop word are selected using vector compares.
/// Their popcounts are summed in 8-bit lanes.
///
#define SIEVE_COUNT_BLOCK_AVX2(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t block = word / 8; \
  const uint64_t* sieve = &sieve_[block * 8]; \
  __m256i low_mask = _mm256_set1_epi8(0xf); \
  __m256i lookup = _mm256_setr_epi8( \
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, \
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4); \
  __m256i vword = _mm256_set1_epi64x(word % 8); \
  __m256i mask0 = _mm256_cmpgt_epi64(vword, _mm256_setr_epi64x(0, 1, 2, 3)); \
  __m256i mask1 = _mm256_cmpgt_epi64(vword, _mm256_setr_epi64x(4, 5, 6, 7)); \
  __m256i vec0 = _mm256_loadu_si256((const __m256i*) &sieve[0]); \
  __m256i vec1 = _mm256_loadu_si256((const __m256i*) &sieve[4]); \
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
  __m256i vcnt = _mm256_add_epi8(cnt0, cnt1); \
  vcnt = _mm256_sad_epu8(vcnt, _mm256_setzero_si256()); \
  __m128i sum = _mm_add_epi64(_mm256_castsi256_si128(vcnt), _mm256_extracti128_si256(vcnt, 1)); \
  sum = _mm_add_epi64(sum, _mm_unpackhi_epi64(sum, sum)); \
  uint64_t cnt = counter_.prefix[block]; \
  cnt += _mm_cvtsi128_si64(sum); \
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

/// AVX512 ///////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using AVX512. The words that
/// precede the stop word are selected using a vector compare.
/// Their popcounts (<= 64) are narrowed to 8 bits and summed
/// using _mm_sad_epu8().
///
#define SIEVE_COUNT_BLOCK_AVX512(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t word = stop / 240; \
  uint64_t block = word / 8; \
  __m512i lanes = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7); \
  __mmask8 mask = _mm512_cmpgt_epi64_mask(_mm512_set1_epi64(word % 8), lanes); \
  __m512i vec = _mm512_loadu_si512(&sieve_[block * 8]); \
  vec = _mm512_maskz_popcnt_epi64(mask, vec); \
  __m128i cnt8 = _mm512_cvtepi64_epi8(vec); \
  uint64_t cnt = counter_.prefix[block]; \
  cnt += _mm_cvtsi128_si64(_mm_sad_epu8(cnt8, _mm_setzero_si128())); \
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

namespace primecount {

/// Count 1 bits inside [0, stop] using the prefix sums of
/// init_count_method(). Use the fastest algorithm supported
/// by the compiler flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_block(uint64_t stop) const
{
  return SIEVE_COUNT_BLOCK_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop]
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_BLOCK_DEFAULT(uint64_t stop) const
{
  SIEVE_COUNT_BLOCK_KERNEL_DEFAULT(stop);
  return cnt;
}

#if defined(ENABLE_MULTIARCH_AVX2)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_block_avx2(uint64_t stop) const
{
  SIEVE_COUNT_BLOCK_AVX2(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_block_avx512(uint64_t stop) const
{
  SIEVE_COUNT_BLOCK_AVX512(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_block_arm_sve(uint64_t stop) const
{
  SIEVE_COUNT_BLOCK_ARM_SVE(stop);
  return cnt;
}

#endif

} // namespace

#endif
