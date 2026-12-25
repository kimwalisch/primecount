///
/// @file  count_stop.hpp
/// @brief Highly optimized methods to count the number of 1 bits
///        in the sieve array in the special leaves algorithm
///        (used in the combinatorial prime counting algorithms
///        e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat, Gourdon).
///
///        The Sieve::count(stop) methods defined in this file are
///        called very frequently. Therefore, these methods have all
///        been annotated using ALWAYS_INLINE.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef COUNT_STOP_HPP
#define COUNT_STOP_HPP

#include "Sieve.hpp"
#include "count_simd.hpp"

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <min.hpp>
#include <popcnt.hpp>

#include <stdint.h>

namespace primecount {

/// Count 1 bits inside [0, stop].
/// Use the fastest algorithm supported by the compiler
/// flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count(uint64_t stop)
{
  return SIEVE_COUNT_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop]
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_DEFAULT(uint64_t stop)
{
  ASSERT(stop >= prev_stop_);
  uint64_t start = prev_stop_ + 1;
  prev_stop_ = stop;

  if (start > stop)
    return count_;

  // Quickly count the number of unsieved elements (in
  // the sieve array) up to a value that is close to
  // the stop number i.e. (stop - start) < counter_.dist.
  // We do this using the counter array, each element
  // of the counter array contains the number of
  // unsieved elements in the interval:
  // [i * counter_.dist, (i + 1) * counter_.dist[.
  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (counter_.stop <= stop)
  {
    start = counter_.stop;
    counter_.stop += counter_.dist;
    counter_.sum += counter_[counter_.i++];
    count_ = counter_.sum;
  }

  // Here the remaining distance is relatively small i.e.
  // (stop - start) < counter_.dist, hence we simply
  // count the remaining number of unsieved elements by
  // linearly iterating over the sieve array.
  SIEVE_COUNT_KERNEL_DEFAULT(start, stop);
  count_ += cnt;

  return count_;
}

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_avx512(uint64_t stop)
{
  ASSERT(stop >= prev_stop_);
  uint64_t start = prev_stop_ + 1;
  prev_stop_ = stop;

  if (start > stop)
    return count_;

  // Quickly count the number of unsieved elements (in
  // the sieve array) up to a value that is close to
  // the stop number i.e. (stop - start) < counter_.dist.
  // We do this using the counter array, each element
  // of the counter array contains the number of
  // unsieved elements in the interval:
  // [i * counter_.dist, (i + 1) * counter_.dist[.
  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (counter_.stop <= stop)
  {
    start = counter_.stop;
    counter_.stop += counter_.dist;
    counter_.sum += counter_[counter_.i++];
    count_ = counter_.sum;
  }

  // Here the remaining distance is relatively small i.e.
  // (stop - start) < counter_.dist, hence we simply
  // count the remaining number of unsieved elements by
  // linearly iterating over the sieve array.
  SIEVE_COUNT_AVX512(start, stop);
  count_ += cnt;

  return count_;
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [0, stop]
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_arm_sve(uint64_t stop)
{
  ASSERT(stop >= prev_stop_);
  uint64_t start = prev_stop_ + 1;
  prev_stop_ = stop;

  if (start > stop)
    return count_;

  // Quickly count the number of unsieved elements (in
  // the sieve array) up to a value that is close to
  // the stop number i.e. (stop - start) < counter_.dist.
  // We do this using the counter array, each element
  // of the counter array contains the number of
  // unsieved elements in the interval:
  // [i * counter_.dist, (i + 1) * counter_.dist[.
  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (counter_.stop <= stop)
  {
    start = counter_.stop;
    counter_.stop += counter_.dist;
    counter_.sum += counter_[counter_.i++];
    count_ = counter_.sum;
  }

  // Here the remaining distance is relatively small i.e.
  // (stop - start) < counter_.dist, hence we simply
  // count the remaining number of unsieved elements by
  // linearly iterating over the sieve array.
  SIEVE_COUNT_ARM_SVE(start, stop);
  count_ += cnt;

  return count_;
}

#endif

/// Count 1 bits inside [0, stop] using the prefix sums of
/// init_prefix_sums(), one per 64-byte block. The result is
/// the sum of: prefix[block] (the 1 bits of all previous
/// blocks), the words of the block that precede the stop
/// word and the bits <= stop of the stop word. We always
/// count all 8 words of the block using masks, as a loop
/// over word % 8 words would cause branch mispredictions.
/// Use the fastest algorithm supported by the compiler
/// flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_block(uint64_t stop) const
{
  return SIEVE_COUNT_BLOCK_DEFAULT(stop);
}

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

#if !defined(ENABLE_AVX512_VPOPCNT) && \
    !defined(ENABLE_AVX2) && \
    !defined(ENABLE_ARM_SVE) && \
    !defined(ENABLE_ARM_NEON)

/// Count 1 bits inside [0, stop] using POPCNT64
ALWAYS_INLINE uint64_t Sieve::count_block_popcnt64(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  const uint64_t* sieve = &sieve_[block * 8];
  const uint64_t* mask = &first_words[8 - word % 8];
  uint64_t cnt = counter_.prefix[block];

  cnt += popcnt64(sieve[0] & mask[0]);
  cnt += popcnt64(sieve[1] & mask[1]);
  cnt += popcnt64(sieve[2] & mask[2]);
  cnt += popcnt64(sieve[3] & mask[3]);
  cnt += popcnt64(sieve[4] & mask[4]);
  cnt += popcnt64(sieve[5] & mask[5]);
  cnt += popcnt64(sieve[6] & mask[6]);
  cnt += popcnt64(sieve[7] & mask[7]);
  cnt += popcnt64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using POPCNT64
ALWAYS_INLINE uint64_t Sieve::count_prefix_popcnt64(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t iters = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)];
  const uint64_t* sieve = &sieve_[first];
  uint64_t cnt = counter_.prefix[c / 8];

  // Summing the counters in a separate uint32_t variable
  // allows the compiler to vectorize these 8 additions.
  uint32_t counter_cnt = counter[0] & counter_mask[0];
  counter_cnt += counter[1] & counter_mask[1];
  counter_cnt += counter[2] & counter_mask[2];
  counter_cnt += counter[3] & counter_mask[3];
  counter_cnt += counter[4] & counter_mask[4];
  counter_cnt += counter[5] & counter_mask[5];
  counter_cnt += counter[6] & counter_mask[6];
  counter_cnt += counter[7] & counter_mask[7];

  // This loop iterates over all words of counter c, the words
  // >= the stop word are masked out. The number of iterations
  // only depends on counter_.dist, which is constant for the
  // lifetime of the Sieve object. Hence this loop causes
  // virtually zero branch mispredictions. Iterating only up
  // to the stop word reads fewer words but is not faster, as
  // its variable number of iterations causes mispredictions.
  for (uint64_t i = 0; i < iters; i += 8)
  {
    uint64_t n = min(words, 8);
    const uint64_t* mask = &first_words[8 - n];
    words -= n;

    cnt += popcnt64(sieve[i + 0] & mask[0]);
    cnt += popcnt64(sieve[i + 1] & mask[1]);
    cnt += popcnt64(sieve[i + 2] & mask[2]);
    cnt += popcnt64(sieve[i + 3] & mask[3]);
    cnt += popcnt64(sieve[i + 4] & mask[4]);
    cnt += popcnt64(sieve[i + 5] & mask[5]);
    cnt += popcnt64(sieve[i + 6] & mask[6]);
    cnt += popcnt64(sieve[i + 7] & mask[7]);
  }

  cnt += counter_cnt;
  cnt += popcnt64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

#endif

#if defined(ENABLE_ARM_SVE) || \
    defined(ENABLE_ARM_NEON)

/// Count the 1 bits of sieve[i] & mask[i] for i < 8.
/// Returns the counts in 16 lanes of 8 bits, each <= 32.
///
ALWAYS_INLINE uint8x16_t popcnt8_arm_neon(const uint64_t* sieve,
                                          const uint64_t* mask)
{
  uint64x2_t vec0 = vandq_u64(vld1q_u64(&sieve[0]), vld1q_u64(&mask[0]));
  uint64x2_t vec1 = vandq_u64(vld1q_u64(&sieve[2]), vld1q_u64(&mask[2]));
  uint64x2_t vec2 = vandq_u64(vld1q_u64(&sieve[4]), vld1q_u64(&mask[4]));
  uint64x2_t vec3 = vandq_u64(vld1q_u64(&sieve[6]), vld1q_u64(&mask[6]));
  uint8x16_t cnt0 = vcntq_u8(vreinterpretq_u8_u64(vec0));
  uint8x16_t cnt1 = vcntq_u8(vreinterpretq_u8_u64(vec1));
  uint8x16_t cnt2 = vcntq_u8(vreinterpretq_u8_u64(vec2));
  uint8x16_t cnt3 = vcntq_u8(vreinterpretq_u8_u64(vec3));
  return vaddq_u8(vaddq_u8(cnt0, cnt1), vaddq_u8(cnt2, cnt3));
}

/// Count 1 bits inside [0, stop] using ARM NEON. The 1 bits
/// of the block's words and of the stop word are summed in
/// 8-bit lanes, which are reduced only once.
///
ALWAYS_INLINE uint64_t Sieve::count_block_arm_neon(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  const uint64_t* sieve = &sieve_[block * 8];
  const uint64_t* mask = &first_words[8 - word % 8];
  uint64x1_t stop_word = vld1_u64(&sieve_[word]);
  uint64x1_t stop_mask = vld1_u64(&unset_larger[stop % 240]);
  uint8x8_t stop_cnt = vcnt_u8(vreinterpret_u8_u64(vand_u64(stop_word, stop_mask)));

  // Each 8-bit lane is <= 40, hence it cannot overflow
  uint8x16_t cnt = popcnt8_arm_neon(sieve, mask);
  cnt = vaddq_u8(cnt, vcombine_u8(stop_cnt, vdup_n_u8(0)));

  return counter_.prefix[block] + vaddlvq_u8(cnt);
}

/// Count 1 bits inside [0, stop] using ARM NEON. The
/// counters, the words of counter c and the stop word are
/// summed in 32-bit lanes, which are reduced only once.
///
ALWAYS_INLINE uint64_t Sieve::count_prefix_arm_neon(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t iters = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)];
  const uint64_t* sieve = &sieve_[first];
  uint64x1_t stop_word = vld1_u64(&sieve_[word]);
  uint64x1_t stop_mask = vld1_u64(&unset_larger[stop % 240]);
  uint8x8_t stop_cnt = vcnt_u8(vreinterpret_u8_u64(vand_u64(stop_word, stop_mask)));

  uint32x4_t cnt0 = vandq_u32(vld1q_u32(&counter[0]), vld1q_u32(&counter_mask[0]));
  uint32x4_t cnt1 = vandq_u32(vld1q_u32(&counter[4]), vld1q_u32(&counter_mask[4]));
  uint32x4_t cnt = vaddq_u32(cnt0, cnt1);
  cnt = vaddw_u16(cnt, vpaddl_u8(stop_cnt));

  // Same loop as in count_prefix_popcnt64()
  for (uint64_t i = 0; i < iters; i += 8)
  {
    uint64_t n = min(words, 8);
    const uint64_t* mask = &first_words[8 - n];
    words -= n;

    uint8x16_t cnt8 = popcnt8_arm_neon(&sieve[i], mask);
    cnt = vpadalq_u16(cnt, vpaddlq_u8(cnt8));
  }

  return counter_.prefix[c / 8] + vaddvq_u32(cnt);
}

#endif

#if defined(ENABLE_AVX2) || \
    defined(ENABLE_MULTIARCH_AVX2)

/// Count 1 bits inside [0, stop] using POPCNT. Unlike
/// popcnt64(), _mm_popcnt_u64() never checks at runtime
/// whether the CPU supports the POPCNT instruction.
///
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_block_avx2(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  const uint64_t* sieve = &sieve_[block * 8];
  const uint64_t* mask = &first_words[8 - word % 8];
  uint64_t cnt = counter_.prefix[block];

  cnt += _mm_popcnt_u64(sieve[0] & mask[0]);
  cnt += _mm_popcnt_u64(sieve[1] & mask[1]);
  cnt += _mm_popcnt_u64(sieve[2] & mask[2]);
  cnt += _mm_popcnt_u64(sieve[3] & mask[3]);
  cnt += _mm_popcnt_u64(sieve[4] & mask[4]);
  cnt += _mm_popcnt_u64(sieve[5] & mask[5]);
  cnt += _mm_popcnt_u64(sieve[6] & mask[6]);
  cnt += _mm_popcnt_u64(sieve[7] & mask[7]);
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using POPCNT,
/// the 8 counters are summed using AVX2.
///
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx2(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t iters = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)];
  const uint64_t* sieve = &sieve_[first];
  uint64_t cnt = counter_.prefix[c / 8];

  __m256i counters = _mm256_loadu_si256((const __m256i*) counter);
  __m256i masks = _mm256_loadu_si256((const __m256i*) counter_mask);
  counters = _mm256_and_si256(counters, masks);
  __m128i sum = _mm_add_epi32(_mm256_castsi256_si128(counters),
                              _mm256_extracti128_si256(counters, 1));
  sum = _mm_add_epi32(sum, _mm_unpackhi_epi64(sum, sum));
  sum = _mm_add_epi32(sum, _mm_shuffle_epi32(sum, _MM_SHUFFLE(2, 3, 0, 1)));
  uint32_t counter_cnt = _mm_cvtsi128_si32(sum);

  // Same loop as in count_prefix_popcnt64()
  for (uint64_t i = 0; i < iters; i += 8)
  {
    uint64_t n = min(words, 8);
    const uint64_t* mask = &first_words[8 - n];
    words -= n;

    cnt += _mm_popcnt_u64(sieve[i + 0] & mask[0]);
    cnt += _mm_popcnt_u64(sieve[i + 1] & mask[1]);
    cnt += _mm_popcnt_u64(sieve[i + 2] & mask[2]);
    cnt += _mm_popcnt_u64(sieve[i + 3] & mask[3]);
    cnt += _mm_popcnt_u64(sieve[i + 4] & mask[4]);
    cnt += _mm_popcnt_u64(sieve[i + 5] & mask[5]);
    cnt += _mm_popcnt_u64(sieve[i + 6] & mask[6]);
    cnt += _mm_popcnt_u64(sieve[i + 7] & mask[7]);
  }

  cnt += counter_cnt;
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

#endif

#if defined(ENABLE_AVX512_VPOPCNT) || \
    defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop] using AVX512. The words of
/// the block that precede the stop word are selected using
/// a bitmask instead of a mask table.
///
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_block_avx512(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  __mmask8 mask = (__mmask8) ((1u << (word % 8)) - 1);
  __m512i vec = _mm512_loadu_si512(&sieve_[block * 8]);
  vec = _mm512_maskz_popcnt_epi64(mask, vec);
  uint64_t cnt = counter_.prefix[block];
  cnt += _mm512_reduce_add_epi64(vec);
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using AVX512. The counters
/// and the words of counter c are summed in 64-bit lanes,
/// which are reduced only once.
///
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx512(uint64_t stop) const
{
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t iters = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint64_t* sieve = &sieve_[first];
  __mmask8 counter_mask = (__mmask8) ((1u << (c & 7)) - 1);
  __m256i counters = _mm256_loadu_si256((const __m256i*) counter);
  __m512i vcnt = _mm512_maskz_cvtepu32_epi64(counter_mask, counters);

  // Same loop as in count_prefix_popcnt64()
  for (uint64_t i = 0; i < iters; i += 8)
  {
    uint64_t n = min(words, 8);
    __mmask8 mask = (__mmask8) ((1u << n) - 1);
    words -= n;

    __m512i vec = _mm512_loadu_si512(&sieve[i]);
    vec = _mm512_maskz_popcnt_epi64(mask, vec);
    vcnt = _mm512_add_epi64(vcnt, vec);
  }

  uint64_t cnt = counter_.prefix[c / 8];
  cnt += _mm512_reduce_add_epi64(vcnt);
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

#endif

} // namespace

#endif
