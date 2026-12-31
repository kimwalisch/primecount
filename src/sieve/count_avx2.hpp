///
/// @file  count_avx2.hpp
/// @brief AVX2 implementation of the Sieve count methods, which
///        count the number of 1 bits in the sieve array in the
///        special leaves algorithm (used in the combinatorial prime
///        counting algorithms e.g. Lagarias-Miller-Odlyzko,
///        Deleglise-Rivat, Gourdon).
///
///        These methods are called very frequently. Therefore, they
///        have all been annotated using ALWAYS_INLINE.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef COUNT_AVX2_HPP
#define COUNT_AVX2_HPP

#include "Sieve.hpp"

#include <macros.hpp>

#include <stdint.h>
#include <immintrin.h>

namespace primecount {

/// Count 1 bits inside [start, stop] using POPCNT. Unlike
/// popcnt64(), _mm_popcnt_u64() never checks at runtime
/// whether the CPU supports the POPCNT instruction.
///
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_range_avx2(uint64_t start, uint64_t stop) const
{
  ASSERT(start <= stop);
  ASSERT(stop - start < segment_size());
  uint64_t start_idx = start / 240;
  uint64_t stop_idx = stop / 240;
  uint64_t m1 = unset_smaller[start % 240];
  uint64_t m2 = unset_larger[stop % 240];

  // Branchfree bitmask calculation:
  // if (start_idx == stop_idx) m1 = m1 & m2;
  // if (start_idx == stop_idx) m2 = 0;
  CONDITIONAL_MOVE(start_idx == stop_idx, m1, m1 & m2);
  CONDITIONAL_MOVE(start_idx == stop_idx, m2, 0);

  const uint64_t* sieve = sieve_.data();
  uint64_t start_bits = sieve[start_idx] & m1;
  uint64_t stop_bits = sieve[stop_idx] & m2;
  uint64_t cnt = _mm_popcnt_u64(start_bits);
  cnt += _mm_popcnt_u64(stop_bits);

  NO_UNROLL_LOOP
  for (uint64_t i = start_idx + 1; i < stop_idx; i++)
    cnt += _mm_popcnt_u64(sieve[i]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using the counter array
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_counter_avx2(uint64_t stop)
{
  ASSERT(stop >= prev_stop_);
  uint64_t start = prev_stop_ + 1;
  uint64_t count = count_;
  prev_stop_ = stop;

  if (start > stop)
    return count;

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
    count = counter_.sum;
  }

  // Here the remaining distance is relatively small i.e.
  // (stop - start) < counter_.dist, hence we simply
  // count the remaining number of unsieved elements by
  // linearly iterating over the sieve array.
  count += count_range_avx2(start, stop);
  count_ = count;

  return count;
}

/// Count 1 bits inside [0, stop] without using the counter array
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_scan_avx2(uint64_t stop, CountState& state) const
{
  ASSERT(stop < segment_size());
  uint64_t stop_idx = stop / 240;
  uint64_t stop_mask = unset_larger[stop % 240];
  uint64_t i = state.word_idx;
  uint64_t cnt = state.word_sum;
  ASSERT(i <= stop_idx);
  const uint64_t* sieve = sieve_.data();

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i++]);
  cnt += _mm_popcnt_u64(sieve[i]) * (i < stop_idx);
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (i < stop_idx)
    cnt += _mm_popcnt_u64(sieve[i++]);

  state.word_idx = i;
  state.word_sum = cnt;

  return cnt + _mm_popcnt_u64(sieve[stop_idx] & stop_mask);
}

/// Count 1 bits inside [0, stop] using AVX2. The words that
/// precede the stop word are selected using vector compares.
/// Their popcounts are summed in 8-bit lanes.
///
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_block_avx2(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t stop_mask = unset_larger[stop % 240];
  uint64_t block = word / 8;
  const uint64_t* sieve = &sieve_[block * 8];
  __m256i low_mask = _mm256_set1_epi8(0xf);
  __m256i lookup = _mm256_setr_epi8(
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4,
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
  __m256i vword = _mm256_set1_epi64x(word % 8);
  __m256i mask0 = _mm256_cmpgt_epi64(vword, _mm256_setr_epi64x(0, 1, 2, 3));
  __m256i mask1 = _mm256_cmpgt_epi64(vword, _mm256_setr_epi64x(4, 5, 6, 7));
  __m256i vec0 = _mm256_loadu_si256((const __m256i*) &sieve[0]);
  __m256i vec1 = _mm256_loadu_si256((const __m256i*) &sieve[4]);

  // Count the 1 bits of each byte using 4-bit lookup tables
  vec0 = _mm256_and_si256(vec0, mask0);
  __m256i low0 = _mm256_and_si256(vec0, low_mask);
  __m256i high0 = _mm256_and_si256(_mm256_srli_epi16(vec0, 4), low_mask);
  __m256i cnt0 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low0), _mm256_shuffle_epi8(lookup, high0));
  vec1 = _mm256_and_si256(vec1, mask1);
  __m256i low1 = _mm256_and_si256(vec1, low_mask);
  __m256i high1 = _mm256_and_si256(_mm256_srli_epi16(vec1, 4), low_mask);
  __m256i cnt1 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low1), _mm256_shuffle_epi8(lookup, high1));

  __m256i vcnt = _mm256_add_epi8(cnt0, cnt1);
  vcnt = _mm256_sad_epu8(vcnt, _mm256_setzero_si256());
  __m128i sum = _mm_add_epi64(_mm256_castsi256_si128(vcnt), _mm256_extracti128_si256(vcnt, 1));
  sum = _mm_add_epi64(sum, _mm_unpackhi_epi64(sum, sum));
  uint64_t cnt = counter_.prefix[block];
  cnt += _mm_cvtsi128_si64(sum);
  cnt += _mm_popcnt_u64(sieve_[word] & stop_mask);

  return cnt;
}

/// Count 1 bits inside [0, stop] using AVX2. The counters
/// and the words of counter c are summed in 32-bit lanes,
/// which are reduced only once. The bitmasks are computed
/// using vector compares.
///
#if defined(ENABLE_MULTIARCH_AVX2)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx2(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t stop_mask = unset_larger[stop % 240];
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t counter_words = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint64_t* sieve = &sieve_[first];
  __m256i low_mask = _mm256_set1_epi8(0xf);
  __m256i lookup = _mm256_setr_epi8(
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4,
    0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
  __m256i lanes32 = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
  __m256i counter_mask = _mm256_cmpgt_epi32(_mm256_set1_epi32(c & 7), lanes32);
  __m256i counters = _mm256_loadu_si256((const __m256i*) counter);
  __m256i vcnt = _mm256_and_si256(counters, counter_mask);
  __m256i vwords = _mm256_set1_epi64x(words);
  __m256i lanes0 = _mm256_setr_epi64x(0, 1, 2, 3);
  __m256i lanes1 = _mm256_setr_epi64x(4, 5, 6, 7);

  // Same loop as in count_prefix_default()
  NO_UNROLL_LOOP
  for (uint64_t i = 0; i < counter_words; i += 8)
  {
    __m256i mask0 = _mm256_cmpgt_epi64(vwords, lanes0);
    __m256i mask1 = _mm256_cmpgt_epi64(vwords, lanes1);
    __m256i vec0 = _mm256_loadu_si256((const __m256i*) &sieve[i]);
    __m256i vec1 = _mm256_loadu_si256((const __m256i*) &sieve[i + 4]);

    // Count the 1 bits of each byte using 4-bit lookup tables
    vec0 = _mm256_and_si256(vec0, mask0);
    __m256i low0 = _mm256_and_si256(vec0, low_mask);
    __m256i high0 = _mm256_and_si256(_mm256_srli_epi16(vec0, 4), low_mask);
    __m256i cnt0 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low0), _mm256_shuffle_epi8(lookup, high0));
    vec1 = _mm256_and_si256(vec1, mask1);
    __m256i low1 = _mm256_and_si256(vec1, low_mask);
    __m256i high1 = _mm256_and_si256(_mm256_srli_epi16(vec1, 4), low_mask);
    __m256i cnt1 = _mm256_add_epi8(_mm256_shuffle_epi8(lookup, low1), _mm256_shuffle_epi8(lookup, high1));

    __m256i cnt8 = _mm256_add_epi8(cnt0, cnt1);
    vcnt = _mm256_add_epi32(vcnt, _mm256_sad_epu8(cnt8, _mm256_setzero_si256()));
    vwords = _mm256_sub_epi64(vwords, _mm256_set1_epi64x(8));
  }

  __m128i sum = _mm_add_epi32(_mm256_castsi256_si128(vcnt), _mm256_extracti128_si256(vcnt, 1));
  sum = _mm_add_epi32(sum, _mm_unpackhi_epi64(sum, sum));
  sum = _mm_add_epi32(sum, _mm_shuffle_epi32(sum, _MM_SHUFFLE(2, 3, 0, 1)));
  uint64_t cnt = counter_.prefix[c / 8];
  cnt += _mm_cvtsi128_si32(sum);
  cnt += _mm_popcnt_u64(sieve_[word] & stop_mask);

  return cnt;
}

} // namespace

#endif
