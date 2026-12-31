///
/// @file  count_avx512.hpp
/// @brief AVX512 implementation of the Sieve count methods, which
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

#ifndef COUNT_AVX512_HPP
#define COUNT_AVX512_HPP

#include "Sieve.hpp"

#include <macros.hpp>

#include <stdint.h>
#include <immintrin.h>

namespace primecount {

/// Count 1 bits inside [start, stop] using AVX512
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_range_avx512(uint64_t start, uint64_t stop) const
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
  __m512i vcnt = _mm512_setzero_si512();
  uint64_t i = start_idx + 1;

  // Compute this for loop using AVX512.
  // for (i = start_idx + 1; i < stop_idx; i++)
  //   cnt += popcnt64(sieve[i]);
  NO_UNROLL_LOOP
  for (; i + 8 < stop_idx; i += 8)
  {
    __m512i vec = _mm512_loadu_epi64(&sieve[i]);
    vec = _mm512_popcnt_epi64(vec);
    vcnt = _mm512_add_epi64(vcnt, vec);
  }

  __mmask8 mask = (__mmask8) (0xff >> (i + 8 - stop_idx));
  __m512i vec = _mm512_maskz_loadu_epi64(mask, &sieve[i]);
  vec = _mm512_popcnt_epi64(vec);
  vcnt = _mm512_add_epi64(vcnt, vec);
  cnt += _mm512_reduce_add_epi64(vcnt);

  return cnt;
}

/// Count 1 bits inside [0, stop] using the counter array
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_counter_avx512(uint64_t stop, CountState& state) const
{
  ASSERT(stop >= state.prev_stop);
  uint64_t start = state.prev_stop + 1;
  state.prev_stop = stop;

  if (start > stop)
    return state.count;

  // Quickly count the number of unsieved elements (in
  // the sieve array) up to a value that is close to
  // the stop number i.e. (stop - start) < counter_.dist.
  // We do this using the counter array, each element
  // of the counter array contains the number of
  // unsieved elements in the interval:
  // [i * counter_.dist, (i + 1) * counter_.dist[.
  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (state.counter_stop <= stop)
  {
    start = state.counter_stop;
    state.counter_stop += counter_.dist;
    state.counter_sum += counter_[state.counter_idx++];
    state.count = state.counter_sum;
  }

  // Here the remaining distance is relatively small i.e.
  // (stop - start) < counter_.dist, hence we simply
  // count the remaining number of unsieved elements by
  // linearly iterating over the sieve array.
  state.count += count_range_avx512(start, stop);

  return state.count;
}

/// Count 1 bits inside [0, stop] without using the counter array
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_scan_avx512(uint64_t stop, CountState& state) const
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

/// Count 1 bits inside [0, stop] using AVX512. The words that
/// precede the stop word are selected using a vector compare.
/// Their popcounts (<= 64) are narrowed to 8 bits and summed
/// using _mm_sad_epu8().
///
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_block_avx512(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  __m512i lanes = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7);
  __mmask8 mask = _mm512_cmpgt_epi64_mask(_mm512_set1_epi64(word % 8), lanes);
  __m512i vec = _mm512_loadu_si512(&sieve_[block * 8]);
  vec = _mm512_maskz_popcnt_epi64(mask, vec);
  __m128i cnt8 = _mm512_cvtepi64_epi8(vec);
  uint64_t cnt = counter_.prefix[block];
  cnt += _mm_cvtsi128_si64(_mm_sad_epu8(cnt8, _mm_setzero_si128()));
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using AVX512. The counters
/// and the words of counter c are summed in 64-bit lanes,
/// which are reduced only once. The bitmasks are computed
/// using vector compares.
///
#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
#endif
ALWAYS_INLINE uint64_t Sieve::count_prefix_avx512(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t counter_words = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint64_t* sieve = &sieve_[first];
  __m512i lanes = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7);
  __mmask8 counter_mask = _mm512_cmpgt_epi64_mask(_mm512_set1_epi64(c & 7), lanes);
  __m256i counters = _mm256_loadu_si256((const __m256i*) counter);
  __m512i vcnt = _mm512_maskz_cvtepu32_epi64(counter_mask, counters);
  __m512i vwords = _mm512_set1_epi64(words);

  // Same loop as in count_prefix_default()
  NO_UNROLL_LOOP
  for (uint64_t i = 0; i < counter_words; i += 8)
  {
    __mmask8 mask = _mm512_cmpgt_epi64_mask(vwords, lanes);
    __m512i vec = _mm512_loadu_si512(&sieve[i]);
    vec = _mm512_maskz_popcnt_epi64(mask, vec);
    vcnt = _mm512_add_epi64(vcnt, vec);
    lanes = _mm512_add_epi64(lanes, _mm512_set1_epi64(8));
  }

  uint64_t cnt = counter_.prefix[c / 8];
  cnt += _mm512_reduce_add_epi64(vcnt);
  cnt += _mm_popcnt_u64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

} // namespace

#endif
