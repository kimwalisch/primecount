///
/// @file  count_arm_sve.hpp
/// @brief ARM SVE implementation of the Sieve count methods, which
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

#ifndef COUNT_ARM_SVE_HPP
#define COUNT_ARM_SVE_HPP

#include "Sieve.hpp"

#include <macros.hpp>
#include <popcnt.hpp>

#include <stdint.h>
#include <arm_sve.h>

namespace primecount {

/// Count 1 bits inside [start, stop] using ARM SVE
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE uint64_t Sieve::count_range_arm_sve(uint64_t start, uint64_t stop) const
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
  ASSERT(svcntd() >= 2);
  svuint64_t bounds = svinsr_n_u64(svdup_u64(start_bits), stop_bits);
  bounds = svcnt_u64_z(svwhilelt_b64(0, 2), bounds);
  svuint64_t vcnt = svdup_u64(0);
  uint64_t i = start_idx + 1;

  // Compute this for loop using ARM SVE.
  // for (i = start_idx + 1; i < stop_idx; i++)
  //   cnt += popcnt64(sieve[i]);
  NO_UNROLL_LOOP
  for (; i + svcntd() < stop_idx; i += svcntd())
  {
    svuint64_t vec = svld1_u64(svptrue_b64(), &sieve[i]);
    vec = svcnt_u64_x(svptrue_b64(), vec);
    vcnt = svadd_u64_x(svptrue_b64(), vcnt, vec);
  }

  svbool_t pg = svwhilelt_b64(i, stop_idx);
  svuint64_t vec = svld1_u64(pg, &sieve[i]);
  vec = svcnt_u64_z(pg, vec);
  vcnt = svadd_u64_x(svptrue_b64(), vcnt, vec);
  vcnt = svadd_u64_x(svptrue_b64(), vcnt, bounds);

  return svaddv_u64(svptrue_b64(), vcnt);
}

/// Count 1 bits inside [0, stop] using the counter array
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE uint64_t Sieve::count_counter_arm_sve(uint64_t stop, CountState& state) const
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
  state.count += count_range_arm_sve(start, stop);

  return state.count;
}

/// Count 1 bits inside [0, stop] without using the counter array
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE uint64_t Sieve::count_scan_arm_sve(uint64_t stop, CountState& state) const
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
  cnt += popcnt64(sieve[i]) * (i < stop_idx);
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  NO_VECTORIZE_LOOP
  while (i < stop_idx)
    cnt += popcnt64(sieve[i++]);

  state.word_idx = i;
  state.word_sum = cnt;

  return cnt + popcnt64(sieve[stop_idx] & stop_mask);
}

/// Count 1 bits inside [0, stop] using ARM SVE. The words of
/// the block that precede the stop word are selected using
/// predicates. 128-bit SVE needs 4 vectors. With wider SVE the
/// predicates of the vectors beyond the block are all false.
/// This is faster in D(x) than skipping these vectors using
/// branches, which increase the register pressure.
///
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE uint64_t Sieve::count_block_arm_sve(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t block = word / 8;
  uint64_t words = word % 8;
  uint64_t lanes = svcntd();
  const uint64_t* sieve = &sieve_[block * 8];
  svbool_t all = svptrue_b64();
  svbool_t first_lane = svptrue_pat_b64(SV_VL1);
  svuint64_t stop_word = svld1_u64(first_lane, &sieve_[word]);
  svuint64_t stop_mask = svld1_u64(first_lane, &unset_larger[stop % 240]);
  svuint64_t stop_bits = svand_u64_x(all, stop_word, stop_mask);

  svuint64_t vec0 = svld1_u64(svwhilelt_b64(uint64_t(0), words), sieve);
  svuint64_t vec1 = svld1_vnum_u64(svwhilelt_b64(lanes, words), sieve, 1);
  svuint64_t vec2 = svld1_vnum_u64(svwhilelt_b64(lanes * 2, words), sieve, 2);
  svuint64_t vec3 = svld1_vnum_u64(svwhilelt_b64(lanes * 3, words), sieve, 3);
  svuint64_t cnt01 = svadd_u64_x(all, svcnt_u64_x(all, vec0), svcnt_u64_x(all, vec1));
  svuint64_t cnt23 = svadd_u64_x(all, svcnt_u64_x(all, vec2), svcnt_u64_x(all, vec3));
  svuint64_t vcnt = svadd_u64_x(all, svcnt_u64_x(all, stop_bits), cnt01);
  vcnt = svadd_u64_x(all, vcnt, cnt23);

  return counter_.prefix[block] + svaddv_u64(all, vcnt);
}

/// Count 1 bits inside [0, stop] using ARM SVE. The counters
/// that precede c and the words that precede the stop word
/// are selected using predicates instead of mask tables. The
/// counters, the words of counter c and the stop word are
/// summed in 32-bit lanes, which are reduced only once.
///
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE uint64_t Sieve::count_prefix_arm_sve(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t counter_words = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  uint64_t lanes = svcntd();
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint64_t* sieve = &sieve_[first];
  svbool_t all = svptrue_b32();
  svbool_t first_lane = svptrue_pat_b64(SV_VL1);
  svuint64_t stop_word = svld1_u64(first_lane, &sieve_[word]);
  svuint64_t stop_mask = svld1_u64(first_lane, &unset_larger[stop % 240]);
  svuint64_t stop_bits = svand_u64_x(all, stop_word, stop_mask);
  svuint32_t counters0 = svld1_u32(svwhilelt_b32(uint64_t(0), c & 7), counter);
  svuint32_t counters1 = svld1_vnum_u32(svwhilelt_b32(lanes * 2, c & 7), counter, 1);
  svuint32_t vcnt = svadd_u32_x(all, counters0, counters1);
  vcnt = svadd_u32_x(all, vcnt, svcnt_u32_x(all, svreinterpret_u32_u64(stop_bits)));

  // Same loop as in count_prefix_default(),
  // 128-bit SVE counts 8 words per iteration.
  NO_UNROLL_LOOP
  for (uint64_t i = 0; i < counter_words; i += lanes * 4)
  {
    svuint64_t vec0 = svld1_u64(svwhilelt_b64(i, words), &sieve[i]);
    svuint64_t vec1 = svld1_vnum_u64(svwhilelt_b64(i + lanes, words), &sieve[i], 1);
    svuint64_t vec2 = svld1_vnum_u64(svwhilelt_b64(i + lanes * 2, words), &sieve[i], 2);
    svuint64_t vec3 = svld1_vnum_u64(svwhilelt_b64(i + lanes * 3, words), &sieve[i], 3);
    svuint32_t cnt0 = svcnt_u32_x(all, svreinterpret_u32_u64(vec0));
    svuint32_t cnt1 = svcnt_u32_x(all, svreinterpret_u32_u64(vec1));
    svuint32_t cnt2 = svcnt_u32_x(all, svreinterpret_u32_u64(vec2));
    svuint32_t cnt3 = svcnt_u32_x(all, svreinterpret_u32_u64(vec3));
    svuint32_t cnt01 = svadd_u32_x(all, cnt0, cnt1);
    svuint32_t cnt23 = svadd_u32_x(all, cnt2, cnt3);
    vcnt = svadd_u32_x(all, vcnt, svadd_u32_x(all, cnt01, cnt23));
  }

  return counter_.prefix[c / 8] + svaddv_u32(all, vcnt);
}

} // namespace

#endif
