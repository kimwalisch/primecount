///
/// @file  count_arm_neon.hpp
/// @brief ARM NEON implementation of the Sieve count methods, which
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

#ifndef COUNT_ARM_NEON_HPP
#define COUNT_ARM_NEON_HPP

#include "Sieve.hpp"

#include <macros.hpp>
#include <min.hpp>
#include <popcnt.hpp>

#include <stdint.h>
#include <arm_neon.h>

namespace primecount {

/// Count 1 bits inside [start, stop] using ARM NEON
ALWAYS_INLINE uint64_t Sieve::count_range_arm_neon(uint64_t start, uint64_t stop) const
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
  uint64x2_t vec = vsetq_lane_u64(start_bits, vdupq_n_u64(stop_bits), 0);
  uint8x16_t cnt8 = vcntq_u8(vreinterpretq_u8_u64(vec));
  uint16x8_t cnt16 = vpaddlq_u8(cnt8);
  uint32x4_t cnt32 = vpaddlq_u16(cnt16);
  uint64x2_t vcnt = vpaddlq_u32(cnt32);
  uint64_t i = start_idx + 1;

  // Compute this for loop using ARM NEON.
  // for (i = start_idx + 1; i < stop_idx; i++)
  //   cnt += popcnt64(sieve[i]);
  NO_UNROLL_LOOP
  for (; i + 2 <= stop_idx; i += 2)
  {
    vec = vld1q_u64(&sieve[i]);
    cnt8 = vcntq_u8(vreinterpretq_u8_u64(vec));
    cnt16 = vpaddlq_u8(cnt8);
    cnt32 = vpaddlq_u16(cnt16);
    vcnt = vaddq_u64(vcnt, vpaddlq_u32(cnt32));
  }

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i]);
  uint64_t i_bits = sieve[stop_idx - (i < stop_idx)] & -(i < stop_idx);
  vec = vsetq_lane_u64(i_bits, vdupq_n_u64(0), 0);
  cnt8 = vcntq_u8(vreinterpretq_u8_u64(vec));
  cnt16 = vpaddlq_u8(cnt8);
  cnt32 = vpaddlq_u16(cnt16);
  vcnt = vaddq_u64(vcnt, vpaddlq_u32(cnt32));

  return vaddvq_u64(vcnt);
}

/// Count 1 bits inside [0, stop] using the counter array
ALWAYS_INLINE uint64_t Sieve::count_counter_arm_neon(uint64_t stop)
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
  count += count_range_arm_neon(start, stop);
  count_ = count;

  return count;
}

/// Count 1 bits inside [0, stop] without using the counter array
ALWAYS_INLINE uint64_t Sieve::count_scan_arm_neon(uint64_t stop, CountState& state) const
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

/// Count 1 bits inside [0, stop] using ARM NEON. The 1 bits
/// of the block's words and of the stop word are summed in
/// 8-bit lanes, which are reduced only once.
///
ALWAYS_INLINE uint64_t Sieve::count_block_arm_neon(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t stop_mod_240 = stop % 240;
  uint64_t block = word / 8;
  const uint64_t* sieve = &sieve_[block * 8];
  const uint64_t* mask = &first_words[8 - word % 8];
  uint8x8_t stop_word = vld1_u8((const uint8_t*) &sieve_[word]);
  uint8x8_t stop_mask = vld1_u8((const uint8_t*) &unset_larger[stop_mod_240]);
  uint8x8_t stop_cnt = vcnt_u8(vand_u8(stop_word, stop_mask));

  uint64x2_t vec0 = vandq_u64(vld1q_u64(&sieve[0]), vld1q_u64(&mask[0]));
  uint64x2_t vec1 = vandq_u64(vld1q_u64(&sieve[2]), vld1q_u64(&mask[2]));
  uint64x2_t vec2 = vandq_u64(vld1q_u64(&sieve[4]), vld1q_u64(&mask[4]));
  uint64x2_t vec3 = vandq_u64(vld1q_u64(&sieve[6]), vld1q_u64(&mask[6]));
  uint8x16_t cnt0 = vcntq_u8(vreinterpretq_u8_u64(vec0));
  uint8x16_t cnt1 = vcntq_u8(vreinterpretq_u8_u64(vec1));
  uint8x16_t cnt2 = vcntq_u8(vreinterpretq_u8_u64(vec2));
  uint8x16_t cnt3 = vcntq_u8(vreinterpretq_u8_u64(vec3));

  // Each 8-bit lane is <= 40, hence it cannot overflow
  uint8x16_t vcnt = vaddq_u8(vaddq_u8(cnt0, cnt1), vaddq_u8(cnt2, cnt3));
  vcnt = vaddq_u8(vcnt, vcombine_u8(stop_cnt, vdup_n_u8(0)));

  return counter_.prefix[block] + vaddlvq_u8(vcnt);
}

/// Count 1 bits inside [0, stop] using ARM NEON. The
/// counters, the words of counter c and the stop word are
/// summed in 32-bit lanes, which are reduced only once.
///
ALWAYS_INLINE uint64_t Sieve::count_prefix_arm_neon(uint64_t stop) const
{
  ASSERT(stop < segment_size());
  uint64_t word = stop / 240;
  uint64_t shift = counter_.log2_dist - 3;
  uint64_t counter_words = 1ull << shift;
  uint64_t c = word >> shift;
  uint64_t first = c << shift;
  uint64_t words = word - first;
  const uint32_t* counter = &counter_.counter[c & ~7ull];
  const uint32_t* counter_mask = &first_counters[8 - (c & 7)];
  const uint64_t* sieve = &sieve_[first];
  uint8x8_t stop_word = vld1_u8((const uint8_t*) &sieve_[word]);
  uint8x8_t stop_mask = vld1_u8((const uint8_t*) &unset_larger[stop % 240]);
  uint8x8_t stop_cnt = vcnt_u8(vand_u8(stop_word, stop_mask));
  uint32x4_t counters0 = vandq_u32(vld1q_u32(&counter[0]), vld1q_u32(&counter_mask[0]));
  uint32x4_t counters1 = vandq_u32(vld1q_u32(&counter[4]), vld1q_u32(&counter_mask[4]));
  uint32x4_t vcnt = vaddq_u32(counters0, counters1);
  vcnt = vaddw_u16(vcnt, vpaddl_u8(stop_cnt));

  // Same loop as in count_prefix_default()
  NO_UNROLL_LOOP
  for (uint64_t i = 0; i < counter_words; i += 8)
  {
    uint64_t n = min(words, 8);
    const uint64_t* mask = &first_words[8 - n];
    words -= n;

    uint64x2_t vec0 = vandq_u64(vld1q_u64(&sieve[i + 0]), vld1q_u64(&mask[0]));
    uint64x2_t vec1 = vandq_u64(vld1q_u64(&sieve[i + 2]), vld1q_u64(&mask[2]));
    uint64x2_t vec2 = vandq_u64(vld1q_u64(&sieve[i + 4]), vld1q_u64(&mask[4]));
    uint64x2_t vec3 = vandq_u64(vld1q_u64(&sieve[i + 6]), vld1q_u64(&mask[6]));
    uint8x16_t cnt0 = vcntq_u8(vreinterpretq_u8_u64(vec0));
    uint8x16_t cnt1 = vcntq_u8(vreinterpretq_u8_u64(vec1));
    uint8x16_t cnt2 = vcntq_u8(vreinterpretq_u8_u64(vec2));
    uint8x16_t cnt3 = vcntq_u8(vreinterpretq_u8_u64(vec3));
    uint8x16_t cnt8 = vaddq_u8(vaddq_u8(cnt0, cnt1), vaddq_u8(cnt2, cnt3));
    vcnt = vpadalq_u16(vcnt, vpaddlq_u8(cnt8));
  }

  return counter_.prefix[c / 8] + vaddvq_u32(vcnt);
}

} // namespace

#endif
