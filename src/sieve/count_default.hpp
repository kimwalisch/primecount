///
/// @file  count_default.hpp
/// @brief Portable implementation of the Sieve count methods, which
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

#ifndef COUNT_DEFAULT_HPP
#define COUNT_DEFAULT_HPP

#include "Sieve.hpp"

#include <macros.hpp>
#include <min.hpp>
#include <popcnt.hpp>

#include <stdint.h>

namespace primecount {

/// Count 1 bits inside [start, stop] using POPCNT64
ALWAYS_INLINE uint64_t Sieve::count_range_default(uint64_t start, uint64_t stop) const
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
  uint64_t cnt = popcnt64(start_bits);
  cnt += popcnt64(stop_bits);

  NO_UNROLL_LOOP
  for (uint64_t i = start_idx + 1; i < stop_idx; i++)
    cnt += popcnt64(sieve[i]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using the counter array
ALWAYS_INLINE uint64_t Sieve::count_counter_default(uint64_t stop, CountState& state) const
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
  state.count += count_range_default(start, stop);

  return state.count;
}

/// Count 1 bits inside [0, stop] without using the counter
/// array. state.word_sum is the number of 1 bits in the words
/// before state.word_idx. Very dense leaves are mostly in the
/// same or the next word, hence we count the next word
/// branchfree.
///
ALWAYS_INLINE uint64_t Sieve::count_scan_default(uint64_t stop, CountState& state) const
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

/// Count 1 bits inside [0, stop] using POPCNT64. The result is
/// the sum of: prefix[block] (the 1 bits of all previous
/// blocks), the words of the block that precede the stop word
/// (at most 7) and the bits <= stop of the stop word. We always
/// count the first 7 words of the block using masks, as a loop
/// over word % 8 words would cause branch mispredictions.
///
ALWAYS_INLINE uint64_t Sieve::count_block_default(uint64_t stop) const
{
  ASSERT(stop < segment_size());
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
  cnt += popcnt64(sieve_[word] & unset_larger[stop % 240]);

  return cnt;
}

/// Count 1 bits inside [0, stop] using POPCNT64. Each counter
/// spans counter_.dist / 240 words. Let c be the counter that
/// contains the stop word. The result is the sum of:
/// prefix[c / 8] (the 1 bits of all previous groups of 8
/// counters), the counters of c's group that precede c, the
/// words of counter c that precede the stop word and the
/// bits <= stop of the stop word.
///
ALWAYS_INLINE uint64_t Sieve::count_prefix_default(uint64_t stop) const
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
  uint64_t cnt = counter_.prefix[c / 8];

  uint32_t counter_cnt = counter[0] & counter_mask[0];
  counter_cnt += counter[1] & counter_mask[1];
  counter_cnt += counter[2] & counter_mask[2];
  counter_cnt += counter[3] & counter_mask[3];
  counter_cnt += counter[4] & counter_mask[4];
  counter_cnt += counter[5] & counter_mask[5];
  counter_cnt += counter[6] & counter_mask[6];
  counter_cnt += counter[7] & counter_mask[7];

  // Iterate over all words of counter c, masking out the words
  // >= the stop word. The constant number of iterations avoids
  // branch mispredictions, hence stopping at the stop word
  // is not faster.
  NO_UNROLL_LOOP
  for (uint64_t i = 0; i < counter_words; i += 8)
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

} // namespace

#endif
