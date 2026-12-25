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
///
ALWAYS_INLINE uint64_t Sieve::count_block(uint64_t stop) const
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

/// Count 1 bits inside [0, stop] using the prefix sums of
/// init_prefix_sums(), one per 8 counters. Each counter
/// spans 2^shift words. Let c be the counter that contains
/// the stop word, the result is the sum of: prefix[c / 8]
/// (the 1 bits of all previous groups of 8 counters), the
/// counters of c's group that precede c, the words of
/// counter c that precede the stop word and the bits <= stop
/// of the stop word.
///
ALWAYS_INLINE uint64_t Sieve::count_prefix(uint64_t stop) const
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

} // namespace

#endif
