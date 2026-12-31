///
/// @file  Sieve.cpp
/// @brief This file implements a highly optimized prime sieving
///        algorithm for computing the special leaves (sometimes named
///        hard special leaves) in the combinatorial prime counting
///        algorithms (e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat,
///        Gourdon).
///
///        The Sieve class contains a sieve of Eratosthenes
///        implementation with 30 numbers per byte i.e. the 8 bits of
///        each byte correspond to the offsets: { 1, 7, 11, 13, 17,
///        19, 23, 29 }. Unlike a traditional prime sieve this sieve
///        is designed for use in the combinatorial prime counting
///        algorithms: this sieve removes primes as well as multiples
///        of primes and it counts the number of elements that have
///        been crossed off for the first time in the sieve array.
///
///        Since there is a large number of leaves for which we have
///        to count the number of unsieved elements in the sieve
///        array, Lagarias-Miller-Odlyzko have suggested using a
///        binary indexed tree data structure (a.k.a. Fenwick tree) to
///        speedup counting. However using a binary indexed tree is
///        bad for performance as it causes many cache misses and
///        branch mispredictions. For this reason this implementation
///        instead uses a linear counter array whose elements contain
///        the total count of unsieved elements in a certain interval.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include "Sieve.hpp"
#include "lookup_tables.hpp"

#include <imath.hpp>
#include <int128_t.hpp>
#include <macros.hpp>
#include <min.hpp>

#include <stdint.h>
#include <algorithm>
#include <cmath>

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  #include <cpu_supports_avx512_vpopcnt.hpp>
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  #include <cpu_supports_arm_sve.hpp>
#endif

namespace primecount {

Sieve::Sieve(uint64_t low,
             uint64_t segment_size,
             uint64_t primes_size,
             double leaf_dist)
{
  ASSERT(low % 30 == 0);
  ASSERT(segment_size % 240 == 0);

  start_ = low;
  segment_size = align_segment_size(segment_size);
  primeState_.reserve(primes_size);
  allocate_counter(segment_size, leaf_dist);

  // The 8 bits of each sieve vector byte correspond to the
  // offsets = {1, 7, 11, 13, 17, 19, 23, 29}. The sieve
  // vector uses the uint64_t type, and each uint64_t item
  // corresponds to: 30 * sizeof(uint64_t) = 240 numbers.
  uint64_t sieve_size = segment_size / 240;

  // count_block() and count_prefix() read whole counter
  // intervals, possibly past the end of the sieve array (the
  // words after stop are masked out). Hence we zero-pad the
  // sieve array's capacity (not its size) up to the next
  // multiple of the counter distance. As the sieve array is
  // still empty, resize() allocates exactly this capacity.
  uint64_t sieve_size_with_padding = counter_size_ * counter_.dist / 240;
  sieve_.resize(sieve_size_with_padding);
  std::fill(sieve_.begin() + sieve_size, sieve_.end(), 0);
  sieve_.resize(sieve_size);
}

/// Each element of the counter array contains the
/// current number of unsieved elements in the interval:
/// [i * counter_.dist, (i + 1) * counter_.dist[.
/// Ideally each element of the counter array should
/// represent an interval of size O(sqrt(leaf_dist)), where
/// leaf_dist is the distance between consecutive leaves of
/// the same sieving prime, see Sieve::get_leaf_dist().
///
void Sieve::allocate_counter(uint64_t segment_size, double leaf_dist)
{
  // The factor 5.66 is a tuning parameter. Larger counters speed
  // up init_count_method() but slow down count_prefix(), and
  // count_counter() is then selected more and count_block()
  // less often.
  counter_.dist = uint64_t(std::sqrt(leaf_dist) * 5.66);

  // Each counter array element counts the unsieved elements
  // of one or more 64-byte blocks of the sieve array, since
  // count_block() and count_prefix() count 8 words (64 bytes)
  // at once. For leaf_dist < 344^2 we get 64-byte counters,
  // which are required by count_block().
  uint64_t bytes = counter_.dist / 30;
  bytes = max(bytes, 64);
  bytes = next_power_of_2(bytes);

  // Make sure the counter (32-bit) doesn't overflow.
  // This can never happen since each counter array element
  // only counts the number of unsieved elements (1 bits) in
  // an interval of size <= max(sqrt(leaf_dist) * 12, 1920)
  // and get_leaf_dist() <= segment_size / 4 < 2^32.
  // Hence the max(counter value) < 2^20.
  ASSERT(bytes * 8 <= pstd::numeric_limits<uint32_t>::max());
  counter_.dist = bytes * 30;
  counter_.log2_dist = ilog2(bytes);
  counter_size_ = ceil_div(segment_size, counter_.dist);
  counter_.prefix.resize(counter_size_);

  // init_count_method() and count_prefix() read whole groups
  // of 8 counters, possibly past the end of the counter array
  // (the counters after stop are ignored). Hence we pad
  // the counter array's capacity (not its size) with 8
  // counters. We zero all counters as init_counter() doesn't
  // write the counters past the end of the segment, and
  // reading uninitialized memory is undefined behavior.
  counter_.counter.resize(counter_size_ + 8);
  std::fill(counter_.counter.begin(), counter_.counter.end(), 0);
  counter_.counter.resize(counter_size_);
}

/// The segment size is sieve.size() * 240 as each sieve
/// vector byte corresponds to 30 numbers, and the sieve
/// vector uses the uint64_t type (8 bytes).
///
uint64_t Sieve::segment_size() const
{
  return sieve_.size() * 240;
}

/// segment_size must be a multiple of 240 as we
/// process 64-bit words (8 bytes) and each
/// byte contains 30 numbers.
///
uint64_t Sieve::align_segment_size(uint64_t size)
{
  size = max(size, 240);

  if (size % 240)
    size += 240 - size % 240;

  return size;
}

/// Use shorter sieve size for last segment
void Sieve::resize_sieve(uint64_t low, uint64_t high)
{
  uint64_t size = high - low;

  if (size < segment_size())
  {
    uint64_t last = size - 1;
    size = align_segment_size(size);
    sieve_.resize(size / 240);
    sieve_.back() &= unset_larger[last % 240];
  }
}

/// Reset the state of count_counter() for the next sieving prime
void Sieve::reset_counter()
{
  prev_stop_ = 0;
  count_ = 0;
  counter_.i = 0;
  counter_.sum = 0;
  counter_.stop = counter_.dist;
}

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [start, stop] using AVX512.
/// count_range() calls this method, as scalar code must
/// not call the forced inline count_range_avx512().
///
PRIMECOUNT_TARGET_ENTRY("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
uint64_t Sieve::count_range_entry_avx512(uint64_t start, uint64_t stop) const
{
  return count_range_avx512(start, stop);
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [start, stop] using ARM SVE.
/// count_range() calls this method, as scalar code must
/// not call the forced inline count_range_arm_sve().
///
PRIMECOUNT_TARGET_ENTRY("+sve")
uint64_t Sieve::count_range_entry_arm_sve(uint64_t start, uint64_t stop) const
{
  return count_range_arm_sve(start, stop);
}

#endif

/// Count 1 bits inside [start, stop].
/// The distance [start, stop] is small here < counter_.dist,
/// hence we simply count the number of unsieved elements
/// by linearly iterating over the sieve array. Runtime dispatch
/// to highly optimized SIMD algorithm if the CPU supports the
/// required instruction set.
///
uint64_t Sieve::count_range(uint64_t start, uint64_t stop) const
{
  if (start > stop)
    return 0;

  #if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
    if (cpu_supports_avx512_vpopcnt)
      return count_range_entry_avx512(start, stop);
  #endif

  #if defined(ENABLE_MULTIARCH_ARM_SVE)
    if (cpu_supports_sve)
      return count_range_entry_arm_sve(start, stop);
  #endif

  return COUNT_RANGE_DEFAULT(start, stop);
}

void Sieve::init_counter(uint64_t low, uint64_t high)
{
  reset_counter();
  total_count_ = 0;

  uint64_t start = 0;
  uint64_t max_stop = (high - 1) - low;

  while (start <= max_stop)
  {
    uint64_t stop = start + counter_.dist - 1;
    stop = min(stop, max_stop);
    uint64_t cnt = count_range(start, stop);
    uint64_t byte_index = start / 30;
    uint64_t i = byte_index >> counter_.log2_dist;

    counter_[i] = (uint32_t) cnt;
    total_count_ += cnt;
    start += counter_.dist;
  }
}

/// Select the fastest count method for the leaves of the
/// current sieving prime and compute the prefix sums that it
/// needs. Unlike count_counter(), whose loops cause branch
/// mispredictions, count_block() and count_prefix() execute
/// a fixed number of operations per leaf. The number of
/// leaves may be an estimate. The prefix sums are computed
/// up to max_stop (an upper bound on the last leaf position)
/// and are valid until the next cross_off_count(). If
/// leaves <= 0 we use count_counter() and max_stop may be
/// negative.
///
void Sieve::init_count_method(int64_t leaves, int64_t max_stop)
{
  countState = CountState();

  if (leaves <= 0)
    return;

  ASSERT(max_stop >= 0);
  uint64_t stop = max_stop;
  ASSERT(stop < segment_size());

  uint64_t leaf_dist = stop / leaves;
  uint64_t last = (stop / 30) >> counter_.log2_dist;
  uint64_t log2_blocks = counter_.log2_dist - 6;
  uint64_t sum = 0;

  // count_scan() is faster for very dense leaves, which are
  // mostly in the same or the next sieve word. On average it
  // advances fewer than 128 / 240 words per leaf. But with more
  // than 4 leaves per number, most leaves repeat the previous
  // position, for which count_counter() returns early.
  if (leaf_dist < 128 && uint64_t(leaves) <= stop * 4)
  {
    countState.method = IS_COUNT_SCAN;
    return;
  }

  // count_counter() is faster for dense leaves. count_prefix()
  // reads all B = counter_.dist / 1920 blocks of a counter for
  // each leaf. Requiring 128 * B^2 numbers per leaf limits the
  // estimated number of block reads to 15 per counter interval
  // up to stop, even if the leaves are clustered.
  if (leaf_dist < (128ull << (log2_blocks * 2)))
    return;

  // count_block() requires 64-byte counters and one prefix
  // sum per counter, i.e. one addition per 64-byte block.
  // Hence we only use it if there are many leaves, at least
  // 1 leaf per 8 blocks.
  if (counter_.log2_dist == 6 && uint64_t(leaves) * 8 >= counter_size_)
  {
    for (uint64_t i = 0; i <= last; i++)
    {
      counter_.prefix[i] = uint32_t(sum);
      sum += counter_[i];
    }

    countState.method = IS_COUNT_BLOCK;
    return;
  }

  // With a 32-bit sum, GCC turns the additions below into a
  // chain of dependent additions through sum. Adding the
  // 32-bit group_sum to the 64-bit sum prevents this, GCC
  // then vectorizes group_sum, which is 2x faster.
  for (uint64_t i = 0; i <= last / 8; i++)
  {
    const uint32_t* counter = &counter_[i * 8];
    uint32_t group_sum = counter[0] + counter[1] + counter[2] + counter[3] +
                         counter[4] + counter[5] + counter[6] + counter[7];
    counter_.prefix[i] = uint32_t(sum);
    sum += group_sum;
  }

  countState.method = IS_COUNT_PREFIX;
}

/// Add a sieving prime to the sieve.
/// Calculates the first multiple > start of prime that
/// is not divisible by 2, 3, 5 and its wheel index.
///
void Sieve::add(uint64_t prime, uint64_t i)
{
  if_unlikely(i > primeState_.size())
    primeState_.resize(i);

  // Find first multiple > start_
  ASSERT(start_ % 30 == 0);
  uint64_t quotient = start_ / prime + 1;
  uint64_t multiple = prime * quotient;

  // Find next multiple of prime that
  // is not divisible by 2, 3, 5.
  multiple += prime * wheel_init[quotient % 30].mul;

  ASSERT(multiple % 2 != 0);
  ASSERT(multiple % 3 != 0);
  ASSERT(multiple % 5 != 0);

  multiple = (multiple - start_) / 30;
  uint32_t multiple32 = (uint32_t) multiple;
  uint8_t wheel_index = wheel_init[quotient % 30].wheel_index;
  wheel_index += wheel_offsets[prime % 30];

  primeState_.push_back({multiple32, wheel_index});
}

/// Remove the i-th prime and the multiples of the i-th
/// prime from the sieve array. This method does not
/// count the elements that have been removed. This method
/// is used for pre-sieving with small primes.
///
void Sieve::cross_off(uint64_t prime, uint64_t i)
{
  if (i >= primeState_.size())
    add(prime, i);

  prime /= 30;
  PrimeState& primeState = primeState_[i];
  uint64_t wheel_index = primeState.wheel_index;
  uint64_t m = primeState.multiple;
  uint8_t* sieve = (uint8_t*) &sieve_[0];
  uint64_t sieve_bytes = sieve_.size() * 8;

  #define CHECK_FINISHED(w) \
    if (m >= sieve_bytes) \
    { \
      primeState.wheel_index = w; \
      primeState.multiple = uint32_t(m - sieve_bytes); \
      return; \
    }

  ASSERT (wheel_index <= 63);
  switch (wheel_index)
  {
    while (true)
    {
      case 0: {
                uint64_t max_offset = prime * 28 + 0;
                uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                // Each iteration removes the next 8
                // multiples of the sieving prime.
                for (; m < unroll_limit; m += prime * 30 + 1)
                {
                  sieve[m + prime *  0 + 0] &= ~(1 << 0);
                  sieve[m + prime *  6 + 0] &= ~(1 << 1);
                  sieve[m + prime * 10 + 0] &= ~(1 << 2);
                  sieve[m + prime * 12 + 0] &= ~(1 << 3);
                  sieve[m + prime * 16 + 0] &= ~(1 << 4);
                  sieve[m + prime * 18 + 0] &= ~(1 << 5);
                  sieve[m + prime * 22 + 0] &= ~(1 << 6);
                  sieve[m + prime * 28 + 0] &= ~(1 << 7);
                }
              }
              CHECK_FINISHED(0); sieve[m] &= ~(1 << 0); m += prime * 6 + 0; FALLTHROUGH;
      case 1: CHECK_FINISHED(1); sieve[m] &= ~(1 << 1); m += prime * 4 + 0; FALLTHROUGH;
      case 2: CHECK_FINISHED(2); sieve[m] &= ~(1 << 2); m += prime * 2 + 0; FALLTHROUGH;
      case 3: CHECK_FINISHED(3); sieve[m] &= ~(1 << 3); m += prime * 4 + 0; FALLTHROUGH;
      case 4: CHECK_FINISHED(4); sieve[m] &= ~(1 << 4); m += prime * 2 + 0; FALLTHROUGH;
      case 5: CHECK_FINISHED(5); sieve[m] &= ~(1 << 5); m += prime * 4 + 0; FALLTHROUGH;
      case 6: CHECK_FINISHED(6); sieve[m] &= ~(1 << 6); m += prime * 6 + 0; FALLTHROUGH;
      case 7: CHECK_FINISHED(7); sieve[m] &= ~(1 << 7); m += prime * 2 + 1;
    }

    while (true)
    {
      case  8: {
                 uint64_t max_offset = prime * 28 + 6;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 7)
                 {
                   sieve[m + prime *  0 + 0] &= ~(1 << 1);
                   sieve[m + prime *  6 + 1] &= ~(1 << 5);
                   sieve[m + prime * 10 + 2] &= ~(1 << 4);
                   sieve[m + prime * 12 + 3] &= ~(1 << 0);
                   sieve[m + prime * 16 + 3] &= ~(1 << 7);
                   sieve[m + prime * 18 + 4] &= ~(1 << 3);
                   sieve[m + prime * 22 + 5] &= ~(1 << 2);
                   sieve[m + prime * 28 + 6] &= ~(1 << 6);
                 }
               }
               CHECK_FINISHED( 8); sieve[m] &= ~(1 << 1); m += prime * 6 + 1; FALLTHROUGH;
      case  9: CHECK_FINISHED( 9); sieve[m] &= ~(1 << 5); m += prime * 4 + 1; FALLTHROUGH;
      case 10: CHECK_FINISHED(10); sieve[m] &= ~(1 << 4); m += prime * 2 + 1; FALLTHROUGH;
      case 11: CHECK_FINISHED(11); sieve[m] &= ~(1 << 0); m += prime * 4 + 0; FALLTHROUGH;
      case 12: CHECK_FINISHED(12); sieve[m] &= ~(1 << 7); m += prime * 2 + 1; FALLTHROUGH;
      case 13: CHECK_FINISHED(13); sieve[m] &= ~(1 << 3); m += prime * 4 + 1; FALLTHROUGH;
      case 14: CHECK_FINISHED(14); sieve[m] &= ~(1 << 2); m += prime * 6 + 1; FALLTHROUGH;
      case 15: CHECK_FINISHED(15); sieve[m] &= ~(1 << 6); m += prime * 2 + 1;
    }

    while (true)
    {
      case 16: {
                 uint64_t max_offset = prime * 28 + 10;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 11)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 2);
                   sieve[m + prime *  6 +  2] &= ~(1 << 4);
                   sieve[m + prime * 10 +  4] &= ~(1 << 0);
                   sieve[m + prime * 12 +  4] &= ~(1 << 6);
                   sieve[m + prime * 16 +  6] &= ~(1 << 1);
                   sieve[m + prime * 18 +  6] &= ~(1 << 7);
                   sieve[m + prime * 22 +  8] &= ~(1 << 3);
                   sieve[m + prime * 28 + 10] &= ~(1 << 5);
                 }
               }
               CHECK_FINISHED(16); sieve[m] &= ~(1 << 2); m += prime * 6 + 2; FALLTHROUGH;
      case 17: CHECK_FINISHED(17); sieve[m] &= ~(1 << 4); m += prime * 4 + 2; FALLTHROUGH;
      case 18: CHECK_FINISHED(18); sieve[m] &= ~(1 << 0); m += prime * 2 + 0; FALLTHROUGH;
      case 19: CHECK_FINISHED(19); sieve[m] &= ~(1 << 6); m += prime * 4 + 2; FALLTHROUGH;
      case 20: CHECK_FINISHED(20); sieve[m] &= ~(1 << 1); m += prime * 2 + 0; FALLTHROUGH;
      case 21: CHECK_FINISHED(21); sieve[m] &= ~(1 << 7); m += prime * 4 + 2; FALLTHROUGH;
      case 22: CHECK_FINISHED(22); sieve[m] &= ~(1 << 3); m += prime * 6 + 2; FALLTHROUGH;
      case 23: CHECK_FINISHED(23); sieve[m] &= ~(1 << 5); m += prime * 2 + 1;
    }

    while (true)
    {
      case 24: {
                 uint64_t max_offset = prime * 28 + 12;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 13)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 3);
                   sieve[m + prime *  6 +  3] &= ~(1 << 0);
                   sieve[m + prime * 10 +  4] &= ~(1 << 6);
                   sieve[m + prime * 12 +  5] &= ~(1 << 5);
                   sieve[m + prime * 16 +  7] &= ~(1 << 2);
                   sieve[m + prime * 18 +  8] &= ~(1 << 1);
                   sieve[m + prime * 22 +  9] &= ~(1 << 7);
                   sieve[m + prime * 28 + 12] &= ~(1 << 4);
                 }
               }
               CHECK_FINISHED(24); sieve[m] &= ~(1 << 3); m += prime * 6 + 3; FALLTHROUGH;
      case 25: CHECK_FINISHED(25); sieve[m] &= ~(1 << 0); m += prime * 4 + 1; FALLTHROUGH;
      case 26: CHECK_FINISHED(26); sieve[m] &= ~(1 << 6); m += prime * 2 + 1; FALLTHROUGH;
      case 27: CHECK_FINISHED(27); sieve[m] &= ~(1 << 5); m += prime * 4 + 2; FALLTHROUGH;
      case 28: CHECK_FINISHED(28); sieve[m] &= ~(1 << 2); m += prime * 2 + 1; FALLTHROUGH;
      case 29: CHECK_FINISHED(29); sieve[m] &= ~(1 << 1); m += prime * 4 + 1; FALLTHROUGH;
      case 30: CHECK_FINISHED(30); sieve[m] &= ~(1 << 7); m += prime * 6 + 3; FALLTHROUGH;
      case 31: CHECK_FINISHED(31); sieve[m] &= ~(1 << 4); m += prime * 2 + 1;
    }

    while (true)
    {
      case 32: {
                 uint64_t max_offset = prime * 28 + 16;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 17)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 4);
                   sieve[m + prime *  6 +  3] &= ~(1 << 7);
                   sieve[m + prime * 10 +  6] &= ~(1 << 1);
                   sieve[m + prime * 12 +  7] &= ~(1 << 2);
                   sieve[m + prime * 16 +  9] &= ~(1 << 5);
                   sieve[m + prime * 18 + 10] &= ~(1 << 6);
                   sieve[m + prime * 22 + 13] &= ~(1 << 0);
                   sieve[m + prime * 28 + 16] &= ~(1 << 3);
                 }
               }
               CHECK_FINISHED(32); sieve[m] &= ~(1 << 4); m += prime * 6 + 3; FALLTHROUGH;
      case 33: CHECK_FINISHED(33); sieve[m] &= ~(1 << 7); m += prime * 4 + 3; FALLTHROUGH;
      case 34: CHECK_FINISHED(34); sieve[m] &= ~(1 << 1); m += prime * 2 + 1; FALLTHROUGH;
      case 35: CHECK_FINISHED(35); sieve[m] &= ~(1 << 2); m += prime * 4 + 2; FALLTHROUGH;
      case 36: CHECK_FINISHED(36); sieve[m] &= ~(1 << 5); m += prime * 2 + 1; FALLTHROUGH;
      case 37: CHECK_FINISHED(37); sieve[m] &= ~(1 << 6); m += prime * 4 + 3; FALLTHROUGH;
      case 38: CHECK_FINISHED(38); sieve[m] &= ~(1 << 0); m += prime * 6 + 3; FALLTHROUGH;
      case 39: CHECK_FINISHED(39); sieve[m] &= ~(1 << 3); m += prime * 2 + 1;
    }

    while (true)
    {
      case 40: {
                 uint64_t max_offset = prime * 28 + 18;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 19)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 5);
                   sieve[m + prime *  6 +  4] &= ~(1 << 3);
                   sieve[m + prime * 10 +  6] &= ~(1 << 7);
                   sieve[m + prime * 12 +  8] &= ~(1 << 1);
                   sieve[m + prime * 16 + 10] &= ~(1 << 6);
                   sieve[m + prime * 18 + 12] &= ~(1 << 0);
                   sieve[m + prime * 22 + 14] &= ~(1 << 4);
                   sieve[m + prime * 28 + 18] &= ~(1 << 2);
                 }
               }
               CHECK_FINISHED(40); sieve[m] &= ~(1 << 5); m += prime * 6 + 4; FALLTHROUGH;
      case 41: CHECK_FINISHED(41); sieve[m] &= ~(1 << 3); m += prime * 4 + 2; FALLTHROUGH;
      case 42: CHECK_FINISHED(42); sieve[m] &= ~(1 << 7); m += prime * 2 + 2; FALLTHROUGH;
      case 43: CHECK_FINISHED(43); sieve[m] &= ~(1 << 1); m += prime * 4 + 2; FALLTHROUGH;
      case 44: CHECK_FINISHED(44); sieve[m] &= ~(1 << 6); m += prime * 2 + 2; FALLTHROUGH;
      case 45: CHECK_FINISHED(45); sieve[m] &= ~(1 << 0); m += prime * 4 + 2; FALLTHROUGH;
      case 46: CHECK_FINISHED(46); sieve[m] &= ~(1 << 4); m += prime * 6 + 4; FALLTHROUGH;
      case 47: CHECK_FINISHED(47); sieve[m] &= ~(1 << 2); m += prime * 2 + 1;
    }

    while (true)
    {
      case 48: {
                 uint64_t max_offset = prime * 28 + 22;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 23)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 6);
                   sieve[m + prime *  6 +  5] &= ~(1 << 2);
                   sieve[m + prime * 10 +  8] &= ~(1 << 3);
                   sieve[m + prime * 12 +  9] &= ~(1 << 7);
                   sieve[m + prime * 16 + 13] &= ~(1 << 0);
                   sieve[m + prime * 18 + 14] &= ~(1 << 4);
                   sieve[m + prime * 22 + 17] &= ~(1 << 5);
                   sieve[m + prime * 28 + 22] &= ~(1 << 1);
                 }
               }
               CHECK_FINISHED(48); sieve[m] &= ~(1 << 6); m += prime * 6 + 5; FALLTHROUGH;
      case 49: CHECK_FINISHED(49); sieve[m] &= ~(1 << 2); m += prime * 4 + 3; FALLTHROUGH;
      case 50: CHECK_FINISHED(50); sieve[m] &= ~(1 << 3); m += prime * 2 + 1; FALLTHROUGH;
      case 51: CHECK_FINISHED(51); sieve[m] &= ~(1 << 7); m += prime * 4 + 4; FALLTHROUGH;
      case 52: CHECK_FINISHED(52); sieve[m] &= ~(1 << 0); m += prime * 2 + 1; FALLTHROUGH;
      case 53: CHECK_FINISHED(53); sieve[m] &= ~(1 << 4); m += prime * 4 + 3; FALLTHROUGH;
      case 54: CHECK_FINISHED(54); sieve[m] &= ~(1 << 5); m += prime * 6 + 5; FALLTHROUGH;
      case 55: CHECK_FINISHED(55); sieve[m] &= ~(1 << 1); m += prime * 2 + 1;
    }

    while (true)
    {
      case 56: {
                 uint64_t max_offset = prime * 28 + 28;
                 uint64_t unroll_limit = std::max(sieve_bytes, max_offset) - max_offset;

                 // Each iteration removes the next 8
                 // multiples of the sieving prime.
                 for (; m < unroll_limit; m += prime * 30 + 29)
                 {
                   sieve[m + prime *  0 +  0] &= ~(1 << 7);
                   sieve[m + prime *  6 +  6] &= ~(1 << 6);
                   sieve[m + prime * 10 + 10] &= ~(1 << 5);
                   sieve[m + prime * 12 + 12] &= ~(1 << 4);
                   sieve[m + prime * 16 + 16] &= ~(1 << 3);
                   sieve[m + prime * 18 + 18] &= ~(1 << 2);
                   sieve[m + prime * 22 + 22] &= ~(1 << 1);
                   sieve[m + prime * 28 + 28] &= ~(1 << 0);
                 }
               }
               CHECK_FINISHED(56); sieve[m] &= ~(1 << 7); m += prime * 6 + 6; FALLTHROUGH;
      case 57: CHECK_FINISHED(57); sieve[m] &= ~(1 << 6); m += prime * 4 + 4; FALLTHROUGH;
      case 58: CHECK_FINISHED(58); sieve[m] &= ~(1 << 5); m += prime * 2 + 2; FALLTHROUGH;
      case 59: CHECK_FINISHED(59); sieve[m] &= ~(1 << 4); m += prime * 4 + 4; FALLTHROUGH;
      case 60: CHECK_FINISHED(60); sieve[m] &= ~(1 << 3); m += prime * 2 + 2; FALLTHROUGH;
      case 61: CHECK_FINISHED(61); sieve[m] &= ~(1 << 2); m += prime * 4 + 4; FALLTHROUGH;
      case 62: CHECK_FINISHED(62); sieve[m] &= ~(1 << 1); m += prime * 6 + 6; FALLTHROUGH;
      case 63: CHECK_FINISHED(63); sieve[m] &= ~(1 << 0); m += prime * 2 + 1;
    }

    default: UNREACHABLE;
  }

  #undef CHECK_FINISHED
}

/// Remove the i-th prime and the multiples of the i-th prime
/// from the sieve array. Also counts the number of elements
/// removed for the first time i.e. the count of sieved elements
/// whose least prime factor is the i-th prime.
///
void Sieve::cross_off_count(uint64_t prime, uint64_t i)
{
  reset_counter();

  if (i >= primeState_.size())
    add(prime, i);

  uint64_t count = 0;
  uint32_t* counter = &counter_[0];
  uint64_t counter_log2_dist = counter_.log2_dist;

  // The factor 4 here is a tuning parameter that selects
  // which primes use the algorithm optimized for small primes.
  bool is_small_prime = (prime <= (4ull << counter_log2_dist));

  PrimeState& primeState = primeState_[i];
  uint64_t wheel_index = primeState.wheel_index;
  uint64_t g = wheel_index / 8;
  uint64_t m = primeState.multiple;
  uint8_t* sieve = (uint8_t*) &sieve_[0];
  uint64_t sieve_bytes = sieve_.size() * 8;

  prime /= 30;
  uint64_t adv0 = prime * 6 + wheel_corr[g][0];
  uint64_t adv1 = prime * 4 + wheel_corr[g][1];
  uint64_t adv2 = prime * 2 + wheel_corr[g][2];
  uint64_t adv3 = prime * 4 + wheel_corr[g][3];
  uint64_t adv4 = prime * 2 + wheel_corr[g][4];
  uint64_t adv5 = prime * 4 + wheel_corr[g][5];
  uint64_t adv6 = prime * 6 + wheel_corr[g][6];
  uint64_t adv7 = prime * 2 + wheel_corr[g][7];

  // A small sieving prime hits the same counter array element
  // many times in a row. Decrementing counter[c] on each hit
  // is a read-modify-write to the same address, so on
  // out-of-order CPUs the hits serialize on store-to-load
  // forwarding latency. Hence, for such small primes we use an
  // alternative algorithm that avoids this by accumulating the
  // count in a register, subtracting from counter[c] only
  // once when the counter index c increases.
  if (is_small_prime)
  {
    uint64_t counter_threshold =
        ((m >> counter_log2_dist) + 1) << counter_log2_dist;

    #define CHECK_FINISHED(w) \
      if_unlikely(m >= sieve_bytes) \
        goto finished1_ ## w;

    #define UNSET_BIT(i) \
      { \
        auto is_bit = (sieve[m] >> i) & 1; \
        sieve[m] &= ~(1 << i); \
        if (m >= counter_threshold) \
        { \
          auto c = (counter_threshold >> counter_log2_dist) - 1; \
          counter[c] -= uint32_t(count); \
          counter_threshold = ((m >> counter_log2_dist) + 1) << counter_log2_dist; \
          total_count_ -= count; \
          count = 0; \
        } \
        count += is_bit; \
      }

    ASSERT (wheel_index <= 63);
    switch (wheel_index)
    {
      while (true)
      {
        case 0: CHECK_FINISHED(0); UNSET_BIT(0); m += adv0; FALLTHROUGH;
        case 1: CHECK_FINISHED(1); UNSET_BIT(1); m += adv1; FALLTHROUGH;
        case 2: CHECK_FINISHED(2); UNSET_BIT(2); m += adv2; FALLTHROUGH;
        case 3: CHECK_FINISHED(3); UNSET_BIT(3); m += adv3; FALLTHROUGH;
        case 4: CHECK_FINISHED(4); UNSET_BIT(4); m += adv4; FALLTHROUGH;
        case 5: CHECK_FINISHED(5); UNSET_BIT(5); m += adv5; FALLTHROUGH;
        case 6: CHECK_FINISHED(6); UNSET_BIT(6); m += adv6; FALLTHROUGH;
        case 7: CHECK_FINISHED(7); UNSET_BIT(7); m += adv7;
      }

      while (true)
      {
        case  8: CHECK_FINISHED( 8); UNSET_BIT(1); m += adv0; FALLTHROUGH;
        case  9: CHECK_FINISHED( 9); UNSET_BIT(5); m += adv1; FALLTHROUGH;
        case 10: CHECK_FINISHED(10); UNSET_BIT(4); m += adv2; FALLTHROUGH;
        case 11: CHECK_FINISHED(11); UNSET_BIT(0); m += adv3; FALLTHROUGH;
        case 12: CHECK_FINISHED(12); UNSET_BIT(7); m += adv4; FALLTHROUGH;
        case 13: CHECK_FINISHED(13); UNSET_BIT(3); m += adv5; FALLTHROUGH;
        case 14: CHECK_FINISHED(14); UNSET_BIT(2); m += adv6; FALLTHROUGH;
        case 15: CHECK_FINISHED(15); UNSET_BIT(6); m += adv7;
      }

      while (true)
      {
        case 16: CHECK_FINISHED(16); UNSET_BIT(2); m += adv0; FALLTHROUGH;
        case 17: CHECK_FINISHED(17); UNSET_BIT(4); m += adv1; FALLTHROUGH;
        case 18: CHECK_FINISHED(18); UNSET_BIT(0); m += adv2; FALLTHROUGH;
        case 19: CHECK_FINISHED(19); UNSET_BIT(6); m += adv3; FALLTHROUGH;
        case 20: CHECK_FINISHED(20); UNSET_BIT(1); m += adv4; FALLTHROUGH;
        case 21: CHECK_FINISHED(21); UNSET_BIT(7); m += adv5; FALLTHROUGH;
        case 22: CHECK_FINISHED(22); UNSET_BIT(3); m += adv6; FALLTHROUGH;
        case 23: CHECK_FINISHED(23); UNSET_BIT(5); m += adv7;
      }

      while (true)
      {
        case 24: CHECK_FINISHED(24); UNSET_BIT(3); m += adv0; FALLTHROUGH;
        case 25: CHECK_FINISHED(25); UNSET_BIT(0); m += adv1; FALLTHROUGH;
        case 26: CHECK_FINISHED(26); UNSET_BIT(6); m += adv2; FALLTHROUGH;
        case 27: CHECK_FINISHED(27); UNSET_BIT(5); m += adv3; FALLTHROUGH;
        case 28: CHECK_FINISHED(28); UNSET_BIT(2); m += adv4; FALLTHROUGH;
        case 29: CHECK_FINISHED(29); UNSET_BIT(1); m += adv5; FALLTHROUGH;
        case 30: CHECK_FINISHED(30); UNSET_BIT(7); m += adv6; FALLTHROUGH;
        case 31: CHECK_FINISHED(31); UNSET_BIT(4); m += adv7;
      }

      while (true)
      {
        case 32: CHECK_FINISHED(32); UNSET_BIT(4); m += adv0; FALLTHROUGH;
        case 33: CHECK_FINISHED(33); UNSET_BIT(7); m += adv1; FALLTHROUGH;
        case 34: CHECK_FINISHED(34); UNSET_BIT(1); m += adv2; FALLTHROUGH;
        case 35: CHECK_FINISHED(35); UNSET_BIT(2); m += adv3; FALLTHROUGH;
        case 36: CHECK_FINISHED(36); UNSET_BIT(5); m += adv4; FALLTHROUGH;
        case 37: CHECK_FINISHED(37); UNSET_BIT(6); m += adv5; FALLTHROUGH;
        case 38: CHECK_FINISHED(38); UNSET_BIT(0); m += adv6; FALLTHROUGH;
        case 39: CHECK_FINISHED(39); UNSET_BIT(3); m += adv7;
      }

      while (true)
      {
        case 40: CHECK_FINISHED(40); UNSET_BIT(5); m += adv0; FALLTHROUGH;
        case 41: CHECK_FINISHED(41); UNSET_BIT(3); m += adv1; FALLTHROUGH;
        case 42: CHECK_FINISHED(42); UNSET_BIT(7); m += adv2; FALLTHROUGH;
        case 43: CHECK_FINISHED(43); UNSET_BIT(1); m += adv3; FALLTHROUGH;
        case 44: CHECK_FINISHED(44); UNSET_BIT(6); m += adv4; FALLTHROUGH;
        case 45: CHECK_FINISHED(45); UNSET_BIT(0); m += adv5; FALLTHROUGH;
        case 46: CHECK_FINISHED(46); UNSET_BIT(4); m += adv6; FALLTHROUGH;
        case 47: CHECK_FINISHED(47); UNSET_BIT(2); m += adv7;
      }

      while (true)
      {
        case 48: CHECK_FINISHED(48); UNSET_BIT(6); m += adv0; FALLTHROUGH;
        case 49: CHECK_FINISHED(49); UNSET_BIT(2); m += adv1; FALLTHROUGH;
        case 50: CHECK_FINISHED(50); UNSET_BIT(3); m += adv2; FALLTHROUGH;
        case 51: CHECK_FINISHED(51); UNSET_BIT(7); m += adv3; FALLTHROUGH;
        case 52: CHECK_FINISHED(52); UNSET_BIT(0); m += adv4; FALLTHROUGH;
        case 53: CHECK_FINISHED(53); UNSET_BIT(4); m += adv5; FALLTHROUGH;
        case 54: CHECK_FINISHED(54); UNSET_BIT(5); m += adv6; FALLTHROUGH;
        case 55: CHECK_FINISHED(55); UNSET_BIT(1); m += adv7;
      }

      while (true)
      {
        case 56: CHECK_FINISHED(56); UNSET_BIT(7); m += adv0; FALLTHROUGH;
        case 57: CHECK_FINISHED(57); UNSET_BIT(6); m += adv1; FALLTHROUGH;
        case 58: CHECK_FINISHED(58); UNSET_BIT(5); m += adv2; FALLTHROUGH;
        case 59: CHECK_FINISHED(59); UNSET_BIT(4); m += adv3; FALLTHROUGH;
        case 60: CHECK_FINISHED(60); UNSET_BIT(3); m += adv4; FALLTHROUGH;
        case 61: CHECK_FINISHED(61); UNSET_BIT(2); m += adv5; FALLTHROUGH;
        case 62: CHECK_FINISHED(62); UNSET_BIT(1); m += adv6; FALLTHROUGH;
        case 63: CHECK_FINISHED(63); UNSET_BIT(0); m += adv7;
      }

      default: UNREACHABLE;
    }

    #define GOTO_LABELS(w1, w2, w3, w4, w5, w6, w7, w8) \
      finished1_ ## w1: primeState.wheel_index = w1; goto finished1; \
      finished1_ ## w2: primeState.wheel_index = w2; goto finished1; \
      finished1_ ## w3: primeState.wheel_index = w3; goto finished1; \
      finished1_ ## w4: primeState.wheel_index = w4; goto finished1; \
      finished1_ ## w5: primeState.wheel_index = w5; goto finished1; \
      finished1_ ## w6: primeState.wheel_index = w6; goto finished1; \
      finished1_ ## w7: primeState.wheel_index = w7; goto finished1; \
      finished1_ ## w8: primeState.wheel_index = w8; goto finished1;

    GOTO_LABELS(0, 1, 2, 3, 4, 5, 6, 7)
    GOTO_LABELS(8, 9, 10, 11, 12, 13, 14, 15)
    GOTO_LABELS(16, 17, 18, 19, 20, 21, 22, 23)
    GOTO_LABELS(24, 25, 26, 27, 28, 29, 30, 31)
    GOTO_LABELS(32, 33, 34, 35, 36, 37, 38, 39)
    GOTO_LABELS(40, 41, 42, 43, 44, 45, 46, 47)
    GOTO_LABELS(48, 49, 50, 51, 52, 53, 54, 55)
    GOTO_LABELS(56, 57, 58, 59, 60, 61, 62, 63)

    #undef UNSET_BIT
    #undef CHECK_FINISHED
    #undef GOTO_LABELS

    finished1:;

    uint64_t c = (counter_threshold >> counter_log2_dist) - 1;
    if (c < counter_size_)
      counter[c] -= uint32_t(count);

    uint32_t m32 = uint32_t(m - sieve_bytes);
    primeState.multiple = m32;
    total_count_ -= count;
  }
  else
  {
    #define CHECK_FINISHED(w) \
      if_unlikely(m >= sieve_bytes) \
        goto finished2_ ## w;

    #define UNSET_BIT(i) \
      { \
        std::size_t sieve_byte = sieve[m]; \
        std::size_t is_bit = (sieve_byte >> i) & 1; \
        sieve[m] &= ~(1 << i); \
        counter[m >> counter_log2_dist] -= uint32_t(is_bit); \
        count += uint64_t(is_bit); \
      }

    ASSERT (wheel_index <= 63);
    switch (wheel_index)
    {
      while (true)
      {
        case 0: CHECK_FINISHED(0); UNSET_BIT(0); m += adv0; FALLTHROUGH;
        case 1: CHECK_FINISHED(1); UNSET_BIT(1); m += adv1; FALLTHROUGH;
        case 2: CHECK_FINISHED(2); UNSET_BIT(2); m += adv2; FALLTHROUGH;
        case 3: CHECK_FINISHED(3); UNSET_BIT(3); m += adv3; FALLTHROUGH;
        case 4: CHECK_FINISHED(4); UNSET_BIT(4); m += adv4; FALLTHROUGH;
        case 5: CHECK_FINISHED(5); UNSET_BIT(5); m += adv5; FALLTHROUGH;
        case 6: CHECK_FINISHED(6); UNSET_BIT(6); m += adv6; FALLTHROUGH;
        case 7: CHECK_FINISHED(7); UNSET_BIT(7); m += adv7;
      }

      while (true)
      {
        case  8: CHECK_FINISHED( 8); UNSET_BIT(1); m += adv0; FALLTHROUGH;
        case  9: CHECK_FINISHED( 9); UNSET_BIT(5); m += adv1; FALLTHROUGH;
        case 10: CHECK_FINISHED(10); UNSET_BIT(4); m += adv2; FALLTHROUGH;
        case 11: CHECK_FINISHED(11); UNSET_BIT(0); m += adv3; FALLTHROUGH;
        case 12: CHECK_FINISHED(12); UNSET_BIT(7); m += adv4; FALLTHROUGH;
        case 13: CHECK_FINISHED(13); UNSET_BIT(3); m += adv5; FALLTHROUGH;
        case 14: CHECK_FINISHED(14); UNSET_BIT(2); m += adv6; FALLTHROUGH;
        case 15: CHECK_FINISHED(15); UNSET_BIT(6); m += adv7;
      }

      while (true)
      {
        case 16: CHECK_FINISHED(16); UNSET_BIT(2); m += adv0; FALLTHROUGH;
        case 17: CHECK_FINISHED(17); UNSET_BIT(4); m += adv1; FALLTHROUGH;
        case 18: CHECK_FINISHED(18); UNSET_BIT(0); m += adv2; FALLTHROUGH;
        case 19: CHECK_FINISHED(19); UNSET_BIT(6); m += adv3; FALLTHROUGH;
        case 20: CHECK_FINISHED(20); UNSET_BIT(1); m += adv4; FALLTHROUGH;
        case 21: CHECK_FINISHED(21); UNSET_BIT(7); m += adv5; FALLTHROUGH;
        case 22: CHECK_FINISHED(22); UNSET_BIT(3); m += adv6; FALLTHROUGH;
        case 23: CHECK_FINISHED(23); UNSET_BIT(5); m += adv7;
      }

      while (true)
      {
        case 24: CHECK_FINISHED(24); UNSET_BIT(3); m += adv0; FALLTHROUGH;
        case 25: CHECK_FINISHED(25); UNSET_BIT(0); m += adv1; FALLTHROUGH;
        case 26: CHECK_FINISHED(26); UNSET_BIT(6); m += adv2; FALLTHROUGH;
        case 27: CHECK_FINISHED(27); UNSET_BIT(5); m += adv3; FALLTHROUGH;
        case 28: CHECK_FINISHED(28); UNSET_BIT(2); m += adv4; FALLTHROUGH;
        case 29: CHECK_FINISHED(29); UNSET_BIT(1); m += adv5; FALLTHROUGH;
        case 30: CHECK_FINISHED(30); UNSET_BIT(7); m += adv6; FALLTHROUGH;
        case 31: CHECK_FINISHED(31); UNSET_BIT(4); m += adv7;
      }

      while (true)
      {
        case 32: CHECK_FINISHED(32); UNSET_BIT(4); m += adv0; FALLTHROUGH;
        case 33: CHECK_FINISHED(33); UNSET_BIT(7); m += adv1; FALLTHROUGH;
        case 34: CHECK_FINISHED(34); UNSET_BIT(1); m += adv2; FALLTHROUGH;
        case 35: CHECK_FINISHED(35); UNSET_BIT(2); m += adv3; FALLTHROUGH;
        case 36: CHECK_FINISHED(36); UNSET_BIT(5); m += adv4; FALLTHROUGH;
        case 37: CHECK_FINISHED(37); UNSET_BIT(6); m += adv5; FALLTHROUGH;
        case 38: CHECK_FINISHED(38); UNSET_BIT(0); m += adv6; FALLTHROUGH;
        case 39: CHECK_FINISHED(39); UNSET_BIT(3); m += adv7;
      }

      while (true)
      {
        case 40: CHECK_FINISHED(40); UNSET_BIT(5); m += adv0; FALLTHROUGH;
        case 41: CHECK_FINISHED(41); UNSET_BIT(3); m += adv1; FALLTHROUGH;
        case 42: CHECK_FINISHED(42); UNSET_BIT(7); m += adv2; FALLTHROUGH;
        case 43: CHECK_FINISHED(43); UNSET_BIT(1); m += adv3; FALLTHROUGH;
        case 44: CHECK_FINISHED(44); UNSET_BIT(6); m += adv4; FALLTHROUGH;
        case 45: CHECK_FINISHED(45); UNSET_BIT(0); m += adv5; FALLTHROUGH;
        case 46: CHECK_FINISHED(46); UNSET_BIT(4); m += adv6; FALLTHROUGH;
        case 47: CHECK_FINISHED(47); UNSET_BIT(2); m += adv7;
      }

      while (true)
      {
        case 48: CHECK_FINISHED(48); UNSET_BIT(6); m += adv0; FALLTHROUGH;
        case 49: CHECK_FINISHED(49); UNSET_BIT(2); m += adv1; FALLTHROUGH;
        case 50: CHECK_FINISHED(50); UNSET_BIT(3); m += adv2; FALLTHROUGH;
        case 51: CHECK_FINISHED(51); UNSET_BIT(7); m += adv3; FALLTHROUGH;
        case 52: CHECK_FINISHED(52); UNSET_BIT(0); m += adv4; FALLTHROUGH;
        case 53: CHECK_FINISHED(53); UNSET_BIT(4); m += adv5; FALLTHROUGH;
        case 54: CHECK_FINISHED(54); UNSET_BIT(5); m += adv6; FALLTHROUGH;
        case 55: CHECK_FINISHED(55); UNSET_BIT(1); m += adv7;
      }

      while (true)
      {
        case 56: CHECK_FINISHED(56); UNSET_BIT(7); m += adv0; FALLTHROUGH;
        case 57: CHECK_FINISHED(57); UNSET_BIT(6); m += adv1; FALLTHROUGH;
        case 58: CHECK_FINISHED(58); UNSET_BIT(5); m += adv2; FALLTHROUGH;
        case 59: CHECK_FINISHED(59); UNSET_BIT(4); m += adv3; FALLTHROUGH;
        case 60: CHECK_FINISHED(60); UNSET_BIT(3); m += adv4; FALLTHROUGH;
        case 61: CHECK_FINISHED(61); UNSET_BIT(2); m += adv5; FALLTHROUGH;
        case 62: CHECK_FINISHED(62); UNSET_BIT(1); m += adv6; FALLTHROUGH;
        case 63: CHECK_FINISHED(63); UNSET_BIT(0); m += adv7;
      }

      default: UNREACHABLE;
    }

    #define GOTO_LABELS(w1, w2, w3, w4, w5, w6, w7, w8) \
      finished2_ ## w1: primeState.wheel_index = w1; goto finished2; \
      finished2_ ## w2: primeState.wheel_index = w2; goto finished2; \
      finished2_ ## w3: primeState.wheel_index = w3; goto finished2; \
      finished2_ ## w4: primeState.wheel_index = w4; goto finished2; \
      finished2_ ## w5: primeState.wheel_index = w5; goto finished2; \
      finished2_ ## w6: primeState.wheel_index = w6; goto finished2; \
      finished2_ ## w7: primeState.wheel_index = w7; goto finished2; \
      finished2_ ## w8: primeState.wheel_index = w8; goto finished2;

    GOTO_LABELS(0, 1, 2, 3, 4, 5, 6, 7)
    GOTO_LABELS(8, 9, 10, 11, 12, 13, 14, 15)
    GOTO_LABELS(16, 17, 18, 19, 20, 21, 22, 23)
    GOTO_LABELS(24, 25, 26, 27, 28, 29, 30, 31)
    GOTO_LABELS(32, 33, 34, 35, 36, 37, 38, 39)
    GOTO_LABELS(40, 41, 42, 43, 44, 45, 46, 47)
    GOTO_LABELS(48, 49, 50, 51, 52, 53, 54, 55)
    GOTO_LABELS(56, 57, 58, 59, 60, 61, 62, 63)

    #undef UNSET_BIT
    #undef CHECK_FINISHED
    #undef GOTO_LABELS

    finished2:;

    uint32_t m32 = uint32_t(m - sieve_bytes);
    primeState.multiple = m32;
    total_count_ -= count;
  }
}

} // namespace
