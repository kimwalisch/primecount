///
/// @file  count_stop.hpp
/// @brief Highly optimized methods to count the number of 1 bits
///        in the sieve array in the special leaves algorithm
///        (used in the combinatorial prime counting algorithms
///        e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat, Gourdon).
///
///        The Sieve::count_counter(stop) and count_sieve(stop)
///        methods defined in this file are called very frequently.
///        Therefore, these methods have all been annotated using
///        ALWAYS_INLINE.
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
#include <popcnt.hpp>

#include <stdint.h>

namespace primecount {

/// Count 1 bits inside [0, stop] using the counter array.
/// Use the fastest algorithm supported by the compiler
/// flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_counter(uint64_t stop)
{
  return SIEVE_COUNT_COUNTER_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop] without using the counter
/// array. Use the fastest algorithm supported by the
/// compiler flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_sieve(uint64_t stop)
{
  return SIEVE_COUNT_SIEVE_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop] using the counter array
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_COUNTER_DEFAULT(uint64_t stop)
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

/// Count 1 bits inside [0, stop] without using the counter
/// array. word_count_ is the number of 1 bits in the sieve
/// words before word_idx_. We advance word_idx_ to the word
/// that contains stop and add the 1 bits <= stop of that
/// word. Very dense leaves are mostly in the same or in the
/// next word, hence we count the next word branchfree, a
/// loop would cause many branch mispredictions.
///
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_SIEVE_DEFAULT(uint64_t stop)
{
  ASSERT(stop < segment_size());
  uint64_t stop_idx = stop / 240;
  uint64_t i = word_idx_;
  uint64_t cnt = word_count_;
  ASSERT(i <= stop_idx);
  const uint64_t* sieve = sieve_.data();

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i++]);
  cnt += popcnt64(sieve[i] & -(i < stop_idx));
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  while (i < stop_idx)
    cnt += popcnt64(sieve[i++]);

  word_idx_ = i;
  word_count_ = cnt;

  return cnt + popcnt64(sieve[stop_idx] & unset_larger[stop % 240]);
}

#if defined(ENABLE_MULTIARCH_AVX2)

/// Count 1 bits inside [0, stop] using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_counter_avx2(uint64_t stop)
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
  SIEVE_COUNT_AVX2(start, stop);
  count_ += cnt;

  return count_;
}

/// Count 1 bits inside [0, stop] without using the counter
/// array. Unlike popcnt64(), _mm_popcnt_u64() never checks
/// at runtime whether the CPU supports the POPCNT instruction.
///
PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_sieve_avx2(uint64_t stop)
{
  ASSERT(stop < segment_size());
  uint64_t stop_idx = stop / 240;
  uint64_t i = word_idx_;
  uint64_t cnt = word_count_;
  ASSERT(i <= stop_idx);
  const uint64_t* sieve = sieve_.data();

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i++]);
  cnt += _mm_popcnt_u64(sieve[i] & -(i < stop_idx));
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  while (i < stop_idx)
    cnt += _mm_popcnt_u64(sieve[i++]);

  word_idx_ = i;
  word_count_ = cnt;

  return cnt + _mm_popcnt_u64(sieve[stop_idx] & unset_larger[stop % 240]);
}

#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop] using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_counter_avx512(uint64_t stop)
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

/// Count 1 bits inside [0, stop] without using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_sieve_avx512(uint64_t stop)
{
  ASSERT(stop < segment_size());
  uint64_t stop_idx = stop / 240;
  uint64_t i = word_idx_;
  uint64_t cnt = word_count_;
  ASSERT(i <= stop_idx);
  const uint64_t* sieve = sieve_.data();

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i++]);
  cnt += _mm_popcnt_u64(sieve[i] & -(i < stop_idx));
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  while (i < stop_idx)
    cnt += _mm_popcnt_u64(sieve[i++]);

  word_idx_ = i;
  word_count_ = cnt;

  return cnt + _mm_popcnt_u64(sieve[stop_idx] & unset_larger[stop % 240]);
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [0, stop] using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_counter_arm_sve(uint64_t stop)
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

/// Count 1 bits inside [0, stop] without using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_sieve_arm_sve(uint64_t stop)
{
  ASSERT(stop < segment_size());
  uint64_t stop_idx = stop / 240;
  uint64_t i = word_idx_;
  uint64_t cnt = word_count_;
  ASSERT(i <= stop_idx);
  const uint64_t* sieve = sieve_.data();

  // Branchfree computation of:
  // if (i < stop_idx)
  //   cnt += popcnt64(sieve[i++]);
  cnt += popcnt64(sieve[i] & -(i < stop_idx));
  i += (i < stop_idx);

  NO_UNROLL_LOOP
  while (i < stop_idx)
    cnt += popcnt64(sieve[i++]);

  word_idx_ = i;
  word_count_ = cnt;

  return cnt + popcnt64(sieve[stop_idx] & unset_larger[stop % 240]);
}

#endif

} // namespace

#endif
