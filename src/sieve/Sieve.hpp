///
/// @file  Sieve.hpp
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

#ifndef SIEVE_HPP
#define SIEVE_HPP

#include "count_simd.hpp"

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <Vector.hpp>

#include <stdint.h>

namespace primecount {

enum CountMethod
{
  IS_COUNT_DEFAULT = 0,
  IS_COUNT_BLOCK = 1,
  IS_COUNT_PREFIX = 2
};

class Sieve
{
public:
  Sieve(uint64_t low, uint64_t segment_size, uint64_t primes_size);
  uint64_t count(uint64_t stop);
  uint64_t count(uint64_t start, uint64_t stop) const;
  void init_counter(uint64_t low, uint64_t high);
  void cross_off(uint64_t prime, uint64_t i);
  void cross_off_count(uint64_t prime, uint64_t i);
  CountMethod init_prefix_sums(int64_t leaves, uint64_t stop);
  uint64_t count_prefix(uint64_t stop) const;
  uint64_t count_block(uint64_t stop) const;
  static uint64_t align_segment_size(uint64_t size);

  uint64_t get_total_count() const
  {
    return total_count_;
  }

  template <typename T>
  void pre_sieve(const Vector<T>& primes, uint64_t max_i, uint64_t low, uint64_t high)
  {
    uint64_t primePi = pre_sieve(max_i, low);
    resize_sieve(low, high);

    for (uint64_t i = primePi + 1; i <= max_i; i++)
      cross_off(primes[i], i);
  }

  /// Count 1 bits inside [0, stop]
  uint64_t SIEVE_COUNT_DEFAULT(uint64_t stop);

  /// Count 1 bits inside [start, stop]
  uint64_t SIEVE_COUNT_DEFAULT(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  uint64_t SIEVE_COUNT_PREFIX_DEFAULT(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  uint64_t SIEVE_COUNT_BLOCK_DEFAULT(uint64_t stop) const;

#if defined(ENABLE_MULTIARCH_AVX2)
  /// Count 1 bits inside [0, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_avx2(uint64_t stop);

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_prefix_avx2(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_block_avx2(uint64_t stop) const;
#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  /// Count 1 bits inside [0, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_avx512(uint64_t stop);

  /// Count 1 bits inside [start, stop]
  PRIMECOUNT_TARGET_ENTRY("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_avx512(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_prefix_avx512(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_block_avx512(uint64_t stop) const;
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  /// Count 1 bits inside [0, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_arm_sve(uint64_t stop);

  /// Count 1 bits inside [start, stop]
  PRIMECOUNT_TARGET_ENTRY("+sve")
  uint64_t count_arm_sve(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_prefix_arm_sve(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_block_arm_sve(uint64_t stop) const;
#endif

private:
  void add(uint64_t prime, uint64_t i);
  void allocate_counter(uint64_t low, uint64_t segment_size);
  void reset_counter();
  void resize_sieve(uint64_t low, uint64_t high);
  uint64_t pre_sieve(uint64_t max_i, uint64_t low);
  uint64_t segment_size() const;
  static const Array<uint64_t, 240> unset_smaller;
  static const Array<uint64_t, 240> unset_larger;
  static const Array<uint64_t, 16> first_words;
  static const Array<uint32_t, 16> first_counters;

  struct PrimeState
  {
    uint32_t multiple;
    uint8_t wheel_index;
  };

  struct Counter
  {
    uint64_t stop = 0;
    uint64_t dist = 0;
    uint64_t log2_dist = 0;
    uint64_t sum = 0;
    uint64_t i = 0;
    Vector<uint32_t> counter;
    Vector<uint32_t> prefix;

    uint32_t& operator[](std::size_t pos)
    {
      return counter[pos];
    }

    uint32_t operator[](std::size_t pos) const
    {
      return counter[pos];
    }
  };

  uint64_t start_ = 0;
  uint64_t prev_stop_ = 0;
  uint64_t count_ = 0;
  uint64_t total_count_ = 0;
  uint64_t counter_size_ = 0;
  Vector<uint64_t> sieve_;
  Vector<PrimeState> primeState_;
  Counter counter_;
};

} // namespace

// These forced inline Sieve::count(stop),
// count_block() and count_prefix() methods must
// be defined in header files that are visible to
// all translation units that use them.
#include "count_stop.hpp"
#include "count_block.hpp"
#include "count_prefix.hpp"

#endif
