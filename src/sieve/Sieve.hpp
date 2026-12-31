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

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <algorithm>

// Fastest count methods supported by the compiler flags
#if defined(ENABLE_AVX512_VPOPCNT)
  #define COUNT_DEFAULT_HEADER "count_avx512.hpp"
  #define COUNT_RANGE_DEFAULT count_range_avx512
  #define COUNT_COUNTER_DEFAULT count_counter_avx512
  #define COUNT_SCAN_DEFAULT count_scan_avx512
  #define COUNT_BLOCK_DEFAULT count_block_avx512
  #define COUNT_PREFIX_DEFAULT count_prefix_avx512
#elif defined(ENABLE_AVX2)
  #define COUNT_DEFAULT_HEADER "count_avx2.hpp"
  #define COUNT_RANGE_DEFAULT count_range_avx2
  #define COUNT_COUNTER_DEFAULT count_counter_avx2
  #define COUNT_SCAN_DEFAULT count_scan_avx2
  #define COUNT_BLOCK_DEFAULT count_block_avx2
  #define COUNT_PREFIX_DEFAULT count_prefix_avx2
#elif defined(ENABLE_ARM_SVE)
  #define COUNT_DEFAULT_HEADER "count_arm_sve.hpp"
  #define COUNT_RANGE_DEFAULT count_range_arm_sve
  #define COUNT_COUNTER_DEFAULT count_counter_arm_sve
  #define COUNT_SCAN_DEFAULT count_scan_arm_sve
  #define COUNT_BLOCK_DEFAULT count_block_arm_sve
  #define COUNT_PREFIX_DEFAULT count_prefix_arm_sve
#elif defined(ENABLE_ARM_NEON)
  #define COUNT_DEFAULT_HEADER "count_arm_neon.hpp"
  #define COUNT_RANGE_DEFAULT count_range_arm_neon
  #define COUNT_COUNTER_DEFAULT count_counter_arm_neon
  #define COUNT_SCAN_DEFAULT count_scan_arm_neon
  #define COUNT_BLOCK_DEFAULT count_block_arm_neon
  #define COUNT_PREFIX_DEFAULT count_prefix_arm_neon
#else
  #define COUNT_DEFAULT_HEADER "count_default.hpp"
  #define COUNT_RANGE_DEFAULT count_range_default
  #define COUNT_COUNTER_DEFAULT count_counter_default
  #define COUNT_SCAN_DEFAULT count_scan_default
  #define COUNT_BLOCK_DEFAULT count_block_default
  #define COUNT_PREFIX_DEFAULT count_prefix_default
#endif

namespace primecount {

/// Counting method selected by Sieve::init_count_method() for
/// the leaves of the current sieving prime. Checking it for
/// each leaf is slow, as compilers often fail to move these
/// checks out of the loop. Hence D(x), S2_hard(x) and
/// pi_lmo(x) use one loop per counting method. These loops
/// are in NOINLINE functions to reduce register pressure.
///
enum CountMethod
{
  IS_COUNT_BLOCK = 0,
  IS_COUNT_PREFIX = 1,
  IS_COUNT_SCAN = 2,
  IS_COUNT_COUNTER = 3
};

/// Counting method for the leaves of the current sieving prime
/// and current position of count_counter() and count_scan().
/// Each sieving prime needs a new CountState in each segment,
/// see Sieve::new_count_state(), and the stop values must not
/// decrease. Leaf loops must use a local copy of
/// Sieve::countState, which compilers can keep in registers,
/// and copy it back if more leaves of the same sieving prime
/// are counted afterwards.
///
struct CountState
{
  CountMethod method = IS_COUNT_COUNTER;
  uint64_t word_idx = 0;
  uint64_t word_sum = 0;
  uint64_t prev_stop = 0;
  uint64_t count = 0;
  uint64_t counter_stop = 0;
  uint64_t counter_idx = 0;
  uint64_t counter_sum = 0;
};

class Sieve
{
public:
  /// Initialized by init_count_method(), valid
  /// until the next cross_off_count().
  CountState countState;

  Sieve(uint64_t low, uint64_t segment_size, uint64_t primes_size, double leaf_dist);
  uint64_t count_range(uint64_t start, uint64_t stop) const;
  void init_counter(uint64_t low, uint64_t high);
  void cross_off(uint64_t prime, uint64_t i);
  void cross_off_count(uint64_t prime, uint64_t i);
  void init_count_method(int64_t leaves, int64_t max_stop);
  static uint64_t align_segment_size(uint64_t size);

  /// Returns the initial state of count_counter()
  /// and count_scan() for a new sieving prime.
  ///
  CountState new_count_state() const
  {
    CountState state;
    state.counter_stop = counter_.dist;
    return state;
  }

  uint64_t get_total_count() const
  {
    return total_count_;
  }

  /// Count 1 bits inside [0, stop] using the counter array.
  /// Use the fastest algorithm supported by the compiler
  /// flags without runtime CPUID checks.
  ///
  ALWAYS_INLINE uint64_t count_counter(uint64_t stop, CountState& state) const
  {
    return COUNT_COUNTER_DEFAULT(stop, state);
  }

  /// Count 1 bits inside [0, stop] without using the counter
  /// array. Use the fastest algorithm supported by the
  /// compiler flags without runtime CPUID checks.
  ///
  ALWAYS_INLINE uint64_t count_scan(uint64_t stop, CountState& state) const
  {
    return COUNT_SCAN_DEFAULT(stop, state);
  }

  /// Count 1 bits inside [0, stop] using the prefix sums of
  /// init_count_method(), one per 64-byte block. Use the
  /// fastest algorithm supported by the compiler flags
  /// without runtime CPUID checks.
  ///
  ALWAYS_INLINE uint64_t count_block(uint64_t stop) const
  {
    return COUNT_BLOCK_DEFAULT(stop);
  }

  /// Count 1 bits inside [0, stop] using the prefix sums of
  /// init_count_method(), one per 8 counters. Use the
  /// fastest algorithm supported by the compiler flags
  /// without runtime CPUID checks.
  ///
  ALWAYS_INLINE uint64_t count_prefix(uint64_t stop) const
  {
    return COUNT_PREFIX_DEFAULT(stop);
  }

  template <typename T>
  void pre_sieve(const Vector<T>& primes, uint64_t max_i, uint64_t low, uint64_t high)
  {
    uint64_t primePi = pre_sieve(max_i, low);
    resize_sieve(low, high);

    for (uint64_t i = primePi + 1; i <= max_i; i++)
      cross_off(primes[i], i);
  }

  /// The leaves x / (p * m) of consecutive m are about
  /// x / (p * m^2) apart. Near low, m = x / (p * low), hence
  /// their distance is low^2 * p / x. Since only some m yield
  /// leaves, the actual leaves are sparser, which the tuning
  /// factor in allocate_counter() takes into account. The
  /// callers pass their largest sieving prime p. The prefix
  /// sums of a sieving prime only serve its leaves in the
  /// current segment, hence the useful distance is at most
  /// segment_size. We limit it to segment_size / 4 (tuned).
  ///
  template <typename T>
  static double get_leaf_dist(T x, uint64_t low, uint64_t prime, uint64_t segment_size)
  {
    double dist = double(low) * low * prime / double(x);
    return std::min(dist, segment_size / 4.0);
  }

  /// Count 1 bits inside [0, stop] using the counter array
  uint64_t COUNT_COUNTER_DEFAULT(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [0, stop] without using the counter array
  uint64_t COUNT_SCAN_DEFAULT(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [start, stop]
  uint64_t COUNT_RANGE_DEFAULT(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(counter distance) using prefix sums
  uint64_t COUNT_PREFIX_DEFAULT(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(1) using prefix sums
  uint64_t COUNT_BLOCK_DEFAULT(uint64_t stop) const;

#if defined(ENABLE_MULTIARCH_AVX2)
  /// Count 1 bits inside [0, stop] using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_counter_avx2(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [0, stop] without using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_scan_avx2(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [start, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_range_avx2(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(counter distance) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_prefix_avx2(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(1) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
  uint64_t count_block_avx2(uint64_t stop) const;
#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  /// Count 1 bits inside [0, stop] using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_counter_avx512(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [0, stop] without using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_scan_avx512(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [start, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_range_avx512(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [start, stop], callable from scalar code
  PRIMECOUNT_TARGET_ENTRY("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_range_entry_avx512(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(counter distance) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_prefix_avx512(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(1) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
  uint64_t count_block_avx512(uint64_t stop) const;
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  /// Count 1 bits inside [0, stop] using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_counter_arm_sve(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [0, stop] without using the counter array
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_scan_arm_sve(uint64_t stop, CountState& state) const;

  /// Count 1 bits inside [start, stop]
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_range_arm_sve(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [start, stop], callable from scalar code
  PRIMECOUNT_TARGET_ENTRY("+sve")
  uint64_t count_range_entry_arm_sve(uint64_t start, uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(counter distance) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_prefix_arm_sve(uint64_t stop) const;

  /// Count 1 bits inside [0, stop] in O(1) using prefix sums
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
  uint64_t count_block_arm_sve(uint64_t stop) const;
#endif

private:
  void add(uint64_t prime, uint64_t i);
  void allocate_counter(uint64_t segment_size, double leaf_dist);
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
    uint64_t dist = 0;
    uint64_t log2_dist = 0;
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
  uint64_t total_count_ = 0;
  uint64_t counter_size_ = 0;
  Vector<uint64_t> sieve_;
  Vector<PrimeState> primeState_;
  Counter counter_;
};

} // namespace

// The forced inline Sieve count methods must be
// defined in header files that are visible to all
// translation units that use them.
#if defined(ENABLE_MULTIARCH_AVX2)
  #include "count_avx2.hpp"
#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  #include "count_avx512.hpp"
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  #include "count_arm_sve.hpp"
#endif

// Fastest count methods supported by the compiler flags
#include COUNT_DEFAULT_HEADER

#endif
