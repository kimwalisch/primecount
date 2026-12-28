///
/// @file   sieve3.cpp
/// @brief  Test Sieve::count(stop), Sieve::count_block(stop) and
///         Sieve::count_prefix(stop) using counter sizes from 64
///         to 1024 bytes, including their AVX2, AVX512 and ARM
///         SVE variants.
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <sieve/Sieve.hpp>
#include <generate_primes.hpp>
#include <macros.hpp>
#include <min.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>

#if defined(ENABLE_MULTIARCH_AVX2)
  #include <cpu_supports_avx2.hpp>
#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  #include <cpu_supports_avx512_vpopcnt.hpp>
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  #include <cpu_supports_arm_sve.hpp>
#endif

using namespace primecount;

using CountFunc = uint64_t (*)(Sieve&, CountMethod, uint64_t);

void check(bool OK)
{
  if (!OK)
  {
    std::cout << "   ERROR" << std::endl;
    std::exit(1);
  }
}

uint64_t count_default(Sieve& sieve, CountMethod method, uint64_t stop)
{
  return (method == IS_COUNT_BLOCK)  ? sieve.count_block(stop)
       : (method == IS_COUNT_PREFIX) ? sieve.count_prefix(stop)
                                     : sieve.count(stop);
}

#if defined(ENABLE_MULTIARCH_AVX2)

PRIMECOUNT_TARGET_ENTRY("avx2,popcnt")
uint64_t count_avx2(Sieve& sieve, CountMethod method, uint64_t stop)
{
  return (method == IS_COUNT_BLOCK)  ? sieve.count_block_avx2(stop)
       : (method == IS_COUNT_PREFIX) ? sieve.count_prefix_avx2(stop)
                                     : sieve.count_avx2(stop);
}

#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

PRIMECOUNT_TARGET_ENTRY("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
uint64_t count_avx512(Sieve& sieve, CountMethod method, uint64_t stop)
{
  return (method == IS_COUNT_BLOCK)  ? sieve.count_block_avx512(stop)
       : (method == IS_COUNT_PREFIX) ? sieve.count_prefix_avx512(stop)
                                     : sieve.count_avx512(stop);
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

PRIMECOUNT_TARGET_ENTRY("+sve")
uint64_t count_arm_sve(Sieve& sieve, CountMethod method, uint64_t stop)
{
  return (method == IS_COUNT_BLOCK)  ? sieve.count_block_arm_sve(stop)
       : (method == IS_COUNT_PREFIX) ? sieve.count_prefix_arm_sve(stop)
                                     : sieve.count_arm_sve(stop);
}

#endif

void test(const char* kernel,
          CountFunc count_func,
          uint64_t low,
          const Vector<uint32_t>& primes)
{
  std::cout << kernel << " counting, low = " << low;

  // 260 is not a multiple of 8, hence count_prefix() also
  // reads counters past the end of the counter array.
  uint64_t segment_size = 1920 * 260;
  uint64_t limit = low + segment_size + segment_size / 3;
  Sieve sieve(low, segment_size, primes.size(), std::sqrt(low));

  // A full segment followed by a shorter last segment
  for (uint64_t start = low; start < limit; start += segment_size)
  {
    uint64_t high = min(start + segment_size, limit);
    uint64_t max_stop = (high - 1) - start;
    sieve.pre_sieve(primes, 7, start, high);
    sieve.init_counter(start, high);

    for (std::size_t b = 8; b < primes.size(); b++)
    {
      // 0 leaves select count(), 1 leaf selects count_prefix(),
      // 40 leaves select count_block() if low = 0.
      int64_t leaves = (b % 3 == 0) ? 0 : (b % 3 == 1) ? 1 : 40;
      CountMethod method = sieve.init_prefix_sums(leaves, max_stop);
      check(leaves != 1 || method == IS_COUNT_PREFIX);
      check(leaves != 40 || low > 0 || method == IS_COUNT_BLOCK);
      // Dense leaves must use count() with wide counters
      check(leaves != 40 || low < 210000000000000 || method == IS_COUNT_DEFAULT);

      uint64_t expected = 0;
      uint64_t next = 0;

      // Increasing positions, including repeats and the
      // word (240) and counter (n * 1920) boundaries.
      for (uint64_t i = 0; i <= max_stop; i += 1920)
      {
        for (uint64_t offset : { 0, 1, 1, 239, 240, 1103, 1919 })
        {
          uint64_t stop = min(i + offset, max_stop);

          if (stop >= next)
          {
            expected += sieve.count(next, stop);
            next = stop + 1;
          }

          check(count_func(sieve, method, stop) == expected);
        }
      }

      sieve.cross_off_count(primes[b], b);
    }
  }

  std::cout << "   OK" << std::endl;
}

int main()
{
  auto primes = generate_primes<uint32_t>(90);

  // With leaf_dist = sqrt(low) the counter size grows with
  // low^(1/4). These values are in the middle of the 64, 128,
  // 256, 512 and 1024 byte counter ranges of allocate_counter(),
  // hence its tuning factor may vary from 4.2 to 8.0 and an
  // inaccurate sqrt() cannot change the counter sizes.
  uint64_t lows[] = { 0, 51000000000, 810000000000, 13500000000000, 210000000000000 };

  for (uint64_t low : lows)
  {
    test("Default", count_default, low, primes);

    #if defined(ENABLE_MULTIARCH_AVX2)
      if (cpu_supports_avx2)
        test("AVX2", count_avx2, low, primes);
    #endif

    #if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
      if (cpu_supports_avx512_vpopcnt)
        test("AVX512", count_avx512, low, primes);
    #endif

    #if defined(ENABLE_MULTIARCH_ARM_SVE)
      if (cpu_supports_sve)
        test("ARM SVE", count_arm_sve, low, primes);
    #endif
  }

  std::cout << std::endl;
  std::cout << "All tests passed successfully!" << std::endl;

  return 0;
}
