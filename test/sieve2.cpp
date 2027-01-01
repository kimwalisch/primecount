///
/// @file   sieve2.cpp
/// @brief  Test Sieve::cross_off_count() which removes the
///         multiples of a prime from the sieve array and updates
///         the total count of unsieved elements by the number of
///         multiples that have been crossed off for the first
///         time. Also tests Sieve::count_counter(stop) and
///         Sieve::get_total_count().
///
/// Copyright (C) 2027 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <sieve/Sieve.hpp>
#include <generate_primes.hpp>
#include <imath.hpp>

#include <stdint.h>
#include <algorithm>
#include <iostream>
#include <cstdlib>
#include <vector>
#include <random>

using std::size_t;
using namespace primecount;

void check(bool OK, uint64_t low, uint64_t prime)
{
  if (!OK)
  {
    std::cout << "   ERROR, low = " << low << ", prime = " << prime << std::endl;
    std::exit(1);
  }
}

/// Sieve consecutive segments up to limit and compare
/// with a simple sieve of Eratosthenes.
///
void test(uint64_t limit, uint64_t segment_size)
{
  std::cout << "sieve.cross_off_count(), limit = " << limit
            << ", segment_size = " << segment_size;

  auto primes = generate_primes<uint32_t>(isqrt(limit));
  Sieve sieve(0, segment_size, primes.size(), 0);
  std::vector<bool> sieve2(limit, true);
  sieve2[0] = false;

  for (uint64_t low = 0; low < limit; low += segment_size)
  {
    uint64_t high = std::min(low + segment_size, limit);

    for (size_t i = 1; i < primes.size(); i++)
    {
      uint64_t cnt1 = 0;
      uint64_t cnt2 = 0;
      uint64_t total1 = 0;
      uint64_t total2 = 0;

      if (primes[i] <= 5)
      {
        sieve.pre_sieve(primes, i, low, high);
        sieve.init_counter(low, high);
      }
      else
      {
        uint64_t prev_count = sieve.get_total_count();
        sieve.cross_off_count(primes[i], i);
        cnt1 = prev_count - sieve.get_total_count();
        total1 = sieve.count_counter(high - 1 - low);
      }

      for (uint64_t j = ceil_div(low, primes[i]) * primes[i]; j < high; j += primes[i])
      {
        cnt2 += sieve2[j];
        sieve2[j] = false;
      }

      for (uint64_t j = low; j < high; j++)
        total2 += sieve2[j];

      if (primes[i] > 5)
      {
        check(cnt1 == cnt2, low, primes[i]);
        check((total1 == total2) && (total2 == sieve.get_total_count()), low, primes[i]);
      }
    }
  }

  std::cout << "   OK" << std::endl;
}

int main()
{
  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<uint64_t> dist(1000000, 2000000);

  // 2 full segments followed by a shorter last segment
  uint64_t limit = dist(gen);
  test(limit, Sieve::align_segment_size(limit * 2 / 5));

  // Tiny segments, some contain no multiples of the largest
  // primes that are not divisible by 2, 3 or 5.
  test(300000, 1920);

  std::cout << std::endl;
  std::cout << "All tests passed successfully!" << std::endl;

  return 0;
}
