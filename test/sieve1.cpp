///
/// @file   sieve1.cpp
/// @brief  Test primecount's highly optimized modulo 30 sieve
///         of Eratosthenes implementation, specifically
///         Sieve::cross_off() and Sieve::count_range(start, stop).
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <sieve/Sieve.hpp>
#include <generate_primes.hpp>
#include <imath.hpp>

#include <stdint.h>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <random>

using std::size_t;
using namespace primecount;

void check(bool OK)
{
  std::cout << "   " << (OK ? "OK" : "ERROR") << "\n";
  if (!OK)
    std::exit(1);
}

int main()
{
  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<uint64_t> dist(1000000, 2000000);

  uint64_t low = 0;
  uint64_t high = dist(gen);
  uint64_t sqrt_high = isqrt(high);
  auto primes = generate_primes<uint32_t>(sqrt_high);

  uint64_t segment_size = high - low;
  segment_size = Sieve::align_segment_size(segment_size);
  Sieve sieve(low, segment_size, primes.size(), std::sqrt(low));
  std::vector<bool> sieve2(high, true);
  sieve2[0] = false;

  for (size_t i = 1; i < primes.size(); i++)
  {
    if (primes[i] <= 5)
    {
      sieve.pre_sieve(primes, i, low, high);
      sieve.init_counter(low, high);
    }
    else
      sieve.cross_off(primes[i], i);

    for (uint64_t j = primes[i]; j < high; j += primes[i])
      sieve2[j] = false;

    if (primes[i] >= 5)
    {
      uint64_t start = dist(gen) % high;
      uint64_t stop  = dist(gen) % high;

      if (start > stop)
        std::swap(start, stop);

      uint64_t count = 0;

      for (uint64_t j = start; j <= stop; j++)
        count += sieve2[j];

      std::cout << "sieve.count_range(" << start << ", " << stop << ") = " << sieve.count_range(start, stop);
      check(count == sieve.count_range(start, stop));
    }
  }

  std::cout << std::endl;
  std::cout << "All tests passed successfully!" << std::endl;

  return 0;
}
