///
/// @file  pi_lmo5.cpp
/// @brief Implementation of the Lagarias-Miller-Odlyzko prime
///        counting algorithm. This version uses the modified
///        algorithm as described in section 5 (pages 556-557) in the
///        paper "Computing pi(x) The Meissel-Lehmer Method",
///        Mathematics of Computation, 44 (1985), by J. C. Lagarias,
///        V. S. Miller and A. M. Odlyzko.
///
///        Unlike pi_lmo4.cpp this version does not use a special tree
///        data structure (a.k.a. Fenwick tree) for counting the number
///        of unsieved elements but instead counts the number of
///        unsieved elements directly from the sieve array using the
///        POPCNT instruction which is much faster.
///
///        Lagarias-Miller-Odlyzko formula:
///        pi(x) = pi(y) + S1(x, a) + S2(x, a) - 1 - P2(x, a)
///        with y = alpha * x^(1/3), a = pi(y)
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <primecount-internal.hpp>
#include <macros.hpp>
#include <BaseFactorTable.hpp>
#include <sieve/Sieve.hpp>
#include <generate_primes.hpp>
#include <min.hpp>
#include <imath.hpp>
#include <PhiTiny.hpp>
#include <PiTable.hpp>
#include <print.hpp>
#include <Vector.hpp>
#include <S.hpp>

#include <algorithm>
#include <stdint.h>

using namespace primecount;

namespace {

/// Compute the contribution of the special leaves that
/// are composed of a prime and a square free number.
///
NOINLINE int64_t S2_pm(int64_t x,
                       int64_t prime,
                       int64_t low,
                       int64_t phi_b,
                       int64_t min_m,
                       int64_t max_m,
                       const CountState& count_state,
                       const Vector<uint32_t>& lpf,
                       const Vector<int8_t>& mu,
                       Sieve& sieve)
{
  int64_t sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      if (mu[m] != 0 && lpf[m] > prime)
      {
        int64_t xpm = x / (prime * m);
        int64_t count = sieve.count_block(xpm - low);
        int64_t phi_xpm = phi_b + count;
        sum -= mu[m] * phi_xpm;
      }
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      if (mu[m] != 0 && lpf[m] > prime)
      {
        int64_t xpm = x / (prime * m);
        int64_t count = sieve.count_prefix(xpm - low);
        int64_t phi_xpm = phi_b + count;
        sum -= mu[m] * phi_xpm;
      }
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      if (mu[m] != 0 && lpf[m] > prime)
      {
        int64_t xpm = x / (prime * m);
        int64_t count = sieve.count_scan(xpm - low, state);
        int64_t phi_xpm = phi_b + count;
        sum -= mu[m] * phi_xpm;
      }
    }
  }
  else
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      if (mu[m] != 0 && lpf[m] > prime)
      {
        int64_t xpm = x / (prime * m);
        int64_t count = sieve.count_counter(xpm - low, state);
        int64_t phi_xpm = phi_b + count;
        sum -= mu[m] * phi_xpm;
      }
    }
  }

  return sum;
}

/// Compute the contribution of the special leaves
/// that are composed of 2 primes.
///
NOINLINE int64_t S2_pq(int64_t x,
                       int64_t prime,
                       int64_t low,
                       int64_t phi_b,
                       int64_t l,
                       int64_t min_m,
                       const CountState& count_state,
                       const Vector<uint32_t>& primes,
                       Sieve& sieve)
{
  int64_t sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = x / (prime * primes[l]);
      int64_t count = sieve.count_block(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = x / (prime * primes[l]);
      int64_t count = sieve.count_prefix(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = x / (prime * primes[l]);
      int64_t count = sieve.count_scan(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = x / (prime * primes[l]);
      int64_t count = sieve.count_counter(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }

  return sum;
}

/// Calculate the contribution of the special leaves
int64_t S2(int64_t x,
           int64_t y,
           int64_t k,
           const PiTable& pi,
           const Vector<uint32_t>& primes,
           const Vector<uint32_t>& lpf,
           const Vector<int8_t>& mu,
           bool is_print)
{
  double time;

  if (is_print)
  {
    print("");
    print("=== S2(x, y) ===");
    time = get_time();
  }

  int64_t low = 0;
  int64_t limit = x / y;
  int64_t segment_size = isqrt(limit);
  segment_size = Sieve::align_segment_size(segment_size);

  double leaf_dist = Sieve::get_leaf_dist(x, low, primes.back(), segment_size);
  Sieve sieve(low, segment_size, primes.size(), leaf_dist);
  Vector<int64_t> phi(primes.size());
  std::fill(phi.begin(), phi.end(), 0);

  int64_t s2 = 0;
  int64_t pi_sqrty = pi[isqrt(y)];
  int64_t pi_y = pi[y];

  // segmented sieve of Eratosthenes
  for (; low < limit; low += segment_size)
  {
    // current segment [low, high[
    int64_t high = min(low + segment_size, limit);
    int64_t x_high = max(x / high, y);
    int64_t low1 = max(low, 1);

    sieve.pre_sieve(primes, k, low, high);
    sieve.init_counter(low, high);
    int64_t b = k + 1;

    // For k + 1 <= b <= pi_sqrty
    // Find all special leaves in the current segment that are
    // composed of a prime and a square free number:
    // low <= x / (primes[b] * m) < high
    for (; b <= pi_sqrty; b++)
    {
      int64_t prime = primes[b];
      int64_t min_m = x_high / prime;
      int64_t max_m = min(x / (prime * low1), y);

      if (prime >= max_m)
        goto next_segment;

      int64_t max_stop = min(x / (prime * (min_m + 1)), high - 1) - low;
      int64_t min_index = BaseFactorTable::to_index(min_m);
      int64_t max_index = BaseFactorTable::to_index(max_m);
      int64_t leaves = (max_index - min_index) / 2;
      auto count_state = sieve.init_count_method(leaves, max_stop);

      s2 += S2_pm(x, prime, low, phi[b], min_m, max_m, count_state, lpf, mu, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    // For pi_sqrty < b < pi_y
    // Find all special leaves in the current segment
    // that are composed of 2 primes:
    // low <= x / (primes[b] * primes[l]) < high
    for (; b < pi_y; b++)
    {
      int64_t prime = primes[b];
      int64_t l = pi[min(x / (prime * low1), y)];
      int64_t min_m = max(x / (prime * high), prime);

      if (prime >= primes[l])
        goto next_segment;

      int64_t max_stop = min(x / (prime * (min_m + 1)), high - 1) - low;
      int64_t leaves = l - pi[min(min_m, y)];
      auto count_state = sieve.init_count_method(leaves, max_stop);

      s2 += S2_pq(x, prime, low, phi[b], l, min_m, count_state, primes, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    next_segment:;
  }

  if (is_print)
    print("S2", s2, time);

  return s2;
}

} // namespace

namespace primecount {

/// Calculate the number of primes below x using the
/// Lagarias-Miller-Odlyzko algorithm.
/// Run time: O(x^(2/3) / log x)
/// Memory usage: O(x^(1/3) * (log x)^2)
///
int64_t pi_lmo5(int64_t x,
                double alpha,
                bool is_print)
{
  if (x < 2)
    return 0;

  int threads = 1;
  alpha = get_alpha_lmo(x, alpha);
  int64_t x13 = iroot<3>(x);
  int64_t y = (int64_t) (x13 * alpha);
  int64_t k = PhiTiny::get_k(y);

  if (is_print)
  {
    print("");
    print("=== pi_lmo5(x) ===");
    print("pi(x) = S1 + S2 + pi(y) - 1 - P2");
    print(x, y, k, threads);
  }

  PiTable pi(y, /* threads = */ 1);
  auto primes = pi.get_primes<uint32_t>(y, 1);
  auto lpf = generate_lpf(y, primes);
  auto mu = generate_moebius(y, primes);

  int64_t pi_y = pi[y];
  int64_t p2 = P2(x, y, pi_y, threads);
  int64_t s1 = S1(x, y, k, threads, is_print);
  int64_t s2 = S2(x, y, k, pi, primes, lpf, mu, is_print);
  int64_t phi = s1 + s2;
  int64_t sum = phi + pi_y - 1 - p2;

  return sum;
}

} // namespace
