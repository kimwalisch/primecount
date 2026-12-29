///
/// @file  pi_lmo_parallel.cpp
/// @brief Parallel implementation of the Lagarias-Miller-Odlyzko
///        prime counting algorithm. This implementation uses
///        load balancing to ensure all threads are kept busy
///        till the very end. This implementation also does not use a
///        special tree data structure (a.k.a. Fenwick tree) for
///        counting the number of unsieved elements but instead counts
///        the number of unsieved elements directly from the sieve
///        array using the POPCNT instruction which is much faster.
///
///        Lagarias-Miller-Odlyzko formula:
///        pi(x) = pi(y) + S1(x, a) + S2(x, a) - 1 - P2(x, a)
///        with y = alpha * x^(1/3), a = pi(y)
///
///        This implementation is based on the paper:
///        Tomás Oliveira e Silva, Computing pi(x): the combinatorial
///        method, Revista do DETUA, vol. 4, no. 6, March 2006,
///        pp. 759-768.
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
#include <phi_vector.hpp>
#include <LoadBalancerS2.hpp>
#include <min.hpp>
#include <imath.hpp>
#include <threadpool/parallel.hpp>
#include <PhiTiny.hpp>
#include <PiTable.hpp>
#include <print.hpp>
#include <Vector.hpp>
#include <S.hpp>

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

/// Compute the S2 contribution of the interval
/// [low, low + segment_size * segments[.
///
int64_t S2_thread(int64_t x,
                  int64_t y,
                  int64_t xy,
                  int64_t k,
                  const PiTable& pi,
                  const Vector<uint32_t>& primes,
                  const Vector<uint32_t>& lpf,
                  const Vector<int8_t>& mu,
                  ThreadData& thread)
{
  int64_t sum = 0;
  int64_t low = thread.low;
  int64_t low1 = max(low, 1);
  int64_t segments = thread.segments;
  int64_t segment_size = thread.segment_size;
  int64_t pi_sqrty = pi[isqrt(y)];
  int64_t limit = min(low + segment_size * segments, xy + 1);
  int64_t max_b = pi[min(isqrt(x / low1), y - 1)];
  int64_t min_b = pi[min(xy / limit, primes[max_b])];
  min_b = max(k, min_b) + 1;

  if (min_b > max_b)
    return 0;

  Vector<int64_t> phi = phi_vector(low, max_b, primes, pi);
  double leaf_dist = Sieve::get_leaf_dist(x, low, primes[max_b], segment_size);
  Sieve sieve(low, segment_size, max_b, leaf_dist);
  thread.init_time = get_time();

  // segmented sieve of Eratosthenes
  for (; low < limit; low += segment_size)
  {
    // current segment [low, high[
    int64_t high = min(low + segment_size, limit);
    int64_t x_high = max(x / high, y);
    low1 = max(low, 1);

    // For b < min_b there are no special leaves:
    // low <= x / (primes[b] * m) < high
    sieve.pre_sieve(primes, min_b - 1, low, high);
    sieve.init_counter(low, high);
    int64_t b = min_b;

    // For k + 1 <= b <= pi_sqrty
    // Find all special leaves in the current segment that are
    // composed of a prime and a square free number:
    // low <= x / (primes[b] * m) < high
    for (; b <= min(pi_sqrty, max_b); b++)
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

      sum += S2_pm(x, prime, low, phi[b], min_m, max_m, count_state, lpf, mu, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    // For pi_sqrty < b < pi_y
    // Find all special leaves in the current segment
    // that are composed of 2 primes:
    // low <= x / (primes[b] * primes[l]) < high
    for (; b <= max_b; b++)
    {
      int64_t prime = primes[b];
      int64_t l = pi[min(x / (prime * low1), y)];
      int64_t min_m = max(x / (prime * high), prime);

      if (prime >= primes[l])
        goto next_segment;

      int64_t max_stop = min(x / (prime * (min_m + 1)), high - 1) - low;
      int64_t leaves = l - pi[min(min_m, y)];
      auto count_state = sieve.init_count_method(leaves, max_stop);

      sum += S2_pq(x, prime, low, phi[b], l, min_m, count_state, primes, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    next_segment:;
  }

  return sum;
}

/// Calculate the contribution of the special leaves.
///
/// This is a parallel S2(x, y) implementation with advanced load
/// balancing. As most special leaves tend to be in the first segments
/// we start off with a tiny segment size and one segment per thread.
/// After each iteration we dynamically increase the segment size (until
/// it reaches some limit) or the number of segments.
///
/// S2(x, y) has been parallelized using an idea devised by Xavier
/// Gourdon. The idea is to make the individual threads completely
/// independent from each other so that no thread depends on values
/// calculated by another thread. The benefit of this approach is that
/// the algorithm will scale well up to a very large number of CPU
/// cores. In order to make the threads independent from each other
/// each thread needs to precompute a lookup table of phi(x, a) values
/// (this is done in S2_thread(x, y)) every time the thread starts a
/// new computation.
///
int64_t S2(int64_t x,
           int64_t y,
           int64_t xy,
           int64_t k,
           const PiTable& pi,
           const Vector<uint32_t>& primes,
           const Vector<uint32_t>& lpf,
           const Vector<int8_t>& mu,
           int threads,
           bool is_print)
{
  double time;

  if (is_print)
  {
    print("");
    print("=== S2(x, y) ===");
    time = get_time();
  }

  // These load balancing settings work well on my
  // dual-socket AMD EPYC 7642 server with 192 CPU cores.
  int64_t thread_threshold = 1 << 20;
  int max_threads = (int) (std::sqrt(xy) / 300);
  threads = std::min(threads, max_threads);
  threads = ideal_num_threads(xy, threads, thread_threshold);

  // Position where the work of the special leaves
  // becomes significant, i.e. roughly 0.1% to a few
  // percent of the special leaves are below it.
  // Used by the thread load balancer and the status.
  // 1.3352 * x / y^2, since x / (p * m) > x / y^2 for p < m <= y.
  double leaves_start = 1.3352 * double(x) / (double(y) * y);

  // The sieving work relative to the special leaves
  // decreases quickly if alpha is increased.
  double alpha = get_alpha(x, y);
  double default_alpha = get_alpha_lmo(x);
  double sieve_work = 0.47309 * std::pow(default_alpha / alpha, 2.5849);
  WorkModelS2 model(leaves_start, sieve_work, 1.1764, 0.36355, 0.030408);
  INDETERMINATE LoadBalancerS2 loadBalancer(x, y, xy, model, threads, is_print);

  int64_t sum = parallel_sum<int64_t>(threads, [&, x, y, xy, k]()
  {
    int64_t sum = 0;
    ThreadData thread;

    while (loadBalancer.get_work(thread))
    {
      thread.start_time = get_time();
      thread.sum = S2_thread(x, y, xy, k, pi, primes, lpf, mu, thread);
      thread.stop_time = get_time();
      sum += thread.sum;
    }

    return sum;
  });

  if (is_print)
    print("S2", sum, time);

  return sum;
}

} // namespace

namespace primecount {

/// Calculate the number of primes below x using the
/// Lagarias-Miller-Odlyzko algorithm.
/// Run time: O(x^(2/3) / log x)
/// Memory usage: O(x^(1/3) * (log x)^2)
///
int64_t pi_lmo_parallel(int64_t x,
                        int threads,
                        double alpha,
                        bool is_print)
{
  if (x < 2)
    return 0;

  alpha = get_alpha_lmo(x, alpha);
  int64_t x13 = iroot<3>(x);
  int64_t y = (int64_t) (x13 * alpha);
  int64_t xy = x / y;
  int64_t k = PhiTiny::get_k(y);

  if (is_print)
  {
    print("");
    print("=== pi_lmo_parallel(x) ===");
    print("pi(x) = S1 + S2 + pi(y) - 1 - P2");
    print(x, y, k, threads);
  }

  PiTable pi(y, threads);
  auto primes = pi.get_primes<uint32_t>(y, threads);
  auto lpf = generate_lpf(y, primes);
  auto mu = generate_moebius(y, primes);

  int64_t pi_y = pi[y];
  int64_t p2 = P2(x, y, pi_y, threads, is_print);
  int64_t s1 = S1(x, y, k, threads, is_print);
  int64_t s2 = S2(x, y, xy, k, pi, primes, lpf, mu, threads, is_print);
  int64_t phi = s1 + s2;
  int64_t pix = phi + pi_y - 1 - p2;

  verify_pix("pi_lmo_parallel", x, pix);

  return pix;
}

} // namespace
