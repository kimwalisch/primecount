///
/// @file  S2_hard.cpp
/// @brief Calculate the contribution of the hard special leaves using
///        a prime sieve. This is a multi-threaded implementation
///        which uses compression (PiTable & FactorTable) to reduce
///        the memory usage by about 10x.
///
///        Usually the computation of the hard special leaves
///        requires a binary indexed tree a.k.a. Fenwick tree to count
///        the number of unsieved elements in O(log n) time. But it
///        is actually much faster to simply count the number of
///        unsieved elements directly from the sieve array using the
///        POPCNT instruction. Hence this implementation does not use
///        a binary indexed tree.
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
#include <PiTable.hpp>
#include <FactorTable.hpp>
#include <sieve/Sieve.hpp>
#include <fast_div.hpp>
#include <phi_vector.hpp>
#include <imath.hpp>
#include <int128_t.hpp>
#include <LoadBalancerS2.hpp>
#include <min.hpp>
#include <threadpool/parallel.hpp>
#include <print.hpp>
#include <S.hpp>

#include <stdint.h>

using namespace primecount;

namespace {

/// Compute the contribution of the special leaves that
/// are composed of a prime and a square free number.
///
template <typename T, typename FactorTable>
NOINLINE T S2_hard_pm(T xp,
                      int64_t low,
                      int64_t phi_b,
                      int64_t min_m,
                      int64_t max_m,
                      int64_t encoded_prime,
                      const CountState& count_state,
                      const FactorTable& factor,
                      Sieve& sieve)
{
  T sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      // mu(m) != 0 && lpf(m) > prime
      if (factor[m] > encoded_prime)
      {
        int64_t xpm = fast_div64(xp, factor.to_number(m));
        int64_t count = sieve.count_block(xpm - low);
        int64_t phi_xpm = phi_b + count;
        int64_t mu_m = factor.mu(m);
        sum -= mu_m * phi_xpm;
      }
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      // mu(m) != 0 && lpf(m) > prime
      if (factor[m] > encoded_prime)
      {
        int64_t xpm = fast_div64(xp, factor.to_number(m));
        int64_t count = sieve.count_prefix(xpm - low);
        int64_t phi_xpm = phi_b + count;
        int64_t mu_m = factor.mu(m);
        sum -= mu_m * phi_xpm;
      }
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      // mu(m) != 0 && lpf(m) > prime
      if (factor[m] > encoded_prime)
      {
        int64_t xpm = fast_div64(xp, factor.to_number(m));
        int64_t count = sieve.count_scan(xpm - low, state);
        int64_t phi_xpm = phi_b + count;
        int64_t mu_m = factor.mu(m);
        sum -= mu_m * phi_xpm;
      }
    }
  }
  else
  {
    for (int64_t m = max_m; m > min_m; m--)
    {
      // mu(m) != 0 && lpf(m) > prime
      if (factor[m] > encoded_prime)
      {
        int64_t xpm = fast_div64(xp, factor.to_number(m));
        int64_t count = sieve.count_counter(xpm - low, state);
        int64_t phi_xpm = phi_b + count;
        int64_t mu_m = factor.mu(m);
        sum -= mu_m * phi_xpm;
      }
    }
  }

  return sum;
}

/// Compute the contribution of the special leaves
/// that are composed of 2 primes.
///
template <typename T, typename Primes>
NOINLINE T S2_hard_pq(T xp,
                      int64_t low,
                      int64_t phi_b,
                      int64_t l,
                      int64_t min_hard,
                      const CountState& count_state,
                      const Primes& primes,
                      Sieve& sieve)
{
  T sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (; primes[l] > min_hard; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_block(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (; primes[l] > min_hard; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_prefix(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (; primes[l] > min_hard; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_scan(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else
  {
    for (; primes[l] > min_hard; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_counter(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }

  return sum;
}

/// Compute the contribution of the hard special leaves using a
/// segmented sieve. Each thread processes the interval
/// [low, low + segment_size * segments[.
///
template <typename T, typename Primes, typename FactorTable>
T S2_hard_thread(T x,
                 int64_t y,
                 int64_t xy,
                 int64_t k,
                 const Primes& primes,
                 const PiTable& pi,
                 const FactorTable& factor,
                 ThreadData& thread)
{
  T sum = 0;

  int64_t low = thread.low;
  int64_t low1 = max(low, 1);
  int64_t segments = thread.segments;
  int64_t segment_size = thread.segment_size;
  int64_t limit = min(low + segment_size * segments, xy);
  int64_t pi_sqrty = pi[isqrt(y)];
  int64_t max_b = (limit <= y) ? pi_sqrty
      : pi[min3(isqrt(x / low1), isqrt(xy), y)];
  int64_t min_b = pi[min(xy / limit, primes[max_b])];
  min_b = max(k, min_b) + 1;

  if (min_b > max_b)
    return 0;

  Vector<int64_t> phi = phi_vector(low, max_b, primes, pi);
  double leaf_dist = Sieve::get_leaf_dist(x, low, primes[max_b], segment_size);
  Sieve sieve(low, segment_size, max_b, leaf_dist);
  thread.init_time = get_time();

  // Segmented sieve of Eratosthenes
  for (; low < limit; low += segment_size)
  {
    // current segment [low, high[
    int64_t high = min(low + segment_size, limit);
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
    for (int64_t last = min(pi_sqrty, max_b); b <= last; b++)
    {
      int64_t prime = primes[b];
      T xp = x / prime;
      int64_t xp_high = min(fast_div(xp, high), y);
      int64_t min_m = max(xp_high, y / prime);
      int64_t max_m = min(fast_div(xp, low1), y);

      if (prime >= max_m)
        goto next_segment;

      int64_t max_stop = min(fast_div(xp, min_m + 1), high - 1) - low;
      min_m = factor.to_index(min_m);
      max_m = factor.to_index(max_m);
      int64_t leaves = (max_m - min_m) / 2;
      int64_t encoded_prime = factor.encode(b);
      auto count_state = sieve.init_count_method(leaves, max_stop);

      sum += S2_hard_pm(xp, low, phi[b], min_m, max_m, encoded_prime, count_state, factor, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    // For pi_sqrty < b <= pi_sqrt_xy
    // Find all special leaves in the current segment
    // that are composed of 2 primes:
    // low <= x / (primes[b] * primes[l]) < high
    for (; b <= max_b; b++)
    {
      int64_t prime = primes[b];
      T xp = x / prime;
      int64_t divisor = max(low1, y);
      int64_t xp_low = min(fast_div(xp, divisor), y);
      int64_t xp_high = min(fast_div(xp, high), xp_low);
      int64_t l = pi[xp_low];
      int64_t min_hard = max(xp_high, prime);

      if (prime >= primes[l])
        goto next_segment;

      int64_t max_stop = min(fast_div(xp, min_hard + 1), high - 1) - low;
      int64_t leaves = l - pi[min_hard];
      auto count_state = sieve.init_count_method(leaves, max_stop);

      sum += S2_hard_pq(xp, low, phi[b], l, min_hard, count_state, primes, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    next_segment:;
  }

  return sum;
}

/// Calculate the contribution of the hard special leaves.
///
/// This is a parallel S2_hard(x, y) implementation with advanced load
/// balancing. As most special leaves tend to be in the first segments
/// we start off with a tiny segment size and one segment per thread.
/// After each iteration we dynamically increase the segment size (until
/// it reaches some limit) or the number of segments.
///
/// S2_hard(x, y) has been parallelized using an idea devised by Xavier
/// Gourdon. The idea is to make the individual threads completely
/// independent from each other so that no thread depends on values
/// calculated by another thread. The benefit of this approach is that
/// the algorithm will scale well up to a very large number of CPU
/// cores. In order to make the threads independent from each other
/// each thread needs to precompute a lookup table of phi(x, a) values
/// (this is done in S2_hard_thread(x, y)) every time the thread
/// starts a new computation.
///
template <typename T, typename Primes, typename FactorTable>
T S2_hard_parallel(T x,
                   int64_t y,
                   int64_t xy,
                   int64_t k,
                   const PiTable& pi,
                   const Primes& primes,
                   const FactorTable& factor,
                   int threads,
                   bool is_print)
{
  // These load balancing settings work well on my
  // dual-socket AMD EPYC 7642 server with 192 CPU cores.
  // For small alpha the sieving work (x / y) dominates,
  // for larger alpha the work of the special leaves.
  int64_t x13 = iroot<3>(x);
  int64_t sqrtx = isqrt(x);
  int64_t thread_threshold = 32000;
  double max_threads = max(std::sqrt(xy) / 270, x13 / 400.0);
  threads = std::min(threads, (int) max_threads);
  threads = ideal_num_threads(sqrtx, threads, thread_threshold);

  // Position where the work of the special leaves
  // becomes significant, i.e. roughly 0.1% to a few
  // percent of the special leaves are below it.
  // Used by the thread load balancer and the status.
  // 1.4064 * x / y^(3/2) for large y and 0.45799 * y if y < x^(2/5).
  double leaves_start = 1.4064 * double(x) / (y * std::sqrt(y));
  leaves_start = min(leaves_start, 0.45799 * double(y));

  // The sieving work relative to the work of the special
  // leaves decreases if alpha is increased.
  double alpha = get_alpha(x, y);
  double default_alpha = get_alpha_deleglise_rivat(x);
  double sieve_work = 0.076243 * std::pow(default_alpha / alpha, 0.9068);
  WorkModelS2 model(leaves_start, sieve_work, 4.3158, 0.61257, 0.1403);
  INDETERMINATE LoadBalancerS2 loadBalancer(x, y, xy, model, threads, is_print);

  T sum = parallel_sum<T>(threads, [&, x, y, xy, k]()
  {
    T sum = 0;
    ThreadData thread;

    while (loadBalancer.get_work(thread))
    {
      thread.start_time = get_time();
      thread.sum = S2_hard_thread(x, y, xy, k, primes, pi, factor, thread);
      thread.stop_time = get_time();
      sum += thread.sum;
    }

    return sum;
  });

  return sum;
}

} // namespace

namespace primecount {

int64_t S2_hard(int64_t x,
                int64_t y,
                int64_t xy,
                int64_t k,
                int threads,
                bool is_print)
{
  double time;

  if (is_print)
  {
    print("");
    print("=== S2_hard(x, y) ===");
    print_vars(x, y, k, threads);
    time = get_time();
  }

  int64_t max_prime = min(y, xy / isqrt(y));
  // FactorTable requires the primes <= y / 13
  max_prime = max(max_prime, y / 13);
  PiTable pi(max_prime, threads);
  auto primes = pi.get_primes<uint32_t>(max_prime, threads);
  FactorTable<uint16_t> factor(y, pi, primes, threads);
  int64_t sum = S2_hard_parallel(x, y, xy, k, pi, primes, factor, threads, is_print);

  if (is_print)
    print("S2_hard", sum, time);

  return sum;
}

#ifdef HAVE_INT128_T

int128_t S2_hard(int128_t x,
                 int64_t y,
                 int64_t xy,
                 int64_t k,
                 int threads,
                 bool is_print)
{
  double time;

  if (is_print)
  {
    print("");
    print("=== S2_hard(x, y) ===");
    print_vars(x, y, k, threads);
    time = get_time();
  }

  int128_t sum;
  int64_t max_prime = min(y, xy / isqrt(y));
  // FactorTable requires the primes <= y / 13
  max_prime = max(max_prime, y / 13);
  PiTable pi(max_prime, threads);

  // Uses less memory
  if (y <= FactorTable<uint16_t>::max())
  {
    if (max_prime <= UINT32_MAX)
    {
      auto primes = pi.get_primes<uint32_t>(max_prime, threads);
      FactorTable<uint16_t> factor(y, pi, primes, threads);
      sum = S2_hard_parallel(x, y, xy, k, pi, primes, factor, threads, is_print);
    }
    else
    {
      auto primes = pi.get_primes<int64_t>(max_prime, threads);
      FactorTable<uint16_t> factor(y, pi, primes, threads);
      sum = S2_hard_parallel(x, y, xy, k, pi, primes, factor, threads, is_print);
    }
  }
  else
  {
    auto primes = pi.get_primes<int64_t>(max_prime, threads);
    FactorTable<uint32_t> factor(y, pi, primes, threads);
    sum = S2_hard_parallel(x, y, xy, k, pi, primes, factor, threads, is_print);
  }

  if (is_print)
    print("S2_hard", sum, time);

  return sum;
}

#endif

} // namespace
