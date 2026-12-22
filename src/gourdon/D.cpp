///
/// @file  D.cpp
/// @brief Implementation of the D formula (hard special leaves)
///        in Xavier Gourdon's prime counting algorithm.
///
///        This file handles runtime dispatch to optimized SIMD
///        implementations, thread scheduling, and load balancing.
///
///        primecount's D formula differs from Gourdon's original
///        D formula: for the primes (x/y)^(1/3) < p <= sqrt(y),
///        the hard special leaves x/(p*y) < m <= x/p^3 are computed
///        together with the easy special leaves x/p^3 < m <= y
///        of Gourdon's C formula using the hyperbola method, where
///        m is a prime or a product of 2 distinct primes > p. The
///        hyperbola terms at positions < p^2 only need pi[x]
///        lookups, they are computed by the C1 formula in AC.
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <primecount-internal.hpp>
#include <cpu_arch_macros.hpp>
#include <FactorTable.hpp>
#include <generate_primes.hpp>
#include <gourdon.hpp>
#include <imath.hpp>
#include <int128_t.hpp>
#include <LoadBalancerS2.hpp>
#include <macros.hpp>
#include <threadpool/parallel.hpp>
#include <print.hpp>
#include <PiTable.hpp>

#include <stdint.h>
#include <algorithm>
#include <cmath>
#include <utility>

#if defined(ENABLE_AVX512_VPOPCNT)
  #define D_DEFAULT_HEADER "D_avx512.hpp"
  #define D_DEFAULT_ALGO_NAME "Algorithm: AVX512"
  #define D_THREAD_DEFAULT D_thread_avx512
#elif defined(ENABLE_ARM_SVE)
  #define D_DEFAULT_HEADER "D_arm_sve.hpp"
  #define D_DEFAULT_ALGO_NAME "Algorithm: ARM SVE"
  #define D_THREAD_DEFAULT D_thread_arm_sve
#elif defined(ENABLE_AVX2)
  #define D_DEFAULT_HEADER "D_avx2.hpp"
  #define D_DEFAULT_ALGO_NAME "Algorithm: AVX2"
  #define D_THREAD_DEFAULT D_thread_avx2
#elif defined(ENABLE_ARM_NEON)
  #define D_DEFAULT_HEADER "D_arm_neon.hpp"
  #define D_DEFAULT_ALGO_NAME "Algorithm: ARM NEON"
  #define D_THREAD_DEFAULT D_thread_arm_neon
#else
  #define D_DEFAULT_HEADER "D_default.hpp"
  #define D_DEFAULT_ALGO_NAME "Algorithm: POPCNT64"
  #define D_THREAD_DEFAULT D_thread_default
#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
  #include <cpu_supports_avx512_vpopcnt.hpp>
  #include "D_avx512.hpp"
#endif

#if defined(ENABLE_MULTIARCH_AVX2)
  #include <cpu_supports_avx2.hpp>
  #include "D_avx2.hpp"
#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  #include <cpu_supports_arm_sve.hpp>
  #include "D_arm_sve.hpp"
#endif

// Fastest algorithm supported by the compiler flags
#include D_DEFAULT_HEADER

namespace {

using namespace primecount;

/// Runtime dispatch to highly optimized SIMD algorithm if the CPU
/// supports the required instruction set.
///
template <typename T, typename... Args>
T D_thread(Args&&... args)
{
  // Unsigned integer division is usually
  // faster than signed integer division.
  using UT = typename pstd::make_unsigned<T>::type;

  #if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
    if (cpu_supports_avx512_vpopcnt)
      return D_thread_avx512<UT>(std::forward<Args>(args)...);
  #endif

  #if defined(ENABLE_MULTIARCH_AVX2)
    if (cpu_supports_avx2)
      return D_thread_avx2<UT>(std::forward<Args>(args)...);
  #endif

  #if defined(ENABLE_MULTIARCH_ARM_SVE)
    if (cpu_supports_sve)
      return D_thread_arm_sve<UT>(std::forward<Args>(args)...);
  #endif

  return D_THREAD_DEFAULT<UT>(std::forward<Args>(args)...);
}

string_view_t D_algo_name()
{
  #if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)
    if (cpu_supports_avx512_vpopcnt)
      return "Algorithm: AVX512";
  #endif

  #if defined(ENABLE_MULTIARCH_AVX2)
    if (cpu_supports_avx2)
      return "Algorithm: AVX2";
  #endif

  #if defined(ENABLE_MULTIARCH_ARM_SVE)
    if (cpu_supports_sve)
      return "Algorithm: ARM SVE";
  #endif

  return D_DEFAULT_ALGO_NAME;
}

/// Calculate the contribution of the hard special leaves.
///
/// This is a parallel D(x, y) implementation with advanced load
/// balancing. As most special leaves tend to be in the first segments
/// we start off with a tiny segment size and one segment per thread.
/// After each iteration we dynamically increase the segment size (until
/// it reaches some limit) or the number of segments.
///
/// D(x, y) has been parallelized using an idea devised by Xavier
/// Gourdon. The idea is to make the individual threads completely
/// independent from each other so that no thread depends on values
/// calculated by another thread. The benefit of this approach is that
/// the algorithm will scale well up to a very large number of CPU
/// cores. In order to make the threads independent from each other
/// each thread needs to precompute a lookup table of phi(x, a) values
/// (this is done in D_thread(x, y)) every time the thread starts
/// a new computation.
///
template <typename T, typename Primes, typename FactorTable>
T D_parallel(T x,
             int64_t y,
             int64_t k,
             const PiTable& pi,
             const Primes& primes,
             const FactorTable& factor,
             int threads,
             bool is_print)
{
  // Hard special leaves satisfy m > p and
  // p^3 * m <= x, hence p^4 < x.
  int64_t x14 = iroot<4>(x);
  int64_t xy = x / y;
  auto coefficients = generate_hyperbola_coefficients(y, k, xy / y, primes, pi);

  // These load balancing settings work well on my
  // dual-socket AMD EPYC 7642 server with 192 CPU cores.
  // The work of D depends mostly on x. For small alpha
  // the sieving work (x / y) and for large alpha the
  // work of the special leaves (y) requires more threads.
  int64_t sqrtx = isqrt(x);
  int64_t thread_threshold = 40000;
  double max_threads = x14 / 40.0;
  max_threads = std::max(max_threads, std::sqrt(xy) / 300);
  max_threads = std::max(max_threads, std::sqrt(y) / 30);
  threads = std::min(threads, (int) max_threads);
  threads = ideal_num_threads(sqrtx, threads, thread_threshold);

  // Position where the work of the special leaves
  // becomes significant, i.e. roughly 0.1% to a few
  // percent of the special leaves are below it.
  // Used by the thread load balancer and the status.
  // 1.6473 * x^(2/5) using the hyperbola method,
  // 1.1504 * x / y^(4/3) for large y and
  // 2.0473 * x / y^(3/2) if y < x^(2/5).
  double xd = (double) x;
  double yd = (double) y;
  double leaves_start = 1.6473 * std::pow(xd, 2 / 5.0);
  leaves_start = std::min(leaves_start, 1.1504 * xd / std::pow(yd, 4 / 3.0));
  leaves_start = std::max(leaves_start, 2.0473 * xd / (yd * std::sqrt(yd)));

  // The sieving work relative to the work of the special
  // leaves decreases if alpha is increased.
  double alpha = get_alpha(x, y);
  double default_alpha = get_alpha_gourdon(x);
  double sieve_work = 0.0149 * std::pow(default_alpha / alpha, 1.082);
  WorkModelS2 model(leaves_start, sieve_work, 1.9307, 0.41271, 0.34966);
  INDETERMINATE LoadBalancerS2 loadBalancer(x, y, xy, model, threads, is_print);

  T sum = parallel_sum<T>(threads, [&, x, y, k, x14, xy]()
  {
    T sum = 0;
    ThreadData thread;

    while (loadBalancer.get_work(thread))
    {
      thread.start_time = get_time();
      thread.sum = D_thread<T>(x, y, xy, k, x14, primes, pi, factor, coefficients, thread);
      thread.stop_time = get_time();
      sum += thread.sum;
    }

    return sum;
  });

  return sum;
}

} // namespace

namespace primecount {

int64_t D(int64_t x,
          int64_t y,
          int64_t k,
          const PiTable& pi,
          int threads,
          bool is_print)
{
  ASSERT(uint64_t(y) < pi.size());
  double time;

  if (is_print)
  {
    print("");
    print("=== D(x, y) ===");
    print(D_algo_name());
    print_gourdon_vars(x, y, k, threads);
    time = get_time();
  }

  auto primes = pi.get_primes<uint32_t>(y, threads);
  FactorTable<uint16_t> factor(y, pi, primes, threads);
  int64_t sum = D_parallel(x, y, k, pi, primes, factor, threads, is_print);

  if (is_print)
    print("D", sum, time);

  return sum;
}

#ifdef HAVE_INT128_T

int128_t D(int128_t x,
           int64_t y,
           int64_t k,
           const PiTable& pi,
           int threads,
           bool is_print)
{
  ASSERT(uint64_t(y) < pi.size());
  double time;

  if (is_print)
  {
    print("");
    print("=== D(x, y) ===");
    print(D_algo_name());
    print_gourdon_vars(x, y, k, threads);
    time = get_time();
  }

  int128_t sum;

  // Uses less memory
  if (y <= FactorTable<uint16_t>::max())
  {
    if (y <= UINT32_MAX)
    {
      auto primes = pi.get_primes<uint32_t>(y, threads);
      FactorTable<uint16_t> factor(y, pi, primes, threads);
      sum = D_parallel(x, y, k, pi, primes, factor, threads, is_print);
    }
    else
    {
      auto primes = pi.get_primes<int64_t>(y, threads);
      FactorTable<uint16_t> factor(y, pi, primes, threads);
      sum = D_parallel(x, y, k, pi, primes, factor, threads, is_print);
    }
  }
  else
  {
    auto primes = pi.get_primes<int64_t>(y, threads);
    FactorTable<uint32_t> factor(y, pi, primes, threads);
    sum = D_parallel(x, y, k, pi, primes, factor, threads, is_print);
  }

  if (is_print)
    print("D", sum, time);

  return sum;
}

#endif

} // namespace
