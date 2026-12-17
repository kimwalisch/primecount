///
/// @file  primecount-internal.hpp
/// @brief primecount internal functions
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef PRIMECOUNT_INTERNAL_HPP
#define PRIMECOUNT_INTERNAL_HPP

#include <int128_t.hpp>
#include <macros.hpp>
#include <print.hpp>
#include <imath.hpp>

#include <stdint.h>
#include <algorithm>
#include <cfloat>

namespace primecount {

/// MultiDouble (RiemannR.cpp) requires that double arithmetic is
/// neither computed in higher precision (x87) nor reordered
/// by the compiler (-ffast-math).
#if FLT_EVAL_METHOD == 0 && \
    !defined(__FAST_MATH__)
  #define HAVE_MULTIDOUBLE
#endif

int64_t pi_lmo1(int64_t x);
int64_t pi_lmo2(int64_t x, double alpha = -1);
int64_t pi_lmo3(int64_t x, double alpha = -1);
int64_t pi_lmo4(int64_t x, double alpha = -1);
int64_t pi_primesieve(int64_t x);

int64_t pi(int64_t x, int threads, double alpha = -1);
int64_t pi_noprint(int64_t x, int threads);
int64_t pi_deleglise_rivat(int64_t x, int threads, double alpha = -1);

int64_t pi_cache(int64_t x, bool print = is_print());
int64_t pi_deleglise_rivat_64(int64_t x, int threads, double alpha = -1, bool print = is_print());
int64_t pi_legendre(int64_t x, int threads, bool print = is_print());
int64_t pi_lehmer(int64_t x, int threads, bool print = is_print());
int64_t pi_lmo5(int64_t x, double alpha = -1, bool print = is_print());
int64_t pi_lmo_parallel(int64_t x, int threads, double alpha = -1, bool print = is_print());
int64_t pi_meissel(int64_t x, int threads, bool print = is_print());
int64_t phi(int64_t x, int64_t a, int threads, bool print = is_print());
int64_t P2(int64_t x, int64_t y, int64_t a, int threads, bool print = is_print());
int64_t P3(int64_t x, int64_t y, int64_t a, int threads, bool print = is_print());

int64_t nth_prime(int64_t n, int threads, double alpha = -1);
int64_t nth_prime_64(int64_t n, int threads, double alpha = -1);

int64_t Li(int64_t x);
int64_t Li_inverse(int64_t x);
int64_t RiemannR(int64_t x);
int64_t RiemannR_inverse(int64_t x);
int64_t RiemannR_psi(int64_t x);
int64_t RiemannR_psi_inverse(int64_t x);

#ifdef HAVE_INT128_T
  int128_t pi(int128_t x);
  int128_t pi(int128_t x, int threads, double alpha = -1);
  int128_t pi_deleglise_rivat(int128_t x, int threads, double alpha = -1);
  int128_t pi_deleglise_rivat_128(int128_t x, int threads, double alpha = -1, bool print = is_print());
  int128_t P2(int128_t x, int64_t y, int64_t a, int threads, bool print = is_print());

  int128_t nth_prime(int128_t n);
  int128_t nth_prime(int128_t n, int threads, double alpha = -1);
  int128_t nth_prime_128(int128_t n, int threads, double alpha = -1);

  int128_t Li(int128_t);
  int128_t Li_inverse(int128_t);
  int128_t RiemannR(int128_t);
  int128_t RiemannR_inverse(int128_t);
  int128_t RiemannR_psi(int128_t);
  int128_t RiemannR_psi_inverse(int128_t);
#endif

int get_status_precision(maxint_t x, int threads);
void set_status_precision(int precision);
double get_time();
double get_alpha(maxint_t x, int64_t y);
double get_alpha_lmo(maxint_t x, double alpha = -1);
double get_alpha_deleglise_rivat(maxint_t x, double alpha = -1);
double get_alpha_gourdon(maxint_t x, double alpha = -1);
int64_t get_x_star_gourdon(maxint_t x, int64_t y);
void verify_pix(string_view_t pix_function, maxint_t x, maxint_t pix);

template <typename T>
double get_percent(T low, T limit)
{
  double percent = (100.0 * low) / std::max((T) 1, limit);
  return in_between(0, percent, 100);
}

ALWAYS_INLINE int ideal_num_threads(int64_t sieve_limit, int threads, int64_t thread_threshold)
{
  thread_threshold = std::max((int64_t) 1, thread_threshold);
  int64_t max_threads = ceil_div(sieve_limit, thread_threshold);
  return in_between(1, threads, max_threads);
}

} // namespace

#endif
