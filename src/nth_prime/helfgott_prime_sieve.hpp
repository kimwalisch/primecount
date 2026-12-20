///
/// @file  helfgott_prime_sieve.hpp
/// @brief Find the nth prime given an approximation and the exact
///        number of primes up to that approximation.
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef HELFGOTT_PRIME_SIEVE_HPP
#define HELFGOTT_PRIME_SIEVE_HPP

#include <int128_t.hpp>

namespace primecount {

int64_t helfgott_prime_sieve(int64_t n,
                             int64_t nth_prime_approx,
                             int64_t count_approx,
                             int threads);

#if defined(HAVE_INT128_T)

int128_t helfgott_prime_sieve(int128_t n,
                              int128_t nth_prime_approx,
                              int128_t count_approx,
                              int threads);

#endif

} // namespace

#endif
