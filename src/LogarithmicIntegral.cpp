///
/// @file  LogarithmicIntegral.cpp
/// @brief The offset logarithmic integral Li(x) = li(x) - li(2)
///        and its inverse approximate pi(x) and the nth prime.
///        Use -DWITH_FLOAT128=ON for quad precision above 10^14.
///        https://dlmf.nist.gov/6.2.E8
///        https://dlmf.nist.gov/6.6.E1
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <primecount-internal.hpp>
#include <int128_t.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <algorithm>
#include <cmath>

#if defined(HAVE_FLOAT128)
  #include <quadmath.h>
#endif

namespace {

template <typename T>
constexpr int digits = pstd::numeric_limits<T>::digits;

template <typename T>
T logarithm(T x)
{
  return std::log(x);
}

#if defined(HAVE_FLOAT128)

constexpr __float128 gamma = 0.57721566490153286060651209008240243104Q;
constexpr __float128 li2 = 1.04516378011749278484458888919461313652Q;

template <>
constexpr int digits<__float128> = FLT128_MANT_DIG;

template <>
__float128 logarithm(__float128 x)
{
  return logq(x);
}

#else

constexpr long double gamma = 0.57721566490153286060651209008240243104L;
constexpr long double li2 = 1.04516378011749278484458888919461313652L;

#endif

/// Calculate an initial nth prime approximation using Cesàro's formula.
/// Cesàro, Ernesto (1894). "Sur une formule empirique de M. Pervouchine". Comptes
/// Rendus Hebdomadaires des Séances de l'Académie des Sciences. 119: 848–849.
/// https://en.wikipedia.org/wiki/Prime_number_theorem#Approximations_for_the_nth_prime_number
///
template <typename T>
T initialNthPrimeApprox(T x)
{
  if (x < 2)
    return 2;
  else if (x < 3)
    return 3;

  T logx = logarithm(x);
  T loglogx = logarithm(logx);
  T t = logx + (loglogx / 2);

  if (x > 1600)
    t += (loglogx / 2) - 1 + (loglogx - 2) / logx;
  if (x > 1200000)
    t -= (loglogx * loglogx - 6 * loglogx + 11) / (2 * logx * logx);

  return x * t;
}

constexpr int li_scale = 128;

/// Subtract (x - 1) / log(x) from the power series for Ei(log(x)).
/// The remaining sum has coefficients 1 / (k * (k + 1)!).
/// Scale the argument by 1/128 to keep the coefficients in range.
///
template <typename T>
constexpr auto li_coefficients()
{
  primecount::Array<T, 288> coeff{};
  T factor = 1;

  for (unsigned k = 1; k < coeff.size(); k++)
  {
    factor *= T(li_scale) / (k + 1);
    coeff[k] = factor / k;
  }

  return coeff;
}

template <typename T>
T Li(T x, T logx)
{
  if (x <= 2)
    return 0;

  static const auto coeff = li_coefficients<T>();
  T t = logx / li_scale;
  T sum = 0;

  // For L = log(x), the tail starting at k divided
  // by x is bounded by exp(2L) / 3^k. Even the
  // inverse of INT128_MAX has L < 93.
  std::size_t terms = 2 * std::size_t(logx) + 2 * digits<T> / 3 + 4;
  terms = std::min(terms, coeff.size());

  for (std::size_t k = terms; k > 0; k--)
    sum = sum * t + coeff[k - 1];

  T correction = sum + (logarithm(logx) + T(gamma - li2 - 1));
  return (x - 1) / logx + correction;
}

/// Solve Li(t) = x using Halley's method
template <typename T>
T Li_inverse_halley(T x)
{
  T t = initialNthPrimeApprox(x);
  T old_term = 0;

  for (int i = 0; i < 10; i++)
  {
    T logt = logarithm(t);
    T delta = Li(t, logt) - x;
    T term = delta * logt / (1 + delta / (2 * t));
    T size = (term < 0) ? -term : term;
    T next = t - term;

    if (next == t || (i > 0 && size >= old_term))
      break;

    t = next;
    old_term = size;
  }

  return t;
}

template <typename T, typename Int>
Int Li_series(Int x)
{
  return Int(Li(T(x), logarithm(T(x))));
}

template <typename T, typename Int>
Int Li_inverse_overflow_check(Int x)
{
  T result = Li_inverse_halley(T(x));
  constexpr Int max_value = pstd::numeric_limits<Int>::max();

  // Converting the maximum to floating point may round it up
  if (result >= T(max_value))
    return max_value;

  return Int(result);
}

constexpr int64_t double_limit = 100000000;

#if defined(HAVE_FLOAT128)
constexpr int64_t long_double_limit = 100000000000000;
#endif

template <typename Int>
Int Li(Int x)
{
  if (x < 3)
    return 0;

#if defined(HAVE_FLOAT128)
  if (x > long_double_limit)
    return Li_series<__float128>(x);
#endif
  if (x > double_limit)
    return Li_series<long double>(x);
  else
    return Li_series<double>(x);
}

template <typename Int>
Int Li_inverse(Int x)
{
  if (x < 1)
    return 0;

#if defined(HAVE_FLOAT128)
  if (x > long_double_limit)
    return Li_inverse_overflow_check<__float128>(x);
#endif
  if (x > double_limit)
    return Li_inverse_overflow_check<long double>(x);
  else
    return Li_inverse_overflow_check<double>(x);
}

} // namespace

namespace primecount {

int64_t Li(int64_t x)
{
  return ::Li(x);
}

int64_t Li_inverse(int64_t x)
{
  return ::Li_inverse(x);
}

#if defined(HAVE_INT128_T)

int128_t Li(int128_t x)
{
  return ::Li(x);
}

int128_t Li_inverse(int128_t x)
{
  return ::Li_inverse(x);
}

#endif

} // namespace
