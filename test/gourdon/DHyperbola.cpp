///
/// @file  DHyperbola.cpp
/// @brief Check the hyperbola terms of D and their query order in each
///        sieve segment, and the hyperbola terms of AC's C1 formula
///        in each SegmentedPiTable segment, against dense
///        partial-sieve and Moebius prefixes.
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <AC_default.hpp>
#include <DHyperbola.hpp>
#include <FactorTable.hpp>
#include <generate_primes.hpp>
#include <imath.hpp>
#include <int128_t.hpp>
#include <min.hpp>
#include <PiTable.hpp>
#include <SegmentedPiTable.hpp>
#include <SemiprimeEventSorter.hpp>
#include <sieve/Sieve.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <iostream>
#include <cmath>
#include <cstdlib>

using namespace primecount;

struct Input
{
  int64_t xp;
  int64_t y;
  int64_t prime;
  bool easy_leaves;
};

// If x/p^3 < y, the leaves x/(p*y) < m <= y also include easy
// leaves, the inputs from 279840 on have sqrt(x/p) <= p^2. If
// x/p^3 = y, they are all hard leaves and x/(p*y) = p^2.
const Array<Input, 32> inputs = {{
  { 280370, 530, 23, false },
  { 280899, 530, 23, false },
  { 559681, 1058, 23, true },
  { 559682, 1058, 23, false },
  { 1414562, 1682, 29, false },
  { 560739, 1058, 23, false },
  { 560740, 1058, 23, false },
  { 1416243, 1682, 29, false },
  { 292140, 541, 23, false },
  { 807302, 899, 23, false },
  { 864017, 1200, 23, false },
  { 396017, 720, 23, false },
  { 444888, 767, 23, false },
  { 444889, 767, 23, false },
  { 444890, 767, 23, false },
  { 707280, 941, 23, false },
  { 707281, 941, 23, false },
  { 707282, 941, 23, false },
  { 921599, 1200, 23, false },
  { 921600, 1200, 23, false },
  // Exercise the factor table scan for p < q < r (weight 2)
  { 16000000, 8000, 23, false },
  // The segment [234960, 237600[ scans 542 entries in two batches
  { 55206201600, 237600, 67, false },
  { 279840, 530, 23, true },
  { 250000, 600, 23, true },
  { 200000, 900, 23, true },
  { 150000, 1800, 23, true },
  { 700000, 1500, 29, true },
  // C1 boundaries: x/(p*y) = 384 and sqrt(x/p) = 512 are segment
  // boundaries, sqrt(x/p) = 523 and x/p^3 = 509 are prime and
  // sqrt(x/p) = p^2 for x/p = p^4.
  { 230400, 600, 23, true },
  { 262144, 600, 23, true },
  { 273529, 600, 23, true },
  { 269261, 600, 23, true },
  { 279841, 600, 23, true }
}};

void check(bool ok, const char* message)
{
  if (!ok)
  {
    std::cerr << message << '\n';
    std::exit(1);
  }
}

struct Reference
{
  Vector<uint32_t> lpf;
  Vector<int8_t> mu;
  Vector<int64_t> phi;
  Vector<int64_t> mertens;

  Reference(int64_t limit, int64_t prime)
  {
    auto primes = generate_primes<uint32_t>(limit);
    lpf = generate_lpf(limit, primes);
    mu = generate_moebius(limit, primes);
    phi.resize(limit + 1);
    mertens.resize(limit + 1);
    phi[0] = 0;
    mertens[0] = 0;
    for (int64_t n = 1; n <= limit; n++)
    {
      phi[n] = phi[n - 1] + (n == 1 || lpf[n] >= prime);
      mertens[n] = mertens[n - 1] + (lpf[n] > prime ? mu[n] : 0);
    }
  }
};

template <typename T, typename Prime, typename Factor>
void check_segments(const Input& input, int64_t size,
                    const Reference& reference, const Vector<int64_t>& expected,
                    const Vector<Prime>& primes, const PiTable& pi,
                    const Factor* factor_table)
{
  int64_t p = input.prime;
  int64_t b = pi[p];
  int64_t xpy = input.xp / input.y;
  int64_t stop = expected.size() - 1;
  int64_t mertens_y = reference.mertens[input.y];
  Vector<SemiprimeEvent> events;
  SemiprimeEventSorter sorter;

  for (int64_t low = 0; low < stop; low += size)
  {
    int64_t high = min(low + size, stop);
    int64_t phi = reference.phi[low];
    int64_t max_m = input.y;
    Sieve sieve(low, size, b, std::sqrt(low));
    sieve.pre_sieve(primes, b - 1, low, high);
    sieve.init_counter(low, high);

    T actual = D_hyperbola(T(input.xp), p, b, input.y, low, high, phi, mertens_y,
                           primes, pi, factor_table, sieve, events, sorter, max_m);
    int64_t wanted = expected[high] - expected[low];
    if (actual != T(wanted) || max_m != xpy)
    {
      std::cerr << "Hyperbola segment differs: p=" << p << ", low=" << low
                << ", high=" << high << ", integer bytes=" << sizeof(T)
                << ", prime bytes=" << sizeof(Prime) << ", factor bytes="
                << sizeof(Factor) << '\n';
      std::exit(1);
    }
  }
}

/// AC's C1 formula computes the hyperbola terms at
/// positions < p^2 in each segment [low, high[.
template <typename T, typename XP, typename Prime>
void check_c1_segments(const Input& input, int64_t size,
                       const Vector<int64_t>& easy, int64_t mertens_y,
                       const Vector<Prime>& primes, const PiTable& pi)
{
  int64_t p = input.prime;
  int64_t b = pi[p];
  int64_t stop = easy.size() - 1;
  T x = T(input.xp) * p;
  SegmentedPiTable segmentedPi;

  for (int64_t low = 0; low < stop; low += size)
  {
    int64_t high = min(low + size, stop);
    segmentedPi.init(low, high, stop);
    T xlow = x / max(low, 1);
    T xhigh = x / high;

    T actual = C1_hyperbola(xlow, xhigh, XP(input.xp), input.y, b, mertens_y,
                            primes, pi, segmentedPi);
    int64_t wanted = easy[high] - easy[low];
    if (actual != T(wanted))
    {
      std::cerr << "C1 hyperbola segment differs: p=" << p << ", low=" << low
                << ", high=" << high << ", integer bytes=" << sizeof(T)
                << ", xp bytes=" << sizeof(XP) << ", prime bytes="
                << sizeof(Prime) << '\n';
      std::exit(1);
    }
  }
}

void check(const Input& input)
{
  int64_t p = input.prime;
  int64_t square = p * p;
  int64_t xpy = input.xp / input.y;
  int64_t sqrt_xp = isqrt(input.xp);
  int64_t xy = input.xp * p / input.y;

  // D_hyperbola() tests the prime itself, whereas AC computes
  // the C1 hyperbola terms for p > (x/y)^(1/3).
  check(sqrt_xp < input.y && input.y < square * p &&
        square <= input.y &&
        input.easy_leaves == (xpy < square) &&
        input.easy_leaves == (p > iroot<3>(xy)),
        "The test must use the hyperbola method");

  // All hyperbola terms have positions < y
  int64_t stop = input.y;
  Reference reference(stop, p);
  Vector<int64_t> expected(stop + 1);
  for (int64_t i = 0; i <= stop; i++)
    expected[i] = 0;

  // Accumulate independent dense events at their exact query positions.
  // The hyperbola terms below p^2 are computed by AC's C1 formula.
  Vector<int64_t> easy(stop + 1);
  for (int64_t i = 0; i <= stop; i++)
    easy[i] = 0;
  auto add = [&](int64_t position, int64_t value) {
    if (position < square)
      easy[position + 1] += value;
    else
      expected[position + 1] += value;
  };

  add(sqrt_xp, reference.mertens[sqrt_xp] * reference.phi[sqrt_xp]);
  add(xpy, -reference.mertens[input.y] * reference.phi[xpy]);
  for (int64_t n = xpy + 1; n <= sqrt_xp; n++)
    if (reference.lpf[n] >= p)
    {
      int64_t c = reference.lpf[n] > p ? reference.mu[n] : 0;
      int64_t t = input.xp / n;
      add(t, -(reference.mertens[t] + c * reference.phi[t]));
    }

  // The hyperbola terms replace the leaves xpy < m <= y
  int64_t direct = 0;
  for (int64_t m = xpy + 1; m <= input.y; m++)
    if (reference.lpf[m] > p)
      direct -= reference.mu[m] * reference.phi[input.xp / m];
  for (int64_t i = 1; i <= stop; i++)
  {
    expected[i] += expected[i - 1];
    easy[i] += easy[i - 1];
  }
  check(expected.back() + easy.back() == direct, "Hyperbola sum differs from original Moebius leaves");

  PiTable pi(input.y, 1);
  auto primes32 = pi.get_primes<uint32_t>(input.y, 1);
  int64_t mertens_y = reference.mertens[input.y];
  FactorTable<uint16_t> factor16(input.y, pi, primes32, 1);
  Vector<int64_t> mertens = generate_mertens_y(input.y, 8, primes32, pi);
  check(mertens[pi[p]] == mertens_y, "generate_mertens_y() differs");

  #if defined(HAVE_INT128_T)
    Vector<int64_t> primes64(primes32.size());
    for (std::size_t i = 0; i < primes32.size(); i++)
      primes64[i] = primes32[i];
    FactorTable<uint32_t> factor32(input.y, pi, primes64, 1);
  #endif

  for (int64_t size : { 240, 1680, 2640 })
  {
    check_segments<uint64_t>(input, size, reference, expected, primes32, pi, factor16.data());
    #if defined(HAVE_INT128_T)
      check_segments<uint128_t>(input, size, reference, expected, primes32, pi, factor16.data());
      check_segments<uint128_t>(input, size, reference, expected, primes64, pi, factor16.data());
      check_segments<uint128_t>(input, size, reference, expected, primes64, pi, factor32.data());
    #endif
  }

  if (input.easy_leaves)
  {
    for (int64_t size : { 128, 1024 })
    {
      check_c1_segments<uint64_t, uint64_t>(input, size, easy, mertens_y, primes32, pi);
      #if defined(HAVE_INT128_T)
        check_c1_segments<uint128_t, uint64_t>(input, size, easy, mertens_y, primes32, pi);
        check_c1_segments<uint128_t, uint128_t>(input, size, easy, mertens_y, primes64, pi);
      #endif
    }
  }
}

/// AC computes C1_hyperbola() for all primes
/// (x/y)^(1/3) < p <= sqrt(y), hence these primes must use
/// the hyperbola method and have easy leaves.
void check_easy_primes()
{
  for (int64_t x = 1; x <= 30000; x++)
  {
    for (int64_t y = 1; y * y <= x; y++)
    {
      for (int64_t p = iroot<3>(x / y) + 1; p * p <= y; p++)
      {
        int64_t xp = x / p;
        check(isqrt(xp) < y && p * p > y / p && xp / y < p * p,
              "C1 prime without hyperbola terms below p^2");
      }
    }
  }
}

int main()
{
  check_easy_primes();
  for (const Input& input : inputs)
    check(input);
  std::cout << "All hyperbola segment tests passed successfully!" << std::endl;
}
