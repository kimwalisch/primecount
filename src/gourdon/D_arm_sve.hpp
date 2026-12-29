///
/// @file  D_arm_sve.hpp
/// @brief ARM SVE implementation of the D formula (hard special
///        leaves) in Xavier Gourdon's prime counting algorithm. This
///        algorithm is identical to D_thread_default() in D_default.hpp
///        except that this algorithm has been partially vectorized
///        using ARM SVE.
///
///        For performance it is important that small ARM SVE helper
///        functions are inlined by the compiler. We achieve this
///        by annotating small ARM SVE helper functions using the
///        ALWAYS_INLINE macro and PRIMECOUNT_TARGET_ATTRIBUTE with
///        the same CPU instruction sets as PRIMECOUNT_TARGET_ENTRY.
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
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves-SIMD-Filtering.pdf
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef D_ARM_SVE_HPP
#define D_ARM_SVE_HPP

#include "DHyperbola.hpp"
#include "SemiprimeEventSorter.hpp"

#include <primecount-internal.hpp>
#include <BaseFactorTable.hpp>
#include <fast_div.hpp>
#include <imath.hpp>
#include <LoadBalancerS2.hpp>
#include <macros.hpp>
#include <min.hpp>
#include <phi_vector.hpp>
#include <PiTable.hpp>
#include <sieve/Sieve.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <arm_sve.h>

namespace {

using namespace primecount;

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE svuint32_t load_factor_u32_arm_sve(svbool_t pg,
                                                 const uint16_t* factor_table)
{
  return svrev_u32(svld1uh_u32(pg, factor_table));
}

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE svuint32_t load_factor_u32_arm_sve(svbool_t pg,
                                                 const uint32_t* factor_table)
{
  return svrev_u32(svld1_u32(pg, factor_table));
}

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE svuint64_t load_factor_u64_arm_sve(svbool_t pg,
                                                 const uint16_t* factor_table)
{
  return svrev_u64(svld1uh_u64(pg, factor_table));
}

#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE svuint64_t load_factor_u64_arm_sve(svbool_t pg,
                                                 const uint32_t* factor_table)
{
  return svrev_u64(svld1uw_u64(pg, factor_table));
}

template <typename XP, typename Index, std::size_t N, std::size_t M>
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
ALWAYS_INLINE void batch_div_arm_sve(XP xp,
                                     const Array<Index, N>& indexes,
                                     Array<int64_t, M>& xpm_low,
                                     uint64_t m_count,
                                     uint64_t low)
{
  uint64_t i = 0;
  uint64_t lanes = svcntd();

  NO_UNROLL_LOOP
  for (; i < m_count; i += lanes)
  {
    svbool_t pg = svwhilelt_b64(i, m_count);
    svuint64_t m = BaseFactorTable::to_number_arm_sve(pg, &indexes[i]);
    svuint64_t q = sve_div64(pg, xp, m);
    svuint64_t q_low = svsub_n_u64_x(pg, q, low);
    svst1_s64(pg, &xpm_low[i], svreinterpret_s64_u64(q_low));
  }
}

/// Compute the contribution of the next m_count special leaves
/// that are composed of a prime and a square free number.
///
template <typename T, typename Index, typename FactorTable>
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
NOINLINE T D_pm_arm_sve(T xp,
                        int64_t low,
                        int64_t phi_b,
                        std::size_t m_count,
                        CountState& count_state,
                        const Array<Index, 128>& m_indexes,
                        Array<int64_t, 128>& xpm_low,
                        const FactorTable& factor,
                        Sieve& sieve)
{
  // Batch calculate (xp/m - low) to improve CPU pipelining
  if (xp <= UINT64_MAX)
    batch_div_arm_sve(uint64_t(xp), m_indexes, xpm_low, m_count, low);
  else
    batch_div_arm_sve(xp, m_indexes, xpm_low, m_count, low);

  T sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (std::size_t i = 0; i < m_count; i++)
    {
      int64_t count = sieve.count_block_arm_sve(xpm_low[i]);
      int64_t phi_xpm = phi_b + count;
      sum -= factor.mu(m_indexes[i]) * phi_xpm;
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (std::size_t i = 0; i < m_count; i++)
    {
      int64_t count = sieve.count_prefix_arm_sve(xpm_low[i]);
      int64_t phi_xpm = phi_b + count;
      sum -= factor.mu(m_indexes[i]) * phi_xpm;
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (std::size_t i = 0; i < m_count; i++)
    {
      int64_t count = sieve.count_scan_arm_sve(xpm_low[i], state);
      int64_t phi_xpm = phi_b + count;
      sum -= factor.mu(m_indexes[i]) * phi_xpm;
    }
  }
  else
  {
    for (std::size_t i = 0; i < m_count; i++)
    {
      int64_t count = sieve.count_counter_arm_sve(xpm_low[i], state);
      int64_t phi_xpm = phi_b + count;
      sum -= factor.mu(m_indexes[i]) * phi_xpm;
    }
  }

  count_state = state;
  return sum;
}

/// Compute the contribution of the special leaves
/// that are composed of 2 primes.
///
template <typename T, typename Primes>
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
#endif
NOINLINE T D_pq_arm_sve(T xp,
                        int64_t low,
                        int64_t phi_b,
                        int64_t l,
                        int64_t min_m,
                        const CountState& count_state,
                        const Primes& primes,
                        Sieve& sieve)
{
  T sum = 0;
  CountState state = count_state;

  if (state.method == IS_COUNT_BLOCK)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_block_arm_sve(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_PREFIX)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_prefix_arm_sve(xpq - low);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else if (state.method == IS_COUNT_SCAN)
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_scan_arm_sve(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }
  else
  {
    for (; primes[l] > min_m; l--)
    {
      int64_t xpq = fast_div64(xp, primes[l]);
      int64_t count = sieve.count_counter_arm_sve(xpq - low, state);
      int64_t phi_xpq = phi_b + count;
      sum += phi_xpq;
    }
  }

  return sum;
}

template <typename T, typename Primes, typename FactorTable>
#if defined(ENABLE_MULTIARCH_ARM_SVE)
  PRIMECOUNT_TARGET_ENTRY("+sve")
#endif
T D_thread_arm_sve(T x,
                   int64_t y,
                   int64_t xy,
                   int64_t k,
                   int64_t x14,
                   const Primes& primes,
                   const PiTable& pi,
                   const FactorTable& factor,
                   const Vector<int64_t>& mertens_y,
                   ThreadData& thread)
{
  T sum = 0;

  int64_t low = thread.low;
  int64_t low1 = max(low, 1);
  int64_t segments = thread.segments;
  int64_t segment_size = thread.segment_size;
  int64_t pi_sqrty = pi[isqrt(y)];
  int64_t limit = min(low + segment_size * segments, xy);
  int64_t max_b = pi[min3(isqrt(x / low1), isqrt(limit), x14)];
  int64_t min_b = pi[min(xy / limit, x14)];
  min_b = max(k, min_b) + 1;

  if (min_b > max_b)
    return 0;

  Vector<int64_t> phi = phi_vector(low, max_b, primes, pi);
  double leaf_dist = Sieve::get_leaf_dist(x, low, primes[max_b], segment_size);
  Sieve sieve(low, segment_size, max_b, leaf_dist);
  Vector<SemiprimeEvent> events;
  SemiprimeEventSorter sorter;
  thread.init_time = get_time();

  INDETERMINATE Array<uint32_t, 128> m_indexes32;
  INDETERMINATE Array< int64_t, 128> m_indexes64;
  INDETERMINATE Array< int64_t, 128> xpm_low;
  const auto* factor_table = factor.data();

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
      int64_t divisor = max(low1, prime * prime);
      int64_t min_m = min(fast_div(xp, high), y);
      int64_t max_m = min(fast_div(xp, divisor), y);

      if (prime >= max_m)
        goto next_segment;

      // A composite m with all prime factors > prime exceeds
      // prime^2 and all hyperbola terms have positions < y.
      // Hence the remaining leaves are composed of 2 primes.
      if (max_m <= prime * prime && low >= y)
        break;

      if (low < y)
        sum += D_hyperbola(xp, prime, b, y, low, high, phi[b],
                           mertens_y[b], primes, pi, factor_table,
                           sieve, events, sorter, max_m);

      int64_t max_stop = min(fast_div(xp, min_m + 1), high - 1) - low;
      min_m = FactorTable::to_index(min_m);
      max_m = FactorTable::to_index(max_m);
      int64_t leaves = (max_m - min_m) / 2;
      auto count_state = sieve.init_count_method(leaves, max_stop);

      int64_t encoded_prime = FactorTable::encode(b);
      int64_t m = max_m;
      std::size_t m_count = 0;

      // ARM SVE 32-bit
      if (max_m <= UINT32_MAX ||
          sizeof(T) <= sizeof(uint64_t))
      {
        int64_t lanes32 = svcntw();
        ASSERT(svcntw() <= m_indexes32.size());
        std::size_t max_m_count = m_indexes32.size() - lanes32;
        svbool_t all32 = svptrue_b32();
        svuint32_t m_offsets32 = svindex_u32(0, 1);

        for (; m >= min_m + lanes32; m -= lanes32)
        {
          // Filter out square free m values using ARM SVE
          // that satisfy: factor_table[m] > encoded_prime
          svuint32_t m_vec = svsub_u32_x(all32, svdup_n_u32(uint32_t(m)), m_offsets32);
          svuint32_t factor_vec = load_factor_u32_arm_sve(all32, &factor_table[m + 1 - lanes32]);
          svbool_t mask = svcmpgt_n_u32(all32, factor_vec, uint32_t(encoded_prime));
          int64_t matches = svcntp_b32(all32, mask);
          svuint32_t compact = svcompact_u32(mask, m_vec);
          svst1_u32(all32, &m_indexes32[m_count], compact);
          m_count += matches;

          if (m_count > max_m_count)
          {
            // Process the next few special leaves that are
            // composed of a prime and a square free number:
            // low <= x / (primes[b] * m) < high
            sum += D_pm_arm_sve(xp, low, phi[b], m_count, count_state, m_indexes32, xpm_low, factor, sieve);
            m_count = 0;
          }
        }

        // Filter out last few square free m values
        if (m > min_m)
        {
          int64_t lane_count = m - min_m;
          svbool_t load_pg = svwhilelt_b32(int64_t(0), lane_count);
          svbool_t store_pg = svrev_b32(load_pg);
          uint32_t base = uint32_t(m + lanes32 - lane_count);
          svuint32_t m_vec = svsub_u32_x(all32, svdup_n_u32(base), m_offsets32);
          svuint32_t factor_vec = load_factor_u32_arm_sve(load_pg, &factor_table[m + 1 - lane_count]);
          svbool_t mask = svcmpgt_n_u32(store_pg, factor_vec, uint32_t(encoded_prime));
          int64_t matches = svcntp_b32(store_pg, mask);
          svuint32_t compact = svcompact_u32(mask, m_vec);
          svbool_t compact_pg = svwhilelt_b32(int64_t(0), matches);
          svst1_u32(compact_pg, &m_indexes32[m_count], compact);
          m_count += matches;
        }

        // Process the last few m values
        sum += D_pm_arm_sve(xp, low, phi[b], m_count, count_state, m_indexes32, xpm_low, factor, sieve);
      }
      else // ARM SVE 64-bit
      {
        int64_t lanes64 = svcntd();
        ASSERT(svcntd() <= m_indexes64.size());
        std::size_t max_m_count = m_indexes64.size() - lanes64;
        svbool_t all64 = svptrue_b64();
        svuint64_t m_offsets64 = svindex_u64(0, 1);

        for (; m >= min_m + lanes64; m -= lanes64)
        {
          // Filter out square free m values using ARM SVE
          // that satisfy: factor_table[m] > encoded_prime
          svuint64_t m_vec = svsub_u64_x(all64, svdup_n_u64(uint64_t(m)), m_offsets64);
          svuint64_t factor_vec = load_factor_u64_arm_sve(all64, &factor_table[m + 1 - lanes64]);
          svbool_t mask = svcmpgt_n_u64(all64, factor_vec, uint64_t(encoded_prime));
          int64_t matches = svcntp_b64(all64, mask);
          svint64_t compact = svreinterpret_s64_u64(svcompact_u64(mask, m_vec));
          svst1_s64(all64, &m_indexes64[m_count], compact);
          m_count += matches;

          if (m_count > max_m_count)
          {
            // Process the next few special leaves that are
            // composed of a prime and a square free number:
            // low <= x / (primes[b] * m) < high
            sum += D_pm_arm_sve(xp, low, phi[b], m_count, count_state, m_indexes64, xpm_low, factor, sieve);
            m_count = 0;
          }
        }

        // Filter out last few square free m values
        if (m > min_m)
        {
          int64_t lane_count = m - min_m;
          svbool_t load_pg = svwhilelt_b64(int64_t(0), lane_count);
          svbool_t store_pg = svrev_b64(load_pg);
          uint64_t base = uint64_t(m + lanes64 - lane_count);
          svuint64_t m_vec = svsub_u64_x(all64, svdup_n_u64(base), m_offsets64);
          svuint64_t factor_vec = load_factor_u64_arm_sve(load_pg, &factor_table[m + 1 - lane_count]);
          svbool_t mask = svcmpgt_n_u64(store_pg, factor_vec, uint64_t(encoded_prime));
          int64_t matches = svcntp_b64(store_pg, mask);
          svint64_t compact = svreinterpret_s64_u64(svcompact_u64(mask, m_vec));
          svbool_t compact_pg = svwhilelt_b64(int64_t(0), matches);
          svst1_s64(compact_pg, &m_indexes64[m_count], compact);
          m_count += matches;
        }

        // Process the last few m values
        sum += D_pm_arm_sve(xp, low, phi[b], m_count, count_state, m_indexes64, xpm_low, factor, sieve);
      }

      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    // For the remaining b <= pi_x14
    // Find all special leaves in the current segment
    // that are composed of 2 primes:
    // low <= x / (primes[b] * primes[l]) < high
    for (; b <= max_b; b++)
    {
      int64_t prime = primes[b];
      T xp = x / prime;
      int64_t divisor = max(low1, prime * prime);
      int64_t xp_high = min(fast_div(xp, high), y);
      int64_t min_m = max(xp_high, prime);
      int64_t max_m = min(fast_div(xp, divisor), y);
      int64_t l = pi[max_m];

      if (prime >= primes[l])
        goto next_segment;

      int64_t max_stop = min(fast_div(xp, min_m + 1), high - 1) - low;
      int64_t leaves = l - pi[min_m];
      auto count_state = sieve.init_count_method(leaves, max_stop);

      sum += D_pq_arm_sve(xp, low, phi[b], l, min_m, count_state, primes, sieve);
      phi[b] += sieve.get_total_count();
      sieve.cross_off_count(prime, b);
    }

    next_segment:;
  }

  return sum;
}

} // namespace

#endif
