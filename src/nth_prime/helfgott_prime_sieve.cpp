///
/// @file  helfgott_prime_sieve.cpp
/// @brief Find the nth prime by sieving forward or backward from an
///        approximation with known prime count. Each thread owns a
///        bit array. Threads working on the same segment split the
///        divisors and combine their arrays using AND.
///
///        In practice the distance from the approximation to the nth
///        prime x is often about x^(1/2) / log(x). Even for such
///        short intervals, a conventional segmented sieve of
///        Eratosthenes uses O(x^(1/2)) memory. Helfgott's improved
///        sieve of Eratosthenes processes large divisors in blocks
///        and uses only O(x^(1/3) * (log x)^(2/3)) bits per thread.
///
///        H. A. Helfgott, "An improved sieve of Eratosthenes",
///        Algorithms 1, 3 and 4, https://arxiv.org/pdf/1712.09130
///
/// Copyright (C) 2025 - 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include "helfgott_prime_sieve.hpp"

#include <primecount.hpp>
#include <primecount-internal.hpp>
#include <primesieve.hpp>
#include <BitSieve240.hpp>
#include <ctz.hpp>
#include <imath.hpp>
#include <int128_t.hpp>
#include <macros.hpp>
#include <min.hpp>
#include <popcnt.hpp>
#include <print.hpp>
#include <RelaxedAtomic.hpp>
#include <threadpool/parallel.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {

using namespace primecount;

/// Limit the number of threads and chunks for short divisor ranges
/// to keep scheduling overhead low.
constexpr uint64_t min_chunk_dist = 1000000;

struct Segment
{
  maxuint_t low;
  uint64_t first;
  uint64_t width;
  uint64_t delta;
  uint64_t limit;
  uint64_t sqrt_high;
  int threads;
  RelaxedAtomic<uint64_t> small{0};
  RelaxedAtomic<uint64_t> large{0};

  void init(maxuint_t start,
            maxuint_t stop,
            int num_threads)
  {
    // Include the padding of the first 240-integer word
    first = uint64_t(start % 240);
    low = start - first;
    width = uint64_t(stop - low);
    threads = num_threads;
    sqrt_high = (uint64_t) isqrt(stop);

    // Even for a very short interval use delta >= 8 cbrt(n)
    // to ensure R >= 1 and n / m0 < 2^64 for n <= 10^31.
    maxuint_t n = low + width / 2;
    uint64_t min_delta = (uint64_t) std::ceil(8 * std::cbrt((double) n));
    delta = max((width + 1) / 2, min_delta);
    limit = min(sqrt_high, 16 * delta);
  }
};

struct Approximation
{
  uint64_t q;
  uint64_t inverse;
};

/// Algorithm 4. The last two continued fraction denominators
/// give the inverse of the numerator modulo q up to sign.
///
Approximation dioph_appr(uint64_t num,
                         uint64_t den,
                         uint64_t Q)
{
  uint64_t q = 1;
  uint64_t prev = 0;
  bool negative = true;

  while (num)
  {
    uint64_t next = (den / num) * q + prev;
    if (next > Q)
      break;

    uint64_t rem = den % num;
    den = num;
    num = rem;
    prev = q;
    q = next;
    negative = !negative;
  }

  return { q, negative ? q - prev : prev };
}

class HelfgottPrimeSieve : public BitSieve240
{
public:
  void sieve(Segment& segment)
  {
    low_ = segment.low;
    width_ = segment.width;
    sieve_.resize(width_ / 240 + 1);

    std::fill(sieve_.begin(), sieve_.end(), ~0ull);
    sieve_.front() &= unset_smaller_[segment.first];
    sieve_.back() &= unset_larger_[width_ % 240];

    uint64_t limit = segment.limit;
    uint64_t last = segment.sqrt_high;

    if (segment.threads == 1)
    {
      sieve_small(7, limit);
      if (limit < last)
        sieve_large(limit + 1, last, segment.delta);
      return;
    }

    uint64_t chunks = 16 * segment.threads;
    uint64_t dist = max(ceil_div(limit, chunks), min_chunk_dist);

    for (uint64_t i = segment.small++; i * dist < limit; i = segment.small++)
    {
      uint64_t start = max(i * dist + 1, 7);
      uint64_t stop = min((i + 1) * dist, limit);
      sieve_small(start, stop);
    }

    if (limit == last)
      return;

    chunks = min(chunks, ceil_div(last - limit, min_chunk_dist));

    // The block length 2R + 1 grows proportionally to m.
    // Geometric ranges contain roughly equal numbers of blocks.
    auto boundary = [=](uint64_t i)
    {
      if (i == 0)
        return limit;
      if (i == chunks)
        return last;

      double base = double(last) / limit;
      double exp = double(i) / chunks;
      return uint64_t(limit * std::pow(base, exp));
    };

    for (uint64_t i = segment.large++; i < chunks; i = segment.large++)
      sieve_large(boundary(i) + 1, boundary(i + 1), segment.delta);
  }

  void merge(const HelfgottPrimeSieve& other)
  {
    ASSERT(sieve_.size() == other.sieve_.size());

    for (std::size_t i = 0; i < sieve_.size(); i++)
      sieve_[i] &= other.sieve_[i];
  }

  uint64_t count_primes() const
  {
    uint64_t count = 0;

    for (uint64_t bits : sieve_)
      count += popcnt64(bits);

    return count;
  }

  maxuint_t find_nth_prime(uint64_t n) const
  {
    ASSERT(n > 0);

    for (std::size_t i = 0; i < sieve_.size(); i++)
    {
      uint64_t bits = sieve_[i];
      uint64_t count = popcnt64(bits);

      if_likely(count < n)
        n -= count;
      else
      {
        while (--n)
          bits &= bits - 1;

        return low_ + i * 240 + bit_values_[ctz64(bits)];
      }
    }

    throw primecount_error("Failed to find nth prime!");
  }

private:
  maxuint_t low_ = 0;
  uint64_t width_ = 0;
  Vector<uint64_t> sieve_;

  void sieve_small(uint64_t start, uint64_t stop)
  {
    if (start > stop)
      return;

    // Use fast 64-bit division whenever possible
    if (low_ + width_ <= pstd::numeric_limits<uint64_t>::max())
      cross_off(uint64_t(low_), start, stop);
    else
      cross_off(low_, start, stop);
  }

  template <typename T>
  void cross_off(T low,
                 uint64_t start,
                 uint64_t stop)
  {
    primesieve::iterator iter(start, stop);
    uint64_t prime;

    while ((prime = iter.next_prime()) <= stop)
    {
      // Offset of the first odd multiple >= max(low, prime^2)
      T square = T(prime) * prime;
      uint64_t i = (square >= low)
          ? uint64_t(square - low)
          : prime - 1 - uint64_t((low - 1) % prime);

      if (i % 2 == 0)
        i += prime;

      for (; i <= width_; i += 2 * prime)
        sieve_[i / 240] &= unset_bit_[i % 240];
    }
  }

  /// Algorithm 1. Each block covers [M, M + 2R]. Truncate the
  /// last block at the worker's upper bound, keeping m0 and R.
  ///
  void sieve_large(uint64_t M,
                   uint64_t last,
                   uint64_t delta)
  {
    uint64_t center = width_ / 2;
    maxuint_t n = low_ + center;

    // Round up sqrt(n / delta) before doubling to avoid overflow
    // in 4 * n and ensure R <= M sqrt(delta / (4n)).
    uint64_t scale = 2 * ((uint64_t) isqrt(n / delta) + 1);
    constexpr uint64_t unit = 1ull << 32;

    while (M <= last)
    {
      uint64_t R = M / scale;
      uint64_t m0 = M + R;
      uint64_t end = min(2 * R, last - M);

      // delta < 2^40 and high <= 2*n+1 imply R < 2^20
      ASSERT(R >= 1 && R < (1 << 20));

      #if defined(HAVE_INT128_T)
        ASSERT(n / m0 <= pstd::numeric_limits<uint64_t>::max());
      #else
        // B and C must fit in 32 bits for the fixed-point products
        ASSERT(m0 < unit);
      #endif

      // Write n = (A*m0 + B)*m0 + C. For m = m0 + r,
      // n/m = (A*m0+B) - A*r + (C-B*r)/m0 + E,
      // E = n*r^2/(m*m0^2) - C*r/m0^2.
      // Hence |E| <= (delta/4 + R)/M. Using B/m0 as the slope
      // keeps the entire continued fraction in 64-bit arithmetic.
      uint64_t t = (uint64_t) (n / m0);
      uint64_t C = (uint64_t) (n % m0);
      uint64_t A = t / m0;
      uint64_t B = t % m0;
      auto approx = dioph_appr(B, m0, 2 * R);
      uint64_t q = approx.q;
      uint64_t inverse = approx.inverse;

      // A short requested interval can be much narrower than the
      // one used to choose R. Use its actual radius in the hit bound.
      // The first factor is < 2^43 and q <= 2R < 2^21.
      uint64_t k = ((4 * (center + 1) + delta + 4 * R) * q) / (4 * M);
      uint64_t classes = 2 * k + 3;
      uint64_t r0 = 0;

      if (classes >= q)
      {
        // Every residue occurs, visit each m only once
        classes = 1;
        q = 1;
        inverse = 0;
      }
      else
      {
        // c - a*r = -j (mod q), -k-1 <= j <= k+1.
        // Shift r by R so that the loop starts at M.
        uint64_t c = (uint64_t) ((maxuint_t(C) * q + m0 / 2) / m0);
        r0 = (R + inverse * (c + q - k - 1)) % q;
      }

      // A wheel of size 2 (section 3.1). For odd q, keep the odd
      // member of each pair modulo 2q. For even q, the inverse is
      // odd and every other congruence class consists of even m.
      if (q & 1)
      {
        r0 += ((M + r0 + 1) & 1) * q;
        inverse += (inverse & 1) * q;
        q *= 2;
      }
      else
      {
        if ((M + r0) % 2 == 0)
        {
          r0 += inverse;
          if (r0 >= q)
            r0 -= q;
          classes--;
        }
        classes = (classes + 1) / 2;
        inverse *= 2;
        if (inverse >= q)
          inverse -= q;
      }

      // For an actual hit, (C-B*r)/m0 is within (center+1+delta/4+R)/M
      // of an integer h. Since M > 16*delta this is < 1/4, so we can
      // recover h by rounding even after truncating both
      // fractions to 32 bits (error <= (R+1)/2^32). Bias by R to
      // round negative values too. False alarms need no special case.
      uint64_t slope = (uint64_t) (maxuint_t(B) * unit / m0);
      uint64_t origin = (uint64_t) (maxuint_t(C) * unit / m0);
      origin += R * unit + unit / 2;

      for (uint64_t j = 0; j < classes; j++)
      {
        for (uint64_t d = r0; d <= end; d += q)
        {
          uint64_t r = d - R;
          ASSERT((M + d) % 2 == 1);
          uint64_t h = ((origin - slope * r) >> 32) - R;

          // (t - A*r + h) * (m0+r) - low_, modulo 2^64.
          // The quotient error is < 1 and m <= 10^16, so a
          // negative offset wraps well above the interval width.
          uint64_t i = center - C + (B - A * r) * r + h * (M + d);
          ASSERT(i > width_ || (low_ + i) % (M + d) == 0);

          if (i <= width_)
            sieve_[i / 240] &= unset_bit_[i % 240];
        }

        r0 += inverse;
        if (r0 >= q)
          r0 -= q;
      }

      M += 2 * R + 1;
    }
  }
};

/// Find the nth prime using Helfgott's improved sieve of
/// Eratosthenes. Like the ordinary sieve, it crosses off
/// multiples of small primes. It processes large divisors in
/// blocks to save memory, making it well suited to sieving
/// the short interval between our approximation and the nth prime.
///
template <typename T>
T helfgott_prime_sieve(T n,
                       T nth_prime_approx,
                       T count_approx,
                       int threads)
{
  // The bit sieve excludes 2, 3 and 5
  if_unlikely(n < 4)
    throw primecount_error("helfgott_prime_sieve(): n must be >= 4");
  if_unlikely(nth_prime_approx < 6)
    throw primecount_error("helfgott_prime_sieve(): nth_prime_approx must be >= 6");

  // Include the approximation when sieving backward. If
  // pi(approx) == n, we need the last prime <= approx.
  bool sieve_forward = count_approx < n;
  uint64_t rank = sieve_forward ? uint64_t(n - count_approx)
                                : uint64_t(count_approx - n + 1);
  maxuint_t start = (maxuint_t) nth_prime_approx + sieve_forward;
  double x = (double) start;
  double logx = std::log(x);
  double log10_rank = std::log10(max(rank, 10));
  uint64_t dist_approx = (uint64_t) std::ceil(rank * (logx + 1));
  dist_approx += uint64_t(logx * logx * log10_rank);

  // Balance the segments and round their length to whole words
  // so each worker can reuse its allocation in the next batch.
  uint64_t delta = (uint64_t) std::ceil(std::cbrt(x * logx * logx));
  uint64_t max_size = max(2 * delta + 1, 240);
  uint64_t segments = ceil_div(dist_approx, max_size);
  uint64_t segment_size = ceil_div(dist_approx, segments * 240) * 240;
  threads = ideal_num_threads((int64_t) isqrt(start), threads, min_chunk_dist);
  Vector<HelfgottPrimeSieve> sieves(threads);
  double time = 0;

  if (is_print())
  {
    print("");
    print("=== helfgott_prime_sieve ===");
    print_helfgott_prime_sieve(rank, sieve_forward, dist_approx,
                               segment_size, segments, threads);
    time = get_time();
  }

  while (start >= 7)
  {
    int batch_segments = min(segments, threads);

    if (!sieve_forward)
      batch_segments = min(ceil_div(start - 6, segment_size), batch_segments);

    auto batch = std::make_unique<Segment[]>(batch_segments);

    for (int i = 0; i < batch_segments; i++)
    {
      int threads_per_batch = threads / batch_segments;
      threads_per_batch += (i < threads % batch_segments);

      if (sieve_forward)
      {
        maxuint_t high = start + segment_size - 1;
        batch[i].init(start, high, threads_per_batch);
        start = high + 1;
      }
      else
      {
        maxuint_t low = start - min(start - 7, segment_size - 1);
        batch[i].init(low, start, threads_per_batch);
        start = low - 1;
      }
    }

    // Assign threads round-robin. The first worker of each group
    // owns the result of its segment, in search order.
    parallel_for(threads, [&, batch_segments](int thread_id)
    {
      int i = thread_id % batch_segments;
      sieves[thread_id].sieve(batch[i]);
    });

    for (int i = 0; i < batch_segments; i++)
    {
      for (int j = i + batch_segments; j < threads; j += batch_segments)
        sieves[i].merge(sieves[j]);

      uint64_t count = sieves[i].count_primes();

      if (rank <= count)
      {
        if (!sieve_forward)
          rank = count - rank + 1;

        T prime = (T) sieves[i].find_nth_prime(rank);
        if (is_print())
          print_seconds(get_time() - time);

        return prime;
      }

      rank -= count;
    }

    // If the estimate was too short, keep searching one
    // segment at a time with all available threads.
    segments -= batch_segments;
    if (segments == 0)
      segments = 1;
  }

  throw primecount_error("Failed to find nth prime!");
}

} // namespace

namespace primecount {

int64_t helfgott_prime_sieve(int64_t n,
                             int64_t nth_prime_approx,
                             int64_t count_approx,
                             int threads)
{
  return ::helfgott_prime_sieve(n, nth_prime_approx, count_approx, threads);
}

#if defined(HAVE_INT128_T)

int128_t helfgott_prime_sieve(int128_t n,
                              int128_t nth_prime_approx,
                              int128_t count_approx,
                              int threads)
{
  return ::helfgott_prime_sieve(n, nth_prime_approx, count_approx, threads);
}

#endif

} // namespace
