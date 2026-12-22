///
/// @file  helfgott_prime_sieve.cpp
/// @brief Find the nth prime by sieving forward or backward from an
///        approximation with known prime count. Threads working on
///        the same segment share one atomic bit array.
///
///        In practice the distance from the approximation to the nth
///        prime x is often about x^(1/2) / log(x). Even for such
///        short intervals, a conventional segmented sieve of
///        Eratosthenes uses O(x^(1/2)) memory. Helfgott's improved
///        sieve of Eratosthenes processes large divisors in blocks
///        and uses only O(x^(1/3) * (log x)^(2/3)) bits per segment.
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
#include <atomic>
#include <cmath>
#include <memory>

namespace {

using namespace primecount;

/// Limit the number of threads and chunks for short divisor ranges
/// to keep scheduling overhead low.
constexpr uint64_t min_chunk_dist = 300000;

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
  /// Split sieving the interval [start, stop] into chunks
  /// that the threads process in parallel.
  /// Returns the number of chunks.
  ///
  uint64_t init(maxuint_t start, maxuint_t stop, int threads)
  {
    low_ = start - start % 240;
    width_ = uint64_t(stop - low_);
    sieve_size_ = width_ / 240 + 1;

    // Even for a very short interval use delta >= cbrt(n) * 8
    // to ensure R >= 1 and n / m0 < 2^64 for n <= 10^31.
    maxuint_t n = low_ + width_ / 2;
    uint64_t min_delta = (uint64_t) std::ceil(std::cbrt(double(n)) * 8);
    delta_ = max((width_ + 1) / 2, min_delta);
    last_ = (uint64_t) isqrt(stop);
    limit_ = min(last_, delta_ * 16);

    // Each word holds 64 candidates, so primes <= sieve_size_
    // have roughly 64 or more hits each. Assign whole words
    // to workers to avoid contention on these frequent updates.
    uint64_t tiny_limit = max(sieve_size_, 6);
    tiny_limit = (threads == 1) ? limit_ : min(tiny_limit, limit_);

    // Split the remaining work by divisor range. Each chunk of
    // small divisors sets up a primesieve::iterator, hence use
    // 4x fewer chunks for small divisors than for large ones.
    uint64_t dist = ceil_div(limit_ - tiny_limit, threads * 4);
    dist = max(min_chunk_dist, dist);
    chunks_ = (threads == 1) ? 1 : threads * 16;
    chunks_ = min(chunks_, ceil_div(last_ - limit_, min_chunk_dist));

    // A prime p has about width / (2p) hits. Hence divide the
    // chunk size by 1 + width / (2 * low) so that all chunks
    // contain roughly the same number of primes plus hits.
    double half = (width_ + 1) / 2.0;
    bounds_.clear();
    bounds_.push_back(tiny_limit);

    while (bounds_.back() < limit_)
    {
      uint64_t low = bounds_.back();
      uint64_t size = uint64_t(dist / (1 + half / low));
      bounds_.push_back(min(low + size, limit_));
    }

    return (bounds_.size() - 1) + chunks_;
  }

  /// Sieve the interval [start, stop]
  void sieve(maxuint_t start, maxuint_t stop, int threads)
  {
    init(start, stop, threads);

    if (sieve_size_ > sieve_capacity_)
    {
      sieve_.reset(new std::atomic<uint64_t>[sieve_size_]);
      sieve_capacity_ = sieve_size_;
    }

    uint64_t tiny_limit = bounds_[0];

    parallel_for(threads, [&, threads, tiny_limit](int thread_id)
    {
      uint64_t begin = sieve_size_ * thread_id / threads;
      uint64_t end = sieve_size_ * (thread_id + 1) / threads;

      for (uint64_t i = begin; i < end; i++)
        sieve_[i].store(~0ull, std::memory_order_relaxed);

      sieve_small<false>(7, tiny_limit, begin * 240, min(end * 240, width_ + 1));
    });

    uint64_t first = uint64_t(start - low_);
    sieve_[0].fetch_and(unset_smaller_[first], std::memory_order_relaxed);
    sieve_[sieve_size_ - 1].fetch_and(unset_larger_[width_ % 240], std::memory_order_relaxed);

    uint64_t delta = delta_;
    uint64_t limit = limit_;
    uint64_t last = last_;
    uint64_t chunks = chunks_;
    uint64_t small_chunks = bounds_.size() - 1;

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

    RelaxedAtomic<uint64_t> small(0);
    RelaxedAtomic<uint64_t> large(0);

    // After all workers finish, sieve the remaining chunks.
    // All workers can now update the same sieve words.
    parallel_for(threads, [&, delta, chunks, small_chunks, boundary]()
    {
      for (uint64_t i = small++; i < small_chunks; i = small++)
        sieve_small<true>(bounds_[i] + 1, bounds_[i + 1], 0, width_ + 1);

      for (uint64_t i = large++; i < chunks; i = large++)
        sieve_large(boundary(i) + 1, boundary(i + 1), delta);
    });
  }

  uint64_t count_primes() const
  {
    uint64_t count = 0;

    for (uint64_t i = 0; i < sieve_size_; i++)
      count += popcnt64(sieve_[i].load(std::memory_order_relaxed));

    return count;
  }

  maxuint_t find_nth_prime(uint64_t n) const
  {
    ASSERT(n > 0);

    for (uint64_t i = 0; i < sieve_size_; i++)
    {
      uint64_t bits = sieve_[i].load(std::memory_order_relaxed);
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
  uint64_t sieve_size_ = 0;
  uint64_t sieve_capacity_ = 0;
  uint64_t delta_ = 0;
  uint64_t limit_ = 0;
  uint64_t last_ = 0;
  uint64_t chunks_ = 0;
  std::unique_ptr<std::atomic<uint64_t>[]> sieve_;
  // Chunk i sieves the primes in ]bounds_[i], bounds_[i + 1]]
  Vector<uint64_t> bounds_;

  // Bits can only be cleared during sieving. A stale load
  // can cause a redundant fetch_and(), but cannot lose a hit.
  // Multiples of 3 and 5 have no bit (bit = 0), skipping their
  // loads avoids 72% of the cache misses in sieve_large().
  void unset_bit(uint64_t i)
  {
    auto& word = sieve_[i / 240];
    uint64_t bit = set_bit_[i % 240];
    if (bit && (word.load(std::memory_order_relaxed) & bit))
      word.fetch_and(~bit, std::memory_order_relaxed);
  }

  /// When shared_words is false, each thread owns a disjoint
  /// range of sieve words and can use separate loads and stores.
  /// When true, threads split the sieving primes and may update
  /// the same word, so they must clear bits using atomic fetch_and().
  ///
  template <bool shared_words>
  void sieve_small(uint64_t start,
                   uint64_t stop,
                   uint64_t begin,
                   uint64_t end)
  {
    if (start > stop || begin >= end)
      return;

    // Use fast 64-bit division whenever possible
    maxuint_t low = low_ + begin;
    if (low_ + width_ <= pstd::numeric_limits<uint64_t>::max())
      cross_off<shared_words>(uint64_t(low), start, stop, begin, end);
    else
      cross_off<shared_words>(low, start, stop, begin, end);
  }

  template <bool shared_words, typename T>
  void cross_off(T low,
                 uint64_t start,
                 uint64_t stop,
                 uint64_t begin,
                 uint64_t end)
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

      for (i += begin; i < end; i += prime * 2)
      {
        if (shared_words)
          unset_bit(i);
        else
        {
          // Each thread owns these words, so a separate load and
          // store is safe. On x86, fetch_and() compiles to a
          // locked read-modify-write that acts as a full memory
          // barrier, which is slow here since every hit needs one.
          // Load and store is 12% - 20% faster on both AMD Zen 2
          // and Intel Arrow Lake. This is the only spot where it
          // helps: in sieve_large() most bits are already cleared
          // and unset_bit() then only needs a load.
          auto& word = sieve_[i / 240];
          uint64_t bits = word.load(std::memory_order_relaxed);
          word.store(bits & unset_bit_[i % 240], std::memory_order_relaxed);
        }
      }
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
    uint64_t scale = ((uint64_t) isqrt(n / delta) + 1) * 2;
    constexpr uint64_t unit = 1ull << 32;

    while (M <= last)
    {
      uint64_t R = M / scale;
      uint64_t m0 = M + R;
      uint64_t end = min(R * 2, last - M);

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
      auto approx = dioph_appr(B, m0, R * 2);
      uint64_t q = approx.q;
      uint64_t inverse = approx.inverse;

      // A short requested interval can be much narrower than the
      // one used to choose R. Use its actual radius in the hit bound.
      // The first factor is < 2^43 and q <= 2R < 2^21.
      uint64_t k = (((center + 1) * 4 + delta + R * 4) * q) / (M * 4);
      uint64_t classes = k * 2 + 3;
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
            unset_bit(i);
        }

        r0 += inverse;
        if (r0 >= q)
          r0 -= q;
      }

      M += R * 2 + 1;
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
  // so each segment can reuse its allocation in the next batch.
  uint64_t delta = (uint64_t) std::ceil(std::cbrt(x * logx * logx));
  uint64_t max_size = max(delta * 2 + 1, 240);
  uint64_t segments = ceil_div(dist_approx, max_size);
  uint64_t segment_size = ceil_div(dist_approx, segments * 240) * 240;

  // Use a single thread for short divisor ranges, otherwise
  // use at most one thread per chunk of the first segment.
  // With 1 thread, init() returns 0 chunks if there are no
  // large divisors.
  if (threads <= 1 || isqrt(start) <= min_chunk_dist)
    threads = 1;
  else
  {
    maxuint_t high = sieve_forward ? start + segment_size - 1 : start;
    uint64_t chunks = HelfgottPrimeSieve().init(high - segment_size + 1, high, threads);
    threads = min(segments * chunks, threads);
  }

  Vector<HelfgottPrimeSieve> sieves(min(segments, threads));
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

    // Give each segment the same number of threads for
    // load balancing. Round up to avoid leaving cores idle.
    // E.g. with 14 cores and 3 segments we use 5 threads
    // per segment, oversubscribing by one thread.
    int threads_per_segment = ceil_div(threads, batch_segments);

    parallel_for(batch_segments, [&, sieve_forward, start, segment_size, threads_per_segment](int i)
    {
      if (sieve_forward)
      {
        maxuint_t low = start + i * segment_size;
        sieves[i].sieve(low, low + segment_size - 1, threads_per_segment);
      }
      else
      {
        maxuint_t high = start - i * segment_size;
        maxuint_t low = high - min(high - 7, segment_size - 1);
        sieves[i].sieve(low, high, threads_per_segment);
      }
    });

    for (int i = 0; i < batch_segments; i++)
    {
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

    uint64_t dist = segment_size * batch_segments;
    if (sieve_forward)
      start += dist;
    else
      start -= min(start - 6, dist);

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
