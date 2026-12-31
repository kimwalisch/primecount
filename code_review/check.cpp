///
/// @file  check.cpp
/// @brief Compare Sieve crossing and segment carry with direct enumeration.
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#include <sieve/Sieve.hpp>
#include <Vector.hpp>

#include <stdint.h>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>

using namespace primecount;

namespace primecount {

void assert_failed(const char* expr, const char* file, unsigned line, const char* func)
{
  std::cerr << file << '(' << line << ") " << func << " failed " << expr << '\n';
  std::abort();
}

} // namespace

namespace {

struct Stats
{
  uint64_t starts = 0;
  uint64_t ends = 0;
  uint64_t calls = 0;
  uint64_t hits = 0;
};

Array<Stats, 3> stats{};
Array<int, 30> bit{};
std::mt19937_64 random64(0x5acca11a55);
uint64_t cases = 0;
uint64_t segments = 0;
uint64_t checks = 0;

uint64_t first_quotient(uint64_t low, uint64_t p)
{
  uint64_t q = low / p + 1;
  while (bit[q % 30] < 0)
    q++;
  return q;
}

void check_prime(Sieve& sieve, uint64_t low, uint64_t size, uint64_t p,
                 uint64_t i, Vector<uint8_t>& bytes, bool counted)
{
  uint64_t dist = sieve.counter_.dist / 30;
  uint64_t high = low + bytes.size() * 30;
  auto& stats_p = stats[counted ? 1 + (p > dist * 4) : 0];
  uint64_t total = sieve.total_count_;
  auto& counter = sieve.counter_.counter;
  Vector<uint32_t> old(counter.size());
  std::copy(counter.begin(), counter.end(), old.begin());

  uint64_t q = first_quotient(low, p);
  int phase = bit[p % 30] * 8 + bit[q % 30];
  stats_p.starts |= 1ull << phase;
  if (i < sieve.primeState_.size())
  {
    ASSERT(sieve.primeState_[i].multiple == (q * p - low) / 30);
    ASSERT(sieve.primeState_[i].wheel_index == phase);
  }

  // The reference visits every multiple, independently of the wheel.
  for (uint64_t m = (low / p + 1) * p; m < high; m += p)
  {
    int b = bit[m % 30];
    if (b >= 0)
    {
      bytes[(m - low) / 30] &= ~(1 << b);
      stats_p.hits++;
    }
  }

  if (counted)
    sieve.cross_off_count(p, i);
  else
    sieve.cross_off(p, i);

  q = first_quotient(high, p);
  phase = bit[p % 30] * 8 + bit[q % 30];
  ASSERT(sieve.primeState_[i].multiple == (q * p - high) / 30);
  ASSERT(sieve.primeState_[i].wheel_index == phase);
  stats_p.ends |= 1ull << phase;
  stats_p.calls++;
  ASSERT(std::memcmp(bytes.data(), sieve.sieve_.data(), bytes.size()) == 0);

  if (!counted)
  {
    ASSERT(total == sieve.total_count_);
    ASSERT(std::equal(old.begin(), old.end(), counter.begin()));
    return;
  }

  ASSERT(!sieve.prev_stop_ && !sieve.count_);
  ASSERT(!sieve.counter_.i && !sieve.counter_.sum && sieve.counter_.stop == dist * 30);
  total = 0;
  for (uint64_t off = 0; off < bytes.size(); off += dist)
  {
    uint64_t count = 0;
    for (uint64_t j = off; j < std::min<uint64_t>(off + dist, bytes.size()); j++)
      count += __builtin_popcount(bytes[j]);
    ASSERT(count == counter[off / dist]);
    total += count;
    ASSERT(sieve.count_counter(std::min(size, (off + dist) * 30) - 1) == total);
    checks++;
  }
  ASSERT(total == sieve.total_count_);
}

template <typename Primes>
void test(uint64_t start, uint64_t segment, uint64_t count, uint64_t tail,
          uint64_t blocks, const Primes& primes, bool counted, bool mix = false)
{
  cases++;
  double root = blocks * 1920 / 5.66;
  Sieve sieve(start, segment, primes.size() + 3, root * root);
  ASSERT(sieve.counter_.dist == blocks * 1920);
  for (uint64_t i = 0; i < count; i++)
  {
    uint64_t low = start + i * segment;
    uint64_t size = (i + 1 == count) ? tail : segment;
    sieve.pre_sieve(3, low);
    sieve.resize_sieve(low, low + size);
    for (uint64_t j = 0; j < i % 3; j++)
      for (auto& word : sieve.sieve_)
        word &= random64();

    Vector<uint8_t> bytes(sieve.sieve_.size() * 8);
    std::memcpy(bytes.data(), sieve.sieve_.data(), bytes.size());
    sieve.init_counter(low, low + size);
    bool dirty = false;
    for (uint64_t j = 0; j < primes.size(); j++)
    {
      bool use_counter = mix ? (i + j) % 3 != 0 : counted;
      if (dirty && use_counter)
        sieve.init_counter(low, low + size);
      check_prime(sieve, low, size, primes[j], j + 4, bytes, use_counter);
      dirty = !use_counter;
    }
    segments++;
  }
}

void append_primes(Vector<uint64_t>& primes, uint64_t low, uint64_t high)
{
  for (uint64_t p = low; p <= high; p++)
  {
    uint64_t j = 2;
    while (j * j <= p && p % j != 0)
      j++;
    if (j * j > p)
      primes.push_back(p);
  }
}

} // namespace

int main()
{
  std::fill(bit.begin(), bit.end(), -1);
  int k = 0;
  for (int i = 1; i < 30; i++)
    if (i % 2 && i % 3 && i % 5)
      bit[i] = k++;

  // Put the last byte of a complete wheel turn just before,
  // at or just beyond the end of the segment.
  Vector<uint64_t> primes;
  append_primes(primes, 7, 1500);
  for (uint64_t p : primes)
  {
    if (p < 197 || p > 401)
      continue;
    for (uint64_t a = 1; a < 30; a++)
    {
      if (bit[a] < 0)
        continue;
      uint64_t q = 12345 * 30 + a;
      uint64_t m = q * p / 30 * 30;
      uint64_t last = q + ((a == 1) ? 28 : 59 - a);
      uint64_t offset = (last * p - m) / 30;
      for (uint64_t bytes = offset - 1; bytes <= offset + 1; bytes++)
      {
        uint64_t shift = (8 - bytes % 8) % 8;
        uint64_t size = (bytes + shift) * 30;
        uint64_t low = m - shift * 30;
        ASSERT(first_quotient(low, p) == q);
        for (bool counted : {false, true})
          test(low, size, 4, size - 1, 1, Array<uint64_t, 1>{{p}}, counted);
      }
    }
  }

  for (uint64_t blocks = 1; blocks <= 128; blocks *= 2)
  {
    uint64_t cutoff = blocks * 256;
    Vector<uint64_t> near_cutoff;
    append_primes(near_cutoff, 7, 71);
    append_primes(near_cutoff, cutoff - 85, cutoff + 120);
    for (uint64_t tail : {1, 2, 7, 29, 30, 31, 239, 240, 241, 1919, 1920, 1921, 2159, 2160})
    {
      uint64_t size = blocks * 1920 + 240;
      uint64_t low = random64() % ((1ull << 62) / 30 - 200000) * 30;
      test(low, size, 4, tail, blocks, near_cutoff, true, true);
    }
    uint64_t size = Sieve::align_segment_size((cutoff + 128) * 60);
    test(0, size, 5, size / 2 + 17, blocks, near_cutoff, true);
    test(3000000000000000000, size, 5, size / 2 - 5, blocks, near_cutoff, false);
  }

  for (uint64_t i = 0; i < 130; i++)
  {
    uint64_t low = random64() % ((1ull << 62) / 30 - 10000000) * 30;
    uint64_t size = (1 + random64() % 190) * 240;
    test(low, size, 4, random64() % size + 1, 1ull << (i % 4), primes, true, i % 2);
  }
  for (uint64_t p : {65537u, 1048583u, 56234129u, 2147483647u, 4294967291u})
  {
    uint64_t start = (1ull << 61) / p * p / 30 * 30;
    for (uint64_t size : {240, 3840, 983040})
      test(start, size, 5, size / 2 + 1, 1, Array<uint64_t, 1>{{p}}, true);
  }

  std::cout << cases << " cases, " << segments << " segments, " << checks << " counter checks\n";
  for (std::size_t i = 0; i < stats.size(); i++)
  {
    ASSERT(stats[i].starts == ~0ull && stats[i].ends == ~0ull);
    std::cout << "type " << i << " calls " << stats[i].calls << " hits " << stats[i].hits
              << " input states 64 output states 64\n";
  }
}
