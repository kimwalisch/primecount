///
/// @file  count_scan.hpp
/// @brief Highly optimized methods to count the number of 1 bits
///        in the sieve array in the special leaves algorithm
///        (used in the combinatorial prime counting algorithms
///        e.g. Lagarias-Miller-Odlyzko, Deleglise-Rivat, Gourdon).
///
///        The Sieve::count_scan(stop) methods defined in this file
///        do not use the counter array. These methods are called
///        very frequently. Therefore, they have all been annotated
///        using ALWAYS_INLINE.
///
///        In-depth description of this algorithm:
///        https://github.com/kimwalisch/primecount/blob/master/doc/Hard-Special-Leaves.pdf
///
/// Copyright (C) 2026 Kim Walisch, <kim.walisch@gmail.com>
///
/// This file is distributed under the BSD License. See the COPYING
/// file in the top level directory.
///

#ifndef COUNT_SCAN_HPP
#define COUNT_SCAN_HPP

#include "Sieve.hpp"
#include "count_simd.hpp"

#include <cpu_arch_macros.hpp>
#include <macros.hpp>
#include <popcnt.hpp>

#include <stdint.h>

/// POPCNT64 /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using POPCNT64. word_sum_ is
/// the number of 1 bits in the words before word_idx_. Very
/// dense leaves are mostly in the same or the next word, hence
/// we count the next word branchfree.
///
#define SIEVE_COUNT_SCAN_POPCNT64(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t stop_idx = stop / 240; \
  uint64_t i = word_idx_; \
  uint64_t cnt = word_sum_; \
  ASSERT(i <= stop_idx); \
  const uint64_t* sieve = sieve_.data(); \
  \
  /* Branchfree computation of: */ \
  /* if (i < stop_idx) */ \
  /*   cnt += popcnt64(sieve[i++]); */ \
  cnt += popcnt64(sieve[i]) * (i < stop_idx); \
  i += (i < stop_idx); \
  \
  NO_UNROLL_LOOP \
  while (i < stop_idx) \
    cnt += popcnt64(sieve[i++]); \
  \
  word_idx_ = i; \
  word_sum_ = cnt; \
  cnt += popcnt64(sieve[stop_idx] & unset_larger[stop % 240]);

/// ARM NEON /////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM NEON. We count the
/// next word and the stop word using one vector, the next word
/// is added branchfree as in the POPCNT64 kernel. The rare
/// scans of more words count 2 words per iteration. Setting
/// i = stop_idx only after these scans (word_idx_ = i) saves
/// an instruction per leaf in the common case.
///
#define SIEVE_COUNT_SCAN_ARM_NEON(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t stop_idx = stop / 240; \
  uint64_t i = word_idx_; \
  uint64_t cnt = word_sum_; \
  ASSERT(i <= stop_idx); \
  const uint64_t* sieve = sieve_.data(); \
  uint64x1_t next_word = vld1_u64(&sieve[i]); \
  uint64x1_t stop_word = vld1_u64(&sieve[stop_idx]); \
  uint64x1_t stop_mask = vld1_u64(&unset_larger[stop % 240]); \
  uint64x2_t vec = vcombine_u64(next_word, vand_u64(stop_word, stop_mask)); \
  uint8x16_t cnt8 = vcntq_u8(vreinterpretq_u8_u64(vec)); \
  uint16x8_t cnt16 = vpaddlq_u8(cnt8); \
  uint32x4_t cnt32 = vpaddlq_u16(cnt16); \
  uint64x2_t vcnt = vpaddlq_u32(cnt32); \
  \
  /* Branchfree computation of: */ \
  /* if (i < stop_idx) */ \
  /*   cnt += popcnt64(sieve[i++]); */ \
  cnt += vgetq_lane_u64(vcnt, 0) * (i < stop_idx); \
  i += (i < stop_idx); \
  \
  if (i < stop_idx) \
  { \
    /* Compute this for loop using ARM NEON. */ \
    /* for (; i < stop_idx; i++) */ \
    /*   cnt += popcnt64(sieve[i]); */ \
    NO_UNROLL_LOOP \
    for (; i + 2 <= stop_idx; i += 2) \
    { \
      vec = vld1q_u64(&sieve[i]); \
      cnt += vaddlvq_u8(vcntq_u8(vreinterpretq_u8_u64(vec))); \
    } \
    /* Branchfree computation of: */ \
    /* if (i < stop_idx) */ \
    /*   cnt += popcnt64(sieve[i]); */ \
    uint64x1_t last_word = vld1_u64(&sieve[i]); \
    cnt += vaddv_u8(vcnt_u8(vreinterpret_u8_u64(last_word))) * (i < stop_idx); \
    i = stop_idx; \
  } \
  \
  word_idx_ = i; \
  word_sum_ = cnt; \
  cnt += vgetq_lane_u64(vcnt, 1);

/// ARM SVE //////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using ARM SVE. Unlike the
/// POPCNT64 kernel, we count the words [word_idx_, stop_idx[
/// using predicated loads, hence scans of up to svcntd()
/// words are branchfree.
///
#define SIEVE_COUNT_SCAN_ARM_SVE(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t stop_idx = stop / 240; \
  uint64_t i = word_idx_; \
  ASSERT(i <= stop_idx); \
  const uint64_t* sieve = sieve_.data(); \
  svuint64_t vcnt = svdup_u64(0); \
  \
  /* Compute this for loop using ARM SVE. */ \
  /* for (; i < stop_idx; i++) */ \
  /*   cnt += popcnt64(sieve[i]); */ \
  NO_UNROLL_LOOP \
  for (; i + svcntd() < stop_idx; i += svcntd()) \
  { \
    svuint64_t vec = svld1_u64(svptrue_b64(), &sieve[i]); \
    vec = svcnt_u64_x(svptrue_b64(), vec); \
    vcnt = svadd_u64_x(svptrue_b64(), vcnt, vec); \
  } \
  svbool_t pg = svwhilelt_b64(i, stop_idx); \
  svuint64_t vec = svld1_u64(pg, &sieve[i]); \
  vec = svcnt_u64_z(pg, vec); \
  vcnt = svadd_u64_x(svptrue_b64(), vcnt, vec); \
  uint64_t cnt = word_sum_ + svaddv_u64(svptrue_b64(), vcnt); \
  \
  word_idx_ = stop_idx; \
  word_sum_ = cnt; \
  cnt += popcnt64(sieve[stop_idx] & unset_larger[stop % 240]);

/// AVX2 /////////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using POPCNT. Unlike
/// popcnt64(), _mm_popcnt_u64() never checks at runtime
/// whether the CPU supports the POPCNT instruction.
///
#define SIEVE_COUNT_SCAN_AVX2(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t stop_idx = stop / 240; \
  uint64_t i = word_idx_; \
  uint64_t cnt = word_sum_; \
  ASSERT(i <= stop_idx); \
  const uint64_t* sieve = sieve_.data(); \
  \
  /* Branchfree computation of: */ \
  /* if (i < stop_idx) */ \
  /*   cnt += popcnt64(sieve[i++]); */ \
  cnt += _mm_popcnt_u64(sieve[i]) * (i < stop_idx); \
  i += (i < stop_idx); \
  \
  NO_UNROLL_LOOP \
  while (i < stop_idx) \
    cnt += _mm_popcnt_u64(sieve[i++]); \
  \
  word_idx_ = i; \
  word_sum_ = cnt; \
  cnt += _mm_popcnt_u64(sieve[stop_idx] & unset_larger[stop % 240]);

/// AVX512 ///////////////////////////////////////////////////////////

/// Count 1 bits inside [0, stop] using AVX512. Like the
/// POPCNT64 kernel, we count the next word branchfree using
/// POPCNT. Only the rare scans of more words use AVX512, as
/// the vector reduction would slow down the common case.
///
#define SIEVE_COUNT_SCAN_AVX512(stop) \
  ASSERT(stop < segment_size()); \
  uint64_t stop_idx = stop / 240; \
  uint64_t i = word_idx_; \
  uint64_t cnt = word_sum_; \
  ASSERT(i <= stop_idx); \
  const uint64_t* sieve = sieve_.data(); \
  \
  /* Branchfree computation of: */ \
  /* if (i < stop_idx) */ \
  /*   cnt += popcnt64(sieve[i++]); */ \
  cnt += _mm_popcnt_u64(sieve[i]) * (i < stop_idx); \
  i += (i < stop_idx); \
  \
  if (i < stop_idx) \
  { \
    __m512i vcnt = _mm512_setzero_si512(); \
    \
    /* Compute this for loop using AVX512. */ \
    /* for (; i < stop_idx; i++) */ \
    /*   cnt += popcnt64(sieve[i]); */ \
    NO_UNROLL_LOOP \
    for (; i + 8 < stop_idx; i += 8) \
    { \
      __m512i vec = _mm512_loadu_epi64(&sieve[i]); \
      vec = _mm512_popcnt_epi64(vec); \
      vcnt = _mm512_add_epi64(vcnt, vec); \
    } \
    __mmask8 mask = (__mmask8) (0xff >> (i + 8 - stop_idx)); \
    __m512i vec = _mm512_maskz_loadu_epi64(mask, &sieve[i]); \
    vec = _mm512_popcnt_epi64(vec); \
    vcnt = _mm512_add_epi64(vcnt, vec); \
    cnt += _mm512_reduce_add_epi64(vcnt); \
  } \
  \
  word_idx_ = stop_idx; \
  word_sum_ = cnt; \
  cnt += _mm_popcnt_u64(sieve[stop_idx] & unset_larger[stop % 240]);

namespace primecount {

/// Count 1 bits inside [0, stop] without using the counter
/// array. Use the fastest algorithm supported by the
/// compiler flags without runtime CPUID checks.
///
ALWAYS_INLINE uint64_t Sieve::count_scan(uint64_t stop)
{
  return SIEVE_COUNT_SCAN_DEFAULT(stop);
}

/// Count 1 bits inside [0, stop] without using the counter array
ALWAYS_INLINE uint64_t Sieve::SIEVE_COUNT_SCAN_DEFAULT(uint64_t stop)
{
  SIEVE_COUNT_SCAN_KERNEL_DEFAULT(stop);
  return cnt;
}

#if defined(ENABLE_MULTIARCH_AVX2)

/// Count 1 bits inside [0, stop] without using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("avx2,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_scan_avx2(uint64_t stop)
{
  SIEVE_COUNT_SCAN_AVX2(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_AVX512_VPOPCNT)

/// Count 1 bits inside [0, stop] without using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("avx512f,avx512bw,avx512vl,avx512vpopcntdq,popcnt")
ALWAYS_INLINE uint64_t Sieve::count_scan_avx512(uint64_t stop)
{
  SIEVE_COUNT_SCAN_AVX512(stop);
  return cnt;
}

#endif

#if defined(ENABLE_MULTIARCH_ARM_SVE)

/// Count 1 bits inside [0, stop] without using the counter array
PRIMECOUNT_TARGET_ATTRIBUTE("+sve")
ALWAYS_INLINE uint64_t Sieve::count_scan_arm_sve(uint64_t stop)
{
  SIEVE_COUNT_SCAN_ARM_SVE(stop);
  return cnt;
}

#endif

} // namespace

#endif
