# Rust hard-leaf ideas tested against primecount master

January 1, 2027 · AMD EPYC 7642 (Zen 2) · Linux x86-64

**[Reproduce on Apple M2](APPLE_M2.md)** · Run `python3 D_optimizations_analysis/apple_m2.py` from the repository root. It tests the [NEON version of loop fusion](patches/neonpm.patch) on a fresh copy of the same master revision. The Linux patch in `recommended.patch` leaves the M2's NEON path unchanged. All measured numbers on this page are from Zen 2.

**Keep the fused p × m loop.** It cut elapsed time for D by 11.38% and user cycles by 11.42% across the six main comparisons. The runner-up saved 0.27% of cycles. Only fusion cleared 2% on both compilers at all three default inputs. [The working-tree patch](recommended.patch) contains this one optimization for AVX2 and the default kernel, plus the ChangeLog entry. All trial patches below apply separately to a clean baseline. They are experiments and should not be stacked.

## Scope and source

The baseline is primecount master `248749d100dfec32933668876162ddae8e28339c`. The reference is `Desktop/a` at `91e2b84227e850c9ded28ac80b33f43da083eed0`. The Rust files are in `lib/src/math/numbers/sieve/pi/`. The relevant routines are `hard.rs` (`Sieve::reset`, `recount`, `cross`, `m_leaves`, `chunk_leaves`, `q_leaves`, `s2_hard`) and `hard/{portable,aarch64}.rs` (`prefix`, `rank_direct`, `in_block`, `gather`).

Rust describes its implementation as Deléglise–Rivat with Gourdon's sorting of special leaves. Its published comparator was primecount 9.0. Its hard sum and primecount's current D use different leaf partitions. Every timing here measures a C++ `primecount x --D` process with the same D formula, tuning and checks as its control. Changing the split between AC and D would move work out of the timed formula. The Rust prime table and P2 or easy-leaf routines were outside this comparison.

Master already has the mod-30 sieve, the compact mod-2310 factor table, branchless SIMD filtering and mask compaction, unrolling over eight wheel positions, pre-sieved patterns, block prefixes and independent masked rank. Its NEON and portable kernels already use mask tables. D_hyperbola also skips empty event lists. These are shared ideas. The table covers the distinct remaining choices and a few controls that isolate their ingredients.

## Main ranking

Positive values mean a reduction. Each cell uses 100 × (1 − variant / master). Take the median within each build and case, then the geometric mean of the six ratios for each combined column. GCC and Clang columns use their three input sizes. Ranking uses unrounded user cycles. Differences of a few tenths of a percent are too small to rank confidently.

| Rank | Standalone patch | GCC cycles | Clang cycles | Combined cycles | Time | Instructions |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | [Compute the quotient and count each p × m leaf in one loop](patches/fuse.patch) | +11.55% | +11.29% | +11.42% | +11.38% | +2.60% |
| 2 | [Initialize counters by counting whole sieve words](patches/initwords.patch) | +0.22% | +0.32% | +0.27% | +0.28% | +0.27% |
| 3 | [Scan four prefix chains with SIMD inside each chain](patches/simdquarters.patch) | +0.24% | +0.08% | +0.16% | +0.13% | +0.09% |
| 4 | [Start at 64 KiB, then let the scheduler grow segments](patches/seg64.patch) | +0.14% | +0.15% | +0.14% | +0.13% | +0.50% |
| 5 | [Skip prime ranges with no possible leaf in this segment](patches/bounds.patch) | +0.07% | +0.02% | +0.05% | +0.08% | +0.02% |
| 6 | [Combine both pre-sieve patterns through 19 in one pass](patches/presieve.patch) | +0.06% | -0.02% | +0.02% | +0.02% | +0.02% |
| 7 | [Skip inactive ranges and update only the total there](patches/total.patch) | -0.07% | +0.11% | +0.02% | +0.06% | +0.16% |
| 8 | [Decrement the counter per hit for p ≥ 400](patches/perhit.patch) | -0.02% | +0.04% | +0.01% | +0.06% | +0.14% |
| 9 | [Skip setup and the p × q call for empty ranges](patches/lazyq.patch) | +0.02% | -0.08% | -0.03% | -0.05% | +0.01% |
| 10 | [Read q in ascending order for independent counts](patches/forwardq.patch) | -0.02% | -0.05% | -0.03% | -0.07% | -0.08% |
| 11 | [Retire exhausted sieving primes across segments](patches/trim.patch) | -0.04% | -0.02% | -0.03% | -0.02% | 0.00% |
| 12 | [Terminate the q loop by prime index](patches/qindex.patch) | -0.12% | 0.00% | -0.06% | -0.06% | -0.06% |
| 13 | [Keep only the total outside the range that needs counters](patches/totalonly.patch) | -0.05% | -0.09% | -0.07% | -0.11% | +0.08% |
| 14 | [Load block masks from a table in AVX2](patches/masks.patch) | +0.02% | -0.20% | -0.09% | -0.07% | +0.02% |
| 15 | [Scan four scalar prefix chains, then add carries](patches/quarters.patch) | +0.07% | -0.33% | -0.13% | -0.12% | -0.06% |
| 16 | [Use the exact hit count when the first buffer is the last](patches/exactm.patch) | -0.21% | -0.06% | -0.13% | -0.20% | -0.37% |
| 17 | [Delay p × m setup until the filter emits a hit](patches/lazym.patch) | -0.40% | -0.16% | -0.28% | -0.33% | -0.38% |
| 18 | [Reuse one sieve and phi vector across the single-thread run](patches/single.patch) | -0.47% | -0.15% | -0.31% | -0.31% | -0.93% |
| 19 | [Keep 64-byte counter intervals for the 64-bit D kernel](patches/fixed64.patch) | -0.55% | -0.28% | -0.41% | -0.40% | -1.00% |
| 20 | [Keep the single-thread sieve at 64 KiB throughout](patches/segfixed.patch) | -0.43% | -0.43% | -0.43% | -0.40% | +0.51% |
| 21 | [Filter windows of 256 candidates with 16-bit offsets](patches/window16.patch) | -0.62% | -0.45% | -0.54% | -0.52% | -1.00% |
| 22 | [Filter windows of 256 candidates with 32-bit offsets](patches/window32.patch) | -0.69% | -0.44% | -0.57% | -0.56% | -1.00% |
| 23 | [Apply the Möbius sign by XOR and addition](patches/sign.patch) | -0.59% | -0.60% | -0.59% | -0.59% | -1.52% |
| 24 | [Sum preceding counters directly for 1–8 leaves](patches/direct.patch) | -0.39% | -1.27% | -0.83% | -0.85% | -0.03% |
| 25 | [Clear without counters and recount after each p < 400](patches/recount.patch) | -2.45% | -0.39% | -1.42% | -1.43% | +2.69% |
| 26 | [Use masked scalar POPCNT for block rank in AVX2](patches/scalarblock.patch) | -3.12% | -1.31% | -2.21% | -2.22% | -2.38% |
| 27 | [Store block counts in 16 bits, keep 32-bit prefixes](patches/u16.patch) | -4.74% | -1.42% | -3.07% | -3.10% | -3.07% |
| 28 | [Force block rank for batches estimated above eight leaves](patches/rankpolicy.patch) | -5.63% | -5.34% | -5.49% | -5.47% | -9.67% |

## Why fusion helps

Rust's `chunk_leaves` computes the position and immediately counts it. Master gathered admissible factor indexes, wrote up to 128 quotients minus low into `xpm_low`, and read that array back in a second loop. Fusion keeps the gather and the dispatch outside the inner loops. It removes the extra pass, the 1 KiB array and one store and load of a 64-bit position per leaf. It also makes independent divisions and counting work available to the processor at the same time. The measured improvement is consistent with that scheduling explanation. The counters alone cannot separate the effects of scheduling, loop control and temporary storage.

The order of the filtered indexes is unchanged. For each index, the code still uses `m = factor.to_number(index)`, `xpm = fast_div64(xp, m)` and the same sign from `factor.mu(index)`. Each admitted position lies in `[low, high)`, with the existing signed 64-bit sieve limit. The quotient fits before subtraction even on the 128-bit input path. Neither the divisor nor the order of the sieve queries changes. The stateful methods preserve their cursor and count_scan still copies its state back between batches. The number of divisions, counting calls, sieving operations and asymptotic cost are unchanged. The specialization duplicates the division expression across the four counting loops. Only the selected loop executes. The common 64-bit AVX2 p × m function grew by 159 bytes with GCC and 220 bytes with Clang in the initial experiment.

The [instrumented baseline](patches/profile.patch) was run separately with one thread. At 10¹⁷, p × m accounted for 225,661,130 of 294,889,016 ordinary p × m and p × q queries, excluding hyperbola events. The eliminated temporary accesses represent 3.61 GB of logical loads and stores, usually in L1. Actual DRAM traffic was not measured. At 10¹⁵ with `-a1`, only 447,882 p × m leaves remained, and at 10¹⁶ with `-a100` there were 132,044,812. The gain follows the fraction of work that the change can affect.

## Follow-up checks

The [readable AVX2 patch](patches/inlinepm.patch) uses local index and quotient variables. The [default kernel patch](patches/plainpm.patch) uses the same implementation. The main table's `fuse` prototype inlines the expressions directly in the AVX2 calls. The rows below measure the readable version separately against master built with identical flags. Each process has a 19-second timeout. The largest observed timed run was 7.84 seconds.

| Build / workload | Threads | Runs per build | GCC time saved | Clang time saved | GCC cycles saved | Clang cycles saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Multiarch AVX2 1e15 | 1 | 1 | +12.18% | +12.02% | +12.35% | +12.02% |
| Multiarch AVX2 1e16 | 1 | 1 | +11.45% | +11.63% | +11.54% | +11.58% |
| Multiarch AVX2 1e17 | 1 | 1 | +10.72% | +10.66% | +10.77% | +10.63% |
| Multiarch AVX2 1e15 -a1 | 1 | 2 | +0.17% | +0.68% | +0.23% | +0.64% |
| Multiarch AVX2 1e16 -a100 | 1 | 2 | +14.95% | +14.81% | +14.97% | +14.81% |
| Native AVX2 1e16 | 1 | 2 | +11.70% | +12.76% | +11.62% | +12.80% |
| Scalar POPCNT 1e16 | 1 | 2 | +7.91% | +9.19% | +7.90% | +9.15% |
| Multiarch AVX2 1e18 | 16 | 2 | +10.14% | +13.17% | +9.76% | +9.72% |
| Multiarch AVX2 1e19 | 48 | 2 | +8.87% | +9.21% | +9.82% | +10.12% |
| Multiarch AVX2 1e20 | 48 | 1 | +7.54% | +8.18% | +9.31% | +9.68% |

The final two-kernel working tree was checked again at 10¹⁶ in [finalcheck](finalcheck-summary.csv). It saved 11.66% of wall time across the two compilers. The scalar build used `-mpopcnt -DWITH_MULTIARCH=OFF` to exercise D_default on x86-64. The native build used `-march=native`. Multiarch is the normal Release build on this AVX2 machine. The 48-thread jobs used one socket per compiler with both active. The 10²⁰ row is a single pair per compiler. It is a direction check. The timings do not establish the size of the benefit on other microarchitectures.

The optional [NEON](patches/neonpm.patch) and [AVX-512](patches/avx512pm.patch) ports were only compiled as D translation units with GCC 16. They are excluded from the working tree and the ranking. No ARM or AVX-512 timing was possible here. SVE already uses a vector division routine and was left alone.

## Interpreting the smaller changes

* **Empty batches.** At 10¹⁷ there were 4,112 empty p × m batches out of 81,693, but zero empty batches actually prepared a block or grouped prefix in this trace. The 102,447 empty p × q batches also need no prefix because master knows their count. A guard can save some call or bound overhead. Rust's count of wasted preparations from its earlier algorithm cannot be applied directly to master.
* **Sparse leaves.** The direct branch sums every earlier block for each of up to eight leaves. It applies only to 64-byte counters and, for p × m, at most 256 candidate entries. Master usually uses one prefix per eight counters in this regime. The direct branch can repeatedly traverse the same counters. Forcing a block prefix above eight estimated leaves also loses the fast scan for dense leaves. The fixed-size experiments deliberately keep primecount's other rules where possible. Fixed distance applies to the 64-bit D kernel, fixed segment size to single-thread non-status jobs in the Rust input range. Neither is recommended for large x.
* **Prime ranges.** A possible position below high requires p > floor((x/y)/high), because m ≤ y. The positions queried by the hyperbola transformation also satisfy this lower bound, as their n ≤ y. The upper bound p² < high comes from the current D partition. Inactive primes must still advance phi and the sieve. The total-only experiment rebuilds counters before they are needed again, while a trailing inactive range can leave them stale until the next segment. At 10¹⁷ only 49,955 of 1,106,721 counted crossings fell in the total-only ranges. These are call counts, not weighted by hits. The separate bounds and total-only rows identify the cost of each part. The combined row measures interaction.
* **Small primes.** Rust clears without updating counters and then rescans the sieve for each p < 400. In the 10¹⁷ trace this would read 9.77 GB of sieve words across 74,550 crossings. A full recount takes work proportional to the segment size, while individual crossings touch about 8 × sieve bytes / p positions. The fixed cutoff bounds the extra asymptotic cost, but master already collects many hits in a register. Recounting cut instructions by 2.69% and still cost 1.42% more cycles on average. At 10¹⁵ with `-a1` it saved 2.50% cycles on Clang and cost 13.41% on GCC, a single pair for each. The isolated faster initialization performed better, but remained under 2%.
* **Representation.** The 16-bit variant keeps 32-bit prefixes and limits each counter to 4096 bytes for safety. Larger intervals are immaterial at the measured sizes. SIMD prefix scans use SSE2 as an x64 analogue of the ARM scan, retaining master's 32-bit storage. The scalar four-chain version computes partial prefixes, then adds quarter carries. The 256-entry windows use relative offsets in descending m order so the stateful counting methods remain valid. The 32-bit window is a control for the 16-bit experiment.
* **Larger sparse cases.** A one-pass [48-thread comparison at 10¹⁹](sparse-summary.csv) of ten alternatives found no additional 2% gain. [Low-alpha data](alpha-summary.csv) covers ten candidates where the cost of sieving has more influence. These spot checks are separate from the main ranking.

## Measurement and reproduction on Linux

GCC 16.1 and Clang 22.1.2 used CMake Release, tests enabled and `-Wall -Wextra -pedantic -Werror` for C and C++. Each CLI run started a fresh process. For the main screen each group of four experiments ran on a dedicated physical core, with one active core per L3 group. GCC used socket 0 and Clang socket 1. Each group ran master, four builds, master, the reverse order, then master. The order also varied by input and compiler. There were two samples per candidate and three shared master samples for each case. The largest same-case spread of the master cycle samples was 0.33%. The two candidate samples differed by at most 0.86%. The default inputs were 10¹⁵, 10¹⁶ and 10¹⁷. Results matched master in all cases. perf counted user cycles, instructions, branches and branch misses for the process tree, including the timeout wrapper. The seconds column uses primecount's own timer. Compiles and correctness tests ran separately from the timing passes.

* [Main run data](data/) and [case-level medians and ratios](data-details.csv) feed the [ranked table](data-summary.csv).
* [Follow-up data](check/) and [results](check-summary.csv) give the sample counts and per-compiler times. Control names are normalized to `base` in the CSV. Native and scalar controls use the same flags as their candidate.
* [Operation counts](ops/summary.csv) are separate from timings. Each raw row in that directory represents a nonempty thread chunk. `pm_empty_setup` counts zero-hit p × m batches that selected a prefix method. `small_bytes` counts bytes that a rescan after each small prime would visit. `wide_bytes` counts segment bytes under a distance wider than one block.
* [Verification](verification.csv) records the warning-clean builds, CTest, `primecount --test` and the exact π(10¹⁸) value 24739954287740860. [Final logs](verify/) contain both compilers' output. All patches were reapplied independently to the archived master source and compared to their corresponding builds. Only the recommended patch is intended for integration.

For a short reproduction, set `pkg` to this directory and `repo` to a local clone containing the baseline. Use a fresh directory outside any worktree. The scripts need Bash, Python 3, CMake, Ninja, GCC 16, Clang 22, and for hardware counters Linux perf and taskset.

```sh
work=$(mktemp -d)
cd "$work"
bash "$pkg/materialize.sh" "$repo" final
bash batch.sh base final
./base-gcc/primecount 1e16 --D -t1 --time
./final-gcc/primecount 1e16 --D -t1 --time
```

To rebuild a trial replace `final` with its patch stem. To reproduce the main screen, give `materialize.sh` all 28 names from the first column of `labels.tsv`, run `bash batch.sh base` with those names appended, then run `python3 bench.py data` and `python3 analyze.py data`. The host-specific CPU assignments are in `bench.py`, `followup.py` and `spot.py`. Change them before running on a machine with a different topology. The timing scripts create new CSV files exclusively. To recalculate just the original summaries from the supplied data run the following in a copy of this directory.

```sh
python3 analyze.py data sparse alpha finalcheck
python3 check_summary.py
```

## Files for review

* [Apple M2 guide](APPLE_M2.md) and [runner](apple_m2.py) cover the portable and NEON experiments, their expected answers and the comparison with the Linux measurements.
* [Rust reference](rust-reference.tar.xz) contains the three hard-leaf source files at the revision above and their MIT license. No Rust build is needed for the comparisons.
* [Additional Linux records](zen2-support.tar.xz) include the 72 build logs, 216 verification logs, original experiment generators, analysis and packaging scripts, build progress logs, extracted machine code and earlier reproduction output. The archived scripts refer to the original scratch directory layout. Use the instructions above to run a fresh experiment.
* [ARM64 compile checks](arm64-compile.log) list the translation units checked with AArch64 GCC 16 for each M2 candidate. Run [arm64_compile.py](arm64_compile.py) with Python 3 on Linux to reproduce the compile checks. They use `aarch64-linux-gnu-g++-16` and do not execute ARM code.
* [SHA256SUMS](SHA256SUMS) covers the unpacked analysis files and both `.tar.xz` archives. The transfer ZIP also includes a clean master source snapshot and the original Linux ZIP. The runner verifies the snapshot independently. Those two optional files are ignored by Git.
