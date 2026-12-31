# Review of the unrolled sieve and an experiment for Apple M2

**Test the [shared-wheel patch](shared-wheel.patch) on the M2 before merging
`unroll_cross_off_count`.** I found no correctness defect in the branch. On AMD Zen 2, the
branch regressed with GCC 16 and gave mixed results with Clang 22. Unrolling the small-prime
loop as well reduced default D cycles by **2.47–2.83% with GCC** and **2.10–2.21% with Clang**
in the portable builds at 10¹⁵ through 10¹⁷, relative to the same version of master.

The question for the M2 is whether the shared loop **preserves or improves the branch's
reported ARM64 speedup**. The Linux tests below establish the x64 results. Cross-compiling
for AArch64 gives no M2 timing evidence.

| Name in scripts and data | Source | Purpose |
|---|---|---|
| `master` | `d0635d51c86bfa72704fea726670a76e079189f7` | Original counted sieve |
| `head` | `69e47abc07f50f8dd161544a35a09ad9f8bea612` | Reviewed branch, unrolled counting for large primes |
| `shared` | `head` plus [shared-wheel.patch](shared-wheel.patch) | Candidate, same unrolled traversal for all three modes |

The names above refer to fixed snapshots. **Apply the patch once to `69e47abc` only.**
The setup script does this automatically in a separate source tree. No checkout, reset
or commit is needed. The patch SHA-256 is
`5d97186c15a8e79a5efe9472ea60364d59d4b3a28de59dab39b62111ace3cb46`.

## 1. Run the comparison on the M2

If transferring the ZIP, extract it at the repository root so this file is
`code_review/README.md`. The seven files in that directory are sufficient.
The [Zen 2 archive](zen2.tar.xz) can stay compressed.

Run these commands from the primecount repository root in a native ARM64 shell with
the two commits available locally. The scripts use Apple Clang, CMake, Make, Git,
Bash and Python 3.8 or later. They require no Python packages, Linux perf or CPU pinning.

```sh
CC=/usr/bin/clang CXX=/usr/bin/clang++ bash code_review/prepare.sh build-review-m2
python3 code_review/benchmark.py build-review-m2
python3 code_review/benchmark.py build-review-m2 -t 4
```

[prepare.sh](prepare.sh) creates a **new** directory and refuses to reuse an existing
one. It exports both revisions with `git archive`, copies `head` to `shared`, checks and
applies the patch there, and builds all three in Release mode with the same options.
Each build must pass CTest, `primecount --test`, `primecount 1e18 -s` with the exact result
`24739954287740860`, and the independent [wheel and counter check](check.cpp).
The script records compiler and host details in `environment.txt`. Inspect
`master.log`, `head.log` and `shared.log` if a check fails. The three
`build-*/CMakeCache.txt` files record the build configuration.

[benchmark.py](benchmark.py) runs one process at a time. The primary one-thread
suite covers D at 10¹⁵, 10¹⁶ and 10¹⁷ with default alpha, D at both alpha extremes
used in this review, S2-hard at 10¹⁶, LMO at 10¹⁴ and the full π(10¹⁶).
The multithreaded suite covers D at 10¹⁸ and 10¹⁹ and S2-hard at 10¹⁸. Four threads
are a useful second comparison on an M2. macOS controls where the threads run.

For each case, the script checks one warm-up per build, then uses all six permutations
of the three executables. Each build runs twice in each position. The script stops on
a nonzero exit status or a difference in numerical results. Each invocation writes a
fresh `results-t*-*/` directory under the build directory.

- `raw.csv` records the build, round, position, result, CLI time and elapsed process time.
  Round zero contains the warm-ups and is excluded from all summaries.
- `summary.csv` reports median CLI seconds, median absolute deviation in seconds and
  three percentage changes. The most useful column on the M2 is **`shared_vs_head_pct`**.
  Negative means faster. Check `head_vs_master_pct` to see whether the earlier M2
  improvement reproduces, then `shared_vs_master_pct` for the overall effect.

Use mains power, keep the machine otherwise idle and allow it to cool after building.
Repeat close or surprising cases in a fresh run. The first command below runs 12
measured rounds per build. The optional second configuration checks sensitivity to
explicit M2 tuning if the installed compiler accepts the flag.

```sh
python3 code_review/benchmark.py build-review-m2 --sets 2 --cases D15 D16 D17
CC=/usr/bin/clang CXX=/usr/bin/clang++ bash code_review/prepare.sh build-review-m2-native -mcpu=apple-m2
python3 code_review/benchmark.py build-review-m2-native
```

**Report the environment, test outcomes, raw and summary CSVs, and the precise flags
for each configuration.** Give priority to default-alpha D.
Check whether the direction of a small change persists across repeats and exceeds the
run-to-run variation. If the branch's M2 improvement reproduces and `shared` preserves
it, I favor the shared implementation for its x64 results and simpler source. If
`shared` consistently loses ground on default D, keep that finding separate from any
large gain with `-a1` and investigate the ARM64 small-prime loop before merging.

## 2. Findings in order of importance

1. **GCC regression.** On Zen 2 the branch costs 0.8–1.2% more cycles for default
   D at 10¹⁵–10¹⁷ and 10.92% more for D(10¹⁵) with `-a1`. The slowdown is concentrated
   in the small-prime code. Section 5 shows how I isolated it.
2. **Few hits per prime.** When the prime approaches the segment size in bytes,
   the unrolled loop has few complete groups to process. Both the branch and
   the candidate can lose to master in this range. The cost retains the same
   asymptotic bound. I would keep the current cutoff pending end-to-end evidence
   for an additional special case.
3. **Test coverage.** [sieve2.cpp](../test/sieve2.cpp#L38) checks a single segment
   starting at zero. [sieve3.cpp](../test/sieve3.cpp#L107) uses consecutive segments
   but [only primes through 90](../test/sieve3.cpp#L174). The minimum large-prime
   threshold is 256. Neither test directly checks the new counted loop resuming at
   an arbitrary wheel position in the next segment.
4. **Maintenance.** [Sieve.cpp](../src/sieve/Sieve.cpp#L375) contains two separate
   descriptions of the same wheel traversal. The candidate removes the second
   traversal, the eight advance variables, the correction table and 64 generated
   exit labels. It evaluates each sieve-byte address once in the macro.

## 3. Proposed change

The [branch dispatch](../src/sieve/Sieve.cpp#L684) already makes a useful distinction.
Small primes can hit one counter many times. Repeated read-modify-write operations
to the same address can serialize. Accumulating the number removed in a register
and updating the counter at an interval boundary avoids that dependency.

The candidate keeps this behavior and the existing cutoff. A private enum replaces
the boolean template parameter of `cross_off_unrolled()`. The three modes share the
same offsets, bit positions, segment checks and resume logic.

| Compile-time mode | Work performed when visiting a multiple |
|---|---|
| `PRE_SIEVE` | Clear the bit, leaving counters and total unchanged. |
| `COUNT` | Clear the bit and subtract its previous value from the corresponding counter. |
| `COUNT_SMALL` | Clear the bit and accumulate its previous value in a register. Flush the previous interval before crediting a hit in the next one. |

The dispatch in `cross_off_count()` reduces to the following code with comments omitted.

```cpp
reset_counter();
uint64_t counter_log2_dist = counter_.log2_dist;

if (prime > (4ull << counter_log2_dist))
  cross_off_unrolled<CrossOff::COUNT>(prime, i);
else
  cross_off_unrolled<CrossOff::COUNT_SMALL>(prime, i);
```

The mode is known at compile time. No runtime mode selection is needed inside the
wheel. The patch changes only `src/sieve/Sieve.cpp`, `Sieve.hpp` and `lookup_tables.hpp`
in that directory, with 40 insertions and 210 deletions. The cost of the third
specialization is a larger executable. In the portable x64 builds, the executable's
`.text` section grew by 6,720 bytes with GCC and 7,280 bytes with Clang relative
to the branch. This is worth checking on the M2, where code layout may affect timing.

## 4. Correctness and cost model

### Wheel traversal and segment boundaries

Write the original prime as $p = 30a + r$ and let
$R = (1,7,11,13,17,19,23,29)$. The code divides `prime` by 30, so its value in
the loop is $a$. A complete group starts at a multiplier congruent to 1 modulo 30.
Relative to its first byte, the offset for multiplier residue $R_j$, indexing from zero, is

$$
\Delta_j = a(R_j - 1) + \left\lfloor \frac{r R_j}{30} \right\rfloor.
$$

The bit index is the position of $rR_j \bmod 30$ in $R$. These expressions agree
with the 64 combinations of prime residue and wheel phase. A full turn advances
the multiplier by 30 and hence the sieve position by exactly $p$ **bytes**.

The offsets are nondecreasing. With $N$ sieve bytes and current byte $m$, the group
fits exactly when $m + \Delta_7 < N$. The implementation tests
`m < max(N, max_offset) - max_offset` with `max_offset` equal to $\Delta_7$.
This also handles an offset at least as large as the segment without unsigned
underflow. A partial first or last group uses individually checked hits. At exit,
the code saves the phase of the first unprocessed hit and its byte offset $m-N$.
This also works for a segment with no hit. The maximum gap between consecutive
wheel multipliers is six, so the carried offset is at most $\lceil 6p/30 \rceil$
bytes. Even for a prime near $2^{32}$ this fits comfortably in the existing
32-bit `PrimeState::multiple`. Unrolling does not widen the gap.

### Counter invariants

A previously cleared bit contributes zero. Reading the old bit before clearing it
prevents double counting. For small primes, the pending count belongs to the interval
containing the last hit. The boundary test uses the **individual hit's byte index**,
including within a group of eight. Using the group base for all eight would miscount
groups that cross counter boundaries. At the end, the pending count is applied once
to a valid counter and deducted from the total. For an empty segment it is zero.
`reset_counter()` still invalidates the incremental query state before counted crossing.

### Work per prime and segment

A sieve byte represents 30 integers. For a prime coprime to 30, eight of every
30 consecutive multipliers survive the wheel, giving $M = 8N/p + O(1)$ visits.
This counts visits even when an earlier prime already cleared a bit. The two
small-prime implementations perform approximately the following numbers of checks
when many complete groups fit.

| Checks | Branch | Shared |
|---|---:|---:|
| End of segment | $M + O(1)$ | $M/8 + O(1)$ |
| End of counter interval | $M$ | $M$ |
| Total | $2M + O(1)$ | $9M/8 + O(1)$ |

The leading term drops by **43.75%**. This is a reduction in these two kinds of
checks. Compilers can combine comparisons, choose different memory operations and
change register allocation, so it does not predict an equal reduction in instructions
or cycles. Both designs require $O(1 + N/p)$ work per prime and segment, with
$O(1)$ additional working storage. This bound holds even if the tuning parameters
change the segment size or the set of primes. As $p$ approaches or exceeds $N$,
the constant overhead matters more. The bound gives no guarantee of a speedup
for every segment or at $x = 10^{31}$.

## 5. Why the branch can lose despite fewer branches

In the GCC profile of D(10¹⁵) with `-a1`, 91.20% of all sampled user cycles were in
`cross_off_count()` itself, which contains the small-prime loop and dispatch. Only
3.18% were in the separate large-prime specialization. In default D(10¹⁶) these
shares were 11.92% and 8.65%. The extreme case magnifies the cost of the small loop.

GCC changed how it compiled that loop even though the arithmetic stayed essentially
the same. The branch disassembly has 56 static byte-sized memory `and` instructions
where the master extract has none, along with extra stack accesses. These are plausible
contributors. The measurements isolate the slow path without proving which particular
instruction caused the slowdown. The intermediate commit `97a29b50` already cost
10.36% more cycles in the GCC `-a1` test. Reverting only the final local-variable edit
would leave most of the regression.

### Isolated crossing by prime range

These numbers are changes in median user cycles relative to master for a 128 KiB sieve
with 64-byte counter intervals. Each row separately measures `cross_off_count()` over
the indicated primes. The sieve was pre-sieved through 19 and counters were initialized
outside the timed interval. Each range had three warm-ups and 17 measured segments.
Checksums agreed. The harness omits primes outside each range, so these rows cannot
be summed to predict D.

| Prime range | GCC head | GCC shared | Clang head | Clang shared |
|---|---:|---:|---:|---:|
| 23–61 | +17.4% | −18.3% | +0.2% | −18.4% |
| 67–251 | +13.1% | −19.7% | −2.7% | −15.3% |
| 257–1,021 | −5.4% | −5.3% | −2.8% | −3.2% |
| 1,031–4,093 | −4.4% | −5.8% | −2.7% | −4.9% |
| 4,099–16,381 | −1.7% | −3.3% | −1.8% | −4.7% |
| 16,411–65,521 | +10.0% | +9.6% | +8.0% | +2.7% |
| 65,537–524,287 | +7.9% | +7.3% | +14.5% | +7.3% |

For this counter distance the switch is at $4 \times 64 = 256$. The first two rows
explain the benefit of unrolling the small-prime path. The last two illustrate the
remaining risk for sparse hits. If the M2 results differ, compare the cost of these
ranges separately and check the size of the generated small-prime specialization.

### Whole D(10¹⁶) with default alpha, portable builds

| User-mode event | GCC head | GCC shared | Clang head | Clang shared |
|---|---:|---:|---:|---:|
| Instructions | −1.61% | −3.45% | −1.55% | −2.68% |
| Branches | −9.55% | −22.84% | −9.41% | −25.01% |
| Branch misses | −0.32% | −9.05% | +2.40% | +0.60% |
| Cycles | +0.80% | −2.73% | −0.45% | −2.19% |

In particular, GCC retired fewer instructions on the reviewed branch while spending
more cycles. For native Clang the shared implementation took 0.79% fewer cycles in
this case despite 1.68% more instructions. The M2 comparison should use actual elapsed
time as the deciding measurement.

## 6. End-to-end results on x64

The host was a dual-socket AMD EPYC 7642 (Zen 2, 48 physical cores per socket, SMT
enabled). GCC 16.1.0 and Clang 22.1.2 used CMake Release, `-O3 -DNDEBUG`, warnings as
errors, and the project's normal multiarch selection. The native builds additionally
used `-march=native`. All results agreed for the same case across builds.

The tables report $100 (\mathrm{median}_{variant}/\mathrm{median}_{master} - 1)$.
**Negative means faster.** Each comparison uses its own compiler, flags and baseline.
Most one-thread results came from separate two-way campaigns for head and shared.
Each run used a new process. Builds alternated order on the same pinned physical
core. Different cases could run concurrently on separate cores. Linux `perf stat`
counted user cycles, instructions, branches and branch misses for the process.
Sample counts were 4–9 per build, available in the `n` column of [medians.csv](medians.csv).
Changes of a few tenths of a percent deserve caution on this shared host.

### Single-threaded portable builds, median cycles

| Workload | GCC head | GCC shared | Clang head | Clang shared |
|---|---:|---:|---:|---:|
| D(10¹⁵) | +0.81% | −2.47% | −0.56% | −2.10% |
| D(10¹⁶) | +0.80% | −2.73% | −0.45% | −2.19% |
| D(10¹⁷) | +1.17% | −2.83% | −0.21% | −2.21% |
| D(10¹⁵) `-a1` | +10.92% | −20.62% | −1.00% | −16.83% |
| D(10¹⁶) `-a100` | +0.12% | −0.86% | −0.21% | −0.71% |
| S2-hard(10¹⁶) | +1.98% | −3.95% | −0.16% | −2.83% |
| LMO(10¹⁴) | +3.41% | −6.45% | −0.23% | −4.89% |
| π(10¹⁶) | +0.52% | −1.71% | −0.24% | −1.15% |

I reran the full head-versus-master D(10¹⁷) comparison on separate cores after noticing
an overlap with a diagnostic run. The table and medians use `recheck/` for those two
CSVs. The archive retains the initial measurements for transparency.

### Single-threaded native builds, median cycles

| Workload | GCC head | GCC shared | Clang head | Clang shared |
|---|---:|---:|---:|---:|
| D(10¹⁵) | +1.53% | −2.10% | +0.36% | −0.83% |
| D(10¹⁶) | +1.59% | −2.25% | +0.42% | −0.79% |
| D(10¹⁷) | +1.86% | −2.46% | +1.59% | −0.62% |
| S2-hard(10¹⁶) | +2.84% | −3.89% | +0.87% | −1.22% |
| LMO(10¹⁴) | +3.83% | −6.48% | +0.34% | −3.34% |
| π(10¹⁶), three-way repeat | +1.04% | −1.48% | +0.17% | +0.05% |

Native Clang's full π(10¹⁶) result varied. Its initial shared-versus-master run was
+0.72%. The six-order repeat was +0.05%. I would treat that full computation as
inconclusive. The default D measurements were more consistent.

### 48 threads, portable builds, median CLI elapsed time

Each compiler ran on one socket, GCC on CPUs 0–47 and Clang on 48–95. All six
permutations were measured, giving six runs per build and case. Both sockets were
active. The times below are in seconds, followed by changes relative to master.

| Compiler and workload | Master | Head | Shared | Head change | Shared change |
|---|---:|---:|---:|---:|---:|
| GCC D(10¹⁹) | 2.0725 | 2.1185 | 2.0425 | +2.22% | −1.45% |
| Clang D(10¹⁹) | 2.0955 | 2.1065 | 2.0845 | +0.52% | −0.52% |
| GCC S2-hard(10¹⁸) | 0.9965 | 1.0390 | 0.9815 | +4.26% | −1.51% |
| Clang S2-hard(10¹⁸) | 1.0730 | 1.0615 | 1.0495 | −1.07% | −2.19% |

## 7. Correctness evidence

The branch and candidate passed all 70 CTest tests, `primecount --test` and the exact
π(10¹⁸) check with GCC 16 and Clang 22. The independent reference also passed both
an optimized GCC build with assertions and a Clang build with AddressSanitizer and
UndefinedBehaviorSanitizer. Leak detection was disabled because LeakSanitizer could
not run under the tracer.

The reference enumerates multiples directly and derives their bit positions from
divisibility by 2, 3 and 5. Comparing the counted loop only with `cross_off()` could
miss an error shared by both methods. The reference checks every sieve byte, the
stored next multiple and phase, per-interval counts, `count_counter()` queries and
the total. It covers partial segments, empty segments, pre-cleared bits, primes near
the cutoff, 64–8,192 byte counters, and large starting positions. It places group
boundaries one byte before, at and after the end of the sieve.

| Coverage per build | Count |
|---|---:|
| Cases | 1,953 |
| Segments | 7,843 |
| Pre-sieve calls | 32,198 |
| Small-prime counted calls | 67,279 |
| Large-prime counted calls | 53,204 |
| All crossing calls | 152,681 |
| Counter checks | 621,575 |
| Starting and ending wheel phases in each mode | 64 of 64 |

The original harness and logs are in `zen2/reference/`. The standalone
[check.cpp](check.cpp) is a portable adaptation for this handoff. It uses the project
containers, portable diagnostic output and the same test cases. The new setup
script reproduced the coverage above for master, head and shared on Linux. For a
permanent regression test I would select a small deterministic subset with primes
251/257 and 509/521, plus a short last segment and a segment with no hit.

## 8. Inspect the original data

[zen2.tar.xz](zen2.tar.xz) contains all files from the original review bundle plus
the exploratory measurements, including all 119 CSVs. The archive is optional for
the M2 workflow. To regenerate the Linux summary without rerunning any benchmarks,
run these commands from the repository root.

```sh
data=$(mktemp -d)
tar -xf code_review/zen2.tar.xz -C "$data"
python3 "$data/zen2/summarize.py" > "$data/medians.csv"
cmp code_review/medians.csv "$data/medians.csv"
python3 "$data/zen2/bands.py" head
python3 "$data/zen2/bands.py" shared
```

| Path within `zen2/` | Contents |
|---|---|
| `NOTES.txt`, `commits`, `*.build-log` | Original build instructions, revision IDs and compiler configuration |
| `release/`, `recheck/`, `native/` | Single-thread master versus branch raw runs |
| `shared-release/`, `shared-native/` | Single-thread master versus candidate raw runs |
| `large/`, `larger/` | Initial two-way 48-thread sample and subsequent three-way runs |
| `confirm-native/` | Three-way native full π(10¹⁶) repeat |
| `bands.cpp`, `bands-*.csv`, `bands.py` | Linux perf-event microbenchmark, checksums and summaries |
| `prof-*.log`, `*-small.asm` | Symbol profiles and disassembly used for attribution |
| `compare-unroll/` | Intermediate commit comparison, including the GCC `-a1` regression |
| `compare-fix/`, `compare-constant/`, `compare-full/` | Exploratory loop variants, excluded from the main tables. The name `fullroll` denotes a precursor to the shared template. |
| `reference/`, `*-ctest.log`, `*-selftest.log`, `*-1e18.log` | Independent checker and correctness logs |
| `arm.sh`, `arm-sizes.log` | Linux AArch64 cross-compilation and symbol sizes with `-mcpu=apple-m2` |

The archived Linux scripts assume the original server's compiler names, CPU numbers
and perf access. Their `go` mode overwrites measurement files inside the extraction.
Use a fresh extraction for Linux reruns. The M2 workflow in section 1 keeps each run
in its own directory.
