# Reproduce the D experiments on Apple M2

Start with the [NEON fusion patch](patches/neonpm.patch). It tests the one idea that cleared the 2% threshold on Zen 2. The [Linux report](README.md) includes the reasoning and the ranking of all 28 experiments. The open question is how much time fusion saves with Apple Clang and the M2's integer divider and NEON counting code.

## Quick start

Use a native arm64 terminal with the Xcode command line tools, CMake, Git and Python 3.8 or later. Either unpack `D_optimizations_analysis.zip` and enter its parent directory or use the primecount checkout containing this directory. Keep the machine on power, disable Low Power Mode and close other CPU-intensive applications. Run this from the directory containing `D_optimizations_analysis/`.

```sh
uname -m
python3 -c 'import platform; print(platform.machine())'
(cd D_optimizations_analysis && shasum -a 256 -c SHA256SUMS)
CC=clang CXX=clang++ python3 D_optimizations_analysis/apple_m2.py
```

Both architecture checks should print `arm64`. The [runner](apple_m2.py) creates a uniquely named `D-m2-results-*` directory in the current directory and prints its path. Copy that entire results directory back for review. It contains the environment, configure and test logs, every successful timing in `raw.csv`, and case medians and the default-alpha aggregate in `summary.csv`. The source and build directories are temporary. Running it again creates independent results.

The transfer ZIP includes `primecount-248749d1.tar.gz`, a clean Git export of master `248749d100dfec32933668876162ddae8e28339c`. The runner checks its SHA-256 digest before extraction. A Git-only copy can use the same commit from the parent checkout via [materialize.sh](materialize.sh). Neither path uses local source edits. The smaller `rust-d-248749d1.zip` preserves the earlier Linux-only handoff.

## Which change to measure

| Role | Patch | Kernel |
| --- | --- | --- |
| M2 control | Unmodified master at the revision above | ARM NEON |
| M2 experiment | [neonpm](patches/neonpm.patch) | ARM NEON |
| Closest Linux comparison | [inlinepm](patches/inlinepm.patch) in [the follow-up data](check-summary.csv) | AVX2, readable version |
| Original Linux ranking | [fuse](patches/fuse.patch) in [the main data](data-summary.csv) | AVX2, first prototype |
| Proposed Linux source change | [recommended.patch](recommended.patch) | AVX2 and default |

Only `neonpm` in this table changes `src/gourdon/D_arm_neon.hpp`. Applying the proposed Linux patch alone would compare two unchanged NEON loops. The M2 patch preserves the batch of admissible factor indexes, the choice of counting method, the Möbius sign and the order of sieve queries. It removes the intermediate array of 128 positions. Each of the four selected loops divides by the factor immediately before counting. Both the 32-bit and 64-bit index call sites are updated. This can overlap division with counting, but the improvement depends on instruction scheduling and how often the p × m loop runs.

## Checks and workloads

The runner builds each tree separately with the same compiler, CMake Release, tests enabled and `-Wall -Wextra -pedantic -Werror` for C and C++. It runs CTest, `primecount --test` and the full `primecount 1e18 -s` check for 24739954287740860. A separate `primecount 1e12 --D -t1 -s` probe must report `Algorithm: ARM NEON` for each build. Check the per-build logs if any step fails. All builds and checks finish before timing.

Each timed command is a separate process running `primecount X --D -t1 --time`, with the alpha option appended only where shown. Each run has a 19-second timeout. The runner compares every D value with [the saved reference](ops/summary.csv). The D contribution and the full prime count are different quantities.

| X | Alpha option | Expected D | Zen 2 GCC time saved | Zen 2 Clang time saved |
| --- | --- | ---: | ---: | ---: |
| 1e15 | default | 23953707671980 | 12.18% | 12.02% |
| 1e16 | default | 226714531534979 | 11.45% | 11.63% |
| 1e17 | default | 2139075378616157 | 10.72% | 10.66% |
| 1e15 | `-a1` | 41372956888234 | 0.17% | 0.68% |
| 1e16 | `-a100` | 189633485939292 | 14.95% | 14.81% |

These Linux percentages are the [readable AVX2 follow-up](check-summary.csv), with one pair per default case and two pairs per extreme case. The larger Linux screen gave 11.38% less time across the two compilers for the original prototype. Neither figure is a prediction for the M2. At 1e15 with `-a1`, only 447,882 p × m leaves were counted on Linux, compared with 17,805,291 at the same default input. A small effect in that case is plausible.

## How to decide

For each case, the Mac runner alternates master, candidate, master, candidate, master. This preserves the main screen's three control and two candidate samples while testing one candidate at a time. It uses primecount's reported seconds. Linux-specific CPU pinning and perf counters are absent. macOS can move work between performance and efficiency cores, so inspect the raw timings for outliers and thermal drift.

1. For each input compute `r = median(candidate seconds) / median(master seconds)`. Report `100 × (1 − r)` as percent time saved. Negative values mean a slowdown.
2. Combine only the three default ratios with `100 × (1 − geometric_mean(r))`. Keep the two extreme-alpha rows separate. Compare each machine to its own baseline.
3. Check whether the default gain clears 2%, is consistent across the three inputs, and avoids a material regression at either alpha extreme. Repeat a borderline or noisy comparison independently before drawing a conclusion. Report the individual inputs even if the aggregate is favorable.
4. Send back the complete results directory, the M2 model and power mode, and any failed checks or interrupted runs. Keep alternative compiler runs separate.

## Other independent trials

The default run tests only fusion. For a small second comparison, the following command checks the whole-word counter initialization and the scalar four-chain prefix calculation against fresh master sources.

```sh
CC=clang CXX=clang++ python3 D_optimizations_analysis/apple_m2.py --variants initwords quarters
```

The runner accepts these 22 candidates. Each name is a separate patch and gets its own comparison. Choose a subset to limit build time, heat and disk usage. [labels.tsv](labels.tsv) maps the Linux names to the individual changes. Use `neonpm` in place of `fuse`.

| Area | Candidate names |
| --- | --- |
| p × m | `neonpm`, `exactm`, `lazym`, `sign` |
| p × q | `lazyq`, `qindex`, `forwardq` |
| Prime ranges | `bounds`, `totalonly`, `total`, `trim` |
| Sieve and counters | `initwords`, `presieve`, `perhit`, `recount`, `u16`, `quarters`, `rankpolicy`, `fixed64` |
| Scheduling | `single`, `seg64`, `segfixed` |

Six trials from the main ranking require new ARM implementations. The inner loops in `direct`, `scalarblock`, `masks`, `window16` and `window32` target AVX2. The SIMD work in `simdquarters` is guarded by `__SSE2__`. The runner omits those six to avoid measuring an unchanged ARM kernel. The [cross-compile log](arm64-compile.log) records the affected translation units checked with AArch64 GCC 16 on Linux. Native Apple Clang builds, correctness and timings still need to be established on the M2.
