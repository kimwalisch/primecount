#!/usr/bin/env python3
"""Time three prepared primecount builds serially, in all six run orders."""

import argparse
import csv
import subprocess
import tempfile
from pathlib import Path
from statistics import median
from time import perf_counter


CASES = {
    "D15": ("1e15", "--D"),
    "D16": ("1e16", "--D"),
    "D17": ("1e17", "--D"),
    "D15-a1": ("1e15", "--D", "-a1"),
    "D16-a100": ("1e16", "--D", "-a100"),
    "S2-hard16": ("1e16", "--S2-hard"),
    "lmo14": ("1e14", "--lmo"),
    "full16": ("1e16",),
    "D18": ("1e18", "--D"),
    "D19": ("1e19", "--D"),
    "S2-hard18": ("1e18", "--S2-hard"),
}
BUILDS = ("master", "head", "shared")


def orders():
    # Each rotation is paired with its reverse to balance the run positions.
    for i in range(len(BUILDS)):
        order = BUILDS[i:] + BUILDS[:i]
        yield order
        yield order[::-1]


def measure(binary, args, threads):
    cmd = [str(binary), *args, f"-t{threads}", "--time"]
    start = perf_counter()
    output = subprocess.check_output(cmd, text=True)
    elapsed = perf_counter() - start
    result, timing = output.strip().splitlines()
    label, seconds = timing.split()
    if label != "Seconds:" or float(seconds) <= 0:
        raise ValueError(f"Unexpected timing for {cmd}: {output}")
    return int(result), float(seconds), round(elapsed, 6)


def benchmark(options, case, raw, summary):
    samples = {name: [] for name in BUILDS}
    expected = None
    # Round zero warms up the binaries and checks the numerical result.
    schedule = [BUILDS] + list(orders()) * options.sets
    for round_no, order in enumerate(schedule):
        for position, name in enumerate(order, 1):
            binary = options.work / f"build-{name}" / "primecount"
            result, seconds, elapsed = measure(binary, CASES[case], options.threads)
            raw.writerow([case, options.threads, round_no, position, name,
                          result, seconds, elapsed])
            if expected is None:
                expected = result
            if result != expected:
                raise ValueError(f"{case} {name} returned {result}, expected {expected}")
            if round_no:
                samples[name].append(seconds)

    times = [median(samples[name]) for name in BUILDS]
    mad = [median(abs(t - m) for t in samples[name]) for name, m in zip(BUILDS, times)]
    master, head, shared = times
    changes = [(head / master - 1) * 100, (shared / master - 1) * 100,
               (shared / head - 1) * 100]
    summary.writerow([case, options.threads, len(schedule) - 1, expected,
                      *(round(x, 6) for x in times + mad + changes)])
    print(f"{case:12} {master:9.4f} {head:9.4f} {shared:9.4f} "
          f"{changes[0]:+9.2f}% {changes[1]:+9.2f}% {changes[2]:+9.2f}%", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="directory created by prepare.sh")
    parser.add_argument("-t", "--threads", type=int, default=1)
    parser.add_argument("--sets", type=int, default=1, help="sets of six measured rounds")
    parser.add_argument("--cases", nargs="+", choices=CASES)
    options = parser.parse_args()
    if options.sets < 1 or options.threads < 1:
        parser.error("threads and sets must be positive")
    cases = options.cases
    if not cases:
        cases = (["D15", "D16", "D17", "D15-a1", "D16-a100", "S2-hard16", "lmo14", "full16"]
                 if options.threads == 1 else ["D18", "D19", "S2-hard18"])

    folder = Path(tempfile.mkdtemp(prefix=f"results-t{options.threads}-", dir=options.work))
    print(f"Saving measurements in {folder}", flush=True)
    print("Seconds and percent changes. M = master, H = head, S = shared.")
    print("Case                 M         H         S        H/M        S/M        S/H")
    with (folder / "raw.csv").open("w", newline="", buffering=1) as r, \
         (folder / "summary.csv").open("w", newline="", buffering=1) as s:
        raw = csv.writer(r)
        summary = csv.writer(s)
        raw.writerow(["case", "threads", "round", "position", "build", "result",
                      "cli_seconds", "process_seconds"])
        summary.writerow(["case", "threads", "n_per_build", "result",
                          *(name + "_seconds" for name in BUILDS),
                          *(name + "_mad_seconds" for name in BUILDS),
                          "head_vs_master_pct", "shared_vs_master_pct", "shared_vs_head_pct"])
        for case in cases:
            benchmark(options, case, raw, summary)


if __name__ == "__main__":
    main()
