"""Compare independent D patches on native Apple Silicon. See APPLE_M2.md."""
import argparse
import csv
import hashlib
import platform
import statistics
import subprocess
import tempfile
from pathlib import Path


PACKAGE = Path(__file__).resolve().parent
REVISION = "248749d100dfec32933668876162ddae8e28339c"
SNAPSHOT = PACKAGE / "primecount-248749d1.tar.gz"
SHA256 = "4297a320442bad969a201fa208a2ba81f4bf2cc7b87707fd8cab4abcf6487518"
VARIANTS = (
    "neonpm initwords seg64 bounds presieve total perhit lazyq forwardq trim "
    "qindex totalonly quarters exactm lazym single fixed64 segfixed sign "
    "recount u16 rankpolicy"
).split()


def sources(work, variants):
    if not SNAPSHOT.exists():
        subprocess.run(["bash", PACKAGE / "materialize.sh", PACKAGE.parent, *variants],
                       cwd=work, check=True)
        return
    if hashlib.sha256(SNAPSHOT.read_bytes()).hexdigest() != SHA256:
        raise RuntimeError("The bundled master snapshot failed its SHA-256 check")
    for name in ["base", *variants]:
        tree = work / name
        tree.mkdir()
        subprocess.run(["tar", "-xzf", SNAPSHOT], cwd=tree, check=True)
        if name != "base":
            patch = PACKAGE / "patches" / (name + ".patch")
            subprocess.run(["git", "apply", "--no-index", patch], cwd=tree, check=True)


def build(work, results, name, jobs):
    print("Building and checking", name, flush=True)
    directory = work / (name + "-build")
    directory.mkdir()
    exe = directory / "primecount"
    flags = "-Wall -Wextra -pedantic -Werror"
    commands = [
        ["cmake", "-G", "Unix Makefiles", "-S", work / name, "-B", directory,
         "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_OSX_ARCHITECTURES=arm64",
         "-DBUILD_TESTS=ON", "-DBUILD_SHARED_LIBS=OFF",
         "-DCMAKE_C_FLAGS=" + flags, "-DCMAKE_CXX_FLAGS=" + flags],
        ["cmake", "--build", directory, "--parallel", str(jobs)],
        ["ctest", "--output-on-failure"],
        [exe, "--test"],
    ]
    with (results / (name + ".log")).open("w") as log:
        for cmd in commands:
            print("$", *cmd, file=log, flush=True)
            subprocess.run(cmd, cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True)
        for args, expected in [(["1e18", "-s"], "24739954287740860"),
                               (["1e12", "--D", "-t1", "-s"], "Algorithm: ARM NEON")]:
            output = subprocess.check_output([exe, *args], cwd=directory, text=True)
            print(output, file=log)
            if expected not in output.splitlines():
                raise RuntimeError(f"{name} did not report {expected}")
    return exe


def measure(exe, case):
    args = [exe, case["x"], "--D", "-t1", "--time"]
    if case["alpha"] != "default":
        args.append("-a" + case["alpha"])
    output = subprocess.check_output(args, timeout=19, text=True)
    value, timer = output.strip().splitlines()[-2:]
    if value != case["D"] or not timer.startswith("Seconds: "):
        raise RuntimeError(f"Unexpected result from {args}, expected D = {case['D']}\n{output}")
    seconds = float(timer.split()[1])
    if seconds <= 0:
        raise RuntimeError(f"Invalid timer output {timer}")
    return seconds


def compare(results, binaries, variants):
    with (PACKAGE / "ops/summary.csv").open() as f:
        cases = list(csv.DictReader(f))
    with (results / "raw.csv").open("x", newline="") as raw, \
         (results / "summary.csv").open("x", newline="") as summary:
        rows, stats = csv.writer(raw), csv.writer(summary)
        rows.writerow(["variant", "x", "alpha", "seq", "build", "D", "seconds"])
        stats.writerow(["variant", "x", "alpha", "base_median_s", "variant_median_s", "time_saved_pct"])
        for variant in variants:
            ratios = []
            for case in cases:
                x, alpha = case["x"], case["alpha"]
                times = {"base": [], variant: []}
                for i, name in enumerate(["base", variant, "base", variant, "base"]):
                    seconds = measure(binaries[name], case)
                    times[name].append(seconds)
                    rows.writerow([variant, x, alpha, i, name, case["D"], seconds])
                    raw.flush()
                base = statistics.median(times["base"])
                trial = statistics.median(times[variant])
                saved = 100 * (1 - trial / base)
                stats.writerow([variant, x, alpha, base, trial, saved])
                print(f"{variant}  {x}  alpha={alpha}  {base:.4f} s -> {trial:.4f} s  {saved:+.2f}%", flush=True)
                if alpha == "default":
                    ratios.append(trial / base)
            saved = 100 * (1 - statistics.geometric_mean(ratios))
            stats.writerow([variant, "geomean", "default", "", "", saved])
            summary.flush()
            print(f"{variant}  default alpha time saved  {saved:+.2f}%", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", nargs="+", choices=VARIANTS, default=["neonpm"])
    parser.add_argument("--jobs", type=int, default=6, help="parallel build jobs")
    args = parser.parse_args()
    if platform.system() != "Darwin" or platform.machine() != "arm64":
        parser.error("Use native arm64 Python on macOS. Check for Rosetta.")
    if args.jobs < 1 or len(set(args.variants)) != len(args.variants):
        parser.error("Use positive --jobs and distinct variant names")
    results = Path(tempfile.mkdtemp(prefix="D-m2-results-", dir=Path.cwd())).resolve()
    print("Results in", results, flush=True)
    with (results / "environment.txt").open("w") as log:
        print(REVISION, platform.platform(), *args.variants, sep="\n", file=log, flush=True)
        for cmd in [["sysctl", "-n", "machdep.cpu.brand_string"], ["cmake", "--version"],
                    ["git", "--version"], ["sw_vers"]]:
            subprocess.run(cmd, stdout=log, check=True)
    with tempfile.TemporaryDirectory(prefix="primecount-m2-") as directory:
        work = Path(directory).resolve()
        sources(work, args.variants)
        binaries = {name: build(work, results, name, args.jobs)
                    for name in ["base", *args.variants]}
        compare(results, binaries, args.variants)


if __name__ == "__main__":
    main()
