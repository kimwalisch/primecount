"""Reproduce the Linux AArch64 GCC compile-only check, without running ARM code."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

from apple_m2 import PACKAGE, VARIANTS, sources


def check(work, name):
    patch = PACKAGE / "patches" / (name + ".patch")
    files = {line[6:] for line in patch.read_text().splitlines() if line.startswith("+++ b/")}
    # Compile modified headers through the translation units that use them.
    units = sorted({f if f.endswith(".cpp") else "src/gourdon/D.cpp" for f in files})
    if "src/sieve/Sieve.hpp" in files and "src/sieve/Sieve.cpp" not in units:
        units.append("src/sieve/Sieve.cpp")
    for unit in units:
        subprocess.run(["aarch64-linux-gnu-g++-16", "-std=c++14", "-march=armv8-a",
                        "-Wall", "-Wextra", "-pedantic", "-Werror", "-O3", "-DNDEBUG",
                        "-Iinclude", "-Isrc", "-Ilib/primesieve/include",
                        "-c", unit, "-o", "/dev/null"], cwd=work / name, check=True)
    return " ".join([name, "OK", *units])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory).resolve()
        sources(work, VARIANTS)
        with ThreadPoolExecutor(12) as pool:
            jobs = [pool.submit(check, work, name) for name in VARIANTS]
            for job in jobs:
                print(job.result(), flush=True)
