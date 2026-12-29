"""Recompute the certificates, or validate the saved evidence without NumPy."""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RECORDS = ROOT / "records"
# Schedule the longer jobs first. Each child has a separate numerical environment.
JOBS = {
    "finite": "certificate.finite",
    "low": "certificate.low",
    "integer_points": "checks.integer_points",
    "band": "certificate.band",
    "saddle": "certificate.saddle",
    "conditional": "checks.conditional",
    "band_points": "checks.band_points",
    "bounds": "certificate.bounds",
    "sparse": "certificate.sparse",
    "algebra": "certificate.algebra",
    "discs": "checks.discs",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def match_one(record: str, pattern: str) -> tuple[str, ...]:
    hits = list(re.finditer("^" + pattern + "$", record, flags=re.MULTILINE))
    require(len(hits) == 1, f"Expected one record line matching {pattern!r}")
    return hits[0].groups()


def finite_margin(record: str) -> Q:
    match_one(record, r"PASS 200 lengths, 212209 cells, 1080 nodes per length\.")
    rows = re.findall(r"^n= *(\d+) cells= *(\d+) ", record, re.MULTILINE)
    require([int(n) for n, _ in rows] == list(range(1, 201)), "Missing finite length")
    require(sum(int(c) for _, c in rows) == 212209, "Wrong finite cell count")
    a, b, n, left, right = map(int, match_one(
        record,
        r"Smallest margin before node rounding allowance: "
        r"\(Fraction\((\d+), (\d+)\), (\d+), (\d+), (\d+)\)",
    ))
    require(1 <= n <= 200 and 0 < left < right <= 8192, "Invalid finite minimum")
    require(n * 16 * right > 16384 and right <= 2 * left, "Invalid finite interval")
    return (Q(a, b) - Q("0.001")) / 4


def density_budget(log: dict[str, str]) -> int:
    for line in (
        "PASS exact scalar constants, moments, both-frequency normalization",
        "PASS high frequency and midpoint bounds",
        "PASS complex parameter discs, integral > .0204, Re K0 <= -.059 t^2",
        "PASS window tail, small mass tail and atom < .004",
        "PASS analytic budgets",
    ):
        match_one(log["bounds"], re.escape(line))
    cap, = match_one(log["bounds"], r"PASS Fourier Taylor series, Gauss rule, Cauchy "
                     r"and interpolation\. Density error cap in 1e-12: (\d+)")
    for axis in "rzx":
        match_one(log["discs"], rf"PASS Re L < 0 on {axis} disc, boxes [1-9]\d* upper millionths -[1-9]\d*")
    interp, second_cap = match_one(
        log["discs"], r"PASS interpolation / total upper in 1e-12: (\d+) (\d+)"
    )
    require(0 < int(interp) < 54000, "Interpolation allowance exceeded")
    require(0 < int(cap) == int(second_cap) < 260300 < 10**6, "Inconsistent density bounds")
    return int(cap)


def saddle_margin(record: str) -> Q:
    match_one(record, r"PASS analytic constants, frequency and mass tails\.")
    match_one(record, r"PASS scalar Taylor bounds: 16384 rectangles")
    match_one(record, r"PASS moment bounds E\[X\^6\], E\[X\^10\], E\[X\^14\] <= \[16, 1074, 192360\]")
    match_one(record, r"PASS: -p\^2\(1-p\)\^2 H_n\^\(2\) > 0\.060 when np\(1-p\) >= 128\.")
    rows = re.findall(r"^([0-9/]+) ([0-9/]+) +(\d+) (\d+) (\d+) (\d+) (\d+)$",
                      record, re.MULTILINE)
    ends = [Q(i, 16) for i in (0, 4, 8, 12, 14, 15, 16)]
    require([(Q(a), Q(b)) for a, b, *_ in rows] == list(zip(ends, ends[1:])),
            "Incomplete saddle intervals")
    # Recombine outward-rounded columns independently of the reported gap.
    gaps = []
    for _, _, base, smooth, _, local, gap in rows:
        rounded = int(base) - Q("1.415") * (int(smooth) + int(local)) - 11000
        require(rounded > 60000 and int(gap) > 60000, "Saddle margin too small")
        gaps.append(min(rounded, int(gap)) / Q(10**6))
    return min(gaps)


def check_samples(log: dict[str, str]) -> None:
    match_one(log["integer_points"], r"PASS 17 independent exact point enclosures")
    pts = re.findall(r"^(\d+) ([0-9/]+) F in units 1e-12: (\d+) (\d+)$",
                     log["integer_points"], re.MULTILINE)
    require(len(pts) == len({(n, p) for n, p, *_ in pts}) == 17, "Missing sample points")
    for n, frac, low, high in pts:
        p = Q(frac)
        require(int(n) > 0 and 0 < p < 1 and int(low) <= int(high), "Invalid sample")
        require(Q(int(low), 10**12) > Q("0.03") * p * (1 - p), "Failed curvature sample")
    match_one(log["conditional"], r"PASS conditional sites / intersections 9591762 20442240")
    cond = re.findall(r"^PASS n (\d+) grid \d+ sites (\d+) cell intersections (\d+)$",
                      log["conditional"], re.MULTILINE)
    require([int(n) for n, _, _ in cond] == [201, 202, 267, 268, 401, 402, 403, 1009]
            and [sum(int(row[i]) for row in cond) for i in (1, 2)] == [9591762, 20442240],
            "Incomplete conditional samples")
    match_one(log["band_points"], r"PASS Fourier windows, positive-index sites 208984")
    sites = re.findall(r"^PASS (\d+) [0-9/]+ sites (\d+) required widening <= ([0-9.e+-]+)$",
                       log["band_points"], re.MULTILINE)
    require([int(n) for n, _, _ in sites] == [201, 201, 256, 512]
            and sum(int(count) for _, count, _ in sites) == 208984
            and all(0 <= Q(err) < Q("2.603e-7") for _, _, err in sites),
            "Incomplete or inaccurate Fourier samples")


def evaluate(log: dict[str, str]) -> str:
    """Reconcile all output records and the analytic range boundaries."""
    require(set(log) == set(JOBS), "Unexpected or missing job")
    for line in (
        "PASS formal cancellations mod t^7, orders >= (7, 4, 3) with 4 free cumulants",
        "PASS all normalized cumulant polynomials 2..64 (Stirling numbers)",
        "PASS 160 v^3 exp(-v) < 1e-46, v>=128, using rational series",
    ):
        match_one(log["algebra"], re.escape(line))
    cap = density_budget(log)
    finite = finite_margin(log["finite"])
    sparse, index = match_one(
        log["sparse"],
        r"PASS sparse: 2496 intervals\. Minimum lower bound in billionths: (\d+) at left numerator (\d+)",
    )
    require(64 <= int(index) < 2560 and Q(int(sparse), 10**9) > Q("0.01"), "Sparse margin")
    match_one(log["low"], r"PASS exact products, outward enclosures, 56736 node boxes, F > \.01765")
    low, = match_one(log["low"], r"lower bound on F (\d+) /1e9")
    low = Q(int(low), 10**9)
    match_one(log["band"], r"PASS variance band 10768191 nodes 8847360 cells, F > \.07056")
    band, = match_one(log["band"], r"min before tail [0-9.e+-]+ after all debits, lower millionths (\d+)")
    strips = re.findall(r"^r bin (\d) /8, raw floor in millionths (\d+)$", log["band"], re.MULTILINE)
    require([int(i) for i, _ in strips] == list(range(8)), "Missing variance strip")
    require(min(int(b) for _, b in strips) - 4000 >= int(band), "Variance tail mismatch")
    band = Q(int(band), 10**6)
    saddle = saddle_margin(log["saddle"])
    require(finite > Q(".0138") and low > Q(".01765") and band > Q(".07056"), "Insufficient margin")
    check_samples(log)

    # The endpoint proof gives F/lambda. All other rows bound F itself.
    endpoint = Q(45, 64) - (4 + Q(5, 16) + Q(1, 256) + (2 + Q(1, 16)) * Q("2.8")) / 15
    require(endpoint == Q(583, 19200), "Unexpected small-bias bound")
    require(32 * (1 - Q(32, 201)) > Q("26.9"), "Gap before the variance band")
    interior = min(finite, Q(".01"), low, band, saddle)
    require(min(endpoint, 4 * interior) > Q(".03"), "Normalized curvature bound")
    return (
        f"Density error <= {cap} x 10^-12 (allowance 10^-6).\n"
        f"F/lambda >= {endpoint} for 0 < lambda <= 1/16.\n"
        "F > 0.01 on the remaining half-domain. Complementation covers p > 1/2.\n"
        "PASS Combined bound under the documented assumptions: -p(1-p) H_n''(p) > 3/100."
    )


def digest(data: str) -> str:
    return hashlib.sha256(data.encode("utf-8")).hexdigest()


def manifest(log: dict[str, str]) -> str:
    # Hash canonical LF text so that CRLF checkouts give the same fingerprints.
    paths = [ROOT / "verify.py", ROOT / "requirements.txt"]
    for package in ("certificate", "checks"):
        paths.extend((ROOT / package).glob("*.py"))
    data = {p.relative_to(ROOT).as_posix(): p.read_text(encoding="utf-8") for p in paths}
    data.update({f"records/{name}.txt": value for name, value in log.items()})
    return "".join(f"{digest(data[name])}  {name}\n" for name in sorted(data))


def saved_records() -> dict[str, str]:
    log = {key: (RECORDS / f"{key}.txt").read_text(encoding="utf-8") for key in JOBS}
    require(manifest(log) == (RECORDS / "SHA256SUMS").read_text(encoding="ascii"),
            "Saved output or source changed. Recompute with python verify.py.")
    return log


def compute(key: str) -> str:
    print(f"Running {JOBS[key]}", flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    result = subprocess.run(
        [sys.executable, "-u", "-m", JOBS[key]], cwd=ROOT, env=env,
        stdout=subprocess.PIPE, text=True, encoding="utf-8", check=True,
    )
    print(f"Finished {JOBS[key]}", flush=True)
    return result.stdout


def recompute(workers: int) -> dict[str, str]:
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(compute, key): key for key in JOBS}
        try:
            return {futures[f]: f.result() for f in as_completed(futures)}
        except BaseException:
            for task in futures:
                task.cancel()
            raise


def save_records(log: dict[str, str]) -> None:
    RECORDS.mkdir(exist_ok=True)
    for key, value in log.items():
        (RECORDS / f"{key}.txt").write_text(value, encoding="utf-8", newline="\n")
    (RECORDS / "SHA256SUMS").write_text(manifest(log), encoding="ascii", newline="\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--records", action="store_true", help="check saved text and hashes only")
    mode.add_argument("--write-records", action="store_true", help="replace records after a full successful run")
    parser.add_argument("--jobs", choices=range(1, 5), type=int, default=1, help="parallel processes (default 1)")
    args = parser.parse_args()
    if args.records:
        if args.jobs != 1:
            parser.error("--jobs applies only to a fresh run")
        print("Saved records only. No numerical grids or sample points are recomputed.")
        log = saved_records()
    else:
        log = recompute(args.jobs)
    summary = evaluate(log)
    if args.write_records:
        save_records(log)
        require(saved_records() == log, "Failed to read back the new records")
    print(summary)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ArithmeticError, subprocess.CalledProcessError) as error:
        sys.exit(f"Verification failed: {error}")
