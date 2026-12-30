"""Reproduce the regression tables using the adjusted residuals of each observation."""
import argparse
import csv
import gzip
import math
from multiprocessing import Pool
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import regression as reg

HERE = Path(__file__).resolve().parent
ARCHIVE = "setting_ii_trials.csv.gz"
MAIN = "Setting_II.csv"
HIGH = "Setting_II_highdim.csv"
EXTRA = [(2, n, p, 0) for n in (150, 300) for p in (100, 200)]
COMP = ["EC", "GEC", "WEC", "MMCM", "GLP"]
NAMES = COMP + ["MOD", "CA-MOD", "CA-MOD_Gumbel"]
HEADER = reg.HEADER + ["p_" + s for s in COMP]
SUMMARY = ["K", "n", "p", "case", "reps"] + NAMES
sys.path.insert(0, str(HERE / "regression_tests"))


def decisions(row):
    """Validate a trial and construct the rejection vector in summary order."""
    if len(row) != len(HEADER):
        raise ValueError("Invalid column count")
    k, n, p, case, rep = map(int, row[:5])
    design = k, n, p, case
    if design not in reg.SETTINGS or not 0 <= rep < (5000 if design in EXTRA else 1000):
        raise ValueError(f"Unexpected index {design}, {rep}")
    if rep < 1000:
        _, _, proposed = reg.check(row[:len(reg.HEADER)])
    else:
        proposed = tuple(int(row[j]) for j in [8, 15, 16])
        if not set(proposed) <= {0, 1}:
            raise ValueError("Invalid additional rejection indicator")
    values = row[-5:]
    idx = 0 if k == 2 else 3
    if any(values[:idx]):
        raise ValueError("Unexpected two-sample p-values")
    ps = list(map(float, values[idx:]))
    if not all(0 <= v <= 1 for v in ps):
        raise ValueError("Invalid p-value")
    return design, rep, (None,) * idx + tuple(int(v < 0.05) for v in ps) + proposed


def archive(source):
    with gzip.open(source, "rt", newline="") as f:
        reader = csv.reader(f)
        if next(reader) != HEADER:
            raise ValueError("Wrong header")
        yield from reader


def rates(cells, designs, count):
    rows = [SUMMARY if count == 1000 else SUMMARY[:-1]]
    precision = 3 if count == 1000 else 4
    for d in designs:
        out = []
        for j in range(len(rows[0]) - 5):
            if (d[0] == 6 and j < 3) or (d[3] != 0 and j == 7):
                out.append("")
            else:
                v = sum(cells[d][r][j] for r in range(count))
                out.append(f"{v / count:.{precision}f}")
        rows.append([*map(str, d), str(count), *out])
    return rows


def summarize(folder, write=False):
    cells = {d: {} for d in reg.SETTINGS}
    for row in archive(folder / ARCHIVE):
        d, r, result = decisions(row)
        if r in cells[d]:
            raise ValueError(f"Duplicate trial {d}, {r}")
        cells[d][r] = result
    for d in cells:
        if len(cells[d]) != (5000 if d in EXTRA else 1000):
            raise ValueError(f"Incomplete trial set {d}")
    for name, design, reps in [(MAIN, reg.SETTINGS, 1000), (HIGH, EXTRA, 5000)]:
        rows = rates(cells, design, reps)
        path = folder / name
        if write:
            with path.open("w", newline="") as f:
                csv.writer(f).writerows(rows)
        with path.open(newline="") as f:
            if list(csv.reader(f)) != rows:
                raise ValueError(f"Summary differs from archive: {name}")
        print("Verified", name, len(rows) - 1, "settings with", reps, "replications each.")


def trial(d, r, sizes, ix):
    import edge
    import engine
    import glp
    row = list(reg.one(d, r, sizes, ix))
    if r >= 1000:
        row = [*row[:5], "", "", "", row[8], "", "", "", "", "", "", *row[15:17]]
    if d[0] == 2:
        row.extend(edge.run(d, r))
    else:
        row.extend(["", "", ""])
    row.append(engine.run(d, r)[5])
    # The first two 25-trial batches at n=900 used the general eigensolver.
    general = d[1] != 900 or (d[2] == 25 and d[3] in (0, 1) and r < 25)
    if general or not (HERE / "regression_tests" / "precise.so").exists():
        row.append(glp.run(d, r)[0])
    else:
        import exact
        row.append(exact.compute(d, r)[0])
    return row


def batch(arg):
    d, lo, count = arg
    sizes = reg.group_sizes(*d[:2])
    ix = reg.np.tril_indices(d[1], -1)
    return [trial(d, r, sizes, ix) for r in range(lo, lo + count)]


def replay(workers):
    checks = [(d, 0, 1) for d in reg.SETTINGS] + [(d, 1000, 1) for d in EXTRA]
    original = {tuple(map(int, row[:5])): row for row in archive(HERE / ARCHIVE)
                if int(row[4]) in (0, 1000)}
    with Pool(workers) as pool:
        for (record,) in pool.imap_unordered(batch, checks):
            key = tuple(record[:5])
            prev = original.pop(key)
            if decisions(record) != decisions(prev):
                raise ValueError(f"Decision discrepancy in {key}")
            for x, y in zip(record[-5:], prev[-5:]):
                if y and not math.isclose(float(x), float(y), abs_tol=1.e-7, rel_tol=1.e-7):
                    raise ValueError(f"p-value discrepancy in {key}: {x} versus {y}")
    if original:
        raise ValueError("Missing replay samples")
    print("Matched 64 first trials and four first additional high-dimensional trials.")


def run(workers):
    jobs = [(d, r, 25) for d in reg.SETTINGS for r in range(0, 5000 if d in EXTRA else 1000, 25)]
    with TemporaryDirectory(dir=HERE) as tmp:
        folder = Path(tmp)
        with gzip.open(folder / ARCHIVE, "wt", newline="") as f, Pool(workers) as pool:
            w = csv.writer(f)
            w.writerow(HEADER)
            for i, rows in enumerate(pool.imap_unordered(batch, jobs), start=1):
                w.writerows(rows)
                if i % 40 == 0:
                    print(i * 25, "of 80000", flush=True)
        summarize(folder, True)
        for name in (MAIN, HIGH, ARCHIVE):
            (folder / name).replace(HERE / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--verify", action="store_true", help="Check both tables against the archive")
    options.add_argument("--export", action="store_true", help="Write both tables from the archive")
    options.add_argument("--replay", action="store_true", help="Repeat one trial from each design and each extension")
    options.add_argument("--run", action="store_true", help="Regenerate all 80,000 trials and summaries")
    parser.add_argument("--workers", type=int, default=4)
    cmd = parser.parse_args()
    if cmd.run:
        run(cmd.workers)
    elif cmd.replay:
        replay(cmd.workers)
    else:
        summarize(HERE, cmd.export)
