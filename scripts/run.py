#!/usr/bin/env python3
"""Run the timing experiments. Usage: python3 scripts/run.py STAGE...

Stages: tune main mlb stats order scaling synth cache  (or: all)
Raw measurements are written to results/*.csv; analysis is in analyze.py.
"""
import csv, pathlib, subprocess, sys, re, time

ROOT = pathlib.Path(__file__).resolve().parent.parent
G, R, B = ROOT / "data/graphs", ROOT / "results", ROOT / "build"
PIN = ["taskset", "-c", "1"]

ALL = ("binary,4ary,8ary,16ary,lazy-binary,pairing,pairing-mp,fibonacci,"
       "fib-nocascade,radix,radix-dk,bgl,boost-pairing,boost-fib,bfs")
CORE = "binary,4ary,lazy-binary,pairing,fibonacci,radix,radix-dk,boost-fib,bfs"
TRAIN = ["NY-d", "NY-t"]
REAL = ["BAY-d", "BAY-t", "COL-d", "COL-t", "FLA-d", "NW-t"]
SYNW = ["NE-s", "CAL-s", "LKS-s", "E-s"]


def queries(name):
    if name[:3] in ("NY-", "BAY", "COL"):
        return 20
    if name[:3] in ("FLA", "NW-", "NE-"):
        return 8
    return 4


def run(cmd):
    return subprocess.run([str(c) for c in cmd], check=True, capture_output=True, text=True).stdout


def bench_time(out, rows, label, graph, q, reps, algos, order="file"):
    text = run(PIN + [B / "bench", "time", graph, q, reps, algos, order])
    for line in text.split():
        algo, n, m, rep, ms = line.split(",")
        rows.append([label, order, algo, n, m, rep, ms])
    save(out, ["instance", "order", "algo", "n", "m", "rep", "ms"], rows)
    print(time.strftime("%H:%M:%S"), out, label, order, flush=True)


def save(name, header, rows):
    R.mkdir(exist_ok=True)
    with open(R / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def tune():
    rows = []
    for i in TRAIN:
        bench_time("tune.csv", rows, i, G / f"{i}.gr", 20, 7, ALL)


def main_():
    rows = []
    for i in REAL + SYNW:
        bench_time("main.csv", rows, i, G / f"{i}.gr", queries(i), 7, ALL)


def mlb():
    """DIMACS reference solver: same sources; one warm-up run, then 7 runs."""
    rows = []
    for i in TRAIN + REAL + SYNW:
        ss = B / f"{i}.ss"
        ss.write_text(run([B / "bench", "ss", G / f"{i}.gr", queries(i)]))
        for rep in range(-1, 7):
            out = B / "mlb.out"
            out.unlink(missing_ok=True)
            run(PIN + [B / "mlb", G / f"{i}.gr", ss, out])
            ms = re.search(r"^t (\S+)", out.read_text(), re.M).group(1)
            if rep >= 0:
                rows.append([i, rep, ms])
        save("mlb.csv", ["instance", "rep", "ms"], rows)
        print("mlb", i, flush=True)


def stats():
    head = ["instance", "algo", "n", "m", "push", "pop", "decrease", "stale",
            "max_size", "avg_size", "cmp", "steps"]
    rows = []
    cases = [(i, G / f"{i}.gr", 4) for i in TRAIN + REAL + SYNW]
    cases += [("adv-4000", "gen:adv:4000", 1)]
    cases += [(f"rand-{d}", f"gen:rand:131072:{d}", 3) for d in (2, 8, 32, 128)]
    for label, graph, q in cases:
        for line in run([B / "bench", "stats", graph, q]).split():
            rows.append([label] + line.split(","))
        save("stats.csv", head, rows)
        print("stats", label, flush=True)


def order():
    rows = []
    for i in ("COL-d", "FLA-d", "E-s"):
        for o in ("file", "random", "dfs"):
            bench_time("order.csv", rows, i, G / f"{i}.gr", queries(i), 5, CORE, o)


def scaling():
    rows = []
    for k in range(10, 22):
        q = max(5, min(256, (1 << 21) >> k))
        bench_time("scaling.csv", rows, f"SUB-{k:02d}", G / f"SUB-{k:02d}.gr", q, 7, CORE)


def synth():
    rows = []
    algos = "binary,4ary,lazy-binary,pairing,fibonacci,radix,radix-dk,boost-fib,boost-pairing,bfs"
    for n in (1000, 2000, 4000, 8000):
        bench_time("synth.csv", rows, f"adv-{n}", f"gen:adv:{n}", 1, 7, algos)
    for d in (2, 4, 8, 16, 32, 64, 128, 256):
        bench_time("synth.csv", rows, f"rand-{d}", f"gen:rand:131072:{d}", 3, 7, algos)


def cache():
    """Cachegrind simulation of the query phase only (L1d 48K, last level 2M)."""
    rows = []
    for i, q in (("COL-d", 4), ("FLA-d", 2)):
        for a in ["binary", "4ary", "lazy-binary", "pairing", "fibonacci", "radix",
                  "radix-dk", "boost-fib", "bfs"]:
            p = subprocess.run(
                ["valgrind", "--tool=cachegrind", "--cache-sim=yes", "--instr-at-start=no",
                 "--D1=49152,12,64", "--I1=32768,8,64", "--LL=2097152,16,64",
                 "--cachegrind-out-file=/dev/null", str(B / "bench-cg"), "cg",
                 str(G / f"{i}.gr"), str(q), a], check=True, capture_output=True, text=True)

            def num(key):
                return int(re.search(key + r":\s+([\d,]+)", p.stderr).group(1).replace(",", "")) / q

            rows.append([i, a, num(r"I\s+refs"), num(r"D\s+refs"), num(r"D1\s+misses"),
                         num(r"LLd misses")])
            save("cache.csv", ["instance", "algo", "instr", "drefs", "d1miss", "llmiss"], rows)
            print("cache", i, a, flush=True)


if __name__ == "__main__":
    stages = {"tune": tune, "main": main_, "mlb": mlb, "stats": stats, "order": order,
              "scaling": scaling, "synth": synth, "cache": cache}
    want = sys.argv[1:] or ["all"]
    for s in (stages if want == ["all"] else want):
        stages[s]()
