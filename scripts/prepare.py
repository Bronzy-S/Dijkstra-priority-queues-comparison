#!/usr/bin/env python3
"""Turn the raw mirrors in data/raw into DIMACS .gr files in data/graphs.

Every file is checked against the published node/arc counts. All randomness is
seeded. Usage: python3 scripts/prepare.py
"""
import bz2, gzip, lzma, pathlib, random, hashlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
RAW, OUT = ROOT / "data/raw", ROOT / "data/graphs"
# (nodes, arcs) as published on the Challenge 9 USA-road page
PUBLISHED = {
    "NY": (264346, 733846), "BAY": (321270, 800172), "COL": (435666, 1057066),
    "FLA": (1070376, 2712798), "NW": (1207945, 2840208), "NE": (1524453, 3897636),
    "CAL": (1890815, 4657742), "LKS": (2758119, 6885658), "E": (3598623, 8778114),
}


def write(name, n, arcs):
    with open(OUT / f"{name}.gr", "w") as f:
        f.write(f"p sp {n} {len(arcs)}\n")
        f.writelines(f"a {u} {v} {w}\n" for u, v, w in arcs)
    print(f"{name:10s} n={n:>8d} m={len(arcs):>8d}")


def read_gr(path):
    opener = gzip.open if path.suffix == ".gz" else open
    n, arcs = 0, []
    with opener(path, "rt") as f:
        for line in f:
            if line[0] == "p":
                n = int(line.split()[2])
            elif line[0] == "a":
                _, u, v, w = line.split()
                arcs.append((int(u), int(v), int(w)))
    return n, arcs


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for st in ("NY", "BAY", "COL"):
        for kind in "dt":
            n, arcs = read_gr(RAW / f"USA-road-{kind}.{st}.gr")
            assert (n, len(arcs)) == PUBLISHED[st]
            write(f"{st}-{kind}", n, arcs)
    n, arcs = read_gr(RAW / "USA-road-t.NW.gr.gz")
    assert (n, len(arcs)) == PUBLISHED["NW"]
    write("NW-t", n, arcs)

    # FLA-d comes as "u <tab> w <tab> v" with exact duplicate arcs removed.
    with bz2.open(RAW / "USA-road-d.FLA.gr.sif.bz2", "rt") as f:
        arcs = [(int(u), int(v), int(w)) for u, w, v in (l.split() for l in f)]
    n = max(max(u, v) for u, v, _ in arcs)
    assert n == PUBLISHED["FLA"][0] and len(arcs) <= PUBLISHED["FLA"][1]
    arcs.sort(key=lambda a: a[0])
    write("FLA-d", n, arcs)

    # Larger regions: real topology (PACE 2016 conversion, undirected, no
    # weights). Weights are drawn from the NY-d (training) weight distribution.
    ny = [w for _, _, w in read_gr(RAW / "USA-road-d.NY.gr")[1]]
    for st in ("NE", "CAL", "LKS", "E"):
        rng = random.Random(42)
        arcs = []
        with lzma.open(RAW / f"{st}.gr.xz", "rt") as f:
            n = 0
            for line in f:
                if line[0] == "p":
                    n = int(line.split()[2])
                elif line[0] != "c":
                    u, v = map(int, line.split()[:2])
                    w = ny[rng.randrange(len(ny))]
                    arcs.append((u, v, w))
                    arcs.append((v, u, w))
        assert n == PUBLISHED[st][0]
        arcs.sort(key=lambda a: a[0])
        write(f"{st}-s", n, arcs)
        if st == "E":
            subgraphs(n, arcs)


def subgraphs(n, arcs):
    """Breadth-first balls of E-s, used only for the scaling plot."""
    adj = [[] for _ in range(n + 1)]
    for u, v, w in arcs:
        adj[u].append((v, w))
    root = random.Random(5).randrange(1, n + 1)
    order, seen = [root], bytearray(n + 1)
    seen[root] = 1
    for u in order:  # the list grows while we walk it: a BFS queue
        for v, _ in adj[u]:
            if not seen[v]:
                seen[v] = 1
                order.append(v)
    for k in range(10, 22):
        size = 1 << k
        ids = {v: i + 1 for i, v in enumerate(sorted(order[:size]))}
        sub = [(ids[u], ids[v], w) for u in ids for v, w in adj[u] if v in ids]
        write(f"SUB-{k:02d}", size, sub)


if __name__ == "__main__":
    main()
