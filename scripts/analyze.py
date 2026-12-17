#!/usr/bin/env python3
"""Build every table, figure and test in the paper from results/*.csv.

Output: paper/gen/*.tex, paper/fig/*.pdf, results/summary.txt
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = pathlib.Path(__file__).resolve().parent.parent
R, GEN, FIG = ROOT / "results", ROOT / "paper/gen", ROOT / "paper/fig"
GEN.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

REAL = ["BAY-d", "BAY-t", "COL-d", "COL-t", "FLA-d", "NW-t"]
SYNW = ["NE-s", "CAL-s", "LKS-s", "E-s"]
HELD = REAL + SYNW
LABEL = {"binary": "Binary", "4ary": "4-ary", "8ary": "8-ary", "16ary": "16-ary",
         "lazy-binary": "Lazy bin.", "pairing": "Pairing", "pairing-mp": "Pair.\\ multi",
         "fibonacci": "Fibonacci", "fib-nocascade": "Fib.\\ no casc.", "radix": "Radix",
         "radix-dk": "Radix-DK", "bgl": "BGL", "boost-pairing": "Boost pair.",
         "boost-fib": "Boost Fib.", "mlb": "DIMACS", "bfs": "BFS"}
# line style per competitor: colour and marker, so plots survive greyscale
STYLE = {"binary": ("#1f77b4", "o"), "4ary": ("#ff7f0e", "s"), "lazy-binary": ("#8c564b", "v"),
         "pairing": ("#2ca02c", "^"), "fibonacci": ("#d62728", "D"), "radix": ("#9467bd", "P"),
         "radix-dk": ("#e377c2", "X"), "boost-fib": ("#7f7f7f", "*"),
         "boost-pairing": ("#bcbd22", "<"), "bfs": ("#000000", ".")}

summary = []


def say(*a):
    line = " ".join(str(x) for x in a)
    summary.append(line)
    print(line)


def medians(name):
    df = pd.read_csv(R / name)
    keys = [k for k in ("instance", "order", "algo") if k in df]
    g = df.groupby(keys).ms
    out = g.median().to_frame("ms")
    out["iqr"] = (g.quantile(.75) - g.quantile(.25)) / out.ms
    out["n"] = df.groupby(keys).n.first() if "n" in df else np.nan
    return out.reset_index()


def gmean(x):
    return float(np.exp(np.log(np.asarray(x, float)).mean()))


def table(name, spec, header, rows):
    body = "\n".join(" & ".join(r) + r" \\" for r in rows)
    (GEN / name).write_text(
        "\\begin{tabular}{%s}\n\\toprule\n%s \\\\\n\\midrule\n%s\n\\bottomrule\n\\end{tabular}\n"
        % (spec, " & ".join(header), body))


def fmt(x):
    return f"{x:.0f}" if x >= 100 else f"{x:.1f}" if x >= 10 else f"{x:.2f}"


def holm(p):
    order = np.argsort(p)
    adj, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        adj[i] = running
    return adj


def tuning():
    t = medians("tune.csv").pivot(index="instance", columns="algo", values="ms")
    score = {a: gmean(t[a]) for a in t.columns}
    groups = {"d-ary arity": ["binary", "4ary", "8ary", "16ary"],
              "binary decrease-key vs lazy": ["binary", "lazy-binary"],
              "pairing merge": ["pairing", "pairing-mp"],
              "Fibonacci cascading": ["fibonacci", "fib-nocascade"],
              "radix decrease-key": ["radix", "radix-dk"]}
    chosen = {}
    rows = []
    for g, names in groups.items():
        best = min(names, key=score.get)
        chosen[g] = best
        for a in names:
            v = f"{score[a] / score[best]:.3f}"
            rows.append([g if a == names[0] else "", LABEL[a],
                         "\\textbf{%s}" % v if a == best else v])
        say("tuning:", g, "->", best, {a: round(score[a] / score[best], 3) for a in names})
    table("tuning.tex", "llr", ["Choice", "Variant", "rel.\\ time"], rows)
    return chosen


def main_results(chosen):
    m = medians("main.csv")
    say("main: median IQR/median %.3f, max %.3f" % (m.iqr.median(), m.iqr.max()))
    w = m.pivot(index="instance", columns="algo", values="ms")
    mlb = medians("mlb.csv").set_index("instance").ms
    w["mlb"] = mlb.reindex(w.index)
    w = w.loc[[i for i in HELD if i in w.index]]
    w.to_csv(R / "main_medians.csv")
    dary = chosen["d-ary arity"]
    if dary == "binary":
        dary = "4ary"
    comp = [dary, "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk", "boost-fib", "mlb"]

    # paired tests against the textbook binary heap, Holm-corrected per instance set
    marks = {}
    rows = []
    for setname, insts in (("real", REAL), ("all", HELD)):
        x = w.loc[[i for i in insts if i in w.index]]
        pairs = [(a, "binary") for a in comp] + [("fibonacci", "pairing"), ("fibonacci", "radix")]
        p = [wilcoxon(x[a], x[b], method="exact").pvalue for a, b in pairs]
        adj = holm(np.array(p))
        for (a, b), raw, q in zip(pairs, p, adj):
            ratio = gmean(x[a] / x[b])
            wins = int((x[a] < x[b]).sum())
            rows.append([setname, f"{LABEL[a]} / {LABEL[b]}", f"{ratio:.2f}",
                         f"{wins}/{len(x)}", f"{raw:.4f}", f"{q:.4f}"])
            say(f"test[{setname}] {a} vs {b}: ratio {ratio:.3f} wins {wins}/{len(x)} "
                f"p={raw:.4f} holm={q:.4f}")
            if setname == "all" and b == "binary" and q < 0.05:
                marks[a] = "$^{\\blacktriangle}$" if ratio < 1 else "$^{\\triangledown}$"
    table("tests.tex", "llrrrr",
          ["Set", "Pair (A / B)", "time A/B", "A wins", "$p$", "$p_{\\mathrm{Holm}}$"], rows)

    cols = ["binary"] + comp + ["bfs"]
    rows = []
    for i, r in w.iterrows():
        best = min(r[c] for c in cols if c != "bfs")
        rows.append([i] + ["\\textbf{%s}" % fmt(r[c]) if r[c] == best else fmt(r[c]) for c in cols])
    for setname, insts in (("gm real", REAL), ("gm all", HELD)):
        x = w.loc[[i for i in insts if i in w.index]]
        g = {c: gmean(x[c] / x["binary"]) for c in cols}
        best = min(g[c] for c in cols if c != "bfs")
        rows.append([setname + " (rel.)"] +
                    [("\\textbf{%.2f}" % g[c] if g[c] == best else "%.2f" % g[c])
                     + (marks.get(c, "") if setname == "gm all" else "") for c in cols])
        say(setname, {c: round(g[c], 3) for c in cols})
    table("main.tex", "l" + "r" * len(cols), ["Instance"] + [LABEL[c] for c in cols], rows)

    # other library baselines, relative to our binary heap
    rows = []
    for a in ["8ary", "16ary", "pairing-mp", "fib-nocascade", "bgl", "boost-pairing", "boost-fib"]:
        rr, ra = gmean(w.loc[REAL, a] / w.loc[REAL, "binary"]), gmean(w[a] / w["binary"])
        rows.append([LABEL[a], f"{rr:.2f}", f"{ra:.2f}"])
        say(f"other {a}: real {rr:.3f} all {ra:.3f}")
    table("others.tex", "lrr", ["Variant (time / Binary)", "real weights", "all held-out"], rows)

    # performance profile over held-out instances
    cand = ["binary", "4ary", "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk", "boost-fib"]
    ratio = w[cand].div(w[cand].min(axis=1), axis=0)
    taus = np.linspace(1, float(ratio.max().max()) * 1.02, 600)
    plt.figure(figsize=(5.6, 3.0))
    for a in cand:
        c, mk = STYLE[a]
        plt.plot(taus, [(ratio[a] <= t).mean() for t in taus], color=c, marker=mk,
                 markevery=60, ms=4, label=LABEL[a].replace("\\", ""))
    plt.xlabel(r"time / best time on the instance ($\tau$)")
    plt.ylabel("fraction of instances")
    plt.legend(fontsize=7, loc="lower right", ncol=2)
    plt.tight_layout()
    plt.savefig(FIG / "profile.pdf")
    plt.close()


def lines(ax, frame, x, algos):
    for a in algos:
        s = frame[frame.algo == a].sort_values(x)
        if len(s):
            c, mk = STYLE[a]
            ax.plot(s[x], s["y"], color=c, marker=mk, ms=4, lw=1.1, label=LABEL[a].replace("\\", ""))


def scaling():
    s = medians("scaling.csv")
    s["y"] = s.ms
    algos = ["binary", "4ary", "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk",
             "boost-fib", "bfs"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 2.9))
    lines(a, s, "n", algos)
    a.set(xscale="log", yscale="log", xlabel="vertices $n$", ylabel="time per query (ms)")
    s["y"] = s.ms * 1e6 / s.n
    lines(b, s, "n", algos)
    b.set(xscale="log", xlabel="vertices $n$", ylabel="time per vertex (ns)")
    a.legend(fontsize=6)
    plt.tight_layout()
    plt.savefig(FIG / "scaling.pdf")
    plt.close()
    rows = []
    for al in algos:
        t = s[s.algo == al].sort_values("n")
        k = np.polyfit(np.log(t.n), np.log(t.ms), 1)[0]
        lo = t[t.n <= 2 ** 15]
        hi = t[t.n >= 2 ** 16]
        k1 = np.polyfit(np.log(lo.n), np.log(lo.ms), 1)[0]
        k2 = np.polyfit(np.log(hi.n), np.log(hi.ms), 1)[0]
        rows.append([LABEL[al], f"{k:.3f}", f"{k1:.3f}", f"{k2:.3f}"])
        say(f"exponent {al}: all {k:.3f} small {k1:.3f} large {k2:.3f}")
    table("exponents.tex", "lrrr",
          ["Queue", "all sizes", "$n\\le 2^{15}$", "$n\\ge 2^{16}$"], rows)


def synth():
    s = medians("synth.csv")
    algos = ["binary", "4ary", "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk",
             "boost-fib", "boost-pairing"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 2.9))
    for ax, prefix, xlabel in ((a, "rand-", "average out-degree $m/n$"),
                               (b, "adv-", "vertices $n$ (complete DAG)")):
        t = s[s.instance.str.startswith(prefix)].copy()
        t["x"] = t.instance.str.split("-").str[1].astype(int)
        base = t[t.algo == "binary"].set_index("x").ms
        t["y"] = t.ms / t.x.map(base)
        lines(ax, t, "x", algos)
        ax.set(xscale="log", yscale="log", xlabel=xlabel, ylabel="time / binary heap")
        ax.axhline(1, color="k", lw=.5, ls=":")
        for x, grp in t.groupby("x"):
            r = grp.set_index("algo").y
            say(prefix + str(x), {k: round(float(v), 3) for k, v in r.items()})
    b.set_xticks([1000, 2000, 4000, 8000], ["1000", "2000", "4000", "8000"])
    b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    h, l = a.get_legend_handles_labels()
    fig.legend(h, l, fontsize=6.5, ncol=5, loc="lower center")
    plt.tight_layout(rect=(0, .14, 1, 1))
    plt.savefig(FIG / "synth.pdf")
    plt.close()


def stats():
    s = pd.read_csv(R / "stats.csv")
    s.loc[:, "work"] = (s.cmp + s.steps) / s["pop"]
    b = s[s.algo == "binary"].set_index("instance")
    rows = []
    for i in HELD + ["adv-4000", "rand-2", "rand-8", "rand-32", "rand-128"]:
        if i not in b.index:
            continue
        r = b.loc[i]
        x = s[s.instance == i].set_index("algo")
        rows.append([i, f"{r.n / 1e3:.0f}k", f"{r.m / r.n:.2f}", f"{r.decrease / r['pop']:.3f}",
                     f"{int(r.max_size)}", f"{r.avg_size:.0f}",
                     f"{x.loc['binary', 'cmp'] / r['pop']:.1f}",
                     f"{x.loc['fibonacci', 'cmp'] / r['pop']:.1f}",
                     f"{x.loc['pairing', 'cmp'] / r['pop']:.1f}",
                     f"{x.loc['radix', 'cmp'] / r['pop']:.1f}"])
        say(f"stats {i}: dk/pop {r.decrease / r['pop']:.3f} max {r.max_size} avg {r.avg_size:.0f} "
            + "cmp/pop " + str({a: round(float(x.loc[a, 'cmp'] / x.loc[a, 'pop']), 1) for a in x.index})
            + " steps/pop " + str({a: round(float(x.loc[a, 'steps'] / x.loc[a, 'pop']), 1) for a in x.index}))
    table("stats.tex", "lrrrrrrrrr",
          ["Instance", "$n$", "$m/n$", "DK/pop", "max $Q$", "avg $Q$",
           "Bin.", "Fib.", "Pair.", "Radix"], rows)


def cache():
    c = pd.read_csv(R / "cache.csv")
    rows = []
    for a in c.algo.unique():
        r = [LABEL[a]]
        for i in ("COL-d", "FLA-d"):
            x = c[(c.instance == i) & (c.algo == a)].iloc[0]
            r += [f"{x.instr / 1e6:.0f}", f"{x.d1miss / 1e6:.2f}", f"{x.llmiss / 1e6:.3f}"]
            say(f"cache {i} {a}: instr {x.instr / 1e6:.1f}M d1 {x.d1miss / 1e6:.3f}M ll {x.llmiss / 1e6:.3f}M")
        rows.append(r)
    table("cache.tex", "lrrrrrr",
          ["", "\\multicolumn{3}{c}{COL-d (M per query)}", "\\multicolumn{3}{c}{FLA-d (M per query)}"],
          [["Queue", "instr.", "L1d miss", "L2 miss", "instr.", "L1d miss", "L2 miss"]] + rows)


def order():
    o = medians("order.csv")
    w = o.pivot_table(index=["instance", "algo"], columns="order", values="ms")
    rows = []
    for a in ["binary", "4ary", "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk",
              "boost-fib", "bfs"]:
        r = [LABEL[a]]
        for i in ("COL-d", "FLA-d", "E-s"):
            x = w.loc[(i, a)]
            r += [fmt(x["file"]), f"{x['random'] / x['file']:.2f}", f"{x['dfs'] / x['file']:.2f}"]
            say(f"order {i} {a}: file {x['file']:.2f} random x{x['random'] / x['file']:.2f} "
                f"dfs x{x['dfs'] / x['file']:.2f}")
        rows.append(r)
    table("order.tex", "l" + "rrr" * 3,
          ["", "\\multicolumn{3}{c}{COL-d}", "\\multicolumn{3}{c}{FLA-d}", "\\multicolumn{3}{c}{E-s}"],
          [["Queue"] + ["ms", "rnd", "dfs"] * 3] + rows)


def groups():
    """Held-out results by instance type (geometric means of time ratios)."""
    w = pd.read_csv(R / "main_medians.csv").set_index("instance")
    sets = [("distance weights", ["BAY-d", "COL-d", "FLA-d"]),
            ("travel-time weights", ["BAY-t", "COL-t", "NW-t"]),
            ("synthetic weights, large", SYNW)]
    cols = ["4ary", "lazy-binary", "pairing", "fibonacci", "radix", "radix-dk", "mlb"]
    rows = []
    for name, insts in sets:
        vals = [gmean(w.loc[insts, c] / w.loc[insts, "binary"]) for c in cols]
        rows.append([name] + [f"{v:.2f}" for v in vals])
        say(f"group {name}: " + str({c: round(v, 3) for c, v in zip(cols, vals)}))
    table("groups.tex", "l" + "r" * len(cols), ["Group (time / Binary)"] + [LABEL[c] for c in cols], rows)


# Milliseconds from Table 5 of Chen et al., UTCS TR-07-54 (distance weights,
# 3.06 GHz Xeon, g++ 3.3.4 -O3): decrease-key-free binary, pairing, DIMACS.
CHEN07 = {"NY-d": (104, 156, 82), "BAY-d": (120, 179, 94),
          "COL-d": (171, 242, 137), "FLA-d": (441, 612, 353)}


def published():
    w = pd.read_csv(R / "main_medians.csv").set_index("instance")
    tune = medians("tune.csv").pivot(index="instance", columns="algo", values="ms")
    mlb = medians("mlb.csv").set_index("instance").ms
    rows = []
    for i, (b, p, d) in CHEN07.items():
        src = w if i in w.index else tune  # NY is a training instance
        ob, op, od = src.loc[i, "lazy-binary"], src.loc[i, "pairing"], mlb[i]
        rows.append([i, f"{b}", f"{ob:.1f}", f"{p / b:.2f}", f"{op / ob:.2f}",
                     f"{d / b:.2f}", f"{od / ob:.2f}"])
        say(f"published {i}: theirs pair/bin {p / b:.2f} dimacs/bin {d / b:.2f}; "
            f"ours {op / ob:.2f} {od / ob:.2f}; speed-up {b / ob:.1f}")
    table("published.tex", "lrrrrrr",
          ["", "\\multicolumn{2}{c}{lazy bin. (ms)}", "\\multicolumn{2}{c}{pairing / bin.}",
           "\\multicolumn{2}{c}{DIMACS / bin.}"],
          [["Instance"] + ["2007", "ours"] * 3] + rows)


if __name__ == "__main__":
    chosen = None
    steps = [("tune.csv", None), ("main.csv", None), ("scaling.csv", scaling),
             ("synth.csv", synth), ("stats.csv", stats), ("cache.csv", cache), ("order.csv", order)]
    for name, fn in steps:
        if not (R / name).exists():
            say("missing", name, "- skipped")
            continue
        if name == "tune.csv":
            chosen = tuning()
        elif name == "main.csv":
            main_results(chosen)
        else:
            fn()
    groups()
    published()
    (R / "summary.txt").write_text("\n".join(summary) + "\n")
