// Correctness tests. Exit code 0 means every check passed.
//   test                 unit, fuzz and brute-force tests on small inputs
//   test GRAPH QUERIES   all implementations agree on full distance arrays
#include <cstdio>
#include <random>
#include <set>

#include "algos.hpp"

using namespace pq;

static long checks = 0, failures = 0;
#define CHECK(c, msg)                                        \
    do {                                                     \
        ++checks;                                            \
        if (!(c)) {                                          \
            if (++failures < 20) std::printf("FAIL %s\n", msg); \
        }                                                    \
    } while (0)

// Random push / decrease / pop sequences against std::set. Keys respect the
// monotone rule (never below the last popped key), as required by radix heaps.
template <class Q>
static void fuzz_heap(const char* name, int rounds) {
    std::mt19937 rng(1);
    for (int r = 0; r < rounds; ++r) {
        const u32 n = 1 + rng() % 300;
        const u32 spread = 1u << (rng() % 20);
        Q q;
        q.init(n);
        q.reset();
        std::set<std::pair<u32, u32>> ref;
        std::vector<u32> key(n, INF);
        std::vector<char> in(n, 0), done(n, 0);
        u32 last = 0;
        for (int op = 0; op < 3000; ++op) {
            const unsigned what = rng() % 10;
            const u32 v = rng() % n;
            const u32 k = last + rng() % spread;
            if (what < 4 && !in[v] && !done[v]) {
                q.push(v, k);
                key[v] = k;
                in[v] = 1;
                ref.insert({k, v});
            } else if (what < 7 && in[v] && k < key[v]) {
                ref.erase({key[v], v});
                q.decrease(v, k);
                key[v] = k;
                ref.insert({k, v});
            } else if (what >= 7 && !ref.empty()) {
                Item it = q.pop();
                if constexpr (Q::lazy)
                    while (!in[it.v] || it.key != key[it.v]) it = q.pop();
                CHECK(it.key == ref.begin()->first, name);
                CHECK(in[it.v] && key[it.v] == it.key, name);
                ref.erase({it.key, it.v});
                in[it.v] = 0;
                done[it.v] = 1;
                last = it.key;
            }
        }
        while (!ref.empty()) {
            Item it = q.pop();
            if constexpr (Q::lazy)
                while (!in[it.v] || it.key != key[it.v]) it = q.pop();
            CHECK(it.key == ref.begin()->first, name);
            ref.erase({it.key, it.v});
            in[it.v] = 0;
        }
    }
}

static std::vector<u32> bellman_ford(const Graph& g, u32 s) {
    std::vector<u32> d(g.n, INF);
    d[s] = 0;
    for (bool changed = true; changed;) {
        changed = false;
        for (u32 v = 0; v < g.n; ++v) {
            if (d[v] == INF) continue;
            for (u32 i = g.first[v]; i < g.first[v + 1]; ++i) {
                u32 nd = d[v] + g.arcs[i].w;
                if (nd < d[g.arcs[i].to]) {
                    d[g.arcs[i].to] = nd;
                    changed = true;
                }
            }
        }
    }
    return d;
}

static void brute_force(int graphs) {
    std::mt19937 rng(2);
    for (int t = 0; t < graphs; ++t) {
        const u32 n = 1 + rng() % 60;
        const u32 m = rng() % (6 * n + 1);
        const u32 maxw = (t % 3 == 0) ? 3 : (t % 3 == 1) ? 100 : 1000000;
        std::vector<Edge> es;
        for (u32 i = 0; i < m; ++i)  // parallel arcs, self loops, zero weights
            es.push_back({u32(rng() % n), u32(rng() % n), u32(rng() % maxw)});
        Graph g = build_csr(n, es);
        const u32 s = rng() % n;
        const auto ref = bellman_ford(g, s);
        for (const auto& name : algo_names()) {
            if (name == "bfs") continue;
            Algo a = make_algo(name, g);
            a.run((s + 1) % n);  // a previous query must not leak into the next
            a.run(s);
            CHECK(*a.dist == ref, name.c_str());
        }
    }
}

int main(int argc, char** argv) {
    if (argc == 3) {
        Graph g = load_graph(argv[1]);
        std::mt19937 rng(3);
        std::vector<Algo> algos;
        for (const auto& n : algo_names())
            if (n != "bfs") algos.push_back(make_algo(n, g));
        for (int i = 0; i < std::atoi(argv[2]); ++i) {
            const u32 s = rng() % g.n;
            algos[0].run(s);
            for (std::size_t k = 1; k < algos.size(); ++k) {
                algos[k].run(s);
                CHECK(*algos[k].dist == *algos[0].dist, algo_names()[k].c_str());
            }
        }
    } else {
        fuzz_heap<DaryHeap<2>>("fuzz binary", 300);
        fuzz_heap<DaryHeap<4>>("fuzz 4ary", 300);
        fuzz_heap<DaryHeap<8>>("fuzz 8ary", 300);
        fuzz_heap<DaryHeap<16>>("fuzz 16ary", 300);
        fuzz_heap<LazyBinaryHeap<>>("fuzz lazy-binary", 300);
        fuzz_heap<PairingHeap<>>("fuzz pairing", 300);
        fuzz_heap<PairingHeap<false, true>>("fuzz pairing-mp", 300);
        fuzz_heap<FibonacciHeap<>>("fuzz fibonacci", 300);
        fuzz_heap<FibonacciHeap<false, false>>("fuzz fib-nocascade", 300);
        fuzz_heap<LazyRadixHeap<>>("fuzz radix", 300);
        fuzz_heap<RadixHeapDK<>>("fuzz radix-dk", 300);
        brute_force(3000);
        {   // adversarial family: dist(i) = i and every other arc is a decrease-key
            const u32 n = 200;
            Graph g = generate("gen:adv:200");
            std::vector<u32> dist;
            DaryHeap<2> q;
            q.init(n);
            QueryStats st;
            dijkstra<true>(g, 0, q, dist, &st);
            CHECK(dist == bellman_ford(g, 0), "adv distances");
            CHECK(st.decrease == u64(n - 1) * (n - 2) / 2, "adv decrease count");
        }
    }
    std::printf("%ld checks, %ld failures\n", checks, failures);
    return failures ? 1 : 0;
}
