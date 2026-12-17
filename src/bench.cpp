// Benchmark driver. Parsing and graph construction are never timed.
//
//   bench time  GRAPH QUERIES REPS ALGO,ALGO,... [order] [seed]
//   bench stats GRAPH QUERIES                    [order] [seed]
//   bench cg    GRAPH QUERIES ALGO               (run under cachegrind)
//   bench sum   GRAPH SSFILE ALGO                DIMACS checksum per source
//   bench ss    GRAPH QUERIES                    print the query sources (.ss)
//
// order is one of: file (default), random, dfs
#include <valgrind/cachegrind.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <random>
#include <sstream>

#include "algos.hpp"

using namespace pq;
using Clock = std::chrono::steady_clock;

static std::vector<u32> make_order(const Graph& g, const std::string& order) {
    std::vector<u32> perm(g.n);
    std::iota(perm.begin(), perm.end(), 0u);
    if (order == "random") {
        std::mt19937_64 rng(12345);
        std::shuffle(perm.begin(), perm.end(), rng);
    } else if (order == "dfs") {
        std::vector<char> seen(g.n, 0);
        std::vector<u32> st;
        u32 next = 0;
        for (u32 r = 0; r < g.n; ++r) {
            if (seen[r]) continue;
            st.push_back(r);
            while (!st.empty()) {
                u32 v = st.back();
                st.pop_back();
                if (seen[v]) continue;
                seen[v] = 1;
                perm[v] = next++;
                for (u32 i = g.first[v + 1]; i > g.first[v]; --i)
                    if (!seen[g.arcs[i - 1].to]) st.push_back(g.arcs[i - 1].to);
            }
        }
    }
    return perm;
}

// Sources are chosen in the original numbering, so every vertex order answers
// the same queries. Modulo (not uniform_int_distribution) keeps them portable.
static bool g_fixed_source = false;

static std::vector<u32> make_sources(u32 n, int q, u64 seed) {
    std::vector<u32> s(q);
    if (g_fixed_source) return s;  // adversarial family is defined from vertex 0
    std::mt19937_64 rng(seed);
    for (u32& x : s) x = u32(rng() % n);
    return s;
}

static std::vector<std::string> split(const std::string& s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, ',');) out.push_back(t);
    return out;
}

template <class Q>
static void stats_one(const char* name, const Graph& g, const std::vector<u32>& src) {
    Q q;
    q.init(g.n);
    std::vector<u32> dist;
    QueryStats st;
    g_work = {};
    for (u32 s : src) dijkstra<true>(g, s, q, dist, &st);
    double k = double(src.size());
    std::printf("%s,%u,%llu,%.1f,%.1f,%.1f,%.1f,%llu,%.1f,%.1f,%.1f\n", name, g.n,
                (unsigned long long)g.m(), st.push / k, st.pop / k, st.decrease / k, st.stale / k,
                (unsigned long long)st.max_size, double(st.sum_size) / double(st.pop),
                g_work.cmp / k, g_work.step / k);
}

int main(int argc, char** argv) try {
    if (argc < 4) {
        std::fprintf(stderr, "usage: see header of bench.cpp\n");
        return 2;
    }
    const std::string mode = argv[1];
    Graph g = load_graph(argv[2]);
    g_fixed_source = std::strncmp(argv[2], "gen:adv:", 8) == 0;

    if (mode == "sum") {
        Algo a = make_algo(argv[4], g);
        std::FILE* f = std::fopen(argv[3], "r");
        if (!f) throw std::runtime_error("cannot open source file");
        char line[128];
        while (std::fgets(line, sizeof line, f)) {
            if (line[0] != 's') continue;
            u32 s = u32(std::strtoul(line + 1, nullptr, 10)) - 1;
            a.run(s);
            u64 sum = 0;
            for (u32 d : *a.dist)
                if (d != INF) sum = (sum + d) % (u64(1) << 62);
            std::printf("d %llu\n", (unsigned long long)sum);
        }
        return 0;
    }

    const int Q = std::atoi(argv[3]);
    const u64 seed_default = 20261214;

    if (mode == "ss") {
        std::printf("p aux sp ss %d\n", Q);
        for (u32 x : make_sources(g.n, Q, seed_default)) std::printf("s %u\n", x + 1);
    } else if (mode == "time") {
        const int reps = std::atoi(argv[4]);
        const auto names = split(argv[5]);
        const std::string order = argc > 6 ? argv[6] : "file";
        const u64 seed = argc > 7 ? std::strtoull(argv[7], nullptr, 10) : seed_default;
        auto src = make_sources(g.n, Q, seed);
        if (order != "file") {
            auto perm = make_order(g, order);
            for (u32& s : src) s = perm[s];
            g = relabel(g, perm);
        }
        std::vector<Algo> algos;
        for (auto& n : names) algos.push_back(make_algo(n, g));
        for (auto& a : algos)
            for (u32 s : src) a.run(s);  // warm-up pass, not recorded
        std::vector<std::size_t> ix(algos.size());
        std::iota(ix.begin(), ix.end(), 0u);
        std::mt19937 shuffle_rng(7);
        for (int r = 0; r < reps; ++r) {
            std::shuffle(ix.begin(), ix.end(), shuffle_rng);  // spread drift over all
            for (std::size_t i : ix) {
                auto t0 = Clock::now();
                for (u32 s : src) algos[i].run(s);
                auto t1 = Clock::now();
                double ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / Q;
                std::printf("%s,%u,%llu,%d,%.6f\n", names[i].c_str(), g.n,
                            (unsigned long long)g.m(), r, ms);
            }
        }
    } else if (mode == "stats") {
        const std::string order = argc > 4 ? argv[4] : "file";
        auto src = make_sources(g.n, Q, seed_default);
        stats_one<DaryHeap<2, true>>("binary", g, src);
        stats_one<DaryHeap<4, true>>("4ary", g, src);
        stats_one<LazyBinaryHeap<true>>("lazy-binary", g, src);
        stats_one<PairingHeap<true>>("pairing", g, src);
        stats_one<FibonacciHeap<true>>("fibonacci", g, src);
        stats_one<FibonacciHeap<true, false>>("fib-nocascade", g, src);
        stats_one<LazyRadixHeap<true>>("radix", g, src);
        stats_one<RadixHeapDK<true>>("radix-dk", g, src);
    } else if (mode == "cg") {
        auto src = make_sources(g.n, Q, seed_default);
        Algo a = make_algo(argv[4], g);
        a.run(src[0]);
        CACHEGRIND_START_INSTRUMENTATION;
        for (u32 s : src) a.run(s);
        CACHEGRIND_STOP_INSTRUMENTATION;
    } else {
        throw std::runtime_error("unknown mode");
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
