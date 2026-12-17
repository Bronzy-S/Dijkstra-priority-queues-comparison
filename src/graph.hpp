// CSR graph and loader for DIMACS .gr text files.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace pq {

struct Arc {
    std::uint32_t to;
    std::uint32_t w;
};

struct Graph {
    std::uint32_t n = 0;
    std::vector<std::uint32_t> first;  // size n+1
    std::vector<Arc> arcs;
    std::uint64_t m() const { return arcs.size(); }
};

struct Edge {
    std::uint32_t u, v, w;
};

// Stable counting sort by tail, so the arc order of the file is preserved.
inline Graph build_csr(std::uint32_t n, const std::vector<Edge>& es) {
    Graph g;
    g.n = n;
    g.first.assign(n + 1, 0);
    for (const Edge& e : es) ++g.first[e.u + 1];
    for (std::uint32_t i = 0; i < n; ++i) g.first[i + 1] += g.first[i];
    g.arcs.resize(es.size());
    std::vector<std::uint32_t> at(g.first.begin(), g.first.end() - 1);
    for (const Edge& e : es) g.arcs[at[e.u]++] = {e.v, e.w};
    return g;
}

inline Graph load_gr(const std::string& path) {
    std::FILE* f = std::fopen(path.c_str(), "r");
    if (!f) throw std::runtime_error("cannot open " + path);
    char line[256];
    std::uint32_t n = 0;
    std::uint64_t m = 0;
    std::vector<Edge> es;
    while (std::fgets(line, sizeof line, f)) {
        if (line[0] == 'p') {
            unsigned long long a, b;
            if (std::sscanf(line, "p sp %llu %llu", &a, &b) != 2)
                throw std::runtime_error("bad problem line in " + path);
            n = std::uint32_t(a);
            m = b;
            es.reserve(m);
        } else if (line[0] == 'a') {
            char* p = line + 1;
            unsigned long u = std::strtoul(p, &p, 10);
            unsigned long v = std::strtoul(p, &p, 10);
            unsigned long w = std::strtoul(p, &p, 10);
            if (u < 1 || v < 1 || u > n || v > n || *p == '.')
                throw std::runtime_error("bad arc in " + path + ": " + line);
            es.push_back({std::uint32_t(u - 1), std::uint32_t(v - 1), std::uint32_t(w)});
        }
    }
    std::fclose(f);
    if (es.size() != m) throw std::runtime_error("arc count mismatch in " + path);
    return build_csr(n, es);
}

// Synthetic stress families (not road networks).
//   gen:adv:N       complete DAG built so that EVERY arc causes a decrease-key,
//                   each new key being the smallest in the queue
//   gen:rand:N:D    a random Hamiltonian cycle plus random arcs up to N*D arcs,
//                   weights uniform in [1, 10^6]
inline Graph generate(const std::string& spec) {
    unsigned long long n64 = 0, d = 0;
    std::vector<Edge> es;
    if (std::sscanf(spec.c_str(), "gen:adv:%llu", &n64) == 1) {
        const std::uint32_t n = std::uint32_t(n64);
        const std::uint64_t B = n64 * n64 + 2 * n64;
        if (B >= 0xffffffffULL) throw std::runtime_error("adversarial n too large");
        es.reserve(n64 * (n64 - 1) / 2);
        for (std::uint32_t i = 0; i + 1 < n; ++i) {
            es.push_back({i, i + 1, 1});  // the shortest-path tree: dist(i) = i
            for (std::uint32_t j = i + 2; j < n; ++j) {
                // tentative distance of j after scanning i is B - i*n - j
                const std::uint64_t w = B - std::uint64_t(i) * n - j - i;
                es.push_back({i, j, std::uint32_t(w)});
            }
        }
        return build_csr(n, es);
    }
    if (std::sscanf(spec.c_str(), "gen:rand:%llu:%llu", &n64, &d) == 2) {
        const std::uint32_t n = std::uint32_t(n64);
        std::mt19937_64 rng(777);
        std::vector<std::uint32_t> p(n);
        for (std::uint32_t i = 0; i < n; ++i) p[i] = i;
        std::shuffle(p.begin(), p.end(), rng);
        es.reserve(n64 * d);
        auto w = [&] { return std::uint32_t(1 + rng() % 1000000); };
        for (std::uint32_t i = 0; i < n; ++i) es.push_back({p[i], p[(i + 1) % n], w()});
        while (es.size() < n64 * d) {
            const std::uint32_t u = std::uint32_t(rng() % n), v = std::uint32_t(rng() % n);
            es.push_back({u, v, w()});
        }
        return build_csr(n, es);
    }
    throw std::runtime_error("unknown generator " + spec);
}

inline Graph load_graph(const std::string& s) {
    return s.rfind("gen:", 0) == 0 ? generate(s) : load_gr(s);
}

// Renumber vertices: perm[old] = new.
inline Graph relabel(const Graph& g, const std::vector<std::uint32_t>& perm) {
    std::vector<std::uint32_t> inv(g.n);
    for (std::uint32_t v = 0; v < g.n; ++v) inv[perm[v]] = v;
    Graph h;
    h.n = g.n;
    h.first.assign(g.n + 1, 0);
    h.arcs.reserve(g.m());
    for (std::uint32_t x = 0; x < g.n; ++x) {
        std::uint32_t v = inv[x];
        for (std::uint32_t i = g.first[v]; i < g.first[v + 1]; ++i)
            h.arcs.push_back({perm[g.arcs[i].to], g.arcs[i].w});
        h.first[x + 1] = std::uint32_t(h.arcs.size());
    }
    return h;
}

}  // namespace pq
