// Registry: one name per competitor, one place that lists them all.
#pragma once
#include <functional>
#include <map>
#include <memory>
#include <string>

#include "dijkstra.hpp"

namespace pq {

struct Algo {
    std::function<void(u32 source)> run;  // one query; result left in *dist
    std::vector<u32>* dist;
    std::shared_ptr<void> state;
};

template <class Q>
Algo make_queue_algo(const Graph& g) {
    struct S {
        Q q;
        std::vector<u32> dist;
    };
    auto s = std::make_shared<S>();
    s->q.init(g.n);
    s->dist.assign(g.n, INF);
    S* p = s.get();
    return {[p, &g](u32 src) { dijkstra<false>(g, src, p->q, p->dist); }, &p->dist, s};
}

// Names: the order here is the order used in tables.
inline const std::vector<std::string>& algo_names() {
    static const std::vector<std::string> names = {
        "binary",      "4ary",       "8ary",          "16ary",       "lazy-binary",
        "pairing",     "pairing-mp", "fibonacci",     "fib-nocascade",
        "radix",       "radix-dk",   "bgl",           "boost-pairing", "boost-fib", "bfs"};
    return names;
}

inline Algo make_algo(const std::string& name, const Graph& g) {
    if (name == "binary") return make_queue_algo<DaryHeap<2>>(g);
    if (name == "4ary") return make_queue_algo<DaryHeap<4>>(g);
    if (name == "8ary") return make_queue_algo<DaryHeap<8>>(g);
    if (name == "16ary") return make_queue_algo<DaryHeap<16>>(g);
    if (name == "lazy-binary") return make_queue_algo<LazyBinaryHeap<>>(g);
    if (name == "pairing") return make_queue_algo<PairingHeap<>>(g);
    if (name == "pairing-mp") return make_queue_algo<PairingHeap<false, true>>(g);
    if (name == "fibonacci") return make_queue_algo<FibonacciHeap<>>(g);
    if (name == "fib-nocascade") return make_queue_algo<FibonacciHeap<false, false>>(g);
    if (name == "radix") return make_queue_algo<LazyRadixHeap<>>(g);
    if (name == "radix-dk") return make_queue_algo<RadixHeapDK<>>(g);
    if (name == "boost-pairing") return make_queue_algo<BoostPairing>(g);
    if (name == "boost-fib") return make_queue_algo<BoostFibonacci>(g);
    if (name == "bgl") {
        struct S {
            BglGraph g;
            std::vector<u32> dist;
        };
        auto s = std::make_shared<S>(S{to_bgl(g), std::vector<u32>(g.n)});
        S* p = s.get();
        return {[p](u32 src) { bgl_dijkstra(p->g, src, p->dist); }, &p->dist, s};
    }
    if (name == "bfs") {
        struct S {
            std::vector<u32> queue, level;
        };
        auto s = std::make_shared<S>();
        S* p = s.get();
        return {[p, &g](u32 src) { bfs(g, src, p->queue, p->level); }, &p->level, s};
    }
    throw std::runtime_error("unknown algorithm " + name);
}

}  // namespace pq
