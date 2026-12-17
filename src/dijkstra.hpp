// One-to-all Dijkstra, generic over the queue; plus the library baselines.
#pragma once
#include <boost/graph/compressed_sparse_row_graph.hpp>
#include <boost/graph/dijkstra_shortest_paths_no_color_map.hpp>
#include <boost/heap/fibonacci_heap.hpp>
#include <boost/heap/pairing_heap.hpp>
#include <limits>

#include "graph.hpp"
#include "heaps.hpp"

namespace pq {

constexpr u32 INF = std::numeric_limits<u32>::max();

struct QueryStats {
    u64 push = 0, pop = 0, decrease = 0, stale = 0, relax = 0, max_size = 0, sum_size = 0;
};

// For queues with decrease-key, dist[v]==INF means "never queued".
template <bool Count, class Queue>
void dijkstra(const Graph& g, u32 s, Queue& q, std::vector<u32>& dist, QueryStats* st = nullptr) {
    dist.assign(g.n, INF);
    q.reset();
    dist[s] = 0;
    q.push(s, 0);
    u64 size = 1;
    if constexpr (Count) { ++st->push; st->max_size = std::max<u64>(st->max_size, 1); }
    while (!q.empty()) {
        Item it = q.pop();
        if constexpr (Count) { st->sum_size += size; --size; ++st->pop; }
        if constexpr (Queue::lazy) {
            if (it.key != dist[it.v]) {
                if constexpr (Count) ++st->stale;
                continue;
            }
        }
        const u32 d = it.key;
        const u32 end = g.first[it.v + 1];
        for (u32 i = g.first[it.v]; i < end; ++i) {
            const Arc a = g.arcs[i];
            const u32 nd = d + a.w;
            const u32 old = dist[a.to];
            if constexpr (Count) ++st->relax;
            if (nd < old) {
                dist[a.to] = nd;
                if constexpr (Queue::lazy) {
                    q.push(a.to, nd);
                    if constexpr (Count) { ++st->push; ++size; }
                } else if (old == INF) {
                    q.push(a.to, nd);
                    if constexpr (Count) { ++st->push; ++size; }
                } else {
                    q.decrease(a.to, nd);
                    if constexpr (Count) ++st->decrease;
                }
                if constexpr (Count) st->max_size = std::max(st->max_size, size);
            }
        }
    }
}

// Breadth-first search: the machine-independent yardstick used by the 9th
// DIMACS Challenge (same graph access pattern, no priority queue).
inline void bfs(const Graph& g, u32 s, std::vector<u32>& queue, std::vector<u32>& level) {
    level.assign(g.n, INF);
    queue.resize(g.n);
    level[s] = 0;
    queue[0] = s;
    u32 head = 0, tail = 1;
    while (head < tail) {
        u32 v = queue[head++];
        for (u32 i = g.first[v]; i < g.first[v + 1]; ++i) {
            u32 t = g.arcs[i].to;
            if (level[t] == INF) {
                level[t] = level[v] + 1;
                queue[tail++] = t;
            }
        }
    }
}

// ------------------------------------------------- Boost.Heap (node based)
template <template <class...> class BoostHeap>
class BoostHeapQueue {
    struct Greater {
        bool operator()(const Item& a, const Item& b) const { return a.key > b.key; }
    };
    using H = BoostHeap<Item, boost::heap::compare<Greater>>;
    H h_;
    std::vector<typename H::handle_type> handle_;

public:
    static constexpr bool lazy = false;
    void init(u32 n) { handle_.resize(n); }
    void reset() { h_.clear(); }
    bool empty() const { return h_.empty(); }
    void push(u32 v, u32 key) { handle_[v] = h_.push({key, v}); }
    // Max-heap with inverted order: a smaller key is a priority *increase*.
    void decrease(u32 v, u32 key) { h_.increase(handle_[v], {key, v}); }
    Item pop() {
        Item t = h_.top();
        h_.pop();
        return t;
    }
};
using BoostFibonacci = BoostHeapQueue<boost::heap::fibonacci_heap>;
using BoostPairing = BoostHeapQueue<boost::heap::pairing_heap>;

// ------------------------------------------------ Boost Graph Library
using BglGraph = boost::compressed_sparse_row_graph<boost::directedS, boost::no_property,
                                                    boost::property<boost::edge_weight_t, u32>,
                                                    boost::no_property, u32, u32>;

inline BglGraph to_bgl(const Graph& g) {
    std::vector<std::pair<u32, u32>> es;
    std::vector<boost::property<boost::edge_weight_t, u32>> ws;
    es.reserve(g.m());
    ws.reserve(g.m());
    for (u32 v = 0; v < g.n; ++v)
        for (u32 i = g.first[v]; i < g.first[v + 1]; ++i) {
            es.emplace_back(v, g.arcs[i].to);
            ws.emplace_back(g.arcs[i].w);
        }
    return BglGraph(boost::edges_are_sorted, es.begin(), es.end(), ws.begin(), g.n);
}

inline void bgl_dijkstra(const BglGraph& g, u32 s, std::vector<u32>& dist) {
    dist.resize(num_vertices(g));
    auto idx = get(boost::vertex_index, g);
    boost::dijkstra_shortest_paths_no_color_map(
        g, s,
        boost::distance_map(boost::make_iterator_property_map(dist.begin(), idx))
            .weight_map(get(boost::edge_weight, g))
            .distance_inf(INF));
}

}  // namespace pq
