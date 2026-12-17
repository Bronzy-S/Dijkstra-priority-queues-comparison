// Priority queues keyed by vertex id (0..n-1) with 32-bit integer keys.
//
// Common interface:
//   void init(n)            allocate for n vertices (not timed)
//   void reset()            make empty before a query
//   bool empty()
//   void push(v, key)       v must not be in the queue (lazy queues: any v)
//   void decrease(v, key)   v is in the queue, key is strictly smaller
//   Item pop()              remove and return a minimum item
//   static constexpr bool lazy   true: no decrease(); duplicates are pushed
//
// Template parameter C switches on operation counting (used only in the
// separate statistics run, never in timed runs).
#pragma once
#include <algorithm>
#include <bit>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

namespace pq {

using u32 = std::uint32_t;
using u64 = std::uint64_t;
constexpr u32 NIL = 0xffffffffu;

struct Item {
    u32 key;
    u32 v;
};

// Elementary work: key comparisons and structural steps (element moves in
// array heaps, links and cuts in pointer heaps, item moves in radix heaps).
struct Work {
    u64 cmp = 0;
    u64 step = 0;
};
inline Work g_work;

#define PQ_CMP(n)  do { if constexpr (C) g_work.cmp += (n); } while (0)
#define PQ_STEP(n) do { if constexpr (C) g_work.step += (n); } while (0)

// ---------------------------------------------------------------- d-ary heap
template <unsigned D, bool C = false>
class DaryHeap {
    std::vector<Item> a_;
    std::vector<u32> pos_;
    u32 size_ = 0;

    void up(u32 i, Item x) {
        while (i > 0) {
            u32 p = (i - 1) / D;
            PQ_CMP(1);
            if (a_[p].key <= x.key) break;
            a_[i] = a_[p];
            pos_[a_[i].v] = i;
            PQ_STEP(1);
            i = p;
        }
        a_[i] = x;
        pos_[x.v] = i;
    }
    void down(u32 i, Item x) {
        for (;;) {
            u64 first = u64(i) * D + 1;
            if (first >= size_) break;
            u32 c = u32(first);
            u32 end = u32(std::min<u64>(first + D, size_));
            for (u32 j = c + 1; j < end; ++j) {
                PQ_CMP(1);
                if (a_[j].key < a_[c].key) c = j;
            }
            PQ_CMP(1);
            if (a_[c].key >= x.key) break;
            a_[i] = a_[c];
            pos_[a_[i].v] = i;
            PQ_STEP(1);
            i = c;
        }
        a_[i] = x;
        pos_[x.v] = i;
    }

public:
    static constexpr bool lazy = false;
    void init(u32 n) { a_.resize(n); pos_.assign(n, 0); size_ = 0; }
    void reset() { size_ = 0; }
    bool empty() const { return size_ == 0; }
    void push(u32 v, u32 key) { up(size_++, {key, v}); }
    void decrease(u32 v, u32 key) { up(pos_[v], {key, v}); }
    Item pop() {
        Item top = a_[0];
        Item last = a_[--size_];
        if (size_) down(0, last);
        return top;
    }
};

// ------------------------------------- binary heap with lazy deletion (std)
template <bool C = false>
class LazyBinaryHeap {
    struct Greater {
        bool operator()(const Item& a, const Item& b) const {
            PQ_CMP(1);
            return a.key > b.key;
        }
    };
    struct Q : std::priority_queue<Item, std::vector<Item>, Greater> {
        void clear() { this->c.clear(); }
        void reserve(std::size_t n) { this->c.reserve(n); }
    } q_;

public:
    static constexpr bool lazy = true;
    void init(u32 n) { q_.reserve(n); }
    void reset() { q_.clear(); }
    bool empty() const { return q_.empty(); }
    void push(u32 v, u32 key) { q_.push({key, v}); }
    void decrease(u32 v, u32 key) { push(v, key); }
    Item pop() {
        Item t = q_.top();
        q_.pop();
        return t;
    }
};

// -------------------------------------------------------------- pairing heap
// Nodes live in one array indexed by vertex id. `prev` is the parent for a
// first child and the left sibling otherwise.
template <bool C = false, bool MultiPass = false>
class PairingHeap {
    struct Node {
        u32 key, child, next, prev;
    };
    std::vector<Node> t_;
    std::vector<u32> tmp_;
    u32 root_ = NIL;

    u32 meld(u32 a, u32 b) {
        PQ_CMP(1);
        PQ_STEP(1);
        if (t_[b].key < t_[a].key) std::swap(a, b);
        Node& p = t_[a];
        Node& c = t_[b];
        c.next = p.child;
        if (p.child != NIL) t_[p.child].prev = b;
        c.prev = a;
        p.child = b;
        return a;
    }

    u32 combine(u32 first) {
        if (first == NIL) return NIL;
        tmp_.clear();
        for (u32 x = first; x != NIL;) {
            u32 nx = t_[x].next;
            t_[x].next = t_[x].prev = NIL;
            tmp_.push_back(x);
            x = nx;
        }
        std::size_t k = tmp_.size();
        if constexpr (MultiPass) {
            // FIFO rounds: meld neighbouring pairs until one tree remains.
            while (k > 1) {
                std::size_t w = 0;
                for (std::size_t i = 0; i + 1 < k; i += 2) tmp_[w++] = meld(tmp_[i], tmp_[i + 1]);
                if (k & 1) tmp_[w++] = tmp_[k - 1];
                k = w;
            }
            return tmp_[0];
        } else {
            // Pass 1: left to right in pairs. Pass 2: right to left.
            std::size_t w = 0;
            for (std::size_t i = 0; i + 1 < k; i += 2) tmp_[w++] = meld(tmp_[i], tmp_[i + 1]);
            if (k & 1) tmp_[w++] = tmp_[k - 1];
            u32 r = tmp_[--w];
            while (w > 0) r = meld(tmp_[--w], r);
            return r;
        }
    }

public:
    static constexpr bool lazy = false;
    void init(u32 n) { t_.resize(n); tmp_.reserve(1024); root_ = NIL; }
    void reset() { root_ = NIL; }
    bool empty() const { return root_ == NIL; }
    void push(u32 v, u32 key) {
        t_[v] = {key, NIL, NIL, NIL};
        root_ = root_ == NIL ? v : meld(root_, v);
    }
    void decrease(u32 v, u32 key) {
        Node& x = t_[v];
        x.key = key;
        if (v == root_) return;
        // cut v (with its subtree) and meld it with the root
        if (t_[x.prev].child == v)
            t_[x.prev].child = x.next;
        else
            t_[x.prev].next = x.next;
        if (x.next != NIL) t_[x.next].prev = x.prev;
        x.next = x.prev = NIL;
        PQ_STEP(1);
        root_ = meld(root_, v);
    }
    Item pop() {
        u32 v = root_;
        Item out{t_[v].key, v};
        root_ = combine(t_[v].child);
        return out;
    }
};

// ------------------------------------------------------------ Fibonacci heap
// Fredman and Tarjan (1987). Circular doubly linked sibling lists, nodes in one
// array indexed by vertex id. Cascade=false disables cascading cuts (ablation:
// this voids the O(log n) amortised bound on pop).
template <bool C = false, bool Cascade = true>
class FibonacciHeap {
    struct Node {
        u32 key, parent, child, left, right;
        std::uint16_t degree;
        std::uint16_t mark;
    };
    std::vector<Node> t_;
    std::vector<u32> roots_;
    u32 table_[64];  // degree -> root; all NIL between consolidations
    u32 min_ = NIL;
    u32 size_ = 0;

    void splice_right_of(u32 at, u32 x) {
        u32 r = t_[at].right;
        t_[x].left = at;
        t_[x].right = r;
        t_[at].right = x;
        t_[r].left = x;
    }
    void unlink(u32 x) {
        t_[t_[x].left].right = t_[x].right;
        t_[t_[x].right].left = t_[x].left;
    }
    void add_root(u32 x) {
        t_[x].parent = NIL;
        if (min_ == NIL) {
            t_[x].left = t_[x].right = x;
            min_ = x;
        } else {
            splice_right_of(min_, x);
            PQ_CMP(1);
            if (t_[x].key < t_[min_].key) min_ = x;
        }
    }
    void link(u32 child, u32 par) {
        PQ_STEP(1);
        Node& p = t_[par];
        t_[child].parent = par;
        t_[child].mark = 0;
        if (p.child == NIL) {
            p.child = child;
            t_[child].left = t_[child].right = child;
        } else {
            splice_right_of(p.child, child);
        }
        ++p.degree;
    }
    void cut(u32 x, u32 p) {
        PQ_STEP(1);
        if (t_[x].right == x) {
            t_[p].child = NIL;
        } else {
            if (t_[p].child == x) t_[p].child = t_[x].right;
            unlink(x);
        }
        --t_[p].degree;
        t_[x].mark = 0;
        add_root(x);
    }
    void consolidate(u32 start) {
        roots_.clear();
        u32 x = start;
        do {
            roots_.push_back(x);
            x = t_[x].right;
        } while (x != start);
        // degree of any node is at most log_phi(2^32) < 48 when cascading;
        // without cascading it is still bounded by log2 of the size.
        unsigned top = 0;  // only slots below this were touched
        for (u32 r : roots_) {
            u32 a = r;
            unsigned d = t_[a].degree;
            while (d < 63 && table_[d] != NIL) {
                u32 b = table_[d];
                PQ_CMP(1);
                if (t_[b].key < t_[a].key) std::swap(a, b);
                link(b, a);
                table_[d] = NIL;
                ++d;
            }
            table_[d] = a;
            top = std::max(top, d + 1);
        }
        min_ = NIL;
        for (unsigned d = 0; d < top; ++d)
            if (table_[d] != NIL) {
                add_root(table_[d]);
                table_[d] = NIL;
            }
    }

public:
    static constexpr bool lazy = false;
    void init(u32 n) {
        t_.resize(n);
        roots_.reserve(1024);
        std::fill(std::begin(table_), std::end(table_), NIL);
        reset();
    }
    void reset() { min_ = NIL; size_ = 0; }
    bool empty() const { return size_ == 0; }
    void push(u32 v, u32 key) {
        t_[v] = {key, NIL, NIL, v, v, 0, 0};
        add_root(v);
        ++size_;
    }
    void decrease(u32 v, u32 key) {
        t_[v].key = key;
        u32 p = t_[v].parent;
        if (p == NIL) {
            PQ_CMP(1);
            if (key < t_[min_].key) min_ = v;
            return;
        }
        PQ_CMP(1);
        if (key >= t_[p].key) return;
        cut(v, p);
        if constexpr (Cascade) {
            for (u32 y = p; t_[y].parent != NIL;) {
                if (!t_[y].mark) {
                    t_[y].mark = 1;
                    break;
                }
                u32 z = t_[y].parent;
                cut(y, z);
                y = z;
            }
        }
    }
    Item pop() {
        u32 z = min_;
        Item out{t_[z].key, z};
        // move all children of z to the root list
        u32 c = t_[z].child;
        if (c != NIL) {
            u32 x = c;
            do {
                u32 nx = t_[x].right;
                t_[x].parent = NIL;
                t_[x].mark = 0;
                splice_right_of(z, x);
                PQ_STEP(1);
                x = nx;
            } while (x != c);
            t_[z].child = NIL;
        }
        --size_;
        if (t_[z].right == z) {
            min_ = NIL;
        } else {
            u32 next = t_[z].right;
            unlink(z);
            consolidate(next);
        }
        return out;
    }
};

// ---------------------------------------------------------------- radix heap
// One-level monotone radix heap (Ahuja, Mehlhorn, Orlin, Tarjan 1990, in the
// binary "highest differing bit" form). Keys popped never decrease.
inline unsigned radix_bucket(u32 key, u32 last) { return std::bit_width(key ^ last); }

template <bool C = false>
class LazyRadixHeap {
    std::vector<Item> b_[33];
    u32 last_ = 0;
    u32 size_ = 0;

public:
    static constexpr bool lazy = true;
    void init(u32) {}
    void reset() {
        for (auto& b : b_) b.clear();
        last_ = 0;
        size_ = 0;
    }
    bool empty() const { return size_ == 0; }
    void push(u32 v, u32 key) {
        b_[radix_bucket(key, last_)].push_back({key, v});
        ++size_;
    }
    void decrease(u32 v, u32 key) { push(v, key); }
    Item pop() {
        if (b_[0].empty()) {
            unsigned i = 1;
            while (b_[i].empty()) ++i;
            u32 m = b_[i][0].key;
            for (const Item& x : b_[i]) {
                PQ_CMP(1);
                m = std::min(m, x.key);
            }
            last_ = m;
            for (const Item& x : b_[i]) {
                PQ_STEP(1);
                b_[radix_bucket(x.key, last_)].push_back(x);
            }
            b_[i].clear();
        }
        Item out = b_[0].back();
        b_[0].pop_back();
        --size_;
        return out;
    }
};

// Radix heap with true decrease-key: each vertex remembers its bucket and slot.
template <bool C = false>
class RadixHeapDK {
    std::vector<Item> b_[33];
    struct Loc {
        u32 slot;
        u32 bucket;
    };
    std::vector<Loc> loc_;
    u32 last_ = 0;
    u32 size_ = 0;

    void place(Item x) {
        unsigned i = radix_bucket(x.key, last_);
        loc_[x.v] = {u32(b_[i].size()), i};
        b_[i].push_back(x);
    }

public:
    static constexpr bool lazy = false;
    void init(u32 n) { loc_.resize(n); }
    void reset() {
        for (auto& b : b_) b.clear();
        last_ = 0;
        size_ = 0;
    }
    bool empty() const { return size_ == 0; }
    void push(u32 v, u32 key) {
        place({key, v});
        ++size_;
    }
    void decrease(u32 v, u32 key) {
        Loc l = loc_[v];
        unsigned i = radix_bucket(key, last_);
        if (i == l.bucket) {
            b_[i][l.slot].key = key;
            return;
        }
        Item moved = b_[l.bucket].back();
        b_[l.bucket][l.slot] = moved;
        loc_[moved.v].slot = l.slot;
        b_[l.bucket].pop_back();
        PQ_STEP(1);
        place({key, v});
    }
    Item pop() {
        if (b_[0].empty()) {
            unsigned i = 1;
            while (b_[i].empty()) ++i;
            u32 m = b_[i][0].key;
            for (const Item& x : b_[i]) {
                PQ_CMP(1);
                m = std::min(m, x.key);
            }
            last_ = m;
            for (const Item& x : b_[i]) {
                PQ_STEP(1);
                place(x);
            }
            b_[i].clear();
        }
        Item out = b_[0].back();
        b_[0].pop_back();
        --size_;
        return out;
    }
};

}  // namespace pq
