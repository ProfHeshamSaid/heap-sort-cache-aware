// topk.cpp -- top-k selection over similarity scores / logits with binary and
// binomial heaps. Build with -DCOUNT to count key comparisons.
//   topk time  <workload> <n list> <k list> <reps>
//   topk count <workload> <n list> <k list> <seeds>
// workload: vec (cosine similarity of a query to n random d=128 embeddings,
//           computed once and NOT timed) or logit (n Gaussian logits).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <ctime>

static uint64_t CMP = 0;
#ifdef COUNT
#define C1 (CMP++)
#else
#define C1 ((void)0)
#endif
struct Item { float s; int32_t id; };
static inline bool lt(const Item &a, const Item &b) { C1; return a.s < b.s || (a.s == b.s && a.id > b.id); }

static double now() { timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static uint64_t st;
static inline uint64_t sm() { uint64_t z = (st += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static inline double unif() { return (sm() >> 11) * (1.0 / 9007199254740992.0); }
static inline double gauss() { double u = unif() + 1e-300, v = unif(); return std::sqrt(-2 * std::log(u)) * std::cos(6.283185307179586 * v); }

static void gen(std::vector<Item> &a, const std::string &w, size_t n, uint64_t seed) {
    st = seed * 0x2545F4914F6CDD1DULL + 777;
    a.resize(n);
    if (w == "logit") { for (size_t i = 0; i < n; i++) a[i] = {(float)(2.0 * gauss()), (int32_t)i}; return; }
    const int D = 128;
    std::vector<float> q(D), e(D);
    double qn = 0; for (int j = 0; j < D; j++) { q[j] = (float)gauss(); qn += q[j] * q[j]; }
    qn = std::sqrt(qn);
    for (size_t i = 0; i < n; i++) {
        double dot = 0, en = 0;
        for (int j = 0; j < D; j++) { e[j] = (float)gauss(); dot += e[j] * q[j]; en += e[j] * e[j]; }
        a[i] = {(float)(dot / (qn * std::sqrt(en))), (int32_t)i};
    }
}

// ---------------------------------------------------------------- binary min-heap of size k (streaming)
static void topk_binary_stream(const Item *a, size_t n, size_t k, Item *out) {
    std::vector<Item> h; h.reserve(k);
    auto sift = [&](size_t i) {
        size_t m = h.size(); Item x = h[i];
        for (;;) {
            size_t l = 2 * i + 1; if (l >= m) break;
            size_t c = (l + 1 < m && lt(h[l + 1], h[l])) ? l + 1 : l;
            if (!lt(h[c], x)) break;
            h[i] = h[c]; i = c;
        }
        h[i] = x;
    };
    for (size_t i = 0; i < n; i++) {
        if (h.size() < k) {           // sift-up insert
            h.push_back(a[i]); size_t j = h.size() - 1; Item x = h[j];
            while (j > 0) { size_t p = (j - 1) / 2; if (!lt(x, h[p])) break; h[j] = h[p]; j = p; }
            h[j] = x;
        } else if (lt(h[0], a[i])) { h[0] = a[i]; sift(0); }
    }
    for (size_t i = h.size(); i-- > 0;) { out[i] = h[0]; h[0] = h.back(); h.pop_back(); if (!h.empty()) sift(0); }
}


// same binary heap, but the threshold h[0] is kept in a local variable for the filter test
static void topk_binary_stream_thr(const Item *a, size_t n, size_t k, Item *out) {
    std::vector<Item> h; h.reserve(k);
    auto sift = [&](size_t i) {
        size_t m = h.size(); Item x = h[i];
        for (;;) {
            size_t l = 2 * i + 1; if (l >= m) break;
            size_t c = (l + 1 < m && lt(h[l + 1], h[l])) ? l + 1 : l;
            if (!lt(h[c], x)) break;
            h[i] = h[c]; i = c;
        }
        h[i] = x;
    };
    size_t i = 0;
    for (; i < n && h.size() < k; i++) {
        h.push_back(a[i]); size_t j = h.size() - 1; Item x = h[j];
        while (j > 0) { size_t p = (j - 1) / 2; if (!lt(x, h[p])) break; h[j] = h[p]; j = p; }
        h[j] = x;
    }
    Item thr = h[0];
    for (; i < n; i++) if (lt(thr, a[i])) { h[0] = a[i]; sift(0); thr = h[0]; }
    for (size_t j = h.size(); j-- > 0;) { out[j] = h[0]; h[0] = h.back(); h.pop_back(); if (!h.empty()) sift(0); }
}

// ---------------------------------------------------------------- binomial heap (min) with node pool
struct BN { Item key; int32_t degree; BN *parent, *child, *sibling; };
static inline void blink(BN *y, BN *z) { y->parent = z; y->sibling = z->child; z->child = y; z->degree++; }
static inline BN *bmerge(BN *a, BN *b) {
    BN head; BN *t = &head;
    while (a && b) { if (a->degree <= b->degree) { t->sibling = a; a = a->sibling; } else { t->sibling = b; b = b->sibling; } t = t->sibling; }
    t->sibling = a ? a : b; return head.sibling;
}
template <class LESS> static inline BN *bunion(BN *h1, BN *h2, LESS less) {
    BN *h = bmerge(h1, h2); if (!h) return h;
    BN *prev = nullptr, *x = h, *nx = x->sibling;
    while (nx) {
        if (x->degree != nx->degree || (nx->sibling && nx->sibling->degree == x->degree)) { prev = x; x = nx; }
        else if (!less(nx->key, x->key)) { x->sibling = nx->sibling; blink(nx, x); }
        else { if (!prev) h = nx; else prev->sibling = nx; blink(x, nx); x = nx; }
        nx = x->sibling;
    }
    return h;
}
template <class LESS> static inline BN *binsert(BN *h, BN *x, LESS less) {   // carry insertion
    while (h && h->degree == x->degree) { BN *nx = h->sibling; if (!less(x->key, h->key)) { blink(x, h); x = h; } else blink(h, x); h = nx; }
    x->sibling = h; return x;
}
template <class LESS> static inline BN *bfindtop(BN *h, LESS less) { BN *m = h; for (BN *c = h->sibling; c; c = c->sibling) if (less(c->key, m->key)) m = c; return m; }
template <class LESS> static inline BN *bextract(BN *&h, BN *m, LESS less) {
    BN *prev = nullptr; for (BN *c = h; c != m; c = c->sibling) prev = c;
    if (prev) prev->sibling = m->sibling; else h = m->sibling;
    BN *rev = nullptr, *c = m->child;
    while (c) { BN *nx = c->sibling; c->sibling = rev; c->parent = nullptr; rev = c; c = nx; }
    h = bunion(h, rev, less); return m;
}
static void topk_binomial_stream(const Item *a, size_t n, size_t k, Item *out) {
    auto less = [](const Item &x, const Item &y) { return lt(x, y); };   // min-heap
    std::vector<BN> pool(k + 1); std::vector<BN *> freel;
    BN *h = nullptr, *mn = nullptr; size_t sz = 0, used = 0;
    for (size_t i = 0; i < n; i++) {
        if (sz < k) {
            BN *x = &pool[used++]; *x = {a[i], 0, nullptr, nullptr, nullptr};
            h = binsert(h, x, less); sz++; mn = bfindtop(h, less);
        } else if (lt(mn->key, a[i])) {
            BN *x = bextract(h, mn, less);                                   // reuse the node
            *x = {a[i], 0, nullptr, nullptr, nullptr};
            h = binsert(h, x, less); mn = bfindtop(h, less);
        }
    }
    for (size_t i = sz; i-- > 0;) { BN *m = bfindtop(h, less); out[i] = bextract(h, m, less)->key; }
}
// batch: build a max-heap over all n items, extract k
static void topk_binomial_batch(const Item *a, size_t n, size_t k, Item *out) {
    auto greater = [](const Item &x, const Item &y) { return lt(y, x); };
    std::vector<BN> pool(n); BN *h = nullptr;
    for (size_t i = 0; i < n; i++) { pool[i] = {a[i], 0, nullptr, nullptr, nullptr}; h = binsert(h, &pool[i], greater); }
    for (size_t i = 0; i < k && h; i++) { BN *m = bfindtop(h, greater); out[i] = bextract(h, m, greater)->key; }
}
static void topk_binary_batch(const Item *a, size_t n, size_t k, Item *out) {   // Floyd build + k pops
    std::vector<Item> h(a, a + n); size_t m = n;
    auto sift = [&](size_t i) {
        Item x = h[i];
        for (;;) { size_t l = 2 * i + 1; if (l >= m) break; size_t c = (l + 1 < m && lt(h[l], h[l + 1])) ? l + 1 : l; if (!lt(x, h[c])) break; h[i] = h[c]; i = c; }
        h[i] = x;
    };
    for (size_t i = n / 2; i-- > 0;) sift(i);
    for (size_t i = 0; i < k && m; i++) { out[i] = h[0]; h[0] = h[--m]; if (m) sift(0); }
}
static void topk_partial_sort(const Item *a, size_t n, size_t k, Item *out) {
    std::vector<Item> v(a, a + n);
    std::partial_sort(v.begin(), v.begin() + k, v.end(), [](const Item &x, const Item &y) { return lt(y, x); });
    std::copy(v.begin(), v.begin() + k, out);
}
static void topk_nth(const Item *a, size_t n, size_t k, Item *out) {
    std::vector<Item> v(a, a + n);
    auto g = [](const Item &x, const Item &y) { return lt(y, x); };
    std::nth_element(v.begin(), v.begin() + (k - 1), v.end(), g);
    std::sort(v.begin(), v.begin() + k, g);
    std::copy(v.begin(), v.begin() + k, out);
}
typedef void (*Fn)(const Item *, size_t, size_t, Item *);
struct Alg { const char *name; Fn f; };
static Alg ALGS[] = {
    {"BinHeap-stream", topk_binary_stream}, {"BinHeap-stream-thr", topk_binary_stream_thr}, {"BinomHeap-stream", topk_binomial_stream},
    {"BinHeap-batch", topk_binary_batch}, {"BinomHeap-batch", topk_binomial_batch},
    {"partial_sort", topk_partial_sort}, {"nth_element", topk_nth},
};
static std::vector<size_t> parse(const char *s) { std::vector<size_t> v; char *e; while (*s) { v.push_back(strtoull(s, &e, 10)); s = *e ? e + 1 : e; } return v; }

int main(int argc, char **argv) {
    std::string mode = argv[1], w = argv[2]; auto ns = parse(argv[3]), ks = parse(argv[4]); int reps = atoi(argv[5]);
    printf("algo,workload,n,k,rep,%s\n", mode == "time" ? "seconds" : "cmp");
    std::vector<Item> a, out, ref;
    for (size_t n : ns) for (size_t k : ks) {
        if (k > n) continue;
        for (int r = 0; r < reps; r++) {
            gen(a, w, n, r + 1);
            ref.assign(k, Item{}); topk_nth(a.data(), n, k, ref.data());
            for (auto &al : ALGS) {
                out.assign(k, Item{}); CMP = 0;
                if (mode == "time") al.f(a.data(), n, k, out.data());   // warm-up (and check)
                double t0 = now(); CMP = 0; al.f(a.data(), n, k, out.data()); double t1 = now();
                for (size_t i = 0; i < k; i++) if (out[i].id != ref[i].id) { fprintf(stderr, "MISMATCH %s n=%zu k=%zu\n", al.name, n, k); return 2; }
                if (mode == "time") printf("%s,%s,%zu,%zu,%d,%.9f\n", al.name, w.c_str(), n, k, r, t1 - t0);
                else printf("%s,%s,%zu,%zu,%d,%llu\n", al.name, w.c_str(), n, k, r, (unsigned long long)CMP);
            }
        }
    }
}
