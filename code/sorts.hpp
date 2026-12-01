// sorts.hpp -- binomial-heap sort and binary heapsort variants, with optional
// operation counters (compile with -DCOUNT). Keys are 32-bit unsigned ints.
#pragma once
#include <cstdint>
#include <cstdlib>
#include <cstddef>
#include <algorithm>
#include <vector>

#include <cstring>
#ifdef STRKEY
// String keys: 64-character strings sharing a 56-character prefix, compared
// with strcmp (models expensive comparisons, e.g. paths or URLs).
#define SKEYLEN 64
struct SKey { const char *p; };
static inline bool operator<(SKey a, SKey b)  { return std::strcmp(a.p, b.p) < 0; }
static inline bool operator>(SKey a, SKey b)  { return std::strcmp(a.p, b.p) > 0; }
static inline bool operator<=(SKey a, SKey b) { return std::strcmp(a.p, b.p) <= 0; }
static inline bool operator==(SKey a, SKey b) { return std::strcmp(a.p, b.p) == 0; }
static inline bool operator!=(SKey a, SKey b) { return std::strcmp(a.p, b.p) != 0; }
typedef SKey key_t32;
#else
typedef uint32_t key_t32;
#endif

struct Counters {
    uint64_t cmp = 0;        // key comparisons
    uint64_t link = 0;       // BINOMIAL-LINK calls
    uint64_t unions = 0;     // BINOMIAL-HEAP-UNION calls
    uint64_t merge = 0;      // root-list merge steps (BINOMIAL-HEAP-MERGE)
    uint64_t walk = 0;       // iterations of the UNION root-list pass
    uint64_t extract = 0;    // EXTRACT-MIN calls
    uint64_t heapify = 0;    // MAX-HEAPIFY / sift calls (incl. recursive)
    uint64_t moves = 0;      // element writes in the array (binary heaps)
    uint64_t scan = 0;       // root-list comparisons inside EXTRACT-MIN
    void reset() { *this = Counters(); }
};
extern Counters C;

#ifdef COUNT
#define CNT(f) (C.f++)
#define CNTN(f, k) (C.f += (k))
#else
#define CNT(f) ((void)0)
#define CNTN(f, k) ((void)0)
#endif

// ------------------------------------------------------------------ binomial
struct BNode {
    key_t32 key;
    int32_t degree;
    BNode *parent, *child, *sibling;
};

static inline void bin_link(BNode *y, BNode *z) {   // y becomes child of z
    CNT(link);
    y->parent = z;
    y->sibling = z->child;
    z->child = y;
    z->degree++;
}

static inline BNode *bin_merge(BNode *a, BNode *b) { // merge root lists by degree
    BNode head; BNode *t = &head;
    while (a && b) {
        CNT(merge);
        if (a->degree <= b->degree) { t->sibling = a; a = a->sibling; }
        else                        { t->sibling = b; b = b->sibling; }
        t = t->sibling;
    }
    t->sibling = a ? a : b;
    return head.sibling;
}

// BINOMIAL-HEAP-UNION exactly as in Cormen et al. (2nd ed.), Sec. 19.2
static inline BNode *bin_union(BNode *h1, BNode *h2) {
    CNT(unions);
    BNode *h = bin_merge(h1, h2);
    if (!h) return h;
    BNode *prev = nullptr, *x = h, *next = x->sibling;
    while (next) {
        CNT(walk);
        if (x->degree != next->degree ||
            (next->sibling && next->sibling->degree == x->degree)) {
            prev = x; x = next;
        } else {
            CNT(cmp);
            if (x->key <= next->key) {
                x->sibling = next->sibling;
                bin_link(next, x);
            } else {
                if (!prev) h = next; else prev->sibling = next;
                bin_link(x, next);
                x = next;
            }
        }
        next = x->sibling;
    }
    return h;
}

static inline BNode *bin_extract_min(BNode *&h) {
    CNT(extract);
    BNode *minPrev = nullptr, *mn = h, *prev = h, *cur = h->sibling;
    while (cur) {
        CNT(cmp); CNT(scan);
        if (cur->key < mn->key) { mn = cur; minPrev = prev; }
        prev = cur; cur = cur->sibling;
    }
    if (minPrev) minPrev->sibling = mn->sibling; else h = mn->sibling;
    BNode *rev = nullptr, *c = mn->child;
    while (c) { BNode *nx = c->sibling; c->sibling = rev; c->parent = nullptr; rev = c; c = nx; }
    h = bin_union(h, rev);
    return mn;
}

// Carry-style insertion: the root list is kept in increasing degree order, so
// a new B0 only interacts with a prefix of equal-degree roots (binary counter).
static inline BNode *bin_insert_fast(BNode *h, BNode *x) {
    while (h && h->degree == x->degree) {
        BNode *nx = h->sibling;
        CNT(cmp);
        if (h->key <= x->key) { bin_link(x, h); x = h; }
        else                  { bin_link(h, x); }
        h = nx;
    }
    x->sibling = h;
    return x;
}

static inline void bin_init(BNode *x, key_t32 k) {
    x->key = k; x->degree = 0; x->parent = x->child = x->sibling = nullptr;
}

// phase timers (filled by the sorts when non-null)
struct Phase { double build = 0, extract = 0; };
double now_sec();

// BHS-M: faithful to the 2017 procedure; one heap allocation per element,
// insertion through BINOMIAL-HEAP-UNION.
static void bhs_malloc(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    BNode *h = nullptr;
    for (size_t i = 0; i < n; i++) {
        BNode *x = (BNode *)std::malloc(sizeof(BNode));
        bin_init(x, a[i]);
        h = bin_union(h, x);
    }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) {
        BNode *x = bin_extract_min(h);
        a[idx++] = x->key;
        std::free(x);
    }
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// BHS-P: same operations, nodes taken from one contiguous pool.
static void bhs_pool(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    BNode *pool = (BNode *)std::malloc(sizeof(BNode) * (n ? n : 1));
    BNode *h = nullptr;
    for (size_t i = 0; i < n; i++) {
        bin_init(&pool[i], a[i]);
        h = bin_union(h, &pool[i]);
    }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) a[idx++] = bin_extract_min(h)->key;
    std::free(pool);
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// BHS-F: pool + carry insertion (linear-time construction).
static void bhs_fast(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    BNode *pool = (BNode *)std::malloc(sizeof(BNode) * (n ? n : 1));
    BNode *h = nullptr;
    for (size_t i = 0; i < n; i++) {
        bin_init(&pool[i], a[i]);
        h = bin_insert_fast(h, &pool[i]);
    }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) a[idx++] = bin_extract_min(h)->key;
    std::free(pool);
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// ------------------------------------------------------------------ binary
// HS-C: textbook heapsort with recursive MAX-HEAPIFY (Cormen et al., Ch. 6).
static void max_heapify(key_t32 *a, size_t n, size_t i) {
    CNT(heapify);
    size_t l = 2 * i + 1, r = l + 1, largest = i;
    if (l < n) { CNT(cmp); if (a[l] > a[largest]) largest = l; }
    if (r < n) { CNT(cmp); if (a[r] > a[largest]) largest = r; }
    if (largest != i) {
        std::swap(a[i], a[largest]); CNTN(moves, 2);
        max_heapify(a, n, largest);
    }
}
static void hs_clrs(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    for (size_t i = n / 2; i-- > 0;) max_heapify(a, n, i);
    double t1 = ph ? now_sec() : 0;
    for (size_t m = n; m > 1; m--) {
        std::swap(a[0], a[m - 1]); CNTN(moves, 2);
        max_heapify(a, m - 1, 0);
    }
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// HS-BU: bottom-up heapsort (Wegener 1993): descend along the larger child
// with one comparison per level, then climb back to the insertion point.
static inline void sift_bu(key_t32 *a, size_t n, size_t i) {
    CNT(heapify);
    size_t j = i;
    while (2 * j + 2 < n) { CNT(cmp); j = (a[2 * j + 1] < a[2 * j + 2]) ? 2 * j + 2 : 2 * j + 1; }
    if (2 * j + 1 < n) j = 2 * j + 1;
    key_t32 x = a[i];
    while (j > i) { CNT(cmp); if (!(a[j] < x)) break; j = (j - 1) / 2; }
    key_t32 t = a[j]; a[j] = x; CNT(moves);
    while (j > i) { j = (j - 1) / 2; key_t32 u = a[j]; a[j] = t; t = u; CNT(moves); }
}
static void hs_bottomup(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    for (size_t i = n / 2; i-- > 0;) sift_bu(a, n, i);
    double t1 = ph ? now_sec() : 0;
    for (size_t m = n; m > 1; m--) {
        std::swap(a[0], a[m - 1]); CNTN(moves, 2);
        sift_bu(a, m - 1, 0);
    }
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// Reference: introsort from the C++ standard library.
static void ref_stdsort(key_t32 *a, size_t n, Phase *ph = nullptr) {
#ifdef COUNT
    std::sort(a, a + n, [](key_t32 x, key_t32 y) { C.cmp++; return x < y; });
#else
    std::sort(a, a + n);
#endif
    if (ph) { ph->build = 0; ph->extract = 0; }
}
