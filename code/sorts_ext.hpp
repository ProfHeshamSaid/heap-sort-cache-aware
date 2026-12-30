// sorts_ext.hpp -- additional baselines for the revised study.
#pragma once
#include "sorts.hpp"
#include <numeric>

// ---- locality control: BHS-F whose i-th node is pool[perm[i]]. The same code
// runs with the identity permutation (LOC-S) and a random one (LOC-R), so the
// two execute the same comparisons, links and instructions and differ only in
// where the nodes lie in memory.
extern std::vector<uint32_t> g_perm_id, g_perm_rnd;
static void bhs_perm(key_t32 *a, size_t n, Phase *ph, const uint32_t *perm) {
    double t0 = ph ? now_sec() : 0;
    BNode *pool = (BNode *)std::malloc(sizeof(BNode) * (n ? n : 1));
    BNode *h = nullptr;
    for (size_t i = 0; i < n; i++) { BNode *x = &pool[perm[i]]; bin_init(x, a[i]); h = bin_insert_fast(h, x); }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) a[idx++] = bin_extract_min(h)->key;
    std::free(pool);
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}
static void loc_seq(key_t32 *a, size_t n, Phase *ph = nullptr) { bhs_perm(a, n, ph, g_perm_id.data()); }
static void loc_rnd(key_t32 *a, size_t n, Phase *ph = nullptr) { bhs_perm(a, n, ph, g_perm_rnd.data()); }

// ---- BHS-C: BHS-F with 32-bit indices and no parent field (16-byte node for
// 32-bit keys). Same comparisons and links as BHS-F, about half the footprint.
struct CNode { key_t32 key; uint32_t degree, child, sibling; };
static void bhs_compact(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    const uint32_t NIL = 0;                       // index 0 is a dummy
    CNode *p = (CNode *)std::malloc(sizeof(CNode) * (n + 1));
    auto link = [&](uint32_t y, uint32_t z) { CNT(link); p[y].sibling = p[z].child; p[z].child = y; p[z].degree++; };
    uint32_t h = NIL;
    for (size_t i = 0; i < n; i++) {
        uint32_t x = (uint32_t)i + 1;
        p[x].key = a[i]; p[x].degree = 0; p[x].child = p[x].sibling = NIL;
        while (h && p[h].degree == p[x].degree) {
            uint32_t nx = p[h].sibling; CNT(cmp);
            if (p[h].key <= p[x].key) { link(x, h); x = h; } else link(h, x);
            h = nx;
        }
        p[x].sibling = h; h = x;
    }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) {
        CNT(extract);
        uint32_t minPrev = NIL, mn = h, prev = h, cur = p[h].sibling;
        while (cur) { CNT(cmp); CNT(scan); if (p[cur].key < p[mn].key) { mn = cur; minPrev = prev; } prev = cur; cur = p[cur].sibling; }
        if (minPrev) p[minPrev].sibling = p[mn].sibling; else h = p[mn].sibling;
        uint32_t rev = NIL, c = p[mn].child;
        while (c) { uint32_t nx = p[c].sibling; p[c].sibling = rev; rev = c; c = nx; }
        a[idx++] = p[mn].key;
        // union
        uint32_t x1 = h, x2 = rev, *t = &h;
        while (x1 && x2) {
            if (p[x1].degree <= p[x2].degree) { *t = x1; t = &p[x1].sibling; x1 = p[x1].sibling; }
            else { *t = x2; t = &p[x2].sibling; x2 = p[x2].sibling; }
        }
        *t = x1 ? x1 : x2;
        if (!h) break;
        uint32_t pv = NIL, x = h, nx = p[x].sibling;
        while (nx) {
            CNT(walk);
            uint32_t s = p[nx].sibling;
            if (p[x].degree != p[nx].degree || (s && p[s].degree == p[x].degree)) { pv = x; x = nx; }
            else { CNT(cmp);
                if (p[x].key <= p[nx].key) { p[x].sibling = s; link(nx, x); }
                else { if (!pv) h = nx; else p[pv].sibling = nx; link(x, nx); x = nx; } }
            nx = p[x].sibling;
        }
    }
    std::free(p);
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// ---- WHS: weak-heapsort (Dutton 1993; Edelkamp and Wegener 2000), max weak heap,
// one reverse bit per element.
static void weak_heapsort(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0, t1 = t0;
    if (n > 1) {
        std::vector<uint64_t> r((n + 63) / 64, 0);
        auto bit = [&](size_t i) -> size_t { return (r[i >> 6] >> (i & 63)) & 1; };
        auto merge = [&](size_t i, size_t j) {        // i = distinguished ancestor of j
            CNT(heapify); CNT(cmp);
            if (a[i] < a[j]) { std::swap(a[i], a[j]); CNTN(moves, 2); r[j >> 6] ^= (uint64_t)1 << (j & 63); }
        };
        for (size_t j = n - 1; j > 0; j--) {
            size_t g = j; while ((g & 1) == bit(g >> 1)) g >>= 1;
            merge(g >> 1, j);
        }
        t1 = ph ? now_sec() : 0;
        std::swap(a[0], a[n - 1]); CNTN(moves, 2);
        for (size_t m = n - 1; m > 1; m--) {
            size_t x = 1;
            while (2 * x + bit(x) < m) x = 2 * x + bit(x);
            while (x > 0) { merge(0, x); x >>= 1; }
            std::swap(a[0], a[m - 1]); CNTN(moves, 2);
        }
    }
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// ---- PHS: pairing-heap sort (Fredman et al. 1986), two-pass pairing, node pool.
struct PNode { key_t32 key; PNode *child, *sibling; };
static inline PNode *pmeld(PNode *x, PNode *y) {
    CNT(cmp); CNT(link);
    if (y->key < x->key) std::swap(x, y);
    y->sibling = x->child; x->child = y; return x;
}
static void pairing_sort(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    PNode *pool = (PNode *)std::malloc(sizeof(PNode) * (n ? n : 1));
    PNode *h = nullptr;
    for (size_t i = 0; i < n; i++) {
        PNode *x = &pool[i]; x->key = a[i]; x->child = x->sibling = nullptr;
        h = h ? pmeld(h, x) : x;
    }
    double t1 = ph ? now_sec() : 0;
    size_t idx = 0;
    while (h) {
        CNT(extract); a[idx++] = h->key;
        PNode *c = h->child, *st = nullptr;
        while (c) {                                    // pass 1: pair left to right
            PNode *x = c, *y = c->sibling;
            if (!y) { x->sibling = st; st = x; break; }
            c = y->sibling; x = pmeld(x, y); x->sibling = st; st = x;
        }
        h = st;                                        // pass 2: meld right to left
        if (h) { st = h->sibling; h->sibling = nullptr;
            while (st) { PNode *nx = st->sibling; h = pmeld(h, st); st = nx; } }
    }
    std::free(pool);
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}

// ---- HS-4: 4-ary heapsort (after LaMarca and Ladner), in place.
static inline void sift4(key_t32 *a, size_t n, size_t i) {
    CNT(heapify); key_t32 x = a[i];
    for (;;) {
        size_t c = 4 * i + 1; if (c >= n) break;
        size_t e = c + 4 < n ? c + 4 : n, b = c;
        for (size_t j = c + 1; j < e; j++) { CNT(cmp); if (a[j] > a[b]) b = j; }
        CNT(cmp); if (!(a[b] > x)) break;
        a[i] = a[b]; CNT(moves); i = b;
    }
    a[i] = x; CNT(moves);
}
static void hs_4ary(key_t32 *a, size_t n, Phase *ph = nullptr) {
    double t0 = ph ? now_sec() : 0;
    if (n > 1) for (size_t i = (n - 2) / 4 + 1; i-- > 0;) sift4(a, n, i);
    double t1 = ph ? now_sec() : 0;
    for (size_t m = n; m > 1; m--) { std::swap(a[0], a[m - 1]); CNTN(moves, 2); sift4(a, m - 1, 0); }
    if (ph) { ph->build = t1 - t0; ph->extract = now_sec() - t1; }
}
