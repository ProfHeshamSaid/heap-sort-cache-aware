// topk2.cpp -- top-k selection from a float score array (revised study).
//   topk2 time  <source> <n,...> <k,...> <reps> [algos]
//   topk2 count <source> <n,...> <k,...> <seeds>
// source: vec (synthetic cosine scores), logit (synthetic Gaussian logits), or
//   file:<path>:<n>:<q>  q rows of n raw float32 scores; repetition r uses row r mod q.
// Every method reads the same float array and returns the k best (score, index)
// pairs in descending order. Within a repetition the methods run in random order.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <queue>
#include <string>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif
#ifdef WITH_FAISS
#include <faiss/impl/ResultHandler.h>
#endif
static uint64_t CMP = 0, ENTER = 0;
#ifdef COUNT
#define C1 (CMP++)
#define E1 (ENTER++)
#else
#define C1 ((void)0)
#define E1 ((void)0)
#endif
struct Item { float s; int32_t id; };
static inline bool lt(const Item &a, const Item &b) { C1; return a.s < b.s || (a.s == b.s && a.id > b.id); }
static double now() { timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static uint64_t st;
static inline uint64_t sm() { uint64_t z = (st += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static inline double unif() { return (sm() >> 11) * (1.0 / 9007199254740992.0); }
static inline double gauss() { double u = unif() + 1e-300, v = unif(); return std::sqrt(-2 * std::log(u)) * std::cos(6.283185307179586 * v); }
static void gen(std::vector<float> &a, const std::string &w, size_t n, uint64_t seed) {
    st = seed * 0x2545F4914F6CDD1DULL + 777; a.resize(n);
    if (w == "logit") { for (auto &x : a) x = (float)(2.0 * gauss()); return; }
    if (w != "vec") { fprintf(stderr, "bad source\n"); exit(1); }
    const int D = 128; std::vector<float> q(D), e(D); double qn = 0;
    for (int j = 0; j < D; j++) { q[j] = (float)gauss(); qn += q[j] * q[j]; } qn = std::sqrt(qn);
    for (size_t i = 0; i < n; i++) { double dot = 0, en = 0;
        for (int j = 0; j < D; j++) { e[j] = (float)gauss(); dot += e[j] * q[j]; en += e[j] * e[j]; }
        a[i] = (float)(dot / (qn * std::sqrt(en))); }
}
// ------------------------------------------------ binary min-heap of size k
struct MinHeap {
    std::vector<Item> h;
    void sift(size_t i) { size_t m = h.size(); Item x = h[i];
        for (;;) { size_t l = 2 * i + 1; if (l >= m) break; size_t c = (l + 1 < m && lt(h[l + 1], h[l])) ? l + 1 : l;
            if (!lt(h[c], x)) break; h[i] = h[c]; i = c; } h[i] = x; }
    void push(Item x) { h.push_back(x); size_t j = h.size() - 1;
        while (j > 0) { size_t p = (j - 1) / 2; if (!lt(x, h[p])) break; h[j] = h[p]; j = p; } h[j] = x; }
    void drain(Item *out) { for (size_t j = h.size(); j-- > 0;) { out[j] = h[0]; h[0] = h.back(); h.pop_back(); if (!h.empty()) sift(0); } }
};
// a candidate enters iff its score exceeds the threshold (a later index loses ties)
__attribute__((noinline)) static void bin_stream_mem(const float *s, size_t n, size_t k, Item *out) {   // threshold read from the heap
    MinHeap H; H.h.reserve(k); size_t i = 0;
    for (; i < k; i++) H.push({s[i], (int32_t)i});
    for (; i < n; i++) { C1; if (H.h[0].s < s[i]) { E1; H.h[0] = {s[i], (int32_t)i}; H.sift(0); } }
    H.drain(out);
}
__attribute__((noinline)) static void bin_stream(const float *s, size_t n, size_t k, Item *out) {       // threshold in a local variable
    MinHeap H; H.h.reserve(k); size_t i = 0;
    for (; i < k; i++) H.push({s[i], (int32_t)i});
    float thr = H.h[0].s;
    for (; i < n; i++) { C1; if (thr < s[i]) { E1; H.h[0] = {s[i], (int32_t)i}; H.sift(0); thr = H.h[0].s; } }
    H.drain(out);
}
__attribute__((noinline)) static void std_pq(const float *s, size_t n, size_t k, Item *out) {           // std::priority_queue, idiomatic use
    auto g = [](const Item &x, const Item &y) { return lt(y, x); };
    std::vector<Item> buf; buf.reserve(k + 1); std::priority_queue<Item, std::vector<Item>, decltype(g)> q(g, std::move(buf));
    for (size_t i = 0; i < n; i++) {
        if (q.size() < k) q.push({s[i], (int32_t)i});
        else { C1; if (q.top().s < s[i]) { E1; q.pop(); q.push({s[i], (int32_t)i}); } }
    }
    for (size_t j = q.size(); j-- > 0;) { out[j] = q.top(); q.pop(); }
}
__attribute__((noinline)) static void simd_filter(const float *s, size_t n, size_t k, Item *out) {      // vectorised threshold test, then the heap
    MinHeap H; H.h.reserve(k); size_t i = 0;
    for (; i < k; i++) H.push({s[i], (int32_t)i});
    float thr = H.h[0].s;
    auto one = [&](size_t j) { C1; if (thr < s[j]) { E1; H.h[0] = {s[j], (int32_t)j}; H.sift(0); thr = H.h[0].s; } };
#if defined(__AVX2__)
    for (; i + 32 <= n; i += 32) {
        __m256 t = _mm256_set1_ps(thr);
        __m256 a = _mm256_cmp_ps(_mm256_loadu_ps(s + i), t, _CMP_GT_OQ), b = _mm256_cmp_ps(_mm256_loadu_ps(s + i + 8), t, _CMP_GT_OQ);
        __m256 c = _mm256_cmp_ps(_mm256_loadu_ps(s + i + 16), t, _CMP_GT_OQ), d = _mm256_cmp_ps(_mm256_loadu_ps(s + i + 24), t, _CMP_GT_OQ);
        if (_mm256_testz_si256(_mm256_castps_si256(_mm256_or_ps(_mm256_or_ps(a, b), _mm256_or_ps(c, d))), _mm256_set1_epi32(-1))) continue;
        uint32_t m = (uint32_t)_mm256_movemask_ps(a) | (uint32_t)_mm256_movemask_ps(b) << 8 | (uint32_t)_mm256_movemask_ps(c) << 16 | (uint32_t)_mm256_movemask_ps(d) << 24;
        while (m) { one(i + __builtin_ctz(m)); m &= m - 1; }
    }
#endif
    for (; i < n; i++) one(i);
    H.drain(out);
}
// ------------------------------------------------ binomial heap with node pool
struct BN { Item key; int32_t degree; BN *parent, *child, *sibling; };
static inline void blink(BN *y, BN *z) { y->parent = z; y->sibling = z->child; z->child = y; z->degree++; }
static inline BN *bmerge(BN *a, BN *b) { BN head; BN *t = &head;
    while (a && b) { if (a->degree <= b->degree) { t->sibling = a; a = a->sibling; } else { t->sibling = b; b = b->sibling; } t = t->sibling; }
    t->sibling = a ? a : b; return head.sibling; }
template <class L> static inline BN *bunion(BN *h1, BN *h2, L less) {
    BN *h = bmerge(h1, h2); if (!h) return h; BN *prev = nullptr, *x = h, *nx = x->sibling;
    while (nx) {
        if (x->degree != nx->degree || (nx->sibling && nx->sibling->degree == x->degree)) { prev = x; x = nx; }
        else if (!less(nx->key, x->key)) { x->sibling = nx->sibling; blink(nx, x); }
        else { if (!prev) h = nx; else prev->sibling = nx; blink(x, nx); x = nx; }
        nx = x->sibling; }
    return h; }
template <class L> static inline BN *binsert(BN *h, BN *x, L less) {
    while (h && h->degree == x->degree) { BN *nx = h->sibling; if (!less(x->key, h->key)) { blink(x, h); x = h; } else blink(h, x); h = nx; }
    x->sibling = h; return x; }
template <class L> static inline BN *btop(BN *h, L less) { BN *m = h; for (BN *c = h->sibling; c; c = c->sibling) if (less(c->key, m->key)) m = c; return m; }
template <class L> static inline BN *bextract(BN *&h, BN *m, L less) {
    BN *prev = nullptr; for (BN *c = h; c != m; c = c->sibling) prev = c;
    if (prev) prev->sibling = m->sibling; else h = m->sibling;
    BN *rev = nullptr, *c = m->child; while (c) { BN *nx = c->sibling; c->sibling = rev; c->parent = nullptr; rev = c; c = nx; }
    h = bunion(h, rev, less); return m; }
__attribute__((noinline)) static void bnm_stream(const float *s, size_t n, size_t k, Item *out) {
    auto less = [](const Item &x, const Item &y) { return lt(x, y); };
    std::vector<BN> pool(k); BN *h = nullptr; size_t i = 0;
    for (; i < k; i++) { pool[i] = {{s[i], (int32_t)i}, 0, nullptr, nullptr, nullptr}; h = binsert(h, &pool[i], less); }
    BN *mn = btop(h, less); float thr = mn->key.s;                  // same local threshold as bin_stream
    for (; i < n; i++) { C1; if (thr < s[i]) { E1;
        BN *x = bextract(h, mn, less); *x = {{s[i], (int32_t)i}, 0, nullptr, nullptr, nullptr};
        h = binsert(h, x, less); mn = btop(h, less); thr = mn->key.s; } }
    for (size_t j = k; j-- > 0;) out[j] = bextract(h, btop(h, less), less)->key;
}
__attribute__((noinline)) static void bnm_batch(const float *s, size_t n, size_t k, Item *out) {
    auto gr = [](const Item &x, const Item &y) { return lt(y, x); };
    BN *pool = (BN *)std::malloc(sizeof(BN) * n), *h = nullptr;   // uninitialised, as in the sorts
    for (size_t i = 0; i < n; i++) { pool[i] = {{s[i], (int32_t)i}, 0, nullptr, nullptr, nullptr}; h = binsert(h, &pool[i], gr); }
    for (size_t i = 0; i < k; i++) out[i] = bextract(h, btop(h, gr), gr)->key;
    std::free(pool);
}
static std::vector<Item> items(const float *s, size_t n) { std::vector<Item> v(n); for (size_t i = 0; i < n; i++) v[i] = {s[i], (int32_t)i}; return v; }
__attribute__((noinline)) static void bin_batch(const float *s, size_t n, size_t k, Item *out) {
    std::vector<Item> h = items(s, n); size_t m = n;
    auto sift = [&](size_t i) { Item x = h[i]; for (;;) { size_t l = 2 * i + 1; if (l >= m) break; size_t c = (l + 1 < m && lt(h[l], h[l + 1])) ? l + 1 : l; if (!lt(x, h[c])) break; h[i] = h[c]; i = c; } h[i] = x; };
    for (size_t i = n / 2; i-- > 0;) sift(i);
    for (size_t i = 0; i < k; i++) { out[i] = h[0]; h[0] = h[--m]; if (m) sift(0); }
}
__attribute__((noinline)) static void nth(const float *s, size_t n, size_t k, Item *out) {
    std::vector<Item> v = items(s, n); auto g = [](const Item &x, const Item &y) { return lt(y, x); };
    std::nth_element(v.begin(), v.begin() + (k - 1), v.end(), g); std::sort(v.begin(), v.begin() + k, g); std::copy(v.begin(), v.begin() + k, out);
}
__attribute__((noinline)) static void psort(const float *s, size_t n, size_t k, Item *out) {
    std::vector<Item> v = items(s, n); std::partial_sort(v.begin(), v.begin() + k, v.end(), [](const Item &x, const Item &y) { return lt(y, x); }); std::copy(v.begin(), v.begin() + k, out);
}
#ifdef WITH_FAISS
// FAISS result handlers for inner-product search (min-heap of the k best, C = CMin).
typedef faiss::CMin<float, int64_t> FC;
template <class BH> static void faiss_run(const float *s, size_t n, size_t k, Item *out) {
    std::vector<float> D(k); std::vector<int64_t> I(k);
    BH bh(1, D.data(), I.data(), k); bh.begin_multiple(0, 1);
    for (size_t j = 0; j < n; j += 1024) bh.add_results(j, std::min(n, j + 1024), s + j);   // 1024 = FAISS's own database block size
    bh.end_multiple(); for (size_t i = 0; i < k; i++) out[i] = {D[i], (int32_t)I[i]};
}
__attribute__((noinline)) static void faiss_heap(const float *s, size_t n, size_t k, Item *o) { faiss_run<faiss::HeapBlockResultHandler<FC>>(s, n, k, o); }
__attribute__((noinline)) static void faiss_resv(const float *s, size_t n, size_t k, Item *o) { faiss_run<faiss::ReservoirBlockResultHandler<FC>>(s, n, k, o); }
#endif
typedef void (*Fn)(const float *, size_t, size_t, Item *);
struct Alg { const char *name; Fn f; };
static Alg ALGS[] = {{"Bin-S", bin_stream}, {"Bin-S-mem", bin_stream_mem}, {"Bnm-S", bnm_stream}, {"Bin-B", bin_batch}, {"Bnm-B", bnm_batch},
    {"PQ", std_pq}, {"SIMD", simd_filter}, {"nth", nth}, {"psort", psort},
#ifdef WITH_FAISS
    {"FAISS-heap", faiss_heap}, {"FAISS-resv", faiss_resv},
#endif
};
static std::vector<size_t> parse(const char *s) { std::vector<size_t> v; char *e; while (*s) { v.push_back(strtoull(s, &e, 10)); s = *e ? e + 1 : e; } return v; }
int main(int argc, char **argv) {
    if (argc < 6) return 1;
    std::string mode = argv[1], w = argv[2]; auto ns = parse(argv[3]), ks = parse(argv[4]); int reps = atoi(argv[5]);
    std::vector<float> all; size_t fn = 0, fq = 0; std::string tag = w;
    if (w.rfind("file:", 0) == 0) { char p[512]; if (sscanf(w.c_str(), "file:%511[^:]:%zu:%zu", p, &fn, &fq) != 3) return 1;
        all.resize(fn * fq); FILE *f = fopen(p, "rb"); if (!f || fread(all.data(), 4, fn * fq, f) != fn * fq) { fprintf(stderr, "read error\n"); return 1; } fclose(f);
        tag = strrchr(p, '/') ? strrchr(p, '/') + 1 : p; ns = {fn}; }
    bool tm = mode == "time"; int A = sizeof ALGS / sizeof *ALGS; std::vector<int> ord(A);
    puts(tm ? "algo,source,n,k,rep,pos,seconds" : "algo,source,n,k,rep,cmp,enter");
    for (size_t n : ns) for (int r = tm ? -1 : 0; r < reps; r++) {           // repetition -1 is an untimed warm-up
        std::vector<float> a; if (fq) a.assign(all.begin() + ((r + fq) % fq) * fn, all.begin() + ((r + fq) % fq + 1) * fn); else gen(a, w, n, r + 2);
        std::vector<size_t> kk = ks; st = 99 + r * 7919ULL + n; for (size_t i = kk.size(); i > 1; i--) std::swap(kk[i - 1], kk[sm() % i]);
        for (size_t k : kk) { if (k > n) continue;
            std::vector<Item> ref(k), out(k); nth(a.data(), n, k, ref.data());
            for (int i = 0; i < A; i++) ord[i] = i; for (int i = A; i > 1; i--) std::swap(ord[i - 1], ord[sm() % i]);
            for (int q = 0; q < A; q++) { Alg &al = ALGS[ord[q]];
                int inner = tm ? std::max<size_t>(1, 200000 / n) : 1;
                if (tm) al.f(a.data(), n, k, out.data());                    // untimed run on the same input
                CMP = ENTER = 0; double t0 = now(); for (int z = 0; z < inner; z++) al.f(a.data(), n, k, out.data()); double t1 = now();
                uint64_t c = CMP, e = ENTER;
                for (size_t i = 0; i < k; i++) if (out[i].s != ref[i].s) { fprintf(stderr, "MISMATCH %s n=%zu k=%zu\n", al.name, n, k); return 2; }
                if (r < 0) continue;
                if (tm) printf("%s,%s,%zu,%zu,%d,%d,%.9f\n", al.name, tag.c_str(), n, k, r, q, (t1 - t0) / inner);
                else printf("%s,%s,%zu,%zu,%d,%llu,%llu\n", al.name, tag.c_str(), n, k, r, (unsigned long long)c, (unsigned long long)e);
            } } }
}
