// bench2.cpp -- driver for the revised study (Linux and macOS).
//   bench2 pair  <algos|all> <dists|all> <sizes> <reps>  randomised blocks: in every
//        repetition all algorithms sort the SAME input, one after another, in a
//        random order; totals and phases come from the same run.
//   bench2 count <algos|all> <dists|all> <sizes> <seeds>
//   bench2 one   <algo> <dist> <n> <seed>                 (for Cachegrind)
//   bench2 lat                                            pointer-chase latency
#include "sorts_ext.hpp"
#include <cstdio>
#include <string>
#include <ctime>
#include <sys/resource.h>
#ifdef __APPLE__
#include <libproc.h>
#include <unistd.h>
#include <pthread.h>
#endif
Counters C;
std::vector<uint32_t> g_perm_id, g_perm_rnd;
double now_sec() { timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
struct HW { uint64_t ins = 0, cyc = 0; };
static HW hw() {              // instructions retired and cycles of this process (macOS only)
    HW h;
#ifdef __APPLE__
    struct rusage_info_v4 r;
    if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&r) == 0) { h.ins = r.ri_instructions; h.cyc = r.ri_cycles; }
#endif
    return h;
}
static uint64_t sm_state;
static inline uint64_t splitmix64() {
    uint64_t z = (sm_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31);
}
static const char *DISTS[] = {"random", "ascending", "descending", "fewunique", "nearlysorted", "allequal"};
static std::vector<uint32_t> raw;
static std::vector<char> strbuf;
static void gen(std::vector<key_t32> &out, size_t n, const std::string &d, uint64_t seed) {
    sm_state = seed * 0x2545F4914F6CDD1DULL + 12345;
    std::vector<uint32_t> &v = raw; v.resize(n);
    for (size_t i = 0; i < n; i++) v[i] = d == "random" ? (uint32_t)splitmix64() : d == "descending" ? (uint32_t)(n - i)
        : d == "fewunique" ? (uint32_t)(splitmix64() % 16) : d == "allequal" ? 7u : (uint32_t)i;
    if (d == "nearlysorted") for (size_t s = 0; s < n / 100; s++) { size_t i = splitmix64() % n, j = splitmix64() % n; std::swap(v[i], v[j]); }
#ifdef STRKEY
    strbuf.assign(n * (SKEYLEN + 1), 0); out.resize(n);
    for (size_t i = 0; i < n; i++) { char *p = &strbuf[i * (SKEYLEN + 1)]; memset(p, 'k', SKEYLEN - 8);
        snprintf(p + SKEYLEN - 8, 9, "%08x", v[i]); out[i].p = p; }
#else
    out = v;
#endif
}
static void perms(size_t n) {
    g_perm_id.resize(n); std::iota(g_perm_id.begin(), g_perm_id.end(), 0u); g_perm_rnd = g_perm_id;
    sm_state = 4242; for (size_t i = n; i > 1; i--) std::swap(g_perm_rnd[i - 1], g_perm_rnd[splitmix64() % i]);
}
typedef void (*SortFn)(key_t32 *, size_t, Phase *);
struct Algo { const char *name; SortFn fn; };
static Algo ALGOS[] = {
    {"BHS-M", bhs_malloc}, {"BHS-P", bhs_pool}, {"BHS-F", bhs_fast}, {"BHS-C", bhs_compact},
    {"PHS", pairing_sort}, {"HS-C", hs_clrs}, {"HS-BU", hs_bottomup}, {"HS-4", hs_4ary}, {"WHS", weak_heapsort},
    {"STD", ref_stdsort}, {"LOC-S", loc_seq}, {"LOC-R", loc_rnd},
};
static std::vector<std::string> split(const std::string &t) {
    std::vector<std::string> o; size_t p = 0;
    while (p < t.size()) { size_t q = t.find(',', p); if (q == std::string::npos) q = t.size(); o.push_back(t.substr(p, q - p)); p = q + 1; }
    return o;
}
static bool in(const char *s, const char *l) { if (!strcmp(l, "all")) return true; for (auto &x : split(l)) if (x == s) return true; return false; }
static void check(const std::vector<key_t32> &a, const std::vector<key_t32> &ref, const char *who) {
    if (a != ref) { fprintf(stderr, "SORT FAILURE in %s (n=%zu)\n", who, a.size()); exit(2); }
}
int main(int argc, char **argv) {
    if (argc < 2) return 1;
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);   // stay on performance cores
#endif
    std::string mode = argv[1]; std::vector<key_t32> src, a, ref;
    if (mode == "lat") {
        printf("bytes,ns\n");
        for (size_t kb = 16; kb <= 1024 * 1024; kb = kb * 2) {
            size_t n = kb * 1024 / 64; std::vector<uint32_t> p(n); std::iota(p.begin(), p.end(), 0u); sm_state = 1;
            for (size_t i = n - 1; i > 0; i--) std::swap(p[i], p[splitmix64() % i]);      // Sattolo: one cycle
            std::vector<uint64_t> buf(n * 8); for (size_t i = 0; i < n; i++) buf[i * 8] = (uint64_t)p[i] * 8;
            uint64_t x = 0; size_t it = 20000000; for (size_t i = 0; i < n && i < it; i++) x = buf[x];
            double t = now_sec(); for (size_t i = 0; i < it; i++) x = buf[x]; t = now_sec() - t;
            printf("%zu,%.3f%s\n", kb * 1024, t / it * 1e9, x == 1 ? " " : ""); fflush(stdout);
        }
        return 0;
    }
    if (mode == "one") {
        size_t n = std::stoull(argv[4]); perms(n); gen(src, n, argv[3], atoi(argv[5])); a = src; ref = src;
        for (auto &al : ALGOS) if (!strcmp(argv[2], al.name)) al.fn(a.data(), n, nullptr);
        std::sort(ref.begin(), ref.end()); if (strcmp(argv[2], "NONE")) check(a, ref, argv[2]);
        return 0;
    }
    bool cnt = mode == "count"; int reps = atoi(argv[5]);
    puts(cnt ? "algo,dist,n,seed,cmp,link,unions,merge,walk,extract,heapify,moves,scan"
             : "algo,dist,n,rep,pos,total,build,extract,instructions,cycles,invcsw");
    for (auto d : DISTS) { if (!in(d, argv[3])) continue;
        for (auto &ns : split(argv[4])) {
            size_t n = std::stoull(ns); perms(n);
            std::vector<int> ord; for (int i = 0; i < (int)(sizeof ALGOS / sizeof *ALGOS); i++) if (in(ALGOS[i].name, argv[2])) ord.push_back(i);
            for (int r = cnt ? 0 : -1; r < reps; r++) {                  // block -1 is an untimed warm-up
                gen(src, n, d, r < 0 ? 999 : r + 1); ref = src; std::sort(ref.begin(), ref.end());
                sm_state = 77 + r * 1000003ULL + n; for (size_t i = ord.size(); i > 1; i--) std::swap(ord[i - 1], ord[splitmix64() % i]);
                for (size_t q = 0; q < ord.size(); q++) {
                    Algo &al = ALGOS[ord[q]]; a = src; Phase ph; C.reset();
                    // small inputs: repeat so that one sample lasts about 1 ms or more
                    int inner = cnt || n >= 30000 ? 1 : (int)(30000 / n) + 1;
                    std::vector<std::vector<key_t32>> cp(inner - 1, src);
                    struct rusage u0, u1; getrusage(RUSAGE_SELF, &u0);
                    HW h0 = hw(); double t0 = now_sec();
                    al.fn(a.data(), n, &ph); double b = ph.build, e = ph.extract;
                    for (auto &c : cp) { al.fn(c.data(), n, &ph); b += ph.build; e += ph.extract; }
                    double t1 = now_sec(); HW h1 = hw(); getrusage(RUSAGE_SELF, &u1);
                    check(a, ref, al.name); if (r < 0) continue;
                    if (cnt) printf("%s,%s,%zu,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n", al.name, d, n, r,
                        (unsigned long long)C.cmp, (unsigned long long)C.link, (unsigned long long)C.unions, (unsigned long long)C.merge, (unsigned long long)C.walk,
                        (unsigned long long)C.extract, (unsigned long long)C.heapify, (unsigned long long)C.moves, (unsigned long long)C.scan);
                    else printf("%s,%s,%zu,%d,%zu,%.9f,%.9f,%.9f,%.0f,%.0f,%ld\n", al.name, d, n, r, q, (t1 - t0) / inner, b / inner, e / inner,
                        (double)(h1.ins - h0.ins) / inner, (double)(h1.cyc - h0.cyc) / inner, u1.ru_nivcsw - u0.ru_nivcsw);
                    fflush(stdout);
                }
            }
        }
    }
}
