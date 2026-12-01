// bench.cpp -- driver. Build twice: -DCOUNT (operation counts) and without
// (timing). Usage:
//   bench count  <sizes,...> <seeds>
//   bench time   <algo|all> <dist|all> <sizes,...> <reps>
//   bench one    <algo> <dist> <n> <seed>      (single run, for RSS / cachegrind)
#include "sorts.hpp"
#include <cstdio>
#include <cstring>
#include <string>
#include <ctime>
#include <sys/resource.h>

Counters C;
double now_sec() {
    timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static uint64_t sm_state;
static inline uint64_t splitmix64() {
    uint64_t z = (sm_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static const char *DISTS[] = {"random", "ascending", "descending", "fewunique", "nearlysorted"};
static std::vector<uint32_t> raw;
#ifdef STRKEY
static std::vector<char> strbuf;
#endif
static void gen(std::vector<key_t32> &out, size_t n, const std::string &d, uint64_t seed) {
    sm_state = seed * 0x2545F4914F6CDD1DULL + 12345;
    std::vector<uint32_t> &v = raw;
    v.resize(n);
    if (d == "random")          for (size_t i = 0; i < n; i++) v[i] = (uint32_t)splitmix64();
    else if (d == "ascending")  for (size_t i = 0; i < n; i++) v[i] = (uint32_t)i;
    else if (d == "descending") for (size_t i = 0; i < n; i++) v[i] = (uint32_t)(n - i);
    else if (d == "fewunique")  for (size_t i = 0; i < n; i++) v[i] = (uint32_t)(splitmix64() % 16);
    else if (d == "nearlysorted") {
        for (size_t i = 0; i < n; i++) v[i] = (uint32_t)i;
        size_t swaps = n / 100;   // 1% random transpositions
        for (size_t s = 0; s < swaps; s++) {
            size_t i = splitmix64() % n, j = splitmix64() % n; std::swap(v[i], v[j]);
        }
    } else { fprintf(stderr, "bad dist %s\n", d.c_str()); exit(1); }
#ifdef STRKEY
    strbuf.assign(n * (SKEYLEN + 1), 0);
    out.resize(n);
    for (size_t i = 0; i < n; i++) {
        char *p = &strbuf[i * (SKEYLEN + 1)];
        memset(p, 'k', SKEYLEN - 8);
        snprintf(p + SKEYLEN - 8, 9, "%08x", v[i]);
        out[i].p = p;
    }
#else
    out = v;
#endif
}

typedef void (*SortFn)(key_t32 *, size_t, Phase *);
struct Algo { const char *name; SortFn fn; };
static Algo ALGOS[] = {
    {"BHS-M", bhs_malloc}, {"BHS-P", bhs_pool}, {"BHS-F", bhs_fast},
    {"HS-C", hs_clrs}, {"HS-BU", hs_bottomup}, {"STD", ref_stdsort},
};

static std::vector<size_t> parse_sizes(const char *s) {
    std::vector<size_t> out; std::string t(s); size_t p = 0;
    while (p < t.size()) { size_t q = t.find(',', p); if (q == std::string::npos) q = t.size();
        out.push_back(std::stoull(t.substr(p, q - p))); p = q + 1; }
    return out;
}

static void check_sorted(const std::vector<key_t32> &a, std::vector<key_t32> ref, const char *who) {
    std::sort(ref.begin(), ref.end());
    if (a != ref) { fprintf(stderr, "SORT FAILURE in %s (n=%zu)\n", who, a.size()); exit(2); }
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    std::string mode = argv[1];
    std::vector<key_t32> in, a;
    if (mode == "count") {
        auto sizes = parse_sizes(argv[2]); int seeds = atoi(argv[3]);
        printf("algo,dist,n,seed,cmp,link,unions,merge,walk,extract,heapify,moves,scan\n");
        for (auto &al : ALGOS) for (auto d : DISTS) for (size_t n : sizes) for (int s = 0; s < seeds; s++) {
            if (std::string(d) != "random" && std::string(d) != "fewunique" &&
                std::string(d) != "nearlysorted" && s > 0) break;   // deterministic inputs: one run
            gen(in, n, d, s + 1); a = in; C.reset();
            al.fn(a.data(), n, nullptr);
            check_sorted(a, in, al.name);
            printf("%s,%s,%zu,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n", al.name, d, n, s,
                   (unsigned long long)C.cmp, (unsigned long long)C.link, (unsigned long long)C.unions,
                   (unsigned long long)C.merge, (unsigned long long)C.walk, (unsigned long long)C.extract,
                   (unsigned long long)C.heapify, (unsigned long long)C.moves, (unsigned long long)C.scan);
        }
    } else if (mode == "time") {
        std::string an = argv[2], dn = argv[3]; auto sizes = parse_sizes(argv[4]); int reps = atoi(argv[5]);
        printf("algo,dist,n,rep,total,build,extract\n");
        for (auto &al : ALGOS) {
            if (an != "all" && an != al.name) continue;
            for (auto d : DISTS) {
                if (dn != "all" && dn != d) continue;
                for (size_t n : sizes) {
                    // one untimed warm-up run
                    gen(in, n, d, 999); a = in; al.fn(a.data(), n, nullptr);
                    for (int r = 0; r < reps; r++) {
                        gen(in, n, d, r + 1); a = in;
                        Phase ph;
                        double t0 = now_sec();
                        al.fn(a.data(), n, nullptr);
                        double t1 = now_sec();
                        if (r == 0) check_sorted(a, in, al.name);
                        // second run on the same input for the phase split
                        a = in; al.fn(a.data(), n, &ph);
                        printf("%s,%s,%zu,%d,%.9f,%.9f,%.9f\n", al.name, d, n, r, t1 - t0, ph.build, ph.extract);
                        fflush(stdout);
                    }
                }
            }
        }
    } else if (mode == "one") {
        std::string an = argv[2], d = argv[3]; size_t n = std::stoull(argv[4]); int seed = atoi(argv[5]);
        gen(in, n, d, seed); a = in;
        struct rusage r0; getrusage(RUSAGE_SELF, &r0);
        for (auto &al : ALGOS) if (an == al.name) al.fn(a.data(), n, nullptr);
        struct rusage r1; getrusage(RUSAGE_SELF, &r1);
        if (an != "NONE") check_sorted(a, in, an.c_str()); else { std::vector<key_t32> t = in; std::sort(t.begin(), t.end()); }
        printf("%s,%s,%zu,%ld,%ld\n", an.c_str(), d.c_str(), n, r0.ru_maxrss, r1.ru_maxrss);
    }
    return 0;
}
