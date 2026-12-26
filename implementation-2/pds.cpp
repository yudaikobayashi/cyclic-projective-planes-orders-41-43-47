// impl2: independent complete search for cyclic planar difference sets fixed by the multiplier q.
// Usage:
//   pds v q mode u canon excl1 korb lo hi
//     mode  : A = D contains fix + orbit(u);  B = D inside the non-units (plus fix)
//     u     : forced unit (mode A), ignored in B
//     canon : 1 = use the "second index" canonical pruning (LOG.md, N4), 0 = off
//     excl1 : 1 = forbid units congruent to 1 mod 3 (case A2 when 3 | v), 0 = off
//     korb  : number of 3-orbits wanted in total (0 = full PDS).  korb>0 gives the
//             truncated "Sidon" test used to validate the pruning.
//     lo hi : positions [lo,hi) in the root candidate list used as the 2nd orbit (mode A)
//             hi = -1 : only print the size of the root list.
// Output: lines "SOL e1 e2 ..." (sorted), last line "DONE nodes=.. cpu=.. sols=.. L0=.."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <windows.h>
using namespace std;
typedef unsigned long long u64;

static int v, q, k, N;
static vector<int> orb, repo, osz, negc, uinv;
static vector<char> unitf, elig;
static int E[256], ne;
static const int MAXW = 64;           // up to 4096 orbit ids
static const int MAXD = 48;
static u64 cov[MAXD][MAXW];
static int NW;
static int stamp[4096], tagc;
static u64 nodes, nsol;
static int Korb, canon, c2, uu;
static vector<vector<int>> lists;
static bool fullpds;

static inline bool bit(const u64* b, int i) { return (b[i >> 6] >> (i & 63)) & 1; }
static inline void setb(u64* b, int i) { b[i >> 6] |= 1ULL << (i & 63); }

// Can the 3-orbit of y be added to E (covered classes cv)?  Exact test.
static inline bool check(int y, const u64* cv) {
    ++tagc;
    int a = orb[(int)((long long)y * (q - 1) % v)];
    int b = negc[a];
    if (a == b || bit(cv, a) || bit(cv, b)) return false;
    stamp[a] = tagc; stamp[b] = tagc;
    for (int j = 0; j < ne; j++) {
        int d = y - E[j]; if (d < 0) d += v;
        a = orb[d]; b = negc[a];
        if (a == b || bit(cv, a) || bit(cv, b) || stamp[a] == tagc || stamp[b] == tagc) return false;
        stamp[a] = tagc; stamp[b] = tagc;
    }
    return true;
}
// add orbit of y: state m -> m+1 (caller guarantees check() passed)
static inline void push(int y, int m) {
    u64* c = cov[m + 1];
    memcpy(c, cov[m], NW * sizeof(u64));
    int a = orb[(int)((long long)y * (q - 1) % v)];
    setb(c, a); setb(c, negc[a]);
    for (int j = 0; j < ne; j++) {
        int d = y - E[j]; if (d < 0) d += v;
        a = orb[d]; setb(c, a); setb(c, negc[a]);
    }
    int y1 = (int)((long long)y * q % v), y2 = (int)((long long)y1 * q % v);
    E[ne++] = y; E[ne++] = y1; E[ne++] = y2;
}
static inline void pop() { ne -= 3; }

// canonical ("second index") test between candidate z and member y (both 3-orbit reps)
static inline bool canonpair(int z, int y) {
    if (elig[y] && orb[(int)((long long)z * uinv[y] % v)] < c2) return false;
    if (elig[z] && orb[(int)((long long)y * uinv[z] % v)] < c2) return false;
    return true;
}

static void solution() {
    vector<int> s(E, E + ne);
    sort(s.begin(), s.end());
    // brute-force check: all differences of ordered pairs distinct (and all covered if full)
    vector<int> cnt(v, 0);
    for (int a : s) for (int b : s) if (a != b) cnt[((a - b) % v + v) % v]++;
    bool ok = true;
    for (int g = 1; g < v; g++) { if (cnt[g] > 1) ok = false; if (fullpds && cnt[g] != 1) ok = false; }
    if (fullpds && (int)s.size() != k) ok = false;
    if (!ok) { fprintf(stderr, "INTERNAL ERROR: recorded set fails brute-force check\n"); exit(3); }
    nsol++;
    printf("SOL");
    for (int a : s) printf(" %d", a);
    printf("\n");
}

static void rec(int m, const int* L, int n, bool only0) {
    int need = Korb - m;
    if (need == 0) { solution(); return; }
    int* C = lists[m + 1].data();
    for (int i = 0; i + need <= n; i++) {
        if (only0 && i > 0) break;
        int y = L[i];
        push(y, m); nodes++;
        if (need == 1) { solution(); pop(); continue; }
        int cn = 0;
        const u64* cv = cov[m + 1];
        for (int j = i + 1; j < n; j++) {
            if (cn + (n - j) < need - 1) break;
            int z = L[j];
            if (canon && !canonpair(z, y)) continue;
            if (check(z, cv)) C[cn++] = z;
        }
        if (cn >= need - 1) rec(m + 1, C, cn, false);
        pop();
    }
}


// Knuth random-probe estimate of the number of nodes below (m, L); returns estimate, fills per-depth
static u64 rngs = 88172645463325252ULL;
static inline u64 rnd() { rngs ^= rngs << 13; rngs ^= rngs >> 7; rngs ^= rngs << 17; return rngs; }
static double pdepth[MAXD];
static double probe(int m, const int* L, int n, bool only0) {
    double w = 1, est = 0;
    int pushed = 0;
    while (true) {
        int need = Korb - m;
        if (need == 0) break;
        int br = only0 ? (n >= need ? 1 : 0) : n - need + 1;
        if (br <= 0) break;
        int i = only0 ? 0 : (int)(rnd() % br);
        only0 = false;
        w *= br; est += w; pdepth[m + 1] += w;
        int y = L[i];
        push(y, m); pushed++;
        if (need == 1) break;
        int* C = lists[m + 1].data();
        int cn = 0;
        const u64* cv = cov[m + 1];
        for (int j = i + 1; j < n; j++) {
            if (cn + (n - j) < need - 1) break;
            int z = L[j];
            if (canon && !canonpair(z, y)) continue;
            if (check(z, cv)) C[cn++] = z;
        }
        if (cn < need - 1) break;
        m++; L = C; n = cn;
    }
    while (pushed--) pop();
    return est;
}

static double cpusec() {
    FILETIME a, b, c, d;
    GetProcessTimes(GetCurrentProcess(), &a, &b, &c, &d);
    u64 kk = ((u64)c.dwHighDateTime << 32) | c.dwLowDateTime, uu2 = ((u64)d.dwHighDateTime << 32) | d.dwLowDateTime;
    return (kk + uu2) * 1e-7;
}

int main(int argc, char** argv) {
    if (argc < 10) { fprintf(stderr, "usage: pds v q mode u canon excl1 korb lo hi\n"); return 1; }
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    v = atoi(argv[1]); q = atoi(argv[2]); char mode = argv[3][0]; uu = atoi(argv[4]);
    canon = atoi(argv[5]); int excl1 = atoi(argv[6]); int korbArg = atoi(argv[7]);
    int lo = atoi(argv[8]), hi = atoi(argv[9]);
    k = q + 1;
    if (v != q * q + q + 1) { fprintf(stderr, "v != q^2+q+1\n"); return 1; }
    if ((long long)q * q % v * q % v != 1) { fprintf(stderr, "q^3 != 1\n"); return 1; }
    // orbits of x -> q x
    orb.assign(v, -1);
    for (int x = 0; x < v; x++) if (orb[x] < 0) {
        int id = (int)repo.size(); repo.push_back(x);
        int y = x, s = 0;
        do { orb[y] = id; s++; y = (int)((long long)y * q % v); } while (y != x);
        osz.push_back(s);
        if (s != 1 && s != 3) { fprintf(stderr, "bad orbit size\n"); return 1; }
    }
    N = (int)repo.size();
    if (N > 4096) { fprintf(stderr, "too many orbits\n"); return 1; }
    NW = (N + 63) / 64;
    negc.resize(N);
    for (int i = 0; i < N; i++) negc[i] = orb[(v - repo[i]) % v];
    unitf.assign(v, 0); uinv.assign(v, 0); elig.assign(v, 0);
    vector<int> fixpts;
    for (int x = 0; x < v; x++) if (osz[orb[x]] == 1) fixpts.push_back(x);
    vector<int> fix;
    if (fixpts.size() == 3) {
        if (k % 3 != 2 || v % 3 != 0) { fprintf(stderr, "unexpected\n"); return 1; }
        fix = { 0, v / 3 };
    } else if (fixpts.size() == 1) {
        if (k % 3 != 0) { fprintf(stderr, "unexpected\n"); return 1; }
    } else { fprintf(stderr, "unexpected fixed points\n"); return 1; }
    bool hasfix = !fix.empty();
    for (int x = 1; x < v; x++) if (std::gcd(x, v) == 1) unitf[x] = 1;
    if (mode == 'A') {
        if (!unitf[uu]) { fprintf(stderr, "u not a unit\n"); return 1; }
        for (int x = 1; x < v; x++) if (unitf[x]) {
            // inverse by brute force
            int iv = 0; for (int y = 1; y < v; y++) if ((long long)x * y % v == 1) { iv = y; break; }
            uinv[x] = (int)((long long)uu * iv % v);
            elig[x] = (!hasfix || (x % 3 == uu % 3));
        }
    } else canon = 0;
    int fullK = (k - (int)fix.size()) / 3;
    Korb = korbArg > 0 ? korbArg : fullK;
    fullpds = (Korb == fullK);
    lists.assign(MAXD, vector<int>(N + 4));
    // initial state: fix
    memset(cov, 0, sizeof(cov));
    ne = 0;
    for (int f : fix) E[ne++] = f;
    if (hasfix) { setb(cov[0], orb[v / 3]); setb(cov[0], orb[2 * (v / 3)]); }
    int m = 0;
    if (mode == 'A') {
        int y = repo[orb[uu]];
        if (!check(y, cov[0])) { printf("DONE nodes=0 cpu=0 sols=0 L0=0 (forced orbit invalid)\n"); return 0; }
        push(y, 0); m = 1;
    }
    // root candidate list
    vector<int> L0;
    for (int id = 0; id < N; id++) {
        if (osz[id] != 3) continue;
        int z = repo[id];
        if (mode == 'A' && id == orb[uu]) continue;
        if (mode == 'B' && unitf[z]) continue;
        if (excl1 && unitf[z] && z % 3 == 1) continue;
        if (check(z, cov[m])) L0.push_back(z);
    }
    int n0 = (int)L0.size();
    if (hi < 0) { printf("L0=%d N=%d Korb=%d\n", n0, N, Korb); return 0; }
    if (argc >= 11) {
        // probe mode: argv[10] = number of probes per chunk position, argv[11] = seed
        int np = atoi(argv[10]); if (argc >= 12) rngs ^= (u64)atoll(argv[11]) * 0x9E3779B97F4A7C15ULL;
        if (hi > n0) hi = n0;
        vector<int> tmp(n0 + 4);
        int yu = repo[orb[uu]];
        double tot = 0, tot2 = 0;
        for (int p = 0; p < np; p++) {
            int i = lo + (int)(rnd() % (hi - lo));
            int y = L0[i];
            c2 = orb[y];
            if (canon && !canonpair(y, yu)) continue;
            int tn = 0;
            tmp[tn++] = y;
            for (int j = i + 1; j < n0; j++) if (!canon || canonpair(L0[j], yu)) tmp[tn++] = L0[j];
            double e = probe(1, tmp.data(), tn, true) * (hi - lo);
            tot += e; tot2 += e * e;
        }
        double mean = tot / np, sd = sqrt((tot2 / np - mean * mean) / np);
        for (int d = 2; d <= Korb; d++) printf("depth %d est %.3e\n", d, pdepth[d] * (hi - lo) / np);
        printf("PROBE est_nodes=%.4e stderr=%.2e cpu=%.2f\n", mean, sd, cpusec());
        return 0;
    }
    if (mode == 'B') {
        rec(0, L0.data(), n0, false);
    } else {
        if (hi > n0) hi = n0;
        vector<int> tmp(n0 + 4);
        int yu = repo[orb[uu]];
        for (int i = lo; i < hi; i++) {
            int y = L0[i];
            c2 = orb[y];
            int tn = 0;
            if (canon && !canonpair(y, yu)) continue;
            tmp[tn++] = y;
            for (int j = i + 1; j < n0; j++) if (!canon || canonpair(L0[j], yu)) tmp[tn++] = L0[j];
            rec(1, tmp.data(), tn, true);
        }
    }
    printf("DONE nodes=%llu cpu=%.2f sols=%llu L0=%d\n", nodes, cpusec(), nsol, n0);
    return 0;
}
