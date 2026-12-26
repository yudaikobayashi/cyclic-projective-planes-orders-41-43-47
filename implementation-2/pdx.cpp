// impl2 (exact-cover version): independent complete search for cyclic planar difference sets fixed by the multiplier q.
// Usage:
//   pds v q mode u canon excl1 korb lo hi
//     mode  : A = D contains fix + orbit(u);  B = D inside the non-units (plus fix)
//     u     : forced unit (mode A), ignored in B
//     canon : 1 = use the "second index" canonical pruning (LOG.md, N4), 0 = off
//     excl1 : 1 = forbid units congruent to 1 mod 3 (case A2 when 3 | v), 0 = off
//     korb  : number of 3-orbits wanted in total (0 = full PDS).  korb>0 gives the
//             truncated "Sidon" test used to validate the pruning.
//     lo hi : range [lo,hi) of root options (ways of covering the first chosen difference class)
//             hi = -2 : only print the number of root options.   (canon is ignored here)
// Output: lines "SOL e1 e2 ..." (sorted), last line "DONE nodes=.. cpu=.. sols=.. L0=.."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <windows.h>
#include <x86intrin.h>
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
static int Korb, canon, uu;
static int NT = 0;                 // number of orbit types (0 = no caps)
static vector<int> typ;            // type of each orbit id
static int capT[64], cntT[64];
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
    if (NT) cntT[typ[orb[y]]]++;
}
static inline void pop() { ne -= 3; if (NT) cntT[typ[orb[E[ne]]]]--; }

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


// ---------------- exact-cover style search with pairwise-compatibility core ----------------
// Node = (S, C): S current union of orbits (E, cov[m]); C = list of 3-orbit reps each of which
// can be added to S (exact test).  At a node:
//  1. B_c = set of difference classes created by adding c to S (both signs).
//  2. c ~ c' ("compatible") iff S+c+c' has all differences distinct (exact, see LOG N5).
//  3. r = number of orbits still needed.  Repeatedly delete candidates with fewer than r-1
//     compatible partners (they cannot be in a solution).  If fewer than r remain: dead end.
//  4. ways[g] = #candidates c with g in B_c + #compatible pairs {c,c'} whose mutual differences
//     contain g.  Pick the uncovered class g with fewest ways and branch on each way.
struct Lvl {
    vector<u64> B;      // n * NW
    vector<u64> adj;    // n * AW
    vector<int> deg, alive, w, wp, opt, stk;
    vector<u64> am;
    vector<int> cl;     // candidate list storage for this level
};
static vector<Lvl> lv;
static u64 attempts;
static u64 rngs = 88172645463325252ULL;
static inline u64 rnd() { rngs ^= rngs << 13; rngs ^= rngs >> 7; rngs ^= rngs << 17; return rngs; }
static double pdepth[MAXD];

static inline int pairclasses(int y, int y1, int y2, int z, int* a) {
    int d = y - z; if (d < 0) d += v; a[0] = orb[d];
    d = y1 - z; if (d < 0) d += v; a[1] = orb[d];
    d = y2 - z; if (d < 0) d += v; a[2] = orb[d];
    a[3] = negc[a[0]]; a[4] = negc[a[1]]; a[5] = negc[a[2]];
    return 0;
}

// ---- bit-parallel clique existence test (greedy colouring bound) on the compatibility graph ----
static const u64* cq_adj; static int cq_AW;
static vector<u64> cq_bits;          // per depth: P, U, Q
static vector<int> cq_ord, cq_col;   // per depth: n each
static int cq_n;
static int cq_stack[64];
static long long cq_budget; static bool cq_over;
static u64 st_cq;
// is there an r-clique inside P (|P| = cnt)?  If yes, the clique is cq_stack[depth .. depth+r-1].
static bool cex(u64* P, int cnt, int r, int depth) {
    if (r == 0) return true;
    if (cnt < r) return false;
    int AW = cq_AW;
    if (r == 1) { for (int t = 0; t < AW; t++) if (P[t]) { cq_stack[depth] = t * 64 + __builtin_ctzll(P[t]); return true; } return false; }
    st_cq++;
    if (--cq_budget < 0) { cq_over = true; return true; }
    u64* U = cq_bits.data() + (size_t)(3 * depth + 1) * AW;
    u64* Q = U + AW;
    int* ord = cq_ord.data() + (size_t)depth * cq_n;
    int* col = cq_col.data() + (size_t)depth * cq_n;
    memcpy(U, P, AW * sizeof(u64));
    int k = 0, idx = 0, left = cnt;
    while (left) {
        k++;
        memcpy(Q, U, AW * sizeof(u64));
        for (int wd = 0; wd < AW; wd++) {
            while (Q[wd]) {
                int x = wd * 64 + __builtin_ctzll(Q[wd]);
                const u64* r2 = cq_adj + (size_t)x * AW;
                for (int t = wd; t < AW; t++) Q[t] &= ~r2[t];
                Q[wd] &= ~(1ULL << (x & 63));
                U[wd] &= ~(1ULL << (x & 63));
                ord[idx] = x; col[idx] = k; idx++; left--;
            }
        }
    }
    u64* NP = cq_bits.data() + (size_t)(3 * (depth + 1)) * AW;
    for (int t = idx - 1; t >= 0; t--) {
        if (col[t] < r) return false;
        int x = ord[t];
        const u64* r2 = cq_adj + (size_t)x * AW;
        int c2 = 0;
        for (int wd = 0; wd < AW; wd++) { NP[wd] = P[wd] & r2[wd]; c2 += __builtin_popcountll(NP[wd]); }
        cq_stack[depth] = x;
        if (cex(NP, c2, r - 1, depth + 1)) return true;
        P[x >> 6] &= ~(1ULL << (x & 63));
    }
    return false;
}
static long long CQB1 = 200, CQB2 = 50, CQB2T = 0, CQB3 = 300;
static int GW = 1;
static u64 st_over[64];
// builds option list for node (m, C, n) in lv[m]; returns number of options.
// options: (i, j) indices into C; j = -1 for a single orbit.
static u64 tk[8];
#define TICK(k) tk[k] -= __rdtsc()
#define TOCK(k) tk[k] += __rdtsc()
static u64 st_calls[64], st_n[64], st_na[64], st_opt[64], st_dead[64];
static int options_impl(int m, const int* C, int n);
static int options(int m, const int* C, int n) { TICK(4); int r = options_impl(m, C, n); TOCK(4); return r; }
static int options_impl(int m, const int* C, int n) {
    Lvl& L = lv[m];
    st_calls[m]++; st_n[m] += n; st_dead[m]++;
    int need = Korb - m;
    const u64* cv = cov[m];
    int AW = (n + 63) / 64;
    u64* B = L.B.data(); u64* adj = L.adj.data();
    int* deg = L.deg.data();
    TICK(0);
    memset(B, 0, (size_t)n * NW * sizeof(u64));
    for (int i = 0; i < n; i++) {
        int y = C[i]; u64* b = B + (size_t)i * NW;
        int a = orb[(int)((long long)y * (q - 1) % v)]; setb(b, a); setb(b, negc[a]);
        for (int j = 0; j < ne; j++) { int d = y - E[j]; if (d < 0) d += v; a = orb[d]; setb(b, a); setb(b, negc[a]); }
    }
    int na = n;
    char* alive = (char*)L.alive.data();
    memset(alive, 1, n);
    if (need >= 2) {
        memset(adj, 0, (size_t)n * AW * sizeof(u64));
        memset(deg, 0, n * sizeof(int));
        int a[6];
        for (int i = 0; i < n; i++) {
            int y = C[i];
            int y1 = (int)((long long)y * q % v), y2 = (int)((long long)y1 * q % v);
            const u64* bi = B + (size_t)i * NW;
            for (int j = i + 1; j < n; j++) {
                const u64* bj = B + (size_t)j * NW;
                u64 x = 0;
                for (int t = 0; t < NW; t++) x |= bi[t] & bj[t];
                if (x) continue;
                pairclasses(y, y1, y2, C[j], a);
                if (a[0] == a[1] || a[0] == a[2] || a[1] == a[2] || a[0] == a[4] || a[0] == a[5] || a[1] == a[3] || a[1] == a[5] || a[2] == a[3] || a[2] == a[4]
                    || a[0] == a[3] || a[1] == a[4] || a[2] == a[5]) continue;
                bool bad = false;
                for (int t = 0; t < 6; t++) if (bit(cv, a[t]) || bit(bi, a[t]) || bit(bj, a[t])) { bad = true; break; }
                if (bad) continue;
                adj[(size_t)i * AW + (j >> 6)] |= 1ULL << (j & 63);
                adj[(size_t)j * AW + (i >> 6)] |= 1ULL << (i & 63);
                deg[i]++; deg[j]++;
            }
        }
        TOCK(0); TICK(1);
        // core: delete vertices with deg < need-1
        int th = need - 1;
        int* stk = L.stk.data(); int sp = 0;
        for (int i = 0; i < n; i++) if (deg[i] < th) { alive[i] = 0; stk[sp++] = i; }
        while (sp) {
            int i = stk[--sp]; na--;
            const u64* r = adj + (size_t)i * AW;
            for (int wd = 0; wd < AW; wd++) {
                u64 x = r[wd];
                while (x) {
                    int j = wd * 64 + __builtin_ctzll(x); x &= x - 1;
                    if (alive[j] && --deg[j] < th) { alive[j] = 0; stk[sp++] = j; }
                }
            }
        }
        if (na < need) { TOCK(1); return 0; }
        u64* am = L.am.data();
        for (int t = 0; t < AW; t++) am[t] = 0;
        for (int i = 0; i < n; i++) if (alive[i]) am[i >> 6] |= 1ULL << (i & 63);
        // clique test on the compatibility graph (sound only when it terminates within budget)
        if (need >= 3) {
            cq_adj = adj; cq_AW = AW; cq_n = n;
            char* live = (char*)L.stk.data();
            memset(live, 0, n);
            u64* P = cq_bits.data();
            // (i) whole-graph test: is there any need-clique?
            for (int t = 0; t < AW; t++) P[t] = am[t];
            cq_budget = CQB1; cq_over = false;
            bool ex = cex(P, na, need, 0);
            if (!ex) { TOCK(1); return 0; }
            if (cq_over) st_over[m]++;
            else for (int t = 0; t < need; t++) live[cq_stack[t]] = 1;
            // (ii) delete candidates lying in no need-clique (as far as the budget allows)
            long long tot = CQB2T;
            for (int i = 0; i < n && tot > 0; i++) if (alive[i] && !live[i]) {
                const u64* r = adj + (size_t)i * AW;
                int cnt = 0;
                for (int t = 0; t < AW; t++) { P[t] = r[t] & am[t]; cnt += __builtin_popcountll(P[t]); }
                cq_over = false; cq_budget = CQB2;
                bool e2 = cex(P, cnt, need - 1, 0);
                tot -= CQB2 - cq_budget;
                if (e2) {
                    if (cq_over) continue;
                    live[i] = 1;
                    for (int t = 0; t < need - 1; t++) live[cq_stack[t]] = 1;
                } else {
                    alive[i] = 0; am[i >> 6] &= ~(1ULL << (i & 63)); na--;
                    if (na < need) { TOCK(1); return 0; }
                }
            }
        }
        TOCK(1);
    } else TOCK(0);
    if (NT) {
        int av[64]; for (int t = 0; t < NT; t++) av[t] = 0;
        for (int i = 0; i < n; i++) if (alive[i]) av[typ[orb[C[i]]]]++;
        for (int t = 0; t < NT; t++) if (av[t] < capT[t] - cntT[t]) return 0;
    }
    int* w = L.w.data();
    memset(w, 0, N * sizeof(int));
    for (int i = 0; i < n; i++) if (alive[i]) {
        const u64* b = B + (size_t)i * NW;
        for (int wd = 0; wd < NW; wd++) { u64 x = b[wd]; while (x) { w[wd * 64 + __builtin_ctzll(x)]++; x &= x - 1; } }
    }
    // counting bound 1: the singles must cover exactly need*2*(ne+1) classes
    {
        int cs = 0;
        for (int id = 0; id < N; id++) if (w[id]) cs++;
        if (cs < need * 2 * (ne + 1)) return 0;
    }
    if (need >= 2) {
        int a[6];
        int cp = 0;
        int* wp = L.wp.data();
        memset(wp, 0, N * sizeof(int));
        for (int i = 0; i < n; i++) if (alive[i]) {
            int y = C[i];
            int y1 = (int)((long long)y * q % v), y2 = (int)((long long)y1 * q % v);
            const u64* r = adj + (size_t)i * AW;
            for (int wd = i >> 6; wd < AW; wd++) {
                u64 x = r[wd];
                while (x) {
                    int j = wd * 64 + __builtin_ctzll(x); x &= x - 1;
                    if (j <= i || !alive[j]) continue;
                    pairclasses(y, y1, y2, C[j], a);
                    for (int t = 0; t < 6; t++) { if (!wp[a[t]]) cp++; wp[a[t]]++; }
                }
            }
        }
        // counting bound 2: the pairs must cover exactly 3*need*(need-1) classes
        if (cp < 3 * need * (need - 1)) return 0;
    }
    // choose the uncovered class: a class without any way kills the node; otherwise minimise
    // GW*(#single ways) + (#pair ways)   (any choice is sound)
    int g = -1, bw = 0; long long bs = 1LL << 60;
    {
        const int* wp = L.wp.data();
        for (int id = 0; id < N; id++) if (osz[id] == 3 && !bit(cv, id)) {
            int tw = w[id] + (need >= 2 ? wp[id] : 0);
            if (tw == 0) return 0;
            long long sc = (long long)GW * w[id] + (need >= 2 ? wp[id] : 0);
            if (sc < bs) { bs = sc; g = id; bw = tw; }
        }
    }
    if (g < 0) return 0;
    int* opt = L.opt.data();
    int no = 0;
    for (int i = 0; i < n; i++) if (alive[i] && bit(B + (size_t)i * NW, g)) { opt[2 * no] = i; opt[2 * no + 1] = -1; no++; }
    if (need >= 2) {
        int a[6];
        for (int i = 0; i < n; i++) if (alive[i]) {
            int y = C[i];
            int y1 = (int)((long long)y * q % v), y2 = (int)((long long)y1 * q % v);
            const u64* r = adj + (size_t)i * AW;
            for (int wd = i >> 6; wd < AW; wd++) {
                u64 x = r[wd];
                while (x) {
                    int j = wd * 64 + __builtin_ctzll(x); x &= x - 1;
                    if (j <= i || !alive[j]) continue;
                    pairclasses(y, y1, y2, C[j], a);
                    if (a[0] == g || a[1] == g || a[2] == g || a[3] == g || a[4] == g || a[5] == g) { opt[2 * no] = i; opt[2 * no + 1] = j; no++; }
                }
            }
        }
    }
    st_dead[m]--; st_na[m] += na; st_opt[m] += no;
    if (no != bw) { fprintf(stderr, "INTERNAL ERROR: option count %d != ways %d\n", no, bw); exit(4); }
    return no;
}
// candidate list of the child reached by option (i,j) of node (m,C,n); state must already be pushed to level m2
static inline int childlist(int m, const int* C, int n, int i, int j, int m2) {
    Lvl& L = lv[m];
    int* O = lv[m2].cl.data();
    const char* alive = (const char*)L.alive.data();
    int need = Korb - m;
    int cn = 0;
    const u64* cv = cov[m2];
    if (need >= 2) {
        int AW = (n + 63) / 64;
        const u64* ri = L.adj.data() + (size_t)i * AW;
        const u64* rj = j >= 0 ? L.adj.data() + (size_t)j * AW : ri;
        for (int wd = 0; wd < AW; wd++) {
            u64 x = ri[wd] & rj[wd];
            while (x) {
                int z = wd * 64 + __builtin_ctzll(x); x &= x - 1;
                if (!alive[z]) continue;
                if (NT && cntT[typ[orb[C[z]]]] >= capT[typ[orb[C[z]]]]) continue;
                if (check(C[z], cv)) O[cn++] = C[z];
                else if (j < 0) { fprintf(stderr, "INTERNAL ERROR: compatible pair fails exact check\n"); exit(5); }
            }
        }
    }
    return cn;
}
static void rec(int m, const int* C, int n);
static u64 st_prekill;
static void branch(int m, const int* C, int n, int i, int j) {
    attempts++;
    {
        // cheap pre-test on this node's compatibility graph: the rest of the solution must be a
        // clique inside the common neighbourhood of the chosen orbit(s)
        Lvl& L = lv[m];
        int need = Korb - m, r = need - (j >= 0 ? 2 : 1);
        if (r >= 1 && CQB3 > 0) {
            int AW = (n + 63) / 64;
            const u64* ri = L.adj.data() + (size_t)i * AW;
            const u64* rj = j >= 0 ? L.adj.data() + (size_t)j * AW : ri;
            const u64* am = L.am.data();
            u64* P = cq_bits.data();
            int cnt = 0;
            for (int t = 0; t < AW; t++) { P[t] = ri[t] & rj[t] & am[t]; cnt += __builtin_popcountll(P[t]); }
            if (cnt < r) { st_prekill++; return; }
            TICK(3);
            if (r >= 2) {
                cq_adj = L.adj.data(); cq_AW = AW; cq_n = n; cq_budget = CQB3; cq_over = false;
                if (!cex(P, cnt, r, 0)) { st_prekill++; TOCK(3); return; }
            }
            TOCK(3);
        }
    }
    push(C[i], m);
    if (j < 0) {
        nodes++;
        int cn = childlist(m, C, n, i, -1, m + 1);
        rec(m + 1, lv[m + 1].cl.data(), cn);
    } else {
        if (!check(C[j], cov[m + 1])) { fprintf(stderr, "INTERNAL ERROR: compatible pair fails exact check (2)\n"); exit(5); }
        push(C[j], m + 1); nodes++;
        int cn = childlist(m, C, n, i, j, m + 2);
        rec(m + 2, lv[m + 2].cl.data(), cn);
        pop();
    }
    pop();
}
static void rec(int m, const int* C, int n) {
    int need = Korb - m;
    if (need == 0) { solution(); return; }
    if (n < need) return;
    int no = options(m, C, n);
    const int* opt = lv[m].opt.data();
    for (int t = 0; t < no; t++) branch(m, C, n, opt[2 * t], opt[2 * t + 1]);
}
// Knuth probe below option (i,j) of node (m,C,n); returns estimated number of nodes
static double probe(int m, const int* C, int n, int i, int j) {
    double w = 1, est = 0;
    int pushed = 0;
    while (true) {
        push(C[i], m); pushed++;
        int m2 = m + 1;
        if (j >= 0) { push(C[j], m + 1); pushed++; m2 = m + 2; }
        est += w; pdepth[m2] += w;
        int cn = childlist(m, C, n, i, j, m2);
        m = m2; C = lv[m].cl.data(); n = cn;
        int need = Korb - m;
        if (need == 0 || n < need) break;
        int no = options(m, C, n);
        if (no == 0) break;
        int t = (int)(rnd() % no);
        w *= no; i = lv[m].opt[2 * t]; j = lv[m].opt[2 * t + 1];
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
        for (int x = 1; x < v; x++) if (unitf[x]) {
            // inverse by brute force
            int iv = 0; for (int y = 1; y < v; y++) if ((long long)x * y % v == 1) { iv = y; break; }
            uinv[x] = iv;

        }
    } else canon = 0;
    int fullK = (k - (int)fix.size()) / 3;
    Korb = korbArg > 0 ? korbArg : fullK;
    fullpds = (Korb == fullK);
    if (!fullpds) { fprintf(stderr, "pdx needs the full problem (korb=0)\n"); return 1; }
    lists.assign(MAXD, vector<int>(N + 4));
    // initial state: fix
    memset(cov, 0, sizeof(cov));
    ne = 0;
    for (int f : fix) E[ne++] = f;
    if (hasfix) { setb(cov[0], orb[v / 3]); setb(cov[0], orb[2 * (v / 3)]); }
    // optional residue caps: env CAPS = "p:a0,a1,...,a_{p-1}"  (number of elements of D in each residue mod p)
    if (const char* cs = getenv("CAPS")) if (*cs) {
        int p = atoi(cs); const char* t = strchr(cs, ':');
        if (!t || p < 2 || v % p) { fprintf(stderr, "bad CAPS\n"); return 1; }
        vector<int> av; t++;
        while (true) { av.push_back(atoi(t)); t = strchr(t, ','); if (!t) break; t++; }
        if ((int)av.size() != p) { fprintf(stderr, "bad CAPS length\n"); return 1; }
        vector<int> tid(p, -1);
        for (int r = 0; r < p; r++) if (tid[r] < 0) {
            int x = r; do { tid[x] = NT; if (av[x] != av[r]) { fprintf(stderr, "CAPS not q-invariant\n"); return 1; } x = (int)((long long)x * q % p); } while (x != r);
            NT++;
        }
        if (NT > 64) { fprintf(stderr, "too many types\n"); return 1; }
        int tot = 0; for (int r = 0; r < p; r++) { capT[tid[r]] += av[r]; tot += av[r]; }
        if (tot != k) { fprintf(stderr, "CAPS sum != k\n"); return 1; }
        for (int f : fix) capT[tid[f % p]]--;
        for (int t2 = 0; t2 < NT; t2++) { if (capT[t2] < 0 || capT[t2] % 3) { fprintf(stderr, "CAPS not integral\n"); return 1; } capT[t2] /= 3; }
        typ.assign(N, 0);
        for (int id = 0; id < N; id++) typ[id] = tid[repo[id] % p];
    }
    int m = 0;
    if (mode == 'A') {
        int y = repo[orb[uu]];
        if (osz[orb[uu]] != 3) { fprintf(stderr, "forced element must lie in a 3-orbit\n"); return 1; }
        if (!check(y, cov[0]) || (NT && capT[typ[orb[y]]] < 1)) { printf("DONE nodes=0 attempts=0 cpu=0 sols=0 L0=0 (forced orbit invalid)\n"); return 0; }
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
        if (NT && cntT[typ[id]] >= capT[typ[id]]) continue;
        if (check(z, cov[m])) L0.push_back(z);
    }
    int n0 = (int)L0.size();
    lv.resize(MAXD);
    {
        // level sizes: candidate lists shrink quickly; allocate full size for the first levels only
        for (int d = 0; d < MAXD; d++) {
            int cap = (d <= m + 2) ? n0 + 4 : n0 + 4;
            Lvl& L = lv[d];
            L.cl.assign(cap, 0); L.deg.assign(cap, 0); L.alive.assign(cap / 4 + 4, 0); L.stk.assign(cap, 0);
            L.w.assign(N + 4, 0); L.wp.assign(N + 4, 0); L.am.assign(cap / 64 + 2, 0);
        }
    }
    auto prep = [&](int d, int n) {
        Lvl& L = lv[d];
        size_t AW = (n + 63) / 64;
        if (L.B.size() < (size_t)n * NW) L.B.resize((size_t)n * NW);
        if (L.adj.size() < (size_t)n * AW) L.adj.resize((size_t)n * AW);
        if (L.opt.size() < (size_t)2 * 4 * (n + N) + 16) L.opt.resize((size_t)2 * 4 * (n + N) + 16);
    };
    for (int d = 0; d < MAXD; d++) prep(d, n0);
    cq_bits.assign((size_t)3 * 40 * (n0 / 64 + 2), 0); cq_ord.assign((size_t)40 * (n0 + 4), 0); cq_col.assign((size_t)40 * (n0 + 4), 0);
    if (const char* e = getenv("CQB1")) CQB1 = atoll(e);
    if (const char* e = getenv("CQB2")) CQB2 = atoll(e);
    if (const char* e = getenv("CQB2T")) CQB2T = atoll(e);
    if (const char* e = getenv("CQB3")) CQB3 = atoll(e);
    if (const char* e = getenv("GW")) GW = atoi(e);
    int rno = 0;
    if (Korb - m == 0) solution();
    else if (n0 >= Korb - m) rno = options(m, L0.data(), n0);
    vector<int> ropt(lv[m].opt.begin(), lv[m].opt.begin() + 2 * rno);
    if (hi < -1) { printf("L0=%d N=%d Korb=%d ROOTOPT=%d\n", n0, N, Korb, rno); return 0; }
    if (hi > rno) hi = rno;
    if (argc >= 11) {
        int np = atoi(argv[10]); if (argc >= 12) rngs ^= (u64)atoll(argv[11]) * 0x9E3779B97F4A7C15ULL;
        double tot = 0, tot2 = 0;
        for (int p = 0; p < np; p++) {
            int i = lo + (int)(rnd() % (hi - lo));
            double e = probe(m, L0.data(), n0, ropt[2 * i], ropt[2 * i + 1]) * (hi - lo);
            tot += e; tot2 += e * e;
        }
        double mean = tot / np, sd = sqrt((tot2 / np - mean * mean) / np);
        for (int d = 2; d <= Korb; d++) printf("depth %d est %.3e\n", d, pdepth[d] * (hi - lo) / np);
        printf("PROBE est_nodes=%.4e stderr=%.2e cpu=%.2f\n", mean, sd, cpusec());
        return 0;
    }
    for (int i = lo; i < hi; i++) branch(m, L0.data(), n0, ropt[2 * i], ropt[2 * i + 1]);
    if (getenv("STATS")) for (int d = 0; d < 30; d++) if (st_calls[d]) fprintf(stderr, "m=%d calls=%llu over=%llu avg_n=%.1f dead=%llu avg_na=%.1f avg_opt=%.2f\n", d, st_calls[d], st_over[d], (double)st_n[d] / st_calls[d], st_dead[d], (double)st_na[d] / (st_calls[d] - st_dead[d] + 1e-9), (double)st_opt[d] / (st_calls[d] - st_dead[d] + 1e-9));
    if (getenv("STATS")) fprintf(stderr, "ticks: build=%.2f core/clique=%.2f options_total=%.2f prekill=%.2f (1e9 cycles)\n", tk[0] * 1e-9, tk[1] * 1e-9, tk[4] * 1e-9, tk[3] * 1e-9);
    if (getenv("STATS")) fprintf(stderr, "cex calls=%llu prekill=%llu\n", st_cq, st_prekill);
    printf("DONE nodes=%llu attempts=%llu cpu=%.2f sols=%llu L0=%d\n", nodes, attempts, cpusec(), nsol, n0);
    return 0;
}
