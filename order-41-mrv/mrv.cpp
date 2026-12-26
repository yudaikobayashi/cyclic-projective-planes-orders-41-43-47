// Enumerate all planar difference sets D in Z_p (p = n^2+n+1 prime, n = q^e) that are fixed by
// multiplication by q (equivalently: the unique translate with sum 0, Hall's multiplier theorem),
// normalized so that the M-orbit of 1 lies in D (M = <q> in F_p^*).
// Search: D is a union of M-orbits; difference classes = nonzero M-orbits (each must be covered exactly once).
// Branch on the uncovered difference class with fewest covering options (MRV); an option adds one or two orbits.
// usage: mrv p q mode [args]
//   mode count            : print root options count
//   mode run lo hi out    : run root options lo..hi-1, write solutions + "done i" lines to out (append)
//   mode all out          : run everything
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath>
using namespace std;
typedef long long ll;
int p, q, mu, d, m; // m = number of nonzero orbits
vector<int> orb;      // orbit id of element (0 -> 0 if zero orbit used, nonzero -> 1..m)
vector<int> rep;      // rep[o]
vector<int> qp;       // q^s mod p
bool zeroIn;
ll mulm(ll a, ll b) { return a * b % p; }
inline int sub(int a, int b) { int r = a - b; return r < 0 ? r + p : r; }
// classes produced by pair (X,Y), X != Y
inline int pairClasses(int X, int Y, int* out) {
    int k = 0;
    if (X == 0 || Y == 0) { int Z = X == 0 ? Y : X; int z = rep[Z]; out[k++] = orb[z]; out[k++] = orb[p - z]; return k; }
    int x = rep[X], y = rep[Y];
    for (int s = 0; s < mu; s++) { int xs = (int)mulm(x, qp[s]), ys = (int)mulm(y, qp[s]); out[k++] = orb[sub(xs, y)]; out[k++] = orb[sub(ys, x)]; }
    return k;
}
inline int selfClasses(int X, int* out) {
    if (X == 0) return 0;
    int k = 0, x = rep[X];
    for (int s = 1; s < mu; s++) out[k++] = orb[sub((int)mulm(x, qp[s]), x)];
    return k;
}
vector<int> S; // chosen orbits
int elems;     // number of elements in S
vector<char> covered;
vector<int> stamp; int curStamp = 1;
long long nodes = 0;
vector<vector<int>> sols;
FILE* outf = nullptr;
int osize(int o) { return o == 0 ? 1 : mu; }
// classes newly covered by adding orbit X to current S (X not in S). returns count, or -1 if invalid
int addClasses(int X, vector<int>& buf) {
    static int tmp[4096];
    buf.clear(); curStamp++;
    int k = selfClasses(X, tmp);
    for (int i = 0; i < k; i++) { int c = tmp[i]; if (covered[c] || stamp[c] == curStamp) return -1; stamp[c] = curStamp; buf.push_back(c); }
    for (int s : S) {
        k = pairClasses(X, s, tmp);
        for (int i = 0; i < k; i++) { int c = tmp[i]; if (covered[c] || stamp[c] == curStamp) return -1; stamp[c] = curStamp; buf.push_back(c); }
    }
    return (int)buf.size();
}
bool tryAdd(int X, vector<int>& undo) {
    vector<int> buf;
    if (addClasses(X, buf) < 0) return false;
    for (int c : buf) { covered[c] = 1; undo.push_back(c); }
    S.push_back(X); elems += osize(X);
    return true;
}
void removeLast(int cntOrbits, vector<int>& undo) {
    for (int c : undo) covered[c] = 0;
    for (int i = 0; i < cntOrbits; i++) { elems -= osize(S.back()); S.pop_back(); }
}
bool checkPDS(const vector<int>& D) {
    vector<char> u(p, 0);
    for (int a : D) for (int b : D) if (a != b) { int e = sub(a, b); if (u[e]) return false; u[e] = 1; }
    return true;
}
void report() {
    vector<int> D;
    for (int o : S) { if (o == 0) D.push_back(0); else for (int s = 0; s < mu; s++) D.push_back((int)mulm(rep[o], qp[s])); }
    sort(D.begin(), D.end());
    if ((int)D.size() != d || !checkPDS(D)) { fprintf(stderr, "BUG: invalid solution\n"); exit(2); }
    sols.push_back(D);
    if (outf) { fprintf(outf, "sol"); for (int x : D) fprintf(outf, " %d", x); fprintf(outf, "\n"); fflush(outf); }
}
// filtered candidate list: orbits not in S that can be added
void filterCands(const vector<int>& in, vector<int>& out) {
    out.clear(); vector<int> buf;
    for (int X : in) { if (elems + osize(X) > d) continue; if (addClasses(X, buf) >= 0) out.push_back(X); }
}
struct Opt { int a, b; }; // b = -1 for single
vector<int> cnt;
void collectOptions(const vector<int>& C, int target, vector<Opt>& opts, bool counting) {
    static int tmp[4096];
    int room = d - elems;
    for (int X : C) {
        int k = selfClasses(X, tmp);
        for (int i = 0; i < k; i++) { int c = tmp[i]; if (counting) cnt[c]++; else if (c == target) opts.push_back({X, -1}); }
        for (int s : S) { k = pairClasses(X, s, tmp);
            for (int i = 0; i < k; i++) { int c = tmp[i]; if (counting) cnt[c]++; else if (c == target) opts.push_back({X, -1}); } }
    }
    for (size_t i = 0; i < C.size(); i++) for (size_t j = i + 1; j < C.size(); j++) {
        int X = C[i], Y = C[j];
        if (osize(X) + osize(Y) > room) continue;
        int k = pairClasses(X, Y, tmp);
        // quick validity: pair classes uncovered and distinct
        curStamp++; bool ok = true;
        for (int t = 0; t < k; t++) { int c = tmp[t]; if (covered[c] || stamp[c] == curStamp) { ok = false; break; } stamp[c] = curStamp; }
        if (!ok) continue;
        for (int t = 0; t < k; t++) { int c = tmp[t]; if (counting) cnt[c]++; else if (c == target) opts.push_back({X, Y}); }
    }
}
// dedupe single options (same X from several s cannot happen for valid X, but keep safe)
void search(const vector<int>& Cin, int depth, long long lo, long long hi, bool top);
void branch(const vector<int>& C, int depth, long long lo, long long hi, bool top) {
    nodes++;
    if (elems == d) { report(); return; }
    if (C.empty()) return;
    // MRV
    fill(cnt.begin(), cnt.end(), 0);
    vector<Opt> dummy;
    collectOptions(C, -1, dummy, true);
    int best = -1, bc = 1 << 30;
    for (int c = 1; c <= m; c++) if (!covered[c]) { if (cnt[c] < bc) { bc = cnt[c]; best = c; if (bc == 0) break; } }
    if (best < 0) return; // all covered but elems<d impossible
    if (bc == 0) return;
    vector<Opt> opts; collectOptions(C, best, opts, false);
    sort(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    opts.erase(unique(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a == y.a && x.b == y.b; }), opts.end());
    if (top) { printf("root: best class %d options %d\n", best, (int)opts.size()); fflush(stdout); }
    for (long long i = 0; i < (long long)opts.size(); i++) {
        if (top && (i < lo || i >= hi)) continue;
        vector<int> undo; int added = 0;
        if (!tryAdd(opts[i].a, undo)) { removeLast(0, undo); continue; }
        added = 1;
        if (opts[i].b >= 0) { if (!tryAdd(opts[i].b, undo)) { removeLast(added, undo); continue; } added = 2; }
        if (!covered[best]) { fprintf(stderr, "BUG: option does not cover\n"); exit(3); }
        vector<int> C2; filterCands(C, C2);
        // remove the added orbits from C2 (they are in S now: addClasses would fail anyway since self-pair repeats? ensure)
        C2.erase(remove_if(C2.begin(), C2.end(), [&](int X) { for (int s : S) if (s == X) return true; return false; }), C2.end());
        branch(C2, depth + 1, 0, 0, false);
        removeLast(added, undo);
        if (top) { printf("done %lld nodes %lld sols %d\n", i, nodes, (int)sols.size()); fflush(stdout);
            if (outf) { fprintf(outf, "done %lld\n", i); fflush(outf); } }
    }
}
// Knuth estimator: random root-to-leaf path, product of branching factors
#include <random>
std::mt19937_64 rng(12345);
double probe(vector<int> C) {
    double prod = 1, total = 1; // total = estimated nodes = sum over depths of prod
    vector<vector<int>> undos; vector<int> addedCnt;
    while (true) {
        if (elems == d || C.empty()) break;
        fill(cnt.begin(), cnt.end(), 0); vector<Opt> dm; collectOptions(C, -1, dm, true);
        int best = -1, bc = 1 << 30;
        for (int c = 1; c <= m; c++) if (!covered[c] && cnt[c] < bc) { bc = cnt[c]; best = c; if (!bc) break; }
        if (best < 0 || bc == 0) break;
        vector<Opt> opts; collectOptions(C, best, opts, false);
        sort(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
        opts.erase(unique(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a == y.a && x.b == y.b; }), opts.end());
        // count valid children
        vector<int> valid;
        for (int i = 0; i < (int)opts.size(); i++) { vector<int> u; int ad = 0;
            if (tryAdd(opts[i].a, u)) { ad = 1; if (opts[i].b < 0 || tryAdd(opts[i].b, u)) { if (opts[i].b >= 0) ad = 2; valid.push_back(i); removeLast(ad, u); continue; } }
            removeLast(ad, u); }
        if (valid.empty()) break;
        prod *= valid.size(); total += prod;
        int i = valid[rng() % valid.size()];
        vector<int> u; int ad = 1; tryAdd(opts[i].a, u); if (opts[i].b >= 0) { tryAdd(opts[i].b, u); ad = 2; }
        undos.push_back(u); addedCnt.push_back(ad);
        vector<int> C2; filterCands(C, C2);
        C2.erase(remove_if(C2.begin(), C2.end(), [&](int X) { for (int s : S) if (s == X) return true; return false; }), C2.end());
        C = C2;
    }
    while (!undos.empty()) { removeLast(addedCnt.back(), undos.back()); undos.pop_back(); addedCnt.pop_back(); }
    return total;
}
int main(int argc, char** argv) {
    if (argc < 4) { printf("usage\n"); return 1; }
    p = atoi(argv[1]); q = atoi(argv[2]); string mode = argv[3];
    d = 1; while ((ll)d * d - d + 1 < p) d++;
    if ((ll)d * d - d + 1 != p) { printf("bad p\n"); return 1; }
    mu = 1; { ll x = q % p; while (x != 1) { x = x * q % p; mu++; } }
    qp.resize(mu); qp[0] = 1; for (int s = 1; s < mu; s++) qp[s] = (int)((ll)qp[s - 1] * q % p);
    orb.assign(p, -1); orb[0] = 0; rep.push_back(0); m = 0;
    for (int x = 1; x < p; x++) if (orb[x] < 0) { m++; rep.push_back(x); for (int s = 0; s < mu; s++) orb[(int)((ll)x * qp[s] % p)] = m; }
    zeroIn = (d % mu == 1 % mu) && (d % mu != 0);
    if (d % mu != 0 && d % mu != 1) { printf("d mod mu not 0/1\n"); return 1; }
    printf("p=%d q=%d mu=%d d=%d nonzero orbits m=%d zeroIn=%d\n", p, q, mu, d, m, (int)zeroIn); fflush(stdout);
    covered.assign(m + 1, 0); stamp.assign(m + 1, 0); cnt.assign(m + 1, 0);
    elems = 0; vector<int> undo;
    if (zeroIn) tryAdd(0, undo);
    if (!tryAdd(orb[1], undo)) { printf("orbit of 1 invalid\n"); return 0; }
    vector<int> all; for (int o = 1; o <= m; o++) if (o != orb[1]) all.push_back(o);
    vector<int> C; filterCands(all, C);
    printf("initial candidates %d\n", (int)C.size()); fflush(stdout);
    long long lo = 0, hi = (1LL << 60);
    if (mode == "count") { lo = hi = -1; }
    if (mode == "run") { lo = atoll(argv[4]); hi = atoll(argv[5]); outf = fopen(argv[6], "a"); }
    if (mode == "all") { outf = fopen(argv[4], "a"); }
    if (mode == "est") { int R = atoi(argv[4]); rng.seed(atoll(argv[5])); double s = 0, s2 = 0;
        for (int r = 1; r <= R; r++) { double t = probe(C); s += t; s2 += t * t;
            if (r % 10 == 0 || r == R) { double mean = s / r, sd = sqrt(max(0.0, s2 / r - mean * mean)); printf("probes %d est nodes %.3e (se %.2e)\n", r, mean, sd / sqrt((double)r)); fflush(stdout); } }
        return 0; }
    if (mode == "count") {
        fill(cnt.begin(), cnt.end(), 0); vector<Opt> dm; collectOptions(C, -1, dm, true);
        int best = -1, bc = 1 << 30; for (int c = 1; c <= m; c++) if (!covered[c] && cnt[c] < bc) { bc = cnt[c]; best = c; }
        vector<Opt> opts; collectOptions(C, best, opts, false);
        sort(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
        opts.erase(unique(opts.begin(), opts.end(), [](const Opt& x, const Opt& y) { return x.a == y.a && x.b == y.b; }), opts.end());
        printf("root options %d (class %d)\n", (int)opts.size(), best); return 0;
    }
    branch(C, 0, lo, hi, true);
    printf("finished nodes %lld solutions %d\n", nodes, (int)sols.size());
    // classes under F_p^*
    vector<vector<int>> canon;
    for (auto& D : sols) {
        vector<int> bestv;
        for (int t = 1; t < p; t++) { vector<int> w; for (int x : D) w.push_back((int)((ll)x * t % p)); sort(w.begin(), w.end()); if (bestv.empty() || w < bestv) bestv = w; }
        canon.push_back(bestv);
    }
    sort(canon.begin(), canon.end()); canon.erase(unique(canon.begin(), canon.end()), canon.end());
    printf("classes under F_p^* among solutions: %d\n", (int)canon.size());
    for (auto& c : canon) { printf("canon"); for (int x : c) printf(" %d", x); printf("\n"); }
    if (outf) fclose(outf);
    return 0;
}
