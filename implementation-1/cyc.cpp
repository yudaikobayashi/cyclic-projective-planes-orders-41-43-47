// cyc.cpp : enumerate cyclic planar difference sets D in Z_v (v=n^2+n+1) fixed by the multiplier q,
// subject to normalizations given in a config file (forced elements, residue-count vectors, min-ratio rule).
// Search: D = union of <q>-orbits; every nonzero <q>-orbit ("class") must be covered exactly once by differences.
// Branch on the uncovered class with fewest covering options (an option adds 1 or 2 orbits).
// usage: cyc cfg list | cyc cfg run j lo hi out | cyc cfg all out | cyc cfg est R seed
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <string>
#include <random>
#include <cmath>
using namespace std;
typedef long long ll;
static int v, q, mu, d, M, K;
static vector<int> orb, rep, osz; static vector<vector<int>> oel;
static vector<uint16_t> pc; static vector<uint8_t> pcn;
static vector<vector<int>> selfc; static vector<char> selfok;
static vector<int> S; static int elems = 0; static vector<char> covered, inS; static vector<int> stamp; static int cur = 1;
struct Mod { int r; vector<vector<int>> A; vector<int> cnt; vector<vector<pair<int,int>>> inc; };
static vector<Mod> mods;
static int r1 = 1, ri = 0, rw = 0, useRatio = 0; static vector<int> widx, wlist; static vector<int> rt; static int nW = 0, minId = -1;
static vector<int> forcedEl;
static ll nodes = 0; static int nsol = 0; static FILE* outf = nullptr;
static ll gcdll(ll a, ll b) { while (b) { ll t = a % b; a = b; b = t; } return a; }
static ll inv(ll a, ll m) { ll g = m, x = 0, y = 1, aa = a % m; while (aa) { ll t = g / aa; g -= t * aa; swap(g, aa); x -= t * y; swap(x, y); } return ((x % m) + m) % m; }
static void die(const char* s) { fprintf(stderr, "ERROR: %s\n", s); exit(9); }
static void setup(const char* cfg) {
    FILE* f = fopen(cfg, "r"); if (!f) die("cfg");
    char key[64];
    while (fscanf(f, "%63s", key) == 1) {
        string k = key;
        if (k == "v") { if (fscanf(f, "%d %d", &v, &q) != 2) die("v"); }
        else if (k == "forced") { int n; fscanf(f, "%d", &n); for (int i = 0; i < n; i++) { int e; fscanf(f, "%d", &e); forcedEl.push_back(e); } }
        else if (k == "ratio") { fscanf(f, "%d %d %d", &r1, &ri, &rw); useRatio = 1; }
        else if (k == "mod") { Mod m; int n; fscanf(f, "%d %d", &m.r, &n); for (int i = 0; i < n; i++) { vector<int> a(m.r); for (int j = 0; j < m.r; j++) fscanf(f, "%d", &a[j]); m.A.push_back(a); } mods.push_back(m); }
        else die("unknown key");
    }
    fclose(f);
    d = 1; while ((ll)d * d - d + 1 < v) d++;
    if ((ll)d * d - d + 1 != v) die("bad v");
    mu = 1; { ll x = q % v; while (x != 1) { x = x * q % v; mu++; } }
    orb.assign(v, -1); M = 0;
    for (int x = 0; x < v; x++) if (orb[x] < 0) { rep.push_back(x); oel.push_back({}); int y = x; do { orb[y] = M; oel[M].push_back(y); y = (int)((ll)y * q % v); } while (y != x); osz.push_back((int)oel[M].size()); M++; }
    if (M >= 65535) die("too many orbits");
    K = 2 * mu;
    // self classes
    selfc.assign(M, {}); selfok.assign(M, 1);
    for (int X = 0; X < M; X++) {
        int s = osz[X]; vector<char> vis(s * s, 0); vector<int> cl;
        for (int a = 0; a < s && selfok[X]; a++) for (int b = 0; b < s; b++) if (a != b && !vis[a * s + b]) {
            int L = 0, x = a, y = b; do { vis[x * s + y] = 1; x = (x + 1) % s; y = (y + 1) % s; L++; } while (x != a || y != b);
            int g = (oel[X][a] - oel[X][b] + v) % v; int c = orb[g];
            if (osz[c] != L) { selfok[X] = 0; break; } cl.push_back(c);
        }
        sort(cl.begin(), cl.end()); for (size_t i = 1; i < cl.size(); i++) if (cl[i] == cl[i - 1]) selfok[X] = 0;
        selfc[X] = cl;
    }
    pc.assign((size_t)M * M * K, 0xFFFF); pcn.assign((size_t)M * M, 255);
    vector<char> vis; vector<int> cl;
    for (int X = 0; X < M; X++) for (int Y = X + 1; Y < M; Y++) {
        int sx = osz[X], sy = osz[Y]; vis.assign(sx * sy, 0); cl.clear(); bool ok = true;
        for (int a = 0; a < sx && ok; a++) for (int b = 0; b < sy; b++) if (!vis[a * sy + b]) {
            int L = 0, x = a, y = b; do { vis[x * sy + y] = 1; x = (x + 1) % sx; y = (y + 1) % sy; L++; } while (x != a || y != b);
            int g = (oel[X][a] - oel[Y][b] + v) % v; int c = orb[g], c2 = orb[(v - g) % v];
            if (osz[c] != L) { ok = false; break; } cl.push_back(c); cl.push_back(c2);
        }
        if (ok) { vector<int> t = cl; sort(t.begin(), t.end()); for (size_t i = 1; i < t.size(); i++) if (t[i] == t[i - 1]) ok = false; }
        if (ok && (int)cl.size() > K) die("K overflow");
        if (ok) { size_t i1 = (size_t)X * M + Y, i2 = (size_t)Y * M + X; pcn[i1] = pcn[i2] = (uint8_t)cl.size(); for (size_t i = 0; i < cl.size(); i++) pc[i1 * K + i] = pc[i2 * K + i] = (uint16_t)cl[i]; }
    }
    covered.assign(M, 0); inS.assign(M, 0); stamp.assign(M, 0);
    for (auto& m : mods) { m.cnt.assign(m.r, 0); m.inc.assign(M, {}); for (int X = 0; X < M; X++) { vector<int> c(m.r, 0); for (int e : oel[X]) c[e % m.r]++; for (int i = 0; i < m.r; i++) if (c[i]) m.inc[X].push_back({i, c[i]}); } }
    if (useRatio) {
        if (rw <= 0 || (ll)r1 * rw != v || gcdll(r1, rw) != 1) die("ratio params");
        widx.assign(M, -1); vector<int> key;
        for (int X = 0; X < M; X++) for (int e : oel[X]) if (e % r1 == ri && gcdll(e % rw, rw) == 1) { widx[X] = nW++; wlist.push_back(X); key.push_back(e % rw); break; }
        // crt(i mod r1, y mod rw)
        ll c1 = (ll)rw * inv(rw % r1, r1) % v, c2 = (ll)r1 * inv(r1 % rw, rw) % v; if (r1 == 1) { c1 = 0; c2 = 1; }
        rt.assign((size_t)nW * nW, -1);
        for (int a = 0; a < nW; a++) for (int b = 0; b < nW; b++) { ll lam = (ll)key[a] * inv(key[b], rw) % rw; int e = (int)((c1 * ri + c2 * lam) % v); int o = orb[e]; if (widx[o] < 0) die("ratio orbit not in W"); rt[(size_t)a * nW + b] = o; }
    }
}
static bool newClasses(int X, vector<int>& buf) {
    buf.clear(); if (!selfok[X]) return false; ++cur;
    for (int c : selfc[X]) { if (covered[c] || stamp[c] == cur) return false; stamp[c] = cur; buf.push_back(c); }
    for (int s : S) { size_t idx = (size_t)X * M + s; int n = pcn[idx]; if (n == 255) return false; const uint16_t* p = &pc[idx * K];
        for (int i = 0; i < n; i++) { int c = p[i]; if (covered[c] || stamp[c] == cur) return false; stamp[c] = cur; buf.push_back(c); } }
    return true;
}
static bool sideOK(int X) {
    if (inS[X] || elems + osz[X] > d) return false;
    for (auto& m : mods) { bool any = false;
        for (auto& a : m.A) { bool ok = true; for (auto& pr : m.inc[X]) if (m.cnt[pr.first] + pr.second > a[pr.first]) { ok = false; break; }
            if (ok) for (int i = 0; i < m.r; i++) if (m.cnt[i] > a[i]) { ok = false; break; }
            if (ok) { any = true; break; } }
        if (!any) return false; }
    if (useRatio && minId >= 0 && widx[X] >= 0) { int a = widx[X];
        for (int s : S) { int b = widx[s]; if (b < 0) continue; if (rt[(size_t)a * nW + b] < minId || rt[(size_t)b * nW + a] < minId) return false; } }
    return true;
}
static vector<int> covStack; static vector<int> covCnt;
static void addOrbit(int X, const vector<int>& buf) { for (int c : buf) { covered[c] = 1; covStack.push_back(c); } covCnt.push_back((int)buf.size()); S.push_back(X); inS[X] = 1; elems += osz[X]; for (auto& m : mods) for (auto& pr : m.inc[X]) m.cnt[pr.first] += pr.second; }
static void popOrbit() { int X = S.back(); S.pop_back(); inS[X] = 0; elems -= osz[X]; int n = covCnt.back(); covCnt.pop_back(); for (int i = 0; i < n; i++) { covered[covStack.back()] = 0; covStack.pop_back(); } for (auto& m : mods) for (auto& pr : m.inc[X]) m.cnt[pr.first] -= pr.second; }
static bool tryAdd(int X) { static vector<int> buf; if (!sideOK(X)) return false; if (!newClasses(X, buf)) return false; addOrbit(X, buf); return true; }
static void report() {
    vector<int> D; for (int o : S) for (int e : oel[o]) D.push_back(e); sort(D.begin(), D.end());
    vector<char> u(v, 0); bool ok = (int)D.size() == d;
    for (int a : D) for (int b : D) if (a != b) { int e = (a - b + v) % v; if (u[e]) ok = false; u[e] = 1; }
    if (!ok) die("BUG invalid solution");
    nsol++;
    if (outf) { fprintf(outf, "sol"); for (int x : D) fprintf(outf, " %d", x); fprintf(outf, "\n"); fflush(outf); }
    else { printf("sol"); for (int x : D) printf(" %d", x); printf("\n"); }
}
struct Cands { vector<int> X; vector<int> off; vector<int> cls; };
static void filterC(const vector<int>& in, Cands& out) { out.X.clear(); out.off.clear(); out.cls.clear(); static vector<int> buf;
    for (int X : in) { if (!sideOK(X)) continue; if (!newClasses(X, buf)) continue; out.X.push_back(X); out.off.push_back((int)out.cls.size()); out.cls.insert(out.cls.end(), buf.begin(), buf.end()); }
    out.off.push_back((int)out.cls.size()); }
struct Opt { int a, b; bool operator<(const Opt& o) const { return a != o.a ? a < o.a : b < o.b; } bool operator==(const Opt& o) const { return a == o.a && b == o.b; } };
static vector<int> cnt; static vector<int> candMark; static int candCur = 0;
// returns best class (or -1 if dead / -2 if nothing uncovered), fills opts
static int chooseAndOptions(const Cands& C, vector<Opt>& opts) {
    int n = (int)C.X.size(); fill(cnt.begin(), cnt.end(), 0);
    for (int i = 0; i < n; i++) for (int t = C.off[i]; t < C.off[i + 1]; t++) cnt[C.cls[t]]++;
    for (int i = 0; i < n; i++) { int X = C.X[i]; ++cur; for (int t = C.off[i]; t < C.off[i + 1]; t++) stamp[C.cls[t]] = cur; int room = d - elems - osz[X];
        for (int j = i + 1; j < n; j++) { int Y = C.X[j]; if (osz[Y] > room) continue; size_t idx = (size_t)X * M + Y; int k = pcn[idx]; if (k == 255) continue; const uint16_t* p = &pc[idx * K]; bool ok = true;
            for (int t = 0; t < k; t++) { int c = p[t]; if (covered[c] || stamp[c] == cur) { ok = false; break; } }
            if (ok) for (int t = 0; t < k; t++) cnt[p[t]]++; } }
    int best = -2, bc = 1 << 30;
    for (int c = 1; c < M; c++) if (!covered[c]) { if (cnt[c] < bc) { bc = cnt[c]; best = c; if (!bc) return -1; } }
    if (best < 0) return best;
    opts.clear();
    for (int i = 0; i < n; i++) { bool has = false; for (int t = C.off[i]; t < C.off[i + 1]; t++) if (C.cls[t] == best) { has = true; break; } if (has) opts.push_back({C.X[i], -1}); }
    // pairs covering best: element method
    ++candCur; for (int X : C.X) candMark[X] = candCur;
    int g = rep[best];
    for (int b = 0; b < v; b++) { int a = b + g; if (a >= v) a -= v; int A = orb[a], B = orb[b]; if (A == B) continue; if (candMark[A] != candCur || candMark[B] != candCur) continue;
        if (pcn[(size_t)A * M + B] == 255) continue; if (A < B) opts.push_back({A, B}); else opts.push_back({B, A}); }
    sort(opts.begin(), opts.end()); opts.erase(unique(opts.begin(), opts.end()), opts.end());
    return best;
}
static void node(const Cands& C, bool top, ll lo, ll hi, int jtag) {
    nodes++;
    if (elems == d) { if (!top || lo == 0) report(); return; }
    if (C.X.empty()) return;
    vector<Opt> opts; int best = chooseAndOptions(C, opts);
    if (best < 0) return;
    Cands C2;
    for (ll i = 0; i < (ll)opts.size(); i++) {
        if (top && (i < lo || i >= hi)) continue;
        int added = 0;
        if (tryAdd(opts[i].a)) { added = 1; if (opts[i].b < 0 || tryAdd(opts[i].b)) { if (opts[i].b >= 0) added = 2;
            if (!covered[best]) die("BUG option does not cover");
            filterC(C.X, C2); node(C2, false, 0, 0, jtag); } }
        while (added--) popOrbit();
        if (top) { printf("done %d %lld nodes %lld sols %d\n", jtag, i, nodes, nsol); fflush(stdout); if (outf) { fprintf(outf, "done %d %lld\n", jtag, i); fflush(outf); } }
    }
}
// outer branch j: returns false if infeasible. On success S holds forced (+Y1).
static vector<int> outerList; // orbit ids Y1 candidates (or {-1} when no ratio rule)
static int baseDepth = 0;
static bool initBase() { for (int e : forcedEl) { int X = orb[e]; if (inS[X]) continue; if (!tryAdd(X)) return false; } baseDepth = (int)S.size(); return true; }
static bool enterJ(int j) { // assumes base state
    minId = -1; if (!useRatio) return true; int Y = outerList[j]; minId = Y;
    // existing W orbits in S must respect ratio rule among themselves (only e0 expected)
    if (!tryAdd(Y)) { minId = -1; return false; } return true;
}
static void leaveJ() { while ((int)S.size() > baseDepth) popOrbit(); minId = -1; }
static void rootCands(Cands& C) { vector<int> all; for (int o = 0; o < M; o++) if (!inS[o]) all.push_back(o); filterC(all, C); }
static std::mt19937_64 rng(1);
static double probe() {
    double prod = 1, total = 0; int depth0 = (int)S.size();
    // outer level
    vector<int> feas; for (int j = 0; j < (int)outerList.size(); j++) { if (enterJ(j)) feas.push_back(j); leaveJ(); }
    if (feas.empty()) return 0; prod = (double)feas.size(); total += prod; enterJ(feas[rng() % feas.size()]);
    Cands C; rootCands(C);
    while (true) {
        if (elems == d || C.X.empty()) break;
        vector<Opt> opts; int best = chooseAndOptions(C, opts); if (best < 0) break;
        vector<int> valid;
        for (int i = 0; i < (int)opts.size(); i++) { int ad = 0; if (tryAdd(opts[i].a)) { ad = 1; if (opts[i].b < 0 || tryAdd(opts[i].b)) { if (opts[i].b >= 0) ad = 2; valid.push_back(i); } } while (ad--) popOrbit(); }
        if (valid.empty()) break;
        prod *= valid.size(); total += prod; int i = valid[rng() % valid.size()];
        tryAdd(opts[i].a); if (opts[i].b >= 0) tryAdd(opts[i].b);
        Cands C2; filterC(C.X, C2); C = C2;
    }
    while ((int)S.size() > depth0) popOrbit(); minId = -1;
    return total;
}
int main(int argc, char** argv) {
    if (argc < 3) { printf("usage\n"); return 1; }
    setup(argv[1]); string mode = argv[2];
    cnt.assign(M, 0); candMark.assign(M, 0);
    printf("v=%d q=%d mu=%d d=%d orbits=%d nW=%d mods=%d\n", v, q, mu, d, M, nW, (int)mods.size()); fflush(stdout);
    if (!initBase()) { printf("forced set infeasible\nfinished nodes 0 solutions 0\n"); return 0; }
    if (useRatio) { int e0 = -1; for (int X : S) if (widx[X] >= 0) { if (e0 >= 0) die("two W orbits forced"); e0 = X; } if (e0 < 0) die("no W orbit forced");
        if (rt[(size_t)widx[e0] * nW + widx[e0]] != e0) die("e0 is not the identity of W");
        for (int X : wlist) if (X != e0) outerList.push_back(X); }
    else outerList.push_back(-1);
    if (mode == "list") { for (int j = 0; j < (int)outerList.size(); j++) { int R = 0; if (enterJ(j)) { Cands C; rootCands(C); if (elems == d) R = 1; else if (!C.X.empty()) { vector<Opt> o; if (chooseAndOptions(C, o) >= 0) R = (int)o.size(); } } leaveJ(); printf("task %d %d\n", j, R); } return 0; }
    if (mode == "est") { int R = atoi(argv[3]); rng.seed(atoll(argv[4])); double s = 0, s2 = 0;
        for (int r = 1; r <= R; r++) { double t = probe(); s += t; s2 += t * t; if (r % 20 == 0 || r == R) { double mean = s / r, sd = sqrt(max(0.0, s2 / r - mean * mean)); printf("probes %d est nodes %.3e (se %.2e)\n", r, mean, sd / sqrt((double)r)); fflush(stdout); } }
        return 0; }
    int jlo = 0, jhi = (int)outerList.size(); ll lo = 0, hi = (1LL << 60);
    if (mode == "run") { jlo = atoi(argv[3]); jhi = jlo + 1; lo = atoll(argv[4]); hi = atoll(argv[5]); outf = fopen(argv[6], "a"); }
    else if (mode == "all") { if (argc > 3) outf = fopen(argv[3], "a"); }
    else if (mode == "batch") { FILE* tf = fopen(argv[3], "r"); if (!tf) die("taskfile"); outf = fopen(argv[4], "a"); int j; ll a, b;
        while (fscanf(tf, "%d %lld %lld", &j, &a, &b) == 3) { if (enterJ(j)) { Cands C; rootCands(C); node(C, true, a, b, j); } leaveJ(); }
        printf("finished nodes %lld solutions %d\n", nodes, nsol); fclose(outf); return 0; }
    else die("mode");
    for (int j = jlo; j < jhi; j++) { if (enterJ(j)) { Cands C; rootCands(C); node(C, true, lo, hi, j); } leaveJ(); }
    printf("finished nodes %lld solutions %d\n", nodes, nsol);
    if (outf) fclose(outf);
    return 0;
}
