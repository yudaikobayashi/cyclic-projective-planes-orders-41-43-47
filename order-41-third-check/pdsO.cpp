// pdsO: all planar difference sets D in Z_p (p = d^2-d+1), fixed by multiplier l, containing 1 — orbit-level exact cover.
// D = union of <l>-orbits on Z_p (the orbit {0} is included iff d = 1 mod |orbit|).  Differences of D are <l>-invariant;
// every nonzero <l>-orbit c of differences ("diff-orbit") must be covered exactly once.  For element orbits i <= j,
// cov(i,j) = list of diff-orbits covered by {g-h, h-g : g in O_i, h in O_j} (i = j: g != h); the pair is "valid" if these
// differences are pairwise distinct.  Search: state = chosen element orbits + covered diff-orbits.  Branch on an uncovered
// diff-orbit c: the unordered pair {i,j} of orbits of D covering c is unique, so branching over the pairs in L[c] that are
// compatible with the state generates each D exactly once.
// usage: pdsO p l SCAN K k [probes]      (part k of K: options at depth 0 and 1 split by index (i0*BIG+i1) % K == k)
// output: pdsO_<p>_<k>of<K>.txt  (all D found in that part, plus node count); resume = rerun the missing parts.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <set>
#include <string>
#include <random>
#include <algorithm>
#include <ctime>
using namespace std;
typedef unsigned long long u64;
int p, d, l, nO, nC, WO, WC, SCAN, K, KK; vector<int> orbOf; vector<vector<int>> orbits; vector<int> diffOrbOf;
vector<vector<vector<int>>> cov; // cov[i][j] (i<=j) list of diff-orbits, empty+invalid flag
vector<vector<char>> valid; vector<vector<pair<int,int>>> L; // L[c] = pairs (i,j) covering c
vector<char> inD, covered; vector<int> chosen; vector<vector<u64>> compat; long long nodes = 0; vector<vector<int>> found; time_t t0;
static inline int md(long long a) { a %= p; return (int)(a < 0 ? a + p : a); }
static inline bool bitv(const vector<u64>& b, int o) { return (b[o >> 6] >> (o & 63)) & 1; }
const vector<int>& C(int i, int j) { return i <= j ? cov[i][j] : cov[j][i]; }
bool V(int i, int j) { return i <= j ? valid[i][j] : valid[j][i]; }
// try to add orbit o: covers C(o,o) and C(o,x) for x in chosen
bool addOrb(int o, vector<int>& newly) {
    auto mark = [&](const vector<int>& lst) { for (int c : lst) { if (covered[c]) return false; covered[c] = 1; newly.push_back(c); } return true; };
    if (!V(o, o) || !mark(C(o, o))) return false;
    for (int x : chosen) { if (!V(o, x) || !mark(C(o, x))) return false; }
    chosen.push_back(o); inD[o] = 1; return true;
}
void undoTo(size_t nch, vector<int>& newly) { for (int c : newly) covered[c] = 0; newly.clear(); while (chosen.size() > nch) { inD[chosen.back()] = 0; chosen.pop_back(); } }
int sizeD() { int s = 0; for (int o : chosen) s += (int)orbits[o].size(); return s; }
// candidate options for diff-orbit c under 'allow' (orbits compatible with all chosen)
void options(int c, const vector<u64>& allow, int room, vector<pair<int,int>>& out) {
    out.clear();
    for (auto& pr : L[c]) { int i = pr.first, j = pr.second; bool ai = inD[i], aj = inD[j];
        if (ai && aj) continue; // would already be covered
        if (i == j) { if ((int)orbits[i].size() <= room && bitv(allow, i)) out.push_back(pr); continue; }
        if (ai) { if ((int)orbits[j].size() <= room && bitv(allow, j)) out.push_back(pr); }
        else if (aj) { if ((int)orbits[i].size() <= room && bitv(allow, i)) out.push_back(pr); }
        else if ((int)(orbits[i].size() + orbits[j].size()) <= room && bitv(allow, i) && bitv(allow, j) && bitv(compat[i], j)) out.push_back(pr); }
}
int choose(const vector<u64>& allow, int room, vector<pair<int,int>>& best) {
    int bc = -1, seen = 0; vector<pair<int,int>> tmp;
    for (int c = 0; c < nC && seen < SCAN; c++) if (!covered[c]) { seen++; options(c, allow, room, tmp); if (bc < 0 || tmp.size() < best.size()) { bc = c; best.swap(tmp); if (best.empty()) break; } }
    return bc;
}
bool applyOpt(const pair<int,int>& pr, int c, vector<int>& newly) {
    int i = pr.first, j = pr.second;
    if (!inD[i] && !addOrb(i, newly)) return false;
    if (j != i && !inD[j] && !addOrb(j, newly)) return false;
    return covered[c];
}
vector<u64> nallow(const vector<u64>& a, size_t from) { vector<u64> r = a; for (size_t t = from; t < chosen.size(); t++) for (int w = 0; w < WO; w++) r[w] &= compat[chosen[t]][w]; return r; }
int popc(const vector<u64>& a) { int s = 0; for (auto w : a) s += __builtin_popcountll(w); return s; }
void rec(const vector<u64>& allow, int depth, long long tag) {
    nodes++;
    if ((nodes & ((1 << 18) - 1)) == 0) { fprintf(stderr, "nodes %lld found %d t=%lds\n", nodes, (int)found.size(), (long)(time(0) - t0)); fflush(stderr); }
    int room = d - sizeD(); if (room == 0) { found.push_back({}); for (int o : chosen) for (int g : orbits[o]) found.back().push_back(g); return; }
    vector<pair<int,int>> opts; int c = choose(allow, room, opts); if (c < 0) return;
    for (size_t t = 0; t < opts.size(); t++) {
        long long tg = tag * 4096 + (long long)t;
        if (depth == 1 && (int)(tg % K) != KK) continue;
        size_t nch = chosen.size(); vector<int> newly;
        if (applyOpt(opts[t], c, newly)) rec(nallow(allow, nch), depth + 1, tg);
        undoTo(nch, newly);
    }
}
std::mt19937_64 rng(777);
double probe(vector<u64> allow) {
    double est = 1, tot = 1; size_t nch0 = chosen.size(); vector<int> all;
    while (true) { int room = d - sizeD(); if (room == 0) break;
        vector<pair<int,int>> opts; int c = choose(allow, room, opts); if (c < 0) break;
        vector<pair<int,int>> ok; for (auto& o : opts) { size_t n = chosen.size(); vector<int> nw; if (applyOpt(o, c, nw)) ok.push_back(o); undoTo(n, nw); }
        if (ok.empty()) break; est *= ok.size(); tot += est;
        size_t n = chosen.size(); vector<int> nw; applyOpt(ok[rng() % ok.size()], c, nw); all.insert(all.end(), nw.begin(), nw.end()); allow = nallow(allow, n); }
    undoTo(nch0, all); return tot;
}
bool isPDS(const vector<int>& z) { vector<char> u(p, 0); for (int a : z) for (int b : z) if (a != b) { int e = md(a - b); if (u[e]) return false; u[e] = 1; } return true; }
int main(int argc, char** argv) {
    p = atoi(argv[1]); l = atoi(argv[2]); SCAN = atoi(argv[3]); K = atoi(argv[4]); KK = atoi(argv[5]); int probes = argc > 6 ? atoi(argv[6]) : 0;
    d = 1; while (d * d - d + 1 < p) d++; if (d * d - d + 1 != p) return 1;
    clock_t c0 = clock(); t0 = time(0);
    orbOf.assign(p, -1); for (int g = 1; g < p; g++) if (orbOf[g] < 0) { vector<int> o; int h = g; do { o.push_back(h); orbOf[h] = (int)orbits.size(); h = (int)((long long)h * l % p); } while (h != g); orbits.push_back(o); }
    int osz = (int)orbits[0].size(); bool zeroIn = d % osz != 0; if (zeroIn && (d - 1) % osz) { printf("impossible\n"); return 1; }
    int zeroOrb = -1; if (zeroIn) { zeroOrb = (int)orbits.size(); orbOf[0] = zeroOrb; orbits.push_back({0}); }
    nO = (int)orbits.size(); WO = (nO + 63) / 64;
    // diff-orbits = <l>-orbits on Z_p^*  (same as element orbits on nonzero elements)
    diffOrbOf.assign(p, -1); nC = 0; for (int g = 1; g < p; g++) diffOrbOf[g] = orbOf[g]; nC = zeroIn ? nO - 1 : nO;
    cov.assign(nO, vector<vector<int>>(nO)); valid.assign(nO, vector<char>(nO, 0)); L.assign(nC, {});
    vector<int> cnt(p, 0);
    for (int i = 0; i < nO; i++) for (int j = i; j < nO; j++) {
        vector<int> ds; for (int g : orbits[i]) for (int h : orbits[j]) { if (i == j && g == h) continue; ds.push_back(md(g - h)); if (i != j) ds.push_back(md(h - g)); }
        bool ok = true; for (int e : ds) { if (cnt[e]++) ok = false; } for (int e : ds) cnt[e] = 0;
        valid[i][j] = ok; if (!ok) continue;
        set<int> cs; for (int e : ds) cs.insert(diffOrbOf[e]);
        // each covered diff-orbit must be covered completely (invariance) : |ds| = sum of orbit sizes
        size_t tot = 0; for (int c : cs) tot += orbits[c].size(); if (tot != ds.size()) { printf("BUG invariance\n"); return 1; }
        cov[i][j].assign(cs.begin(), cs.end()); for (int c : cs) L[c].push_back({i, j});
    }
    inD.assign(nO, 0); covered.assign(nC, 0);
    vector<int> nw;
    if (zeroIn && !addOrb(zeroOrb, nw)) { printf("zero bad\n"); return 1; }
    if (!addOrb(orbOf[1], nw)) { printf("orbit of 1 bad\n"); return 1; }
    // compat[i][j] = chosen base + i + j addable
    compat.assign(nO, vector<u64>(WO, 0)); vector<char> okS(nO, 0);
    for (int i = 0; i < nO; i++) if (!inD[i]) { size_t n = chosen.size(); vector<int> a; okS[i] = addOrb(i, a); undoTo(n, a); }
    for (int i = 0; i < nO; i++) if (okS[i]) { size_t n = chosen.size(); vector<int> a; addOrb(i, a);
        for (int j = 0; j < nO; j++) if (j != i && okS[j]) { size_t n2 = chosen.size(); vector<int> b; if (addOrb(j, b)) compat[i][j >> 6] |= 1ULL << (j & 63); undoTo(n2, b); }
        undoTo(n, a); }
    vector<u64> allow(WO, 0); for (int i = 0; i < nO; i++) if (okS[i]) allow[i >> 6] |= 1ULL << (i & 63);
    fprintf(stderr, "setup %.1fs: element orbits %d (size %d), diff-orbits %d, allowed %d\n", (double)(clock() - c0) / CLOCKS_PER_SEC, nO, osz, nC, popc(allow));
    if (probes) { double s = 0; clock_t c1 = clock(); for (int i = 0; i < probes; i++) { s += probe(allow);
            if ((i + 1) % max(1, probes / 5) == 0) { printf("probes %d mean nodes %.3g cpu/probe %.5fs\n", i + 1, s / (i + 1), (double)(clock() - c1) / CLOCKS_PER_SEC / (i + 1)); fflush(stdout); } } return 0; }
    rec(allow, 0, 0);
    set<vector<int>> uniq; for (auto v : found) { sort(v.begin(), v.end()); if (!isPDS(v)) { printf("BUG not PDS\n"); return 1; } uniq.insert(v); }
    string fn = "pdsO_" + to_string(p) + "_" + to_string(KK) + "of" + to_string(K) + ".txt"; FILE* f = fopen(fn.c_str(), "w");
    fprintf(f, "p=%d d=%d l=%d SCAN=%d part %d/%d: found %d (distinct %d), nodes %lld, CPU %.1fs\n", p, d, l, SCAN, KK, K, (int)found.size(), (int)uniq.size(), nodes, (double)(clock() - c0) / CLOCKS_PER_SEC);
    for (auto& v : uniq) { for (int g : v) fprintf(f, "%d ", g); fprintf(f, "\n"); } fclose(f);
    printf("part %d/%d: %d sets, nodes %lld, CPU %.1fs\n", KK, K, (int)uniq.size(), nodes, (double)(clock() - c0) / CLOCKS_PER_SEC);
    return 0;
}
