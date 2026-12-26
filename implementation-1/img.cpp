// img.cpp : all q-invariant vectors a in Z_{>=0}^r with a*a^(-1) = n + w*Z_r (w = v/r, sum = n+1): possible images of a planar difference set of Z_v in Z_r.
// usage: img v q r      prints "vec a_0 ... a_{r-1}" lines
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
int v, q, r, n, w, d; vector<vector<int>> orbs; vector<int> a; long long cntv = 0;
void dfs(int k, int sum, int sq) {
    if (k == (int)orbs.size()) { if (sum != d || sq != n + w) return;
        for (int g = 1; g < r; g++) { int s = 0; for (int x = 0; x < r; x++) s += a[x] * a[(x + g) % r]; if (s != w) return; }
        printf("vec"); for (int x = 0; x < r; x++) printf(" %d", a[x]); printf("\n"); cntv++; return; }
    int sz = (int)orbs[k].size(); int rem = 0; for (size_t t = k; t < orbs.size(); t++) rem += (int)orbs[t].size();
    for (int val = 0; sum + val * sz <= d && sq + val * val * sz <= n + w; val++) {
        int s2 = sum + val * sz, q2 = sq + val * val * sz, rem2 = rem - sz, R = d - s2;
        if (rem2 == 0 && (R != 0 || q2 != n + w)) continue;
        if (rem2 > 0 && (long long)R * R > (long long)(n + w - q2) * rem2) continue; // Cauchy-Schwarz
        if (rem2 > 0 && R > 0 && n + w - q2 < R) continue;
        for (int x : orbs[k]) a[x] = val;
        bool ok = true; // partial autocorrelation <= w
        if (val) for (int g = 1; g < r && ok; g++) { int s = 0; for (int x = 0; x < r; x++) s += a[x] * a[(x + g) % r]; if (s > w) ok = false; }
        if (ok) dfs(k + 1, s2, q2);
    }
    for (int x : orbs[k]) a[x] = 0;
}
int main(int argc, char** argv) { v = atoi(argv[1]); q = atoi(argv[2]); r = atoi(argv[3]); w = v / r; d = 1; while (d * d - d + 1 < v) d++; n = d - 1;
    vector<int> o(r, -1); for (int x = 0; x < r; x++) if (o[x] < 0) { orbs.push_back({}); int y = x; do { o[y] = 1; orbs.back().push_back(y); y = (int)((long long)y * q % r); } while (y != x); }
    a.assign(r, 0); dfs(0, 0, 0); fprintf(stderr, "v=%d r=%d: %lld vectors\n", v, r, cntv); return 0; }
