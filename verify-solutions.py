# verify_solutions.py -- independent re-check of the *output* of all searches for n = 41, 43, 47.
#
#   python verify-solutions.py [ROOT]
#
# ROOT is the top folder of this repository (default: the folder of this script).
# This script does NOT repeat the exhaustive searches.  It checks, with code that shares nothing with
# the search programs or their classification scripts:
#   (a) every recorded solution is a planar difference set fixed by x -> n x;
#   (b) every recorded solution is equivalent (D -> tD+g) to a Singer difference set built here
#       from F_n[x]/(irreducible cubic);
#   (c) for the programs that list every normalised set (mrv, pdsO, pdx) the list is exactly the
#       list of all normalised sets in the Singer class, and the programs agree with each other.
import sys, os, glob, itertools
from math import gcd

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))

def is_pds(D, v):
    seen = bytearray(v)
    for a in D:
        for b in D:
            if a != b:
                e = (a - b) % v
                if seen[e]: return False
                seen[e] = 1
    return sum(seen) == v - 1

def singer(q):
    """Singer set {i : x^i has constant term 0} in F_q[x]/(f); f = first monic cubic without a root
    for which the result is a planar difference set (so nothing about the order of x is assumed)."""
    v = q * q + q + 1
    for a, b, c in itertools.product(range(q), repeat=3):
        if c == 0 or any((r**3 + a * r * r + b * r + c) % q == 0 for r in range(q)): continue
        e = (1, 0, 0); D = []
        for i in range(v):
            if e[0] == 0: D.append(i)
            c0, c1, c2 = e                      # x*(c0 + c1 x + c2 x^2), x^3 = -a x^2 - b x - c
            e = ((-c * c2) % q, (c0 - b * c2) % q, (c1 - a * c2) % q)
        if len(D) == q + 1 and is_pds(D, v): return frozenset(D), (a, b, c)

def read_sets(files, prefix=None, skip_first=False):
    out = set()
    for f in files:
        with open(f) as fh:
            lines = fh.read().splitlines()
        if skip_first: lines = lines[1:]
        for line in lines:
            w = line.split()
            if not w: continue
            if prefix is not None:
                if w[0] != prefix: continue
                w = w[1:]
            elif not w[0].isdigit(): continue
            out.add(frozenset(map(int, w)))
    return out

def check(n, sources, exhaustive_lists):
    q = n; v = n * n + n + 1; k = n + 1
    units = [t for t in range(1, v) if gcd(t, v) == 1]
    fix = [g for g in range(v) if (q - 1) * g % v == 0]
    S, f = singer(q)
    S0 = next(T for T in (frozenset((x + s) % v for x in S) for s in range(v))
              if frozenset(q * x % v for x in T) == T)                      # a q-fixed translate
    cls = {frozenset((t * x + g) % v for x in S0) for t in units for g in fix}  # all q-fixed sets of the Singer class
    w = v // 3 if v % 3 == 0 else None
    def normal(D):                                                          # normal form used by mrv / pdsO / pdx case A1
        if 1 not in D: return False
        return w is None or (0 in D and w in D and 2 * w not in D)
    expected = {D for D in cls if normal(D)}
    print(f"n={n} v={v}: Singer set from x^3+{f[0]}x^2+{f[1]}x+{f[2]}; q-fixed sets in the Singer class: {len(cls)}; "
          f"in normal form (contain 1{'' if w is None else ', 0, v/3, not 2v/3'}): {len(expected)}")
    ok = True
    for name, sets in sources.items():
        a = all(len(D) == k and is_pds(D, v) and frozenset(q * x % v for x in D) == D for D in sets)
        b = sets <= cls
        line = f"  {name}: {len(sets)} distinct sets; all q-fixed planar difference sets: {a}; all in the Singer class: {b}"
        if name in exhaustive_lists:
            c = (sets == expected); line += f"; equals the full list of normal-form Singer sets: {c}"; ok &= c
        print(line); ok &= a and b and len(sets) > 0
    print(f"  n={n} RESULT:", "OK" if ok else "FAILED")
    return ok

R = ROOT
g = lambda p: sorted(glob.glob(os.path.join(R, p)))
MRV, PDSO, PDX, CYC = "mrv  (order-41-mrv)", "pdsO (order-41-third-check)", "pdx  (implementation-2)", "cyc  (implementation-1)"
ok = True
ok &= check(41, {
    MRV:  read_sets(g("order-41-mrv/run_1723/w_*.txt"), prefix="sol"),
    PDSO: read_sets(g("order-41-third-check/pdsO_1723_*of64.txt"), skip_first=True),
    PDX:  read_sets(g("implementation-2/run/41_*/c*.txt"), prefix="SOL"),
    CYC:  read_sets(g("implementation-1/run_p1723/b_*.txt"), prefix="sol"),
}, {MRV, PDSO, PDX})
ok &= check(43, {
    PDX:  read_sets(g("implementation-2/run/43_*/c*.txt"), prefix="SOL"),
    CYC:  read_sets(g("implementation-1/run_n43_0/b_*.txt"), prefix="sol"),
}, {PDX})
ok &= check(47, {
    PDX:  read_sets(g("implementation-2/run/47_*/c*.txt"), prefix="SOL"),
    CYC:  read_sets(g("implementation-1/run_n47_*/b_*.txt"), prefix="sol"),
}, {PDX})
print("ALL OK" if ok else "SOMETHING FAILED")
sys.exit(0 if ok else 1)
