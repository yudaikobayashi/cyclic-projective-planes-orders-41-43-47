# impl2: collect chunk outputs for n, verify every solution, build Singer, classify.
#   python classify.py <n> [rundir=run]
import sys, os, glob, random
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__))
n = int(sys.argv[1]); q = n; v = n * n + n + 1; k = n + 1
RUN = sys.argv[2] if len(sys.argv) > 2 else "run"

def is_pds(D):
    if len(set(D)) != k: return False
    seen = [0] * v
    for a in D:
        for b in D:
            if a != b:
                d = (a - b) % v
                if seen[d]: return False
                seen[d] = 1
    return sum(seen) == v - 1

def singer():
    random.seed(12345 + n)
    while True:
        a, b, c = (random.randrange(q) for _ in range(3))      # f = x^3 + a x^2 + b x + c
        if c == 0: continue
        if any((r * r * r + a * r * r + b * r + c) % q == 0 for r in range(q)): continue   # cubic irreducible iff no root
        # powers of x: (c0,c1,c2) = c0 + c1 x + c2 x^2 ;  x * (c0,c1,c2) = c0 x + c1 x^2 + c2 x^3, x^3 = -a x^2 - b x - c
        e = (1, 0, 0); D = []
        for i in range(v):
            if e[2] == 0: D.append(i)
            c0, c1, c2 = e
            e = ((-c * c2) % q, (c0 - b * c2) % q, (c1 - a * c2) % q)
        if len(D) == k and is_pds(D): return D, (a, b, c)

G0 = [g for g in range(v) if (q - 1) * g % v == 0]
units = [t for t in range(1, v) if gcd(t, v) == 1]
def canon(D):
    best = None
    for t in units:
        T = [t * d % v for d in D]
        for g in G0:
            s = tuple(sorted((x + g) % v for x in T))
            if best is None or s < best: best = s
    return best

S, f = singer()
Sfix = None
for g in range(v):
    T = set((x + g) % v for x in S)
    if set(q * x % v for x in T) == T: Sfix = sorted(T); break
assert Sfix is not None and is_pds(Sfix)
cS = canon(Sfix)

sols = set(); nodes = 0; cpu = 0.0; nchunks = 0; raw = 0; attempts = 0
info = []; complete = True; seen_cases = set()
for d in sorted(glob.glob(os.path.join(HERE, RUN, f"{n}_*"))):
    cn = 0; cnodes = 0; ccpu = 0.0; cs = 0
    for fn in glob.glob(os.path.join(d, "c*.txt")):
        lines = open(fn).read().strip().splitlines()
        assert lines[-1].startswith("DONE"), fn
        kv = dict(x.split("=") for x in lines[-1].split()[1:] if "=" in x)
        cnodes += int(kv["nodes"]); ccpu += float(kv["cpu"]); attempts += int(kv["attempts"]); cn += 1
        for ln in lines[:-1]:
            if ln.startswith("SOL"):
                D = tuple(int(x) for x in ln.split()[1:]); cs += 1
                assert is_pds(D), "not a PDS"
                assert set(q * x % v for x in D) == set(D)
                sols.add(D)
    errs = len(glob.glob(os.path.join(d, "*.err")))
    it = open(os.path.join(d, "info.txt")).read()
    nopt = int(it.split("ROOTOPT=")[1].split()[0]); csz = int(it.split("chunk=")[1].split()[0])
    exp_chunks = [(lo, min(lo + csz, nopt)) for lo in range(0, nopt, csz)] or [(0, 0)]
    missing = [c for c in exp_chunks if not os.path.exists(os.path.join(d, f"c{c[0]}_{c[1]}.txt"))]
    if missing or errs: complete = False
    seen_cases.add(os.path.basename(d).split("_")[1])
    info.append(f"  {os.path.basename(d)}: root options {nopt}, chunks missing {len(missing)}, chunks done {cn}, nodes {cnodes}, cpu {ccpu:.1f}s, solution lines {cs}, .err files {errs}")
    nodes += cnodes; cpu += ccpu; raw += cs
need_cases = {"A1", "B"} | ({"A2"} if n % 3 == 1 else set())
if not need_cases <= seen_cases: complete = False
sols = sorted(sols)
classes = {}
for D in sols: classes.setdefault(canon(D), []).append(D)
with open(os.path.join(HERE, f"sols_{n}.txt" if RUN == "run" else f"sols_{n}_{RUN}.txt"), "w") as f2:
    for D in sols: f2.write(" ".join(map(str, D)) + "\n")
# completeness cross-check for the Singer class: every q-fixed set tS+g in normal form N2 that contains 1 must have been found (case A1)
w = v // 3 if v % 3 == 0 else None
expected = set()
for t in units:
    T = [t * d % v for d in Sfix]
    for g in G0:
        s2 = tuple(sorted((x + g) % v for x in T))
        if 1 in s2 and (w is None or (0 in s2 and w in s2)): expected.add(s2)
solset = set(sols)
exp_ok = expected <= solset
print(f"n={n} v={v}: Singer from f=x^3+{f[0]}x^2+{f[1]}x+{f[2]} (verified PDS)")
print("\n".join(info))
print(f"  SEARCH COMPLETE (all cases {sorted(need_cases)}, all chunks present, no error files): {complete}")
print(f"  total nodes {nodes}, attempts {attempts}, cpu {cpu:.1f}s; distinct solutions {len(sols)}; equivalence classes {len(classes)}; "
      f"all equivalent to Singer: {all(c == cS for c in classes) and len(classes) >= 1}")
print(f"  Singer-class sets containing 1 in normal form: {len(expected)}; all of them found: {exp_ok}; found solutions containing 1: {sum(1 for D in sols if 1 in D)}")
