# python classify.py v q solfile... : all 'sol' lines must be q-fixed planar difference sets; counts equivalence classes
# (D ~ tD+g, t unit, g with (q-1)g=0 since both sides are q-fixed) and, when n=q is prime, compares with the Singer set built from F_q[x]/(cubic).
import sys, itertools, math
v, q = int(sys.argv[1]), int(sys.argv[2]); d = 1
while d*d - d + 1 < v: d += 1
n = d - 1
def isPDS(D):
    seen = set()
    for x in D:
        for y in D:
            if x != y:
                e = (x - y) % v
                if e in seen: return False
                seen.add(e)
    return len(D) == d and len(seen) == v - 1
sols = set()
for f in sys.argv[3:]:
    for line in open(f):
        if line.startswith("sol"):
            D = frozenset(map(int, line.split()[1:]))
            assert isPDS(D) and frozenset(q*x % v for x in D) == D
            sols.add(D)
fix = [g for g in range(v) if (q - 1) * g % v == 0]
units = [t for t in range(1, v) if math.gcd(t, v) == 1]
def orbit(D): return {frozenset((t*x + g) % v for x in D) for t in units for g in fix}
classes = []; rest = set(sols)
while rest:
    D = next(iter(rest)); o = orbit(D); classes.append((D, len(rest & o))); rest -= o
print(f"v={v} n={n}: {len(sols)} distinct solutions, {len(classes)} equivalence class(es); solutions per class: {[c[1] for c in classes]}")
if n == q and all(q % z for z in range(2, int(q**0.5) + 1)):
    def irreducible(a, b, c): return all((x**3 + a*x*x + b*x + c) % q for x in range(q))
    def order_ok(a, b, c):  # x must generate a group whose image in F_q^3*/F_q* has order v: check x^(v/r) not scalar for primes r|v
        def mul(u, w_):
            r = [0]*5
            for i in range(3):
                for j in range(3): r[i+j] = (r[i+j] + u[i]*w_[j]) % q
            for k in (4, 3):
                t = r[k]; r[k] = 0
                r[k-1] = (r[k-1] - a*t) % q; r[k-2] = (r[k-2] - b*t) % q; r[k-3] = (r[k-3] - c*t) % q
            return r[:3]
        def pw(e):
            res = [1, 0, 0]; base = [0, 1, 0]
            while e:
                if e & 1: res = mul(res, base)
                base = mul(base, base); e >>= 1
            return res
        ps = [r for r in range(2, v + 1) if v % r == 0 and all(r % z for z in range(2, int(r**0.5) + 1))]
        return all(pw(v // r)[1:] != [0, 0] for r in ps)
    a, b, c = next(t for t in itertools.product(range(q), repeat=3) if t[2] and irreducible(*t) and order_ok(*t))
    vec = (1, 0, 0); S = []
    for i in range(v):
        if vec[2] == 0: S.append(i)
        v0, v1, v2 = vec; vec = ((-c*v2) % q, (v0 - b*v2) % q, (v1 - a*v2) % q)
    assert isPDS(S), "Singer construction failed"
    # q-fixed translate
    E = next(frozenset((x + s) % v for x in S) for s in range(v) if frozenset(q*(x + s) % v for x in S) == frozenset((x + s) % v for x in S))
    oE = orbit(E)
    print(f"Singer set from x^3+{a}x^2+{b}x+{c}: all solutions equivalent to Singer: {sols <= oE}; classes equal to Singer: {[c[0] in oE for c in classes]}")
