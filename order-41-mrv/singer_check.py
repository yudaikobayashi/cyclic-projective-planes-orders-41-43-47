# python singer_check.py p q solsfile : check all 'sol' lines are PDS, q-fixed, contain 1, and are t*E0 (E0 = centered Singer set)
import sys, itertools
p, q = int(sys.argv[1]), int(sys.argv[2]); d = q + 1
# irreducible cubic x^3 + a x^2 + b x + c over F_q
def irreducible(a, b, c): return all((x**3 + a*x*x + b*x + c) % q for x in range(q))
a, b, c = next(t for t in itertools.product(range(q), repeat=3) if t[2] and irreducible(*t))
def mulx(v):  # v = (v0,v1,v2) coefficients, multiply by x mod f
    v0, v1, v2 = v; return ((-c*v2) % q, (v0 - b*v2) % q, (v1 - a*v2) % q)
v = (1, 0, 0); S = []
for i in range(p):
    if v[2] == 0: S.append(i)
    v = mulx(v)
assert len(S) == d, len(S)
s = (-sum(S) * pow(d, -1, p)) % p
E0 = sorted((x + s) % p for x in S)
def isPDS(D):
    seen = set()
    for x in D:
        for y in D:
            if x != y:
                e = (x - y) % p
                if e in seen: return False
                seen.add(e)
    return len(seen) == p - 1
assert isPDS(E0) and sorted((q*x) % p for x in E0) == E0
expected = set()
for t in range(1, p):
    T = tuple(sorted(t*x % p for x in E0))
    if 1 in T: expected.add(T)
sols = set()
for line in open(sys.argv[3]):
    if line.startswith("sol"):
        D = tuple(sorted(map(int, line.split()[1:])))
        assert isPDS(D) and 1 in D and tuple(sorted(q*x % p for x in D)) == D
        sols.add(D)
print(f"p={p} q={q}: cubic x^3+{a}x^2+{b}x+{c}; solutions {len(sols)}, t*E0 containing 1: {len(expected)}, equal: {sols == expected}")
