# python prep.py n q r1 [r2 ...]   -> cfg/n<n>_<t>.cfg for each class t of image vectors mod r1
# q = multiplier used (prime of n). r1 = 1: no image normalization (v prime or by choice).
# Normalization (see LOG.md): D^(q)=D; image vector mod r1 = chosen representative a (units of Z_r1, and translation by q-fixed points if 3|r1);
# e0 = CRT(i mod r1, 1 mod w) in D (w=v/r1) using multipliers t=1 mod r1; min-ratio rule inside cyc.cpp; other moduli: all feasible vectors.
import sys, subprocess, os, math
n, q, r1 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rest = list(map(int, sys.argv[4:]))
v = n*n + n + 1; here = os.path.dirname(os.path.abspath(__file__))
def vectors(r):
    f = os.path.join(here, "out", f"img_{v}_{r}.txt")
    if not os.path.exists(f):
        open(f, "w").write(subprocess.run([os.path.join(here, "img.exe"), str(v), str(q), str(r)], capture_output=True, text=True).stdout)
    return [tuple(map(int, l.split()[1:])) for l in open(f) if l.startswith("vec")]
mu = 1
while pow(q, mu, v) != 1: mu += 1
os.makedirs(os.path.join(here, "cfg"), exist_ok=True)
def write(name, lines):
    open(os.path.join(here, "cfg", name), "w").write("\n".join(lines) + "\n"); print("wrote", name)
if r1 == 1:
    lines = [f"v {v} {q}", "forced 1 1", f"ratio 1 0 {v}"]
    for r in rest:
        V = vectors(r); lines.append(f"mod {r} {len(V)}"); lines += [" ".join(map(str, a)) for a in V]
    write(f"n{n}_0.cfg", lines); sys.exit()
w = v // r1; assert math.gcd(r1, w) == 1
V = vectors(r1); print(f"mod {r1}: {len(V)} vectors")
shifts = [0]
if r1 % 3 == 0 and (q - 1) % 3 == 0: shifts = [0, r1 // 3, 2 * r1 // 3]   # images of the q-fixed points v/3, 2v/3
def act(a, t, s):
    b = [0] * r1
    for x in range(r1): b[(t * x + s) % r1] = a[x]
    return tuple(b)
seen = set(); reps = []
for a in V:
    if a in seen: continue
    o = {act(a, t, s) for t in range(1, r1) if math.gcd(t, r1) == 1 for s in shifts}
    assert o <= set(V); seen |= o
    # representative and residue i: maximize number of guaranteed W-orbits
    best = None
    for b in sorted(o):
        for i in range(r1):
            si = mu if (q * i - i) % r1 == 0 else 1          # elements of one orbit in residue i (mu prime assumed below)
            nonW = sum(1 for p in set(pf for pf in range(2, w + 1) if w % pf == 0 and all(pf % z for z in range(2, int(pf**0.5) + 1))) for _ in [0]) if False else None
            # non-W elements of residue i: x = 0 mod some prime of w. If w is prime there is exactly one such element.
            h = (b[i] - 1) // si if b[i] % si else b[i] // si
            key = (h, -b[i])
            if best is None or key > best[0]: best = (key, b, i)
    reps.append((best[1], best[2], best[0][0], len(o)))
isprime = lambda x: x > 1 and all(x % z for z in range(2, int(x**0.5) + 1))
for t, (a, i, h, osz) in enumerate(reps):
    print(f"class {t}: orbit size {osz}, rep {a}, residue i={i}, a_i={a[i]}, guaranteed W-orbits >= {h} (valid only if w prime: w={w} prime={isprime(w)})")
    assert isprime(w) and h >= 2 and mu in (3,), "normalization argument needs w prime, h>=2, mu=3"
    e0 = next(x for x in range(v) if x % r1 == i and x % w == 1)
    lines = [f"v {v} {q}", f"forced 1 {e0}", f"ratio {r1} {i} {w}", f"mod {r1} 1", " ".join(map(str, a))]
    for r in rest:
        U = vectors(r); lines.append(f"mod {r} {len(U)}"); lines += [" ".join(map(str, x)) for x in U]
    write(f"n{n}_{t}.cfg", lines)
