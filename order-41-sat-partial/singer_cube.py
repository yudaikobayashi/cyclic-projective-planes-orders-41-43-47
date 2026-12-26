"""Singer 和0集合の類で lex-leader (SYM) を満たす代表と、その立方体番号 j を計算。"""
import sys, itertools
q = int(sys.argv[1]); p = q*q+q+1
M = [1, q, q*q % p]
orb_of = [-1]*p; orbs = []
for x in range(1, p):
    if orb_of[x] < 0:
        O = sorted({x*m % p for m in M})
        for y in O: orb_of[y] = len(orbs)
        orbs.append(O)
def irr(f): return all((r**3+f[2]*r*r+f[1]*r+f[0]) % q for r in range(q))
f = next(f for f in itertools.product(range(q), repeat=3) if f[0] and irr(f))
def mul(a, b):
    r = [0]*5
    for i in range(3):
        for j in range(3): r[i+j] += a[i]*b[j]
    for k in (4, 3):
        c = r[k]; r[k] = 0; r[k-1] -= c*f[2]; r[k-2] -= c*f[1]; r[k-3] -= c*f[0]
    return tuple(v % q for v in r[:3])
e = (1, 0, 0); Sg = []
for i in range(p):
    if e[2] == 0: Sg.append(i)
    e = mul(e, (0, 1, 0))
j = (-sum(Sg))*pow(q+1, -1, p) % p
S0 = [(x+j) % p for x in Sg]
mem = []
for y in S0:
    D = {x*pow(y, -1, p) % p for x in S0}
    mem.append(sorted({orb_of[x] for x in D}))
best = min(mem)  # 指示ベクトルで lex 最大 = 軌道番号の昇順リストで辞書式最小
print(f'p={p}: 類の代表(軌道番号) {best}; 立方体 j = {best[1]}; 各メンバーの第2軌道番号 {sorted(m[1] for m in mem)}')
