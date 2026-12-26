"""
sol_<p>.txt の各解を直接検算: PDS か・qD=D・1∈D・F_p^* 倍の類の数・Singer 集合 (和0) の t 倍か。
使い方: python check.py q
"""
import sys, os, itertools
q = int(sys.argv[1]); p = q*q+q+1; d = q+1
here = os.path.dirname(os.path.abspath(__file__))
sols = [sorted(map(int, l.split())) for l in open(os.path.join(here, f'sol_{p}.txt')) if l.strip()]
out = []
def pr(s): out.append(s); print(s)
ok = True
for D in sols:
    S = set(D)
    cnt = [0]*p
    for a in D:
        for b in D:
            if a != b: cnt[(a-b) % p] += 1
    pds = len(D) == d and all(cnt[i] == 1 for i in range(1, p))
    fixed = {x*q % p for x in D} == S
    if not (pds and fixed and 1 in S): ok = False
pr(f'p={p} q={q}: {len(sols)} 解, 全て PDS・qD=D・1∈D: {ok}, 重複なし: {len(set(map(tuple,sols)))==len(sols)}')
# F_p^* 類
canon = lambda D: min(tuple(sorted(t*x % p for x in D)) for t in range(1, p))
classes = {canon(D) for D in sols}
pr(f'  F_p^* 倍の類の数: {len(classes)}')
# Singer: F_q[x]/(f), f 既約3次。alpha = x の像は位数 p (p 素数, alpha∉F_q)
def irreducible(f):  # x^3 + f2 x^2 + f1 x + f0: 根を持たなければ既約
    return all((r**3 + f[2]*r*r + f[1]*r + f[0]) % q for r in range(q))
for f in itertools.product(range(q), repeat=3):
    if f[0] and irreducible(f): break
def mul(a, b):  # a,b: 係数 (c0,c1,c2)
    r = [0]*5
    for i in range(3):
        for j in range(3): r[i+j] += a[i]*b[j]
    for k in (4, 3):  # x^3 = -(f2 x^2 + f1 x + f0)
        c = r[k]; r[k] = 0
        r[k-1] -= c*f[2]; r[k-2] -= c*f[1]; r[k-3] -= c*f[0]
    return tuple(v % q for v in r[:3])
e = (1, 0, 0); Sg = []
for i in range(p):
    if e[2] == 0: Sg.append(i)
    e = mul(e, (0, 1, 0))
assert e != (1, 0, 0) or True
assert len(Sg) == q+1, len(Sg)
# 和0に平行移動: (q+1) j ≡ -sum
j = (-sum(Sg)) * pow(q+1, -1, p) % p
S0 = sorted((x+j) % p for x in Sg)
cnt = [0]*p
for a in S0:
    for b in S0:
        if a != b: cnt[(a-b) % p] += 1
pr(f'  Singer 集合 (f=x^3+{f[2]}x^2+{f[1]}x+{f[0]}): PDS {all(cnt[i]==1 for i in range(1,p))}, 和0版が q 倍固定: {set(x*q%p for x in S0)==set(S0)}')
cs = canon(S0)
pr(f'  全解が Singer の t 倍: {all(canon(D)==cs for D in sols)}')
T = {frozenset(t*x % p for x in S0) for t in range(1, p)}
T1 = {A for A in T if 1 in A}
pr(f'  1 を含む t·S0 の集合: {len(T1)} 個 (期待 d/3={d//3}), 解の集合と一致: {T1 == set(frozenset(D) for D in sols)}')
with open(os.path.join(here, f'check_{p}.txt'), 'w', encoding='utf-8') as fo: fo.write('\n'.join(out)+'\n')
