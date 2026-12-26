"""
q 倍で固定される Z_p 平面差集合 (p = q^2+q+1, q 素数) を SAT で全列挙する独立検算。
変数: M=<q> の軌道ごとの x_O。補助 a_{XY} = x_X ∧ x_Y。
制約: 各 0 でない差の M 類 c を覆う事象(対 {X,Y} または軌道内部)がちょうど1つ
       (少なくとも1: 節、高々1: ネイティブ AtMost (gluecard4/minicard) または CardEnc)。
1 の軌道は必ず選ぶ。全解はブロッキング節で列挙。解は sol_<p>.txt に追記(再開可能)。
使い方: python enum_sat.py q [solver]
"""
import sys, time, os, itertools
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType

q = int(sys.argv[1]); solver_name = sys.argv[2] if len(sys.argv) > 2 else 'gluecard4'
p = q*q + q + 1
d = q + 1
assert all(p % r for r in range(2, int(p**.5)+1))
assert pow(q, 3, p) == 1 and q % p != 1
M = [1, q % p, q*q % p]
here = os.path.dirname(os.path.abspath(__file__))
tag = os.environ.get('TAG', '')
solf = os.path.join(here, f'sol_{p}{tag}.txt')
logf = os.path.join(here, f'run_{p}{tag}.log')
def log(s):
    with open(logf, 'a', encoding='utf-8') as f: f.write(s + '\n')
    print(s, flush=True)

# 軌道
orb_of = [-1]*p; orbs = []
for x in range(1, p):
    if orb_of[x] < 0:
        O = sorted({x*m % p for m in M})
        for y in O: orb_of[y] = len(orbs)
        orbs.append(O)
N = len(orbs); assert N == (p-1)//3
var = lambda i: i+1  # x_O
t0 = time.time()
# 事象: 対 (i,j) i<j が覆う類(重複あり)、軌道内部
cover = [[] for _ in range(N)]  # 類 -> 事象リテラル
clauses = []; nxt = N + 1
forbid_pairs = 0
for i in range(N):
    X = orbs[i]
    # 内部の差
    cl = [orb_of[(X[0]*M[s] - X[0]) % p] for s in (1, 2)]
    if cl[0] == cl[1]:
        clauses.append([-var(i)]); forbid_pairs += 1
    else:
        for c in cl: cover[c].append(var(i))
    for j in range(i+1, N):
        Y = orbs[j]
        cs = []
        for x in X:
            cs.append(orb_of[(x - Y[0]) % p]); cs.append(orb_of[(Y[0] - x) % p])
        # x - y0 (x∈X) で X×Y の差の3類、逆も3類
        if len(set(cs)) < 6:
            clauses.append([-var(i), -var(j)]); forbid_pairs += 1; continue
        a = nxt; nxt += 1
        clauses += [[-a, var(i)], [-a, var(j)], [a, -var(i), -var(j)]]
        for c in cs: cover[c].append(a)
log(f'p={p} q={q} N={N} aux={nxt-1-N} forbid={forbid_pairs} build {time.time()-t0:.1f}s solver={solver_name}')

s = Solver(name=solver_name)
native = solver_name in ('gluecard3', 'gluecard4', 'minicard')
for c in clauses: s.add_clause(c)
s.add_clause([var(orb_of[1])])
def atmost(lits, k):
    global nxt
    if native: s.add_atmost(lits, k)
    else:
        enc = CardEnc.atmost(lits=lits, bound=k, top_id=nxt, encoding=EncType.seqcounter)
        nxt = max(nxt, enc.nv + 1)
        for c in enc.clauses: s.add_clause(c)
for c in range(N):
    s.add_clause(cover[c])
    atmost(cover[c], 1)
k = d // 3
atmost([var(i) for i in range(N)], k)
s.add_clause([var(i) for i in range(N)])  # 冗長
# 対称性除去 (SYM=1): 解の集合は D ↦ y^{-1}D (y∈D) で閉じる。軌道 Y を選ぶなら
# 指示ベクトル v (軌道番号順) について v ≥lex v∘π_Y (π_Y(i) = orb(y·rep_i))。
# 各 F_p^* 類からちょうど1解(安定化群は M なので重複なし)。全解数 = d/3 × 標準解数。
SYM = os.environ.get('SYM', '') == '1'
if SYM:
    nsym = 0
    for Yi in range(1, N):
        y = orbs[Yi][0]  # y^{-1}D の指示ベクトルは u_i = v_{orb(y·rep_i)}
        perm = [orb_of[y*orbs[i][0] % p] for i in range(N)]
        e = None  # e: 「ここまで等しい」(None は x_Y を前提にした先頭)
        for kk in range(N):
            v, w = var(kk), var(perm[kk])
            pre = [-var(Yi)] + ([-e] if e else [])
            if v == w: continue
            s.add_clause(pre + [v, -w])          # 等しい接頭辞の後は v_k ≥ w_k
            if kk == N-1: break
            ne = nxt; nxt += 1
            s.add_clause(pre + [-v, -w, ne])
            s.add_clause(pre + [v, w, ne])
            e = ne; nsym += 1
    log(f'SYM lex-leader: aux {nsym}')
# 既知解(再開)
sols = []
if os.path.exists(solf):
    for line in open(solf):
        if line.strip() and not line.startswith('#'):
            D = sorted(map(int, line.split())); sols.append(D)
            s.add_clause([-var(orb_of[D[0]])] + [-var(orb_of[x]) for x in D])
    log(f'resume: {len(sols)} known')
if os.environ.get('TESTSET'):  # 検証用: 与えた軌道番号の集合が符号化を満たすか (単位伝播+解く)
    T = set(map(int, os.environ['TESTSET'].split(',')))
    r = s.solve(assumptions=[var(i) if i in T else -var(i) for i in range(N)])
    log(f'TESTSET {sorted(T)}: {"SAT(受理)" if r else "UNSAT(拒否)"}'); sys.exit()
CUBE = os.environ.get('CUBE', '') == '1'
def record(m):
    chosen = [i for i in range(N) if m[i] > 0]
    D = sorted(x for i in chosen for x in orbs[i])
    sols.append(D)
    with open(solf, 'a') as f: f.write(' '.join(map(str, D)) + '\n')
    log(f'  sol {len(sols)} at {time.time()-t0:.1f}s wall, cpu {time.process_time():.1f}s')
    s.add_clause([-var(i) for i in chosen])
if not CUBE:
    while s.solve(): record(s.get_model())
else:
    # 立方体 j: 0 以外で最小の選択軌道番号が j。互いに素で全体を覆う。
    cubef = os.path.join(here, f'cubes_{p}{tag}.txt')
    donec = set(int(l.split()[1]) for l in open(cubef) if l.startswith('done ')) if os.path.exists(cubef) else set()
    o0 = orb_of[1]; assert o0 == 0
    import glob
    order = range(N-1, 0, -1) if os.environ.get('CUBE_ORDER') == 'desc' else range(1, N)
    def done_all():  # 他のプロセス (cubes_<p>_sym*.txt) が済ませた立方体も読む
        r = set()
        for fn in glob.glob(os.path.join(here, f'cubes_{p}_sym*.txt')):
            r |= set(int(l.split()[1]) for l in open(fn) if l.startswith('done '))
        return r
    if os.environ.get('CUBE_RANGE'):  # 比較用: lo,hi の立方体だけ (済み記録は無視)
        lo, hi = map(int, os.environ['CUBE_RANGE'].split(','))
        order = [j for j in order if lo <= j <= hi]; done_all = lambda: set()
        for j in range(1, N):  # 範囲外の立方体は閉じる
            if not (lo <= j <= hi): s.add_clause([-var(j)] + [var(i) for i in range(1, j)])
    for j in order:
        if j in done_all():
            log(f'  cube {j} は済み'); continue
        tc = time.process_time()
        assum = [var(j)] + [-var(i) for i in range(1, j)]
        while s.solve(assumptions=assum): record(s.get_model())
        with open(cubef, 'a') as f: f.write(f'done {j} cpu {time.process_time()-tc:.1f} wall_total {time.time()-t0:.0f} sols {len(sols)}\n')
        s.add_clause([-var(j)] + [var(i) for i in range(1, j)])  # 済んだ立方体を閉じる
log(f'UNSAT after {len(sols)} solutions, total {time.time()-t0:.1f}s wall, cpu {time.process_time():.1f}s')
with open(os.path.join(here, f'done_{p}{tag}.txt'), 'w') as f:
    f.write(f'p={p} q={q} solutions={len(sols)} time={time.time()-t0:.1f}s solver={solver_name}\n')
