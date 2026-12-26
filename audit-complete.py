# audit-complete.py -- re-count the completion records of every search (reads only).
#   python audit-complete.py [ROOT]     ROOT = top folder of this repository (default: the folder of this script)
import glob, os, re, sys
R = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
ok = True
# impl2 (pdx / pdx_b): chunk files c<lo>_<hi>.txt must tile [0, ROOTOPT) and end with DONE
for run, cases in (("run", ["41_A1","41_B","43_A1","43_A2","43_B","47_A1","47_B"]),):
    for c in cases:
        d = os.path.join(R, "implementation-2", run, c)
        info = open(os.path.join(d, "info.txt")).read(); nopt = int(info.split("ROOTOPT=")[1].split()[0])
        ch = []; nodes = 0; cpu = 0.0; sols = 0; bad = 0
        for f in glob.glob(os.path.join(d, "c*_*.txt")):
            lo, hi = map(int, re.match(r"c(\d+)_(\d+)\.txt", os.path.basename(f)).groups())
            L = open(f).read().strip().splitlines()
            if not L or not L[-1].startswith("DONE"): bad += 1; continue
            m = re.search(r"nodes=(\d+).*cpu=([\d.]+) sols=(\d+)", L[-1]); nodes += int(m.group(1)); cpu += float(m.group(2)); sols += int(m.group(3))
            ch.append((lo, hi))
        ch.sort(); pos = 0; tiled = True
        for lo, hi in ch:
            if lo != pos: tiled = False
            pos = hi
        tiled = tiled and pos == nopt
        err = len(glob.glob(os.path.join(d, "*.err")))
        print(f"pdx {run}/{c}: root options {nopt}, chunks {len(ch)}, tiles [0,{nopt}): {tiled}, bad {bad}, .err {err}, nodes {nodes}, cpu {cpu:.0f}s, SOL lines {sols}")
        ok &= tiled and bad == 0 and err == 0
# cyc: done (j,i) lines must cover every task of list.txt
for name in ["p1723", "n43_0", "n47_0", "n47_1", "n47_2", "n47_3", "n47_4"]:
    d = os.path.join(R, "implementation-1", "run_" + name)
    tasks = [(int(a[1]), int(a[2])) for a in (l.split() for l in open(os.path.join(d, "list.txt"))) if a and a[0] == "task"]
    done = set(); sols = 0
    for f in glob.glob(os.path.join(d, "b_*.txt")):
        for l in open(f):
            a = l.split()
            if a and a[0] == "done" and len(a) == 3: done.add((int(a[1]), int(a[2])))
            if a and a[0] == "sol": sols += 1
    need = {(j, i) for j, Rr in tasks for i in range(Rr)}
    print(f"cyc run_{name}: root options {len(need)}, done {len(need & done)}, missing {len(need - done)}, sol lines {sols}")
    ok &= need <= done
# pdsO: 64 parts, each with a summary line
nodes = 0; cpu = 0.0; parts = 0
for k in range(64):
    L = open(os.path.join(R, f"order-41-third-check/pdsO_1723_{k}of64.txt")).readline()
    m = re.search(r"part (\d+)/64: found (\d+) \(distinct (\d+)\), nodes (\d+), CPU ([\d.]+)s", L)
    if m and int(m.group(1)) == k: parts += 1; nodes += int(m.group(4)); cpu += float(m.group(5))
print(f"pdsO: parts with summary line {parts}/64, nodes {nodes}, cpu {cpu:.0f}s"); ok &= parts == 64
# mrv: done lines
done = set()
for f in glob.glob(os.path.join(R, "order-41-mrv/run_1723/w_*.txt")):
    for l in open(f):
        if l.startswith("done "): done.add(int(l.split()[1]))
print(f"mrv: done lines {len(done)} of 1658 root options (the other {1658-len(done)} are rejected at once by tryAdd: see order-41-mrv/rejected-root-options.txt)")
# SAT cubes
cub = {}
for f in glob.glob(os.path.join(R, "order-41-sat-partial/cubes_1723_sym*.txt")):
    for l in open(f):
        a = l.split()
        if a and a[0] == "done": cub[int(a[1])] = int(a[a.index("sols") + 1])
miss = [j for j in range(1, 574) if j not in cub]
print(f"SAT: cubes done {len(cub)} of 573, solutions in done cubes {sum(cub.values())}, cubes not done: {miss[0]}..{miss[-1]} ({len(miss)})" if miss else "SAT complete")
print("ALL COMPLETE (except the SAT check, which is partial and not used as evidence)" if ok else "INCOMPLETE")
sys.exit(0 if ok else 1)
