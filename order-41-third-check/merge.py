# merge pdsO parts: union of PDS containing 1, then all multiples, then classes under F_p^*.  usage: python merge.py p K
import sys, glob
p=int(sys.argv[1]); K=int(sys.argv[2])
S=set(); missing=[]; nodes=0
for k in range(K):
    try: L=open(f"pdsO_{p}_{k}of{K}.txt").read().split("\n")
    except FileNotFoundError: missing.append(k); continue
    nodes+=int(L[0].split("nodes ")[1].split(",")[0])
    for line in L[1:]:
        if line.strip(): S.add(tuple(sorted(map(int,line.split()))))
print("parts missing:",missing,"nodes",nodes,"PDS containing 1:",len(S))
if missing: sys.exit(1)
def ispds(D):
    seen=set()
    for a in D:
        for b in D:
            if a!=b:
                e=(a-b)%p
                if e in seen: return False
                seen.add(e)
    return True
assert all(ispds(D) for D in S)
canon=set()
for D in S:
    canon.add(min(tuple(sorted(c*g%p for g in D)) for c in range(1,p)))
print("classes under F_p^*:",len(canon))
