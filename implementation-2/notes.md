# Implementation 2: normalizations and search (with proofs)

This program was written from the problem statement alone, without reading implementation 1.

Files
- `pdx.cpp` / `pdx.exe` — main complete search (exact-cover branching + clique pruning). Used for all reported results.
- `pds.cpp` — first, simpler program (ordered DFS over orbits). Used only as a cross-check of `pdx` for n ≤ 37; not needed for the results.
- `run.py` — chunked, resumable driver for `pdx.exe` (one output file per finished chunk).
- `classify.py` — reads all chunk files of an n, re-verifies every solution by brute force (Python), builds the Singer set, computes equivalence classes.
- `run/<n>_<case>/c<lo>_<hi>.txt` — chunk outputs (last line `DONE nodes=.. attempts=.. cpu=.. sols=..`).
- `sols_<n>.txt` — all normalized solutions found (sorted element lists).

## 1. Setting and notation

n = q prime, v = q^2+q+1, k = q+1, D a (v,k,1) difference set in Z_v. Equivalence: D ~ tD+g (t unit, g in Z_v).
"Orbit" = orbit of x -> qx on Z_v. Since q^3 = 1 (mod v) and q != 1, orbits have size 1 or 3.
"Class" = orbit inside Z_v \ {0}, used for differences.

## 2. Normalizations (each with proof)

**N1 (multiplier).** By Hall's multiplier theorem q is a multiplier of D, and some translate of D is fixed by x -> qx
(Hall 1947; McFarland–Rice 1978). So WLOG qD = D, i.e. D is a union of orbits.
If D and D+g are both q-fixed then D+g = q(D+g) = D+qg, so D is fixed by the translation (q-1)g; a difference set with
k < v has no non-trivial translation stabilizer (a translation h != 0 fixing D would give the difference h k times), hence (q-1)g = 0.

**N2 (fixed points).** x is a fixed point iff (q-1)x = 0. gcd(q-1, v) = gcd(q-1, 3) because v = (q-1)(q+2)+3.
- q = 2 (mod 3): only fixed point 0. k = q+1 = 0 (mod 3) and |D| = (#fixed points in D) + 3(#3-orbits), so 0 is not in D
  and D consists of exactly k/3 orbits of size 3.
- q = 1 (mod 3): 3 | v, fixed points {0, w, 2w}, w = v/3. k = 2 (mod 3), so D contains exactly 2 fixed points.
  Adding w maps {0,w} -> {w,2w} -> {2w,0}, and D+w is still q-fixed (qw = w). So WLOG D contains 0 and w, not 2w,
  and (k-2)/3 orbits of size 3.
  The program checks these congruences at start-up and refuses anything else.

**N3 (a unit of D is moved to a fixed element).** Let H = all units (q = 2 mod 3), resp. H = units t = 1 (mod 3) (q = 1 mod 3).
For t in H, tD is q-fixed, and in the second case t*0 = 0, t*w = w (w = v/3, t = 1 mod 3), so the form N1+N2 is preserved.
- Case A1: D contains a unit x (with x = 1 mod 3 if 3 | v). Then x^{-1} is in H and x^{-1}D contains 1. Search: all D containing orbit(1).
- Case A2 (only if 3 | v): D contains no unit = 1 (mod 3) but contains a unit x = 2 (mod 3). t = 2/x is = 1 (mod 3), tD contains 2
  and still contains no unit = 1 (mod 3) (H preserves residues mod 3 and unit-ness). Search: all D containing orbit(2) and
  using no unit = 1 (mod 3) (flag `excl1`). (2 is a unit because v is odd; 2 = 2 mod 3.)
- Case B: D contains no unit at all. Search: all D inside the non-units (no further normalization).
These cases cover everything (if 3 does not divide v, case A2 does not occur and "unit" needs no residue condition).
No proof that D must contain a unit is needed: case B is simply searched (it is tiny).

No further symmetry breaking is used in `pdx`. So every equivalence class appears several times among the
recorded solutions (once per usable unit orbit of D); they are reduced at the end by `classify.py`.

**N4 (only in the cross-check program `pds`, option canon=1: "second index").** Order the orbits by smallest element.
For D in case A_u (u = 1 or 2) let c2(D) = smallest orbit index of D other than the fixed points and orbit(u).
"Variants" of D: D*u/x for x in D a unit with x/u in H; all variants are again case-A_u sets and the variants of a variant
are the variants of D. Rule: keep D only if c2(D*u/x) >= c2(D) for all such x. The variant minimizing c2 satisfies the
rule, so every class keeps at least one representative. `pds` adds orbits in increasing index order after orbit(u), so the
second orbit added has index c2(D); a partial set S inside D with an x in S and s in S such that index(orbit(s*u/x)) < c2
shows that D violates the rule, so the branch may be cut. The test is pairwise (`canonpair`).
This rule is NOT used for the reported results; it was checked against canon=0 (section 5).

## 3. Main search (`pdx.cpp`)

State: S = union of chosen orbits (element list E, bitset `cov` of covered difference classes), candidate list C =
3-orbits that can still be added.

**Exact test `check(y)`** (orbit of y added to S). The new ordered pairs are (a,b) with a in orbit(y), b in S, their reverses,
and the pairs inside orbit(y). q acts freely on these pairs (y is not a fixed point), so they fall into pair-orbits of size 3
with representatives (y,e), (e,y) for all e in S (elements, not orbit representatives) and (qy,y), (y,qy).
All differences of S+orbit(y) are distinct iff each representative's difference lies in a class of size 3, the class is not
yet covered, and the classes are pairwise different (a class of size 3 hit by one pair-orbit of size 3 means the 3
differences are distinct). For 3 | v the classes {w},{2w} are marked covered from the start (they are covered by the fixed
points 0, w), which also excludes a size-1 class being hit by a size-3 pair-orbit. `check` tests exactly this.
Every recorded solution is in addition verified by brute force (all v-1 differences exactly once) in C++ before
printing and again in Python (`classify.py`).

**Branching (exact cover).** In a PDS every non-zero difference occurs exactly once, so every class g of size 3 is
covered by exactly one pair-orbit. At a node take an uncovered class g. In any solution D containing S (D\S inside C)
the pair-orbit covering g is exactly one of:
 (a) between a new orbit c and S, or inside a new orbit c  ("single way": g in B_c, B_c = classes created by adding c to S);
 (b) between two new orbits c, c'  ("pair way").
The program branches over all single ways (add c) and all pair ways (add c and c'). The branches are exhaustive, and
disjoint (g is covered once). Any choice of g is sound; the program takes a g minimizing GW*(#single ways)+(#pair ways)
(GW=1000 in the runs). If some uncovered class has no way the node is dead.

**Pairwise compatibility graph.** c ~ c' iff S+c+c' has all differences distinct. Exact criterion used:
B_c and B_c' disjoint, the 6 classes of the differences between c and c' (y - q^t z, t=0,1,2, and negatives) pairwise
different, not covered, not in B_c, not in B_c'. (Proof: the classes of S+c+c' are cov(S), B_c, B_c', P(c,c'); S+c and S+c'
are valid, so only these intersections remain.) The orbits of D\S form a clique of size r = (number of orbits still needed).
Prunings, all consequences of "D\S is an r-clique of this graph inside C":
 - C1: repeatedly delete candidates with fewer than r-1 neighbours; dead if fewer than r remain.
 - C2: a bit-parallel clique search with greedy-colouring bound (`cex`) tries to prove that the graph has no r-clique
   (bounded number of calls; if the budget is exceeded nothing is concluded). Proven "no r-clique" => dead.
   (Colouring bound: vertices are processed in reverse colouring order; a clique inside the first t vertices uses
   at most as many vertices as colour classes.)
 - C3 ("pre-kill"): before following a way {c} (resp. {c,c'}) the same test is applied to the common neighbourhood, which
   must contain an (r-1)-clique (resp. (r-2)-clique).
 - C4 (counting): the r new orbits create r*2(|E|+1) classes against S/internally, all different, so at least that many
   classes must have a single way; the C(r,2) pairs create 6 classes each, so at least 3r(r-1) classes must have a pair way.
 - ways are counted only over candidates surviving C1/C2 and over compatible pairs.
The child candidate list is (common neighbourhood) filtered again by the exact `check`.
Optional residue caps (env CAPS) exist in the code but were not used for any reported result.

**Chunks.** The root node (S = fixed points + forced orbit) has a deterministic list of ways for its class g; chunk [lo,hi)
processes ways lo..hi-1. `run.py` writes one file per finished chunk; rerunning the same command skips finished chunks.

## 4. Singer set and classification (`classify.py`)

Random monic cubic f over F_q without root (=> irreducible); powers x^i, i = 0..v-1, in F_q[x]/(f); D0 = {i : x^i has zero x^2 coefficient}.
A cubic is accepted when |D0| = q+1 and D0 passes the brute-force PDS test (so nothing about the order of x has to be assumed).
D0 is translated to its q-fixed translate. Canonical form of a q-fixed D: lexicographically smallest sorted tuple among tD+g,
t unit, g with (q-1)g = 0 (by N1 these are all q-fixed sets equivalent to D). Two q-fixed sets are equivalent iff the canonical forms agree.

