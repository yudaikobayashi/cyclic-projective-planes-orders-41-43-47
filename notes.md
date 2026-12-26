# Notes: cyclic projective planes of orders 41, 43, 47

## 1. Statement

Throughout, *n* = *q* is a prime, *v* = *q*² + *q* + 1, *k* = *q* + 1. A *planar difference set of
order q* in Z_v is a *k*-subset *D* such that every non-zero element of Z_v has exactly one
representation *a* − *b* with *a*, *b* ∈ *D*. Two such sets are *equivalent* if *E* = *tD* + *g* for a
unit *t* of Z_v and some *g* ∈ Z_v. The translates of *D* are the lines of a projective plane of
order *q* on the point set Z_v on which Z_v acts regularly, and every cyclic projective plane arises
in this way. The *Singer difference set* is {*i* : ω^i ∈ *W*}, where ω generates F_{q³}^* and *W* is a
2-dimensional F_q-subspace of F_{q³} (exponents are read modulo *v*); it gives PG(2, *q*).

**Theorem (computer-assisted).** For *q* ∈ {41, 43, 47}, every planar difference set of order *q* in
Z_v is equivalent to the Singer difference set. Hence every cyclic projective plane of order 41, 43
or 47 is Desarguesian.

"Hence" uses only the trivial direction (equivalent difference sets give isomorphic planes). The
converse, that a cyclic planar difference set generating a Desarguesian plane is equivalent to a
Singer set, is Proposition 5 of [HS] (see also [J]); it shows that the two formulations of the
theorem are equivalent, but is not needed for the proof.

**Corollary.** Every cyclic projective plane of order *n* < 53 is Desarguesian.

*Proof of the corollary.* For *n* < 41 this is the main theorem of [HS]; for *n* = 49 it is due to
Bruck [B] (as reported in [HS, Section 1]); for *n* = 41, 43, 47 it is the theorem above; the
remaining *n* < 53, namely 42, 44, 45, 46, 48, 50, 51, 52, are not prime powers and carry no cyclic
plane [G, BG]. ∎

## 2. Prior work and novelty

The conjecture "every finite cyclic projective plane is Desarguesian" [HS, Conjecture 1] splits
into (i) the order is a prime power, and (ii) for each prime power the cyclic plane is unique.

- (i) is verified for *n* < 2·10⁶ by Gordon [G] and for *n* < 2·10⁹ by Baumert–Gordon [BG]; Peluse
  [P] proved an asymptotic version. These works do not address (ii).
- (ii): Hall [H2] for *n* ∈ {2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 25, 27, 32}; Bruck [B] for 49, 64, 81;
  Law–Wong [LW] for 121, 256; Huang–Schmidt [HS] for all *n* < 41 (new: 17, 19, 23, 29, 31, 37) and
  for 121, 125, 128, 169, 256, 1024 (their Theorem 28 and abstract).
- Hande [Ha] (preprint, December 2026) proves (ii) for 25 further orders, all of the form *m*²
  (289 up to 37⁴). The method needs the classification for order *m* as input, and the paper states
  (Section 9, question 3): "On the small end, no such classification is known for
  *m* ∈ {41, 43, 47}". Its introduction also states that (ii) had not been extended beyond the
  orders of [HS] for seventeen years.

We found no source that settles (ii) for 41, 43 or 47. Besides the papers above we checked the
papers citing [HS] that we could find ([CLW], [J], and unrelated ones) and D. M. Gordon's public
list of recent computer/AI-assisted results on difference sets (as of 22 December 2026 it
contains [Ha] and no entry on these orders).

Why [HS] stops at 41: their fast searches for *n* = 23, 29, 31, 37 (Lemmas 23–27) use the images
of *D* in proper quotients of Z_v; *v* = 1723 is prime, so there is no proper quotient. This is our
reading; [HS] does not comment on it.

A remark that concerns the reductions below: [Ha, Remark 3.3] points out that the proof of
[HS, Lemma 12] overlooks a translation of order 3 when *q* ≡ 1 (mod 3). The same phenomenon occurs
here for *q* = 43 (three fixed points of *x* → *qx*); it is treated explicitly in Section 3 (N2).

## 3. Reductions (with proofs)

Let *D* be a planar difference set of order *q* in Z_v, *q* prime.

**N1 (multiplier).** By Hall's multiplier theorem [H1] (*q* is a multiplier of every cyclic planar
difference set of order *q*; we use it as quoted in [HS, Result 4]), *qD* = *D* + *h* for some *h*. Since
gcd(*k*, *v*) = gcd(*q*+1, *q*²+*q*+1) = 1, there is a unique *g* with Σ(*D*+*g*) = Σ*D* + *kg* = 0; then
*q*(*D*+*g*) is a translate of *D* with element sum 0, hence equals *D* + *g*. So, replacing *D* by a
translate, *qD* = *D*. (This is the planar case of [MR].)

*q*³ ≡ 1 (mod *v*) and *q* ≢ 1, so the orbits of *x* → *qx* on Z_v have size 1 or 3, and *D* is a union
of orbits. If *D* and *D* + *g* are both *q*-fixed, then *D* + *g* = *D* + *qg*; a planar difference set
is fixed by no non-zero translation, so (*q*−1)*g* = 0.

**N2 (fixed points).** *x* is fixed iff (*q*−1)*x* = 0, and gcd(*q*−1, *v*) = gcd(*q*−1, 3).

- *q* ≡ 2 (mod 3) (*q* = 41, 47): the only fixed point is 0. As *k* ≡ 0 (mod 3), 0 ∉ *D* and *D* is a
  union of *k*/3 orbits of size 3.
- *q* ≡ 1 (mod 3) (*q* = 43): 3 | *v*, the fixed points are 0, *w*, 2*w* with *w* = *v*/3. As *k* ≡ 2
  (mod 3), *D* contains exactly two of them. *D* + *w* is again *q*-fixed, and adding *w* permutes the
  three 2-subsets of {0, *w*, 2*w*} cyclically. So we may assume 0, *w* ∈ *D*, 2*w* ∉ *D*; *D* is then
  {0, *w*} together with (*k*−2)/3 orbits of size 3.

**N3 (a unit of D is moved to 1).** Let *H* be the group of all units of Z_v if *q* ≡ 2 (mod 3), and
the group of units *t* ≡ 1 (mod 3) if *q* ≡ 1 (mod 3). For *t* ∈ *H*, *tD* is *q*-fixed, and in the
second case *t*·0 = 0, *t*·*w* = *w*; so N1 and N2 are preserved.

- Case A1: *D* contains a unit *x* (with *x* ≡ 1 (mod 3) if 3 | *v*). Then *x*⁻¹*D* contains 1.
- Case A2 (only if 3 | *v*): *D* contains no unit ≡ 1 (mod 3) but a unit *x* ≡ 2 (mod 3). Then
  (2/*x*)*D* contains 2 and still contains no unit ≡ 1 (mod 3).
- Case B: *D* contains no unit.

For *v* = 1723 (prime) case B is empty by N2. In the other cases, case B and case A2 are simply
searched.

**Finite problem.** For each *q* and each case: find all unions *D* of orbits of *x* → *qx*, of the
shape given by N2 and containing the orbit of 1 (case A1), resp. the orbit of 2 and no unit
≡ 1 (mod 3) (case A2), resp. no unit (case B), such that *D* is a planar difference set.

**What uniqueness predicts.** If *S* is a *q*-fixed Singer set, the *q*-fixed sets equivalent to it
are the sets *tS* + *g* with *t* a unit and (*q*−1)*g* = 0. If the Singer class is the only class, the
solutions of the finite problem are exactly those sets *tS* + *g* that are in the normal form of
the case. `verify-solutions.py` computes this list directly: it has 14, 10, 14 members in case A1
for *q* = 41, 43, 47 and is empty in cases A2 and B.

## 4. The search

All programs use the same basic idea, implemented separately. The differences of a *q*-fixed set
form a *q*-invariant multiset, so the condition "every non-zero element is a difference exactly
once" is a condition on *classes* (orbits of *x* → *qx* on Z_v ∖ {0}): every class must be covered
exactly once. Adding one orbit to a partial set *S* covers the classes of the differences between
the new orbit and *S* and inside the new orbit; adding two orbits also covers the six classes of
the differences between them. A node of the search is a partial set *S* all of whose differences
are distinct. At a node one picks an uncovered class *c*; in any solution containing *S*, *c* is
covered either by one new orbit (against *S*, or internally) or by a pair of new orbits. Branching
over all these possibilities is exhaustive, and any choice of *c* is sound. Every program verifies
each complete set directly (all *v* − 1 differences occur) before recording it.

The programs:

| program | written | normalisation | branching and pruning |
|---|---|---|---|
| `mrv.cpp` | first | N1–N3, *v* prime only | class with fewest options; candidate orbits filtered at each node |
| `pdsO.cpp` | by a different agent, independently of `mrv` | N1–N3, *v* prime only | orbit-level exact cover: branch on the unordered pair of orbits of *D* covering a class |
| `pdx.cpp` | by a different agent from the written specification only, without access to the other code | N1–N3 (cases A1, A2, B) | exact cover as above, plus pruning by cliques in the pairwise-compatibility graph of the candidate orbits (details in `implementation-2/notes.md`) |
| `cyc.cpp` | successor of `mrv` (same author) | N1, N2 and the stronger normalisation of Section 5 | as `mrv`, plus tests for the stronger normalisation |

Folders: `cyc` is `implementation-1/`, `pdx` is `implementation-2/`, `pdsO` is
`order-41-third-check/`, `mrv` is `order-41-mrv/`.

Independence, stated precisely: `pdx` shares neither code nor normalisation-specific reasoning
with `cyc`; `pdsO` shares no code with `mrv`; `cyc` and `mrv` have a common origin and should be
counted as one line of development. All programs were written with AI assistance and run on the
same machine (Windows 11, g++ 16.1.0, MinGW-w64).

## 5. The stronger normalisation used by `cyc`

`cyc` was written to make orders 43–59 feasible and prunes symmetric copies much harder than N3.
Let *v* = *r*·*w* with *w* prime and gcd(*r*, *w*) = 1 (*q* = 43: *r* = 3, *w* = 631; *q* = 47: *r* = 37,
*w* = 61; for *v* prime take *r* = 1).

1. *Image vectors* (as in [HS, Lemmas 23–27]). Let *a_i* = |{*x* ∈ *D* : *x* ≡ *i* (mod *r*)}|. Then
   Σ*a_i* = *q*+1, Σ*a_i*² = *q* + *w*, Σ_i *a_i a_{i+g}* = *w* for *g* ≢ 0, and *a_{qi}* = *a_i*.
   `img.cpp` lists all such vectors: for (*q*, *r*) = (43, 3) the six permutations of
   (12, 13, 19); for (47, 37) there are 52 vectors, forming 5 orbits under the units of Z_37.
   Multiplying *D* by a unit (and, for *q* = 43, translating by a fixed point) permutes these
   vectors, so one may fix one representative per orbit: 1 configuration for *q* = 43, 5 for
   *q* = 47. As a control, for *v* = 553, *r* = 7 and *v* = 871, *r* = 13 the program reproduces the
   vectors of [HS, Lemmas 23, 24].
2. The group Γ of units *t* ≡ 1 (mod *r*) preserves the image vector and acts simply transitively
   on the elements *x* ≡ *i* (mod *r*) with *x* ≢ 0 (mod *w*). A residue *i* is chosen for which *D*
   must contain at least two orbits of such elements. Then one may assume that *D* contains
   *e*₀, the element ≡ *i* (mod *r*) and ≡ 1 (mod *w*).
3. *Minimum-ratio rule.* Number the orbits of such elements. For each such orbit *X* ⊂ *D* there is
   a normalised copy *D_X* of *D* in which *X* is moved to the orbit of *e*₀. Among these copies
   choose one for which the smallest index of a further such orbit is minimal, say *m*. In the
   chosen copy every ordered pair (*X*, *Y*) of such orbits has ratio *Y*/*X* (an element of Γ applied
   to *e*₀) of index ≥ *m*. This is a necessary condition for the chosen copy, it can be tested on
   partial sets, and at least one copy of every equivalence class satisfies it.

With this rule `cyc` finds about one set per equivalence class (1, 2, 1 sets for *q* = 41, 43, 47).
The proof of the theorem does not depend on this section: for each of the three orders there is a
complete search by a program using N1–N3 only (`pdx`; for 41 also `mrv`, `pdsO`).

## 6. Results

All searches below are complete: every part of every search has a completion record, re-counted
by `audit-complete.py`.

**Order 41, *v* = 1723.**

| program | parts | search nodes | sets found |
|---|---|---|---|
| `mrv` | 1658 root options (1574 searched, 84 rejected immediately as inconsistent) | 1.9·10⁸ | 14 |
| `pdsO` | 64 of 64 | 608,795,077 | 14 |
| `pdx` | A1: 1610 root options (161 chunks); B: empty | 6,248,174 | 14 |
| `cyc` | 80,383 root options | not totalled | 1 |

The three lists of 14 sets are identical and equal the list of all 14 sets *tS* containing 1
(*S* the 41-fixed Singer set, *t* a unit). One class.

**Order 43, *v* = 1893.**

| program | parts | search nodes | sets found |
|---|---|---|---|
| `pdx` | A1: 1717 root options (86 chunks); A2: 554 (28 chunks); B: root refuted | 1,601,885 | 10 (all in A1) |
| `cyc` | 1 configuration, 297 root options | not totalled | 2 |

The list of 10 sets equals the list of all normal-form sets of the Singer class. One class.

**Order 47, *v* = 2257.**

| program | parts | search nodes | sets found |
|---|---|---|---|
| `pdx` | A1: 2144 root options (536 chunks); B: root refuted | 34,723,938 (15,429 CPU s) | 14 |
| `cyc` | 5 configurations, 18,433 + 25,617 + 22,121 + 27,722 + 28,516 root options | not totalled | 1 (in configuration 3) |

The list of 14 sets equals the list of all normal-form sets of the Singer class. One class.

**Controls.** With the same programs and procedures: `pdx` and `cyc` give exactly one class, the
Singer class, for *q* = 23, 29, 31, 37, in agreement with [HS, Theorem 28]; `mrv`/`pdsO` reproduce
the known unique classes for the prime values *v* = 7, 13, 31, 73, 307, 757; `pdx` agrees with a
plain ordered depth-first search (`pds.cpp`) on *q* = 7, …, 31 set by set.

**Independent re-check of the output.** `verify-solutions.py` (no code shared with the above)
reads every recorded set from the run records and confirms: each is a planar difference set fixed
by *x* → *qx*; each is equivalent to a Singer set built from F_q[x]/(*x*³ + *x* + *c*); the lists of
`mrv`, `pdsO`, `pdx` equal the predicted lists of Section 3. Output: `ALL OK`.

## 7. Limitations and open ends

1. *No certificate of exhaustiveness.* The theorem rests on exhaustive searches by programs whose
   correctness is supported by cross-agreement and controls, not by a machine-checkable proof.
   The reductions of Section 3 are elementary and proved here; they are not formalised.
2. *Number of independent complete searches:* four programs in three independent lines for
   *q* = 41 (`mrv`/`cyc`, `pdsO`, `pdx`); two for *q* = 43 and *q* = 47 (`cyc`, `pdx`).
3. *A SAT-based check for q = 41 is incomplete.* An encoding with one variable per orbit and a
   lex-leader symmetry break, split into 573 cubes, was run for cubes 76–573 (no solution, as
   predicted: the Singer representative lies in cube 5) and stopped; cubes 1–75 were not run. It
   is not used as evidence. The encoding and the cube records are in `order-41-sat-partial/`.
4. *The stronger normalisation of Section 5* is used by one program only, and its justification is
   given here as a proof sketch. It is not needed for the theorem (Section 5, last paragraph).
5. *All computations ran on one machine* with one compiler. Hardware faults are covered only by
   the redundancy between programs.
6. *Orders 53 and 59 are open.* A `cyc` search for 53 was started (7,486 of 266,232 root options
   done) and stopped; nothing is claimed. Estimated tree sizes (Knuth's random-probe estimator):
   2–3.5·10¹⁰ nodes for 53, about 2–4·10¹¹ for 59. These are estimates.
7. *Possible consequence, not claimed here.* The method of [Ha] for orders *m*² needs the
   classification for order *m*; the theorem supplies this input for *m* = 41, 43, 47 (orders 1681,
   1849, 2209). Whether that method then goes through for these *m* has not been examined.

## 8. Reproduction

GCC (C++17) and Python 3. The drivers expect the executables to be named `*.exe` in the folder of
the driver and call `nice`. Finished parts are skipped on a rerun, so the included records must be
moved away to recompute. Commands for `cyc`, `pdx` and `pdsO` are in the [README](README.md).

- `pdx` (`implementation-2/`): about 14 CPU minutes for order 41, 3 for order 43, 4.3 CPU hours for
  order 47 on the machine used.
- `mrv` (`order-41-mrv/`, about 1.3 CPU hours): `g++ -O2 -o mrv.exe mrv.cpp`,
  `python driver.py 1723 41 1658 4 10`, then `cat run_1723/w_*.txt > all_1723.txt` and
  `python singer_check.py 1723 41 all_1723.txt`.
- `python verify-solutions.py` and `python audit-complete.py` (top folder) re-check the shipped
  records in a few seconds. They do not repeat the searches.

## 9. References

- [B] R. H. Bruck, Quadratic extensions of cyclic planes, Proc. Sympos. Appl. Math. 10, AMS, 1960, 15–44.
- [BG] L. D. Baumert, D. M. Gordon, On the existence of cyclic difference sets with small parameters,
  in: High Primes and Misdemeanours, Fields Inst. Commun. 41, AMS, 2004, 61–68. arXiv:math/0304502.
- [CLW] K. Y. Chan, H. F. Law, P. P. W. Wong, On polar ovals in abelian projective planes, Innov.
  Incidence Geom. 12 (2011), 35–48.
- [G] D. M. Gordon, The prime power conjecture is true for n < 2,000,000, Electron. J. Combin. 1 (1994).
- [H1] M. Hall, Jr., Cyclic projective planes, Duke Math. J. 14 (1947), 1079–1090.
- [H2] M. Hall, Jr., A survey of difference sets, Proc. Amer. Math. Soc. 7 (1956), 975–986.
- [Ha] S. Hande, Uniqueness of cyclic projective planes of order m² for twenty-five new values of m,
  preprint, Hexagon 2612.00998v1 (hexagon:2612.00998v1; this is not an arXiv number), December 2026,
  https://hexagonmath.org/pdf/2612.00998; code and data:
  https://github.com/square-order-planes/cyclic-planes-square-orders
- [HS] Y. Huang, B. Schmidt, Uniqueness of some cyclic projective planes, Des. Codes Cryptogr. 50
  (2009), 253–266. Statement numbers follow the author-hosted version,
  https://personal.ntu.edu.sg/bernhard/Publications/pub/Singer.pdf
- [J] D. Jungnickel, The isomorphism problem for abelian projective planes, Appl. Algebra Engrg.
  Comm. Comput. 19 (2008), 195–200.
- [LW] H. F. Law, P. P. W. Wong, On quadratic extensions of cyclic projective planes, in: Algebraic
  Geometry and Its Applications, World Scientific, 2008, 434–466.
- [MR] R. L. McFarland, B. F. Rice, Translates and multipliers of abelian difference sets, Proc.
  Amer. Math. Soc. 68 (1978), 375–379.
- [P] S. Peluse, An asymptotic version of the prime power conjecture for perfect difference sets,
  Math. Ann. 380 (2021). arXiv:2003.04929.

Sources read in the original for this note: [HS] (author version: abstract, Section 1, Result 4,
Proposition 5 and its proof, Result 11, Lemma 12, the summary before Theorem 28, Theorem 28,
references); [Ha] (abstract, Section 1, Remark 3.3, Section 9, references); [CLW] (introduction).
The attributions to [B], [H2], [LW] are taken from [HS] and [Ha]. We could not obtain the full texts
of [H1] and [MR]: Hall's multiplier theorem is used as quoted in [HS, Result 4], and [MR] is not
needed because the fixed translate is obtained directly in N1. [J], [G], [BG], [P] are cited for
statements quoted in [HS] and [Ha] and were not re-read in full.
