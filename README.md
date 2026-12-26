# Cyclic projective planes of orders 41, 43 and 47 are Desarguesian

**Theorem (computer-assisted).** Every cyclic projective plane of order 41, 43 or 47 is Desarguesian. Equivalently, for
(n, v) = (41, 1723), (43, 1893), (47, 2257), every (v, n+1, 1) difference set in Z_v is equivalent to a Singer
difference set (equivalence: D ↦ tD + g with t a unit of Z_v and g ∈ Z_v).

The proof is an exhaustive computer search, carried out by programs written independently of each other
(four programs in three independent lines for order 41, two programs for orders 43 and 47). All of them find exactly
one equivalence class, and it is the Singer class. There is no machine-checkable certificate that the searches are
exhaustive; see [Limitations](#limitations). The reductions are proved in [`notes.md`](notes.md).

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed.

## Relation to known results

- Huang and Schmidt (Des. Codes Cryptogr. 50 (2009) 253–266) proved that every cyclic projective plane of order n is
  Desarguesian for all n < 41 and for n ∈ {121, 125, 128, 169, 256, 1024}. Before that: Hall (1956) for
  n ∈ {2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 25, 27, 32}, Bruck (1960) for n ∈ {49, 64, 81}, Law and Wong (2008) for n ∈ {121, 256}.
  So 41, 43, 47 were the three smallest open orders, and with them the statement holds for all n ≤ 49
  (42, 44, 45, 46, 48 are not prime powers, so there is no cyclic plane of these orders by Gordon 1994). The smallest open order is now 53.
- S. Hande, *Uniqueness of cyclic projective planes of order m² for twenty-five new values of m* (preprint,
  Hexagon 2612.00998v1, December 2026, [PDF](https://hexagonmath.org/pdf/2612.00998),
  [repository](https://github.com/square-order-planes/cyclic-planes-square-orders)) treats square orders m² and needs the
  classification for order m as input. Its closing remarks state that "no such classification is known for
  m ∈ {41, 43, 47}". The theorem above supplies this input; we have not carried out the square-order computation
  for 41², 43², 47² and make no claim about those orders.
- Literature searched: the papers above (texts read: the author-hosted version of Huang–Schmidt and the Hande preprint),
  web searches for later work on uniqueness of cyclic planes / planar cyclic difference sets, the papers citing
  Huang–Schmidt that we could find. MathSciNet was not available. We could not obtain the full texts of Hall (1947) and
  McFarland–Rice (1978); Hall's multiplier theorem is used as quoted in Huang–Schmidt (Result 4), and the fixed
  translate is derived directly in [`notes.md`](notes.md), Section 3.
- Existence questions are not touched: by Gordon (1994) and Baumert–Gordon (2004) a cyclic planar difference set of
  order n < 2·10⁹ exists only for prime powers n.

## Method

Throughout n = q is prime, v = q² + q + 1, and "orbit" means an orbit of x ↦ qx on Z_v (size 1 or 3, since q³ ≡ 1 mod v).

1. **Multiplier.** By Hall's multiplier theorem q is a multiplier of D, and some translate of D is fixed by x ↦ qx
   (McFarland–Rice). So D is a union of orbits, and two q-fixed sets D, D + g satisfy (q − 1)g = 0.
2. **Exact cover.** Every non-zero orbit of differences must be covered exactly once. Both main programs branch on an
   uncovered difference orbit and try every way of covering it (by adding one orbit, or two orbits, to the partial set).
3. **Normalization.** Multiplication by units of Z_v preserves q-fixed sets. Implementation 2 only uses the simplest
   consequence (D contains 1, or D contains 2 and no unit ≡ 1 mod 3, or D contains no unit at all; all three cases are
   searched). Implementation 1 uses a stronger normalization, described below.
4. **Classification.** Every solution is re-verified as a planar difference set by brute force, solutions are sorted
   into equivalence classes, and the classes are compared with a Singer set built from F_q[x]/(f), f an irreducible cubic.
   Implementation 2 also checks the converse: every normal form of the Singer class that the search should find is found.

### Implementation 1 (`implementation-1/`): image vectors and the least-ratio rule

Write v = r₁·w with w prime and gcd(r₁, w) = 1 (r₁ = 1 for v = 1723; r₁ = 3 for v = 1893 = 3·631; r₁ = 37 for v = 2257 = 37·61).

- *Image vectors* (as in Huang–Schmidt, Lemmas 23–27; numbering of the author-hosted version). a_i = |D ∩ (i + r₁Z)| satisfies Σ a_i = n + 1, has autocorrelation
  w at every non-zero shift, and is invariant under i ↦ qi. `img.cpp` lists all such vectors. Units of Z_{r₁} (and, when
  3 | r₁, translation by the q-fixed points) act on them; one representative a per orbit is fixed (`prep.py`, one
  configuration file per orbit: 1 for n = 43, 5 for n = 47).
- *Fixing one element.* The group Γ₀ = {t : t ≡ 1 mod r₁} preserves the image vector and acts regularly on the elements
  x ≡ i (mod r₁) that are prime to w. Call the orbits of such elements W-orbits. At most one element of the residue class
  i is not prime to w, so if a_i is large enough D contains at least two W-orbits, and one of them can be moved to the
  orbit of e₀ = CRT(i, 1).
- *Least-ratio rule.* Let Λ be the set of W-orbits of D. For X ∈ Λ let D_X be the image of D under the element of Γ₀
  moving X to e₀, and m(D_X) the least index of a W-orbit of D_X other than e₀. Choose X with m(D_X) minimal and replace D
  by D_X. Then for every ordered pair X ≠ Y in Λ the orbit Y/X has index ≥ m(D), because Y/X is a W-orbit ≠ e₀ of D_X.
  The search loops over the orbit Y₁ of index m(D) and rejects a partial set as soon as some ratio has smaller index.
  With this rule almost every equivalence class is produced only once.

### Implementation 2 (`implementation-2/`)

Written from the problem statement alone, without reading implementation 1. Normalization as in item 3 above, exact-cover
branching, and pruning by a compatibility graph on the candidate orbits (the missing orbits form a clique of known size).
The normalizations and prunings are stated with proofs in [`implementation-2/notes.md`](implementation-2/notes.md).

### Third check for order 41 (`order-41-third-check/`)

A separate program (`pdsO.cpp`) for prime v: all planar difference sets in Z_1723 fixed by the multiplier 41 and
containing 1, by exact cover on orbits, split into 64 parts.

## Results

| n | v | program | search space | solutions found | classes | Singer |
|---|---|---|---|---|---|---|
| 41 | 1723 | implementation 1 | 80,383 root options | 1 | 1 | yes |
| 41 | 1723 | implementation 2 | 1,610 root options, 6,248,174 nodes | 14 | 1 | yes |
| 41 | 1723 | third check | 64 parts, 608,795,077 nodes | 14 | 1 | – |
| 41 | 1723 | `order-41-mrv` | 1,658 root options, about 1.9·10⁸ nodes | 14 | 1 | yes |
| 43 | 1893 | implementation 1 | 297 root options | 2 | 1 | yes |
| 43 | 1893 | implementation 2 | 2,271 root options, 1,601,885 nodes | 10 | 1 | yes |
| 47 | 2257 | implementation 1 | 122,409 root options (5 configurations) | 1 | 1 | yes |
| 47 | 2257 | implementation 2 | 2,144 root options, 34,723,938 nodes | 14 | 1 | yes |

- The numbers of solutions differ between programs because the normalizations differ. For implementation 2 and the third
  check, 14, 10, 14 is exactly the number of sets of the Singer class in the respective normal form (checked by
  `implementation-2/classify.py`), so the count is what uniqueness predicts.
- The third check does not build a Singer set itself; its 14 sets form one class under multiplication by units.
- `order-41-mrv` is the first program written for order 41. Implementation 1 was developed from it, so the two count as
  one line of development; implementation 2 and the third check share no code with them or with each other.
  Of its 1,658 root options, 84 are rejected at once (the option cannot be added to the root set) and leave no
  completion line; they are listed in `order-41-mrv/rejected-root-options.txt`.
- Controls with the same programs and settings: n = 23, 29, 31, 37 (both implementations; known by Huang–Schmidt), each
  giving one class, the Singer class. Outputs are in `implementation-1/out/ctl_*.txt` and `implementation-2/result_*.txt`.
- Image vectors computed by `img.cpp` for v = 553 (mod 7) and v = 871 (mod 13) agree with Lemmas 23 and 24 of Huang–Schmidt.

## Checking the included records

```
python verify-solutions.py    # prints ALL OK
python audit-complete.py      # prints ALL COMPLETE ...
```

Both take a few seconds and do not repeat the searches. `verify-solutions.py` shares no code with the search programs
or their classification scripts. It reads every recorded set and checks that it is a planar difference set fixed by
x ↦ qx, that it is equivalent to a Singer set built from F_q[x]/(x³ + x + c), and that the lists found by
implementation 2, the third check and `order-41-mrv` are exactly the lists of all sets of the Singer class in the
respective normal form (14, 10, 14 sets). `audit-complete.py` re-counts the completion records: every root option,
chunk and part of every search is present.

## Limitations

- **No certificate of exhaustiveness.** The theorem rests on exhaustive searches. Their correctness is supported by the
  agreement of independently written programs and by the controls, not by a machine-checkable proof. Nothing is formalized.
- **Two complete searches for orders 43 and 47** (implementations 1 and 2). Order 41 has four, in three independent lines.
- **The SAT check for order 41 is incomplete.** A SAT encoding split into 573 cubes was run for cubes 76–573 (no
  solution there, as predicted: the Singer representative lies in cube 5) and then stopped. Cubes 1–75 were not run.
  It is not used as evidence; the encoding and cube records are in `order-41-sat-partial/`.
- **One machine, one compiler.** All searches ran on the same PC (Windows 11, g++ 16.1.0, MinGW-w64). Hardware or
  compiler faults are covered only by the redundancy between programs.
- **The stronger normalization of implementation 1** (image vectors, least-ratio rule) is used by that program only
  and is justified by the argument sketched below. The theorem does not depend on it: implementation 2 uses only the
  simple normalization, proved in [`notes.md`](notes.md), Section 3.
- **Orders 53 and 59 are open.** Nothing is claimed about them, nor about non-cyclic planes.

## Files

```
implementation-1/
  cyc.cpp        search program          img.cpp   image vectors
  prep.py        writes cfg/*.cfg        driver.py resumable parallel driver
  classify.py    equivalence classes and comparison with the Singer set
  cfg/           configurations (p1723 = order 41, n43_0, n47_0 … n47_4, controls)
  run_p1723/, run_n43_0/, run_n47_0 … run_n47_4/   raw outputs ("done j i" per root option, "sol …" per solution)
  out/           result_41.txt, result_43.txt, result_47.txt, image vectors, controls
implementation-2/
  pdx.cpp        search program          run.py    resumable chunked driver
  classify.py    verification and classification
  notes.md       normalizations and prunings with proofs
  run/<n>_<case>/   raw chunk outputs    sols_<n>.txt, result_<n>.txt
order-41-third-check/
  pdsO.cpp, worker.sh, merge.py, pdsO_1723_<k>of64.txt, merge-output.txt
order-41-mrv/
  mrv.cpp, driver.py, singer_check.py, run_1723/ (raw outputs), rejected-root-options.txt
order-41-sat-partial/
  enum_sat.py, check.py, singer_cube.py, cubes_1723_*.txt   (incomplete, not used as evidence)
notes.md              statement, prior work, reductions with proofs, results, limitations
verify-solutions.py   independent re-check of all recorded sets
audit-complete.py     re-count of the completion records
```

## Reproducing

GCC and Python 3. The drivers expect the executables to be named `*.exe` in the same folder and call `nice`.

```
cd implementation-2
g++ -O2 -o pdx.exe pdx.cpp
python run.py 47 B 1 1 && python run.py 47 A1 8 4      # order 47: about 4.3 CPU hours
python classify.py 47                                   # prints SEARCH COMPLETE … True and the classes
# order 41: cases A1, B (about 14 CPU minutes); order 43: cases A1, A2, B (about 3 CPU minutes)

cd ../implementation-1
g++ -O2 -o cyc.exe cyc.cpp && g++ -O2 -o img.exe img.cpp
python driver.py cfg/n43_0.cfg n43_0 8 50
python classify.py 1893 43 run_n43_0/b_*.txt
python driver.py cfg/p1723.cfg p1723 8 500 && python classify.py 1723 41 run_p1723/b_*.txt
for t in 0 1 2 3 4; do python driver.py cfg/n47_$t.cfg n47_$t 8 500; done
python classify.py 2257 47 run_n47_*/b_*.txt

cd ../order-41-third-check
g++ -O2 -o pdsO.exe pdsO.cpp
for w in 0 1 2 3; do sh worker.sh $w & done; wait      # 233 CPU hours on a heavily loaded machine
python merge.py 1723 64
```

Finished root options, chunks and parts are skipped on a rerun, so the included outputs must be moved away to recompute.

## References

- L. D. Baumert, D. M. Gordon, On the existence of cyclic difference sets with small parameters, Fields Inst. Commun. 41 (2004) 61–68.
- R. H. Bruck, Quadratic extensions of cyclic planes, Proc. Sympos. Appl. Math. 10 (1960) 15–44.
- D. M. Gordon, The prime power conjecture is true for n < 2,000,000, Electron. J. Combin. 1 (1994) R6.
- M. Hall, Jr., Cyclic projective planes, Duke Math. J. 14 (1947) 1079–1090.
- M. Hall, Jr., A survey of difference sets, Proc. Amer. Math. Soc. 7 (1956) 975–986.
- S. Hande, Uniqueness of cyclic projective planes of order m² for twenty-five new values of m, preprint,
  Hexagon 2612.00998v1 (December 2026), https://hexagonmath.org/pdf/2612.00998; code and data:
  https://github.com/square-order-planes/cyclic-planes-square-orders
- Y. Huang, B. Schmidt, Uniqueness of some cyclic projective planes, Des. Codes Cryptogr. 50 (2009) 253–266.
- H. F. Law, P. P. W. Wong, On quadratic extensions of cyclic projective planes, in: Algebraic Geometry and Its Applications, World Scientific (2008) 434–466.
- R. L. McFarland, B. F. Rice, Translates and multipliers of abelian difference sets, Proc. Amer. Math. Soc. 68 (1978) 375–379.
- J. Singer, A theorem in finite projective geometry and some applications to number theory, Trans. Amer. Math. Soc. 43 (1938) 377–385.

## License

Text and data: CC BY 4.0 (`LICENSE`). Code: MIT (`LICENSE-CODE`). How to cite: `CITATION.cff`.
