# Nearly balanced colorings of uniform hypergraphs

**Preprint · 15 December 2026**
[Read the 21-page manuscript](output/pdf/near-balance.pdf) · [Review and literature notes](REVIEW.md) · [Verification output](checks/verification.log)

How many sets of the same odd size are needed to force at least one to have three more red than blue vertices, or vice versa, in every coloring?

Take L = t! and let t grow. At size 2L + 1 the answer grows without bound. At size 2L + 3 the answer is exactly seven. The first claim follows from the arithmetic lower bound. The second has a proof by hand and two exhaustive checks of the six-set lower bound. This example illustrates why knowing the parity or approximate size of the sets is insufficient.

## Exact thresholds

Seven sets are necessary and sufficient precisely for odd sizes in the classes 3, 5, 9, 13, 15 and 21 modulo 24. The proof classifies the incidence patterns of every unbalanceable family of seven odd sets, without assuming equal sizes. For instance at size 21 there are three possibilities up to relabeling and isolated vertices. Their unions have 36, 37 and 49 points.

The two eight-set constructions extend the exact answer to 4,140 of the 4,620 odd residue classes modulo 9,240. That is 69/77, or about 89.6%. The other classes still require at least eight. No upper bound of eight is claimed for those classes. See [residue counts](checks/density.log).

## Reading guide

| Result | Location | What the argument establishes if correct |
| --- | --- | --- |
| Fixed slack | Theorem 1.1, pp. 1–5 | Matching upper and lower orders for any number of colors. The arithmetic input is the first integer that divides no admissible common count for the first p−1 colors. |
| Prescribed vertex count | Theorem 4.1, pp. 5–7 | Matching order for two colors for every ground set size, including the range where an obstruction is impossible. |
| Growing slack | Theorem 5.1, pp. 8–11 | A bound on the logarithm of the minimum to additive error O(log(r+2)) for all k and r. The constants are absolute. |
| One-integer formula | Corollary 6.1, p. 12 | Replaces the search over intervals by one multiple and its distance from the allowed counts. |
| Variation at fixed first missing divisor | Corollary 7.1, pp. 12–13 | Examples with exponential and polynomial costs at the same r and same first divisor. These are existence results and require extremely large k. |
| Six or fewer | Theorem 8.1, pp. 13–15 | Every six odd sets can be balanced. A proof by hand also gives two families where seven suffice. |
| Seven odd sets | Theorem 9.1 and Corollary 9.2, pp. 15–17 | Complete classification, including the minimum number of vertices. The converse uses a short computation. |
| Eight sets | Theorem 10.1, pp. 17–18 | Direct constructions. The lower bound uses Theorem 9.1. |

The fixed-slack theorem uses no unpublished dependencies. The paper makes no exact claim for general k, no leading-constant claim for the upper bound and no priority claim. It awaits external review. AI assisted with the mathematics, writing, code and checks.

## Reproduce

From the directory containing this file, run these commands with a POSIX shell, Python 3.10 or later, a C++17 compiler such as Clang or GCC, and a LaTeX installation with pdfLaTeX. No Python packages are needed.

```sh
sh build.sh
sh verify.sh
python3 -B checks/density.py 21
python3 -B checks/density.py 23
python3 -B checks/fano.py 243
python3 -B checks/fano.py 245
```

The two density commands show the threshold and union sizes or the eight-set construction parameters. The last two commands print explicit examples in JSON. Every edge is a list of disjoint half-open intervals of zero-based vertex indices. See [example 243](checks/example-243.json) and [example 245](checks/example-245.json). For instance an interval [0, 81] means the 81 integers 0 through 80.

The verification script compares each fresh output against the saved logs. The exhaustive six-set checks use the reduction in Appendix A. The C++ program enumerates all sorted coordinate tuples for each possible denominator. The Python implementation removes common factors, uses simultaneous complementation symmetry and searches covers in a different order. The two programs use different counts and agree on the conclusion. The analytic theorems do not rely on a finite extrapolation.

## The finite step in Theorem 9.1

Appendix B includes the entire [Python checker](checks/boxes.py) in the PDF. It has no inputs and ends with zero unresolved boxes at denominator 64. Four levels use a total of 2,984 boxes. A separate [C++ verifier](checks/seven.cpp) searches rational coordinates independently using determinants. The final 40 vectors count distinct denominators separately. They represent only two patterns up to simultaneous complementation. The [eight-set checks](checks/eight.py) verify the algebra and directly search the block imbalances on 14 examples. No computation of the correct answer for every size is claimed.
