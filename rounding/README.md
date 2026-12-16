# Sharp rounding bounds for covers, discrepancy and sparse strategies

Preprint · 15 December 2026 · [26-page manuscript](output/pdf/multicover.pdf) · [Play the seven-action example](seven.html) · [Prior work and proof checks](REVIEW.md)

## The cost of two choices

A player faces seven possible replies. Each of seven actions loses one point against three replies and nothing against the rest. Playing all seven equally costs 3/7 against every reply. Whatever two actions are chosen, a reply catches both. The loss jumps to one, even if the player picks the two probabilities freely. The draft proves that the extra 4/7 is the largest possible for any seven-by-seven loss matrix with entries in [0,1]. Proposition 7.5 gives the general formula for a whole family of sizes.

The main asymptotic claim concerns the worst additional loss when a player can put weight on only k of m actions in a zero-sum game. When ln m grows more slowly than k and k grows more slowly than m, the answer is asymptotic to √(ln(m/k)/(2k)). Free choice of the k probabilities and equal probabilities with repetitions have the same leading cost. The proof also treats smaller k, where this square-root expression alone can give the wrong answer. These are worst-case statements over games.

## Reading guide

| Pages | Main statement |
|---|---|
| 1–8 | Theorems 1.1–4.1. The worst cost of replacing fractions of sets with whole copies has a uniform asymptotic formula. Multiplicities are unrestricted. The rounding procedure is deterministic for rational data. |
| 8–11 | Theorem 5.1. Every variable keeps its prescribed mean. Every possible rounded outcome has controlled error in both directions. A distribution on at most n+1 outcomes suffices. |
| 11–13 | Theorem 6.1. For m rows of absolute mass at most k with entries in [−1,1], a binary entropy formula determines the leading worst imbalance. It also gives a bound for binary covering codes. |
| 13–17 | Theorems 7.1 and 7.2. An entropy formula for approximating any convex combination in a cube. The lower bound handles arbitrary real probabilities on k columns. Corollaries 7.3 and 7.4 give the game statement and the approach to loss one. |
| 17–19 | Proposition 7.5 and Corollary 7.6. Exact game and approximation errors at projective sizes, with equality characterized by a design condition. |
| 19–24 | The weighted set multicover gap as a limit of coloring thresholds. Exact least eventual period at fixed row count. |
| 24–26 | Rational final rounding and bibliography. |

The mathematical arguments need independent human review. The work used AI assistance with the proofs, code, literature review and writing.

## Reproduce

Run `sh verify.sh` to regenerate and compare the nine logs using Python 3.10+ with its standard library. Run `sh build.sh` with pdfLaTeX to build the manuscript. Open `seven.html` locally with the directory structure intact for working proof links.

The [covering implementation](checks/cover.py) rounds an explicitly supplied feasible solution with at most m positive entries. Supply a basic optimum to get a bound relative to the LP optimum. It takes integers or Python Fraction values. The caller is responsible for the LP. From this directory run

```python
from fractions import Fraction
from checks.cover import cover
A = [[int(i != j) for j in range(12)] for i in range(12)]
z = cover(A, [1]*12, [1]*12, [Fraction(1, 11)]*12, 1, search_to=8)
print(z, sum(z))
```

Here direct upward rounding costs 12 and the optional certificate search returns cost 6. The integral optimum is 2. This example illustrates the difference between a bound and an optimal solver.

| Check | What is exercised |
|---|---|
| [core](checks/core.log), [triangles](checks/triangles.log) | 5,184 projected Hessian checks, 543 partition and probability checks, 400 Sylvester cases, 110 floating-point rate checks and 1,374,114 three-row type vectors. |
| [directions](checks/directions.log), [pipage](checks/pipage.log) | Local derivative comparisons, row and box clipping, rational certificates and 50 seeded runs. |
| [moment](checks/moment.log), [reduction](checks/reduction.log), [cover](checks/cover.log) | Final rounding and integration. Synthetic parameters give 17, then 15, then zero fractional entries and feasible cost 14. |
| [signs](checks/signs.log) | Exact tilt comparisons, 23,250 signed chord checks, 3,840 fixed-count checks and 4,752 weighted subset cases. |
| [projective](checks/projective.log) | Enumerated 10,822 nonempty supports across four finite games. Also checked 96 seeded examples of the greedy upper bound, strict boundary behavior and two explicit examples. |

The code checks ingredients of the extensions. It does not implement the general ellipsoid decomposition, all sparse approximation algorithms or the full proof of any asymptotic. The covering proof permits 4m²³ full steps and uses ln(m/k) ≥ 1002 as an explicit sufficient threshold. It is a theoretical polynomial bound. Full-size instances of that branch have not been run.
