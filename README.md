# Rounding, discrepancy and sparse strategies

Two preprints with exact examples and reproducible checks.

## [Nearly balanced colorings of uniform hypergraphs](near-balance/output/pdf/near-balance.pdf)

How many sets of the same odd size force one of the sets to have at least three more vertices of one color than the other, for every red–blue coloring?

For six sets, a nearly balanced coloring always exists. Seven sets suffice exactly when the common odd size is 3, 5, 9, 13, 15 or 21 modulo 24. The [classification](near-balance/README.md) treats all seven-set obstructions and gives some additional eight-set constructions. The [exact equal-color question](https://github.com/infinityscroll/positive-discrepancy) concerns a related requirement on different set sizes.

## [Sharp rounding bounds for covers, discrepancy and sparse strategies](rounding/output/pdf/multicover.pdf)

In a two-player zero-sum game, how much can it cost one player to use at most $k$ of $m$ actions? In the regime $\ln m=o(k)$ and $k=o(m)$, the paper gives a worst-case additional loss asymptotic to

$$\sqrt{\frac{\ln(m/k)}{2k}}.$$

The [reading guide](rounding/README.md) covers the other regimes and the connections with weighted multicover, discrepancy and sparse approximation.

For a small exact example, open [seven.html](rounding/seven.html) locally in a browser. A uniform distribution on all seven columns costs $3/7$ against every reply. Every pair of columns shares one losing row, so the cost rises to 1 even with unrestricted probabilities on those two columns. See [the finite design checks](rounding/checks/projective.py).

## Reproduce

Run from the repository root with a POSIX shell, Python 3.10+, a C++17 compiler and pdfLaTeX.

```sh
shasum -a 256 -c SHA256SUMS
sh near-balance/verify.sh
sh rounding/verify.sh
sh near-balance/build.sh
sh rounding/build.sh
```

The verification commands run the finite tests and compare their output with the stored logs. The [near-balance](near-balance/REVIEW.md) and [rounding](rounding/REVIEW.md) notes discuss which results require separate mathematical arguments. The proofs, code and exposition were developed with AI assistance. Independent peer review is outstanding.
