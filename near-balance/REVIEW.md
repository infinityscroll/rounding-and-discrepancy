# Review notes for the near-balance manuscript

15 December 2026 · Sources and checks

## What is distinct

The previous project concerned perfect balance on every edge. The present proof of the correct order at zero slack is shorter but recovers only part of that work. Do not count that case as two independent discoveries. The strongest distinct claims here concern positive slack, the number of available vertices, and growing slack. The proofs in this package do not call the earlier manuscript or its code.

For fixed r, [Cherkashin and Petrov, section 4](https://mathsoc.spb.ru/prize/2022/5.pdf#page=6) give an upper bound of order at most (log log k)^(r+1). The new draft gives matching orders in terms of an interval of divisibility, and order log log X / log log log X for the maximum through X. The change is in the growth law and in the arithmetic characterization. The implicit upper constants may be very large. No improvement at a particular small size follows from that comparison.

[Alon, Kleitman, Pomerance, Saks and Seymour](https://math.dartmouth.edu/~carlp/alonetal.pdf) are the reference for the arithmetic of exact bisection. [Raigorodskii and Cherkashin, sections 7.3 and 7.4](https://doi.org/10.1070/RM9905) give the survey conjecture at zero slack and the broader property B_k problem. Do not attribute a named fixed-positive-slack conjecture to the survey.

[Gerbner and Vizer, pages 2–3](https://arxiv.org/pdf/2012.12638#page=2) define the prescribed-vertex parameter at slack zero or one. [Eppstein and Hirschberg, Theorem 1](https://arxiv.org/pdf/1512.06488#page=6) give explicit families in connection with majority queries. The new draft estimates the size of an unbalanceable family. It does not claim to solve the full majority algorithm problem. [Bernstein et al.](https://arxiv.org/abs/1611.01542) treat a related set splittability question with arbitrary parities. The exact theorem here requires every set to have odd cardinality.

The search covered property B_k, property C, odd uniformity, discrepancy, near balance, splittability, majority queries, the earlier conjectures and citing literature. No matching full theorem was located in the material examined. Literature searches and additional AI readings do not establish priority or constitute peer review.

## Where the proof could fail

1. In Lemma 2.1 the common block degree is chosen after finding a frequent denominator. The proof only needs one divisor to work on the given hypergraph. In the p-color argument different colors can be assigned different common counts. The last color is protected by the floor in Theorem 1.1.
2. In Lemma 3.2 the shared padding must be fixed across the alternatives for each matching. Pairwise independence is sufficient for variance. The total number of exceptional copies is independent of the number of types. This is what keeps the number of edges linear in the length of the system.
3. In Theorem 4.1 each external subset has its own comparison with modal blocks. It needs one common pad only within that comparison. The estimate Jq = o(N/B) uses B ≤ N^(1/4). The other regime uses a separate construction.
4. In Lemma 5.2 the replacement by zeros and ones is an inequality for the expectation of a convex function. It does not imply a general ordering of tail probabilities. The proof passes through two integer-valued hinge functions and loses a polynomial factor. The list of sample subsets is fixed before the coloring by a union bound on bounded integer populations.
5. In Theorem 8.1 one must complement all fractional coordinates together. Doing so one at a time would not preserve the row condition. The code enumerates full ranges, with simultaneous complementation only in the Python search.

## Evidence and limits

The executable checks cover 4,145 signed systems by modular rank plus integer kernel identities, 107,432 quota cases, 6,561 small matching assignments, 179,392 exact convexity comparisons, 348,652 floating-point diagnostics, and 120,625 moduli in the single-integer conversion. The Fano norm identities were also evaluated on 49,152 assignments with block imbalances in {−3,−1,1,3}. The two six-set enumerations are additional. Results and scopes are in the checks directory.

These computations check finite cases and leave the analytic argument to the proof.

## Revision of 15 December

The first draft gave examples in one direction. The new classification requires exact exclusion of every other seven-row basis. The relevant unit of analysis is a vertex of the half-coloring polytope. A pivot has an independent set of fractional columns even in the event of a tie. A tie would leave at most six and permit rounding by the hand proof. With seven fractional columns, all 128 choices must be excluded. Any candidate box can admit unrealizable rows, but no actual row is removed by its half-open interval test. Only after the cover test do we use independence and the arithmetic of the three bases.

[The set splittability problem, Section 4](https://arxiv.org/pdf/1611.01542) gives obstruction patterns for four sets of arbitrary parity. The authors label the converse in Statement 4.4 conjectural. Our assumptions differ. The exact result for three-element sets includes the classical Fano case. The paper proves nothing about all mixed-parity families. The eight-set extension covers some additional progressions, with 480 out of 4,620 odd classes still unclassified by these exact results.

The [companion multicover manuscript](../rounding/README.md) treats growing numbers of colors and worst-case covering costs. The [exact-bisection paper](https://github.com/infinityscroll/positive-discrepancy) is the related equal-color problem.
