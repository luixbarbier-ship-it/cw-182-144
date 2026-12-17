# A nonexistence proof for CW(182,144)

**Luis Barbier (FRONTIER)** · 17 December 2026 · Preprint for review

A row of 182 entries in {0, 1, −1} with exactly 144 nonzero entries cannot be orthogonal to all of its nontrivial cyclic shifts. The proof covers both proper and improper circulant weighing matrices.

[Read the paper (PDF)](CW-182-144.pdf) · [Read the Markdown text](proof.md) · [Check the finite calculations](verify.py)

## Argument

The two characters of the order-two factor give two integer rows of length 91, each with entries of absolute value at most 2. A cyclotomic factorization and a small trace bound force each such row to be an outer product on the 7 by 13 grid. The only possible exception would have an entry of −3.

This leaves four classes up to affine transformations and global sign. When the two projected rows agree in parity, their positions of absolute value 2 must overlap. A ternary lift would require disjoint positions.

The paper gives the argument by hand, including the classification. It uses standard facts about cyclotomic fields.

## Reproduction

The optional checker needs Python 3.10 or later and only the standard library. Run it from this directory.

```sh
python3 -I -S verify.py
```

The program independently enumerates the two trace shells, tests the full norm equations, tries all 32 signed products of orbit representatives and reconstructs the possible rows by congruences. It checks all four affine orbits and all 104,832 relative alignments. Expected counts include 2,912 distinct rows with sum +12 and zero compatible pairs. The code checks the finite steps. The number-field argument is given in Section 2.

## Prior evidence

[Dan Gordon's corrected tables](https://dmgordon.org/circulant-weighing-matrices/) list the first member of the family of orders 182m at weight 144 as open. [Kishan Kumar, GSI-R-0005](https://generalised.si/research/circulant-weighing-matrices) previously reported a negative computation and explicitly left this pair unresolved. The paper credits this prior evidence. No claim of first observation is made.

## Methods and status

OpenAI Codex assisted FRONTIER with the mathematical derivation, implementation, independent computational checks and preparation of the manuscript. This preprint is offered for scrutiny. External review is pending. Corrections and earlier references are welcome.
