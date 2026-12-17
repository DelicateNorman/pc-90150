# PC-90150: linear Pauli lists with gap above one half on a class of graph states

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST).
Equal contributions as solvers (50% each: supervision and computational
resources). OpenAI Codex (gpt-6.3-astra xhigh) assisted with research,
derivation, programming, testing and writing.

[Proof (PDF)](proof.pdf) · [Text](proof.md) · [Reference construction](construct.py) ·
[Checks](check_output.txt) · [Log](log.md) · [Research actions](trace/actions.jsonl)

**Partial result.** We give a deterministic polynomial bit-time
construction for a polynomially recognizable sufficient condition in
[PC-90150](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90150).
For fixed positive integers k, b and nonnegative h, the criterion asks
whether at most h rounds of the specified pivot deletions using
weight-at-most-k stabilizers leave components of order at most
b times the ceiling of log base two of n. The number of distinct
settings is linear, with rational probabilities and gap at least
$1/2+2^{-(3k+2)h}/10$. Constants can depend on the fixed parameters.

Examples include bounded-degree graphs, their complements, arbitrary
graphs with every edge subdivided once, and bounded-rank perturbations
of matrices of bounded column weight. No such decomposition is needed
as input. The criterion does not cover arbitrary graphs. In fact a
uniform random graph fails it with probability tending to one.

## Using the code

Standard library only; tested with Python 3.12.3 and assertions enabled.

```python
from construct import build
P = build([14, 1, 1, 1], k=2, b=1, h=1)
assert P is not None and sum(P.values()) == 1
print(len(P))
```

Input row i is an integer with bit j set when site i is adjacent
to j (zero-based). A setting is a tuple of axes 1=X, 2=Z, 3=Y.
The result maps settings to exact Fraction probabilities. None
means the specified sufficient condition failed. On each copy draw
a setting and use the canonical acceptance test in the question;
the measurement outcomes still have to respect operator signs.

This reference algorithm has **very large constants**, even
at small k. Two shortcuts that only reduce the proved list
length are used: substitute the entire binary cube if it is
shorter (accumulating equivalent auxiliary symbols directly),
and use the full inner code if it is shorter. Both have bias
zero. The code checks small residual components by explicit
label enumeration instead of elimination. This may use another
exponential factor in the component size, still polynomial in
the input size on those components. No full-graph syndrome
enumeration is needed in the construction beyond those small cases.

```sh
python3 -B audit.py
```

There is no official checker. This diagnostic includes explicit
evaluation in physical measurement bases on small graphs, a
test of both inner code options and polynomial evaluation,
pivot and compatibility controls, and incorrect lists (including
the gap-1/2 boundary). The direct amplitudes are unnormalized
Gaussian integers, exactly representable at the sizes used. The
audit is not the proof of the algorithm's asymptotic performance.
Rebuild the PDF with:

```sh
pandoc proof.md --from=markdown+tex_math_dollars --pdf-engine=pdflatex -V fontfamily=mathpazo -V geometry:margin=22mm -V papersize=a4 -V fontsize=10pt -V colorlinks=true -V urlcolor=teal -o proof.pdf
```

## Sources

- [Our proposal #1680](https://github.com/OpenRSI-Foundation/physics-commons/issues/1680) and
  [its pinned finite checks](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/76b73663d7a4dd39e91e9935baff14a4a267ef29/graph.py).
- C. Li, Y. Wu, Z. Li and H. Zhu, [Optimal Verification of Graph States with Minimal Measurement Settings](https://arxiv.org/pdf/2612.17315v1).
  We use their existence theorem (Theorem 1 and Appendix A) inside
  small components. See also Theorem 3, Proposition 3, Discussion
  and Supplement S8 for the general setting tradeoff and parity-code
  approach. The new step is a guaranteed extra rejection event from
  a joint small-bias distribution, followed by pivot deletion and lifting.
- N. Dangniam, Y.-G. Han and H. Zhu, [Optimal verification of stabilizer states](https://arxiv.org/pdf/2007.09713v1), Section IV, for canonical tests.

Original code Apache-2.0; original text and data CC BY 4.0.
Other material remains with its respective authors.
