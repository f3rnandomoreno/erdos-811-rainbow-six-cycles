# Rainbow six-cycles in completely balanced edge-colourings

**Fernando Moreno Ruiz · 21 December 2026**  
[Six-page quantitative proof](quantitative.pdf) · [Short source](quantitative.tex) · [Full paper](rainbow.pdf) · [LaTeX source](rainbow.tex) · [Check the finite lemmas](verify.py) · [Erdős Problem 811](https://www.erdosproblems.com/811)

Every vertex of a complete graph on $6d+1$ vertices sees exactly $d$ edges of each of six colours. A rainbow six-cycle has six distinct vertices and uses each colour once. Count it once, up to rotation and reversal.

**Theorem.** Let $r(d)$ be the minimum number of such cycles. For every even $d\ge 2$,

$$r(d)\le 162d^5-282d^4+222d^3-189d^2+66d<162d^5.$$

Our asymptotic lower bound is

$$\liminf_{d\to\infty,\ 2\mid d}\frac{r(d)}{d^5}\ge 9-\frac{3\sqrt{10}}{2}.$$

Odd $d$ is inadmissible by the handshake lemma. The lower bound has no explicit starting value. This is a **partial result** for the general classification in [Problem 811](https://www.erdosproblems.com/811). Erdős singled out the six-cycle question in [Problem 11, pp. 68–69, of his 1990 article](https://lematematiche.dmi.unict.it/index.php/lematematiche/article/download/659/627/#page=8).

## Prior work and scope of this revision

The [review of the first version](https://erdosproblemaday.com/submission/fw8h5u) pointed out two earlier solutions of the existence problem.

- [Samson Fraser, 8 December 2026](https://doi.org/10.5281/zenodo.24987537), [paper](https://zenodo.org/records/24987537/files/rainbow-hexagons.pdf), [Lean project](https://github.com/samsonmaximus/c6-proof). Theorems 1.1, 1.3 and 1.5 prove large-order existence, stability and the graphon characterization. Corollary 1.2 and Remark 11.1 treat the threshold at $n=6q+1$.
- [@woainiaki13 and contributors, OurGoldbachProofs](https://github.com/OurGoldbachProofs/erdos-811-rainbow-cycle), [merged 14 December 2026](https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/10880). This [pure-kernel Lean theorem](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/555dbd733cae9d68b1e7a3f973b1db120729a4dd/lean/Conjectures/Erdos/P811V2.lean) gives large-order existence. The [20 December survey](https://github.com/6l5uar/erdos-811/blob/v1.5.0/README.md) records both proofs.

Fraser's Theorem 3.1 gives a lower count through a chosen exceptional edge. Section 1 explains why summing over eligible endpoints already implies an order-$d^5$ lower bound. The [construction by OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/docs/research-results/erdos-tuza-rainbow-triangles/#exactly-balanced-colorings-with-few-rainbow-eulerian-subgraphs) gives an order-$d^5$ upper bound. We claim no priority for the exponent or the structure theorem.

The revision gives the constant $9-3\sqrt{10}/2=4.25658\ldots$, an explicit colouring with the displayed cycle count, and a separate proof of Fraser's graphon theorem. Corollary 4 records the per-colour degree threshold of [Axenovich and Clemen](https://arxiv.org/abs/2209.13867) for all sufficiently large orders, including the other five residue classes.

## Reading the quantitative argument

The [six-page version](quantitative.pdf) uses Fraser's stability theorem. Its two proof sections use exactly the same LaTeX files as the long version. To check the upper bound alone, go straight to pages 5–6. The construction is independent of all stability and graph limit results. For the lower bound see pages 1–4.

1. **Lower bound.** Read [Section 2](lower.tex) and the short deduction immediately after it in [rainbow.tex](rainbow.tex). A sequence with $O(d^5)$ cycles is close to a cut by Fraser's stability theorem. Counting both types of exceptional edge and bounding monochromatic walks by singular values yields the bound. The independent graphon argument in Sections 3–7 is optional for this route.
2. **Upper bound.** [The construction in Section 3](upper.tex) fixes the individual colours within the two palettes. An alternating sum restricts the orders of the six colours and gives the leading upper bound by hand. A block decomposition and two finite counts give the exact polynomial for this colouring.
3. **Alternative proof of structure.** A rainbow cycle crosses every cut evenly. A balanced graphon of zero rainbow density must put three colours across a balanced cut and the remaining three inside. Theorem 3 is proved again using joint laws at fixed rows. Section 4 identifies the dependencies and explains why support enumeration and column deletion preserve all possible laws.

## Reproduce the quantitative checks

Run in the repository directory with Python 3.10+ and a C++20 compiler.

```sh
python3 -B audit_lower.py
c++ -std=c++20 -O3 upper_audit.cpp -o /tmp/census
/tmp/census
python3 -B upper.py
python3 -B alternate.py
```

[Reference output](quantitative-checks.txt) covers the four commands above and the endgame check below.

[The lower-bound audit](audit_lower.py) tests the cancellation and the spectral inequality exactly for all 6 by 6 tables with two occurrences of each colour per row and column. It reduces the first colour by independent row and column permutations, then checks all 2,118 reduced tables and 1,025,112 choices of table and endpoint sets. The uniform error estimates are proved in the text. [The C++ census](upper_audit.cpp) closes four-edge paths, while [the Python census](upper.py) joins pairs of three-edge paths. Both must give cycle counts 1,824, 105,144, 935,784, 4,255,440 and 13,583,760 for $d=2,4,6,8,10$. [A third check](alternate.py) counts by triples of alternate vertices. It recovers the polynomial symbolically and also visits all 102,960 six-cycles of the first example, finding 1,824 rainbow cycles.

## Reproduce the graphon certificates

Use Python 3.10 or later in the repository directory. The main checker uses only the standard library and integer arithmetic. It runs offline.

```sh
python3 -B verify.py > actual.txt
diff -u expected.txt actual.txt
```

The program must exit successfully and end with `All finite checks passed.` The reference transcript is [expected.txt](expected.txt). No optimisation software is required. The four JSON files store explicit integer witnesses. The checker regenerates the support families and checks coverage and inequalities. Sections 4–8 of the paper give the mathematical reductions, encoding and verification rules.

| Paper | Check | Files |
| --- | --- | --- |
| Lemma 6 | 156 types, 24,450 maximal pairs, 26 remaining types | [scores.py](scores.py), [initial1.json](initial1.json), [initial2.json](initial2.json) |
| Lemma 7, Corollary 8 | Two four-row tests with 873 and 84 maximal bounds, and the five-cycle case | [four.py](four.py), [four.json](four.json) |
| Lemmas 10–11 | Matching and extension tests, including all 7,056 pairs of opposite exclusive configurations | [structure.py](structure.py), [verify.py](verify.py) |
| Lemma 12 | 11,676 maximal pairs across eight stages, five remaining types | [scores.py](scores.py), [last.json](last.json) |

The five final types are handled by the argument at the end of Section 7. The graph limit, measure-theoretic and finite counting arguments also require reading the paper.

## Optional independent checks

```sh
python3 -B audit_endgame.py
python3 -B audit_scores.py
python3 -B test_rejection.py
c++ -O3 -std=c++17 audit_hall.cpp -o audit-hall
./audit-hall
```

- [audit_endgame.py](audit_endgame.py) works directly with sets of colours and edges. It checks the eight saturation cases of Lemma 11, generates the five final masks and tests all $86^2$ and $76^2$ labelled support pairs in the two final cases. For the two triangles it finds 69 agreement and 12 reversal cases. For a perfect matching it finds two identity cases and four per transposition. It also checks 96 split colourings for Corollary 4, including direct cycle enumeration for $h=1$.
- [audit_scores.py](audit_scores.py) rechecks the supplied certificates with a separately written implementation, including ordered supports and a maximal-clique enumeration. It should finish with the types `[0, 1, 36, 656, 5905]` and a table of counts.
- [test_rejection.py](test_rejection.py) tries 13 deliberate corruptions in memory. All should be rejected.
- [audit_hall.cpp](audit_hall.cpp) uses tight Hall sets and maximal cliques. Use Clang or GCC with assertions enabled. The opposite-family test should print `84 x 84 survivors=0`. Removing the saturation condition of Lemma 11 as a control gives `116 x 116 survivors=16`. These survivors are local configurations.

## Small examples

```sh
python3 -B examples.py > counts.txt
diff -u examples.txt counts.txt
```

[examples.py](examples.py) builds a different exactly balanced colouring from the first version for each of five even degrees and compares it with a perfect cut on one more vertex. It counts rainbow closed walks by inclusion–exclusion, removes those with repeated vertices and divides by 12. For $d=2$ it also enumerates the simple cycles directly. The [counts](examples.txt) describe the particular constructions. They play no role in the asymptotic proof.

To rebuild the paper, keep [quantitative.tex](quantitative.tex), [rainbow.tex](rainbow.tex), [lower.tex](lower.tex) and [upper.tex](upper.tex) together and run `tectonic quantitative.tex` and `tectonic rainbow.tex` with the required TeX packages available.

## Provenance and status

Fernando Moreno Ruiz requested the research and directed its submission. OpenAI Codex and its AI agents developed the arguments, generated the certificates, implemented the checks, drafted the paper and performed adversarial reviews. Discovery used linear programming. Verification of the supplied certificates is exact. This is a computer-assisted research note for external scrutiny. It has no claimed human peer review or formal proof in a theorem prover.

For background see the [Erdős Problem a Day report](https://erdosproblemaday.com/report/811) and [the separate disjoint-triangles result of OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/results/erdos-tuza-rainbow-triangles/).
