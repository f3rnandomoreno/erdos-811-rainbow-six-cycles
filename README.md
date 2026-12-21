# Rainbow six-cycles in completely balanced edge-colourings

**Fernando Moreno Ruiz · 21 December 2026**  
[Read the paper](rainbow.pdf) · [LaTeX source](rainbow.tex) · [Check the finite lemmas](verify.py) · [Erdős Problem 811](https://www.erdosproblems.com/811)

Every vertex of a complete graph on $6d+1$ vertices sees exactly $d$ edges of each of six colours. A rainbow six-cycle has six distinct vertices and uses each colour once. Count it once, up to rotation and reversal.

**Theorem.** For all sufficiently large even $d$, the minimum $r(d)$ over all such colourings satisfies

$$\frac{d^5}{100}\le r(d)\le 540d^5.$$

This answers the large-order six-cycle case of [Problem 11, pp. 68–69, in Erdős's 1990 article](https://lematematiche.dmi.unict.it/index.php/lematematiche/article/download/659/627/#page=8). It is a **partial result** for the general classification in Problem 811. The proof gives no explicit starting value of $d$. Odd $d$ is impossible since a colour class would be regular of odd degree on an odd number of vertices.

The contribution is the lower bound and a structural theorem for balanced six-colour graphons. The upper bound counts cycles in the [construction by OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/docs/research-results/erdos-tuza-rainbow-triangles/#exactly-balanced-colorings-with-few-rainbow-eulerian-subgraphs). Corollary 4 of the paper also determines the per-colour degree threshold $d(n,C_6)$ of [Axenovich and Clemen](https://arxiv.org/abs/2209.13867) for all sufficiently large orders.

## Why the power is five

A cycle must cross any cut an even number of times. If exactly three colours are used across a cut and the other three inside its parts, a rainbow six-cycle is impossible. Theorem 3 shows that this is the only balanced graphon obstruction, up to null sets. The proof studies the joint distributions of the colours seen from a few fixed rows towards one random point.

A finite colouring with few cycles must therefore lie close to that pattern. Exact balance and the odd order force exceptions. The finite count in Lemma 2 turns these into distinct simple rainbow cycles. The argument works at a scale where counting closed walks alone would lose information.

## Reproduce the proof computations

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
python3 -B audit_scores.py
python3 -B test_rejection.py
c++ -O3 -std=c++17 audit_hall.cpp -o audit-hall
./audit-hall
```

- [audit_scores.py](audit_scores.py) rechecks the supplied certificates with a separately written implementation, including ordered supports and a maximal-clique enumeration. It should finish with the types `[0, 1, 36, 656, 5905]` and a table of counts.
- [test_rejection.py](test_rejection.py) tries 13 deliberate corruptions in memory. All should be rejected.
- [audit_hall.cpp](audit_hall.cpp) uses tight Hall sets and maximal cliques. Use Clang or GCC with assertions enabled. The opposite-family test should print `84 x 84 survivors=0`. Removing the saturation condition of Lemma 11 as a control gives `116 x 116 survivors=16`. These survivors are local configurations.

## Small examples

```sh
python3 -B examples.py > counts.txt
diff -u examples.txt counts.txt
```

[examples.py](examples.py) builds one exactly balanced colouring for each of five even degrees and compares it with a perfect cut on one more vertex. It counts rainbow closed walks by inclusion–exclusion, removes those with repeated vertices and divides by 12. For $d=2$ it also enumerates the simple cycles directly. The [counts](examples.txt) describe the particular constructions. They play no role in the asymptotic proof.

To rebuild the paper from source, run `tectonic rainbow.tex` with the required TeX packages available.

## Provenance and status

Fernando Moreno Ruiz requested the research and directed its submission. OpenAI Codex and its AI agents developed the arguments, generated the certificates, implemented the checks, drafted the paper and performed adversarial reviews. Discovery used linear programming. Verification of the supplied certificates is exact. This is a computer-assisted research note for external scrutiny. It has no claimed human peer review or formal proof in a theorem prover.

For background see the [Erdős Problem a Day report](https://erdosproblemaday.com/report/811) and [the separate disjoint-triangles result of OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/results/erdos-tuza-rainbow-triangles/).
