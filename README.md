# RESONANCE: CID

**Certified measurement design for structural discrimination**

[Research manuscript](docs/Research%20manuscript.pdf) · [Interactive research explorer](https://praket7.github.io/resonance-cid/) · [Reproduce the experiments](Reproduction.md) · [Research notes](Research%20notes/)

![Hell Bridge Test Arena, a steel truss research structure at full scale in Norway](docs/assets/hell-bridge.jpg)

*Hell Bridge Test Arena, a source of measurements in the earlier RESONANCE vibration studies. Photograph from Svendsen et al., J Civil Struct Health Monit 12, pages 101 to 115 (2022), [Figure 1](https://doi.org/10.1007/s13349-021-00530-8), CC BY 4.0. The static certificate experiments below use synthetic structures, not this bridge.*

## Why this problem matters

A bridge that deflects more than expected might have a damaged member, but its supports might also be more flexible than the model assumes. Both explanations can fit the same measured displacement. CID studies which measurements are needed to distinguish them when stiffness and measurement error are only known within bounds.

Mechanical equilibrium determines the possible readings for each structural class. CID looks for a verified separation of those sets or an actual pair of structures with a shared reading. A shared reading is useful in its own right because it shows where the measurement design is insufficient. The witness can then constrain the choice of additional measurements. When neither conclusion can be proved, the query remains unresolved.

![From mechanical uncertainty to a certified acquisition design](docs/assets/method.svg)

## What the experiments establish

The December 2026 research draft covers compliant fixtures, uncertain beam supports, correlated measurement errors and static models of trusses and frames. The latest experiment froze the revised certificate engine before generating new observations for two different synthetic structures.

![Full acquisition and sparse acquisition outcomes](docs/assets/results.svg)

| Fresh nonlinear qualification | Result |
| --- | ---: |
| Structural pair and design queries resolved | 151 of 151 |
| Class queries for individual observations resolved | 832 of 832 |
| Exact optima for finite acquisition designs | 8 of 8 |
| Correct decisions with full acquisition within the admitted domain | 80 of 80 |
| Correct decisions with sparse acquisition within the admitted domain | 32 of 80 |
| Wrong decisions issued with sparse acquisition | 0 |

Both residual minimization reference methods also correctly classified all 80 observations with full acquisition. CID offers exact conditional certificates and explicit abstention, not universal predictive superiority. The sparse cases, which include genuine ambiguity, illustrate why coverage and error should be reported separately.

The original nonlinear experiment left 158 of 233 structural queries unresolved. The development replay closes those queries using a tighter quadratic enclosure and one separately verified polynomial proof. The original failure is preserved, and the recovery is not described as independent qualification.

## Comparing the mathematical bounds

The first nonlinear experiment left 158 structural queries unresolved. The later engine used tighter bounds and a larger search budget, so a separate comparison tests the bounds under the same limit of 15 nodes per query.

![Comparison under an equal node allowance](docs/assets/ablation.svg)

Both quadratic variants resolve all 72 queries, while the linear variant resolves 58. The quadratic variants also visit fewer nodes. The directional bound does not improve the results beyond the rowwise bound in these cases. The [comparison report](Research%20notes/Equal%20budget%20comparison.md) explains the design and limitations.

## Read the work

| Document | Contents |
| --- | --- |
| [Research manuscript](docs/Research%20manuscript.pdf) | Theory, experimental design, results and limitations |
| [Qualification and recovery](Research%20notes/Qualification%20and%20recovery.md) | Frozen prospective results and the original failure and recovery |
| [Applicability maps](Research%20notes/Applicability%20maps.md) | Where measurement uncertainty and acquisition change the conclusion |
| [Literature and methods](Research%20notes/Literature%20and%20methods.md) | Position relative to established approaches |
| [Reproduction](Reproduction.md) | Run the exact checkers and selected regression tests |
| [Data and image credits](Data%20and%20image%20credits.md) | Source DOI links, attribution and redistribution boundary |

## Repository layout

The public repository includes the synthetic experiment source, frozen receipts, independent verifiers and targeted tests. The original experiment versions remain in Git history. Current Python source is formatted for readability, and the experimental receipts retain their original contents. The original private project contains additional development involving vibration data and internal correspondence. Those materials are not necessary for reproducing the static qualification and are not included here.

```text
docs/              Research page, figures and manuscript
Research notes/    Readable research reports
research/          Frozen synthetic experiments and proof engine
publication/       Original reports and revised manuscript source
tests/             Selected synthetic regression tests
examples/          Small runnable introduction
tools/             Public package verification
```

## Scope and authorship

This is research software, not a bridge safety or inspection system. The research is at an early stage and has not undergone physical qualification.

Research project by Praket Gauri. The manuscript remains a draft for technical review. ChatGPT assisted substantially with research development, software and writing. Author review and approval are pending. Cite the repository version and manuscript date. Public visibility does not grant an additional code license. Material from other sources retains its stated terms.
