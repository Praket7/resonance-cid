# RESONANCE-CID

**Certified measurement design for structural discrimination**

[Research manuscript](docs/Research%20manuscript.pdf) · [Interactive research explorer](https://praket7.github.io/resonance-cid/) · [Reproduce the experiments](Reproduction.md) · [Research notes](Research%20notes/)

![Hell Bridge Test Arena, a full-scale steel truss research structure in Norway](docs/assets/hell-bridge.jpg)

*Hell Bridge Test Arena, a measured-data source in the earlier RESONANCE vibration studies. Photograph: Svendsen et al., J Civil Struct Health Monit 12, 101–115 (2022), [Figure 1](https://doi.org/10.1007/s13349-021-00530-8), CC BY 4.0. The static certificate experiments below use synthetic structures, not this bridge.*

## Why this problem matters

A bridge can deflect more than expected because a structural member has lost stiffness, or because its supports behave differently from the supports in the model. A good fit to the measured displacement doesn't necessarily tell us which explanation is right. RESONANCE-CID investigates whether a particular set of measurements can distinguish those possibilities, even when the actual stiffness and measurement errors are not known exactly.

The approach uses the equations of mechanical equilibrium to build two kinds of evidence: a verified separation of the admitted response sets, or a pair of actual model instances that produce a common reading. The second kind of evidence matters just as much as the first. It identifies a measurement system that cannot guarantee discrimination, and tells the acquisition-design algorithm something about the measurements it still needs.

![From mechanical uncertainty to a certified acquisition design](docs/assets/method.svg)

## What the experiments establish

The December 2026 research draft covers compliant fixtures, uncertain beam supports, correlated measurement errors and static truss/frame models. The latest experiment froze the revised certificate engine before generating new observations for two different synthetic structures.

![Full acquisition and sparse acquisition outcomes](docs/assets/results.svg)

| Fresh nonlinear qualification | Result |
| --- | ---: |
| Structural pair and design queries resolved | 151 / 151 |
| Observation-level class queries resolved | 832 / 832 |
| Exact finite acquisition-design optima | 8 / 8 |
| Correct full-acquisition in-domain decisions | 80 / 80 |
| Correct sparse-acquisition in-domain decisions | 32 / 80 |
| Wrong sparse-acquisition issued decisions | 0 |

Both residual-minimization reference methods also correctly classified all 80 full-acquisition observations. CID offers exact conditional certificates and explicit abstention, not universal predictive superiority. The sparse cases, which include genuine ambiguity, illustrate why coverage and error should be reported separately.

The original nonlinear experiment left 158 of 233 structural queries unresolved. The development replay closes those queries using a tighter quadratic enclosure and one separately verified polynomial proof. The original failure is preserved, and the recovery is not described as independent qualification.

## Read the work

| Document | Contents |
| --- | --- |
| [Research manuscript](docs/Research%20manuscript.pdf) | Theory, experimental design, results and limitations |
| [Qualification and recovery](Research%20notes/Qualification%20and%20recovery.md) | Frozen prospective results and the original failure/recovery |
| [Applicability maps](Research%20notes/Applicability%20maps.md) | Where measurement uncertainty and acquisition change the conclusion |
| [Literature and methods](Research%20notes/Literature%20and%20methods.md) | Position relative to established approaches |
| [Reproduction](Reproduction.md) | Run the exact checkers and selected regression tests |
| [Data and image credits](Data%20and%20image%20credits.md) | Source DOI links, attribution and redistribution boundary |

## Repository layout

The public repository includes the synthetic experiment source, frozen receipts, independent verifiers and targeted tests. Historical experiment directories retain their original module names to keep imports and receipt provenance intact. The original private project contains additional vibration-data development and internal correspondence; those materials are not necessary for reproducing the static qualification and are not included here.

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

This is research software, not a bridge safety or inspection system. The admitted stiffness and error bounds are stipulated, the prospective configurations are internally designed synthetic models, and independent human technical review and physical calibration remain outstanding. The manuscript has not been peer reviewed or accepted. Generative AI was used substantially in research development, software, analysis and writing; the human author must independently review and approve the work before submission.

Research project by Praket Gauri. Cite the repository version and manuscript date. Public visibility does not grant an additional code license; third-party material retains its stated terms.
