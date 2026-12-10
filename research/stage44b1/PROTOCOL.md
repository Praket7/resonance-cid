# Stage 44B.1 protocol: methodology selection, not performance qualification

Freeze Stage43 at e457dcb825a30454fa002c8df19669c454867eb3; no changes to its model, thresholds, data, or manuscript. This stage is a literature and mathematical integration with executable exact illustrative controls. No new field evidence, no tuning, no new independent benchmark claim. Stage44B.2–6 remain separate.

Primary sources: Pai & Smith (2022) DOI 10.3389/fbuil.2022.801583, sections Methodologies, Challenges, Case Studies, Methodology Maps, Discussion, Conclusion; Bertola, Pai & Smith (2021) DOI 10.1007/s13349-020-00454-9, sections 2.1.2, 2.2 and 3; Stage43 manuscript sections 2–5 and 7–8. Smith's correspondence motivates this work, but is not an endorsement. No private correspondence reproduced in the repository.

Predesign five exact controls:
1. Asymmetric systematic bias: true point 10, alternative 12, observation 12, error support [1,3]; uncorrected residual ranks wrong point; bounded membership selects true point; whole support sets overlap at 13. Quantile interval is not a physical support.
2. Correlated error: points (0,0) and (0,1), shared within each hypothesis error (t,t), t in [0,1]. Marginal boxes touch, actual joint sets are disjoint by contrast. No stage43 box collision claim for the joint contract.
3. Equal prior Gaussian point models 0 and 2, sigma 1: with observation 0 posterior favours 0, but densities have full support, no worst-case separation. Illustration only, not a BMU benchmark.
4. Two marginals each have acceptance probability 19/20. Independent joint acceptance 361/400, disjoint failure joint 9/10, perfectly coincident failures 19/20. Bonferroni (union bound) is dependence-agnostic, not a deterministic guarantee.
5. Four finite equally weighted models: H={(0,0),(0,1),(2,0),(2,1)}, D={(0,2),(0,2),(2,2),(2,2)}; actually use four instances per class, duplicated responses allowed. For row0, H and D both have values 0,2. For row1, H has 0,1 and D has 2; use zero errors. Compute entropy and disjointness on both rows. Supplementary example with 8 models: H row0 distinct 0..3, D row0 same 0..3, row1 H=0 and D=1, so entropy 2 vs 1 bit while only row1 guarantees class discrimination.

Exhaustive small rational interval endpoint membership checks and fail-closed policy validation, tests on all 2^6 declared interpretation readiness flag combinations, plus decision goals, three-valued status and unknown/out-of-contract cases. No quantitative superiority claims. Preserve all failed tests if any in a short log; reproduce final outputs with standard library. 
