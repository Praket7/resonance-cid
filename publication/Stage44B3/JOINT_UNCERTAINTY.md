# Stage 44B.3 — Joint uncertainty and certified grouped acquisition

## Scope and motivation

Pai and Smith (2022), *Methodology Maps for Model-Based Sensor-Data Interpretation to Support Civil-Infrastructure Management*, DOI 10.3389/fbuil.2022.801583, motivate attention to model discrepancy and uncertainty dependence. Bertola, Pai and Smith (2021), DOI 10.1007/s13349-020-00454-9, provide closely related multiple-model-class measurement-design precedent. The Stage44B.1 literature review distinguishes interpretation of an individual observation from pre-acquisition worst-case discrimination. No new priority claim for support functions, set membership, LP, zonotopes, or implicit hitting sets follows from this stage.

The experiment extends the independently checked Stage44B.2 beam model without changing its nominal stiffnesses, common material variation, broad translational and rotational support ranges, damage classes, two static loads, or six benchmark acquisitions. It replaces only the error contract. It does not estimate physical covariance, infer the error structure from data, simulate multiplicative gain error, or extend the Stage43 nonlinear fixture model. The new solver addresses affine images of finite convex hulls with bounded additive joint errors. In the B2 application it handles the original nonlinear stiffness parameters through the exact compliance reformulation, not through linearization. General indeterminate frames and arbitrary nonlinear response families need new validated enclosures. All evidence is synthetic and all error supports are stipulated, not measured.

## 1. Deterministic joint uncertainty

For class c, let P_c be the exact compact transformed mechanical polytope, f_c its affine response, and define

    E_c = b_c + B_c [-1,1]^r_c + product_i [l_ci,u_ci].
    Y_c = f_c(P_c) + E_c.

The columns of B_c specify a low-rank shared additive error: one latent value affects every row in which its column is nonzero. The residual coordinates are independently admissible in a Cartesian box. Different classes may have different centers, columns and residual intervals. In the beam experiments their error descriptions are identical, but the latent parameter values of the two alternative hypotheses are independently admissible. Within a mechanical instance the latent values remain shared across every reading, including readings under different loads when the profile says so. This is a deterministic statement about support, not a distribution, covariance, or probabilistic independence. Repeated measurements do not receive independent latent values by default.

For row projection J and direction v in that space, write the equivalent full-space vector with zeros outside J. Exact error projection bounds are

    lower_E(v) = v^T b - sum_k |v^T B_k| + sum_i min(v_i l_i,v_i u_i)
    upper_E(v) = v^T b + sum_k |v^T B_k| + sum_i max(v_i l_i,v_i u_i).

Each extremum is attained: choose every latent sign according to the signed column projection and every residual endpoint independently. Asymmetry and class-specific centers are retained. A direction with
`min_{p in P_H} v^T f_H(p) + lower_EH(v) > max_{p in P_D} v^T f_D(p) + upper_ED(v)`
proves separation. For the exact affine mechanical reformulation these extrema occur at the declared transformed vertices. Both response sets are compact convex, so when disjoint a strict separating direction exists. This existence theorem does not imply that our floating-point proposer plus rational reconstruction is complete on arbitrary input.

For a checked collision, provide admissible original mechanical parameters p_H,p_D, joint latent vectors z_H,z_D, and one common selected observation y. Each coordinate must be in the intersection of the two residual intervals translated by its mechanical response and shared error offset. In particular a zero-width residual requires exact equality. An empty projection admits the empty observation; it never guarantees discrimination.

## 2. LP proposals and proof replay

The code expands the mechanical response vertices by latent-corner offsets, without expanding the residual box. Their convex hull is exactly the Minkowski sum of the affine mechanical image and the zonotope. A numerical LP proposes v using positive/negative parts with l1 norm at most 1 and the signed residual support penalty. The accepted gap is recomputed with exact fractions and the unexpanded support formula. Another LP proposes mechanical/latent convex weights maximizing common residual overlap slack. Reconstructed rational weights must be nonnegative and sum to one; candidate parameter and error coordinates are their convex combinations. An additional active-face rational elimination step recovers exact equality when rounding alone fails, especially for zero residual. All accepted collisions have explicit common readings; unsuccessful proposals return UNKNOWN, never an unsupported class decision. Fifty active-face reconstructions were accepted in the 517 main queries. Solver status and tolerances are not certificates.

The independent checker does not import the B3 production oracle or model wrapper. It uses B2's separate rational finite-element implementation, reconstructs the error columns from independently coded profile definitions, enumerates shared latent corners for directional extrema, checks original mechanical and latent points, and verifies residual membership in every selected coordinate. This supplies an independent implementation cross-check, not an independent human review.

## 3. Valid cuts when joint errors are shared

A collision on selected readings does not imply that every other reading can be chosen independently of the same latent values. Fix the actual certified p_H,p_D,z_H,z_D and compute their translated residual intervals I_Hi,I_Di for every catalog row, using the same latent values across the whole catalog. Let

    C = {i : I_Hi intersect I_Di is empty}.

Every row outside C has a common residual-compatible reading under that fixed witness. The independent residual product permits those coordinates to coexist with the *same* joint latent witness. Thus any acquisition whose row union misses C admits a real collision. If group g reads rows J_g, every separating design must select at least one group with J_g intersect C nonempty. The resulting finite hitting-set cut is necessary. The complement-of-colliding-projection no-good cut is weaker and valid by projection monotonicity; the implemented stronger cut uses the actual full-catalog fixed witness. If C is empty, all catalog readings can coincide, proving impossibility for that class pair. The argument does not hold for arbitrary correlated residuals unless their coupling is represented by explicit admissible joint latent coordinates or a different proof. Do not confuse C with a difference mask constructed from unconditioned marginal error intervals.

The lower bound is the minimum cost among all group masks satisfying all verified necessary cuts. Verified feasible designs, requiring separation for *every* damaged segment, give upper bounds. An unresolved search candidate is never excluded from the lower-bound relaxation just because its oracle failed. Equality of lower and upper bounds certifies finite-catalog global optimality, not an optimum over continuous sensor positions. Workload units are synthetic. Counts and workload are optimized separately; selected masks can differ.

## 4. Frozen comparison

Error rows have identical marginals under every profile: F [-0.03,0.05] mm, M [-0.04,0.06] mm (rotation scaled by 400 mm). Let A be .04 for F and .05 for M. Independent uses center .01 and residual [-A,A]. Common, opposing and calibration use center .005 and residual [-.005,.015]; one shared column per load (common), one per load with opposite sign for rotation (opposing), or one per reading type spanning both loads (calibration), with column magnitude A-.01. Perfect uses center .01, one column per load of magnitude A and exactly zero residual. These are hypothetical support shapes, not estimated sensor correlations.

All structured supports are subsets of their matching independent marginal box. Perfect is also a subset of common: use the same per-load latent z in the common model and choose its residual at each row equal to .005+.01*z, in [-.005,.015]. This proves the nesting exactly despite asymmetric residuals and corrects the tentative wording in the frozen protocol. Opposing and calibration are not assumed nested with common.

| profile | none | tip F defl. | tip F/M defl. | all F defl. | all F defl.+rot. | full F/M | total separated /54 |
|---|---:|---:|---:|---:|---:|---:|---:|
| independent | 0 | 0 | 0 | 0 | 1 | 1 | 2 |
| common | 0 | 0 | 0 | 1 | 6 | 9 | 16 |
| opposing | 0 | 0 | 0 | 1 | 6 | 9 | 16 |
| calibration | 0 | 0 | 0 | 1 | 6 | 9 | 16 |
| perfect | 0 | 0 | 0 | 9 | 9 | 9 | 27 |

Each cell counts certified pairs out of nine (across n=2,3,4); all other pairs were independently checked collisions, with no unknown. All 54 independent-profile outcomes match the frozen B2 broad_noisy outcomes exactly. Across 270 prescribed comparisons, there are 77 separations and 193 collisions. The comparisons share mechanical configurations and are not independent trials. Identical marginal uncertainty does not mean identical joint uncertainty; the structured contracts are more informative because they exclude combinations of errors that the independent box permits. The additional 14 or 25 separations per profile are not obtained by algorithmic superiority on the same full uncertainty set. They are conditional benefits of correctly specified joint support, with a valid matched conservative marginal-box control.

Across the 517 distinct main benchmark and design-query receipts there are 196 separations and 321 collisions, none unknown. The verifier checked 1,761 ordered containment/projection relationships and 536 distinct cached mechanical points, each with two independently solved static load cases. Of the 517 receipts, 247 are additional search queries. This is not an independent validation cohort.

## 5. Exact acquisition-design optima

One group reads displacement and scaled rotation at one node under one load, with group indices in load-major order. Force groups cost 2; moment groups cost 3. The catalog has 6, 8 or 10 groups. For every size, profile and objective, use a common full-catalog test, real witness cuts, and finite exact enumeration; search budget 40 candidate designs per objective. All 30 objectives closed: 24 globally optimal and six proven impossible.

| profile | n=2 count / workload | n=3 count / workload | n=4 count / workload |
|---|---|---|---|
| independent | impossible | impossible | impossible |
| common | 3 / 9 | 4 / 10 | 4 / 10 |
| opposing | 3 / 9 | 4 / 9 | 4 / 9 |
| calibration | 3 / 8 | 4 / 9 | 3 / 7 |
| perfect | 2 / 6 | 2 / 6 | 2 / 6 |

For example, the four-segment calibration contract attains workload 7 with F at nodes 0 and 2 and M at node 4 (zero-based; mask 517). The independent verifier re-evaluates all upper receipts for every site and independently enumerates all 13,440 mask/objective combinations to check lower bounds, including 491 cut references and 72 upper-proof references. These totals include repeated cuts or masks across objectives; they do not represent distinct nonlinear evaluations of every mask. An empty cut establishes full-catalog impossibility for each independent-box size. None of these results establishes a physical instrumentation cost.

## 6. Controls and remaining work

A three-coordinate toy problem with perfect common additive error, healthy response (0,0,0) and alternative (0,1,2), has overlapping marginal intervals on every coordinate but separable joint response on any two distinct coordinates. All eight masks were checked against exact continuous compatibility, and actual-witness cuts establish the two-row optimum. Separate hand cases cover opposite shared signs, repeated identical rows, empty projection, identical marginals with conservative independent-box collision, class-dependent asymmetric touching bounds, and a fractional exact latent at zero residual. Forced failed solver proposals produce UNKNOWN. Seeded controls compare 480 admissible mechanical/error points and signed projections against independent FE and latent-corner bounds, plus 75 explicit perfect-to-common latent embeddings. Invalid inputs, corrupted gap, latent, reading, cut and design receipts are rejected by tests.

A post-run two-segment exhaustive catalog check is retained separately from the frozen comparison. All 64 group masks, five profiles and two damage sites were directly evaluated: 640 receipts (259 separations, 381 collisions, no unknown), independently FE-checked, reproducing all ten design objectives. Some queries repeat the main run. This is an additional internal verification control, not a blind new dataset. All 41 new tests and all 160 combined targeted tests passed. The full isolated regression suite passed 1082 tests across 95 modules; the pre-existing untracked Stage11 checkpoint test was excluded.

Next: Stage44B.4 should implement fair reference RM, Bayesian model updating (including normalized class priors and specified shared errors), and EDMF (probability thresholds under explicit dependence assumptions). The deterministic support contracts here cannot be converted to Gaussian covariance without a separately declared stochastic experiment. Compare correctly specified and misspecified models at identical acquisition and information budgets. Report deterministic guarantee, inference risk, coverage, calibration and runtime separately. Stage44B.5 maps applicability and Stage44B.6 qualifies frozen models on new configurations. Human review, field calibration, and manuscript revision remain pending. Do not claim that correlated error assumptions hold on real structures or that this method universally outperforms other methodologies.
