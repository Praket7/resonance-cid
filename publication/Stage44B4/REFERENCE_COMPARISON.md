# Stage 44B.4 — Matched reference-method comparison

## Scope, sources and freeze

The earlier Stage43, 44B.1–3 files remain unchanged. Protocol commit: 7571d7e36fbb1448b99e60450d86f1d1651194a4. This study compares inference and deterministic discrimination under the same previously declared synthetic beam family; it is not independent new-geometry qualification or a field experiment.

References:
- Pai, S.G.S. and Smith, I.F.C. (2022), Methodology Maps for Model-Based Sensor-Data Interpretation to Support Civil-Infrastructure Management, Frontiers in Built Environment 8:801583, DOI 10.3389/fbuil.2022.801583. Full text previously inspected during B1; fresh search verified metadata and comparison context, but fresh full-text publisher fetch failed.
- Bertola, N.J., Pai, S.G.S. and Smith, I.F.C. (2021), A methodology to design measurement systems when multiple model classes are plausible, J Civil Struct Health Monit 11:315–336, DOI 10.1007/s13349-020-00454-9. Publisher HTML §2.1.2 equations 1–4 verified for residual convention, probability thresholds, Šidák adjustment, shortest intervals and candidate retention.

These are reference implementations of the relevant mathematical principles, not a reproduction of the publications' full-scale case studies or the MeDIUM software. Continuous least squares, exact bounded-density evaluation, the class decision wrapper, dependence-safe Bonferroni, joint threshold variant and CID comparison are specified here. No novelty claim follows merely from implementing these methods.

## 1. Methods and information parity

All methods observe the same selected readings of the B2 mechanical response and use the same allowed structural/support parameters. There is no fitted training set. The Gaussian law and bounded stochastic law are separate declared models; deterministic supports do not imply a probability distribution. For the matched arm, the Gaussian distribution is a shared latent normal plus independent residual normal with the same mean and covariance as the declared uniform-latent/residual law. For the naive arm, the error model is zero-centered and independent, with true marginal variance for Gaussian and true marginal half-width for bounded (therefore also a misspecified marginal density shape when the true marginal is a convolution). No different acquisition budget or truth leakage is permitted.

RM minimizes (y-f-b)^T Sigma^-1 (y-f-b). Grid RM evaluates all grid instances. Continuous RM transforms to the exact affine compliance parameter polytope, enumerates active faces and checks numerical feasibility and convex first-order conditions over all vertices; rank-deficient cases can have multiple minimizers. For bounded noise this is moment-weighted residual fitting, not the exact maximum likelihood estimator. RM has no probability-based rejection rule.

BMU uses normalized binary class priors H=1/2 and D=1/2, split uniformly among damaged sites, with equal within-site grid weights. Full Gaussian log density includes the log determinant. For the bounded law, each measurement depends on at most one shared latent; conditional on the latents, residual densities are uniform. Integrating the allowable interval for each independent latent yields a product of intersection lengths divided by two, multiplied by the independent residual-density constants. Numerical likelihood calculations are supplemented with exact rational evaluation near support boundaries. Zero evidence rejects rather than normalizing impossible observations. Posterior class confidence at least .95 issues a label; a forced MAP diagnostic is reported separately. Equal-tail heldout intervals are for the noiseless response, not future noisy observations. The bias-prior sensitivity integrates five common additive shifts with equal prior weights, rather than optimizing the shift per evaluation case.

EDMF evaluates the residual f-y in the sign-reversed observation-minus-prediction convention. Gaussian shortest symmetric intervals follow normal quantiles; for uniform/convolved uniform errors the central shortest interval is computed analytically. Sidak thresholds use phi^(1/m), Bonferroni uses 1-(1-phi)/m, with phi=.95. The joint variant uses a Gaussian chi-square ellipsoid or the image of a shrunken latent/residual product set, the latter having at least the stipulated continuous latent probability. The joint variant is not presented as the published EDMF equation. A class is issued only if all surviving instances have one binary label; empty candidate sets reject. Population weights within each class are equal, and cross-class candidate averaging conditions the normalized original class prior on survival. Marginal simultaneous probability requires the stipulated assumptions; Bonferroni does not assume independent readings. Finite population coverage is distinct from residual threshold coverage.

CID evaluates continuous membership in each admitted class by exact rational separating directions or verified original mechanical and joint-error witnesses. Only an admitted observation with at least one compatible class and no possible opposite binary class is labeled. Unknowns remain possible; all excluded means rejection. Bounded conclusions are exact conditional on the declared support. Gaussian CID uses a Bonferroni-bounded latent/residual normal region with outward rational rounding; the target .95 refers to the specified unrounded continuous Gaussian law, not a full support or a field guarantee. Rounding observations to 1e-9 mm slightly changes that stochastic law. The actual rounded observations are checked exactly against the stated finite support. CID_outer_box discards joint dependencies while keeping true bounded marginal ranges. CID heldout intervals are conservative class-conditional outer bounds, not tightened by the acquired observation; they are intentionally broader than calibrated probabilistic intervals. No CID point estimator or Brier score is fabricated.

## 2. Evaluation population and metrics

Three beam sizes x three error profiles x two distributions x 24 episodes = 432 truth-known episodes. Each group comprises eight grid instances, eight interior instances, four edge instances, and four outside-domain instances, balanced by binary label. The same observations are reused across three measurement subsets and two assumption arms, yielding 1,296 acquisition instances, 2,592 acquisition/assumption instances and 26,568 method evaluation records. Per family there are 180 in-domain and 36 outside-domain episodes for each acquisition; the latter labels are descriptive, not admitted. The grid5 population is 125 healthy and 625 per damaged site; grid3 is a predeclared resolution sensitivity, not chosen using evaluation data. The benchmark intentionally includes grid, interior and edge strata; it is not a random draw exclusively from the discrete BMU prior, and the bounded truth draws use discrete rational approximations to uniform sampling. The Gaussian truth is rounded for rational checking. It would be inappropriate to interpret calibration metrics as a general guarantee or the balanced sample prevalence as a field prevalence.

Row-level records retain truth, observations, method decisions, posterior, class sets, candidate sizes, parameter estimates/ranges, withheld predictions, timings, evaluation counts and CID receipts. metrics_cells.json.gz contains 5,535 stratified metric rows; summary.json contains 246 descriptive pooled rows, with no cross-acquisition or cross-method pooling as independent episodes. Wilson intervals are descriptive binomial-style intervals on counts within cells; stratification and repeated comparisons preclude naive significance claims. Inference parameter normalized errors and widths, heldout point RMSE, interval coverage/width and Brier/capped log loss on nonzero-evidence posteriors are recorded separately. Full acquisition has no withheld rows. Runtime comparisons include different computations and concurrent execution, so descriptive only. No overall "winner score."

## 3. Full acquisition, matched model, in-domain

Counts are issued/errors among 180 episodes per law. Selective error is conditional on issuance, not total accuracy.

| Method | Bounded issued/errors | Gaussian issued/errors |
|---|---:|---:|
| RM continuous | 180/4 | 180/2 |
| RM grid5 | 180/25 | 180/15 |
| BMU grid5 (.95) | 87/0 | 175/14 |
| Bias-prior BMU (.95) | 89/0 | 174/14 |
| BMU grid3 (.95) | 31/0 | 178/42 |
| EDMF Sidak grid5 | 74/0 | 70/0 |
| EDMF Bonferroni grid5 | 74/0 | 70/0 |
| EDMF joint grid5 | 74/0 | 92/0 |
| CID | 173/0 | 144/0 |
| CID outer box | 138/0 | not defined |

CID retains all 180 true sites for both laws and rejects none. Bounded true point error belongs to the matched support in all 180; Gaussian true error belongs to the truncated support in 179, with the remaining observation still compatible with a true-class instance. The bounded guarantee is conditional on the exact class and support, while the Gaussian result is an observed selective outcome. Zero errors in 173 or 144 issued observations do not establish zero empirical risk in a wider population.

The B4 CID method improves bounded full-acquisition issuance over its identical-marginal outer-box control by 35/180 (19.44 percentage points). It has higher correct issuance than the finite grid BMU and EDMF methods on this particular bounded benchmark. A major driver is finite-population resolution: bounded BMU grid5 rejects 90/180 and grid3 148/180. Continuous CID has a different representation capacity, not a proof of algorithmic superiority over continuous Bayesian integration or continuous EDMF. Gaussian BMU grid5 Brier is .07907 (180 nonzero-evidence observations), grid3 .23378; bounded grid5 Brier .01805 is computed only among the 90 nonzero-evidence observations and is not comparable to the Gaussian Brier as an all-case score. Strong continuous RM produces more correct labels in total (176 bounded, 178 Gaussian) than CID (173 and 144), while making four and two wrong labels. A point-prediction task may favor RM. CID provides a conditional worst-case guarantee and explicit abstention rather than universal predictive superiority.

## 4. Acquisition, misspecification and heldout findings

| matched CID acquisition | bounded correct-issued /180 | Gaussian correct-issued /180 |
|---|---:|---:|
| tip deflection F/M | 22 | 8 |
| all deflections + rotations, force | 149 | 114 |
| full | 173 | 144 |

No matched CID issued errors on these in-domain episodes. The full bounded naive CID arm issues 101, including one wrong label, rejects 50, and the true error falls inside its misspecified support in only 94/180. The Gaussian naive CID issues 69 with no wrong labels, rejects two; true error is inside its stipulated finite support in 173/180. Matched continuous RM has four bounded and two Gaussian errors; naive continuous RM has 12 and eight. Gaussian matched BMU issues 175 with 14 errors; naive issues 163 with 19 errors. This directly illustrates that verification cannot compensate for invalid physical/error assumptions. No claim of error-free inference under misspecification.

On outside-domain cases, matched CID rejects 31/36 for bounded full acquisition (four issued) and Gaussian full acquisition rejects 27/36 (3 issued); outside-domain detection is not guaranteed because some observations may be compatible with an admitted instance. Do not reinterpret descriptive H/D labels for these cases as guaranteed physical classes.

For force_all heldout noiseless readings, bounded CID outer predictions have simultaneous coverage 1.0 at mean interval width .8451 mm, while BMU has simultaneous coverage .8936 among non-rejections at width .00687 mm. Gaussian CID outer predictions have simultaneous coverage 1.0 at width .8528 mm; joint EDMF has .9259 coverage among non-rejections at width .00926 mm. Continuous RM heldout point RMSE is .00889 mm bounded and .00772 mm Gaussian, with no uncertainty interval. Conditional coverage denominators differ; broader unconditional outer bounds cannot be claimed as better precision. All remaining cells and estimation metrics are available in the summary artifacts.

## 5. Verification and corrections

Independent B2 finite-element assembly and independent B3 support code verify all 432 mechanical truths (including explicit outside-domain FE calculations), all 12,960 CID receipts (6,596 compatible, 6,364 excluded, zero unknown), every recorded class/abstention/rejection decision and conservative prediction range. This is separately implemented computational verification, not independent human review.

Reference controls: 607 analytic density, quantile and posterior checks; 6,810 exact FE-interpolated population predictions across both resolutions; 1,296 bounded truth-density comparisons; independent SLSQP profile check of 3,456 class optimizations on 864 acquisition/arm instances (144 episodes spanning both labels and all strata). One independent SLSQP objective differed by 2.915e-5 in an underdetermined case; the archived feasible candidate was independently re-evaluated with the FE basis and had SSE 1.06e-26 against the nonnegative global lower bound. It was the reference solver stopping early. The raw discrepancy is retained. No benchmark outcome was changed by this check. A separate recount verifies 246 pooled rows for counts, issuance, errors, forced decisions, rejection and true-site retention; it does not independently recompute every posterior or every prediction metric.

Audit fixes (no model, prior, threshold, sample or acquisition changes):
- 124 posterior probabilities initially exceeded one by <=2.22e-16 due to floating summation; use class-mass ratio. Original records of the failure are retained.
- Exact support-boundary audit initially found 44/1,296 truth-density classification disagreements due to roundoff. Rational fallback near independent interval endpoints or vanishing shared-latent intersection was added. Replayed 2,592 affected bounded BMU records, with 71,896 boundary-sensitive candidate checks. Issued decisions changed in 87 records and rejection in 86, including alternate bias/grid methods. All 1,296 post-fix truth-density checks pass. Uniform density at a closed independent endpoint is defined as constant, whereas zero-volume latent intersections have zero density despite support membership. This is a numerical correctness repair, not tuned to increase benchmark scores.
- A Wilson endpoint rounding failure (upper endpoint 0.9999999999999999 for all successes) was fixed by the mathematically correct endpoint convention. Initial failure log retained.
- All 187 combined targeted tests pass, including 27 new B4 tests; all 1109 tests in 96 declared isolated regression modules passed. Stage43/B1–3 files remain immutable; pre-existing untracked Stage11 checkpoint test excluded as before.

## 6. Publication and next stage

Stage44B.5 should produce applicability maps using the declared goal-specific axes and recorded metrics, making the resolution/prior, support-validity, conditional risk/coverage, interval precision and acquisition limitations visible. Separate exact support claims from stochastic outcomes and outside-domain cases; use paired or stratified uncertainty summaries without inflating sample size. Stage44B.6 must freeze the chosen architecture and evaluate meaningfully different mechanical topologies, with no use of qualification evidence for tuning. The present study is not a validation of all published methodologies in their intended domains or evidence of superiority on real bridges. Actual error/support calibration, human expert review and a revised manuscript remain pending. No protected external data, new downloads, or email actions were involved.
