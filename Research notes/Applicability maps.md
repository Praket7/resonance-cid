# Stage44B.5 — Goal-specific applicability maps

## Scope and scientific motivation

Pai and Smith (2022), *Methodology Maps for Model-Based Sensor-Data Interpretation to Support Civil-Infrastructure Management*, DOI 10.3389/fbuil.2022.801583, motivate choosing an interpretation methodology according to bias, uncertainty, model complexity and the decision goal. Stage44B.1 reviewed the paper and associated structural identification literature. This report is our separate, synthetic, evidence-backed operational map; none of the thresholds below is attributed to the authors or claimed valid for field deployment. Stage43 and B1–B4 are preserved. Frozen B5 protocol commit a84ae6fe08184154ca735ad0832319f4d9e2929e. All B4 observations were already exposed; this is retrospective analysis plus declared sensitivity controls, not independent qualification.

## 1. Exact observability map

Reuse the broad support compliance beam domain from B2, every healthy/single-segment damaged class, two loads, and B3 additive error profiles independent, common and calibration. For error midpoint mu=.01 mm, write error = mu + t(Bz+r_c), with r_c the centered residual interval and t in {0,1/4,1/2,1,2,4}. This is a deterministic nested family, not an estimate of covariance. At t=0 the error is the singleton known bias. Both class hypotheses share the same support description, not necessarily the same latent realization.

For the chosen projection J, exact separation and actual common-observation collision use the B3 joint oracle with rational receipts; the independent verifier reconstructs FE responses and independently enumerates shared latent support. A design is CERTIFIED only if every damaged site has a strict separation from healthy, AMBIGUOUS if any site has a witnessed collision, and UNRESOLVED otherwise. Ambiguity here is an impossibility result for universal discrimination, not a wrong classification. Increasing t can never remove an existing collision; additional rows cannot destroy an existing separation. A common known translation of both class sets preserves exact separation gaps and intersections. Numerical proposal failures would remain unknown rather than become negative labels.

For each cell record nominal signal min/max across sites using max_i |f_Dnom_i-f_Hnom_i|/max(.01 mm,|f_Hnom_i|); relative width and bias use the same row scales and max over the acquired rows. The floor avoids division by zero. These are dimensionless descriptive coordinates, not substitutes for full joint observability. Width multiplier is the independent sweep coordinate; model complexity is segment count and candidate population, not a claim of complexity for every topology. Support validity is conditional; no field calibration is inferred.

Across 972 original pair queries and 324 all-damage design cells: 267 strict separations, 705 exact collisions, zero unknowns; 62 certified all-damage cells and 262 ambiguous. Independently verified all receipts, 81 common-translation queries, 5,184 nested/outer-box checks, 162 archived B3 width-one pair decisions and 18 archived design objectives. No continuous interpolation of unsampled parameter widths. Figure [structural_applicability.svg](../docs/assets/structural_applicability.svg) shows every cell, including no data.

### Full-catalog guarantee by error width

Each entry states whether every damage site is distinguishable for **all three beam sizes**.

| Profile | 0 | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|---|
| Independent | yes | yes | no | no | no | no |
| Common | yes | yes | yes | yes | no | no |
| Calibration | yes | yes | yes | yes | no | no |

By nesting, the critical full-catalog width is bracketed between .25 and .5 for independent errors and between 1 and 2 for common/calibration, not located exactly. A common known additive bias of -.04, 0 or +.04 mm leaves all 81 checked statuses unchanged at t=1. This cannot be generalized to unknown, class-dependent or unmodeled bias. The tip-only acquisitions remain ambiguous even at t=0; reducing instrument error alone cannot recover missing mechanical observability. At t=2 all full catalogs admit at least one collision in every tested profile/size; redesign the experiment or narrow the defensible admitted domain rather than asserting a more powerful classifier can separate it.

The B3 exact finite grouped-catalog count and workload optima are imported only at t=1. Independent: impossible for every size. Common: count 3,4,4; workload 9,10,10 for n=2,3,4. Calibration: count 3,4,3; workload 8,9,7. These bounds refer to groups reading both w and scaled rotation; the B5 whole-group acquisition costs for named row subsets are not optimized minima at other widths and do not represent money. Group count and workload have separate columns. All exact upper/lower values and null impossibility results are in structural.json.gz.

## 2. Statistical evidence maps

Reuse all 432 B4 episodes, not new datasets. Each method observes the identical acquired rows in each paired case. Three acquisitions, matched and misspecified arms, bounded and Gaussian laws, three sizes and three error profiles. Separate admitted grid, interior, edge and outside-domain strata. The outside-domain binary labels are descriptive, not a guaranteed target class. Pool across sizes only for a fixed profile, or across profiles and sizes only for a fixed law/acquisition/arm/stratum; repeated acquisitions and methods do not inflate episode counts. The nine-point-grid sensitivity is separate. All 780 group cells, 7,995 method metric rows, and 3,744 paired comparisons are archived. Cells overlap by grouping and are not independent evidence counts.

For selective classification, report correct, wrong, abstain, reject separately. Observed issued error and coverage use explicit denominators and descriptive Wilson 95% bounds. The predeclared descriptive screen requires n>=40, >=20 issued, upper Wilson issued-error <=.10 and lower Wilson coverage >=.50. 67 rows meet, 482 do not, 7,446 are insufficient. These are overlapping evidence rows, not 67 field-qualified operating regimes. For heldout prediction, interval screen requires n>=40, >=20 valid intervals, >=90% interval availability and lower Wilson simultaneous coverage >=.80. 90 meet, 246 do not, 3,248 are insufficient, 4,411 are unavailable. Point and parameter availability must reach 90% before paired comparisons receive a directional interpretation (at least 40 shared observations). All physical validity labels are UNVERIFIED_SYNTHETIC. Do not use the descriptive screen as a structural safety guarantee.

Paired bootstrap resamples the same episode indices for both methods, within size/profile/stratum/true binary class, 400 draws with fixed seed 44505. Report differences in correct-issue and wrong-issue fractions over all episodes (not selective-risk differences with different denominators); paired per-episode heldout MSE, normalized parameter MAE, interval hit/width and Brier on shared availability. Point RMSE remains separately reported; paired MSE differences have units mm^2, not RMSE. Percentile intervals are descriptive conditional resampling intervals. In particular [0,0] from observed zero errors does not imply zero population error. Multiple overlapping comparisons, small within-stratum samples, and deliberate synthetic edge cases preclude population significance claims; no multiplicity-adjusted hypothesis testing or universal winner score is provided.

Figures: [statistical_applicability.svg](../docs/assets/statistical_applicability.svg), [paired_tradeoffs.svg](../docs/assets/paired_tradeoffs.svg). Exact guarantee and empirical screens are visually and numerically separate.

### Matched in-domain full acquisitions (180 episodes per law)

| Method | bounded correct/wrong/abstain/reject | Gaussian correct/wrong/abstain/reject |
|---|---|---|
| Continuous RM | 176/4/0/0 | 178/2/0/0 |
| BMU grid5 | 87/0/3/90 | 161/14/5/0 |
| Joint EDMF grid5 | 74/0/3/103 | 92/0/14/74 |
| CID | 173/0/7/0 | 144/0/36/0 |
| CID outer box | 138/0/42/0 | not applicable |

CID and continuous RM meet the descriptive screen for both laws at full acquisition. Bounded outer-box CID also meets it. At force_all, CID meets the screen under both laws, while continuous RM and BMU do not; tip-only acquisition has no clear low-risk high-coverage recommendation. Full Gaussian continuous RM yields more correct decisions than CID, with 2 wrong decisions. Under bounded full acquisition CID minus continuous RM correct issuance is -1.67 percentage points, descriptive paired interval [-3.89,+.56]; wrong issuance -2.22 points [-3.33,-1.11]. Compared with bounded BMU, CID correct issuance improves +47.78 points [44.44,50.56]; versus joint EDMF +55 points [52.21,57.78]; versus CID marginal outer box +19.44 points [15.56,23.35]. These are comparisons to specific finite-grid references, not evidence of universal superiority over continuous Bayesian inference or continuous falsification.

Gaussian full CID minus continuous RM correct issuance is -18.89 points [-22.22,-15.56]; wrong issuance -1.11 points [-2.22,0]. Gaussian full CID minus BMU correct issuance is -9.44 points [-13.33,-6.11], wrong issuance -7.78 points [-10.56,-5.54]. CID's risk/coverage tradeoff is explicit. No deterministic guarantee is extended to the entire Gaussian support. Misspecified bounded full CID has one issued error in B4; outside-domain observations can yield plausible but incorrect admitted labels. These negative results are retained in all maps.

### Decision-specific implications

| Goal | Supported choice within the tested scope | Qualification |
|---|---|---|
| A priori guaranteed all-site discrimination | Exact CID design certificates with valid hard support and sufficient measurements | If collision, redesign; if unknown, no guarantee; physical assumptions must be validated |
| Conservative observation-level discrimination | CID under matched bounded support | Explicit abstention, can reject outside support; not universally correct outside model |
| More correct issued labels under specified Gaussian model | Continuous RM at full acquisition in this study | No deterministic guarantee; two wrong decisions; compare with desired loss |
| Point prediction and parameter inference | Continuous RM is a strong fully available reference, especially Gaussian force_all | BMU/joint EDMF sometimes smaller conditional errors but bounded availability is low |
| Posterior probabilities | BMU when a likelihood and prior are justified | CID does not output probabilities; finite-grid bias and zero evidence matter |
| Candidate exclusion and compact prediction intervals | EDMF or BMU under appropriate threshold/prior assumptions | Conditional precision, not certified joint coverage for arbitrary dependence |
| Unknown physical model or invalid error support | No deployment recommendation | Obtain calibration/observability evidence and validate assumptions |

Gaussian force_all: continuous RM RMSE .00772 mm with 180/180 estimates; BMU RMSE .01974 mm with 180/180, and its paired MSE difference is +.00033015 mm^2 [+.00027523,+.00039192]. BMU's paired normalized parameter MAE is also larger by .05203 [.03754,.06693]. Bounded force_all BMU has .00709 mm RMSE among 94/180, joint EDMF .00671 among 79/180, and continuous RM .00889 among 180/180; conditional point comparisons are insufficient under the frozen availability screen. CID has no point estimator. CID's full-class heldout intervals are conservative: at force_all, observed simultaneous coverage is 1.0 for both laws at mean widths .8451/.8528 mm (bounded/Gaussian), while much narrower BMU/EDMF intervals can have lower coverage and availability. Do not equate width with precision of a point estimator or use broad intervals as a universal advantage. Full acquisition has no withheld readings.

## 3. Sensitivity to prior, discretization, bias and resources

All sensitivity observations are the exposed B4 episodes, and there is no method selection or retraining using these results. Grid5 BMU on full and force_all is reevaluated using damage prior mass .1/.5/.9 and uniform or center-weighted within-site prior. 5,184 records, 864 archived baseline matches, 3,456 independent prior-odds identities checked. Class priors are normalized so population size does not unintentionally set prevalence. At bounded full acquisition the .1 uniform prior produces 88 correct and 2 wrong, .5 gives 87 correct and no wrong, .9 gives 86 correct and no wrong; 90 rejections persist under all six variants. Under Gaussian full acquisition .1/.5/.9 uniform give 160/161/162 correct and 14 wrong each; centered shape makes at most small changes on these same cases. Priors cannot repair a finite population that assigns zero density to every candidate.

A fixed paired subset of 216 episodes (90 in-domain per law, plus 36 total outside) is evaluated at 3,5,9 points per active parameter, 648 records. Grid9 uses vectorized affine responses and exact rational fallback at support boundaries; prior normalization and original-model response spot checks are included. This is increased finite resolution, not continuous integration. Resource counts refer to candidate evaluations, not equivalence to CID oracle calls.

| Grid resolution | Mean candidates | Bounded correct/wrong/reject (of 90) | Gaussian correct/wrong/reject (of 90) |
|---|---:|---|---|
| 3 | 270 | 11/0/78 | 69/20/0 |
| 5 | 2,000 | 41/0/47 | 82/5/0 |
| 9 | 20,412 | 45/0/43 | 83/3/0 |

Unlisted cases abstain. Grid9 yields 10.2 times the mean candidate evaluations of grid5 but only four extra bounded correct labels and one extra Gaussian correct label, on this fixed sample. Gaussian errors reduce from five to three. Neither grid is selected using these outcomes. Figure [population_budget.svg](../docs/assets/population_budget.svg). Actual archived timings are descriptive, concurrent hardware/workload dependent; no speedup claim based on dissimilar evaluation counts.

Bias sensitivity: 36 predeclared on-grid cases (one H and one D per size/profile/law group), each shifted by ±.02 mm, evaluated with and without subtracting the known shift. 144 paired condition records, 576 exact CID class receipts independently verified (149 compatible, 427 separated, zero unknown). All corrected cases recover archived decisions and model support; probabilities reproduce within 1e-10. Bounded CID rejects 7/18 under negative unmodeled shift and 3/18 under positive; corrected rejects zero and issues 17/18 correctly for either shift. Bounded BMU rejects 11/18 and 9/18 respectively when unmodeled; corrected rejects zero. RM also incurs a wrong decision in the negative shift arm. Gaussian unmodeled positive shift induces one BMU and one RM wrong label. This small paired control does not estimate general error rates or infer a bias from data. We deliberately subtract the known synthetic shift in the corrected arm; real bias correction requires independent evidence. Across sensitivity evaluations 155,587 boundary-sensitive candidate checks were performed by the same rational likelihood fallback as B4. The Gaussian/bounded contrast and misspecification arms in the archived map describe distribution sensitivity, not paired stochastic draws across laws.

## 4. Verification and reproducibility

Separate exact verifier reconstructs FE response support and witnesses for the sweep and translated cases. Independent map recount checks all 7,995 decision counts, support-validity counts, Wilson bounds and selective screens; independent prediction recount verifies all rows for point RMSE, parameter MAE, interval coverage/width, Brier/availability, timing/evaluation means and interval/point screens. Paired estimates and denominators for all 3,744 comparisons are independently recalculated; intervals checked against feasible resample range and interpretation flags. The bootstrap itself is not independently reimplemented, and the sensitivity audit verifies class prior odds, baseline outputs, scope, probability decisions and bias receipts rather than independently recalculating every alternate BMU likelihood. These are separate computational checks, not independent human review.

The four SVG figures are generated from archived maps without a plotting-library dependency. Their XML and layout are programmatically checked; no full raster visual inspection is claimed. All 22 new targeted tests passed. All 1131 tests across 97 isolated regression modules passed; upstream manifest checks passed. No external downloads, protected data edits or correspondence actions. The unrelated pre-existing untracked Stage11 test is excluded as before.

## 5. Next: Stage44B.6

Freeze a separate qualification protocol and architecture *before* running any new topology results. Use mechanically meaningfully different systems, not just renamed or longer cantilevers: e.g. a braced spring/truss graph and an indeterminate beam/frame with independent support compliances, with exact original equilibrium checks, conservative nonlinear inclusion or justified exact affine specialization. Define physically admissible classes, loads, acquisition catalog, unit scales and uncertainty/support before evaluating. If a nonlinear response cannot be certified, retain UNKNOWN; do not relax the contract post hoc. Compare the fixed B4 reference methods at matched budgets where valid, preserve negative and out-of-model controls, independently replay all receipts and use a manifest of frozen inputs/results. No tuning on qualification cases. A post-hoc repaired method requires an entirely new untouched qualification configuration, and exploratory work must be marked. B6 does not by itself establish real bridge calibration or expert endorsement. After B6, B4/B5/B6 results may be incorporated into a revised manuscript subject to human review.
