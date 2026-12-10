# Stage 44B.6 — Prospective synthetic qualification on nonlinear structural response

## Verdict

**Experiment complete; certificates verified; general nonlinear all-site design qualification not achieved.** The original Stage43 fixture-model claims and B2–B5 cantilever claims retain their original restricted scope. The new truss and portal-frame tests demonstrate valid conditional certificates and meaningful observation-level discrimination, but expose a serious enclosure-tightness and finite-budget limitation. Do not characterize this as an architecture that universally outperforms residual minimization, Bayesian updating or EDMF.

## 1. Freeze, scope and provenance

Upstream B5 commit 6671a2df45c11a28b9477304862540f050f6d748. Protocol committed at 2c46e02afd5be5ee48b3c6e245a51ae77b0da304. Model and oracle committed at 89951c8f9f713d76c10d795655745dcbd6aba969. Complete qualification code, geometry, seeds, priors, thresholds, acquisition catalog and search budgets frozen at 1582da5124a537166f06ba12583afa152d7a26ad before generating any qualification outputs. No production changes or tuning followed the results. Post-run independent checker, diagnostics, metrics and tests are audit code only. All new evidence is synthetic, designed internally rather than by a blinded third party. No external measured data, physical calibration, or field validation. No data downloads or new correspondence sent. Research feedback checked December 9: the December 8 Smith reply motivates systematic boundary uncertainty and problem-dependent methodology maps (already addressed in B2–B5); Goulet explicitly did not verify the AI-assisted mathematics. Neither reply is endorsement.

This qualification uses meaningfully different mechanical systems from the preceding segmented determinate cantilevers: the two-dimensional pin-jointed four-node braced truss has six bars and eight translation DOFs, and the four-node statically indeterminate portal frame has three members and twelve axial/transverse/rotational DOFs. Both have compliant base translation supports and the frame has positive finite rotational supports. The stiffness-to-response relation is rational nonlinear in the admitted stiffness parameters even though equilibrium is linear in displacements. Geometry is 3 m by 4 m for the truss and 2 m by 2 m for the frame. Exact element stiffnesses and units are defined in PROTOCOL.md. Two independent static loads, 1 kN horizontal at top right and 1 kN downward at top left, generate 16 and 20 observed rows respectively; translations in mm and rotations scaled by 1 m then converted to mm. Base rotations are not observed.

Admitted common structural multiplier 1+.03*a, support multipliers 1+.10*b and 1+.10*c, and nominal element stiffness reduction .225+.025*d for a single member (a,b,c,d in [-1,1]). Additive damage reduction is relative to nominal element stiffness, not multiplicative relative to contemporaneous healthy stiffness. Truss tests three declared bars, not all six; frame tests three declared members. Healthy has three latents; damaged has four. All elements are positive semidefinite, as seen from their squared axial extension and bending energies. The whole family is bounded below in Loewner order by .72 times summed nominal structural matrices plus .9 times horizontal/vertical support matrices and the fixed rotational supports. An independent rational LDL factorization verifies that lower matrix is positive definite for each topology. Therefore original equilibrium has a unique solution throughout both admitted families. Negative and unsupported classes outside this range are not covered by the theorem.

## 2. Nonlinear enclosure and certificate proof

At the midpoint of any parameter box let K0 be the exact stiffness matrix, R=K0^-1, and delta K=sum_j z_j T_j where each z_j belongs to [-1,1] and T_j is the half-range affine stiffness term. Write A=R delta K and U=sum_j |R T_j| entrywise. Then |A|<=U and q=||U||_infinity is a verified nonnegative rational. If q<1, the Neumann expansion converges, giving

    u=(I+A)^-1 u0 = u0 - A u0 + (I+A)^-1 A^2 u0, u0=R f.

For every admitted parameter, |A^2 u0| <= U^2 |u0|, so the infinity norm of the remainder is at most ||U^2 |u0|||_infinity/(1-q). Use this uniform componentwise bound for each load, scaled by 1000 in observation units. The affine term preserves the shared mechanical parameter directions across rows/loads. Add the remainder to the Cartesian residual box; keep original shared error columns. This is an outer enclosure, not the exact nonlinear response set. A direction separating the two enclosures strictly separates the true sets. Root q>=1 or failure to separate is not a physical collision. Two original mechanical parameters, shared-error latents and a common exact observation must satisfy the true full equilibrium equations and original residual intervals to establish a collision. Numerical least squares only proposes points; rational substitution is required for acceptance.

The unchanged B3 affine oracle proposes separating directions and compatible outer points. Original compatibility is checked separately. Branch-and-bound divides the largest interval-weighted stiffness direction, with maximum 15 visited nodes and depth 4 per query. A separation certificate requires all leaves of a complete covering tree to separate. An original witness can establish global collision regardless of incomplete sibling coverage. UNKNOWN is retained whenever neither proof closes. Independent implementation uses a direct local stiffness matrix and coordinate transformation for frame elements, explicit axial direction dyads for truss, rational LDL rather than production inverse elimination, and derives affine terms from endpoint matrix differences. It reconstructs the full enclosure support and every tree leaf. No independent proof of a true collision is inferred from an unknown result.

## 3. Frozen pair and acquisition-design qualification

72 predeclared structural pair queries: two topologies x two width multipliers (1/2,1) x two equal-marginal error profiles (independent, common) x three sites x three acquisitions (sparse, distributed, full). The error midpoint is .01 mm; baseline marginal half-widths are .04 and .05 mm for the two loads. Common uses the same row marginals with a load-shared latent and .01 mm residual halfwidth. These are stipulated error models.

| Scope | Separated | Original collision | UNKNOWN |
|---|---:|---:|---:|
| Truss frozen 36 | 4 | 8 | 24 |
| Frame frozen 36 | 4 | 8 | 24 |
| All frozen 72 | 8 | 16 | 48 |
| Truss including design queries (123) | 12 | 34 | 77 |
| Frame including design queries (110) | 8 | 21 | 81 |
| All distinct main and design queries (233) | 20 | 55 | 158 |

For every topology/profile/width combination, the three sparse site queries yield two actual collisions and one UNKNOWN, the distributed queries yield three UNKNOWN, and the full queries yield one certified separation and two UNKNOWN. These patterns are not evidence that widening or changing dependence never matters, because the budget-limited oracle may mask differences. No full-catalog all-site guarantee obtained. No actual full-catalog collision established in these frozen full queries either; do not call the full catalog physically impossible. Pair proofs are distinct from observation-level compatibility.

Finite design: eight node/load packages, count cost 1, synthetic workload 2/3 for first/second load. Independent actual-witness cuts and exhaustive enumeration of 256 masks per objective (2,048 mask/objective combinations total). Search allowed 12 new proposals per objective, retained unknowns in the lower-bound relaxation. Verified 82 cut references (not necessarily unique). All eight objectives have finite lower bounds, no feasible certified upper:

| Topology | Error profile | Minimum count lower/upper | Minimum workload lower/upper |
|---|---|---|---|
| Truss | independent | 2 / unknown | 4 / unknown |
| Truss | common | 2 / unknown | 4 / unknown |
| Frame | independent | 1 / unknown | 2 / unknown |
| Frame | common | 1 / unknown | 2 / unknown |

These lower bounds are necessary costs if a feasible design exists. None is a global optimum or an impossibility certificate. Unknown upper values are null in the machine-readable evidence, not zero.

### Failure analysis (post-run diagnostic only)

All 158 unresolved pair/design queries reached the 15-node budget. Root contraction q ranges .507–.604 for the truss and .316–.440 for the frame. Root uniform remainder bounds reach 1.394 mm in the truss and .769 mm in the frame, versus assumed measurement halfwidths .04/.05 mm. These conservative nonlinear terms are a prominent enclosure-tightness limitation. The root diagnostic does not prove that tighter enclosures will resolve every unknown, nor that an individual unknown is a genuine ambiguity. Some could be mechanically ambiguous. The frozen method was not modified after discovering this limitation.

## 4. Truth-known matched reference comparisons

96 episodes in eight groups: two topologies, two error profiles, two laws, 12 episodes each (four on-grid, four interior, two edge, two outside-model). Balanced binary labels, seeded damage site choices. Two matched acquisitions per episode (192); 16 additional full-acquisition +.02 mm unmodeled bias controls reuse the first H/D episodes, yielding 208 acquisition conditions and 1,456 method evaluations. No pooled repeated acquisitions treated as independent observations. Bounded errors use rational uniform increments, including endpoint stress controls. Gaussian errors use the same moment covariance, rounded to 1e-9 mm. Gaussian CID uses a finite Bonferroni region in independent latent/residual normal coordinates, not the entire Gaussian support.

Same forward model/domain and acquired rows for all methods. Grid population 125 H and 625 per damaged site = 2,000 candidates per topology; equal H/D class prior .5/.5, equal damaged site mass. B4 Gaussian and joint bounded likelihood, .95 BMU threshold, Sidak/Bonferroni/joint EDMF thresholds reused; exact bounded likelihood at sensitive boundaries. Continuous RM here uses fixed numerical least-squares starts and the best finite-grid point as a fallback; it is **not** the global convex face-enumeration solver from the determinate B4 model. No global nonlinear RM optimality claim. Both RM versions retain the declared binary tie policy. CID returns a binary label only with an exact compatible instance and exclusion of every possible opposite-class instance; unresolved classes remain possible. No CID point estimate or posterior is invented. Full response intervals are conservative root outer enclosures of nonexcluded classes, not tightened using data. Heldout predictions are noiseless. Timings are descriptive and concurrent.

Matched full acquisition, in-domain (40 episodes per law):

| Method | Bounded correct/wrong/abstain/reject | Gaussian correct/wrong/abstain/reject |
|---|---|---|
| Continuous RM | 40/0/0/0 | 40/0/0/0 |
| Grid RM | 40/0/0/0 | 40/0/0/0 |
| BMU | 20/0/0/20 | 40/0/0/0 |
| Bonferroni EDMF | 17/0/0/23 | 26/0/0/14 |
| Joint EDMF | 16/0/0/24 | 26/0/0/14 |
| CID | 31/0/9/0 | 37/0/3/0 |

CID true-site and true-binary retention 40/40 for each law; all 80 actual full matched in-domain errors inside the declared finite support; all 12 nonissued full CID cases have at least one UNKNOWN class query. Truss bounded 14/20, Gaussian 17/20 correct issued; frame bounded 17/20, Gaussian 20/20. Each topology-specific n=20 remains insufficient under B5 screening. Pooled bounded full CID does not meet B5 descriptive risk/coverage screen (31 issued with zero errors is insufficient for its .10 Wilson upper risk criterion); Gaussian full CID meets that descriptive screen at 37 issued. Continuous and grid RM meet both pooled full screens. Gaussian BMU also meets it. The reference RM methods outperform CID in correct issuance with no observed errors on these full cases. No claim that CID wins on these cases. CID's exact conditional guarantee is different from empirical observed error counts.

Matched sparse in-domain: CID issues 20/40 correct, zero wrong under each law. Bounded continuous RM 28 correct/2 wrong, BMU 31/0, joint EDMF 29/1; Gaussian continuous RM 29/1, BMU 31/1, joint EDMF 27/2. CID retains all true sites, including two Gaussian sparse observations outside its finite support; no guarantee asserted for these two. Sparse CID heldout intervals cover every withheld noiseless coordinate jointly in all 40 cases per law but have mean widths 2.358 mm and 2.430 mm. BMU intervals are narrower (.361 mm bounded, .327 mm Gaussian) with simultaneous coverage 26/39 and 27/40 respectively. Continuous RM heldout point RMSE .3535 mm bounded, .3507 mm Gaussian; BMU .2679 among 39 and .2059 among 40. Prediction availability and precision are separate; CID has no point estimate.

Outside model (8 episodes per law, full): CID rejects 7 and abstains on one, no label issued. Bonferroni/joint EDMF reject all eight for each law, bounded BMU also rejects all eight, Gaussian BMU issues 5 descriptively correct/3 wrong. Continuous RM issues 7/1 bounded, 5/3 Gaussian. These are descriptive H/D labels outside admitted classes, not guaranteed classifications. Unmodeled +.02 mm bias controls (8 reused in-domain episodes per law): bounded CID issues 2/8 correctly and abstains on six (only 2 true errors inside assumed support), Gaussian CID 7/8 correctly and abstains on one. No general conclusion from this tiny selected control. All original rows, including errors, rejection and outside conditions are retained.

## 5. Verification

All 233 pair/design receipts and 832 observation class receipts independently replayed. The latter comprise 521 strict exclusions, 249 exact compatible states, 62 UNKNOWN; unknowns have no positive certificate. Each of 96 original truth responses independently solved; all exact witness residuals and all verified separation-tree leaves checked. Independent FE lower matrices positive definite; 2,048 mask/objective combinations, 82 cut references replayed. Independent finite-grid reference replay reproduces 1,040 decisions/candidate-set checks (RM grid, BMU, three EDMF variants for every acquisition), 250 exact grid point comparisons, and 4,011 rational boundary-sensitive candidate checks. No independent global optimization proof for continuous RM; its archived objective is checked against the finite-grid fallback. Thirteen new tests verify element matrices, rigid-body modes, exact response/enclosure matches and 128 seeded interior/endpoint point containment comparisons, corrupted receipts, missing tree branches, budget guards and archived pair scope. Independent aggregate recount matches all 1,176 metric rows for decisions, support validity, unknowns, optimizer failures, prediction errors/coverage/width, normalized parameter MAE, Brier and resource counts. Computationally independent implementations are not independent human peer review. Frozen qualification code is unchanged. All 1144 tests in 98 isolated regression modules passed. Upstream manifests verified; unrelated pre-existing Stage11 work untouched and untracked test excluded as in earlier stages.

## 6. Publication implication and next action

B6 execution and correctness verification are complete, but broad nonlinear design generalization is not qualified at the declared budget. Keep the original Stage43 narrowly stated grouped fixture-design result separate. If a manuscript proceeds without more computation, report the nonlinear limitation plainly and avoid blanket superiority or applicability to real bridge systems. Recommended separate development stage 44B.7 (or B6R): strengthen verified nonlinear enclosures via componentwise supersolutions/adjoint directional remainder bounds and best-first adaptive partitioning. Use these now-exposed B6 cases only as development diagnostics; preserve frozen B6 artifacts and original failures. Freeze the revised architecture and budgets, and qualify against genuinely untouched configurations (different geometry, boundary arrangements, actuation, damage cases), not a retuned rerun presented as independent. Human mechanical review and calibration of actual systematic error and boundary assumptions remain pending. Stage44C may integrate the verified negative result now, or await this separately qualified revision. Do not claim acceptance or endorsement by the contacted researchers.
