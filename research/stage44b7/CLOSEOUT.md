# B6 recovery and B7 prospective qualification closeout

## Scope and freeze

B6 remains immutable at cbfa9809fdf863dbd893f4d5065dde9cf64a8835. B6 recovery is explicitly exposed-case development. Initial recovery implemented at 74c3dc7 and exact boundary witness reconstruction at 45c3093. The complete B7 prospective model, protocol and unchanged revised engine were frozen at 3cd48cda5431119fed5230df2d9eb1768dc59416 before running new geometries or generating any qualification observation. No post-freeze production code changes. All new configurations and measurements are synthetic and authored internally. No independent human or field qualification.

## Verified nonlinear improvements

For a positive-stiffness family K=K0+Delta, R=K0^-1, A=R Delta, with midpoint inverse and exact affine half-range terms, equilibrium displacement is

    u = (I+A)^-1 u0
      = u0 - A u0 + A^2 u0 - (I+A)^-1 A^3 u0.

The second-order polynomial preserves the affine mechanical latents and exact coefficients of squared and cross-product terms. Each square z_i^2 in [0,1] is centered at 1/2, and each z_i*z_j in [-1,1]. Relaxing the quadratic generators to independent intervals is an outer enclosure; no collision is inferred from overlap. The direction LP proposes only. Exact rational support bounds include the polynomial generators, physical error columns and residual intervals.

For each PSD constituent with positive midpoint coefficient, bound the ratio of the coefficient half-range to the midpoint coefficient; the maximum rho implies -rho K0 <= Delta <= rho K0 in Loewner order. K0^(-1/2) Delta K0^(-1/2) is symmetric with spectral norm <=rho<1. The tail operator has energy-norm bound rho^3/(1-rho). For a linear measurement direction with adjoint load g and physical load f, the tail magnitude is bounded by sqrt(g^T R g * f^T R f) rho^3/(1-rho). Each square root is rational outward rounded and checked. Sum separate load contributions, and intersect with componentwise bounds. For U=sum |R T_j| entrywise and q=||U||inf<1, a checked nonnegative supersolution z >= U^3 |u0| + U z also bounds absolute tail componentwise. Use the minimum of valid energy, componentwise and directional bounds. The engine preserves original shared measurement error constraints and true original-equilibrium witness requirements. Adaptive best-first subdivision splits the largest projected first-order contribution and keeps both children; the limit changed from 15 nodes/depth4 to 511 nodes/depth20. Thus gains cannot be attributed exclusively to enclosure tightness. Root healthy remainder .038206 mm truss and .012797 mm frame, compared to .681891 and .190557 mm in B6; maximum across all B6 classes .042532 and .036836 mm compared to 1.393775 and .768555 mm. These are remainder bounds, not sensor accuracy. Exact latent interval reconstruction and closed parameter corner proposals prevent numerical loss of boundary witnesses. Numerical proposals never establish a proof without exact rechecking.

## B6 recovery

Archived 233 pair/design queries: 55 original collisions and 20 original separations preserved, 157 of 158 original UNKNOWN resolved to separation with frozen B7 engine; one truss common-error base-only pair remains UNKNOWN under that engine's 511-node cap. Two new design queries included in recovery receipts, for 235 distinct queries in the revised pair files (178 separations, 56 collisions, 1 UNKNOWN). All 72 original predeclared benchmark queries resolve: 56 separated, 16 original collisions. All 24 original full-catalog pair queries certify. All 8 finite design objectives close exactly: truss both profiles minimum count 2 and workload 4; original frame both profiles count 1 and workload 2. All 832 observation-level class queries resolve (575 exclusions, 257 exact compatible states); 54 previously unknown become exclusions and 8 become compatible, no earlier decided status reversed. Matched full in-domain CID 40/40 bounded and 40/40 Gaussian correct, up from 31 and 37; matched sparse correct 26/40 under either law, no wrong labels. All 16 full outside-model observations reject; sparse simultaneous noiseless interval coverage 40/40 per law at mean widths 1.24646/1.19987 mm, versus 2.35795/2.43043 mm in B6. Matched full reference RM remains tied with CID, not beaten. All 8 recovered optima are independent of the remaining extra base-only query.

## Separate exploratory closure of final B6 pair

The high-budget 8191-node attempt exceeded the command limit and did not produce a completed proof. Numerical search then proposed a fixed separating direction; it was not accepted as evidence. With exact w=(-47828,-1086,50000,-1086)/100000 on rows (0,1,2,3), the common-mode offset cancels. Direct determinant polynomial certificates prove healthy response projection >= -6275/100000 and damage projection <= -8300/100000. Since K is SPD on both complete admitted domains, det(K)>0 and det([K f; -g^T -threshold])=det(K)*(g^T K^-1 f-threshold). Here g includes the 1000 conversion to mm. Positive row scalings clear rational denominators. Healthy determinant and negative damaged determinant are polynomial in normalized parameters x=(p+1)/2. Their tensor partial degrees (5,2,2) and (5,2,2,1) follow from ranks of affine coefficient matrices. All 162 Bernstein coefficients strictly positive (54+108) on the entire root cubes, implying the sign everywhere without subdivision. Separate exact determinant evaluation at 162 unisolvent tensor points proves the archived polynomial identities with the rank degree bounds; independently reconstructed Bernstein coefficients confirm positivity. The actual error support lowers the gap to 1/4000 mm. This closes the last archived pair. It is a post-freeze exploratory certificate for this exposed case only; the determinant extension is not part of the B7 prospective engine, and is not claimed newly qualified. The frozen quadratic-engine record remains UNKNOWN, paired with this separate exact proof. All 233 archived B6 queries plus two new design queries have a proof when the separate closure is included.

## B7 prospective qualification

New five-node triangulated truss and six-node unequal-span two-bay frame, 10/18 mechanical DOFs, asymmetric three-base support springs, different load patterns, stiffness constants, nonzero load-specific error means, support/structural uncertainty and seeds. Three admitted damage sites per geometry, not all possible damages. Exact assembly via energy forms and independent local matrices, unique equilibrium by lower SPD and PSD element construction. The 72 declared pair tests and additional design queries resolve (56 separations and 16 collisions in fixed 72; 92 separations and 59 collisions across 151 distinct pair/design queries), zero UNKNOWN. All 24 full-catalog site tests certify. All eight count/workload design objectives close exactly at count 2/workload 4 for both profiles and models, with actual original witness cuts and exhaustive lower-relaxation mask enumeration. There are 10 and 12 acquisition groups, hence 1024 and 4096 catalog masks respectively. Combined objective-mask enumeration is 20,480 fresh and 2,048 recovery. The fresh and recovered evidence are separate.

96 prospectively specified episodes, 192 matched sparse/full acquisitions, 16 repeated unmodeled bias controls, 208 acquisition conditions and 1,456 method evaluations. No repeated acquisition counted as a new independent episode. 832 fresh CID class queries resolve: 586 separations and 246 compatible states; zero UNKNOWN. All 80 matched full in-domain observations correctly issued with zero abstentions, errors or rejections, true-site retained 80/80. Bounded BMU issues 20/40 correctly, Bonferroni 14/40 and joint EDMF 15/40. Both RM variants issue 40/40 correctly per law; Gaussian BMU also issues 40/40. Gaussian EDMF results in summary.json. No universal superiority. Sparse CID issues 16/40 correctly under each law, with 24 abstentions, zero wrong decisions and full true-site retention. All 16 outside-model full acquisitions reject (small sample). Under +.02 mm unmodeled bias, bounded full CID issues 1/8 and rejects 7/8; Gaussian full CID issues 8/8 correctly. This is a small stress test, not a bias inference algorithm or general risk claim. Sparse heldout noiseless simultaneous coverage 40/40 per law, mean interval width .77140 and .75662 mm; the prediction interval is a conservative class-conditional bound, not a point predictor. The assumptions are stipulated, including Gaussian finite probability support. No field risk claim. B7 meets the predeclared B5 descriptive full matched risk/coverage screen in both laws, not in sparse cases.

## Verification

Independent FE and exact oracle replay: 235 recovery pair records, 151 fresh pair records, 1,664 observation-level class records (832 each), 192 independently reconstructed truths (96 exposed and 96 new), 190 cut references (92 recovery, 98 fresh), 22,528 design-mask/objective combinations, 16 exact design objectives; 162 exact determinant identity checks and 162 positive coefficient checks for final exploratory B6 closure. Separate finite-grid reference replay 1,040 decision/candidate-set checks, 250 exact grid-point comparisons, 189 rational boundary checks. Continuous RM is numerical multistart with a grid fallback, checked not worse than grid, not globally optimized by a proof. Independent metric recount 1,344 rows, includes uncertainty support, counts, prediction error/coverage/width, normalized latent parameter error, probability metrics and resource counts. All 16 new targeted tests and 1,160 declared regression tests across 99 modules passed. The previously untracked Stage11 test and unrelated local modifications were not touched. The additional polynomial verification is an independently executed audit, separate from the historical regression count.

## Reproduction and decisions

Use existing pinned Python environment; no external downloads or extra plotting/symbolic dependencies. Exact determinant polynomial proof uses integer/rational arithmetic, not SymPy (which is not installed). Commands from root, in disposable worktree:

    export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    .venv/bin/python -m research.stage44b7.verify_manifest
    for t in truss frame; do
      .venv/bin/python -m research.stage44b7.recover pairs "$t"
      for p in independent common; do
        for f in bounded gaussian; do
          .venv/bin/python -m research.stage44b7.recover obs "$t" "$p" "$f"
        done
      done
      .venv/bin/python -m research.stage44b7.independent "$t"
    done
    for t in warren two_bay; do
      .venv/bin/python -m research.stage44b7.qualify pairs "$t"
      for p in independent common; do
        for f in bounded gaussian; do
          .venv/bin/python -m research.stage44b7.qualify infer "$t" "$p" "$f"
        done
      done
      .venv/bin/python -m research.stage44b7.independent "$t"
      .venv/bin/python -m research.stage44b7.reference_check "$t"
    done
    .venv/bin/python -m research.stage44b7.metrics
    .venv/bin/python -m research.stage44b7.verify_metrics
    .venv/bin/python -m research.stage44b7.last_pair
    .venv/bin/python -m research.stage44b7.verify_last_pair
    .venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b7_qualification.py

Run isolated regression 0,1,2 separately. Numeric proposals and timing may differ by platform. Never overwrite original B6 or B7 qualification evidence with reruns. All metrics and claims restricted to declared synthetic configurations. B7 engine code was frozen before fresh cases; the B6 polynomial extension is separate. No extra emails sent. Next step 44C: revise manuscript with theorem, exact certificate semantics, B6 original failure/recovery provenance, fresh B7 qualification, comparative accuracy/coverage and model limitations; verify bibliography and complete human technical review, physical support calibration before any field claims. No further algorithm tuning is required merely to meet this declared computational qualification. Broader generalization, scientific novelty and journal acceptance remain unestablished.
