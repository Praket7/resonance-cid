# Stage44B.3 reproducibility

Frozen protocol commit 08f18367ac75785099ec65f2ce842531a31b75ac. The B2 mechanical model is unchanged; profiles are synthetic bounded additive shared errors.

- joint.py: rational joint error and convex response model, LP proposals and exact active-face recovery.
- beam.py: frozen profile definitions and grouped actual-witness cuts.
- experiment.py: 270 frozen comparisons plus exact finite design search.
- independent.py: separate error reconstruction, full B2 FE verification and enumeration of lower bounds.
- controls.py: hand-solvable examples and exact seeded controls.
- exhaustive_small.py: post-run exhaustive two-segment check, not independent qualification.
- publication/Stage44B3/JOINT_UNCERTAINTY.md: derivation, results, scope and next-stage contract.

From repo root in the existing pinned environment, verify archived hashes first; regenerate in a separate disposable worktree (numerical proposals may vary).
```sh
export PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -m research.stage44b3.verify_manifest
.venv/bin/python -m research.stage44b2.verify_manifest
.venv/bin/python research/stage43/verify_manifest.py
.venv/bin/python -m research.stage44b3.experiment
.venv/bin/python -m research.stage44b3.independent
.venv/bin/python -m research.stage44b3.controls
.venv/bin/python -m research.stage44b3.exhaustive_small
.venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b3_joint.py tests/unit/test_stage44b2_boundary.py tests/unit/test_stage44b1_methodology.py tests/unit/test_stage43_fixture_design.py
```

For isolated historical regression run `.venv/bin/python -m research.stage44b3.regression 0`, then 1 and 2. Pre-existing untracked Stage11 checkpoint test excluded as in B2. No external data required by B3. No new datasets downloaded; evidence is compact rational JSON, not raw waveforms.

Next: implement B4 reference methods under explicitly distinct deterministic and stochastic contracts; do not tune any later independent qualification data. No human endorsement or physical calibration established.
