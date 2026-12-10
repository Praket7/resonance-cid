# Stage44B.2 reproduction and handoff

- Frozen protocol commit: f682807c2182fca0b5670bb2b14fc4266441b87c.
- Model: model.py; exact affine compliance representation of force-controlled Euler–Bernoulli cantilevers.
- Oracle: oracle.py, uses SciPy HiGHS for proposals only. Fractions verify every certificate.
- independent.py: standalone full stiffness assembly and exact verifier; no production imports.
- experiment.py: six declared acquisition subsets, four uncertainty regimes, three sizes; 216 cases.
- controls.py: endpoint/interior FE cross-check, fixed/pinned controls, original-model compensation and misspecification, directional error bounds.
- receipts.json: complete rational certificates, not raw waveform data.
- publication/Stage44B2/BOUNDARY_UNCERTAINTY.md: derivation, proof, result table, limitations, handoff.

From repo root (existing pinned environment):
```sh
export PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -m research.stage44b2.experiment
.venv/bin/python -m research.stage44b2.independent
.venv/bin/python -m research.stage44b2.controls
.venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b2_boundary.py tests/unit/test_stage44b1_methodology.py tests/unit/test_stage43_fixture_design.py
.venv/bin/python -m research.stage44b2.verify_manifest
.venv/bin/python research/stage43/verify_manifest.py
```
Verify the archived manifest BEFORE regenerating files; regenerating may produce different valid LP proposal receipts, timings, or cache counts on other platforms. Regenerate in a disposable worktree. Stage44B2 requires only Python standard library, NumPy, SciPy, Pytest. The repository's historical modules require the pinned full environment. No external waveform access is required for B2. Regression shards use the same 92 historical modules as Stage43 plus B1 and B2, isolated by process; the pre-existing untracked Stage11 test is not included. Run using `.venv/bin/python -m research.stage44b2.regression 0` (and 1,2) in a disposable worktree.

Next: B3 structured joint errors. For a common-mode or low-rank bounded bias, do not independently widen each reading interval unless intentionally taking a conservative outer box. Introduce joint latent coordinates and independently check exact points/directions on projected sets. Document limits and maintain an explicit unknown outcome. Stage44C manuscript remains pending. No physical measurements, expert endorsement, or general published-method superiority established here.
