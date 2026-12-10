# Stage44B.5 reproduction and handoff

Frozen protocol commit a84ae6fe08184154ca735ad0832319f4d9e2929e. All B4 episodes are exposed; this is retrospective map construction with synthetic sensitivities, not B6 independent qualification.

- structural.py, verify_structural.py: exact width and bias-translation sweep, independent FE replay.
- maps.py, verify_maps.py, verify_prediction.py: stratified applicability cells, paired bootstrap and independent metric recount.
- sensitivity.py, sensitivity_summary.py: prior, grid-resolution, known/unmodeled bias controls and audits.
- figures.py: standalone SVG research maps.
- publication/Stage44B5/APPLICABILITY_MAPS.md: interpretation, limits and B6 handoff.

Verify manifest before reproducing. Regenerate only in a disposable worktree. Existing pinned Python environment; no added plotting dependency.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -m research.stage44b5.verify_manifest
.venv/bin/python -m research.stage44b5.structural
.venv/bin/python -m research.stage44b5.verify_structural
.venv/bin/python -m research.stage44b5.maps
.venv/bin/python -m research.stage44b5.verify_maps
.venv/bin/python -m research.stage44b5.verify_prediction
for n in 2 3 4; do
  .venv/bin/python -m research.stage44b5.sensitivity "$n"
done
.venv/bin/python -m research.stage44b5.sensitivity_summary
.venv/bin/python -m research.stage44b5.figures
.venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b5_maps.py
```

Regressions: run regression 0,1,2 in isolated processes. Regenerated timings and numerical proposals may differ. No external data required by B5 beyond archived B2–B4 evidence. Prior/method thresholds were not optimized; no field validation established. B6 must use separately frozen new mechanical configurations.
