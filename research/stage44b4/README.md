# Stage44B.4 reproduction and handoff

- Protocol commit 7571d7e36fbb1448b99e60450d86f1d1651194a4.
- laws.py: declared bounded and Gaussian stochastic laws, marginal and joint thresholds, exact boundary-sensitive density fallback.
- population.py: frozen finite priors, synthetic truth generator and continuous weighted residual minimization.
- methods.py: matched reference inference and continuous exact CID observation membership.
- experiment.py: 18 independently seeded groups of 24 episodes.
- episodes_*.json.gz: complete row-level evidence (18 compressed files).
- independent.py: separate FE truth and rational CID replay.
- reference_controls.py: analytic density/quantile tests, exact population checks, independent numerical optimizer comparison.
- repair_references.py: archived post-run numerical correction for bounded Bayesian density only; fresh regeneration with final code already includes the correction.
- metrics.py, summary.json, metrics_cells.json.gz, stratum_summary.json: full metric evidence.
- publication/Stage44B4/REFERENCE_COMPARISON.md: comparison, limitations and handoff.

Verify manifest first. Regenerate only in a disposable worktree with the existing pinned Python environment. Final numerical proposals and execution times may differ across platforms.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -m research.stage44b4.verify_manifest
for n in 2 3 4; do
  for p in independent common calibration; do
    for f in bounded gaussian; do
      .venv/bin/python -m research.stage44b4.experiment "$n" "$p" "$f"
    done
  done
  .venv/bin/python -m research.stage44b4.independent "$n"
done
.venv/bin/python -m research.stage44b4.metrics
.venv/bin/python -m research.stage44b4.reference_controls
.venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b4_reference.py
```

For historical isolated regression run `.venv/bin/python -m research.stage44b4.regression 0` (and 1,2). No protected data required for new stage. Earlier stages frozen. The original numerical audit failures are retained, not part of final metrics.

Next stage: applicability maps (B5) and independently frozen new-geometry qualification (B6). Physical support and noise laws are stipulated; independent human review remains outstanding.
