# Stage44B.6 reproduction and next-stage handoff

Protocol 2c46e02afd5be5ee48b3c6e245a51ae77b0da304; production qualification code frozen at 1582da5124a537166f06ba12583afa152d7a26ad. No changes to frozen production after results. All new mechanical cases synthetic. Full results and limitations in publication/Stage44B6/QUALIFICATION.md.

- model.py: rational truss and portal-frame stiffness matrices, forward solves, catalog.
- oracle.py: verified inverse enclosure, original point collision and bounded subdivision.
- experiment.py: frozen pair/design queries and truth-known reference comparisons.
- pairs_*.json.gz and episodes_*.json.gz: raw receipt/evaluation evidence.
- independent.py: separate exact finite-element assembly, LDL, enclosure and certificate verification.
- reference_check.py: independent finite-grid replay.
- metrics.py, verify_metrics.py: metric summaries and independent aggregation.
- regression.py: isolated historical regression.

From repo root, use existing pinned environment. Verify archived hashes before regeneration; run only in a disposable worktree to preserve original evidence. Floating proposals may vary by solver/platform. No new datasets downloaded.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -m research.stage44b6.verify_manifest
for t in truss frame; do
  .venv/bin/python -m research.stage44b6.experiment pairs "$t"
  for p in independent common; do
    for f in bounded gaussian; do
      .venv/bin/python -m research.stage44b6.experiment infer "$t" "$p" "$f"
    done
  done
  .venv/bin/python -m research.stage44b6.independent "$t"
  .venv/bin/python -m research.stage44b6.reference_check "$t"
done
.venv/bin/python -m research.stage44b6.metrics
.venv/bin/python -m research.stage44b6.verify_metrics
.venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b6_qualification.py
```

Regression: execute regression 0,1,2 separately. B6 all-site nonlinear design qualification did not close; do not tune on B6 and call it untouched qualification. Report unknown rates and no certified upper design bounds. Next recommended separate development B6R/B7 then new frozen qualification. Stage44C may use negative results in narrowed manuscript. Human review and field calibration still outstanding.
