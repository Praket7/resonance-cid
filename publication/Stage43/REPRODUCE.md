# Stage43 reproduction
From repository root, use the existing pinned .venv (or Python 3.12 + NumPy/SciPy/Pytest versions in requirements-stage43.txt).
- Verify archived evidence: python research/stage43/verify_manifest.py
- Independent proof replay: python research/stage43/independent.py --size 3 (repeat 5 and 8).
- Regenerate frozen design: python research/stage43/experiment.py --size N (N=3,5,8); regenerating writes JSON, not the frozen gz archives. Run in a disposable extracted reproduction copy.
- Regenerate exploratory refinement: python research/stage43/refine.py --size N.
- Legacy full-matrix check: python research/stage43/crosscheck.py.
- New tests: python -m pytest -q tests/unit/test_stage43_fixture_design.py.
- Native manuscript: cd publication/Stage43; tectonic --keep-logs main.tex. This uses the Elsevier elsarticle class and references.bib; archived manuscript.pdf is the checked render. Numerical logs, elapsed time and floating-point proposal choices need not byte-match across platforms; independent exact checking determines validity.
- Historical isolated regression logs are provided for provenance in the canonical repo. No external data is included or needed for new synthetic experiment. The standalone archive contains only required synthetic code, receipts and paper sources plus the new unit test; it is not the entire historical research repository.
