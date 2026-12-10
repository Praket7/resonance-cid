# Stage44B.1 closeout
This is a literature integration and executable research-decision checklist, not a new detector or a substitute for Stage44B.2–6. Read publication/Stage44B1/LITERATURE_AND_METHODS.md and NEXT_STAGES.md.
Reproduce from repo root:
- PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/stage44b1/methodology.py
- PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_stage44b1_methodology.py tests/unit/test_stage43_fixture_design.py
- PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/stage43/verify_manifest.py
Expected: 88 tests total (68 new + 20 Stage43), 40 archived Stage43/minimal legacy files verified. The tests exercise 2,025 interval pairs, 75 observation/interval combinations across 5 points, and 1,024 decision-goal/status/readiness combinations. The rational controls are illustrative, not benchmarks; Gaussian/entropy displays use standard double precision. No external waveform data read, training performed, or frozen Stage43 artifact changed.
