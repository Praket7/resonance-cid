# Reproduction

Use Python 3.12 and the pinned requirements in this release. The synthetic experiments need no field data.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python tools/verify.py
python examples/first-certificate.py
python -m research.stage44b7.independent warren
python -m research.stage44b7.independent two_bay
python -m research.stage44b7.verify_last_pair
```

Run the selected stage tests in isolated Python processes because the historical scripts reuse some module names.

```sh
for file in tests/unit/test_stage43_fixture_design.py tests/unit/test_stage44b*_*.py; do
    python -m pytest -q -p no:cacheprovider "$file" || exit 1
done
```

The public checksum manifest verifies the release. Original stage manifests remain as provenance, but their historical full checks can reference excluded regression transcripts specific to a machine or archival packaging files. The private historical suite's 1,160 passing tests are not the public suite's test count. The independent verifiers work directly with the original rational receipts.

To regenerate the prospective evidence in a disposable clone, follow [the frozen protocol](research/stage44b7/QUALIFICATION_PROTOCOL.md) and [the detailed closeout](research/stage44b7/CLOSEOUT.md). Do not overwrite the original archived qualification evidence. Random seeds are fixed, but numerical proposals and timing can vary across platforms.

The manuscript source is in `publication/Stage44C`. Compile `main.tex` with the Elsevier article class using Tectonic or a LaTeX installation with BibTeX. The released PDF is also included.

## Release verification

The public snapshot passed 238 selected tests in eight isolated test modules and an exact smoke test of an original model certificate. The full historical suite is a separate result from the private development archive. The public checksum manifest does not certify future edits. Generate a new release manifest only after reviewing them.
