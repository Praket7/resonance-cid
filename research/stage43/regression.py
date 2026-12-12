"""Run isolated pytest modules; preserve results without touching historical evidence."""

import subprocess, sys, json, os, re, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

D = Path(__file__).resolve().parent
ROOT = D.parents[1]


def run(p):
    start = time.perf_counter()
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    if p.name == "test_stage12_validation.py":
        env["PYTHONPATH"] = os.pathsep.join(
            str(ROOT / "research" / x) for x in ("stage11", "stage10", "stage9")
        )
    try:
        r = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", str(p)],
            cwd=ROOT,
            env=env,
            capture_output=True,
            text=True,
            timeout=55,
        )
        return {
            "path": str(p.relative_to(ROOT)),
            "exit": r.returncode,
            "output": (r.stdout + r.stderr)[-12000:],
            "seconds": time.perf_counter() - start,
        }
    except subprocess.TimeoutExpired as e:

        def decode(v):
            return v.decode(errors="replace") if isinstance(v, bytes) else v or ""

        return {
            "path": str(p.relative_to(ROOT)),
            "exit": None,
            "output": decode(e.stdout) + decode(e.stderr) + "\n55s timeout",
            "seconds": time.perf_counter() - start,
        }


def main():
    paths = sorted(
        p
        for p in (ROOT / "tests").rglob("test_*.py")
        if p.name != "test_stage11_checkpoint_integrity.py"
    )
    lo, hi = map(int, sys.argv[1:3])
    out = D / f"regression_{lo:03}_{hi:03}.json"
    rows = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        for r in ex.map(run, paths[lo:hi]):
            rows.append(r)
            out.write_text(json.dumps(rows, indent=2) + "\n")
            print(
                r["path"],
                r["exit"],
                r["output"].splitlines()[-1] if r["output"] else "",
                flush=True,
            )


if __name__ == "__main__":
    main()
