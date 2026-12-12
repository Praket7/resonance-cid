"""Re-run the historical 92 modules in isolation, plus B1 through B7."""

import json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

D = Path(__file__).resolve().parent
ROOT = D.parents[1]


def plan():
    previous = []
    for p in sorted((ROOT / "research/stage43").glob("regression_*.json")):
        previous.extend(json.loads(p.read_text()))
    times = {r["path"]: r["seconds"] for r in previous}
    assert len(times) == 92 and all(r["exit"] == 0 for r in previous)
    times.update(
        {
            "tests/unit/test_stage44b1_methodology.py": 1.0,
            "tests/unit/test_stage44b2_boundary.py": 4.0,
            "tests/unit/test_stage44b3_joint.py": 8.0,
            "tests/unit/test_stage44b4_reference.py": 12.0,
            "tests/unit/test_stage44b5_maps.py": 4.0,
            "tests/unit/test_stage44b6_qualification.py": 12.0,
            "tests/unit/test_stage44b7_qualification.py": 25.0,
        }
    )
    bins = [[] for _ in range(3)]
    loads = [0.0, 0.0, 0.0]
    for p, t in sorted(times.items(), key=lambda kv: (-kv[1], kv[0])):
        j = min(range(3), key=lambda i: loads[i])
        bins[j].append(p)
        loads[j] += t
    return bins


def run(p):
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    if p.endswith("test_stage12_validation.py"):
        env["PYTHONPATH"] = os.pathsep.join(
            str(ROOT / "research" / x) for x in ("stage11", "stage10", "stage9")
        )
    start = time.monotonic()
    try:
        r = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", p],
            cwd=ROOT,
            env=env,
            capture_output=True,
            text=True,
            timeout=85,
        )
        out = r.stdout + r.stderr
        m = re.findall(r"(\d+) passed", out)
        return dict(
            path=p,
            exit=r.returncode,
            passed=int(m[-1]) if m else 0,
            output=out[-12000:],
            seconds=time.monotonic() - start,
        )
    except subprocess.TimeoutExpired as e:
        return dict(
            path=p,
            exit=None,
            passed=0,
            output="85s timeout",
            seconds=time.monotonic() - start,
        )


def main():
    j = int(sys.argv[1])
    rows = []
    out = D / f"regression_{j}.json"
    with ThreadPoolExecutor(max_workers=2) as ex:
        for r in ex.map(run, plan()[j]):
            rows.append(r)
            out.write_text(json.dumps(rows, indent=2) + "\n")
            print(r["path"], r["exit"], r["passed"], flush=True)
    assert all(r["exit"] == 0 for r in rows)


if __name__ == "__main__":
    main()
