import json, gzip, time, sys
from pathlib import Path
from research.stage44b4 import population as p, laws, methods

P = Path(__file__).resolve().parent


def main(n, profile, family):
    start = time.monotonic()
    rows = []
    for ep in p.draw(n, profile, family):
        rows.append(methods.eval_episode(ep))
        if len(rows) % 8 == 0:
            print(n, profile, family, "episodes", len(rows), flush=True)
    f = P / f"episodes_{n}_{profile}_{family}.json.gz"
    with gzip.GzipFile(filename=str(f) + ".tmp", mode="wb", mtime=0) as z:
        z.write(json.dumps(rows, separators=(",", ":"), allow_nan=False).encode())
    Path(str(f) + ".tmp").replace(f)
    print(
        "completed",
        n,
        profile,
        family,
        len(rows),
        "seconds",
        round(time.monotonic() - start, 3),
        flush=True,
    )


if __name__ == "__main__":
    n = int(sys.argv[1])
    profile = sys.argv[2]
    family = sys.argv[3]
    main(n, profile, family)
