"""Replay only affected bounded reference outputs after exact boundary correction."""

import gzip, json, sys
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import numpy as np
from research.stage44b4 import laws, methods, population

P = Path(__file__).resolve().parent


def main(n):
    report = Counter()
    for path in sorted(P.glob(f"episodes_{n}_*_bounded.json.gz")):
        with gzip.open(path, "rt") as f:
            episodes = json.load(f)
        for ep in episodes:
            y = tuple(map(Q, ep["observed"]))
            truth = tuple(map(Q, ep["truth"]))
            actual = tuple(map(Q, ep["params"]))
            j = ep["site"]
            profile = ep["profile"]
            for o in ep["outputs"]:
                idx = tuple(o["rows"])
                arm = o["arm"]
                qy = tuple(y[i] for i in idx)
                law = laws.law(n, profile, "bounded", arm).project(idx)
                for k in (5, 3) if arm == "matched" else (5,):
                    g = population.grid(n, k)
                    out, masks = methods.finite(
                        n,
                        idx,
                        np.array(qy, float),
                        law,
                        k,
                        bias=k == 5 and arm == "matched",
                        context=(profile, arm, qy),
                    )
                    for name, r in out.items():
                        key = name if k == 5 else name + "_grid3"
                        if not name.startswith("BMU"):
                            continue
                        hits = [
                            i
                            for i, v in enumerate(g["exact"])
                            if v == actual and g["sites"][i] == j
                        ]
                        r["true_instance_retained"] = (
                            bool(masks[name][hits[0]]) if hits else None
                        )
                        old = o["methods"][key]
                        report["replayed_BMU_records"] += 1
                        report["exact_boundary_candidates"] += r.get(
                            "boundary_exact_checks", 0
                        )
                        report["changed_issued"] += int(old["issued"] != r["issued"])
                        report["changed_rejection"] += int(
                            old["rejected"] != r["rejected"]
                        )
                        o["methods"][key] = r
        with gzip.GzipFile(filename=str(path) + ".tmp", mode="wb", mtime=0) as f:
            f.write(
                json.dumps(episodes, separators=(",", ":"), allow_nan=False).encode()
            )
        Path(str(path) + ".tmp").replace(path)
        print("corrected", path.name, flush=True)
    (P / f"boundary_repair_{n}.json").write_text(
        json.dumps(dict(report), indent=2) + "\n"
    )
    print(dict(report))


if __name__ == "__main__":
    main(int(sys.argv[1]))
