from pathlib import Path
import hashlib, json

P = Path(__file__).resolve().parent
root = P.parents[1]
m = json.loads((P / "manifest.json").read_text())
for item in m["files"]:
    p = root / item["path"]
    if (
        not p.is_file()
        or p.stat().st_size != item["bytes"]
        or hashlib.sha256(p.read_bytes()).hexdigest() != item["sha256"]
    ):
        raise SystemExit(f"Manifest mismatch: {p}")
print(f"Verified {len(m['files'])} Stage43 and minimal legacy artifacts")
