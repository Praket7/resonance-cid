from pathlib import Path
import hashlib, json

P = Path(__file__).resolve().parent
ROOT = P.parents[1]


def main():
    m = json.loads((P / "manifest.json").read_text())
    for e in m["files"]:
        p = ROOT / e["path"]
        if (
            not p.is_file()
            or p.stat().st_size != e["bytes"]
            or hashlib.sha256(p.read_bytes()).hexdigest() != e["sha256"]
        ):
            raise SystemExit(f"Manifest mismatch: {p}")
    print(f"Verified {len(m['files'])} Stage44B2 files")


if __name__ == "__main__":
    main()
