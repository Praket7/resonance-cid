"""Verify files in the public reproduction package."""

import hashlib
import json
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    manifest = json.loads((root / "Release manifest.json").read_text())
    for item in manifest["files"]:
        path = root / item["path"]
        if not path.is_file():
            raise SystemExit(f"Missing: {item['path']}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != item["sha256"]:
            raise SystemExit(f"Checksum mismatch: {item['path']}")
    print(f"Verified {len(manifest['files'])} release files.")


if __name__ == "__main__":
    main()
