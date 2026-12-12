"""Verify tracked release files. This does not verify a scientific refit."""
from pathlib import Path
import hashlib, json
R=Path(__file__).resolve().parents[1]
checks=json.loads((R/'SHA256SUMS.json').read_text())
for filename,want in checks.items():
    p=R/filename
    assert p.is_file(), filename
    assert hashlib.sha256(p.read_bytes()).hexdigest()==want, filename
print(f'PASS: {len(checks)}/{len(checks)} release checksums')
