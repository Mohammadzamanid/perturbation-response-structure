from pathlib import Path
import hashlib,json
p=Path(__file__).resolve().parents[1]/"cca"
checks=json.loads((p/"results/input_hashes.json").read_text())
for filename, expected in checks.items():
    f=p/"data"/filename
    method="sha256" if "sha256" in expected else "md5"
    h=hashlib.new(method)
    with f.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1<<20),b""): h.update(chunk)
    assert h.hexdigest()==expected[method],filename
    if "bytes" in expected: assert f.stat().st_size==expected["bytes"],filename
    print("OK",filename)
print("Model.csv and control files: match pinned 24Q4 release; separate checksum verification still required.")
