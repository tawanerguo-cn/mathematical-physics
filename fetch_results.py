"""Restore archived v20 results with SHA-256 checks. Run from a clean checkout."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile
import shutil

ROOT = Path(__file__).resolve().parent
BASE = "https://github.com/tawanerguo-cn/EEC-NNLO/releases/download/v20/"

def hashes(path):
    return {line[66:]: line[:64] for line in path.read_text(encoding="utf-8").splitlines()}

def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def restore():
    project = ROOT / "eec_nnlo"
    expected = hashes(project / "SHA256SUMS")
    with TemporaryDirectory(dir=ROOT) as temp:
        for name, checksum in hashes(ROOT / "ASSETS.sha256").items():
            print(name, flush=True)
            archive = Path(temp) / name
            with urlopen(BASE + name, timeout=180) as src, archive.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            if digest(archive) != checksum:
                raise ValueError(name)
            with ZipFile(archive) as z:
                for member in z.namelist():
                    rel = member.removeprefix("eec_nnlo/")
                    target = project / rel
                    if rel not in expected or not target.resolve().is_relative_to(project.resolve()):
                        raise ValueError(member)
                    if target.exists():
                        if digest(target) != expected[rel]:
                            raise FileExistsError(target)
                        continue
                    data = z.read(member)
                    if sha256(data).hexdigest() != expected[rel]:
                        raise ValueError(member)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with target.open("xb") as f:
                        f.write(data)
            archive.unlink()
    for rel, checksum in expected.items():
        if digest(project / rel) != checksum:
            raise ValueError(rel)
    print("Verified", len(expected), "files.")

if __name__ == "__main__":
    restore()
