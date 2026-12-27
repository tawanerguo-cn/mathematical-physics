"""Local paths, deterministic compressed records and first-pass comparisons."""

from pathlib import Path
import ast, base64, gzip, hashlib, json, os, sys, zlib

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
EVIDENCE = ROOT / "evidence" / "original"
if not __debug__:
    raise RuntimeError("Do not run these proof checks with Python -O")


def flint_imports():
    try:
        import flint
    except ModuleNotFoundError:
        # Optional project-local pip --target, independent of other checkouts.
        local = ROOT / "build" / "lib"
        if not (local / "flint").is_dir():
            raise
        sys.path.insert(0, str(local))
        import flint
    return flint


def from_log(name, tag):
    lines = (EVIDENCE / (name + ".log")).read_text(encoding="utf-8").splitlines()
    v = [r.split(" ", 1)[1] for r in lines if r.startswith(tag + " ")]
    assert len(v) == 1, (name, tag)
    return ast.literal_eval(zlib.decompress(base64.b64decode(v[0], validate=True)).decode("ascii"))


def freeze(x):
    if isinstance(x, (list, tuple)):
        return tuple(freeze(t) for t in x)
    return x


def encode(x):
    return json.dumps(
        x, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    ).encode("utf-8")


def digest(value):
    return hashlib.sha256(encode(value)).hexdigest()


def read_result(name, base=RESULTS):
    p = base / name
    b = p.read_bytes()
    return json.loads(gzip.decompress(b) if name.endswith(".gz") else b)


def save_result(name, obj, base=RESULTS):
    base.mkdir(exist_ok=True, parents=True)
    p = base / name
    payload = (
        gzip.compress(encode(obj), compresslevel=9, mtime=0)
        if name.endswith(".gz")
        else (
            json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode("utf-8")
    )
    tmp = p.with_name(p.name + f".{os.getpid()}.partial")
    tmp.write_bytes(payload)
    assert tmp.read_bytes() == payload
    tmp.replace(p)
    assert encode(read_result(name, base)) == encode(obj)
