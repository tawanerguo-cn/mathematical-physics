"""Run the supplied, hash-pinned example from a fresh directory. No precomputed output is used."""

from pathlib import Path
import argparse, csv, hashlib, io, json, os, platform, subprocess, sys, tempfile, zipfile
import numpy, sympy, mpmath
from common import ROOT, RESULTS, save_result

ARCHIVE = ROOT / "evidence" / "EEC-cut-checks.zip"
SHA = "00a934339a2803c3e3b215690611a3982a08760b9ea688d1c940481933071469"
INPUTS = "cuts.py family.py geometry.py leading.py projection.py qcd.py replay.py run.py soft.py summary.py verify.py order.json unprojected.json".split()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compare(name, data, ref):
    a, b = (v.decode("utf-8-sig").replace("\r\n", "\n") for v in (data, ref))
    if name.endswith(".json"):
        return json.loads(a) == json.loads(b)
    if name.endswith(".csv"):
        return list(csv.reader(io.StringIO(a))) == list(csv.reader(io.StringIO(b)))
    return a == b


def rerun(base=RESULTS):
    payload = ARCHIVE.read_bytes()
    assert sha(payload) == SHA
    tmp = ROOT / ".tmp" / ".tmp_n3lo_logs"
    tmp.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(payload)) as z, tempfile.TemporaryDirectory(dir=tmp) as root:
        p = Path(root)
        for name in INPUTS:
            (p / name).write_bytes(z.read(name))
        assert not (p / "output").exists()
        cmd = [sys.executable, "-B", "-u", str(p / "run.py")]
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1")
        log = subprocess.run(cmd, env=env, capture_output=True, cwd=p)
        record = (log.stdout + log.stderr).decode("utf-8").replace("\r\n", "\n")
        print(record, flush=True)
        base.mkdir(parents=True, exist_ok=True)
        (base / "side_run.log").write_text(record, encoding="utf-8", newline="\n")
        log.check_returncode()
        files = sorted(t for t in z.namelist() if t.startswith("output/"))
        assert len(files) == 7 and {t[7:] for t in files} == {a.name for a in (p / "output").iterdir()}
        checked = {}
        for name in files:
            raw = (p / name).read_bytes()
            ref = z.read(name)
            matched = compare(name, raw, ref)
            checked[name] = dict(
                exact_bytes=raw == ref, equal_content=matched, sha256=sha(raw), original=sha(ref)
            )
            if not matched:
                (base / ("side_different_" + Path(name).name)).write_bytes(raw)
        report = dict(
            archive=SHA,
            files=checked,
            python=platform.python_version(),
            numpy=numpy.__version__,
            sympy=sympy.__version__,
            mpmath=mpmath.__version__,
            return_code=log.returncode,
        )
        save_result("side_replay.json", report, base)
        assert all(row["equal_content"] for row in checked.values()), checked
        return report


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--out", type=Path, default=RESULTS)
    print(rerun(a.parse_args().out))
