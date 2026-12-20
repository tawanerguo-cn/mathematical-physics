"""Sources for the time-like two-parton cut check. No Mathematica/TeX execution."""
from __future__ import annotations
import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import tarfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
SITE = 'https://users.hepforge.org/~petr-jak/Vjet_2L/AmplitudesW6/Vgqq/'
ARXIV = 'https://arxiv.org/src/1411.3587'
# Hash each .m before local compression. DGJ uses the original tar.gz.
HASHES = {
    'alpha1': 'a27831d2beb0c9943770a03a463b227b4eaa51ebce5f561133e38a4fec1fea00',
    'alpha2': '7ae2c0f09812f4de03e3b9d18e0a212832c9f354855f98f592c961cfc41fe15f',
    'alpha3': '053c72cef6d96830d8f82b7b1e49c947fe6167cf3f10db72e0dc0e2b476e43ac',
    'gamma1': '8da14b361aed7194f12c46a3c0138bb4ed66b2612152fe10fad55dcca337ac71',
    'gamma2': 'f96ffe9657aa0bbd7c9810db5f894c87f91e2bfc0b12e7e1ae95cc7a1880a0c6',
    'gamma3': 'fd841d6099a67ba898d6f4fb9344efd9a2e818c732d3c90320be7ee8c7d3350a',
    '1411.3587': 'c03232ec6488ef25c784a27e8df7193afad0a416b48d038d54a48a15d874b7c8',
}


def source(name):
    arc = name == '1411.3587'
    expected = HASHES[name]
    f = ROOT / 'build' / ('v20k3ind_' + name + ('.src' if arc else '.m.gz'))
    if f.is_file():
        raw = f.read_bytes() if arc else gzip.decompress(f.read_bytes())
    else:
        url = ARXIV if arc else SITE + name + '.m'
        with urlopen(url, timeout=90) as req:
            raw = req.read(8_000_000)
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f'Unexpected source digest for {name}')
    if not f.exists():
        f.parent.mkdir(parents=True, exist_ok=True)
        with f.open('xb') as out:
            out.write(raw if arc else gzip.compress(raw, compresslevel=1))
    return raw


def dgj_tex():
    with tarfile.open(fileobj=BytesIO(source('1411.3587')), mode='r:gz') as tar:
        return tuple(tar.extractfile(name + '_Functions.tex').read().decode('ascii')
                     for name in ('U', 'V'))
