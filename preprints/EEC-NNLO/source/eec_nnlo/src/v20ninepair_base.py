"""Reusable single-worker archive, no implicit colour labels in filenames."""
from pathlib import Path
import os,json,time
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
ROOT=Path(__file__).resolve().parents[1]
PATH=ROOT/'results/v20nine_pair.json'
SIDES=(.1,.9,.05,.95,.01,.99)
COLORS=('FFF','FFA','FAA','FFf','FAf','Fff')
def single():
    from v20rfseven_guard import install
    install(930)
def read():
    if PATH.exists():
        d=json.loads(PATH.read_text(encoding='utf8'))
        assert tuple(d['colors'])==COLORS and d['format']==1
        return d
    return dict(format=1,scope='Open dz. Born normalization at Q, a_s=alpha_s/(2*pi). H4 ordered as colors. Five-body estimates are direct finite evaluations. No fit corrections.',
            colors=COLORS,h4={},runs={},points={},
            caution='Profile shifts, pole checks, precision probes and scramble errors are finite diagnostics, not bounds.')
def save(d):
    tmp=PATH.with_suffix('.partial')
    tmp.write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
    for _ in range(6):
        try:tmp.replace(PATH);return
        except PermissionError:time.sleep(.25)
    tmp.replace(PATH)
def angle(z):
    if float(z) not in SIDES:raise ValueError(z)
    return str(float(z))
