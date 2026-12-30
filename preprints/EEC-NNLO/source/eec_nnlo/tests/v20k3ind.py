"""Reconstruct the two-parton check. No changes to input or production tables."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
from v20rfseven_guard import install
install(865)

from hashlib import sha256
import json
import sys
from flint import ctx
ctx.threads = 1
from v20k3ind_source import HASHES,ROOT,SITE,ARXIV
from v20k3ind_vector import verify as vector
from v20k3ind_pair import verify as pair
from v20k3ind_cdr import verify as cdr


def run():
    out = dict(source_sha256=HASHES,vector_source=SITE,dgj_source=ARXIV,
               conventions='V -> qqbar g decay, z=s23/Q^2 sent to zero, y=s13/Q^2 gluon fraction. Parent uses alpha_s/(2*pi), Guan alpha_s/pi, K uses alpha_s/(4*pi).',
               local_sha256={p:sha256((ROOT/p).read_bytes()).hexdigest()
                 for p in ('data/v20end_input.json','results/v20end_pair.json')})
    out['helicities'] = vector()
    out['pair'] = pair()
    out['printed_cdr'] = cdr()
    return out


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--archive']):
        raise SystemExit('Usage: python tests/v20k3ind.py [--archive]')
    result = run()
    save = ROOT/'results/v20k3ind.json'
    if sys.argv[1:]:
        save.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf8')
    else:
        assert json.loads(json.dumps(result))==json.loads(save.read_text(encoding='utf8'))
    print('OK. Source, parent amplitude, two-particle moments and DGJ differences checked.')
