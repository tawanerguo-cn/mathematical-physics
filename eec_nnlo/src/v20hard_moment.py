"""Weighted open-angle integrals of v20hard, using the endpoint series in v20vv_moment."""
import argparse
from hashlib import sha256
import json
from flint import arb,ctx
import v20hard as hard

engine = hard._private('v20vv_moment')
engine.vv = hard._engine

def moments(N=236,dps=74,verbose=False):
    """Rows FP z^lambda (1-z), FP z (1-z)^lambda, 6z(1-z). No contacts."""
    return engine.moments(N,dps,verbose)

def make(N,dps):
    assert tuple(map(max,zip(*(q[0] for q in hard.archive()['coefficients']))))==engine.D
    with ctx.workdps(dps):
        data = engine.calculate(N,dps,True)
        table = engine.as_table(data,N,dps)
        table['conventions'] = ('Matched three-body at a^3, Born dz, no contacts. M0 FP z^lambda (1-z), '
                                'M1 FP z (1-z)^lambda, C 6z(1-z); Catani and both singlets included.')
        table['gpl_sha256'] = sha256(hard.TABLE.read_bytes()).hexdigest()
        for side,entry in table['endpoints'].items():
            for key,row in entry['weights'].items():
                assert row['apparent_power_poles_contain_zero'],(side,key,row)
        for name,r in table['moments'].items():
            assert all(x.rad()<arb('1e-18') for x in engine._full(data[name]))
    return table

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=236)
    parser.add_argument('--dps',type=int,default=74)
    options = parser.parse_args()
    table = make(options.order,options.dps)
    path = hard.ROOT/'results'/'v20hard_moments.json'
    path.write_text(json.dumps(table,indent=2)+'\n',encoding='utf-8')
