"""Fast regression for the CDR Abelian kernel and the two regulated first moments."""
from abel5 import *
from abel5_check import spinor
from abel5_poly import poly,reduce_pair,transform,read,evaluate,mp
from abel5_mom import angular,F
from abrr_tree import inv
import numpy as np

def run():
    di,k=load()
    assert len(di)==300 and len(k)==24 and sum(map(len,k.values()))==12600
    data=json.loads((ROOT/'results/abel5_check.json').read_text())
    p=np.array(data['points'][3]['p'])
    q,ward=spinor(p)
    r=compute(inv(p))
    assert abs(r/q-1)<1e-11 and max(ward)<1e-11
    assert abs(r/(8*data['points'][3]['A345q'])-1)<1e-11
    print('24-graph Ward, spinor, stored A345q OK')
    moments=json.loads((ROOT/'results/abel5_moments.json').read_text())['data']
    for key in ['11','12']:
        t=json.loads((ROOT/f'results/abel5_angles{key}.json').read_text())
        v=F(0)
        for name in ('QQ','QG','GG'):
            for (e,l,r),c in read(t[name]).items():
                a,b=angular(e+1,l,r)
                assert not b
                v+=c*a
        assert 2*v==F(moments[key]['inclusive']['rational'])
        print('2*first moment = inclusive',key,2*v)
    p=poly(1,1)
    assert len(p)==4751
    q=transform(reduce_pair(p,5,0,1),5)
    assert q==read(json.loads((ROOT/'results/abel5_angles11.json').read_text())['QQ'])
    print('finite regulator L=J=1 QQ all-angle table OK')
if __name__=='__main__':run()
