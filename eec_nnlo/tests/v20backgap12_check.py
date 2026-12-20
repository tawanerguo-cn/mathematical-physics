"""Quick regression for the 12 finite-part checkpoint, including exact source accounting."""
import sympy as sy
from v20backgap12_join import *
def check():
    data=get('v20backgap12_partial')
    assert list(data['colors'])==list(colors)
    for k in (3,2):
        g=data['blocks'][str(k)]
        assert set(g['missing'])==set(g['complement'])
        assert not set(g['missing']) & set(g['sources'])
        for n,p in g['sources'].items():assert hashlib.sha256(raw(n)).hexdigest()==p['sha256'],n
        v=sum((pack(q)for q in g['parts'].values()),sy.zeros(7,5))
        assert (v-pack(g['exact_subtotal'])).applyfunc(sy.expand)==sy.zeros(7,5)
        assert g['checks']['leading_max_difference']<1e-8
        assert g['checks']['second']['max_abs_residual_by_order'][1]<2e-5
        for name,d in g['complement'].items():
            assert d['rows']
            fs=tuple(d['fs'])
            assert tag(fs)==name.removeprefix('m_')
            for col,t,coeff in d['rows']:
                assert len(t)==21 and tuple(i for i in idx if t[i]<0)==fs
                assert sum(t[:7])==sum(t[7:14])and any(map(Q,coeff))
        print(k,len(g['sources']),len(g['complement']),sum(len(h['rows'])for h in g['complement'].values()))
if __name__=='__main__':check()
