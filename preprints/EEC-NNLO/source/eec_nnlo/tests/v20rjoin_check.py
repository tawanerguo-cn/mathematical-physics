"""Archive-only validation, including regular part, high-pole predictions and colour weights.
No generation of the RR or RV inputs is invoked.
"""
from v20rjoin import *
from v20rlog import y2
from v20rglobal import rows_exact
from math import factorial
from itertools import product

def test_hash(data,base=False):
    for name,v in data['sha256'].items():
        p=res/(name if base else 'v20'+name+'.json')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==v,p.name
    return len(data['sha256'])
def spectra(d):
    summary={}
    p,q,r=sp.symbols('p q r')
    for n in (-1,0):
        z=d['coefficients'][str(n)]
        sums=[zero]*3
        for i,c in enumerate(COLORS):
            one=z[c]
            assert rows_exact(c,1)[n+1]==one['log']
            data=list(map(exact,one['log']))
            for l,a in enumerate(data):
                terms=sp.Poly(a.subs({sp.pi:p,sp.zeta(3):q,sp.zeta(5):r}),p,q,r,domain=sp.QQ)
                assert all(not x%2 and x+3*y+5*z0<=5-l for x,y,z0 in terms.monoms())
                sums[l]+=weights[i]*a
                if n==-1:assert a==exact(read('closed')['colors'][c]['distribution']['small'][l])
            # Shifted variables make the physical top orders triangular, with the factorial cleared.
            t=source(n)
            b1,b2=map(lambda rows:[dp(a)for a in rows],(one['RR'],one['RV']))
            for d0 in range(8):
                v=[b1[m].get(-d0,zero)+b2[m].get(-d0,zero)for m in range(3)]
                for l in reversed(range(d0+1)):
                    w=t.get((c,l-d0,l),zero)*factorial(l)
                    expect=factorial(l)*data[l]if d0==l and l<3 else 0
                    assert sp.expand(w+sum(a*h**l for h,a in enumerate(v,1))-expect)==0
                if d0 in (3,4):assert tuple(map(sp.expand,v))==every_branch(n,c)[-d0]
            assert y2(n,c)==data[2]
            if c=='Fff':
                assert [exact(a) for a in read('ffcol')['coefficients'][str(n)]]==data
        assert list(map(sp.expand,sums))==list(map(exact,z['nf5']['log']))
        summary[n]=z['nf5']['numeric']
    return summary

def main():
    d=read('rjoin')
    assert tuple(d['colors'])==tuple(COLORS)
    assert tuple(map(exact,d['weights']))==weights
    f=read('rfjoin')
    n=test_hash(d)+test_hash(f,True)
    assert f['complete']and not f['missing']and not f['residual']
    sizes={k:sum(v.values())for k,v in f['coverage'].items()}
    assert sum(sizes.values())==1841364 and len(sizes)==10
    out=dict(hashes=n,RR3=sizes,checks=14*36,physical=14*3,high=14*2*3,nf5=spectra(d))
    (res/'v20rjoin_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(out)
if __name__=='__main__':main()
