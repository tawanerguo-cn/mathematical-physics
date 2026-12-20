"""Checks and export of the full CDR diagonal at J=1."""
from cdri5 import *
import cdri5_current as cur
import numpy as np,time,json
from idt5_cdr import rank5
from idt5 import event
from math import prod

def export(rows):
    data=[]
    for r in rows:
        data.append([[[*map(int,m),int(c.p),int(c.q)] for m,c in sorted(z.to_dict().items())] for z in r])
    info=dict(order='epsilon^k k=0..4, then FFF FFA FAA, then monomial [s12,s13,...,s45 powers, numerator, denominator]',
              J=1,polarizations='covariant -g',measure='dPi5, a^3 stripped, ordered energy weights not yet applied, fixed Born trace 4',
              variables=['s%d%d'%(i+1,j+1) for i,j in EDGES],terms=data)
    (ROOT/'results/cdri5_j1.json').write_text(json.dumps(info,separators=(',',':'))+'\n')

def expand(rows,d):
    e=(4-F(d))/2
    return tuple(sum((v[j]*e**i for i,v in enumerate(rows)),ZERO) for j in range(3))

def vals(p):
    return tuple(F(*float(x).as_integer_ratio()) for x in cur.invariants(p))

def current(p,d,j):
    y=cur.full(p,d,j)
    s=vals(cur.normalize(p,d))
    a=np.array([float(z(*s)) for z in poly(d,j)])
    return dict(d=d,J=j,p=np.asarray(p).tolist(),trace=a.tolist(),matrix=y.tolist(),
                relative=float(max(abs(a-y))/max(max(abs(a)),1.e-18)))
def rational(order_s,d,J=None):
    mass={a:sum(v for (i,j),v in zip(EDGES,order_s) if (a>>i)&(a>>j)&1) for a in range(1,32)}
    def den(x):
        q=mass[x]
        return 1/q if J is None else sum((1-q)**k for k in range(J))
    K=F(0);U=F(0)
    for (p,n),(k,h) in data().items():
        fac=F(d)**n*prod(den(l) for l in p)
        K+=k(*order_s)*fac
        U+=h(*order_s)*fac
    return K/32,U/64
def check_unregulated():
    old=json.loads((ROOT/'results/idt5_check.json').read_text())
    test=[]
    for row in old['cdr']:
        s=[F(a) for a in row['s']]
        base=row['base']
        for D in [4,5,6,7,8,F(19,5)]:
            k,u=rational(s,D)
            t=[sum(F(v[j])*prod(D-base-h for h in range(n)) for n,v in enumerate(row['falling_coeffs'])) for j in range(5)]
            assert (k,u)==(t[0],sum(t[1:])-t[0])
            test.append(dict(base=base,D=str(D),K=str(k),JminusK=str(u)))
    return test
def run():
    start=time.time()
    rows=eps_coeffs()
    export(rows)
    checks={}
    checks['eps_support']=[[len(x) for x in r] for r in rows]
    for d in [4,5,6,7,8,F(17,4),F(19,5)]:
        assert expand(rows,d)==poly(d)
        x,y,z=poly(d)
        assert x+2*y+4*z==ZERO
    checks['unregulated']=check_unregulated()
    print('unregulated',len(checks['unregulated']),'eps supports',checks['eps_support'],time.time()-start,flush=True)
    rng=np.random.default_rng(273811)
    a=event(rng);b=rank5(9871);c=rank5(338)
    cases=[(a,4,1),(a,4,2)]+[(p,d,1) for p in (b,c) for d in range(5,10)]
    checks['finite']=[]
    for i,(p,d,j) in enumerate(cases):
        x=current(p,d,j)
        print('current',i,'d,J',d,j,'err',x['relative'],time.time()-start,flush=True)
        checks['finite'].append(x)
        assert x['relative']<1.e-10
    (ROOT/'results/cdri5_check.json').write_text(json.dumps(checks,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':run()
