"""Cross-check all color/flavor layers by a sum of physical squares.
All momenta represent one common phase space. No IR integration here.
"""
from rr_all3 import *
from idt5_check import colors
import json
@lru_cache(None)
def T(n):
    q=[]
    for i,j in combinations(range(n),2):
        a=np.zeros((n,n),complex);a[i,j]=a[j,i]=.5;q.append(a)
        a=np.zeros((n,n),complex);a[i,j]=-.5j;a[j,i]=.5j;q.append(a)
    for i in range(1,n):q.append(np.diag([1]*i+[-i]+[0]*(n-i-1))/np.sqrt(2*i*(i+1)))
    tr=np.einsum('aij,bjk,ckl->abcil',q,q,q,optimize=True)
    v=np.array([tr.transpose(*np.argsort(order),3,4).ravel() for order in g.orders])
    return (v@v.conj().T).real
lineorders=(tuple(range(5)),t.V,t.X,(2,1,0,3,4))
@lru_cache(None)
def gram4(n):
    c=colors(n)
    h=np.vstack([c.transpose(0,1,*[2+int(i) for i in np.argsort(o[:4])]).reshape(3,-1) for o in lineorders])
    return (h@h.conj().T)
def spin4(p):
    m=[]
    for o in lineorders:
        P,S,A,B=t.currents(p,o)
        m.extend([P,S,(A-B)/2])
    m=np.asarray(m)
    return m@m.conj().T
def physical(n,e,G4,G3):
    # Matrix elements summed with charges before squaring.
    norm=n*sum(q*q for q in e)*32
    h=((gram4(n)*G4).reshape(4,3,4,3).sum(axis=(1,3))).real
    def sq(weights):
        a=np.asarray(weights)
        return a@h@a
    distinct=sum(sq([u,v,0,0]) for u,v in combinations(e,2))
    identical=sum(sq([u,u,-u,-u])/4 for u in e)
    gluon=(T(n)*G3).sum()/(n*192)
    assert min(distinct,identical,gluon)>=-1.e-7
    return np.array([gluon,(distinct+identical)/norm])
def audit(p):
    v=kernel(p)
    assert v['total'][5]==0 and np.isclose(sum(z*w for i,j,z,w in measurement(p)),.5)
    G3=g.gram(p,ward=False)[0]
    G4=np.mean([spin4(p[list(o)]) for o in ORD],axis=0)
    out={}
    for n in (2,3,4):
        for e in [[1],[1,-1],[1,1],[2,-1,-1,2,-1]]:
            w=weights(n,e)
            u=np.array([v[q]@w for q in ['qqggg','qqqqg']])
            r=physical(n,e,G4,G3)
            out[str((n,e))]=dict(physical=r.tolist(),projected=u.tolist(),scaled_error=(abs(u-r)/(1+abs(r))).tolist())
    return dict(p=p.tolist(),stripped={k:a.tolist() for k,a in v.items()},checks=out)
def run(size=6):
    rng=np.random.default_rng(13221)
    data=[audit(b.event(rng)) for _ in range(size)]
    err=np.max([d['scaled_error'] for item in data for d in item['checks'].values()],axis=0)
    print('5-parton projection errors',err,flush=True)
    assert np.max(err)<1.e-9
    return dict(convention='dPi5, resolved, coefficients in order '+str(NAMES),max_scaled_err=err.tolist(),samples=data)
if __name__=='__main__':
    data=run()
    (ROOT/'results/rr_all3_check.json').write_text(json.dumps(data,indent=2)+'\n')
