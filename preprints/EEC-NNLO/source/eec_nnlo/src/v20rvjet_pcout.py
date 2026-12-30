"""Exact extraction of selected fourth-order residues before pentagon pinches."""
from v20rvjet_pcirc import *
@lru_cache(None)
def integrate(f):
    num,den=sy.fraction(sy.cancel(f))
    c,fac=sy.factor_list(den)
    z=[]
    for var in (u,v):
        k=sum(m for p,m in fac if p.has(var))
        z.append(k)
    if all(p in (u+1,v+1)for p,m in fac):
        def inner(m,p):
            return sy.Add(*(sy.binomial(m,k)*(-1)**(m-k)*(sy.log(2)if k+1==p else (sy.Rational(2)**(k+1-p)-1)/(k+1-p))for k in range(m+1)))
        return sy.expand(sum(w*inner(i,z[0])*inner(j,z[1])/c for (i,j),w in sy.Poly(num,u,v).terms()))
    return sy.simplify(sy.integrate(sy.integrate(f,(u,0,1)),(v,0,1)))
def run0(subset,color='FFF'):
    slabs={}
    for i,j in product(range(3),repeat=2):
        arr=list(chart(i,j,color,subset))
        if arr:
            v0=sy.expand(sum(integrate(t[-1])for t in arr))
            slabs[str((i,j))]=dict(nonzero=len(arr),K=v0,faces=arr)
    return dict(E=subset,slabs=slabs,coefficient=sy.expand(sum(z['K']for z in slabs.values())))
def vals(d):return [d['coefficient'],[(k,v['K'])for k,v in d['slabs'].items()]]
def run(color):
    A=selected(color);B=tuple(e for e in lattice(color)if e not in A)
    out={}
    for tag,subset in [('hard',A),('easy',B)]+[(str(e),(e,)) for e in (*A,*B)]:
        try:
            d=run0(subset,color)
            out[tag]=d
            print(tag,vals(d),flush=True)
        except AssertionError as exc:
            print('unsupported',tag,exc,flush=True)
        (results/f'v20rvjet_pcout_{color}.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    for c0 in sys.argv[1:]or ['FFF']:run(c0)

