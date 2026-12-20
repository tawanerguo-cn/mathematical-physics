"""Independent Lorentz-cone Laplace identity and angular value tables at D=10."""
from v4loop import *
from cdrq5_j2_integral import sph,poch,PAIRS,H
from itertools import product
from math import comb
from phase_mom3 import hypergeom
def deg(e):
    r=[0]*4
    for m,(i,j) in zip(e,edges):
        r[i]+=m;r[j]+=m
    return r
@lru_cache(None)
def laplace(e):
    n=sum(e);d=deg(e);x=F(0)
    for q in product(*(range(i+1) for i in e)):
        u=deg(q)
        if any(i%2 for i in u):continue
        E=tuple(t for t,m in zip(edges,q) for _ in range(m))
        x+=sph(E)(4)*prod(poch(i,j)(4)*1 for i,j in zip(u,d))*((-1)**sum(q)*prod(comb(i,j) for i,j in zip(e,q)))
    return x/(2**n*rise(F(16),n)*rise(F(12),n))
def check(code):
    t=time.time()
    name=load('v4loop_'+code+'10.json')['input']
    op=Projection(10,4);zs=(ROOT/'data/nine_z.txt').read_text().split()
    obj=load(name)
    outs=[]
    for J in [1,2]:
        p=reduced(obj,10,J,None)
        source=load('v4loop_'+code+'10'+('j2' if J==2 else '')+'.json')
        assert source['sha']==hashlib.sha256((ROOT/'results'/name).read_bytes()).hexdigest()
        for c,P in p.items():
            v=source['cuts'][c];q=fold(P)
            inc=sum(laplace(tuple(map(int,e)))*a for e,a in q.terms())
            assert inc==F(v['inc'])
            rows=read(v['terms'])
            if J==1:assert op.sum(P)==rows
            with mp.workdps(48):
                points=[]
                for x in zs:
                    z=mp.mpf(x)
                    l=op.value(rows,z)
                    r=op.factor(z)*mp.fsum(rat(a)*z**e*hypergeom(i+9,22+j,z,48) for (e,i,j),a in rows.items())
                    points.append(dict(z=x,value=mp.nstr(l,32),euler_delta=float(abs(l-r)/(1+abs(l)))))
                err=max(y['euler_delta'] for y in points)
                print(code,J,c,'error',err,'time',time.time()-t,flush=True)
                assert err<1.e-32
            outs.append(dict(J=J,col=c,integral=str(inc),points=points))
    return outs
if __name__=='__main__':
    for code in 'sqg':
        o=check(code)
        (ROOT/'results'/('v4phasecheck_'+code+'.json')).write_text(json.dumps(dict(code=code,
          scope='D=10, stripped Gamma, all 6 pairs, finite external J only, no UV counterterms. Integral normalized to phase volume.',rows=o),indent=1)+'\n')
