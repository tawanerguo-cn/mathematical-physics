"""Exact four-dimensional projection of the archive PP sector and its analytic regulator."""
from pure5_pp import *
from functools import lru_cache
k=s.Symbol('k')
@lru_cache(None)
def base(kind,n):
    if n==0:
        if kind=='H':
            return [-1/k**2,1/k**2,-1/(1-k),-1/(1-k),1/k+1/k**2-1/(1-k)]
        if kind=='plain':return [s.S.Zero,1/(k**2*(1-k)),0,0,0]
        a=kind
        return [-sum(k**(-j)/(j-a)**2 for j in range(a+1,3)),
                sum(k**(-j)/(j-a) for j in range(a+1,3)),k**(-a),k**(-a),2*k**(-a)]
    prev=base(kind,n-1)
    v=[-k*s.diff(f,k) for f in prev]
    v[0]+=prev[1];v[1]+=prev[2]+prev[3]*k/(1-k)
    return list(map(s.cancel,v))
def inverted(f,H=False):
    a,b=s.fraction(s.cancel(f))
    q,r=s.div(a,b,t)
    ans=[s.S.Zero]*5
    def add(c,arr):
        for i,v in enumerate(arr):ans[i]+=c*v
    if r:
        assert not H
        for root in s.roots(b,t):
            res=s.cancel(r/s.diff(b,t).subs(t,root)).subs(t,root)
            add(res,base(int(root),0))
            q+=res/(t-root)
        assert s.cancel(q-f)==0
        q,_=s.div(a,b,t)
    for (n,),c in s.Poly(q,t).terms():add(c,base('H' if H else 'plain',n))
    return [s.factor(c.subs(k,1-z)) for c in ans]

def answer():
    rows,_=mellin(sector())
    out=[]
    for pole,reg,extra in rows:
        vp=inverted(pole);vr=inverted(reg)
        ve=[s.factor(a+b) for a,b in zip(inverted(extra),inverted(pole,True))]
        out.append([vp,vr,ve])
    return out
if __name__=='__main__':
    t0=answer()
    for m in t0:print(m)
    out=dict(columns=['FFF','FFA','FAA'],rows=['pole','regular_blocks','singular_blocks_finite_part'],
             basis=['1','L','L^2/2','L*log(z)-Li2(1-z)','zeta(2)'],L='-log(1-z)',
             expression=[[[str(e) for e in row] for row in vec] for vec in t0])
    (ROOT/'results/pure5_exact.json').write_text(json.dumps(out,indent=2)+'\n')
