"""Exact single-particle x^p projection of SIA coefficients (He et al 2503.20441v2)."""
import json
from math import comb
from collections import defaultdict
from functools import lru_cache
import sympy as s
from moments_ggg_weight import integrate,split,v,numerical,ROOT
from endpoints import total,CF,F,S,CA
tab=json.loads((ROOT/'data/moments_sia.json').read_text())['terms']
@lru_cache(None)
def frac(i,j,k):
    return tuple(split(v**i*(v-1)**j*(v+1)**k,v,(0,1,-1)))
@lru_cache(None)
def kernel(p,i,j,k,w):
    if w and w[0]>=8:
        assert len(w)==1 and i==j==k==0
        if w[0]==8:return s.Integer(1)
        t=w[0]-9
        return sum((-1)**(l+t)*s.binomial(p,l)*s.factorial(t)/l**(t+1) for l in range(1,p+1))
    return sum(g*integrate(b,n,w) for b,n,g in frac(p+i,j,k))

def project(p,target):
    terms=defaultdict(int)
    for label,arr in tab.items():
        for u,w,c in arr:
            n,f,a,r,h,i,j,k,*z=u
            if label[1]=='p':r+=1
            if (n,f,a,r,h)!=target:continue
            g=s.Rational(c)*dict(g=s.Rational(1,4),v=s.Rational(1,2),p=1)[label[1]]
            for t,q in enumerate(z,2):
                if q:g*=s.zeta(t)**q
            terms[i,j,k,tuple(w)]+=g
    return s.expand(sum(c*kernel(p,*k) for k,c in terms.items() if c))

def alt(x):
    known={'GM':s.log(2)}
    for k in range(1,6):
        known['G'+'0'*k+'M']=(1-s.Rational(1,2**k))*s.zeta(1+k)
    return s.expand(x.subs(known))

def run():
    out={}
    for label,target in [('S',(3,0,0,0,1)),('ff',(3,1,0,2,0)),('A',(1,1,0,0,0)),('Bf',(2,1,0,1,0)),('BFF',(2,2,0,0,0)),('BFA',(2,1,1,0,0)),('FFF',(3,3,0,0,0)),('FFA',(3,2,1,0,0)),('FAA',(3,1,2,0,0)),('FFf',(3,2,0,1,0)),('FAf',(3,1,1,1,0))]:
        out[label]={}
        for p in (2,1):
            z=alt(project(p,target))
            print(label,p,'GPL',len(z.free_symbols),flush=True)
            val=numerical(z)
            print('H',val,flush=True)
            out[label][p]=dict(exact=str(z),num_GPL=len(z.free_symbols),decimal=str(val))
            if label=='S' and p==2:
                sing=dict(V0_over_kappa=str(s.expand(z/8)),decimal=str(val/8),digits_recheck=str(numerical(z/8,dps=84)))
                (ROOT/'results/moments_singlet.json').write_text(json.dumps(sing,indent=2))
            if p==1:
                pol=s.Poly(total(target[0]),CF,CA,F,S)
                rate=pol.coeff_monomial(tuple(target[1:]))*2**(target[0]-1)
                er=s.expand(z-rate)
                residual=numerical(er,dps=40)
                print('N2 residual',residual,flush=True)
                out[label][p]['residual']=str(residual)
                assert abs(residual)<s.Rational(1,10**29)
            if p==2 and target[0]<3:
                dmz=json.loads((ROOT/'data/endpoints_dmz.json').read_text())
                from endpoints import _read
                want=s.Poly(_read(dmz['heeq'+str(target[0])])+_read(dmz['heeg'+str(target[0])]),CF,CA,F,S).coeff_monomial(tuple(target[1:]))
                residual=numerical(z-want,dps=40)
                print('N3 low',residual,flush=True)
                assert abs(residual)<s.Rational(1,10**29)
            if label=='ff' and p==2:
                hard=s.sympify(json.loads((ROOT/'results/moments_hard.json').read_text())['Hq3_ff'])
                assert s.expand(z-hard)==0
            (ROOT/'results/moments_sia.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
