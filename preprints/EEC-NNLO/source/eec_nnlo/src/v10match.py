"""Integrated model of double unresolved limits in the soft-first convention.
No single-real matching implied. The last three columns are scheme dependent."""
from v9dipole import mp,projection,cdr,root,json,names
import sympy as s
from ibp_poles import F,C as N,f,A,A1,W,H,basis,color_table
from functools import lru_cache
def blocks():
    q,g,p,r,t,d,v,l,h,a=s.symbols('q g p r t d v l h a')
    U=(2*F-N)*h+2*N*a
    V=2*N*a
    mix=U*(2*F*q+N*g+f*p)+(2*(2*F-N)*h+V)*(F*(r-q)+N*(t-r)/2)+V*(N*(d-g)+f*(v-p))+l*(N*F*q+(N*N*g+(2*F-N)*f*p)/2)
    dc=l*(F*F*q*q+2*F*q*(N*g+f*p))
    colors=[F**2,F*N,N**2,F*f,N*f]
    for k in (mix,dc):
        assert s.expand(k-sum(c*s.Poly(k,F,N,f).coeff_monomial(c)for c in colors))==0
    return s.lambdify((q,g,p,r,t,d,v,l,h,a),[s.Poly(k,F,N,f).coeff_monomial(c) for k in (mix,dc) for c in colors],'mpmath')
model=blocks()
@lru_cache(None)
def parts(b):
    def B(i,j):return mp.beta(b+i,b+j)
    def q(u,v):return 2*B(u+1,v)-2*B(u+1,v+1)+(1+b)*B(u+1,v+2)-2/(b+v)
    def g(u):return B(u,1)+B(u+1,0)-2*B(u+1,1)+B(u+2,2)-1/(b+u)-1/b
    def p(u):return B(u+1,1)-2*B(u+2,2)/(1+b)
    return q(0,0),g(0),p(0),q(b,0),q(0,b),g(b),p(b)
def eval10(z,e):
    m=projection(z,e)
    l=m((0,0,0));h=m((1,0,0));a=m((0,1,0))
    t=model(*parts(-e),l,h,a)
    scale=(cdr(e)/mp.beta(1-e,1-e))**2
    return [q*scale*(-e if i<5 else e**2) for i,q in enumerate(t)]+[l]
def coef(z,n,r):
    vals=[(w,eval10(z,r*w))for w in (mp.expjpi(2*mp.mpf(k)/n) for k in range(n))]
    return [[mp.re(mp.fsum(w**(-j)*q[i] for w,q in vals))/(n*r**j) for j in range(5)] for i in range(11)]
def run():
    mp.dps=43
    ds=json.loads((root/'results/v9dipole.json').read_text())['points']
    sub=json.loads((root/'results/v10sub.json').read_text())
    tc={c:[0]*5 for c in names}
    for k,r in sub.items():
        for j,t in enumerate(r['remainder']):
            tc[k[:3]][j]+=(2 if k[-1]=='Q' else 1)*mp.mpf(str(s.sympify(t).subs({s.Symbol('Z'+str(i)):s.zeta(i)for i in [2,3,4]}).evalf(43)))
    refs=color_table()
    check=s.lambdify((A,A1,W,H),[refs['RR'][str(c)] for c in (F**3,F**2*N,F*N**2,F**2*f,F*N*f)],'mpmath')
    out={}
    for key,o in ds.items():
        z=mp.mpf(key)
        lo=coef(z,18,mp.mpf('.015'));hi=coef(z,24,mp.mpf('.02'))
        change=max(abs(x-y)/(1+abs(x)) for l,r in zip(lo,hi) for x,y in zip(l,r))
        row={};delta=mp.zero
        for i,(c,ref) in enumerate(zip(names,check(*basis(key)))):
            rr=dict(double_soft=list(map(mp.mpf,o['total'][c])),mixed=hi[i],independent=hi[i+5],triple=[mp.fsum(tc[c][m]*hi[-1][j-m]for m in range(j+1)) for j in range(5)])
            ss=list(map(mp.fsum,zip(*rr.values())))
            delta=max(delta,*[abs(x-y)/(1+abs(x)) for x,y in zip(ref,ss[:2])])
            rr['extension']=ss
            row[c]={k:[mp.nstr(x,20) for x in v]for k,v in rr.items()}
        print(key,mp.nstr(delta,5),mp.nstr(change,5),flush=True)
        assert delta<mp.mpf('1e-20') and change<mp.mpf('1e-16')
        out[key]=dict(high_pole_check=str(delta),change=str(change),colors=row)
    return dict(scope='Double-limit extensions only. Unmatched to the four-body subtraction and finite domains. Do not add to physical result.',powers=list(range(-4,1)),points=out)
if __name__=='__main__':
    (root/'results/v10match.json').write_text(json.dumps(run(),indent=1)+'\n')
