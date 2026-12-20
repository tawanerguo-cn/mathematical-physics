"""Gamma products, analytic regulation and Laurent convolution for E_2 and E_3."""
from v20backneg_gamma import *
if __name__=='__main__':install(865)
import sympy as sy
from flint import fmpq_series as Series,ctx
Z=(1,sy.zeta(2),sy.zeta(3),sy.zeta(2)**2)
ctx.cap=12
def cut(q,n=5):return q.truncate(n)
def frac(p,d,n=5):
    assert d[0]
    return P((Series(p.coeffs(),prec=n)/Series(d.coeffs(),prec=n)).coeffs())
@lru_cache(30000)
def laurent(g,j):
    # Each entry is Gamma(m+(a+k*q)b)^s. q is chi+1 only for the free axis.
    # Include 1/(2h), gamma normalization, and the j rapidity residues here.
    p=P([1]);d=P([2,2]);bval=-j;pole=0
    regs=[sum((a**m)*s for i,a,k,s in g)+(-1)**m-1-2**m-(-2)**m for m in (2,3,4)]
    dreg=[sum(k*a**(m-1)*s for i,a,k,s in g)for m in (2,3,4)]
    assert sum(a*s for i,a,k,s in g)==-1 and not sum(k*s for i,a,k,s in g)
    f=Counter()
    for i,a,k,s in g:
        for x in (range(1,i) if i>0 else range(i,1)):
            f[x,a,k]+=s if i>0 else -s
    deriv=P([])
    for (x,a,k),s in f.items():
        if not s:continue
        if not x:
            bval+=s
            if a:
                t=P([a])
                if k:deriv+=Q(k*s,a)
            else:
                if not k:
                    if s>0:return ()
                    raise ValueError(('unregulated',g))
                pole-=s
                t=P([k])
        else:
            t=P([x,a])
            if k:deriv+=frac(P([0,k*s]),t)
        if s>0:p=cut(p*t**s)
        else:d=cut(d*t**(-s))
    if pole<0:return ()
    assert pole in (0,1)and bval>=-5,(g,pole,bval)
    r=frac(p,d)
    e=Q(regs[0],2);f=-Q(regs[1],3);g0=Q(regs[2],10)+e*e/2
    m=Q(dreg[0]);n=-Q(dreg[1]);l=Q(2*dreg[2],5)+e*m
    t=[]
    for k,a,f0,h0 in [(0,0,Q(1),Q(0)),(2,1,e,m),(3,2,f,n),(4,3,g0,l)]:
        if bval+k>-1:continue
        if pole:
            t.append((1,bval+k,a,cut(r*f0)))
            t.append((0,bval+k,a,cut(r*(f0*deriv+h0))))
        else:t.append((0,bval+k,a,cut(r*f0)))
    return tuple(t)
def atom(A,c,p,g,j):
    for h,t,k,w in laurent(g,j):
        W=cut(w*p)
        for i,y in enumerate(W.coeffs()):
            if i+t<0 and y:A[c,i+t,h,k]+=y
def formatted(T):
    Y=defaultdict(lambda:sy.S.Zero)
    for (c,j,h,k),q in T.items():
        if q:Y[c,j,h]+=sy.Rational(str(q))*Z[k]
    return [[c,j,h,str(sy.expand(q))]for (c,j,h),q in sorted(Y.items())if q]
def calc(u):
    j=2 if u!=3 else 3
    A=defaultdict(Q)
    cnt=Counter()
    missed=Counter()
    for tag,c,v,l,x,p in data(u):
        cnt[tag]+=1
        g=gamma_args(u,tag,v,l,x)
        if g is None:
            missed[tag]+=1
            continue
        atom(A,c,p,g,j)
    d=dict(u=u,total=sum(cnt.values()),missed=sum(missed.values()),profiles=[[tag,n]for tag,n in missed.items()],
           rows=formatted(A))
    print('beta',u,d['total'],d['missed'],len(missed),len(A),usage(),flush=True)
    (results/f'v20backneg_beta{u}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    for u in (list(map(int,sys.argv[1:]))or(3,2,1)):calc(u)

