"""Exact D40 split residue and two interval witnesses for the signed divergence."""
import re,itertools,json
from pathlib import Path
from v6ds import v
from v9a_cert import R,ctx,add,mul,coeff,s,D,double
from fractions import Fraction
from functools import lru_cache
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]

def lines(name):
    for line in v.statements(v.src('core/ants.f'),name)[1:-2]:
        if '=' not in line:continue
        key,rhs=line.lower().split('=')
        rhs=rhs.replace('.d0','').replace('d0','')
        assert re.fullmatch(r'[0-9a-z()+*/-]+',rhs),rhs
        rhs=re.sub(r'(?<![a-z0-9])([0-9]+)/([0-9]+)(?![0-9])',r'R(\1,\2)',rhs)
        yield key,rhs

@lru_cache(None)
def residue(name,axis):
    q=sp.Symbol('w')
    inp='s13 s14 s15 s34 s35 s45 s13t5 s34t5 s34t1 s45t1 s45t3 s15t3'.split()
    env={k:sp.Symbol(k) for k in inp}
    env[axis]=1/q
    for key,expr in lines(name):
        if key in ('omx','omy','omz') or key in inp:continue
        if key==name.lower() and axis not in expr and 's1345**2' not in expr:
            if key not in env:env[key]=sp.Integer(0)
            continue
        env[key]=eval(expr,{'__builtins__':{},'R':sp.Rational},env)
    c=sp.diff(env[name.lower()],q)
    assert not c.has(q)
    c=sp.factor(c)
    assert set(str(z) for z in c.free_symbols)<=set(inp[:6])
    return c

def evalpoly(p,env):
    if p.is_Number:return R(int(p.p))/int(p.q)
    if p.is_Symbol:return env[str(p)]
    if p.is_Add:return sum(evalpoly(w,env) for w in p.args)
    if p.is_Mul:
        ans=R(1)
        for w in p.args:ans*=evalpoly(w,env)
        return ans
    if p.is_Pow:return evalpoly(p.base,env)**int(p.exp)
    raise ValueError(p)

def a40():
    a,b,c,x,h=sp.symbols('a b c x h')
    env=dict(zip('s12 s13 s14 s23 s24 s34'.split(),[a,b*x,b*(1-x),c*x,c*(1-x),h]))
    for key,expr in lines('A40'):
        env[key]=eval(expr,{'__builtins__':{},'R':sp.Rational},env)
    # The h^-2 term vanishes for d=0, the h^-1 residue plus the average d^2 term
    W=env['wt']/env['s13']/env['s24']
    assert sp.cancel(W.subs(h,0))==0
    R1=sp.diff(W,h).subs(h,0)
    A=(b/c+c/b+2*a*(a+b+c)/(b*c))
    diff=sp.cancel(R1+4*x*(1-x)*a*(a+b+c)/(b*c)-A*2*(x/(1-x)+(1-x)/x+x*(1-x)))
    assert diff==0,diff
    return True

def event(w):
    M=R(13)/25;S=M*M;x=R(43)/100
    I=mul(M/2,(0,0,1,1));K=mul(x*M/2,(0,0,-1,1));l=mul((1-x)*M/2,(0,0,-1,1))
    t=R(7)/25;X=R(14)/25
    A,B,C=coeff(t*X,(1-t)*X,1-X)
    H=A*t+C*(1-t);u=B*t*X+C*(1-X)
    v=mul(X*(s(I,K)*H*(1-H)).sqrt(),(R(4)/5,R(3)/5,0,0))
    j=add(mul(X*(1-H),I),mul(X*H,K),v)
    i=add(mul(1-X*(1-t)-u,I),mul(u,K),mul(-(B-C)/(A-C),v))
    k=add(I,K,mul(-1,i),mul(-1,j))
    d,e,f=w
    norm=R(d*d+e*e+f*f).sqrt()
    r=mul((1-S)/(2*M),(d/norm,e/norm,f/norm,1))
    return i,j,k,l,r

def W(p,r):
    m,n=double(*p)
    a,b,c=s(m,r),s(m,n),s(n,r)
    return 2*a*(b*b+c*c+2*a)/((a+b)*(a+c)*(b+c))

def witness(w):
    i,j,k,l,r=event(w)
    u=(i,j,k,l);v0=i,l,k,j
    for p in u+(r,):assert s(p,p).contains(0)
    Q=add(i,j,k,l,r);assert (s(Q,Q)-2).contains(0)
    mn=min(float(s(p,q).lower()) for p,q in itertools.combinations(u+(r,),2))
    assert mn>1.e-6
    I,K=D(i,j,k)
    assert s(K,l).contains(0)
    def ev(p,name,axis):
        env=dict(zip('s13 s14 s15 s34 s35 s45'.split(),[s(a,b) for a,b in itertools.combinations(p,2)]))
        return evalpoly(residue(name,axis),env)
    a,c=ev(u,'D40a','s34t5'),ev(u,'D40c','s34t5')
    b,d=ev(v0,'D40a','s45t3'),ev(v0,'D40c','s45t3')
    delta=(a+b+c+d)/2
    weights=a-delta,b-delta,c,d
    assert sum(weights).contains(0)
    T=[W(p,r)for p in [u,v0,(i,j,l,k),(i,l,j,k)]]
    total=-sum(t*z for t,z in zip(T,weights))/16
    triples=list(itertools.permutations(range(5)))
    q=u+(r,)
    zeros=[];bound=1.
    for perm in triples:
        i1,j1,k1,l1,m1=perm
        A,B=D(q[i1],q[j1],q[k1])
        for axis,p in enumerate((A,B)):
            if s(p,q[l1]).contains(0):zeros.append([list(perm),axis])
            else:bound=min(bound,float(s(p,q[l1]).lower()))
        m,n=double(q[i1],q[j1],q[k1],q[l1])
        bound=min(bound,float(s(m,q[m1]).lower()),float(s(n,q[m1]).lower()))
    assert len(zeros)==2 and bound>0,(zeros,bound)
    cut=R(1)/10**10
    caps=[cut/(4*p[3]*r[3]) for p in u]
    rem=R(0)
    for p,qf in zip(u,caps):
        for t,z in zip(u,caps):
            if p is not t:assert (s(p,t)/(4*p[3]*t[3])).sqrt()>qf.sqrt()+z.sqrt()
        L=2*qf.sqrt()
        rr=mul(r[3],tuple(e/p[3]+(-L).union(L) for e in p[:3])+(1,))
        C=[W(t,rr) for t in [u,v0,(i,j,l,k),(i,l,j,k)]]
        rem+=sum(v*z for v,z in zip(C,weights))*qf/16
    print('remaining',rem)
    assert not rem.contains(0)
    assert not total.contains(0)
    return dict(remaining=[float(rem.lower()),float(rem.upper())],remaining_arb=str(rem),axis=w,original_min=mn,other_min=bound,zeros=zeros,T=list(map(str,T)),weights=list(map(str,weights)),total=str(total),value=float(total))
def run():
    with ctx.workdps(65):
        out=[]
        for w in [(3,4,0),(-4,-3,0),(0,1,-2),(1,1,1),(-1,-1,-1)]:
            rec=witness(w);out.append(rec);print(w,rec['value'])
        assert min(y['value'] for y in out)<0<max(y['value'] for y in out)
    return dict(witness=out,a40=a40(),formulas={k+'_'+j:str(residue(k,j)) for k in ['D40a','D40c'] for j in ['s34t5','s45t3']})
if __name__=='__main__':
    out=run()
    (ROOT/'results/v10a_split.json').write_text(json.dumps(out,indent=1)+'\n')
