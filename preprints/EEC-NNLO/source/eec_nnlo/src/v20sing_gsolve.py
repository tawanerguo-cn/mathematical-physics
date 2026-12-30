"""Evaluate the weight-five GPL solution with acb power/log series.
No phase-space or numerical energy quadrature in this file."""
from v20sing_gk import load,parse,root,total_degree,description,X,Q
from v20four_transport import C,S,P,ctx,psum,end_primitive,as_poly
from v20four_hermite import poly
from v20four_anchor import power_words,R,value
from flint import fmpq_poly as Poly
from math import factorial
import json,time,sys

def g_values(a,words,n):
    # G(w;1) from 0, auxiliary centers, regularized endpoint 1.
    labels=set(tuple(w[j:])for w in words for j in range(len(w)+1))
    labels.add(())
    order=sorted(labels,key=len)
    d=min(.22,min((abs(float(q))*.45 for q in a.values() if not q.is_zero()),default=.22))
    target=1-min(.22,min((abs(float(q)-1)*.45 for q in a.values() if not (q-1).is_zero()),default=.22))
    first=power_words(a,R(d),n)
    start={w:C(first(w))for w in labels}
    if not all(q.is_finite()for q in start.values()):raise ArithmeticError('anchor power words')
    center=d
    while center<target:
        radius=min(abs(center-float(q))for q in a.values())
        nxt=min(target,center+.47*radius)
        if nxt<=center:raise ArithmeticError('singular anchor')
        step=C(nxt)-C(center)
        inv={k:S([C(center)-C(q),step]).inv()*step for k,q in a.items()}
        sol={():S([1])}
        for w in order[1:]:
            sol[w]=(inv[w[0]]*sol[w[1:]]).integral()+start[w]
        start={w:psum(v)for w,v in sol.items()}
        center=nxt
    # Local coordinate u=(t-1)/(center-1).
    step=C(center)-1
    inv={k:S([1]) if (q-1).is_zero() else S([0,step])/S([1-C(q),step])for k,q in a.items()}
    sol={():[S([1])]}
    for w in order[1:]:
        sol[w]=end_primitive([inv[w[0]]*v for v in sol[w[1:]]],start[w])
    # Constant in log(1-x), not log((1-x)/(1-center)).
    ell=-(1-C(center)).log()
    return {w:sum((v[0]*ell**j for j,v in enumerate(f)),C(0))for w,f in sol.items()}

def anchor(d,k,z):
    vv={i:value(u,k,z) for i,u in enumerate(d['vletters'])}
    tt={h:value(h,k,z)for state in d['states'] for h in state[3]}
    V=g_values(vv,[s[2]for s in d['states']],ctx.cap)
    T=g_values(tt,[s[3]for s in d['states']],ctx.cap)
    L=C(((1-k)/(1-z*k)).log());Z=C(R(2).zeta())
    from math import prod
    from functools import lru_cache
    @lru_cache(None)
    def log(a):return C(value(a,k,z).log())
    def powers(l):
        return L**l if isinstance(l,int)else prod(log(a)for a in l)
    return [V[tuple(v)]*T[tuple(t)]*powers(l)*Z**c for l,c,v,t in d['states']]

class Evolution:
    def __init__(self,d,z):
        self.states=d['states'];self.mat=d['matrix']
        self.order=sorted(range(len(self.states)),key=lambda i:total_degree(self.states[i]))
        self.den={s:as_poly(poly(parse(s).num,z).coeffs())for s in d['powers']}
        self.poles=[complex(v)for f in self.den.values() for v in f.complex_roots()]
        def polynomial(arr):
            p=Poly()
            for (u,j,h,b),c in arr:
                assert not u and not b
                p[j]+=Q(c)*z**h
            return p
        D=Poly([1])
        for s,h in d['powers'].items():D*=poly(parse(s).num,z)**h
        self.omega=d['powers']
        self.coeffs=[]
        cache={}
        for i,t,b in d['weights'][0]:
            s=str(b)
            if s not in cache:
                v,r=divmod(D,polynomial(b));assert not r
                cache[s]=v
            self.coeffs.append((i,as_poly((polynomial(t)*cache[s]).coeffs())))
    def step(self,start,a,delta,endpoint=False):
        u=P([a,delta])
        X=S([0,1]);power=0;inv=S([1])
        links={}
        for s,base in self.den.items():
            p=base(u);h=p.coeffs()
            if endpoint and h[0].contains(0):
                h=h[1:];links[s]=S([1]);power+=self.omega[s]
            else:
                links[s]=S(p.derivative().coeffs())/S(h)
                if endpoint:links[s]*=X
            inv*=S(h).inv()**self.omega[s]
        inv*=delta
        ys={}
        for i in self.order:
            if not self.mat[i]:
                ys[i]=[S([start[i]])];continue
            terms=[S([])]
            for j,s,c in self.mat[i]:
                for p,r in enumerate(ys[j]):
                    if p==len(terms):terms.append(S([]))
                    terms[p]+=r*links[s]*c
            if endpoint:ys[i]=end_primitive(terms,start[i])
            else:ys[i]=[terms[0].integral()+start[i]]
        M=[S([])]
        for i,A in self.coeffs:
            T=S(A(u).coeffs())
            for h,Q0 in enumerate(ys[i]):
                if h==len(M):M.append(S([]))
                M[h]+=Q0*T
        if not endpoint:
            end=[psum(ys[i][0])for i in range(len(ys))]
            return end+[start[-1]+psum((M[0]*inv).integral())]
        # All negative powers vanish in the physical sum. Record the residual.
        vals=[t*inv for t in M]
        bad=max(float(abs(t[j]).upper()) for t in vals for j in range(power))
        ans=start[-1]
        for p,f in enumerate(vals):
            fac=(-1)**p*factorial(p)
            ans-=sum((f[j]*fac/(j-power+1)**(p+1) for j in range(power,ctx.cap)),C(0))
        return ans,bad
    def path(self,init,x,side,sign=1):
        center=complex(x)
        rad=min(abs(side-h) for h in self.poles if abs(side-h)>1.e-14)
        r=min(.1,.37*rad)
        target=side+(1-2*side)*r+1j*min(.015,r*.2)*sign
        v=init+[C(0)]
        for goal in (center+.23j*sign,target):
            while abs(center-goal)>1.e-14:
                radius=min(abs(center-h)for h in self.poles)
                delta=goal-center
                nxt=center+delta*min(1.,.49*radius/abs(delta))
                if nxt==center:raise ArithmeticError('center too close to a letter for binary64 path placement')
                v=self.step(v,C(center),C(nxt)-C(center))
                center=nxt
        return self.step(v,C(side),C(center)-side,True)

def run(num=1,den=2,n=68,dps=92,sign=1,cross=0):
    if not 0<num<den:raise ValueError('open angle required')
    start=time.perf_counter()
    d=load('cross_g' if cross else 'g');z=Q(num,den)
    ctx.cap=n;ctx.dps=dps
    E=Evolution(d,z)
    x=.4
    if min(abs(x-h)for h in E.poles)<.015:
        x=max([.33,.45,.51,.61,.65,.73,.26],key=lambda p:min(abs(p-h)for h in E.poles))
    init=anchor(d,R(x),R(z))
    print('anchor',x,time.perf_counter()-start,flush=True)
    A,r0=E.path(init,x,0,sign)
    B,r1=E.path(init,x,1,sign)
    res=B-A
    assert res.is_finite()
    row=dict(z=str(z),n=n,dps=dps,sign=sign,cross=cross,point=x,real=res.real.str(45),imag=res.imag.str(10),
             endpoint_negative_power=[r0,r1],seconds=time.perf_counter()-start)
    print(row,flush=True)
    return row

def stripped_GP(z,n=64,dps=82,sign=1):
    """Finite companion in the local-recoil scheme of singlet_fixed.py.
    Return an acb value. The radius only tracks arithmetic errors of the truncation."""
    from fractions import Fraction
    a=Fraction(str(z))
    if not 0<a<1:raise ValueError('open angle required')
    ctx.cap=n;ctx.dps=dps
    h=Q(a.numerator,a.denominator)
    total=C(0)
    for label in ('g','cross_g'):
        d=load(label)
        E=Evolution(d,h)
        x=.4
        if min(abs(x-h0)for h0 in E.poles)<.015:
            x=max([.33,.45,.51,.61,.65,.73,.26],key=lambda p:min(abs(p-t)for t in E.poles))
        init=anchor(d,R(x),R(h))
        left,_=E.path(init,x,0,sign)
        right,_=E.path(init,x,1,sign)
        total+=right-left
    if not total.is_finite():raise ArithmeticError('nonfinite transport')
    return total
if __name__=='__main__':
    row=run(*map(int,sys.argv[1:]))
    label=('cross_' if row['cross'] else '')+row['z'].replace('/','_')+'_'+str(row['n'])+'_'+str(row['sign'])
    (root/('results/v20sing_g_'+label+'.json')).write_text(json.dumps(row,indent=1)+'\n',encoding='utf-8')





