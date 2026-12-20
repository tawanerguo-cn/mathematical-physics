"""Exact D5 non-ordered cone, B40 spin residue and log-domain areas."""
from collections import Counter, defaultdict
from functools import lru_cache
from math import prod
import json
import sympy as s
import v5ds as v
import v6ds as h

# b=t lambda, lambda=rho c. The three minima can be applied simultaneously
# because every denominator mass has a term attaining all three minima.
weights=((0,0,0,1,0,0,0,0,0,0),
         (0,1,1,1,1,1,0,2,1,1),
         (0,1,1,1,1,1,1,2,2,2))
ray=tuple(map(sum,zip(*weights)))

def cdr():
    q=v.q
    one,x,X,b,y,Y,c,u,z,Z=q.ctx(5).gens()
    one=0*one+1
    def low(P,w):
        p=P.to_dict()
        k={e:sum(int(j)*i for j,i in zip(e,w)) for e in p}
        n=min(k.values())
        return n,q.ctx(5).from_dict({e:i for e,i in p.items() if k[e]==n})
    @lru_cache(None)
    def mass(d,w):
        return low(q.mass(d),w)
    rows=defaultdict(q.new)
    for ds,p,l,w in q.blocks():rows[ds]+=(l+1)*4**p*w
    counts=[]
    for wt in (*weights,ray):
        denom=Counter()
        terms=[]
        res=Counter()
        for ds,R in rows.items():
            if not R:continue
            n,P=low(R,wt)
            n-=sum(mass(d,wt)[0] for d in ds)
            res[n]+=1
            if wt!=ray:continue
            for d in ds:
                assert mass(d,ray)[0]==sum(mass(d,w)[0] for w in weights)
            if n==-12:
                terms.append((ds,P))
                denom|=Counter(ds)
        counts.append(min(res))
    assert counts==[-1,-5,-6,-12]
    def sub(P):return P.compose(one,x,X,b,y,Y,c,u,c*x,c*X)
    num=sub(sum(P*prod(mass(d,ray)[1] for d in (denom-Counter(ds)).elements()) for ds,P in terms))
    den=sub(prod(mass(d,ray)[1] for d in denom.elements())*1024)
    B,F=v.B(y,Y,c)
    left=num*sub(prod(F))*4*b*c
    right=den*sub(B)
    assert left==right
    return dict(grouped_bound=counts,groups=len(terms),terms=len(left),residue_error=len(left-right))

def antennas():
    x,X,t,c,u,z,Z,Y,y=s.symbols('x X t c u z Z Y y',positive=True)
    out={}
    for wt in (*weights,ray):
        a,P,Q,B,J,K,C,U,L,R=[v.W(n,m) for n,m in zip(wt,[1,x,X,t,y,Y,c,u,c*z,c*Z])]
        ants={}
        for n,(i,j,k,l,m,h0) in enumerate(((P,Q,B,J,K,C),(J,K,C,P,Q,B)),1):
            ants['E'+str(n)]=v.antenna('E40i',dict(s13=i,s14=j,s15=k,s34=U,s35=L,s45=R))
            ants['B'+str(n)]=v.antenna('B40i',dict(s12=k,s13=i,s14=j,s34=U,s23=L,s24=R))
            ants['A'+str(n)]=h.a40(a,i,k,l,h0,L)
            ants['sdC'+str(n)]=v.triple('sd30y5map',k,i,L)
            ants['sdD'+str(n)]=v.triple('sd30y5map',i,k,L)
            ants['a3'+str(n)]=v.antenna('A30y5',dict(yau=k,yub=R,yab=j))
        for name,k in ants.items():out.setdefault(name,[]).append(k.k)
        if wt==weights[1]:
            for name in ('E1','B1'):
                assert s.cancel(ants[name].c+2*(x*Z-X*z)**2/(u**2*(x+X)**2*(z+Z)**2))==0
    G=(x*x+X*X)/(u*(x+X)**2)
    assert s.cancel((t*c*ants['E1'].c).subs({z:x,Z:X})-2*G)==0
    assert s.cancel(ants['B1'].c.subs({z:x,Z:X}))==0
    assert s.cancel((t*c*ants['a31'].c).subs(Z,X)-2)==0
    assert s.cancel((t*c*ants['A2'].c).subs(z,x)-4/(x*y))==0
    assert s.cancel((t*c*ants['sdD1'].c).subs(z,x)-2)==0
    return dict(bounds=out,checks=7,errors=[0]*7)

def collinear():
    a,b,c,x,w,r=s.symbols('a b c x w r')
    y=x+r*w
    Z={k:v.W(0,h) for k,h in zip('s12 s13 s14 s23 s24 s34'.split(),[a,b*x,b*(1-x),c*y,c*(1-y),r**2])}
    q=v.antenna('B40',Z).c
    F=q*r**4
    assert all(s.cancel(s.diff(F,r,n).subs(r,0))==0 for n in (0,1))
    res=s.factor(s.diff(F,r,2).subs(r,0)/2)
    T=(2*a*(a+b+c)+b*b+c*c)/(b*c)
    P=x*x+(1-x)**2
    assert s.cancel(res.subs(w**2,2*a*x*(1-x)/(b*c))-P*T)==0
    assert s.cancel(res-P*T+2*(a+b+c)*(w**2-2*a*x*(1-x)/(b*c)))==0
    return dict(residue=str(res),average_check=0)

def areas():
    alpha=s.Symbol('alpha')
    extra=s.integrate((4+alpha)/3-1,(alpha,0,s.Rational(1,2)))+s.integrate(1-alpha,(alpha,s.Rational(1,2),1))
    rest=1-extra
    assert extra==s.Rational(1,3)
    from v6ds import angular
    j=s.sympify(angular()['angular_factor'])
    factor=2*s.Rational(1,4)*s.Rational(1,4)
    return dict(ordered='1/2',extra=str(extra),post=str(rest),total=str(extra+s.Rational(1,2)),
                extra_kernel=str(j*factor*extra),total_kernel=str(j*factor*(extra+s.Rational(1,2))),
                total_M0=str(j*factor*(extra+s.Rational(1,2))*2*s.pi))

def endpoint():
    # alpha_4 or alpha_3 = eps, lambda/c = r eps, t=b/lambda bounded and small.
    # s_45>=s_34 implies eps >= const lambda/c. All mass denominators are
    # sums of positive monomials, including a term attaining all four minima.
    q=v.q
    rows=defaultdict(q.new)
    for ds,p,l,w in q.blocks():rows[ds]+=(l+1)*4**p*w
    def low(P,w):
        return min(sum(int(j)*i for j,i in zip(e,w)) for e in P.to_dict())
    @lru_cache(None)
    def mass(d,w):
        return low(q.mass(d),w)
    out=[]
    for wt in ((0,1,2,1,1,1,0,2,1,2),(0,2,1,1,1,1,0,2,2,1)):
        ww=(*weights,wt)
        total=tuple(map(sum,zip(*ww)))
        for ds in rows:
            for d in ds:
                assert sum(mass(d,w) for w in ww)==mass(d,total)
        rr=min(low(P,wt)-sum(mass(d,wt) for d in ds) for ds,P in rows.items() if P)
        assert rr==-5
        a,x,X,b,y,Y,c,u,z,Z=[v.W(n,s.Symbol(t)) for n,t in zip(wt,'axXbyYcuzZ')]
        rec=[rr]
        for i,j,k in ((x,X,b),(y,Y,c)):
            E=v.antenna('E40i',dict(s13=i,s14=j,s15=k,s34=u,s35=z,s45=Z))
            B=v.antenna('B40i',dict(s12=k,s13=i,s14=j,s34=u,s23=z,s24=Z))
            rec.extend((E.k,B.k))
            if i==x:
                assert E.k==-4 and s.cancel(E.c)==0
                rec.append(0)
        out.append(rec)
    return dict(columns=['RR','E1','B1','E1_residue','E2','B2'],rows=out)

def ordered_endpoints():
    q=v.q
    a,x,X,b,y,Y,c,u,z,Z=q.ctx(5).gens()
    out=[]
    for leg in (3,4):
        wt=(0,1,1,0,1,1,0,2,1,2) if leg==4 else (0,1,1,0,1,1,0,2,2,1)
        def low(P,w=wt):
            p=P.to_dict()
            k={e:sum(int(j)*i for j,i in zip(e,w)) for e in p}
            n=min(k.values())
            return n,q.ctx(5).from_dict({e:i for e,i in p.items() if k[e]==n})
        @lru_cache(None)
        def mass(i):return low(q.mass(i))
        rows=defaultdict(q.new)
        for ds,p,l,w in q.blocks():rows[ds]+=(l+1)*4**p*w
        denom=Counter(); terms=[]
        for ds,R in rows.items():
            if not R:continue
            n,P=low(R)
            n-=sum(mass(d)[0] for d in ds)
            assert n>=-4
            if n==-4:
                terms.append((ds,P))
                denom|=Counter(ds)
        def sub(P):
            if leg==4:return P.compose(a,x,X*b,b,y,X*c,c,X*z,z,Z)
            return P.compose(a,x*b,X,b,x*c,Y,c,x*Z,z,Z)
        num=sub(sum(P*prod(mass(d)[1] for d in (denom-Counter(ds)).elements()) for ds,P in terms))
        den=sub(prod(mass(d)[1] for d in denom.elements())*1024)
        def target(x,y,b):
            V=z if leg==4 else Z
            U=x+y
            k=y if leg==4 else x
            return sub(2*(b*u*U*V-k*k*V**2)),sub(u*u*U*U*V*V)
        n1,d1=target(x,X,b)
        n2,d2=target(y,Y,c)
        left=num*d1*d2*b*c*8
        right=den*(n1*d2+n2*d1)*(b*b+c*c+2*a*(a+b+c))
        assert left==right
        nt,R,vv,D,S=s.symbols('k B d z Z',positive=True)
        K=nt*vv
        cs=[K,vv*nt,R,nt*D,S,D] if leg==3 else [vv*nt,K,R,nt*D,D,S]
        cs[1 if leg==3 else 0]=s.Symbol('p',positive=True)
        xx,XX,bb,uu,zz,ZZ=[v.W(w,n) for w,n in zip((wt[1],wt[2],0,2,wt[8],wt[9]),cs)]
        E=v.antenna('E40i',dict(s13=xx,s14=XX,s34=uu,s15=bb,s35=zz,s45=ZZ))
        B=v.antenna('B40i',dict(s12=bb,s13=xx,s14=XX,s34=uu,s23=zz,s24=ZZ))
        # The small leg has dot(I,p_small)=k s_I5. Distinguish the independent s_i5.
        col={vv:R}
        T=2*(R*nt*D*(xx.c+XX.c)*D-K**2*D**2)/(nt*D*(xx.c+XX.c)*D)**2
        assert E.k==B.k==-4
        assert s.cancel((B.c-T).subs(col))==s.cancel((E.c-T).subs(col))==0
        out.append(dict(leg=leg,groups=len(terms),monomials=len(left),residual=len(left-right),antenna_error=0))
    return out

def matching():
    # Laurent finite part of the 2D Riesz pair at fixed |h|=1.
    h=s.Symbol('h')
    a=s.Rational(1,2)
    regular=s.gamma(1+h)*s.gamma(a-h)/(s.gamma(1-h)*s.gamma(a+h))
    assert regular.subs(h,0)==1
    shift=s.simplify(-s.diff(regular,h).subs(h,0)/2)
    assert s.expand_log(shift,force=True)==-2*s.log(2)
    # Two ends, kernel, weighted dlog(b)/dlog(d), log(1/lambda).
    factor=2*s.Rational(1,4)*(a*s.Rational(2,3)+a*2)*a
    assert factor==s.Rational(1,3)
    return dict(riesz_shift=str(s.expand_log(shift,force=True)),area_factor=str(factor),
                model_M0=str(-5*s.pi**3/8*factor*s.expand_log(shift,force=True)))

def proof():
    return dict(trace=cdr(),ant=antennas(),spin=collinear(),areas=areas(),matching=matching(),endpoint=endpoint(),ordered=ordered_endpoints())

if __name__=='__main__':
    out=proof()
    (v.ROOT/'results/v7ds.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
