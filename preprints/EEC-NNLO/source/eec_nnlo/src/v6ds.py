"""D5 ordered overlap. Exact residues from the pinned antennae and the CDR trace."""
from collections import Counter, defaultdict
from functools import lru_cache
from math import prod
import json
import sympy as s
import v5ds as v

def linear(a,b,c,r):
    """Derivative of q h A40 in xi at q=xi=0, for either reflected order."""
    return ((3*r*r-2*r-2)*a*a+(6*r*r-6*r-2)*a*b+(r*r+3*r-4)*a*c
            +(2*r*r-2*r-1)*b*b+(r*r+r-2)*b*c+(r-1)*c*c)/(c*(a*r+b*r+c))

def a40(*seq):
    return v.antenna('A40',dict(zip(('s12','s13','s14','s23','s24','s34'),seq)))

def H(x):
    return v.W(0,x)

def mapped_pole():
    a,b,c,r,t,d,q=s.symbols('A B C r xi d q',positive=True)
    i=v.W(1,1)
    T=(b*b+c*c+2*a*(a+b+c))/(b*c)
    h=r*b
    D,E,F,G,L=map(H,((1-r)*a-t,(1-r)*b,r*a+t,c,h))
    sd=v.triple('sd30y5map',E,i,L)
    assert sd.k==-1 and s.cancel(sd.c-(2*(1-r)/r+r))==0
    for m in (a40(D,i,E,F,G,L),a40(D,G,F,E,i,L)):
        assert m.k==-1 and s.cancel(m.c.subs(t,0)-sd.c*T)==0
        assert s.cancel(s.diff(m.c*h,t).subs(t,0)-linear(a,b,c,r))==0
    D,E,F,G,Q=map(H,(d,b,t,c,q))
    for m in (a40(D,Q,E,F,G,i),a40(D,G,F,E,Q,i)):
        target=2*q*(b*t-c*q)**2*(d+b+c+q+t)/((b+q)**2*(c+t)**2)
        assert m.k==-2 and s.cancel(m.c*q-target)==0
    return dict(reflections=2,q_residue=str(s.factor(sd.c)),
                xi_derivative=str(linear(a,b,c,r)),h_edge=str(target),residuals=[0]*7)

def cdr_joint():
    """s15=b, lambda=O(b), c scaled to one and p=a/c at the collinear face."""
    q=v.q
    p,x,X,b,y,Y,c,u,z,Z=q.ctx(5).gens()
    rows=defaultdict(q.new)
    for d,j,l,w in q.blocks():
        rows[d]+=(l+1)*4**j*w
    wt=list(v.weights)
    wt[3]=1
    def lead(P):
        td=P.to_dict()
        W={ex:sum(int(i)*k for i,k in zip(ex,wt)) for ex in td}
        k=min(W.values())
        val=q.ctx(5).from_dict({ex:t for ex,t in td.items() if W[ex]==k})
        return k,val.compose(p,p*z,p*Z,b,y,Y,c*0+1,u,z,Z)
    @lru_cache(None)
    def mass(mask):
        return lead(q.mass(mask))
    ds=Counter()
    terms=[]
    counts=Counter()
    for d,R in rows.items():
        if not R:continue
        m,V=lead(R)
        m-=sum(mass(i)[0] for i in d)
        assert m>=-5
        counts[m]+=1
        if m==-5:
            ds|=Counter(d)
            terms.append((d,V))
    num=sum(R*prod(mass(i)[1] for i in (ds-Counter(d)).elements()) for d,R in terms)
    den=prod(mass(i)[1] for i in ds.elements())*1024
    r,t=v.B(y,Y,1)
    left=num*prod(t)*b*8
    right=den*(1+2*p*(p+1))*r
    assert left==right
    return dict(blocks=len(q.blocks()),orders=dict(sorted(counts.items())),
                cross_terms=[len(left),len(right)],residual=len(left-right))

def ant_joint():
    W=v.W
    p,b,y,Y,u,z,Z,m=s.symbols('p b y Y u z Z m',positive=True)
    V=W(1,b)
    P,Q,U,J,K=[W(k,t) for k,t in zip((1,1,2,1,1),(p*z,p*Z,u,z,Z))]
    E=v.antenna('E40i',dict(s13=P,s14=Q,s34=U,s15=V,s35=J,s45=K))
    B=v.antenna('B40i',dict(s12=V,s13=P,s14=Q,s34=U,s23=J,s24=K))
    assert E.k==B.k==-4 and s.cancel(E.c)==s.cancel(B.c)==0
    A,C=H(p),H(1)
    S,M,L=W(1,p*(z+Z)),W(1,m),W(1,z+Z)
    l=a40(A,S,V,M,C,L)
    r=a40(A,V,S,C,M,L)
    target=2*(1+2*p*(p+1))/(b*m*(z+Z))
    assert l.k==-2 and r.k==-3 and s.cancel(r.c-target)==0
    r2=a40(A,M,C,S,V,L)
    l2=a40(A,C,M,V,S,L)
    assert l2.k==-2 and r2.k==-3 and s.cancel(r2.c-target)==0
    sd=[v.triple('sd30y5map',*seq).k for seq in ((V,S,L),(S,V,L),(C,M,L),(M,C,L))]
    assert sd==[-1,-1,-2,0]
    one=v.antenna('B40',dict(s12=A,s13=P,s14=V,s23=M,s24=C,s34=L))
    assert one.k==-2
    return dict(E40i_minus4=0,B40i_minus4=0,A40_orders=[l.k,r.k],
                A40_minus3=str(target),sd30_orders=sd,B40_one_soft=one.k)

def corner_weights():
    # lambda=b*delta, b=c*sigma^2. The columns are delta, sigma^2, c.
    rows=defaultdict(v.q.new)
    for d,p,l,w in v.q.blocks():
        rows[d]+=(l+1)*4**p*w
    result={}
    for wt in (v.weights,(0,1,1,1,1,1,0,2,1,1),(0,1,1,1,1,1,1,2,2,2)):
        def power(P):
            return min(sum(int(i)*j for i,j in zip(mon,wt)) for mon in P.to_dict())
        @lru_cache(None)
        def mass(i):
            return power(v.q.mass(i))
        rr=min(power(P)-sum(mass(i) for i in d) for d,P in rows.items() if P)
        a,x,X,b,y,Y,c,u,z,Z=[v.W(k,s.Symbol(t)) for k,t in zip(wt,'axXbyYcuzZ')]
        values={'RR':rr}
        for n,(i,j,k,l,d,e) in enumerate(((x,X,b,y,Y,c),(y,Y,c,x,X,b)),1):
            suffix=str(n)
            values['E40i_'+suffix]=v.antenna('E40i',dict(s13=i,s14=j,s34=u,s15=k,s35=z,s45=Z)).k
            values['B40i_'+suffix]=v.antenna('B40i',dict(s12=k,s13=i,s14=j,s34=u,s23=z,s24=Z)).k
            values['A40_'+suffix]=a40(a,i,k,l,e,z).k
            values['sdC_'+suffix]=v.triple('sd30y5map',k,i,z).k
            values['sdD_'+suffix]=v.triple('sd30y5map',i,k,z).k
            values['B40_'+suffix]=v.antenna('B40',dict(s12=a,s13=i,s14=k,s23=l,s24=e,s34=z)).k
            values['A30_'+suffix]=v.antenna('A30y5',dict(yau=k,yub=Z,yab=j)).k
            values['E30_'+suffix]=v.triple('E30y5map',i,k,z).k
        for name,num in values.items():result.setdefault(name,[]).append(num)
    assert result['RR']==[-4,-5,-6]
    return result

def angular():
    # Analytic continuation from Re(e)>3/2 of the same regulated integrals.
    e=s.symbols('e')
    G=s.gamma
    def J(a,b,n):
        t=s.Rational(n,2)
        return G(1+t)*G(a+b-2-t)*G(b-1-t)*G(a-1-t)/(G(a+b-2-2*t)*G(a)*G(b))
    def at_zero(expr):
        # All possible e=0 poles here are reciprocal gamma factors.
        return s.simplify(expr.subs(e,0))
    parts=list(map(at_zero,[J(3,1+e,1),-J(5,e,1),2*J(5,1+e,3),-J(5,2+e,5)]))
    sub=at_zero(4*G(s.Rational(1,2))*G(e-s.Rational(1,2))/(3*G(e)))
    total=4*sum(parts)-sub
    assert total==-5*s.pi**2/16 and sub==0
    return dict(convolution_terms=list(map(str,parts)),subtraction=str(sub),
                angular_factor=str(total),M0=str(2*s.pi*total))

def proof():
    return dict(mapped=mapped_pole(),CDR=cdr_joint(),antennae=ant_joint(),weights=corner_weights(),projection=angular())

if __name__=='__main__':
    out=proof()
    (v.ROOT/'results/v6ds.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
