"""Exact cross-component projections. Solve both three-plus-two denominators."""
from v18split import *
from mpmath import mp
from math import factorial
def mult(p,k):return prod(p+i for i in range(k)) if k>=0 else 1/prod(p-i for i in range(1,1-k))
def ratio(h,a,b,i,j):
    assert (a>1 or not i)and (b>1 or not j)
    return (1+0*h)*prod(mult(k*h,m)for k,m in [(a,i),(a-1,i),(b,j),(b-1,j)])/prod(mult(k*h,i+j)for k in (4,5))
def W(h,a,b,i,j):
    # x_ax_b sum and invariant mass sum times the intercomponent dot, divided by 2
    f=lambda r,s:ratio(h,a,b,i+r,j+s)if (a!=1 or r==0)else 0
    g=lambda r,s:f(r,s)-f(r+1,s)-f(r,s+1)
    return (g(0,0)-g(2,0)-g(0,2)+2*g(1,1))/2,(g(0,0)-g(1,0)-g(0,1))/2
def two(R):
    out=defaultdict(int)
    for (c,k,e),N in R.items():
        A,B=components(e)
        if len(A)!=2:continue
        ix=[i for i,(a,b)in enumerate(edges)if (a in A)!=(b in A)]
        ia=edges.index(A);ib=[i for i,(u,v)in enumerate(edges)if u in B and v in B]
        mask=sum(1<<j for j in B)
        for m,val in N.terms():
            assert sum(m[l]for l in ix)==1
            r=next(l for l in ix if m[l]);j=next(u for u in edges[r]if u in B)
            p=int(m[ia])-e.count(31-mask)
            powers=[int(m[l])-e.count(sum(1<<x for x in edges[l])) for l in ib]
            q=sum(powers)-e.count(mask)
            for i,l in enumerate(ib):
                if j not in edges[l]:continue
                P=sorted(v+int(i==t)for t,v in enumerate(powers))
                out[c,k,p,q,tuple(P)]+=val/4
    return [[c,k,p,q,L,str(v)]for (c,k,p,q,L),v in sorted(out.items())if v]
def norm(h):
    return mp.exp(3*(1-h)*mp.euler)*mp.gamma(h)**4*mp.gamma(2*h)/(h*mp.gamma(5*h)*mp.gamma(4*h))
def moments(h,table):
    m=defaultdict(lambda:[0,0])
    for c,k,i,j,P,w in table:
        v=mp.mpf(w)*(1-h)**k*prod(mult(h,l)for l in P)/mult(3*h,sum(P))
        for r,t in enumerate(W(h,2,3,i,j)):m[c][r]+=t*v
    return {c:[norm(h)*a for a in R]for c,R in m.items()}
def angular(h,l,z):
    t=2*h+1+l
    return (z*(1-z))**(h-1)*z**l*mp.beta(t,4*h-1)*mp.hyp2f1(t,t,6*h+l,z)
def mass(h,l):
    t=2*h+1+l;d=6*h+l
    def F(u):
        return mp.gamma(d)*mp.gamma(d-t-u)/(mp.gamma(d-t)*mp.gamma(d-u))
    a=mp.beta(t,4*h-1)
    u=h+l
    return a*mp.beta(u,h)*(F(u)+u*F(u+1)/(t-1)-u*F(u)/(t-1)),a*mp.beta(u+1,h)*F(u+1)
def basis(h,z):
    a,c=mass(h,0);b,d=mass(h,1)
    if z is None:
        from v18rv import unit
        f,g=[6*unit(h,i,i)for i in range(2)]
    else:f,g=angular(h,0,z),angular(h,1,z)
    return (d*f-c*g)/(a*d-b*c),(a*g-b*f)/(a*d-b*c)
def evalall(h,z,table):
    a,b=basis(h,z)
    return {c:a*u+b*v for c,(u,v) in moments(h,table).items()}
def run():
    R=raw();table=two(R)
    print(len(table),table[:4],flush=True)
    (root/'results/v18two.json').write_text(json.dumps(table)+'\n')
    print(moments(mp.mpf('2.31'),table),flush=True)
if __name__=='__main__':run()
