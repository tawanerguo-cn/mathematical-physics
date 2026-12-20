"""Finite t integral to order b, then four canonical positive rays."""
from v20raypush import *
import sympy as sy

def input_table(Z,N,gauge):
    x,y,r,s,a=ring().gens()[:5]
    L=x+y+r;S=L+s;K=(1+a)*(x+r)+s;Z0=(1+a)*L+s
    H=(1+a)*r+s;R=r+s;U=x+R;V=x+r
    dim=7
    conn={};I=eye(dim)
    for f,g in [(x,1),(y,4),(r,1),(s,1),(R,2),(K,4),(U,-1),(H,-2),(Z0,-2),(S,-8),(L,0),(V,0)]:
        add(conn,f,I,g)
    for j,(rat,one) in enumerate([
        ([(x+y,1),(K,1),(x,-1),(Z0,-1)],[(y,1),(H,1),(x,-1),(Z0,-1)]),
        ([(R,1),(K,1),(U,-1),(H,-1)],[(a,1),(s,1),(x,1),(U,-1),(H,-1)]),
        ([(R,1),(H,-1)],[(a,1),(r,1),(H,-1)])]):
        M=zero(dim);M[1+j,0]=1
        for f,h in rat:add(conn,f,M,h)
        M=zero(dim);M[4+j,1+j]=-1
        for f,h in one:add(conn,f,M,h)
    base=join(Z.base,zero(dim-1,Z.r))
    table={};ctx0=Set(conn)
    pref=[(x,1),(y,2),(r,1),(s,2),(S,-5),(L,-1),(R,-1),(K,-1),(ring().gens()[gauge],1)]
    def put(component,order,scalar,weight,numerator=None):
        if numerator is None:numerator=x**0
        for m,v in numerator.terms():
            elements=pref+weight+[(u,int(i))for u,i in zip(ring().gens(),m) if i]
            co,h=ctx0.product(elements)
            A=zero(N+1,dim);A[order,component]=co*scalar*v
            acc(table,h,A)
    alpha=[(y,-1),(K,-1)]
    put(0,0,Q(1,2),alpha)
    put(0,1,-1,alpha)
    put(0,1,1,[(H,-1),(K,-1),(Z0,-1)],x*(1+a)**2)
    for j,w in enumerate([3,1,1]):put(j+4,0,w,alpha)
    put(1,1,3,[(y,-1),(H,-1),(Z0,-1)],Z0+(1+a)*x)
    D=[(R,1),(a,-1),(r,-1),(V,-1),(H,-1),(Z0,-1)]
    put(2,1,1,D,H+(1+a)*(r+x))
    put(3,1,1,D,(1+a)*x-s)
    return conn,base,table

def evaluate(order=(4,1,0,2),N=6,show=False,slow=False):
    if N<6 or order not in [(4,1,0,2),(4,1,0,3)]:raise ValueError((order,N))
    gauge=next(j for j in range(4)if j not in order)
    z=MZV(N)
    H,C,A=input_table(z,N,gauge)
    ranks=[]
    for j,k in enumerate(order):
        L=Stage(H,order[j:])
        if show:print(k,'size',L.n,'roots',L.s,'flags',L.flags,'terms',len(A),flush=True)
        H,C=L.advance(C,z)
        ranks.append(C.nrows())
        if show:print('rank',ranks[-1],flush=True)
        A=Reduction(L,N).integrate(A) if slow else forward(A,L)
        if show:print('out',len(A),flush=True)
    for key in A:
        assert all(not a or len(f)==1 for a,f in zip(key,Set(H).keys))
    raw=coefficients(sum(A.values(),zero(N+1,C.nrows())),C,z,N)
    assert not any(map(sy.expand,raw[:4]))
    a,b,c=[sy.expand(t) for t in raw[4:7]]
    coeff=[8*a,8*(b-a),8*(c-b+(1+sy.pi**2/4)*a)]
    return list(map(sy.expand,coeff)),ranks

if __name__=='__main__':
    print(evaluate(show=True))
