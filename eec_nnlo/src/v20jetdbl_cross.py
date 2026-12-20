"""Vanishing crossed Gram cut: lower the five-denominator scalar by d/dH."""
from v20jetdbl_cut import *
from math import prod
ringC=Ctx.get(('x','y','r','s','A','B','H','E','F','b'))
x,y,u,v,A,B,H,E,F,beta=ringC.gens()
def gram():
    # x^2 y^2 times 4 r^2 s^2 det Gram(e,u,v).
    a=A-x*y-y*u*E
    d=B-x*y-x*v*F
    z=H-A-B+x*y
    e=(1-E)*x*u+a
    f=(1+F)*y*v-d
    g=a*v+F*x*u*v-z*x
    G=4*a*x*u*v**2*y**2*F-e**2*F*v**2*y**2-f**2*a*x*u-g**2*y**2+e*f*g*y
    return G

def identity():
    G=gram()
    W=G-beta*H*G.derivative(6)+(1-beta)*H*(u+y)*(v+x)*x**2*y**2
    return W
def residues():
    W=identity()
    T=defaultdict(Q)
    for m,vv in W.terms():
        i,j,r,s,a,d,h,e,f,k=map(int,m)
        assert a+d+h+e+f>=1 and not (h==1 and a+d+e+f==0)
        # Retain at most one extra denominator pinch, in priority order.
        I=(7,11,15,15);D=(0,-1,-1,0,0)
        if e:e-=1;D=inc(D,2)
        elif f:f-=1;D=inc(D,1)
        elif a:a-=1;I=minus(I,7)
        elif d:d-=1;I=minus(I,11)
        elif h>=2:h-=2;I=(7,11)
        else:raise AssertionError(m)
        poles=[(7,a),(11,d),(15,h)]
        rows={((i-1,j-1,r-1,s-1),D):2*vv}
        for mask,t in poles:
            for _ in range(t):
                T1=defaultdict(Q)
                for (X,dg),p in rows.items():
                    for pair in combinations([x for x in range(4)if mask>>x&1],2):
                        nd=dg if pair==(0,1)else inc(dg,ang.index(pair))
                        T1[addpow(X,pair),nd]+=p
                rows=T1
        for (X,dg),p in rows.items():
            for _ in range(e):dg=inc(dg,2)
            for _ in range(f):dg=inc(dg,1)
            assert sum(X)==-5+2*len(I)+1,(X,I,m)
            T[I,(6,),X,dg,0,k]+=p
    return {k:v for k,v in T.items()if v}

if __name__=='__main__':
    W=identity();print('W',len(W))
    T=residues()
    for k,v in group(T).items():
        print(k,{j:len(a)for j,a in v.items()})
        for j,a in v.items():print(j,Counter(w[3]for w in a))
