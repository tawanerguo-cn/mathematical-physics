"""The extra double-pole shifts on E=(3,3,11) in g=0."""
from v20jreik_i2_run import *
from v20rvjet_rat import beta,poch
from math import comb

E=(3,3,11)

def adjacent(j,P,n):
    # slot in 1,H, powers of Z,1-Z, and rational prefactor.
    if j==2:
        yield 0,0,0,R(1)
        if n==2:yield 0,1,0,-(2+3*b)/(1+b)
        return
    if P==1:
        yield 1,0,0,R(1)
        return
    if n==1:
        yield 0,0,-1,b
        yield 1,0,-1,1-b
        yield 1,1,-1,3*b-1
    else:
        yield 0,0,0,(2-3*b)*b/(1-2*b)
        yield 1,0,0,(1-3*b)*(1-b)/(1-2*b)
        yield 1,1,0,(1-3*b)*(3*b-2)/(1-2*b)

def twoaxis(P,n):
    # U^(n-1) expansion, m power of mu and r power of ell.
    for m in range(n):
        for r in range(n-m):
            w=(poch(P+m,0)/poch(P,0)*poch(n-P-m,1)
               *poch(r,3)/poch(0,3)*poch(n-r,-2)/poch(n,1))
            h=n-P-m
            # Euler beta of s^(b+h-1)(1-s)^(P+m-1).
            w*=poch(n,1)/poch(h,1)/poch(P+m,0)
            for l in range(P+m):
                v=w*comb(P+m-1,l)*(-1)**l
                k=h+l
                # I_k=integral s^(b+k-1)(1-Ts)^(-3b)
                if k==0:D={(1,0):1/b}
                if k==-1:D={(0,0):1/(b-1),(0,1):-1/(b-1),(1,1):-2/(b-1)}
                if k==1:D={(1,-1):1/(1-2*b),(0,-1):-1/(1-2*b),(0,0):1/(1-2*b)}
                assert -1<=k<=1
                if r:
                    D={key:c*(2*b-k)/(3*b)for key,c in D.items()}
                    D[0,0]=D.get((0,0),R())+1/(3*b)
                for (slot,t),co in D.items():
                    # X^r Y^m U^(n-1-m-r) D^(P+m-n) Ly^(r-P-m)
                    # T=-C^2 X Y/D
                    yield slot,(r+t,m+t,2*t,P+m-n-t,r-P-m,n-1-m-r),v*co*((-1)if t%2 else 1)

def pieces(j,c='FAA'):
    T=defaultdict(R)
    for pw,nu,eta,m,val in gaussian(c,E,2):
        p,q,f,k,l,i,v,w,d,g=map(int,pw)
        P=-p;A=1-eta-m;n=P+A-1
        assert (q,f,g)==(0,n-1,0) and P in (1,2) and n in (1,2)
        h,r,t=map(int,nu)
        assert not h and w==v==0 and d==-1
        pref=norm()[0]*val*beta((t+eta+m,1),(r+m,1))[0]
        base=(i+1-int(j==2),l+1-int(j==1),-3-i-l-k-v-w-d+eta,r,-m-r,-1-eta,0,0,d)
        if j==1:
            rows=twoaxis(P,n)
        else:
            u=poch(n,1 if j==2 else -2)*poch(1-P,-2 if j==2 else 1)
            rows=[(slot,(a0,a1,0,P-n+a1,-P-a0-a1,n-1-a0-a1),u*co)
                  for slot,a0,a1,co in adjacent(j,P,n)]
        for slot,(dx,dy,dC,dD,dL,dU),co in rows:
            k=tuple(i+z for i,z in zip(base,(dx,dy,0,0,dC,dD,dL,dU,0)))
            T[slot,k]+=pref*co
    return [(tuple((z,n)for z,n in zip((X,Y,S,a,1+a,D0,Ly,X+Y,1+Y),pw)if n),slot,v)
            for (slot,pw),v in T.items()if v]

def dbl(j,rev):
    T=pack(pieces(j),3)
    U,V,order=setup(j,rev)
    for op in (FastEuler(U),Taylor(V)):
        T=op.run(T)
    Gk=reg(gamma_key())
    t=basis(j,rev).contract(T)
    return {k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}

def run():
    answer={'FAA':{},'FFA':{}}
    assert raws()['FFA',E]==-2*raws()['FAA',E]
    for j in (2,0,1):
        with contextlib.redirect_stdout(io.StringIO()):
            u=dbl(j,False)
            v=dbl(j,True)
        assert all(not s.expand(u[k]-v[k])for k in u)
        answer['FAA'][j]=u
        answer['FFA'][j]={k:s.expand(-2*z)for k,z in u.items()}
        print('verified',E,j,u[-4],u[-3],u[-2],flush=True)
    write('v20jreik_i2_dbl.json',{tag(E):answer})

if __name__=='__main__':run()
