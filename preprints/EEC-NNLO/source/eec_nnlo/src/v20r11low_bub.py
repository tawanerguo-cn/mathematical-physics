"""The 07 and 0715 bubbles in a separate one-mass angular chart."""
from v20r11low_eik import *
from v20jrplain_angular import angular as angular0,mm,qm,plus
from v20jrplain import integrate
from v20r11low_sum import encode
@lru_cache(None)
def az(a,c,f,q):
    if min(f,q)>=-2:return angular0(a,c,f,q)
    if f<0 and q<0:return plus(az(a,c,f+1,q),az(a,c,f,q+1))
    if q>0:return plus(az(a,c,f,q-1),qm(az(a,c,f+1,q-1),-1))
    if f>0:return plus(az(a,c,f-1,q),qm(az(a,c,f-1,q+1),-1))
    # Pearson recurrence solved downwards, z^n/(1-z)=1/(1-z)+sum z^j, j=n..-1.
    assert f==-3 and q==0,(f,q)
    T=az(a,c,-2,0)
    H=plus(T,az(a,c,-1,0),az(a,c,0,-1))
    L=plus(mm(T,-3+2*(1+a+c)*b),qm(T,-c*b),qm(H,c*b,j=2),qm(az(a,c,-1,0),1-(2+a+c)*b))
    return qm(L,1/(a*b-2),i=-2)
def prepare_bub(N,miss,rows0):
    pre={};n,H=norm()
    for key,w in rows0.items():
        P,k,X,Z,A,nu,eta=key
        assert k>0 and 7 in N
        c,G=alpha_rational(P,X,Z,A,nu,eta,N)
        put(pre,(P,X,Z,combine(G,H)),c*w*n)
    T=defaultdict(dict)
    for (P,X,Z,G),C in pre.items():
        if not C:continue
        l=next((i for i in range(3)if Z[i]),2)
        i,j=[p for p in range(3)if p!=l]
        assert not Z[i]and not Z[j]
        if miss==j:i,j=j,i
        p,q,f=P[2-l],P[2-j],P[2-i]
        x=X[i]+int(i!=miss)
        y=X[j]+int(j!=miss)
        r=X[l]+int(l!=miss)
        a=-3*int(i==miss);d=-3*int(j==miss)
        slopes=(a,d,1+3*int(i!=miss),1+3*int(j!=miss))
        ep=(2,5,1,1+3*int(l!=miss),-8)
        powers=(1+q+f+r,1+p+x+y-Z[l],0,r,-2-x-y-r+Z[l])
        D=T['angular',slopes,ep]
        for (u,w,m,o,v),t in az(a,d,f,q).items():
            ex=add(powers,(0,0,u,0,0))+(0,w+x,y,m,o)
            put(D,(ex,v,G),C*t)
    return {t:{k:v for k,v in p.items()if v}for t,p in T.items()}
def run_bub(Ns,js,colors=(),lp=False):
    start=time.monotonic()
    for j in js:
        for N in Ns:
            if 7 not in N:continue
            for c,X in projected(N,2-j,lp):
                f=path(N,j,c,lp)
                if (colors and c not in colors)or(f.exists()and not os.environ.get('R11_REFRESH')):continue
                tables=prepare_bub(N,j,X)
                vals=defaultdict(lambda:s.S.Zero)
                for k,w in tables.items():
                    if not w:continue
                    a,low=integrate(k,w)
                    for h,v in a.items():
                        if h<=0:vals[h]+=v
                    print(f.stem,len(X),len(w),'low',low,'MiB',memory(),'s',round(time.monotonic()-start,1),flush=True)
                    ser_r.cache_clear()
                checkpoint(f,encode(vals))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--j',default='012');p.add_argument('--n',nargs='*')
    p.add_argument('--c',nargs='*');p.add_argument('--lp',action='store_true')
    a=p.parse_args()
    run_bub([N for N in chains if not a.n or name(N)in a.n],list(map(int,a.j)),a.c,a.lp)
