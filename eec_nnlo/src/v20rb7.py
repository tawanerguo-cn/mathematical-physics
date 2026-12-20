"""Bare RR quartet with masks 7^2 and extra denominators 3 and/or 5."""
from v20master_anti import (read,root,colors,C,R,Q,Ring,ctx,mult,B,Sys,Mat,half,
                            defaultdict,Counter,factorial,comb,lru_cache,outer)
import time
IDS=(0,26,121,166,294,583)

def data(ids=IDS):
    out=[(i,e,T)for i,e,T in read()if i in ids]
    assert len(out)==len(ids)
    assert all(e.count(7)==2 and set(e)<={3,5,7,15} for i,e,T in out)
    return out

@lru_cache(None)
def bridge(i,r,s,t,d0):
    ring=Ring.get(tuple('dyzEawWULq'))
    d,y,z,E,a,w,W,U,L,q=ring.gens()
    x=1-L
    A=1+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    J=1-E
    # K - K0; K0=(1+w*(U+a))*(L+(x+w*L)*U)+x*v.
    K=W*d*(1+w*U-x)+(w*y+W*z)*(A-x)+x*w*W*((U+a-d)*(U+y-z)*J-(U+a)*U)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else (W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*J)*(B-q+sgn*v*q*(U+y-z)*J))]
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        for n in range(r+s+t+d0+1):
            for m,v in (poly*K**n).terms():
                rd,ry,rz,l,pa,pw,pW,pU,pL,pq=map(int,m)
                if (rd,ry,rz)!=(r,s,t) or l>d0:continue
                f=v*(-1)**(n+r+s+t+l)*factorial(r)*factorial(s)*factorial(t)*factorial(d0)
                f/=factorial(n)*factorial(d0-l)
                out.append((j+n,al,ext,inv,hp,pa,pw,pW,pU,pL,pq,l,f))
    return out

@lru_cache(None)
def terms(e,m):
    m=tuple(map(int,m))
    f=e.count(3)-m[0];i=e.count(5)-m[1];g=e.count(7)
    r,s,t,d0=m[2],m[4],m[5],m[7]
    assert f+i+g-r-s-t-d0==1
    k,=[k for k,a in enumerate((3,6,8,9)) if m[a]]
    out=defaultdict(Q)
    for p,al,ext,inv,hp,pa,pw,pW,pU,pL,pq,l,fac in bridge(k,r,s,t,d0):
        v=fac*mult(i,pa)*mult(g,pU)
        if not v:continue
        I=i+pa
        P=p-f
        n=g+pU
        a=pw-I-n
        D=2*P-I
        wt=(P,I,n,a,pW,D,hp,l,d0)
        power=(-f,pL-P,pq,al,ext,inv)
        out[wt,power]+=v
    return [(k,v) for k,v in out.items()if v]

def compile_table(entries):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,T in entries:
        for c,n,m,p,d in T:
            for sig,w in terms(e,m):
                tab[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items() if v}for k,t in tab.items() if any(t.values())}

def limits(tab):
    weights=[k for k,y in tab]
    return (min(w[0]for w in weights),min(w[2]for w in weights),
            min(w[3]for w in weights),max(w[3]+w[4]for w in weights),
            max(w[5]for w in weights))

if __name__=='__main__':
    st=time.monotonic()
    entries=data()
    print('input',sum(len(R0)for i,e,R0 in entries),flush=True)
    tab=compile_table(entries)
    print('signatures',len(tab),'weights',len(set(w for w,k in tab)),'seconds',time.monotonic()-st,flush=True)
    print(limits(tab))
    print([min(x)for x in zip(*(k for w,k in tab))],[max(x)for x in zip(*(k for w,k in tab))])
