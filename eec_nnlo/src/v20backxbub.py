"""X-collinear RV bubbles. The axes Y,t have analytic rate q-1.
External powers are stored as u,Y,t,h,C,D[,1-u*t,1-u*h] in the source.
"""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(850)
import gzip
import v20backm1rv_colreduce as cr
import v20backm1rv_face as f
from v20backm1rv_core import euler
from v20backgap01_logsolve import (s,Q,P,R,b,Series,cv,reg,combine,mat,vert,gg,S,axis,
                                   lift5,pack,grouped,push,BoxEuler,addterm,results)
from v20rvjet_rat import gamma,norm,beta,poch,ctx
from v20rvjet_acomp import summary
from collections import defaultdict,Counter
from functools import cache
from time import monotonic
import json,sys
ctx.threads=1
Z=(0,)*6
def scale(a,n):return tuple(i*n for i in a)
def add(*v):return tuple(map(sum,zip(*v)))
def rev(p):return tuple(p[i]for i in (0,1,3,2,5,4,7,6)[:len(p)])
def swap(G):return tuple(cr.cross(i)for i in G)
def rotate(p):return tuple(p[i]for i in (1,0,2,3,5,4))
def raw(k):
    if k==2:
        for G,tab in cr.rawread(cr.dst(2)):
            for (c,J,n,l),(p,w)in tab.items():
                yield G,c,J,n,l,p,P([1]),w
    else:
        path=results/f'v20backm1rv_bub{k}.json.gz'
        with gzip.open(path,'rt',encoding='utf8')as inp:rows=json.load(inp)
        if isinstance(rows,dict):rows=rows['rows']
        for G,c,J,n,l,p,d,a in rows:
            yield tuple(G),c,J,tuple(n),l,tuple(p),P(list(map(Q,d))),f.CTX.from_dict({tuple(j):Q(t)for j,t in a})
@cache
def factors(G,J,n,l):
    m=G[0]^G[1]
    assert m in (6,12,14),G
    A,B=(i-J for i in n)
    pref=norm()[0]*poch(J,-1)
    p=scale(f.S[m],-J)
    if l:p=add(p,scale(f.S[G[1]],-l))
    if not l or G[0]==1:
        val,H=beta((1+A,1),(1+B-l,1))
        return [((m,0),0,p,pref*val)]
    assert G in ((3,15),(9,15)),G
    z,z1=(f.S[12],f.S[3])if G[0]==3 else(f.S[7],f.S[9])
    return [((m,G[0]if j else 0),j,add(p,scale(z,r),scale(z1,h)),pref*w)
          for (j,r,h),w in euler((1,1,0),(A,B,-l)).items()]
def generate(k):
    tab={};counts=Counter()
    for G,c,J,n,l,p,d,w in raw(k):
        counts[G]+=1
        if G[0]^G[1]==10:
            G,p=swap(G),rev(p)
            w=w.compose(f.Y,1-f.t,f.B)
        if len(p)>6:
            assert not any(p[6:]),(G,p)
            p=p[:6]
        for profile,j,x,g in factors(G,J,n,l):
            coef=cv(g/d)
            if coef.length():
                f.add_frac(tab,(profile,j,c),add(x,p),w*f.fpoly(P(coef.coeffs())))
    T=defaultdict(dict)
    for (t,j,c),p,w in f.clean(tab):
        for (y,a,n),g in w.terms():
            if n>6:continue
            key=rotate(add(p,(0,y,a,0,0,0))),j,c
            if key not in T[t]:T[t][key]=Series([],prec=7)
            v=T[t][key];v[n]=v[n]+g
    return T,counts
def connection(profile):
    m,z=profile
    d=2 if z else 1
    M=[(r*(S-1)+a)*s.eye(d)for r,a in zip((1,2,1,1,0,0),rotate(f.S[m]))]
    if z:
        A=s.diag(0,-2)
        B=s.Matrix([[0,0],[-1,1]])
        if z==3:M[0]+=A;M[1]+=B
        elif z==9:M[4]+=A;M[0]+=B;M[2]+=B
        else:raise KeyError(z)
    return M
def pole(A):
    rates=[]
    for x in A.inv(method='DM'):
        if x:
            a,c=s.cancel(x).as_numer_denom()
            rates.append(s.Poly(c,S).terms()[-1][0][0]-s.Poly(a,S).terms()[-1][0][0])
    return max(0,*rates)
def scan(k):
    T,counts=generate(k)
    print(counts)
    for profile,V in T.items():
        M=connection(profile)
        W=push(M)
        print(profile,summary(V),[pole(x)for x in M[2:4]+W[:2]])
if __name__=='__main__':scan(int(sys.argv[1]))
