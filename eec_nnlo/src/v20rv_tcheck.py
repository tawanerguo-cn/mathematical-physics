"""D=10 angular check from unrelabelled v4 tensor traces, strip Gamma(-b)."""
import json,time
from collections import defaultdict
from math import prod
from itertools import combinations
from functools import lru_cache
import numpy as np
from scipy.special import beta,gamma
from v20rv_table import root,edges,Q,unpack,valid,read
from v20rv_check import jacobi
from v20rv_tkernel import evaluated,C,ctx
from v4loop import Sector,zero,C as ring
from v20rv_run import folder

def independent(boxes=False):
    groups=defaultdict(list)
    counts=defaultdict(int)
    for src,i,col,e,M,tt,G in valid():
        if boxes and len(M)!=4:continue
        if len(M)==4 and col!='FFf' and not boxes:continue
        if len(M)<4 and (M[-1].bit_count()!=3 or M[1].bit_count()==1 and M[-1].bit_count()==2):continue
        if len(M)==2:continue
        counts[col]+=1
        a=next(iter(G[0]))
        groups[tuple(M)].append((src,col,e,tt,a))
    data=defaultdict(lambda:defaultdict(Q))
    for M,rows in groups.items():
        sec=Sector(M,10,None)
        for src,col,e,tt,a in rows:
            u=defaultdict(lambda:defaultdict(Q))
            for t in tt:
                w,d,T,E=unpack(t)
                u[E][T]+=w*10**d
            X=sum((ring.from_dict(P)*sec.moment(E)for E,P in u.items()),zero)
            for m,v in X.terms():
                assert sum(m[i]for i,p in enumerate(edges)if a in p)==1
                support=next(x+y-a for i,(x,y)in enumerate(edges)if a in (x,y)and m[i])
                def den(i,j):
                    h=edges.index(tuple(sorted((i,j))))
                    return int(m[h])-e.count((1<<i)+(1<<j))
                for i,j in combinations([x for x in range(4)if x!=a],2):
                    t=6-a-i-j
                    if j==support:i,j=j,i
                    p,q,r=den(i,j),den(i,t),den(j,t)
                    if support==t and q>r:q,r=r,q
                    assert p+q+r==3
                    data[p,q,r,support==t][col,len(M)]+=v*(Q(-1,512)if src=='RVg'else Q(1))
    assert all(not v for d in data.values()for (c,n),v in d.items()if n==4 and c=='FFf')
    out={k:{c:float(w)for (c,n),w in d.items() if w and n==(4 if boxes else 3)}for k,d in data.items()}
    return {k:d for k,d in out.items() if d},dict(counts)

def direct(z,n,D):
    h=4
    U=2*h+1
    X,W=jacobi(n,U,U+h,False)
    v,V=jacobi(n,U,h,False)
    t,T=jacobi(n,h,h)
    c,K=jacobi(n,h-.5,h-.5)
    V=V[:,None,None];v=v[:,None,None]
    T=T[None,:,None];t=t[None,:,None]
    c=2*c-1
    keys=list(D)
    colors=sorted({c for row in D.values()for c in row})
    coeff=np.array([[D[k].get(c,0)for c in colors]for k in keys])
    vals=np.zeros(len(keys))
    for x,w in zip(X,W):
        y=(1-x)*v/(1-z*x)
        p=z*x*y
        A=x-p; B=y-p; mass=(1-x)*(1-v)
        Z=z*mass/((1-z*x)*(1-z*y))
        q=A*t
        r=B*(t+Z-2*t*Z-2*np.sqrt(t*(1-t)*Z*(1-Z))*c)
        g=p+q+r
        weight=w/(1-z*x)**U *V*T*K/g**2
        cross=[A-q,mass]
        @lru_cache(None)
        def power(i,e):return (p,q,r)[i]**e
        for j,(f,m,l,t0) in enumerate(keys):
            vals[j]+=np.sum(weight*cross[int(t0)]*power(0,f)*power(1,m)*power(2,l))
    factor=(-np.exp(-9*np.euler_gamma)/h*(gamma(h)/gamma(2*h))**2*(z*(1-z))**3/beta(h,h)/2)
    return dict(zip(colors,vals@coeff*factor))
def run():
    ctx.prec=410
    D,counts=independent()
    print(len(D),counts,flush=True)
    angles=['0.5','0.75']
    ans={s:{}for s in angles}
    for s in angles:
        for n in (15,26,40):
            ans[s][f'direct_{n}']=direct(float(s),n,D)
            print(s,n,ans[s][f'direct_{n}'],flush=True)
    b=C(3)+C('1e-24')
    X=evaluated(b,read(),186,angles,sector='tri')
    for s in angles:
        q=ans[s]
        q['mellin']={c:float((v*(-b).rgamma()).real)for c,v in X[s].items()}
        q['scaled']={c:abs(v/q['direct_40'][c]-1)for c,v in q['mellin'].items()}
        print(s,q['mellin'],q['scaled'],flush=True)
    out=dict(scope='Two-mass triangles and zero FFf boxes, D=10, divided by Gamma(-b)',rows=counts,values=ans)
    (root/'results/v20rv_tcheck.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()

