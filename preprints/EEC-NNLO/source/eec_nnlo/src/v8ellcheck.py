"""Independent RR fixed-(t,v) and direct two-variable checks, starting from unsymmetrized traces."""
from v7energy import Q,P,root,sample
from v4moments import rrblocks
from itertools import combinations,permutations
from math import lcm
from flint import fmpz_mat
from collections import defaultdict
import json,sys,time
edges=list(combinations(range(5),2))
def raw(sources,j=0):
    rows={}
    for src in sources:
        for c,w,e,p in rrblocks(src):
            if not w[j]: continue
            key=c,tuple(sorted(e))
            rows[key]=rows.get(key,0)+p*w[j]
    mon={};table=[];scale=1
    for (c,E),p in rows.items():
        if not p:continue
        line={}
        for m,a in p.terms():
            powers=tuple(i for i,n in enumerate(m) for j in range(int(n)))
            assert len(powers)+2==len(E)
            k=mon.setdefault(powers,len(mon))
            line[k]=a;scale=lcm(scale,int(a.q))
        table.append((c,E,line))
    return list(mon),table,scale
def maps():
    for perm in permutations(range(5)):
        order=[edges.index(tuple(sorted((perm[i],perm[j])))) for i,j in edges]
        mask=[sum((1<<perm[i]) for i in range(5) if m>>i&1) for m in range(32)]
        yield order,mask
def geometry(t,v):
    z,S,r,q,_=sample()
    T=z*S/(1-z+z*S)
    L=1-S;H0=1-z*L;H=H0+z*L*v
    xi=L*v/H;xj=L*(1-v)
    a=xi-z*xi*xj;b=xj-z*xi*xj
    # Euclidean triangle projections along u1+u2
    d,e,f=[u*w/T for u,w in zip(r,q)]
    proj1=(t+d-e)/2;proj3=(1/T-1-t-f)/2
    chi=4*(d-proj1**2/t)*(f-proj3**2/t)
    x=(r[0]*q[2]+r[2]*q[0])/T-2*proj1*proj3/t
    h=(1-r[2])*(1-q[2])/T-t
    s=[z*xi*xj]+[a*u for u in r]+[b*u for u in q]+[S*h,S*x,S*(1-h-x)]
    assert sum(s)==1 and min(s)>0 and chi>0
    return [(u,S*e) for u,e in zip(s,[0]*8+[1,-1])],chi,v**2*(1-v)**2/H**3
def exact(points):
    from v8period import load
    den,nums=load()
    mon,table,scale=raw(('RRq','RRi','RRs','RRg'))
    n,m=len(table),len(mon)
    A=fmpz_mat(n,m)
    for i,(_,_,line) in enumerate(table):
        for j,w in line.items():A[i,j]=int(scale*w)
    out=[]
    for t,v in points:
        print('exact',t,v,n,m,scale,flush=True)
        s,chi,W=geometry(t,v)
        # u+v sqrt(chi) -> (X+Y sqrt(k))/D, k integer
        k=int(chi.p)*int(chi.q)
        D=lcm(*(int(a.q) for x,y in s for a in (x,y/chi.q)))
        s=[(int(x*D),int(y*D/chi.q)) for x,y in s]
        def mul(a,b):
            x,y=a;u,w=b
            return x*u+k*y*w,x*w+y*u
        masses={}
        for mask in range(32):
            sub=[s[l] for l,(i,j) in enumerate(edges) if mask>>i&1 and mask>>j&1]
            masses[mask]=tuple(map(sum,zip(*sub)))
        cache={}
        X=fmpz_mat(m,240)
        for i,(order,_) in enumerate(maps()):
            for j,p in enumerate(mon):
                q=tuple(sorted(order[r] for r in p))
                if q not in cache:
                    a=(1,0)
                    for u in q:a=mul(a,s[u])
                    cache[q]=a
                X[j,2*i],X[j,2*i+1]=cache[q]
        N=A*X
        terms=defaultdict(lambda:(0,0))
        for j,(_,mask) in enumerate(maps()):
            for i,(c,E,_) in enumerate(table):
                key=c,tuple(sorted(mask[x] for x in E))
                x,y=terms[key]
                terms[key]=x+int(N[i,2*j]),y+int(N[i,2*j+1])
        total=defaultdict(Q)
        for (c,E),(x,y) in terms.items():
            a=(1,0)
            for e in E:a=mul(a,masses[e])
            u,w=a
            total[c]+=Q(x*u-y*w*k,u*u-k*w*w)
        ans={c:w*D**2*W/(12*scale) for c,w in total.items()}
        want={c:p(v,0,t)/den(v,0,t) for c,p in nums.items()}
        assert ans==want,(ans,want)
        print({c:float(x) for c,x in ans.items()},flush=True)
        out.append(dict(t=str(t),v=str(v),chi=str(chi),values={c:str(x) for c,x in ans.items()}))
    return dict(rows=n,monomials=m,scale=scale,exact=out)
if __name__=='__main__':
    data=exact([(Q(2,5),Q(3,8)),(Q(13,20),Q(9,10)),(Q(1,2),Q(1,1000))])
    (root/'results/v8ellcheck.json').write_text(json.dumps(data,indent=1)+'\n')
