"""Two energetic u legs C of m=5, scalar reduction in the transverse pair."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20input import results,getlines
from v20backfan_uv import gamma,gcdred,plus,serial
from itertools import combinations
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod,comb
from flint import fmpq as Q,fmpq_poly as P,fmpq_mpoly_ctx as Ctx
import json

label='DGHxyqaAC'
m={3:(0,''),5:(-1,'x'),9:(-1,'y'),17:(0,'q'),6:(1,'D'),10:(1,'G'),18:(0,'a'),
   12:(0,'H'),20:(-1,'ax'),24:(-1,'ay'),7:(-1,'x'),11:(-1,'y'),19:(0,'C'),13:(-1,''),
   21:(-1,'xA'),14:(0,'H'),22:(-1,'ax'),25:(-1,'yA'),26:(-1,'ay'),28:(-1,'a'),
   15:(-1,''),23:(-1,'xA'),27:(-1,'yA'),29:(-1,'A'),30:(-1,'a')}
def vector(M):
    j,s=m[M];return (j,)+tuple(s.count(c)for c in label)

def rows():
    ids=defaultdict(list)
    for M,N,H,z,ex,arms in json.loads((results/'v20backfan_patterns_RR.json').read_text()):
        if M==5 and N==0 and H[1:3]==[-1,-1]:
            for i,j,p in arms:ids[i].append((j,p))
    for i,(e,R)in enumerate(getlines('RR')):
        for j,p in ids[i]:
            def shift(v):return sum(1<<p.index(k)for k in range(5)if v>>k&1)
            den=list(map(sum,zip(*(vector(shift(l))for l in e))))
            edges=[vector(shift((1<<u)+(1<<v)))for u,v in combinations(range(5),2)]
            for c,k,z,n,f in R:
                powers=tuple(map(int,z))
                delta=sum(t*r[0]for r,t in zip(edges,powers))-den[0]
                assert delta>=-3,(i,j,e,delta)
                if delta!=-3:continue
                d,g,H,x,y,q,a,A,C=(sum(t*r[u]for r,t in zip(edges,powers))-den[u]for u in range(1,len(den)))
                if H>=0 or min(d,g)>=0:continue
                if g<0:g,d,x,y=d,g,y,x
                assert d==-1 and g>=0 and C==-1
                # G=H+I-D. All terms containing D as factor become scaleless.
                for l in range(min(g,-H-1)+1):
                    yield c,k,(-H-l,g-l,x,y,q,a,A,C),Q(n*comb(g,l),f)

def run():
    Z=defaultdict(lambda:P([0]))
    for c,k,key,w in rows():Z[c,key]+=P([0]*k+[w])
    print('count',len(Z),flush=True)
    H=Counter()
    for (c,(j,r,x,y,q,a,A,C)),v in Z.items():
        if not v:continue
        H[c,j,r,x,y]+=1
    print(H)
    data=[[c,k,[str(i)for i in v]]for (c,k),v in sorted(Z.items())if v]
    L=Ctx.get(('b','x','a'));b,x,a=L.gens();A=1+a
    D=defaultdict(lambda:L.constant(0))
    ma=min(k[5]for c,k,v in data);mA=min(k[6]+k[4]for c,k,v in data)
    for c,(j,r,u,y,q,aa,e,f),v in data:
        assert (j,r,f)==(1,0,-1)
        D[c]+=sum(Q(z)*b**i for i,z in enumerate(v))*x**u*(1-x)**(y+1)*a**(aa-ma)*A**(e+q-mA)*(-1)**(q%2)
    assert not any(D.values())
    out=dict(rows=data,common_exponents=[ma,mA],residues={c:str(v)for c,v in sorted(D.items())})
    (results/'v20backfan_fiveC.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
