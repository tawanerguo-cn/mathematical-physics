"""Univariate Hermite reduction in the last ratio t."""
from v20jettwin_107reduce import *
from flint import fmpq_poly as P
t=P([0,1]);den=(t,t-1,t+1,t*t+t+1,t*t+1)
@lru_cache(None)
def partial(num,powers):
    v=P(list(num));u=P([1])
    for d,k in zip(den,powers):
        if k>0:u*=d**k
        elif k<0:v*=d**(-k)
    a,b=divmod(v,u)
    out={(0,0,i):x for i,x in enumerate(a.coeffs())if x}
    for j,(d,k)in enumerate(zip(den,powers)):
        if k<=0:continue
        z=d**k
        g,c,h=(u//z).xgcd(z)
        assert g==1
        m=(c*b)%z
        for l in reversed(range(1,k+1)):
            m,v0=divmod(m,d)
            for i,x in enumerate(v0.coeffs()):
                if x:out[j,l,i]=x
    return out
def clear(m):return {i:v for i,v in m.items()if v.coeffs()}
def act(C,M,z):
    out=defaultdict(z)
    for i,v in C.items():
        for j,a in M.get(i,{}).items():out[j]+=v*a
    return clear(out)
def reduce_t(ci,cap=7):
    M=connection()[2];ctx.cap=max(ctx.cap,cap)
    total=union(*((p.degree(),m)for p,m in zip(den,M)))
    F=lambda:Rat([],prec=cap)
    b=Rat([0,1],prec=cap)
    D=defaultdict(lambda:defaultdict(F))
    for line in gzip.open(results/f'v20jettwin_107_t{ci}.jsonl.gz','rt'):
        i,p,z=json.loads(line)
        T=defaultdict(lambda:[Q(0)]*cap)
        for (j,k),v in z:T[j][k]+=Q(v)
        for n,d in T.items():
            v=Rat(d,prec=cap)
            for key,c in partial(tuple([0]*n+[1]),tuple(-k for k in p)).items():D[key][i]+=v*c
    print('t initial',sorted(D.keys()),flush=True)
    def scatter(n,p,C,mult=1):
        if not C:return
        for key,w in partial(tuple(n.coeffs()),tuple(p)).items():
            V=D[key]
            for l,v in C.items():V[l]+=v*(w*mult)
    for k in range(max((n for i,d,n in D if d==0),default=-1),-1,-1):
        C=clear(D.pop((0,0,k),{}))
        W=defaultdict(F)
        for n in range(1,cap):
            C={i:-v*b/(k+1)for i,v in C.items()}
            for i,v in C.items():W[i]+=v
            C=act(C,total,F)
        for j,m in enumerate(M):
            p=[0]*len(M);p[j]=1
            q=t**(k+1)*den[j].derivative()-den[j].degree()*t**k*den[j]
            scatter(q,p,act(W,m,F))
    for k in range(max((d for i,d,n in D),default=1),1,-1):
        for i,h in enumerate(den):
            rows=[clear(D.pop((i,k,n),{}))for n in range(h.degree())]
            if not any(rows):continue
            assert h.degree()==1
            C=rows[0];W=defaultdict(F)
            for n in range(1,cap):
                C={j:v*b/(k-1)for j,v in C.items()}
                for j,v in C.items():W[j]+=v
                C=act(C,M[i],F)
            for j,m in enumerate(M):
                if i==j:continue
                p=[0]*len(M);p[i]=k-1;p[j]=1
                scatter(den[j].derivative(),p,act(W,m,F))
    out={k:clear(v)for k,v in D.items()if clear(v)}
    print('t_out',ci,[(k,len(v),min(x.valuation()for x in v.values()))for k,v in out.items()],flush=True)
    assert all(d==1 for i,d,n in out)
    return out
def save(i):
    D=reduce_t(i)
    data=[[j,l,k,list(map(str,v.coeffs()))]for (j,d,l),m in D.items()for k,v in m.items()]
    (results/f'v20jettwin_107_c{i}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':
    for j in sys.argv[1:]or ('0','1','2'):save(int(j))
