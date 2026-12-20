"""Native distinct support and descendant 7/15 sectors in K units."""
from v20rfseven_four import *
from v20rfamix_base import rows as descend
from v20rfseven_run import stored
import gc

def stock(branch):
    root=place('mix'+branch)
    names=defaultdict(list)
    for i,(I,J,l,V)in enumerate(descend(branch)):
        if I!=(7,15):continue
        K=tuple(sorted(set(J)))
        for c,j,X,D,n,d,r in V:
            p=tuple(i for i,t in enumerate(D)if t<0)
            assert degree(I,J,X)==-l==-1
            if cycle(p)or (branch in ('S','J') and p in ((0,1),(1,2))):continue
            names[tag(p,K),p,K].append([c,j,X,D,n,d,r])
    out={}
    for (name,p,K),L in names.items():
        groups=defaultdict(list)
        for c,*T in L:groups[c].append(T)
        out[name]=dict(p=p,K=K,count=len(L),by_color={c:len(t)for c,t in groups.items()})
        J=K*2 if branch=='direct' else K
        with gzip.open(root/(name+'.gz'),'wt',encoding='utf8',compresslevel=1) as f:
            for c,L0 in groups.items():f.write(json.dumps([0,[7,15],J,c,L0])+'\n')
    ans=dict(N=1,branch=branch,total=sum(t['count']for t in out.values()),groups=out)
    (root/'manifest.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    return ans

def get(branch,name):
    if branch=='native':return data(name,1,True)
    return data(name,'mix'+branch)

def info(branch):
    if branch=='native':return manifest(1)
    P=place('mix'+branch)/'manifest.json'
    return json.loads(P.read_text(encoding='utf8')) if P.exists()else stock(branch)
def local(branch):
    return results/('v20rfseven_blocks_'+branch+'.json')
def archive(branch):
    p=local(branch)
    return json.loads(p.read_text(encoding='utf8'))if p.exists()else {}
def save(branch,T):
    p=local(branch);q=p.with_suffix('.part')
    q.write_text(json.dumps(T,indent=1,default=str)+'\n',encoding='utf8')
    q.replace(p)

@lru_cache(None)
def divisor(branch):
    if branch in ('native','direct'):return [sy.S.One]+[0]*7,[0]*8
    x=sy.Symbol('x');r=sy.Symbol('r')
    g=1/denominator(branch,x,r)
    def series(v):return [sy.expand(v).coeff(x,j)for j in range(8)]
    raw=sy.Poly(sy.expand(denominator(branch,x,r)),r)
    A=Rat([Q(str(u))for u in series(raw.nth(0))])
    B=Rat([Q(str(u))for u in series(raw.nth(1))])
    return tuple([sy.Rational(str(v[k]))for k in range(8)]for v in (one/A,-B/(A*A)))

def scale_values(branch,W,P):
    v,d=divisor(branch)
    V={};R={}
    for j in range(-7,1):
        V[j]=sy.expand(sum(W.get(t,0)*v[j-t]+P.get(t,0)*d[j-t]for t in range(-7,j+1)))
        R[j]=sy.expand(sum(P.get(t,0)*v[j-t]for t in range(-7,j+1)))
    return {j:t for j,t in V.items()if t},{j:t for j,t in R.items()if t}
def one_unit(branch,name,c,show=False):
    M=info(branch)['groups'][name]
    p,K=tuple(M['p']),tuple(M['K'])
    counts,G=get(branch,name)
    X=G[c]
    R=Raw(p,K)
    t0=time.time()
    W,P,cert=solve4(R,X,show)
    B,res=scale_values(branch,W,P)
    V=archive(branch)
    V[name+'.'+str(c)]=dict(name=name,c=c,b=B,rho_minus1=res,audit=cert,counts=dict(counts[c]))
    save(branch,V)
    print('result',branch,name,c,len(X),res,round(time.time()-t0,1),flush=True)
    return B,res
if __name__=='__main__':
    if sys.argv[1]=='stock':
        for t in ('direct','S','J'):print(t,stock(t)['total'])
    else:one_unit(sys.argv[1],sys.argv[2],int(sys.argv[3]),'--show'in sys.argv)

