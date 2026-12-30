"""Mellin projection for the m=3 logarithm with explicit coface support."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backrv_faces import *
from v20backfan_faces import Faces
from v20backweight import partial,weight
from v20backjet import pivots
from v20backrv_jet import project,poly
from v20backrv_int import pack
from v20backrv_adjoint import adjoint
from flint import fmpz_mat
from math import comb


def relevant(A,V,w,L,hit,lower=3):
    good=sum(1<<int(j)for j in np.flatnonzero((w<=0)&(L<=0)))
    seen={}
    def walk(X,mask):
        if mask in seen:return
        seen[mask]=X
        for q in bits(good&~mask):
            Y=X&A.A[q];C=A.closure(Y)
            if not C&~good:walk(Y,C)
    for i,j in combinations(bits(hit),2):
        X=A.A[i]&A.A[j]
        key=A.closure(X)
        if not key&~hit:walk(X,key)
    for key in seen:
        if key.bit_count()<lower:continue
        r=list(bits(key))
        d=fmpz_mat(V[r].tolist()).rank()
        if d>=lower:yield d,r


def candidates3(quick=False,lower=3):
    t=time.perf_counter()
    answer=[];tally=Counter()
    for i,((e,M,V),(L,S)) in enumerate(zip(geometries('mellin','RV'),degrees('RV'),strict=True)):
        V=np.array(V);w=V[:,1];L=np.array(L);S=np.array(S)
        key0=(L<=0)&(w<0)&(S==-3*w)
        if np.sum(key0)<2:continue
        p=base('RV',e,M)
        A=Faces(V,p)
        hit=sum(1<<int(h)for h in np.flatnonzero(key0))
        if A.degree(hit)<2:continue
        fs=relevant(A,V,w,L,hit,lower)if quick else faces(V,p,L,S,lower,1)
        filtered=[]
        for d,r in fs:
            mask=hit&sum(1<<j for j in r)
            if mask.bit_count()<2 or A.degree(mask)<2:continue
            filtered.append([d,r]);tally[d]+=1
        if filtered:answer.append([i,sorted(filtered)])
        if len(answer)%40==1:print(i+1,len(answer),sum(tally.values()),time.perf_counter()-t,flush=True)
    print('RV',len(answer),sorted(tally.items()),flush=True)
    out=dict(cut='RV',threshold=lower,count=sum(tally.values()),inputs=answer)
    target=results/f'v20backm2_face3_d{lower}.json'
    if lower==3:
        alt=json.loads((results/'v20backm2_face3.json').read_text(encoding='utf8'))
        assert [[i,[q for q in a if q[0]>=4]]for i,a in answer if any(q[0]>=4 for q in a)]==alt['inputs']
    txt=json.dumps(out,separators=(',',':'))+'\n'
    if target.exists():assert txt==target.read_text(encoding='utf8')
    else:target.write_text(txt,encoding='utf8')


def data(lower=3):
    return json.loads((results/f'v20backm2_face3_d{lower}.json').read_text(encoding='utf8'))['inputs']


@lru_cache(None)
def rates():return degrees('RV')


def level(i,g,batch,layer,f,V,J,s,pull,report=True):
    t=time.monotonic();total,use,groups=batch
    if not groups:return {},0,[]
    high=[];rho={}
    for j,(d,r)in enumerate(g):
        if d<=layer or j not in groups:continue
        term=defaultdict(Q)
        for c,h,m,v,b,w in groups[j]:
            if h<=d-layer:term[c,h,m,v,b]+=w
        live={key for key,x in term.items()if x}
        high.append((d,set(r),live))
        for key in live:
            if key[1]:assert rho.setdefault(key,term[key])==term[key]
    T=defaultdict(Q);n=0;failed=[]
    for j,(d,r)in enumerate(g):
        if d!=layer:continue
        A={}
        for m0,F,keys in high:
            if set(r)<=F:
                for key in keys:A[key]=max(m0-layer,A.get(key,0))
        L=[row for row in groups.get(j,[])if row[1]==0]+[(*key,rho[key])for key in A if key[1]]
        if not L:continue
        call=adjoint if len(L)>=2000 else project
        cols,init,out=call(f,V[r],layer,J,L,n=0,k=layer,high=A)
        if not out:continue
        C=partial(weight(V,s,r,cols,pull,1,layer))
        rates={j:v for (m,j),v in C.items() if m==3 and j>=2}
        if not rates:continue
        obj=dict(i=i,d=layer,r=r,cols=cols,init=list(map(poly,init)),rows=[
             [c,l,poly(P),den]for (c,l),(P,den)in sorted(out.items())])
        n+=1
        Z=pack(obj,V,s,check=False)
        if Z is None:
            failed.append(obj)
            continue
        _,W=Z
        for seed,G in enumerate(W):
            for (c,k),q in G.items():
                for h,p in rates.items():T[seed,c,k,h]+=q*p
    bad=defaultdict(Q)
    for (seed,c,k,h),p in T.items():bad[c,k,h]+=(-1)**seed*p
    bad={k:v for k,v in bad.items()if v}
    if report:print('sector',i,layer,total,use,len(groups),n,len(failed),len(bad),round(time.monotonic()-t,2),flush=True)
    return {k:v for k,v in T.items()if v},n,failed


def run(lo=0,hi=1016,lower=3):
    t=time.monotonic();s=0;f=0
    for i,g in data(lower):
        if not lo<=i<hi:continue
        path=results/f'v20backm2_d{lower}_{i}.json.gz'
        if path.exists():continue
        batch=filtered(i,g,k=lower)
        f,V=mfamily('RV',i)
        J=source(f)
        slope=np.array(rates()[i][1])
        pull=Pull(V,f.P)
        tmp=dict(i=i,terms=[],kept=0,failed=[])
        for layer in [lower]:
            T,n,failed=level(i,g,batch,layer,f,V,J,slope,pull)
            tmp['terms']+=[[layer,*key,str(q)]for key,q in sorted(T.items())]
            tmp['kept']+=n;tmp['failed']+=failed
        path.write_bytes(gzip.compress(json.dumps(tmp,separators=(',',':')).encode(),mtime=0))
        s+=tmp['kept']
        del f,V,J,batch,pull
    print('total',s,round(time.monotonic()-t,2),flush=True)


if __name__=='__main__':
    if not sys.argv[1:]:candidates3(True)
    elif sys.argv[1]=='slow':candidates3()
    else:run(*map(int,sys.argv[1:]))
