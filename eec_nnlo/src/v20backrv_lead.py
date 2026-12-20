"""Independent leading-power, highest homogeneous Mellin residues of bare RV."""
from v20backrv_adjoint import *
from v20rjoin import COLORS
from v20backweight import partial,weight
from collections import Counter,defaultdict
from hashlib import sha256

def relevant(g,k,f,V,n,degree,J):
    T,L,cost,masks=tests(f,V,g,J)
    active=[]
    for d,r,rows in k:
        U=frozenset(r)
        jj=next(i for i,Q0 in enumerate(g)if Q0==(d,r))
        z,a=masks[jj];idx=z+[a]
        W=V[r,1].tolist();W.append(sum(W))
        val=T[idx]+n*np.array(W)
        R=[]
        for c,j,m,v,h,q in rows:
            if j>d-degree:continue
            if np.all(val+cost(m)[idx]+L[idx,:]@(*v,h)<=0):R.append((c,j,m,v,h,q))
        if R:active.append((d,r,R))
    return active
def leadstream(n=-1,degree=6,lo=0,hi=1016):
    S=degrees('RV');p=psutil.Process()
    seen=Counter();t=time.perf_counter()
    for i,G in groupby(read(),key=itemgetter(0)):
        if i<lo:continue
        if i>=hi:break
        L,s=S[i];V=np.array(directions('RV')[i][-1])
        table=[(d,r,R)for _,d,r,R in G if d>=degree and all(L[j]+n*V[j,1]<=0 for j in r)]
        if not table:continue
        f,V=mfamily('RV',i);J=source(f)
        g=[(d,r)for d,r,R in table]
        active=relevant(g,table,f,V,n,degree,J)
        for d,r,R in active:
            high={}
            T=defaultdict(Q)
            for c,j,m,v,h,w in R:T[c,j,m,v,h]+=w
            for e,s,A in active:
                if e<=d or not set(r)<=set(s):continue
                P=defaultdict(Q)
                for c,j,m,v,h,w in A:P[c,j,m,v,h]+=w
                for q,w in P.items():
                    if not w:continue
                    if q in T:assert T[q]==w
                    T[q]=w
                    high[q]=max(high.get(q,d-degree),e-degree)
            B=[(*q,w)for q,w in T.items()if w]
            high={q:max(high.get(q,0),d-degree)for q in T}
            if not B:continue
            cols,init,A=project(f,V[r],d,J,B,n=n,k=degree,high=high)
            seen[d,'tried']+=1
            if A:
                seen[d,'retained']+=1
                yield dict(i=i,d=d,r=r,cols=cols,init=list(map(poly,init)),rows=[
                    [c,j,poly(P),Q]for (c,j),(P,Q) in sorted(A.items())])
            if sum(seen.values())%150==0:print(i,dict(seen),round(time.perf_counter()-t,2),p.memory_info().rss>>20,flush=True)
    print('computed',dict(seen),round(time.perf_counter()-t,2),flush=True)

def leading():
    name=filename('lp.jsonl.gz')
    if not name.is_file():
        tmp=filename('lp.part.gz')
        save_lines(tmp,leadstream())
        tmp.replace(name)
    S=degrees('RV');out=[defaultdict(Q),defaultdict(Q)]
    stats=Counter();failed=[];prev=-1
    with gzip.open(name,'rt',encoding='utf8')as file:
        for line in file:
            obj=json.loads(line)
            i,d,r,A,cols,R=parts(obj)
            if prev!=i:
                f,V=mfamily('RV',i);s=np.array(S[i][1]);prev=i;pull=None
            ans=pack(obj,V,s)
            if ans is None:failed.append([i,d,r]);continue
            stats[d,'total']+=1
            if not any(ans[1]):continue
            assert d==6,(i,d,r,ans)
            stats[d,'active']+=1
            if pull is None:pull=Pull(V,f.P)
            W=weight(V,s,r,cols,pull,1,d)
            for k,T in enumerate(ans[1]):
                for (c,j),v in T.items():
                    assert not j
                    for (m,l),x in partial(W).items():
                        assert m==int(m)
                        out[k][c,int(m),l]+=v*x/3
    def tab(Z):
        return [[COLORS[c],m,j-1,str(v*(-1)**(j-1)/factorial(j-1))]for (c,m,j),v in sorted(Z.items())if v]
    a,b=map(tab,out)
    print('faces',stats,'fail',len(failed),failed[:7],'equal',a==b,flush=True)
    print('LP',a)
    obj=dict(scope='H=z^3 RV, highest degree x^(-1+m*b) log(x)^j b^(j-5) in Born denominator.',
             hash=sha256(name.read_bytes()).hexdigest(),failed=failed,complete=not failed and a==b,log=a,other=b)
    filename('lead.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj
if __name__=='__main__':
    guard(890)
    leading()
