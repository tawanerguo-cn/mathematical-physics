"""Exact analytic integration of RV face residues after a generic slope projection."""
from v20backrv_beta import *
from v20backbeta import beta_chain, init
from v20backgamma import matrix,deep,expand_gamma
from v20backweight import projection
from v20mellin import directions
from v20input import save_lines

@lru_cache(2048)
def chain(n,cols):
    R=Ctx.get(tuple('t'+str(i)for i in range(n)))
    P=[R.from_dict({x:Q(a,b)for x,a,b in row})for row in cols]
    for j in [1,2]:
        ch=beta_chain(P,nmax=j)
        if ch is not None:
            w,C=ch
            X,sgn=matrix(w,C)
            return w,X,sgn
def pack(obj,V,S,seeds=(101,211),check=True):
    i,d,r,A,cols,R=parts(obj);n=len(cols)
    ch=chain(n,tuple(tuple((tuple(q),x,y)for q,x,y in a)for a in A))
    if ch is None:return None
    width,X,sgn=ch
    info=Counter();out=[]
    for seed in seeds:
        g=projection(V[r],S[r],1,d,seed)
        slope=[int(k<2)+g[k]for k in cols]+[-3,-4,1,-2,-2]
        B=[dot(row,slope)/width for row in X.tolist()]
        assert dot(B,sgn)==0
        out.append([B,defaultdict(Q)])
    for c,j,p,m in R:
        mm=np.array(m)
        shifts=np.array([q for q,x,y in p])
        deg=X[:,:n]@shifts.T+(X[:,n:]@mm)[:,None]
        if width!=1:
            assert not np.any(deg%width),(i,r,width,deg)
            deg=deg//width
        for nums,(e,x,y) in zip(deg.T.tolist(),p,strict=True):
            pole=sum(t for t,k in zip(sgn,nums)if k<=0)-j
            info[pole]+=1
            if pole<0:continue
            q0=Q(x,y*width)
            for B,z in out:
                if pole<=1:
                    order,v,lin=expand_gamma(nums,sgn,B,j)
                    if v:z[c,order]+=v*q0
                    if lin:z[c,order+1]+=lin*q0
                else:
                    for o,v in deep(nums,sgn,B,j,q0).items():z[c,o]+=v
    ans=[]
    for B,z in out:
        if check:
            assert not any(v and q<max(-1,d-7) for (c,q),v in z.items()),(i,r,z)
        # The only possible nonrational term at zero order is zeta(2)
        # times the order -2 coefficient. Every monomial shares the same gamma slopes.
        ans.append({(c,k):q for (c,k),q in z.items()if q})
    return info,ans
def run(lo=7,hi=8,a=0,b=1016):
    if lo==5:
        from v20backrv_five import read5
        rows=read5(a,b)
    else:rows=records(a,b,lo,hi)
    S=degrees('RV')
    info=Counter();tot=Counter();failed=[];results0=[]
    t0=time.perf_counter()
    for key,obj in enumerate(rows):
        i=obj['i'];V=np.array(directions('RV')[i][-1]);s=np.array(S[i][1])
        v=pack(obj,V,s)
        if v is None:failed.append([i,obj['r']]);continue
        nn,ans=v;info.update(nn)
        if ans[0]!=ans[1]:tot['different']+=1
        for c,k in ans[0]:tot[c,k]+=1
        if any(ans):
            results0.append([i,obj['r'],obj['cols'],[[[c,k,str(q)]for (c,k),q in sorted(T.items())]for T in ans]])
        if key%200==199:
            print(key+1,len(failed),info,tot,round(time.perf_counter()-t0,1),flush=True)
    print('total',key+1,info,tot,len(failed),failed[:4],round(time.perf_counter()-t0,1),flush=True)
    obj=dict(records=key+1,rows=results0,failed=failed,profile=sorted(info.items()))
    filename('int_%s_%s_%s_%s.json.gz'%(a,b,lo,hi)).write_bytes(gzip.compress(
         json.dumps(obj,separators=(',',':')).encode(),compresslevel=5,mtime=0))
    return obj
if __name__=='__main__':
    guard(890)
    run(*map(int,sys.argv[1:]))
