"""Exact Laurent jets of each m=6,7 radial residue, untruncated source polynomial."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67all import iterate
from v20backm67sub import *
from itertools import islice
ctx.cap=20
@lru_cache(None)
def gamma_unit(k,s,sign):
    # Remove Gamma(1+s*b) and the integer Laurent valuation.
    A=Poly([1])
    for t in (range(1,k)if k>=1 else range(k,1)):
        if t:A*=Poly([t,s])
        else:A*=s
    assert A
    if k>=1 and sign>0 or k<=0 and sign<0:return Series(A,prec=12)
    return Series([1],prec=12)/Series(A,prec=12)
@lru_cache(32000)
def beta_unit(i,j,s,t):
    return gamma_unit(i,s,1)*gamma_unit(j,t,1)*gamma_unit(i+j,s+t,-1)
def gamma_groups(w,X,sgn):
    S=gammas(X,w,X.shape[1]-5)
    assert all(x==int(x)for x in S)
    S=list(map(int,S))
    assert list(sgn)==[1,1,-1]*(len(S)//3)
    for a,b,c in zip(S[::3],S[1::3],S[2::3]):assert a+b==c
    return S
def termblocks(X,sgn,slopes,Y,w,P,needed,d,audit):
    # Loop in bounded arrays. A zero-slope nonpositive numerator gamma is never tacitly discarded.
    A=np.vstack((X,Y))if d else X
    S=np.array(slopes,dtype=np.int64);sign=np.array(sgn,dtype=np.int64)
    for (c,j),(p,exp)in P.items():
        it=p.terms()
        while L:=list(islice(it,7000)):
            h=np.asarray([list(map(int,m))for m,q in L],dtype=np.int64)
            u=h@A[:,:-5].T+(A[:,-5:]@np.array(exp))
            assert not np.any(u%w)
            u//=w
            orig=u[:,:len(S)]
            F=orig<=0
            poles=F@sign-j
            bad=F[:,(S==0)&(sign>0)]
            if np.any(bad):
                k=np.flatnonzero(bad.any(axis=1))[0]
                raise ArithmeticError(('zero slope in numerator',orig[k].tolist(),slopes,sgn))
            vanished=F[:,(S==0)&(sign<0)].any(axis=1)
            audit['total']+=len(L);audit['zero']+=int(vanished.sum())
            chosen=np.flatnonzero(~vanished&(poles>=needed-d))
            audit['used']+=len(chosen)
            for k in chosen:
                m=u[k].tolist()
                yield c,int(poles[k]),m[:len(S)],tuple(m[len(S):]),L[k][1]/w
def pack_full(T,w,X,sgn,Y,d,needed,audit):
    S=gamma_groups(w,X,sgn)
    poles=Counter();E0=Counter()
    for c,p,u,h,a in termblocks(X,sgn,S,Y,w,T,needed,d,audit):
        G=Series([a],prec=12)
        for j in range(0,len(S),3):
            G*=beta_unit(u[j],u[j+1],S[j],S[j+1])
        e=p-needed+d
        assert e<G.prec
        poles[p]+=1
        for k in range(e+1):
            if v:=G[k]:E0[c,k-p,h]+=v
    return {k:v for k,v in E0.items()if v},poles
def sets():
    docs={}
    for key,(w,X,s)in plans().items():docs[key]=(0,w,X,s,None)
    docs.update(plans2())
    return docs
def process(lo=0,hi=1016,ids=None,verbose=False,reverse=False):
    tables=sets();out=[];st=time.monotonic();stats=Counter();poles=Counter();highest=0
    file='_periods_%d_%d'%(lo,hi)+('_rev'if reverse else '')
    def flush(done):
        save(file,dict(summary=stats,poles=sorted(poles.items()),highest=highest,complete=done,rows=out))
    for i,j,m,l,L in iterate():
        if i<lo or i>=hi or ids is not None and i not in ids:continue
        f,V=mfamily('RV',i)
        t,w,X,s,Y=tables[i,j];slopes=gammas(Y,w,len(V[j])-1)if t else ()
        part=[];source_stats=Counter()
        for n in range(l,1):
            need=-int(n==0)
            for c,iter0 in groupby(L,key=lambda r:r[0]):
                A=list(iter0)
                cols,P,R=push(f,V,j,A,n,100)
                if not R:continue
                assert max(g for cc,g in R)<100
                highest=max(highest,max(g for cc,g in R))
                source_stats[n]+=sum(len(p)for p,u in R.values())
                T,counter=pack_full(R,w,X,s,Y,t,need,stats)
                poles.update(counter)
                if t:Q1=integral(T,t,slopes,need,False,reverse)
                else:Q1={(c,q):v for (c,q,h),v in T.items()if v}
                for (cc,p),v in Q1.items():
                    if v:part.append([n,cc,p,str(v)])
                del T,R
        out.append([i,j,m,l,part,sorted(source_stats.items())])
        if verbose or len(out)%15==0:
            print(i,j,m,len(L),dict(source_stats),len(part),dict(stats),round(time.monotonic()-st,1),usage(),flush=True)
        if len(out)%15==0:
            if ids is None:flush(False)
            gc.collect()
    if ids is None:flush(True)
    print('done',len(out),stats,poles,highest,flush=True)
    return out
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='test':
        rows=process(ids=set(map(int,sys.argv[2:])),verbose=True)
        for row in rows:print(row[:4],row[4][:3],flush=True)
    else:process(*map(int,sys.argv[1:]))
