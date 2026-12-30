"""Integrate the m=6,7 residue integrands using exact gamma shifts."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67 import *
from v20backm67sel import read
from itertools import groupby
from v20backgamma import deep
from flint import fmpq_series as Series,ctx
ctx.cap=18
def plans():
    L=json.loads((results/'v20backm67_chains.json').read_text(encoding='utf8'))['rows']
    return {(i,j):(w,np.array(X,dtype=np.int64),tuple(sgn)) for i,j,m,l,w,X,sgn,_ in L}
def slope_base(dim):
    return [1]+[0]*(dim-1)+[-3,-4,1,-2,-2]
def gammas(X,w,dim):
    return tuple(Q(int(u),w)for u in (X@np.array(slope_base(dim),dtype=np.int64)).tolist())
def newton(J,first):
    return tuple(str(p) for p in first)
def packed(X,w,sgn,res,needed,strict=True):
    acc=Counter();info=Counter()
    for (c,j),(p,m)in res.items():
        H=list(p.terms());n=len(m)
        A=np.asarray([list(map(int,z))for z,q in H],dtype=np.int64)
        deg=A@X[:,:-n].T+(X[:,-n:]@np.array(m))
        if w!=1:
            assert not np.any(deg%w)
            deg//=w
        pole=(deg<=0)@np.array(sgn,dtype=np.int64)-j
        info.update(map(int,pole))
        for index in np.flatnonzero(pole>=needed):
            e=tuple(deg[int(index)].tolist())
            acc[c,j,e]+=H[int(index)][1]/w
    return acc,info
def integrate(P,w,X,sgn,needed):
    A,info=packed(X,w,sgn,P,needed)
    slopes=gammas(X,w,X.shape[1]-5)
    assert not sum(s*t for s,t in zip(slopes,sgn))
    B=Counter()
    for (c,j,u),a in A.items():
        if not a:continue
        try:v=deep(u,sgn,slopes,j+needed,a)
        except Exception:
            print('singular',c,j,u,sgn,list(map(str,slopes)),flush=True)
            raise
        for n,z in v.items():B[c,n-needed]+=z
    return B,info
def project1(f,V,j,rows,n,cap):
    if cap<0:return [],[],{}
    return project(f,V[[j]],1,source(f),[t for t in rows if t[1]<=cap],n,1-cap)
def run(lo=0,hi=1016,ids=None,show=True):
    from v20backm67push import push
    T=plans();start=time.perf_counter();info=Counter();C=Counter();out=[]
    for i,g in groupby(read(),key=lambda t:t[0]):
        if not lo<=i<hi or ids is not None and i not in ids:continue
        f,V=mfamily('RV',i)
        for i,j,m,l,h,L in g:
            if (i,j)not in T:continue
            w,X,s=T[i,j]
            rows=[];total=0
            for n in range(l,1):
                needed=3+int(n<0);cap=h-int(n<0)
                if cap<0:continue
                for col,g0 in groupby(L,key=lambda t:t[0]):
                    cols,P,R=push(f,V,j,list(g0),n,cap)
                    if not R:continue
                    assert cols==[0]+list(range(2,V.shape[1]))
                    Z,F=integrate(R,w,X,s,needed)
                    info.update(F);total+=sum(F.values())
                    for (c,t),u in Z.items():
                        if u:
                            assert t>=-3-h,(i,j,c,n,t,h,u)
                            rows.append([n,c,t,str(u)]);C[m,n,t]+=1
                    del R
            out.append([i,j,m,l,h,rows])
            if show or len(out)%20==0:
                print(i,j,m,h,len(L),total,len(rows),round(time.perf_counter()-start,2),usage(),flush=True)
            if ids is None and len(out)%20==0:
                save('_int_%d_%d'%(lo,hi),dict(rows=out,complete=False))
        if len(out)%16==0:gc.collect()
    if ids is None:save('_int_%d_%d'%(lo,hi),dict(rows=out,complete=True))
    print('end',len(out),C,info,flush=True)
    return out
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='sample':
        T=run(ids=set(map(int,sys.argv[2:])))
        print(T[:5])
    else:run(*map(int,sys.argv[1:]),show=False)
