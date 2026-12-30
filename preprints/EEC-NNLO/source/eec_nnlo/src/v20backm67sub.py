"""Finish the two- and three-axis residual periods of the exceptional m=7 families."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67push import *
import v20treecalc as E
import sympy as sy
def plans2():
    L=json.loads((results/'v20backm67_exc.json').read_text(encoding='utf8'))['rows']
    return {(i,j):(t,w,np.array(X),tuple(s),np.array(Y))for i,j,m,l,t,w,X,s,Y,q in L}
def reduce(F,t,w,X,sgn,Y,needed):
    out=Counter();stats=Counter()
    B=gammas(X,w,X.shape[1]-5)
    assert sum(a*y for a,y in zip(B,sgn))==0
    slopes=gammas(Y,w,Y.shape[1]-5)
    A=np.vstack((X,Y))
    for (c,j),(p,m)in F.items():
        L=list(p.terms());n=len(m)
        v=np.array([list(map(int,idx))for idx,coef in L],dtype=np.int64)
        M=v@A[:,:-n].T+(A[:,-n:]@np.array(m))
        assert not np.any(M%w)
        M//=w
        poles=(M[:,:len(X)]<=0)@np.array(sgn)-j
        for k in np.flatnonzero(poles>=needed-t):
            row=M[k].tolist();u=row[:len(X)];exps=tuple(row[len(X):])
            stats[int(poles[k])]+=1
            a=L[k][1]/w
            T=deep(u,sgn,B,j+needed-t,a)
            for h,v0 in T.items():out[c,h+t-needed,exps]+=v0
    return {k:q for k,q in out.items()if q},slopes,stats
def integral(A,t,slopes,needed,show=False,reverse=False):
    if not A:return {}
    ctx.cap=max(ctx.cap,16)
    x,y,z=E.ring().gens()[:3]
    polys=[x,y,x+y,x+y+1,y+1]if t==2 else [x,y,z,x+y,x+y+1,y+z,y+z+1]
    order=(0,1) if t==2 else (2,0,1)if reverse else(0,2,1)
    D={E.fkey(p):E.Mat([[int(h)]])for p,h in zip(polys,slopes)}
    assert all(h==int(h)for h in slopes)
    K=E.Set(D)
    idx=[K.lookup[E.fkey(p)]for p in polys]
    result={}
    for c in sorted({k[0]for k in A}):
        j0=min(j for col,j,h in A if col==c)
        level=t-j0-needed
        if level<0:continue
        E0=defaultdict(Poly)
        for (col,j,h),q in A.items():
            if col!=c:continue
            p=[0]*len(h)
            for i,a in enumerate(idx):p[a]=h[i]-int(i<t)
            E0[tuple(p)]+=Poly([0]*(j-j0)+[q])
        T=E.action(D,E.vectors(E0,level),order,E.mzv(level),level,show)
        for h,z0 in enumerate(T):
            if v:=sy.expand(z0):result[c,h+j0-t]=v
    return result
def execute(ids=None,verbose=False,reverse=False):
    Qp=plans2();info=Counter();out=[];count=Counter()
    start=time.monotonic()
    for i,j,m,l,h,L in read():
        if (i,j)not in Qp or ids is not None and i not in ids:continue
        f,V=mfamily('RV',i);t,w,X,s,Y=Qp[i,j]
        partial=[]
        for n in range(l,1):
            k=3+int(n<0)
            cols,P,Z=push(f,V,j,L,n,h-int(n<0))
            if not Z:continue
            A,slopes,stats=reduce(Z,t,w,X,s,Y,k)
            info.update(stats)
            if verbose:
                print('terms',i,j,n,sum(len(p)for p,v in Z.values()),len(A),stats,slopes,flush=True)
            result=integral(A,t,slopes,k,verbose,reverse)
            for (c,q),u in result.items():
                assert q>=-3-h
                partial.append([n,c,q,str(u)]);count[n,q]+=1
        print(i,j,m,t,partial,round(time.monotonic()-start,2),usage(),flush=True)
        out.append([i,j,m,l,h,partial]);gc.collect()
    if ids is None:save('_sub'+('_rev'if reverse else ''),dict(rows=out))
    print('finished',info,count,flush=True)
if __name__=='__main__':
    if not sys.argv[1:]or sys.argv[1]=='reverse':execute(reverse=len(sys.argv)>1)
    else:execute(set(map(int,sys.argv[1:])),True)
