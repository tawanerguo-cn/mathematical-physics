"""Weight-seven extension of v20jpent_te0. Keep mixed words symbolic through final contraction."""
from v20jpent_seed import *
from v20rvjet_push import P,ident
from v20jric_exact import letter as half
from v20input import results
import json
def endpoint7(M,D):
    # A nilpotent residue applied to the order-seven seed would only
    # produce a logarithm at order eight. Keep its constant projection.
    from v20rvjet_afinal import inv
    pseudo,P=inv(M)
    aa=[];zz=[];logs=[]
    for k,d in enumerate(D):
        a=column(M.nrows());z=column(M.nrows())
        for c,x in d.items():
            v=P*x
            if M*v:
                assert k==7,(k,c)
                logs.append((str(c),[i for i,[t]in enumerate((M*v).tolist())if t]))
            a[c]+=pseudo*x;z[c]+=v
        aa.append(clean(a));zz.append(clean(z))
    print('log checks above truncation',len(logs),flush=True)
    return aa,zz
@lru_cache(None)
def transformed(w):
    if 2 not in w:return letter(w)
    if -1 not in w:return half(w)
    # A free formal letter for a possible unmapped outer pole. No approximation.
    return s.Symbol('Gx'+''.join({-1:'M',0:'0',1:'1',2:'H'}[a]for a in w))
def terminal0(G,Y):
    D=G[-1];n=D.d
    P0={str(P[i]):P[i]for i in D.next}
    U={str(P[i]):w for i,w in D.next.items()}
    names=['a','a + 1','a - 1','2*a + 1']
    assert not (set(U)-set(names)-{'a^2 + a + 1'})
    poles=[P0[x]for x in names]
    M=[U[x]for x in names];A,B,C,Qm=M
    Z=Mat(n,n);E=U.get('a^2 + a + 1',Z)
    H={0:A,1:-A-B-C-Qm,2:C,-1:Qm}
    y=[split(v)for v in Y]
    kmax=len(Y)-1
    I={j:[column(n)for k in y]for j in H}
    for j,v in enumerate(y):
        for c,x in v.items():
            def rec(w,R):
                assert not E*R,('active quadratic',w,j,c)
                assert len(w)+j==7 or not(2 in w and -1 in w),('coupled',w,j,c)
                k=j+len(w)
                if k==kmax:return
                for i,L in H.items():
                    term=transformed((i,)+w)
                    if term:vecaddsym(I[i][k+1],c*term,R)
                    r=L*R
                    if r:rec((i,)+w,r)
            rec((),x)
    z=[]
    for k,v in enumerate(y):
        r=column(n);plus(r,v)
        for i,T in H.items():
            for c,x in I[i][k].items():
                if x:r[c]+=T*x
        z.append(clean(r))
    a,left=endpoint7(A,y);b,right=endpoint7(-H[1],z)
    W=[[column(n)for _ in y]for _ in M]
    for k in range(len(Y)):
        for j,i in enumerate([0,None,2,-1]):
            if i is not None:plus(W[j][k],I[i][k])
            plus(W[j][k],I[1][k],-1);plus(W[j][k],b[k],-1)
        plus(W[0][k],a[k])
        chk=column(n)
        for T,V in zip(M,W):
            for c,x in V[k].items():
                if x:chk[c]+=T*x
        plus(chk,left[k]);plus(chk,right[k],-1)
        assert not clean(chk)
    def syms(D):return [s.Matrix(recombine(e,n))for e in D]
    out=list(map(syms,W)),syms(left),syms(right)
    T=dict(poles=list(map(str,poles)),basis=[[[str(x)for x in row]for row in cols]for cols in [*out[0],out[1],out[2]]])
    (results/'v20jric_te7_moments.json').write_text(json.dumps(T,separators=(',',':'))+'\n',encoding='utf8')
    return (poles,*out)
