"""Evaluate the reduced RR m=2 simplex moments exactly by Euler IBP and dlog transport."""
import time,sympy as s,contextlib,io,json
from collections import defaultdict
from functools import lru_cache
from v20rvjet_rat import gamma,reg,combine,b,R,Q
from v20rvjet_euler import (Push,Euler,pack,Mat,eye,P,a,h,X,Y,ident,compress,shape,NQ,cv,monadd,Series)
from v20jpent_seed import axis,split
from v20jpent_finala import Integrals
from v20rpair import load,results
V=X;t=Y
pieces=[0]+[sum(u for j,u in enumerate((a,1,V,h))if m>>j&1)for m in range(1,16)]+[V-t,t,1+a+t,a+t]
def mon(m):
    return tuple((p,k)for p,k in zip(pieces,m)if k)
def gamma_key(sev):
    # Gamma(1+s b), excluding the Mellin scale and the inverse incomplete beta.
    top=[1,1,7]+([1]if sev else [-1,1,1])
    bot=[2,2,3,2,1]
    return gamma([(1,g)for g in top],[(1,g)for g in bot])[1]
def chain(sev,ext=tuple(range(1,7))):
    W=[(a,s.Matrix([[3 if sev else 2]])),(h,s.Matrix([[1]])),(1+a+V+h,s.Matrix([[-7]]))]
    chain=[]
    if sev:
        W.extend([(t,s.Matrix([[-1]])),(V-t,s.Matrix([[2]])),(1+a+t,s.Matrix([[-1]]))])
        A=Push(W,'Y',extra=[(a+t,None)]);W=A.next
        chain.append(A)
    else:W.append((V,s.Matrix([[2]])))
    C=Push(W,'h',extra=[(pieces[m+8],None)for m in ext])
    chain.append(C)
    G=Push(C.next,'X',endpoint=0 if sev else None,extra=[(x,None)for x in (V,V+1,V+a,V+a+1)])
    chain.append(G)
    return chain
def start(G,n=6):
    # Tangent V << a << 1. Only the V pole survives the t integral.
    g=gamma([(1,1),(1,6)],[(1,7)])[1]
    if len(G)==3:
        g=combine(g,gamma([(1,-1),(1,2)],[(1,1)])[1])
        A=G[0]
        seed=[]
        for u,B in zip(A.poles,A.B):
            if B is None:continue
            z=s.Rational(-1,2) if u==V-t or u==t-V else s.S.Zero
            seed.extend([z*s.Rational(str(B[k,0]))for k in range(B.nrows())])
        assert any(seed) and len(seed)==A.d
    else:seed=[s.S.One]
    C=G[-2];L=[];R0=[]
    scale0=gamma([(1,1),(1,-1)])[1]
    if len(G)==3:scale0=combine(scale0,gamma([(1,-1),(1,2)],[(1,1)])[1])
    for u,B in zip(C.poles,C.B):
        if B is None:continue
        val=u.subs({'X':0,'a':0,'h':0})
        assert val==0 or val==1,u
        phi=s.Rational(1 if val else 7,6)
        w=[sum(s.Rational(str(x))*v for x,v in zip(row,seed))for row in B.tolist()]
        L.extend(phi*x for x in w)
        R0.extend((0 if val else -1)*x for x in w)
    assert len(L)==C.d
    z=s.Matrix(L);z0=s.Matrix(R0)
    Z=G[-1];bak=Z.endpoint;Z.endpoint=None
    try:return axis(Z,[x*z+y*z0 for x,y in zip(reg(g)[:n+1],reg(scale0)[:n+1])],'aX')
    finally:Z.endpoint=bak
def inputs(T,shift):
    assert all(v.val()>=-shift for v in T.values()),min(v.val()for v in T.values())
    return pack(((mon(p),0,v)for p,v in T.items()),shift)
def ematrix(G,data,shift,log=False):
    T=inputs(data,shift)
    for e in G:
        from v20rvjet_fastpush import FastEuler
        op=FastEuler(e)
        with contextlib.redirect_stdout(None if not log else __import__('sys').stdout):
            T=op.run(T)
        print(e.name,shape(T),flush=True)
        for method in (op.partial,op.decompose,op.edge,op.coeff):method.cache_clear()
    return T
@lru_cache(None)
def matrices(sev):
    G=chain(sev)
    I=Integrals(G,start(G))
    return G,I
def reduce(data,sev):
    G,I=matrices(sev)
    T=ematrix(G,data,3-int(sev))
    out=I.contract({k:Series([0]+v.coeffs()[:7],prec=NQ)for k,v in T.items()})
    return {k-1:v for k,v in out.items()if k>-6}
def scale(n,sev,mellin=True):
    # Complete inverse beta multiplier at the x^(n+3b) residue.
    r,g=gamma([(3,2)],[(1,1),(3,4)])
    r/=2*(1+b)
    if mellin:
        y,k=gamma([(n,3),(3,4)],[(3+n,7)])
        r*=y;g=combine(g,k)
    v=r.series(7)
    f=reg(combine(gamma_key(sev),g))
    return [s.expand(sum(v.get(h-k,0)*x for k,x in enumerate(f)))for h in range(8)]
def norm(n,sev,raw,mellin=True):
    f=scale(n,sev,mellin)
    return {k:s.expand(sum(raw[k-j]*f[j]for j in range(k+7)))for k in raw}
def run(n,only=None,method='raw'):
    import sys
    tic=time.time()
    out=defaultdict(dict)
    for (c,sev),T in sorted(load(n,method).items(),key=lambda q:q[0][::-1]):
        if only is not None and c!=only:continue
        print('color',c,sev,len(T),round(time.time()-tic,1),flush=True)
        raw=reduce(T,sev)
        print('raw',c,sev,[str(raw[k])for k in range(-6,-1)],flush=True)
        Q0=norm(n,sev,raw)
        print('scaled',c,sev,Q0,flush=True)
        out[c][int(sev)]={k:str(x)for k,x in Q0.items()}
        extra='' if method=='raw' else '_'+method
        path=results/f'v20rpair_{n}{extra}_part{c}_{int(sev)}.json'
        path.write_text(json.dumps(out[c][int(sev)],indent=2)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]),method=sys.argv[2] if len(sys.argv)>2 else 'raw')
