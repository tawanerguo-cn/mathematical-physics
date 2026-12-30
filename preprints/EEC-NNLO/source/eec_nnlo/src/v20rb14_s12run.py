"""Angular transport for 7+12+13. Two regular faces and one divided difference."""
from v20rb14_s12red import *
from v20rb9_run import run
def cut_sys(H,m):
    return Sys(Mat([r[:m]for r in H.A.tolist()[:m]]),Mat([r[:m]for r in H.B.tolist()[:m]]),
               Mat(H.v.tolist()[:m]))

def base12(h,p,S,N):
    eta=2*h+1
    P=eta+p
    d=h-1
    F=fundamental(h,(p,p+1,1,S,0,p),N)
    # u=w+(1-w)y,\ w'=w/u. The Y basis has b=0,d=-1 so no leftover (1-w)^n.
    G=cut_sys(inner48(P+1,2*P-1,2*h+S-1,N),6)
    δ=C('1e-19' if N<205 else '1e-23')
    T=w_integral(h+δ*δ,G,S,S-1,N)
    n=T.A.nrows()
    ab=B(h,h)
    U=plus(T,F)
    j=n+6
    V=plus(U,Sys(Mat([[-P-δ]]),Mat([[1-d]]),Mat([[0]])))
    V.A[j,0]=P/ab; V.B[j,1]=-P/ab
    V.A[j,n+3]=-P; V.B[j,n+3]=P
    I=(T.left(P+δ,d,N)[0,0]+T.left(P+δ+1,d-1,N)[1,0])/ab-F.left(P+δ,d-1,N)[3,0]
    V.v[j,0]=I*P*half**(1-d-P-δ)
    return V

def gproject(h,T,N,tag,meta,debug=False):
    p0,pm,S,d1,b1,off,j0=meta
    eta=2*h+1
    wt=scale12(h,meta)/B(h,h)
    def nu(q):return 1+2*q[0]-q[1]+(q[4]if len(q)==5 else 0)
    v=min(nu(q)for q in T)
    p0=min(min(q[0]for q in T),(v-2)//2)
    s=min(q[2]+q[3]for q in T)
    size=7 if max(map(len,T))==5 else 6
    base=cut_sys(inner48(eta+p0,4*h+v,2*h+s,N),size)
    red=reduce48(eta+p0,4*h+v,2*h+s)
    @cache
    def row(k):
        p,n,a,b=k[:4]
        return red(n,p-p0,k[4]if len(k)==5 else 0,a+b-s,nu(k)-v)
    xmin=min(row(q).x for q in T)
    jmin=min(row(q).j for q in T)
    base=Sys(base.A+eye(size)*(-xmin-jmin),base.B+eye(size)*jmin,base.v*C(2)**jmin)
    @cache
    def columns(q):
        r=row(q)
        c=monomial(r.x-xmin,r.j-jmin)*((-1)**xmin*mult(eta,q[0]))
        return [z*c for z in r.row[:size]]
    degree={q:max(z.degree() for z in columns(q))for q in T}
    amin=min(q[2]-d for q,d in degree.items())
    smax=max(q[2]+q[3]for q in T)
    shift=max(q[1]+d for q,d in degree.items())
    hreg=h+C('1e-28'if N<190 else'1e-34')
    G=w_integral(hreg,base,amin,smax,N)
    if debug:print('G',p0,v,s,amin,smax,shift,flush=True)
    # Combine terms before the common x^m L^(shift-n-m) is applied.
    E=defaultdict(lambda:AP([]))
    for q,t in T.items():
        p,n,a,b=q[:4]
        for g,vals in t.items():
            z=AP([vals[i0](h)if i0 in vals else C(0)for i0 in range(max(vals)+1)])
            for j,u in enumerate(columns(q)):
                for m,r in enumerate(u.coeffs()):
                    if not r.is_zero():
                        E[a-m,b,g,j,m,n]+=z*r
    D=defaultdict(lambda:AP([]))
    for (a,b,g,j,m,n),z in E.items():
        i,c,al,s0=tag[g]
        D[a,b,al,s0,(i,c),j]+=z*monomial(shift-n-m,m)*(-1)**m
    out=fast_shift(hreg,G,D,amin,smax)
    W=defaultdict(dict)
    for (al,s0,key,j),p in out.items():
        for n,r in enumerate(p.coeffs()):
            if not r.is_zero():W[n+j0-shift,0,al,s0,0][key,j]=wt*r
    return G,W,off

def pieces(h,tab,N,debug=False,project_g=gproject):
    tag,meta,spec,pref,q,G,Z,Y,F,R=tab
    p0,p,S,d1,b1,off,j0=meta
    eta=2*h+1
    wt=scale12(h,meta)
    def items(t):
        for q,row in t.items():
            for g,vals in row.items():
                yield q,g,AP([vals[i](h)if i in vals else C(0)for i in range(max(vals)+1)])
    def as_row(rows,idx,ex):
        W=defaultdict(dict)
        for k,v in rows.items():
            i,c,a,s=tag[k]
            for t,u in enumerate(v.coeffs()):
                if not u.is_zero():W[j0+t+ex,0,a,s,0][(i,c),idx]=wt*u
        return W
    if Z:
        C0=defaultdict(lambda:AP([]))
        for (p1,a,b,d,m),k,u in items(Z):
            f=mult(eta,p1)*mult(h,a)*mult(h,b)/mult(2*h,a+b)/(h+d+m*(eta+p1))
            C0[k]+=u*f
        yield Sys(Mat([[0]]),Mat([[0]]),Mat([[1]])),as_row(C0,0,0),off
    if Y:
        M=base12(h,p,S,N)
        rows={k:u*mult(eta,p)for q1,k,u in items(Y)}
        yield M,as_row(rows,M.A.nrows()-1,-1),off
    yield project_g(h,G,N,tag,meta,debug)
    yield from results9(h,(tag,None,meta,spec,pref,q,{},F,R),N,(scale12,None))

def transfer12(h,T,N,angles=('0.5',),shift=None,debug=False,project_g=gproject):
    ctx.prec=(800 if N<205 else 960) if project_g is not gproject else (630 if N<205 else 760)
    h=h.mid()
    st=time.monotonic()
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for base,G,offset in pieces(h,T,N,debug,project_g):
        if debug:print('block',base.A.nrows(),len(G),offset,time.monotonic()-st,flush=True)
        vals=outer_fast(base,G,offset,h,N,angles,shift or '1e-24',reg='1e-16' if N<205 else '1e-21')
        for k,r in vals.items():
            for j,v in r.items():out[k][j]+=v
        if debug:print('end',[(k,row[angles[0]].str(8))for k,row in vals.items()],time.monotonic()-st,flush=True)
    return out

if __name__=='__main__':
    import sys
    ids=tuple(int(c)for c in sys.argv[1:]if c.isdigit())or(585,)
    T=data_extra(ids)
    if 'run' in sys.argv:
        run(T,compile12,transfer12,'_'.join(map(str,ids)),configs=((8,'.0028',185),(12,'.0019',226)),
            checks=((185,'1e-11'),(226,'1e-16')),prefix='v20rb14')
        raise SystemExit
    st=time.monotonic()
    tab=compile12(T)
    h0=C('1.043')
    ref=evaluate(collect(T),h0-1,140)
    for n,s in [(181,'1e-11')]:
        W=transfer12(h0,tab,n,('0.5','M1'),s,True)
        for k,v in W.items():print(k,v['0.5'].str(16),(v['M1']/ref[k][1]-1).str(9))
        print(time.monotonic()-st,flush=True)

