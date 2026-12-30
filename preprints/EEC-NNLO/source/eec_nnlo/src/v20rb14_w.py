"""Two-term Euler moment transport for the w' averages of 7+12."""
from v20rb14_s12run import *

def moments(h,base,N,amin,bmin,rows):
    A,B=base.A,base.B
    n=A.nrows()
    I=eye(n)
    a=h+amin;b=h+bmin
    G=w_integral(h,base,amin,amin+bmin,N)
    # U_k=L^k int w^(a+k-1)(1-w)^(b-1) F(-w L/x) dw.
    # U_0, N_0 are G. Work back from the largest k needed by any trace.
    def mul(X,M):
        out=defaultdict(lambda:AP([]))
        for (g,i),p in X.items():
            for j,y in enumerate(M[i]):
                if not y.is_zero():out[g,j]+=p*y
        return out
    for k in range(max(rows)-2,-1,-1):
        T=rows.pop(k+2,{})
        if not T:continue
        z=a+k
        H=(A+B+I*(z+1+b)).inv()
        U=(H*(A+I*z)).tolist()
        V=(H*(A+I*(z+b))).tolist()
        P=mul(T,U)
        Q=mul(T,V)
        for key,v in P.items():rows[k][key]+=v*monomial(1,1)
        # L(A+B+I*(z+1))-x(A+I*(z+b))
        for key,v in T.items():rows[k+1][key]+=v*monomial(1,0)
        for key,v in Q.items():rows[k+1][key]-=v*monomial(0,1)
        for key,v in mul(T,(H*b).tolist()).items():rows[k+1][key]-=v*monomial(1,0)
    H=(A+B+I*(a+b)).inv()
    R=rows[0]
    for key,v in mul(rows[1],(H*(A+I*a)).tolist()).items():R[key]+=v*monomial(1,0)
    for (g,i),v in mul(rows[1],(H*B).tolist()).items():R[g,i+n]+=v
    return G,R

def project(h,T,N,tag,meta,debug=False):
    st=time.monotonic()
    _,_,_,_,_,off,j0=meta
    eta=2*h+1
    wt=scale12(h,meta)/B(h,h)
    def nu(q):return 1+2*q[0]-q[1]+(q[4]if len(q)>=5 else 0)
    def S(q):return q[5]if len(q)==6 else q[2]+q[3]
    v=min(nu(q)for q in T)
    p0=min(min(q[0]for q in T),(v-2)//2)
    s=min(map(S,T))
    size=7 if max(map(len,T))>=5 else 6
    base=cut_sys(inner48(eta+p0,4*h+v,2*h+s,N),size)
    red=reduce48(eta+p0,4*h+v,2*h+s)
    @cache
    def row(k):
        p,n,a,b=k[:4]
        return red(n,p-p0,k[4]if len(k)>=5 else 0,S(k)-s,nu(k)-v)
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
    bmin=min(q[3]for q in T)
    shift=max(q[1]+q[2]-amin+q[3]-bmin for q in T)
    if debug:print('w',p0,v,s,amin,bmin,shift,flush=True)
    rows=defaultdict(lambda:defaultdict(lambda:AP([])))
    # Delay the common x^-k until after contraction. Each source then has one
    # external polynomial for all its inner powers and a small scalar matrix.
    nmax=max(q[1]for q in T)
    shift=max(shift,max(q[2]-amin+q[3]-bmin for q in T)+nmax)
    maps=defaultdict(lambda:defaultdict(lambda:AP([])))
    for q,t in T.items():
        p,n,a,b=q[:4]
        cols=columns(q)
        z={g:AP([C(0)]*(nmax-n)+[vs[i](h).mid()if i in vs else C(0)for i in range(max(vs)+1)])for g,vs in t.items()}
        for j in range(0,b-bmin+1):
            deg=a-amin+j
            D=comb(b-bmin,j)*(-1)**j
            for i,u in enumerate(cols):
                for m,r in enumerate(u.coeffs()):
                    if r.is_zero():continue
                    R=maps[deg,m]
                    r=r.mid()*(D*(-1)**m)
                    for g,w in z.items():R[g,i]+=w*r
    for (deg,m),row0 in maps.items():
        wt0=monomial(shift-nmax-deg,m)
        for key,w in row0.items():rows[deg-m][key]+=w*wt0
    if debug:print('column',time.monotonic()-st,flush=True)
    hreg=h+C('1e-28' if N<190 else '1e-34')
    G,out=moments(hreg,base,N,amin,bmin,rows)
    W=defaultdict(dict)
    for (g,j),p in out.items():
        i,c,al,s0=tag[g]
        for n,r in enumerate(p.coeffs()):
            if not r.is_zero():W[n+j0-shift,0,al,s0,0][(i,c),j]=(wt*r).mid()
    if debug:print('w integral',time.monotonic()-st,flush=True)
    return G,W,off

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(585,)
    T=data_extra(ids)
    tag,meta,spec,pref,q,G,Z,Y,F,R=compile12(T,False)
    ctx.prec=640
    h0=C('1.043')
    for fn in [project,gproject]:
        st=time.monotonic()
        M,D,off=fn(h0,G,182,tag,meta,True)
        print('compile',time.monotonic()-st,flush=True)
        vals=outer_fast(M,D,off,h0,182,('0.5','M1'),'1e-11','1e-16')
        for k,v in vals.items():print(k,v['0.5'].str(16),v['M1'].str(16),flush=True)

