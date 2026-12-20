"""One triple mass and the spectator edge, id 439. The inner 3F2 is shared with id 68."""
from v20rb9 import *
from v20rv_fuchs import blocks,stack,eye

@lru_cache(None)
def extra(A,D):
    # Only the variables of Y03 and Y12 are differentiated.
    n=-A[1];r=-D[0]
    assert min(n,r)>=0
    K=(V-X)*d+(U-X)*y+d*y*(1-X*J)+a*y*(1-X*J+X*J*Rw)+d*z*(1-X*J+X*J*Tw)
    ans=[]
    for t in range(max(n,r),n+r+1):
        f=Q(factorial(n)*factorial(r)*(-1)**(t+n+r),factorial(t))
        for m,v in (K**t).terms():
            if (m[1],m[2])!=(n,r):continue
            i,j,b,c,l,h,w,W=map(int,(m[0],m[3],*m[4:10]))
            u=mult(A[0],i)*mult(D[1],j)
            if u:ans.append((t,A[0]+i,D[1]+j,b,c,l,h,w,W,u*f*v))
    return ans

@lru_cache(None)
def full(k):
    p,g,A,D,w,W,r,s,l,e,f=k
    assert (r,s)==(1,0)
    out=defaultdict(Q)
    for t,i,j,b,c,G,z,d,v,m in extra(A,D):
        P=p+t
        H=g+G
        K=P-i+H-l-e-b
        wt=(P,H,i,j,l,w-d,W-v)
        if min(i,j,l)<=0:
            for n in range(1-min(i,j,l)):
                a=mult(i,n)*mult(j,n)*mult(l,n)
                if a:out[wt,n,z+n,j-P,K+n,-j-n,()]+=m*a*Q((-1)**n,factorial(n))
        else:
            assert l==1
            out[wt,0,z,j-P,K,-j,(min(i,j),max(i,j),P,H)]+=m
    return [(t,c)for t,c in out.items()if c]

def compile439(T):
    tmp=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,v,d in rows:
            for kernel,(f,u,al,s,inv,hp),w in trace_blocks(e,m):
                tmp[kernel,f,u,al,s,inv,hp][idx,colors[c],n]+=Q(v,d)*w
    tab=defaultdict(lambda:defaultdict(Q))
    for (k,f,u,al,s,inv,hp),qq in tmp.items():
        for (wt,n,x,j,K,L,basis),v in full(k):
            assert x+f>=0
            row=tab[wt,n,hp,x+f,j,K,L,u,al,s,inv,basis]
            for key,a in qq.items():
                if a:row[key]+=a*v
    return {k:{q:c for q,c in w.items()if c}for k,w in tab.items()if any(w.values())}

def reduce439(h,G):
    # Shift every non-terminating 3F2 to a common pair of lower parameters.
    P=2*h+5
    Qh=h+5
    K=(P-1)*(Qh-1)
    @lru_cache(None)
    def reduce_one(Y):
        if not Y:return {(0,2):C(1)}
        a,b,p,g=Y
        state={(0,0):C(1)}
        shifts=(list(range(1,a))+list(range(1,b))+
                [2*h+1+j for j in range(p,4)]+[h+j for j in range(g,5)])
        for r in shifts:
            new=defaultdict(lambda:C(0))
            for (j,k),v in state.items():
                u=v/r
                new[j,k]+=v-j*u
                new[j+1,k]+=j*u
                if k==0:new[j,1]+=u
                if k==1:
                    new[j,0]-=u
                    new[j+1,0]+=(1-K)*u
                    new[j,1]-=2*u
                    new[j+1,1]+=(4-P-Qh)*u
                    new[j+1,2]+=K*u
            state=new
        return state
    result=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (t,u,al,s0,inv,Y),W in G.items():
        for (j,g),v in reduce_one(Y).items():
            for i,w in W.items():
                result[t+j,u,al,s0,inv][i,g]+=v*w
    return result

def raw439(h,table):
    eta=2*h+1
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    @lru_cache(None)
    def weight(wt,n):
        p,g,i,j,l,w,W=wt
        return (mult(eta,p)*mult(h+g,-l)*mult(eta+p,-i)*mult(eta+p,-j)
                *mult(h,w)*mult(h,W)/mult(2*h,w+W)/mult(eta+p,n)/mult(h+g,n))
    for (wt,n,hp,x,j,K,L,u,al,s,inv,basis),D in table.items():
        t=weight(wt,n)*h**hp
        for (idx,c,m),a in D.items():
            G[L,(x,j,K),u,(al,s),inv,basis][idx,c]+=t*(h-1)**m*a
    return reduce439(h,G)

def basis439(h,N):
    P=2*h+5;q=h+5;K=(P-1)*(q-1)
    f=(-half).hypgeom([1,1,1],[P,q])
    df=-half*(-half).hypgeom([2,2,2],[P+1,q+1])/(P*q)
    base=Sys(Mat([[0,1,0],[-K,2-P-q,K],[0,0,0]]),
             Mat([[0,-1,0],[1,2,0],[0,0,0]]),Mat([[f],[df],[1]]))
    base.v=base.step(C(1)/3,C(1)/6,base.v,2*N)
    return base

def project439(h,table,N):
    G=raw439(h,table)
    lowest=min(k[0]for k in G)
    M=max(t[1][2]+t[0]-lowest for t in G)
    f=basis439(h,N).wt(0,lowest)
    a=3*h+M
    I=eye(3)
    # The vector is (Y, int t^(a-1)Y(xt)). No second companion for b=1 is needed.
    w=f.euler(a,1,N).v
    base=Sys(blocks(f.A,0*I,I,-a*I),blocks(f.B,0*I,0*I,0*I),
             stack(f.v,Mat(w.tolist()[:3])))
    compact_rows=defaultdict(lambda:defaultdict(lambda:C(0)))
    # First collapse monomials of x,xt before applying the moment IBPs.
    for (t,(x,j,k),u,(al,s),inv),D in G.items():
        r=t-lowest
        for n in range(r+1):
            for b in range(inv+1):
                w=comb(r,n)*comb(inv,b)*(-1)**(n+b)
                row=compact_rows[k+n,j,x+u+n,al+b-u,s]
                for key,v in D.items():row[key]+=v*w
    cols=sorted({i for d in G.values()for i,g in d})
    rowidx={v:i for i,v in enumerate(cols)}
    def zero():return Mat(len(cols),3)
    stages=defaultdict(lambda:defaultdict(zero))
    for (k,j,x,al,s),D in compact_rows.items():
        Y=zero()
        for (i,g),v in D.items():Y[rowidx[i],g]=v
        for r in range(x+1):
            stages[k][j+r,al,s]+=Y*(comb(x,r)*(-1)**r)
    output=defaultdict(zero)
    for k in range(min(stages),M):
        a=3*h+k
        D=(a*I+f.A).inv()
        H=D*(a*I+f.A+f.B+I)
        target=stages[k+1]
        for (j,al,s),Y in stages.pop(k).items():
            output[j+1,al,s]+=Y*D
            Z=Y*H
            target[j,al,s]+=Z
            target[j+1,al,s]-=Z
    out=defaultdict(dict)
    for i,W in enumerate((output,stages[M])):
        for (j,al,s),Y in W.items():
            d=out[j,0,al,s,0]
            for c,v in enumerate(Y.tolist()):
                for g,a in enumerate(v):
                    if a:d[cols[c],3*i+g]=a
    return base,dict(out)

def transfer439(h,table,N,angles=('0.5',),shift=None):
    from v20rb9_fast import outer_fast
    ctx.prec=max(ctx.prec,390)
    F,G=project439(h,table,N)
    return outer_fast(F,G,0,h,N,angles,shift)

if __name__=='__main__':
    import sys,json
    t=monotonic()
    ctx.prec=225
    T=data((439,))
    table=compile439(T)
    print('table',len(table),max(k[-1][2] for k in table if k[-1]),max(k[-1][3]for k in table if k[-1]),monotonic()-t,flush=True)
    h=C('6.375');x=C('.0032');q=C('.4');al=C('.008');s=C('.32')
    base,G=project439(h,table,110)
    print('G',len(G),min(j[0]for j in G),max(j[0]for j in G),monotonic()-t,flush=True)
    Y=base.values(['.0032'],140,True)['.0032']
    result=defaultdict(lambda:C(0))
    for (k,u,r,n,l),D in G.items():
        w=(1-x)**(k-2*h-1)*q**u*al**r*(1-s)**n*(1-al)**l*B(h,h)
        for (key,i),v in D.items():result[key]+=v*w*Y[i,0]
    ref=json.loads((root/'results/v20master_trace.json').read_text(encoding='utf8'))
    for row in ref['rows']:
        for col,v in row['inner'].items():
            if (row['id'],col)in result:
                y0=result[row['id'],col]
                print(row['id'],col,v,y0.str(14),float((y0/v-1).real))
    print(monotonic()-t,flush=True)
