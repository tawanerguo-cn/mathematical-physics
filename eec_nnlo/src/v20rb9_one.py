"""Single detector edge in addition to the two masses. Reduce (V-x)^(-d) by a u derivative."""
from v20rb9 import *

@lru_cache(None)
def shell1(A,D):
    K=(V-X)*d+(U-X)*(y+z)+(a+d)*(y+z)*(1-X*J)+X*J*(a*y*Rw+d*z*Tw)
    n=tuple(-i for i in A[1:]+D)
    top=sum(n)
    assert min(n)>=0 and A[0]>0
    terms=[]
    for t in range((top+1)//2,top+1):
        f=Q(prod(factorial(j)for j in n)*(-1)**(t+top),factorial(t))
        for m,c in (K**t).terms():
            if tuple(m[1:4])!=n:continue
            b,i,j,g,k,r,s=map(int,(m[0],*m[4:10]))
            terms.append((t,i,j,g,k,r,s,A[0]+b,c*f*mult(A[0],b)))
    return terms

@lru_cache(None)
def lift1(kernel):
    p,o,A,D,aa,dd,r,s,l,e,f=kernel
    if A[0]<=0:return [((wt,m,P,z,0),v)for (wt,m,P,z),v in lift(kernel)]
    assert r==s==1
    out=defaultdict(Q)
    for t,i,j,g,k,x,y,b,c in shell1(A,D):
        # Lift d=V-X, U=S+1-X-d.
        wt=(p+t-b,o+g,-l,aa-x,dd-y)
        for n,v in ((S0+1-X-d)**(i+e)*(d+X)**(j+f)).terms():
            q,m,h0=map(int,(n[1],n[7],n[10]))
            P=p+t-b
            g0=o+g-l-h0
            if q<b:
                out[wt,P-1+g0,P,k+m,b-q]+=c*v
            else:
                for j0 in range(q-b+1):
                    for L,w in symmetrize(0,j0).terms():
                        z0,s0,u0=map(int,(L[7],L[10],L[11]))
                        z1=q-b-j0
                        out[wt,P-u0-1+g0-s0,P-u0,k+m+z0+z1,0]+=c*v*w*comb(q-b,j0)*(-1)**z1
    return [(k,v)for k,v in out.items()if v]

def compile1(T):
    tmp=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,v,d in rows:
            for kernel,(f,u,al,s,inv,hp),w in trace_blocks(e,m):
                tmp[kernel,f,u,al,s,inv,hp][idx,colors[c],n]+=Q(v,d)*w
    tab=defaultdict(lambda:defaultdict(Q))
    for (k,f,u,al,s,inv,hp),qq in tmp.items():
        for (wt,m,P,z,b),v in lift1(k):
            assert z+f>=0
            row=tab[wt,m,P,z+f,u,al,s,inv,hp,b]
            for key,a in qq.items():
                if a:row[key]+=a*v
    return {k:{q:c for q,c in w.items()if c}for k,w in tab.items()if any(w.values())}

def simplify1(tab,h):
    M=max(t[1]for t in tab)
    p0=max(t[2]+t[-1]for t in tab)
    h0=max(t[1]+t[-1]for t in tab)
    d=shifts(h,M,p0)
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    eta=2*h+1
    @lru_cache(None)
    def weight(wt):
        p,o,k,x,y=wt
        return mult(eta,p)*mult(h+o,k)*mult(h,x)*mult(h,y)/mult(2*h,x+y)
    for (wt,m,P,z,u,al,s,inv,hp,b),D in tab.items():
        t=weight(wt)*h**hp
        for (idx,c,j),a in D.items():
            G[m,P,z,u,al,s,inv,b][idx,c]+=t*(h-1)**j*a
    @lru_cache(None)
    def H(b,k):
        if b==1:
            if k==h0:return {(0,3):C(1)}
            return add((scalar(1),1/(3*h+k),0),(H(1,k+1),1,0),(H(1,k+1),-1,1))
        return add((scalar(1),Q(1,b-1),1-b),(H(b-1,k),-(3*h+k+1-b)/(b-1),0))
    @lru_cache(None)
    def solve(m,p,b):
        if b==0:return add((d(m,p)[0],1,-p))
        t=h+m-p
        return add((H(b,m+b),1/t,-p),(solve(m,p+1,b-1),-(eta+p)/t,0))
    W=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (m,P,z,u,al,s,inv,b),Q0 in G.items():
        for (l,k),a in solve(m,P,b).items():
            for y in range(z+1):
                t=a*comb(z,y)*(-1)**y
                for key,w in Q0.items():W[l+y,u,al,s,inv][key,k]+=w*t
    return M,p0,h0,W

def project(h,table,N):
    M,p0,h0,W=simplify1(table,h)
    sys=initial(h,M,p0,N)
    c=3*h+h0
    T=half.hypgeom_2f1(1,c,c+1)/c
    a=Mat(4,4);b=Mat(4,4)
    for i in range(3):
        for j in range(3):
            a[i,j]=sys.A[i,j];b[i,j]=sys.B[i,j]
    a[3,2]=1;a[3,3]=-c;b[3,2]=-1
    return Sys(a,b,Mat(sys.v.tolist()+[[T]])),W

def transfer1(h,table,N,angles=('0.5',),shift=None):
    base,W=project(h,table,N)
    return outer(base,compact(W),0,h,N,angles,shift)

if __name__=='__main__':
    import json
    t=monotonic()
    ctx.prec=232
    table=compile1(data((504,539)))
    print(len(table),min(q[1]for q in table),max(q[1]for q in table),max(q[2]for q in table),monotonic()-t,flush=True)
    h=C('6.375');x=C('.0032');q=C('.4');al=C('.008');s=C('.32')
    f,G=project(h,table,120)
    print('G',len(G),min(j[0]for j in G),max(j[0]for j in G),monotonic()-t,flush=True)
    Y=f.values(['.0032'],130,True)['.0032']
    V=defaultdict(lambda:C(0))
    for (k,u,r,n,l),weight in G.items():
        w=(1-x)**(k-2*h-1)*q**u*al**r*(1-s)**n*(1-al)**l*B(h,h)
        for (key,i),v in weight.items():V[key]+=v*w*Y[i,0]
    ref=json.loads((root/'results/v20master_trace.json').read_text(encoding='utf8'))
    for row in ref['rows']:
        for col,v in row['inner'].items():
            if (row['id'],col)in V:
                y=V[row['id'],col]
                print(row['id'],col,v,y.str(14),float((y/v-1).real))
    print(monotonic()-t,flush=True)
