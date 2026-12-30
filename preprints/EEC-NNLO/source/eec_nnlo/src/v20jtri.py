"""K3q;4 FAf, I=13,15^k and D03 D13. Roots in order v, r, y."""
from v20jbeam import (s,prod,defaultdict,Counter,clean,one,b,h,Q,zero,rat,cases,angles,term,V,shift,Mat,
                      horizontal,gamma_ratio,reduce_both,lru_cache,expgen,kernel,periods,mult,results)
from v20jetF13 import wfactor
from v20kq import delta
import v20jbeam as beam
from itertools import product
import json
N=6
def data():
    rows={k:v for k,v in cases(4).items() if k[0] in ((13,15),(13,15,15))and k[1]==(1,3)}
    assert sorted((v[0][-1],len(v)) for v in rows.values())==[(114,17),(124,17),(126,35)]
    return rows
def record(source=None):
    tab=defaultdict(zero)
    for (I,p,J),rows in (source or data()).items():
        n=len(I)
        for j,(x,y,e,r),D,z,idx in rows:
            edges=[i for i,l in enumerate((D[0],D[2],D[4])) for _ in range(l)]
            assert len(edges)<=1 and min(D[1],D[3])>=-1
            outer=[V(edges[0]),term(1,5)] if edges else [term()]
            for l,tensor in enumerate(outer):
                c=b**j*z/h
                if n==2 and l==1:c=-b**(j-1)*z
                elif n==3:c*=h if l else 1-b
                tag=(idx,3+y-n,2+n+len(J)-e,e-l,-J.count(13),-J.count(5))
                for (u,v,m,d,f,w),z0 in tensor.items():
                    tab[tag,x+2+u,y+2+v,r+1+m,0,0,0,d+D[1],f+D[3],n-1-w]+=c*z0
    return clean(tab)
def vtable(tab):
    out=defaultdict(zero)
    for ((idx,m,a,e,i,j),l,ex),coef in angles(tab).items():
        for (q,t,n),c in wfactor(m).items():
            x,y,r,f,g,h0=ex
            z=coef*c*(-1)**((e+n+i+j)%2)
            out[idx,l,q,(a+t,e,n+i,j),(x,y+t+n+i,r,f+j,g,h0)]+=z
    return clean(out)
def letter(i,j):
    if i>j:
        sign,ex=letter(j,i)
        return -sign,ex
    x,y,r,f,g,q=[tuple(int(i==j) for j in range(6))for i in range(6)]
    def neg(v):return tuple(-i for i in v)
    return {(0,1):(-1,(0,)*6),(0,2):(-1,neg(y)),(0,3):(-1,neg(f)),
        (1,2):(-1,shift(g,neg(y))),(1,3):(-1,shift(x,neg(f))),
        (2,3):(1,shift(r,neg(shift(y,f))))}[i,j]
def push(R,H,diff):
    d=R[0].rows
    A=[s.diag(*([m]*4))for m in H]
    for i,j in product(range(4),repeat=2):
        if i==j:continue
        for k,n in enumerate(diff(i,j)[1]):
            if n:
                A[k][d*i:d*(i+1),d*i:d*(i+1)]+=R[j]*n
                A[k][d*i:d*(i+1),d*j:d*(j+1)]-=R[j]*n
    return A
def setup():
    U=s.Matrix([[0,0],[-1,-2]]);D=s.Matrix([[0,0],[1,-6]])
    V=(6*s.eye(2)+U,s.eye(2),D,s.zeros(2))
    H=[s.zeros(2)for i in range(6)]
    H[1]=U+D
    P=push(V,H,letter)
    L=[s.zeros(4)for _ in range(6)]
    def setrow(i,j,w):
        for m,z in zip(L,w):m[i,j]=z
    setrow(0,0,(4,4,1,0,0,-3))
    setrow(1,1,(2,3,0,0,3,0))
    setrow(2,2,(3,2,0,3,0,0))
    setrow(3,3,(3,3,2,0,0,0))
    setrow(1,0,(-1,1,1,0,0,0))
    setrow(2,0,(1,-1,1,0,0,0))
    setrow(3,1,(-1,0,0,0,1,0))
    setrow(3,2,(0,-1,0,1,0,0))
    W=[s.kronecker_product(s.eye(8),l)+s.kronecker_product(p,s.eye(4))for l,p in zip(L,P)]
    R=[W[i]for i in (2,0,5,3)]
    A=push(R,[W[1],W[4],s.zeros(32)],lambda i,j:delta(0,i,j))
    return V,P,R,A

@lru_cache(None)
def apart_v(t):
    m=[i for i,n in enumerate(t)if n<0]
    p=[i for i,n in enumerate(t)if n>0]
    if len(m)+len(p)<=1 and (not p or p[0]==0):
        i=m[0]if m else 0
        return {(i,t[i],(0,)*6):Q(1)}
    out=defaultdict(Q)
    def add(T,c=1,u=(0,)*6):
        for (i,n,z),v in apart_v(tuple(T)).items():
            out[i,n,shift(z,u)]+=v*c
    if len(m)>=2:
        i,j=m[:2];w=list(t)
        c,u=letter(i,j);w[j]+=1
        add(w,c,tuple(-k for k in u))
        w[i]+=1;w[j]-=1
        add(w,-c,tuple(-k for k in u))
    else:
        i=m[0]if m else 0;j=next(j for j in p if j!=i)
        c,u=letter(i,j)
        w=list(t);w[j]-=1;add(w,c,u)
        w[i]+=1;add(w)
    return {k:w for k,w in out.items()if w}
def reduce_v(tab,V):
    M=[Mat([[int(x)for x in r]for r in m.tolist()])for m in V]
    rank=M[0].nrows()
    @lru_cache(None)
    def rec(i,n,k):
        if n==-1:return {(i,k,(0,)*6):one}
        out=defaultdict(zero)
        W=M[i]if n<0 else sum(M,Mat(rank,rank));u=Q(-1,n+1)
        for j,B in enumerate(M):
            if i==j:continue
            L=[u*B]
            for _ in range(N):L.append(u*(W*L[-1]))
            for l in range(rank):
                t=[v[k,l]for v in L]
                if not any(t):continue
                z=rat([0]+t)
                p=[0]*4;p[i]=n+1;p[j]=-1
                for (v,d,g),c in apart_v(tuple(p)).items():
                    if (v,d)==(i,n):continue
                    for (a,f,e),r in rec(v,d,l).items():
                        out[a,f,shift(e,g)]+=c*z*r
        return clean(out)
    grouped=defaultdict(zero)
    for (idx,l,q,p,ex),coef in tab.items():
        for (i,n,g),c in apart_v(p).items():
            grouped[idx,l,q,i,n,shift(g,ex)]+=c*coef
    out=defaultdict(zero)
    for (idx,l,q,i,n,e),c in clean(grouped).items():
        for (j,r,g),v in rec(i,n,q).items():
            out[idx,4*(rank*j+r)+l,shift(g,e)]+=c*v
    return clean(out)
def build():
    V,P,R,A=setup()
    tab=record()
    vt=vtable(tab)
    x=reduce_v(vt,V)
    print(len(tab),len(vt),len(x),flush=True)
    mid=reduce_both(x,(R,A),first_only=True)
    print('mid',len(mid),flush=True)
    final=reduce_both(x,(R,A))
    print('final',len(final),flush=True)
    rows=[[i,j,l,[str(v[k])for k in range(7)]]for (i,j,l),v in sorted(final.items())]
    (results/'v20jtri_rows.json').write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf8')
    for idx in (114,124,126):
        for w in A[0].nullspace():
            p=sum((v*Q(str(w[l]))for (i,j,l),v in final.items() if j==0 and i==idx),zero())
            print('kernel',idx,str(p)[:62])
    return final

def contact(mid,A,cap=7):
    """Only derivative of the final reduction, contracted with ker(A0).
    Shift W -> y^(b*d) W. Every inverse and numerator matrix is differentiated.
    """
    from v20kq import apart
    d=A[0].rows
    Z=Mat(d,d);J=Mat([[int(i==j)for j in range(d)]for i in range(d)])
    M=[Mat([[int(x)for x in r]for r in m.tolist()])for m in A]
    K=s.Matrix.hstack(*A[0].nullspace())
    @lru_cache(None)
    def inverse(i,n):
        w=M[i]if n<0 else sum(M,Z)
        dw=J if n>=0 or i==0 else Z
        u=Q(-1,n+1)
        out=defaultdict(list)
        for j,B in enumerate(M):
            if j==i:continue
            p=[u*B];a=[u*J if j==0 else Z]
            for k in range(N):
                a.append(u*(w*a[-1]+dw*p[-1]))
                p.append(u*(w*p[-1]))
            for y in range(d):
                for z in range(d):
                    l=[v[y,z]for v in p];l1=[v[y,z]for v in a]
                    if any(l)or any(l1):out[y].append((j,z,rat([0]+l),rat([0]+l1)))
        return out
    @lru_cache(None)
    def reduce(i,n,k):
        if n==-1:
            return {a:(one*Q(str(K[k,a])),zero())for a in range(K.cols)if not i and K[k,a]}
        out=defaultdict(lambda:(zero(),zero()))
        for j,l,c,g in inverse(i,n)[k]:
            p=[0]*len(M);p[i]=n+1;p[j]-=1
            for (m,a,Y),w in apart(1,tuple(p)).items():
                if (m,a)==(i,n):continue
                for e,(z,q)in reduce(m,a,l).items():
                    t,u=out[e]
                    out[e]=t+w*c*z,u+w*(g*z+c*q)
        return out
    final=defaultdict(zero);test=defaultdict(zero)
    for (idx,k,U),v in mid.items():
        for (i,n,H),w in apart(1,U).items():
            W=v*w*(-1)**(U[1]%2)
            for e,(x,y)in reduce(i,n,k).items():
                test[idx,e]+=W*x;final[idx,e]+=W*y
    assert all(not any(val[j]for j in range(cap))for val in test.values())
    return [[i,j,[str(v[k])for k in range(cap)]]for (i,j),v in sorted(final.items())if any(v[k]for k in range(cap))]
def save_contact():
    V,P,R,A=setup()
    x=reduce_v(vtable(record()),V)
    rows=contact(reduce_both(x,(R,A),first_only=True),A)
    print(rows,flush=True)
    (results/'v20jtri_delta.json').write_text(json.dumps(rows,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':
    build()
    save_contact()

