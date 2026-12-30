"""Sparse dlog elimination with the derivative of the y=0 regularization."""
from v20jtri import *
from v20kq import apart
from v20jbeam3 import smrow,matmul,accumulate

def project(T,M,mode):
    groups=defaultdict(lambda:defaultdict(zero))
    for (idx,k,t),v in T.items():
        if mode:
            ex=t;tail=(0,0,0);v=v*(-1)**(t[1]%2)
        else:
            x,y,r,f,g,q=t
            ex=(r,x,q,f);tail=(y,g,0);v=v*(-1)**((x+q)%2)
        for (i,n,H),w in apart(mode,ex).items():
            groups[idx,i,n,shift(tail,H)][k]+=w*v
    print('apart',mode,len(groups),flush=True)
    A=[smrow(m)for m in M]
    S=smrow(sum(M,s.zeros(M[0].rows)))
    levels=defaultdict(set)
    if mode:deriv=defaultdict(lambda:defaultdict(zero))
    for key in groups:levels[abs(key[2]+1)].add(key)
    for degree in range(max(levels),0,-1):
        for key in levels[degree]:
            idx,i,n,t=key
            v=clean(groups.pop(key,{}));dv=clean(deriv.pop(key,{}))if mode else {}
            if not v and not dv:continue
            inv=defaultdict(zero);dinv=defaultdict(zero)
            op=A[i]if n<0 else S
            for _ in range(8):
                c=-b/(n+1)
                v={k:a*c for k,a in v.items()if any(a[j]for j in range(7))}
                accumulate(inv,v)
                if mode:
                    dv={k:a*c for k,a in dv.items()if any(a[j]for j in range(7))}
                    accumulate(dinv,dv)
                    dv=defaultdict(zero,matmul(op,dv))
                    if not i or n>=0:accumulate(dv,v)
                v=matmul(op,v)
                if not v and not dv:break
            for j,H in enumerate(A):
                if i==j:continue
                p=[0]*len(A);p[i]=n+1;p[j]-=1
                V=matmul(H,inv)
                if mode:
                    U=defaultdict(zero,matmul(H,dinv))
                    if not j:accumulate(U,inv)
                for (m,a,E),w in apart(mode,tuple(p)).items():
                    if (m,a)==(i,n):continue
                    assert abs(a+1)<degree
                    new=idx,m,a,shift(t,E)
                    levels[abs(a+1)].add(new)
                    accumulate(groups[new],V,w)
                    if mode:accumulate(deriv[new],U,w)
    if not mode:
        return {(idx,M[0].rows*i+k,H):v for (idx,i,n,H),r in groups.items()for k,v in clean(r).items()}
    K=s.Matrix.hstack(*M[0].nullspace())
    out={}
    for (idx,i,n,H),r in groups.items():
        assert not any(H)and n==-1
        for k,v in clean(r).items():out[idx,i,k]=v
        if i:continue
        for j in range(K.cols):
            t=sum((v*Q(str(K[k,j]))for k,v in r.items()if K[k,j]),zero())
            assert not any(t[k]for k in range(8)),(idx,j,t)
            q=sum((v*Q(str(K[k,j]))for k,v in deriv[idx,i,n,H].items()if K[k,j]),zero())
            if any(q[k]for k in range(8)):out[idx,3,j]=q
    return out
def compact_first(T,R):return project(T,R,0)
def compact_last(T,A):return project(T,A,1)
