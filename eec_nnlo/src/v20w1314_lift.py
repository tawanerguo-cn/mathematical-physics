"""Rational lifts to the two coincident arrangements at t=1 and t=-1."""
from v20w1314_probe import *
from scipy.sparse import eye,kron,vstack,hstack
from flint import fmpq as Q

def sub(i):
    IX=eye(7,dtype=np.int64,format='csr')
    IH=eye(6,dtype=np.int64,format='csr')
    IZ=eye(21,dtype=np.int64,format='csr')
    QX=kron(IX[3]-IX[4],IZ)
    QH=kron(IH[3]-IH[4],eye(147,dtype=np.int64))
    A=H0.copy()
    A[0]=-sum(A)
    initial=[kron(IH,QX),QH,kron(eye(42,dtype=np.int64),IZ[18:])] if i==1 else [
        kron(IH,kron(vstack((IX[0]-IX[5],IX[2]-IX[6])),IZ)),
        kron(vstack((IH[1],IH[2]-IH[0],IH[5]-IH[0])),eye(147,dtype=np.int64))]
    return vstack([*initial,kron(IH,hstack([csr_matrix(z)for z in X0])),hstack(A),M[i]],format='csr')
def solve(A,B):
    # Sparse integer echelon elimination. The unknown columns are the
    # first 882. The remaining columns hold independent right hand sides.
    cols=A.shape[1]
    assert B.shape[0]==A.shape[0]
    echelon={}
    def equation(i):
        a,b=A.indptr[i:i+2]
        row={int(k):int(v)for k,v in zip(A.indices[a:b],A.data[a:b])if v}
        row.update({cols+k:int(v)for k,v in enumerate(B[i])if v})
        return row
    for i in sorted(range(A.shape[0]),key=lambda r:A.indptr[r+1]-A.indptr[r]):
        row=equation(i)
        while row:
            j=min(row)
            assert j<cols,(i,row)
            if j not in echelon:
                echelon[j]=row
                break
            other=echelon[j]
            x,y=row[j],other[j]
            g=math.gcd(x,y)
            r={k:(y//g)*v for k,v in row.items()}
            for k,v in other.items():r[k]=r.get(k,0)-(x//g)*v
            r={k:v for k,v in r.items()if v}
            if r:
                g=math.gcd(*r.values())
                if g>1:r={k:v//g for k,v in r.items()}
            row=r
    D=[];Z=np.zeros((cols,B.shape[1]),dtype=object)
    for m in range(B.shape[1]):
        z=[Q(0)for _ in range(cols)]
        for j,row in sorted(echelon.items(),reverse=True):
            z[j]=(Q(row.get(cols+m,0))-sum((z[k]*v for k,v in row.items()if j<k<cols),Q(0)))/row[j]
        d=math.lcm(*(int(v.q)for v in z))
        D.append(d)
        Z[:,m]=[int(v*d)for v in z]
    assert not (mv(A,Z)-B*np.array(D,dtype=object)).any()
    return len(echelon),D,Z

def lift(data):
    labels,den,out=data
    J,X,Z,N,A=out[:5]
    result={}
    for k in range(1,6):
        ids=[j for j,(n,m)in enumerate(labels)if k==n]
        V=np.hstack([t[:,ids]for t in (J,X,Z,N,A)])
        h=len(ids)
        p=mv(Pi,V)
        ncol=N[:,ids]
        for l in range(6):
            if k<3:assert not mv(Pi,ncol).any()
            ncol=mv(M[0],ncol)
        assert not ncol.any()
        if k<3:
            assert not p.any()
            result[k]={'projection_zero':True}
            continue
        rows=[];qr=[]
        for d,w,B0 in reach(k,True):
            assert (S[d]@Pi-S[d]*denM).nnz==0
            assert (B0@Pi-B0*denM).nnz==0
            rows.append(B0)
            if w and w[-1] in (3,4):qr.append(B0)
        W=vstack(rows,format='csr')
        W.sum_duplicates(); W.eliminate_zeros()
        if qr:assert not mv(vstack(qr,format='csr'),V).any()
        ncol=N[:,ids]
        for l in range(6):
            assert not mv(W,ncol).any()
            ncol=mv(M[0],ncol)
        J0,X0_,Z0,N0,A0=np.split(mv(W,V),5,axis=1)
        assert not J0.any() and not N0.any()
        info={'rows':W.shape[0],'quadratic':sum(t.shape[0]for t in qr)}
        for i,rhs in enumerate((X0_,Z0),1):
            K=sub(i)
            C=vstack((K,W),format='csr')
            C.sum_duplicates(); C.eliminate_zeros()
            D=np.vstack((np.zeros((K.shape[0],h),dtype=object),rhs))
            rank,scales,L=solve(C,D)
            print('weight',k,'endpoint',i,'rows',C.shape[0],'rank',rank,flush=True)
            info[i]={'rank':rank,'scale':scales,'nonzero':(L!=0).sum(0).tolist(),
                     'lift':[[[r,v]for r,v in enumerate(c)if v]for c in L.T]}
        result[k]=info
    return result
if __name__=='__main__':lift(fold())

