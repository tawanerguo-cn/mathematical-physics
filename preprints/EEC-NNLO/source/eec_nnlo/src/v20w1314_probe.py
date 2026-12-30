"""Finite support tests for the symmetrized t forms."""
from v20w1314_sym import *
from v20rftwin_all_vis import H0,X0,R,B,O,SM,Y,project_matrix,denM
Pi=project_matrix()
S=[SM(Y[j])for j in range(4)]
def norm(A):
    return int(abs(A).sum(1).max()) if A.shape[0] else 0
def reach(k,all4=False):
    # Right action by the t IBP matrices, including the constant
    # adjustment in an inversion-symmetric primitive.
    for d in range(min(6-k,4)):
        for j in range(6-k-d):
            for w in itertools.product(range(5 if all4 else 4),repeat=j):
                A=S[d]
                for a in w:
                    assert norm(A)*norm(M[a])<2**63
                    A=A@M[a]
                yield d,w,A
def test(data):
    labels,den,out=data
    J,X,Z,N,A=out[:5]
    for k in range(1,6):
        L=[j for j,(n,m)in enumerate(labels)if k==n]
        V=np.hstack([t[:,L]for t in (J,X,Z,N,A)])
        h=len(L)
        p=mv(Pi,V)
        print(k,'full',(V!=0).sum(0).reshape(5,-1).sum(1),'projected',(p!=0).sum(0).reshape(5,-1).sum(1))
        cnt=np.zeros(5,dtype=int);qcnt=np.zeros(5,dtype=int)
        for d,w,B0 in reach(k):
            t=mv(B0,p)
            v=(t!=0).sum(0).reshape(5,-1).sum(1)
            cnt+=v
            if w and w[-1]==3:qcnt+=v
        print('reachable',cnt,'quadratic',qcnt)
if __name__=='__main__':test(fold())

