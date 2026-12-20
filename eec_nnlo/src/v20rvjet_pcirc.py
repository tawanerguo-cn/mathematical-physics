"""Raw, independent fourfold pole before any one-loop pinches."""
from v20rvjet_pfan import *
import sympy as sy
u,v=sy.symbols('u v')
def mon(m):
    return u**int(m[0])*v**int(m[1])
def chart(soft,meas,color,subset):
    fs=factors(soft);lo,U=full(color,subset,soft,meas)
    weights=(2,2,2,1-3*(soft==meas),0,0,0,0,0,0,1,0,0,0,0,-8,-2)
    row=[(m,w)for m,w in U.terms()if m[9]<=3]
    V=np.array([m for m,w in row],dtype='int32')
    mats=[np.array(sup(f),dtype='int32')for f in fs]
    count=0
    for i,j in product(range(3),range(4,8)):
        axes=mask(i,j)
        for t in faces(fs,lo,axes):
            M=np.array(t,dtype='int32').T
            Z=np.stack([np.min(A@M,axis=0)for A in mats],axis=0)
            H=V[:,:8]@M+np.array(lo)@Z
            C=np.sum(H<=0,axis=1)+1-V[:,9]
            sel=np.flatnonzero(C>=4)
            count+=1
            if not len(sel):continue
            low=np.min(H[sel],axis=0)
            slope=np.array(weights)@Z
            pole=list(map(int,np.flatnonzero(low==0)))
            free=list(map(int,np.flatnonzero(low>0)))
            assert len(pole)==4 and len(free)==2 and all(slope[pole])
            assert any(t[k][3]for k in pole)
            assert all(V[z,9]==1 for z in sel)
            det=abs(int(fmpz_mat(M[axes,:].tolist()).det()))
            coeff=sy.Rational(8*det,prod(map(int,slope[pole])))
            out=defaultdict(Q)
            for z in sel:
                assert not np.any(H[z,pole])
                out[tuple(H[z,free])]+=row[z][1]
            num=sum(mon(k)*sy.Rational(str(w))for k,w in out.items())
            if not num:continue
            den=sy.S.One
            for p,A,Z0 in zip(lo,mats,Z):
                if not p:continue
                terms=A@M-Z0
                vals=sum(mon(w[free])for w in terms if not any(w[pole]))
                den*=vals**int(p)
            res=sy.factor(num*den*coeff/u/v)
            yield (i,j,tuple(t[k]for k in pole),tuple(t[k]for k in free),res)
def collect(subset=None,color='FFF'):
    if subset is None:subset=selected(color)
    acc=defaultdict(list)
    for L,m in product(range(3),repeat=2):
        for i,j,Z,F,f in chart(L,m,color,subset):
            print(L,m,i,j,Z,F,f,flush=True)
            acc[L,m].append(f)
    for k,V in acc.items():print(k,sy.factor(sum(V)))
    print('sum',sy.factor(sum(sum(V)for V in acc.values())))
if __name__=='__main__':collect()

