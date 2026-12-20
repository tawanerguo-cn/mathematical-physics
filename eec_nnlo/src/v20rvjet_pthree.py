"""Subleading pole of FFF before pentagon reductions, three frozen angular charts."""
from v20rvjet_pfour import *
from itertools import combinations,permutations
from math import factorial
import time
B0=(0,)*6
qz=sy.symbols('w')
def reduction(soft,meas,color,subset):
    fs=factors(soft);lo,U=full(color,subset,soft,meas)
    weights=(2,2,2,1-3*(soft==meas),0,0,0,0,0,0,1,0,0,0,0,-8,-2)
    row=[(m,w)for m,w in U.terms()if m[9]<=2]
    V=np.array([m for m,w in row],dtype='int32')
    mats=[np.array(sup(f),dtype='int32')for f in fs]
    for i,j in product(range(3),range(4,8)):
        axes=mask(i,j)
        for t in faces(fs,lo,axes):
            M=np.array(t,dtype='int32').T
            Z=np.stack([np.min(A@M,axis=0)for A in mats],axis=0)
            H=V[:,:8]@M+np.array(lo)@Z
            C=np.sum(H<=0,axis=1)+1-V[:,9]
            sel=np.flatnonzero(C>=3)
            if not len(sel):continue
            slope=np.array(weights)@Z
            groups=defaultdict(list)
            for z in sel:
                p=tuple(map(int,np.flatnonzero(H[z]<=0)))
                val=int(V[z,9])
                assert val in (1,2) and len(p)in (3,4) and min(H[z])>=0,(p,val,H[z])
                if val==1:
                    for k in combinations(p,3):groups[k].append(z)
                if len(p)==4:groups[p].append(z)
            det=abs(int(fmpz_mat(M[axes,:].tolist()).det()))
            for p,sel0 in groups.items():
                a0=list(p)
                z0=[i for i in range(6)if i not in p]
                vars0=(u,v,qz)[:len(z0)]
                def mon0(m):return prod(x**int(j)for x,j in zip(vars0,m))
                pref=sy.Rational(8*det,prod(map(int,slope[a0])))
                f0=[sy.S.Zero]*3
                for k in sel0:
                    f0[int(V[k,9])]+=sy.Rational(str(row[k][1]))*mon0(H[k,z0])
                fac=sy.S.One;logs=[]
                for z,m0,w0 in zip(z0,vars0,slope[z0]):logs.append((int(w0),m0))
                for z,A in enumerate(mats):
                    if z<9:continue
                    W=A@M-Z[z]
                    val=sum(mon0(t[z0])for t in W if not any(t[a0]))
                    if val==1:continue
                    fac*=val**lo[z]
                    if weights[z]:logs.append((weights[z],val))
                base=sy.cancel(pref*fac*f0[1])
                if len(p)==4:
                    yield (sy.factor(sy.cancel(pref*fac*(f0[2]-f0[1]))/u/v),1)
                    if base:
                        for h,t0 in logs:
                            if h:yield (sy.factor(h*base/u/v),t0)
                elif base:
                    q=base
                    for v0 in vars0:
                        t0=base.subs(v0,0)
                        if t0:q-=t0
                    if q:yield (sy.factor(sy.cancel(q)/u/v/qz),0)
def tabulate(subset=None):
    if subset is None:subset=selected('FFF')
    start=time.time()
    U=defaultdict(list)
    for p0,m0 in product(range(3),repeat=2):
        for f,h in reduction(p0,m0,'FFF',subset):
            if not f:continue
            num,den=sy.fraction(f)
            k,d=sy.factor_list(den)
            U[(h,tuple(d))].append(num/k)
        print('done',p0,m0,len(U),round(time.time()-start,2),flush=True)
    out=[]
    for (h,d),v0 in U.items():
        f=sy.factor(sum(v0)/prod(t**n for t,n in d))
        if f:out.append((f,h))
    return out
if __name__=='__main__':
    W=tabulate()
    (results/'v20rvjet_p3raw.json').write_text(json.dumps(W,indent=1,default=str)+'\n',encoding='utf8')
    for i,(f,g)in enumerate(W):
        print(i,g,f)

