"""Exact independent check. Differentiate Mellin K directly and integrate
the residual torus by positive monomial substitutions and beta functions.
"""
from v20rfguard import guard
if __name__=='__main__':guard(870)
from v20backm4_sum import assemble,filename,encode,R,Q,Poly,poch,b
from v20backrv_jet import mfamily,filtered,project,source
from v20backbeta import beta_chain
from v20backgamma import matrix
from collections import Counter,defaultdict
import numpy as np
import json,time

def exact(i,r,soft,n):
    f,V=mfamily('RV',i)
    U=V[[r]]
    assert U[0,0]==0 and U[0,1]==-2
    # All derivatives can contribute. The truncation below is far outside
    # the top actual polynomial coefficient and is checked for each family.
    _,_,rw=filtered(i,[(1,[r])],k=-30)
    cols,p,ret=project(f,U,1,source(f),rw[0],n,-30)
    assert 1 not in cols and max((j for _,j in ret),default=0)<31
    w,C=beta_chain(p)
    X,sgn=matrix(w,C)
    slopes=[int(k<2)+4*int(k==1)for k in cols]+[-3,-4,1,-2,-2]
    a=X@slopes
    assert not np.any(a%w)
    a=(a//w).tolist()
    profile=Counter({2:1,-3:1,1:-2})
    for c,j in zip(a,sgn):profile[c]+=j
    profile.pop(0,None)
    desired=Counter({-1:2,3:2,-3:1,4:-1})if soft else Counter({-2:1,1:2,-3:1,3:1,-1:1,2:-1})
    assert profile==desired,(i,r,a,profile)
    groups=defaultdict(Poly)
    count=0
    for (c,j),(P,l) in ret.items():
        count+=len(P)
        mon=[];coeffs=[]
        for m,d in P.terms():
            mon.append(tuple(map(int,m)));coeffs.append(d)
        k=len(cols)
        t=(X[:,:k]@np.array(mon,dtype=np.int64).T+(X[:,k:]@l)[:,None])
        assert not np.any(t%w)
        for m,d in zip((t//w).T.tolist(),coeffs):
            groups[c,tuple(m)]+=Poly([0]*j+[d])
    out=defaultdict(R)
    pref=2*poch(3,2)*poch(-n,-3)/(w*poch(3-n,1))
    for (col,m),k in groups.items():
        if not k:continue
        x=R(k)
        for h,s,t in zip(m,a,sgn):
            if not s and h<=0:
                assert t<0,(i,r,h,s,t)
                x=R()
                break
            if t>0:x*=poch(h,s)
            else:x/=poch(h,s)
        if x:
            # Keep the first nonzero denominator coefficient normalized.
            y=out[col]+x
            v=next(q for q in y.v.coeffs()if q)
            out[col]=R(y.u/v,y.v/v)
    return count,{k:q*pref for k,q in out.items()if q}

def main(ids):
    start=time.perf_counter()
    rays=assemble()
    covered=[]
    for (i,r),(row,z)in rays.items():
        if i not in ids:continue
        for n in ids[i]:
            if n<row[-1]:continue
            a,value=exact(i,r,row[3]>=0,n)
            goal={c:q for(c,k),q in z.items()if k==n and q}
            assert goal.keys()==value.keys(),(i,r,goal.keys(),value.keys())
            for c,q in goal.items():
                assert not q-value[c],(i,r,c,encode(q),encode(value[c]))
            covered.append([i,r,n,a,sorted(value)])
            print(covered[-1],round(time.perf_counter()-start,2),flush=True)
    return covered
if __name__=='__main__':
    ids={33:[0],54:[0],55:[0],136:[-1,0],137:[0]}
    data=main(ids)
    filename('mellin.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
