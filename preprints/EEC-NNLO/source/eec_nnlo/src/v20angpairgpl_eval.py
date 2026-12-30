"""Evaluate K by GPL and add the exact first hard derivative in Q_tri."""
import json,gzip
from functools import lru_cache
from flint import arb,acb,ctx
import sympy as sp, numpy as np
from mpmath import mp
from v20angcv import read,root,w
@lru_cache(None)
def data():
    return json.loads(gzip.decompress((root/'results/v20angpairgpl.json.gz').read_bytes()))
@lru_cache(None)
def engine():
    from v20hard import _private
    v=_private("v20vv");v.archive=data
    return v
def enclose(z,digits=15):
    v=engine();table=data()
    for guard in [30,60,100]:
        with ctx.workdps(digits+guard):
            x=arb(str(z))
            if not 0<x<1:raise ValueError('requires an open angle')
            u=x.sqrt()/(1+(1-x).sqrt());T=(1+u*u)/2
            logs=[(u*u).log(),(1-T).log(),(1-T).log()]
            B=[np.prod([logs[k] for k in word],initial=arb(1),dtype=object)for word in table['bases']['operator']['basis']]
            edges,words=v._plans();e=edges['operator']
            r=1/x;q=(r-1).sqrt()
            gp=v._gpl(words,[acb(0),acb(1),acb(r),acb(1,q),acb(1,-q)],T,4*(digits+guard),True)
            ra=v._rational(u)
            @lru_cache(None)
            def I(i,w):
                return gp[w]*B[i]-sum(c*I(j,(k,)+w)for j,k,c in e[i])
            ans=[]
            for kind,pow0,ch,records in table['rows']:
                val=arb(0)
                for a,row in enumerate(records):
                    for i,k,l,j in row:
                        x=ra[j]*(I(i,(a,))if a else B[i])
                        val+=(2 if a==3 else 1)*x.real*arb.pi()**(2*k)*arb(3).zeta()**l
                ans.append(val)
            I.cache_clear()
            if all(x.is_finite() and x.rad()<arb(10)**(-digits) for x in ans):return ans
    raise ArithmeticError('angle requires more guard digits')
@lru_cache(None)
def four_moments():
    import v17check as h
    return h.evaluator([sp.sympify(k)for k in read('v17check')['basis']])
def moments(z):
    import v17check as h
    with mp.workdps(45):
        if z=='C':
            T,Q,H,G=[float(sp.N(sp.sympify(a),30))for a in read('v17check')['basis_moment']]
        else:T,Q,H,G=map(float,h.at(four_moments(),z))
    return T,Q,H,G

def triple(z,table=None):
    T,Q,H,G=moments(z)
    if table is None:table=np.array(read('v20angtri')['orders'][-1]['sum'])
    out=np.zeros((5,2))
    for i,ids,D in [(0,[0,1,3],-Q+3*H+G),(1,[2,3,4],-Q-H+3*G)]:
        q=table[3*i:3*i+3]
        V=T*q
        V[:,1]+=D*q[:,0]
        out[ids]+=(1 if i else 2)*V
    return out
def pair_pole(z):
    from v20angpoints import integrated,real4jet,nlo0
    T,Q,H,G=moments(z)
    extra=read("v19jets")["jets"]
    J=np.zeros(5)
    for key,n,L in zip(('q','g','qq','qg'),(2,1,1,2),(2*H,2*G-2*H,2*H,G)):
        p,q=np.array([[float(sp.sympify(t,locals={"Z2":sp.zeta(2),"Z3":sp.zeta(3)}))for t in row]for row in extra[key][:2]])
        J+=n*(p*(-Q+H+G+L)+q*T)
    x=integrated()
    A=x[:,0,0]*(-Q+H+G)+x[:,1,0]*T+x[:,1,1]*H+x[:,1,2]*G
    y=np.zeros((4,4))
    y[:,2]=nlo0(z)
    return A+real4jet(y,y*0)[:,0]-J-triple(z)[:,0]
def K(z):
    if z=='C':return np.array(read('v20angpairgpl_cm')['decimal'],float)
    return np.array([float(x)for x in enclose(z)])
def known(z,raw):
    from v20angpoints import real4jet
    raw=np.asarray(raw,float)
    return K(z)+triple(z)[:,1]-real4jet(raw,np.zeros_like(raw))[:,1]
def check():
    from v20angpoints import real4jet
    ref=read('v20angtri_assemble')['points']
    t=read('v20four')['points']
    t['C']=read('v20four_cm32')['points']['14']
    results={}
    for z,row in ref.items():
        tri=triple(z);k=K(z)
        raw=np.array(t[z]['raw'][6:],float)
        ins=real4jet(raw,np.zeros_like(raw))[:,1]
        val=k+tri[:,1]-ins
        old=np.array(row['known_residual_shift'])
        d=float(np.max(abs(val-old)/(1+abs(old))))
        change=float(np.max(abs(tri-row['triple'])/(1+abs(tri))))
        print(z,'K',k.round(3),d,change,flush=True)
        results[z]=dict(K=k.tolist(),triple=tri.tolist(),insertion=ins.tolist(),sum=val.tolist(),scaled_check=d,tri_check=change)
    return results
if __name__=='__main__':
    (root/'results/v20angpairgpl_check.json').write_text(json.dumps(check(),indent=1)+'\n',encoding='utf8')

