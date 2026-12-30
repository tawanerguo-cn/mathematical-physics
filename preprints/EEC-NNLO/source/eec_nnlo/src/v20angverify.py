"""Verify C++ transport jets by independently evaluating v19 on transformed events.
The only use of the narrow equality test is to isolate the known detector pair.
"""
import numpy as np
import json
from itertools import combinations
from v20angbulk import event,raw,root
R=np.longdouble
def compare(s,z):
    out=np.zeros(6,dtype=R);count=0
    for n in [3,4,5]:
        for I in combinations(range(5),n):
            X=s[:,I].sum(axis=1)
            H=X[list(I)].sum()/2
            C=1-2*H*s/(X[:,None]*X[None,:])
            for i,j in combinations(I,2):
                t=(1-C[i,j])/2
                u=(t-R('.04'))/R('.92')
                if not 0<u<1:continue
                a=raw.smooth(u)
                psi=a*(1-a)*(1/u**2+1/(1-u)**2)/R('.92')
                if psi<R('1e-20'):continue
                g=np.sqrt(z*(1-t)/(t*(1-z)))
                gram=C.copy()
                for coeff,sgn in [((1/g-1)/(4*(1-t)),1),((g-1)/(4*t),-1)]:
                    y=C[i]+sgn*C[j]
                    gram+=coeff*np.outer(y,y)
                d=np.sqrt(gram.diagonal())
                N=(X*d)[list(I)].sum()/(2*H)
                m=np.outer(X,X)*(np.outer(d,d)-gram)/(2*H*N*N)
                np.fill_diagonal(m,0)
                Q=m.sum()/2
                wt=psi*t*(1-t)/(z*(1-z)*N**7*np.prod(np.delete(d,[i,j])))
                hit=[]
                def indicator(x):
                    if abs(x-z)<1.e-11:
                        hit.append(x)
                        return 1
                    return 0
                val=raw.eval5(m/Q,R(0),indicator)[-1]*Q**(-5)
                assert len(hit) in (1,3),len(hit)
                out+=wt*val;count+=1
    return out,count
def run():
    s=np.asarray(raw.point({},{}),dtype=float).astype(R)*R('1.54')
    H=s.sum()/2
    def y(b):return H**(-5*(1+b))*raw.eval5(s/H,b)[-1]
    d=R('.00015');a=y(0)
    def fd(x):
        p=y(x);m=y(-x)
        return np.stack([a,(p-m)/(2*x),(p+m-2*a)/(2*x*x)],axis=1)
    ex=(4*fd(d)-fd(2*d))/3
    err=np.max(abs(ex-event(s)),axis=0)/np.max(abs(ex),axis=0)
    print('C',err,flush=True)
    z=R('.405')
    w,n=compare(s,z)
    val=event(s,z)[:,0]
    dev=max(abs(w-val))/max(abs(w))
    print('z',dev,n,flush=True)
    assert max(err)<2.e-7 and dev<2.e-9
    return dict(C_scaled=err.astype(float).tolist(),z=float(z),images=n,angular_scaled=float(dev),angular=val.tolist(),raw=w.astype(float).tolist())
if __name__=='__main__':
    (root/'results/v20angverify.json').write_text(json.dumps(run(),indent=1)+'\n',encoding='utf-8')
