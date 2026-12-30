"""Independent evaluations for the FAf cut subtraction."""
from v20jetdbl_over import *
from v20jetdbl_over_mix import amplitude
from v20jetdbl_over_tree import cases as select
from v20jetline import mzv,run_case,normalise,cases,choose,search
import json
from mpmath import mp

def angles():
    with mp.workdps(61):
        err=[]
        for b,t,R in [(mp.mpf(.18),mp.mpf(.44),mp.mpf(1.24)),(mp.mpf(.27),mp.mpf(.73),mp.mpf(.16)),(mp.mpf(.23),mp.mpf(.19),mp.mpf(3.6))]:
            Y=1-t;p=R/Y;k=R/t;c=(p+k)/(1+k);z=k*k/(1+k)/(p+k)
            def scalar(m):
                return (-1)**(m+1)*c**(2*b-m)/(1+k)*mp.hyp2f1(m-2*b,1-m+2*b,1+b,z)
            tab={1:(1+k)*scalar(0),2:(p+k)*scalar(1)}
            for m,e in ((3,0),(3,1)):
                val=mp.mpf(0)
                for i,x,y,r,u,v,g in amplitude(m,e):
                    a=mp.fsum(mp.mpf(int(z.p))/int(z.q)*b**l for l,z in enumerate(g.coeffs()))
                    val+=a*t**x*Y**y*R**r*(t+R)**u*(Y+R)**v*tab[i]
                val/=(1-b)*(2-b)
                ref=scalar(m)if not e else -(scalar(m-1)+p*scalar(m))/k
                err.append(abs(val-ref)/(1+abs(ref)))
        assert max(err)<mp.mpf('1e-55')
        return mp.nstr(max(err),8)

def alternate(which):
    Y=json.loads((results/'v20jetdbl_over_tree.json').read_text())
    report={}
    for i,(key,V)in enumerate(select().items()):
        if i not in which:continue
        I,p,J=key
        if len(I)==2:order=choose(I[0],p,J)
        else:
            S=search(I,p,J)
            order=next(t for a,b,c,t in S if a==0)
        d=len(order)
        print(i,order,len(V),flush=True)
        # In-memory local copy under a private color only for the unmodified summands function.
        cases(44)[key]=V
        v=run_case(*key,order,mzv(d+2),d+2,col=44)
        A=normalise(v,d)
        ref=Y[str(i)]['b']
        assert all(not q.expand(z-q.sympify(ref.get(str(k),'0')))for k,z in A.items())
        report[i]=order
        print('match',i,flush=True)
    return report

if __name__=='__main__':
    import sys
    a=angles()
    print('angular error',a,flush=True)
    print(alternate(set(map(int,sys.argv[1:]))or {1,7,12}))

