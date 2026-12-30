"""Evaluation of the fixed-angle-unintegrated one-loop finite part.
Includes exp(gamma*eps), Re; excludes the D-dimensional phase-space prefactor.
"""
from v4q_ibp import Reduction,EDGES,ROOT,load,F,Q
from functools import lru_cache
import json,gzip,hashlib
from singlet_box import triangle,hard,easy
from mpmath import mp
def rat(x):return mp.mpf(int(x.p))/int(x.q)
def decode(tab):
    return {tuple(m):(Q(a),Q(b)) for m,a,b in tab}
def coefficients(a,b):
    j=0 if b[0] else 1
    out=[]
    for i in range(2+j):
        out.append((a[i]-sum(out[r]*b[i-r+j] for r in range(i)))/b[j])
    if j==0:out.insert(0,F(0))
    return map(rat,out)
def param4(s,t,u,v,w):
    """Independent 6-D scalar box quadrature after two elementary integrations.
    Adjacent cyclic masses 0,u,v,w. Parameter v is zero for 1m and 2me.
    """
    def g(x):
        a=s*x+w*(1-x)
        b=u*x+t*(1-x)
        c=x*(1-x)*v
        if not c:
            return -mp.log(a/b)/(a-b) if a!=b else -1/a
        def f(y):
            return y*mp.log(y/c)/(y-c) if y!=c else mp.one
        if a==b:return -(1/(a-c)-c*mp.log(a/c)/(a-c)**2)
        return -(f(a)-f(b))/(a-b)
    return mp.quad(g,[0,mp.mpf('.5'),1])

class Evaluation:
    def __init__(self,r,check=False):
        self.r=r
        self.check=check
        self.mass={k:rat(v) for k,v in r.mass.items()}
        self.errors={}
        self.box=lru_cache(None)(self.box)
    def box(self,M):
        P=list(M)
        d=self.mass
        def cyc():
            return [d[x^y] for x,y in zip(P,P[1:]+P[:1])]
        for _ in range(4):
            a,u,v,w=cyc()
            if not a and w and not (u and v):break
            P=P[1:]+P[:1]
        else:raise ValueError('unexpected 4-point masses')
        s=d[P[0]^P[2]];t=d[P[1]^P[3]]
        tau=rat(self.r.geometry(M)[3])
        if v:
            # Two adjacent masses. The BDK triangle is the negative of ours.
            assert not u
            val=2*tau/(s*t)*hard(s,t,v,w,triangle(s,v,w))
        else:
            val=2*tau/(s*t-u*w)*easy(s,t,u,w)
        if self.check:
            num=param4(s,t,u,v,w)
            err=abs(val-num)/(1+abs(num))
            self.errors[M]=float(err)
            assert err<1.e-32,(M,s,t,u,v,w,val,num)
        return val
    def finite(self,tab):
        ans=[]
        for m,(a,b) in tab.items():
            if len(m)==2:
                # Bubble after Re[exp(gamma eps) ...].
                u,v,w=coefficients(a,b)
                l=mp.log(self.mass[m[1]])
                ans.append(w+v*(2-l)+u*(4-2*l+l*l/2-7*mp.pi**2/12))
            elif len(m)==4:
                ans.append(-rat(a[0]/b[0])*triangle(*(self.mass[k] for k in m[1:])))
            elif len(m)==5:
                ans.append(rat(a[0]/b[0])*self.box(m[1:]))
            else:
                assert len(m)==6 and not a[0]
        return mp.fsum(ans)

def vectors(S):
    import numpy as np
    mat=np.zeros((4,4))
    for s,(i,j) in zip(S,EDGES):mat[i,j]=mat[j,i]=float(s)/2
    E=mat.sum(axis=1)
    G=np.outer(E,E)-mat
    X=np.linalg.cholesky(G[:3,:3])
    p=np.column_stack([E,np.vstack([X,-X.sum(axis=0)])])
    assert max(abs((p[:,0]**2-(p[:,1:]**2).sum(axis=1))))<1e-13
    return p

def singlet_test(S,base):
    import singlet_rv
    from v4q_poles import bq
    _,_,h=bq(Reduction(S))
    a,b,c,d,e,f=S
    shift=rat(h[1])*mp.log(rat(b*e/(c*d)))/8
    obj=load('q_kernel')
    obj['rows']=[row for row in obj['rows'] if row[0]=='S']
    other=Reduction((f,b,d,c,e,a))
    second=Evaluation(other).finite(other.reduce(obj)['S'])
    V=(base+second)/2+shift
    ref=singlet_rv.sym(vectors(S))['RV4D'][0]
    diff=abs(V-ref)/(1+abs(V))
    print('S comparison',mp.nstr(V,16),ref,float(diff),flush=True)
    assert diff<2.e-11
    return dict(IBP=mp.nstr(V,32),helicity=float(ref),error=float(diff))

def saved(ch):
    path=ROOT/'results'/('v4q_ibp_'+ch+'.json.gz')
    data=json.load(gzip.open(path))
    assert hashlib.sha256((ROOT/'results'/data['name']).read_bytes()).hexdigest()==data['sha256']
    return data['points']

def run():
    mp.dps=55
    result={}
    for ch in 'qg':
        result[ch]=[]
        for i,line in enumerate(saved(ch)):
            S=tuple(map(F,line['S']))
            ev=Evaluation(Reduction(S),check=(i==1))
            finite={c:ev.finite(decode(tab)) for c,tab in line['basis'].items()}
            o=dict(S=line['S'],finite={c:mp.nstr(v,36) for c,v in finite.items()})
            if ev.errors:
                o.update(boxes=len(ev.errors),worst=max(ev.errors.values()))
            if ch=='q':o['singlet']=singlet_test(S,finite['S'])
            print(ch,i,o,flush=True)
            result[ch].append(o)
    (ROOT/'results/v4q_finite.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
