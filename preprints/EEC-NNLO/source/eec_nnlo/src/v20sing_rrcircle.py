"""Positive rational angular rule for all 52 Wick terms and their counterevents.
One set of 18 algebraic directions serves all three detector channels.
The optional radial comparison uses a finite, non-certified rule.
"""
from v20sing_radial import RAW
from v20srr import batch,radial_rule,ROOT
from itertools import combinations
from fractions import Fraction
import numpy as np
import json,time
CHANNELS=('same','cross','qg')
ORDERS=((0,1,2,3,4),(0,2,1,3,4),(0,4,2,3,1))
def varying(a,b):
    return int(any(((a>>i)&1)*(((b>>2)&1)-((b>>3)&1))+((b>>i)&1)*(((a>>2)&1)-((a>>3)&1))for i in (0,1)))
def mask(order,n):return sum(1<<q for i,q in enumerate(order)if n>>i&1)
def audit():
    den=set();summary=[]
    for perm in ORDERS:
        peaks=[];masses=set()
        for sg,sh,sig,inv in RAW['diagrams']:
            m=[mask(perm,n)for n in sh]
            d=[mask(perm,n)for n in inv]
            d=[n for n in d if varying(n,n)]
            assert len(set(d))==len(d)
            masses.update(d)
            tab=RAW['kernels'][','.join(map(str,sig))]
            h=max(sum(varying(m[i],m[j]) for i,j in term)for c,term in tab)
            peaks.append(h-len(d))
        den.update(masses)
        summary.append((sorted(masses),max(peaks)))
    ct=set()
    for perm in ORDERS[:2]:
        # Born terms a f (X+Y+f) (a+X+V); four eikonal edges are constant.
        for x in (13,14):
            for y in (7,11):
                d=[mask(perm,n)for n in (3,12,x,y)]
                d=[n for n in d if varying(n,n)]
                ct.update(d)
                assert len(d)==len(set(d)) and 4-len(d)<=3
    assert max(h for m,h in summary)==3
    assert len(den)==10 and len(ct)==4
    return sorted(den),sorted(ct),summary
REAL,BORN,INFO=audit()
def sphere(x,y):
    return np.array([2*x,2*y,1-x*x-y*y])/(1+x*x+y*y)
def geometry(params,q):
    z,bx,kx,ky,L,tau=map(lambda a:float(Fraction(str(a))),params)
    P=bx**2*(1-z)/z
    if not (0<P<1 and 0<L<1 and tau>0):raise ValueError
    H=1-P;d=np.sqrt(1-z*H);e=1-L*L
    A=sphere(0.,0.);B=sphere(bx,0.);K=sphere(kx,ky)
    h=np.cross(K,[1.,0.,0.]if abs(K[2])>.75 else [0.,0.,1.])
    h/=np.linalg.norm(h)
    g=np.cross(K,h)
    mu=(1-tau*tau)/(1+tau*tau)
    C=np.array([mu*K,2*tau*h/(1+tau*tau),2*tau*g/(1+tau*tau)])
    # q is the compact variable r=q/(d*(1-q)).
    w,p=q[:,0],q[:,1]
    r=1/(w+d*p);s=1/(p+d*w)
    U=d*H*w*s;W=d*H*p*r;S=z*H*H*w*p*r*s
    I=np.array([1.,0.,0.])
    def leg(X):
        b=X@K
        u=1-e*(1-b)/2;v=b+e*(1-b)/2
        V=L*(X-b*K)+v*K
        return [(u*I-C@V)/2,(u*I+C@V)/2,e*(1-b)/2*I,(I-C@X)/2,(I+C@X)/2]
    ac,ad,ak,Ac,Ad=leg(A);bc,bd,bk,Bc,Bd=leg(B)
    times=lambda x,y:x[:,None]*y
    real=[times(S,I),times(U,ac),times(U,ad),times(U,ak),times(W,bc),times(W,bd),times(W,bk),
          P*L*L*I,P*e*(1-mu)*I/2,P*e*(1+mu)*I/2]
    born=[times(S,I),times(U,Ac),times(U,Ad),times(W,Bc),times(W,Bd),P*I]
    def collect(table,n,den):
        return [sum(x for x,(i,j)in zip(table,combinations(range(n),2))if (m>>i)&(m>>j)&1)for m in den]
    a=np.stack(collect(real,5,REAL)+collect(born,4,BORN),axis=1)
    return z,P,L,B,K,C,a
def rule(forms,phase=.5):
    a,b,c=forms.transpose(2,0,1)
    norm=np.hypot(b,c)
    if not np.all(a>norm):raise ArithmeticError('angular tangent, resolve as a limit')
    roots=-(b+1j*c)/(a+np.sqrt((a-norm)*(a+norm)))
    m=roots.shape[1]+4
    base=2*np.angle(1-roots).sum(axis=1)
    target=base[:,None]+2*np.pi*(np.arange(m)+phase)
    left=np.zeros_like(target);right=left+2*np.pi
    t=(right-left)*(np.arange(m)+phase)/m
    for _ in range(55):
        e=1-roots[:,None,:]*np.exp(-1j*t[:,:,None])
        rem=m*t+2*np.angle(e).sum(axis=2)-target
        deriv=4+((1-abs(roots)**2)[:,None,:]/abs(e)**2).sum(axis=2)
        if np.max(abs(rem))<6.e-13:break
        left=np.where(rem<0,t,left);right=np.where(rem>=0,t,right)
        nxt=t-rem/deriv
        t=np.where((abs(rem)<2.e-13)|(nxt==t),t,np.where((left<nxt)&(nxt<right),nxt,(left+right)/2))
    e=1-roots[:,None,:]*np.exp(-1j*t[:,:,None])
    deriv=4+((1-abs(roots)**2)[:,None,:]/abs(e)**2).sum(axis=2)
    weight=1/deriv
    risk=abs(weight.sum(axis=1)-1)>5.e-12
    if risk.any():
        left=target[risk]*0;right=left+2*np.pi
        a0=roots[risk,None,:]
        for _ in range(55):
            mid=(left+right)/2
            e=1-a0*np.exp(-1j*mid[:,:,None])
            hit=m*mid+2*np.angle(e).sum(axis=2)<target[risk]
            left=np.where(hit,mid,left);right=np.where(hit,right,mid)
        t[risk]=(left+right)/2
        d0=1-a0*np.exp(-1j*t[risk,:,None])
        weight[risk]=1/(4+((1-abs(a0)**2)/abs(d0)**2).sum(axis=2))
    if np.max(abs(weight.sum(axis=1)-1))>2.e-10:raise ArithmeticError('angular normalization lost')
    return t,weight
def projected(params,n=48,phase=.5):
    q=radial_rule(n)
    z,P,L,B,K,C,a=geometry(params,q)
    t,w=rule(a,phase)
    points=C[0]+np.cos(t[:,:,None])*C[1]+np.sin(t[:,:,None])*C[2]
    out=np.zeros(3)
    p=np.tile(np.r_[z,P,L,B,K,K],(t.shape[1],1))
    for j in range(n):
        p[:,6:9]=points[j]
        val=batch(z,p,direct=True,slow=True,rule=q[j:j+1])
        out+=w[j]@val[:,:3]
    return out,float(np.max(abs(w.sum(axis=1)-1)))
def run():
    cases=json.loads((ROOT/'results/v20sing_rrbound.json').read_text(encoding='utf-8'))['cases']
    report=dict(scope='18 exact algebraic angular nodes per energy. Radial leg is a mapped finite Legendre sum for comparison only.',real=REAL,born=BORN,audit=INFO,cases=[])
    for v in cases:
        p=v['inputs'];ref=np.array([float(v['channels'][c]['ball'].split()[0][1:])for c in CHANNELS])
        row=dict(coordinates=p,checks=[])
        for n,phase in ((24,.5),(48,.5),(48,.272),(80,.5)):
            start=time.perf_counter()
            val,err=projected(p,n,phase)
            row['checks'].append(dict(n=n,phase=phase,values=val.tolist(),max_error=float(max(abs(val-ref))),
                                     phase_error=err,seconds=time.perf_counter()-start))
            print(p[0],n,phase,max(abs(val-ref)),err,time.perf_counter()-start,flush=True)
        assert row['checks'][-1]['max_error']<5.e-11
        report['cases'].append(row)
    (ROOT/'results/v20sing_rrcircle.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
