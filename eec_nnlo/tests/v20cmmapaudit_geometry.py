"""独立重建实树和两个反项的径向下限。只用守恒四动量与弦长，不调用原角流代码。

把目标点上的软变量 λ′ 或三并合变量 w′ 截在 δ 上。反项把它原样带回，
真实项的源下限 y* 由完整五体运动学解出。对 dy/y 留数，映射差漏掉的是
ln(δ/y*)，趋向 +ln(q_R/q_C)。有限分数共线另直接比较两边的小不变量。
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from pathlib import Path
from itertools import combinations
from math import log,sqrt
import numpy as np
import json

def length(x):
    return sqrt(x@x)
def unit(x):
    return x/length(x)
def momentum(e,n):
    return np.r_[e,e*n]
def direction(p):
    return p[1:]/p[0]
def edge(a,b):
    v=direction(a)-direction(b)
    return (a[0]*b[0])*(v@v)
def hard(v):
    S=np.asarray(v,dtype=float)
    S=np.vstack((S,-S.sum(0)))
    h=np.column_stack((np.linalg.norm(S,axis=1),S))
    return h/h[:,0].sum()
def check(p):
    assert np.max(abs(p.sum(0)-[1,0,0,0]))<2e-14
    assert np.max(abs(p[:,0]-np.linalg.norm(p[:,1:],axis=1)))<2e-14
    assert min(p[:,0])>0

def flow(p,pair,z):
    a,b=[direction(p[i])for i in pair]
    u,v=unit(a+b),unit(a-b)
    xi=(a-b)@(a-b)/4
    r=(z*(1-xi)/(xi*(1-z)))**.25
    F=np.eye(3)+(1/r-1)*np.outer(u,u)+(r-1)*np.outer(v,v)
    x=p[:,1:]@F.T
    e=np.linalg.norm(x,axis=1);N=sum(e)
    out=np.column_stack((e,x))/N
    check(out)
    i,j=pair
    assert abs(edge(out[i],out[j])/(4*out[i,0]*out[j,0])-z)<2e-14
    return out,N,F

def U(a,b,n):
    return a[0]+b[0]-(a[1:]+b[1:])@n
def emit(p,i,j,n,lam):
    a,b=p[i],p[j]
    e=lam*edge(a,b)/(2*U(a,b,n))
    g=momentum(e,n)
    X=edge(a,g)/(edge(a,b)-edge(b,g))
    s=np.vstack((p,g))
    s[j]=(1-X)*b
    s[i]=a+X*b-g
    check(s)
    return s
def lam_(s,i,j):
    a=edge(s[i],s[4])+edge(s[j],s[4])
    return a/(a+edge(s[i],s[j]))
def mass_(s):
    v=sum(edge(s[i],s[j]) for i,j in combinations((1,2,3),2))
    H=sum(edge(s[i],s[j]) for i,j in combinations((0,1,2,3),2))
    return v/H

def shape(P):
    x=np.array([.21,.34,.45])
    n=direction(P)
    a=unit(np.cross(n,[.51,.73,-.27]))
    b=unit(np.cross(n,a))
    y=np.array([.71*a-.24*b,.05*a+.54*b,.91*b-.3*a])
    y-=x@y
    y/=sqrt(x@(y*y).sum(1))
    return x,y
def cluster(p,w):
    a,P,g=p
    x,y=shape(P)
    n=direction(P);m=direction(a)
    z=sqrt(edge(a,P)*w)*y
    k0=x*(z@m)/(1-m@n)
    k=np.column_stack((k0,np.outer(k0,n)+x[:,None]*z))
    daughters=np.outer(x,P)+np.outer(w*x*(y*y).sum(1),a)+k
    s=np.vstack(((1-w)*a,daughters,g))
    check(s)
    assert abs(mass_(s)/w-1)<2e-8
    return s

def cut_residue(raw,eps):
    lo,hi=0.,eps
    while raw(hi)<eps:hi*=2
    for _ in range(44):
        t=(lo+hi)/2
        if raw(t)<eps:lo=t
        else:hi=t
    return log(eps/((lo+hi)/2))

def run():
    p=hard([[.9,.3,-.2],[-.6,.5,.7],[.1,-.2,-.4]])
    P3=hard([[.9,.1,-.7],[-.3,.45,.6]])
    steps=[1e-4,1e-8,1e-12]
    points=[]
    limit=np.zeros((3,2))
    for z in (.25,.5,.75):
        i,j=0,3
        n=unit(np.array([.14,-.3,.7]))
        pair=(0,2)
        h,N,F=flow(p,pair,z)
        n1=unit(F@n)
        q=length(F@n)*edge(p[i],p[j])*U(h[i],h[j],n1)/(N*U(p[i],p[j],n)*edge(h[i],h[j]))
        def actual(t):return lam_(flow(emit(p,i,j,n,t),pair,z)[0],i,j)
        assert abs(lam_(emit(h,i,j,n1,.27),i,j)-.27)<1e-15
        points.append(dict(face='soft',z=z,pair=pair,prediction=log(q),
                           cutoff=[cut_residue(actual,t)for t in steps]))
        # The soft rescaling becomes unity at both dipole ends. At fixed
        # sharing check the i5 and j5 radial scales for both daughter tags.
        for k in (i,j):
            u=direction(p[k])
            b=unit(np.cross(u,[1,0,0]))
            small=length(F@u)*edge(p[i],p[j])*U(h[i],h[j],unit(F@u))/(N*U(p[i],p[j],u)*edge(h[i],h[j]))
            assert abs(small-1)<2e-15
            for det in (k,4):
                for r,e in enumerate(steps):
                    v=unit(u+sqrt(e)*b)
                    a=emit(p,i,j,v,.36)
                    R=flow(a,(det,2),z)[0]
                    p4,_,B=flow(p,(k,2),z)
                    C=emit(p4,i,j,unit(B@v),.36)
                    ratio=edge(R[k],R[4])/edge(C[k],C[4])
                    limit[r,int(k==j)]=max(abs(log(ratio)),limit[r,int(k==j)])
        # Construct the exact three daughter momenta before deforming any
        # directions. Test the outer pair and each daughter as one detector.
        x,y=shape(P3[1]);n=direction(P3[1])
        for pair in ((0,4),(0,1),(0,2),(3,4)):
            reduced=tuple(0 if k==0 else 2 if k==4 else 1 for k in pair)
            H=edge(P3[0],P3[1])
            h,N,F=flow(P3,reduced,z)
            D=length(F@n);n1=unit(F@n)
            L=(np.eye(3)-np.outer(n1,n1))@F/D
            u=unit(np.cross(n,[1,0,0]));v=np.cross(n,u)
            assert abs(length(np.cross(L@u,L@v))*D**3-1)<4e-15
            cost=x@((y@L.T)**2).sum(1)
            q=(D/N)**2*H*cost/edge(h[0],h[1])
            def actual(w):return mass_(flow(cluster(P3,w),pair,z)[0])
            points.append(dict(face='triple',z=z,pair=pair,prediction=log(q),
                               cutoff=[cut_residue(actual,t)for t in steps]))
    summary={}
    for face in ('soft','triple'):
        a=[p for p in points if p['face']==face]
        errors=np.max([abs(np.array(p['cutoff'])-p['prediction'])for p in a],axis=0)
        assert errors[-1]<1e-5 and errors[-1]<errors[0]*.001,(face,errors)
        summary[face]=errors.tolist()
    assert limit[-1].max()<1e-5 and limit[-1].max()<limit[0].max()*.001,limit
    summary['collinear_max_abs_log_ratio']=limit.tolist()
    print(summary,flush=True)
    return dict(thresholds=steps,max_errors=summary,geometry=points)

if __name__=='__main__':
    path=Path(__file__).resolve().parents[1]/'results'/'v20cmmapaudit_geometry.json'
    path.write_text(json.dumps(run(),indent=1)+'\n',encoding='utf8')

