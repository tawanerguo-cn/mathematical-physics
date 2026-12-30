"""Two-particle cut of the vector singlet box. GLUON-GLUON detectors only.
Q=1, dz, a=alpha_s/(2pi), kappa stripped. See derivations/si3cut.md.
"""
import numpy as np
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
import singlet_box_mc as old
from singlet_rv import angles

ROOT=Path(__file__).resolve().parents[1]
spec=spec_from_file_location('_si3disc',ROOT/'src/singlet_box.py')
cut=module_from_spec(spec)
spec.loader.exec_module(cut)
def triangle(v,s,w):
    d=np.sqrt((w-v-s)**2-4*v*s)
    return 2*np.arctanh(d/(w+s-v))/d
def easy(t,u,v,w):
    return np.log1p(-v/t)+np.log1p(-v/u)-np.log1p(-v*w/(t*u))
def hard(s,t,v,w,I):
    return np.log1p(-v/t)-np.log(s/w)/2+((s-v-w)/2+v*w/t)*I
def ppsub(k,flip=False):
    if flip:return 0
    a,h=k.a,k.h
    t,v=k.t(1,2,3),k.s[1,2]
    return (-a[1,2]*h(5,3,1)**2/(v-t)**2-
            a[5,2]*h(5,3,1)/(v-t))/(a[5,6]*a[3,4]**2)
def pps(k,box):
    a,b=k.a,k.b
    t=k.t(1,2,3)
    v=k.s[1,2]
    d=a[1,2]*a[5,6]
    r=a[3,4]
    return (-a[2,3]*a[2,4]*a[3,5]*a[4,5]*box/(d*r**4)
          +(a[2,4]*a[3,5]+a[2,3]*a[4,5])/(d*r**3)*k.aa(5,3,1,2)/(v-t)
          -ppsub(k))
def pm_inner(k,I):
    a,b,h=k.a,k.b,k.h
    t,u=k.t(1,2,3),k.t(1,2,4)
    v,s,w=k.s[1,2],k.s[3,4],k.s[5,6]
    d12,d56=v-s-w,w-v-s
    D=d56*d56-4*v*s
    H=h(3,(1,2),4)
    R=h(4,(1,2),3)
    U=a[2,5]*t+k.aa(2,1,6,5)
    A=2*b[1,2]*h(2,3,6)/(b[5,6]*H**2)*(
          -h(3,(1,2),6)*h(2,(1,3),4)/H/(v-t)
          +h(2,3,6)*(1-v/(v-t)/2)/(v-t))
    B=(3*d56*h(2,(3,4),1)*h(5,(3,4),6)*R/(H*D**2)
          +2*h(3,2,1)*b[4,6]*(t-u)*U/(H**3*D)
          -(2*h(2,3,6)*(t-u)+d12*U/a[5,6])*h(5,2,1)/(H**2*D)
          +(a[1,2]*b[1,6]**2/b[5,6]+b[1,2]*a[2,5]**2/a[5,6]-2*a[2,5]*b[1,6])*R/(2*H*D))
    return np.where(v<w,A-B,0),-b[1,3]*a[4,5]*h(2,(1,3),6)*I/(2*t*H)
def pm_half(k,I):
    a,b,h=k.a,k.b,k.h
    t,u=k.t(1,2,3),k.t(1,2,4)
    v,s,w=k.s[1,2],k.s[3,4],k.s[5,6]
    d34=s-v-w
    D=d34*d34-4*v*w
    H=h(3,(1,2),4)
    R=h(4,(1,2),3)
    X=a[2,3]*b[4,6]
    Y=a[1,2]*b[5,6]
    B=hard(s,t,v,w,I)
    A=-2*X*h(3,(1,2),6)*h(2,(5,6),4)*t*B/(Y*H**4)
    C=(2*X*(b[1,2]*a[5,6]*X-h(5,(2,4),1)*H)*R*(t-u)/(H**3*D)
       -3*(s*d34*h(2,(3,4),1)*h(5,(3,4),6)/D-h(2,3,1)*h(5,4,6)
                     -h(2,4,1)*h(5,3,6))*R/(H*D)
       -b[1,4]*a[3,5]*X*R**2/(H**2*D)-b[1,3]*a[4,5]*a[2,4]*b[3,6]/D)*I
    S1,F1=pm_inner(k,I)
    S2,F2=pm_inner(k.relabel(cut.FLIP3,True),I)
    return A+C+S1+S2,-h(2,(1,3),6)**2*B/(Y*H**2)+F1+F2
cut.triangle=triangle;cut.pp_s=pps;cut.pm_half=pm_half;cut.easy=easy;cut.mp=np

def solve(p, detail=False):
    k=object.__new__(cut.K)
    k.a,k.b,k.s=({(i+1,j+1):m[i,j] for i in range(6) for j in range(6)}
                 for m in angles(p))
    h=[]
    for hel in ('++','--','+-','-+'):
        h.append((cut.F(k,hel).conj()*old.box.F(k,hel)).real.reshape(-1,6).sum(axis=-1)/16)
    return np.array(h) if detail else sum(h)

def sample(x,y,z,vec):
    g=np.stack((x,0*x,0*x,x),axis=1)/2
    h=np.stack((y,2*y*np.sqrt(z*(1-z)),0*y,y*(1-2*z)),axis=1)/2
    k=np.array([1.,0.,0.,0.])-g-h
    U=np.sqrt(1-x-y+x*y*z)
    kg=k[:,1:]
    r=(kg*vec).sum(axis=1)
    p1=np.column_stack([k[:,0]+r,vec*U[:,None]+kg*(1+r/(U+k[:,0]))[:,None]])/2
    return np.stack([p1,k-p1,g,h],axis=1)
def sphere(x,y,z,detail=False):
    x,y,z=map(np.atleast_1d,(x,y,z))
    v=np.tile(np.eye(3),(len(x),1))
    p=sample(np.repeat(x,3),np.repeat(y,3),np.repeat(z,3),v)
    a=solve(p,detail)
    return a.reshape(a.shape[:-1]+(-1,3)).mean(axis=-1)

def bilinear(x,y,z,a,b,k0=cut,bar=False):
    # SL2 gauge with g3=(1,0) x (x,0), g4=(1,1) x (y*(1-z),y*z).
    # 2 by 2 spinors need not be physical complex conjugates.
    L=[(1,0),(0,1),(1,0),(1,1),(1,0),(0,1)]
    R=[(1-x-y*(1-z),-y*z),(-y*(1-z),1-y*z),(x,0),(y*(1-z),y*z),(-1,0),(0,-1)]
    for i,r in [(0,a),(4,b)]:
        if r==1:
            L[i],L[i+1]=L[i+1],L[i]
            R[i],R[i+1]=R[i+1],R[i]
        if r==2:
            L[i],L[i+1]=(1,-1),(1,1)
            A,B=R[i],R[i+1]
            R[i],R[i+1]=tuple((s-t)/2 for s,t in zip(A,B)),tuple((s+t)/2 for s,t in zip(A,B))
    def det(v,u):
        return v[0]*u[1]-v[1]*u[0]
    k=object.__new__(k0.K)
    k.a={(i+1,j+1):det(A,B) for i,A in enumerate(L) for j,B in enumerate(L)}
    k.b={(i+1,j+1):-det(A,B) for i,A in enumerate(R) for j,B in enumerate(R)}
    k.s={ij:-v*k.b[ij] for ij,v in k.a.items()}
    return k.relabel((1,2,3,4,5,6),True) if bar else k

c=np.array([-1.,1.,2.])
T=np.diag([1.,1.,0.])+np.outer(c,c)/2
def qform(x,y,z,detail=False):
    ans=[]
    for hel in ('++','--','+-','-+'):
        F=np.array([[old.box.F(bilinear(x,y,z,a,b,old.box),hel) for b in range(3)] for a in range(3)])
        G=np.array([[cut.F(bilinear(x,y,z,a,b,cut,True),hel) for b in range(3)] for a in range(3)])
        ans.append(np.einsum('ij...,kl...,ik,jl->...',F,G,T,T)/8)
    return np.array(ans) if detail else sum(ans)
