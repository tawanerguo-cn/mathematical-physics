"""Endpoint-sensitive Mellin tests. Independent fixed-angle quadrature of deterministic terms."""
import numpy as np
import mpmath as mp
import csv,json,time,math,subprocess
from scipy.special import roots_legendre
from abrr_tree import ROOT
from abrr_virt_check import transition
from amplitude_qqg import stripped
from ab_secondary import components
import exch,nlo
N=np.array([2,3,4,5,6,8,10,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048],dtype=float)
D=ROOT/'results'
def weight(z):
    # z in [0,1]. returns W_N=(1-z)^N-(1-z), z^N-z
    x=np.asarray(z,dtype=float).reshape(-1,1)
    with np.errstate(divide='ignore'):
        return np.hstack([(1-x)*np.expm1(np.log1p(-x)*(N-1)),x*np.expm1(np.log(x)*(N-1))])
def born(z,order):
    t,w=roots_legendre(order)
    t=(1+t)/2;w=w/2*30*t**2*(1-t)**2
    x=t**3*(10-15*t+6*t**2)
    v=(1-t)**3*(10-15*(1-t)+6*(1-t)**2)
    c=v+(1-z)*x
    J=w*x*x*v*v/(2*c**3)
    A=(1-z)*x/c;B=z*x*v/c
    res=0
    for a,S,m in [(A,B,1),(B,A,2)]:
        T=v/a+a/v+2*S/(v*a)
        h=transition(S,a,v)
        w=np.log(S);l=np.log(a*v)
        e=w*np.pi**2/6+146*w/27+8*l/3-7*np.pi**2/18+37*1.2020569031595943/9-5867/324-h*l/3
        res+=np.array([np.sum(m*J*T*e),np.sum(m*J*T*(1.5+h))])
    return res
def node(z,m):
    a=str(z)
    cat=-8*(stripped(a,channel='E20',nmax=84,unsafe_endpoint=True)+stripped(a,channel='E11',nmax=84,unsafe_endpoint=True))
    E,H=born(z,m)
    return [float(components(a,14)['subtotal']),float(cat)+E,2*(float(nlo.components(a)[0]+2*nlo.identical(a))-H)]
def run(n,k,m):
    z,w=roots_legendre(n)
    z=(1+z)/2;w=w/2
    mp.mp.dps=36
    exch.build()
    lines=subprocess.check_output([str(exch.BIN),str(k),'5'],input=''.join(f'{a:.18g}\n' for a in z),text=True)
    X=np.array([float(r.split()[3]) for r in lines.splitlines()])
    vals=[]
    start=time.time()
    for i,v in enumerate(z):
        vals.append(node(v,m))
        if i%20==0:print(i,v,'seconds',time.time()-start,flush=True)
    cols=['V','D3','F0','minus2X']
    A=np.column_stack([vals,-2*X])
    W=weight(z)
    un=A.T@(w[:,None]*W)
    ref=list(csv.DictReader((D/'EEC_CF2Tnf_moments.csv').open()))
    def moment(j):return np.array([float(ref[j][q]) for q in cols])
    w0=6*z*(1-z)
    g=[A.T@(w*w0*z**j) for j in range(3)]
    diff=[a-moment(j) for j,a in enumerate(g)]
    corr0=np.r_[N-1,np.ones_like(N)]/6
    corr1=np.r_[np.ones_like(N),N-1]/6
    ans=un+np.outer(diff[0]-diff[1],corr0)+np.outer(diff[1],corr1)
    print(n,'bare changes in reference',diff)
    print(n,'at 32 256 2048',ans[:,[10,16,22,33,39,45]],flush=True)
    out=dict(n=n,k=k,m=m,columns=cols,N=N.tolist(),z=z.tolist(),d=A.tolist(),discrepancy=[x.tolist() for x in diff],bare=un.tolist(),result=ans.tolist())
    (D/('audit3_gl%d.json'%n)).write_text(json.dumps(out,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':
    for arg in [(84,19,112),(140,25,176),(216,28,240)]:run(*arg)
