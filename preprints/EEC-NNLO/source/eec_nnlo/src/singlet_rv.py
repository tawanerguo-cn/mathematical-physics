"""qqQQ finite different-current loop projection, vectorized over four-body events.
Convention D. Dixon et al. hep-ph/9708239 2.10-11, 2.15-16 & Sec. 12.
Arithmetic formulas for F imported from GPL-3.0-or-later MCFM 10.3.1.
"""
from pathlib import Path
import hashlib, ast, re
import numpy as np
from scipy.special import spence
from functools import lru_cache
import singlet_born as born
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def source(kind):
    raw=(ROOT/'refs/mcfm/Wbb'/('f'+kind+'.f')).read_bytes()
    check={'pp':'b495f53fb10e46d79e298d8c24899743db729382d54070e6beb0a66a92658783','pm':'75ae4926e1e7990ef025f1e1ebea456abc65c4ccec6138925107775220f4ba5d'}
    assert hashlib.sha256(raw).hexdigest()==check[kind]
    lines=[]
    for row in raw.decode().splitlines():
        if len(row)<7 or row[0]!=' ':continue
        st=row[6:].strip().lower()
        if row[5]==' ':lines.append(st)
        else:lines[-1]+=st
    out=[]
    for line in lines:
        if not re.match(r'^(s[0-9]+|t0)\s*=',line):continue
        var,expr=line.replace(' ','').replace('cone','1').split('=')
        expr=re.sub('j([1-6])',r'\1',expr)
        expr=re.sub(r'(s|za|zb)\(([1-6]),([1-6])\)',r'\1[\2,\3]',expr)
        tree=ast.parse(expr,mode='eval')
        for node in ast.walk(tree):
            assert isinstance(node,(ast.Expression,ast.Name,ast.Load,ast.Call,ast.UnaryOp,ast.USub,ast.UAdd,ast.BinOp,ast.Div,ast.Pow,ast.Add,ast.Sub,ast.Mult,ast.Subscript,ast.Tuple,ast.Constant)),type(node)
        out.append((var,compile(tree,'MCFM/'+kind,'eval')))
    assert out[-1][0]=='t0'
    return out

def tri(a,b,s):
    x=a/s;y=b/s
    h=np.sqrt((1-x-y)**2-4*x*y)
    k=2/(1-x-y+h);u=k*x;v=k*y
    return -(2*(spence(1+u)+spence(1+v))+np.log(u)*np.log(v)+np.log(y/x)*(np.log1p(v)-np.log1p(u))+np.pi**2/3)/(h*s)

def L0(a,b):
    r=a/b;u=1-r
    return np.where(abs(u)<1.e-5,-1-u/2-u*u/3,np.log(r)/u)
def L1(a,b):
    r=a/b;u=1-r
    return np.where(abs(u)<1.e-4,-.5-u/3-u*u/4-u**3/5,(L0(a,b)+1)/u)
def box(s,t,a,b):
    return -spence(a/t)-spence(b/t)-np.log(s/t)**2/2+np.log(s/a)*np.log(s/b)/2
def boxfull(s,t,a,b):
    return box(s,t,a,b)+((s-a-b)/2+a*b/t)*tri(s,a,b)
def primitive(q,st,loop=True):
    za,zb,s=q
    t=lambda i,j,k:s[i,j]+s[j,k]+s[i,k]
    i,j=(2,3) if st=='pp' else (3,2)
    tree=(zb[1,i]*za[5,4]*(za[j,1]*zb[1,6]+za[j,i]*zb[i,6])/t(1,2,3)
       +za[j,4]*zb[6,1]*(za[5,j]*zb[j,i]+za[5,4]*zb[4,i])/t(2,3,4))/(s[2,3]*s[5,6])
    if i==3:tree=-tree
    if not loop:return tree,0
    env=dict(za=za,zb=zb,s=s,t=t,l0=L0,l1=L1,lnrat=lambda x,y:np.log(x/y),i3m=tri,
          lsm1=lambda a,b,c,d:spence(a/b)+spence(c/d)+np.log(a/b)*np.log(c/d)-np.pi**2/6,
          lsm1_2mh=boxfull,lsm1_2mht=box)
    for v,f in source(st):env[v]=eval(f,{'__builtins__':{}},env)
    return tree,env['t0']

def angles(p,axes=np.eye(3)):
    # outgoing anti-lepton, lepton momenta, negative energy
    k=np.column_stack([np.ones(3),axes])/2
    l=k.copy(); l[:,1:]*=-1
    z=np.vstack([k,l])
    a=np.concatenate([np.repeat(p,6,axis=0),np.broadcast_to(np.stack([z,np.roll(z,3,axis=0)],axis=1),(len(p),6,2,4)).reshape(-1,2,4)],1)
    E,x,y,u=a.transpose(2,1,0)
    w=np.sqrt(E+abs(u))
    l1=np.where(u>=0,w,(x-1j*y)/w)
    l2=np.where(u>=0,(x+1j*y)/w,w)
    za=l1[:,None]*l2[None,:]-l2[:,None]*l1[None,:]
    zb=-za.conj()
    za[4:]*=1j;za[:,4:]*=1j;zb[4:]*=1j;zb[:,4:]*=1j
    return za,zb,(-za*zb).real
def partial(q,order,loop=True):
    def make(idx,parity=False):
        a,b,s=q
        ind=np.ix_([0]+list(idx),[0]+list(idx))
        return (b[ind],a[ind],s[ind]) if parity else (a[ind],b[ind],s[ind])
    i,j,k,l=order
    def avg(u):return u.real.reshape(-1,6).sum(axis=-1)
    af=make([i,l,k,j,4,5])
    u=v=0
    for st in ['pp','pm']:
        flip=st=='pp'
        ah=make([k,j,i,l,5,4] if flip else [k,j,i,l,4,5],flip)
        f,F=primitive(af,st,loop)
        h,H=primitive(ah,st,loop)
        u+=avg(f*h.conj())
        if loop:v+=avg(F*h.conj()+f*H.conj())
    return u,v

def sym(p,axes=np.eye(3)):
    p=np.asarray(p).reshape(-1,4,4)
    q=angles(p,axes)
    s=q[2][:,:,::6]
    a,b,c,d,e,f=(s[i,j] for i in range(4) for j in range(i+1,4))
    g=born.Gs(a,b,c,d,e,f)
    ref=0
    for idx in ((0,1,2,3),(1,0,2,3),(0,1,3,2),(1,0,3,2)):
        v,w=partial(q,idx)
        ref+=w/4
    # Pole and finite projection of RV alone and combined with the integrated real soft subtraction.
    L=np.log(b*e/(c*d))
    Dlog2=np.log(b)**2+np.log(e)**2-np.log(c)**2-np.log(d)**2
    V=g*Dlog2/32+ref/16
    E=2*p[:,:,0]
    def one(i,j):
        z=s[i,j]/(E[:,i]*E[:,j])
        return np.log(z)**2+2*spence(z)
    integ=g/32*(22*L/3-one(0,2)-one(1,3)+one(0,3)+one(1,2))
    return dict(tree=g, pole=-g*L/16, F=ref/16, RV4D=V, integrated4D=integ, matched=V+integ)
if __name__=='__main__':
    p=np.array([born.sample(i) for i in range(4)])
    q=angles(p)
    print(partial(q,(0,1,2,3)))
    print(sym(p))
