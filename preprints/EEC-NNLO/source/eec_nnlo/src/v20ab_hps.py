"""Finite sums for the mixed virtual H_PS. The only endpoint subtraction is in the
mass chart (w,v)->0. The spin and ring integrals are already algebraic.
"""
from v20ab_hpstab import table,order,det,ROOT
from v20ab_hpp import grid,ctx
import ctypes as ct
import os,subprocess,json,time,math
from functools import lru_cache
import numpy as np
from scipy.special import spence

@lru_cache(None)
def compiler():
    src=ROOT/'src/v20ab_hps_poly.cpp'
    lib=ROOT/'build'/('v20ab_hps_poly'+('.dll' if os.name=='nt' else '.so'))
    if not lib.exists() or lib.stat().st_mtime<src.stat().st_mtime:
        subprocess.run(['g++','-std=gnu++17','-O2','-fno-fast-math','-shared',str(src),'-o',str(lib),'-lquadmath']+
                      ([] if os.name=='nt' else ['-fPIC']),check=True)
    f=(ct.CDLL(str(lib),winmode=0) if os.name=='nt' else ct.CDLL(str(lib))).contract3
    i=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    v=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,ct.c_int,v,i,ct.c_int,i,ct.POINTER(ct.c_char_p),i,ct.c_char_p,v]
    f.restype=None
    return f

def poly(axis,M,terms,scale,quad):
    n=axis.shape[1]
    coef=(ct.c_char_p*len(terms))(*(str(u[-1]).encode() for u in terms))
    I=np.array([u[:3] for u in terms],np.int32)
    shift=I.sum(1,dtype=np.int32)
    E=I@np.array(M,np.int32).T
    r=E.max(0)+1
    p=np.argsort(-r)
    E=np.ascontiguousarray(E[:,p])
    D=np.ascontiguousarray(r[p])
    offset=(E[:,0]*D[1]+E[:,1])*D[2]+E[:,2]
    y=np.empty((n,n,n))
    compiler()(int(quad),n,np.ascontiguousarray(axis[p]),D,len(I),offset,coef,shift,str(scale).encode(),y)
    return y.transpose(*np.argsort(p))

def mul(f,g):
    ret={}
    for a,v in f.items():
        for b,w in g.items():
            c=tuple(sorted(a+b))
            ret[c]=ret.get(c,0)+v*w
    return ret

def add(h,f,weight=1.):
    for i,v in f.items():h[i]=h.get(i,0)+weight*v
    return h

def value(f,l):
    return sum(v*math.prod(l[i] for i in a) if a else v for a,v in f.items())

def chart(z,c,j,axis,data,quad=False,point=False,raw=None):
    b=c['corner']
    M=c['charts'][j]
    poles=[k for k,u in enumerate(M) if b[:2]==[0,0] and u==[1,1,0]]
    assert len(poles)<=1
    pole=poles[0] if poles else -1
    n=len(axis[0])
    par=[axis[i].reshape(tuple(n if i==k else 1 for k in range(3))) for i in range(3)]
    logp=[np.log(a) for a in par] if raw is None else [
          np.log(raw[i]).reshape(tuple(n if i==k else 1 for k in range(3))) for i in range(3)]
    off=[math.prod(p**u[i] for p,u in zip(par,M))/2 for i in range(3)]
    w,v,t=[1-x if h else x for x,h in zip(off,b)]
    ow,ov,s=[x if h else 1-x for x,h in zip(off,b)]
    g=w*v
    d=ow+w*ov
    R=s+t*d
    A=w+z*ow*ov
    B=ow*(1-z+z*v)
    D=s+t*B
    m=(1-z)*w+z*v
    av=g*D+s*ov*(z+(1-z)*w)
    bv=B+s*g
    beta=B*(1-t*t*g)+s*s*g
    y=s*D+t*B*R
    atoms=dict(t=t,s=s,R=R,D=D,d=d,M=m,A=A,a=av,b=bv,beta=beta,y=y)
    X=s*R/D
    a=t*av/D;h=t*bv/D
    u=g*t*t
    S=s*R
    jac=det(M)*math.prod(off)/math.prod(par)
    base=2*d*g*jac
    if pole>=0:base*=par[pole]
    C=[]
    k=sum(x*(4>>i) for i,x in enumerate(b))
    for col in data:
        num=poly(axis,M,col['polys'][k],col['scale'],quad)
        den=np.ones_like(base)
        for name,exp in col['den'].items():
            if exp:den*=atoms[name]**exp
        C.append(num*base/den)
    def powers(name):return np.array([order(c['powers'][name],v) for v in M],int)
    def lg(x,v):
        p={():np.log(x)}
        for i,a in enumerate(v):
            if a:
                p[i,]=int(a)
                p[()]=p[()]-a*logp[i]
        return p
    vx=powers('s')+powers('R')-powers('D')
    vt=powers('t');vg=powers('w')+powers('v')
    vu=vg+2*vt
    va=vt+powers('a')-powers('D');vb=vt+powers('b')-powers('D')
    La=lg(a,va);Lb=lg(h,vb);Lu=lg(u,vu)
    Ls=lg(s,powers('s'));LR=lg(R,powers('R'));LS=lg(S,powers('s')+powers('R'))
    out={():C[0]}
    for m0,L in zip(C[1:5],[La,Lb,LS,Lu]):add(out,L,m0)
    def li(c,x,y,p,q):
        assert np.min(p)>=0 and np.min(q)>=0
        if np.any(q):
            assert not np.any(p)
            add(out,mul(lg(x,p),lg(y,q)),-c)
            val=np.pi**2/6-spence(x)
        else:val=spence(y)
        out[()]=out[()]+c*val
    # Three-mass triangle.
    li(2*C[5],t,s,vt,powers('s'))
    li(-2*C[5],g*t,R,vg+vt,powers('R'))
    add(out,mul(Lu,add(dict(Ls),LR,-1)),C[5])
    # Two finite boxes.
    li(C[6],y/D,a,powers('y')-powers('D'),va)
    li(-C[6],t*X*A/a,u/a,vt+vx+powers('A')-va,vu-va)
    li(C[7],X,h,vx,vb)
    li(-C[7],t*beta/D/h,u/h,vt+powers('beta')-powers('D')-vb,vu-vb)
    add(out,mul(add(dict(La),Lu,-.5),LS),C[6])
    add(out,mul(add(dict(Lb),Lu,-.5),LS),C[7])
    if point:
        ring=value(out,logp)*g*D**3/(2*d*(s*R)**2*jac)
        if pole>=0:ring/=par[pole]
        return ring.item(),[p.item() for p in (w,v,t)]
    return out,pole,Lu

def integrate(f,pole,Lu,weights):
    n=weights.shape[1]
    def I(f,mode=None):
        ans=0
        for code,a in f.items():
            w=[]
            for i in range(3):
                power=code.count(i)
                if i==pole:
                    if mode=='end':assert not power
                    power=6 if mode=='end' else 4+power
                w.append(weights[power,i])
            ans+=np.sum(a*w[0][:,None,None]*w[1][None,:,None]*w[2],dtype=np.longdouble)
        return ans
    if pole<0:return [0.,0.,float(I(f))]
    L=dict(Lu)
    assert L.pop((pole,))==2
    f0={};f1={}
    for code,v in f.items():
        s=code.count(pole)
        if s==0:f0[code]=v
        elif s==1:f1[tuple(i for i in code if i!=pole)]=v
        else:assert np.all(v==0)
    # Mellin FP. For the numerator linear in log lambda, only the double
    # pole, simple pole and the finite part of exp(nu log U) can contribute.
    E=lambda v:I(v,'end')
    fL=mul(f1,L)
    return list(map(float,[-E(f1)/4,E(f0)/2-E(fL)/4,I(f)+E(mul(f0,L))/2-E(mul(fL,L))/8]))

def load_data(z):
    root=table(z)
    data=[json.loads((root/f'p{i}.json').read_text(encoding='utf-8')) for i in range(8)]
    fan=json.loads((ROOT/'results/v20ab_hpsfan.json').read_text(encoding='utf-8'))
    return data,fan
def map_chart(z,c,M,base,power,squared=False):
    i,j=(0,1) if z<.5 else (1,0)
    h=max(z/(1-z),(1-z)/z)**(power/2 if squared else power)
    scales=[]
    for v in M:
        narrow=not c['corner'][i] and v[i] and (c['corner'][j] or v[i]>v[j])
        scales.append(h if narrow else 1.)
    k=np.array(scales)[:,None]
    d=k+(1-k)*base
    degree=np.where(k!=1,2,1) if squared else np.ones_like(k)
    return (base/d)**degree,degree*(base/d)**(degree-1)*k/d**2,scales,degree

def run(z,n,quad=False,verbose=False,power=.5,squared=False,restrict=None):
    st=time.time()
    data,fan=load_data(z)
    with ctx.workdps(50):
        rows=grid(n)
        axis=np.array([[float(x) for x,_ in rows]]*3)
        W=np.asarray([[float(c) for c in v] for _,v in rows]).T
        weights=np.repeat(W[:,None,:],3,axis=1)
    out=[]
    for c in fan:
        for j,M in enumerate(c['charts']):
            if restrict and (tuple(c['corner']),j) not in restrict:continue
            mapped,jac,scales,degree=map_chart(float(z),c,M,axis,power,squared)
            f,k,l=chart(float(z),c,j,mapped,data,quad,raw=axis**degree)
            if k>=0:assert scales[k]==1.
            pw=np.array([0,1,2,3,0,0,0])[:,None,None]
            v=integrate(f,k,l,weights*jac[None,:,:]*degree[None,:,:]**pw)
            assert np.isfinite(v).all()
            out.append(dict(corner=c['corner'],M=M,scales=scales,coeffs=v))
            if verbose:print(len(out),v,time.time()-st,flush=True)
    ans=np.sum([r['coeffs'] for r in out],axis=0).tolist()
    return dict(z=float(z),n=n,quad_poly=quad,squared=squared,power=power,coeffs=ans,charts=out,elapsed=time.time()-st)
if __name__=='__main__':
    import sys
    z=sys.argv[1];n=int(sys.argv[2]);quad='--quad' in sys.argv
    sq='--squared' in sys.argv
    out=run(z,n,quad,'--verbose' in sys.argv,squared=sq)
    print(out['coeffs'],out['elapsed'],flush=True)
    (ROOT/'results'/('v20ab_hps_'+str(float(z))+'_'+str(n)+('_q' if quad else '')+('_sq' if sq else '')+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
