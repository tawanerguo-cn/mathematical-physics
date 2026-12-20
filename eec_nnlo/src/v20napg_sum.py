"""Mellin jets of fully reduced FAf PG recoil angular integrals."""
from v20napg_fan import charts
from v20ab_fastmom import nodes,contract,det
from pathlib import Path
from functools import lru_cache
import numpy as np
import ctypes as ct,os,subprocess,json,time,math
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT/'build/v20napg'
def gen():
    from v20napg import reduced,A,B,m,W,r,T,value
    s=['struct item { int q; unsigned char a,b,m,w,h;};',
       'struct row { int k,l,n,length,den; unsigned char p[7];};']
    def array(name,data,kind):
        s.append('const '+kind+' '+name+'[]={'+','.join(data)+'};')
    terms=[];tab=[]
    for (k,l,n),(p,d)in sorted(reduced().items()):
        p=value(p,6,1-r);d=value(d,6,1-r)
        den,ps=d.factor()
        power=[0]*7
        for v,a in ps:power[[A,B,m,W,r,B+m,B+W].index(v)]=int(a)
        g=math.lcm(*(int(c.denominator)for m0,c in p.terms()))
        for ij,c in (p*g).terms():
            assert c.denominator==1 and not any(ij[:2]) and max(ij)<=12
            terms.append('{'+','.join(map(str,[c,*ij[2:]]))+'}')
        assert den.denominator==1 and max(power)<=12
        tab.append('{'+','.join(map(str,[k,l+1,n,len(p),g*den]))+',{'+','.join(map(str,power))+'}}')
    array('terms',terms,'item')
    array('tab',tab,'row')
    print('angular table',len(terms),len(tab),flush=True)
    return '\n'.join(s)
@lru_cache(None)
def bind(quad=True):
    BUILD.mkdir(parents=True,exist_ok=True)
    from hashlib import sha256
    src=ROOT/'src/v20napg.cpp'
    stamp=sha256(b''.join(p.read_bytes()for p in (src,ROOT/'src/v20napg.py',Path(__file__)))).hexdigest()[:12]
    path=BUILD/(('q'if quad else'l')+stamp)
    dll=path.with_suffix('.dll' if os.name=='nt' else'.so')
    if not dll.exists():
        cpp=path.with_suffix('.cpp')
        cpp.write_text(src.read_text(encoding='utf-8-sig').replace('// TABLES',gen()),encoding='utf8')
        subprocess.run(['g++','-std=gnu++17','-O3','-fno-fast-math','-shared',str(cpp),'-o',str(dll),'-lquadmath']+
              (['-DQUAD']if quad else[])+([]if os.name=='nt'else['-fPIC']),check=True)
    f=(ct.CDLL(str(dll),winmode=0) if os.name=='nt'else ct.CDLL(str(dll))).batch
    v=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int,v,v,v]
    f.restype=None
    return f
def raw(data,rates,quad=True):
    data=np.ascontiguousarray(data,dtype=float)
    assert data.shape[1:]==(6,)
    out=np.empty((len(data),5))
    rate=np.ascontiguousarray(np.vstack([np.max(rates,axis=0),rates]),dtype=float)
    if quad=='mixed':
        bind(False)(len(data),data,rate,out)
        A,B,m,W,h,r=data.T
        # Use software binary128 to protect cancellation of the y^-4 moments.
        ix=(h<2.5e-4)|(W<3e-7)|((W<2e-5)&(m<1e-4))
        if np.any(ix):out[ix]=raw(data[ix],rates,True)
    else:bind(quad)(len(data),data,rate,out)
    if not np.isfinite(out).all():raise ArithmeticError(data[np.nonzero(~np.isfinite(out).all(1))[0][0]])
    return out
def density(z,e,eta,quad=True):
    M=np.array(e['M'],int);b=e['bits']
    I,T,H=np.prod(eta[:,None,:]**M[:,:,None],axis=0)
    alpha=np.sqrt(1-z)/(1+np.sqrt(1-z));U=alpha*I
    t,s=(1/(1+T),T/(1+T))if b[1]else(T/(1+T),1/(1+T))
    h,r=(1/(1+H),H/(1+H))if b[2]else(H/(1+H),1/(1+H))
    du=1-z+z*U;X=U/du;Y=1-U;g=z*X*Y
    d=1-g;W=t*t*g;A=t*X*(1-z*t*Y);B=t*Y*(1-z*t*X)
    if e['swap']:A,B=B,A
    m=s*(1-g*t);u=h*m
    data=np.stack([A,B,m,W,h,r],axis=1)
    stats=raw(data,np.asarray(e['chi']).T,quad)
    J=det(e['M'])*I*T*H/np.prod(eta,axis=0)
    factor=J*alpha*t*d*(t*t*X*Y)**2*m*r/(du*(1+T)**2*(1+H)**2)
    return u,factor*stats[:,0],factor*stats[:,1:4].T,np.max(stats[:,4])
def evaluate(z,n,scale=1,power=1,quad=True,select=None):
    start=time.time()
    idx=np.array([a.ravel()for a in np.meshgrid(*([np.arange(n)]*3),indexing='ij')])
    deg=np.broadcast_to(power,(3,));sc=np.broadcast_to(scale,(3,))[:,None]
    x=nodes(n)
    den=sc+(1-sc)*x
    eta=(x/den)**deg[:,None]
    jac=deg[:,None]*sc/den*eta/x
    pref=np.prod(np.take_along_axis(jac,idx,1),axis=0)
    ans=[];v=x[idx];stats=[]
    for j,e in enumerate(charts()):
        if select is not None and j not in select:continue
        u,F,A,stat=density(z,e,np.take_along_axis(eta,idx,1),quad)
        part=contract(v,idx,pref,deg,e['mass'],u,F,A,n)
        stats.append(float(stat))
        ans.append(part)
    return dict(z=z,n=n,scale=scale,power=power,quad=quad,total=np.sum(ans,axis=0).tolist(),seconds=time.time()-start,
                parts=np.array(ans).tolist(),maxchi=stats)
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        if not arg.isdigit():continue
        n=int(arg)
        q='mixed'if '--mixed'in sys.argv else '--long'not in sys.argv
        v=evaluate(.5,n,(1.9 if n%2 else 1.62)if q=='mixed'else 1.16,quad=q)
        print(n,v['total'],v['seconds'],flush=True)
        path=ROOT/f'results/v20napg_{n}{"m" if q=="mixed" else "q" if q else "l"}.json'
        path.write_text(json.dumps(v,indent=1)+'\n',encoding='utf-8')

