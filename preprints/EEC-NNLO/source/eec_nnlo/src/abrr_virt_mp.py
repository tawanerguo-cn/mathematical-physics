"""Stress test and arbitrary precision scalar backend for the BDKW finite insertion.
Reuses the SHA-pinned fsl arithmetic, implements all special functions with mpmath.
"""
from abrr_virt import source,bdk,ROOT
from mpmath import mp
import numpy as np
import json
from functools import lru_cache

def phase(s,u,ct,mu,phi):
    """S=s12, u=s34, followed by cos theta, cos theta*, phi*. Inputs at working precision."""
    S,u,c,m,w=map(mp.mpf,(s,u,ct,mu,phi))
    E=(1+u-S)/2
    k=mp.sqrt(E**2-u)
    x=mp.sqrt(S*(1-c*c))
    b=mp.sqrt(u*(1-m*m))
    y=b*mp.cos(w)
    z=b*mp.sin(w)
    return mp.matrix([[1-E-k*c,x,0,(1-E)*c-k],
                      [1-E+k*c,-x,0,-(1-E)*c-k],
                      [E+k*m,y,z,k+E*m],
                      [E-k*m,-y,-z,k-E*m]])/2

def amplitude(p):
    """Input a 4x4 mpmath matrix of four positive-energy null vectors, total momentum (1,0,0,0)."""
    def spin(v):
        E,x,y,z=v
        m=mp.sqrt(E+abs(z))
        return (m,(x+mp.j*y)/m) if z>=0 else ((x-mp.j*y)/m,m)
    quarks=[spin(p[i,:].T) for i in range(4)]
    leptons=[spin([mp.mpf('.5')]+[mp.mpf(s)/2*(i==j) for i in range(3)]) for s in [1,-1] for j in range(3)]
    @lru_cache(None)
    def dilog(x):return mp.polylog(2,x)
    def L0(a,b):return mp.log(a/b)/(1-a/b)
    def L1(a,b):return (1+L0(a,b))/(1-a/b)
    @lru_cache(None)
    def tri(a,b,s):
        x=a/s;y=b/s
        h=mp.sqrt((1-x-y)**2-4*x*y)
        k=2/(1-x-y+h);u=k*x;v=k*y
        return -(2*(dilog(-u)+dilog(-v))+mp.log(u)*mp.log(v)+mp.log(y/x)*(mp.log1p(v)-mp.log1p(u))+mp.pi**2/3)/(h*s)
    B=H=mp.mpf(0)
    for j in [2,3]:
        for ell in range(6):
            spinors=[quarks[j],quarks[5-j],*quarks[:2],leptons[ell],leptons[(ell+3)%6]]
            za={};zb={};s={}
            for i,(a,b) in enumerate(spinors,1):
                for k,(c,d) in enumerate(spinors,1):
                    v=a*d-b*c
                    ph=mp.j**((i>4)+(k>4))
                    za[i,k]=v*ph
                    zb[i,k]=-mp.conj(v)*ph
                    s[i,k]=mp.re(-za[i,k]*zb[i,k])
            t=lambda i,k,l:s[i,k]+s[k,l]+s[i,l]
            T=(-za[4,5]*zb[1,3]*(-za[1,2]*zb[1,6]+za[2,3]*zb[3,6])/t(1,2,3)
                +za[2,4]*(za[2,5]*zb[1,2]+za[4,5]*zb[1,4])*zb[3,6]/t(1,2,4))/(s[1,2]*s[5,6])
            tr=tri(s[1,2],s[3,4],s[5,6])
            def full(a,b,c,d):
                return (-dilog(1-c/b)-dilog(1-d/b)-mp.log(a/b)**2/2+mp.log(a/c)*mp.log(a/d)/2
                   +((a-c-d)/2+c*d/b)*tr)
            env=dict(za=za,zb=zb,s=s,t=t,l0=L0,l1=L1,lnrat=lambda x,y:mp.log(x/y),i3m=lambda *_:tr,lsm1_2mh=full)
            for ii,fn in source():env[ii]=eval(fn,{'__builtins__':{}},env)
            B+=abs(T)**2
            H+=2*mp.re(mp.conj(T)*env['t0'])-abs(T)**2
    return 8*B,8*H

def point(h,regime):
    h=mp.mpf(h)
    if regime=='Gram':
        u=mp.mpf('.09')
        w=(1-mp.sqrt(u))**2-h
        c=mp.mpf('.24')
    elif regime=='small_u':
        u=h;w=mp.mpf('.28');c=mp.mpf('.24')
    else:
        u=mp.mpf('.09');w=mp.mpf('.28');c=1-h
    return phase(w,u,c,'.47','.77')

def run():
    out=[]
    for regime in ('Gram','small_u','forward'):
        for r in ('1e-3','1e-6','1e-9','1e-12'):
            vals=[]
            for d in (55,95):
                with mp.workdps(d):
                    p=point(r,regime)
                    a,b=amplitude(p)
                    vals.append(b/a)
            pp=np.array(p.tolist(),dtype=float)[None,:]
            with np.errstate(all='ignore'):
                b,h=bdk(pp)
            fast=float(h[0]/b[0])
            with mp.workdps(90):
                e=abs(vals[0]-vals[1])
                assert e<mp.mpf('1e-23')
                err=float(abs(fast-vals[-1]))
                print(regime,r,mp.nstr(vals[-1],10),mp.nstr(e,4),err,flush=True)
                out.append(dict(regime=regime,offset=r,ratio=mp.nstr(vals[-1],55),abs_55_95=mp.nstr(e,6),
                                float64=fast if np.isfinite(fast) else None,abs_double=err if np.isfinite(err) else None))
    (ROOT/'results/abrr_virt_mp.json').write_text(json.dumps(out,indent=2)+'\n')

def reconstruct(p):
    """Restore exact momentum conservation from two masses and rest-frame polar axes.
    Works in an arbitrary spatial orientation. Requires strictly positive K recoil.
    """
    r=mp.matrix(np.asarray(p).tolist())
    def mass(i,j):
        h=mp.fsum((r[i,k]/r[i,0]-r[j,k]/r[j,0])**2 for k in (1,2,3))
        return r[i,0]*r[j,0]*h
    S=mass(0,1);u=mass(2,3)
    K=[r[2,k]+r[3,k] for k in (1,2,3)]
    norm=mp.sqrt(mp.fdot(K,K))
    n=[x/norm for x in K]
    E=(1+u-S)/2
    k=mp.sqrt(E**2-u)
    def dec(i,energy,sgn,m):
        vec=[r[i,z] for z in (1,2,3)]
        long=mp.fdot(vec,n)
        t=[a-long*b for a,b in zip(vec,n)]
        w=mp.sqrt(mp.fdot(t,t))
        l=(energy*long-sgn*k*r[i,0])/mp.sqrt(m)
        return l/mp.sqrt(l*l+w*w),[a/w for a in t]
    c,a=dec(0,1-E,-1,S)
    m,b=dec(2,E,+1,u)
    phi=mp.acos(max(-1,min(1,mp.fdot(a,b))))
    return phase(S,u,c,m,phi)

def fragile(p):
    """Heuristic double-precision trigger. Exact endpoints are outside the phase space."""
    p=np.asarray(p).reshape(-1,4,4)
    K=p[:,2]+p[:,3]
    k=np.linalg.norm(K[:,1:],axis=1)
    c=(p[:,1,0]-p[:,0,0])/k
    return ((k/K[:,0])**2<1e-5)|(1-abs(c)<1e-6)

def stable_remainder(p,dps=68):
    p=np.asarray(p).reshape(-1,4,4)
    with np.errstate(all='ignore'):
        h=bdk(p)[1]
    ok=fragile(p)|(~np.isfinite(h))
    with mp.workdps(dps):
        for i in np.where(ok)[0]:
            h[i]=float(amplitude(reconstruct(p[i]))[1])
    return h

def audit():
    """Reconstruct the three committed sets of digital nets; re-evaluate flagged H insertions."""
    from scipy.stats import qmc
    from primary_ss import phase as ssp
    import primary_sub,primary_sub_mc
    out={}
    for kind in ('primary_ss','primary_ss_reduce','primary_sub_mc'):
        data=json.loads((ROOT/'results'/(kind+'.json')).read_text())
        def one(i,a):
            if kind=='primary_ss':
                reps=a['reps']
                arr=lambda j:ssp(qmc.Sobol(4,seed=a['seed']+2*j).random_base2(a['hpow']),a['z'])[:2]
            elif kind=='primary_ss_reduce':
                reps=data['replicates']
                def arr(j):
                    samples=qmc.Sobol(3,seed=231495+100*i+2*j+1).random_base2(data['pow_H'])
                    v=np.column_stack([np.repeat(samples,3,axis=0),np.tile(np.arange(3)/3,len(samples))])
                    return ssp(v,a['z'])[:2]
            else:
                reps=a['reps']
                def arr(j):
                    v=qmc.Sobol(4,seed=a['seed']+2*j).random_base2(a['H_power'])
                    v,jac=primary_sub_mc.orient(v,a['u'],a['z'])
                    p,j4,_=primary_sub.four(v,a['u'],a['z'])
                    return p,jac*j4
            shifts=[];n=allpoints=0
            for j in range(reps):
                p,w=arr(j)
                ok=fragile(p)
                allpoints+=len(ok)
                n+=int(ok.sum())
                if not np.any(ok):continue
                d=stable_remainder(p[ok])-bdk(p[ok])[1]
                shifts.extend(w[ok]*d/(16*len(ok)*reps))
            return dict(z=a['z'],flagged=n,count=allpoints,absolute_sum=float(sum(abs(v) for v in shifts)),
                        change=float(sum(shifts)),standard_error=float(a['se'][-1] if kind!='primary_sub_mc' else a['se'][0][-1]))
        points=data.get('entries',data.get('raw',data.get('points',{}).values()))
        out[kind]=[one(i,a) for i,a in enumerate(points)]
        print(kind,sum(a['flagged'] for a in out[kind]),max(a['absolute_sum'] for a in out[kind]))
    (ROOT/'results/abrr_virt_audit.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    import sys
    if '--audit' in sys.argv:audit()
    else:run()
