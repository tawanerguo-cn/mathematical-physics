"""Independent checks of the spin recursion, triple boundary, and soft moment."""
from itertools import combinations
import subprocess
from mpmath import mp
import numpy as np
import sympy as sp
from v20np5fa_kernels import archive,load
from v20np5fa_spin import evaluate,pack
from v20np5fa_shape import executable,records
def archive_value(s):
    from functools import lru_cache
    from math import prod
    @lru_cache(None)
    def mass(block):
        lab=[(0,4,1,2,3)[int(i)-1]for i in block]
        return sum(s[i,j]for i,j in combinations(lab,2))
    scale,data=archive()
    ans=mp.mpf(0)
    for den,num in data:
        a=sum(mp.mpf(int(c))*prod(mass(tuple(t))**int(k)for t,k in f)for c,f in num)
        ans+=a/prod(mass(tuple(t))**int(k)for t,k in den)
    return ans/(4*int(scale))*prod(s[i,i+1]for i in range(4))
def test_spin():
    rng=np.random.default_rng(102)
    q=rng.normal(size=(8,5))+1j*rng.normal(size=(8,5))
    p=rng.normal(size=(8,5))+1j*rng.normal(size=(8,5))
    e=np.exp(-rng.uniform(size=(8,5))*2)
    # Large hierarchies in energies or in adjacent angles.
    e[2,2]=1e-24;e[3,1]=1e-18;e[3,2]=1e-16
    p[4:]=1
    q[4,0:2]=[0,1e-14]
    q[5,1:4]=[0,1e-13j,5e-12]
    q[6,0:3]=[0,1e-12,3e-12j];e[6,2]=1e-12
    q[7,0:2]=[0,1e-12];q[7,3:5]=[2,2+1e-10j]
    with mp.workdps(150):
        exact=[]
        for a,b,c in zip(p,q,e):
            s={(i,j):abs(mp.mpc(a[i])*mp.mpc(b[j])-mp.mpc(b[i])*mp.mpc(a[j]))**2*mp.mpf(c[i])*mp.mpf(c[j])
                for i in range(5)for j in range(5)}
            exact.append(float(archive_value(s)))
        data=pack(p,q,e)
        for prec in [0,1]:
            have=evaluate(data,prec)
            assert np.max(abs(have/np.array(exact)-1))<2e-10,(have,exact)
def test_triple():
    # A common azimuth shift by pi/2 removes the parent spin tensor.
    rows=[];config=[];want=[]
    for fl in ['q','g']:
        for perm,rev,M,N,D in records(fl):
            idx=len(config)
            for r,s,w in ((.43,.28,.35),(.33,.66,.83),(.2,.23,.05)):
                xx=np.array([1,r,r*s])[list(perm)]
                xx/=xx.sum()
                az=np.arange(128)*np.pi/64
                ang=np.array([0,np.pi/2])
                q0=np.zeros((len(az),len(ang),5),complex)
                p0=np.ones_like(q0);e=np.ones_like(q0.real)
                j=0 if fl=='q'else 1
                ext=4 if j==0 else 0
                p0[:,:,ext]=0;q0[:,:,ext]=1
                q0[:,:,3 if not j else 4]=1
                q0[:,:,j+1]=(1 if rev else w)*1e-12*np.exp(1j*ang)
                q0[:,:,j+2]=q0[:,:,j+1]+(w if rev else 1)*1e-12*np.exp(1j*(az[:,None]+ang))
                e[:,:,j:j+3]=xx
                rows.append(pack(*[x.reshape(-1,5)for x in (p0,q0,e)]))
                want.append('%s %s %s %s %s'%(idx,r,s,w if w<.5 else 1-w,int(w>=.5)))
            config.append((fl,perm,rev))
    ans=subprocess.check_output([str(executable())],input=('\n'.join(want)+'\n').encode())
    have=np.fromstring(ans.decode(),sep=' ')
    val=evaluate(np.concatenate(rows)).reshape(len(rows),-1).mean(1)/8
    assert np.max(abs(have/val-1))<5e-10,(have,val,np.max(abs(have/val-1)))
def soft_sum(v,m=110):
    # Unreduced spectral convolution. Euler-transform the full alternating
    # series before Taylor expansion or integer partial fractions.
    tab={j:1/(v+j)for j in range(-1,4)}
    series=[]
    for i in range(m):
        t,a,b,c,d=map(tab.get,range(-1,4))
        val=a*a*b+a**3+2*a*a*b-4*a*b*b+(2*d*b+2*c*c-4*c*b+b*b)*t
        series.append((2*i+1)*val)
        for j in tab:tab[j]*=(i+1-v-j)/(i+1+v+j)
    total=mp.zero
    while series:
        total+=series[0]/2
        series=[(x-y)/2 for x,y in zip(series,series[1:])]
    return v*v/2*(mp.exp(2*v*mp.euler)*mp.gamma(1+2*v))**2*total
def test_soft():
    with mp.workdps(48):
        target=[mp.mpf(str(sp.sympify(t).evalf(46)))for t in load('soft')['values']]
        n=20;r=mp.mpf('.015')
        a=[r*mp.expjpi(mp.mpf(2*j)/n)for j in range(n)]
        value=[soft_sum(v)for v in a]
        check=[sum(y/v**k for y,v in zip(value,a))/n for k in range(5)]
        assert max(abs(x-y)for x,y in zip(check,target))<mp.mpf('5e-20'),(check,target)
if __name__=='__main__':
    for f in [test_soft,test_spin,test_triple]:
        f();print(f.__name__,'ok',flush=True)
