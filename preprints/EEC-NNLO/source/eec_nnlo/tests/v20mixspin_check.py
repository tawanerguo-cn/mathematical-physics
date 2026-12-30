"""Exact spinor, archive, color projection, boundary and timing checks."""
from v20mixspin import ROOT,WORK,batch,ref,np,subprocess
from flint import fmpq as Q
from itertools import permutations,combinations
from math import prod
from mpmath import mp
from pure5_archive import kernels,evaluate,casimirs
from collections import defaultdict
import json,time
def point():
    phases=[Q(5,14),Q(2,3),Q(-3,4)]
    return [Q(2,3),Q(4,5),*(q*q for q in (Q(1,2),Q(2,3),Q(3,5),Q(3,4),Q(2,5),Q(1,7))),
       *((1-t*t)/(1+t*t)for t in phases),*(2*t/(1+t*t)for t in phases)]
def perm(x,order):
    return x[:2]+[x[k+i]for k in (2,5,8,11)for i in order]
def delta(x,i=1,j=2):
    return [(x[2+i]*x[5+j]).sqrt()*x[k+j]-(x[2+j]*x[5+i]).sqrt()*x[k+i]for k in (8,11)]
def factor(x):
    return (x[0]*x[1])**2*x[2]*x[5]*(x[3]*x[4]*x[6]*x[7]).sqrt()*sum(v*v for v in delta(x))
def inv(x):
    m=np.empty((5,5),object)
    y=[x[0]*x[1],*(x[0]*v for v in x[5:8]),*(x[1]*u for u in x[2:5]),
        *(sum(v*v for v in delta(x,i,j))for i,j in combinations(range(3),2))]
    for v,(i,j) in zip(y,combinations(range(5),2)):m[i,j]=m[j,i]=v
    return m
def examples():
    for ids in permutations(range(3)):
        yield 'order_' + ''.join(map(str,ids)),perm(point(),ids)
    for n in (3,8,14,25):
        s=Q(1,10**(2*n))
        for name,ij in [('soft_gamma',(2,5)),('soft_g1',(3,6)),('soft_pair',(3,4,6,7)),
                ('soft_all',tuple(range(2,8))),('collinear_a',(6,)),('collinear_b',(3,)),
                ('both_on_a',(6,7)),('both_on_b',(3,4)),('gamma_and_g1',(5,6)),
                ('opposite',(3,7)),('soft_and_a',(2,5,6)),('soft_endpoints',(0,1)),
                ('asymmetric',(0,2,4,6)),('three_on_q',(5,6,7))]:
            x=point()
            for i in ij:x[i]*=s
            yield name+'_'+str(2*n),x
        x=point()
        for i in (0,2,3,4):x[i]*=s
        for i in (1,5,6,7):x[i]/=s
        yield 'boost_'+str(2*n),x
        t=Q(2,3)+s
        x=point();x[4]=x[3];x[7]=x[6];x[10]=(1-t*t)/(1+t*t);x[13]=2*t/(1+t*t)
        yield 'pair_phase_'+str(2*n),x
        x=point();x[4]=x[3];x[7]=x[6]*(1+s)**2;x[10]=x[9];x[13]=x[12]
        yield 'pair_ratio_'+str(2*n),x
def exe():
    WORK.mkdir(parents=True,exist_ok=True)
    fn=WORK/'exact.exe'
    deps=['tests/v20mixspin_exact.cpp','tests/v20purespin_exact.cpp','src/v20mixspin.hpp','src/v20purespin.hpp']
    if not fn.exists() or fn.stat().st_mtime<max((ROOT/z).stat().st_mtime for z in deps):
        subprocess.run(['g++','-std=c++17','-O2','-Isrc',deps[0],'-lgmp','-static','-o',str(fn)],cwd=ROOT,check=True)
    return fn
def exact():
    rows=list(examples())
    payload=''.join(' '.join(map(str,[*x,*delta(x)]))+'\n'for _,x in rows)
    out=subprocess.run([str(exe())],input=payload,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(out)==len(rows)
    mp.dps=90
    tab=[];cross=[]
    k=kernels()[0]
    for i,((name,x),s)in enumerate(zip(rows,out)):
        ans,ld,dbl,ld0,dbl0=s.split()
        value=Q(ans)
        def err(g):
            z=mp.mpf(g)
            return float(abs(z/(mp.mpf(str(value.p))/mp.mpf(str(value.q)))-1))if mp.isfinite(z)else None
        if i<6:cross.append(value/factor(x))
        if name.startswith('boost_'):assert value==Q(out[0].split()[0])
        test=i<6 or name.endswith('16')or name in ('pair_ratio_50','opposite_50','collinear_a_50')
        if test:
            m=inv(x);r=[]
            for w in [(0,1,3,4,2),(0,1,4,3,2)]:
                s0=m[list(w)][:,list(w)]
                v=evaluate(k[1:],s0);r.append(v[0])
            q0=v[1]
            assert value==factor(x)*(sum(r)-q0)/16,name
        tab.append(dict(case=name,archive=test,ld=err(ld),double=err(dbl),native_ld=err(ld0),native_double=err(dbl0)))
    assert all(cross[i]==cross[i+1]for i in (0,2,4))
    assert sum(cross)/6==casimirs(k,inv(point()))[1]
    for key in ('ld','double','native_ld','native_double'):
        good=[(q[key],q['case'])for q in tab if q[key]is not None]
        print(key,len(good),sorted(good)[-5:],flush=True)
    print('archive',sum(t['archive']for t in tab),flush=True)
    return tab

def stress():
    n=16000
    rng=np.random.default_rng(654321)
    phi=rng.uniform(-3,3,(n,3))
    x=np.c_[10**rng.uniform(-25,0,(n,8)),np.cos(phi),np.sin(phi)]
    elapsed=[]
    outputs=[]
    for mode in (0,1):
        y=batch(x,mode)
        t=[]
        for j in range(3):
            start=time.perf_counter()
            y=batch(x,mode)
            t.append((time.perf_counter()-start)/n*1e6)
        assert np.isfinite(y).all()
        elapsed.append(float(np.median(t)))
        outputs.append(y)
    d,l=outputs
    A=x[:,0];B=x[:,1];U=x[:,2:5].sum(1);V=x[:,5:8].sum(1)
    roots=np.sqrt(x[:,2:5]);angles=np.sqrt(x[:,5:8])*np.exp(1j*phi)
    mass=A*B+A*V+B*U+sum(abs(roots[:,i]*angles[:,j]-roots[:,j]*angles[:,i])**2 for i,j in combinations(range(3),2))
    r=abs(d-l)/(A*B*mass**2)
    pooled=np.quantile(abs(d/l-1),[.5,.99,.999,1]).tolist()
    return dict(n=n,timing_us=elapsed,relative_quantiles=pooled,max_scaled=float(max(r)))
def comparisons():
    rng=np.random.default_rng(627)
    scaled=[];bounds=[]
    for _ in range(12):
        p=rng.uniform(-3,3,3)
        x=np.r_[rng.uniform(.1,1,8),np.cos(p),np.sin(p)]
        y=batch(x)[0];v=ref(x)
        scaled.append(abs(y-v)/(1+abs(v)))
    for name,x in examples():
        if not (name.startswith('pair_')and name.endswith('50')):continue
        z=np.array([float(q.p)/float(q.q)for q in x+delta(x)])
        a=batch(z)[0];v=batch(z,limit=True)[0]
        bounds.append(abs(a/v-1))
    return dict(gram_max_scaled=max(scaled),directional_boundary=bounds)
if __name__=='__main__':
    a=exact();d=stress();h=comparisons()
    assert max(u['double']for u in a)<5e-14 and max(u['ld']for u in a)<5e-17
    assert h['gram_max_scaled']<1e-11 and max(h['directional_boundary'])<1e-11
    print(d,h,flush=True)
    (ROOT/'results/v20mixspin.json').write_text(json.dumps(dict(
        exact=a,archive_count=sum(t['archive']for t in a),stress=d,checks=h,
        note='ld and double use a supplied spinor difference. native uses the input variables directly. Null means the latter rounded to a degenerate point.'),indent=1,allow_nan=False)+'\n',encoding='utf8')
