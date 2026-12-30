"""Check the actual C++ kernel against all 300 trace terms over Q.

All arithmetic in the first test is rational, including the spinor roots.
The optional timing and independent lower-multiplicity current tests are
floating point diagnostics only.
"""
from pathlib import Path
from flint import fmpq as Q
from itertools import combinations, permutations
from math import prod
from mpmath import mp
import subprocess, json, time
import numpy as np
from v20purespin import ROOT,WORK,batch
import abel5
import pure5_bg
from pure5_archive import kernels,evaluate

def phase(r):
    return (1-r*r)/(1+r*r),2*r/(1+r*r)
def point(A=Q(2,3),B=Q(4,5),u=(Q(1,2),Q(2,3),Q(3,5)),
          v=(Q(3,4),Q(2,5),Q(1,7)),t=(Q(0),Q(2,3),Q(-3,4))):
    c,s=zip(*(phase(q) for q in t))
    return [A,B,*(q*q for q in (*u,*v)),*c,*s]

def examples():
    yield 'ordinary',point()
    yield 'nonplanar',point(Q(1,2),Q(3,8),t=(Q(2,5),Q(7,9),Q(-1,4)))
    yield 'azimuth_pi_half',point(t=(Q(1),Q(0),Q(-1)))
    yield 'parallel_two_gluons',point(u=(Q(1),Q(2),Q(1,5)),v=(Q(1,2),Q(1),Q(1,3)),t=(Q(1),Q(1),Q(1,3)))
    yield 'parallel_three_gluons',point(u=(Q(1),Q(2),Q(3)),v=(Q(1,2),Q(1),Q(3,2)),t=(Q(1),)*3)
    for n in (3,7,13,25):
        d=Q(1,10**(2*n));g=str(2*n)
        for name,ids in [('soft_one',[2,5]),('soft_pair',[2,3,5,6]),('soft_three',[2,3,4,5,6,7]),
                         ('soft_and_collinear',[2,5,6]),('collinear_q',[5]),
                         ('collinear_qbar',[2]),('two_on_q',[5,6]),('both_endpoints',[2,6]),
                         ('asymmetric',[0,2,4,6]),('both_soft_quarks',[0,1])]:
            x=point()
            for i in ids:x[i]*=d
            yield name+'_'+g,x
    # Longitudinal boosts and permutations must give exactly the same value.
    x=point()
    q=[*x]
    for i in [0,2,3,4]:q[i]/=Q(10**26)
    for i in [1,5,6,7]:q[i]*=Q(10**26)
    yield 'boost_26',q
    for ind in permutations(range(3)):
        g=[x[r+j]for r in (2,5,8,11)for j in ind]
        yield 'order_'+''.join(map(str,ind)),[x[0],x[1],*g]
    yield 'reversal',[x[1],x[0],*x[5:8],*x[2:5],*x[8:]]

def components(x):
    A,B=x[:2]
    return A,B,x[2:5],x[5:8],x[8:11],x[11:14]
def invariants(x):
    A,B,u,v,c,s=components(x)
    def edge(i,j):
        return u[i]*v[j]+u[j]*v[i]-2*(u[i]*u[j]*v[i]*v[j]).sqrt()*(c[i]*c[j]+s[i]*s[j])
    y=[A*B,*(A*q for q in v),*(B*q for q in u),*(edge(i,j)for i,j in combinations(range(3),2))]
    return y
def fourvectors(x):
    A,B,u,v,c,s=components(np.array(x,float))
    t=np.sqrt(u*v)
    return np.array([[A/2,0,0,A/2],[B/2,0,0,-B/2],*zip((u+v)/2,t*c,t*s,(u-v)/2)])

def executable():
    WORK.mkdir(parents=True,exist_ok=True)
    exe=WORK/'exact.exe'
    sources=['tests/v20purespin_exact.cpp','src/v20purespin.hpp','src/v20purespin_reference.hpp']
    if not exe.exists()or exe.stat().st_mtime < max((ROOT/q).stat().st_mtime for q in sources):
        subprocess.run(['g++','-std=c++17','-O2','-Isrc',sources[0],'-lgmp','-static','-o',str(exe)],
                       cwd=ROOT,check=True)
    return exe
def check_exact():
    examples0=list(examples())
    inputs=''.join(' '.join(map(str,x))+'\n'for name,x in examples0)
    answers=subprocess.run([str(executable())],input=inputs,capture_output=True,text=True,check=True).stdout.splitlines()
    assert len(answers)==len(examples0)
    # Dedicated A345q only, in the archive with digest checked on input.
    antenna=kernels()[0][2:]
    rows=[]
    for idx,((name,x),out) in enumerate(zip(examples0,answers)):
        A,B,u,v,c,s=components(x)
        exact,ld,dbl=out.split()
        y=invariants(x)
        factor=(A*B)**2*prod(u)*prod(v)/192
        q=Q(exact)
        ref=abel5.compute(y)
        assert factor*ref==q and q>0,name
        if idx==0:first=q
        if name.startswith(('boost_','order_','reversal')):assert q==first
        extra={}
        if idx<4 or name.startswith(('soft_one','asymmetric','collinear_qbar')):
            inv=np.empty((5,5),dtype=object)
            for a,(i,j)in zip(y,combinations(range(5),2)):inv[i,j]=inv[j,i]=a
            alt=evaluate(antenna,inv)[0]
            assert alt*8==ref,name
            extra['A345q_exact']=True
        if idx<3:
            m,ward=pure5_bg.gram(fourvectors(x))
            extra['BG_relative']=float(abs(m.sum()/float(ref)-1))
            extra['BG_ward']=float(ward)
            assert extra['BG_relative']<1.e-10 and ward<1.e-10
        with mp.workdps(64):
            F=mp.mpf(str(q.p))/mp.mpf(str(q.q))
            rel=lambda v:float(abs(mp.mpf(v)/F-1))
            a,b=rel(ld),rel(dbl)
        assert a<1.e-16 and b<2.e-13,(name,a,b)
        rows.append(dict(case=name,coordinates=list(map(str,x)),exact=exact,long_double_error=a,double_error=b,**extra))
    print('exact',len(rows),'antenna',sum(bool(v.get('A345q_exact'))for v in rows),
          'max_ld',max(t['long_double_error']for t in rows),'max_double',max(t['double_error']for t in rows),flush=True)
    return rows

def limits():
    x=np.array(point(),float)
    A,B=x[:2];prior=(A*B)**2*np.prod(x[[3,4,6,7]])/192
    p=fourvectors(x)[[0,1,3,4]]
    def lower(y):
        m,_=pure5_bg.gram(y,words=[(2,3),(3,2)],ward=False)
        return m.sum()
    goals=dict(soft=4*prior*lower(p),all_soft=4*(A*B)**3/3)
    for leg,i,tag in [(0,2,'on_q'),(1,5,'on_qbar')]:
        reduced=p.copy();reduced[leg]*=1+x[i]/x[leg]
        f=x[leg]/(x[leg]+x[i])
        goals[tag]=prior*x[i]*2*(1+f*f)/((1-f)*x[leg])*lower(reduced)
    rows=[]
    for h in [1.e-4,1.e-8,1.e-14,1.e-20,1.e-26]:
        for name,ids in [('soft',[2,5]),('all_soft',[2,3,4,5,6,7]),('on_q',[5]),('on_qbar',[2])]:
            y=x.copy();y[ids]*=h
            val=batch(y)[0]
            err=float(abs(val/goals[name]-1))
            rows.append(dict(tag=name,scale=h,value=val,reference=goals[name],relative=err))
            if h<1.e-25:assert err<1.e-11,(name,err)
    for name,ids in [('soft',[2,5]),('on_q',[5]),('on_qbar',[2])]:
        y=x.copy();y[ids]=0.
        val=batch(y)[0];err=float(abs(val/goals[name]-1))
        assert err<1.e-12
        rows.append(dict(tag=name,scale=0,value=val,reference=goals[name],relative=err))
    print('limits',[(t['tag'],t['relative'])for t in rows[-7:]],flush=True)
    return rows

def timing():
    rng=np.random.default_rng(2742)
    n=16000
    phi=rng.uniform(-3.,3.,(n,3))
    x=np.column_stack([10.**rng.uniform(-25,0,(n,8)),np.cos(phi),np.sin(phi)])
    rows={}
    for j,key in [(1,'recursive_long'),(3,'short_long'),(2,'short_double')]:
        batch(x[:3],j)
        times=[]
        for _ in range(3):
            t=time.perf_counter()
            y=batch(x,j)
            times.append(time.perf_counter()-t)
        elapsed=float(np.median(times))
        if j==1:ref=y
        err=float(np.max(abs(y/ref-1)))
        assert err<2.e-11,(j,err)
        rows[key]=dict(microseconds_per_event=1.e6*elapsed/n,relative_to_recursive_long=err)
    print('timing',rows)
    return dict(seed=2742,events=n,statistic='median of 3 single-thread batches',values=rows)
if __name__=='__main__':
    doc=dict(scope='4D q qbar ggg, (A B)^2 prod(u_i v_i) H4/192. No detector or H^(-3).',
             columns=['A','B','u0','u1','u2','v0','v1','v2','c0','c1','c2','s0','s1','s2'],
             data=check_exact(),limits=limits(),timing=timing())
    (ROOT/'results/v20purespin.json').write_text(json.dumps(doc,indent=1,allow_nan=False)+'\n',encoding='utf-8')
