"""Fast-kernel conditioning, exact invariant expansions and angular moment diagnostics."""
import numpy as np
from math import factorial
from fractions import Fraction as Q
from pathlib import Path
import json,time
from v20vvrest import RES,read,data,COLORS
import v20vvrest_poly as poly
import v20vvrest_fast as fast
import v20vvrest_mom as moment
from v20virt_grid import angular_data,Rlog
from v20virt_full import full_box

def errors(v,w):return np.max(abs((v-w)/(1+abs(w))),axis=0)
def tables():
    total=[]
    algebra=[]
    for part in range(6):
        pts,w=moment.nodes(.5,part,7,4)
        S,T=angular_data(.5,part,*pts,'hard')
        for idx in [(0,0,0,0),(0,0,2,2),(1,1,1,4),(2,4,3,0),(5,4,4,3),(6,6,6,6)]:
            total.append(S[idx])
        x,y=pts[:2]
        combined=(moment.faces(.5,part,pts)+x[...,None]*moment.faces(.5,part,pts,'X')+
              y[...,None]*moment.faces(.5,part,pts,'Y')+(x*y)[...,None]*moment.faces(.5,part,pts,'XY'))
        old=full_box(.5,part,*pts)[2]
        algebra.append(float(np.max(errors(combined,old))))
    assert max(algebra)<1.e-9
    S=np.array(total)
    probes={}
    ref=moment.load_kernel('quad')(S)
    for kind,fn in [('source_ext',moment.load_kernel('full')),('fast_ext',fast.kernel()),
                    ('fast_mix',fast.kernel(mixed=True)),('fast_quad',fast.kernel(quad=True))]:
        t=time.perf_counter()
        v=fn(S)
        probes[kind]=dict(relative=errors(v,ref).tolist(),ms_per_point=(time.perf_counter()-t)*1000/len(S))
    assert max(probes['fast_quad']['relative'])<1.e-10
    assert max(probes['fast_mix']['relative'])<1.e-5
    a,labels=fast.table()
    return dict(names=len(labels),sizes=list(map(len,a)),sha256=fast.digest(*a),points=len(total),
        alternate_kernel=probes,max_split_reassembly=max(algebra))

def invariant_expansion():
    x=[.14,.19,.18,.21,.12,.16]
    target=moment.load_kernel('quad')([x])[0]
    out=[]
    for n in (256,1024,4096):
        value=poly.check_point(x,n)
        out.append(dict(n=n,local=value.tolist(),scaled=float(np.max(errors(value,target)))))
    assert out[-1]['scaled']<5.e-9
    regerr=[]
    for a in (Q(1,4),Q(1,8),Q(3,8)):
        h,g=poly.regulator(x,a,256,float)
        y=np.exp(float(a)*Rlog(np.array(x)))
        regerr.append(abs(float(h)**float(a)*g-y))
    assert max(regerr)<1.e-12
    for n in (1,4,11):
        q=poly.mellin_weights(n)
        for i in range(-4,1):assert sum(a**i*b for a,b in q)==(i==0)
    examples={}
    for label in [('ld0','1','2','3'),('lc0','12','34'),('le1','1','2','3','4')]:
        examples[str(label)]=[[str(v)for v in pair]for pair in poly.scalar_moment('0.5',label,2)]
    return dict(physical_point=x,independent_ordering_same_scalar_reference=target.tolist(),
        all_410_labels=out,regulator_max_abs=max(regerr),terms_at_half_rank_two=examples)
def moment_check():
    diag={}
    for n in (6,8,12):
        for j in (1,2):
            x,w=moment.axis(n,j)
            gap=max(abs(sum(w*x*np.log(x)**i)-(-1)**i*factorial(i)/2**(i+1)) for i in range(1,j+1))
            gap=max(gap,max(abs(sum(w*x**i)-1/(i+1))for i in range(n//2)))
            assert gap<1.e-12
            diag[n,j]=float(gap)
    out=[]
    ff=data('v20hardff_raw',.5)
    for n,m in ((6,4),(8,5)):
        doc=read(f'v20vvrest_mom_0.5_{n}_{m}')
        direct=moment.fff_bulk(.5,n,m)
        gap=max(abs(direct-np.array(doc['bulk'])[:,5]))
        assert gap<1.e-4
        val=np.array(doc['H4'])
        out.append(dict(n=n,m=m,Fff_minus_reference=float(val[5]-float(ff['H4'])),
             Fff_bulk_direct_gap=float(gap),FFf_FAf_fine_guard_shared_basis=(val[3:5]-np.array(read('v20virt_faf')['H4'][:2])).tolist(),
             final=val.tolist(),without_Mellin_correction=doc['H4_plain']))
    return dict(max_moment_abs=max(diag.values()),levels=out)

if __name__=='__main__':
    rt={}
    for tag,fn in [('block_table',tables),('invariant_expansion',invariant_expansion),('spectral',moment_check)]:
        rt[tag]=fn()
        print(tag,rt[tag],flush=True)
    rt['scope']='Comparisons with shared formula inputs where indicated. Pointwise checks of the invariant expansion are not sums of the full angular polynomial series.'
    (RES/'v20vvrest_mom_check.json').write_text(json.dumps(rt,indent=1,allow_nan=False)+'\n',encoding='utf8')
