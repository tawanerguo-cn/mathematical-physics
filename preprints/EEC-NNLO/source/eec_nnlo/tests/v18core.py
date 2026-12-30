from v18tensor import *
from v18boost import physical,prediction
from v18answer import assemble,integrals,C,ctx,weighted,asmp
from v17global import compile_kernel,bank
from v18disconnected import disconnected
from fractions import Fraction
from flint import fmpz_mat
def test():
    mp.dps=28
    D=load('cert')
    assert len(D['atlas'])==48 and sum(D['hist'].values())==972
    for L,V,F,labels in D['atlas']:
        X,B=shapes(L);V=np.array(V);F=np.array(F)
        assert sum(Fraction(abs(int(fmpz_mat(V[r].tolist()).det())),prod(map(int,V[r].sum(1))))for r in F)==1
        for g in B:
            s=(V@g.T).min(1)
            assert np.array_equal((V[F].sum(1)@g.T).min(1),s[F].sum(1))
        facets=Counter(tuple(sorted(set(r)-{i}))for r in F for i in r)
        assert all(v==(1 if (V[list(t)].sum(0)==0).any() else 2)for t,v in facets.items())
    assert sum(v['number'] for v in D['leading'] if v['resolved'])==288
    assert len(list(sectors()))==110
    assert sum(sum(v['jets'].values())for v in load('cluster'))==934
    assert sum(v['tested'] for v in load('mixed'))==230
    assert all(not v['failed']for v in load('mixed')+load('cluster'))
    for row in load('face'):assert row['err'][-1]<.002
    for sample0 in load('tensor')['samples']:assert float(sample0['scaled'])<1e-16
    p=load('tensor')['samples'][1]
    vals=sample(list(sectors())[p['sector']],p['point'])
    res=circle(vals,18,'.014')
    assert max(abs(a-real(b))/(1+abs(a))for c in res for a,b in zip(res[c],p['values'][c]))<1e-10
    from v18flow_check import value
    z=load('flow')
    assert z['inverse_error']<1.e-12 and float(z['circle'])<1.e-17
    assert len(load('flow_check'))==9
    t=load('precise')
    assert t['relative']<.001
    sec=list(sectors())[t['sector']]
    axes=[k for k,v in enumerate(sec[-1])if v in (0,1,3,4,7)]
    v=value(sec,axes,np.array([-.93,-.6,-.77,-.58,-.9,-1.1]),t['z'])
    assert abs(float(v['FFF'])-4.72805888996725)<1e-8
    assert [len(L)for L in load('disconnected')]==[44,9]
    assert all(set(w)=={'1'}for L in load('disconnected')for e,w in L)
    S={p for c,k,p in assemble()};assert len(S)==67
    ctx.prec=340
    p=(0,0,0,2,0,-2,-1,-1)
    assert abs(float(integrals(C('5.37'),[p],210)[p].real.mid())-12.60304545769103)<1.e-11
    assert max(load('direct')['tests'][-1]['relative'])<1.e-9
    assert max(map(float,load('rawcheck')['relative'].values()))<1.e-24
    h=mp.mpf('3.33')
    assert max(abs(a/b-1)for a,b in zip(prediction(h),physical(float(h),72)))<1.e-10
    D=load('answer');assert len(D['values'])==10 and float(D['scaled'])<1.e-17
    from v17global import C as ring
    d=next(d for e,d in bank().items() if disconnected(e))
    x=[mp.mpf(2*i+2)/(2*i+5)for i in range(len(set(d['masks']))+2)]
    g=compile_kernel(d,[(0,ring.gen(0))])(x)
    for z in (mp.mpf('.67'),None):assert abs(g(h-1,z)/g(h-1,z,66)-1)<1.e-10
    print('v18 physical RR, joint tensor, disconnected C and angular tests passed')
if __name__=='__main__':test()
