"""Per-chart shape, exact endpoint, and final accumulation checks."""
from v20cmab_finish import *
from v20cmab_orders import info,virtualinfo,charts,atoms,data
from v20cmab_moment import check,integrate,Grid,log,standard
from v20cmab_refine import compute,guard
from math import factorial,comb
from collections import Counter

def verify_moments():
    check()
    # One true pole, one massive integrable endpoint, one removable 1/x factor.
    n=14
    G=Grid(((0,0,0),standard(3),(2,3,0),{}),n)
    G.J=1.;G.poles=(True,False,False);G.plus=[2]
    x,y,t=[v.reshape((1,)*j+(-1,)+(1,)*(2-j))for j,v in enumerate(G.x)]
    val=log(x,(1,0,0))*log(y,(0,1,0))*log(y,(0,1,0))*(1+3*x)*y**2*(1+5*t)/t/x
    result=integrate(G,val,x**2*y**3)
    # 5*(-1/(2nu)^2-3/(1+2nu)^2)*2/(3+3nu)^3.
    want=np.array([-5/54,5/18,-5/54*6-30/27])
    assert np.max(abs(result[-3:]-want))<3e-10,(result,want)
    for k,i in [('P',58),('g',8),('q',28)]:
        p=np.asarray(compute(k,i,11,batch=150000)['data'])
        q=np.asarray(compute(k,i,11,batch=4500)['data'])
        assert np.max(abs(p-q)/(1+abs(q)))<5.e-12,(k,p,q)

def unit_checks(k,bits,M):
    """One exponent minimizes *all* chart directions for each positive factor."""
    n=len(bits)
    def test(v):
        assert np.any(np.all(v==v.min(0),axis=1)),(k,bits,M)
    K,p,mass=atoms(k,bits)
    for v in list(K.values())+list(p.values()):
        for points in (v.num,v.den):test(np.asarray(points)@np.asarray(M).T)
    tags=[k]if k in ('P','H')else [k+'_'+h for h in ('avg','zz','xx','cx')]
    signed=(np.asarray(M)*(1-2*np.array(bits))).T
    for tag in tags:
        for e,c,d in data(tag).values():
            if 'den'in d:continue
            assert min(c)>0 or max(c)<0
            test(e[:,:n]@signed)

def chart_certificate():
    report={}
    for k,name,n in [('H','H',22),('P','P',122),('q','q',84),('g','gluon',112)]:
        data=[]
        C=charts(k)
        assert len(C)==n
        tab=read('v20cmab_refine_'+name+'_first')if k!='H'else None
        count=Counter()
        for j,z in enumerate(C):
            bits,M,mass,e=z
            row=dict(id=j,bits=bits,axes=M,mass=mass)
            unit_checks(k,bits,M)
            if k=='H':
                v=virtualinfo(z)
                row.update(valuation=v)
                for c,col in enumerate(v):
                    for i,p in enumerate(col):
                        assert p>=-1
                        if p==-1:
                            a=tuple((-1)**bit*r for bit,r in zip(bits,M[i]))
                            assert c in (0,1,3)and a==(1,0,0)
                            count[str((c,a,'mass'))]+=1
            else:
                v=info(k,z)
                assert tab[str(j)]['h']==v
                row.update(valuation=v)
                for c,col in enumerate(v):
                    for i,p in enumerate(col):
                        assert p>=-1
                        if p==-1:
                            a=tuple((-1)**bit*r for bit,r in zip(bits,M[i]))
                            tag='mass'if mass[i]else 'removable'
                            if mass[i]:
                                assert a in {(1,0,0,0),(0,0,0,1),(1,0,0,1)}
                                if k!='P':assert c==0 and a==(1,0,0,0)
                            elif k=='P':assert c==1 and a==(0,-1,-1,0)
                            else:assert a==(0,0,0,1)
                            count[str((c,a,tag))]+=1
            data.append(row)
        report[k]=dict(count=n,orders=count,charts=data)
    write('v20cmab_charts',report)

def main():
    guard(900)
    verify_exact()
    verify_moments()
    chart_certificate()
    original=read('v20cmab_total')
    d=build(original['thresholds'])
    assert original==d
    r=d['final']
    assert max(map(abs,r['H_residual']))<2e-10
    assert max(map(abs,r['contact_residual'].values()))<3e-10
    assert max(map(abs,r['real_residual']))<1e-5
    assert d['angles']['count']==35 and d['angles']['max_scaled']<1e-10
    assert max(abs(v['in_old_se'])for v in d['older_sampling_for_comparison'].values())<2
    print('all charts and sums verified',d['value'],d['stability']['l1'])
if __name__=='__main__':main()
