"""Local reference, conditional daughter moments, independent cubes and replica replay."""
import argparse,json,math
import numpy as np
from scipy.integrate import quad_vec
from v20napair import read,root,estimate,unit,check,qmc,reference,sample
from v20napair_run import summarize,SEEDS,ALTERNATE,PILOT
from v20napair_moment import moment
from v20napair_conditional import conditional

def scaled(a,b):
    return float(np.max(abs(np.asarray(a)-b)/(1+abs(np.asarray(b)))))

def local_cases():
    direct=[];composed=[]
    for d in read('v20angpairroot'):
        p=d['p'];E=np.array(d['e'][:4])
        E[p]+=d['e'][4];x=d['e'][p]/E[p]
        args=(E,d['t'],d['c'])
        a=check(*args,x,wide=True)
        j=[0,1,3].index(p)
        old=np.array(d['reference'][4])*(2 if p==1 else 1)/(x*(1-x))
        direct.append(scaled(a[j],old))
        target=(a+check(*args,1-x,wide=True))/2
        got=check(*args,x,wide=True,orient=d['orientation'])
        composed.append(scaled(got,target))
    assert len(direct)==18 and max(direct)<5e-13 and max(composed)<5e-12
    return dict(count=len(direct),max_reference=max(direct),max_reconstruction=max(composed))

def test_local():
    local_cases()

def direct_moment(q,p,A,B):
    # Work with the unsorted original candidate list. The quadrature sees
    # no algebraic breakpoints from v20napair_moment.
    def f(x):
        y=1-x
        allq=[q[p]]+[w*s*s for k,w in enumerate(q) if k!=p for s in (x,y)]
        M=max(allq)
        def gate(t):
            if not t or t<=M/2:return 0.
            if t>=M:return 1.
            return (2-M/t)**2*(2*M/t-1.)
        den=sum(map(gate,allq))
        num=gate(q[3]) if p==3 else (gate(q[3]*x*x)+gate(q[3]*y*y))/2
        v=1-2*x*y
        return 2*num/den*math.exp(-A/x-B/y)*np.array([v,2*x*y+2*v*math.log(x*y)])
    return quad_vec(f,0,.5,epsabs=2e-13,epsrel=2e-13,norm='max',limit=500)

def moment_cases():
    cases=(
        ([1.,.2,.4,1.],0,.1,0),([1.,.2,.4,1.],1,0,.1),
        ([1.,.9,1.1,1.],3,0,0),([1.,0.,0.,1.22],1,.55,0),
        ([1.,0.,0.,1.22],0,0,1.3),([1.,0.,0.,1.22],3,1e-8,0),
        ([.4,.1,.33,.8],3,0,0),([.2,.65,.85,1.3],1,.008,0),
        ([1.4,.73,1.2,1.],0,2.,.13),([1.1,1.2,.8,.4],3,0,.3))
    rows=[]
    for q,p,A,B in cases:
        a,e,k=moment(q,p,A,B);b,se=direct_moment(q,p,A,B)
        low,tail,_=moment(q,p,A,B,n=40)
        assert np.all(abs(a-low)<tail+e+1e-13)
        delta=scaled(a,b)
        assert delta<1e-10,(q,p,A,B,a,b,se)
        rows.append(dict(q=q,p=p,A=A,B=B,arcs=k,analytic=a.tolist(),analytic_tail=e.tolist(),
            quadrature=b.tolist(),quadrature_error=float(se),delta=delta))
    return rows

def test_moments():
    moment_cases()

def conditional_cases():
    rows=[]
    for z,x,ori in [(.5,[.49,.33,.38,.72],1),(.25,[.22,.74,.62,.81],0),
                    (.75,[.61,.56,.25,.32],1)]:
        a,e=conditional(z,*x,orient=ori)
        def f(y):
            return unit(z,np.array([[y,*x]]),orient=ori,powers=(1.,)*5)[0]
        b,err=quad_vec(f,0.,1.,epsabs=2e-11,epsrel=5e-12,norm='max',limit=600)
        delta=scaled(a,b)
        assert delta<3e-8,(z,delta,err)
        rows.append(dict(z=z,cube=x,orientation=ori,analytic=a.tolist(),analytic_tail=e.tolist(),
                         direct=b.tolist(),quadrature_error=float(err),delta=delta))
    return rows

def test_conditional():
    conditional_cases()

def archive_cases():
    assert not (set(SEEDS)&set(PILOT) or set(SEEDS)&set(ALTERNATE) or set(PILOT)&set(ALTERNATE))
    archive=read('v20napair')
    assert len(archive['points'])==9
    rows={}
    for z,d in archive['points'].items():
        ref=reference(z)
        r=summarize(d['components'],ref,d['control'])
        for key in r:assert scaled(np.asarray(d[key]),np.asarray(r[key]))<1e-12
        k=len(d['seeds'])**.5
        diff=np.r_[d['pole']-ref[0],np.array(d['endpoint'])-ref[1:]]
        zscores=k*diff/np.r_[d['pole_sd'],d['endpoint_sd']]
        assert max(abs(zscores))<4
        rows[z]=zscores.tolist()
    a=estimate(.5);b=read('v20napair_alternate')
    assert abs(a['finite']-b['finite'])<4*math.hypot(a['stderr'],b['stderr'])
    # Recompute one nested scramble prefix directly from units.
    replay=sample(.5,14,a['seeds'][0],orient=a['orientation'][0]).sum(1).mean(0)
    assert scaled(replay,np.array(a['prefixes']['14']['components'][0]))<5e-9
    return rows

def test_archive():
    archive_cases()

def precision_cases():
    x=qmc.Sobol(5,scramble=True,seed=119).random_base2(11)
    d={}
    for z in (.01,.5,.99):
        a=unit(z,x);b=unit(z,x,wide=True)
        u=np.max(abs(a-b));e=abs(a-b).mean((0,1))
        assert e.max()<1e-5 and np.isfinite(u)
        d[str(z)]=dict(max_abs=float(u),mean_abs=e.tolist())
    return d

def test_precision():
    precision_cases()

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--save',action='store_true')
    args=parser.parse_args()
    results=dict(local=local_cases(),moments=moment_cases(),conditional=conditional_cases(),
                 archive_standardized_differences=archive_cases(),wide_check=precision_cases())
    if args.save:
        (root/'results/v20napair_check.json').write_text(json.dumps(results,indent=1)+'\n',encoding='utf8')
    print(results['local'])
    print('moment discrepancy',max(row['delta'] for row in results['moments']))
    print('conditional discrepancy',max(row['delta'] for row in results['conditional']))
    print('FAf pair tests passed')
