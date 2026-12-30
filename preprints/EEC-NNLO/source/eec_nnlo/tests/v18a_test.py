"""Check archived closure algebra and optionally re-evaluate independent callbacks."""
import json,sys,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
def full():
    from v17a_match import inspect,chart,table,make,mp
    import v18a as ab,v18a_d as d
    from v5d5_scan import sample as old
    err=lambda x,y:float(np.max(abs(x-y)/(1+abs(x)+abs(y))))
    g=ab.qmc.Sobol(9,seed=71015).random_base2(9)
    e=err(d.sample(g),old(g,5,d.CUT)[:,27:-1:32])
    ep=er=0
    for x in g[:32]:
        p,a,t,c=inspect(5,10,x=x)
        y=ab.point(p)
        b=np.zeros(2,np.longdouble)
        for j,h,k,_ in table:
            K=sum(q for i,q in enumerate(p)if i+1!=j)
            t0=K[3]**2-np.sum(K[:3]**2)
            b[int(k=='Y')]+=chart(p/np.sqrt(t0),j,h,k)[1]/t0**3
        ep=max(ep,err(y[4:],b))
        er=max(er,err(y[:2],np.array([sum(t[0,0]),np.sum(t[0,1:])])))
    soft=[]
    for dlt in ('1.e-4','1.e-6','1.e-8'):
        row=[]
        for j in (3,4,5):
            p0=make(5,[],[j],mp.mpf(dlt))
            p=np.array([[str(x) for x in (*v,z)]for v,z in p0],dtype=np.longdouble)
            y=ab.point(p)
            row.append(max(err(y[2+i],y[4+i]) for i in ({3:[0,1],4:[1],5:[0]}[j])))
        soft.append(row)
    res=dict(D=e,P=ep,AB=er,soft=soft);print(res)
    assert e<1.e-8 and ep<1.e-5 and er<1.e-5 and max(soft[-1])<1.e-4
    (ROOT/'results/v18a_verify.json').write_text(json.dumps(res)+'\n')
def quick():
    load=lambda s:json.loads((ROOT/'results'/('v18a'+s+'.json')).read_text())
    d=load('_d')
    for s in ['','_repair']:
        r=load(s);y=np.array(r['values']);a,b,w,u,p,q,rp,wp,ab=y.T
        assert r['cuts']==d['cuts']
        assert np.allclose(72*(a-w+p)+8*(b-u+q),rp)
        assert np.allclose(wp+rp,ab) and np.allclose(72*a+8*b,ab)
    t=load('_verify')
    assert max(t['soft'][-1])<1e-4 and max(t['D'],t['AB'],t['P'])<1e-5
    from v18a_arc import verify
    assert verify()['max_error']<1e-9
    disk=load('_disk')
    assert len(disk)==7 and max(abs(row['x']-row['y']) for row in disk)<1e-9
    assert max(abs(row["x"]-row["closed"]) for row in disk)<1e-9
    print('v18a common cut projection OK')
if __name__=='__main__':
    if '--full' in sys.argv:full()
    else:quick()
