"""Independent log-mass slabs of FFf, replacing the old phase-space sampling.

At each node use the exact PP/PG and PS/GS sphere primitives. Subtract
the exact logarithmic polynomial before quadrature. The exact finite
remainder of the integrated massive antenna is added on each slab.
"""
import json,time,sys,math,csv
import numpy as np
from v20ab_mass import ps,PP,bind,ROOT,gauss
from primary_slice import counter

def poly(z):
    prm=json.loads((ROOT/'results/primary_match.json').read_text(encoding='utf-8'))['points'].get(str(z))
    if prm is None:
        import loc3
        from mpmath import mp
        with mp.workdps(35):prm=loc3.evaluate(str(z))
    return np.array(prm['soft_mass_poly'],float)*2/3,float(prm['F0'])*2/3
def node(z,t,level,b,p):
    # On-shell approach broadens the asinh domain, mostly in the c integral.
    u=np.exp(-t)
    if level==0:
        n=(11+int(.7*t),14+2*int(t),10+int(.6*t))
        m=24
    elif level==1:
        n=(17+int(.8*t),18+3*int(t),14+int(.6*t))
        m=32
    else:
        n=(22+int(t),26+3*int(t),18+int(.9*t))
        m=44
    t1=time.time()
    mix=ps(z,u,n,b,1)
    pp,pg,total,pole=PP(z,u,m,p,True)
    return dict(u=u,t=t,n=list(n),m=m,pp=pp,pg=pg,ps=mix,total=total+mix,
                pole=pole,seconds=time.time()-t1)
def slab(z,i,level,b,p,points):
    pol,F=poly(z)
    t,w=gauss(points)
    L=math.log(10)
    rows=[]
    for f,wi in zip(t,w):
        d=node(z,L*(i+f),level,b,p)
        d['sub']=d['total']-np.polynomial.polynomial.polyval(-d['t'],pol)
        d['weight']=L*wi
        rows.append(d)
    def off(j):
        t=j*L
        return t*((pol[0]-F)-pol[1]*t/2+pol[2]*t*t/3) - 2*counter(z,10.**(-j),160)/3
    c=off(i+1)-off(i)
    out=dict(z=z,decade=i,level=level,points=points,rows=rows,correction=c,
             result=sum(d['weight']*d['sub'] for d in rows)+c,
             timing=sum(d['seconds'] for d in rows))
    return out
def run(z,level,count,points,quadPP=False):
    b,p=bind(False),bind(quadPP,True)
    name='v20ab_R_'+str(z)+'_L'+str(level)+'_'+str(points)+('q' if quadPP else '')+'.json'
    dest=ROOT/'results'/name
    res=json.loads(dest.read_text(encoding='utf-8')) if dest.exists() else []
    for i in range(len(res),count):
        d=slab(z,i,level,b,p,points)
        res.append(d)
        print(z,level,points,i,d['result'],max(abs(r['pole']) for r in d['rows']),
              'last',d['rows'][-1]['sub'],'time',d['timing'],flush=True)
        dest.write_text(json.dumps(res,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('partial R',sum(d['result'] for d in res),flush=True)
    return res
if __name__=='__main__':
    run(float(sys.argv[1]),*map(int,sys.argv[2:5]),'--quadPP' in sys.argv)
