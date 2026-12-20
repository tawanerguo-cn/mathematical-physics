"""Primary and same-secondary finite sums for arbitrary open angles."""
from v20ab_allps import label
from v20ab_pptensor import total,ROOT
from v20ab_sstotal import charts,evaluate
import math,numpy as np,json,sys,time
def ppfile(z,q):return ROOT/f'results/v20ab_PPfull_{label(z)}_{q}.json'
def ssfile(z,q):return ROOT/f'results/v20ab_SSfull_{label(z)}_{q}.json'
def primary(z,quality=0):
    base=int(24+max(0,round(4*math.log(.25/(1-z)))))
    n=base+quality
    scale=1.23 if not quality else 1.39
    d=total(n,scale,z=z)
    d['z']=z
    print(z,'PP',n,d['coeffs'],round(d['seconds'],2),flush=True)
    return d
def secondary(z,quality=0):
    t0=time.time();rows=[]
    for hi in (False,True):
        for i,(b,e) in enumerate(charts(hi)):
            m=(14 if hi else 13)+quality
            n=[m]*4
            sc=[1.25]*4
            for j,r in enumerate(e['M']):
                if r==(0,1,0,0):
                    sc[j]=min(9.,1.1/math.sqrt(z))
                    n[j]+=int(round(max(0,-math.log(2*z))))+1
                if r==(1,0,0,0) and z>.7:
                    sc[j]=min(6.,.88/(1-z)**.25)
            if hi and i in (6,7,20):
                n[1]+=3;n[2]+=3;n[3]+=5
                sc[1]=min(14.,1.6/math.sqrt(z))
                sc[2]=1.48;sc[3]=1.58
            if quality:sc=[a*1.11 for a in sc]
            li=(5,1) if quality else (4,1)
            v,d=evaluate(b,e,n,sc,hi,li,cut=3,z=z)
            assert np.isfinite(v)
            rows.append(dict(high=hi,i=i,bits=b,M=e['M'],n=n,sc=sc,lift=li if hi else None,value=v/2,tail=[x/2 for x in d]))
    val=math.fsum(e['value'] for e in rows)
    print(z,'SS',val,round(time.time()-t0,2),flush=True)
    return dict(z=z,quality=quality,charts=rows,seconds=time.time()-t0,value=val)
def run(z,quality=0):
    for fn,calc in [(ppfile,primary),(ssfile,secondary)]:
        dest=fn(z,quality)
        if dest.exists():continue
        v=calc(z,quality)
        dest.write_text(json.dumps(v,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):run(float(arg))
