"""FAf side points in the existing Born-normalized secondary-mass subtraction."""
from pathlib import Path
import sys,time,json
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
import v20na as na
import numpy as np

sides=(.01,.05,.1,.9,.95,.99)
work=na.ROOT/'build'/'v20ninefa'
out=na.ROOT/'results'


def path(z,k,what):
    return work/f'{int(round(100*z)):02d}_{k}_{what}.json'


def load(z,k,what):
    return json.loads(path(z,k,what).read_text(encoding='utf8'))


def part(z,k,what):
    f=path(z,k,what)
    if f.exists():return load(z,k,what)
    work.mkdir(parents=True,exist_ok=True)
    tic=time.monotonic()
    print('begin',z,k,what,usage(),flush=True)
    if what=='base':
        if k<2:
            from v20na_angles import blocks
            d=blocks(z,k,ps=False)
        else:
            import v20nasoft as soft,v20nasoft_v as shifted
            import v20na_ppsum as pp,v20napg_sum as pg
            n,m,scale={2:(25,28,2.2),3:(30,34,3.25),4:(32,36,4.8)}[k]
            ss=soft.evaluate(z,34,3)
            ss['PS']=shifted.evaluate(z,34,3).tolist()
            d=dict(z=z,level=k,S={c:ss[c]for c in ('PP','SS','PS')},
                   order=dict(PG=n,PP=m,S=34),scale=scale)
            d['PG']=pg.evaluate(z,n,scale=scale,quad=False)['total']
            d['PP']=pp.evaluate(z,m,scale=scale)['total']
        print('nu3 check',z,k,d['PG'][1]+d['PP'][1][1]-d['S']['PP'][1][0]-na.getrow(z)['D'][0],flush=True)
    elif what=='ps':
        from v20na_refine import evaluate
        n=(7,10,12)[k]
        d=evaluate(z,n,n,n,n+2,outer=13+k,low=.0035,high=.036)
    elif what=='virt':
        from v20virt_fgrid import solve
        n,m=((8,5),(12,7),(15,9))[k]
        cut=.02/(4*z*(1-z))
        d=solve(z,n,m,(1.36,1.11,2.0),cut=cut)
        d['cut']=cut
    elif what=='secondary':
        from v20ninefa_spectrum import probe
        probe(z,(k,))
        return load(z,k,what)
    else:raise ValueError(what)
    d['seconds']=time.monotonic()-tic
    f.write_text(json.dumps(d,indent=1,allow_nan=False,default=float)+'\n',encoding='utf8')
    print('done',z,k,what,round(d['seconds'],2),usage(),flush=True)
    return d


if __name__=='__main__':
    for z in map(float,sys.argv[3:]):
        for k in map(int,sys.argv[2]):
            for w in sys.argv[1].split(','):
                part(z,k,w)
