"""Independent moments and resumable projected Laurent nodes for mask 361."""
from v20rb14_s12edge import *
from v20master_rr import evaluate,collect
from v20rb9_run import run
def execute(work):
    T=data_extra((361,))
    st=time.monotonic()
    cache=root/'build/v20rb14/nodes361'
    cache.mkdir(exist_ok=True,parents=True)
    def stable(h,tab,N,angles=('0.5',),shift=None):
        hs=h.real.mid().str(32,radius=False)+'_'+h.imag.mid().str(32,radius=False)
        path=cache/f"{N}_{hs}_{str(shift)}.json"
        if path.is_file():
            ctx.prec=900
            values=json.loads(path.read_text(encoding='utf8'))
            return {(361,c):{z:C(r,i)for z,(r,i) in row.items()}for c,row in values.items()}
        V=transfer5(h,tab,N,angles,shift,True)
        assert all(v.is_finite()for row in V.values()for v in row.values())
        values={c:{z:[v.real.mid().str(78,radius=False),v.imag.mid().str(78,radius=False)]for z,v in row.items()}for (i,c),row in V.items()}
        path.write_text(json.dumps(values,indent=1)+'\n',encoding='utf8')
        return V
    if work=='run':
        run(T,compile5,stable,'361',configs=((8,'.0024',194),(10,'.0015',232)),
            checks=((194,'1e-11'),(232,'1e-16')),prefix='v20rb14')
        return
    tab=compile5(T,True)
    print('compiled',time.monotonic()-st,flush=True)
    h=C('1.043')
    ref=evaluate(collect(T),h-1,146)
    results=[]
    opts=((194,'1e-11'),(232,'1e-16'))
    for N,shift in opts[:2 if work=='second'else 1]:
        V=stable(h,tab,N,('0.5','M1'),shift)
        out={}
        for k,r in V.items():
            err=float(abs(r['M1']/ref[k][1]-1))
            print(k,r['0.5'].str(15),err,time.monotonic()-st,flush=True)
            out[k[1]]=dict(centre=r['0.5'].real.mid().str(22,radius=False),
                           moment=r['M1'].real.mid().str(22,radius=False),
                           direct=ref[k][1].real.mid().str(22,radius=False),relative=err)
        assert max(z['relative']for z in out.values())<1e-8
        results.append(dict(N=N,shift=shift,values=out))
        data=dict(scope='Bare RR 1+4 at b=0.043 only. No Laurent coefficients.',id=361,mask=T[0][1],
                  b='0.043',records=len(T[0][2]),checks=results)
        (root/'results/v20rb14_361probe.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    execute(sys.argv[1]if len(sys.argv)>1 else 'probe')

