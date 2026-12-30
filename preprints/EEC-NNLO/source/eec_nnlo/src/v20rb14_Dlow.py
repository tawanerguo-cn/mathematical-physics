"""Bounded single-core runner. One h node, one exact polynomial row in memory."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(980)
from v20rb14_Dcache import *
from v20rfseven_guard import usage
import runpy,sys,gc

def watch(msg='resident'):
    print(msg,*[round(x,1) for x in usage()],flush=True)

def at_h(code,h,N,debug=False):
    # Evaluate each polynomial while the gzipped exact row is open. The dense
    # h-coefficients are released before reading the next row.
    bits=920 if N<230 else 1100
    tabs=[{}for i in range(5)]
    last=-1
    with gzip.open(root/f'build/v20rb14/{code}.gz','rt',encoding='utf8')as f:
        info,top,meta=json.loads(next(f))
        for row in f:
            j,key,terms=json.loads(row)
            if debug and j!=last:watch('loading '+str(j));last=j
            table=defaultdict(lambda:defaultdict(dict))
            for a,b,c,r,d in terms:table[c][b][a]=Q(r,d)
            ctx.prec=1152
            raw={c:{b:AP([z.get(i,0)for i in range(max(z)+1)])for b,z in v.items()}for c,v in table.items()}
            ctx.prec=bits
            tabs[j][tuple(key)]={c:{b:AP([p(h).mid()])for b,p in v.items()}for c,v in raw.items()}
            del terms,table,raw
    E,Y,W,F,R=tabs
    if debug:watch('loaded')
    return info,top,E,Y,(*meta,W,F,R)

def at_point(h,code,N,angles,shift,mode='fast',debug=False,reg=None,steps=None):
    start=time.monotonic()
    tab=at_h(code,h.mid(),N,debug)
    if debug:print('loaded sec',time.monotonic()-start,flush=True)
    if mode in ('fast','low1','low2','low3'):
        from v20rb14_Douter import block
        if mode.startswith('low'):
            from v20rb14_Dleft import lowering
            block=lowering(mode!='low1',mode=='low3')
        def apply(*args,**kwargs):
            if debug:watch('start outer')
            if reg is not None:kwargs['reg']=reg
            if steps is not None:kwargs['steps']=steps
            out=block(*args,**kwargs)
            if debug:watch('end outer')
            return out
        V=transferD(h,tab,N,angles,shift,debug,True,apply)
    else:
        from v20rb9_fast import outer_fast
        def apply(*args,**kwargs):
            if debug:watch('start outer')
            out=outer_fast(*args,**kwargs)
            if debug:watch('end outer')
            return out
        V=transferD(h,tab,N,angles,shift,debug,False,apply)
    del tab
    gc.collect()
    watch('node seconds '+str(round(time.monotonic()-start,2)))
    return V

def test(code,mode='fast',N=224,grid=False):
    from v20ledger import points
    nref=224 if N==224 else 278
    path=next((root/f'build/v20rb14/Dnodes_{code}').glob(f'{nref}_1.043*.json'))
    ref=json.loads(path.read_text(encoding='utf8'))
    ctx.prec=400
    h=C('1.043')
    shift='1e-11'if N==224 else'1e-16'
    vals=at_point(h,code,N,points if grid else ('0.5','M1'),shift,mode,True)
    if grid:
        print('grid',[(c,z,x.mid().str(15))for (i,c),row in vals.items()for z,x in row.items()],flush=True)
    errors={f'{c}/{z}':float(abs((x.mid()-C(*ref[c][z]))/(1+abs(x.mid())))) for (i,c),row in vals.items()for z,x in row.items()if z in ref[c]}
    print('maximum scaled error versus full table',max(errors.values()),errors,flush=True)
    assert all(e<1e-18 for e in errors.values())
    return errors

if __name__=='__main__':
    work=sys.argv[1]
    if work=='test':
        test(sys.argv[2],sys.argv[3]if len(sys.argv)>3 else 'fast',
             next((int(s)for s in sys.argv[4:]if s.isdigit()),224),'grid'in sys.argv)
    elif work=='exec':
        sys.argv=sys.argv[2:]
        runpy.run_path(sys.argv[0],run_name='__main__')
    elif work in ('run','refine'):
        from v20rb14_Dprod import group
        for code in sys.argv[2:]:
            group(code,'stream'if work=='run'else'refine')
    elif work=='compiler':
        import subprocess
        dest=root/'build/v20rb14/dag.exe'
        dest.parent.mkdir(parents=True,exist_ok=True)
        subprocess.run(['g++','-O3','-std=c++17',root/'src/v20rb14_Dgraph.cpp','-lgmp','-o',dest],check=True)
    elif work in ('make','early'):
        from v20rb14_Dprod import group
        for code in sys.argv[2:]:
            group(code,'early'if work=='early'else'make_dag')
            gc.collect()
            watch('made '+code)
    else:raise ValueError(work)

