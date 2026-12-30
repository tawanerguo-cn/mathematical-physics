"""Bare two-contour result for RR shape 367. Interface mirrors v20rb14."""
from v20recoil367_eval import *
from v20recoil367_raw import input367,data_extra
from v20cl_run import circle,dump
from v20master_rr import evaluate,collect
from shutil import copyfile
from hashlib import sha256
settings=((8,'.0019',198),(10,'.0011',237))
checks=((183,'1e-12'),(238,'1e-17'))
def compile367(T):
    assert len(T)==1 and T[0][0]==367 and tuple(T[0][1])==(5,7,12,14,15,15)
    assert len(T[0][2])==2172
    return 10
def at(angles,settings=settings,progress=False):
    """Full Euler transport for any finite set of open angles and C_parameter."""
    from v20rrsum_eval import function,circle as project,delta
    tab=compile367(data_extra((367,)))
    fun=function(transfer)
    def solve(h,N,z,shift,reg):return fun(h,tab,N,z,shift)
    solver=solve,{367:{'FFF','FFA','FAA'}},980
    data=[project(solver,list(angles),setting,j,progress)['367']for j,setting in enumerate(settings)]
    return data[1],{z:str(delta(data[0][z],data[1][z]))for z in data[1]}
def regenerate(cap=10):
    """Construct both the exact rational b=.043 reduction and its formal b series."""
    from v20recoil367_raw import cached
    from v20recoil367_red import run as reduce
    cached(True)
    for n in (1,cap):
        for m in range(4):reduce(m,n)
    return copy(cap)
def copy(n=10):
    out={}
    for k in [1,n]:
        for i in range(4):
            src=root/f'build/v20recoil367/red{i}_{k}.json.gz'
            dst=root/f'results/v20recoil367_red{i}_{k}.json.gz'
            if src.exists():copyfile(src,dst)
            out[dst.name]=sha256(dst.read_bytes()).hexdigest()
    return out
def node(h,n,N,angles,shift=None):
    b=(h-1).mid();ctx.prec=960
    code='_'.join(x.mid().str(32,radius=False)for x in (b.real,b.imag))
    dest=root/f'build/v20recoil367/node_{N}_{n}_{code}_{str(shift)}.json'
    dest.parent.mkdir(exist_ok=True,parents=True)
    if dest.exists():
        data=json.loads(dest.read_text(encoding='utf8'))
        return {(367,c):{u:C(x,y)for u,(x,y)in row.items()}for c,row in data.items()}
    data=transfer(h,n,N,angles,shift)
    assert all(v.is_finite()for row in data.values()for v in row.values())
    def fmt(x):return x.mid().str(72,radius=False)
    result={c:{u:[fmt(v.real),fmt(v.imag)]for u,v in row.items()}for (i,c),row in data.items()}
    dest.write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
    return data
def run():
    T=data_extra((367,))
    n=compile367(T);idx,e,tr=T[0]
    sha=copy(n)
    start=time.monotonic();ctx.prec=840;h=C('1.043')
    ref=evaluate(collect(T),h-1,149)
    check=[]
    for N,shift in checks:
        vals=node(h,1,N,('0.5','M1'),shift)
        assert set(vals)==set(ref)
        rel={str(i)+'_'+c:float(abs(y['M1']/ref[i,c][1]-1))for (i,c),y in vals.items()}
        check.append(dict(N=N,shift=shift,M1_relative=rel,
                          direct={c:v[1].real.mid().str(32,radius=False)for (_,c),v in ref.items()},
                          measured={c:v['M1'].real.mid().str(32,radius=False)for (_,c),v in vals.items()}))
        print(N,max(rel.values()),time.monotonic()-start,flush=True)
    assert max(rel.values())<1.e-10
    def project(b,tab,angles,N):
        W=node(1+b,tab,N,angles)
        V=defaultdict(dict)
        for (i,c),row in W.items():
            for k,v in row.items():V[k][c]=v
        return {tuple(e):V}
    a,d=[circle(n,*cfg,which=['0.5'],evaluate=project)for cfg in settings]
    err={e:max(float(abs(v-u)/(1+abs(v)))for z,D in S.items()for c,L in D.items()for v,u in zip(L,a[e][z][c]))for e,S in d.items()}
    values=dump(d)
    out=dict(scope='Bare RR 1+4, centre angle z=1/2. Only shape 367.',ids=[idx],masks=[e],
             records=len(tr),b='-epsilon',powers=list(range(-6,1)),settings=settings,
             scaled_shift=err,M1_checks_b043=check,values=values.pop('sum'),shapes=values,lower=dump(a)['sum'],reductions=sha)
    print(err,out['values'],time.monotonic()-start,flush=True)
    assert max(err.values())<1e-10
    dest=root/'results/v20recoil367.json'
    path=dest.with_suffix('.part')
    path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    path.replace(dest)
    return out
if __name__=='__main__':
    if '--regenerate'in sys.argv:regenerate()
    run()
