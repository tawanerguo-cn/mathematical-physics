"""Independent vector-singlet side points in the v20 local-recoil scheme.
Run capped workers sequentially. The results are estimates, not enclosures.
"""
import os,sys,json,math,time,ctypes as ct
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1]
RESULT=ROOT/'results'
DATA=ROOT/'build'/'v20ninesing'
SIDES=('0.99','0.01','0.9','0.1','0.95','0.05')
def guard():
    for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[name]='1'
    from v20rfseven_guard import install
    install(930)
    if os.name=='nt':
        assert ct.windll.kernel32.SetPriorityClass(ct.c_void_p(-1),0x40)
    from flint import ctx
    ctx.threads=1

def record(path,rec):
    path.parent.mkdir(exist_ok=True,parents=True)
    t=path.with_suffix('.new')
    t.write_text(json.dumps(rec,ensure_ascii=False,allow_nan=False,indent=1)+'\n',encoding='utf-8')
    t.replace(path)
def read(path):return json.loads(path.read_text(encoding='utf-8'))
def path(z,k,j):
    return DATA/(k+str(j)+'_'+str(Fraction(str(z))).replace('/','_')+'.json')

def component(z,k,j):
    h=Fraction(str(z));f=float(h)
    if k=='Bqq':
        from v20sing_bsolve import run
        n=(30,45,60,72)[j]
        x=run(h.numerator,h.denominator,n,n+52,(1,-1,-1,1)[j])
        from flint import arb
        x['value']=float(arb(x['real']))
        x['residual']=max([float(abs(arb(x['imag'])).upper())]+[max(t['endpoint_negative_power']) for t in x['parts']])
        return x
    if k=='GP':
        from v20sing_gdirect import direct
        n=(32,56,88,116)[j]
        s,c=map(float,direct(f,n))
        return dict(value=s+c,same=s,cross=c,n=n)
    if k=='Bqg':
        from v20sing_mix_series import evaluate
        n=(12,24,32,48)[j]
        x=evaluate(f,n,'legendre' if j==2 else 'fejer')
        x['value']=x['sum']
        return x
    if k=='F':
        from v20sing_total import fermion
        x,_=fermion(h,j+1,False)
        x['value']=float(x['total'])
        return x
    if k=='RR':
        from v20srr import estimate
        m,n,rep,seed=((13,24,6,1901241),(15,36,6,2104563),(16,44,8,3914917),(17,48,8,5009113))[j]
        x=estimate(f,m=m,n=n,rep=rep,seed=seed)
        x['value']=x['mean']['total']
        return x
    raise ValueError(k)

def run(z,k,j):
    dest=path(z,k,j)
    if dest.exists():return read(dest)
    from v20rfseven_guard import usage
    start=time.perf_counter()
    print('start',z,k,j,flush=True)
    x=component(z,k,j)
    assert math.isfinite(x['value'])
    x.update(point=str(Fraction(str(z))),elapsed=time.perf_counter()-start)
    record(dest,x)
    print('done',z,k,j,x['value'],round(x['elapsed'],2),usage(),flush=True)
    return x

if __name__=='__main__':
    guard()
    z=sys.argv[1];j=int(sys.argv[2])
    for k in sys.argv[3:]or ['GP','Bqg','F','RR','Bqq']:run(z,k,j)
