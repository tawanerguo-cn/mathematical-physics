"""Generate homogeneous scalar tables in g,r,t,l odds."""
from v20cmab_form import *
from flint import fmpz_mpoly_ctx
from math import lcm
import numpy as np,sys
R=fmpz_mpoly_ctx.get(('g','r','t','l'))
g,r,t,l=R.gens()
alpha=t*(g*(1-t)+(1-g)*r)
beta=t*(g*(1-t)+(1-g)*(1-r))
mass=g*t*t
def mapped(p):
    for i,v in enumerate((l,r,g,t)):
        j=(3,1,0,2)[i]
        d=int(p.degrees()[j])
        tab=[{}for _ in range(d+1)]
        for a,c in p.terms():
            e=list(a);k=e[j];e[j]=0
            tab[k][tuple(e)]=c
        p=sum(R.from_dict(e)*v**k*(1+v)**(d-k)for k,e in enumerate(tab)if e)
    return p
def read(src):
    d=json.loads((RDIR/(src+'.json')).read_text())
    def convert(d):return C.from_dict({tuple(e[:4]):fmpq(*e[4:])for e in d})
    return {k:(convert(n),convert(d))for k,(n,d)in d.items()}
def transform(p):
    c0=lcm(*(int(c.denominator)for a,c in p.terms()))
    raw=R.from_dict({tuple(a):int(c*c0)for a,c in p.terms()})
    a=raw.compose(alpha,beta,mass,l)
    return mapped(a),a.degrees(),c0
def check(src):
    for k,(p,q)in read(src).items():
        st=time.time()
        a,deg,h=transform(p)
        ns=list(a.terms())
        max0=max(abs(int(c))for e,c in ns)
        print(src,k,len(p),len(a),deg,max0.bit_length(),round(time.time()-st,2),flush=True)
def compile_tables(src,tab):
    """Separate transformed numerators from positive denominator factors."""
    from math import prod
    keys=[]
    data={}
    entries={}
    def store(n,label=None):
        v,d,h=transform(n)
        terms=np.array([[*e,float(k)]for e,k in v.terms()],np.float64)
        if not label:
            label='den'+str(len(keys));keys.append(n)
            assert terms[:,-1].min()>0 or terms[:,-1].max()<0,(n,terms[:,-1].min(),terms[:,-1].max())
        assert all(int(i)<=int(j)for i,j in zip(v.degrees(),d))
        data[label]=terms
        entries[label]=dict(deg=list(map(int,d)),scale=int(h))
        return label
    for k,(n,d)in tab.items():
        if not n:continue
        store(n,k)
        coef,factors=d.factor()
        den=[]
        for f,p in factors:
            if f in keys:l='den'+str(keys.index(f))
            else:l=store(f)
            den.append([l,int(p)])
        entries[k].update(den=den,factor=float(coef))
    np.savez(RDIR/(src+'.npz'),**data)
    (RDIR/(src+'_meta.json')).write_text(json.dumps(entries),encoding='utf8')
def prepare(lst=None):
    for src in lst or [i+'_'+k for i in 'qg'for k in projectors]:
        if (RDIR/(src+'_meta.json')).exists():continue
        st=time.time()
        compile_tables(src,read(src))
        print('compiled',src,round(time.time()-st,2),flush=True)

def virtual():
    if (RDIR/'H_meta.json').exists():return
    data=json.loads((ROOT/'data/v20ab_hspin.json').read_text())
    def cv(p):
        return C.from_dict({tuple(e[:3])+(0,):fmpq(*e[3:])for e in p}).compose(A.n+u.n,B.n+u.n,u.n,x.n)
    raw=[[F(cv(n),cv(d))for n,d in row]for row in data]
    obj={}
    for tag,p in projectors.items():
        for j,vals in enumerate(zip(*raw)):
            z=p[0]*vals[0]+4*u*sum(r*w for r,w in zip(p[1:],vals[1:]))
            obj[tag+str(j)]=z.n,z.d
    compile_tables('H',obj)
def recoil():
    if (RDIR/'P_meta.json').exists():return
    from v20ab_fastpp_build import extract
    # Here the fourth input variable is h=1-r_emitted. The angular
    # primitive with a common-u subtraction has divided by r_emitted already.
    D=1-A-B-u
    obj={}

    for name,fs,rows0 in extract():
        num=sum(c*A.n**i*B.n**j*u.n**k*D.n**m*(1-x.n)**n*x.n**h for (i,j,k,m,n,h),c in rows0)
        obj[name]=(num,C.constant(1))
    compile_tables('P',obj)
    (RDIR/'P_den.json').write_text(json.dumps({name:fs for name,fs,rows0 in extract()}),encoding='utf8')

if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
    for key in 'qg':gen(key,projectors)
    virtual()
    recoil()
    prepare()
