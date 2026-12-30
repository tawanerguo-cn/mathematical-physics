"""Closed J=1 unit-volume vector inclusive integrals from the independent Lorentz-cone transform."""
from cdrq5_laplace import F,ROOT,h,orbit,scalar,defaultdict,prod,sp,json,pack,Projection,convert
from cdr_project5 import make,labels
import time
def coeffs(P):
    out=defaultdict(F)
    for m,x in P.to_dict().items():
        assert sum(m)<=4
        out[orbit(tuple(map(int,m)))]+=x
    return {m:x for m,x in out.items() if x}
def rat(x):return sp.Rational(int(x.p),int(x.q))
def grid(D):
    return {key+'_'+name:poly for key in ('g','i','q','s') for name,poly in zip(labels[key],make(key,D),strict=True)}
def run():
    start=time.time()
    xs=(4,5,6,7,8)
    tables=[]
    for D in xs:
        tables.append({name:coeffs(P) for name,P in grid(D).items()})
        print('D',D,'orbit supports',list(map(len,tables[-1].values())),'time',time.time()-start,flush=True)
    basis=[prod((2+2*h-j)/(k-j) for j in xs if j!=k) for k in xs]
    vals={};res={}
    for name in tables[0]:
        mats=[t[name] for t in tables]
        mon=sorted(set().union(*mats))
        poly={m:sp.expand(sum(b*rat(v.get(m,F(0))) for v,b in zip(mats,basis))) for m in mon}
        res[name]=poly
        vals[name]=sp.factor(sum((f*scalar(m) for m,f in poly.items()),sp.Integer(0)))
        print(name,vals[name],flush=True)
    names=('FFF','FFA','FAA','FFf','FAf','Fff','S')
    full={k:sp.factor(sum((v for n,v in vals.items() if n.split('_')[1]==k),sp.Integer(0))) for k in names}
    # The n_f^2 sector has no five-body cut at this order.
    data=dict(h='(D-2)/2',unit='J=1 covariant prescription, includes spin, symmetry and Born 1/4, divide out phase volume; norm() not included.',
              encoding='p,q = coefficients from constant term up. g=qqbar ggg (incl ghosts), i=exchange, q=direct, s=singlet.',
              samples=list(xs),parts={k:pack(v) for k,v in vals.items()},total={k:pack(v) for k,v in full.items()},checks=[])
    # These points share no D with the spin-polynomial sampling grid except D=4.
    for a,b in [(1,1),(3,4),(5,4),(11,9),(9,2),(11,1),(25,3)]:
        t=sp.Rational(a,b);D=2+2*convert(t)
        proj=Projection(D)
        refs={}
        for name,P in grid(D).items():
            agg={m:convert(v.subs(h,t)) for m,v in res[name].items()}
            assert coeffs(P)=={m:x for m,x in agg.items() if x}
            target=convert(vals[name].subs(h,t))
            inc=proj.inclusive(P)
            assert target==inc,(D,name,target,inc)
            refs[name]=str(target)
        print('checked D',D,refs,'time',time.time()-start,flush=True)
        data['checks'].append(dict(D=str(D),values=refs))
    print('total',full,flush=True)
    (ROOT/'results/cdrq5_all_inc.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':run()
