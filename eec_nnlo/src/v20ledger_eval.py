"""Evaluate only the 86 complete raw RR families at arbitrary interior z values."""
import argparse,json,time
from functools import lru_cache
from collections import defaultdict
import v18answer as separate
import v20cl as cl
import v20cl_four as quartet
import v20rec_kernel as rec
from v20rec_two_kernel import two_raw
from v20rec_triple import triple_raw
from v20rec_run import point
from v20ledger import read,write,colors,weights
from flint import acb as C,ctx
from mpmath import mp

@lru_cache(None)
def tables():
    return (separate.assemble(),read('v18two'),cl.read(),quartet.compile4(quartet.read4()),
            {k:rec.load(k)for k in ('plain','mixed5','mixed13','joint','two')})
def complete(b,pts,N):
    t,v,tc,tq,r=tables()
    vals={z:defaultdict(lambda:C(0)) for z in pts}
    h=1+mp.mpc(b.real.mid().str(50,radius=False),b.imag.mid().str(50,radius=False))
    i=separate.scalar(h,t,N+24)
    j=separate.moments(h,v)
    for z in pts:
        x=mp.mpf(z)
        a,d=separate.basis(h,x)
        norm=separate.norm(h)*separate.shape(h,x)
        S={c:norm*v for c,v in i.items()}
        for c,(s,k) in j.items():S[c]+=a*s+d*k
        for c,y in S.items():vals[z][c]+=C(str(y.real),str(y.imag))
    for q in (cl.raw(b,tc,pts,N),quartet.value4(b,tq,pts,N+12)):
        for row in q.values():
            for z,S in row.items():
                for c,w in S.items():vals[z][c]+=w
    for k,table in r.items():
        f=two_raw if k=='two' else triple_raw if k in ('mixed13','joint')else rec.raw
        for z,S in f(b,table,N+24 if k=='two' else N,pts).items():
            for (idx,c),w in S.items():vals[z][colors[c]]+=w
    for z,row in vals.items():
        row['SU3_nf5']=sum(row[c]*n/d for c,(n,d) in zip(colors,weights))
        assert all(v.is_finite()for v in row.values())
    return vals
def evaluate(pts,n=28,r='0.014',N=132,progress=False):
    pts=list(map(str,pts))
    if not pts or len(set(pts))!=len(pts) or not all(0<float(x)<1 for x in pts):raise ValueError('choose distinct 0<z<1')
    assert n%2==0 and n>=8 and 0<float(r)<.1 and N>=60
    ctx.prec=304;mp.dps=52
    out={z:{c:[C(0)]*5 for c in list(colors)+['SU3_nf5']}for z in pts}
    t=time.perf_counter()
    for j in range(n//2+1):
        b=point(n,r,j)
        w=C(1 if j in (0,n//2)else 2)/n
        for z,row in complete(b,pts,N).items():
            for c,x in row.items():
                for p in range(5):out[z][c][p]+=(x*b**(4-p)*w).real
        if progress:print('contour',j+1,n//2+1,round(time.perf_counter()-t,2),flush=True)
    return {z:{c:[x.real.mid().str(26,radius=False)for x in arr]for c,arr in row.items()}for z,row in out.items()}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('z',nargs='+')
    p.add_argument('--n',type=int,default=28)
    p.add_argument('--r',default='0.014')
    p.add_argument('--order',type=int,default=132)
    p.add_argument('--test',action='store_true')
    opt=p.parse_args()
    data=evaluate(opt.z,opt.n,opt.r,opt.order,True)
    if opt.test:
        ref=read('v20ledger_answer')['values']
        exact=read('v20ledger_exact')
        import v17check as ck
        import sympy as s
        delta=max(abs(mp.mpf(x)-mp.mpf(y))/(1+abs(mp.mpf(y))) for z,row in data.items()if z in ref for c,L in row.items()for x,y in zip(L,ref[z][c]))
        high=max(abs(mp.mpf(row[c][k+4])-ck.at(ck.evaluator(s.sympify(exact['angular']['covered'][c])),z))/(1+abs(mp.mpf(row[c][k+4])))for z,row in data.items() for c,k in exact['b_power'].items())
        assert delta<mp.mpf('1e-9') and high<mp.mpf('1e-9'),(delta,high)
        print('common contour vs archives',delta,high)
        write('v20ledger_recheck',dict(scope='Single shared contour for 86 families, b=-epsilon, Born dz',powers=list(range(-4,1)),values=data,
            cfg=[opt.n,opt.r,opt.order],max_scaled_vs_archive=str(delta),max_scaled_vs_residue=str(high)))
    else:print(json.dumps(data,indent=1))
