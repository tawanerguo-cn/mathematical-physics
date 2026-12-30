"""Apply the four-body split before multiplying polynomials.
Eliminate m=1-g-A-B to keep the largest intermediate tensor five-dimensional.
"""
from s4m3 import *
from collections import defaultdict
from resource import getrusage,RUSAGE_SELF
ring=fmpq_mpoly_ctx.get(('g','A','B','D','E'))
def split_first(n,cross):
    g,A,B,D,E=ring.gens()
    m=1-g-A-B
    ss=g,(A+D)/2,(A-D)/2,(B+E)/2,(B-E)/2,m
    if cross:ss=ss[1],ss[0],ss[2],ss[3],ss[5],ss[4]
    p=born_poly(n,n,ss)
    v=sum(kernels(n,ss))
    print('degrees',n,cross,len(p),len(v),flush=True)
    q=p*v
    print('expanded',len(q),'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
    parts=defaultdict(dict)
    for k in range(len(q)):
        i,j,l,u,w=q.monomial(k)
        if (u+w)%2==0:parts[u,w][i,j,l,0]=q.coefficient(k)
    del q
    result=out.constant(0)
    for (u,w),p in parts.items():
        O=omega((u,w,0))
        result+=out.from_dict(p)*out.from_dict({k[:4]:v for k,v in O.to_dict().items() if not any(k[4:])})
    return dump(transform(result*(4 if cross else 2),4))

def run(n):
    t=time.time()
    v={k:split_first(n,c) for k,c in [('same',False),('cross',True)]}
    d=dict(L=n,K=n,J=n,convention='Q=1, Born, stripped kappa, global soft map, Gs part of matched only, finite orders',coefficients={'sum':v})
    d['nine_z']={}
    mp.dps=55
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        b=value(d,z)
        d['nine_z'][z]={'sum':{k:mp.nstr(t,35) for k,t in b['sum'].items()}}
    print(n,time.time()-t,d['nine_z']['0.5'],'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
    file=path(n,n,n)
    if file.exists():
        ref=json.loads(file.read_text())
        err=max(abs(mp.mpf(v['sum'][k])-mp.mpf(ref['nine_z'][z]['sum'][k])) for z,v in d['nine_z'].items() for k in ('same','cross'))
        print('compare',err,flush=True)
        assert err<mp.mpf('1e-32')
    else:file.write_text(json.dumps(d,separators=(',',':'))+'\n')
if __name__=='__main__':
    for n in (sys.argv[1:] or ['3','4']):run(int(n))
