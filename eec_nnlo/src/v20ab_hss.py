"""Tensor log moments for the seven SS charts. Finite sums, no fitted constants."""
from v20ab_hpp import ROOT,grid,ctx,arb
from functools import lru_cache
import ctypes as ct
import os,json,time

@lru_cache(None)
def binding(quad):
    path=ROOT/'build/v20ab_hss'/('hss'+('q' if quad else 'l')+('.dll' if os.name=='nt' else '.so'))
    if not path.exists():
        from v20ab_hss_build import build
        build(quad)
    lib=ct.CDLL(str(path),winmode=0) if os.name=='nt' else ct.CDLL(str(path))
    f=lib.hss
    f.argtypes=[ct.c_char_p,ct.c_int,ct.POINTER(ct.c_char_p),ct.POINTER(ct.c_char_p),ct.c_char_p]
    f.restype=None
    return f

@lru_cache(None)
def tab(n):
    with ctx.workdps(66):
        return [x.str(45,radius=False).encode() for a,w in grid(n) for x in (a,*w[:3])]

def maps(z,alternate=False):
    if not alternate:return [[1,1,1] for _ in range(7)]
    a=round(.87*(1-float(z))**.18,5)
    b=round(1.12/float(z)**.44,5)
    if alternate=='lowz':
        return [[a,b,1.08],[a,a,.92],[a,a,1.08],[a,a,.91],[a,b,.94],[a,b,b],[a,b,a]]
    return [[a,b,1.08],[a,a,.92],[a,a,1.08],[a,a,.91],
            [a,b,.94],[a,1.08,b],[a,.9,a]]

def solve(z,n,quad=False,point=None,alternate=False):
    table=tab(n) if point is None else [str(x).encode() for v in point for x in (v,1,0,0)]
    values=(ct.c_char_p*len(table))(*table)
    out=ct.create_string_buffer(420)
    chart=[str(t).encode() for v in maps(z,alternate) for t in v]
    transforms=(ct.c_char_p*len(chart))(*chart)
    binding(quad)(str(z).encode(),n if point is None else -3,values,transforms,out)
    return [arb(out.raw[60*i:60*i+60].split(b'\0')[0].decode()) for i in range(7)]

def table(zs,orders=(20,32),quad=False,alternate=False):
    label='_lowz' if alternate=='lowz' else '_mapped' if alternate else ''
    dest=ROOT/'results'/('v20ab_hss'+('_q' if quad else '')+label+'.json')
    out=json.loads(dest.read_text(encoding='utf-8')) if dest.exists() else []
    ref={q['z']:q for q in json.loads((ROOT/'results/v20ab_join_L2_44q.json').read_text(encoding='utf-8'))}
    with ctx.workdps(46):
        for z in zs:
            for n in orders:
                if any(row['z']==z and row['n']==n for row in out):continue
                started=time.time()
                values=solve(z,n,quad,alternate=alternate)
                result=sum(values)
                assert result.is_finite()
                diff=float(result)-ref[z]['H_SS'] if z in ref else None
                r=dict(z=z,n=n,precision='binary128' if quad else 'long double',
                    sectors=[a.str(30,radius=False) for a in values],sum=result.str(26,radius=False),maps=maps(z,alternate),
                    diff_vs_L2=diff,elapsed=time.time()-started)
                print(z,n,r['sum'],diff,r['elapsed'],flush=True)
                out.append(r)
                dest.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':
    import sys
    table([float(sys.argv[1])],list(map(int,[s for s in sys.argv[2:] if not s.startswith('--')])) or [20,32],
          '--quad' in sys.argv,'lowz' if '--lowz' in sys.argv else '--mapped' in sys.argv)
