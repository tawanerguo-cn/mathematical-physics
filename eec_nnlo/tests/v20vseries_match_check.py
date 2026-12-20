"""Word, coefficient, API and open-angle checks of rr3,rv3,H3."""
from hashlib import sha256
from flint import ctx,arb,fmpq_poly as P
from mpmath import mp
import gzip,json
import numpy as np
import v20vseries_match as a
import v20vvrest
import v20hard
def maxabs(x):return max(u.abs_upper()for u in x.flat)
def fmt(x):return x.mid().str(10,radius=False)
def run():
    names=['VV',*a.EXTRA]
    info=json.loads(gzip.decompress(a.WORDS.read_bytes()))
    out=dict(scope='H3 from matched GPL input, rr3 and rv3 from v20vvrest. All three share the same local factorisation.',word_closure=info['closure'],
      colors=a.COLORS,basis=a.BASIS,powers=a.POWERS,nmax=192,
      sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (a.WORDS,a.CACHE,a.s.WORDS,a.s.CACHE)})
    out['exact_checks']={}
    for coord in ('z','x'):
        d=[a.table(k,192,coord)for k in names]
        keys=set().union(*(set(p)for p in d))
        for key in keys:
            p,q,r,t=[h.get(key,P())for h in d]
            assert p+q+r==t
        out['exact_checks'][coord]=dict(rows=len(keys),indices=len(keys)*194)
    with mp.workdps(65),ctx.workdps(85):
        direct=v20vvrest.three('0.5',47,True)
        direct['H3']=v20hard.enclose('0.5',46)
        checks={}

        for layer in a.EXTRA:
            ref=direct[layer].T if layer!='H3'else direct[layer][None,:]
            results={}
            for coord,nmax in [('z',192),('x',100)]:
                q=a.enclose(layer,'0.5',nmax,coord,78,True)
                z=-1 if layer=='H3'else -5
                assert all(v.overlaps(u)for v,u in zip(q['total'][z:].flat,ref.flat,strict=True))
                diff=maxabs(q['sum'][z:]-ref)
                tail=maxabs(q['tail'])
                results[coord]=dict(nmax=nmax,overlap_count=ref.size,absolute_gap=fmt(diff),max_bound=fmt(tail))
            terms=list(a.iterate(layer,'0.5',0,96,digits=57))
            val=a.sum_row(layer,'0.5',0,96,digits=57)
            gap=max(abs(sum(v for n,v in terms)-val))
            assert gap<mp.mpf('1.e-53')
            results['iterate_vs_sum_row']=mp.nstr(gap,8)
            checks[layer]=results
            print(layer,results,flush=True)
        out['checks']=checks
    (a.RES/'v20vseries_match_checks.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
