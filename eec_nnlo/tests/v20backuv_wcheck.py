"""Back-to-back W projection through the single pole after the second soft factor."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20backuv_w import *
from v20backuv import mp,np
from math import comb
def checks(nmax):
    low=table()
    t=table(cache(nmax))
    assert low=={k:q for k,q in t.items()if k[2]<=0}
    ref=ROOT/'results/v20backpole_wcheck.json'
    d=json.loads(ref.read_text(encoding='utf8'))
    independent={tuple(k):Q(q)for *k,q in d['rows']if k[2]<=nmax}
    assert independent=={k:q for k,q in t.items()if k[0]<3}
    y=P([0,1]);z=1-y
    v=P([comb(j+4,4)for j in range(nmax+2)])
    A=(3*z*(3-2*z)*(2-3*z)*v/2,(3-2*z)*(2*z*z-6*z+3)*v)
    for n in range(-1,nmax+1):
        for b,c,q in ((0,'FFF',4),(0,'FFA',4),(0,'FAA',1),(1,'FFf',2),(1,'FAf',Q(1,3))):
            for l,p in enumerate(A):
                assert t.get((b,c,n,l,0),0)==p[n+1]*q,(b,c,n,l)
    assert all(k<=b+1 for b,c,n,k,h in t)
    assert all(c!='S'or b>=3 for b,c,n,k,h in t)
    return dict(rows=len(t),nlp_rows=len(low),independent_to_b2=len(independent),
        independent_to_b2_nlp=sum(k[2]<=0 for k in independent),lo_spectrum=10*(nmax+2))
def err(v,ref):
    a=abs(v-ref)
    return dict(absolute=float(max(a.flat)),scaled=float(max((a/(1+abs(ref))).flat)),
        by_b_column=[float(max(x))for x in a.T])
def compare(nmax):
    out={}
    with mp.workdps(70):
        for label in ('99_100_66','19_20_60','9_10_60'):
            f=ROOT/f'results/v20fourw_fast_{label}.json'
            raw=json.loads(f.read_text(encoding='utf8'))
            q=Q(raw['z'])
            z=mp.mpf(int(q.p))/int(q.q)
            assert tuple(raw['colors'])==COLORS
            ref=np.array([[mp.mpf(x)for x in row[:4]]for row in raw['raw']],dtype=object)
            e={str(n):err(evaluate(z,n,path=cache(nmax)),ref)for n in (-1,0,2,4,nmax)if n<=nmax}
            out[mp.nstr(z,4)]=dict(source=f.name,by_order=e)
            if nmax==6:
                assert all(e[str(i)]['absolute']>e[str(j)]['absolute']for i,j in ((-1,0),(0,2),(2,4),(4,6)))
                assert e['6']['absolute']<{'99/100':3.e-8,'19/20':1.e-3,'9/10':.1}[raw['z']]
            print(mp.nstr(z,4),e[str(nmax)],flush=True)
    return out
def run(nmax=6):
    data=dict(normalization='W after the phase factor P, b^-2 through b^1. No outer g1 or b^-2 soft pole.',
        nmax=nmax,coefficient_checks=checks(nmax),interior=compare(nmax))
    print(data['coefficient_checks'])
    (ROOT/'results/v20backuv_wchecks.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':run()
