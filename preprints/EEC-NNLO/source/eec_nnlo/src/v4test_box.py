"""CDR bare RV vector singlet q qbar g g. See derivations/v4test.md."""
from collections import defaultdict
from itertools import permutations
import gzip,json,hashlib
from pathlib import Path
from v4g_tree import E,H,A,B,C,plus,born
from v4g_trace import trace,zero
from abel5 import pair
ROOT=Path(__file__).resolve().parents[1]
TARGET=ROOT/'results/v4test_box_kernel.json.gz'

def boxes():
    legs={3:(C,plus(E[0],E[1])),4:(A,E[2]),8:(B,E[3])}
    for order in permutations(legs):
        shifts=[0]
        word=(H,E[4])
        for k in order:
            name,p=legs[k]
            word+=(name,plus(word[-1],p))
            shifts.append(shifts[-1]+k)
        yield tuple(shifts),word

def build():
    out=defaultdict(lambda:defaultdict(zero))
    for masks,word in boxes():
        for _,c,w,lines,ext in born():
            # Commutator color of the three-gluon Born vertex vanishes.
            if lines:continue
            key='S',tuple(sorted(ext+(3,12))),masks
            for sign,pairs in pair(word):
                for degree,poly in trace((C,),pairs,w,()).items():
                    out[key][degree]+=sign*c*poly
    rows=[]
    for (col,ext,masks),polys in sorted(out.items()):
        terms=[[int(c.p),int(c.q),d,*map(int,e)]
               for d,f in sorted(polys.items()) for e,c in f.terms()]
        if terms:rows.append([col,ext,masks,terms])
    return {'multiplier':[1,512],'rows':rows}

def save():
    obj=build()
    with TARGET.open('wb') as raw,gzip.GzipFile(mode='wb',fileobj=raw,mtime=0) as fp:
        fp.write(json.dumps(obj,separators=(',',':')).encode())
    print(TARGET.name,len(obj['rows']),'rows',sum(len(t[-1]) for t in obj['rows']),'terms')
    return obj

def momenta(S):
    from mpmath import mp
    p=[mp.mpf(int(s.p))/int(s.q) for s in S]
    a,b,c,d,e,f=p
    B=mp.matrix([[0,a,b,c],[a,0,d,e],[b,d,0,f],[c,e,f,0]])/2
    E=B*mp.matrix([1]*4)
    G=E*E.T-B
    X=mp.cholesky(G[:3,:3])
    return [[E[i]]+[X[i,j] if i!=3 else -sum(X[:,j]) for j in range(3)] for i in range(4)]

def compare(obj,S,check):
    from mpmath import mp
    from v4q_finite import Evaluation
    from v4q_ibp import Reduction,poles,encode
    import singlet_box
    r=Reduction(S)
    masters=r.reduce(obj)
    assert not poles(masters['S'])
    ev=Evaluation(r,check=check)
    val=ev.finite(masters['S'])
    ref=singlet_box.kernel(momenta(S))
    err=abs(val-ref)/max(1,abs(ref))
    print('CDR',mp.nstr(val,20),'BDK',mp.nstr(ref,20),'error',float(err),flush=True)
    return {'s':list(map(str,S)),'basis':encode(masters),'poles':{},
            'box_quadrature_max':max(ev.errors.values(),default=None),
            'CDR':mp.nstr(val,55),'BDK':mp.nstr(ref,55),'error':float(err)}

def run():
    from v4q_ibp import POINTS,point
    from mpmath import mp
    from v4q_high import shapes,check
    obj=save()
    high=check(shapes(obj),[4,5,6],point(POINTS[2]))
    mp.dps=70
    checks=[compare(obj,point(s),i==1) for i,s in enumerate(POINTS)]
    assert max(t['error'] for t in checks)<1.e-50
    report={'sha256_decompressed':hashlib.sha256(gzip.decompress(TARGET.read_bytes())).hexdigest(),
            'rows':len(obj['rows']),'terms':sum(len(t[-1]) for t in obj['rows']),'points':checks,
            'simplex_vs_IBP':{'D':[8,10,12],'point':2,'ranks':high}}
    (ROOT/'results/v4test_box.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':run()
