"""Exact analytical regressions. Use --repeat for a fresh run of the
repeated-pole identity, and --zero for three full original N=0 groups.
"""
from collections import defaultdict
from math import comb
import json,sys,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import sympy as sy
from flint import fmpq as Q
import v20rftwin as twin
import v20rftwin_exact as exact
from v20rftwin_sum import coefficient,colors
from v20input import results

def read(name):return json.loads((results/(name+'.json')).read_text(encoding='utf-8'))
def reference(name,c):return [sy.sympify(x)for x in read(name)['b'][str(c)]][:-1]
def equal(a,b):
    assert len(a)==len(b)
    z=[sy.expand(x-y) for x,y in zip(a,b)]
    assert not any(z),z
def joint(mode):
    # The known 105 test numerator contains the two independent spectator poles.
    # Multiply by the exact external factors that will be put in the denominator.
    out=defaultdict(dict)
    for i,(_,e,X,D,n,d) in enumerate(read('v20jettwin_identity')['105']['test_rows']):
        J=[(),(13,13),((13,13,14),(13,14,14))[i]][mode]
        a=J.count(14);f=J.count(13)
        z,m=twin.geo(X,D,0)
        for r in range(a+1):
            for t in range(f+1):
                M=(m[0]+r,m[1]+t,*m[2:])
                out[J][0,M,tuple(D)]={e:Q(n,d)*comb(a,r)*comb(f,t)*(-1)**(r+t)}
    return dict(out),{}

def custom(N,mode,c,W):
    if mode==2:return exact.solve(N,c,redo=True,custom=W)['b']
    return twin.contract(twin.ladder(N,mode,c,redo=True,custom=W),mode)

def repeat():
    expected=[sy.sympify(x)for x in read('v20jettwin_identity')['105']['b'][:-1]]
    checks={}
    for mode in (2,1,0):
        b=custom(1,mode,90+mode,joint(mode))
        equal(b,expected[-len(b):])
        checks[mode]=list(map(str,b))
    (results/'v20rftwin_repeat.json').write_text(json.dumps(checks,indent=1)+'\n',encoding='utf-8')

def zero():
    checks={}
    for mode in (2,1,0):
        W,_=twin.batches(0,mode,0)
        batches={J:{key:v for key,v in T.items()if key[0]==0}for J,T in W.items()}
        b=custom(0,mode,80+mode,(batches,{}))
        equal(b,reference(f'v20jettwin_{105+mode}_answer',0))
        checks[mode]=list(map(str,b))
    (results/'v20rftwin_zero.json').write_text(json.dumps(checks,indent=1)+'\n',encoding='utf-8')

def check():
    A=read('v20rftwin_1')
    ns=0
    for c in range(7):
        total=[sy.S.Zero]*6
        for mode in range(3):
            if c==5:continue
            r=read(f'v20rftwin_1_{mode}_{c}')
            assert r['powers']==list(range(-4-(mode!=0),1))
            assert r['N']==1 and r['c']==c and r['mode']==mode
            if mode==2:assert not r['endpoint_residual']
            for i,v in zip(r['powers'],r['b']):total[5+i]+=sy.sympify(v)
            ns+=sum(r['counts'].values())
        equal(total,[sy.sympify(v)for v in A['b'][str(c)]])
        b=sy.Symbol('b');z=sy.Symbol('z',positive=True)
        poly=coefficient(colors[c]);F=coefficient(c,finite=True)
        rhs=sy.expand(poly*sum((3*b*sy.log(z))**j/sy.factorial(j) for j in range(6))).coeff(b,0)/16
        assert sy.expand(rhs-F)==0
    assert A['records']==ns==sum(len(P)for I,J,P in twin.inputs(1))==152576
    ref=[sy.sympify(x)for x in read('v20jettwin_identity')['105']['b'][:-1]]
    for j,L in read('v20rftwin_repeat').items():equal([sy.sympify(x)for x in L],ref[-len(L):])
    for j,L in read('v20rftwin_zero').items():equal([sy.sympify(x)for x in L],reference(f'v20jettwin_{105+int(j)}_answer',0))
    for audit,(I,J,P)in zip(A['audit'],twin.inputs(1),strict=True):
        code=json.dumps([I,J,P],separators=(',',':')).encode()
        assert audit['sha256']==hashlib.sha256(code).hexdigest()
    native=read('v20rftwin_native_1')
    assert len(native['values'])==60 and not native['discrepancies']
    series=read('v20rftwin_series')
    assert series['checks']==216 and not series['discrepancies']
    support=read('v20rftwin_support')
    assert support['count']==49285==sum(g['count'] for g in support['groups'])
    for g in support['groups']:
        lo=g['minimum']
        assert all(t>=k for t,k in zip(lo,[0,-1,-1,-1,-2,-1,-1,-3,0,0,0,0,0,0],strict=True))
        assert g['maximum'][-1]<=3
    assert A['two_beam_words']>0 and A['endpoint_terms']>0 and not A['endpoint_residual']
    V=read('v20rftwin_verify_1')
    assert sum(V['contractions'].values())==A['two_beam_words']==37891
    assert A['endpoint_terms']==12888 and V['absolute_maximum']<1e-41
    assert [str(A['b'][str(i)][1])for i in range(7)]==['4/5','-4/5','19/5','0','0','0','0']
    print('v20rftwin checks OK',ns)
if __name__=='__main__':
    if '--repeat' in sys.argv:repeat()
    if '--zero' in sys.argv:zero()
    if len(sys.argv)==1:check()
