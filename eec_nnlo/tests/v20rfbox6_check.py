"""Compare the six moments with independent seven-variable positive-ray reductions."""
from v20rfbox6 import *
import sys
root=Path(__file__).resolve().parents[1]/'results'
def load(k):return json.loads((root/('v20'+k+'.json')).read_text(encoding='utf8'))
def eq(a,b,m):
    for j in range(-4,m+1):
        t=str(j)
        assert sp.expand(sp.sympify(a.get(t,'0'))-sp.sympify(b.get(t,'0')))==0,(j,a,b)
def compare(rays=False):
    R=Rectangle(1)
    rows=dict(R.iterate(8,8))
    tab=load('rfbox6')['angular']
    old=load('jfull_box')
    for k,v in old.items():
        eq(multiply(rows[0],len(v['I'])),v['terms']['(1, (0, 1, 2, 3))']['b'],1)
    for j in (1,2):
        eq(multiply(rows[1],j),load('rfbox_steps')[str((j,1,(0,1,2,3)))]['b'],1)
    for k,v in tab.items():
        n=int(k)
        assert sp.Rational(v['FFF']['-4'])==sp.Rational(16*(n+1)*2**n,(n+2)*(n+3))
        if n in rows:
            assert list(map(str,rows[n]))==v['raw']
            eq(multiply(rows[n]),v['FFF'],1)
    D={**load('rfcycleall_three'),'3':load('rfbox_D3')}
    assert set(D)=={'0','1','2','3'}
    for n,v in D.items():eq(multiply(rows[int(n)]),v,0)
    if rays:
        from v20rfcycleall import timesM
        from v20rfpush import verified
        ctx.cap=15
        for n in range(4):
            e=verified(*timesM(n))
            eq(e,D[str(n)],0)
            print('7-axis',n,'ok',flush=True)
    print('ray comparisons',len(D),'epsilon comparisons',4,'leading',len(tab))
if __name__=='__main__':compare('--rays'in sys.argv)
