"""Averaged two-gap FP must be independent of R=<w_i/w_j>."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backrrone_gamma import *
import v20backrrone_01 as corr
import v20backrrone_03 as ext
import sympy as s

def test():
    U=corr.prepare();V=ext.prepare();T=[]
    for a,c in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(a,c)
        p=corr.evaluate(U,True)
        q=ext.evaluate(V,True)
        T.append({key:p[key]+q[key]for key in set(p)|set(q)})
    data=json.loads((results/'v20backgap01_parts.json').read_text('utf8'))
    count=0;bad=[]
    for k in (2,3):
        for i,name in enumerate(colors):
            for n in range(5):
                g=convert([p.get((k,i),ZERO)[n]for p in T])
                def f(x):return sum(s.sympify(data[str(k)][t+'_'+x][name][str(n-4)])for t in 'GCE')
                v=(f('3_-1')+f('3_4')-f('1_-1')-f('1_2'))*s.Rational(4,7)
                if s.expand(g+v):bad.append([k,name,n-4,str(g),str(v),str(s.expand(g+v))])
                count+=1
    print('slope checks',count,'failed',len(bad),bad[:10])
    assert not bad
if __name__=='__main__':test()
