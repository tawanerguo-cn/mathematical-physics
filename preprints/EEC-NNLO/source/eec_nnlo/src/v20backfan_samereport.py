"""Assemble the same and split residues without using the pole prediction as input."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from pathlib import Path
from v20input import results,colors
from collections import defaultdict
from functools import lru_cache
import sympy as s
import json,sys

def exact(x):return s.sympify(x,locals={'zeta':s.zeta,'pi':s.pi})
def d0():return defaultdict(lambda:s.S.Zero)
def read(name):return json.loads((results/f'v20{name}.json').read_bytes())
def unpack(rows):
    x=d0()
    for k,c,b,t,v in rows:x[k,c,b,t]+=exact(v)
    return x
def pack(x):return [[*k,str(s.expand(v))]for k,v in sorted(x.items())if s.expand(v)]
def physical(Z):
    q=d0()
    for (k,c,p,t),v in Z.items():
        if k==2:q[0,c,p,t]+=v
        else:
            q[-1,c,p,t]+=v
            q[0,c,p,t]+=5*v;q[0,c,p+1,t]+=5*v
    return q
def rescale(rows,d0_,d1):
    t={'1':1,'z2':s.zeta(2),'z3':s.zeta(3),'z22':s.zeta(2)**2}
    Y=d0()
    for d,k,c,p,u,tag,v in rows:Y[d,k,colors[c],p,u]+=s.Rational(v)*t[tag]
    G=[s.S.One]
    for j in range(1,5):
        G.append(s.expand(sum(((2**i-(-1)**i)*s.zeta(i)*G[j-i]for i in range(2,j+1)),s.S.Zero)/j))
    for i in range(1,5):G[i]-=G[i-1]
    R=d0()
    for (d,k,c,p,u),v in Y.items():
        if d!=d0_:continue
        b=p-int(k==2)
        for i,f in enumerate(G):
            if b+i<=-d0_-int(k==2):R[k,c,b+i,u]+=s.expand(v*f*(s.Rational(-1,4)if k==2 else s.Rational(1,2)))
    return R
def allsame(dmin):
    same=d0();overlap=0
    for d,d1 in [(4,5)]+[(k,k)for k in range(3,dmin-1,-1)]:
        a=read(f'backfan_samebeta_{d}_{d1}_0_541')
        assert not a['miss'] and not a['diff'] and a['rows'][0]==a['rows'][1]
        t=rescale(a['rows'][0],d,d1)
        for i in range(d+1,d1+1):
            r=rescale(a['rows'][0],i,d1)
            for k in sorted(set(t)|set(r)):
                if k[2]>-i-int(k[0]==2):continue
                assert s.expand(t[k]-r[k])==0,(k,t[k],r[k])
                overlap+=1
        for k in sorted(set(t)|set(same)):
            if k[2]<-d-int(k[0]==2) and d!=4:
                assert s.expand(t[k]-same[k])==0,(k,t[k],same[k])
                overlap+=1
        same=t
    return same,overlap
def report(dmin=4):
    same,overlap=allsame(dmin)
    split=unpack(read('backfan_splitreport')['data'])
    cubic=[];sum_=d0()
    for k in (2,3):
        for c in colors:
            for p in range(-5,-dmin+1-int(k==2)):
                for t in range(-3,1):
                    z=k,c,p,t
                    sum_[z]=s.expand(same[z]+split[z])
                    if t==-3:
                        x=s.expand(3*same[z]+split[z])
                        assert not x,(z,x)
                        cubic.append([*z,str(x)])
    curves=physical(sum_)
    # Only after completing both independently calculated residues, compare the predicted sum.
    predict=read('backsolve')
    missing=d0()
    for n,a in predict['solutions'].items():
        n=int(n)
        for d,b in a.items():
            d=int(d)
            if d<dmin+int(n==0):continue
            V={c:exact(v)for c,m,j,v in b['RR'] if (m,j)==(3,0)}
            for c in colors:
                missing[n,c,-d,0]=s.expand(V.get(c,0)-curves[n,c,-d,0])
    out=dict(scope='Both large-v orientations of the same-side and split RR m=3 residues. Mirror correction is excluded.',
             convention='Rows are [k or n, color, b power, theta power, value]. k=2 is z^(5h) NLP, k=3 is LP. n is physical y power after removing z^(5h).',
             same=pack(same),combined=pack(sum_),before_mirror=pack({z:v for z,v in curves.items()if z[2]<=-dmin-int(z[0]==0)}),
             independent_reference='v20backsolve.json minus the calculated residues. The following differences are predictions for the separate mirror correction only.',
             mirror_prediction=pack(missing),cross_dimension_checks=overlap,rapidity_cubic_checks=len(cubic))
    assert not any(exact(v).has(s.Float)for k in ('same','combined','before_mirror','mirror_prediction') for *_,v in out[k])
    print('cross checks',overlap,'cubic checks',len(cubic),'mirror prediction',pack(missing),flush=True)
    (results/f'v20backfan_samereport_{dmin}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':report(*map(int,sys.argv[1:]))
