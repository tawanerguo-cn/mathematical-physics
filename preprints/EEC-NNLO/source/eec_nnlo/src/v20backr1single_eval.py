"""The X and Y endpoint Laurent coefficient via subtracted HPL moments."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backneg_euler import expanded
from v20rvjet_rat import Q,P,reg,norm,combine
from v20input import results,colors
from collections import defaultdict,Counter
from functools import lru_cache,cache
import sympy as sy
import json,time
base=results/'v20backr1single_euler.json'
def items():
    src=json.loads(base.read_text(encoding='utf8'));lo=src['low']
    assert len(src['ranges'])==6
    for c,s,p,w in src['rows']:
        G=defaultdict(dict)
        for (x,y,j),q in w:
            G[(p[0]+x,p[2]),(p[1]+y,p[3])][j+lo]=sy.Rational(q)
        yield c,s,G
def trim(D):return {k:sy.expand(q)for k,q in D.items()if sy.expand(q)}
def output(Q0):return [[*k,str(v)]for k,v in sorted(Q0.items())]
def prior():
    a=json.loads((results/'v20backneg.json').read_text(encoding='utf8'))
    return {(c,r,-j):sy.sympify(v)for c,j,r,v in (a['Xt_and_images']+[q for q in a['rows']if q[1]==3])}
def check(terms):
    old=prior()
    q={k:v for k,v in terms.items()if k[2]<-1 and k[1]<0}
    bad=trim({k:q.get(k,0)-old.get(k,0)for k in set(q)|set(old)})
    print('known',len(old),'bad',len(bad),list(bad.items())[:5],flush=True)
    return bad
def fill(x,y,top=1):
    T=defaultdict(lambda:sy.S.Zero)
    for (j,k),q in x.items():
        for (l,m),w in y.items():
            if j+l<=0 and k+m<=top:T[j+l,k+m]+=q*w
    return trim(T)
def regular():
    n,g=norm()
    h=reg(combine(g,tuple((-1)**k+2-2**k for k in range(2,7))))
    t=n.series(6)
    return [sy.expand(sum(a*h[k-j]for j,a in t.items()if 0<=k-j<len(h)))for k in range(7)]
@cache
def axis(s,p,up):
    if s==-2:rates=(0,-2,1,2)
    elif s==2:p=p[::-1];rates=(-1,-1,2,1)
    else:rates=(-1,-1,1,2)
    return expanded(0,int(s>=0),p,rates,up)
def run():
    t0=time.monotonic();ans=defaultdict(lambda:sy.S.Zero);g=regular()
    for c,s,D in items():
        low=min(j for W in D.values()for j in W)
        top=2-low
        t=defaultdict(lambda:sy.S.Zero)
        for (xp,yp),V in D.items():
            a=axis(s,xp,top);y=axis(-2,yp,top)
            Z=fill(a,y,1-low)
            for j,v in V.items():
                for (l,k),w in Z.items():
                    p=k+j-1
                    if p<=0:t[l-1,p]+=w*v
        for (l,p),v in trim(t).items():
            assert p>=-6,(p,c,s)
            for j in range(-p+1):ans[c,p+j,l]+=v*g[j]
        print('moment',c,s,len(D),low,top,round(time.monotonic()-t0,1),usage(),flush=True)
    ans=trim(ans)
    print('ranges',Counter((p,l)for c,p,l in ans),flush=True)
    bad=check(ans)
    target=results/('v20backr1single_debug.json'if bad else 'v20backr1single.json')
    target.write_text(json.dumps(dict(colors=colors,definition='[s_t^-1] H/(b*(chi+1)), both t endpoints. b=-epsilon. Before X,Y overlap subtraction.',
              format='color index, b power, chi+1 power, exact coefficient',terms=output(ans),mismatch=output(bad)),indent=1)+'\n',encoding='utf8')
    assert not bad
if __name__=='__main__':run()
