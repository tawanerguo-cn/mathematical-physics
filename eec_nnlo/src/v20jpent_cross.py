"""Conditional angular reduction of contraction 2, including hard masks 11 and 13."""
from v20jpent_alltwo import two_eik
from v20jric_reduce import Fast
from v20jric_extra import charts
from v20jric import *
from pathlib import Path
import json,sys,contextlib,io
from v20rvjet_ifinal import grab

def equivalences():
    # Check exact proportionality before sharing a result between color projections.
    from v20jpent_full import raws
    old={};groups={}
    for (c,E),z in raws().items():
        a=z.leading_coefficient()
        for (d,F),y in old.items():
            if F==E and z*y.leading_coefficient()==a*y:
                groups[d,F].append((c,a/y.leading_coefficient()))
                break
        else:old[c,E]=z;groups[c,E]=[(c,Q(1))]
    return groups

def records(c,E):
    out=defaultdict(R)
    for det in range(3):
        for pw,nu,eta,A,val in fullterms(c,E,2,det):
            p,q,f,x,y,r,v,w,d,g=map(int,pw)
            # Reverse, then use the (optional) daughter exchange of the conditional chart.
            pw1=(f,q,p,r,y,x,d,w,v,g)
            for j,dt,p0,Q0 in charts(pw1,2-det):
                f,q,p,r,y,x,d,v,g=p0
                n=r+int(j!=2);l=y+int(j!=1);h=x+int(j!=0)
                # With omega=(1-tu)/(1-t), (1-r)^d=(1-t)^d*(omega-w)^d/(1-tu)^d.
                power=(1+p+q+h-2*g+dt,1+f+n+l+d+v-2*g,-g,h-g,-2-h-n-l-v-d+2*g)
                out[j,power,n,l,d,p,q,g,tuple(nu),eta,A]+=val*Q0
    return {k:v for k,v in out.items()if v}
def atoms(raw,j):
    n,Gn=norm()
    for (h,power,r,y,d,p,q,g,nu,eta,A),val in raw.items():
        if h!=j:continue
        u,H,L=two_eik(nu,eta,A)
        yield power,r,y,d,p,q,g,combine(Gn,H),n*u*val*Q(-1,4)**g,L
def weights(raw,j):
    D={}
    for power,r,y,d,p,q,g,G,coeff,L in atoms(raw,j):
        for (i,k,h0,h1,l),a in angular(j,p,q,g).items():
            ww=coeff*a
            for (dl,u),w in L.items():
                e=add(power,add(dl,(0,0,i,0,0)))+(0,k+r-g,y-g,h0,h1,d)
                addterm(D,(e,l*6+u,G),cv(w*ww))
    return D

def tag(c,E):
    return 'v20jpent_'+c+'_'+'_'.join(map(str,E))
def saved(c,E):
    return results/(tag(c,E)+('_cut2fixed.json'if 11 in E or 13 in E else'_cut2all.json'))
def stash2(c,E,j):
    return results/(tag(c,E)+('_cut2y'if 11 in E or 13 in E else'_cut2x')+str(j)+'.json')
def reduce2(U,c,E,j,verbose=False):
    fn=stash2(c,E,j)
    if fn.exists():return
    tic=time.time()
    with contextlib.redirect_stdout(sys.stdout if verbose else io.StringIO()):
        X=first(U,weights(records(c,E),j))
        Y=grouped(1,U,X,verbose);del X
        Z=grouped(2,U,Y,verbose);del Y
    rows=[[int(k),g,list(map(str,v.coeffs()))]for (p,k,g),v in Z.items()if v.length()]
    lo=min((next(i for i,z in enumerate(v)if Q(z))for k,g,v in rows),default=99)
    assert lo>=1,(c,E,j,lo)
    fn.write_text(json.dumps(dict(c=c,E=E,j=j,valuation=lo,rows=rows),separators=(',',':'))+'\n',encoding='utf8')
    print(c,E,j,lo,len(rows),'elapsed',round(time.time()-tic,2),flush=True)

def missing():return [(c,E)for c,E in equivalences()if not saved(c,E).exists()]
def run(L):
    for j in (0,2,1):
        U=Fast(j)
        for c,E in L:reduce2(U,c,E,j)
        U.clear()
def scan():
    print(len(equivalences()),len(missing()))
    for c,E in [(c,E)for c,E in equivalences()]:
        t=records(c,E)
        raw=[]
        for j in range(3):
            raw.append(min((coef.val()+min(a.val()for a in angular(j,p,q,g).values())+min(w.val()for w in L.values())
                     for power,r,y,d,p,q,g,G,coef,L in atoms(t,j)),default=9))
        print(c,E,raw,flush=True)
@lru_cache(None)
def moments2(j):
    from v20jric_exact import kernel_path
    P=kernel_path(j)
    assert P.exists(),P
    return tuple(tuple(map(s.sympify,t))for t in json.loads(P.read_text(encoding='utf8')))
def computed(c,E):
    out=[[]for _ in range(8)]
    for j in range(3):
        obj=json.loads(stash2(c,E,j).read_text(encoding='utf8')); K=moments2(j)
        for i,g,V in obj['rows']:
            A=reg(tuple(g))
            for n,w in enumerate(V):
                v=s.Rational(w)
                if not v:continue
                assert n>=1
                for q in range(8-n):out[n+q].append(v*sum(A[u]*K[q-u][i]for u in range(q+1)))
    return [s.expand(s.Add(*q))for q in out]
def finish2():
    for (c,E),same in equivalences().items():
        if not all(stash2(c,E,j).exists()for j in range(3)):continue
        V=computed(c,E)
        for d,f in same:
            D={str(i-6):str(s.expand(s.Rational(str(f))*v))for i,v in enumerate(V)}
            target=saved(d,E)
            if target.exists():
                old=json.loads(target.read_text(encoding='utf8'))
                assert all(not s.expand(s.sympify(v)-s.sympify(old.get(i,0))) for i,v in D.items()),(d,E)
                print('exact check',d,E,flush=True)
            else:
                target.write_text(json.dumps(D,indent=1)+'\n',encoding='utf8')
                print('saved',d,E,flush=True)
if __name__=='__main__':
    if 'scan' in sys.argv:scan()
    elif 'run' in sys.argv:run([('FAA',(3,6,9))]+missing())
    elif 'all' in sys.argv:run(list(equivalences()))
    else:finish2()

