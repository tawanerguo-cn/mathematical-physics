"""Generate exact rational coefficients in a weight-2 differential system."""
from ex3_rf import *
from pathlib import Path
import json,time
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'results/ex3_angular.json'
def sub_poly(poly,T,H):
    a,b=poly
    mat=a+b
    m1=max(k[1] for k in mat);m2=max(sum(k[2:]) for k in mat)
    common=H[0].d*H[1].d
    val=[h.n*(common//h.d) if not (common%h.d) else None for h in H]
    if any(x is None for x in val):
        common=one
        for h in H:common=common*(h.d//common.gcd(h.d))
        val=[h.n*(common//h.d) for h in H]
    else:
        common=common//H[0].d.gcd(H[1].d)
        val=[h.n*(common//h.d) for h in H]
    def pol(row):
        res=zero
        for c,k,*js in row:
            term=common**(m2-sum(js))
            for h,j in zip(val,js):
                if j:term=term*h**j
            res+=c*term*T.n**k*T.d**(m1-k)
        return res
    return F(pol(a),pol(b))
def cases():
    a=1-p;b=1-q;r=p+q-1;c=1-r
    s=(1-l)/(1-r*l);g=r*s*s
    A=p*s-g;B=q*s-g;m=1-g-A-B;Z=g*m/(A*B)
    h=1+c*w/r
    T=r*(h-1)*(b*h+a*l)/(c*(b+r*a*l)*h)
    inv=1/(r*h*s)
    print('h',h,'T',T,'dt/D',inv,flush=True)
    for i,k,params in json.loads((ROOT/'results/ex3_source.json').read_text()):
        for t,sgn in ([(w,1)] if k==0 else [(Z*w,-1),(Z+(1-Z)*w,1)] if k==3 else [(T,1)]):
            H=(g,A,B,m)
            v,R,j0,j1,al,be=[sub_poly(params[n],t,H) for n in ['V','R','j0','j1','a','b']]
            dt=t.diff(3);sub=al/t+be/(1-t)
            core=(v*inv+(j1-j0-sub)*dt if k in (1,2) else (sgn*v-sub)*dt)
            tt=1-t if k==2 else t
            L=[A*m*tt,A**2*tt*(1-tt),g*A*tt,A**2*tt*tt][i]
            correction=-(R*inv-((1-t)*j0+t*j1)*dt)*L.diff(3)/(L*dt) if R else F()
            assert core.d.subs({3:0}) and core.d.subs({3:1})
            assert correction.d.subs({3:0}) and correction.d.subs({3:1})
            yield i,k,core,L,correction
def add(terms,k,val):
    if not val:return
    terms[k]+=val
    if not terms[k]:del terms[k]
def add_log(terms,c,f):
    if not c:return
    for a,n in factors(f).items():add(terms,('l',a),c*n)

def split(R):
    P=F()
    poles={}
    for (b,j),c in partial(R,3).items():
        if j==-1:
            poles[b]=c
        else:P+=c/(j+1)*(w-(b or F()))**(j+1)
    return P,poles
def reduce_rational(R,terms):
    P,poles=split(R)
    add(terms,(),P.at(3,1)-P.at(3,0))
    for b,c in poles.items():
        if b==0 or b==1:continue
        add_log(terms,c,(1-b)/b)
def reduce_log(R,L,D,terms):
    P,poles=split(R)
    add_log(terms,P.at(3,1),lead(L,3,1))
    add_log(terms,-P.at(3,0),lead(L,3,0))
    for b,c in poles.items():
        assert b!=0 and b!=1
        for f,n in factors(L).items():add(terms,('i',b,f),c*n)
    reduce_rational(D-P*L.diff(3)/L,terms)

def pack(data):return [[[k[0]]+[f.dump() for f in k[1:]] if k else [],v.dump()] for k,v in data.items()]
def unpack(data):return {(tuple([k[0]]+[F.load(f) for f in k[1:]]) if k else ()):F.load(v) for k,v in data}
def generate():
    t0=time.time()
    out=[[defaultdict(F),defaultdict(F)] for i in range(4)]
    for i,k,r,h,d in cases():
        reduce_rational(r,out[i][0])
        reduce_log(r,h,d,out[i][1])
        print(i,k,len(out[i][0]),len(out[i][1]),time.time()-t0,flush=True)
    CACHE.write_text(json.dumps([[pack(d) for d in row] for row in out],separators=(',',':'))+'\n')
def load():
    if not CACHE.exists():generate()
    return [[unpack(d) for d in row] for row in json.loads(CACHE.read_text())]
def combine(out):
    total=[defaultdict(F),defaultdict(F)]
    for row,n in zip(out,[2,1,2,1]):
        for terms,target in zip(row,total):
            for k,v in terms.items():add(target,k,-n*v)
    return total
if __name__=='__main__':
    generate()
    for d in combine(load()):
        for k,v in d.items():print(k,len(v.n),len(v.d))
