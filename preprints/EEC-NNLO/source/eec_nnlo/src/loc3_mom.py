"""Exact moments 6 z^(k+1)(1-z) dz via the connection at q=i infinity."""
from loc3_end import (U,connection,admissible,generate,coeff,change,shuffle,
                      I,P,L,s,cache,defaultdict,json,nlo,TABLE,ROOT)
from loc3_generate import choose
from math import comb
Z=s.zeta(3)
S=(0,1,-1)
@cache(None)
def Laurent(e):
    """prod(q-a)^e[a], a=0,1,-1, proper rational."""
    assert sum(e)<0,e
    out=[]
    for j,a in enumerate(S):
        n=-e[j]
        if n<=0:continue
        f=[s.S.One]
        for l,b in enumerate(S):
            if b==a or not e[l]:continue
            h=[choose(e[l],u)*s.Integer(a-b)**(e[l]-u) for u in range(n)]
            f=[sum(f[r]*h[u-r] for r in range(min(len(f),u+1))) for u in range(n)]
        for u,c in enumerate(f):
            if c:out.append((a,u-n,c))
    return out

@cache(None)
def qint(a,n,w):
    """Reg integral (q-a)^n G(w;q) dq from q(z=0) to q(z=1)."""
    if n==-1:return connection((a,)+w)
    assert n<-1
    m=n+1
    if a:lower=s.Integer(-a)**m*int(not w)
    else:
        # CT in z, including all divergent powers in x=sqrt(z/(1-z)).
        lower=I**m*sum(coeff(w,r,j,0)*change(r+m,j,(-m-r)//2).subs(L,0)
                       for r in range(-m%2,1-m,2) for j in range(len(w)+1))
    v=-lower
    if w:
        e=tuple(m*int(a==p)-int(w[0]==p) for p in S)
        v-=sum(c*qint(b,l,w[1:]) for b,l,c in Laurent(e))
    return s.expand(v/s.Integer(m))
@cache(None)
def ivec(w,m,r):
    return s.expand(sum(c*qint(a,n,w) for a,n,c in Laurent((m,r,r))))

def moment(table,k):
    # 6 z^(k+1)(1-z) dz = 12 q^(2k+3)/(q^2-1)^(k+4) dq
    return s.expand(sum(12*s.Rational(a,l)*P**(2*i)*Z**t*ivec(tuple(w),2*k+3+m-r,-k-4)
                   for w,i,t,(r,r1,r2),l,b in table for m,a in enumerate(b) if a))

def basic(k):
    generate(5,admissible()) if not (0,0,0,0,1) in admissible() else None
    d={name:moment(table,k) for name,table in TABLE.items()}
    d['catani']=s.expand(d['E20']+d['E11'])
    d['D3']=s.expand(d['catani']+d['extra'])
    assert not any(val.has(I) for val in d.values())
    return d

def lin(*pairs):
    d=defaultdict(lambda:s.S.Zero)
    for c,t in pairs:
        for w,v in t.items():d[w]+=c*v
    return {w:s.expand(v) for w,v in d.items() if v}
def wedge(*args,cat=False):
    d={():s.S.One}
    for t in args:
        u=defaultdict(lambda:s.S.Zero)
        for w,a in d.items():
            for v,b in t.items():
                for f,c in ({w+v:1} if cat else shuffle(w,v)).items():u[f]+=a*b*c
        d=u
    return d
def cat(*args):return wedge(*args,cat=True)
def scalar(x):return {():s.sympify(x)}
@cache(None)
def basis():
    # y=sqrt(z) except 25 and 39, which use q=i sqrt(z/(1-z)).
    a,b,c=[{(t,):s.S.One} for t in (0,1,-1)]
    h=lin((1,b),(1,c))
    l=lin((2,a))
    v=lin((1,c),(-1,b))
    m=lin((1,l),(-1,h))
    z2=P**2/6
    d=lin((-1,cat(l,h)))
    t=cat(m,m,h)
    tr=cat(l,d)
    g=lin((1,wedge(h,h)),(2,d),(2,scalar(z2)))
    E=lin((1,a),(-1,b))
    F=lin((1,a),(-1,c))
    sym=lin((1,cat(E,E,b)),(1,cat(F,F,c)))
    out=dict(g00=scalar(1),g11=h,g12=l,g21=g,
      g22=lin((1,scalar(z2)),(-1,wedge(l,h)),(-2,d)),
      g23=lin((-1,wedge(v,l)),(2,cat(a,v))),g24=scalar(z2),
      g31=lin((-1,wedge(m,g)),(-6,t),(6,scalar(Z))),
      g32=lin((1,wedge(h,h,h)),(6,wedge(h,d)),(-12,tr),(-12,t)),
      g33=lin((1,wedge(h,h,h)),(-12,tr),(6,wedge(h,d)),(-6*z2,h)),
      g34=lin((1,t),(-3*z2,l),(8,scalar(Z))),
      g35=lin((-1,wedge(v,v,m)),(-8,sym),(2,t),(4*z2,h)),
      g36=lin((1,wedge(h,h,h)),(-15*z2,h)),
      g37=wedge(h,lin((1,wedge(l,h)),(1,d),(-15*z2/2,scalar(1)))),
      g38=scalar(Z))
    # i*g25 = Li2(q)-Li2(-q)-k v. Here G0=k=log(q/i).
    out['g25']=lin((1,cat(a,v)),(-1,wedge(a,v)))
    R=s.log(2)
    B=lin((1,c),(-R,scalar(1)))
    L3b=lin((1,scalar(7*Z/8-P**2*R/12+R**3/6)),(P**2/12-R**2/2,c),
            (R,cat(c,c)),(-1,cat(c,c,b)))
    raw=lin((-2*P**2,B),(4,wedge(B,B,B)),(24,cat(a,a,b)),(24,cat(E,E,v)),(24,L3b))
    star={tuple(-i for i in w):t for w,t in raw.items()}
    out['g39']=lin((s.S.Half,raw),(s.S.Half,star),(-6,wedge(v,v,a)),(-12,cat(a,a,h)),(12,scalar(Z)))
    return out

@cache(None)
def yint(n,w):
    """Reg integral y^n G(w;y) dy from y=0 to y=1."""
    if n==-1:return U((0,)+w)
    m=n+1
    v=U(w)-(I**m*coeff(w,-m,0,0) if m<0 else 0)
    if w:
        b=w[0]
        if not b:v-=yint(m-1,w[1:])
        elif m>0:
            v-=b**m*U(w)+sum(b**j*yint(m-j-1,w[1:]) for j in range(m))
        else:
            for a,l,c in Laurent((m,-int(b==1),-int(b==-1))):
                v-=c*(U(w) if a else yint(l,w[1:]))
    return s.expand(v/s.Integer(m))

def nlo_moment(name,k):
    out=0
    for key,(poly,l,i,j) in nlo.TABLE[name]['exact'].items():
        for n,p in enumerate(poly[::-1]):
            if not p:continue
            c=s.Rational(12*p,l)
            for w,f in basis()[key].items():
                if key in ('g25','g39'):
                    # d z=-2 q/(q²-1)²; 1-z=-1/(q²-1), z=q²/(q²-1).
                    # 1/(sqrt(z)^9 sqrt(1-z))= -i(q²-1)^5/q^9.
                    out-=2*c*f*ivec(w,2*(k+n)+3-i,(i+j)//2-k-n-4)
                else:
                    assert j in (0,2)
                    r=2*(k+n)+3-i
                    out+=2*c*f*(yint(r,w)-(yint(r+2,w) if not j else 0))
    return s.expand(out)

def allmom(k):
    d=basic(k)
    for key in ('Blc','Bnlc','Bqq'):d[key]=nlo_moment(key,k)
    d['F0']=s.expand(2*(d['Blc']-2*d['Bnlc']+2*d['Bqq']-d['H0'])-3*d['A'])
    d['local_match']=s.expand(d['D3']-10*d['F0']/9)
    assert not any(v.has(I) for v in d.values())
    return d
def run():
    out={}
    for k in range(9):
        d=allmom(k)
        out[k]={key:dict(expr=str(v),decimal=str(v.evalf(55))) for key,v in d.items()}
        print(k,*[d[x].evalf(16) for x in ('D3','F0','local_match')],flush=True)
        (ROOT/'results/loc3_mom.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
