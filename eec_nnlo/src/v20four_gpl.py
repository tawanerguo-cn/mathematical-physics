"""Convert the exact angular masters to rational partial fractions in t.
The remaining factors are logarithms and dilogarithms with a certified
rational-letter alphabet. See derivations/v20four_uv.md for GPL maps."""
from v20four_reduction import Rat,Q,ring,one,b,load,root,encode,json,gzip,time
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations

# Internally relabel x=t, y=k, g=z. The JSON uses t,k,z,b in that order.
t,k,z=map(Rat,ring.gens()[:3])
T=t.num
def variable(P):
    return str(P).replace('x','t').replace('y','k').replace('g','z')
def description(q):
    a=q.reduce()
    p=variable(a.num);d=variable(a.den)
    return p if d=='1' else f'({p})/({d})'

X=(1-k)/(1-z*k);Y=k
q=z*X*k
x=t*X;y=t*Y;g=q*t**2
m=(1-t)*(1-t*q)
Z=(z*m/((1-z*x)*(1-z*y))).reduce()
v=(z*(1-z)*(x*y)**2*m).reduce()
J=(t*(1-q)/(1-z*k)*(x*y)**2/2).reduce()

@lru_cache(None)
def masters(rev=False):
    a,d=(y,x)if rev else (x,y)
    out=[(J,v,[]),(J*2/(g*m),v*Z,[1-Z]),(J*2/((1-z)*x*y),v*(1-Z),[Z])]
    for U,V in ((a,d),(d,a)):
        w=z*V*(1-V)/(1-z*V)
        out.append((J*2/((U-g)*w),v*w*w/g,[1-w/t,1-w/(q*t)]))
    for U,V in ((a,d),(d,a)):
        w=U+V-z*V*(1-V)/(1-z*V)
        out.append((J*2/((U-g)*w),v*w*w/g,[1-w/t,1-w/(q*t)]))
    out.append((J/(t*(1-q)),v,[1-q,1-1/q]))
    return [(a.reduce(),d.reduce(),[r.reduce() for r in li])for a,d,li in out]

def substitute(P,rev):
    # Homogeneous clearing; the common denominator is (1-zk).
    pos=1 if rev else 0
    deg=max((int(e[pos]+e[2])for e,_ in P.terms()),default=0)
    L=(1-z*k).num
    seq=[t.num*(1-k).num,y.num,z.num*t.num*t.num*k.num*(1-k).num,b.num]
    if rev:seq[0],seq[1]=seq[1],seq[0]
    powers=[{}for i in seq]
    def pw(i,n):
        p=powers[i]
        if n not in p:p[n]=seq[i]**n
        return p[n]
    groups=defaultdict(lambda:ring.constant(0))
    for e,w in P.terms():
        i,j,r,l=map(int,e[:4])
        groups[deg-e[pos]-e[2]]+=w*pw(0,i)*pw(1,j)*pw(2,r)*pw(3,l)
    return Rat(sum(v*L**int(h)for h,v in groups.items()),L**deg)

def coeff(P,j):
    return ring.from_dict({tuple(e[:3])+(0,)*8:v for e,v in P.terms()if e[3]==j})
def trunc(a,n):
    top=a.num;d=a.den;d0=coeff(d,0)
    if all(v[3]==0 for v,c in d.terms()):
        return Rat(ring.from_dict({e:c for e,c in top.terms()if e[3]<=n}),d)
    q=[]
    for j in range(n+1):
        r=Rat(coeff(top,j))
        for i in range(1,j+1):r-=q[j-i]*coeff(d,i)
        q.append((r/Rat(d0)).reduce())
    return sum(v*b**j for j,v in enumerate(q)).reduce()

def linear(P):
    q=P.factor()[1]
    assert all(f.degrees()[0]<=1 for f,m in q),variable(P)
    return q
def root_t(f):
    d=f.derivative(0)
    return Rat(-(f-d*T),d).reduce()
def at_t(P,u):
    e=int(P.degrees()[0])
    if e<0:return Rat(0)
    by=defaultdict(dict)
    for k,v in P.terms():by[int(k[0])][(0,)+tuple(k[1:])]=v
    return Rat(sum(ring.from_dict(p)*u.num**n*u.den**(e-n)for n,p in by.items()),u.den**e)
def degree(P):
    return int(P.degrees()[0])if P else -1
def split(p):
    # Laurent coefficients of p at each moving t pole; the large circle
    # contributes the polynomial part, evaluated via reversed polynomials.
    out=[]
    def coefft(F,n):
        return ring.from_dict({(0,)+tuple(k[1:]):v for k,v in F.terms()if k[0]==n})
    d=degree(p.num)-degree(p.den)
    prev=[]
    for j in range(d+1):
        a=Rat(coefft(p.num,j*-1+degree(p.num)))
        for i,r in enumerate(prev):
            a-=r*coefft(p.den,degree(p.den)-j+i)
        r=(a/Rat(coefft(p.den,degree(p.den)))).reduce()
        prev.append(r)
        if r:out.append((None,d-j,r))
    for f,n in linear(p.den):
        if not degree(f):continue
        n=int(n)
        u=root_t(f)
        den=(p.den//f**n)*f.derivative(0)**n
        sequence=[];F=p.num;D=den
        H=[]
        for j in range(n):
            fac=1 if j<2 else fac*j
            r=at_t(F,u)/fac
            H.append(at_t(D,u)/fac)
            for i,v in enumerate(sequence):r-=v*H[j-i]
            r=(r/H[0]).reduce()
            if r:out.append((u,n-j,r))
            sequence.append(r)
            F=F.derivative(0);D=D.derivative(0)
    return out

def write_term(v):
    assert all(i==0 for i in v.den.degrees()[3:])
    return [encode(v.num),encode(v.den)]
def collect():
    s=time.monotonic()
    letters={}
    kset={}
    blocks=[]
    def track(P):
        if not P:return
        for f,n in linear(P):
            if degree(f):
                a=root_t(f)
                letters[description(a)]=a
                track(a.den)
            else:kset[variable(f)]=f
    for rev in range(2):
        for j,(a,d,li)in enumerate(masters(bool(rev))):
            for F in (a,d,*li,*(1-r for r in li)):
                r=F.reduce()
                track(r.num);track(r.den)
            blocks.append(dict(orientation=rev,index=j,log=description(d),
                               dilog=[description(r)for r in li]))
    track(T);track(T-1)
    track(q.num);track(q.den);track((1-q).num)
    columns=[]
    data=load()
    for i,row in enumerate(data):
        groups=[]
        for rev in (False,True):
            for j,r in row.items():
                u=(substitute(r.num,rev)/substitute(r.den,rev)).reduce()
                u=(u*masters(rev)[j][0]/2).reduce()
                u=trunc(u,1 if j==7 else 2).reduce()
                track(u.den)
                parts=split(u)
                vals=[]
                for a,n,c in parts:
                    track(c.den)
                    vals.append([None if a is None else description(a),n,*write_term(c)])
                groups.append([int(rev)*8+j,vals])
        print(i,len(groups),sum(len(t[1])for t in groups),round(time.monotonic()-s,2),flush=True)
        columns.append(groups)
    for a,r in combinations(list(letters.values()),2):
        p=(a-r).reduce()
        track(p.num);track(p.den)
    info=dict(vars=['t','k','z','b'],basis=['G_F','G_A','D_q','E_0'],alphabet_t=sorted(letters),
              alphabet_k_polys=sorted(kset),blocks=blocks,partial=columns)
    return info
if __name__=='__main__':
    data=collect()
    print(data['alphabet_t'],data['alphabet_k_polys'])
    with gzip.GzipFile(str(root/'results/v20four_gpl.json.gz'),'wb',mtime=0)as f:
        f.write(json.dumps(data,separators=(',',':')).encode())
