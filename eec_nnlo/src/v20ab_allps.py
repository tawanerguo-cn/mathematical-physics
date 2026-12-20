"""All-angle projected PS numerators after cancellation in g,W,t,lambda."""
from v20ab_pschange import *
from fractions import Fraction
from contextlib import redirect_stdout
from io import StringIO
def parse(z):
    f=Fraction(str(z))
    if f.denominator>1000000:
        # A rational such as 1/3 is often supplied via its nearest binary64
        # value. Only shorten the specialization when the float is identical.
        u=f.limit_denominator(1000000)
        if float(u)==float(f) and 0<u<1:f=u
    return f
def label(z):
    z=parse(z)
    return str(z.numerator)+'_'+str(z.denominator)
def target(z):
    dest=ROOT/'build'/('v20ab_general_'+label(z))
    dest.mkdir(exist_ok=True,parents=True)
    return dest

def spins(z):
    z=F.make(parse(z))
    L=z*H*(a+b)-A
    N2=L*L+4*H*H*u*z*(1-z)
    K=z*H*(a+b)+(1-2*z)*A
    J=4*z*(1-z)*S*G
    m2=N2*N2*(K*K+J/2)
    m3=u*H*N2*K*(K*K+3*J/2)
    m4=u*u*H*H*(K**4+3*K*K*J+3*J*J/8)
    q=2*z*H;p=2-q
    return [m2,(q*q*m4-2*q*A*m3+A*A*m2)/(4*u),
            (q*p*m4-(q*(B+2*u)+p*A)*m3+A*(B+2*u)*m2)/(4*u),
            (p*p*m4-2*p*(B+2*u)*m3+(B+2*u)**2*m2)/(4*u)]
@lru_cache(None)
def source(kind):return rows(kind,True,True)
def base(z,kind):
    h=spins(z)
    objs=source(kind[0])
    raw={name:sum(col.get(name,F())*s for col,s in zip(objs,h)) for name in objs[0]}
    out=stabilize(kind,raw)
    if kind=='qp':
        b0=sum(q*w for q,w in zip(ker.born(S,A,B,u),h))
        p={k:f*S*(1-x)**2/2 for k,f in out.items()}
        p['const']-=((-2*(1-x)+(1-x)**2/2)/x+F.make(1)/2)*b0
    else:
        p={k:f*S*x**2/4 for k,f in out.items()}
        mu=u+(B+(1-x)*A)/2
        dD=u*(B+u+(1-x)*H)
        cs=dD+x*A*mu+x*S*(u+(1-x)*A)/2
        p['ct']=p.pop('const')+p['J3241']*mu/(cs*dD)
    return p
def prepare(z):
    st=time.time()
    dest=target(z)
    for src in ('qp','gp'):
        if (dest/(src+'meta.json')).exists():continue
        raw=base(z,src)
        print(z,src,'projected',round(time.time()-st,2),flush=True)
        with redirect_stdout(StringIO()):vv=first(src,raw)
        names=[]
        for name,(p,count,Q) in vv.items():
            out,d=second(p)
            for a,b in d.items():count[a]=count.get(a,0)+b
            data=dict(Q=Q,den=count,p=[[*map(int,v),int(c)] for v,c in out.terms()])
            key=src+name
            names.append(key)
            (dest/(key+'.json')).write_text(json.dumps(data,separators=(',',':')),encoding='utf-8')
        (dest/(src+'meta.json')).write_text(json.dumps(sorted(names)),encoding='utf-8')
        print(z,src,'ready',round(time.time()-st,2),flush=True)
if __name__=='__main__':
    for z in sys.argv[1:]:prepare(z)
