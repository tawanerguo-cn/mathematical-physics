"""Direct angular inclusion-exclusion. Normal cut t=s_ab/[x(1-x)]<1.
Kernels are b^4 times insertions with the hard three-leg tree stripped.
"""
from v20ang import *
from v19jets import split as split_raw
@lru_cache(None)
def split(i,j):
    # b times unregularized AP moments with powers x^(i b) (1-x)^(j b).
    return split_raw(i,j)
def TC(i):
    t=read('v10exact')['kernels']
    return sum(colors[names.index(key[:3])]*sum(s.sympify(x)*(-b)**j for j,x in enumerate(v['exact'])) for key,v in t.items() if key[-1]==('G' if i else 'Q'))
def CDR():
    k=invert(gamma(1))
    Y=mul(gamma(1)**2,invert(gamma(2)))
    B0=mul(Y,invert(1+2*b))
    L=truncate(2*(1+2*b)**2*(1-Z*b*b+5*V*b**3-31*T*b**4/2)+(1+2*b)*b*((1+b)*invert(1+2*b/3)/3-4))
    K=mul(2*b,1+b,1+2*b,invert(1+2*b/3))/3
    # L,K include b^2
    return k,Y,B0,L,K
@lru_cache(None)
def hardness():
    G1,G2,G3=[gamma(i)/i for i in [1,2,3]]
    k,Y,B0,L,K=CDR()
    k2=mul(k,k)
    c=[2*F,2*N]
    q,g,p=split(2,2)
    P=[F*q,N*g+f*p]
    d=[P[i]-c[i]*G2 for i in range(2)]
    rows=[[(0,0,1,F)],[(1,1,1,N),(2,0,0,f)]]
    # Single-face insertion plus its old four-body projection.
    S=2*F+N
    U=(2*F-N)*powx(H)+N*(powx(A)+powx(B))
    Vq=(2*F-N)*powx(H)+N*(powx(A)+powx(B))/2
    Vg=N*(powx(A)+powx(B))
    qx,gx,px=split(3,2);qy=split(2,3)[0]
    J=2*mul(P[0],U)+2*mul(Vq,F*(qx-q)+N*(qy-qx)/2)+mul(P[1],U)+mul(Vg,N*(gx-g)+f*(px-p))
    q0,g0,p0=split(1,1)
    oldG=U+2*F*(q0-2)+N*(g0-2)
    oldD=f*p0
    C=mul(k2,2*d[0]+2*d[1],oldG)+mul(k2,4*d[0],oldD)+mul(k2,G1**2,mul(2*S*G2+2*N*G3-P[1],U)-J)
    D=mul(-k2,d[0],d[0]+2*d[1])
    # Unordered triple projections minus their single-collinear intersections.
    result=dict(pair=truncate(C),disjoint=D)
    for i in [0,1]:
        RR=TC(i)
        Sext=0;Sint=0
        for a,j,l,w in rows[i]:
            p0=split(1,1)[a]
            RR-=mul(k2,w,p0,P[j]+P[l])
            for t,o,M1,M2 in [(j,l,split(2,1)[a],split(3,2)[a]),(l,j,split(1,2)[a],split(2,3)[a])]:
                Cx=(c[i]+c[t]-c[o])/2
                Sext+=mul(k2,w,Cx,mul(Y,G1,M1)-mul(G1,M2)-mul(G2,p0))
            Sint+=mul(k2,w,(c[j]+c[l]-c[i])/2,G2,Y-2,p0)
        ind=mul(k2,c[i]*(c[i]/2-N),G1,mul(Y,G1)-2*G2)
        Oex=mul(k2,c[i]*N,G1,mul(Y-1,G2)-G3)
        Oin=mul(k2,c[i]*N,G1,G2,Y-2)
        Dc=mul(k2,c[i],mul(B0**2,N*L/2+f*K,G2)/2-mul(G1,P[1]))
        result[['q','g'][i]]=truncate(RR-Sext-Sint+ind+Oex+Oin-Dc)
    result['hard']=truncate(C+D+2*result['q']+result['g'])
    result['insG']=s.expand(mul(k,2*d[0]+2*d[1])/b)
    result['insD']=s.expand(mul(k,4*d[0])/b)
    return result
def run():
    h=hardness()
    cv=read('v20ang')['series']
    out={k:series(t)for k,t in h.items() if k not in ('insG','insD')}
    for key in ('pair','disjoint','q','g','hard'):
        print(key,*out[key][:4],flush=True)
    for n,row in enumerate(out['hard']):
        d=[s.factor(y-s.sympify(f0)-s.sympify(f1)) for y,f0,f1 in zip(row,cv['hard'][n],cv['flags'][n])]
        print('diff',n,d,flush=True)
        if n<4:assert not any(d)
    out.update({k:[h[k].coeff(b,i)for i in range(2)]for k in ('insG','insD')})
    out['RR_minus_I4prime']=series(rr3())
    return out
@lru_cache(None)
def rr3():
    """b^4 (RR-I4') three-body counterterm. Hard F T3 and measure stripped."""
    t=hardness()
    k,Y,B0,L,K=CDR()
    g1=gamma(1);g2=gamma(2)
    def U(i):
        return (2*F-N)*powx(i*H)+N*(powx(i*A)+powx(i*B))
    q0,g0,p0=split(1,1)
    oldG=U(1)+2*F*(q0-2)+N*(g0-2)
    oldD=f*p0
    D=mul(k**2,g1**4,U(1)**2)/2+mul(k**2,g2**2,B0**2,N*L/2+f*K,U(2))/4
    O=mul(k**2,g1**4,U(1)**2+N*U(2)*(mul(g2,k)-1))
    return truncate(t['hard']-mul(b,k,t['insG'],oldG)-mul(b,k,t['insD'],oldD)+D-O)

if __name__=='__main__':
    (root/'results/v20angdirect.json').write_text(json.dumps(run(),indent=1,default=str)+'\n',encoding='utf-8')
