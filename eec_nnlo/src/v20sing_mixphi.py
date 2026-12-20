"""Mixed qg detector orbit: exact azimuth in inverse kinematics.
Ring variables x,y,g,b,same = x,y,v,e,z. Output y,v,e,z."""
from v20sing_bphi import *
from v20four_gpl import degree,at_t
x,y,v,e,z=map(Rat,ring.gens()[:5])
h=v+y-e;j=1-y;H=h*j-v;D=(1-v-e)**2-4*v*e
a=z*x*y;b=x-v-a;c=y-e-a;d=1-x-y+a
p=x-v+e;Qb=1-x
lines=dict(b=b,c=c,d=d,p=p,q=Qb)
places={i:(-Rat(l.num.compose(ring.constant(0),*ring.gens()[1:]),l.num.derivative(0))).reduce()for i,l in lines.items()}
slopeabs=dict(b=1-z*y,c=z*y,d=1-z*y,p=Rat(1),q=Rat(1))
Rs=(4*a*d*b*c-(a*d+b*c-v*e)**2).reduce()
def coeff(P,n):
    return ring.from_dict({(0,)+tuple(k[1:]):u for k,u in P.terms()if k[0]==n})
A=-Rat(coeff(Rs.num,2));B=Rat(coeff(Rs.num,1))/2
C=v**2*y**2
K=(4*e*v**2*y**2*z*(1-z)*H).reduce()
def at(r,f):
    return (at_t(r.num,f)/at_t(r.den,f)).reduce()
jump={i:((at(a*d if i in 'bc'else b*c,places[i])-v*e)*slopeabs[i]).reduce()for i in 'bcd'}
rootQ={i:(-at(Rs,places[i])).reduce()for i in 'pq'}
def verify():
    assert not (Rs+A*x**2-2*B*x+C).reduce()
    assert not (B**2-A*C-K).reduce()
    for i,v0 in jump.items():
        assert not (v0**2+at(Rs,places[i])*slopeabs[i]**2).reduce()
    for i,T in dict(I=A,**rootQ).items():
        assert int(T.num.degrees()[1])==2
        def cy(P,n):return Rat(ring.from_dict({(0,0)+tuple(k[2:]):u for k,u in P.terms()if k[1]==n}))
        n=T.num
        disc=(cy(n,1)**2-4*cy(n,2)*cy(n,0)).reduce()
        eq=16*e**2*v*z*(z-1)*{'I':1,'p':e*(v-e)**2,'q':e}[i]
        assert not (disc-eq).reduce()
def shift(r):
    def T(P):
        assert not any(k[0] for k,c in P.terms())
        return ring.from_dict({tuple(k[1:])+(0,):c for k,c in P.terms()})
    return Rat(T(r.num),T(r.den))
def generate():
    verify()
    tab=json.load(gzip.open(root/'results/sbox3.json.gz','rt'))
    fixed=dict(v=v,e=e,H=H,D=D,w=Rat(1),r=h,u=j)
    out={}
    for key,(N,den) in tab.items():
        if key=='lnw':continue
        P=ring.from_dict({tuple(w[:6])+(0,)*5:Q(*w[6:])for w in N})
        F=x.num*P.compose(v.num,a.num,b.num,c.num,d.num,e.num,*ring.gens()[6:])
        var=[i for i in lines if i in den]
        assert var==list('bcd')or var==list('bcdpq')
        L=one
        for i in var:L*=lines[i].num
        G=Rat(1)
        for i,n in den.items():
            if i in fixed:G*=fixed[i]**int(n)
            else:assert n==1 and i in 'abcdpq'
        w=(y/(z*G)).reduce()
        # Polynomial part of x N/(b c d p q), degree <=2 in x
        m,n=degree(F),degree(L)
        assert m-n<=2
        cols={}
        for j0 in range(m-n,-1,-1):
            f=Rat(coeff(F,n+j0))
            for k,r in cols.items():f-=r*coeff(L,n+j0-k)
            cols[j0]=(f/Rat(coeff(L,n))).reduce()
        M=[Rat(1),B/A,(B**2+K/2)/A**2]
        out0={'I':(w*sum(r*M[k]for k,r in cols.items())).reduce()}
        test=Rat(F,L)-sum(r*x**k for k,r in cols.items())
        for i in var:
            # Algebraic residues with respect to the linear form itself.
            U=places[i]
            top=at_t(F,U)
            if i in jump:assert not top.num%jump[i].num,(key,i)
            res=(top/at_t(L//lines[i].num,U)).reduce()
            test-=res/lines[i]
            out0[i]=(w*res/(jump[i]if i in jump else Rat(1))).reduce()
        assert not test.reduce()
        out[key]={i:shift(r)for i,r in out0.items()}
        print(key,[len(v.num)for v in out0.values()],flush=True)
    return out
if __name__=='__main__':
    t0=time.perf_counter()
    data=generate()
    save('mixphi',{k:{i:write_term(r)for i,r in row.items()}for k,row in data.items()})
    print('time',time.perf_counter()-t0,flush=True)
