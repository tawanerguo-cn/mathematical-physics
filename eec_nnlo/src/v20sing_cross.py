"""Four-body matched G_P, cross-line measurement. Rational angular reduction."""
from v20sing_g import *
from v20four_gpl import substitute
from singlet_born import numerator
from math import prod

def rational_parts():
    X0,Y0,G,U,V=ring.gens()[:5]
    A0=X0-G;B0=Y0-G;M=1-X0-Y0+G
    a=U;b=G;c=A0-U;d=V;e=M;f=B0-V
    H=U+G+V;Hb=X0+Y0-H
    D=(1-X0)*(1-Y0)
    N=(numerator(a,b,c,d,e,f)*D-numerator(a,d,e,b,c,f)*(1-Y0)*Hb
         -numerator(a,c,b,e,d,f)*(1-X0)*H+numerator(a,e,d,c,b,f)*H*Hb)
    def ev(p,j,x):
        T=list(ring.gens());T[j]=x
        return p.compose(*T)
    def coeff(p,i,j):
        return ring.from_dict({tuple(0 if y==i else r for y,r in enumerate(e)):c for e,c in p.terms()if e[i]==j})
    def div(p,q,i):
        r=p;d=q.degrees()[i]
        assert coeff(q,i,d)==one
        P=ring.constant(0)
        while r and r.degrees()[i]>=d:
            n=r.degrees()[i];v=coeff(r,i,n)*ring.gens()[i]**(n-d)
            r-=q*v;P+=v
        assert r+P*q==p
        return P
    poly=div(N,(B0-V)*H*Hb,4)
    assert poly.degrees()[4]==1
    # azimuthal average v = (B U + g m)/A - 2 U g m / A^2
    poly=coeff(poly,4,0)*A0**2+coeff(poly,4,1)*((B0*U+G*M)*A0-2*U*G*M)
    P=ev(N,4,B0)
    test=B0*(U-A0)+G*M
    P=P//test
    assert ev(N,4,B0)==test*P
    # <1/(B-v)>=1/(B |U/A-1+Z|); test/B/|U/A-1+Z|=A sign
    S=-P*A0
    RH=ev(N,4,-U-G)
    RK=ev(N,4,X0+Y0-U-G)
    rows={}
    for label,p,den,roots in [('Q',poly,D*A0**2,[ring.constant(0)]),
                              ('S',S,D,[ring.constant(0),X0,-Y0]),
                              ('H',RH,D*(X0+Y0),[ring.constant(0),-Y0]),
                              ('K',RK,D*(X0+Y0),[ring.constant(0),X0])]:
        # U=A*u. Return polynomial coefficients and residues in u.
        rem=prod(U-h for h in roots)
        po=div(p,rem,3)
        def push(num,bot):
            v=Rat(num,bot).reduce()
            out=(substitute(v.num,False)/substitute(v.den,False)).reduce()
            return (out*J/4).reduce()
        pp=[push(coeff(po,3,j)*A0**j,den)for j in range(int(po.degrees()[3])+1)]if po else []
        poles={}
        for r in roots:
            w=ev(p,3,r)
            d=den*A0*prod(r-s for s in roots if r!=s)
            key='o' if not r else 'a' if r==X0 else 'b'
            poles[key]=push(w,d)
        rows[label]=pp,poles
        print(label,'degree',len(pp)-1,'poles',list(poles),flush=True)
    return rows

lam=(1-Z).reduce()
uA=(x/A).reduce()
uB=(-y/A).reduce()
G=(1-z*k-z*k*(1-k)*t).reduce()
H1=(k/(k-1)).reduce()
H2=(k*z*(k-1)/G).reduce()
K1=(k*z/(k*z-1)).reduce()
K2=(k*t*z*(k-1)/G).reduce()
Croot=(-q/om).reduce()
vl=[*vletters,H1,H2,K1,K2,uA,uB,1/lam,(uA/lam).reduce(),(uB/lam).reduce()]
vl=[u.reduce()for u in vl]
LF=[L,(B/m).reduce(),Z,(a/q).reduce(),(1+q-a).reduce(),lam]

def measures(parts):
    d=[{}for i in range(4)]
    # Q+sign(u-lambda) S=Q+S-2 1_(0,lambda) S.
    for name in ('Q','S'):
        pp,poles=parts[name]
        for j,v in enumerate(pp):
            add(d[0],(None,j),v)
            if name=='S':add(d[1],(None,j),(-2*v*lam**(j+1)).reduce())
        for j,v in poles.items():
            add(d[0],({'o':0,'a':9,'b':10}[j],1),v)
            if name=='S':add(d[1],({'o':0,'a':12,'b':13}[j],1),-2*v)
    # H: u=v(a+(1-a)v)/D ; K: u=1-v(a+(1-a)v)/D.
    for p,name in [(2,'H'),(3,'K')]:
        pp,poles=parts[name];assert len(pp)==2
        if name=='K':pp=[pp[0]+pp[1],-pp[1]]
        add(d[p],(2,1),(pp[0]/(t*om)).reduce())
        # u0/D = (1-a)/om^2 + .../D + .../D^2
        pos=((1-a)/om**2).reduce()
        neg=(-q*(a-q)/om**2).reduce()
        zero=(-q*pos-neg/q).reduce()
        add(d[p],(None,0),(pp[1]*pos/t).reduce())
        add(d[p],(2,1),(pp[1]*zero/(om*t)).reduce())
        add(d[p],(2,2),(pp[1]*neg/(om**2*t)).reduce())
        for j,v in poles.items():
            l,r={('H','o'):(0,3),('H','b'):(5,6),('K','o'):(1,4),('K','a'):(7,8)}[name,j]
            f=((1 if name=='H' else -1)*v/(t*(1-a)*(vl[l]-vl[r]))).reduce()
            add(d[p],(l,1),f)
            add(d[p],(r,1),-f)
            s=Rat(0)if j=='o' else uB if j=='b' else uA
            if name=='K':s=1-s
            assert not (a-s*om+(1-a)*(vl[l]+vl[r])).reduce()
            assert not (s*q+(1-a)*vl[l]*vl[r]).reduce()
    assert not (d[0][0,1]+d[1][0,1]+d[2][0,1]-d[3][1,1]).reduce()
    return list(map(reduce,d))

def words(p):
    # (log-indices, li-index, angular GPL word), li=1 Li2(lambda), li=2 zeta2
    # ell_A ell_B +(ell_A+ell_B) log Z - Li2(lambda) -2 ell_A log(1-u)+2 Li2(u)
    ans=Counter({((0,1),0,()):1, ((0,2),0,()):1, ((1,2),0,()):1, ((),1,()):-1})
    if p in (0,1):
        h=1 if p==0 else 11
        ans[(0,),0,(h,)]-=2;ans[(),0,(0,h)]-=2
    else:
        du={0:1,3:1,2:-1};db={1:1,4:1,2:-1}
        if p==2:
            for i,c in db.items():ans[(0,),0,(i,)]-=2*c
            for i,c in du.items():
                for j,w in db.items():ans[(),0,(i,j)]-=2*c*w
        else:
            ans[(0,3),0,()]-=2
            for i,c in du.items():ans[(0,),0,(i,)]-=2*c
            ans[(),2,()]+=2
            for i,c in db.items():
                ans[(3,),0,(i,)]-=2*c
                for j,w in du.items():ans[(),0,(i,j)]-=2*c*w
    return {k:v for k,v in ans.items() if v}

def angular_cross():
    parts=rational_parts()
    measures0=measures(parts)
    out={}
    I=primitive(vl)
    for p,terms in enumerate(measures0):
        for (pole,h),coef in terms.items():
            for (ls,zz,w),c in words(p).items():
                for word,d in I(pole,h,w).items():
                    L0=ls
                    if word and word[0]==11:
                        assert len(word)==1,word
                        L0=tuple(sorted(ls+(2,)));word=()
                    add(out,(L0,zz,word),(coef*d*c).reduce())
        # map u>epsilon into the integration variable, with the finite log shifts
        if p:
            c0=terms[(0,1)]if p!=3 else -terms[(1,1)]
            shift=[-1,5,3,4][p]
            for (ls,l),c in [(((0,1),0),1),(((0,2),0),1),(((1,2),0),1),(((),1),-1)]:
                add(out,(tuple(sorted(ls+(shift,))),l,()),c*c0)
    return reduce(out)
if __name__=='__main__':
    start=time.monotonic()
    f=angular_cross()
    print('angular cross',len(f),time.monotonic()-start,flush=True)
    save('cross_angular',[[state,*write_term(r)]for state,r in f.items()])
    print('degrees',Counter(max(degree(p)for p,n in w.den.factor()[1]) for w in f.values()))

