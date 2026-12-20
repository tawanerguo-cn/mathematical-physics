"""D3 and F0 in two finite harmonic-polylogarithm tables. Independent of nlo._g."""
from loc3_mom import basis,s,TABLE,nlo,defaultdict,ROOT,json,P,Z
from math import lcm
def rational():
    q,y=s.symbols('q y')
    D=defaultdict(lambda:s.S.Zero)
    F=defaultdict(lambda:s.S.Zero)
    for out,ch,c in [(D,'E20',1),(D,'E11',1),(D,'extra',1),(F,'A',-3),(F,'H0',-2)]:
        for w,i,j,(r,v,t),l,b in TABLE[ch]:
            assert v==t==0
            out['q',tuple(w),i,j]+=sum(s.Rational(c*a,l)*q**(m-r) for m,a in enumerate(b))
    for ch,fac in [('Blc',4),('Bnlc',-8),('Bqq',8)]:
        for key,(b,l,i,j) in nlo.TABLE[ch]['exact'].items():
            if key in ('g25','g39'):
                kind='q'
                R=-sum(a*q**(2*m-i)*(q*q-1)**((i+j)//2-m) for m,a in enumerate(b[::-1]))
            else:
                kind='y'
                R=sum(a*y**(2*m-i)*(1-y*y)**(1-j//2) for m,a in enumerate(b[::-1]))
            for w,k in basis()[key].items():
                i0=int(k.has(P));j0=int(k.has(Z))
                f=s.Rational(k/(P**(2*i0)*Z**j0))
                F[kind,w,i0,j0]+=fac*f*R/l
    def pack(d):
        out=[]
        for (t,w,i,j),v in sorted(d.items()):
            if not s.expand(v):continue
            x=q if t=='q' else y
            pol=s.Poly(s.expand(v*x**10),x,domain=s.QQ)
            c=pol.all_coeffs()[::-1]
            l=lcm(*(u.q for u in c))
            p=[int(u*l) for u in c]
            r=-10
            while not p[0]:r+=1;p=p[1:]
            out.append([t,w,i,j,r,l,p])
        return out
    return {'D3':pack(D),'F0':pack(F)}

if __name__=='__main__':
    out=rational()
    for k,t in out.items():print(k,len(t),'q words',sum(v[0]=='q' for v in t))
    (ROOT/'data/loc3_combined.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
