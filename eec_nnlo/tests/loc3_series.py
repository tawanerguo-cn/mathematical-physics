"""Exact endpoint checks of the compact table without the NLO endpoint input."""
from loc3_end import s,U,cache,I,L,P,defaultdict,coeff,project,ROOT,json
from loc3 import endpoint
Z=s.zeta(3)

@cache(None)
def upper(w,n,j):
    # h=1-sqrt(z), letters 1-a. Boundary is U(w) in the h convention.
    if j>len(w) or n<0:return s.S.Zero
    if not w:return s.Integer(n==0 and j==0)
    t=w[1:]
    b=1-w[0]
    if n==0:
        if not j:return U(w)
        return upper(t,0,j-1)/j if not b else s.S.Zero
    if not b:rhs=upper(t,n,j)
    else:rhs=-sum(s.Integer(b)**(-k)*upper(t,n-k,j) for k in range(1,n+1))
    return s.expand((rhs-(j+1)*upper(w,n,j+1))/n)

@cache(None)
def shift(n,j,k):
    # [d^k] h^n log^j(h), h=d/(1+sqrt(1-d)).
    if k<n:return s.S.Zero
    if n:
        return sum((-1)**(m+1)*s.binomial(s.S.Half,m)*shift(n-1,j,k-m) for m in range(1,k+1))
    if not j:return s.Integer(k==0)
    # d log(h)/d log(d)=(1+(1-d)^(-1/2))/2
    return (L-s.log(2))*shift(0,j-1,k)+sum(
        (-1)**m*s.binomial(-s.S.Half,m)*shift(0,j-1,k-m)/(2*m) for m in range(1,k+1))

@cache(None)
def yco(w,m,j,n,side):
    if not side:
        # y=sqrt(d), prefactor y^m/(1-d). n is twice d-power.
        return sum(coeff(w,k,j,0)*I**(-k)/2**j for k in range((n-m)%2,n-m+1,2))
    if n%2:return s.S.Zero
    r=1+n//2
    return sum((-1)**a*s.binomial(s.Rational(m,2),a)*upper(w,b,j)*shift(b,j,r-a)
               for a in range(r+1) for b in range(r-a+1))
def run():
    combined=json.loads((ROOT/'data/loc3_combined.json').read_text())
    out={}
    for key,data in combined.items():
        q=[]
        y=[]
        for t,w,i,j,r,l,p in data:
            if t=='q':q.append([w,i,j,[-r,0,0],l,p])
            else:y.append([w,i,j,r,l,p])
        cq={(tuple(w),i,j,r,l):p for w,i,j,(r,_,_),l,p in q}
        for (w,i,j,r,l),p in cq.items():
            assert cq[tuple(-a for a in w),i,j,r,l]==[(-1)**(k+r)*a for k,a in enumerate(p)]
        for side in (0,1):
            d=defaultdict(lambda:s.S.Zero)
            # The q part of F0 is allowed to have higher poles canceled by the y part.
            from loc3_end import change
            for w,i,j,(r,_,_),l,p in q:
                for k,a in enumerate(p):
                    if not a:continue
                    m=(k-r)*(-1 if side else 1)
                    c=s.Rational(a,l)*I**(k-r)*P**(2*i)*Z**j
                    for n in range(7-m):
                        for b in range(len(w)+1):
                            v=coeff(tuple(w),n,b,side)
                            if not v:continue
                            for h in range((6-m-n)//2+1):d[m+n+2*h]+=c*v*change(m+n,b,h)
            for w,i,j,r,l,p in y:
                for k,a in enumerate(p):
                    if not a:continue
                    c=s.Rational(a,l)*P**(2*i)*Z**j
                    for n in range(-2 if side else k+r,7):
                        for b in range(len(w)+1):
                            d[n]+=c*yco(tuple(w),k+r,b,n,side)*(1 if side else L**b)
            ex=endpoint(key,side)
            err={n:s.expand(d[n]-(ex.get(n//2,0) if n%2==0 else 0)) for n in range(-10,7)}
            errors={k:v for k,v in err.items() if v}
            print(key,side,'nonzero coefficients',errors,flush=True)
            assert not errors
            out[f'{key}_side{side}']=err
    (ROOT/'results/loc3_series_check.json').write_text(json.dumps(out,indent=2,default=int)+'\n')
if __name__=='__main__':run()
