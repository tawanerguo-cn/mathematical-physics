"""Rational pullbacks to compact coordinates for numerical evaluation."""
from v20nags_tables import *
from flint import fmpz_mpoly_ctx
Z=fmpz_mpoly_ctx.get(('T','p','q','h'))
T,p,q,h=Z.gens()
def integer(P):
    den=lcm(*(int(x.denominator) for x in P.coeffs()))
    return Z.from_dict({a:int(b*den) for a,b in P.terms()}),den

def pull(poly,axis,P,Q,bound=None):
    n=int(poly.degrees()[axis]) if bound is None else bound
    rows=[{}for i in range(n+1)]
    for a,b in poly.terms():
        j=int(a[axis])
        rows[j][a[:axis]+(0,)+a[axis+1:]]=b
    v=Z.constant(0)
    for i,r in enumerate(rows[::-1]):
        v=P*v+(Q**i)*Z.from_dict(r)
    return v
def xscale(z):
    # 2/3 contains the whole half-angle X interval. Use a rational upper bound
    # on 1/(1+sqrt(1-z)) elsewhere so the polynomial evaluation remains stable.
    return Fraction(2,3) if z==Fraction(1,2) else (1+z)/2
def odds(f,gs,z):
    a=xscale(z)
    ns=tuple(map(int,f.degrees()))
    for idx,x in enumerate([T,p,q,h]):
        f=pull(f,idx,x,1+x) if gs or idx!=1 else pull(f,idx,a.numerator*x,a.denominator*(1+x))
    return f,ns
def convert(P,gs,branch,z):
    a,b=z.numerator,z.denominator
    A,Q=integer(P.n)
    if gs:
        g=p*q
        W=b*p+a*(1-p)*(1-q)
        d=b-T*W
        y=b*h*(1-T)*(1-T*g)
        v=pull(A,3,y,d)
        return v,Q,0,0,int(A.degrees()[3])
    C=b-a*p
    g=a*p*(1-p)
    if branch==0: W=b*g+a*(b-a)*p*p*q
    elif branch==1:W=a*b*(1-p)+(b-a)*b*q
    else:W=a*p*C+a*(b*(1-p)-p*C)*q
    H=pull(A,3,h*(1-T)*(1-T*p),1-T*q)
    dp,dq,dh=int(H.degrees()[1]),int(H.degrees()[2]),int(A.degrees()[3])
    H=pull(H,1,g,C)
    H=pull(H,2,W,b*C)
    return H,Q*b**dq,dp+dq,0,dh


def middle(f,f3,z):
    za,zb=z.numerator,z.denominator
    n=f.n
    q3=f3.n*(f.d//f3.d)
    assert f3.n*f.d==q3*f3.d
    a,na=integer(n)
    b,nb=integer(q3)
    da=int(a.degrees()[3])
    def step(v):
        return pull(v,3,h*(1-T)*(1-T*p),1-T*q,da)
    x,y=step(a),step(b)
    dp,dq=[int(j)for j in x.degrees()[1:3]]
    # Use the common degrees and a single factor C for Y-X.
    C=zb-za*p
    g=za*p*(1-p)
    W=za*(p*C+(zb*(1-p)-p*C)*q)
    def sub(v):
        return pull(pull(v,1,g,C,dp),2,W,zb*C,dq)
    return (sub(x)*C*nb+sub(y)*(zb*(1-p)-p*C)*na,
            na*nb*zb**dq,dp+dq+1,0,da)

def coeffile(gs,z,branch):
    return folder/f'{"g" if gs else "s"}{branch}_{str(z).replace("/","_")}.npz'
def data(gs,z,branch):
    start=time.time()
    if not stpath(gs,z).exists():
        if not basefile.exists():
            import v20nags_proj
            v20nags_proj.make()
        stable(gs,z)
    raw=load(stpath(gs,z))
    out={}
    for key in sorted(set(k for k,i in raw)):
        for idx in [branch]:
            f=raw[key,idx]
            if not f.n:continue
            pn,Q,cp,u,yp=convert(f,gs,branch,z) if branch<2 else middle(f,raw[key,3],z)
            v,deg=odds(pn,gs,z)
            if not gs:Q*=xscale(z).denominator**deg[1]
            content,facts=f.d.factor()
            arr=np.zeros(tuple(i+1 for i in deg),float)
            for indices,c in v.terms():arr[indices]=float(c)
            arr/=Q*float(content)
            # Serialize small exact denominator factors separately
            den=[[[[*map(int,a),float(c)]for a,c in d.terms()],int(e)]for d,e in facts]
            name=key+':'+str(idx)
            out[name]=arr
            out[name+'_den']=np.array(json.dumps([cp,yp,den]))
            print(key,idx,len(pn),len(v),deg,round(time.time()-start,2),psutil.Process().memory_info().rss//10**6,flush=True)
    np.savez(coeffile(gs,z,branch),**out)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        data(s[0]=='g',Fraction(1,2),int(s[1]))



