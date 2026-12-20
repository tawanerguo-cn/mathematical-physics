"""Four negative angular edges in the RR m=3 branch.

All summands refer to a^3 times 16 in the notation of v20rfour.md.
"""
import v20rfcycles as inputs
from v20jfull_pack import *
from v20jfull_triangle import Triangle,orient,orders
from v20jfull_ratio import transform,ratio
from v20kq import expgen
from v20star import rise
import sympy as sy
from math import comb
def extend(key,U):
    """Put two, or the required maximum number of, dummy S denominators in J."""
    I,p,J=key
    new=defaultdict(Q)
    ex=[-inputs.degree(I,J,x) for _,x,_,_,_ in U]
    d=max(ex)
    for (j,x,h,v,i),e in zip(U,ex):
        assert 0<=d-e<=1
        if e==d:new[j,x,h]+=v
        else:
            for l in range(4):
                a=list(x);a[l]+=1
                new[j,tuple(a),h]+=v
    return (I,p,J+(15,)*d),[(j,x,h,v,i)for (j,x,h),v in new.items()if v]

def timesS(table,E):
    """Multiply scalar master integrand by (x0+x1)/(x0+x1+x2+x3)."""
    x,y,p,q,u,v,t,z,a,*_=ring().gens()
    R=1+z;A=a*R;T=1+p+q;U=1+u+v
    K=Set(table);F=defaultdict(Poly)
    for f in [[(x,1),(1+x,-1),(T,-1)],[(1+x,-1),(U,-1)]]:
        c,h=K.product(f+[(A*T,1),(A*T+p+R*q,-1)])
        for k,w in E.items():F[plus(k,h)]+=c*w
    return dict(F)
def residual_ratio(J,A):
    cc=inputs.Ctx.get(('x','y','r','s','b'))
    x,y,r,s,b=cc.gens()
    P=cc.constant(0)
    den=cc.constant(1)
    for l in range(2):
        for w in range(2):
            X=((x,y)[l],(y,x)[l],(r,s)[w],(s,r)[w])
            B=cc.constant(0)
            for j,u,D,v,i in A:
                assert D==(-1,-1,-1,-1,0) and inputs.degree((15,),J,u)==-1
                B+=prod(t**(k+m)for t,k,m in zip(X,u,(0,0,2,2)))*v*b**j
            H=prod(sum(X[k]for k in range(4)if q>>k&1)for q in J)
            P=P*H+B*den
            den*=H
    ans=P/(4*(x+y)*(x+y+r+s)*den)
    assert all(not any(q[:4])for q,v in ans.terms())
    return Poly([ans.to_dict().get((0,0,0,0,i),0)for i in range(10)])
def bubble(J,A):
    Z=[]
    for j,x,d,q,i in A:
        assert d[-1]in (0,1,2)
        if d[-1]<2:Z.append((j,x,d,q,i))
    if not any(d[-1]==2 for j,x,d,q,i in A):return exact_free(J,Z)
    # Each tensor bubble projects on p^2=0, p.e=1/2, p_perp^2=-1/4.
    # Therefore <D23^2> = 1/4 [1+1/(1+2b)].
    M=[(j,x,(*d[:4],0),q,i)for j,x,d,q,i in A if d[-1]==2]
    f=exact_free(J,Z);g=exact_free(J,M)
    U=sy.symbols('b')
    def val(R):return sum(sy.sympify(w)*U**int(k)for k,w in R.items())
    L=sy.series(val(f)+val(g)*(1+1/(1+2*U))/4,U,0,2).removeO().expand()
    return {str(i):str(L.coeff(U,i))for i in range(-6,2)if L.coeff(U,i)}
def rectangle(show=False):
    D,E,order=scalar()
    E=timesS(D,E)
    return checked(D,E,order,show)
def parts():
    data=inputs.data()
    for (I,p,J,c),A in data.items():
        if p!=P4 or c:continue
        for color,t in [(1,Q(-3,2)),(2,Q(1,2))]:
            assert [(n,x,d,q*t,k)for n,x,d,q,k in A]==data[I,p,J,color]
        C=cut(I,A)
        for (m,h),L in sorted(C.items()):
            if L:yield len(I),m,h,J,L
def testhy(key,U):
    k,L=extend(key,U)
    I,p,J=k
    j,=set(range(4))-set(p)
    v=3 if j in (1,3)else 2
    leaf=next(i for i in p if ang[i][1]==v)
    D,E=hybrid(k,L,((v,(7+leaf,)),))
    W=poss(D,p)
    return len(E),len(D),W[:1]
def inspect():
    ctx.cap=14
    for n,m,h,J,L in parts():
        if m==0:q=bubble(J,L)
        elif h==P4:q=residual_ratio(J,L)
        else:q=testhy(((15,)*m,h,J),L)
        print(n,m,h,len(L),str(q)[:138],flush=True)
def splitold(k,c,data=None):
    I,p,J=k
    if data is None:data=cases(c)[k]
    assert p==(1,2,3) and J[0]==5
    D,E=hybrid(k,data,((2,(9,)),));K=Set(D)
    x,y,r,s,u,v,t,a,d,z,e,w=ring().gens()
    i=K.lookup.get(fkey(r+z));j=K.lookup[fkey(x+r+z)]
    if i is None:return [(D,E)]
    R=pfrac(D,E,i,j)
    return [clean(D,{u:q for u,q in R.items()if (u[i]<0)==m}) for m in (False,True)if any((u[i]<0)==m for u in R)]
def cuts(k,c,data=None):
    pieces=splitold(k,c,data)
    out=[]
    for D,E in pieces:
        V=poss(D,k[1])
        if V:
            out.append((D,E,V[0][-2]))
        else:
            D,E=ratio(D,E,1,2,3,k[1])
            L=[v for v in paths0([pp(f)for f in D],m=(0,1,2,8,9,10))if not v[0]and (not v[1]or v[3][-1]==2)]
            out.append((D,E,L[0][-2]))
    return out

def tri(k,L):
    k,L=extend(k,L)
    I,p,J=k
    j,=set(range(4))-set(p)
    leg=ang[j][1]
    leaf=next(i for i in p if ang[i][1]==leg)
    D,E=hybrid(k,L,((leg,(7+leaf,)),))
    order=poss(D,p)
    if order:return [(D,E,order[0][-2])]
    return cuts(k,0,L)
def tri_one(I,p,J,L,show=False):
    from v20rfpush import verified
    TT=tri((I,p,J),L)
    return total(verified(D,E,w,show)for D,E,w in TT)

def rescale(val,P):
    U=sy.symbols('b')
    A=sum(sy.Rational(str(v))*U**i for i,v in enumerate(P.coeffs()))
    w=sy.expand(A*sum(sy.sympify(y)*U**int(j)for j,y in val.items()))
    return {str(i):str(w.coeff(U,i)) for i in range(-7,2)if w.coeff(U,i)}
def joined_triangles():
    from v20rffin_tri import orient0
    T=defaultdict(lambda:defaultdict(Q))
    for n,m,p,J,L in parts():
        if not m or len(p)==4:continue
        U=[(0,j,X,D,q)for j,X,D,q,i in L]
        key,A=orient0(((15,)*m,p,J),U)
        for c,j,x,d,w in A:T[n,key][j,x,d]+=w
    for (n,key),P in sorted(T.items(),key=lambda t:(-t[0][0],t[0][1])):
        yield n,key,[(0,j,x,d,c)for (j,x,d),c in P.items()if c]
def rectsolve(show=True,only=None):
    from v20rffin_tri import plan_simplex
    from v20rfpush import verified
    from v20rfguard import guard
    guard()
    ctx.cap=15
    path=results/'v20rfbox_triangles.json'
    d=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    for n,k,U in joined_triangles():
        tag=str((n,k))
        if tag in d:continue
        if only is not None and k[2]!=only:continue
        print(tag,len(U),flush=True)
        try:P=plan_simplex(k,U,[0])[1]
        except ValueError:continue
        pieces=[verified(D,E,w,show)for D,E,w in P]
        d[tag]=dict(original_n=n,I=k[0],p=k[1],J=k[2],rows=len(U),order=[q[2]for q in P],b=total(pieces))
        path.write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')
        print('saved',tag,flush=True)
        gc.collect()
    return d
def combined(show=False):
    from v20rfguard import guard
    guard(960)
    from v20rfpush import verified
    ctx.cap=15
    path=results/'v20rfbox_steps.json'
    archive=results/'v20rfbox_triangles.json'
    if not archive.exists():rectsolve(show,())
    alt=json.loads(archive.read_text(encoding='utf8'))
    d=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    scalarpath=results/'v20rfbox_scalar.json'
    if not scalarpath.exists():scalarpath.write_text(json.dumps(rectangle(show),indent=2)+'\n',encoding='utf8')
    D0=json.loads(scalarpath.read_text(encoding='utf8'))
    for n,m,h,J,L in parts():
        tag=str((n,m,h))
        if n==2 and len(h)==3:continue
        if tag in d:continue
        print(tag,len(L),flush=True)
        if not m:v=bubble(J,L)
        elif h==P4:v=rescale(D0,residual_ratio(J,L))
        else:
            P=tri(((15,)*m,h,J),L)
            v=total(verified(D,E,o,show) for D,E,o in P)
        d[tag]=dict(original_n=n,n=m,p=h,J=J,terms=len(L),b=v)
        path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
        print('saved',tag,v.get('-3','0'),flush=True)
        gc.collect()
    B=[v for v in alt.values()if v['original_n']==2]
    assert len(d)==8 and len(B)==2
    y={str(n):total(v['b']for v in [*d.values(),*B]if v['original_n']==n)for n in (1,2)}
    z={n:{a:v for a,v in r.items()if int(a)<=0}for n,r in y.items()}
    ratio=['1','-3/2','1/2']
    doc=dict(scheme='b=-epsilon. N=1. K=16 times bare spectrum. FFF represented, multiply by color_ratio for FFA, FAA.',
             full=z,color_ratio=ratio,source_rows={'200':582,'217':477},source_p=list(P4))
    (results/'v20rfbox.json').write_text(json.dumps(doc,indent=2)+'\n',encoding='utf8')
    print(z,flush=True)
    return doc
if __name__=='__main__':combined(True)
