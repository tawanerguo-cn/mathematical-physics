"""Reproducible Laurent tables for all non-flavour, full-mass triangles and rectangles."""
from v20jfull_box import *
from v20rayaudit import audit
from v20jfull_triangle import solve as simplex_solve
from v20jfull_groups import plan
from v20jfull_ratio import cuts
def exact_free(J,data):
    """Constant-mass term from cutting Q; the two Euclidean bubbles factor."""
    b=sy.symbols('b')
    def shift(t,v):
        if t>=1:return prod(i+v*b for i in range(1,t))
        return sy.S.One/prod(i+v*b for i in range(t,1))
    A=0
    for j,x,d,q,i in data:
        assert d[:4]==(-1,)*4 and d[4]in (0,1)
        p=[x[a]+2+(a<2)for a in range(4)]
        z=sy.Rational(str(q))*b**j*prod(shift(a,2)for a in p)/shift(sum(p),8)
        if J:
            assert J==(5,)
            z*=(sum(p)-1+8*b)/(p[0]+p[2]-1+4*b)
        if d[4]:z*=sy.Rational(-1,2)
        A+=z
    B=sy.cancel(A*32/(b**2*(1+b)))
    C=sy.series(B,b,0,2).removeO().expand()
    start=min((int(t.as_coeff_exponent(b)[1])for t in sy.Add.make_args(C)),default=0)
    exp=expgen(lambda j:2+3*(-1)**j+2*(-2)**j-(-8)**j,max(1,1-start))
    V={k:sy.expand(sum(C.coeff(b,i)*exp[k-i]for i in range(start,k+1)))for k in range(start,2)}
    return {str(i):str(q)for i,q in V.items()if q}
def checked(D,E,order,show=False):
    val=audit(D,E,list(order),False)
    bad=[x for x in val if not x[1]and x[2]<=0]
    assert not bad,bad
    return push(D,E,order,show,compact=True)
def triangle(k,c,U,show=False):
    I,p,J=k
    if J==(5,)and p==(1,2,3):
        units=cuts(k,c,U)
        mode='transfer_ratio'
    else:
        seq=pieces(k,c,U)
        if all(orders(D)for D,E in seq):
            units=[(D,E,orders(D)[0][-2])for D,E in seq]
            mode='precision_simplex'
        else:
            j,=set(range(4))-set(p)
            s=3 if j in (1,3)else 2
            leaf=next(i for i in p if ang[i][1]==s)
            D,E=hybrid(k,U,((s,(7+leaf,)),))
            order=poss(D,p)[0][-2]
            units=[(D,E,order)]
            mode='transfer'
    return dict(method=mode,order=[p for D,E,p in units],b=total(checked(D,E,p,show)for D,E,p in units))
def runbox(show=False):
    st=time.monotonic();ctx.cap=15
    path=results/'v20jfull_box.json'
    out=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    for k in [((15,15),P4,()),((15,),P4,(5,))]:
        I,p,J=k
        T=cut(I,cases(0)[k]);tag=key0(0,k)
        row=out.setdefault(tag,dict(I=I,edges=p,J=J,count=len(cases(0)[k]),id=cases(0)[k][0][-1],method='cutQ',terms={}))
        for (n,q),data in T.items():
            label=str((n,q))
            if label in row['terms']:continue
            print('start',tag,label,len(data),round(time.monotonic()-st,1),flush=True)
            if not data:m=dict(method='zero',b={})
            elif not n:m=dict(method='bubbles',b=exact_free(J,data))
            elif q==P4:
                z=residual(I,J,data)
                assert n==1
                D,E,order=scalar(z)
                m=dict(method='double_simplex',ord=order,polynomial=list(map(str,z.coeffs())),b=checked(D,E,order,show))
            else:
                key=((15,)*n,q,J)
                m=triangle(key,0,data,show)
            row['terms'][label]=m
            path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
            gc.collect()
        row['b']=total(t['b']for t in row['terms'].values())
        print('finished',k,row['b'],flush=True)
        path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
def runtri(show=False):
    st=time.monotonic();ctx.cap=15
    path=results/'v20jfull_tri2.json'
    db=tab();old=results/'v20jfull_tri.json'
    out=json.loads(old.read_text(encoding='utf8'))if old.exists()else {}
    if path.exists():out.update(json.loads(path.read_text(encoding='utf8')))
    for (c,k),t in sorted(db.items(),key=lambda a:(a[0][0],len(a[0][1][2]),a[0])):
        I,p,J=k
        if len(p)!=3 or 4 in p:continue
        tag=key0(c,k)
        if tag in out:continue
        print('tri',tag,len(t),round(time.monotonic()-st,1),flush=True)
        m=None
        if c:m=linear(out,c,k,db)
        if m is None and p==(1,2,3)and J==(5,):
            A=results/('v20jfull_ratio'+str(c)+'.json')
            if A.exists():
                m=dict(method='transfer_ratio',order=[r for D,E,r in cuts(k,c)],b=json.loads(A.read_text()))
                for D,E,od in cuts(k,c):
                    assert not [v for v in audit(D,E,list(od),False)if not v[1]and v[2]<=0]
        if m is None:m=triangle(k,c,t,show)
        row=dict(I=I,edges=p,J=J,count=len(t),id=t[0][-1],**m)
        out[tag]=row
        path.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
        gc.collect()
def linear(out,c,k,db):
    U={}
    for n in range(c+1):
        for j,x,d,q,idx in db[n,k]:
            U.setdefault((j,x,d),[0]*(c+1))[n]+=q
    R,r=Mat(list(U.values())).rref()
    piv=pivot(R,r)
    if c in piv:return
    m={key0(i,k):str(R[j,c])for j,i in enumerate(piv)if R[j,c]}
    b=total({n:str(sy.sympify(q)*sy.Rational(w))for n,q in out[tag]['b'].items()}for tag,w in m.items())
    return dict(method='linear',coefficients=m,b=b)
if __name__=='__main__':
    runbox()
    runtri()
