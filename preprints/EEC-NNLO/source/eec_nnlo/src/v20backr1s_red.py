"""Reduce scalar boxes to bubbles and one rational one-dimensional primitive."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_ibsym import *
from v20backr1s_ibsym import ctx
import sympy as s
B=A(bg);Y=A(yg);R=A(rg);D=1-Y;P=1+R
def records():
    data=json.loads((results/'v20backr1s_ib.json').read_text())
    for c,H,key,num,den in data:
        f=A(ctx.from_dict(terms(num)),ctx.from_dict(terms(den)))
        if len(H)==2:
            yield c,'U',key[0][2],f;continue
        if sum(H)==4:tag='B'
        elif len(key)==4:tag='E'
        else:tag='C'
        a=next(k for i,j,k in key if k in ('y','-y + 1'))
        yield c,tag,a,f
def terms(v):
    return {m:Q(str(x))for m,x in s.Poly(s.sympify(v.replace('^','**')),*s.symbols('b y r')).terms()}
def diff(q,x):
    return A(q.u.derivative(x)*q.v-q.v.derivative(x)*q.u,q.v**2)
def segments(f,x):
    T=defaultdict(lambda:zero)
    for d,q in f.terms():
        i=list(map(int,d));t=i[x];i[x]=0
        T[t]+=ctx.from_dict({tuple(i):q})
    return dict(T)
def project():
    T=defaultdict(A)
    for c,t,a,q in records():
        if t=='C':continue
        if t=='U':
            if a=='r':continue
            T[c,a]-=q/(2*(1+2*B));continue
        # B_a + E_a = C_a with C_a proportional to r^(b-1)
        if t=='B':q=-q
        g=segments(q.v,2)
        assert len(g)==1
        h,den=next(iter(g.items()))
        G=Y if a=='y'else D
        for j,x in segments(q.u,2).items():
            k=j-h
            v=A(x,den)*R**k/((k+B*Q(2,3))*(P-G))
            T[c,'r + 1']+=v/P
            T[c,a]-=v/G
    return clean(T)
def factor(q):return str(q.v.factor())

delta=B/3
def subst(p,j,x):
    q=[bg,yg,rg];q[j]=x
    return p.compose(*q)
def apart(T,j,roots):
    f=T;X=(B,Y,R)[j]
    for a in roots:
        assert a.v==one
        while f:
            d=segments(subst(f.v,j,X.u-a.u),j)
            order=min(d)
            if order<=0:break
            n=segments(subst(f.u,j,X.u-a.u),j)
            v=A(n[0],d[order])
            f-=v/(X+a)**order
            yield a,-order,v
    if f:
        assert len(segments(f.v,j))==1 and 0 in segments(f.v,j),f
        for p,t in segments(f.u,j).items():yield A(0),p,A(t,f.v)
def reverse_y(q):
    return A(subst(q.u,1,one-yg),subst(q.v,1,one-yg))
def first():
    # Output J=B(-delta,-2delta), I(y)=int_0^infty W/(r+y), and H=B(1-delta,delta).
    O=defaultdict(A)
    for (c,label),T in project().items():
        if label=='r + 1':
            for a,k,v in apart(T,2,(Y,D,A(0),A(1))):
                if a==Y or a==D:
                    if a==D:v=reverse_y(v)
                    if k==-1:O[c,'I']+=v
                    else:
                        assert k==-2
                        O[c,'I']+=v*delta*(1/Y+3/D)
                        O[c,'J']-=v*delta/(Y*D)
                elif a==1:
                    assert k==-1
                    O[c,'J']+=v/3
                else:
                    assert not a
                    # int r^k W, W=r^-delta*(1+r)^{3delta}
                    p=A(1)
                    if k>=0:
                        for i in range(k+1):p*= (i-delta)/(-2*delta-i-1)
                    else:
                        for i in range(-1-k):p*= (-2*delta+i)/(-delta-i-1)
                    O[c,'J']+=v*p
        else:
            # U_{1-y}, shift U_y by y->1-y, so W_y=y^(-2*delta) (1-y)^(2*delta)
            if label=='y':T=reverse_y(T)
            for a,k,v in apart(T,2,(Y,A(0))):
                if a==Y:
                    assert k in(-1,-2)
                    O[c,'H']+=v*(delta/Y if k==-2 else 1)
    return clean(O)

def shift(n,d):
    q=A(1)
    if n>=0:
        for i in range(n):q*=i+d
    else:
        for i in range(n,0):q/=i+d
    return q
@cache
def w(n,m):return shift(n+1,-delta)*shift(m+1,-delta)/shift(n+m+2,-2*delta)
def lin(x,u,v=(A(0),A(0))):
    return tuple(a*x+b for a,b in zip(u,v))
@cache
def moment(k,side=0):
    # coefficients of int K/y and J*B(-delta,-delta)
    if k==-1:return (-A(1),A(Q(1,2)))if side else (A(1),A(0))
    if k<=-2:
        t=-delta if side else delta
        return lin((k+2)/(k+1-2*t),moment(k+1,side),(A(0),-t*w(k,0)/(k+1-2*t)))
    assert side==0
    c=moment(-1,1)
    for i in range(k):c=lin(-1,moment(i),c)
    return lin(2*delta/(k+1),c,(A(0),-delta*w(k,-1)/(k+1)))
def final():
    T=first()
    for c in (1,2):
        assert not(T[c,'I']+T[c,'H'])
        J=A(0)
        for a,k,p in apart(T[c,'J'],1,(A(0),A(-1))):
            if not a:J+=p*w(k,0)
            else:J+=p*((-1)**abs(k))*w(0,k)
        K=A(0),J
        for a,k,p in apart(T[c,'I'],1,(A(0),A(-1))):
            K=lin(p,moment(k),K)if not a else lin(p*((-1)**abs(k)),moment(k,1),K)
        yield c,K
def report():
    b=s.Symbol('b')
    out=[]
    for c,K in final():
        x,y=(s.sympify(str(q).replace('^','**'))for q in K)
        z=s.cancel(9*(x/2+y))
        q=s.expand(z.subs(b,0))
        out.append(dict(color=c,K=str(s.factor(x)),J=str(s.factor(y)),candidate_bm4=str(q)))
        print(c,q)
    payload=dict(status='UNRESOLVED. Conflicts with the large-chi constraint. Do not use for physics.',rows=out)
    (results/'v20backr1s_diagnostic.json').write_text(json.dumps(payload,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':report()
