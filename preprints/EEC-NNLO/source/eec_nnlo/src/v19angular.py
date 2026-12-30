"""Second pole from the two angular flags of the soft-subtracted five-parton density.
Here b also denotes a temporary analytic weight in nested(); Z=zeta(2)."""
import sympy as s
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
b,F,N,f,Z,H,A,B=s.symbols("b F C f Z2 H A B")
S=2*F+N
cs=[F**2,F*N,N**2,F*f,N*f,f**2]
def tr(x,n=2):
    y=s.expand(x)
    return sum(u*b**i for i in range(-2,n+1)if (u:=y.coeff(b,i)))
def calc(i,j,dim=0):
    # b times the three integrated splitting functions. h = 1 + dim*b
    x,y=i*b,j*b
    V=1-i*j*Z*b*b
    u=1-x-y
    return (tr(2*V/j+b*(-2*u+(1+dim*b)*(1+y)*u*(2-x-y)/4)),
            tr(V*(s.Rational(1,i)+s.Rational(1,j))+b*(-2*u+(1+x+y)*u*(2-x-y)*(3-x-y)/36)),
            tr(b*(u-2*(1+x+y)*(1-dim*b)*u*(2-x-y)*(3-x-y)/36)))
def G(i):return (1+Z*b*b*i*i/2)/i
def nested():
    q,g,p=calc(1,1)
    P=[F*q,N*g+f*p];c=[2*F,2*N]
    X=calc(2,1);Y=calc(1,2)
    out=[]
    for i in (0,1):
        R=0;U=0;L=0
        for m,j,k,w in ([(0,0,1,F)] if not i else [(1,1,1,N),(2,0,0,f)]):
            for a,d,t in [(j,k,X[m]),(k,j,Y[m])]:
                R+=w*t*P[a]
                U+=w*t*c[a]*G(1)
                L+=w*t*(c[i]+c[a]-c[d])/2*G(1)
        D=c[i]**2*G(1)**2+c[i]*G(2)*P[1]
        O=c[i]*((2*c[i]-N)*G(1)**2+3*N*G(2)*G(1))
        ans=tr((R-U-L-D+O)/2)
        assert not ans.coeff(b,0) and not ans.coeff(b,1),ans
        out.append(ans.coeff(b,2))
    return out
def endpoint():
    # integrated D and col(S-O) through b^2 after multiplying by b^4
    def power(l):return 1+b*l+b*b*l*l/2
    U=(2*F-N)*power(H)+N*(power(A)+power(B))
    U2=(2*F-N)*power(2*H)+N*(power(2*A)+power(2*B))
    V=(2*F-N)*power(H)+N*(power(A)+power(B))/2
    W=N*(power(A)+power(B))
    q,g,l=calc(2,2,1);qx,gx,lx=calc(3,2,1);qy,gy,ly=calc(2,3,1)
    qt,gt,lt=calc(3,3,1)
    reg=2*(F*q*U+V*(F*(qx-q)+N*(qy-qx)/2))+N*(g*U+W*(gx-g))+f*(l*U+W*(lx-l))
    same=2*F*N*qt+N*N*gt+f*(2*F-N)*lt
    sub=2*(G(1)*G(2)*(S-N)*U+N*G(1)*G(3)*U+N*S*G(2)*G(3))
    col=tr(G(1)*reg+G(2)*same-sub)
    h=1+b
    L=2*(1+2*b)**2*(1-Z*b*b)+b*(1+2*b)*(h*(3-2*b)/9-4)
    K=2*h*(1+2*b)*b*(3-2*b)/9
    D=tr((1+Z*b*b)*U**2/2+(1-4*b+(12+Z)*b*b)*U2*(N*L+2*f*K)/8)
    oq,og,ol=calc(1,1,1)
    # constant weight sum_i C_i times (new NLO soft+col - old I_3)
    diff=tr((2*F+2*N)*(S*Z*b*b+G(1)*(2*F*q+N*g-2*S*G(2))-(2*F*oq+N*og-2*S))
           +4*F*f*(G(1)*l-ol))
    assert not diff.coeff(b,0) and not diff.coeff(b,1)
    return D,col,diff
def rows(expr):
    p=s.Poly(s.expand(expr),F,N,f)
    return [p.coeff_monomial(u) for u in cs]
def compute():
    q,g=nested()
    D,col,shift=endpoint()
    dq=-3*F/2;dg=-s.Rational(11,6)*N+2*f/3
    dis=dq**2+2*dq*dg
    answer=tr(D+col-shift+b**2*(dis+2*q+g))
    ref=json.loads((root/'results/v15forest.json').read_text())['blocks']['RR_double']
    diffs=[[s.expand(c-(-1)**j*s.sympify(w[j]))for w,c in zip(ref,rows(answer.coeff(b,j)))] for j in range(3)]
    print(q,g,dis,shift,sep='\n')
    print('differences',diffs)
    assert not any(sum(diffs,[]))
    return dict(colors=['FFF','FFA','FAA','FFf','FAf','Fff'],nested_q=q,nested_g=g,disjoint=dis,
               angular=rows(dis+2*q+g),nlo_shift=rows(shift.coeff(b,2)),double=rows(answer.coeff(b,2)),difference=diffs)
if __name__=='__main__':
    (root/'results/v19angular.json').write_text(json.dumps(compute(),default=str,indent=1)+'\n')
