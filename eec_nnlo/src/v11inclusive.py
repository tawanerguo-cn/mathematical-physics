"""Two-leg reduction of the matched soft and collinear overlap operator."""
from v10sub import pol,geom,b,Z,V,T,s,root,json
from ibp_insertions import antenna_qq,antenna_gg,p,u,e,N,n,F,C,f
from functools import lru_cache
@lru_cache(None)
def ratio(args,tot):
    coeff=lambda j:sum(t**j for t in args)-tot**j
    a=coeff(2)*Z/2;d=-coeff(3)*V/3
    return 1+a*b**2+d*b**3+T*(s.Rational(1,4)*coeff(4)+s.Rational(5,16)*coeff(2)**2)*b**4
def reg(x,k):
    if x==0:return 1/s.Integer(k)
    return s.prod(j+k*b for j in range(1,x))
def simplex(*args):
    x,y=zip(*args);m=sum(x);r=sum(y);a=x.count(0)
    D=s.prod(j+r*b for j in range(1,m))
    return pol(b**(2-a)*ratio(y,r)*s.prod(reg(i,k)for i,k in args)*s.series(1/D,b,0,5).removeO())
def tree(i=0,j=0,k=0):
    def I(x,y,z):return simplex((1+x,1+i),(1+y,1+j),(1+z,1+k))
    return pol(2*I(1,-1,-1)+(1+b)*(I(0,1,-1)+I(0,-1,1))+2*b*I(0,0,0))
def init():
    Y=s.expand(ratio((1,1),2))
    B=pol(Y*geom(1))
    q=pol(2*(Y-1)/b+(b-3)*B/2)
    g=pol(2*(Y-1)/b+B*(-2+(1+b)*geom(3)/2))
    a=pol(B*(1-geom(3)))
    return q,g,a
def tc(tag):
    tab=json.loads((root/'results/v10sub.json').read_text())
    return sum(s.sympify(v)*(-b)**j for j,v in enumerate(tab[tag]['remainder']))
def main():
    q,g,a=init()
    K=pol(ratio((),1)**2)
    # e^-2gamma b/Gamma(1+b)^2 ; coefficient of b^4 from product
    L=pol((1+2*b)**2*(2-2*Z*b*b+10*V*b**3-31*T*b**4)+(1+2*b)*b*((1+b)*geom(3)-4))
    J=pol(2*(1+b)*(1+2*b)*b*geom(3))
    Y=pol(ratio((1,1),2)*geom(1))
    c=pol(K*Y**2)
    d=2*F*q+C*g+f*a
    x=tree()
    W=2*F*tree(1)+C*(2*tree(0,1)-tree(1))
    core=W+b*d*x-2*F+b**2*F*q*q-b*d*(2+2*b*q)
    val=pol(K*core+c*(C*L+2*f*J)/4+2*(F*tc('FFF_Q')+C*tc('FFA_Q')+f*tc('FFf_Q')))
    ref=antenna_qq()[-1].subs({e:-b,n:2*f,p:6*Z,u:V})
    ref=s.expand(s.cancel(ref*b**4/(N-1/N))).xreplace({1/N:C-2*F,N:C})*2
    L0=s.symbols('logH')
    H=1+b*L0
    err=s.expand(val-ref)
    rr=ref.expand().coeff(F)
    hard=pol((2*K*(tree(1)-1)-rr)*H**2+2*b*q*K*(x-2)*H-3*b*b*K*q*q+2*tc('FFF_Q'))
    assert not any(err.coeff(b,j) or hard.coeff(b,j) for j in range(2))
    assert all(not s.expand(hard.subs(L0,0)-err.coeff(F)).coeff(b,j)for j in range(4))
    data={k:[str(s.factor(t.coeff(b,j)*(-1)**j))for j in range(4)]for k,t in [('qq_model_minus_inclusive',err),('FFF_model_minus_matched',hard)]}
    print(data)
    return data
if __name__=='__main__':(root/'results/v11inclusive.json').write_text(json.dumps(main(),indent=1)+'\n')
