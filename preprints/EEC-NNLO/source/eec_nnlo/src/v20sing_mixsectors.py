"""Verify the ordered mixed-orbit transformation and all angle denominators."""
def check():
    from sympy import symbols,cancel,diff,Matrix
    A,B,r,l,c=symbols('A B r l c',positive=True)
    d=B-A;T=l+r*A
    y=(r-B)/r;u=A*(r*r+l)/(r*T)
    v=l*d/(r*T);e=A*(r-B)/T
    assert cancel(1-y-u+e-v)==0
    L=(1-A)**2+d*T/r+2*A*(1+c)
    x=d*(1+l)/(r*L)
    z=l/(1+l)
    a=x*y*z;b=x-v-a;h=y-e-a;m=1-x-y+a
    assert cancel(b*L-A*d*((r-l)**2+2*r*l*(1-c))/(r*r*T))==0
    assert cancel(h*L-l*y*((1-A)**2+2*A*(1+c))/T)==0
    assert cancel(m*L-A*((1-B)**2+2*B*(1+c))/r)==0
    assert cancel((1-x)*L-A*(B-1)**2/B-d*(r-B)/(B*r)-2*A*(1+c))==0
    det=Matrix([v,e,y]).jacobian([A,B,r]).det()
    assert cancel(det+2*A*l*l*(r-B)/(r**3*T**3))==0
    return dict(ordered='0<A<B<r',invariant_relations=5,jacobian='2 A lambda^2 (r-B)/(r^3 T^3)')
if __name__=='__main__':print(check())
