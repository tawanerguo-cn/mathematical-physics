"""Additional control cases for the Mellin lattice and transport theorem."""
from v20rconv_resum import *
from v20rconv import Germ,Poly
from v20horn import Block
from v20kernel import results
import json

def confluent():
    # x=u^2 v. The inactive coordinate has a genuine simple endpoint pole;
    # an explicit b factor cancels that pole only in the finished integral.
    q=Q(1,3)
    B=Block('UV',0,Q(1,2),(2,1,-1),(2,1,1),(1,),(0,),
            [{(0,0,0):Q(1),(1,0,0):q}],
            [{(0,0,0):Q(1),(0,0,1):Q(1)}],Poly([0,1])).check()
    G=Germ(B,(2,1,0))
    assert G.L==2 and G.radius==1
    r=Q(1,16);N=48
    t=q*Q(1,4)
    A=(arb(1+t).log()-arb(1+q).log()-arb(r).log()/2)*arb(r)/2
    partial=(-arb(1+q).log()-arb(r).log()/2)*arb(r)/2
    for j in range(1,N-1):
        term=arb(Q((-1)**(j+1),j)*t**j*r/2)
        partial+=term
        assert abs(term)<G.cell(j+2,r)
    raw=G.local_tail(N,r)
    diff=abs(A-partial)
    assert 0<diff and diff<raw
    # Alternating terms with B(1+j/2,3) and G(0)=1/2.
    def beta(j):
        a=1+Q(j,2)
        return 2/(a*(a+1)*(a+2))
    next_term=t**(N-1)*beta(N-1)*r/(2*(N-1))*((1+r)/r)**3
    rad=G.tail(N,r)
    complex_rad=G.angle_ring(N,r,Q(1,4))
    assert arb(next_term)<rad and arb(next_term)<complex_rad
    return dict(N=N,L=G.L,r=str(r),actual_local_error=diff.str(18),
                local_bound=raw.str(18),beta_tail_alternating_bound=arb(next_term).str(18),
                beta_right_line=rad.str(18),beta_ring=complex_rad.str(18))

def zbranch():
    # f(z)=sqrt(z)*log(z)^2/(1+z).
    n=256;m=912
    c=Q(1,8);d=Q(1,5)
    z=Q(3,4);u=chart(z/(1-z),c)
    level=[(-1)**(i//2) if i%2==0 else 0 for i in range(m+1)]
    V=reexpand([[],[],level],1,2,c,n,'z')
    E=power_tail([0,0,1],1,1,1,2,m,c,d,'z')
    t=arb(7)/8
    z0=arb(c/(1+c))
    B=z0.sqrt()*((1+t)/(1-t))**2/(1+z0)*(-z0.log()-4*(1-t).log())**2
    F=B*(u/t)**(n+1)/(1-u/t)
    value,g=propagate(V,u,d,E,F)
    ref=arb(z).sqrt()*arb(z).log()**2/(1+arb(z))
    assert value.overlaps(ref)
    assert value.rad()<arb('1e-20'),value
    return dict(N=n,M=m,z=str(z),r0=str(c),d=str(d),reference=ref.str(42),
                value=value.str(32),outer=F.str(14),local_transported=g.str(14))

def run():
    ctx.prec=1800
    out=dict(confluent=confluent(),log_squared_half_grid=zbranch())
    print(out,flush=True)
    (results/'v20rconv_control.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

