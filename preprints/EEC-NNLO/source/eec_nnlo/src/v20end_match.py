"""Pole targets and remaining finite bare integrals for the quark EEC jet."""
from __future__ import annotations
import json
from pathlib import Path
from functools import lru_cache
import sympy as s
from endpoints import _read, CF, CA, F

ROOT=Path(__file__).resolve().parents[1]
e,L,N=s.symbols('e L N')
u=s.Matrix([[1,1]])
I=s.eye(2)
j=s.Matrix([[1],[0]])
Q=s.Rational
D={k:_read(v) for k,v in json.loads((ROOT/'data/endpoints_dmz.json').read_text(encoding='utf-8')).items()}
D.update({k:_read(v) for k,v in json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf-8'))['additional_moments'].items()})
b0,b1=D['b_0'],D['b_1']

def ec(A,k):
    return A.applyfunc(lambda x:s.expand(x).coeff(e,k))

def cut(A,lo,hi):
    return A.applyfunc(lambda x:sum(c*e**n for n,c in
                      ((i,s.expand(x).coeff(e,i)) for i in range(lo,hi+1))))

def exact_zero(A):
    assert all(s.expand(x)==0 for x in A), A

def gamma(p,d=0,cols='qg'):
    return s.Matrix([[D['d'*d+'gT'+a+b+str(p)] for b in cols] for a in 'qg'])

@lru_cache(None)
def lo_gamma(d):
    H=s.polygamma(0,N+1)+s.EulerGamma
    mat=s.Matrix([[2*CF*(2*H-Q(3,2)-1/(N*(N+1))),
                   -4*F*(1/N-2/(N+1)+2/(N+2))],
                  [-2*CF*(2/(N-1)-2/N+1/(N+1)),
                   4*CA*(H-1/(N-1)+1/N-1/(N+1)+1/(N+2))-b0]])
    got=mat.diff(N,d).subs(N,3).applyfunc(s.expand)
    if d<=2:exact_zero(got-gamma(0,d))
    return got

@lru_cache(None)
def beta(m,n):
    """MS-bar phase times B(m-2e,n-2e), through the required weight."""
    m,n=int(m),int(n)
    from math import factorial
    def series_pow(x,a):
        return [s.binomial(a,l)*x**l for l in range(4)]
    def mul(a,b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(4)]
    # exp[gamma e] Gamma(1-2e)^2 / [Gamma(1-e) Gamma(1-4e)]
    d=[s.S.One,0,-9*s.zeta(2)/2,-49*s.zeta(3)/3]
    for p in (m,n):
        for k in range(1,p):d=mul(d,series_pow(Q(-2,k),1))
    for k in range(1,m+n):d=mul(d,series_pow(Q(-4,k),-1))
    return sum(a*e**i for i,a in enumerate(d))*Q(factorial(m-1)*factorial(n-1),factorial(m+n-1))

def K1():
    q=4*CF*(beta(2,1)+beta(4,1)-e*beta(2,3))
    g=4*CA*(beta(1,1)-2*beta(2,2)+beta(3,3))
    g+=4*F*(beta(2,2)-2*beta(3,3)*(1+e+e**2+e**3))
    return cut(s.Matrix([[q,g]]),0,3)

def pairs():
    src=json.loads((ROOT/'results/v20end_pair.json').read_text(encoding='utf-8'))['coefficients']
    return {key:sum(_read(t)*e**int(k) for k,t in vals.items()) for key,vals in src.items()}

def c0(p):
    return s.Matrix([[D['J_'+a+'_'+str(p)] for a in 'qg']])

def basis_jet():
    """Independent four-dimensional RGE solution. Constants only through h^2."""
    jets=[u]
    for order in range(1,4):
        cols='qg' if order<=2 else 'q'
        d=s.zeros(1,len(cols))
        for k in range(order):
            p=order-1-k
            for a in range(k+1):
                d+=2**a/s.factorial(a)*jets[k].diff(L,a)*gamma(p,a,cols)
            if k:d-=k*D['b_'+str(p)]*jets[k][:,:len(cols)]
        jets.append(d.applyfunc(lambda t:s.Poly(t,L).integrate().as_expr())+
                    (c0(order) if order<=2 else s.zeros(1,1)))
    return jets

def xshift(k,cols=2):
    mat=sum((lo_gamma(a)*(-2*k*e)**a/s.factorial(a) for a in range(4)),s.zeros(2))
    return mat[:,:cols]

def exp_shift(A,n,poles):
    return cut(A*sum((-n*L*e)**k/s.factorial(k) for k in range(poles+1)),-poles,0)

def solve():
    g,h,i=gamma(0),gamma(1),gamma(2,0,'q')
    z1=g/e
    z2=(h+z1*(g-b0*I))/(2*e)
    z3=(i+z1*(h-b1*I)*j+z2*(g-2*b0*I)*j)/(3*e)
    a=pairs()
    k1=K1()
    assert s.expand(k1[0]-a['tree'])==0
    jets=basis_jet()
    one=-k1/e
    exact_zero(exp_shift(one,1,1)+u*z1-jets[1])
    # At order two, Z1(N-2e) is enough.
    w12=(xshift(1)-b0*I)/e
    y12=cut(one*w12,-2,0)
    k2=cut(2*e*(y12+u*z2-c0(2)),-1,1)
    two=-k2/(2*e)
    exact_zero(exp_shift(two,2,2)+exp_shift(y12,1,2)+u*z2-jets[2])
    pair2=s.Matrix([[a['one_tree'],a['gluon_gg']+a['gluon_qq']]])
    other2=cut(k2-pair2,-2,1)
    # No g -> three partons tree with F^2. This tests the full CDR scheme.
    assert other2[1].expand().coeff(F,2)==0,other2[1].expand().coeff(F,2)
    # Quark column only. At third order we need gamma0 through d^3, gamma1 through d^2.
    g1=xshift(1)
    h1=sum((gamma(1,a,'q')*(-2*e)**a/s.factorial(a) for a in range(3)),s.zeros(2,1))
    w13=cut(h1/(2*e)+g1*(g1-3*b0*I)*j/(2*e**2)+(b0**2/e**2-b1/(2*e))*j,-2,1)
    w23=cut((xshift(2)-2*b0*I)*j/e,-1,2)
    y13=cut(one*w13,-3,0)
    # The e^2 term of the three-particle piece of K2 is held out of y23.
    y23=cut((two-e*ec(pair2,2)/2)*w23,-3,0)
    y3=cut(u*z3+y13+y23,-3,0)
    k3req=cut(3*e*y3,-2,0)
    pair3=s.Matrix([[a['nnlo_pair']]])
    other3=cut(k3req-pair3,-4,0)
    # Remove only the required poles, the finite part is not an input to the RGE check.
    exact_zero(exp_shift(-k3req/(3*e),3,3)+exp_shift(y13,1,3)+exp_shift(y23,2,3)
               +u*z3-ec(y3,0)-jets[3])
    jbase=s.expand(ec(y3,0)[0]-ec(pair3,1)[0]/3)
    jff=_read(json.loads((ROOT/'results/moments_hard.json').read_text(encoding='utf-8'))['Jq3_ff'])
    uff=s.expand(3*(jbase.coeff(CF).coeff(F,2)-jff))
    return {'K1':k1,'K2_total_required':k2,'K2_three_required':other2,
            'K3_total_required':k3req,'K3_three_four_required':other3,
            'J3_from_K1':ec(y13,0),'J3_from_K2_known':ec(y23,0),
            'J3_from_K3_pair':-ec(pair3,1)/3,
            'J3_known_local':s.Matrix([[jbase]]),'Uff_inferred':s.Matrix([[uff]]),
            'epsilon2_K2_three_row_weights_in_U':(3*(g-2*b0*I)*j/2).T}

def serialized(ans):
    out={'scheme':'h=alpha_s/(4*pi), color factors CF CA F=TF nf. K_n bare z dJ/dz after stripping h0^n exp(-n e L).',
         'status':'Required Laurent coefficients for the missing cuts, not direct evaluations of those cuts.',
         'definition':'Jq3(0)=J3_known_local-U/3, U=[e^1]K3_q,3+4 + (3/2) [e^2]K2_3 (gamma0-2 beta0)[:,q]. Uff inferred from earlier full angular result.',
         'checks':['LO gamma derivatives 0..2','K1 quark direct beta','J1(L), J2(L), J3(L)-J3(0) RGE','vanishing g->3 tree F^2 through e^1']}
    for key,R in ans.items():
        out[key]={i:{str(p):str(s.expand(t).coeff(e,p)) for p in range(-4,4)
                     if s.expand(t).coeff(e,p)} for i,t in zip('qg',R)}
    return out

if __name__=='__main__':
    vals=solve()
    path=ROOT/'results/v20end_match.json'
    path.write_text(json.dumps(serialized(vals),indent=2)+'\n',encoding='utf-8')
    print('remaining projections in U:',vals['epsilon2_K2_three_row_weights_in_U'])
    print('Uff:',vals['Uff_inferred'])
