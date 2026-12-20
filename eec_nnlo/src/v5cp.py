"""Integrated insertion and local four-leg tests for A, B, C, and F."""
from pathlib import Path
import json
import sympy as s
from ibp_insertions import e,F,C,f,beta,K,N,n,p,u,rep,logz,R
import v5dp as d
from v5dp import y,z,w,hN,hE,hN1,hE1,qN,qE,bc,coeffs
ROOT=Path(__file__).resolve().parents[1]
hN2,hE2=s.symbols('hN2 hE2')
VN=qN+hN+e*hN1+e**2*hN2
VE=qE+hE+e*hE1+e**2*hE2

def r(a):return d.r(a)+(a*e)**4/24
def A(a):
    return d.A(a)+e**2*(R(639,16)-133*p/48-25*u/2-71*p**2/1440+a**4/24)
def D(a):
    return d.D(a)+2*e**2*(R(421,8)-119*p/36-125*u/9-71*p**2/1440+a**4/24)
def A31(a):
    return r(2*a)*(-1/(4*e**4)-31/(12*e**3)+(-R(53,8)+11*p/24)/e**2
             +(-R(647,24)+22*p/9+23*u/3)/e-R(5231,48)+17*p/2+689*u/18-41*p**2/480)
def At31(a):
    return r(2*a)*((-R(5,8)+p/6)/e**2+(-R(19,4)+p/4+7*u)/e
             -R(105,4)+27*p/16+27*u/2+7*p**2/90)
def D31(a):
    return r(2*a)*(-1/(2*e**4)-16/(3*e**3)+(-R(619,36)+5*p/4)/e**2
             +(-R(8941,108)+23*p/4+88*u/3)/e-R(20353,54)+5473*p/216+105*u-11*p**2/720)
def A40(a):
    # use hep-ph/0403057v2 (4.53) for the pi^2/e^2 term
    return r(2*a)*(3/(4*e**4)+65/(24*e**3)+(R(217,18)-13*p/12)/e**2
             +(R(43223,864)-589*p/144-71*u/4)/e+R(1076717,5184)-7955*p/432-1327*u/18+373*p**2/1440)
def At40(a):
    return 2*r(2*a)*(1/(2*e**4)+3/(2*e**3)+(R(13,2)-3*p/4)/e**2
             +(R(845,32)-9*p/4-40*u/3)/e+R(6921,64)-473*p/48-40*u+17*p**2/144)
def C40(a):
    return r(2*a)/2*((-R(13,16)+p/8-u/2)/e-R(339,32)+17*p/24+21*u/4-2*p**2/45)
def D40(a):
    return r(2*a)*(5/(2*e**4)+37/(4*e**3)+(R(398,9)-11*p/3)/e**2
             +(R(28319,144)-55*p/4-188*u/3)/e+R(2201527,2592)-529*p/8+511*p**2/720-722*u/3)

def insertion():
    a=sum((D40(i)+D31(i)+bc*D(i)*(r(i)-1)/e+D(i)*VN)/2 for i in (y,z))
    a+=-(D(y)-D(z))**2/8-(At40(w)-A(w)**2)/2-At31(w)
    b=-A40(w)-At40(w)/2-2*C40(w)-A(w)*(D(y)+D(z))/2+A(w)**2-A31(w)-At31(w)
    b+=(D(y)+D(z))*VE/2-A(w)*VN-bc*A(w)*(r(w)-1)/e
    c=At40(w)/2+2*C40(w)+At31(w)-A(w)*VE
    ff=sum((r(2*i)*(1/(3*e)+R(172,81)-11*p/108)+d.E(i)*d.qn
                     +d.bf*d.E(i)*(r(i)-1)/e)/2 for i in (y,z))
    return a,b,c,ff

def vv():
    L=(2*F-C)*w+C*(y+z)
    q,l=logz(2,1,L)
    H=N*hN+hE/N
    S=2*F+C
    b=beta/2
    J=L-3*F-b
    legs=[(w,2*F-C,3*(2*F-C)/2),(y,C,5*C/3-f/3),(z,C,5*C/3-f/3)]
    I0=sum(Bi*a-Ei*a*a/2 for a,Ei,Bi in legs)+7*p*S/12
    I1=sum(Ei*a**3/6-Bi*a**2/2 for a,Ei,Bi in legs)-7*p*J/12+u*S/3
    X0=b*I1+K*I0+p/4*(b*J/2-K*S/4)-7*u*b*S/12
    vv=q**2/2+l+q*(N*(VN-qN)+(VE-qE)/N)+X0-I0**2/2+I0*H
    full=s.expand(vv.subs(rep))
    out=full.subs(n,0)
    return [out.coeff(N,j) for j in (2,0,-2)]+[full.coeff(n,2)]

def three():
    from amplitude_antenna import DIGEST
    rows={}
    # Separate checks for the two distinct changes in the input formulae.
    for tag,a,b in zip('ABCF',insertion(),vv()):
        k=coeffs(a+b)
        assert not any(k[:-1]) and not k[-1].has(hN1,hE1,hN2,hE2)
        num=s.together(4*d.t*k[-1].subs(d.hard())-d.eerad(tag+'R')).as_numer_denom()[0]
        assert not s.expand(num)
        rows[tag]=dict(insertion=coeffs(a),VV_without_20_11=coeffs(b),sum=k,eerad_numerator=0)
    rows['vvirt_sha256']=DIGEST
    rows['scale13_minus_scale12_B']=coeffs((A(w)-A(y))*VN)
    rows['scale13_minus_scale12_C']=coeffs((A(w)-A(y))*VE)
    rows['literal_eq531_B']=coeffs((137-13)*p*r(2*w)/(12*e**2))
    return rows

from v5dp import L12,L13,L14,L23,L24,L34,cross,logs

def F3(a):
    return 3*r(a)*(1/e**2+11/(6*e)+R(73,12)-7*p/12)

def four(ch,bare,tree):
    h,t,k,x=tree
    if ch=='q':
        U,V=x,-x/2
        ctr=(0,-x*(A(L13)+A(L24))/2,x*(A(L12)+A(L14)+A(L23)+A(L34)-A(L13)-A(L24))/2)
    else:
        U,V=h+2*t+k,-t
        ctr=(h*(D(L13)/2+F3(L34)/3+D(L24)/2)/2+k*(D(L14)/2+F3(L34)/3+D(L23)/2)/2,
                -U*sum(D(v) for v in cross)/4-V*A(L12),
                U*A(L12)/2)
    a,b,c=bare
    b-=11*U/(3*e)
    c-=11*V/(3*e)
    ren=(a/4+b/2+c,-(a+b)/2,a/4)
    return [coeffs(b+i)[-3:-1] for b,i in zip(ren,ctr)]

def symbolic_four():
    h,k,t,x=s.symbols('h k t x')
    a,b=L13+L24,L14+L23
    c=L12+L34
    U,V=h+2*t+k,-t
    fermion=[x*(-4/e**2+(-6+2*(c+b-a))/e),
             x*(2/e**2+(R(20,3)-2*(c+b)+3*a)/e),
             x*(-R(11,6)+(c+b)/2-a)/e]
    gluon=[U*(-2/e**2+(-3+2*L12)/e),
           -2*(U+V)/e**2+(-3*V-2*(U-V)*L12+U*(a+b))/e,
           -2*V/e**2+((U/2-V)*L12+(V+U/2)*L34-(2*t+k)*a/2-(2*t+h)*b/2)/e]
    out=dict(q=four('q',fermion,(0,0,0,x)),g=four('g',gluon,(h,t,k,0)))
    assert out['q']==out['g']==[[0,0]]*3
    return out

def ibp_four():
    from v4q_ibp import F as Q,Reduction,poles
    from v4q_poles import bq,bg
    from v4q_finite import decode,saved
    def rat(v):return R(int(v.p),int(v.q))
    def tree(v):return rat(v[0])+e*rat(v[1])
    def read(row,col):
        obj=poles(decode(row['basis'][col]))
        assert {str(k):str(v) for k,v in obj.items()}==row['poles'][col]
        return sum(rat(v)*({'single':1/e,'double':1/e**2,**{i:a/e for i,a in logs.items()}}[k])
                   for k,v in obj.items())+s.S.Zero
    out={}
    for ch in 'qg':
        out[ch]=[]
        for row in saved(ch):
            r=Reduction(tuple(map(Q,row['S'])))
            vals=(0,0,0,tree(bq(r)[1])) if ch=='q' else (*map(tree,bg(r)),0)
            P=[read(row,c) for c in ('FFF','FFA','FAA')]
            lhs=four(ch,P,vals)
            assert lhs==[[0,0]]*3
            entry=dict(S=row['S'],residual=lhs)
            if ch=='q':
                m=bq(r)[0]
                entry['F_residual']=coeffs((read(row,'Fff')+4*tree(m)/(3*e))/4)[-3:-1]
                assert entry['F_residual']==[0,0]
            out[ch].append(entry)
        assert len(out[ch])>=3
    return out

def soft(kind):
    # Codes 1,2,3,4,5,6 in softfinite. I,K are original hard axes,
    # i,k the mapped axes and j the spectator. The original scale L_IK
    # is distinct from L_ik. All energy-denominator logs cancel.
    pi,pk,pj=s.symbols('Pi Pk Pj')
    if kind=='d':
        # old axes 1,4, spectator 2; new axes q,g
        scale=L14
        pairs=(scale,L12,L24,y,z,w)
    else:
        # old axes 1,2, spectator 4; new axes q,qbar
        scale=L12
        pairs=(scale,L14,L24,w,z,y)
    norms=(2*scale,scale+pj,scale+pj,pi+pk,pk+pj,pi+pj)
    logx=[s.expand(a+scale-b) for a,b in zip(pairs,norms)]
    signs=(1,-1,-1,-1,1,1)
    J=sum(k*l for k,l in zip(signs,logx))
    assert not J.has(pi,pj,pk)
    assert not sum(signs) and not logx[0]
    SF=s.Symbol('SF_'+kind)
    # SF includes the finite -scale*J term and dilogarithms.
    return J/e+SF,SF

def mapped():
    # Keep all signs in the subtraction before the common permutation weight.
    fac=1-7*p*e**2/12
    def pole(a,b):return r(a)*fac*(1/e**2+b/e)
    def Q(a):return pole(a,R(3,2))
    def P(a):return pole(a,R(5,3))
    def G(a):return pole(a,bc)
    L,M,U,V,T=s.symbols('A31_m At31_m A31_l At31_l d31_l')
    lead=-P(y)-P(z)+L-4
    sub=-Q(w)+M-4
    local=-P(L13)-P(L23)+Q(w)+U
    localt=-Q(L12)+Q(w)+V
    locald=-P(L13)-P(L14)-G(L34)+2*P(y)+T
    qcorr=(A(w)-D(y)/2-D(z)/2-A(L12)+D(L14)/2+D(L24)/2)
    dcorr=D(z)/2-D(y)/2+A(w)-D(L24)/2+D(L14)/2-A(L12)
    SD,SF_d=soft('d')
    SA,SF_a=soft('a')
    vals={
      'A_d':lead+locald+(D(y)+D(z))/2+D(L13)/2+F3(L34)/3+D(L14)/2-D(y)
                    -bc*y-dcorr/2-SD/2,
      'A_a':-localt-A(L12)+A(w)-qcorr/2+SA/2,
      'B_d':-sub-A(w),
      'B_a':-localt-lead-local-A(L12)+A(w)-(D(y)+D(z))/2
                    -D(L13)/2-D(L23)/2+A(w)+bc*w-qcorr+SA,
      'C_a':sub+localt+A(L12),
      'F_E':-r(y)*d.qn-R(10,9)+2*(L34-y)/3-d.bf*y+d.qn,
    }
    def k(a):return a**2/2-5*a/3
    def j(a):return a**2/2-3*a/2
    da=k(z)-k(L24)-k(y)+k(L14)+j(w)-j(L12)
    qa=k(L14)-k(y)+k(L24)-k(z)-j(L12)+j(w)
    refs={
      'A_d':L-4+R(34,3)+R(73,12)-bc*y+T-(da+SF_d)/2,
      'A_a':-V+(SF_a-qa)/2,
      'B_d':-M+4-R(19,4),
      'B_a':-V-U-R(68,3)-qa+R(19,4)+bc*w-L+4+SF_a,
      'C_a':V+M-4+R(19,4),
      'F_E':-R(10,9)+2*L34/3,
    }
    out={}
    for key,v in vals.items():
        assert not any(coeffs(v-refs[key]))
        out[key]=coeffs(v)[-3:]
    out['without_large_angle_soft_single']={
        'A_d':coeffs(vals['A_d']+SD/2)[-2],
        'A_a':coeffs(vals['A_a']-SA/2)[-2],
        'B_a':coeffs(vals['B_a']-SA)[-2]}
    return out

def soft_check():
    # Numerically integrate the angular Feynman parameter at negative e.
    import mpmath as mp
    out=[]
    with mp.workdps(47):
        for k in (2,3,4):
            eps=-mp.mpf(1)/k
            X=mp.mpf(k-1)/(k+1)
            def integrand(t):
                w=2*t**k-t**(2*k)
                # Euler transformation removes the near-zero singularity.
                return k*(2-t**k)**(-1-eps)*X**(-1-eps)*mp.hyp2f1(
                    mp.mpf('.5')-eps,-eps,mp.mpf('1.5')-eps,1-w*X)
            exact=X**(-eps)*mp.hyp2f1(-eps,-eps,1-eps,1-X)
            calc=4*X*mp.quad(integrand,[0,mp.mpf('.5'),1])/(-2*(1-2*eps)/eps)
            assert abs(calc-exact)<mp.mpf('1e-36')
            out.append(dict(eps='-1/'+str(k),x=f'{k-1}/{k+1}',angular_ratio=mp.nstr(calc,36),
                            absolute_error=float(abs(calc-exact))))
    return out

def run():
    return dict(ordering3=[-4,-3,-2,-1,0],ordering4=[-2,-1],ordering_mapped=[-2,-1,0],
              channels4=['A','B','C'],three=three(),mapped=mapped(),four=symbolic_four(),
              ibp=ibp_four(),angular=soft_check())

if __name__=='__main__':
    (ROOT/'results/v5cp.json').write_text(json.dumps(run(),default=str,indent=2)+'\n')
    print('A, B, C, F passed, including large-angle soft terms.')
