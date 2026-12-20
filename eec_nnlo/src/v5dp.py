"""Explicit EERAD3 D and E pole and finite reconstruction. See derivations/v5dp.md."""
from pathlib import Path
import json
import sympy as s
from ibp_insertions import e,F,C,f,beta,K,N,n,p,u,rep,logz,R

ROOT=Path(__file__).resolve().parents[1]
w,y,z,hN,hE=s.symbols('w y z hN hE')
hN1,hE1=s.symbols('hN1 hE1')
qN=-2/e**2+(y+z-R(10,3))/e
qE=1/e**2+(R(3,2)-w)/e
qn=1/(3*e)
bc=R(11,6)
bf=-R(1,3)

def r(a):
    return 1-a*e+(a*e)**2/2-(a*e)**3/6
def A(a):
    return r(a)*(1/e**2+3/(2*e)+R(19,4)-7*p/12+e*(R(109,8)-7*p/8-25*u/3))
def Ah(a):
    return r(2*a)*(1/(3*e**3)+1/(2*e**2)+(R(19,12)-7*p/36)/e+R(109,24)-7*p/24-25*u/9)
def B(a):
    return r(2*a)*(-1/(12*e**3)-7/(18*e**2)+(-R(407,216)+11*p/72)/e-R(11753,1296)+77*p/108+67*u/18)
def D(a):
    return 2*r(a)*(1/e**2+5/(3*e)+R(17,3)-7*p/12+e*(R(209,12)-35*p/36-25*u/3))
def E(a):
    return 2*r(a)*(-1/(6*e)-R(1,2)+e*(-R(3,2)+7*p/72)+e**2*(-R(9,2)+7*p/24-25*u/18))
def Dh(a):
    return r(2*a)*(2/(3*e**3)+10/(9*e**2)+(R(139,36)-7*p/18)/e+R(443,36)-35*p/54-50*u/9)
def E1(a):
    return r(2*a)*(11/(18*e**2)+(R(74,27)-p/9)/e+R(3023,216)-181*p/216-130*u/9)
def Et(a):
    return r(2*a)*(1/(6*e**3)+35/(36*e**2)+(R(509,108)-p/4)/e+R(1670,81)-35*p/24-31*u/9)
def E4(a):
    return r(2*a)/2*(-5/(6*e**3)-17/(4*e**2)+(-R(2239,108)+5*p/4)/e-R(20521,216)+51*p/8+200*u/9)
def E4t(a):
    return r(2*a)*(-1/(6*e**3)-35/(36*e**2)+(-R(1045,216)+p/4)/e-R(28637,1296)+35*p/24+40*u/9)

def insertion():
    d=sum(E4(i)+(Dh(i)+E1(i))/2+(bf*D(i)+bc*E(i))*(r(i)-1)/(2*e) for i in (y,z))
    d+=-(D(y)-D(z))*(E(y)-E(z))/4+(E(y)+E(z))*(qN+hN+e*hN1)/2+(D(y)+D(z))*qn/2
    t=-B(w)-sum((E4t(i)+Et(i))/2 for i in (y,z))-A(w)*(E(y)+E(z))/2-Ah(w)
    t+=(E(y)+E(z))*(qE+hE+e*hE1)/2-A(w)*qn-bf/e*A(w)*(r(w)-1)
    return d,t

def project(x):
    a=s.expand(x.subs(rep)).coeff(n,1)
    return a.coeff(N,1),a.coeff(N,-1)

def vv():
    L=(2*F-C)*w+C*(y+z)
    q,l=logz(2,1,L)
    assert s.expand(q.subs(rep)-N*qN-qE/N-n*qn)==0
    H=N*hN+hE/N
    poles=project(q**2/2+l+q*(H+e*(N*hN1+hE1/N)))
    S=2*F+C
    b=beta/2
    J=L-3*F-b
    legs=[(w,2*F-C,3*(2*F-C)/2),(y,C,5*C/3-f/3),(z,C,5*C/3-f/3)]
    I0=sum(Bi*a-Ei*a*a/2 for a,Ei,Bi in legs)+7*p*S/12
    I1=sum(Ei*a**3/6-Bi*a**2/2 for a,Ei,Bi in legs)-7*p*J/12+u*S/3
    X0=b*I1+K*I0+p/4*(b*J/2-K*S/4)-7*u*b*S/12
    finite=project(X0-I0**2/2+I0*H)
    return tuple(a+b for a,b in zip(poles,finite))

def coeffs(x):
    a=s.expand(x)
    return [a.coeff(e,i) for i in range(-4,1)]
Y,Z=s.symbols('Y Z')
W=1-Y-Z
t=Y/Z+Z/Y+2*W/(Y*Z)
my,mz,mw,dy,dz,dw,da=s.symbols('my mz mw dy dz dw da')
swap={Y:Z,Z:Y,y:z,z:y,my:mz,mz:my,dy:dz,dz:dy}

def hard():
    # hN*t and hE*t, based on hep-ph/0505111 (5.11-5.15).
    Ryz=y*z+dy+dz-p/6
    Rwy=w*y+dw+dy-p/6
    l=(-4+7*p/6-Ryz-(y**2+z**2)/2)*t+1
    a=(W+Z)/(2*Y)-Y/(2*(W+Y))+y*(2-Y*Z/(2*(W+Z)**2)+2*(Y-Z)/(W+Z))
    r=(-4+7*p/12-Rwy-Rwy.xreplace(swap)-w**2/2)*t+2*W/(Y+Z)+2*w*(2*W/(Y+Z)+W**2/(Y+Z)**2)
    b=-(W+Z)/(2*Y)+W/(2*(W+Y))+y/2*(W*Y/(W+Z)**2+(4*W+Y)/(W+Z))+Rwy*(2*W+Y)/Z
    return {hN:(l+a+a.xreplace(swap))/t,hE:-(r+b+b.xreplace(swap))/t}

def eerad(channel):
    from amplitude_antenna import tables
    from math import prod
    # dy = Li2(1-Y), dz = Li2(1-Z), dw = Li2(Y+Z).
    # da = Li2(Y/(1-Z)) cancels before the exchange.
    h={():1,(0,):z,(0,0):z**2/2,(1,):mz,(1,0):p/6-dz,(0,1):dz+z*mz-p/6}
    g={():1,(0,):y,(0,0):y**2/2,(1,0):p/6-dy,(2,):w-mz,(3,):mw-z,
       (0,2):-da,(2,0):y*(w-mz)+da,(3,2):-dw+p/6-z*mz-dz-mz*(mw-z)}
    T=sum(s.sympify(c)*prod(v**i for v,i in zip((Y,Z,W,1-Y,1-Z,Y+Z),ex))*h[a]*g[b]*p**i*u**j
          for ex,(a,b),c,i,j in tables()[channel])
    assert not s.expand(T).has(da)
    return T+T.xreplace(swap)

def three():
    rows={}
    for label,a,b,sign in zip(('DR','ER'),insertion(),vv(),(1,-1)):
        d=coeffs(a+b)
        assert not any(d[:-1]) and not d[-1].has(hN1,hE1)
        # Read the two finite insertion functions in the actual reference program.
        num=s.together(4*t*d[-1].subs(hard())-eerad(label)).as_numer_denom()[0]
        assert s.expand(num)==0
        bare_antenna=sign*(E(y)+E(z))/2*(1/e**2+3/(2*e)+4-7*p/12)
        rows[label]=dict(insertion=coeffs(a),VV_without_20_11=coeffs(b),
            sum=d,eerad_numerator=0,without_A21=coeffs(bare_antenna)[:-1])
    return rows

def G(a):
    return r(a)*(-1/(3*e)-R(7,6))

L12,L13,L14,L23,L24,L34=s.symbols('L12 L13 L14 L23 L24 L34')
logs={3:L12,5:L13,9:L14,6:L23,10:L24,12:L34}
cross=(L13,L14,L23,L24)

def mapped():
    # Poles and finite pieces of each mapped J3 bracket separately.
    a,b,c,d=s.symbols('L134 L2_34 L13_2 L12i')
    A31,At31,E31=s.symbols('A31_over_A30 A31t_over_A30 E31_over_E30')
    g=s.symbols('inv_s34_D30')
    pref=1-7*p*e**2/12
    def qq(k):return -r(k)*pref*(1/e**2+3/(2*e))
    def qg(k):return -r(k)*pref*(1/e**2+5/(3*e))
    def fg(k):return r(k)*pref/(6*e)
    def ha(i,j,l):
        return fg(i)+fg(j)+(i+j-2*l)/6
    hd=fg(L13)+fg(L14)+2*fg(L34)-2*fg(a)+(L13+L14+2*L34-4*a)/6-g/3
    re=qq(L13)+qq(L14)-2*qg(a)+E31
    ret=qq(L34)-4
    tN=qg(a)+qg(b)+A31-4
    tt=qq(c)+At31-4
    vs=[
        tN+re+(D(a)+D(b))/2+A(L13)+A(L14)-D(a)-bc*a,
        ha(a,b,0)+hd+2*G(L34)-bf*a,
        tt+ret+A(c)+A(L34),
        ha(y,z,0)+ha(L13,L23,d)+sum(E(i) for i in cross)/2-bf*d,
    ]
    # EERAD3 VS1bcNFN, VS1bcNFoN, with exchanged 3 and 4 averaged for sd30.
    ref=[A31-4+E31+R(19,2)-bc*a,
         -g/3+2*((L34-a)/3-R(7,6))-2*bf*a,
         At31-4-4+R(19,2),
         -2+sum(i-d for i in cross)/6-2*bf*d]
    result={}
    for key,a0,b0 in zip(('D_E30','D_D30','E_E30','E_A30'),vs,ref):
        assert not any(coeffs(a0-b0))
        result[key]=coeffs(a0)[-3:]
    return result

def four(ch,Bff,Baf,trees,avg):
    # Bff,Baf are the bare FFf,FAf coefficients, including poles of the bubble.
    a,b,d,x=trees
    # D and E after dividing the physical coefficient by CF. The exchange
    # x is required at this precise routing, before averaging over 3<->4.
    U,V=(x,-x/2) if ch=='q' else (a,b)
    Ff=(Bff+4*U/(3*e))
    Af=(Baf+(4*V-11*d)/(3*e))
    D0=(Af+Ff/2)/2
    E0=-Ff/4
    # At fixed order of the fermion lines the E piece retains a charge-odd log.
    if ch=='q':
        if avg:
            # d is even under C, eliminate only the odd log in E.
            D0=(D0+D0.xreplace({L13:L14,L14:L13,L23:L24,L24:L23}))/2
            E0=(E0+E0.xreplace({L13:L14,L14:L13,L23:L24,L24:L23}))/2
            D0+=d*sum(A(i) for i in cross)/4
        else:
            D0+=d*(A(L14)+A(L23))/2
        E0-=d*(A(L12)+A(L34))/2
    else:
        D0+=2*G(L34)*(b+a/2)
        E0-=a*sum(E(i) for i in cross)/4
    return [coeffs(i)[-3:-1] for i in (D0,E0)]

def symbolic_four():
    d0,d1,x,a,b=s.symbols('d0 d1 x a b')
    # Tree colour correlations of the four-fermion Born projected on FFf,FAf.
    d=d0+d1*e
    Bff=-4*d/e**2+(-6*d0-4*x/3+d0*(2*(L12+L34)-4*(L13+L24)+4*(L14+L23)))/e
    Baf=(11*d0/3+2*x/3+d0*(-L12-L34+2*(L13+L24)-L14-L23))/e
    rows={'q_ordered':four('q',Bff,Baf,(0,0,d,x),False),
          'q_symmetric':four('q',Bff,Baf,(0,0,d,x),True),
          'gg':four('g',0,0,(a,b,0,0),False)}
    zeros=[[0,0],[0,0]]
    assert rows['q_symmetric']==rows['gg']==zeros
    assert rows['q_ordered']==[[0,0],[0,s.expand(d0*(L13+L24-L14-L23))]]
    return rows

def ibp_four():
    from v4q_ibp import F as Q, D as Ddim, Reduction,poles
    from v4q_poles import bq
    from v4q_finite import decode,saved
    import v4b_tree
    def rat(z):
        return R(int(z.p),int(z.q))
    def raw(row,col):
        # Some colour labels are absent from the gg system by construction.
        if col not in row['basis']:
            assert ch=='g' and col=='FFf' and col not in row['poles']
            return s.S.Zero
        pol=poles(decode(row['basis'][col]))
        assert {str(k):str(v) for k,v in pol.items()}==row['poles'][col]
        return sum(rat(v)*({'single':1/e,'double':1/e**2,**{k:L/e for k,L in logs.items()}}[k])
                   for k,v in pol.items())+s.S.Zero
    out={}
    for ch in 'qg':
        out[ch]=[]
        for row in saved(ch):
            S=tuple(map(Q,row['S']))
            if ch=='q':
                d,x,_=bq(Reduction(S))
                tr=(0,0,rat(d[0])+e*rat(d[1]),rat(x[0]))
            else:
                a,b,g,_,_=v4b_tree.at(S,Ddim)
                tr=(rat(a[0]),rat((b+g)[0]),0,0)
            Bff,Baf=raw(row,'FFf'),raw(row,'FAf')
            ordered=four(ch,Bff,Baf,tr,False)
            sym=four(ch,Bff,Baf,tr,True)
            assert sym==[[0,0],[0,0]]
            assert ordered==[[0,0],[0,s.expand(tr[2].subs(e,0)*(L13+L24-L14-L23)) if ch=='q' else 0]]
            out[ch].append(dict(S=row['S'],ordered=ordered,symmetric=sym))
        assert len(out[ch])>=3
    return out

def run():
    from amplitude_antenna import DIGEST
    return dict(ordering3=[-4,-3,-2,-1,0],ordering4=[-2,-1],ordering_mapped=[-2,-1,0],
                channels4=['D','E'],vvirt_sha256=DIGEST,three=three(),mapped=mapped(),
                four=symbolic_four(),ibp=ibp_four())

if __name__=='__main__':
    data=run()
    (ROOT/'results/v5dp.json').write_text(json.dumps(data,indent=2,default=str)+'\n')
    print('D and E verified, 3-body poles and finite terms, mapped J3 and 4-body poles.')
