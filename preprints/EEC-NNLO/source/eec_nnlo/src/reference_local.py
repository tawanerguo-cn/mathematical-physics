"""Test 4->3 spin-averaged subtraction in EERAD3 flavour layers 3/6.
Use high precision to isolate the power of u=s34 and test mapped momenta.
"""
from mpmath import mp
import csv
from pathlib import Path

def sij(p,q):
    return 2*(p[0]*q[0]-sum(p[i]*q[i] for i in (1,2,3)))

def point(u,phi,Y,Z,costh):
    # First q -> p1+p2+K, K^2=u. K defines +z in the q frame.
    # Y=(p1+K)^2, Z=(p2+K)^2, costh is in the K rest frame.
    E1,E2,E=(1-Z)/2,(1-Y)/2,(Y+Z)/2
    k=mp.sqrt(E*E-u)
    K=mp.matrix([E,0,0,k])
    pz=(E1*E-(Y-u)/2)/k
    p1=mp.matrix([E1,mp.sqrt(E1**2-pz**2),0,pz])
    p2=mp.matrix([1,0,0,0])-K-p1
    pt=mp.sqrt(u*(1-costh**2))
    p3=mp.matrix([E+k*costh,pt*mp.cos(phi),pt*mp.sin(phi),k+E*costh])/2
    return [p1,p2,p3,K-p3]

def mapped(a,j,b):
    A,B,D=sij(a,j),sij(j,b),sij(a,b)
    s=A+B+D
    r=B/(A+B)
    rho=mp.sqrt(1+4*r*(1-r)*A*B/(s*D))
    x=(1+rho+B*(1+rho-2*r)/(A+D))/2
    z=(1-rho+A*(1-rho-2*r)/(B+D))/2
    a2=x*a+r*j+z*b
    return a2,a+j+b-a2

def antenna(p):
    q,r,a,b=p
    h,c,d,e,f,u=sij(q,r),sij(q,a),sij(q,b),sij(r,a),sij(r,b),sij(a,b)
    return compact(h,c,d,e,f,u)

def compact(h,c,d,e,f,u):
    y,z=c+d+u,e+f+u
    g=d*e-c*f
    n12=h*u*(2*h+y+z)-2*h*(c*f+d*e)+(c-d-e+f)*g
    n1=2*h*c*d+h*u*(c+d)+(c-d)*g+u*(c*e+d*f)
    n2=2*h*e*f+h*u*(e+f)-(e-f)*g+u*(c*e+d*f)
    return (n12/(y*z)+n1/y**2+n2/z**2)/u**2

def test_weight(p):
    # Integrated 2 z(1-z) EEC test function.
    result=mp.zero
    for i,a in enumerate(p):
        for b in p[:i]:
            ee=4*a[0]*b[0]
            z=sij(a,b)/ee
            result+=ee*z*(1-z)
    return result

def subkernel(p):
    q,r,a,b=p
    u=sij(a,b)
    Q,g=mapped(q,a,b)
    h,R=mapped(a,b,r)
    k1=[Q,r,g]
    k2=[q,R,h]
    def E30(i):
        c,d=sij(i,a),sij(i,b)
        return ((c*c+d*d)/u+c+d)/(u+c+d)**2
    def TJ(k):
        s,t=sij(k[0],k[2]),sij(k[1],k[2])
        return ((1-s)**2+(1-t)**2)/(s*t)*test_weight(k)
    for k in [p,k1,k2]:
        assert all(abs(sij(m,m))<mp.mpf('1e-45') for m in k)
        assert mp.norm(sum(k,mp.matrix(4,1))-mp.matrix([1,0,0,0]))<mp.mpf('1e-45')
    b40=antenna(p)
    assert abs(antenna([q,r,b,a])/b40-1)<mp.mpf('1e-38')
    assert abs(antenna([r,q,a,b])/b40-1)<mp.mpf('1e-38')
    return b40*test_weight(p)-(E30(q)*TJ(k1)+E30(r)*TJ(k2))/2

def check():
    rows=[]
    with mp.workdps(75):
        phi=mp.mpf('0.31')
        for case,par in enumerate([('.31','.41','.27'),('.26','.22','-.43'),('.11','.76','.66')],1):
            Y,Z,costh=map(mp.mpf,par)
            prev=None
            for m in range(3,16,2):
                u=mp.mpf(10)**-m
                raw,rot=[subkernel(point(u,ph,Y,Z,costh)) for ph in (phi,phi+mp.pi/2)]
                avg=(raw+rot)/2
                nnlo=avg*(-mp.mpf(20)/9+4*mp.log(u)/3)
                if prev is not None:
                    power=mp.log10(abs(prev/avg))/2
                else: power=mp.nan
                prev=avg
                rows.append((case,u,Y,Z,costh,u*raw,u*rot,u*avg,power,u*nnlo))
    return rows

if __name__=='__main__':
    rows=check()
    out=Path(__file__).resolve().parents[1]/'results'/'reference_local.csv'
    with out.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['case','u','Y','Z','cos_theta','u_raw','u_rotated','u_avg','power_residual','u_avg_nnlo'])
        for row in rows:
            w.writerow([mp.nstr(v,14) for v in row])
    print('Last |u*NNLO|:',[float(abs(r[-1])) for r in rows[6::7]])
