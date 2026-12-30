"""Verify the actual projective coordinates and Jacobians against energy-space densities."""
from v4r_series import *
from math import sin
def evaluate(poly,y):return float(poly(*y))
def compare(tag,ir,ia,ic,ip,h,z,y):
    tab=sector(tag,ir,ia,ic,ip,h,z)
    src=read('v4r_sector.json')['pairs'][tag]
    row,num,den=src['rows'][ir]
    e,f=src['axes'][ia]
    a,b,c,m,t,g,k,j,l,o=row
    u,v,r,s=src['parents']
    vals=[evaluate(v0,y) for v0 in tab['values']]
    hv=float(h);zv=float(z)
    lhs=float(tab['rational'])*(1-zv)**(2*hv)*evaluate(tab['numerator'],y)
    lhs*=prod(evaluate(w,y)**float(v0) for w,v0 in tab['units'])
    lhs*=prod(float(y0)**(float(i)-1) for y0,i in zip(y,tab['indices']))
    X,P,Q,T,S,L,N,H,J=vals
    w=(X+P)/(X+P+Q)
    x=X/(X+P+Q)
    Y=(1-w)/(1-zv*w)
    T0=T/(T+S)
    lam=L/(L+N)
    rho=H/(H+J)
    R=zv*x*Y
    A=x-R;B=Y-R;M=1-x-Y+R
    U=1-Y;V=1-x
    G=1-2*R*M/(A*B)
    c1=lam*A*T0/2
    c2=(1-lam)*B*T0/2
    h0=c1+c2+((e<0)*lam*U+(f<0)*(1-lam)*V)*(1-T0)
    h2=h0**2-rho*(c1**2+c2**2+2*c1*c2*e*f*G)
    trace=float(rational(num,1-h)/rational(den,1-h))*A**a*B**b*R**c*M**m*T0**t*(1-T0)**g*G**o*(e*c1)**l*(f*c2)**(j-l)
    trace/=h2**(1+j/2)*U**u*V**v*(U-M*T0)**r*(V-M*T0)**s
    density=(x*Y)**(2*hv)*M**(2*hv-1)*T0**(2*hv-1)*(1-T0)**(hv-1)*rho**((1+j)/2)*(1-rho)**(hv-2+k+j/2)
    jac=(1-zv)/(1-zv*w)**2/(X+P+Q)**3/((T+S)*(L+N)*(H+J))**2
    jac*=prod(vals)/prod(map(float,y))
    rhs=trace*density*jac
    return abs(lhs/rhs-1) if rhs else abs(lhs)
def run():
    y=list(map(lambda i:F(i,23),[15,12,21,18,17]))
    maxdiff=0
    rows=0
    fan=read('v4r_fan.json')
    for tag,src in read('v4r_sector.json')['pairs'].items():
        for ia,(e,f) in enumerate(src['axes']):
            for ic in range(24):
                ip=len(fan['fans'][f'{e},{f}'][ic])-1
                ir=(ic*123+ia*19)%len(src['rows'])
                d=compare(tag,ir,ia,ic,ip,F(15,4),F(4,7),y)
                maxdiff=max(maxdiff,d)
                rows+=1
    print(rows,maxdiff)
    spec=('1_6',0,0,0,0,F(15,4),F(1,2))
    c,out=layers(sector(*spec),3)
    obj=dict(n=rows,h='15/4',z='4/7',max_relative=maxdiff,
             example=list(map(str,spec)),scales=[[str(p),str(q)] for p,q in c],
             rational_partial_sums=list(map(str,out)),
             scope='Exact first four partial sums of one sector before external scales. No estimate of the full sum.')
    (ROOT/'results/v4r_map_check.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()
