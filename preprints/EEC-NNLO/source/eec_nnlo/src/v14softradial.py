"""Radial integral of the soft-pair Z*L extension at fixed energy ratio and directions."""
from v14soft import shape,directions,root,json
from v13cs import parts,mp

def vals(b,c,d,U,m,rho):
    K=(1+b)*(2+b)*rho*(1-rho)/mp.beta(1+b,1+b)
    R=mp.pi*b/mp.sinpi(b)
    pred=K*m**(-b)*(mp.mpf(c)/3+b*d*U**(-b)/2-(2*c+b*d)*m**b/4+c*R*m**(2*b)/5)
    def direct(t):
        a=t*m
        Z=c/b**2+d*(t*U)**(-b)/b-((2*c/b+d)*a**b/b-c*mp.pi*a**(2*b)/mp.sinpi(b)/b)
        return b**3*t**(4*b-1)*K*Z*a**(-b)
    return pred,mp.quad(direct,[0,1])
def run():
    out=[]
    with mp.workdps(54):
        H,A,B,W=shape(directions[3])
        r=0.8;k=1
        U=r*A+B
        D=r*W/U[k];m=min(U-D*H[k])
        assert D<m
        args=list(map(lambda v:mp.mpf(str(v)),(U[k],m,D/m)))
        for b in map(mp.mpf,('.21','.46','.73')):
            for tag,c,d in zip(('g','f'),(1,0),parts(b)[1:3]):
                x,y=vals(b,c,d,*args)
                out.append(dict(b=str(b),tag=tag,prediction=str(x),integral=str(y),absolute_error=str(abs(x-y))))
                assert abs(x-y)<mp.mpf('1e-17'),(x,y)
    return dict(scope='b^3 times radial integral of Z_lead L_lead only, no angular or r integral.',U_m_rho=list(map(float,args)),rows=out)
if __name__=='__main__':
    data=run()
    print(max(float(z['absolute_error']) for z in data['rows']))
    (root/'results/v14softradial.json').write_text(json.dumps(data,indent=1)+'\n')
