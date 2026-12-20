"""Check all shifted angular powers by Gauss-Jacobi integration on the unit sphere."""
from v20r11tri import angular,COLORS,block,Q,results
from scipy.special import roots_jacobi
import numpy as np
import json


def verify(orders,u,w):
    b=Q(1,5)
    X,W=roots_jacobi(132,float(b)-.5,float(b)-.5)
    W=W/sum(W)
    z=u+w-2*u*w+X*(2*np.sqrt(u*w*(1-u)*(1-w)))
    errors=[]
    for j,q,f in orders:
        a=-.6*int(j==2);c=-.6*int(j==1)
        def moment(l,d):
            return np.dot(W,z**(a+l)*(1-z)**(c+d))
        M=(moment(0,0),(u-w)*moment(-1,0),(1-u-w)*moment(0,-1))
        x=moment(f,q)
        y=sum(float(v.u(b)/v.v(b))
              *u**i*w**k*(u-w)**h*(1-u-w)**r*M[n]
              for (i,k,h,r,n),v in angular(j,q,f).items())
        errors.append((abs((x-y)/x),(j,q,f)))
    print(len(orders),u,w,max(errors))
    return float(max(errors)[0])


if __name__=='__main__':
    orders={(j,q,f)for c in COLORS for j in range(3)
            for key,(_,q,f,*_)in block(c,j)}
    assert len(orders)==77
    points=[(.11,.49),(.78,.36),(.39,.065)]
    rec=[dict(u=u,w=w,max_relative=verify(orders,u,w))for u,w in points]
    assert max(r['max_relative']for r in rec)<2e-9
    (results/'v20r11tri_angle_check.json').write_text(json.dumps(dict(orders=len(orders),tests=rec),indent=1)+'\n',encoding='utf8')
