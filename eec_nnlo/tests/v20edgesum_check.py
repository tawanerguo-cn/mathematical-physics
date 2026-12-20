import numpy as np
from numpy.polynomial.legendre import leggauss
def num(n,d=3):
    nodes,w=leggauss(n);z=(1+nodes)/2
    A=z**d;B=(1-z)**d
    h=A/(A+B);w*=d*(z*(1-z))**(d-1)/(2*(A+B)**2)
    # X,Y,K,V variables T,w,rho,v on the unit cube
    b=lambda u,i:u.reshape((1,)*i+(-1,)+(1,)*(3-i))
    T,q,rho,v=[b(h,i) for i in range(4)]
    R=T/(1-T);Y=q/(1-q);k=(1-rho)/rho
    w0=b(w*(1-h)**2,0)*b(w*h*(1-h),1)*b(w,2)*b(w,3)
    c=R*q;D0=(1+R)*(1+Y)
    W=w0*(1+c*v)/v
    a0=3*np.log1p(c*v);a2=np.log1p(-rho*v)
    l=-2*np.log(v)
    B=np.sum(W*(a0+a2)*(.5*(a0+a2)+l))
    out=np.zeros(6)
    for s,ws in zip(h/(1-h),w/(1-h)**2):
        M=rho*s
        a1=np.log1p(R*M*v/(1+R+M))
        f=(1+M)/(1+s)**3/(1+M/D0)**4
        g=(f-1/(1+s))*ws/s*W
        u=f*ws/s*W
        for j,p in enumerate([g*a0*(.5*a0+l),u*a0*a1,g*a0*a2,u*a1*(.5*a1+l),u*a1*a2,g*a2*(.5*a2+l)]):
            out[j]+=np.sum(p)
    return B,out

def check():
    from v20edgesum import read,assemble,results,json,sy
    from v20edgeB import value
    from v20edgemaster import answer
    labels=['00','01','02','11','12','22']
    target=np.array([float(read('edgef1_'+t)['decimal'][1]) for t in labels])
    q=[]
    for n in (12,18,26,32):
        a,v=num(n)
        q.append(dict(n=n,B=float(a),B_error=float(a-value().evalf()),values=list(v),max_difference=float(max(abs(v-target)))))
    assert q[-1]['max_difference']<1e-8 and abs(q[-1]['B_error'])<1e-8
    A=assemble()
    second=read('endFAstar')
    diff={k:str(sy.expand(sy.sympify(v)-sy.sympify(second['b'][k])))for k,v in A['b'].items()}
    assert all(v=='0' for v in diff.values()),diff
    assert A==read('edgesum')
    info=dict(labels=labels,numerical=q,independent_five_ray_difference=diff,
              shared='Both analytic methods use the same h1 term. H has a separate numerical comparison.')
    (results/'v20edgesum_check.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(info)
if __name__=='__main__':check()
