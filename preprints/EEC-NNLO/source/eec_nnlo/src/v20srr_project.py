"""Evaluate the exact shape moment projections with a faster radial approximation."""
from v20srr import batch,ROOT
from v20srr_moment import Q,qangle,axisrule,weak,primitives,SHIFT,CHANNELS,arb,ctx
from math import comb
import time,json,numpy as np
def grid(z,axis,ell,order=0):
    if not order:
        v=list(axisrule(z,axis,ell))
        return np.array([[float(t),float(w)]for t,w in v])
    # A second sequence of full tensor product projections, uniform for every axis.
    delta=float(SHIFT[axis])
    m=order
    if axis==0:scale=(float(z)/(1-float(z)))**.5
    else:scale=1.
    values=[]
    for j in range(m):
        left,right=Q(j,m),Q(j+1,m)
        l,r=primitives(left,axis);u,v=primitives(right,axis)
        x=(j+delta)/m;y=(j+1-delta)/m
        w=(y*float(u-l)-float(v-r))/(y-x)
        values.append([scale*x,w]);values.append([scale*y,float(u-l)-w])
    return np.array(values)
def channels(z,axes,side):
    mesh=np.ix_(*(d[:,0]for d in axes));h=np.ix_(*(d[:,1]for d in axes))
    bx,l,u,v,t,w=mesh
    P=bx**2*(1-z)/z
    def direction(u,v,side=1):
        den=u**2+(1-u)**2
        r=2*u*(1-u)/den
        f=v*v+(1-v)**2
        return r*(1-2*v)/f,r*side*2*v*(1-v)/f,(1-2*u)/den
    K=direction(u,v);C=direction(t,w,side)
    arg=np.broadcast_arrays(0*bx+z,P,l,2*bx/(1+bx**2),bx*0,(1-bx**2)/(1+bx**2),*C,*K)
    data=np.column_stack([d.ravel()for d in arg])
    return data,(h[0]*h[1]*h[2]*h[3]*h[4]*h[5]).ravel()
def run(z,level=3,n=24,order=0):
    t=time.time();out=np.zeros(3);count=0;norm=0;clipped=0
    exactz=qangle(z);z=float(exactz)
    limit=256*2**(level//12)
    rules={};parts=[]
    if not order:
        for l in range(max(0,level-5),level+1):
            for powers in weak(l):
                parts.append((powers,(-1)**(level-l)*comb(5,level-l)))
    else:parts.append(((0,)*6,1))
    with ctx.workprec(120):
        for powers,coeff in parts:
            axes=[]
            for i,k in enumerate(powers):
                if (i,k)not in rules:rules[i,k]=grid(exactz,i,k,order)
                axes.append(rules[i,k])
            for side in (1,-1):
                data,w=channels(z,axes,side)
                values=batch(z,data,n,direct=True)[:,:3]
                clipped+=int((abs(values)>limit).sum())
                count+=len(values)
                norm+=coeff*w.sum()/2
                out+=coeff*(w@np.clip(values,-limit,limit))/2
    assert abs(norm-1)<1.e-9
    return dict(z=z,level=level,n=n,order=order,count=count,integral=out.tolist(),total=float(out.sum()),
                clipped=clipped,seconds=time.time()-t)
if __name__=='__main__':
    rows=[]
    for z in ('0.5','0.37'):
        for k in range(6):
            h=run(z,k,32)
            rows.append(h)
            print(z,k,h['total'],h['count'],h['seconds'],flush=True)
        for order in (2,3,4):
            h=run(z,4,32,order)
            rows.append(h)
            print(z,'full',order,h['total'],h['count'],h['seconds'],flush=True)
        (ROOT/'results/v20srr_project.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
