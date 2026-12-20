"""Raw four-vector contractions before any angular average, at fixed outer kinematics."""
from v20rec_check_two import *
from v20rec_two_kernel import inner_system
from v20rec_check_joint import table

def check():
    ctx.prec=240
    h=7.37
    y=.39;z=.63;t=.50
    x=t*(1-y)/(1-z*y)
    g=z*x*y; A=x-g;B0=y-g;M=(1-y)*(1-t)
    Z=g*M/(A*B0)
    h0=C(str(h))
    red,system=inner_system(h0,160)
    V=system(2*h0+1,2*h0)[0].v
    ref=defaultdict(float)
    def weight(key):
        p,q,r,m,cy,cx=key[:6]
        return g**p*A**q*B0**r*M**m*(1-y)**cy*(1-x)**cx
    for key,cols in numeric(load('two'),h0-1).items():
        u=sum(m*V[ix,0]*C('.5')**(p+q) for (p,q,ix),m in red(*key[-1]).items())
        for k,v in cols.items():ref[k]+=float((v*u).real)*weight(key)
    res={}
    for i,row in read(groups['two']).items():
        tab=setup(*row,h)
        res[i]={}
        for n in [6,9,13,17]:
            values=table(Z,tab,h,n,n,n,n,3)
            v=quad(n,h,h-1)[0]
            ans=defaultdict(float)
            for (key,c),a in values.items():ans[c]+=np.sum(a/(1-v*(1-t)))*weight(key)
            res[i][n]=max(abs(v/ref[i,c]-1)for c,v in ans.items())
            print(i,n,res[i][n],flush=True)
    data=dict(h=h,y=y,t=t,z=z,method='raw tensor at fixed detector kinematics; no angular averaging formulas in the reference integral',max_relative=res)
    (results/'v20rec_raw_two.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':check()
