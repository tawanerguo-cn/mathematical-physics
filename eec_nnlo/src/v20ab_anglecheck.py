"""Direct high-precision spin and angular checks at arbitrary z."""
import json,sys,time,math
import numpy as np
from v20ab_rrnode import node,ctx,ROOT
from v20ab_allps import label
from v20ab_fastps import compare as ps_compare
import v20ab_pptensor as pp
import v20ab_fastss as ss
def primary(z,point=(.375,.496,.562)):
    errors=[]
    with ctx.workdps(76):
        for k,b,e in pp.charts():
            val=np.array(point)[:,None]
            u,x,d=pp.density(k,b,e,val,z)
            rad=np.prod(val**np.array(e['M']),axis=0)
            h=np.sqrt(1-z)
            psi=h/(1+h)*rad[0]
            X=psi/(1-z+z*psi)
            original=[X*(1+h)]+[2*j/(1+j) for j in rad[1:]]
            w=np.exp(np.linalg.solve(np.array(e['M']).T,np.log(original)))
            jac=np.prod(w/val[:,0])*(1-z)/(1-z+z*psi)/np.prod(1+rad[1:])
            for shift in [[0]*3,[1,-2,3]]:
                v,f=node(k,str(z),b,e['M'],w,shift)
                t=float((x+np.asarray(shift)@d).item())
                errors.append((abs(t-float(f)*jac)/(1+abs(t)),k,b,e['M'],t,float(f)*jac))
    return max(errors)
def secondary(z,point=(.334,.471,.525,.614)):
    errors=[]
    with ctx.workdps(82):
        for hi in (False,True):
            for b,e in ss.charts(hi):
                M=e['M']
                val=np.array(point)[:,None]
                a,D,u=ss.integrand(b,e,val,high=hi,lift=(5,1) if hi else None,angle=z)
                rad=np.prod(val**np.array(M),axis=0)
                h=np.sqrt(1-z)
                psi=h/(1+h)*rad[0]
                X=psi/(1-z+z*psi)
                old=[X*(1+h)]+[2*p/(1+p) for p in rad[1:]]
                if hi:old[1]=2/(1+rad[1])
                q=np.exp(np.linalg.solve(np.array(M).T,np.log(old)))
                jac=np.prod(q/val[:,0])*(1-z)/(1-z+z*psi)/np.prod(1+rad[1:])
                if hi:jac*=rad[1]
                m,f=node('SS',str(z),[0,0,*b],M,q)
                t=float(f)*jac
                errors.append((abs(a.item()-t)/(1+abs(t)),hi,b,M,t,a.item()))
    return max(errors)
def run(z,full=False):
    out=dict(z=z)
    for name,fn in [('PP',primary),('SS',secondary)]:
        out[name]=fn(z)
        print(z,name,out[name],flush=True)
    ids=list(range(134)) if full else [0,5,17,22,40,45,50,54,58,75,79,102,112,116,122,125,129]
    out['PS']=ps_compare(ids,z=z)
    out['PS_sample']=ids
    assert all(out[k][0]<2.e-9 for k in ['PP','SS','PS'])
    (ROOT/f'results/v20ab_anglecheck_{label(z)}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):run(float(arg),'--full' in sys.argv)
