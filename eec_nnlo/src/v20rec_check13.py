"""Check the seven mixed13 rows by direct orientation and positive-domain quadrature."""
from v20rec_check import *
from v20rec_triple import triple_raw
from scipy.interpolate import BarycentricInterpolator

def check(h):
    ctx.prec=248
    ids=groups['mixed13']
    allT=read(ids)
    points=['0.1','0.5','0.9','C_parameter']
    ref=triple_raw(C(str(h))-1,load('mixed13'),136,points)
    result={}
    nw,nu=7,6
    w0,p0=quad(nw,2*h-2,h-2);u0,r0=quad(nu,h-1,h)
    z0=np.linspace(.05,.95,5)
    inv=np.linalg.inv(np.vander(z0,increasing=True))
    for i in ids:
        tab=setup(*allT[i],h)
        vals=[direct_internal(h,Z,None,tab,4,nw,nu)for Z in z0]
        V=np.array([[v[k]for k in vals[0]]for v in vals])/(p0[:,None]*r0[None,:])
        result[i]={}
        for n in [16,32,64]:
            w,p=quad(n,2*h-2,h-2);u,r=quad(n,h-1,h)
            t=quad(n,2*h-1,2*h-3)[0]
            lw=BarycentricInterpolator(w0,np.eye(nw))(w)
            lu=BarycentricInterpolator(u0,np.eye(nu))(u)
            wt=(p[None,:,None]*r[None,None,:])/(1-w[None,:,None]*(1-t[:,None,None]*(1-u[None,None,:])))
            M=(lw.T@wt@lu).reshape(n,-1)
            U=V.reshape(len(z0),len(vals[0]),-1)@M.T
            polys={k:inv@U[:,l,:]for l,k in enumerate(vals[0])}
            errors={}
            for z in points:
                vv=outer(h,z,n,polys)
                errors[z]=max(abs(v/float(ref[z][i,c].real.mid())-1)for c,v in vv.items())
            result[i][n]=errors
            print(i,n,errors,flush=True)
    out={'h':h,'method':'raw four-vectors, polynomial quadrature interpolation and direct numerical positive weights','max_relative':result}
    (results/'v20rec_check13.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':check(3.37)
