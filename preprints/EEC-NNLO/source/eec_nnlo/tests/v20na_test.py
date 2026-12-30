"""Regression and independent PP recoil test. Run from eec_nnlo/ with src and build/lib on PYTHONPATH."""
from v20na import half,read,ROOT,np
from v20na_sides import side
from v20na_ppsum import density,charts
from v20na_proj import projected
from v20ab_fastmom import det
from scipy.special import roots_legendre
from math import prod
def recoil(z,entry,eta):
    # Reconstruct physical masses. At fixed v take the x moments with
    # the exact azimuthal arcsine weight, independently of the double-line formula.
    ik,t0,h0=(eta[:,None]**np.asarray(entry['M'])).prod(0)
    b=entry['bits'];alpha=np.sqrt(1-z)/(1+np.sqrt(1-z))
    p=alpha*ik;d=1-z+z*p
    X=p/d;Y=1-p
    g=z*X*Y
    tau=(1 if b[1]else t0)/(1+t0)
    h=(1 if b[2]else h0)/(1+h0)
    r=1-h
    x=X*tau;y=Y*tau;W=z*x*y;m=1-x-y+W;s=m*h
    A=x-W;B=y-W
    a=A+s;bb=B+s
    Z=m*W/(A*B)
    P,_=projected(False)
    co=np.zeros((5,5),np.longdouble)
    for (i,j,k,l,v,w,u),f in P.terms():
        co[int(i),int(j)]+=np.longdouble(float(f))*prod(np.longdouble(u0)**int(d0)for u0,d0 in zip((A,B,m,W,r),(k,l,v,w,u)))
    q,lw=roots_legendre(48);q,lw=(q.astype(np.longdouble)+1)/2,lw/2
    v=np.r_[q*Z,Z+q*(1-Z)]
    wt=np.r_[lw*Z,lw*(1-Z)]
    C=r*A*(Z+(1-2*Z)*v)
    M2=(r*A)**2*4*Z*(1-Z)*v*(1-v)

    y0=r*B*v
    x0=1/(r*A*np.abs(v-Z))
    xm=1/np.sqrt((a-C)**2-M2)
    moments=[(x0+xm)/a,xm]
    for q0 in [1,C,C*C+M2/2]:moments.append(a*moments[-1]-q0)
    D=(A+m)**2*(B+m)**2*s*(m*r)**4*m*m*y0*(bb-y0)
    val=sum((sum(ck*y0**j for j,ck in enumerate(row)))*w for row,w in zip(co,moments))
    den=d*(1+t0)**2*(1+h0)**2
    fac=det(tuple(map(tuple,entry['M'])))*ik*t0*h0/np.prod(eta)*alpha*tau*(1-g)*(x*y)**2*m*r/den
    return float(fac*np.sum(wt*val/D))
def verify():
    report={}
    for z in (.25,.5,.75):
        err=[]
        for i,entry in enumerate(charts()):
            eta=np.array([.52,.63,.71])
            u,t,f,L,_=density(z,entry,eta[:,None])
            ref=recoil(z,entry,eta)
            err.append(float(abs(f[0]-ref)/(1+abs(ref))))
        report[str(z)]=max(err)
        assert max(err)<1.e-7,(z,err)
    d=read('v20na_three')['rows']
    checked={}
    for z,i in [(.25,1),(.5,2),(.75,3)]:
        v=half()if i==2 else side(z,2)
        assert abs(v['total']-d[str(z)]['best']['total'])<1.e-9
        assert abs(v['H3']+v['H4']+v['H5']-v['total'])<1.e-10
        assert max(abs(t)for t in v['delta_pole'])<1.e-5
        assert np.all(abs(np.array(v['nu_error']))<[2.e-5,.008,.2])
        checked[str(z)]=v['total']

    tau=read('v20natri')['decimal']
    d=max(abs(x-float(tau[str(k-1)]))for row in read('v20na_residue').values()for k,x in enumerate(row['tau']))
    assert d<1.e-10
    assert not any(any(r['failed'])for r in read('v20na_power'))
    # Keep the original full-grid central values. Change only H4 face integrals.
    tables=read('v20virt_pedge')
    updated={}
    for z,row in read('v20na_three')['rows'].items():
        tag='17_10' if z=='0.5' else str(int(100*float(z)))+'z_14_8'
        (value,)=tuple(q['updated'][1]for k,q in tables[z]['grids'].items()
                       if k.startswith('v20virt_fg_'+tag))
        baseline=row['best']
        diff=value-baseline['H4']
        assert abs(diff)<row['H4_cell_variation']
        updated[z]=dict(H4=value,change=diff,total=baseline['total']+diff)
    return dict(PP_max_scaled=report,PP_nodes=36,assembled=checked,max_tau_discrepancy=d,
                alternative_H4_edges=updated)
if __name__=='__main__':
    import json
    obj=verify();print(obj)
    (ROOT/'results/v20na_check.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
