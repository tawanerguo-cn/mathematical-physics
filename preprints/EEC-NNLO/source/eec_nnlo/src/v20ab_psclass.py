"""Diagnostics for the active angular ratios and exact branches."""
from v20ab_pssum import *
def stats(entry,par):
    M=entry['M']
    rad=[prod(p**r[i] for p,r in zip(par,M)) for i in range(4)]
    (w,ow),(v,ov),(t,s),(x,y)=[(1/(1+r),r/(1+r)) if bit else (r/(1+r),1/(1+r)) for r,bit in zip(rad,entry['bits'])]
    g=w*v;d=ow+w*ov;R=s+t*d;S=s*R
    W=w+ow*ov/2;B=ow*(1+v)/2;C=ov*(1+w)/2
    D=s+t*B;X=S/D
    bb=(B+s*g)/D
    u=t*t*g;A=t*X*W;beta=t*(B*(s+t*R)+s*s*g)/D;G=t*t*S*B*C/D**2
    ratios={}
    for pref,l,h in [('qp',x,y),('gp',y,x)]:
        V=t*bb+l*X
        E=t*g+h*X*W
        dD=u*V;dE=t*E
        c=beta+l*A
        mD=u+c/2;mE=mD+h*(A+S/2)
        cs=dD+h*A*mD+h*S*(u+l*A)/2
        co=u*u+u*c+(beta*beta+(l*A)**2)/2+l*G+h*A*mD+h*S*t*bb/2
        ratios.update({pref+'D':dD/mD**2,pref+'E':dE/mE**2,pref+'opposite':dD*dE/co**2})
        if pref=='gp':ratios['gpsame']=dD*dE/cs**2
    return {k:float(np.max(v)) for k,v in ratios.items() if any(entry['rates'][k])}
def audit():
    r=np.array([1e-7,.015,.08,.2,.4,.65,.85,1])
    p=np.array([a.ravel() for a in np.meshgrid(*([r]*4))])
    rows=[stats(e,p) for e in atlas()]
    for key in ['qpD','qpE','qpopposite','gpD','gpE','gpopposite','gpsame']:
        a=[(i,v[key]) for i,v in enumerate(rows) if key in v]
        print(key,max(w for i,w in a if i<40),len(a),sum(v>.999 for _,v in a))
    print('Active max below .96:',sum(not r or max(r.values())<.96 for r in rows[40:]))
    return rows
if __name__=='__main__':audit()
