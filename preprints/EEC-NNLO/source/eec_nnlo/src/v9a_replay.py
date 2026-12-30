from v9a import *
from v9a_density import correct
def check(seed,index):
    tag=0 if seed<9200 else 3
    point=draws(seed,16)[index:index+1]
    rr=sample(point,16,tag)[0]
    prev=rr[6]/len(draws(seed,16))
    fixed=correct(point[0],rr.copy(),lib(16,tag),tag)
    return dict(seed=seed,index=index,m=fixed[0],pair=int(fixed[1]),
                nominal=float(prev) if np.isfinite(prev) else None,corrected=fixed[6]/65536)
def loose_one(i,j,k,l,r,cut):
    from v9a_poles import combine,s,minimum,SD
    I,K=combine(i,j,k);P=I+K+l;S=s(P,P)/2;b=s(I,P);a=s(I,r);q0=s(P,r)
    c=1-2*S*a/(b*q0)
    lower=[minimum([i,j,k,l])]
    for p in [i,j,k,l]:
        T=s(P,p);d=1-2*S*s(I,p)/(b*T)
        lower.append(q0*T/(2*S)*(1-c*d-np.sqrt(max(0.,(1-c*c)*(1-d*d)))))
    h=s(K,l);t=s(I,k);u=s(I,K);z=u/b
    e=r-P*(a/b)
    def harm(k):
        V=k/s(I,k)-l/s(I,l)
        return 2*s(V,e)**2/(s(V,V)*s(e,e))-1
    coeff=SD(i,j,k)*a*a*z*(1-z)/(2*(a+S)*(1-S)*(1-a))
    v=coeff*(harm(K)/h-t*harm(k)/(u*s(k,l)))
    return float(min(lower)),float(v) if min(lower)>cut else 0.
def largest():
    from v9a_poles import combine,s,minimum
    q=np.zeros((4,5,4),np.longdouble);w=np.zeros((4,2),np.longdouble)
    x=draws(9141,16)[43164]
    n=lib(16,0).replay_legs(*[ct.c_void_p(z.ctypes.data)for z in [x,q,w]])
    p=q[0];i,r,j,k,l=p;I,K=combine(i,j,k)
    H=float(s(K,l))
    probe=lib(16,0).probe
    y=np.zeros(8,np.longdouble)
    probe(ct.c_void_p(p.ctypes.data),ct.c_void_p(y.ctypes.data))
    low,extra=loose_one(i,j,k,l,r,1.e-6)
    return dict(orbit_minimum=low,loose=extra,after=float(y[0]+extra),H=H,minimum=float(minimum(p)),images=n,full=w[:,0].astype(float).tolist(),
                raw=float(y[0]),unrestricted_spin=float(y[2]),restricted_spin=float(y[5]))
if __name__=='__main__':
    rows=[check(9130,31067)]
    for seed in [9137,9141,9235,9236]:
        item=json.loads((WORK/f's{seed}.json').read_text())
        rows.append(check(seed,item['peak_index']))
    rows.append(largest());print(rows)
    (ROOT/'results/v9a_replay.json').write_text(json.dumps(rows,allow_nan=False,indent=1)+'\n')
