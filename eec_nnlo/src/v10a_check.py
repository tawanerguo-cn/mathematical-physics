"""Independent checks for moving poles using original Fortran A5 kernel."""
from v10a import *
from v9a_poles import event,setup,centre,direction,minimum,geom
from v6ab_probe import inspect
ids=[(35,79),(36,80),(37,77),(38,78),(48,90),(47,89)]
order=[(0,1,2,3,4),(0,1,4,3,2),(1,0,2,3,4),(1,0,4,3,2),(0,3,2,1,4),(0,3,4,1,2)]
def caps(p,cut):
    out=np.zeros((6,3),np.longdouble)
    p=np.ascontiguousarray(p,dtype=np.longdouble)
    lib(10,0).cap10(ct.c_void_p(p.ctypes.data),ct.c_void_p(out.ctypes.data),ct.c_double(cut))
    return out
def trial():
    hard=setup(np.arctan2(.8,.6));X=.37
    d,_=geom(*hard)
    rr=[]
    for key in ['m','n']:
        for id,order0 in enumerate(order):
            seq=[]
            for r in (1.e-2,1.e-3,1.e-4,1.e-5,1.e-6,1.e-7):
                p,J=event(*hard,X,direction(d[key],r,.22))
                z=centre(p)[list(order0)]
                raw,stable,pole=caps(z,1.e-10)[id]
                orig=inspect(5,10,p=z)[2][0,0,list(ids[id])].sum()
                seq.append([r,*map(float,[orig,raw,stable,pole,abs(orig-raw)/(1+abs(orig))])])
            errors=[];used=0;miss=0
            for n in range(45):
                p,J=event(*hard,X,direction(d[key],.017,n*.2))
                q,K=event(*hard,X,direction(d[key],.017,n*.2+np.pi))
                for cut in [min(minimum(p),minimum(q))/2,(minimum(p)+minimum(q))/2]:
                    a=J*caps(centre(p)[list(order0)],cut)[id,2] if minimum(p)>cut else 0.
                    b=K*caps(centre(q)[list(order0)],cut)[id,2] if minimum(q)>cut else 0.
                    used+=int(a!=0);miss+=int(a==0)
                    errors.append(float(abs(a+b)/(1+abs(a)+abs(b))))
            rr.append(dict(key=key,id=id,pair=list(ids[id]),labels=[i+1 for i in order0],approach=seq,mirror=max(errors),active=used,veto=miss))
            print(key,id,seq[0],seq[-1][2:4],max(errors),used,miss)
    return rr
if __name__=='__main__':
    obj=trial()
    (ROOT/'results/v10a_check.json').write_text(json.dumps(obj,indent=1)+'\n')
