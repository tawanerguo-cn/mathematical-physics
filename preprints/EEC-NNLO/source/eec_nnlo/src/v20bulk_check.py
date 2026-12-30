"""Independent point tests, not an error bound on the integral."""
from v20bulk_blocks import *
import json

def rel(x,y):return float(np.max(abs(x-y))/max(1.e-30,np.max(abs(y))))

def controls():
    # Single-emission radial integral at a disjoint-pair flag.
    from scipy.integrate import quad
    c=np.exp(-np.euler_gamma)
    def q(a,k):
        x=np.exp(-a);X=x/(1+x)**2
        base=-np.expm1(-c*x)-np.exp(-c/x)
        return [base-1.5*X,base+X*(X-2),X*(1-2*X)][k]
    jets=np.array([2*quad(q,0,48,args=(k,),epsabs=2e-12,epsrel=2e-12)[0]for k in range(3)])
    row=np.array([jets[0]**2,2*jets[0]*jets[1],0,2*jets[0]*jets[2],0])
    exact=np.array([9/4,11/2,0,-2,0])
    assert np.max(abs(row-exact))<1.e-11
    return dict(jets=jets.tolist(),A=row.tolist(),expected=exact.tolist())

def local():
    out=[]
    e=[1,.83,.58,.44,.27]
    for j in range(3):
        a=e+[.16,.04,.83,1.74]
        r=sample(j,a,2,False,1)[0]
        rev=[projected(j,a,-1,2,k)[0] for k in range(4)]
        errors=[rel(b,r)for b in (rev[0],rev[1],(rev[2]+rev[3])/2)]
        assert max(errors)<1.e-10
        points=[e+[t,u,.83,1.74] for t,u in [(.16,1.e-7),(1.e-7,.04),(.0001,.0001)]]
        paths=[]
        for move in (0,1):
            x=sample(j,points,2,move,1,True)
            tails=[rel(x[0,:,0],x[0,:,1]),rel(x[1,:,0],x[1,:,2]),rel(x[2,:,0],x[2,:,3])]
            d=[float(np.max(abs(x[i,:,4]))/np.max(abs(x[i,:,3]))) for i in range(3)]
            paths.append(dict(moving=bool(move),relative=tails,double_difference=d))
            assert max(tails)<.12 and max(d)<.07,(j,move,tails,d)
        branch=[]
        for orientation in [2,3]:
            p=[e+[t,u,.83,1.74] for t,u in [(.16,.04),(.16,1.e-7),(1.e-7,.04)]]
            b=projected(j,p,.5,2,orientation)
            rec=[rel(b[i,0],b[i,i])for i in (1,2)]
            assert max(rec)<.03,(j,orientation,rec)
            branch.append(dict(orientation=orientation,values=(b@weights).tolist(),relative=rec))
        x=a.copy();x[6]=1.e-14
        u=sample(j,x,2,False,1)[0]
        v=sample(j,x,2,False,2)[0]
        stress=dict(row=x,x87=(u@weights).tolist(),quad=(v@weights).tolist())
        assert abs(stress['quad'][-1])<1.e-5
        out.append(dict(chart='ABC'[j],roundtrip=errors,paths=paths,root_z05=branch,stress=stress))
    return out

def check():
    data=dict(scope='C weight and symmetric beta tests. The root test at z=0.5 is pointwise only.',
         A=controls(),local=local(),linear_measure=check_volume(15),expected=24)
    assert max(abs(np.array(data['linear_measure'])-24))<.3
    return data

if __name__=='__main__':
    data=check()
    (root/'results/v20bulk_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
    for a in data['local']:print(a['chart'],a['roundtrip'],a['paths'],a['stress']['quad'][-1])
