"""Rigidly averaged leading traceless term in the triple locus."""
from v14triple import *
def symbolic():
    import v10single as m
    O,x,y,u,e,a,H,J,K=m.O,m.x,m.y,m.u,m.e,m.a,m.H,m.J,m.K
    out={}
    for key,(p,q) in m.load().items():
        if q%a**2:
            assert key in ['FFF_Q','FFf_G']
            out[key]='0'
            continue
        ds=[O,O,O,x+u,1-x-u,x*y,(1-x)*y,H,J,K,e]
        r=p.compose(*ds).derivative(0).derivative(0).subs({0:0})*2*x*(1-x)*(1-y)
        d=(q/a**2).compose(*ds).subs({0:0})*y
        t=4*(1-e) if key[2]=='A' else -8
        assert r*3*y==d*t*x*(1-x)*(1-y)
        out[key]=str(t)+' times X*(1-r)/(3*r)'
    return out
def predict(M,frac,s,S):
    A,B,H=M[0,1],M[0,2],M[1,2]
    T=lambda u,v,w:(2*u+v*v+w*w)/(v*w)
    q=T(A,H,B)+T(B,A,H);g=T(H,A,B)
    v=np.array([0,q,g,-2*q,-2*g])
    total=0
    for i,j in combinations(range(3),2):
        c=3-i-j;r=frac[i]+frac[j];x=frac[i]/r
        X=x*(1-x)
        t=s[i,j];u=S-t/r
        if u<=0:continue
        cosine2=(s[i,c]-x*u-(1-x)*t*(1-r)/r)**2/(4*X*t*u*(1-r)/r)
        assert 0<=cosine2<=1.00001
        w=sum(S/u for l in (1,2) if t<r*M[0,l]*u)+int(t<S*S)
        total+=w/3*(s[0,1]/t)*(cosine2-R('.5'))*4*X*(1-r)/(3*r)
    return total*v
def numbers():
    ds=json.loads((root/'results/v14triple.json').read_text())
    rows=[]
    for row in ds['rows']:
        S=R(str(row['S']));law=row['law'];r=R('.68');x=R('.43')
        t={'fixed':S*R('.038'),'middle':S**R('1.5'),'inner':S*S*R('.39'),'deep':S*S*R('.003')}[law]
        p=hard()
        s=onshell(p,r,x,S,t,R('.23'),R('1.24'))
        v=predict(inv(p),[r*x,r*(1-x),1-r],s,S)
        a=np.array(row['direct'][2])
        err=float(max(abs(a-v))/(1+max(abs(v))))
        print(law,S,err,flush=True)
        rows.append(dict(law=law,S=float(S),prediction=v.astype(float).tolist(),scaled=err))
    return rows
if __name__=='__main__':
    (root/'results/v14spin.json').write_text(json.dumps(dict(identity=symbolic(),rows=numbers()),indent=1)+'\n')
